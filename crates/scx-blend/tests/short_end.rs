// Written for solidcorex. Apache-2.0.
//! PF820: a blend that ends on two faces whose shared edge passes beside it. A slab whose
//! side leans out stands under an upright flush with the slab's top edge; the slab's top ends
//! are chamfered, and the edge between the leaning side and a chamfer is blended. Its rail on
//! the side leaves onto the upright's front, its other rail onto the upright's end, but the
//! upright's corner edge meets the blend's plane only past the first rail. The blend ends on
//! the upright's end plane alone, and that rail ends there.
//!
//! **Truth.** The blend takes (or, in the mould of the body, fills) the prism along the edge
//! between the two parallel end planes: its section's area by the edge's length.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, GeomError, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, moved};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The slab's top and bottom, and the upright's top.
const TOP: f64 = 29.0;
const LOW: f64 = 9.0;
/// The upright's sides: `x` both ways, `y` from front to back.
const X: f64 = 10.0;
const Y: [f64; 2] = [-7.9, 17.9];
/// How far the slab runs past the upright in `x`, and its top chamfers with it.
const OUT: f64 = 4.0;

/// Where the bodies stand, and how far the slab runs past the upright.
#[derive(Clone, Copy)]
struct At {
    frame: Frame,
    out: f64,
}

impl At {
    fn world() -> Self {
        Self {
            frame: Frame::WORLD,
            out: OUT,
        }
    }

    /// Turned about no axis of the world's.
    fn turned() -> Self {
        Self {
            frame: Frame::new(
                Point3::new(3.0, -7.0, 11.0),
                Vec3::new(0.3, -0.5, 0.8),
                Vec3::new(1.0, 0.4, 0.1),
            )
            .unwrap(),
            out: OUT,
        }
    }

    fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        self.frame.origin() + self.frame.x() * x + self.frame.y() * y + self.frame.z() * z
    }

    /// The polygon `pts` in the axes `[i, i + 1]` (mod 3) extruded along the third.
    fn prism(&self, i: usize, pts: &[[f64; 2]], span: [f64; 2]) -> Brep {
        let axes = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        let frame = Frame::new(self.frame.origin(), axes[(i + 2) % 3], axes[i]).unwrap();
        let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
        let segs = (0..pts.len())
            .map(|k| Segment::line(p(k), p(k + 1)))
            .collect();
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, Span::new(mm(span[0]), mm(span[1])), cx)
                .unwrap()
                .body
        })
    }

    fn block(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        self.prism(
            0,
            &[
                [lo[0], lo[1]],
                [hi[0], lo[1]],
                [hi[0], hi[1]],
                [lo[0], hi[1]],
            ],
            [lo[2], hi[2]],
        )
    }

    /// The slab and the upright: the back side leans out by `s[0]` and the front side in by
    /// `s[1]` for each 1 down (both at the upright's sides at the top), and the top ends are
    /// chamfered `drop` down.
    fn body(&self, s: [f64; 2], drop: f64) -> Brep {
        let h = TOP - LOW;
        let x = X + self.out;
        let slab = self.prism(
            1,
            &[
                [Y[0] - s[1] * h, LOW],
                [Y[1] - s[0] * h, LOW],
                [Y[1], TOP],
                [Y[0], TOP],
            ],
            [-x, x],
        );
        // In (z, x): past the slab's corner, on the chamfer's plane.
        let end = |k: f64| {
            let mut pts = [
                [TOP, k * X],
                [TOP + drop, k * X],
                [TOP + drop, k * (X + 2.0 * self.out)],
                [TOP - 2.0 * drop, k * (X + 2.0 * self.out)],
            ];
            if k < 0.0 {
                pts.reverse();
            }
            self.prism(2, &pts, [-40.0, 40.0])
        };
        let slab = cut(&cut(&slab, &end(1.0)), &end(-1.0));
        join(&slab, &self.block([-X, Y[0], TOP], [X, Y[1], 65.0]))
    }

    /// The edge between a side (`y` 1 the back) and a top chamfer (`k` the sign of `x`).
    fn edge(&self, b: &Brep, s: [f64; 2], drop: f64, y: usize, k: f64) -> EdgeId {
        let ends = [
            self.point([k * X, Y[y], TOP]),
            self.point([k * (X + self.out), Y[y] - s[1 - y] * drop, TOP - drop]),
        ];
        let near = |v: VertexId, q: Point3| (b.vertex(v).unwrap().point() - q).length() < 1e-9;
        b.edges()
            .find(|e| {
                let [u, v] = e.ends();
                (near(u, ends[0]) && near(v, ends[1])) || (near(u, ends[1]) && near(v, ends[0]))
            })
            .expect("edge")
            .id()
    }

    /// The outward normals of the back side of lean `s` and of the top chamfer.
    fn normals(&self, s: f64, drop: f64) -> [Vec3; 2] {
        [Vec3::new(0.0, 1.0, -s), Vec3::new(drop, 0.0, self.out)].map(|n| n * (1.0 / n.length()))
    }

    /// The section area a blend of the back edge takes: a chamfer set back `d`, a round of `d`.
    fn section(&self, s: f64, drop: f64, d: f64, round: bool) -> f64 {
        let [a, b] = self.normals(s, drop);
        let th = PI - a.dot(b).acos();
        if round {
            d * d * (1.0 / (th / 2.0).tan() - (PI - th) / 2.0)
        } else {
            0.5 * d * d * th.sin()
        }
    }

    /// The edge's length between the two end planes.
    fn length(&self, s: f64, drop: f64) -> f64 {
        Vec3::new(self.out, -s * drop, -drop).length()
    }

    /// The body with its slab cut square to the back edge of the top chamfer at `x > 0`, 0.6 of
    /// the way down it, and that edge: a blend then ends at a low angle at the upright alone.
    fn squared(&self, s: f64, drop: f64) -> (Brep, EdgeId) {
        let v = self.point([X, Y[1], TOP]);
        let [fx, fy, fz] = [self.frame.x(), self.frame.y(), self.frame.z()].map(Vec3::from);
        let u = (fx * self.out - fy * (s * drop) - fz * drop) * (1.0 / self.length(s, drop));
        let w = v + u * (0.6 * self.length(s, drop));
        let frame = Frame::new(w, u, fx).unwrap();
        let p = [[-80.0, -80.0], [80.0, -80.0], [80.0, 80.0], [-80.0, 80.0]]
            .map(|[x, y]| Point2::new(x, y));
        let segs = (0..4)
            .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
            .collect();
        let below = with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(80.0)), cx)
                .unwrap()
                .body
        });
        let b = cut(&self.body([s, 0.25], drop), &below);
        let near = |x: VertexId, q: Point3| (b.vertex(x).unwrap().point() - q).length() < 1e-9;
        let e = b
            .edges()
            .find(|e| {
                let [a, c] = e.ends();
                (near(a, v) && near(c, w)) || (near(c, v) && near(a, w))
            })
            .expect("edge")
            .id();
        (b, e)
    }

    /// What a blend of [`At::squared`]'s edge takes: the prism of its section from the cut to
    /// the upright's end plane, or to its back plane, whose volume is the area by the length at
    /// the centroid.
    fn squared_take(&self, s: f64, drop: f64, d: f64, round: bool) -> [f64; 2] {
        let [a, b] = self.normals(s, drop);
        let len = self.length(s, drop);
        let u = Vec3::new(self.out, -s * drop, -drop) * (1.0 / len);
        let foot = |n: Vec3, other: Vec3| {
            let w = n.cross(u);
            if w.dot(other) > 0.0 { -w } else { w }
        };
        let (p, q) = (foot(a, b), foot(b, a));
        // the sum of each part's area by its centroid from the edge
        let moment = if round {
            let half = 0.5 * p.dot(q).acos();
            let set = d / half.tan();
            let axis = (p + q) * (1.0 / (p + q).length());
            let centre = axis * (d / half.sin());
            let kite = (p * set + q * set + centre * 2.0) * (set * d / 6.0);
            let turn = 0.5 * PI - half;
            let sector = centre - axis * (2.0 * d * turn.sin() / (3.0 * turn));
            kite - sector * (d * d * turn)
        } else {
            (p + q) * (d / 3.0 * self.section(s, drop, d, false))
        };
        let area = self.section(s, drop, d, round);
        let to_end = 0.6 * len * area + moment.x / u.x;
        let to_back = 0.6 * len * area + moment.y / u.y;
        [to_end, to_back]
    }

    /// What a chamfer that runs up to the upright's back takes of the upright beside its own
    /// prism: between the upright's end and back planes, the chamfer, and the top chamfer.
    fn beyond(&self, s: f64, drop: f64, d: f64) -> f64 {
        let [a, b] = self.normals(s, drop);
        let along = a.cross(b) * (1.0 / a.cross(b).length());
        let foot = |n: Vec3, other: Vec3| {
            let w = n.cross(along);
            if w.dot(other) > 0.0 { -w } else { w }
        };
        let (p, q) = (foot(a, b) * d, foot(b, a) * d);
        let n = (q - p).cross(along);
        // The tetrahedron's corners from `v`: the plane `n . u = n . p` met by the lines that are
        // the crossings of the other planes in pairs.
        let planes = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), b];
        let c: Vec<Vec3> = [(0, 1), (0, 2), (1, 2)]
            .iter()
            .map(|&(i, j): &(usize, usize)| {
                let l = planes[i].cross(planes[j]);
                l * (n.dot(p) / n.dot(l))
            })
            .collect();
        c[0].dot(c[1].cross(c[2])).abs() / 6.0
    }
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The equal chamfer of `d`, or the round of `d`, of `edges`.
fn blended(b: &Brep, edges: &[EdgeId], d: f64, round: bool) -> Result<Brep, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

/// Whether two edges of `face` cross: each edge as its chords, in the plane, or unrolled from
/// the cylinder.
fn crossed(face: Face<'_>) -> bool {
    let first = face
        .uses()
        .find_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.min())),
            EdgeShape::Collapsed => None,
        })
        .unwrap();
    let flat = |p: Point3| match face.surface() {
        Surface::Plane(_) => p,
        Surface::Cylinder(c) => {
            let f = c.frame();
            let turn = |p: Point3| {
                let d = p - f.origin();
                d.dot(f.y().into()).atan2(d.dot(f.x().into()))
            };
            let a = (turn(p) - turn(first) + PI).rem_euclid(2.0 * PI) - PI;
            let h = (p - f.origin()).dot(f.z().into());
            Point3::new(c.radius().mm() * a, h, 0.0)
        }
        other => panic!("a face on {other:?}"),
    };
    let mut chords: Vec<(EdgeId, [Point3; 2])> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = if matches!(curve, scx_curve::Curve::Line(_)) {
            1
        } else {
            64
        };
        let at = |i: u32| {
            flat(curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
        };
        chords.extend((0..n).map(|i| (e.id(), [at(i), at(i + 1)])));
    }
    let n = {
        // any two chords not parallel give the normal
        let d = |i: usize| chords[i].1[1] - chords[i].1[0];
        (1..chords.len())
            .map(|i| d(0).cross(d(i)))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .unwrap()
    };
    let n = n / n.length();
    // `p`'s side of the chord's line, in mm
    let side = |c: &[Point3; 2], p: Point3| {
        let d = c[1] - c[0];
        n.dot(d.cross(p - c[0])) / d.length()
    };
    chords.iter().enumerate().any(|(i, (e, a))| {
        chords[i + 1..].iter().any(|(f, b)| {
            let apart = |s: f64, t: f64| s * t < 0.0 && s.abs().min(t.abs()) > 1e-6;
            e != f && apart(side(a, b[0]), side(a, b[1])) && apart(side(b, a[0]), side(b, a[1]))
        })
    })
}

/// A valid solid of volume `want` with no face whose edges cross.
fn assert_solid(b: &Brep, want: f64, what: &str) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    let v = vol(b);
    assert!(
        (v - want).abs() <= 1e-11 * want,
        "{what}: volume {v} against {want}"
    );
    for f in b.faces() {
        assert!(!crossed(f), "{what}: the edges of {:?} cross", f.id());
    }
}

const LEANS: [f64; 4] = [0.02, 0.25, 0.6, 1.0];

/// The corpus body: the side leans out 1 in 4, the front the other way.
#[test]
fn a_chamfer_whose_rail_stops_at_the_upright_s_end() {
    let at = At::world();
    let b = at.body([0.25, 0.25], 4.0);
    assert_eq!(counts(&b), [12, 26, 16]);
    let e = at.edge(&b, [0.25, 0.25], 4.0, 1, 1.0);
    let out = blended(&b, &[e], 1.0, false).expect("chamfer");
    assert_eq!(counts(&out), [13, 30, 19]);
    assert_solid(
        &out,
        vol(&b) - at.section(0.25, 4.0, 1.0, false) * at.length(0.25, 4.0),
        "corpus",
    );
    // Where the rail on the leaning side meets the upright's end plane, on no other plane of
    // the body: the corner the bow-tie did not have.
    let [a, c] = at.normals(0.25, 4.0);
    let along = Vec3::new(4.0, -1.0, -4.0);
    let along = along * (1.0 / along.length());
    let mut across = a.cross(along);
    if across.dot(c) > 0.0 {
        across = -across;
    }
    let from = Point3::new(X, Y[1], TOP) + across;
    let c = from + along * ((X - from.x) / along.x);
    assert!(
        b.vertices().all(|v| (v.point() - c).length() > 0.1)
            && out.vertices().any(|v| (v.point() - c).length() < 1e-9),
        "no vertex at {c:?}"
    );
}

/// Every lean, size and depth of the top chamfer, both ends of the slab, the world's frame and
/// a turned one, chamfers and rounds.
#[test]
fn every_lean_size_and_side() {
    for at in [At::world(), At::turned()] {
        for s in LEANS {
            for drop in [2.0, 4.0, 7.0] {
                let b = at.body([s, 0.25], drop);
                for k in [1.0, -1.0] {
                    let e = at.edge(&b, [s, 0.25], drop, 1, k);
                    for d in [0.05, 1.0, 2.5] {
                        for rounded in [false, true] {
                            let what = format!("lean {s} drop {drop} side {k} size {d} {rounded}");
                            let out = blended(&b, &[e], d, rounded)
                                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                            assert_eq!(counts(&out), [13, 30, 19], "{what}");
                            let want =
                                vol(&b) - at.section(s, drop, d, rounded) * at.length(s, drop);
                            assert_solid(&out, want, &what);
                        }
                    }
                }
            }
        }
    }
}

/// The side leaning in instead: the upright's corner edge meets the blend within both rails.
/// It ends on the upright's end plane alone. Leaning in by more than 10 degrees, that is the
/// wall squarer to it (row PF922); by less, the side runs on smoothly into the upright's back,
/// and the end plane is the wall at the one cliff (row PF963). It takes what stands between the
/// planes `x = 10` and `x = 14`: parallel planes cut the prism along the edge in equal
/// sections, so its own section's area by the edge's length between them. The volume so runs
/// on across 10 degrees.
///
/// A body and its mirror images get the same solid, where the pin's differ
/// (`bug:blend-end-wall-by-order-round-the-vertex`).
#[test]
fn either_side_of_an_upright_side() {
    let at = At::world();
    let drop = 4.0;
    let o = Point3::new(0.0, 0.0, 0.0);
    let flip = |n| Affine::reflection(o, n).unwrap();
    let map = |name, affine| Map {
        name,
        affine,
        scale: 1.0,
    };
    let maps = [
        Map::IDENTITY,
        map("mirrored in x", flip(Vec3::new(1.0, 0.0, 0.0))),
        map("mirrored in y", flip(Vec3::new(0.0, 1.0, 0.0))),
    ];
    let [inside, outside] = [9.9f64, 10.1].map(|a| a.to_radians().tan());
    for lean in [0.25, outside, inside, 0.02, 1e-3] {
        for s in [lean, -lean] {
            let b = at.body([s, 0.25], drop);
            let e = at.edge(&b, [s, 0.25], drop, 1, 1.0);
            for (d, rounded) in [(0.5, false), (1.0, false), (2.0, false), (1.0, true)] {
                let want = vol(&b) - at.section(s, drop, d, rounded) * at.length(s, drop);
                for m in &maps {
                    let what = format!("lean {s} size {d} {rounded} {}", m.name);
                    let b = moved(&b, m).unwrap();
                    let out =
                        blended(&b, &[e], d, rounded).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_solid(&out, want, &what);
                    // leaning in, the cap on the wall's plane is part of the wall (row PF934)
                    assert_eq!(counts(&out), [13, 30, 19], "{what}");
                }
            }
        }
    }
}

/// The edges of both ends in one call, and each after the other.
#[test]
fn both_ends_of_the_slab_at_once() {
    let at = At::turned();
    let b = at.body([0.25, 0.25], 4.0);
    let e = [1.0, -1.0].map(|k| at.edge(&b, [0.25, 0.25], 4.0, 1, k));
    let want = vol(&b) - 2.0 * at.section(0.25, 4.0, 1.0, false) * at.length(0.25, 4.0);
    let once = blended(&b, &e, 1.0, false).expect("both");
    let one = blended(&b, &e[..1], 1.0, false).expect("one");
    let other = at.edge(&one, [0.25, 0.25], 4.0, 1, -1.0);
    let twice = blended(&one, &[other], 1.0, false).expect("the other");
    for out in [once, twice] {
        assert_eq!(counts(&out), [14, 34, 22]);
        assert_solid(&out, want, "both");
    }
}

/// The mould of the body: the same edge is concave, and the blend fills what it took.
#[test]
fn the_mould_of_the_body_is_filled() {
    let at = At::turned();
    for s in LEANS.into_iter().chain([-1e-3, -0.02, -0.17, -0.25]) {
        let b = at.body([s, 0.25], 4.0);
        let mould = cut(&at.block([-50.0, -60.0, 0.0], [50.0, 60.0, 60.0]), &b);
        let e = at.edge(&mould, [s, 0.25], 4.0, 1, 1.0);
        for d in [0.5, 2.0] {
            for rounded in [false, true] {
                let what = format!("mould, lean {s} size {d} {rounded}");
                let out =
                    blended(&mould, &[e], d, rounded).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let want = vol(&mould) + at.section(s, 4.0, d, rounded) * at.length(s, 4.0);
                assert_solid(&out, want, &what);
            }
        }
    }
}

/// A rail leaving at a sine on each side of the least one it is cut short at (`STEEP`, 1e-3).
/// Above it the blend ends on the upright's end plane alone. Below it, it ends on both planes:
/// where the upright's corner edge meets it beside the rail on the chamfer, above the slab, a
/// chamfer runs up to the upright's back; else, and for a round, the end is refused. No face's
/// edges cross on either side.
#[test]
fn either_side_of_the_flattest_short_rail() {
    let drop = 9.0;
    let sines = [1e-4_f64, 0.5e-3, 0.99e-3, 1.01e-3, 2e-3, 1e-2];
    for (sine, at) in sines
        .into_iter()
        .flat_map(|x| [(x, At::world()), (x, At::turned())])
    {
        let steep = sine > 1e-3;
        for s in [1.0, 0.25, 0.02, 1e-3, 3e-4, 1e-4, 1e-5] {
            let out = sine * drop * ((1.0 + s * s) / (1.0 - sine * sine)).sqrt();
            let at = At { out, ..at };
            let (b, e) = at.squared(s, drop);
            for (part, rounded) in [0.02, 0.2, 0.5]
                .into_iter()
                .flat_map(|q| [(q, false), (q, true)])
            {
                let d = part * out;
                let what = format!("sine {sine} lean {s} size {d} {rounded}");
                let [to_end, to_back] = at.squared_take(s, drop, d, rounded);
                match blended(&b, &[e], d, rounded) {
                    Ok(o) => {
                        assert!(steep || (!rounded && s > 0.5 * sine), "{what}: built");
                        let want = if steep {
                            to_end
                        } else {
                            to_back + at.beyond(s, drop, d)
                        };
                        assert_solid(&o, vol(&b) - want, &what);
                        let err = vol(&b) - vol(&o) - want;
                        assert!(err.abs() <= 1e-11 + 1e-9 * want, "{what}: {err} of {want}");
                    }
                    // a round too small to change the part or to build is refused before
                    // its end is reached (the pin's `round_too_small`), with a larger fit
                    Err(InsertError::TooSmall { fits, .. }) => {
                        assert!(rounded && fits > d, "{what}: too small, {fits}");
                    }
                    Err(x) => {
                        let flat = if steep {
                            s < 1e-4
                        } else {
                            rounded || s < 20.0 * sine
                        };
                        assert!(flat, "{what}: {x:?}");
                        let InsertError::EndFaces { cause, .. } = x else {
                            panic!("{what}: {x:?}");
                        };
                        let InsertError::Geom { cause, .. } = *cause else {
                            panic!("{what}: {cause:?}");
                        };
                        assert!(
                            matches!(
                                cause,
                                GeomError::Crossing { .. } | GeomError::RibNeedsGeneral { .. }
                            ),
                            "{what}: {cause:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A short rail at one end and a boss over the blend's corner at the other (PF819): the slab's
/// end face carries the boss `(y, z)` inward and down of the edge's lower end, `lo` to `hi`.
fn bossed(at: &At, s: f64, drop: f64, k: f64, lo: [f64; 2], hi: [f64; 2]) -> Brep {
    let v = [Y[1] - s * drop, TOP - drop];
    let x = [at.out, at.out + 3.0].map(|o| k * (X + o));
    let boss = at.prism(
        1,
        &[
            [v[0] - hi[0], v[1] - hi[1]],
            [v[0] - lo[0], v[1] - hi[1]],
            [v[0] - lo[0], v[1] - lo[1]],
            [v[0] - hi[0], v[1] - lo[1]],
        ],
        [x[0].min(x[1]), x[0].max(x[1])],
    );
    join(&at.body([s, 0.25], drop), &boss)
}

/// A short rail and a boss on one body: the blend ends on the upright's end plane alone at the
/// one end, and at the other runs up to a boss clear of it. Where the boss stands over the
/// end section, the round's solid is right or the end is refused as crowded.
#[test]
fn a_short_rail_at_one_end_and_a_boss_at_the_other() {
    let mut over = [0; 2];
    for at in [At::world(), At::turned()] {
        for (s, k, rounded) in [0.02, 0.25, 0.6]
            .into_iter()
            .flat_map(|s| [(s, 1.0), (s, -1.0)])
            .flat_map(|(s, k)| [(s, k, false), (s, k, true)])
        {
            let d = if rounded { 2.5 } else { 2.0 };
            let [x, y] = [0.5 + 0.8 * s, 0.2 + 0.4 * s];
            for (name, lo, hi) in [
                ("past", [4.0, 4.0], [6.0, 6.0]),
                ("over", [2.0, 0.3], [4.0, 2.5]),
                ("across", [x, 0.2], [4.0, 0.8]),
                ("only", [y, 0.2], [y + 0.2, 0.4]),
            ] {
                let what = format!("{name} lean {s} side {k} {rounded}");
                let b = bossed(&at, s, 4.0, k, lo, hi);
                let e = at.edge(&b, [s, 0.25], 4.0, 1, k);
                match blended(&b, &[e], d, rounded) {
                    Ok(o) => {
                        assert!(matches!(name, "past" | "over"), "{what}: built");
                        over[0] += usize::from(name == "over");
                        let take = at.section(s, 4.0, d, rounded) * at.length(s, 4.0);
                        assert_solid(&o, vol(&b) - take, &what);
                    }
                    Err(x) => {
                        assert_ne!(name, "past", "{what}: {x:?}");
                        over[1] += usize::from(name == "over");
                        let InsertError::EndFaces { cause, .. } = x else {
                            panic!("{what}: {x:?}");
                        };
                        let InsertError::Unrolled { why, .. } = *cause else {
                            panic!("{what}: {cause:?}");
                        };
                        assert!(matches!(why, RollWhy::Crowded { .. }), "{what}: {why:?}");
                    }
                }
            }
        }
    }
    assert_eq!(over, [12, 12]);
}

/// The cap on the wall's plane is part of the wall (row PF934): after the chamfer no edge lies
/// between two faces on one plane, and a round of the wall's foot, the edge along `x = 10` on
/// the slab's top that ends at the cap's corner, sees one wall there. Before the merge the
/// cap's edge with the wall ran on from that corner, smooth, and the round left a face and
/// an edge more (16, 37, 23 leaning in; 15, 35, 22 leaning out).
#[test]
fn a_round_along_the_wall_ends_on_the_wall_alone() {
    let at = At::world();
    for s in [-0.25, -0.02, 0.25] {
        let b = at.body([s, 0.25], 4.0);
        let e = at.edge(&b, [s, 0.25], 4.0, 1, 1.0);
        let out = blended(&b, &[e], 1.0, false).unwrap();
        for g in out.edges() {
            let planes: Vec<(Vec3, f64)> = g
                .fins()
                .filter_map(|f| match out.face(f.face)?.surface() {
                    Surface::Plane(p) => {
                        let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
                        let o = p.frame().origin();
                        Some((n, n.dot(o - Point3::new(0.0, 0.0, 0.0))))
                    }
                    _ => None,
                })
                .collect();
            if let [(n, d), (m, c)] = planes.as_slice() {
                let same = n.cross(*m).length() < 1e-9 && (d - c * n.dot(*m)).abs() < 1e-9;
                assert!(
                    !same,
                    "lean {s}: {:?} lies between two faces on one plane",
                    g.id()
                );
            }
        }
        // the wall's foot: the line edge on x = 10, z = 29 through y = 0
        let on = |p: Point3| (p.x - X).abs() < 1e-9 && (p.z - TOP).abs() < 1e-9;
        let foot = out
            .edges()
            .find(|g| {
                on(g.start().point()) && on(g.end().point()) && {
                    let [a, b] = [g.start().point().y, g.end().point().y];
                    a.min(b) < 0.0 && a.max(b) > 0.0
                }
            })
            .unwrap()
            .id();
        let r = 0.3;
        let rounded = blended(&out, &[foot], r, true).unwrap();
        let what = format!("lean {s}");
        assert_eq!(counts(&rounded), [14, 34, 22], "{what}");
        let class = with_cx(|cx| scx_check::check(&rounded, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{what}");
        // a concave round fills at most its section along the edge
        let length = out
            .edge(foot)
            .map(|g| (g.end().point() - g.start().point()).length());
        let most = r * r * (1.0 - PI / 4.0) * length.unwrap();
        let added = vol(&rounded) - vol(&out);
        assert!(
            added > 0.0 && added < most,
            "{what}: {added} of at most {most}"
        );
    }
}
