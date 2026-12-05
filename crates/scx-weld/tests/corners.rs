// Written for solidcorex. Apache-2.0.
//! Weld beads meeting at a corner (the pin's `corner_beads`, #17916),
//! ported from the pin's `blend_bead_section.rs` `mod corners`: walls `HIGH` high on a floor,
//! a bead on each wall's foot. At an inside corner the beads are joined as they are; below
//! 90 degrees each is first cut at the other's wall. At an outside corner the first bead's
//! end section is turned about the floor's normal through the corner onto the second's (a
//! wrap). Volumes are closed forms (inclusion and exclusion, Pappus); every weld passes
//! `scx_check` at import scope; the part is never changed.
//!
//! Not ported here (in `coord` test gaps): the section faces' foot blend records after the
//! joins (scx's records of a bead's faces are a separate row), and the walls leaning off
//! square (`extrude` sweeps along the frame's normal only), which the pin uses for
//! `a_wall_off_square_at_an_outside_corner_is_refused`,
//! `a_wall_leaning_within_the_fit_tolerance_builds_flat_round_an_outside_corner`,
//! `a_profile_gap_past_the_tolerance_is_refused_where_the_walls_offsets_pass` and
//! `a_wall_off_square_at_an_inside_corner_below_ninety_degrees_is_refused`; the corner's
//! checks they reach are unit tested in `corner.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported as Unsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_weld::{
    BeadEnd, BeadJoint, BeadRun, BeadsError, CornerBuild, CornerWhy, Crown, Joint, Legs, Weld,
    beads,
};

/// The legs of every bead (mm).
const L: f64 = 5.0;
/// The walls' length along the floor (mm).
const WALL: f64 = 18.0;
/// The walls' height (mm).
const HIGH: f64 = 12.0;
/// The walls' thickness (mm).
const THICK: f64 = 4.0;
/// A flat bead's section, the triangle of its legs.
const FLAT: f64 = L * L / 2.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn dir(deg: f64) -> (f64, f64) {
    let a = deg.to_radians();
    let (s, c) = fmath::sin_cos(a);
    (c, s)
}

/// `segments` in the plane of `frame`, swept `height` along its normal.
fn prism(segments: Vec<Segment>, frame: &Frame, height: f64) -> Brep {
    let d = doc();
    let region = Region::new(segments, Vec::new(), d.resolution()).unwrap();
    extrude(
        &region,
        frame,
        Span::new(Length::ZERO, mm(height)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::Line {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    }
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn up() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

/// The 50 x 50 x 4 floor, its top the plane z = 0.
fn floor() -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let r = [(-25.0, -25.0), (25.0, -25.0), (25.0, 25.0), (-25.0, 25.0)];
    prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    )
}

/// Upright walls `HIGH` high on the floor, their plan the closed `segments`.
fn curved_walls(segments: Vec<Segment>) -> Brep {
    union(&floor(), &prism(segments, &up(), HIGH))
}

/// Upright walls on the floor, their plan the polygon `pts`.
fn walls(pts: &[(f64, f64)]) -> Brep {
    curved_walls(
        (0..pts.len())
            .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
            .collect(),
    )
}

/// Two walls whose inner faces leave the origin along 0 and `theta` degrees: the inside
/// corner between them, where the beads go.
fn inside(theta: f64) -> Brep {
    let (c, s) = dir(theta);
    let x = -(THICK + THICK * c) / s;
    walls(&[
        (0.0, 0.0),
        (WALL * c, WALL * s),
        (WALL * c - THICK * s, WALL * s + THICK * c),
        (x, -THICK),
        (WALL, -THICK),
        (WALL, 0.0),
    ])
}

/// Two walls whose outer faces leave the origin along 0 and `theta` degrees, the material
/// between them: the outside corner, where the beads go.
fn outside(theta: f64) -> Brep {
    let (c, s) = dir(theta);
    let x = (THICK + THICK * c) / s;
    walls(&[
        (0.0, 0.0),
        (WALL, 0.0),
        (WALL, THICK),
        (x, THICK),
        (WALL * c + THICK * s, WALL * s - THICK * c),
        (WALL * c, WALL * s),
    ])
}

/// The edge of `body` nearest `q` (sampled along each edge).
fn pick(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=256 {
            let t = interval.min() + interval.length() * f64::from(i) / 256.0;
            let d = (curve.point(t) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    best.1.unwrap()
}

/// The floor edges at the walls' feet, and with `up` the walls' edge at the origin.
fn joints(part: &Brep, theta: f64, up: bool) -> Vec<EdgeId> {
    let (c, s) = dir(theta);
    let mut e = vec![
        pick(part, [WALL / 2.0, 0.0, 0.0]),
        pick(part, [c * WALL / 2.0, s * WALL / 2.0, 0.0]),
    ];
    if up {
        e.push(pick(part, [0.0, 0.0, HIGH / 2.0]));
    }
    e
}

fn crown(h: f64) -> Crown {
    if h > 0.0 {
        Crown::Convex(mm(h))
    } else if h < 0.0 {
        Crown::Concave(mm(-h))
    } else {
        Crown::Flat
    }
}

/// The welds of `edges` of `part`, each with its equal legs, the part's bytes unchanged.
fn try_welds(part: &Brep, edges: &[(EdgeId, f64)], h: f64) -> Result<Vec<Weld>, BeadsError> {
    try_welds_on(part, edges, h, &BeadRun::whole())
}

/// [`try_welds`] with spans and ends.
fn try_welds_on(
    part: &Brep,
    edges: &[(EdgeId, f64)],
    h: f64,
    along: &BeadRun,
) -> Result<Vec<Weld>, BeadsError> {
    let before = scx_record::encode(part).unwrap();
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = edges
        .iter()
        .map(|&(edge, l)| BeadJoint::Edge {
            part: 0,
            joint: Joint {
                edge,
                legs: Legs::Distances([mm(l), mm(l)]),
                along: None,
            },
        })
        .collect();
    let r = beads(&[part], &joints, crown(h), along, &mut cx);
    assert_eq!(
        scx_record::encode(part).unwrap(),
        before,
        "the part changed"
    );
    r
}

fn class(b: &Brep) -> Class {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The one weld of `edges` (legs `L`) at sagitta `h`: sound, every joint in it; its volume.
fn one_weld(part: &Brep, edges: &[EdgeId], h: f64) -> f64 {
    let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
    let ws = try_welds(part, &js, h).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(w.joints(), (0..edges.len()).collect::<Vec<_>>());
    assert_eq!(class(w.body()), Class::Solid);
    volume(w.body())
}

fn near(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-6 * want, "got {got}, want {want}");
}

/// The corner refusal of `r`: its point the origin, why.
fn refused_at_origin(r: Result<Vec<Weld>, BeadsError>) -> CornerWhy {
    match r {
        Err(BeadsError::Corner { at, why, .. }) => {
            assert!((at - Point3::new(0.0, 0.0, 0.0)).length() < 1e-6, "{at:?}");
            why
        }
        other => panic!("{other:?}"),
    }
}

/// Two flat beads in a square inside corner: their sections along the walls, the overlap at
/// the corner (a square pyramid, L^3 / 3) counted once.
#[test]
fn flat_beads_in_a_square_inside_corner_join() {
    let part = inside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, false), 0.0);
    near(got, 2.0 * FLAT * WALL - fmath::powi(L, 3) / 3.0);
}

/// Three flat beads at a square inside corner, one up the walls' edge: inclusion and
/// exclusion over the beads, each pair's overlap L^3 / 3, all three's L^3 / 4.
#[test]
fn three_flat_beads_at_a_square_inside_corner_join() {
    let part = inside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, true), 0.0);
    let l3 = fmath::powi(L, 3);
    near(got, FLAT * (2.0 * WALL + HIGH) - l3 + l3 / 4.0);
}

/// Two flat beads in a 60 degree inside corner: each is cut at the other's wall, keeping
/// its section along the wall less the wedge behind the other wall, `cot(theta) L^3 / 6`;
/// they overlap in `L^3 / (3 sin(theta))`.
#[test]
fn flat_beads_in_a_sixty_degree_inside_corner_are_cut_at_the_walls() {
    let theta: f64 = 60.0;
    let part = inside(theta);
    let got = one_weld(&part, &joints(&part, theta, false), 0.0);
    let t = theta.to_radians();
    let each = FLAT * WALL - fmath::powi(L, 3) / (6.0 * fmath::tan(t));
    near(got, 2.0 * each - fmath::powi(L, 3) / (3.0 * fmath::sin(t)));
}

/// Two flat beads round a square outside corner: their sections along the walls and the
/// wrap, the end section turned a quarter turn about the corner's upright (Pappus, the
/// triangle's centroid L / 3 from the axis).
#[test]
fn flat_beads_round_a_square_outside_corner_wrap() {
    let part = outside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, false), 0.0);
    near(got, 2.0 * FLAT * WALL + FLAT * (L / 3.0) * (PI / 2.0));
}

/// Round a 60 and a 120 degree outside corner the wrap turns 180 degrees less the walls'
/// angle, and every weld is sound. The pin wraps convex and concave beads too: their wrap's
/// crown is the arc turned about an axis nearer than its radius, a spindle torus, which
/// `revolve` makes as a NURBS revolution and `scx_boolean` does not yet take, so the join
/// is refused typed at the corner (coord test gaps: crowned outside corners).
#[test]
#[ignore = "Open: the straight bead's crown meets the wrap's tangentially along their shared arc, and that branch is refused Uncertified (SsiPair); the rim step cannot take it, as no side of a procedural surface (the wrap) is read as a curve yet"]
fn beads_wrap_round_outside_corners_at_any_angle() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = outside(theta);
        let edges = joints(&part, theta, false);
        let turn = (180.0 - theta).to_radians();
        near(
            one_weld(&part, &edges, 0.0),
            2.0 * FLAT * WALL + FLAT * (L / 3.0) * turn,
        );
        for h in [1.0, -0.5] {
            let r = try_welds(&part, &[(edges[0], L), (edges[1], L)], h);
            let Err(BeadsError::CornerBuild { cause, .. }) = &r else {
                panic!("{theta} {h}: {r:?}")
            };
            assert!(
                matches!(
                    **cause,
                    CornerBuild::Boolean(BooleanError::Unsupported(Unsupported::Nurbs { .. }))
                ),
                "{theta} {h}: {cause:?}"
            );
        }
    }
}

/// Convex and concave beads join in inside corners of 60, 90 and 120 degrees, two on the
/// floor or three with one up the walls' edge, and every weld is sound.
#[test]
fn convex_and_concave_beads_join_in_inside_corners() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = inside(theta);
        for up in [false, true] {
            let edges = joints(&part, theta, up);
            for h in [1.0, -0.5] {
                assert!(one_weld(&part, &edges, h) > 0.0);
            }
        }
    }
}

/// Beads of different legs round an outside corner are refused at the corner: the wrap
/// turns one section into the other.
#[test]
fn different_beads_round_an_outside_corner_are_refused() {
    let part = outside(90.0);
    let e = joints(&part, 90.0, false);
    let why = refused_at_origin(try_welds(&part, &[(e[0], L), (e[1], 4.0)], 0.0));
    assert_eq!(why, CornerWhy::LegsDiffer);
}

/// A shaped end where beads meet is refused at the corner: the corner pieces take square
/// ends only.
#[test]
fn a_shaped_end_at_a_corner_is_refused() {
    let part = inside(90.0);
    let e = joints(&part, 90.0, false);
    for end in [BeadEnd::Taper, BeadEnd::Round] {
        let along = BeadRun::new(&[(0.0, 1.0)], [end; 2]).unwrap();
        let r = try_welds_on(&part, &[(e[0], L), (e[1], L)], 0.0, &along);
        assert_eq!(refused_at_origin(r), CornerWhy::ShapedEnd);
    }
}

/// A D-shaped boss: a straight edge and an arc sharing both end vertices, each vertex its
/// own corner.
#[test]
fn two_edges_sharing_both_vertices_take_each_corner_from_its_vertex() {
    let part = curved_walls(vec![
        line((-8.0, 0.0), (8.0, 0.0)),
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(8.0, 0.0),
            end: Point2::new(-8.0, 0.0),
            sense: Sense::Forward,
        },
    ]);
    let edges = [pick(&part, [0.0, 0.0, 0.0]), pick(&part, [0.0, 8.0, 0.0])];
    assert!(one_weld(&part, &edges, 0.0) > 0.0);
}

/// At a tangent line-to-arc vertex the two beads' ends already coincide: a smooth run-on,
/// not an outside corner with a wrap of no turn.
#[test]
fn a_tangent_line_and_arc_join_without_a_corner_piece() {
    let part = curved_walls(vec![
        Segment::Arc {
            centre: Point2::new(10.0, 0.0),
            start: Point2::new(15.0, 0.0),
            end: Point2::new(10.0, 5.0),
            sense: Sense::Forward,
        },
        line((10.0, 5.0), (-10.0, 5.0)),
        line((-10.0, 5.0), (-10.0, -5.0)),
        line((-10.0, -5.0), (15.0, -5.0)),
        line((15.0, -5.0), (15.0, 0.0)),
    ]);
    let edges = [pick(&part, [0.0, 5.0, 0.0]), pick(&part, [13.5, 3.5, 0.0])];
    assert_ne!(edges[0], edges[1], "the two tangent joint edges");
    assert!(one_weld(&part, &edges, 0.0) > 0.0);
}

/// A rectangular boss with a bead all round its foot: each corner a quarter-turn wrap, so
/// the ring is the section along the perimeter plus one whole turn of it (Pappus).
#[test]
fn a_rectangular_boss_takes_a_bead_all_round() {
    let (a, b) = (8.0, 5.0);
    let part = walls(&[(-a, -b), (a, -b), (a, b), (-a, b)]);
    let edges = [
        pick(&part, [0.0, -b, 0.0]),
        pick(&part, [a, 0.0, 0.0]),
        pick(&part, [0.0, b, 0.0]),
        pick(&part, [-a, 0.0, 0.0]),
    ];
    let got = one_weld(&part, &edges, 0.0);
    near(got, FLAT * 4.0 * (a + b) + FLAT * (L / 3.0) * 2.0 * PI);
}

/// Inside a U of three walls the middle bead has a square inside corner at each end: three
/// beads along the U's inner walls, two corner overlaps of `L^3 / 3`.
#[test]
fn a_bead_with_an_inside_corner_at_each_end_joins_both() {
    let part = walls(&[
        (-10.0, -8.0),
        (10.0, -8.0),
        (10.0, 8.0),
        (6.0, 8.0),
        (6.0, -4.0),
        (-6.0, -4.0),
        (-6.0, 8.0),
        (-10.0, 8.0),
    ]);
    let edges = [
        pick(&part, [6.0, 2.0, 0.0]),
        pick(&part, [0.0, -4.0, 0.0]),
        pick(&part, [-6.0, 2.0, 0.0]),
    ];
    let got = one_weld(&part, &edges, 0.0);
    near(got, FLAT * 3.0 * 12.0 - 2.0 * fmath::powi(L, 3) / 3.0);
}

/// A bead that meets no other is its own weld beside the corner's: here the one along the
/// first wall's outer face, `WALL + THICK` long.
#[test]
fn a_bead_away_from_the_corner_is_built_with_the_others() {
    let part = inside(90.0);
    let mut edges = joints(&part, 90.0, false);
    edges.push(pick(&part, [WALL / 2.0, -THICK, 0.0]));
    let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
    let ws = try_welds(&part, &js, 0.0).unwrap();
    let [corner, away] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(*corner.joints(), [0, 1]);
    assert_eq!(*away.joints(), [2]);
    for w in &ws {
        assert_eq!(class(w.body()), Class::Solid);
    }
    near(
        volume(corner.body()),
        2.0 * FLAT * WALL - fmath::powi(L, 3) / 3.0,
    );
    near(volume(away.body()), FLAT * (WALL + THICK));
}

/// Flat beads of different legs in a 60 degree inside corner, picked in both orders: each
/// is cut at the other's wall by a block sized from its own legs. Bead `i` keeps `l_i^2 / 2`
/// along the wall less `cot(theta) l_i^3 / 6`; they overlap in
/// `(lb la^2 / 2 - la^3 / 6) / sin(theta)` for `la <= lb`.
#[test]
fn beads_of_different_legs_below_ninety_degrees_are_cut_by_their_own_size() {
    let theta: f64 = 60.0;
    let t = theta.to_radians();
    let (la, lb) = (2.0_f64, 5.0_f64);
    let each = |l: f64| l * l / 2.0 * WALL - fmath::powi(l, 3) / (6.0 * fmath::tan(t));
    let want =
        each(la) + each(lb) - (lb * la * la / 2.0 - fmath::powi(la, 3) / 6.0) / fmath::sin(t);
    let part = inside(theta);
    let e = joints(&part, theta, false);
    for js in [[(e[0], la), (e[1], lb)], [(e[1], lb), (e[0], la)]] {
        let ws = try_welds(&part, &js, 0.0).unwrap();
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        near(volume(w.body()), want);
    }
}

/// Round an outside corner a wall curved in its section is refused at the corner, though
/// it stands upright at its bead's foot: the foot is not over the root, so the turned
/// section would leave the second bead's. The part lies on its side: the floor is the
/// plane y = 0, the first joint runs along z, the second along x. The first wall is a
/// cylinder of radius 10 along its joint, its bead's foot `L^2 / 20` off the floor's normal
/// through the root; the second wall is the block's flat end, square to the floor.
#[test]
fn a_wall_curved_in_its_section_at_an_outside_corner_is_refused() {
    let radius = 10.0_f64;
    let across = radius - L * L / (2.0 * radius);
    let rise = (radius * radius - across * across).sqrt();
    let top = 2.0 * rise;
    let block = prism(
        vec![
            line((0.0, 0.0), (WALL, 0.0)),
            line((WALL, 0.0), (WALL, top)),
            line((WALL, top), (0.0, top)),
            Segment::Arc {
                centre: Point2::new(across, rise),
                start: Point2::new(0.0, top),
                end: Point2::new(0.0, 0.0),
                sense: Sense::Forward,
            },
        ],
        &up(),
        WALL,
    );
    let f = Frame::new(Point3::new(0.0, -4.0, 0.0), Vec3::Y, Vec3::Z).unwrap();
    let r = [(-25.0, -25.0), (25.0, -25.0), (25.0, 25.0), (-25.0, 25.0)];
    let floor = prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    );
    let part = union(&floor, &block);
    let edges = [
        pick(&part, [0.0, 0.0, WALL / 2.0]),
        pick(&part, [WALL / 2.0, 0.0, 0.0]),
    ];
    assert_ne!(edges[0], edges[1], "the two joints at the corner");
    let why = refused_at_origin(try_welds(&part, &[(edges[0], L), (edges[1], L)], 0.0));
    assert_eq!(why, CornerWhy::WallNotSquare);
}

/// A third bead at an outside corner can only be on the walls' outer edge there: refused,
/// the part unchanged.
#[test]
fn a_third_bead_at_an_outside_corner_is_refused() {
    let part = outside(90.0);
    let js: Vec<_> = joints(&part, 90.0, true)
        .into_iter()
        .map(|e| (e, L))
        .collect();
    let r = try_welds(&part, &js, 0.0);
    assert!(r.is_err(), "{r:?}");
}

/// An edge listed twice at a corner is refused as listed twice, not as a corner: one bead,
/// not two in one place.
#[test]
fn an_edge_listed_twice_at_a_corner_is_refused_as_listed_twice() {
    let part = inside(90.0);
    let e = joints(&part, 90.0, false);
    let r = try_welds(&part, &[(e[0], L), (e[1], L), (e[0], L)], 0.0);
    assert!(
        matches!(r, Err(BeadsError::TwiceListed { part: 0, edge }) if edge == e[0]),
        "{r:?}"
    );
}
