// Written for solidcorex. Apache-2.0.
//! The meshes of nine blends whose faces are spline surfaces of hundreds of knot spans
//! (research 88, "PF728 as built, step B"): the mesher merges the spans it may, so its
//! triangles cross the knot lines of the body's own surfaces. Here those meshes are measured
//! against the surfaces and curves of the body itself, which the mesher's bounds are only as
//! good as.
//!
//! **The measure.** At a chord of 0.005 of the box diagonal: every edge's curve, at [`ALONG`]
//! points, to its polyline; and every triangle, at [`WEIGHTS`], to the body's surface, by the
//! foot of the perpendicular. Both within the chord. The foot found is a point of the surface,
//! so its distance is never less than the true one. The T13 oracle passes too (closed, manifold,
//! outward, unfolded), and no mesh has more than [`MOST`] gives it.

use scx_brep::{Brep, EdgeShape, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_tess::Mesh;
use scx_testkit::mesh as oracle;

/// Each body, as `case#call`, and the most triangles it may have: about a quarter over what it
/// has today, and under what it had with a crease at every knot line (608 to 39,794).
const MOST: [(&str, usize); 9] = [
    // 380 with the pin's three-sided 3x2 patch (PF1104), which the plane met in fewer
    ("1207-fillet-bar-top-edge-and-boss-arc-together#3", 480),
    (
        "16654-fillet-drum-rim-under-a-box-standing-across-it-r4#12",
        800,
    ),
    (
        "chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits#25",
        240,
    ),
    ("324-fillet-over-hole-cut-by-overlong-cylinder#3", 250),
    ("3779-chamfer-all-spline-spans#3", 1_100),
    ("every-block-cylinder-crease-concave-arc-r2#3", 450),
    ("cov-fillet-g2-oblique-three-edge-corner#3", 4_000),
    ("1207-fillet-concave-arc-at-boss#3", 350),
    ("3779-fillet-all-spline-spans#3", 3_300),
];

/// Intervals an edge's curve is sampled in.
const ALONG: u32 = 2000;

/// Grid intervals each way, over a face's own box, that a foot's search starts from.
const GRID: u32 = 40;

/// How many of the nearest grid points a search starts from where one start finds no foot within
/// the chord: beside the seam of a closed face one may stop on the seam's other side.
const STARTS: usize = 24;

/// Where each triangle is measured: its middle first, where the search for the others starts.
const WEIGHTS: [[f64; 3]; 10] = [
    [1.0, 1.0, 1.0],
    [1.0, 1.0, 0.0],
    [0.0, 1.0, 1.0],
    [1.0, 0.0, 1.0],
    [4.0, 1.0, 1.0],
    [1.0, 4.0, 1.0],
    [1.0, 1.0, 4.0],
    [2.0, 2.0, 1.0],
    [1.0, 2.0, 2.0],
    [2.0, 1.0, 2.0],
];

/// How far `p` is from the segment `a b`.
fn off_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l = d.dot(d);
    let t = if l > 0.0 {
        ((p - a).dot(d) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + d * t)).length()
}

/// The farthest an edge's curve is from its polyline.
fn edges_off(b: &Brep, m: &Mesh) -> f64 {
    let mut most = 0.0_f64;
    for l in &m.edges {
        let EdgeShape::Curve { curve, interval } = b.edge(l.edge).unwrap().shape() else {
            continue;
        };
        let line: Vec<Point3> = l.points.iter().map(|&i| m.positions[i as usize]).collect();
        for i in 0..=ALONG {
            let x = f64::from(i) / f64::from(ALONG);
            let p = curve.point(interval.min() + (interval.max() - interval.min()) * x);
            let near = line.windows(2).map(|w| off_segment(p, w[0], w[1]));
            most = most.max(near.fold(f64::INFINITY, f64::min));
        }
    }
    most
}

/// The box of a face in its parameters, from its uses' curves.
struct Patch<'a> {
    surface: &'a Surface,
    lo: [f64; 2],
    hi: [f64; 2],
}

impl Patch<'_> {
    fn at(&self, x: f64, y: f64) -> [f64; 2] {
        [x, y]
            .into_iter()
            .zip(self.lo.into_iter().zip(self.hi))
            .map(|(x, (lo, hi))| lo + (hi - lo) * x)
            .collect::<Vec<_>>()
            .try_into()
            .unwrap()
    }

    fn point(&self, q: [f64; 2]) -> Point3 {
        self.surface.point(Point2::new(q[0], q[1]))
    }

    /// The nearest point of the surface to `p` that a damped Gauss-Newton search from `q`
    /// finds: its parameters and distance.
    fn foot(&self, p: Point3, mut q: [f64; 2]) -> ([f64; 2], f64) {
        let mut best = (self.point(q) - p).length();
        for _ in 0..40 {
            let jet = self
                .surface
                .jet::<1>(Point2::new(q[0], q[1]), [Approach::Above; 2]);
            let (Some(c), Some(u), Some(v)) = (jet.get(0, 0), jet.get(1, 0), jet.get(0, 1)) else {
                break;
            };
            let r: Vec3 = p - Point3::new(c.x, c.y, c.z);
            let (a, b, d) = (u.dot(u), u.dot(v), v.dot(v));
            let (e, f) = (r.dot(u), r.dot(v));
            let det = a * d - b * b;
            let mut step = if det > 1e-14 * a * d {
                [(e * d - f * b) / det, (f * a - e * b) / det]
            } else {
                [e / a.max(1e-300), 0.0]
            };
            let was = best;
            for _ in 0..12 {
                let next = [0, 1].map(|k| (q[k] + step[k]).clamp(self.lo[k], self.hi[k]));
                let l = (self.point(next) - p).length();
                if l < best {
                    (best, q) = (l, next);
                    break;
                }
                step = step.map(|s| 0.5 * s);
            }
            if was - best <= 1e-13 {
                break;
            }
        }
        (q, best)
    }
}

/// The farthest a triangle is from its face's surface, a point over `chord` off measured again
/// from [`STARTS`].
fn triangles_off(b: &Brep, m: &Mesh, chord: f64) -> f64 {
    let mut most = 0.0_f64;
    for f in b.faces() {
        if matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        let mut patch = Patch {
            surface: f.surface(),
            lo: [f64::INFINITY; 2],
            hi: [f64::NEG_INFINITY; 2],
        };
        let mut reach = |q: Point2| {
            for (k, c) in [q.x, q.y].into_iter().enumerate() {
                patch.lo[k] = patch.lo[k].min(c);
                patch.hi[k] = patch.hi[k].max(c);
            }
        };
        for u in f.uses() {
            match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    for i in 0..=200 {
                        let x = f64::from(i) / 200.0;
                        reach(curve.point(interval.min() + (interval.max() - interval.min()) * x));
                    }
                }
                UseGeom::Point(q) => reach(*q),
            }
        }
        let grid: Vec<([f64; 2], Point3)> = (0..=GRID)
            .flat_map(|i| (0..=GRID).map(move |j| [i, j].map(|k| f64::from(k) / f64::from(GRID))))
            .map(|[x, y]| patch.at(x, y))
            .map(|q| (q, patch.point(q)))
            .collect();
        let mine = m.triangles.iter().zip(&m.face_of);
        for (t, _) in mine.filter(|(_, of)| **of == f.id()) {
            let [p0, p1, p2] = t.map(|i| m.positions[i as usize] - Point3::ORIGIN);
            let at = |[a, b, c]: [f64; 3]| {
                Point3::ORIGIN + (p0 * a + p1 * b + p2 * c) * (1.0 / (a + b + c))
            };
            let middle = at(WEIGHTS[0]);
            let away = |g: &([f64; 2], Point3)| (g.1 - middle).dot(g.1 - middle);
            let start = grid.iter().min_by(|a, b| away(a).total_cmp(&away(b)));
            let (start, _) = patch.foot(middle, start.unwrap().0);
            for w in WEIGHTS {
                let (_, mut off) = patch.foot(at(w), start);
                if off > chord {
                    let mut near: Vec<_> = grid.iter().collect();
                    near.sort_by(|a, b| away(a).total_cmp(&away(b)));
                    let feet = near.iter().take(STARTS).map(|g| patch.foot(at(w), g.0).1);
                    off = feet.fold(off, f64::min);
                }
                most = most.max(off);
            }
        }
    }
    most
}

/// The chord `share` of `b`'s box diagonal is, and the mesh of `b` at it.
fn meshed(b: &Brep, share: f64) -> Result<(f64, Mesh), String> {
    let x = b.bounding_box().ok_or("no box")?;
    let chord = share * (x.max() - x.min()).length();
    scx_tess::TessSpec::new(super::mm(chord), b.resolution())
        .and_then(|s| scx_tess::tessellate(b, &s, &mut Budget::unlimited(), &Stop::new()))
        .map(|m| (chord, m))
        .map_err(|e| e.to_string())
}

/// What the T13 oracle finds wrong with `m`.
fn violations(m: &Mesh) -> Vec<oracle::Violation> {
    let soup = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    oracle::body_violations(&soup, &on, oracle::Limits::default())
}

/// The mesh of `b`, or what is wrong with it.
fn judge(b: &Brep, triangles: usize) -> Result<String, String> {
    let (chord, m) = meshed(b, 0.005)?;
    let bad = violations(&m);
    let [edges, faces] = [edges_off(b, &m), triangles_off(b, &m, chord)].map(|d| d / chord);
    let said = format!(
        "{} triangles, edges {edges:.4} and triangles {faces:.4} of the chord, violations {:?}",
        m.triangles.len(),
        bad.first()
    );
    if bad.is_empty() && edges <= 1.0 && faces <= 1.0 && m.triangles.len() <= triangles {
        Ok(said)
    } else {
        Err(said)
    }
}

#[test]
fn fillets_mesh_within_their_chord_across_merged_knots() {
    let case = |key: &str| key.split('#').next().unwrap().to_owned();
    let calls = super::calls_of(|name| MOST.iter().any(|(key, _)| case(key) == name));
    let mut wrong = Vec::new();
    for (key, triangles) in MOST {
        let call = calls
            .iter()
            .find(|c| format!("{}#{}", c.case, c.index) == key);
        let got = super::scx_built(call.unwrap(), |body, _, _, _| judge(&body, triangles))
            .unwrap_or_else(|l| Err(l.why()));
        eprintln!("{key}: {got:?}");
        if let Err(e) = got {
            wrong.push(format!("{key}: {e}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A round of this body meets a plane at a knife edge of 16 degrees, along a curved rail. At these
/// chords one of its triangles has all three corners on the rail, so it lies in the plane on top of
/// the plane's own triangles: it is under 30 degrees off the round at its middle and over at a
/// corner. The round's face is meshed again and has no such triangle.
#[test]
fn a_round_flat_on_the_plane_beside_its_knife_edge_is_meshed_again() {
    const KEY: &str = "report-round-branch-tube-under-flange-ledge";
    let calls = super::calls_of(|name| name == KEY);
    let call = calls.iter().find(|c| c.index == 20).unwrap();
    let found = super::scx_built(call, |body, _, _, _| {
        [0.0101, 0.01, 0.0099, 0.0095, 0.009, 0.007, 0.006].map(|share| {
            let found = meshed(&body, share).map(|(_, m)| violations(&m));
            (share, found)
        })
    });
    let Ok(found) = found else {
        panic!("not built");
    };
    for (share, found) in found {
        assert_eq!(found, Ok(vec![]), "{share}");
    }
}

/// The round of [the tee][tee] with a sharp tip, shaped to 0.2 rad (PF910, PF919). In its `uv`
/// a triangle's circumcentre near the tip is clear of every point and in space almost on one, so
/// each point added made the next sliver, and the mesh ran out of any budget. With the
/// triangles made Delaunay in space by flips and the pin's `Crowded` rule, it ends within a
/// tenth of the units it ran out of, closed and without a fold, and with the crease sides its
/// grid lays halved in the face (PF1096) no face is left sharper than asked. solidcore's sharpest triangle there is 0.117 rad; scx's, 0.1175 rad, is one
/// shaping leaves by rule (sharpest at a boundary corner, or within the zone).
///
/// [tee]: cov-junction-tee-equal-round
#[test]
fn a_round_with_a_sharp_tip_is_shaped_to_an_end() {
    let calls = super::calls_of(|name| name == "cov-junction-tee-equal-round");
    let call = calls.iter().find(|c| c.index == 3).unwrap();
    super::scx_built(call, |b, _, _, _| {
        let x = b.bounding_box().unwrap();
        let d = (x.max() - x.min()).length();
        // Each face left, its sharpest angle to 1e-4 rad.
        let left: [(f64, &[(_, f64)]); 2] = [(0.005, &[]), (0.02, &[])];
        for (share, left) in left {
            let spec = scx_tess::TessSpec::new(super::mm(share * d), b.resolution())
                .unwrap()
                .with_min_angle(0.2)
                .unwrap();
            let mut budget = Budget::new(1_000_000);
            let (m, stats) = scx_tess::plan(&b, &spec, &mut budget, &Stop::new()).unwrap();
            assert!(stats.unmeshed.is_empty(), "{stats:?}");
            assert_eq!(violations(&m), vec![]);
            let found: Vec<_> = stats
                .unshaped
                .iter()
                .map(|u| (u.face.index(), (u.angle * 1e4).round() / 1e4))
                .collect();
            assert_eq!(found, left, "{share}");
        }
    })
    .unwrap_or_else(|l| panic!("{}", l.why()));
}
