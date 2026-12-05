// Written for solidcorex. Apache-2.0.
//! The order-2 fill and its certificates (the pin's unit tests in `blend_setback.rs` and
//! `blend_setback/saddle.rs`).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use super::saddle::{clear_of_faces, clear_of_kept_face, past_plane, proved_side};
use super::{FacePlane, FillSide, HomNet, PlanarFill, Work, basis, planar_fill};
use crate::fill::FillError;

const TOLERANCE: f64 = 1e-9;

fn worked<T>(f: impl FnOnce(&mut Work<'_>) -> T) -> T {
    f(&mut Work {
        budget: &mut Budget::new(1_000_000),
        stop: &Stop::new(),
    })
}

/// A step's corner at the origin, rounded 2 with the order-2 section and ended at 3: the
/// material `y > 0` and (`z < 0` or `x < 0`). The x edge is convex (faces y = 0, z = 0), the y
/// edge concave (z = 0, x = 0), the z edge convex (x = 0, y = 0); y = 0 has a reflex angle.
fn step_corner() -> Vec<FillSide> {
    let side = |normal: [f64; 3], ends: [[f64; 3]; 2], edge: [f64; 3], toward: [f64; 3]| {
        let v = Vec3::from_array;
        let [a, b, e] = [v(ends[0]), v(ends[1]), v(edge)];
        let points = [a, (a + e) * 0.5, e, e, (e + b) * 0.5, b];
        let section = points
            .into_iter()
            .zip([1.0, 0.4, 0.1, 0.1, 0.4, 1.0])
            .map(|(p, w)| [p.x * w, p.y * w, p.z * w, w])
            .collect();
        FillSide {
            section,
            toward: v(toward),
            face: FacePlane {
                point: Point3::ORIGIN,
                normal: v(normal),
            },
        }
    };
    let (r, s) = (2.0, 3.0);
    vec![
        side(
            [0.0, -1.0, 0.0],
            [[s, 0.0, -r], [s, r, 0.0]],
            [s, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
        ),
        side(
            [0.0, 0.0, 1.0],
            [[r, s, 0.0], [0.0, s, r]],
            [0.0, s, 0.0],
            [0.0, -1.0, 0.0],
        ),
        side(
            [1.0, 0.0, 0.0],
            [[0.0, r, s], [-r, 0.0, s]],
            [0.0, 0.0, s],
            [0.0, 0.0, -1.0],
        ),
    ]
}

fn filled(sides: &[FillSide]) -> PlanarFill {
    worked(|w| planar_fill(sides, TOLERANCE, &mut |_, _| Ok(true), w)).unwrap()
}

/// The basis of degree 5 sums to one, its derivatives to none, and they are the differences of
/// close values.
#[test]
fn the_basis_has_its_derivatives() {
    let (t, h) = (0.3, 1e-5);
    let [value, first, second] = basis(5, t);
    let [low, high] = [basis(5, t - h), basis(5, t + h)];
    let sum = |v: &[f64]| v.iter().sum::<f64>();
    assert!((sum(&value) - 1.0).abs() < 1e-15);
    assert!(sum(&first).abs() < 1e-14 && sum(&second).abs() < 1e-13);
    for i in 0..6 {
        let (slope, turn) = (high[0][i] - low[0][i], high[1][i] - low[1][i]);
        assert!((first[i] - slope / (2.0 * h)).abs() < 1e-8);
        assert!((second[i] - turn / (2.0 * h)).abs() < 1e-8);
    }
}

/// The step's fill: of degree 6, as degree 5's net turns back (the pin's degree too), with the
/// pin's centre, and second-order contact where patches meet: along `u = 1` of a setback patch
/// and the interior part beside it the normal curvatures of both agree, as they do along the
/// spoke of two interior parts.
#[test]
fn the_step_is_filled_with_equal_curvature_across_its_inner_sides() {
    let sides = step_corner();
    let fill = filled(&sides);
    assert_eq!(fill.degree, 6);
    // the pin's centre of it
    let centre = [0.361530691987872, 0.768799693827133, 0.361530691987872];
    for (a, b) in fill.nets[3].pts[0].iter().zip(centre) {
        assert!((a - b).abs() < 1e-11, "{a} {b}");
    }
    assert_eq!(fill.nets.len(), 6);
    // the normal and the normal curvature along `d` of a patch at (u, v), by its own jets
    let bend = |net: &HomNet, u: f64, v: f64, d: Vec3| {
        let h = 1e-4;
        let (p, pu, pv) = net.first(u, v).unwrap();
        let n = pu.cross(pv).normalized().unwrap().as_vec();
        // d in the tangent plane as a pu + b pv
        let (uu, uv, vv) = (pu.dot(pu), pu.dot(pv), pv.dot(pv));
        let det = uu * vv - uv * uv;
        let (a, b) = (
            (d.dot(pu) * vv - d.dot(pv) * uv) / det,
            (d.dot(pv) * uu - d.dot(pu) * uv) / det,
        );
        let along = |t: f64| net.first(u + a * t, v + b * t).unwrap().0;
        let second = (along(h) - p) + (along(-h) - p);
        (n, second.dot(n) / (h * h))
    };
    for m in 0..3 {
        let (patch, part, next) = (
            &fill.nets[m],
            &fill.nets[3 + m],
            &fill.nets[3 + (m + 1) % 3],
        );
        for t in [0.1, 0.3, 0.45] {
            for (a, b) in [
                ((patch, 1.0, t), (part, 1.0, 1.0 - 2.0 * t)),
                ((patch, 1.0, 0.5 + t), (next, 2.0 * t, 1.0)),
                ((part, t, 0.0), (next, 0.0, t)),
            ] {
                let (p, pu, pv) = a.0.first(a.1, a.2).unwrap();
                let (q, _, _) = b.0.first(b.1, b.2).unwrap();
                assert!((p - q).length() < 1e-12, "{m} {t}");
                for d in [pu, pv, pu + pv] {
                    let d = d.normalized().unwrap().as_vec();
                    let ((na, ka), (nb, kb)) = (bend(a.0, a.1, a.2, d), bend(b.0, b.1, b.2, d));
                    let turned = na.dot(nb).signum();
                    assert!((na * turned - nb).length() < 1e-9, "{m} {t}");
                    assert!((ka * turned - kb).abs() < 1e-5, "{m} {t}: {ka} {kb}");
                }
            }
        }
    }
}

/// A fill needs three rounds at least, and rounds that meet their faces.
#[test]
fn rounds_off_their_faces_are_not_filled() {
    let mut sides = step_corner();
    let run = |s: &[FillSide]| worked(|w| planar_fill(s, TOLERANCE, &mut |_, _| Ok(true), w));
    assert!(run(&sides[..2]).is_err());
    sides[0].section[1][1] += 1e-3;
    assert!(run(&sides).is_err());
}

/// Where no degree has the shape asked, the least that builds is taken, marked unshaped (the
/// pin's certificate as a degree preference, #13775); where a later one has it, that one; the
/// budget and the stop end the search.
#[test]
fn the_shape_the_budget_and_the_stop_end_the_search() {
    let sides = step_corner();
    let least = filled(&sides);
    assert!(least.shaped);
    let mut asked = 0;
    let mut none = |_: &[HomNet], _: &mut Work<'_>| {
        asked += 1;
        Ok(false)
    };
    let found = worked(|w| planar_fill(&sides, TOLERANCE, &mut none, w)).unwrap();
    assert_eq!(
        asked,
        9 - least.degree + 1,
        "every degree from the least is asked"
    );
    assert!(!found.shaped);
    assert_eq!((found.degree, &found.nets), (least.degree, &least.nets));
    let mut asked = 0;
    let mut second = |_: &[HomNet], _: &mut Work<'_>| {
        asked += 1;
        Ok(asked == 2)
    };
    let found = worked(|w| planar_fill(&sides, TOLERANCE, &mut second, w)).unwrap();
    assert!(found.shaped);
    assert!(
        found.degree > least.degree,
        "{} {}",
        found.degree,
        least.degree
    );
    let (stop, set) = (Stop::new(), Stop::new());
    set.set();
    for (budget, stop) in [(0, &stop), (100, &set)] {
        let mut budget = Budget::new(budget);
        let mut work = Work {
            budget: &mut budget,
            stop,
        };
        let out = planar_fill(&sides, TOLERANCE, &mut |_, _| Ok(true), &mut work);
        assert!(matches!(out, Err(FillError::Patch(_))));
    }
}

/// The step's fill is proved off the kept parts of its two faces between a convex and a concave
/// round (z = 0 and x = 0); with an interior part carried over the kept part of z = 0 it is not.
#[test]
fn kept_face_accepts_the_step_and_rejects_a_fill_reaching_the_face() {
    let sides = step_corner();
    let fill = filled(&sides);
    let clear = |nets: &[HomNet], m: usize| {
        let face = sides[m].face;
        worked(|w| clear_of_kept_face(nets, m, face, Point3::ORIGIN, TOLERANCE, w)).unwrap()
    };
    assert!(clear(&fill.nets, 1) && clear(&fill.nets, 2));
    let all = |nets: &[HomNet]| {
        worked(|w| clear_of_faces(&sides, nets, Point3::ORIGIN, TOLERANCE, w)).unwrap()
    };
    assert!(all(&fill.nets));
    // part 1 carried 4 along x and y, past both rails of z = 0, x = 2 and y = 2
    let mut pulled = fill.nets.clone();
    for h in &mut pulled[4].pts {
        h[0] += 4.0 * h[3];
        h[1] += 4.0 * h[3];
    }
    assert!(!clear(&pulled, 1));
    assert!(!all(&pulled));
}

/// The step's patches face one way against their rounds' outward normals; a patch has no side
/// of a direction in its own tangent plane.
#[test]
fn normal_side_of_the_step_fill() {
    let sides = step_corner();
    let fill = filled(&sides);
    let side = |net: &HomNet, d: Vec3| worked(|w| proved_side(net, d, w)).unwrap();
    let normal = |m: usize| sides[m % 3].face.normal;
    let corner = normal(0) + normal(1) + normal(2);
    for (i, net) in fill.nets.iter().enumerate() {
        let d = if i < 3 {
            normal(i) + normal(i + 1)
        } else {
            corner
        };
        let d = d.normalized().unwrap().as_vec();
        let proved = side(net, d);
        assert!(
            proved.is_some() && proved == side(&fill.nets[3], corner),
            "{i}"
        );
    }
    assert_eq!(side(&fill.nets[0], normal(0).cross(normal(1))), None);
}

/// A quarter of a unit cylinder past a plane through its axis, at 45 degrees to its ends: its
/// net's middle points reach sqrt(2) and the surface 1, the bound the first where the tolerance
/// takes it and the second where it does not.
#[test]
fn a_patch_past_a_plane_is_bounded_on_itself_where_its_net_passes_the_tolerance() {
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [[1.0, 0.0, 1.0], [1.0, 1.0, r], [0.0, 1.0, 1.0]];
    let point = |[x, y, w]: [f64; 3], z: f64| [x * w, y * w, z * w, w];
    let net = HomNet {
        p: 2,
        q: 1,
        pts: arc
            .into_iter()
            .flat_map(|a| [point(a, 0.0), point(a, 1.0)])
            .collect(),
    };
    let face = FacePlane {
        point: Point3::ORIGIN,
        normal: Vec3::new(r, r, 0.0),
    };
    let past = |out: f64, t: f64| worked(|w| past_plane(&net, face, out, t, w)).unwrap();
    let root = core::f64::consts::SQRT_2;
    assert!((past(1.0, 2.0) - root).abs() < 1e-15);
    let bound = past(1.0, 1.001);
    assert!((1.0..=1.001).contains(&bound), "{bound}");
    let bound = past(1.0, 0.9);
    assert!((1.0..root).contains(&bound), "{bound}");
    assert!((past(-1.0, 0.0) + r).abs() < 1e-15);
    // the halving looks at the stop; the net's bound needs none
    let stop = Stop::new();
    stop.set();
    let stopped = |t: f64| {
        let mut budget = Budget::new(1000);
        let mut work = Work {
            budget: &mut budget,
            stop: &stop,
        };
        past_plane(&net, face, 1.0, t, &mut work)
    };
    assert!(matches!(stopped(0.9), Err(FillError::Patch(_))));
    assert!(stopped(2.0).is_ok());
}

/// The fill's sheet: six faces about the centre, its 3 sections and 6 spring halves free, each
/// side's edges end to end along the hole.
#[test]
fn the_sheet_is_bounded_by_the_hole() {
    let fill = filled(&step_corner());
    let sheet = super::sheet(&fill.surfaces, scx_brep::Document::default(), None).unwrap();
    let body = &sheet.body;
    assert_eq!(sheet.faces.len(), 6);
    assert_eq!((body.faces().len(), body.edges().len()), (6, 18));
    assert_eq!(body.vertices().len(), 13);
    let free = body.edges().filter(|e| e.uses().count() == 1);
    let mut free: Vec<_> = free.map(scx_brep::Edge::id).collect();
    let mut rims: Vec<_> = sheet.rims.iter().flatten().copied().collect();
    let ends = |e| body.edge(e).unwrap().ends();
    for (i, &e) in rims.iter().enumerate() {
        let next = ends(rims[(i + 1) % rims.len()]);
        assert!(ends(e).iter().any(|v| next.contains(v)), "{i}");
    }
    free.sort();
    rims.sort();
    assert_eq!(free, rims);
}
