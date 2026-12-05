// Written for solidcorex. Apache-2.0.
//! The pin's `srf_deviation` tests, on the patch form (knots that differ both ways) as well as
//! on paired lines, and rational surfaces.

use super::*;

type S = NurbsSurface<3>;

fn clamped_uniform(n: usize, p: usize) -> Vec<f64> {
    let inner = n - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..inner).map(|j| j as f64 / inner as f64));
    k.extend(vec![1.0; p + 1]);
    k
}

/// A bicubic on a 5 x 4 net over [0, 1]², a gentle hill (the pin's).
fn hill_points() -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..4_u32 {
            let (x, y) = (f64::from(i) * 2.0, f64::from(j) * 3.0);
            let z = f64::from((i * j) % 3) - 0.5 * f64::from(j);
            pts.push([x, y, z]);
        }
    }
    pts
}

fn surface(points: Vec<[f64; 3]>, weights: Option<Vec<f64>>, u_end: f64) -> S {
    let u: Vec<f64> = clamped_uniform(5, 3).iter().map(|t| t * u_end).collect();
    let u = KnotVector::new(3, u).unwrap();
    let v = KnotVector::new(3, clamped_uniform(4, 3)).unwrap();
    let w = weights.map(|w| Net::new(5, 4, w).unwrap());
    NurbsSurface::new(u, v, Net::new(5, 4, points).unwrap(), w).unwrap()
}

fn hill() -> S {
    surface(hill_points(), None, 1.0)
}

/// `s` with knots inserted along u and its degree raised along v: knots that differ both ways
/// from `s`'s, so the patch form is taken.
fn refined(s: &S) -> S {
    s.insert_knot(ParamAxis::U, 0.3, 1)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.7, 2)
        .unwrap()
        .elevate(ParamAxis::V, 2)
        .unwrap()
}

/// The largest sampled distance over a 41 x 41 grid.
fn sampled(a: &S, b: &S) -> f64 {
    let mut most = 0.0_f64;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let p = a.point(uv, [Approach::Below; 2]).unwrap();
            let q = b.point(uv, [Approach::Below; 2]).unwrap();
            let d = p
                .iter()
                .zip(q)
                .map(|(x, y)| (x - y) * (x - y))
                .sum::<f64>()
                .sqrt();
            most = most.max(d);
        }
    }
    most
}

#[test]
fn a_surface_is_no_distance_from_itself_or_its_refinements() {
    let s = hill();
    assert!(s.distance(&s).unwrap() < 1e-12);
    let more = s.insert_knot(ParamAxis::U, 0.3, 1).unwrap();
    let higher = s.elevate(ParamAxis::V, 2).unwrap();
    let both = refined(&s);
    for other in [&more, &higher, &both] {
        let d = s.distance(other).unwrap();
        assert!(d < 1e-12, "{d}");
        let d = other.distance(&s).unwrap();
        assert!(d < 1e-12, "{d}");
    }
}

#[test]
fn a_moved_control_point_is_bounded_by_its_move_and_holds_every_sampled_gap() {
    let s = hill();
    let mut pts = hill_points();
    pts[2 * 4 + 1][2] += 1.0;
    let m = surface(pts, None, 1.0);
    // paired lines, then the patch form against a refinement of the moved surface
    for other in [m.clone(), refined(&m)] {
        let d = s.distance(&other).unwrap();
        assert!(d <= 1.0 + 1e-12, "{d}");
        let seen = sampled(&s, &other);
        assert!(seen <= d, "{seen} past {d}");
        assert!(seen > 0.1, "{seen}");
    }
}

#[test]
fn the_bound_follows_the_surfaces_size_not_their_place() {
    let far_points: Vec<[f64; 3]> = hill_points()
        .into_iter()
        .map(|[x, y, z]| [x + 1e9, y, z])
        .collect();
    let far = surface(far_points, None, 1.0);
    let d = far.distance(&far).unwrap();
    assert!(d < 1e-9, "{d}");
    // a refinement rounds at the place's magnitude, and the bound is of that rounding's size,
    // not the place's (a sampled gap there is the evaluation's own rounding, not a truth)
    let r = refined(&far);
    let d = far.distance(&r).unwrap();
    assert!(d < 1e-5, "{d}");
}

#[test]
fn rational_surfaces_are_bounded_through_their_homogeneous_forms() {
    let s = hill();
    let unit = surface(hill_points(), Some(vec![1.0; 20]), 1.0);
    let d = s.distance(&refined(&unit)).unwrap();
    assert!(d < 1e-12, "{d}");
    let mut w = vec![1.0; 20];
    w[2 * 4 + 1] = 2.0;
    let heavy = surface(hill_points(), Some(w), 1.0);
    let other = refined(&heavy);
    let d = s.distance(&other).unwrap();
    let seen = sampled(&s, &other);
    assert!(seen > 0.1 && seen <= d, "{seen} against {d}");
    let d = other.distance(&s).unwrap();
    assert!(seen <= d, "{seen} against {d}");
}

#[test]
fn surfaces_on_different_domains_are_refused_by_direction() {
    let s = hill();
    let wide = surface(hill_points(), None, 2.0);
    let e = s.distance(&wide).unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Deviation {
                axis: ParamAxis::U,
                cause: DeviationError::Domains { .. }
            }
        ),
        "{e:?}"
    );
}
