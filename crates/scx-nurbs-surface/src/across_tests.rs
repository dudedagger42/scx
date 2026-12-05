// Written for solidcorex. Apache-2.0.
//! Tests of [`NurbsSurface::length_across_side`], ported from the pin's `surface/side.rs`
//! (`a_pole_is_a_point_and_the_equator_its_chord`,
//! `a_half_circle_is_enclosed_between_its_chord_and_its_hull`,
//! `across_a_cylinder_round_and_along_its_axis`, `a_coarser_ask_gives_a_wider_enclosure`,
//! `a_box_past_the_knots_is_refused_not_clamped`,
//! `the_rounding_scales_with_the_part_not_its_square`), on the cylinder's and the conic's
//! NURBS nets written out (the pin built them from its analytic kinds).

#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_num::extent2d::Extent2d;
use scx_nurbs::KnotVector;

use crate::across::{Across, AcrossError, SideDiameter};
use crate::{Boundary, Net, NurbsSurface};

fn kv(degree: usize, knots: &[f64]) -> KnotVector {
    KnotVector::new(degree, knots.to_vec()).unwrap()
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A cylinder of radius `r` about z through (1, 2, 3), `quarters` quarter turns from the x
/// axis (u, one unit a quarter, its joints of multiplicity 2) by `h` along z (v).
fn cylinder(r: f64, quarters: usize, h: f64) -> NurbsSurface<3> {
    let corner = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, [x, y]) in corner.iter().take(2 * quarters + 1).enumerate() {
        for z in [0.0, h] {
            points.push([1.0 + r * x, 2.0 + r * y, 3.0 + z]);
            weights.push(if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 });
        }
    }
    let mut knots = vec![0.0; 3];
    for q in 1..quarters {
        knots.extend([q as f64; 2]);
    }
    knots.extend([quarters as f64; 3]);
    let rows = 2 * quarters + 1;
    NurbsSurface::new(
        kv(2, &knots),
        kv(1, &[0.0, 0.0, h, h]),
        Net::new(rows, 2, points).unwrap(),
        Some(Net::new(rows, 2, weights).unwrap()),
    )
    .unwrap()
}

fn holds(b: &Across, x: f64) {
    assert!(b.lower <= x && x <= b.upper, "{b:?} does not hold {x}");
}

#[test]
fn across_a_cylinder_round_and_along_its_axis() {
    let s = cylinder(2.0, 2, 5.0);
    let dom = boxed(0.0, 0.0, 1.0, 3.0);
    // round: from a quarter turn to a half, a quarter of radius 2, past the joint
    let b = s.length_across_side(&dom, Boundary::UMax, 1e-8).unwrap();
    holds(&b, PI);
    assert!(b.converged);
    assert!(b.upper - b.lower < 1e-6, "{b:?}");
    // the same quarter from the far box, measured toward the low end
    let far = boxed(1.0, 0.0, 2.0, 3.0);
    let b = s.length_across_side(&far, Boundary::UMin, 1e-8).unwrap();
    holds(&b, PI);
    assert!(b.upper - b.lower < 1e-6, "{b:?}");
    // along: from height 3 to 5
    let b = s.length_across_side(&dom, Boundary::VMax, 1e-10).unwrap();
    holds(&b, 2.0);
    assert!(b.upper - b.lower < 1e-10, "{b:?}");
    // the low height side is the domain's own end: nothing across
    let b = s.length_across_side(&dom, Boundary::VMin, 1e-10).unwrap();
    assert_eq!((b.lower, b.upper), (0.0, 0.0));
}

#[test]
fn a_coarser_ask_gives_a_wider_enclosure() {
    let s = cylinder(1.0, 3, 1.0);
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let fine = s.length_across_side(&dom, Boundary::UMax, 1e-8).unwrap();
    let coarse = s.length_across_side(&dom, Boundary::UMax, 1e-4).unwrap();
    holds(&fine, PI);
    holds(&coarse, PI);
    assert!(coarse.upper - coarse.lower > fine.upper - fine.lower);
    for rel in [0.0, 1.0, f64::NAN] {
        assert!(matches!(
            s.length_across_side(&dom, Boundary::UMax, rel),
            Err(AcrossError::Rel { .. })
        ));
    }
}

#[test]
fn a_box_past_the_knots_is_refused_not_clamped() {
    let s = cylinder(2.0, 1, 3.0);
    let past = boxed(0.0, 0.0, 1.0 + 1e-7, 3.0);
    assert_eq!(
        s.length_across_side(&past, Boundary::UMax, 1e-8),
        Err(AcrossError::Outside { at: 1.0 + 1e-7 })
    );
    // the side's own line is what is read: a box past the domain along the side is measured
    let wide = boxed(0.0, 0.0, 0.5, 3.0 + 1e-7);
    assert!(s.length_across_side(&wide, Boundary::UMax, 1e-8).is_ok());
}

/// A rational quadratic `(0, 0)`, `(1, 1)`, `(2, 0)` with the middle weight `w`, swept 1
/// along z, all scaled by `scale`.
fn conic(w: f64, scale: f64) -> NurbsSurface<3> {
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (p, wt) in [([0.0, 0.0], 1.0), ([1.0, 1.0], w), ([2.0, 0.0], 1.0)] {
        for z in [0.0, 1.0] {
            points.push([p[0] * scale, p[1] * scale, z * scale]);
            weights.push(wt);
        }
    }
    NurbsSurface::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap()
}

/// The length's rounding grows with the part's size, not its square, nor with the square of
/// the weight ratio: the same conic at 1000 times the size rounds 1000 times as much, and its
/// enclosure is the small one's scaled.
#[test]
fn the_rounding_scales_with_the_part_not_its_square() {
    let dom = boxed(0.0, 0.0, 0.25, 1.0);
    for w in [1.0, 10.0, 100.0] {
        let small = conic(w, 1.0)
            .length_across_side(&dom, Boundary::UMax, 1e-9)
            .unwrap();
        let large = conic(w, 1000.0)
            .length_across_side(&dom, Boundary::UMax, 1e-9)
            .unwrap();
        assert!(
            large.rounding <= 1001.0 * small.rounding,
            "w {w}: {} at 1000 against {} at 1",
            large.rounding,
            small.rounding
        );
        // relative to the length, at part scale
        assert!(small.rounding <= 1e-7 * small.lower, "w {w}: {small:?}");
        let (a, b) = (small, large);
        assert!(
            b.lower <= 1000.0 * a.upper && 1000.0 * a.lower <= b.upper,
            "w {w}: {a:?} {b:?}"
        );
    }
}

/// Not in the pin: a polynomial row measured far from the origin rounds as near it (the net
/// is differenced about a column; the pin measured its `2e-12 L` to `7e-12 L` at 170 from
/// the origin), and a straight row's enclosure is its length up to rounding.
#[test]
fn a_straight_row_far_away_rounds_as_near_the_origin() {
    let row = |off: f64| {
        let points = (0..4)
            .flat_map(|i| {
                [
                    [off + f64::from(i), off, off],
                    [off + f64::from(i), off + 1.0, off],
                ]
            })
            .collect();
        NurbsSurface::new(
            kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
            kv(1, &[0.0, 0.0, 1.0, 1.0]),
            Net::new(4, 2, points).unwrap(),
            None,
        )
        .unwrap()
    };
    let dom = boxed(0.0, 0.0, 0.5, 1.0);
    let near = row(0.0)
        .length_across_side(&dom, Boundary::UMax, 1e-9)
        .unwrap();
    let far = row(1e6)
        .length_across_side(&dom, Boundary::UMax, 1e-9)
        .unwrap();
    holds(&near, 1.5);
    holds(&far, 1.5);
    assert!(
        far.rounding <= 4.0 * near.rounding.max(1e-15),
        "{near:?} {far:?}"
    );
    assert!(far.upper - far.lower < 1e-10, "{far:?}");
    // the resolution is the stored net's own, the part's size
    assert!(far.resolution > 1e3 * near.resolution, "{near:?} {far:?}");
}

/// A sphere patch of radius `r` about (0.5, 1, -2): `lon` quarter turns of longitude (u, one
/// unit a quarter) by latitude 0 to `lat` radians (v, one arc of at most a quarter turn).
fn sphere(r: f64, lon: usize, lat: f64) -> NurbsSurface<3> {
    let corner = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
    let half = 0.5 * lat;
    // the latitude arc: (radius in the plane, height), weights 1, cos(lat / 2), 1
    let (s, c) = (scx_num::fmath::sin(lat), scx_num::fmath::cos(lat));
    let t = scx_num::fmath::tan(half);
    let profile = [
        ([r, 0.0], 1.0),
        ([r, r * t], scx_num::fmath::cos(half)),
        ([r * c, r * s], 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, [x, y]) in corner.iter().take(2 * lon + 1).enumerate() {
        let wu = if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
        for ([rho, z], wv) in profile {
            points.push([0.5 + x * rho, 1.0 + y * rho, -2.0 + z]);
            weights.push(wu * wv);
        }
    }
    let mut knots = vec![0.0; 3];
    for q in 1..lon {
        knots.extend([q as f64; 2]);
    }
    knots.extend([lon as f64; 3]);
    let rows = 2 * lon + 1;
    NurbsSurface::new(
        kv(2, &knots),
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        Net::new(rows, 3, points).unwrap(),
        Some(Net::new(rows, 3, weights).unwrap()),
    )
    .unwrap()
}

fn all_sides(s: &NurbsSurface<3>) -> Vec<SideDiameter> {
    let dom = s.domain();
    Boundary::ALL
        .iter()
        .map(|&side| s.side_diameter(&dom, side).unwrap())
        .collect()
}

#[test]
fn a_pole_is_a_point_and_the_equator_its_chord() {
    let d = all_sides(&sphere(2.0, 1, PI / 2.0));
    // one side is the pole: proved a point at rounding level
    assert_eq!(d.iter().filter(|b| b.upper < 1e-10).count(), 1, "{d:?}");
    // the equator's quarter: its chord r sqrt2, which is its hull's diameter too
    let eq = d
        .iter()
        .filter(|b| (0.5 * (b.lower + b.upper) - 2.0 * core::f64::consts::SQRT_2).abs() < 1e-9)
        .count();
    assert!(eq >= 1, "{d:?}");
    for b in &d {
        assert!(b.upper - b.lower < 1e-10, "{b:?}");
    }
}

#[test]
fn a_half_circle_is_enclosed_between_its_chord_and_its_hull() {
    // the equator over a half turn: diameter 2r; the hull of its two quarter arcs is sqrt5 r
    // across
    let d = all_sides(&sphere(1.5, 2, PI / 4.0));
    let b = d.iter().find(|b| (b.lower - 3.0).abs() < 1e-9).unwrap();
    assert!(b.lower <= 3.0 && 3.0 <= b.upper, "{b:?}");
    assert!((b.upper - 1.5 * 5f64.sqrt()).abs() < 1e-9, "{b:?}");
}

#[test]
fn a_side_past_the_knots_has_no_diameter() {
    let s = cylinder(2.0, 1, 3.0);
    let past = boxed(0.0, 0.0, 1.0 + 1e-7, 3.0);
    assert!(matches!(
        s.side_diameter(&past, Boundary::UMax),
        Err(AcrossError::Outside { .. })
    ));
    assert!(matches!(
        s.side_diameter(&past, Boundary::VMin),
        Err(AcrossError::Outside { .. })
    ));
    assert!(s.side_diameter(&s.domain(), Boundary::UMax).is_ok());
}
