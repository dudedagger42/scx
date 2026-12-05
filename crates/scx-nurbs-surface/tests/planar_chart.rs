// Written for solidcorex. Apache-2.0.
//! Tests for [`PlanarTensor`] and [`rectangular_trim`] (the pin's `eval::planar_tensor` tests
//! ported): the parameter box and its refusals, a flat tensor's frame and a rational curve's
//! exact parameter curve in its own parameter, a hull off the plane refused, and a trim along
//! the four sides of a rectangle.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::planar_chart::{PlanarTensor, rectangular_trim};
use scx_nurbs_surface::{Net, NurbsSurface};

fn line_knots() -> KnotVector {
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
}

fn segment(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
    NurbsCurve::new(line_knots(), vec![a, b], None).unwrap()
}

/// The pin's bilinear tensor at `z = 4` with its last corner at height `z`.
fn tensor(z: f64) -> NurbsSurface<3> {
    let points = vec![
        [2.0, 3.0, 4.0],
        [2.0, 5.0, 4.0],
        [4.0, 3.0, 4.0],
        [4.0, 5.0, z],
    ];
    NurbsSurface::new(
        line_knots(),
        line_knots(),
        Net::new(2, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

#[test]
fn parameter_box_of_controls_and_its_refusals() {
    // The pin refuses a control that is not finite and a rational one that overflows when
    // divided by its weight: neither makes a curve here.
    for point in [
        [f64::NAN, f64::NAN],
        [f64::INFINITY, 0.0],
        [0.0, f64::NEG_INFINITY],
    ] {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        assert!(NurbsCurve::new(knots, vec![[0.0, 0.0], [1.0, 1.0], point], None).is_err());
    }
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let overflow = NurbsCurve::from_homogeneous(
        knots,
        vec![[0.0, 0.0], [1.0, 1.0], [f64::MAX, 0.0]],
        vec![1.0, 1.0, f64::MIN_POSITIVE],
    );
    assert!(overflow.is_err());

    let diagonal = segment([0.0, 0.0], [1.0, 2.0]);
    assert_eq!(
        PlanarTensor::parameter_box([&diagonal]),
        Some([[0.0, 1.0], [0.0, 2.0]])
    );
    // no room on an axis, and no curves at all
    let flat = segment([0.0, 1.0], [3.0, 1.0]);
    assert_eq!(PlanarTensor::parameter_box([&flat]), None);
    assert_eq!(PlanarTensor::parameter_box([]), None);
}

#[test]
fn flat_tensor_projects_rational_controls_in_the_original_parameter() {
    let plane = PlanarTensor::of(&tensor(4.0), [[0.0, 1.0]; 2]).unwrap();
    assert_eq!(plane.origin.to_array(), [3.0, 4.0, 4.0]);
    let curve = NurbsCurve::from_homogeneous(
        line_knots(),
        vec![[2.0, 3.0, 4.0], [8.0, 10.0, 8.0]],
        vec![1.0, 2.0],
    )
    .unwrap();
    let chart = plane.parameter_curve(&curve).unwrap();
    assert_eq!(chart.weights(), Some(&[1.0, 2.0][..]));
    assert_eq!(chart.point(0.0, Approach::Above).unwrap(), [-1.0, -1.0]);
    assert_eq!(chart.point(1.0, Approach::Below).unwrap(), [1.0, 1.0]);
    // in between, the chart point is the curve point's coordinates in the frame
    for t in [0.25, 0.5, 0.8] {
        let p = curve.point(t, Approach::Above).unwrap();
        let q = chart.point(t, Approach::Above).unwrap();
        assert!((q[0] - (p[0] - 3.0)).abs() < 1e-15 && (q[1] - (p[1] - 4.0)).abs() < 1e-15);
    }
    // a polynomial curve keeps no weights
    let polynomial = NurbsCurve::new(line_knots(), vec![[2.0, 3.0, 4.0], [4.0, 5.0, 4.0]], None);
    let chart = plane.parameter_curve(&polynomial.unwrap()).unwrap();
    assert_eq!(chart.weights(), None);
    assert_eq!(chart.points(), &[[-1.0, -1.0], [1.0, 1.0]]);

    // a corner a thousandth off the plane is not planar
    assert!(PlanarTensor::of(&tensor(4.001), [[0.0, 1.0]; 2]).is_none());
}

#[test]
fn rectangular_trim_needs_all_four_sides() {
    let span = [[0.0, 2.0], [0.0, 1.0]];
    let sides = [
        segment([0.0, 0.0], [2.0, 0.0]),
        segment([2.0, 0.0], [2.0, 1.0]),
        segment([2.0, 1.0], [0.0, 1.0]),
        segment([0.0, 1.0], [0.0, 0.0]),
    ];
    assert!(rectangular_trim(&sides, span));
    // within a millionth of the span of a side is on it
    let mut near = sides.clone();
    near[1] = segment([2.0 + 1e-7, 0.0], [2.0 - 1e-7, 1.0]);
    assert!(rectangular_trim(&near, span));
    // a side missing, a curve across the inside, and a side run past its corner
    assert!(!rectangular_trim(&sides[..3], span));
    let mut across = sides.to_vec();
    across.push(segment([0.0, 0.0], [2.0, 1.0]));
    assert!(!rectangular_trim(&across, span));
    let mut past = sides.clone();
    past[0] = segment([0.0, 0.0], [2.5, 0.0]);
    assert!(!rectangular_trim(&past, span));
    // a rational side counts by its points
    let rational =
        NurbsCurve::from_homogeneous(line_knots(), vec![[0.0, 1.0], [0.0, 0.0]], vec![1.0, 3.0])
            .unwrap();
    let mut weighted = sides.clone();
    weighted[3] = rational;
    assert!(rectangular_trim(&weighted, span));
}
