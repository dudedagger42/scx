// Written for solidcorex. Apache-2.0.
//! The pin's `a_closed_edge_on_a_spline_that_runs_on_past_a_full_turn_is_the_turn_between_its_passes`
//! (#17808) at the passes it rests on.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::passes;

/// The rational quadratic circle of radius 2 about the origin from (2, 0), `quarters` quarter
/// turns long, one knot per quarter (the pin's `quarter_circle_spline`).
fn quarter_circle_spline(quarters: usize) -> Curve {
    let corners = [
        [2.0, 0.0],
        [2.0, 2.0],
        [0.0, 2.0],
        [-2.0, 2.0],
        [-2.0, 0.0],
        [-2.0, -2.0],
        [0.0, -2.0],
        [2.0, -2.0],
    ];
    let points: Vec<[f64; 3]> = (0..=2 * quarters)
        .map(|i| corners[i % 8])
        .map(|[x, y]| [x, y, 0.0])
        .collect();
    let weights = (0..points.len())
        .map(|i| {
            if i % 2 == 0 {
                1.0
            } else {
                std::f64::consts::FRAC_1_SQRT_2
            }
        })
        .collect();
    let mut knots = vec![0.0; 3];
    for k in 1..quarters {
        knots.extend([k as f64; 2]);
    }
    knots.extend([quarters as f64; 3]);
    let kv = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(kv, points, Some(weights)).unwrap(),
    ))
}

fn passes_of(curve: &Curve, p: [f64; 3]) -> Vec<f64> {
    let ParamDomain::Bounded(whole) = curve.domain() else {
        panic!("a bounded curve")
    };
    passes(
        curve,
        whole,
        Point3::from(p),
        1e-7,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .expect("settled")
}

/// Five quarters from (2, 0) pass (0, 2) at 1 and again at 5, the curve's end, and (2, 0) at
/// its start and at 4; three quarters pass (0, 2) once, nine quarters three times. A point
/// off the curve by more than the reach is passed nowhere.
#[test]
fn a_spline_past_a_full_turn_passes_a_point_on_it_once_a_turn() {
    let near = |got: &[f64], want: &[f64]| {
        got.len() == want.len() && got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9)
    };
    let five = quarter_circle_spline(5);
    let got = passes_of(&five, [0.0, 2.0, 0.0]);
    assert!(near(&got, &[1.0, 5.0]), "{got:?}");
    let got = passes_of(&five, [2.0, 0.0, 0.0]);
    assert!(near(&got, &[0.0, 4.0]), "{got:?}");
    let got = passes_of(&quarter_circle_spline(3), [0.0, 2.0, 0.0]);
    assert!(near(&got, &[1.0]), "{got:?}");
    let got = passes_of(&quarter_circle_spline(9), [0.0, 2.0, 0.0]);
    assert!(near(&got, &[1.0, 5.0, 9.0]), "{got:?}");
    assert!(passes_of(&five, [0.0, 2.0 + 1e-6, 0.0]).is_empty());
    assert!(passes_of(&five, [0.0, 0.0, 0.0]).is_empty());
}

/// A reach that is not a positive finite length settles nothing.
#[test]
fn passes_within_no_reach_are_not_settled() {
    let five = quarter_circle_spline(5);
    let ParamDomain::Bounded(whole) = five.domain() else {
        panic!("a bounded curve")
    };
    for reach in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let got = passes(
            &five,
            whole,
            Point3::new(0.0, 2.0, 0.0),
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got, None, "{reach}");
    }
}
