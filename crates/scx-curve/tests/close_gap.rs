// Written for solidcorex. Apache-2.0.
//! [`close_gap`], the pin's `BSplineCurve::trim_gap` (`b_spline_curve::p3` tests): curves
//! that already meet, a gap too large, and a gap closed where the continued curves cross.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_curve::{GapClosed, GapFix, close_gap};
use scx_num::budget::{Budget, Stop};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(kv, vec![a, b], None).unwrap()
}

fn close(a: &NurbsCurve<3>, b: &NurbsCurve<3>, fix: GapFix, d_min: f64) -> GapClosed {
    close_gap(a, b, fix, d_min, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The pin's `trim_gap_early_exits`: curves that meet need nothing, and a gap past `d_min`
/// is left.
#[test]
fn trim_gap_early_exits() {
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
    assert_eq!(close(&a, &b, GapFix::Both, 0.1), GapClosed::NoGap);
    let c = line([3.0, 0.0, 0.0], [4.0, 1.0, 0.0]);
    assert_eq!(close(&a, &c, GapFix::Both, 0.1), GapClosed::TooLarge);
}

/// Two lines whose ends stop short of their corner: continued, they cross at the corner,
/// and both ends move there.
#[test]
fn a_gap_short_of_a_corner_closes_at_the_corner() {
    let a = line([0.0; 3], [0.99, 0.0, 0.0]);
    let b = line([1.0, 0.01, 0.0], [1.0, 1.0, 0.0]);
    let GapClosed::Closed {
        curves,
        end,
        owed: None,
    } = close(&a, &b, GapFix::Both, 0.1)
    else {
        panic!()
    };
    for (x, y) in end.iter().zip([1.0, 0.0, 0.0]) {
        assert!((x - y).abs() < 1e-12, "{end:?}");
    }
    assert_eq!(curves[0].points()[1], end);
    assert_eq!(curves[1].points()[0], end);
    // the far ends stay
    assert_eq!(curves[0].points()[0], [0.0; 3]);
    assert_eq!(curves[1].points()[1], [1.0, 1.0, 0.0]);
    // to one curve's end, the other moves
    let GapClosed::Closed {
        curves,
        end,
        owed: None,
    } = close(&a, &b, GapFix::ToThis, 0.1)
    else {
        panic!()
    };
    assert_eq!(end, [0.99, 0.0, 0.0]);
    assert_eq!(curves[0], a);
    assert_eq!(
        curves[1].point(0.0, Approach::Above).unwrap(),
        [0.99, 0.0, 0.0]
    );
}

/// Parallel lines a small gap apart do not meet when continued: the gap is left.
#[test]
fn parallel_ends_are_apart() {
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([1.0, 0.01, 0.0], [2.0, 0.01, 0.0]);
    assert_eq!(close(&a, &b, GapFix::Both, 0.1), GapClosed::Apart);
}

/// Collinear lines a small gap apart overlap when continued: the gap closes on the overlap,
/// and the overlap is proved, so nothing is owed (row PF1082).
#[test]
fn collinear_ends_close_on_a_proved_overlap() {
    let a = line([0.0; 3], [0.99, 0.0, 0.0]);
    let b = line([1.0, 0.0, 0.0], [2.0, 0.0, 0.0]);
    let GapClosed::Closed { curves, owed, .. } = close(&a, &b, GapFix::ToThis, 0.1) else {
        panic!()
    };
    assert_eq!(owed, None);
    assert_eq!(curves[0], a);
    assert_eq!(
        curves[1].point(0.0, Approach::Above).unwrap(),
        [0.99, 0.0, 0.0]
    );
}
