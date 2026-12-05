// Written for solidcorex. Apache-2.0.
//! The parts of a survey's pairs away from what is already found (`Candidates::leave_found`, row
//! PF693), and how flat a piece must be to be left out whole.

use std::sync::Mutex;

use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;

use super::super::Candidates;
use super::super::pieces::PiecePair;
use super::rim_curves::sheet;
use super::rims::{Patch, TOL, floor, frames, place, res};
use crate::SsiError;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

fn candidates<'s>(a: &'s Patch, b: &'s Patch) -> Candidates<'s> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    Candidates::new(&a.0, &a.1, &b.0, &b.1, ACC, res(), &mut budget, &stop).unwrap()
}

/// `z = y (y - 3)` over a floor, its line `y = 0` already found: no pair left comes near that
/// line, and every point of the other line, `y = 3`, is still in a pair.
#[test]
fn what_is_found_is_left_out_and_the_rest_stays() {
    for f in &frames() {
        let s = sheet(f, [0.0, 10.0], [0.0, 4.0], 0.0, &[0.0, -6.0, 4.0]);
        let fl = floor(f, [-1.0, 11.0], [-4.0, 6.0], 0.0);
        let line: Vec<_> = (0..=1000)
            .map(|i| place(f, [0.01 * f64::from(i), 0.0, 0.0]))
            .collect();
        let met = |r: &Extent3d| line.iter().any(|&p| r.contains_point(p, TOL));
        let near = |p: &PiecePair, _| met(&p.region());
        let mut left = candidates(&s, &fl);
        let before = left.pairs().to_vec();
        assert!(before.iter().any(|p| met(&p.region())));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        left.leave_found(&near, &mut budget, &stop).unwrap();
        assert!(!left.pairs().is_empty());
        assert!(left.pairs().iter().all(|p| !met(&p.region())));
        for i in 0..=100 {
            let uv = Point2::new(0.1 * f64::from(i), 3.0);
            let held = left
                .pairs()
                .iter()
                .any(|p| p.a.uv.contains_point(uv, 0.0) && p.b.uv.contains_point(uv, 0.0));
            assert!(held, "{uv:?}");
        }
        // Nothing found: nothing changes.
        let mut same = candidates(&s, &fl);
        same.leave_found(&|_, _| false, &mut budget, &stop).unwrap();
        assert_eq!(same.pairs(), before);
        // The budget and the stop end it.
        let out = candidates(&s, &fl).leave_found(&near, &mut Budget::new(1), &stop);
        assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
        stop.set();
        let out = candidates(&s, &fl).leave_found(&near, &mut budget, &stop);
        assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
    }
}

/// A trough `z = c y^2` over `y` in `-1..1` is left out whole just inside each limit and halved
/// just outside: its width across itself, as its control points bound it, against 1/15 of its
/// size at degree 2 and 1/40 at degree 3, and the turning of its normal against 40 and 20
/// degrees, which counts where the trough is long in `x`.
#[test]
fn the_limits_of_a_flat_piece() {
    let (square, long) = ([-1.0, 1.0], [-10.0, 10.0]);
    for (quadratic, x, limit) in [
        (true, square, 0.0850),
        (false, square, 0.0477),
        (true, long, 0.4195),
        (false, long, 0.1820),
    ] {
        let looked_at = |c: f64| {
            let values = if quadratic {
                vec![c, -c, c]
            } else {
                vec![c, -c / 3.0, -c / 3.0, c]
            };
            let f = &frames()[0];
            let s = sheet(f, x, [-1.0, 1.0], 0.0, &values);
            let fl = floor(f, [-12.0, 12.0], [-2.0, 2.0], 0.0);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut pairs = candidates(&s, &fl);
            assert_eq!(pairs.pairs().len(), 1);
            pairs.leave_found(&|_, _| true, &mut budget, &stop).unwrap();
            assert!(pairs.pairs().is_empty());
            budget.used()
        };
        assert_eq!(looked_at(0.97 * limit), 1, "{quadratic} {limit}");
        assert!(looked_at(1.03 * limit) > 1, "{quadratic} {limit}");
    }
}

/// A trough `z = 1000 y^2` over a floor, all of it near what is found: its pieces about the
/// bottom are still bent at a thousandth of its sides, where the pin's cache has its leaves
/// (row PF1053). They are cut no further, and dropped there, as flat pieces are.
#[test]
fn a_piece_is_cut_no_smaller_than_a_leaf_of_the_pin() {
    let f = &frames()[0];
    let c = 1000.0;
    let s = sheet(f, [-1.0, 1.0], [-1.0, 1.0], 0.0, &[c, -c, c]);
    let fl = floor(f, [-2.0, 2.0], [-2.0, 2.0], 0.0);
    let least = Mutex::new([f64::INFINITY; 2]);
    let met = |p: &PiecePair, _| {
        let mut l = least.lock().unwrap();
        *l = [l[0].min(p.a.uv.x_length()), l[1].min(p.a.uv.y_length())];
        true
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut pairs = candidates(&s, &fl);
    pairs.leave_found(&met, &mut budget, &stop).unwrap();
    assert!(pairs.pairs().is_empty());
    let [x, y] = *least.lock().unwrap();
    // A side of 2 is cut while at least 0.002, at 0.4846 of it.
    assert!(x >= 0.4846 * 0.002 && y >= 0.4846 * 0.002, "{x} {y}");
    assert!(y < 0.002, "{y}");
}
