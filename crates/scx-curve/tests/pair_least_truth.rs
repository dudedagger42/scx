// Written for solidcorex. Apache-2.0.
//! The least signed offset of two curves along a direction and the least angle turning one
//! about a pivot onto the other (research 88, curve port slice 18), against closed forms. The
//! pin has no unit tests of `global_curve_solve`'s `Signed3dDirectedMinimize` or
//! `SignedPivotMinimize`; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_6, TAU};

use scx_curve::{Circle, Curve, Line, PairLeast, PairValue, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

const TOL: f64 = 1e-7;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// A circle about `c` in the plane `y = c.y`.
fn upright_circle(c: Point3, r: f64) -> Curve {
    let xz = Frame::new(c, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Curve::Circle(Circle::new(xz, Length::from_mm(r), Sense::Forward).unwrap())
}

fn least(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d, l: PairLeast) -> Vec<PairValue> {
    a.pair_least(
        ia,
        b,
        ib,
        l,
        TOL,
        None,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
}

fn close(p: Point3, q: Point3) -> bool {
    (p - q).length() < 1e-6
}

#[test]
fn crossing_segments_are_lined_up_once() {
    // seen along z the segments cross over (1, 0): the other is 3 above, or 3 below seen
    // the other way
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 3.0));
    for (dir, want) in [(1.0, 3.0), (-2.0, -3.0)] {
        let r = least(
            &a,
            ext(0.0, 1.0),
            &b,
            ext(0.0, 1.0),
            PairLeast::Along {
                along: Vec3::new(0.0, 0.0, dir),
            },
        );
        assert_eq!(r.len(), 1, "{r:?}");
        assert!((r[0].value - want).abs() <= TOL, "{r:?}");
        assert!(close(r[0].points[0], p(1.0, 0.0, 0.0)), "{r:?}");
    }
}

#[test]
fn a_circle_upright_over_a_line_in_its_plane() {
    // coplanar with the direction: the lined-up pairs are a line of pairs (the pin's
    // coplanar fallback); the least offset upwards is to the circle's bottom, downwards
    // (negative) to its top
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let c = upright_circle(p(2.0, 0.0, 3.0), 1.0);
    let up = least(
        &a,
        ext(0.0, 1.0),
        &c,
        ext(0.0, TAU),
        PairLeast::Along {
            along: Vec3::new(0.0, 0.0, 1.0),
        },
    );
    assert_eq!(up.len(), 1, "{up:?}");
    assert!((up[0].value - 2.0).abs() <= 2.0 * TOL, "{up:?}");
    assert!((up[0].points[1].z - 2.0).abs() < 1e-3, "{up:?}");
    let down = least(
        &a,
        ext(0.0, 1.0),
        &c,
        ext(0.0, TAU),
        PairLeast::Along {
            along: Vec3::new(0.0, 0.0, -1.0),
        },
    );
    assert_eq!(down.len(), 1, "{down:?}");
    assert!((down[0].value + 4.0).abs() <= 2.0 * TOL, "{down:?}");
}

#[test]
fn two_equally_near_crossings_are_both_answers() {
    // a level circle 3 above the line, seen along z, crosses it at x = 1 and x = 3
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let xy = Frame::new(
        p(2.0, 0.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(xy, Length::from_mm(1.0), Sense::Forward).unwrap());
    let r = least(
        &a,
        ext(0.0, 1.0),
        &c,
        ext(-1.0, TAU - 1.0),
        PairLeast::Along {
            along: Vec3::new(0.0, 0.0, 1.0),
        },
    );
    assert_eq!(r.len(), 2, "{r:?}");
    let mut xs: Vec<f64> = r.iter().map(|v| v.points[0].x).collect();
    xs.sort_by(f64::total_cmp);
    assert!(
        (xs[0] - 1.0).abs() < 1e-6 && (xs[1] - 3.0).abs() < 1e-6,
        "{r:?}"
    );
    assert!(r.iter().all(|v| (v.value - 3.0).abs() <= TOL), "{r:?}");
}

#[test]
fn a_cutoff_leaves_out_larger_answers() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 3.0));
    let along = PairLeast::Along {
        along: Vec3::new(0.0, 0.0, 1.0),
    };
    let run = |cut| {
        a.pair_least(
            ext(0.0, 1.0),
            &b,
            ext(0.0, 1.0),
            along,
            TOL,
            Some(cut),
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(run(2.5).is_empty());
    assert_eq!(run(3.5).len(), 1);
}

#[test]
fn turning_a_radial_segment_onto_a_line() {
    // the x axis from 1 to 2 turned about z meets y = 1 where the radii agree, x = √(r² − 1):
    // the least turn is to r = 2, 30°; with the other point kept to x ≤ 0 it is 90°, r = 1
    let a = segment(p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let b = segment(p(-2.0, 1.0, 0.0), p(2.0, 1.0, 0.0));
    let turn = |side: Vec3| PairLeast::Turn {
        view: Vec3::new(0.0, 0.0, 1.0),
        pivot: p(0.0, 0.0, 0.0),
        side,
    };
    let r = least(
        &a,
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        turn(Vec3::new(0.0, 1.0, 0.0)),
    );
    assert_eq!(r.len(), 1, "{r:?}");
    assert!((r[0].value - FRAC_PI_6).abs() < 1e-6, "{r:?}");
    assert!(close(r[0].points[0], p(2.0, 0.0, 0.0)), "{r:?}");
    assert!((r[0].points[1].x - 3f64.sqrt()).abs() < 1e-3, "{r:?}");
    let r = least(
        &a,
        ext(0.0, 1.0),
        &b,
        ext(0.0, 1.0),
        turn(Vec3::new(-1.0, 0.0, 0.0)),
    );
    assert_eq!(r.len(), 1, "{r:?}");
    assert!((r[0].value - FRAC_PI_2).abs() < 1e-3, "{r:?}");
    assert!((r[0].points[1].x).abs() < 1e-3, "{r:?}");
}

fn level_circle(c: Point3, r: f64) -> Curve {
    let xy = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

#[test]
fn the_least_bearing_between_two_circles_is_an_inner_tangent() {
    // unit circles 5 apart: the line from the first to the second turned furthest
    // clockwise from +x is the inner common tangent, at −asin(2/5); its points are where
    // the tangent touches, 1 from each centre square to it
    let a = level_circle(p(0.0, 0.0, 0.0), 1.0);
    let b = level_circle(p(5.0, 0.0, 2.0), 1.0);
    let r = least(
        &a,
        ext(0.0, TAU),
        &b,
        ext(0.0, TAU),
        PairLeast::Bearing {
            view: Vec3::new(0.0, 0.0, 1.0),
            from: Vec3::new(1.0, 0.0, 1.0),
        },
    );
    assert_eq!(r.len(), 1, "{r:?}");
    let want = -(0.4f64).asin();
    assert!((r[0].value - want).abs() <= TOL, "{r:?}");
    let (sa, ca) = want.sin_cos();
    // the tangent's normal turned a quarter clockwise from its direction
    let touch = p(-sa, ca, 0.0);
    assert!((r[0].points[0] - touch).length() < 1e-3, "{r:?}");
}

#[test]
fn a_crossing_in_view_turns_the_bearing_almost_half_round() {
    // past the crossing the line back to the other runs just under −x: every bearing is
    // met near the crossing, so the least is −π (not met; within the tolerance of it)
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(1.0, -1.0, 3.0), p(1.0, 1.0, 3.0));
    // the least is met along a line of pairs (y just under 0): a coarse tolerance keeps
    // the pairs along it few
    let tol = 1e-3;
    let r = a
        .pair_least(
            ext(0.0, 1.0),
            &b,
            ext(0.0, 1.0),
            PairLeast::Bearing {
                view: Vec3::new(0.0, 0.0, 1.0),
                from: Vec3::new(1.0, 0.0, 0.0),
            },
            tol,
            None,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert!(!r.is_empty());
    assert!(r[0].value < -std::f64::consts::PI + 2.0 * tol, "{r:?}");
    assert!(r[0].points[0].x > 1.0 && r[0].points[1].y < 0.0, "{r:?}");
}

#[test]
fn bad_conditions_are_refused() {
    let a = segment(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let run = |l| {
        a.pair_least(
            ext(0.0, 1.0),
            &a,
            ext(0.0, 1.0),
            l,
            TOL,
            None,
            &mut Budget::new(10),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(PairLeast::Along {
            along: Vec3::new(0.0, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairLeast::Turn {
            view: Vec3::new(0.0, 0.0, 1.0),
            pivot: p(0.0, f64::INFINITY, 0.0),
            side: Vec3::new(1.0, 0.0, 0.0)
        }),
        Err(PropertyError::Parallel)
    ));
    assert!(matches!(
        run(PairLeast::Bearing {
            view: Vec3::new(0.0, 0.0, 1.0),
            from: Vec3::new(0.0, 0.0, -2.0)
        }),
        Err(PropertyError::Parallel)
    ));
}
