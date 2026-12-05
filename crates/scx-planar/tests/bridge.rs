// Written for solidcorex. Apache-2.0.
//! The bridge between two walls (`scx_planar::bridge`, the pin's `prism::bridge`, #18500),
//! judged against closed forms: two equal circles, a line beside an arc, a lowered face, and
//! the refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Seg2;
use scx_planar::bridge::{BridgeError, BridgeInvalid, bridge};
use scx_planar::fill::FillFailure;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn arc(cx: f64, cy: f64, r: f64, start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre: p(cx, cy),
        radius: r,
        start,
        sweep,
    }
}

fn near(a: Point2, b: Point2) -> bool {
    a.distance(b) < 1e-9
}

/// Two unit circles at (-2, 0) and (2, 0), the left wall from the root (angle 0) up to the top,
/// the right from the top round to the root (angle pi).
fn rounds() -> (Seg2, Seg2) {
    (
        arc(-2.0, 0.0, 1.0, 0.0, FRAC_PI_2),
        arc(2.0, 0.0, 1.0, FRAC_PI_2, FRAC_PI_2),
    )
}

#[test]
fn two_equal_rounds_touch_along_their_tops() {
    let (l, r) = rounds();
    let b = bridge(&l, &r, Vec2::new(0.0, 5.0), 0.0, Resolution::DEFAULT).unwrap();
    assert!(near(b.toes[0], p(-2.0, 1.0)) && near(b.toes[1], p(2.0, 1.0)));
    assert!((b.normal.x).abs() < 1e-12 && (b.normal.y - 1.0).abs() < 1e-12);
    assert!((b.depth - 1.0).abs() < 1e-12);
    // each wall from its toe down to its own nearest point: an open channel
    let [
        Seg2::Arc {
            sweep: sl,
            start: tl,
            centre: cl,
            ..
        },
    ] = b.left[..]
    else {
        panic!("{:?}", b.left)
    };
    assert!(
        near(cl, p(-2.0, 0.0)) && (tl - FRAC_PI_2).abs() < 1e-12 && (sl + FRAC_PI_2).abs() < 1e-12
    );
    let [
        Seg2::Arc {
            sweep: sr,
            start: tr,
            ..
        },
    ] = b.right[..]
    else {
        panic!("{:?}", b.right)
    };
    assert!((tr - FRAC_PI_2).abs() < 1e-12 && (sr - FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn a_lowered_face_cuts_the_walls_where_they_cross_it() {
    let (l, r) = rounds();
    let b = bridge(&l, &r, Vec2::new(0.0, 1.0), 0.25, Resolution::DEFAULT).unwrap();
    let x = (1.0f64 - 0.75 * 0.75).sqrt();
    assert!(near(b.toes[0], p(-2.0 + x, 0.75)) && near(b.toes[1], p(2.0 - x, 0.75)));
    let [Seg2::Arc { start, sweep, .. }] = b.left[..] else {
        panic!()
    };
    assert!((start - 0.75f64.asin()).abs() < 1e-12);
    assert!((sweep + 0.75f64.asin()).abs() < 1e-12);
}

#[test]
fn a_face_at_the_root_is_refused_with_its_fit() {
    let (l, r) = rounds();
    let res = Resolution::DEFAULT;
    let Err(BridgeError::Refused { why, fit }) = bridge(&l, &r, Vec2::new(0.0, 1.0), 1.0, res)
    else {
        panic!()
    };
    assert_eq!(why, FillFailure::FaceBelowRoot { below: 1.0 });
    let fit = fit.unwrap();
    assert!((fit - (1.0 - 2.0 * res.zone().mm())).abs() < 1e-12);
    // and the fit builds
    assert!(bridge(&l, &r, Vec2::new(0.0, 1.0), fit, res).is_ok());
}

#[test]
fn a_line_beside_an_arc() {
    let a = arc(0.0, 0.0, 1.0, 0.0, FRAC_PI_2);
    let w = Seg2::Line {
        a: p(2.0, 1.0),
        b: p(2.0, -2.0),
    };
    let b = bridge(&a, &w, Vec2::new(0.0, 1.0), 0.0, Resolution::DEFAULT).unwrap();
    assert!(near(b.toes[0], p(0.0, 1.0)) && near(b.toes[1], p(2.0, 1.0)));
    assert!((b.depth - 1.0).abs() < 1e-12);
    assert_eq!(
        b.right,
        vec![Seg2::Line {
            a: p(2.0, 1.0),
            b: p(2.0, 0.0)
        }]
    );
}

#[test]
fn a_line_crossing_an_arc_closes_the_channel_at_the_crossing() {
    // the line y = x - 0.5 through the unit circle's first quadrant: the walls meet there
    let a = arc(0.0, 0.0, 1.0, 0.0, PI);
    let w = Seg2::Line {
        a: p(3.0, 2.5),
        b: p(0.5, 0.0),
    };
    let b = bridge(&a, &w, Vec2::new(0.0, 1.0), 0.0, Resolution::DEFAULT).unwrap();
    // both walls end at the one crossing
    let end = |s: &Seg2| match *s {
        Seg2::Line { b, .. } => b,
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => p(
            centre.x + radius * (start + sweep).cos(),
            centre.y + radius * (start + sweep).sin(),
        ),
        _ => panic!(),
    };
    assert!(near(end(&b.left[0]), end(&b.right[0])));
}

#[test]
fn the_refusals_are_typed() {
    let (l, r) = rounds();
    let res = Resolution::DEFAULT;
    let up = Vec2::new(0.0, 1.0);
    let line = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(1.0, 0.0),
    };
    assert_eq!(
        bridge(&line, &line, up, 0.0, res),
        Err(BridgeError::Invalid(BridgeInvalid::TwoLines))
    );
    let near_round = arc(-0.5, 0.0, 1.0, 0.0, FRAC_PI_2);
    assert_eq!(
        bridge(
            &near_round,
            &arc(0.5, 0.0, 1.0, 0.0, FRAC_PI_2),
            up,
            0.0,
            res
        ),
        Err(BridgeError::Invalid(BridgeInvalid::CirclesOverlap))
    );
    assert_eq!(
        bridge(&l, &r, up, f64::NAN, res),
        Err(BridgeError::Invalid(BridgeInvalid::BadBelow))
    );
    assert_eq!(
        bridge(&l, &r, up, -1.0, res),
        Err(BridgeError::Invalid(BridgeInvalid::BadBelow))
    );
    assert_eq!(
        bridge(&l, &r, Vec2::new(0.0, 0.0), 0.0, res),
        Err(BridgeError::Invalid(BridgeInvalid::BadUp))
    );
    assert_eq!(
        bridge(&arc(0.0, 0.0, -1.0, 0.0, 1.0), &r, up, 0.0, res),
        Err(BridgeError::Invalid(BridgeInvalid::BadWall))
    );
    // the right wall's own nearest point (towards the left centre) is not on its arc
    let far = arc(2.0, 0.0, 1.0, 0.0, PI / 4.0);
    let Err(BridgeError::Refused { why, .. }) = bridge(&l, &far, up, 0.0, res) else {
        panic!()
    };
    assert_eq!(why, FillFailure::NoTouchingLine);
}
