// Written for solidcorex. Apache-2.0.
//! `Loop2::extent_along` and `simple_loops`, with the pin's tests of `Region2::extent_along`
//! (the outer loop; a hole lies inside it, so it never changes the extent).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::{Loop2, ProfileError, Seg2, simple_loops};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn dir(x: f64, y: f64) -> UnitVec2 {
    Vec2::new(x, y).normalized().unwrap()
}

fn line(a: Point2, b: Point2) -> Seg2 {
    Seg2::Line { a, b }
}

fn rectangle(lo: Point2, hi: Point2) -> Loop2 {
    Loop2 {
        segs: vec![
            line(p(lo.x, lo.y), p(hi.x, lo.y)),
            line(p(hi.x, lo.y), p(hi.x, hi.y)),
            line(p(hi.x, hi.y), p(lo.x, hi.y)),
            line(p(lo.x, hi.y), p(lo.x, lo.y)),
        ],
    }
}

#[test]
fn a_loop_reaches_along_a_direction_as_far_as_its_points() {
    let r = rectangle(p(-2.0, 1.0), p(4.0, 7.0));
    assert_eq!(r.extent_along(UnitVec2::X, 1e-9), Ok((-2.0, 4.0)));
    assert_eq!(r.extent_along(UnitVec2::Y, 1e-9), Ok((1.0, 7.0)));
    let diag = dir(FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let (lo, hi) = r.extent_along(diag, 1e-9).unwrap();
    assert!((lo - (-2.0 + 1.0) * FRAC_1_SQRT_2).abs() < 1e-12);
    assert!((hi - 11.0 * FRAC_1_SQRT_2).abs() < 1e-12);
}

#[test]
fn arcs_are_exact_either_way_round() {
    // A half disc of radius 2 about the origin, the arc on top.
    let half = Loop2 {
        segs: vec![
            line(p(-2.0, 0.0), p(2.0, 0.0)),
            Seg2::Arc {
                centre: p(0.0, 0.0),
                radius: 2.0,
                start: 0.0,
                sweep: PI,
            },
        ],
    };
    assert_eq!(half.extent_along(UnitVec2::Y, 1e-9), Ok((0.0, 2.0)));
    let (lo, hi) = half.extent_along(UnitVec2::X, 1e-9).unwrap();
    assert!(
        (lo + 2.0).abs() < 1e-12 && (hi - 2.0).abs() < 1e-12,
        "{lo} {hi}"
    );
    // The same arc run clockwise from pi back to 0 holds the same top.
    let back = Loop2 {
        segs: vec![
            Seg2::Arc {
                centre: p(0.0, 0.0),
                radius: 2.0,
                start: PI,
                sweep: -PI,
            },
            line(p(2.0, 0.0), p(-2.0, 0.0)),
        ],
    };
    assert_eq!(back.extent_along(UnitVec2::Y, 1e-9), Ok((0.0, 2.0)));
}

#[test]
fn a_cubic_and_a_conic_reach_within_eps() {
    // A bulge from (0,0) to (3,0), inner points at height 4: its top is 3 (at t = 1/2), under
    // its hull's 4.
    let bulge = Loop2 {
        segs: vec![
            Seg2::Cubic {
                p0: p(0.0, 0.0),
                p1: p(1.0, 4.0),
                p2: p(2.0, 4.0),
                p3: p(3.0, 0.0),
            },
            line(p(3.0, 0.0), p(0.0, 0.0)),
        ],
    };
    let (lo, hi) = bulge.extent_along(UnitVec2::Y, 1e-9).unwrap();
    assert!(lo == 0.0 && (hi - 3.0).abs() <= 1e-9, "{lo} {hi}");
    // A conic quarter circle (apex weight cos 45) reaches its radius along the diagonal.
    let quarter = Loop2 {
        segs: vec![
            Seg2::Conic {
                a: p(1.0, 0.0),
                apex: p(1.0, 1.0),
                b: p(0.0, 1.0),
                w: FRAC_1_SQRT_2,
            },
            line(p(0.0, 1.0), p(0.0, 0.0)),
            line(p(0.0, 0.0), p(1.0, 0.0)),
        ],
    };
    let (_, hi) = quarter
        .extent_along(dir(FRAC_1_SQRT_2, FRAC_1_SQRT_2), 1e-9)
        .unwrap();
    assert!((hi - 1.0).abs() <= 1e-9, "{hi}");
}

#[test]
fn what_has_no_extent_is_refused_by_name() {
    let r = rectangle(p(-2.0, 1.0), p(4.0, 7.0));
    assert_eq!(
        r.extent_along(UnitVec2::X, 0.0),
        Err(ProfileError::Tolerance)
    );
    assert_eq!(
        r.extent_along(UnitVec2::X, f64::NAN),
        Err(ProfileError::Tolerance)
    );
    assert_eq!(
        Loop2::default().extent_along(UnitVec2::X, 1e-9),
        Err(ProfileError::EmptyLoop)
    );
    let bad = Loop2 {
        segs: vec![Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: f64::NAN,
            start: 0.0,
            sweep: FRAC_PI_2,
        }],
    };
    assert_eq!(
        bad.extent_along(UnitVec2::X, 1e-9),
        Err(ProfileError::Malformed)
    );
    let flat = Loop2 {
        segs: vec![Seg2::Conic {
            a: p(0.0, 0.0),
            apex: p(1.0, 1.0),
            b: p(2.0, 0.0),
            w: 0.0,
        }],
    };
    assert_eq!(
        flat.extent_along(UnitVec2::X, 1e-9),
        Err(ProfileError::Malformed)
    );
}

#[test]
fn a_loop_through_a_point_twice_splits_into_simple_loops_carrying_its_data() {
    // A figure eight through the key 0: two triangles joined at the origin.
    let o = p(0.0, 0.0);
    let segs = vec![
        (0, line(o, p(1.0, 1.0)), 'a'),
        (1, line(p(1.0, 1.0), p(1.0, -1.0)), 'b'),
        (2, line(p(1.0, -1.0), o), 'c'),
        (0, line(o, p(-1.0, 1.0)), 'd'),
        (3, line(p(-1.0, 1.0), p(-1.0, -1.0)), 'e'),
        (4, line(p(-1.0, -1.0), o), 'f'),
    ];
    let mut got = simple_loops(segs, |a, b| a == b);
    got.sort_by_key(|(_, data)| data.first().copied());
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].1, vec!['a', 'b', 'c']);
    assert_eq!(got[0].0.segs.len(), 3);
    assert_eq!(got[1].1, vec!['d', 'e', 'f']);
    // A loop that passes every point once is itself.
    let one = vec![(0, line(o, p(1.0, 0.0)), ()), (1, line(p(1.0, 0.0), o), ())];
    let got = simple_loops(one, |a, b| a == b);
    assert_eq!(got.len(), 1);
    assert_eq!(got[0].0.segs.len(), 2);
}
