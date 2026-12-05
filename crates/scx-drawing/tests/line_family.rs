// Written for solidcorex. Apache-2.0.
//! Line families (research 88 PT23): the pin's generator and family tests (research 81, N
//! class) as truth tests on the public API. Every expectation is hand-derived geometry: phase
//! arithmetic on exact values, 3-4-5 triangles about a circle, axis-aligned edges.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_2;

use scx_drawing::line_family::{
    Cap, Caps, Dash, HatchError, LineFamily, LineFamilyError, MAX_FAMILIES, Mark, PIN_WORK, clip,
    dot_region,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

// Comparison only: rotated and decimal fixtures stay within 66 mm.
const ROUNDOFF: f64 = 1e-12;

/// 2^e exactly, for normal e.
fn pow2(e: i32) -> f64 {
    f64::from_bits(u64::try_from(1023 + e).unwrap() << 52)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-15)).unwrap()
}

fn dashes(signed: &[f64]) -> Vec<Dash> {
    signed.iter().map(|&l| Dash::from_signed(l)).collect()
}

fn family(origin: [f64; 2], along: f64, across: f64, signed: &[f64]) -> LineFamily {
    LineFamily::new(0.0, p(origin[0], origin[1]), along, across, &dashes(signed)).unwrap()
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn with_holes(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn region(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    with_holes(rectangle(x0, y0, x1, y1), vec![])
}

fn run(families: &[LineFamily], region: &Region) -> Result<Vec<Mark>, HatchError> {
    run_with(families, region, Caps::default())
}

fn run_with(families: &[LineFamily], region: &Region, caps: Caps) -> Result<Vec<Mark>, HatchError> {
    let mut budget = Budget::new(PIN_WORK);
    clip(families, region, &caps, &mut budget, &Stop::new())
}

fn near(actual: Point2, expected: [f64; 2], tolerance: f64) -> bool {
    (actual.x - expected[0]).abs() <= tolerance && (actual.y - expected[1]).abs() <= tolerance
}

/// The whole multiset of marks, each matched once, line ends in either order.
fn assert_marks(marks: &[Mark], lines: &[[f64; 4]], dots: &[[f64; 2]], tolerance: f64) {
    assert_eq!(marks.len(), lines.len() + dots.len(), "{marks:?}");
    let mut unmatched = marks.to_vec();
    for &[ax, ay, bx, by] in lines {
        let found = unmatched.iter().position(|m| match *m {
            Mark::Line { a, b } => {
                assert_ne!(a, b);
                (near(a, [ax, ay], tolerance) && near(b, [bx, by], tolerance))
                    || (near(a, [bx, by], tolerance) && near(b, [ax, ay], tolerance))
            }
            Mark::Dot { .. } => false,
        });
        let Some(i) = found else {
            panic!("missing line {ax},{ay} -> {bx},{by}; left {unmatched:?}")
        };
        unmatched.swap_remove(i);
    }
    for &at in dots {
        let found = unmatched
            .iter()
            .position(|m| matches!(*m, Mark::Dot { at: d } if near(d, at, tolerance)));
        let Some(i) = found else {
            panic!("missing dot {at:?}; left {unmatched:?}")
        };
        unmatched.swap_remove(i);
    }
}

fn marks_cap(n: usize) -> Caps {
    Caps {
        marks: n,
        ..Caps::default()
    }
}

#[test]
fn families_are_checked_when_made() {
    let o = p(0.0, 0.0);
    let ok = |a, o, al, ac, d: &[f64]| LineFamily::new(a, o, al, ac, &dashes(d));
    assert!(ok(0.0, o, 0.0, 1.0, &[]).is_ok());
    assert!(ok(1e6, o, 0.0, 1.0, &[1.0, 0.0, -1.0]).is_ok());
    assert_eq!(
        ok(0.0, o, 0.0, 1.0, &[1.0; 7]),
        Err(LineFamilyError::TooManyDashes { count: 7 })
    );
    assert!(ok(0.0, o, 0.0, 1.0, &[1.0; 6]).is_ok());
    assert!(matches!(
        ok(f64::NAN, o, 0.0, 1.0, &[]),
        Err(LineFamilyError::Angle(_))
    ));
    assert!(matches!(
        ok(1.1e6, o, 0.0, 1.0, &[]),
        Err(LineFamilyError::Angle(_))
    ));
    assert!(matches!(
        ok(0.0, p(1.1e5, 0.0), 0.0, 1.0, &[]),
        Err(LineFamilyError::Origin(_))
    ));
    assert!(matches!(
        ok(0.0, o, f64::INFINITY, 1.0, &[]),
        Err(LineFamilyError::Step { .. })
    ));
    assert_eq!(ok(0.0, o, 0.0, 0.0, &[]), Err(LineFamilyError::ZeroSpacing));
    assert_eq!(
        ok(0.0, o, 0.0, -0.0, &[]),
        Err(LineFamilyError::ZeroSpacing)
    );
    assert!(matches!(
        ok(0.0, o, 0.0, 1.0, &[1.0, f64::NAN]),
        Err(LineFamilyError::Dash { index: 1, .. })
    ));
    assert!(matches!(
        ok(0.0, o, 0.0, 1.0, &[2e5]),
        Err(LineFamilyError::Dash { index: 0, .. })
    ));
    assert_eq!(
        ok(0.0, o, 0.0, 1.0, &[0.0, -0.0]),
        Err(LineFamilyError::NoPeriod)
    );
    // Subnormal steps and dashes are valid data: the clip bounds what they cost.
    assert!(ok(0.0, o, 0.0, f64::from_bits(1), &[1.0, -f64::from_bits(1)]).is_ok());
    let e = LineFamilyError::ZeroSpacing;
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert!(!e.to_string().is_empty());
}

#[test]
fn clipped_first_stroke_keeps_the_origin_and_negative_cycles() {
    // Strokes [2 + 5j, 5 + 5j].
    let f = [family([2.0, 0.0], 0.0, 10.0, &[3.0, -2.0])];
    let marks = run(&f, &region(-5.5, -0.5, 9.5, 0.5)).unwrap();
    let lines = [
        [-5.5, 0.0, -5.0, 0.0],
        [-3.0, 0.0, 0.0, 0.0],
        [2.0, 0.0, 5.0, 0.0],
        [7.0, 0.0, 9.5, 0.0],
    ];
    assert_marks(&marks, &lines, &[], 0.0);
}

const SHIFTED: [[f64; 4]; 6] = [
    [0.25, -2.0, 0.5, -2.0],
    [3.5, -2.0, 5.5, -2.0],
    [0.25, 0.0, 2.0, 0.0],
    [5.0, 0.0, 7.0, 0.0],
    [1.5, 2.0, 3.5, 2.0],
    [6.5, 2.0, 8.25, 2.0],
];

#[test]
fn the_shift_along_moves_each_members_phase_once_either_sign() {
    // Members k = -1, 0, 1 at y = -2, 0, 2 with phases -1.5, 0, 1.5; negating both steps
    // reverses the member order, not the geometry.
    let r = region(0.25, -2.5, 8.25, 2.5);
    for (along, across) in [(1.5, 2.0), (-1.5, -2.0)] {
        let marks = run(&[family([0.0, 0.0], along, across, &[2.0, -3.0])], &r).unwrap();
        assert_marks(&marks, &SHIFTED, &[], 0.0);
    }
}

#[test]
fn rotated_negative_steps_keep_the_global_origin() {
    // u = (0, 1), n = (-1, 0): member k starts at (4 + 3k, 1 - k).
    let f = LineFamily::new(FRAC_PI_2, p(4.0, 1.0), -1.0, -3.0, &dashes(&[1.0, -2.0])).unwrap();
    let marks = run(&[f], &region(0.5, -0.5, 10.5, 5.5)).unwrap();
    let lines = [
        [1.0, -0.5, 1.0, 0.0],
        [1.0, 2.0, 1.0, 3.0],
        [1.0, 5.0, 1.0, 5.5],
        [4.0, 1.0, 4.0, 2.0],
        [4.0, 4.0, 4.0, 5.0],
        [7.0, 0.0, 7.0, 1.0],
        [7.0, 3.0, 7.0, 4.0],
        [10.0, -0.5, 10.0, 0.0],
        [10.0, 2.0, 10.0, 3.0],
        [10.0, 5.0, 10.0, 5.5],
    ];
    assert_marks(&marks, &lines, &[], ROUNDOFF);
}

#[test]
fn a_hole_splits_a_dash_without_restarting_its_cycle_for_any_loop_start_or_sense() {
    let f = [family([0.0, 0.0], 0.0, 10.0, &[3.0, -2.0])];
    for reverse_outer in [false, true] {
        for reverse_hole in [false, true] {
            for start in 0..4 {
                let mut outer = rectangle(-0.5, -0.75, 14.5, 0.75);
                let mut hole = rectangle(2.5, -0.25, 8.5, 0.25);
                if reverse_outer {
                    outer = outer.iter().rev().map(Segment::reversed).collect();
                }
                if reverse_hole {
                    hole = hole.iter().rev().map(Segment::reversed).collect();
                }
                outer.rotate_left(start);
                hole.rotate_left((start + 1) % 4);
                let marks = run(&f, &with_holes(outer, vec![hole])).unwrap();
                let lines = [[0.0, 0.0, 2.5, 0.0], [10.0, 0.0, 13.0, 0.0]];
                assert_marks(&marks, &lines, &[], 0.0);
            }
        }
    }
}

#[test]
fn explicit_dots_keep_negative_cycles_and_phase_across_a_hole() {
    // Each cycle: stroke [4j, 4j + 1], dot at 4j + 2.
    let f = [family([0.0, 0.0], 0.0, 10.0, &[1.0, -1.0, 0.0, -2.0])];
    let r = with_holes(
        rectangle(-2.5, -0.75, 10.5, 0.75),
        vec![rectangle(1.5, -0.25, 5.5, 0.25)],
    );
    let marks = run(&f, &r).unwrap();
    let lines = [[0.0, 0.0, 1.0, 0.0], [8.0, 0.0, 9.0, 0.0]];
    assert_marks(&marks, &lines, &[[-2.0, 0.0], [6.0, 0.0], [10.0, 0.0]], 0.0);
}

#[test]
fn converted_millimetres_and_a_common_translation_apply_once() {
    let d = [3.175, -3.175, 0.0, -6.35];
    for (origin, r, dx, dy) in [
        ([3.175, 1.5875], region(0.0, 0.0, 25.4, 3.175), 0.0, 0.0),
        (
            [43.175, -5.4125],
            region(40.0, -7.0, 65.4, -3.825),
            40.0,
            -7.0,
        ),
    ] {
        let marks = run(&[family(origin, 6.35, 12.7, &d)], &r).unwrap();
        let y = 1.5875 + dy;
        let lines = [
            [3.175 + dx, y, 6.35 + dx, y],
            [15.875 + dx, y, 19.05 + dx, y],
        ];
        assert_marks(
            &marks,
            &lines,
            &[[9.525 + dx, y], [22.225 + dx, y]],
            ROUNDOFF,
        );
    }
}

#[test]
fn continuous_lines_ignore_the_shift_along_and_keep_holes() {
    let f = [family([7.0, 0.0], 3.5, 2.0, &[])];
    let r = with_holes(
        rectangle(-1.5, -2.5, 4.5, 2.5),
        vec![rectangle(0.5, -0.25, 1.5, 0.25)],
    );
    let lines = [
        [-1.5, -2.0, 4.5, -2.0],
        [-1.5, 0.0, 0.5, 0.0],
        [1.5, 0.0, 4.5, 0.0],
        [-1.5, 2.0, 4.5, 2.0],
    ];
    assert_marks(&run(&f, &r).unwrap(), &lines, &[], 0.0);
}

#[test]
fn repeated_zero_tokens_are_distinct_marks_even_at_cycle_ends() {
    let r = region(-0.25, -0.5, 2.25, 0.5);
    let dots = [
        [0.0, 0.0],
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 0.0],
        [2.0, 0.0],
        [2.0, 0.0],
    ];
    for d in [&[0.0, 0.0, -1.0][..], &[0.0, -1.0, 0.0][..]] {
        let f = [family([0.0, 0.0], 0.0, 10.0, d)];
        assert_marks(&run_with(&f, &r, marks_cap(6)).unwrap(), &[], &dots, 0.0);
        assert_eq!(
            run_with(&f, &r, marks_cap(5)),
            Err(HatchError::Cap(Cap::Marks))
        );
    }
}

#[test]
fn dots_on_boundaries_are_omitted_and_strokes_keep_boundary_ends() {
    let f = [family([0.0, 0.0], 0.0, 10.0, &[0.0, -1.0])];
    let r = with_holes(
        rectangle(0.0, -0.75, 6.0, 0.75),
        vec![rectangle(2.0, -0.25, 4.0, 0.25)],
    );
    assert_marks(&run(&f, &r).unwrap(), &[], &[[1.0, 0.0], [5.0, 0.0]], 0.0);
    let f = [family([0.0, 0.0], 0.0, 10.0, &[1.0, -1.0])];
    let marks = run(&f, &region(0.0, -0.5, 1.0, 0.5)).unwrap();
    assert_marks(&marks, &[[0.0, 0.0, 1.0, 0.0]], &[], 0.0);
    // Over [1, 2] the strokes either side only touch: no line, no dot.
    assert!(run(&f, &region(1.0, -0.5, 2.0, 0.5)).unwrap().is_empty());
}

#[test]
fn families_keep_their_own_origins_and_phase() {
    let f = [
        family([0.0, -0.25], 0.0, 10.0, &[1.0, -1.0]),
        family([0.5, 0.25], 0.0, 10.0, &[0.0, -2.0]),
    ];
    let marks = run(&f, &region(-0.25, -0.5, 3.25, 0.5)).unwrap();
    let lines = [[0.0, -0.25, 1.0, -0.25], [2.0, -0.25, 3.0, -0.25]];
    assert_marks(&marks, &lines, &[[0.5, 0.25], [2.5, 0.25]], 0.0);
}

#[test]
fn gaps_only_paint_nothing_but_still_check_the_region_and_family_count() {
    let gap = family([0.0, 0.0], 1.5, -2.0, &[-1.0, -2.0]);
    let r = region(-4.5, -2.5, 4.5, 2.5);
    assert!(run(std::slice::from_ref(&gap), &r).unwrap().is_empty());
    assert!(
        run(&vec![gap.clone(); MAX_FAMILIES], &r)
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        run(&vec![gap.clone(); MAX_FAMILIES + 1], &r),
        Err(HatchError::TooManyFamilies {
            count: MAX_FAMILIES + 1
        })
    );
    // A mixed boundary is refused even when nothing would be drawn.
    let mixed = with_holes(
        rectangle(-2.0, -2.0, 2.0, 2.0),
        vec![vec![Segment::circle(p(0.0, 0.0), 0.5, Sense::Reversed)]],
    );
    assert!(matches!(
        run(&[gap], &mixed),
        Err(HatchError::Boundary { .. })
    ));
}

#[test]
fn boundary_runs_are_omitted_without_shifting_interior_members() {
    let f = [family([0.0, 0.0], 0.0, 1.0, &[])];
    let marks = run(&f, &region(-1.0, 0.0, 1.0, 2.0)).unwrap();
    assert_marks(&marks, &[[-1.0, 1.0, 1.0, 1.0]], &[], 0.0);
}

#[test]
fn each_cap_and_the_budget_can_refuse_a_small_pattern_without_partial_output() {
    let f = [family([0.0, 0.0], 0.0, 10.0, &[1.0, -1.0])];
    let r = region(-0.25, -0.5, 1.25, 0.5);
    assert_marks(&run(&f, &r).unwrap(), &[[0.0, 0.0, 1.0, 0.0]], &[], 0.0);
    let d = Caps::default();
    for (caps, cap) in [
        (
            Caps {
                input_pieces: 0,
                ..d
            },
            Cap::InputPieces,
        ),
        (
            Caps {
                candidate_lines: 0,
                ..d
            },
            Cap::CandidateLines,
        ),
        (Caps { events: 0, ..d }, Cap::Events),
        (Caps { dash_steps: 0, ..d }, Cap::DashSteps),
        (Caps { marks: 0, ..d }, Cap::Marks),
    ] {
        let e = run_with(&f, &r, caps).unwrap_err();
        assert_eq!(e, HatchError::Cap(cap));
        assert_eq!(e.kind(), ErrorKind::Exhausted);
    }
    let mut budget = Budget::new(0);
    let e = clip(&f, &r, &d, &mut budget, &Stop::new()).unwrap_err();
    assert!(matches!(e, HatchError::Exhausted(_)));
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let e = clip(&f, &r, &d, &mut budget, &stop).unwrap_err();
    assert_eq!(e, HatchError::Stopped);
    assert_eq!(e.kind(), ErrorKind::Cancelled);
}

#[test]
fn marks_are_counted_across_families_and_split_strokes() {
    let f = [
        family([0.0, -0.25], 0.0, 10.0, &[]),
        family([0.0, 0.25], 0.0, 10.0, &[]),
    ];
    let r = with_holes(
        rectangle(-1.5, -0.5, 2.5, 0.5),
        vec![rectangle(0.0, -0.375, 1.0, 0.375)],
    );
    let lines = [
        [-1.5, -0.25, 0.0, -0.25],
        [1.0, -0.25, 2.5, -0.25],
        [-1.5, 0.25, 0.0, 0.25],
        [1.0, 0.25, 2.5, 0.25],
    ];
    assert_marks(&run_with(&f, &r, marks_cap(4)).unwrap(), &lines, &[], 0.0);
    assert_eq!(
        run_with(&f, &r, marks_cap(3)),
        Err(HatchError::Cap(Cap::Marks))
    );
}

#[test]
fn candidate_lines_and_dash_steps_are_charged_without_marks() {
    let f = family([0.0, 0.0], 0.0, 10.0, &[-1.0]);
    let r = region(-0.25, -0.5, 0.25, 0.5);
    let two = [f.clone(), f];
    assert!(run(&two, &r).unwrap().is_empty());
    let one_line = Caps {
        candidate_lines: 1,
        ..Caps::default()
    };
    assert_eq!(
        run_with(&two, &r, one_line),
        Err(HatchError::Cap(Cap::CandidateLines))
    );
    let f = [family([0.0, 0.0], 0.0, 10.0, &[1.0, -3.0])];
    let r = region(1.25, -0.5, 3.75, 0.5);
    assert!(run(&f, &r).unwrap().is_empty());
    let no_steps = Caps {
        dash_steps: 0,
        ..Caps::default()
    };
    assert_eq!(
        run_with(&f, &r, no_steps),
        Err(HatchError::Cap(Cap::DashSteps))
    );
}

#[test]
fn steps_that_cannot_be_bounded_or_cannot_advance_are_refused() {
    let tiny = [family([0.0, 0.0], 0.0, f64::from_bits(1), &[])];
    assert!(run(&tiny, &region(-0.5, -0.5, 0.5, 0.5)).is_err());
    let stuck = [family([0.0, 0.0], 0.0, 10.0, &[1.0, -f64::from_bits(1)])];
    assert!(run(&stuck, &region(-0.25, -0.5, 2.25, 0.5)).is_err());
    let small = pow2(-40);
    let far = [family([100_000.0, 0.0], 0.0, 10.0, &[small, -small])];
    let r = region(-pow2(-50), -0.5, pow2(-50), 0.5);
    assert!(run(&far, &r).is_err());
}

#[test]
fn a_large_member_phase_cancels_before_its_single_rounding() {
    // k along = 99_999_000_000_099_999 and cycle -999_990_000_001_000 of period 100 put the
    // stroke exactly at [-1, 0]; rounding k along first would move it to [0, 1].
    let k: i64 = 1_000_000_000_001;
    let along: i64 = 99_999;
    assert_eq!(
        i128::from(k) * i128::from(along) - 999_990_000_001_000 * 100,
        -1
    );
    let across = pow2(-40);
    #[allow(clippy::cast_precision_loss)]
    let (kf, alongf) = (k as f64, along as f64);
    let f = [family([0.0, 0.0], alongf, across, &[1.0, -99.0])];
    let r = region(-2.0, (kf - 0.25) * across, 2.0, (kf + 0.25) * across);
    let y = kf * across;
    assert_marks(&run(&f, &r).unwrap(), &[[-1.0, y, 0.0, y]], &[], 0.0);
}

#[test]
fn decimal_dash_cycles_round_each_end_once() {
    // 0.1 + 0.2 stored is 10_808_639_105_689_191 / 2^55 exactly; with n = 3_602_879_701_896_397
    // the strokes are [3jn, (3j + 1)n] / 2^55, each end rounded once from the exact value.
    let n: i128 = 3_602_879_701_896_397;
    let scale = pow2(-55);
    #[allow(clippy::cast_precision_loss)]
    let at = |m: i128| (m * n) as f64 * scale;
    let f = [family([0.0, 0.0], 0.0, 10.0, &[0.1, -0.2])];
    let lines: Vec<[f64; 4]> = (-2..=2)
        .map(|j: i128| [at(3 * j), 0.0, at(3 * j + 1), 0.0])
        .collect();
    assert_eq!(lines[0][2], -0.5);
    assert_marks(
        &run(&f, &region(-0.75, -0.5, 0.75, 0.5)).unwrap(),
        &lines,
        &[],
        0.0,
    );
}

#[test]
fn a_large_decimal_cycle_keeps_the_stored_periods_residual() {
    // K = J = 2^50: K along + J period = -1/32; plus the first dash, (n - 2^50) / 2^55,
    // which is the stored 0.06875.
    let across = pow2(-50);
    let f = [family(
        [0.0, 0.0],
        -0.300_000_000_000_000_04,
        across,
        &[0.1, -0.2],
    )];
    let h = pow2(-52);
    // Its height, 2^-51, is below the shared fixtures' resolution.
    let fine = Resolution::new(Length::from_mm(1e-18)).unwrap();
    let r = Region::new(rectangle(-0.0625, 1.0 - h, 0.1875, 1.0 + h), vec![], fine).unwrap();
    let end = (3_602_879_701_896_397_i64 - (1_i64 << 50)) as f64 * pow2(-55);
    assert_eq!(end, 0.06875);
    assert_marks(
        &run(&f, &r).unwrap(),
        &[[-0.03125, 1.0, 0.06875, 1.0]],
        &[],
        0.0,
    );
}

#[test]
fn a_dot_is_kept_only_when_its_whole_enclosure_is_inside() {
    // Stored along = 3_002_399_751_580_331 / 2^53; member 3's phase is 1 + 2^-53 exactly,
    // enclosed by [1, 1 + 2^-52], rounding to 1.
    let along = 0.333_333_333_333_333_37;
    assert_eq!(along, 3_002_399_751_580_331.0 * pow2(-53));
    let dotted = family([0.0, 0.0], along, 1.0, &[0.0, -4.0]);
    let marks = run(std::slice::from_ref(&dotted), &region(0.0, 2.5, 2.0, 3.5)).unwrap();
    assert_marks(&marks, &[], &[[1.0, 3.0]], 0.0);
    // With the boundary at 1 the enclosure touches it: the whole result is refused.
    let r = region(1.0, 2.5, 2.0, 3.5);
    let first = family([0.0, 3.0], 0.0, 10.0, &[]);
    let marks = run(std::slice::from_ref(&first), &r).unwrap();
    assert_marks(&marks, &[[1.0, 3.0, 2.0, 3.0]], &[], 0.0);
    assert_eq!(run(&[first, dotted], &r), Err(HatchError::Undecided));
}

#[test]
fn decimal_spacing_beyond_a_rectangle_is_not_a_false_contact() {
    // Stored 0.2 exceeds 1/5, so member 50 is strictly above 10; member 0 is a boundary run.
    let r = region(0.0, 0.0, 10.0, 10.0);
    for spacing in [0.2, -0.2] {
        let marks = run(&[family([0.0, 0.0], 0.0, spacing, &[])], &r).unwrap();
        let lines: Vec<_> = (1..50)
            .map(|k| [0.0, f64::from(k) / 5.0, 10.0, f64::from(k) / 5.0])
            .collect();
        assert_marks(&marks, &lines, &[], ROUNDOFF);
    }
}

// Circles: centre (2, -1), radius 5, optional concentric hole of radius 3.

fn circular(hole: bool) -> Region {
    let c = p(2.0, -1.0);
    with_holes(
        vec![Segment::circle(c, 5.0, Sense::Forward)],
        if hole {
            vec![vec![Segment::circle(c, 3.0, Sense::Reversed)]]
        } else {
            vec![]
        },
    )
}

fn circle_lines(rows: &[[f64; 3]]) -> Vec<Mark> {
    rows.iter()
        .map(|&[l, r, q]| Mark::Line {
            a: p(2.0 + l, -1.0 + q),
            b: p(2.0 + r, -1.0 + q),
        })
        .collect()
}

fn circle_dots(q: f64, at: &[f64]) -> Vec<Mark> {
    at.iter()
        .map(|&t| Mark::Dot {
            at: p(2.0 + t, -1.0 + q),
        })
        .collect()
}

/// Exact order and coordinates, the stroke total, and the marks cap at the count exactly.
fn assert_exact(f: &[LineFamily], r: &Region, expected: &[Mark], total: f64) {
    let marks = run(f, r).unwrap();
    assert_eq!(marks, expected);
    let length: f64 = marks
        .iter()
        .map(|m| match *m {
            Mark::Line { a, b } => {
                assert!(a.x < b.x && a.y == b.y);
                b.x - a.x
            }
            Mark::Dot { .. } => 0.0,
        })
        .sum();
    assert_eq!(length, total);
    assert_eq!(run_with(f, r, marks_cap(expected.len())).unwrap(), expected);
    if !expected.is_empty() {
        assert!(run_with(f, r, marks_cap(expected.len() - 1)).is_err());
    }
}

#[test]
fn a_disk_gives_three_ordered_secants_twenty_six_long() {
    let f = [family([2.0, -1.0], 0.0, 3.0, &[])];
    let expected = circle_lines(&[[-4.0, 4.0, -3.0], [-5.0, 5.0, 0.0], [-4.0, 4.0, 3.0]]);
    assert_exact(&f, &circular(false), &expected, 26.0);
}

#[test]
fn a_disk_keeps_twenty_three_strict_integer_dots() {
    let f = [family([2.0, -1.0], 0.0, 3.0, &[0.0, -1.0])];
    let mut expected = circle_dots(-3.0, &[-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]);
    expected.extend(circle_dots(
        0.0,
        &[-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0],
    ));
    expected.extend(circle_dots(3.0, &[-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]));
    assert_eq!(expected.len(), 23);
    assert_exact(&f, &circular(false), &expected, 0.0);
}

#[test]
fn outer_tangencies_and_exterior_members_give_nothing() {
    for hole in [false, true] {
        for q in [-6.0, -5.0, 5.0, 6.0] {
            for d in [&[][..], &[0.0, -1.0][..]] {
                let f = [family([2.0, -1.0 + q], 0.0, 32.0, d)];
                assert_exact(&f, &circular(hole), &[], 0.0);
            }
        }
    }
}

#[test]
fn an_annulus_splits_both_inner_tangencies() {
    let f = [family([2.0, -1.0], 0.0, 3.0, &[])];
    let expected = circle_lines(&[
        [-4.0, 0.0, -3.0],
        [0.0, 4.0, -3.0],
        [-5.0, -3.0, 0.0],
        [3.0, 5.0, 0.0],
        [-4.0, 0.0, 3.0],
        [0.0, 4.0, 3.0],
    ]);
    assert_exact(&f, &circular(true), &expected, 20.0);
    let f = [family([2.0, -1.0], 0.0, 3.0, &[0.0, -1.0])];
    let mut expected = circle_dots(-3.0, &[-3.0, -2.0, -1.0, 1.0, 2.0, 3.0]);
    expected.extend(circle_dots(0.0, &[-4.0, 4.0]));
    expected.extend(circle_dots(3.0, &[-3.0, -2.0, -1.0, 1.0, 2.0, 3.0]));
    assert_eq!(expected.len(), 14);
    assert_exact(&f, &circular(true), &expected, 0.0);
}

#[test]
fn annular_secants_beyond_the_hole_keep_the_middle() {
    for q in [-4.0, 4.0] {
        let f = [family([2.0, -1.0 + q], 0.0, 32.0, &[])];
        assert_exact(&f, &circular(true), &circle_lines(&[[-3.0, 3.0, q]]), 6.0);
        let f = [family([2.0, -1.0 + q], 0.0, 32.0, &[0.0, -1.0])];
        let dots = circle_dots(q, &[-2.0, -1.0, 0.0, 1.0, 2.0]);
        assert_exact(&f, &circular(true), &dots, 0.0);
    }
}

#[test]
fn signed_annular_phase_keeps_ten_pieces_thirteen_and_a_half_long() {
    // Period 3, phase k/2: the k = -1, j = 0 dash splits at its tangent contact.
    let f = [family([2.0, -1.0], 0.5, 3.0, &[2.0, -1.0])];
    let expected = circle_lines(&[
        [-3.5, -1.5, -3.0],
        [-0.5, 0.0, -3.0],
        [0.0, 1.5, -3.0],
        [2.5, 4.0, -3.0],
        [-5.0, -4.0, 0.0],
        [3.0, 5.0, 0.0],
        [-4.0, -3.5, 3.0],
        [-2.5, -0.5, 3.0],
        [0.5, 2.5, 3.0],
        [3.5, 4.0, 3.0],
    ]);
    assert_exact(&f, &circular(true), &expected, 13.5);
    // Translated and with either sense, the same marks shifted.
    for (outer, hole) in [
        (Sense::Reversed, Sense::Forward),
        (Sense::Forward, Sense::Forward),
    ] {
        let c = p(13.0, -8.0);
        let r = with_holes(
            vec![Segment::circle(c, 5.0, outer)],
            vec![vec![Segment::circle(c, 3.0, hole)]],
        );
        let f = [family([13.0, -8.0], 0.5, 3.0, &[2.0, -1.0])];
        let shifted: Vec<Mark> = expected
            .iter()
            .map(|m| match *m {
                Mark::Line { a, b } => Mark::Line {
                    a: p(a.x + 11.0, a.y - 7.0),
                    b: p(b.x + 11.0, b.y - 7.0),
                },
                Mark::Dot { at } => Mark::Dot { at },
            })
            .collect();
        assert_eq!(run(&f, &r).unwrap(), shifted);
    }
}

#[test]
fn annular_zero_tokens_keep_thirty_ordered_instances() {
    let f = [family([2.0, -1.0], 0.5, 3.0, &[0.0, 0.0, -2.0, 0.0])];
    let mut at = circle_dots(-3.0, &[-2.5, -0.5, 1.5, 3.5]);
    at.extend(circle_dots(0.0, &[-4.0, 4.0]));
    at.extend(circle_dots(3.0, &[-3.5, -1.5, 0.5, 2.5]));
    let expected: Vec<_> = at.into_iter().flat_map(|m| [m; 3]).collect();
    assert_eq!(expected.len(), 30);
    assert_exact(&f, &circular(true), &expected, 0.0);
}

#[test]
fn eccentric_and_multiple_circular_holes_are_refused() {
    let f = [family([0.0, 0.0], 0.0, 1.0, &[])];
    let eccentric = with_holes(
        vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)],
        vec![vec![Segment::circle(p(0.5, 0.0), 1.0, Sense::Reversed)]],
    );
    let e = run(&f, &eccentric).unwrap_err();
    assert_eq!(e, HatchError::EccentricHole);
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

#[test]
fn touching_loops_never_reach_the_clip() {
    // A hole sharing the outer edge is not a region: the pin's own nesting check lives in
    // Region::new here.
    let touching = Region::new(
        rectangle(0.0, 0.0, 4.0, 4.0),
        vec![rectangle(0.0, 1.0, 2.0, 2.0)],
        res(),
    );
    assert!(touching.is_err());
}

#[test]
fn a_dot_region_is_one_circle_of_half_the_pen_width() {
    let r = dot_region(p(10.0, 20.0), 0.25, Resolution::DEFAULT).unwrap();
    assert!(r.holes().is_empty());
    let segments = r.outer().segments();
    assert_eq!(segments.len(), 1);
    let Segment::Circle { centre, radius, .. } = segments[0] else {
        panic!("a dot stays circular: {segments:?}")
    };
    assert_eq!((centre, radius), (p(10.0, 20.0), 0.125));
    // Lost in the coordinate, zero, or below the resolution: no disk.
    assert!(dot_region(p(99_900.0, 99_900.0), 1e-11, res()).is_none());
    assert!(dot_region(p(0.0, 0.0), 0.0, res()).is_none());
    assert!(dot_region(p(0.0, 0.0), f64::NAN, res()).is_none());
    assert!(dot_region(p(0.0, 0.0), 1e-9, Resolution::DEFAULT).is_none());
    // Hatching a dot's disk keeps its strict interior.
    let f = [family([10.0, 20.0], 0.0, 1.0, &[])];
    let marks = run(&f, &r).unwrap();
    assert_marks(&marks, &[[9.875, 20.0, 10.125, 20.0]], &[], 0.0);
}

/// Pin `a_hatch_line_through_a_stepped_bore_corner_orders_its_contacts_exactly` (#23449,
/// #23528): a bore's stepped wall as a drawing view hands it to the hatcher, its coordinates
/// a few ulps off the nominal ones. A 135-degree hatch line passes the corner at (10, -10) by
/// a few ulps and crosses both of its edges inside overlapping enclosures; the sweep orders
/// them by the exact predicate, and the marks are the nominal wall's.
#[test]
fn a_hatch_line_through_a_stepped_bore_corner_orders_its_contacts_exactly() {
    let wall = |nominal: bool| {
        let y = |v: f64, drawn: f64| if nominal { v } else { drawn };
        let pts = [
            (14.0, y(20.0, 20.000_000_000_000_004)),
            (4.0, y(20.0, 20.000_000_000_000_004)),
            (4.0, y(15.0, 15.000_000_000_000_004)),
            (5.0, y(15.0, 15.000_000_000_000_004)),
            (5.0, y(10.0, 10.000_000_000_000_004)),
            (6.0, y(10.0, 10.000_000_000_000_004)),
            (6.0, y(5.0, 5.000_000_000_000_004)),
            (7.0, y(5.0, 5.000_000_000_000_004)),
            (7.0, y(0.0, 3.552_713_678_800_501e-15)),
            (8.0, y(0.0, 3.552_713_678_800_501e-15)),
            (8.0, y(-5.0, -4.999_999_999_999_996)),
            (9.0, y(-5.0, -4.999_999_999_999_996)),
            (9.0, -10.0),
            (10.0, y(-10.0, -9.999_999_999_999_996)),
            (10.0, y(-15.0, -14.999_999_999_999_996)),
            (11.0, y(-15.0, -14.999_999_999_999_996)),
            (11.0, y(-20.0, -19.999_999_999_999_996)),
            (14.0, y(-20.0, -19.999_999_999_999_996)),
        ];
        let n = pts.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % n]);
                Segment::line(p(a.0, a.1), p(b.0, b.1))
            })
            .collect();
        with_holes(segs, vec![])
    };
    let family = LineFamily::new(2.356_194_490_192_345, p(0.0, 0.0), 0.0, 1.5, &[]).unwrap();
    let nominal = run(std::slice::from_ref(&family), &wall(true)).unwrap();
    assert!(!nominal.is_empty());
    let lines: Vec<[f64; 4]> = nominal
        .iter()
        .map(|m| match *m {
            Mark::Line { a, b } => [a.x, a.y, b.x, b.y],
            Mark::Dot { .. } => panic!("a continuous family must not produce dots"),
        })
        .collect();
    let drawn = run(std::slice::from_ref(&family), &wall(false)).unwrap();
    assert_marks(&drawn, &lines, &[], 1e-9);
}
