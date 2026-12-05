// Written for solidcorex. Apache-2.0.
//! Tangent touches in [`scx_planar::find_profiles`] (research 79 `SK12`): a line or a circle
//! made tangent to a circle (by a solver, or by construction in floating point) touches it
//! only to within rounding, on either side of exact. Within the resolution the touch is one
//! point of both curves and cuts them there (the pin's #588 lesson), so the regions it closes
//! are found. Every expected area is a closed form; the offsets put the touch a rounding
//! inside, exactly on, or a rounding outside.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{ProfilesError, RegionBooleanError, Segment, find_profiles};

fn res(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn circle(x: f64, y: f64, r: f64) -> Segment {
    Segment::circle(p(x, y), r, Sense::Forward)
}

/// The profiles' areas, least first.
fn areas_at(pieces: &[Segment], r: f64) -> Result<Vec<f64>, ProfilesError> {
    let found = find_profiles(pieces, res(r), &mut Budget::unlimited(), &Stop::new())?;
    let mut a: Vec<f64> = found.profiles.iter().map(|q| q.region.area()).collect();
    a.sort_by(f64::total_cmp);
    Ok(a)
}

fn assert_areas(got: &[f64], want: &[f64], tol: f64, case: &str) {
    let mut want = want.to_vec();
    want.sort_by(f64::total_cmp);
    assert_eq!(got.len(), want.len(), "{case}: {got:?} vs {want:?}");
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() <= tol, "{case}: {got:?} vs {want:?}");
    }
}

/// Offsets of a touch from exact: a rounding or a solver's residual inside, none, outside.
const OFFSETS: [f64; 7] = [-1e-9, -1e-12, -1e-15, 0.0, 1e-15, 1e-12, 1e-9];

#[test]
fn lines_tangent_to_two_circles_close_the_band_between_them() {
    // The pin's `solver_tangencies_split_profiles` scene: two circles and their two outer
    // tangents, drawn past the tangent points. The band is the hull less the two discs.
    for (r1, r2, d) in [(15.0_f64, 8.0, 40.0), (20.0, 10.0, 50.0), (7.3, 7.3, 21.1)] {
        let alpha = fmath::asin((r1 - r2) / d);
        let (s, c) = fmath::sin_cos(alpha);
        let tangent_len = (d * d - (r1 - r2) * (r1 - r2)).sqrt();
        let hull =
            r1 * r1 * (PI / 2.0 + alpha) + r2 * r2 * (PI / 2.0 - alpha) + (r1 + r2) * tangent_len;
        let (d1, d2) = (PI * r1 * r1, PI * r2 * r2);
        for off in OFFSETS {
            let mut pieces = vec![circle(0.0, 0.0, r1), circle(d, 0.0, r2)];
            for side in [1.0, -1.0] {
                // The unit normal from the centres to the tangent, and the line along it.
                let n = (s, side * c);
                let dir = (c, -side * s);
                let t1 = (n.0 * (r1 + off), n.1 * (r1 + off));
                let t2 = (d + n.0 * (r2 + off), n.1 * (r2 + off));
                pieces.push(Segment::line(
                    p(t1.0 - 5.0 * dir.0, t1.1 - 5.0 * dir.1),
                    p(t2.0 + 5.0 * dir.0, t2.1 + 5.0 * dir.1),
                ));
            }
            let case = format!("r {r1}, {r2}, offset {off}");
            let got = areas_at(&pieces, 1e-4).unwrap_or_else(|e| panic!("{case}: {e}"));
            assert_areas(&got, &[d1, d2, hull - d1 - d2], 1e-6 * hull, &case);
        }
    }
}

fn square() -> Vec<Segment> {
    let c = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)];
    (0..4)
        .map(|k| Segment::line(c[k], c[(k + 1) % 4]))
        .collect()
}

#[test]
fn a_circle_on_a_square_side_is_its_own_profile_and_one_inside_is_a_pinch() {
    let r: f64 = 3.7;
    let disc = PI * r * r;
    for off in OFFSETS {
        // Inside: the disc touches the top side from below; the square less the disc is
        // pinched at the touch, which no region holds: refused by name, never guessed.
        let mut pieces = square();
        pieces.push(circle(5.0, 10.0 - r - off, r));
        let case = format!("inside, offset {off}");
        let e = areas_at(&pieces, 1e-4).unwrap_err();
        assert_eq!(
            e,
            ProfilesError::Arrangement(RegionBooleanError::Pinched),
            "{case}"
        );
        // Outside: the disc sits on the top side.
        let mut pieces = square();
        pieces.push(circle(5.0, 10.0 + r + off, r));
        let case = format!("outside, offset {off}");
        let got = areas_at(&pieces, 1e-4).unwrap_or_else(|e| panic!("{case}: {e}"));
        // The touch is a vertex of both curves, up to the offset off either: the square's
        // area moves by at most its side times the offset.
        assert_areas(&got, &[disc, 100.0], 1e-7, &case);
    }
}

#[test]
fn circles_tangent_within_the_resolution_touch_at_one_point_or_pinch() {
    for off in OFFSETS {
        // Outside each other: two discs.
        let pieces = [circle(0.0, 0.0, 5.0), circle(8.0 + off, 0.0, 3.0)];
        let case = format!("outside, offset {off}");
        let got = areas_at(&pieces, 1e-4).unwrap_or_else(|e| panic!("{case}: {e}"));
        assert_areas(&got, &[25.0 * PI, 9.0 * PI], 1e-7, &case);
        // One inside the other, touching at (5, 0): the crescent is pinched at the touch,
        // refused by name.
        let pieces = [circle(0.0, 0.0, 5.0), circle(2.0 + off, 0.0, 3.0)];
        let case = format!("inside, offset {off}");
        let e = areas_at(&pieces, 1e-4).unwrap_err();
        assert_eq!(
            e,
            ProfilesError::Arrangement(RegionBooleanError::Pinched),
            "{case}"
        );
    }
}

#[test]
fn curves_further_apart_than_the_resolution_do_not_touch() {
    let r: f64 = 3.7;
    let disc = PI * r * r;
    // 3e-4 clear of the top side at a resolution of 1e-4: the disc stands apart.
    let mut pieces = square();
    pieces.push(circle(5.0, 10.0 + r + 3e-4, r));
    let got = areas_at(&pieces, 1e-4).unwrap();
    assert_areas(&got, &[disc, 100.0], 1e-9, "clear");
    // 3e-4 across it: two crossings 0.094 apart, the lens between them a region of its own,
    // its area the circular segment of height h, r^2 acos((r - h) / r) - (r - h) sqrt(2 r h - h^2).
    let h: f64 = 3e-4;
    let lens = r * r * fmath::acos((r - h) / r) - (r - h) * (2.0 * r * h - h * h).sqrt();
    let mut pieces = square();
    pieces.push(circle(5.0, 10.0 + r - h, r));
    let got = areas_at(&pieces, 1e-4).unwrap();
    assert_areas(&got, &[lens, disc - lens, 100.0 - lens], 1e-9, "across");
}

#[test]
fn a_touch_at_the_resolution_itself_is_refused_by_name() {
    // The gap is the resolution to within rounding: whether it is within it is not certified.
    let mut pieces = square();
    pieces.push(circle(5.0, 10.0 + 3.7 + 1e-4, 3.7));
    let e = areas_at(&pieces, 1e-4).unwrap_err();
    assert_eq!(
        e,
        ProfilesError::Arrangement(RegionBooleanError::TouchAtResolution)
    );
}

/// [`scx_planar::touching_pairs`] lists a hole tangent to the outer loop's side even where
/// another hole crosses it, which [`scx_planar::Region::new`] reports first: a 10 x 10 square,
/// a circle of radius 1 about (5, 1) touching its bottom side, and one of radius 1 about
/// (9.5, 5) crossing its right side.
#[test]
fn touching_pairs_lists_a_touch_beside_a_crossing() {
    let square = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let holes = vec![vec![circle(5.0, 1.0, 1.0)], vec![circle(9.5, 5.0, 1.0)]];
    assert!(matches!(
        scx_planar::Region::new(square.clone(), holes.clone(), res(1e-6)),
        Err(scx_planar::PlanarError::Crossing { .. })
    ));
    let pairs = scx_planar::touching_pairs(square, holes, res(1e-6)).unwrap();
    let hole = |i| scx_planar::LoopId::Hole(i);
    assert_eq!(pairs.len(), 1, "{pairs:?}");
    assert_eq!(pairs[0].0.in_loop, scx_planar::LoopId::Outer);
    assert_eq!(pairs[0].0.segment, 0);
    assert_eq!(pairs[0].1.in_loop, hole(0));
}
