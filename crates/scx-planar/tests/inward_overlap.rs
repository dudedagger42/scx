// Written for solidcorex. Apache-2.0.
//! [`inward_bound`] and [`regions_overlap`] (LP3-C, LP3-D) against closed forms: the
//! least `(p - at) . d` over known polygons, a disc, an ellipse and a cubic's hull, and the
//! area-sharing test on overlapping, nested, touching and apart regions. The pin's
//! `regions_overlap_only_where_they_share_area` cases are ported as the overlap cases.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::{
    InwardBoundError, Region, RegionBooleanError, Segment, inward_bound, inward_bound_along,
    regions_overlap,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-7)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn rect(a: Point2, b: Point2) -> Region {
    region(poly(&[a, p(b.x, a.y), b, p(a.x, b.y)]), vec![])
}

fn disc(c: Point2, r: f64) -> Region {
    region(vec![Segment::circle(c, r, Sense::Forward)], vec![])
}

#[track_caller]
fn below(got: f64, exact: f64) {
    assert!(got <= exact, "{got} is above the exact {exact}");
    assert!(
        exact - got <= 1e-12 * exact.abs().max(1.0),
        "{got} far below {exact}"
    );
}

/// A 4 by 2 rectangle from (1, 1): along +x from (3, 2) the least is 1 - 3 = -2; along the
/// diagonal (1, 1) from (5, 5), the corner (1, 1) gives -8; from (0, 2) along +x every point
/// is ahead, so the bound is capped at 0.
#[test]
fn a_rectangle_s_bound_is_its_nearest_corner() {
    let r = rect(p(1.0, 1.0), p(5.0, 3.0));
    below(
        inward_bound(&r, p(3.0, 2.0), Vec2::new(1.0, 0.0)).unwrap(),
        -2.0,
    );
    below(
        inward_bound(&r, p(5.0, 5.0), Vec2::new(1.0, 1.0)).unwrap(),
        -8.0,
    );
    assert_eq!(
        inward_bound(&r, p(0.0, 2.0), Vec2::new(1.0, 0.0)).unwrap(),
        0.0
    );
}

/// A triangle (0, 0), (6, 0), (0, 3): along (-1, -2) from the origin both (6, 0) and (0, 3)
/// give the least, -6.
#[test]
fn a_triangle_s_bound_is_its_extreme_vertex() {
    let r = region(poly(&[p(0.0, 0.0), p(6.0, 0.0), p(0.0, 3.0)]), vec![]);
    below(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(-1.0, -2.0)).unwrap(),
        -6.0,
    );
}

/// A disc of radius 2 about (3, 4): along a unit direction from its centre the least is -2;
/// along a direction of length 5 it is -10.
#[test]
fn a_disc_s_bound_is_its_radius() {
    let r = disc(p(3.0, 4.0), 2.0);
    below(
        inward_bound(&r, p(3.0, 4.0), Vec2::new(0.6, 0.8)).unwrap(),
        -2.0,
    );
    below(
        inward_bound(&r, p(3.0, 4.0), Vec2::new(3.0, 4.0)).unwrap(),
        -10.0,
    );
}

/// A half disc (an arc and its chord): the arc is bounded by its whole circle, so along
/// -y from the centre the bound is -r though the half disc lies above y = 0: proved, not
/// tight (the pin's bound, kept).
#[test]
fn an_arc_is_bounded_by_its_circle() {
    let r = region(
        vec![
            Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(-1.0, 0.0), Sense::Forward),
            Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        ],
        vec![],
    );
    below(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap(),
        -1.0,
    );
    let down = inward_bound(&r, p(0.0, 0.0), Vec2::new(0.0, -1.0)).unwrap();
    below(down, -1.0);
}

/// An ellipse of semi-axes 3 (along (1, 1)/sqrt 2) and 1, as two arcs: along d its least is
/// `-sqrt((A . d)^2 + (B . d)^2)`; along x that is -sqrt(4.5 + 0.5) = -sqrt 5.
#[test]
fn an_ellipse_s_bound_is_its_support() {
    let h = 3.0 / 2f64.sqrt();
    let major = Vec2::new(h, h);
    let ratio = 1.0 / 3.0;
    let a = p(h, h);
    let b = p(-h, -h);
    let r = region(
        vec![
            Segment::ellipse(p(0.0, 0.0), major, ratio, [a, b], Sense::Forward),
            Segment::ellipse(p(0.0, 0.0), major, ratio, [b, a], Sense::Forward),
        ],
        vec![],
    );
    below(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        -(5f64.sqrt()),
    );
}

/// A cubic's controls bound it: a loop of a line and a cubic bulging to y = -0.75 (controls
/// at y = -1), bounded along +y by -1.
#[test]
fn a_cubic_is_bounded_by_its_controls() {
    let r = region(
        vec![
            Segment::cubic(p(0.0, 0.0), p(1.0, -1.0), p(2.0, -1.0), p(3.0, 0.0)),
            Segment::line(p(3.0, 0.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let got = inward_bound(&r, p(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
    below(got, -1.0);
}

/// The holes do not count: the outline is the outer loop.
#[test]
fn holes_are_inside_the_outline() {
    let hole: Vec<Segment> = vec![Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed)];
    let r = region(
        poly(&[p(-2.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-2.0, 2.0)]),
        vec![hole],
    );
    below(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        -2.0,
    );
}

/// Along `(x . radial, y . radial)` for a frame turned in 3-D: x = (0, 1, 0), y = (0, 0, 1),
/// radial = (5, 1, 0) reads as (1, 0).
#[test]
fn along_a_radial_in_three_d() {
    let r = rect(p(1.0, 1.0), p(5.0, 3.0));
    let got = inward_bound_along(
        &r,
        p(3.0, 2.0),
        [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
        Vec3::new(5.0, 1.0, 0.0),
    )
    .unwrap();
    below(got, -2.0);
}

#[test]
fn not_finite_is_refused() {
    let r = rect(p(0.0, 0.0), p(1.0, 1.0));
    assert_eq!(
        inward_bound(&r, p(f64::NAN, 0.0), Vec2::new(1.0, 0.0)),
        Err(InwardBoundError::NotFinite)
    );
    assert_eq!(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(f64::INFINITY, 0.0)),
        Err(InwardBoundError::NotFinite)
    );
    assert_eq!(
        inward_bound(&r, p(0.0, 0.0), Vec2::new(1e308, 1e308)),
        Err(InwardBoundError::NotFinite)
    );
}

fn overlap(a: &Region, b: &Region) -> Result<bool, RegionBooleanError> {
    regions_overlap(a, b, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The pin's `regions_overlap_only_where_they_share_area`: crossing, nested either way and
/// equal regions share area; side by side, corner to corner and apart they do not; a
/// region in another's hole does not; a disc over a square's corner does.
#[test]
fn regions_overlap_only_where_they_share_area() {
    let sq = rect(p(0.0, 0.0), p(4.0, 4.0));
    let wide = rect(p(-1.0, 1.0), p(5.0, 3.0));
    let inner = rect(p(1.0, 1.0), p(3.0, 3.0));
    assert_eq!(overlap(&sq, &wide), Ok(true));
    assert_eq!(overlap(&sq, &inner), Ok(true));
    assert_eq!(overlap(&inner, &sq), Ok(true));
    assert_eq!(overlap(&sq, &sq.clone()), Ok(true));
    assert_eq!(overlap(&sq, &rect(p(4.0, 0.0), p(8.0, 4.0))), Ok(false));
    assert_eq!(overlap(&sq, &rect(p(4.0, 4.0), p(6.0, 6.0))), Ok(false));
    assert_eq!(overlap(&sq, &rect(p(10.0, 10.0), p(12.0, 12.0))), Ok(false));
    let framed = region(
        poly(&[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]),
        vec![poly(&[p(0.5, 0.5), p(0.5, 3.5), p(3.5, 3.5), p(3.5, 0.5)])],
    );
    assert_eq!(overlap(&framed, &inner), Ok(false));
    assert_eq!(overlap(&sq, &disc(p(4.0, 4.0), 1.0)), Ok(true));
    // thinner than any band: two slivers 1e-6 wide, one on the other, still share area
    let thin = rect(p(0.0, 0.0), p(1.0, 1e-6));
    assert_eq!(overlap(&thin, &thin.clone()), Ok(true));
}

#[test]
fn an_ellipse_is_read_off_chords() {
    let major = Vec2::new(2.0, 0.0);
    let e = region(
        vec![
            Segment::ellipse(
                p(0.0, 0.0),
                major,
                0.5,
                [p(2.0, 0.0), p(-2.0, 0.0)],
                Sense::Forward,
            ),
            Segment::ellipse(
                p(0.0, 0.0),
                major,
                0.5,
                [p(-2.0, 0.0), p(2.0, 0.0)],
                Sense::Forward,
            ),
        ],
        vec![],
    );
    // no longer refused (PF1037): the ellipse's chords decide the overlap
    assert_eq!(overlap(&e, &rect(p(0.0, 0.0), p(1.0, 1.0))), Ok(true));
    assert_eq!(overlap(&e, &rect(p(5.0, 5.0), p(6.0, 6.0))), Ok(false));
}

/// The pin's `regions_overlap_decides_pieces_inside_the_box_of_a_slanted_edge`: past, under
/// and across the slant `x + y = 4` of a right triangle, and the triangle drawn 1 and 4 up its
/// upright leg (sharing area, then a corner only).
#[test]
fn regions_overlap_decides_pieces_inside_the_box_of_a_slanted_edge() {
    let tri = |at: f64| region(poly(&[p(0.0, at), p(4.0, at), p(0.0, at + 4.0)]), vec![]);
    let beyond = rect(p(2.5, 2.5), p(3.5, 3.5));
    let under = rect(p(0.5, 0.5), p(1.5, 1.5));
    let across = rect(p(1.5, 1.5), p(2.5, 2.5));
    assert_eq!(overlap(&tri(0.0), &beyond), Ok(false));
    assert_eq!(overlap(&beyond, &tri(0.0)), Ok(false));
    assert_eq!(overlap(&tri(0.0), &under), Ok(true));
    assert_eq!(overlap(&under, &tri(0.0)), Ok(true));
    assert_eq!(overlap(&tri(0.0), &across), Ok(true));
    assert_eq!(overlap(&tri(0.0), &tri(1.0)), Ok(true));
    assert_eq!(overlap(&tri(0.0), &tri(4.0)), Ok(false));
}

/// The pin's `regions_overlap_caps_a_long_near_parallel_gap`: two 128 mm edges 0.75e-6 apart.
/// The pin stops at its piece cap and answers undecided; the certified intersect decides it:
/// no shared area.
#[test]
fn regions_overlap_decides_a_long_near_parallel_gap() {
    let low = rect(p(0.0, 0.0), p(128.0, 1.0));
    let high = rect(p(0.0, 1.0 + 0.75e-6), p(128.0, 2.0));
    assert_eq!(overlap(&low, &high), Ok(false));
}

/// The pin's `regions_overlap_thin_regions_touching_along_an_edge_share_no_area`: two slivers
/// 0.25e-6 thick stacked on a shared edge share no area; a square shares area with itself.
#[test]
fn regions_overlap_thin_regions_touching_along_an_edge_share_no_area() {
    let low = rect(p(0.0, 0.0), p(2.0, 0.25e-6));
    let high = rect(p(0.0, 0.25e-6), p(2.0, 0.5e-6));
    assert_eq!(overlap(&low, &high), Ok(false));
    let sq = rect(p(0.0, 0.0), p(2.0, 2.0));
    assert_eq!(overlap(&sq, &sq.clone()), Ok(true));
}
