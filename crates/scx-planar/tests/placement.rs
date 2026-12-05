// Written for solidcorex. Apache-2.0.
//! `placement` (`PT27`) judged against loops whose relation is known by construction: nested
//! and disjoint circles and polygons, a loop along itself, loops that cross, and the refusals;
//! `loop_nearest` (the pin's `Loop2::nearest`) against distances known in closed form.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{LoopPlacement, PlacementError, Segment, loop_nearest, placement};

const TOL: f64 = 1e-7;

fn circle(r: f64, c: (f64, f64)) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(c.0, c.1), r, Sense::Forward)]
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    let c = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect()
}

#[test]
fn nested_and_disjoint_circles() {
    assert_eq!(
        placement(&circle(2.0, (0.0, 0.0)), &circle(5.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Inside)
    );
    assert_eq!(
        placement(&circle(5.0, (0.0, 0.0)), &circle(2.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Outside)
    );
    assert_eq!(
        placement(&circle(1.0, (20.0, 0.0)), &circle(2.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Outside)
    );
}

#[test]
fn a_loop_is_along_itself_and_along_a_reversed_copy() {
    assert_eq!(
        placement(&circle(3.0, (1.0, 1.0)), &circle(3.0, (1.0, 1.0)), TOL),
        Ok(LoopPlacement::Coincident)
    );
    let a = rect(0.0, 0.0, 4.0, 3.0);
    assert_eq!(placement(&a, &a, TOL), Ok(LoopPlacement::Coincident));
    let back: Vec<Segment> = a.iter().rev().map(Segment::reversed).collect();
    assert_eq!(placement(&a, &back, TOL), Ok(LoopPlacement::Coincident));
    // Within the distance counts as along.
    assert_eq!(
        placement(
            &circle(3.0, (0.0, 0.0)),
            &circle(3.0 + 0.5 * TOL, (0.0, 0.0)),
            TOL
        ),
        Ok(LoopPlacement::Coincident)
    );
    assert_eq!(
        placement(
            &circle(3.0, (0.0, 0.0)),
            &circle(3.0 + 3.0 * TOL, (0.0, 0.0)),
            TOL
        ),
        Ok(LoopPlacement::Inside)
    );
}

#[test]
fn loops_that_meet_in_places_cross() {
    // Two circles of radius 3 whose centres are 4 apart cut each other twice.
    assert_eq!(
        placement(&circle(3.0, (0.0, 0.0)), &circle(3.0, (4.0, 0.0)), TOL),
        Ok(LoopPlacement::Crossing)
    );
    // Overlapping rectangles.
    assert_eq!(
        placement(&rect(0.0, 0.0, 4.0, 4.0), &rect(2.0, 2.0, 6.0, 6.0), TOL),
        Ok(LoopPlacement::Crossing)
    );
    // A rectangle sharing one side with a bigger one touches it along part only.
    assert_eq!(
        placement(&rect(0.0, 0.0, 2.0, 2.0), &rect(0.0, 0.0, 4.0, 4.0), TOL),
        Ok(LoopPlacement::Crossing)
    );
}

#[test]
fn polygons_and_a_circle_inside_one_another() {
    assert_eq!(
        placement(&circle(1.0, (0.0, 0.0)), &rect(-2.0, -2.0, 2.0, 2.0), TOL),
        Ok(LoopPlacement::Inside)
    );
    assert_eq!(
        placement(&rect(-1.0, -1.0, 1.0, 1.0), &circle(3.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Inside)
    );
    // The square holds the circle: it is clear of it and not held by it.
    assert_eq!(
        placement(&rect(-5.0, -5.0, 5.0, 5.0), &circle(3.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Outside)
    );
    assert_eq!(
        placement(&circle(3.0, (0.0, 0.0)), &rect(-3.0, -3.0, 3.0, 3.0), TOL),
        Ok(LoopPlacement::Crossing)
    );
}

#[test]
fn an_arc_is_held_by_the_circle_it_is_cut_from() {
    // The upper half of the unit circle, closed by its diameter, against the circle: the arc
    // runs along it, the diameter lies inside.
    let half = vec![
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(-1.0, 0.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(-1.0, 0.0), Point2::new(1.0, 0.0)),
    ];
    assert_eq!(
        placement(&half, &circle(1.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Crossing)
    );
    let small = vec![
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(0.5, 0.0),
            Point2::new(-0.5, 0.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(-0.5, 0.0), Point2::new(0.5, 0.0)),
    ];
    assert_eq!(
        placement(&small, &circle(1.0, (0.0, 0.0)), TOL),
        Ok(LoopPlacement::Inside)
    );
}

#[test]
fn refusals_are_named() {
    let c = circle(1.0, (0.0, 0.0));
    assert_eq!(placement(&c, &c, 0.0), Err(PlacementError::Tolerance));
    assert_eq!(placement(&c, &c, f64::NAN), Err(PlacementError::Tolerance));
    assert_eq!(placement(&[], &c, TOL), Err(PlacementError::Size));
    let cubic = vec![Segment::cubic(
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 2.0),
        Point2::new(2.0, 2.0),
        Point2::new(3.0, 0.0),
    )];
    assert_eq!(
        placement(&cubic, &c, TOL),
        Err(PlacementError::NotLineOrArc)
    );
}

#[test]
fn a_segment_knows_its_distance_to_a_point() {
    let line = Segment::line(Point2::new(0.0, 0.0), Point2::new(4.0, 0.0));
    assert_eq!(line.distance_to(Point2::new(2.0, 3.0)), Some(3.0));
    assert_eq!(line.distance_to(Point2::new(7.0, 4.0)), Some(5.0));
    let arc = Segment::arc(
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(-1.0, 0.0),
        Sense::Forward,
    );
    assert!((arc.distance_to(Point2::new(0.0, 3.0)).unwrap() - 2.0).abs() < 1e-12);
    assert!(
        (arc.distance_to(Point2::new(0.0, -3.0)).unwrap() - (1.0f64 + 9.0).sqrt()).abs() < 1e-12
    );
}

/// The pin's `Loop2::nearest`: the least distance between two loops, closed forms. Squares 3
/// apart side to side; a circle of radius 1 about (5, 0.5) beside the square [0, 2]² (its
/// nearest point the side x = 2, so 5 - 1 - 2); the same circle beside the square's corner
/// when moved to (5, 5) (|(5, 5) - (2, 2)| - 1 = 3√2 - 1); half circles whose nearest point
/// is inside the arc and at its end; loops that cross or touch are zero; nested circles 1 and 3 about one centre are 2.
#[test]
fn the_least_distance_between_two_loops() {
    let near = |a: &[Segment], b: &[Segment]| loop_nearest(a, b, TOL).unwrap();
    let close = |got: f64, want: f64| assert!((got - want).abs() <= 1e-12, "{got} vs {want}");
    let sq = rect(0.0, 0.0, 2.0, 2.0);
    close(near(&sq, &rect(5.0, 0.0, 7.0, 2.0)), 3.0);
    close(near(&sq, &circle(1.0, (5.0, 0.5))), 2.0);
    close(near(&circle(1.0, (5.0, 5.0)), &sq), 3.0 * 2f64.sqrt() - 1.0);
    // half the circle of radius 1 about (5, -2), closed by its diameter: the upper half comes
    // nearest the square's corner (2, 0) inside the arc, on the line to its centre
    // (sqrt(13) - 1); the lower half at the arc's end (4, -2), sqrt(8) away
    let half = |sense: Sense| {
        vec![
            Segment::arc(
                Point2::new(5.0, -2.0),
                Point2::new(6.0, -2.0),
                Point2::new(4.0, -2.0),
                sense,
            ),
            Segment::line(Point2::new(4.0, -2.0), Point2::new(6.0, -2.0)),
        ]
    };
    close(near(&half(Sense::Forward), &sq), 13f64.sqrt() - 1.0);
    close(near(&half(Sense::Reversed), &sq), 8f64.sqrt());
    assert_eq!(near(&sq, &rect(1.0, 1.0, 3.0, 3.0)), 0.0);
    assert_eq!(near(&sq, &rect(2.0, 0.0, 4.0, 2.0)), 0.0);
    close(
        near(&circle(1.0, (0.0, 0.0)), &circle(3.0, (0.0, 0.0))),
        2.0,
    );
}

/// `loop_nearest` refuses what `placement` refuses before it places.
#[test]
fn the_least_distance_refuses_as_the_placement() {
    let c = circle(1.0, (0.0, 0.0));
    assert_eq!(loop_nearest(&c, &c, 0.0), Err(PlacementError::Tolerance));
    assert_eq!(loop_nearest(&[], &c, TOL), Err(PlacementError::Size));
    let cubic = vec![Segment::cubic(
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 2.0),
        Point2::new(2.0, 2.0),
        Point2::new(3.0, 0.0),
    )];
    assert_eq!(
        loop_nearest(&c, &cubic, TOL),
        Err(PlacementError::NotLineOrArc)
    );
}
