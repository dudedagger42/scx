// Written for solidcorex. Apache-2.0.
//! The pin's interior start point (row PF1053 step 2): the local solve from the middles of a
//! pair of pieces converges onto the curve where the surfaces cross, and gives nothing where
//! their normals are parallel or the curve lies outside an extent.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use super::super::interior::start;
use super::super::pieces::{Candidates, PiecePair};
use super::rims::{Patch, TOL, floor, frames, place, res, wall};

/// The start from the middles of the pieces of `a` over `ua` and of `b` over `ub`.
fn from(a: &Patch, ua: [f64; 4], b: &Patch, ub: [f64; 4]) -> Option<(Point3, [Point2; 2])> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let c = Candidates::new(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        [Accuracy::ZERO; 2],
        res(),
        &mut budget,
        &stop,
    )
    .unwrap();
    let ext = |[x0, y0, x1, y1]: [f64; 4]| Extent2d::from_bounds(x0, y0, x1, y1).unwrap();
    let pair = PiecePair::new(
        c.piece_of_a(ext(ua)).unwrap(),
        c.piece_of_b(ext(ub)).unwrap(),
    );
    start([&a.0, &b.0], [&a.1, &b.1], &pair, c.tolerance())
}

#[test]
fn a_floor_and_a_wall_meet_on_the_plane_between_the_middles() {
    for f in frames() {
        let a = floor(&f, [-1.0, 1.0], [-1.0, 1.0], 0.0);
        let b = wall(&f, [-1.0, 1.0], [-1.0, 1.0]);
        // Middles (0.6, 0.65, 0) and (-0.5, 0, 0): the plane between them is x = 0.05.
        let (p, [ua, ub]) = from(&a, [0.2, 0.3, 1.0, 1.0], &b, [-1.0, -0.5, 0.0, 0.5]).unwrap();
        assert!(p.distance(place(&f, [0.05, 0.0, 0.0])) < TOL, "{p:?}");
        assert!((ua.x - 0.05).abs() < TOL && ua.y.abs() < TOL, "{ua:?}");
        assert!((ub.x - 0.05).abs() < TOL && ub.y.abs() < TOL, "{ub:?}");
    }
}

#[test]
fn parallel_floors_have_no_start() {
    for f in frames() {
        let a = floor(&f, [-1.0, 1.0], [-1.0, 1.0], 0.0);
        let b = floor(&f, [-1.0, 1.0], [-1.0, 1.0], 1.0);
        assert!(from(&a, [-1.0, -1.0, 1.0, 1.0], &b, [-1.0, -1.0, 1.0, 1.0]).is_none());
    }
}

#[test]
fn a_wall_above_the_floor_has_no_start() {
    // The line where their planes cross, z = 0, is below the wall's extent: every step is
    // held at its side, and the solve gives up after the pin's three.
    for f in frames() {
        let a = floor(&f, [-1.0, 1.0], [-1.0, 1.0], 0.0);
        let b = wall(&f, [-1.0, 1.0], [0.5, 1.0]);
        assert!(from(&a, [-1.0, -1.0, 1.0, 1.0], &b, [-1.0, 0.5, 1.0, 1.0]).is_none());
    }
}
