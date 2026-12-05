// Written for solidcorex. Apache-2.0.
//! A four-sided round whose support or end faces are spheres or tori, taken off by
//! `blend::remove` (`delete_faces`' four-run collapse), as the pin's `FilletRemoval` takes
//! a fillet off any four neighbours (`blend/fillet_removal.rs`, `remove_face`). The bodies
//! are a quarter turn of a profile about the world's z, so the volumes are Pappus's:
//! the turn's angle times the profile's first moment about the axis.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use common::{class, doc, with_cx};
use scx_brep::Brep;
use scx_check::Class;
use scx_local::blend::{FilletChain, Recognised, RoundKind, identify, remove};
use scx_make::{Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The profile `segs` (in `(rho, z)`) turned a quarter about the world's z; the face of
/// segment `round` is a round. It is one open chain of one torus, and removing it gives
/// `sharp` (the profile without the round, turned), a solid, the same bytes twice.
fn quarter_case(segs: Vec<Segment>, round: usize, sharp: f64) {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let Wall::Face(f) = m.faces.walls[0][round] else {
        panic!("{:?}", m.faces.walls[0][round]);
    };
    let chain: FilletChain = match with_cx(|cx| identify(&m.body, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    assert_eq!(chain.kinds(), &[RoundKind::Torus]);
    assert!(!chain.closed());
    let done = with_cx(|cx| remove(&m.body, std::slice::from_ref(&chain), cx)).unwrap();
    close(vol(&done.body), sharp);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), m.body.faces().len() - 1);
    let again = with_cx(|cx| remove(&m.body, &[chain], cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
}

/// The round of radius `r` inside the corner where the line `z = 0` meets the circle of
/// radius `big` about `(c, 0)` at `(c + big, 0)`: its centre is `big - r` from the circle's
/// and `r` above the line, at `rho = c + sqrt((big - r)^2 - r^2)`; it runs from its foot on
/// the line to its foot on the circle, less than half a turn, anticlockwise.
fn corner_round(c: f64, big: f64, r: f64) -> (Point2, Point2, Segment) {
    let a = ((big - r) * (big - r) - r * r).sqrt();
    let centre = p(c + a, r);
    let on_line = p(c + a, 0.0);
    let s = big / (big - r);
    let on_circle = p(c + a * s, r * s);
    (
        on_line,
        on_circle,
        Segment::arc(centre, on_line, on_circle, Sense::Forward),
    )
}

#[test]
fn a_round_between_a_plane_and_a_sphere_comes_off_to_the_quarter_ball() {
    // A quarter of a half ball of radius 10 on the plane z = 0, the foot rounded at 2: the
    // round is a torus, its supports the plane and the sphere, its ends the two caps.
    let big = 10.0;
    let (on_line, on_circle, round) = corner_round(0.0, big, 2.0);
    let segs = vec![
        Segment::line(p(0.0, 0.0), on_line),
        round,
        Segment::arc(p(0.0, 0.0), on_circle, p(0.0, big), Sense::Forward),
        Segment::line(p(0.0, big), p(0.0, 0.0)),
    ];
    // The quarter disc's first moment about the axis is big^3 / 3.
    quarter_case(segs, 1, FRAC_PI_2 * big * big * big / 3.0);
}

#[test]
fn a_round_between_a_plane_and_a_torus_comes_off_to_the_sharp_rim() {
    // A quarter turn of the square [0, 5] x [0, 5] with a quarter disc of radius 5 about
    // (5, 0) on its side: the disc turns into a torus on the plane z = 0, the foot rounded
    // at 1.
    let big = 5.0;
    let (on_line, on_circle, round) = corner_round(5.0, big, 1.0);
    let segs = vec![
        Segment::line(p(0.0, 0.0), on_line),
        round,
        Segment::arc(p(5.0, 0.0), on_circle, p(5.0, 5.0), Sense::Forward),
        Segment::line(p(5.0, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
    ];
    // The square's first moment is 5 * 25 / 2; the quarter disc's is its area times its
    // centroid's rho, 5 + 4 * 5 / (3 pi).
    let disc = PI * 25.0 / 4.0 * (5.0 + 20.0 / (3.0 * PI));
    quarter_case(segs, 1, FRAC_PI_2 * (62.5 + disc));
}
