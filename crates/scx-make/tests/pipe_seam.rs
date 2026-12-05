// Written for solidcorex. Apache-2.0.
//! A bent round pipe drilled near its outside, its seam placed round the pipe by turning the
//! profile: one solid, so one answer wherever the seam lies.
//!
//! The pipe's wall is a torus face that closes round the tube, with its seam as an edge the
//! face uses twice. The general intersector works the face in the torus's own period, which
//! starts on the outer equator, and cuts the drill's curve there. A seam on the equator cuts it
//! too; a seam anywhere else does not, and the two arcs are to be joined across it (the
//! Boolean failed: `loose_section`).
//!
//! **Truth.** Bend radius `R`, pipe radius `r`, bend `theta`: the pipe has `pi r^2 R theta`
//! (Pappus). The drill, of radius `c`, runs parallel to the bend's axis at distance `D` from
//! it. At height `y` the pipe is the ring of radii `R -+ w`, `w = sqrt(r^2 - y^2)`; the drill's
//! disc is clear of the ring's hole (`D - c > R`), so the slice they share is the disc's
//! overlap with the circle of radius `R + w`: two circles' lens, in closed form. It starts at
//! `R + w = D - c`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// Bend radius, pipe radius, bend; the drill's distance from the bend's axis, radius, length.
const R: f64 = 3.0;
const SMALL: f64 = 1.0;
const BEND: f64 = FRAC_PI_2;
const D: f64 = 3.8;
const C: f64 = 0.5;
const H: f64 = 4.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The pipe from the origin along `z`, bent toward `+x` about `(R, 0, 0)`, its profile (and so
/// its seam) turned by `turn` round it.
fn pipe(turn: f64) -> Brep {
    let doc = Document::default();
    let circle = Segment::circle(Point2::new(0.0, 0.0), SMALL, Sense::Forward);
    let region = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(turn.cos(), turn.sin(), 0.0),
    )
    .unwrap();
    let path = Path::new(
        &[Piece::Arc {
            centre: Point3::new(R, 0.0, 0.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: Point3::new(0.0, 0.0, 0.0),
            angle: BEND,
        }],
        doc.resolution(),
    )
    .unwrap();
    sweep(
        &region,
        &at,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The drill, across the middle of the bend.
fn drill() -> Brep {
    let (s, c) = (0.5 * BEND).sin_cos();
    let at = Frame::new(
        Point3::new(R - D * c, -0.5 * H, D * s),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.6, 0.0, 0.8),
    )
    .unwrap();
    let doc = Document::default();
    cylinder(&at, mm(C), mm(H), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The overlap of discs of radii `p` and `q` whose centres are `d` apart, the circles crossing.
fn lens(d: f64, p: f64, q: f64) -> f64 {
    let a = ((d * d + p * p - q * q) / (2.0 * d * p)).clamp(-1.0, 1.0);
    let b = ((d * d + q * q - p * p) / (2.0 * d * q)).clamp(-1.0, 1.0);
    let k = (-d + p + q) * (d + p - q) * (d - p + q) * (d + p + q);
    p * p * a.acos() + q * q * b.acos() - 0.5 * k.max(0.0).sqrt()
}

/// The volume pipe and drill share (module docs). The lens opens like the 3/2 power of the
/// height past its start `y1`, so with `y = y1 - s^2` the integrand is smooth and Simpson's
/// rule converges fast.
fn common() -> f64 {
    let w1 = D - C - R;
    let y1 = (SMALL * SMALL - w1 * w1).sqrt();
    let f = |s: f64| {
        let y = y1 - s * s;
        2.0 * s * lens(D, C, R + (SMALL * SMALL - y * y).sqrt())
    };
    let n = 4096;
    let h = y1.sqrt() / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(k)))
        .sum();
    2.0 * (f(0.0) + f(y1.sqrt()) + inner) * h / 3.0
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn valid(body: &Brep) {
    let doc = Document::default();
    scx_check::contract(body, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{what}: {got} against {want}"
    );
}

#[test]
fn a_drilled_bend_is_the_same_wherever_its_seam_lies() {
    use BooleanOp::{Intersect, Subtract, Union};
    let b = drill();
    let (va, vb, i) = (PI * SMALL * SMALL * R * BEND, PI * C * C * H, common());
    // The seam on the bend's inside, half a turn from the period's start.
    let a = pipe(0.0);
    let both = run(&a, &b, Union, "a + b");
    valid(&both);
    close(volume(&both), va + vb - i, "a + b");
    for (what, x, y, op, want) in [
        ("b + a", &b, &a, Union, va + vb - i),
        ("a & b", &a, &b, Intersect, i),
        ("b & a", &b, &a, Intersect, i),
        ("a - b", &a, &b, Subtract, va - i),
        ("b - a", &b, &a, Subtract, vb - i),
    ] {
        close(volume(&run(x, y, op, what)), want, what);
    }
    // On the outside, at the period's start, where the seam edge cuts the curve; and between.
    for turn in [0.5, 0.125] {
        let what = format!("a & b, seam turned {turn}");
        close(
            volume(&run(&pipe(turn * TAU), &b, Intersect, &what)),
            i,
            &what,
        );
    }
}
