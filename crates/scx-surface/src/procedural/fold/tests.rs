// Written for solidcorex. Apache-2.0.
//! The swept arms of the pin's fold certificate: a line generator revolved past its range,
//! through and short of the axis, an extrusion's NURBS generator continued with and without
//! a turn, and the generators not proved.

use std::sync::Arc;

use scx_curve::{Curve, Ellipse, Line};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;

use super::*;
use crate::{Extrusion, Revolution};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The pin's cone: the line (2, 0, 0) to (1, 0, 3) about the z axis, `v` its parameter; it
/// meets the axis at `v = 2`.
fn cone() -> Procedural {
    let g =
        Curve::Line(Line::through(Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0)).unwrap());
    Procedural::new(Revolution::new(&g, ext(0.0, 1.0), Point3::ORIGIN, Vec3::Z).unwrap()).unwrap()
}

fn reason(c: FoldCertificate) -> Option<NotProvedReason> {
    match c {
        FoldCertificate::Proved => None,
        FoldCertificate::NotProved { reason, .. } => Some(reason),
    }
}

#[test]
fn a_line_revolved_past_its_range_short_of_the_axis_does_not_fold() {
    let s = cone();
    let natural = uv(0.0, 0.0, 1.0, 1.0);
    for merge in [
        uv(0.0, -0.5, 1.0, 1.5),
        uv(0.0, 0.0, 1.0, 1.9),
        uv(0.0, -3.0, 1.0, 1.0),
    ] {
        assert_eq!(
            s.certify_no_fold(natural, merge).unwrap(),
            FoldCertificate::Proved
        );
    }
}

#[test]
fn a_line_revolved_through_the_axis_is_not_proved() {
    let s = cone();
    let natural = uv(0.0, 0.0, 1.0, 1.0);
    let c = s.certify_no_fold(natural, uv(0.0, 0.0, 1.0, 2.5)).unwrap();
    assert_eq!(reason(c), Some(NotProvedReason::GeneratorTurns));
}

#[test]
fn a_continuation_along_the_sweep_alone_is_proved() {
    // the turn widened, the generator's range kept
    let s = cone();
    let c = s
        .certify_no_fold(uv(0.0, 0.0, 0.5, 1.0), uv(0.0, 0.0, 1.0, 1.0))
        .unwrap();
    assert_eq!(c, FoldCertificate::Proved);
}

#[test]
fn a_line_extruded_past_its_range_is_proved() {
    let g = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(1.0, 1.0, 0.0)).unwrap());
    let s = Procedural::new(Extrusion::new(&g, ext(0.0, 1.0), Vec3::Z, ext(0.0, 1.0)).unwrap())
        .unwrap();
    let c = s
        .certify_no_fold(uv(0.0, 0.0, 1.0, 1.0), uv(-1.0, 0.0, 2.0, 1.0))
        .unwrap();
    assert_eq!(c, FoldCertificate::Proved);
}

/// The extrusion along z of a NURBS generator on [0, 1] (a NURBS generator's range is its
/// domain; a smaller natural domain stands for the face before its continuation).
fn extruded(points: &[[f64; 3]], degree: usize) -> Procedural {
    let n = points.len();
    let inner = n - degree;
    let mut k = vec![0.0; degree + 1];
    k.extend((1..inner).map(|j| j as f64 / inner as f64));
    k.extend(vec![1.0; degree + 1]);
    let c = NurbsCurve::new(KnotVector::new(degree, k).unwrap(), points.to_vec(), None).unwrap();
    let g = Curve::Nurbs(Arc::new(c));
    Procedural::new(Extrusion::new(&g, ext(0.0, 1.0), Vec3::Z, ext(0.0, 2.0)).unwrap()).unwrap()
}

#[test]
fn a_nurbs_generator_continued_without_a_turn_is_proved() {
    let s = extruded(
        &[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [4.0, 0.0, 0.0],
        ],
        3,
    );
    let c = s
        .certify_no_fold(uv(0.2, 0.0, 0.8, 2.0), uv(0.05, 0.0, 0.95, 2.0))
        .unwrap();
    assert_eq!(c, FoldCertificate::Proved);
}

#[test]
fn a_nurbs_generator_continued_through_its_turn_is_not_proved() {
    // 4 t (1 - t) x: the generator runs out and back along x, its speed zero at t = 1/2
    let s = extruded(&[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 0.0]], 2);
    let c = s
        .certify_no_fold(uv(0.0, 0.0, 0.3, 2.0), uv(0.0, 0.0, 0.7, 2.0))
        .unwrap();
    let FoldCertificate::NotProved { at, .. } = c else {
        panic!("the turn at 1/2 is a fold");
    };
    assert!((0.3..=0.7).contains(&at[0]) && at[1] == 1.0, "{at:?}");
}

#[test]
fn a_conic_generator_continued_is_not_proved() {
    let e = Ellipse::new(
        Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(1.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let r = Revolution::new(
        &Curve::Ellipse(e),
        ext(0.0, core::f64::consts::FRAC_PI_2),
        Point3::ORIGIN,
        Vec3::Y,
    )
    .unwrap();
    let s = Procedural::new(r).unwrap();
    let natural = uv(0.0, 0.0, 1.0, 0.25);
    let c = s.certify_no_fold(natural, uv(0.0, 0.0, 1.0, 0.5)).unwrap();
    assert_eq!(reason(c), Some(NotProvedReason::Generator));
}
