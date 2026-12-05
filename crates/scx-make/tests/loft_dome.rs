// Written for solidcorex. Apache-2.0.
//! Lofts to a point with a tangent tip (the pin's `loft_to_point_tangent`, #24502): a dome whose
//! sections are the base scaled about the apex's foot by `sqrt(1 - (z / h)^2)`, so its volume is
//! 2/3 of the base's area times the height wherever the foot lies. Ported from the pin's
//! `a_loft_to_a_point_with_a_tangent_tip_is_a_dome` and `dome_wall_net`'s test.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{
    LoftError, LoftFaces, LoftRefusal, Section, dome_wall_net, loft_to_point_tangent,
};
use scx_make::{Made, MakeError};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn dome(section: Vec<Segment>, apex: [f64; 3]) -> Result<Made<LoftFaces>, MakeError> {
    let m = loft_to_point_tangent(
        &Section::new(level(0.0), section),
        Point3::new(apex[0], apex[1], apex[2]),
        &mut PlainCx::new().cx(&Document::default()),
    )?;
    assert_sound(&m.body);
    assert!(m.faces.start.is_some());
    assert_eq!(m.faces.end, None);
    Ok(m)
}

/// Valid, and no two faces cross.
fn assert_sound(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = scx_check::faces_cross(b, &mut cx).unwrap();
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

#[test]
fn a_walls_net_lifts_each_point_into_the_apexs_plane() {
    let normal = Vec3::new(0.0, 0.0, 1.0);
    let apex = Point3::new(1.0, 2.0, 5.0);
    let points = [Point3::new(3.0, 0.0, 0.0), Point3::new(0.0, 4.0, 0.0)];
    let (net, weights) = dome_wall_net(&points, Some(&[1.0, 0.5]), normal, apex);
    assert_eq!(
        net,
        vec![
            points[0],
            Point3::new(3.0, 0.0, 5.0),
            apex,
            points[1],
            Point3::new(0.0, 4.0, 5.0),
            apex,
        ]
    );
    assert_eq!(
        weights,
        vec![1.0, FRAC_1_SQRT_2, 1.0, 0.5, 0.5 * FRAC_1_SQRT_2, 0.5]
    );
    // No weights: every point weighs 1.
    assert_eq!(
        dome_wall_net(&points, None, normal, apex).1[3..],
        [1.0, FRAC_1_SQRT_2, 1.0]
    );
}

/// A circle of radius 5 to a point 5 above its centre is the hemisphere: 2/3 pi 5^3, and its
/// area the disk and half the sphere's.
#[test]
fn a_disk_to_a_point_its_radius_above_is_the_hemisphere() {
    let disk = vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)];
    let m = dome(disk, [0.0, 0.0, 5.0]).unwrap();
    assert_eq!(m.faces.walls.len(), 1);
    let got = measure(&m.body);
    assert_near(got.volume, 2.0 / 3.0 * PI * 125.0, 1e-9, "volume");
    assert_near(got.area, PI * 25.0 + 2.0 * PI * 25.0, 1e-9, "area");
}

/// A half disk and a square, which the pin domes (half the hemisphere; 2/3 x 100 x 6 = 400 over
/// the square's centre, off it, beside it and below it), are refused: their walls meet at the
/// apex all tangent to one plane, where the face-crossing check cannot decide them, as the
/// pointed loft refuses a section of more than one piece.
#[test]
fn a_section_of_more_than_one_piece_is_refused_as_undecided_at_the_apex() {
    let (a, b) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    let half = vec![
        Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, a),
    ];
    let square = || polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let cases = [
        (half, [0.0, 0.0, 5.0]),
        (square(), [5.0, 5.0, 6.0]),
        (square(), [8.0, 3.0, 6.0]),
        (square(), [14.0, 5.0, -6.0]),
    ];
    for (section, apex) in cases {
        match dome(section, apex) {
            Err(MakeError::Loft(LoftError::Refused(LoftRefusal::ApexUndecided))) => {}
            other => panic!("to {apex:?}: {:?}", other.map(|m| m.faces)),
        }
    }
}

/// An apex in the base's plane is refused, as the pointed loft refuses it.
#[test]
fn an_apex_in_the_bases_plane_is_refused() {
    let disk = vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)];
    match dome(disk, [3.0, 4.0, 0.0]) {
        Err(MakeError::Loft(LoftError::Refused(
            LoftRefusal::ApexNotAhead | LoftRefusal::StepInPlane,
        ))) => {}
        other => panic!("{:?}", other.map(|m| m.faces)),
    }
}
