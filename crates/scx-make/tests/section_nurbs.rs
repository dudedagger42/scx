// Written for solidcorex. Apache-2.0.
//! A plane section through a doubly curved NURBS face, against truth: a sphere held as the
//! NURBS image of its surface, cut by planes across it, gives the circles of the sphere at
//! those heights (the pin's `create_planar_section_curves`, which takes NURBS faces too).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The truth's closed form, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::sphere;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::check::{Tolerance, violations};

/// The sphere of radius `r` about the origin, its one face's surface swapped for the NURBS
/// image of the sphere over the face's uv box.
fn nurbs_sphere(r: f64) -> Brep {
    let doc = Document::default();
    let body = sphere(
        &Frame::WORLD,
        Length::from_mm(r),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let face = body.faces().next().unwrap();
    let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let id = face.id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft.finish(&doc).unwrap().0
}

/// A sphere of radius 5 held as NURBS, cut by the planes z = -3, 0, 2.5 and a tilted plane
/// through (0, 0, 1): each section is one valid face whose edges lie within the zone of the
/// sphere and of the plane, at the circle's radius `sqrt(25 - d^2)` from the foot of the
/// centre on the plane.
#[test]
fn a_plane_through_a_nurbs_sphere_cuts_its_circle() {
    let r = 5.0;
    let body = nurbs_sphere(r);
    assert!(matches!(
        body.faces().next().unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let planes = [
        (Point3::new(0.0, 0.0, -3.0), Vec3::new(0.0, 0.0, 1.0)),
        (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        (Point3::new(0.0, 0.0, 2.5), Vec3::new(0.0, 0.0, 1.0)),
        (Point3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.2, 1.0)),
    ];
    for (o, n) in planes {
        let frame = Frame::new(o, n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let unit = *frame.z();
        let d = (o - Point3::ORIGIN).dot(unit);
        let foot = Point3::ORIGIN + unit * d;
        let radius = (r * r - d * d).sqrt();
        let cut = scx_boolean::section(
            &body,
            &Surface::Plane(Plane::new(frame)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let bad = violations(&cut.body.edit(), Tolerance::default());
        assert!(bad.is_empty(), "{o:?}: {bad:?}");
        assert_eq!(cut.body.faces().len(), 1, "{o:?}");
        let mut worst = 0.0_f64;
        for e in cut.body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge");
            };
            for k in 0..=32 {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 32.0);
                let off_plane = (q - o).dot(unit);
                let off_circle = (q - foot).length() - radius;
                worst = worst.max(off_plane.abs()).max(off_circle.abs());
            }
        }
        println!("{o:?}: worst {worst:e}");
        assert!(worst <= zone, "{o:?}: {worst:e}");
    }
}
