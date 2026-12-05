// Written for solidcorex. Apache-2.0.
//! `outline_cuts` (the pin's ops `measure::Body::outline_cuts` tests,
//! `solidcore-ops/src/measure.rs`): where the rim of a set of faces cuts an outline in a plane.
//! A meeting inside a rim edge is cut on the face across it; one at a vertex is cut once.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqRefusal, outline_cuts};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cut_sphere};

fn cuts(
    body: &Brep,
    faces: &[FaceId],
    outline: &Curve,
    interval: [f64; 2],
    on: [f64; 3],
    normal: [f64; 3],
) -> Result<Vec<f64>, BodyqError> {
    outline_cuts(
        body,
        faces,
        outline,
        &Extent1d::new(interval[0], interval[1]).unwrap(),
        Point3::new(on[0], on[1], on[2]),
        Vec3::new(normal[0], normal[1], normal[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn close(cuts: &[f64], want: &[f64]) -> bool {
    cuts.len() == want.len() && cuts.iter().zip(want).all(|(a, b)| (a - b).abs() <= 1e-9)
}

/// After the pin's `outline_cuts_of_a_sphere_with_a_hole_are_the_contour_s_closed_form_angles`,
/// on a ball of radius 5 cut by the plane y = 3: seen along z, its contour is the circle of
/// radius 5 in z = 0, which the cut's rim (the circle of radius 4 in y = 3) crosses at
/// (+-4, 3, 0). Those meetings are cut on the disc across the rim, at atan2(3, 4) and its
/// mirror; the sphere's seam is on the sphere on both sides and cuts nothing.
#[test]
fn outline_cuts_of_a_cut_sphere_are_the_contour_s_closed_form_angles() {
    let doc = Document::default();
    let made = cut_sphere(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        &doc,
    )
    .unwrap();
    let contour =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap());
    let turn = std::f64::consts::TAU;
    let got = cuts(
        &made.body,
        &[made.faces.sphere],
        &contour,
        [0.0, turn],
        [0.0; 3],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    // atan2(3, 4), as the pin writes it
    let near = 0.643_501_108_793_284_4;
    assert!(close(&got, &[near, std::f64::consts::PI - near]), "{got:?}");
}

/// The pin's `outline_cuts_of_a_cut_cone_keep_only_its_own_silhouette` (its second body): a
/// frustum of base radius 4 and top radius 1, 6 high, has its apex at z = 8, and its right
/// silhouette seen along y runs from the apex to (4, 0, 0). The top rim meets it at (1, 0, 6), a
/// quarter of the way, and the base rim at its end; the rims' other meetings with y = 0 are on
/// the mirror silhouette and cut nothing.
#[test]
fn outline_cuts_of_a_cone_keep_only_its_own_silhouette() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let made = cone(&Frame::WORLD, [mm(4.0), mm(1.0)], mm(6.0), &doc).unwrap();
    let silhouette =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 8.0), Vec3::new(4.0, 0.0, -8.0)).unwrap());
    let got = cuts(
        &made.body,
        &[made.faces.wall],
        &silhouette,
        [0.0, 1.0],
        [0.0; 3],
        [0.0, 1.0, 0.0],
    )
    .unwrap();
    assert!(close(&got, &[0.25, 1.0]), "{got:?}");
}

/// The pin's `outline_cuts_at_a_vertex_cut_once`: the unit cube's front face, y = 0, and the
/// line through (-1, 0, 0) along x in z = 0. The face's bottom edge lies on it from the
/// origin to (1, 0, 0) and its upright edges end at those corners; each corner is one cut.
#[test]
fn outline_cuts_at_a_vertex_cut_once() {
    let body = common::unit_cube();
    let front = front_face(&body);
    let line =
        Curve::Line(Line::new(Point3::new(-1.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)).unwrap());
    let got = cuts(
        &body,
        &[front],
        &line,
        [0.0, 1.0],
        [0.0; 3],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    assert!(close(&got, &[1.0 / 3.0, 2.0 / 3.0]), "{got:?}");
}

/// The pin's `outline_cuts_refuse_what_they_cannot_read`: a face the body does not have, a
/// point or normal that is not finite, and a normal of no direction.
#[test]
fn outline_cuts_refuse_what_they_cannot_read() {
    let body = common::unit_cube();
    let front = front_face(&body);
    let line =
        Curve::Line(Line::new(Point3::new(-1.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)).unwrap());
    let missing = FaceId::from_raw(9999);
    assert_eq!(
        cuts(
            &body,
            &[missing],
            &line,
            [0.0, 1.0],
            [0.0; 3],
            [0.0, 0.0, 1.0]
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(missing)
        }))
    );
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(
            cuts(
                &body,
                &[front],
                &line,
                [0.0, 1.0],
                [bad, 0.0, 0.0],
                [0.0, 0.0, 1.0]
            ),
            Err(BodyqError::Refused(BodyqRefusal::NotFinite))
        );
        assert_eq!(
            cuts(
                &body,
                &[front],
                &line,
                [0.0, 1.0],
                [0.0; 3],
                [0.0, bad, 1.0]
            ),
            Err(BodyqError::Refused(BodyqRefusal::NotFinite))
        );
    }
    assert_eq!(
        cuts(&body, &[front], &line, [0.0, 1.0], [0.0; 3], [0.0; 3]),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

/// The face whose edges all lie in y = 0.
fn front_face(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = u.edge();
                e.start().point().y.abs() < 1e-9 && e.end().point().y.abs() < 1e-9
            })
        })
        .unwrap()
        .id()
}
