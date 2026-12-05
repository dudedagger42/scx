// Written for solidcorex. Apache-2.0.
//! Pin-fix row PF885 (#18252, stress corpus S0034): a moved face that no longer meets a kept
//! wall is refused naming the wall, the corner and how far from it the two are proved apart
//! (the pin's `reach::side_misses_face` and `corner_refusal`, `SideMissesFace`), not as a
//! change of topology by its faces alone. The frustum r 25 at z = 0 to r 10 at z = 50 less a
//! notch r 1.2 from z = 40 up through its top rim about (0, 10): its side offset by 2.5 either
//! way (r about 7.4 or 12.6 at the top) passes the notch's wall (radii 8.8 to 11.2) near the
//! corner where the wall, the side and the top meet. With the notch inside the top, about
//! (0, 5), the offset builds.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The frustum less the notch about `(0, y)`.
fn notched(y: f64) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cone = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut plain.cx(&doc),
    );
    let foot = Frame::new(
        Point3::new(0.0, y, 40.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let notch = scx_make::cylinder(&foot, mm(1.2), mm(10.0), &mut plain.cx(&doc));
    with_cx(|cx| {
        boolean(
            &cone.unwrap().body,
            &notch.unwrap().body,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body
}

fn faces_of(b: &Brep, kind: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| kind(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn a_cones_side_offset_past_a_notch_in_its_rim_is_refused_naming_the_notchs_wall() {
    let b = notched(10.0);
    let side = faces_of(&b, |s| matches!(s, Surface::Cone(_)))[0];
    let notch = faces_of(&b, |s| matches!(s, Surface::Cylinder(_)))[0];
    for t in [-2.5, 2.5] {
        let e = with_cx(|cx| offset_faces(&b, &[(side, mm(t))], Join::Extend, cx)).unwrap_err();
        let OffsetError::MissesWall {
            face, wall, clear, ..
        } = e
        else {
            panic!("{t}: {e:?}");
        };
        assert_eq!((face, wall), (side, notch), "{t}");
        // proved apart past the tolerance, and no farther than the notch's 10 of height
        assert!(clear > 1e-5 && clear < 10.0, "{t}: {clear}");
        assert!(e.to_string().contains("never meets"), "{e}");
    }
}

#[test]
fn a_cones_side_offset_beside_a_notch_inside_its_top_builds() {
    let b = notched(5.0);
    let side = faces_of(&b, |s| matches!(s, Surface::Cone(_)))[0];
    for t in [-1.0, 1.0] {
        assert!(
            with_cx(|cx| offset_faces(&b, &[(side, mm(t))], Join::Extend, cx)).is_ok(),
            "{t}"
        );
    }
}
