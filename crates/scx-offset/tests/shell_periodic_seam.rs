// Written for solidcorex. Apache-2.0.
//! A periodic face whose seam vanishes or stays when a shell grows a drill toward its rim
//! (the pin's `periodic_boundary`, stress corpus S1983, research 88 "offset-gaps port slice 3
//! as built"): a half torus (major 30, minor 8, `z >= 0`) with a blind hole of radius 0.95 and
//! depth 4 drilled up from its flat bottom at `x = center`, shelled open at the bottom. The
//! volumes are the pin's polar integrals. Where the seam stays the face-by-face offset builds
//! the shell; where it vanishes the offset changes topology and the shell is read as a union of
//! terms of the faces' sides, the torus's among them (`scx_offset::terms`).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The pin's `drilled_half_torus`.
fn drilled_half_torus(center: f64) -> Brep {
    let doc = Document::default();
    let torus = scx_make::torus(
        &at([0.0; 3]),
        mm(30.0),
        mm(8.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let upper = scx_make::block(
        &at([-40.0, -40.0, 0.0]),
        [80.0, 80.0, 16.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let half = with_cx(|cx| boolean(&torus, &upper, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let drill = scx_make::cylinder(
        &at([center, 0.0, 0.0]),
        mm(0.95),
        mm(4.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&half, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The flat annular bottom at `z = 0`.
fn bottom(b: &Brep) -> FaceId {
    let f: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().origin().z.abs() < 1e-9
                    && f.uses().all(|u| u.start().point().z.abs() < 1e-9)
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(f.len(), 1, "one bottom face");
    f[0]
}

fn shelled(center: f64, t: f64) -> Brep {
    let b = drilled_half_torus(center);
    assert_eq!(class(&b), Class::Solid, "the drilled half torus");
    let open = bottom(&b);
    with_cx(|cx| scx_offset::shell(&b, &[open], mm(t), Join::Extend, cx))
        .map_err(|e| format!("{e:?}"))
        .unwrap()
        .body
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// S1983: the blind hole leaves 0.00002 at the outer rim; shelled 0.8 inward, the grown drill
/// passes the rim and the torus face's seam there vanishes.
#[test]
fn a_half_torus_with_a_blind_hole_shells_open_at_its_bottom() {
    let s = shelled(37.049_98, -0.8);
    assert_eq!(class(&s), Class::Solid);
    let got = vol(&s);
    assert!(
        rel(got, 3_607.142_961_425_14) < 1e-9,
        "shell volume {got:.17}"
    );
}

/// The drill at 37: the outer rim is 37.99 and the grown drill reaches 37.96, so the meridian
/// between them survives as one seam of the inset torus face.
#[test]
fn a_half_torus_keeps_a_periodic_seam_when_its_offsets_still_meet() {
    let s = shelled(37.0, -0.01);
    assert_eq!(class(&s), Class::Solid);
    let got = vol(&s);
    assert!(
        rel(got, 47.498_020_998_403_7) < 1e-9,
        "shell volume {got:.17}"
    );
    let inset: Vec<FaceId> = s
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(t) if t.minor().mm() < 8.0))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(inset.len(), 1, "one inset torus face");
    // The short seam has two distinct ends beyond the drill centre, x = 37; the other
    // meridian ends on the cap at x < 37.
    let seams: Vec<_> = s
        .edges()
        .filter(|e| {
            let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            fins == [inset[0], inset[0]] && (a - b).length() > 1e-6 && a.x > 37.0 && b.x > 37.0
        })
        .collect();
    assert_eq!(seams.len(), 1, "one retained outer-rim seam");
}
