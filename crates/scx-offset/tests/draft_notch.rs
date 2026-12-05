// Written for solidcorex. Apache-2.0.
//! The pin's #18252 drafts (stress corpus S0034): a frustum, a cylinder and a block, each with
//! a notch r 1.2 about (0, 10) from z = 40 up through its rim, their sides drafted 3 degrees
//! about z = 0 leaning in or out.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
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

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn notch(y: f64) -> Brep {
    scx_make::cylinder(
        &up([0.0, y, 40.0]),
        mm(1.2),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn part(kind: &str) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    match kind {
        "cylinder" => {
            scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(50.0), &mut plain.cx(&doc))
                .unwrap()
                .body
        }
        "block" => {
            scx_make::block(
                &up([-10.0, -10.0, 0.0]),
                [20.0, 20.0, 50.0].map(mm),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body
        }
        _ => {
            scx_make::cone(
                &Frame::WORLD,
                [mm(25.0), mm(10.0)],
                mm(50.0),
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body
        }
    }
}

/// The faces drafted: every face but the two caps.
fn sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().z.abs() < 0.5,
            Surface::Cone(_) => true,
            Surface::Cylinder(c) => c.radius().mm() > 5.0,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The drafted part's closed-form volume, leaning in at `angle > 0`: the frustum r 25 to 10
/// over 50 with its slope `tan(atan(0.3) +- angle)`; the cylinder r 10 and the block 20 x 20,
/// each 50 high, by `s = tan(angle)`: `pi (100 h - 10 s h^2 + s^2 h^3 / 3)` and
/// `a^2 h - 2 a s h^2 + (4/3) s^2 h^3`.
fn drafted(kind: &str, angle: f64) -> f64 {
    let h = 50.0;
    match kind {
        "cylinder" => {
            let s = tan(angle);
            PI * (100.0 * h - 10.0 * s * h * h + s * s * h * h * h / 3.0)
        }
        "block" => {
            let (a, s) = (20.0, tan(angle));
            a * a * h - 2.0 * a * s * h * h + 4.0 / 3.0 * s * s * h * h * h
        }
        _ => {
            let k = tan(atan(0.3) + angle);
            let top = 25.0 - h * k;
            PI * h / 3.0 * (625.0 + 25.0 * top + top * top)
        }
    }
}

/// #18252: the frustum, the cylinder and the block drafted 3 degrees either way, plain and
/// with the notch about (0, 5), inside the top: each is the drafted part, less the notch's
/// whole disc over its 10 of height where it has one. The pin's 58045.321477400 (the frustum
/// leaning out, notched), 20138.347563289 (the cylinder) and 25653.301548989 (the block) are
/// these closed forms; with the notch about (0, 10) see the next test.
#[test]
fn parts_drafted_beside_a_notch_inside_their_tops_are_their_closed_forms() {
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    let mut fails = Vec::new();
    for kind in ["frustum", "cylinder", "block"] {
        for y in [None, Some(5.0)] {
            for angle in [three, -three] {
                let mut b = part(kind);
                if let Some(y) = y {
                    b = less(&b, &notch(y));
                }
                let want = drafted(kind, angle) - y.map_or(0.0, |_| PI * 1.44 * 10.0);
                let case = format!("{kind} notch {y:?} angle {angle:.4}");
                let faces = sides(&b);
                match with_cx(|cx| {
                    scx_offset::draft_faces(&b, &faces, &neutral, UnitVec3::Z, angle, cx)
                }) {
                    Err(e) => fails.push(format!("{case}: {e:?}")),
                    Ok(d) => {
                        let (got, c) = (vol(&d.body), class(&d.body));
                        if c != Class::Solid || (got - want).abs() > 1e-9 * want {
                            fails.push(format!("{case}: {c:?} {got} vs {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #18252: with the notch about (0, 10), through the rim, the drafted side and the notch's
/// wall part near the corner where they met the top (leaning in, the side passes inside the
/// notch's 8.8 from the axis, leaning out outside its 11.2): the draft is refused naming the
/// drafted face beside the notch and the notch's wall, proved apart past the tolerance, as the
/// pin refuses it (`SideMissesFace`). The right bodies need the notch's wall cut back or
/// deleted, #18252's open part (the pin's 44645.6729051 for the frustum leaning in).
#[test]
fn parts_drafted_past_a_notch_in_their_rims_are_refused_naming_its_wall() {
    let three = 3f64.to_radians();
    let neutral = Plane::new(Frame::WORLD);
    for kind in ["frustum", "cylinder", "block"] {
        let b = less(&part(kind), &notch(10.0));
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 1.2).abs() < 1e-9))
            .unwrap()
            .id();
        let faces = sides(&b);
        for angle in [three, -three] {
            let e =
                with_cx(|cx| scx_offset::draft_faces(&b, &faces, &neutral, UnitVec3::Z, angle, cx))
                    .unwrap_err();
            let scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
                scx_local::LocalRefusal::Draft(scx_local::DraftRefusal::MissesWall {
                    face,
                    wall: named,
                    clear,
                    ..
                }),
            )) = e
            else {
                panic!("{kind} {angle}: {e:?}");
            };
            assert!(faces.contains(&face), "{kind} {angle}: {face:?}");
            assert_eq!(named, wall, "{kind} {angle}");
            assert!(clear > 1e-5, "{kind} {angle}: {clear}");
            if kind == "frustum" && angle > 0.0 {
                // nothing of the two above z = 45.25 meets: within the notch's top 4.75
                assert!(clear < 50.0 - 16.2 / 0.358_036_955_809_613_87, "{clear}");
            }
        }
    }
}
