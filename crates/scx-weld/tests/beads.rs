// Written for solidcorex. Apache-2.0.
//! `scx_weld::beads` (research 86 WE2) on a tee of two plates and on a block standing on a
//! plate. Volumes are closed forms (area times length, the circular segment), every body
//! passes `scx_check` at import scope, and the refusals are read as typed causes.
//!
//! The pin's 15 `solidcore-ops` bead rows as outcomes here (every expectation derived, never
//! the pin's printed numbers):
//! - `a_flat_bead_is_its_triangle_along_the_edge_and_leaves_the_tee`: [`flat_bead_is_its_triangle`];
//! - `a_convex_bead_adds_its_segment_and_a_concave_one_takes_it`: [`convex_adds_and_concave_takes_the_segment`];
//! - `beads_come_back_in_the_order_of_their_joints`, `one_call_lays_beads_on_two_bodies_and_leaves_both`
//!   (a body to a call, so two calls, each bead the same bytes as alone): [`beads_come_back_in_pick_order`],
//!   [`a_bead_is_the_same_whatever_else_is_picked`];
//! - `the_first_leg_runs_along_the_face_named`, `each_joint_s_along_orders_its_own_legs_only`:
//!   [`the_first_leg_runs_along_the_face_named`], [`each_joints_along_orders_its_own_legs_only`];
//! - `a_leg_past_its_face_is_refused_with_the_leg_that_fits_and_its_face`,
//!   `a_leg_far_past_a_narrow_face_is_refused_with_the_leg_that_fits` (the room exact, no
//!   halving): [`a_leg_past_its_face_names_the_room`], [`a_leg_far_past_a_narrow_face_names_its_room`];
//! - `a_face_narrower_than_the_body_s_resolution_leaves_no_room`, `a_fit_of_zero_is_no_room`:
//!   [`a_face_under_the_zone_has_no_room`], [`a_fit_is_a_size_only_above_the_zone`];
//! - `a_sagitta_past_its_bound_is_refused_with_the_sagitta_that_builds`,
//!   `a_sagitta_too_large_for_several_joints_is_refused_with_the_smallest_fit`:
//!   [`a_sagitta_past_its_bound_names_the_fit`], [`one_crown_too_large_names_the_smallest_fit`];
//! - `beads_meeting_at_a_vertex_are_refused_and_the_part_left` (the pin now builds the
//!   corner): [`beads_round_an_outside_corner_are_one_wrapped_weld`];
//! - `bad_arguments_are_refused`, `the_kernel_s_refusals_of_its_input_come_through_with_its_reasons`:
//!   [`bad_arguments_are_refused`], [`the_refusals_of_the_input_come_through_typed`].

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Outcome;
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    Bead, BeadEnd, BeadError, BeadJoint, BeadRefusal, BeadRun, BeadsError, CornerWhy, Crown, Joint,
    JointFailure, Legs, Weld, bead, beads,
};

const LEG: f64 = 6.0;
const LENGTH: f64 = 100.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn legs(a: f64, b: f64) -> Legs {
    Legs::Distances([mm(a), mm(b)])
}

fn doc() -> Document {
    Document::default()
}

/// A box with a corner at `o`, sized `s`.
fn slab(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = doc();
    let seg = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    };
    let r = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]];
    let outer = (0..4).map(|i| seg(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(s[2])),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

/// A web 10 thick and 50 high on a base 100 wide and 10 thick: inside corners along y at
/// x = 45 and x = 55, z = 10.
fn tee() -> Brep {
    union(
        &slab([0.0; 3], [100.0, LENGTH, 10.0]),
        &slab([45.0, 0.0, 10.0], [10.0, LENGTH, 50.0]),
    )
}

/// A 20 block standing on a 100 plate: inside corners meet at the block's four foot corners.
fn block_on_plate() -> Brep {
    union(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([40.0, 40.0, 10.0], [20.0, 20.0, 20.0]),
    )
}

/// The straight edge through `q` (its midpoint).
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = e.shape()
        {
            let d = (l.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// The face of `edge` whose plane passes through `q`.
fn face_on(body: &Brep, edge: EdgeId, q: [f64; 3]) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edge(edge)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| match f.surface() {
            Surface::Plane(p) => (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn joint(edge: EdgeId, a: f64, b: f64) -> Joint {
    Joint {
        edge,
        legs: legs(a, b),
        along: None,
    }
}

/// The welds' beads where no joint meets another at a corner (each weld alone).
fn alone(r: Result<Vec<Weld>, BeadsError>) -> Result<Vec<Bead>, BeadsError> {
    r.map(|ws| {
        ws.into_iter()
            .map(|w| match w {
                Weld::Alone { bead, .. } => bead,
                Weld::Corners { joints, .. } => panic!("joints {joints:?} meet at a corner"),
            })
            .collect()
    })
}

fn run(body: &Brep, joints: &[Joint], crown: Crown) -> Result<Vec<Bead>, BeadsError> {
    alone(run_welds(body, joints, crown))
}

fn run_welds(body: &Brep, joints: &[Joint], crown: Crown) -> Result<Vec<Weld>, BeadsError> {
    run_welds_on(body, joints, crown, &BeadRun::whole())
}

fn run_welds_on(
    body: &Brep,
    joints: &[Joint],
    crown: Crown,
    along: &BeadRun,
) -> Result<Vec<Weld>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = joints
        .iter()
        .map(|&joint| BeadJoint::Edge { part: 0, joint })
        .collect();
    beads(&[body], &joints, crown, along, &mut cx)
}

fn class(b: &Brep) -> Class {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn solid(bs: &[Bead]) -> Vec<f64> {
    bs.iter()
        .map(|b| {
            assert_eq!(class(&b.done.body), Class::Solid);
            volume(&b.done.body)
        })
        .collect()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// The circular segment between a chord `c` and its arc at height `h` over its middle.
fn segment_area(c: f64, h: f64) -> f64 {
    let r = (c * c / 4.0 + h * h) / (2.0 * h);
    r * r * fmath::asin(c / (2.0 * r)) - (c / 2.0) * (r - h)
}

fn bytes(b: &Bead) -> Vec<u8> {
    scx_record::encode(&b.done.body).unwrap()
}

fn bounds(b: &Bead) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for v in b.done.body.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    (lo, hi)
}

#[test]
fn flat_bead_is_its_triangle() {
    let t = tee();
    let before = scx_record::encode(&t).unwrap();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let got = run(&t, &[joint(e, LEG, LEG)], Crown::Flat).unwrap();
    assert_eq!(got.len(), 1);
    close(solid(&got)[0], LEG * LEG / 2.0 * LENGTH);
    assert_eq!(scx_record::encode(&t).unwrap(), before);
}

#[test]
fn convex_adds_and_concave_takes_the_segment() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let triangle = LEG * LEG / 2.0;
    let segment = segment_area(LEG * 2.0_f64.sqrt(), 1.0);
    for (crown, area) in [
        (Crown::Convex(mm(1.0)), triangle + segment),
        (Crown::Concave(mm(1.0)), triangle - segment),
    ] {
        let got = run(&t, &[joint(e, LEG, LEG)], crown).unwrap();
        close(solid(&got)[0], area * LENGTH);
    }
}

#[test]
fn beads_come_back_in_pick_order() {
    let t = tee();
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    for picks in [[right, left], [left, right]] {
        let js = picks.map(|e| joint(e, LEG, LEG));
        let got = run(&t, &js, Crown::Flat).unwrap();
        for (b, e) in got.iter().zip(picks) {
            let (lo, hi) = bounds(b);
            if e == right {
                close(lo[0], 55.0);
                close(hi[0], 55.0 + LEG);
            } else {
                close(lo[0], 45.0 - LEG);
                close(hi[0], 45.0);
            }
        }
    }
}

#[test]
fn a_bead_is_the_same_whatever_else_is_picked() {
    let t = tee();
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    let (jl, jr) = (joint(left, LEG, LEG), joint(right, 4.0, 8.0));
    let crown = Crown::Convex(mm(1.0));
    let alone = run(&t, &[jl], crown).unwrap();
    let alone_r = run(&t, &[jr], crown).unwrap();
    let ab = run(&t, &[jl, jr], crown).unwrap();
    let ba = run(&t, &[jr, jl], crown).unwrap();
    assert_eq!(bytes(&ab[0]), bytes(&alone[0]));
    assert_eq!(bytes(&ba[1]), bytes(&alone[0]));
    assert_eq!(bytes(&ab[1]), bytes(&alone_r[0]));
    assert_eq!(bytes(&ba[0]), bytes(&alone_r[0]));
    // a second body, picked in a call of its own, is built the same
    let u = tee();
    let again = run(&u, &[jr, jl], crown).unwrap();
    assert_eq!(bytes(&again[0]), bytes(&ba[0]));
    assert_eq!(bytes(&again[1]), bytes(&ba[1]));
}

#[test]
fn the_first_leg_runs_along_the_face_named() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let base = face_on(&t, e, [0.0, 50.0, 10.0]);
    let web = face_on(&t, e, [45.0, 50.0, 30.0]);
    for (along, reach) in [
        (base, [45.0 - 4.0, 10.0 + 8.0]),
        (web, [45.0 - 8.0, 10.0 + 4.0]),
    ] {
        let j = Joint {
            edge: e,
            legs: legs(4.0, 8.0),
            along: Some(along),
        };
        let got = run(&t, &[j], Crown::Flat).unwrap();
        let (lo, hi) = bounds(&got[0]);
        close(lo[0], reach[0]);
        close(hi[2], reach[1]);
    }
}

#[test]
fn each_joints_along_orders_its_own_legs_only() {
    let p = block_on_plate();
    let (front, back) = (
        edge_at(&p, [50.0, 40.0, 10.0]),
        edge_at(&p, [50.0, 60.0, 10.0]),
    );
    let top = face_on(&p, front, [0.0, 0.0, 10.0]);
    let side = face_on(&p, back, [50.0, 60.0, 20.0]);
    let j = |edge, along| Joint {
        edge,
        legs: legs(4.0, 8.0),
        along: Some(along),
    };
    // the two feet share no vertex: the front and the back edge of the block
    let got = run(&p, &[j(front, top), j(back, side)], Crown::Flat).unwrap();
    let (lo, hi) = bounds(&got[0]);
    close(lo[1], 36.0);
    close(hi[2], 18.0);
    let (_, hi) = bounds(&got[1]);
    close(hi[1], 68.0);
    close(hi[2], 14.0);
}

#[test]
fn a_leg_past_its_face_names_the_room() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let base = face_on(&t, e, [0.0, 50.0, 10.0]);
    let j = Joint {
        edge: e,
        legs: legs(60.0, LEG),
        along: Some(base),
    };
    let Err(BeadsError::Joints(all)) = run(&t, &[j], Crown::Flat) else {
        panic!()
    };
    let [JointFailure { joint, error }] = &all[..] else {
        panic!()
    };
    assert_eq!(*joint, 0);
    let BeadError::Refused(r @ BeadRefusal::LegPastFace { face, room, .. }) = error else {
        panic!("{error:?}")
    };
    assert_eq!(*face, base);
    // the base reaches 45 from the joint: exact, with no halving
    close(room.mm(), 45.0);
    let fit = r.largest_leg(mm(1e-5)).unwrap();
    let ok = Joint {
        legs: Legs::Distances([fit, mm(LEG)]),
        ..j
    };
    run(&t, &[ok], Crown::Flat).unwrap();
}

/// A plate with a block standing on it whose side ends `w` short of the plate's end.
fn narrow_top(w: f64) -> (Brep, EdgeId, FaceId) {
    let part = union(
        &slab([0.0; 3], [100.0, 100.0, 10.0]),
        &slab([40.0, 0.0, 10.0], [60.0 - w, 100.0, 10.0]),
    );
    let e = edge_at(&part, [100.0 - w, 50.0, 10.0]);
    let top = face_on(&part, e, [100.0, 50.0, 10.0]);
    (part, e, top)
}

fn along_top(e: EdgeId, top: FaceId, leg: f64) -> Joint {
    Joint {
        edge: e,
        legs: legs(leg, 1.0),
        along: Some(top),
    }
}

fn leg_room(r: Result<Vec<Bead>, BeadsError>) -> BeadRefusal {
    let Err(BeadsError::Joints(all)) = r else {
        panic!("{r:?}")
    };
    let BeadError::Refused(r) = &all[0].error else {
        panic!("{all:?}")
    };
    *r
}

#[test]
fn a_leg_far_past_a_narrow_face_names_its_room() {
    let (part, e, top) = narrow_top(0.05);
    let r = leg_room(run(&part, &[along_top(e, top, 1e6)], Crown::Flat));
    let BeadRefusal::LegPastFace { room, .. } = r else {
        panic!("{r:?}")
    };
    close(room.mm(), 0.05);
    let ok = along_top(e, top, r.largest_leg(mm(1e-5)).unwrap().mm());
    run(&part, &[ok], Crown::Flat).unwrap();
}

#[test]
fn a_face_under_the_zone_has_no_room() {
    // 5e-5 wide, 5 zones: the pin's eight-times floor refuses every leg; here a leg of the
    // room itself is above the zone and builds (truth over pin: the bead is a valid body)
    let (part, e, top) = narrow_top(5e-5);
    for leg in [1.0, 1e6] {
        let r = leg_room(run(&part, &[along_top(e, top, leg)], Crown::Flat));
        let BeadRefusal::LegPastFace { room, .. } = r else {
            panic!("{r:?}")
        };
        close(room.mm(), 5e-5);
    }
    // a leg of the room builds a body that passes the check
    let got = run(&part, &[along_top(e, top, 5e-5)], Crown::Flat).unwrap();
    assert_eq!(class(&got[0].done.body), Class::Solid);
}

#[test]
fn a_fit_is_a_size_only_above_the_zone() {
    let (floor, face) = (mm(1e-5), FaceId::from_raw(0));
    for size in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e-5] {
        let leg = BeadRefusal::LegPastFace {
            face,
            leg: mm(1.0),
            room: mm(size),
        };
        let crown = BeadRefusal::BeadCutsFace {
            asked: mm(1.0),
            fit: mm(size),
        };
        assert!(leg.largest_leg(floor).is_none(), "{size}");
        assert!(crown.largest_sagitta(floor).is_none(), "{size}");
    }
    let leg = BeadRefusal::LegPastFace {
        face,
        leg: mm(1.0),
        room: mm(2e-5),
    };
    assert_eq!(leg.largest_leg(floor), Some(mm(2e-5)));
}

/// The bounds on the tee's corner of legs 6 and 6: the toes at 45 degrees, convex below
/// `(c / 2) tan 67.5`, concave below `(c / 2) tan 22.5`.
#[test]
fn a_sagitta_past_its_bound_names_the_fit() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let half = 3.0 * 2.0_f64.sqrt();
    for (crown, bound) in [
        (Crown::Convex(mm(20.0)), half + 6.0),
        (Crown::Concave(mm(5.0)), 6.0 - half),
    ] {
        let err = run(&t, &[joint(e, LEG, LEG)], crown).unwrap_err();
        let fit = err.largest_sagitta(mm(1e-5)).unwrap();
        close(fit.mm(), bound);
        let retry = if matches!(crown, Crown::Convex(_)) {
            Crown::Convex(fit)
        } else {
            Crown::Concave(fit)
        };
        run(&t, &[joint(e, LEG, LEG)], retry).unwrap();
    }
}

#[test]
fn one_crown_too_large_names_the_smallest_fit() {
    let t = tee();
    let left = edge_at(&t, [45.0, 50.0, 10.0]);
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let big = Crown::Convex(mm(20.0));
    let fit_of = |js: &[Joint]| {
        run(&t, js, big)
            .unwrap_err()
            .largest_sagitta(mm(1e-5))
            .unwrap()
    };
    let wide = fit_of(&[joint(left, LEG, LEG)]);
    let narrow = fit_of(&[joint(right, 4.0, 8.0)]);
    assert!(narrow.mm() < wide.mm());
    // whichever joint is first, the refusal is the same set and the same fit
    let a = [joint(left, LEG, LEG), joint(right, 4.0, 8.0)];
    let b = [a[1], a[0]];
    let (ea, eb) = (run(&t, &a, big).unwrap_err(), run(&t, &b, big).unwrap_err());
    let (BeadsError::Joints(fa), BeadsError::Joints(fb)) = (&ea, &eb) else {
        panic!("{ea:?}")
    };
    let causes = |f: &[JointFailure]| f.iter().map(|f| f.error.clone()).collect::<Vec<_>>();
    let mut back = causes(fb);
    back.reverse();
    assert_eq!(causes(fa), back);
    assert_eq!(ea.largest_sagitta(mm(1e-5)), eb.largest_sagitta(mm(1e-5)));
    assert_eq!(
        ea.largest_sagitta(mm(1e-5)).unwrap().mm().to_bits(),
        narrow.mm().to_bits()
    );
    let ok = run(&t, &a, Crown::Convex(narrow)).unwrap();
    assert_eq!(ok.len(), 2);
}

/// The pin's `beads_meeting_at_a_vertex_are_refused_and_the_part_left`, now that the pin
/// builds the corner (`corner_beads`): two beads round the block's outside foot corner are
/// one weld, the two triangles along the block's 20 sides and the end section turned a
/// quarter about the corner's upright (Pappus, its centroid `LEG / 3` from the axis); the
/// same in either order and with a third bead, whose corner with the second wraps too.
#[test]
fn beads_round_an_outside_corner_are_one_wrapped_weld() {
    let p = block_on_plate();
    let before = scx_record::encode(&p).unwrap();
    let a = edge_at(&p, [50.0, 40.0, 10.0]);
    let b = edge_at(&p, [40.0, 50.0, 10.0]);
    let far = edge_at(&p, [50.0, 60.0, 10.0]);
    let flat = 0.5 * LEG * LEG;
    let wrap = flat * (LEG / 3.0) * core::f64::consts::FRAC_PI_2;
    let one = |ws: Vec<Weld>| {
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        (w.joints().to_vec(), volume(w.body()))
    };
    let (js, v) =
        one(run_welds(&p, &[joint(a, LEG, LEG), joint(b, LEG, LEG)], Crown::Flat).unwrap());
    assert_eq!(js, [0, 1]);
    close_to(v, 2.0 * flat * 20.0 + wrap, 1e-8);
    let (js, v3) = one(run_welds(
        &p,
        &[joint(b, LEG, LEG), joint(far, LEG, LEG), joint(a, LEG, LEG)],
        Crown::Flat,
    )
    .unwrap());
    assert_eq!(js, [0, 1, 2]);
    close_to(v3, 3.0 * flat * 20.0 + 2.0 * wrap, 1e-8);
    // beads of different legs do not turn one onto the other
    let r = run_welds(&p, &[joint(a, LEG, LEG), joint(b, LEG, 4.0)], Crown::Flat);
    let Err(BeadsError::Corner { at, joints, why }) = r else {
        panic!("{r:?}")
    };
    assert!((at - Point3::new(40.0, 40.0, 10.0)).length() < 1e-9);
    assert_eq!((joints, why), (vec![0, 1], CornerWhy::LegsDiffer));
    // two opposite feet share no corner: two welds
    assert_eq!(
        run(&p, &[joint(a, LEG, LEG), joint(far, LEG, LEG)], Crown::Flat)
            .unwrap()
            .len(),
        2
    );
    assert_eq!(scx_record::encode(&p).unwrap(), before);
}

/// PF590: spans and shaped ends apply to every joint (the pin's `beads_together`): on the
/// tee's two joints a middle half is the triangle along half the length, and with tapered
/// ends each bead is the bytes `bead` makes on its own with the same run.
#[test]
fn spans_and_ends_run_along_every_joint() {
    let t = tee();
    let js = [55.0, 45.0].map(|x| joint(edge_at(&t, [x, 50.0, 10.0]), LEG, LEG));
    let half = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    let got = alone(run_welds_on(&t, &js, Crown::Flat, &half)).unwrap();
    for v in solid(&got) {
        assert!((v - 0.5 * LEG * LEG * 0.5 * LENGTH).abs() < 1e-6 * v, "{v}");
    }
    let tapered = BeadRun::new(&[(0.1, 0.4), (0.6, 0.9)], [BeadEnd::Taper; 2]).unwrap();
    let got = alone(run_welds_on(&t, &js, Crown::Convex(mm(1.0)), &tapered)).unwrap();
    let d = doc();
    for (b, j) in got.iter().zip(js) {
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let one = bead(&t, j, Crown::Convex(mm(1.0)), &tapered, &mut cx).unwrap();
        assert_eq!(bytes(b), bytes(&one));
    }
}

/// Spans or a shaped end where beads meet are refused at the corner: the corner pieces
/// join whole runs with square ends (the pin's `beads_among` and `corner_beads`).
#[test]
fn spans_or_shaped_ends_at_a_corner_are_refused() {
    let p = block_on_plate();
    let a = edge_at(&p, [50.0, 40.0, 10.0]);
    let b = edge_at(&p, [40.0, 50.0, 10.0]);
    let js = [joint(a, LEG, LEG), joint(b, LEG, LEG)];
    let cases = [
        (
            BeadRun::new(&[(0.0, 0.5)], [BeadEnd::Square; 2]).unwrap(),
            CornerWhy::Spans,
        ),
        (
            BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Taper; 2]).unwrap(),
            CornerWhy::ShapedEnd,
        ),
        (
            BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Round; 2]).unwrap(),
            CornerWhy::ShapedEnd,
        ),
    ];
    for (along, want) in cases {
        let r = run_welds_on(&p, &js, Crown::Flat, &along);
        let Err(BeadsError::Corner { joints, why, .. }) = r else {
            panic!("{r:?}")
        };
        assert_eq!((joints, why), (vec![0, 1], want));
    }
}

/// PF590 between parts: a joint of faces takes the run too, a middle half the triangle
/// along half the side.
#[test]
fn faces_joints_take_spans() {
    let p = parts();
    let west = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let half = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    let ws = run_parts_on(&p, &[west], &half).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    close_to(volume(w.body()), 0.5 * LEG * LEG * 10.0, 1e-6);
}

#[test]
fn bad_arguments_are_refused() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let ok = joint(e, LEG, LEG);
    assert_eq!(run(&t, &[], Crown::Flat).err(), Some(BeadsError::NoJoints));
    assert_eq!(
        run(&t, &[ok, ok], Crown::Flat).err(),
        Some(BeadsError::TwiceListed { part: 0, edge: e })
    );
    let bad = |js: &[Joint], crown| {
        let Err(BeadsError::Joints(all)) = run(&t, js, crown) else {
            panic!()
        };
        all
    };
    // each as a typed cause on the joint
    let name = |all: &[JointFailure]| all[0].error.name();
    assert_eq!(
        name(&bad(&[joint(e, 0.0, LEG)], Crown::Flat)),
        "below_resolution"
    );
    assert_eq!(
        name(&bad(&[joint(e, LEG, f64::INFINITY)], Crown::Flat)),
        "size"
    );
    assert_eq!(name(&bad(&[ok], Crown::Convex(mm(f64::NAN)))), "crown");
    assert_eq!(name(&bad(&[ok], Crown::Concave(mm(0.0)))), "crown");
    let gone = EdgeId::from_raw(u32::MAX);
    assert_eq!(name(&bad(&[joint(gone, LEG, LEG)], Crown::Flat)), "no_edge");
    let off = Joint {
        along: Some(FaceId::from_raw(u32::MAX)),
        ..ok
    };
    assert_eq!(name(&bad(&[off], Crown::Flat)), "along_not_on_edge");
}

#[test]
fn the_refusals_of_the_input_come_through_typed() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let right = edge_at(&t, [55.0, 50.0, 10.0]);
    let top = edge_at(&t, [45.0, 50.0, 60.0]);
    let web = face_on(&t, e, [45.0, 50.0, 30.0]);
    let off = Joint {
        edge: right,
        legs: legs(LEG, LEG),
        along: Some(web),
    };
    let all = |js: Vec<Joint>| {
        let Err(BeadsError::Joints(all)) = run(&t, &js, Crown::Flat) else {
            panic!()
        };
        all
    };
    // several at once: the set, sorted by joint, the same causes whatever the order picked
    let picks = vec![off, joint(top, LEG, LEG), joint(e, 1e-9, LEG)];
    let a = all(picks.clone());
    let b = all(picks.iter().rev().copied().collect());
    assert_eq!(a.len(), 3);
    assert!(a.windows(2).all(|w| w[0].joint < w[1].joint));
    for (fa, fb) in a.iter().zip(b.iter().rev()) {
        assert_eq!(fa.joint, 2 - fb.joint);
        assert_eq!(fa.error, fb.error);
    }
    let named = |edge| {
        let i = picks.iter().position(|j| j.edge == edge).unwrap();
        a.iter().find(|f| f.joint == i).unwrap().error.name()
    };
    assert_eq!(named(top), "not_inside_corner");
    assert_eq!(named(right), "along_not_on_edge");
    assert_eq!(named(e), "below_resolution");
}

#[test]
fn a_stopped_call_returns_no_beads() {
    let t = tee();
    let e = edge_at(&t, [45.0, 50.0, 10.0]);
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        beads(
            &[&t],
            &[BeadJoint::Edge {
                part: 0,
                joint: joint(e, LEG, LEG)
            }],
            Crown::Flat,
            &BeadRun::whole(),
            &mut cx
        )
        .err(),
        Some(BeadsError::Stopped)
    );
}

/// The planar face of `body` through `q` with its plane's normal along `n` (either way).
fn face_at(body: &Brep, q: [f64; 3], n: Vec3) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (q - p.frame().origin()).dot(z).abs() < 1e-9 && z.cross(n).length() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// A plate and a block standing on it as two parts: the plate's top (z = 10) and the
/// block's faces at x = 40 and y = 40.
struct Parts {
    plate: Brep,
    block: Brep,
    top: FaceId,
    west: FaceId,
    south: FaceId,
}

fn parts() -> Parts {
    let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let block = slab([40.0, 40.0, 10.0], [20.0, 20.0, 20.0]);
    let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
    let west = face_at(&block, [40.0, 0.0, 0.0], Vec3::X);
    let south = face_at(&block, [0.0, 40.0, 0.0], Vec3::Y);
    Parts {
        plate,
        block,
        top,
        west,
        south,
    }
}

/// The joint between `faces` of parts 1 (the block) and 0 (the plate) along the straight
/// line from `a` to `b`.
fn between(faces: [FaceId; 2], a: [f64; 3], b: [f64; 3], leg: f64) -> BeadJoint {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    BeadJoint::Faces {
        parts: [1, 0],
        faces,
        legs: legs(leg, leg),
        curve: Curve::Line(scx_curve::Line::through(a, b).unwrap()),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

fn run_parts(p: &Parts, joints: &[BeadJoint]) -> Result<Vec<Bead>, BeadsError> {
    alone(run_parts_welds(p, joints))
}

fn run_parts_welds(p: &Parts, joints: &[BeadJoint]) -> Result<Vec<Weld>, BeadsError> {
    run_parts_on(p, joints, &BeadRun::whole())
}

fn run_parts_on(p: &Parts, joints: &[BeadJoint], along: &BeadRun) -> Result<Vec<Weld>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    beads(&[&p.plate, &p.block], joints, Crown::Flat, along, &mut cx)
}

/// Every edge of `b` with a recorded accuracy owes the faces joint's proofs.
fn owes_faces_joint(b: &Bead) {
    let mut sampled = 0;
    for e in b.done.body.edges() {
        if let Some(r) = e.accuracy() {
            assert_eq!(
                r.basis,
                scx_num::cert::Basis::Sampled {
                    owed: scx_num::cert::Owed::FacesJoint
                }
            );
            sampled += 1;
        }
    }
    assert!(sampled > 0);
}

#[test]
fn a_bead_between_two_parts_is_its_triangle_as_on_their_union() {
    let p = parts();
    let j = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let got = run_parts(&p, &[j]).unwrap();
    let [v] = solid(&got)[..] else { panic!() };
    // the right triangle of legs 6 along the 20 of the block's side
    close_to(v, 0.5 * LEG * LEG * 20.0, 1e-6);
    owes_faces_joint(&got[0]);
    let (lo, hi) = bounds(&got[0]);
    close_to(lo[0], 40.0 - LEG, 1e-6);
    close_to(hi[2], 10.0 + LEG, 1e-6);
    // the same joint as an edge of the parts' union
    let u = union(&p.plate, &p.block);
    let e = edge_at(&u, [40.0, 50.0, 10.0]);
    let on_union = run(&u, &[joint(e, LEG, LEG)], Crown::Flat).unwrap();
    close_to(v, solid(&on_union)[0], 1e-6);
}

fn close_to(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// Two joints running on share one square end: one weld, the two beads joined as they are
/// (the pin's `corner_beads` joins them), the triangle along the whole 20.
#[test]
fn faces_joints_that_run_on_are_one_weld() {
    let p = parts();
    let a = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 50.0, 10.0], LEG);
    let b = between([p.west, p.top], [40.0, 50.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let whole = |ws: Vec<Weld>| {
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        close_to(volume(w.body()), 0.5 * LEG * LEG * 20.0, 1e-6);
    };
    whole(run_parts_welds(&p, &[a.clone(), b.clone()]).unwrap());
    // the second listed the other way along: still running on
    let back = between([p.west, p.top], [40.0, 60.0, 10.0], [40.0, 50.0, 10.0], LEG);
    whole(run_parts_welds(&p, &[a, back]).unwrap());
    assert_eq!(run_parts(&p, &[b]).unwrap().len(), 1);
}

/// Beads between two parts round the block's outside corner wrap as on the parts' union.
#[test]
fn faces_joints_round_an_outside_corner_wrap_as_on_the_union() {
    let p = parts();
    let west = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let south = between(
        [p.south, p.top],
        [40.0, 40.0, 10.0],
        [60.0, 40.0, 10.0],
        LEG,
    );
    let ws = run_parts_welds(&p, &[west.clone(), south.clone()]).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    let flat = 0.5 * LEG * LEG;
    let want = 2.0 * flat * 20.0 + flat * (LEG / 3.0) * core::f64::consts::FRAC_PI_2;
    close_to(volume(w.body()), want, 1e-6);
    // each alone builds
    run_parts(&p, &[west]).unwrap();
    run_parts(&p, &[south]).unwrap();
}

#[test]
fn faces_joints_refuse_typed() {
    let p = parts();
    let ok = between([p.west, p.top], [40.0, 40.0, 10.0], [40.0, 60.0, 10.0], LEG);
    let name = |j: BeadJoint| {
        let r = run_parts(&p, &[j]);
        let Err(BeadsError::Joints(all)) = r else {
            panic!("{r:?}")
        };
        all[0].error.name()
    };
    let with = |f: &dyn Fn(&mut BeadJoint)| {
        let mut j = ok.clone();
        f(&mut j);
        j
    };
    // a part not given is refused before anything is read
    let r = run_parts(
        &p,
        &[with(&|j| {
            if let BeadJoint::Faces { parts, .. } = j {
                parts[1] = 5;
            }
        })],
    );
    assert_eq!(r.err(), Some(BeadsError::NoPart { joint: 0, part: 5 }));
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { parts, faces, .. } = j {
                *parts = [0, 0];
                *faces = [p.top, p.top];
            }
        })),
        "same_face"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { faces, .. } = j {
                faces[0] = FaceId::from_raw(u32::MAX);
            }
        })),
        "no_face"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { legs, .. } = j {
                *legs = Legs::DistanceAngle {
                    distance: mm(LEG),
                    angle: 0.5,
                };
            }
        })),
        "faces_legs"
    );
    assert_eq!(
        name(with(&|j| {
            if let BeadJoint::Faces { interval, .. } = j {
                *interval = Extent1d::new(1.0, 1.0).unwrap();
            }
        })),
        "joint_curve"
    );
    // a line 2 above the plate is off its top
    assert_eq!(
        name(between(
            [p.west, p.top],
            [40.0, 40.0, 12.0],
            [40.0, 60.0, 12.0],
            LEG
        )),
        "joint_off_face"
    );
    // the plate's top and its own side at x = 0 meet at an outside edge
    let side = face_at(&p.plate, [0.0, 0.0, 0.0], Vec3::X);
    let outside = BeadJoint::Faces {
        parts: [0, 0],
        faces: [side, p.top],
        legs: legs(LEG, LEG),
        curve: Curve::Line(
            scx_curve::Line::through(Point3::new(0.0, 20.0, 10.0), Point3::new(0.0, 80.0, 10.0))
                .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    assert_eq!(name(outside), "faces_not_inside_corner");
}

// The strip from the root to each toe of a bead between two parts, proved on its face over
// the whole joint (the pin's `FootBlend::toes_on_bodies`, #15130, its tests in
// `foot_blend_two_bodies`): a hole or a pocket under the strip between the check stations is
// refused with the leg that fits, small legs are proved, and a curved face's edge beyond
// the root is told off the strip by the strip's enclosure.

/// The pin's halving bracket on a leg's fit near `leg`.
fn bracket(leg: f64) -> f64 {
    1e-7 * (1.0 + leg)
}

/// The resolution's zone, mm.
fn zone() -> f64 {
    doc().resolution().zone().mm()
}

/// The fit the bead is built to (the pin's `WELD_FIT_TOLERANCE`), the strip's margin.
const SLACK: f64 = 0.01;

/// `joints` on `parts`, flat, whole: the beads, or the refusal.
fn run_on(parts: &[&Brep], joints: &[BeadJoint]) -> Result<Vec<Bead>, BeadsError> {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    alone(beads(
        parts,
        joints,
        Crown::Flat,
        &BeadRun::whole(),
        &mut cx,
    ))
}

fn difference(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The tee as two parts: a web 10 thick and 50 high standing at x = 45 on a base 100 by
/// 100, 10 thick, with `cut` taken from the base. The joint between the web's face at x =
/// 45 (parts[0]) and the base's top (parts[1]) along y, legs `legs`.
fn tee_parts(cut: Option<Brep>, legs_: [f64; 2]) -> (Brep, Brep, BeadJoint) {
    let web = slab([45.0, 0.0, 10.0], [10.0, 100.0, 50.0]);
    let mut base = slab([0.0; 3], [100.0, 100.0, 10.0]);
    if let Some(c) = cut {
        base = difference(&base, &c);
    }
    let side = face_at(&web, [45.0, 0.0, 0.0], Vec3::X);
    let top = face_at(&base, [0.0, 0.0, 10.0], Vec3::Z);
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, top],
        legs: legs(legs_[0], legs_[1]),
        curve: Curve::Line(
            scx_curve::Line::through(Point3::new(45.0, 0.0, 10.0), Point3::new(45.0, 100.0, 10.0))
                .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    (web, base, joint)
}

/// A hole through the base (x from 40 to 44, y from 41 to 49) under the bead's strip on it,
/// between the check stations: the toes at x = 39 are on the base's top and the root beside
/// it, but the strip runs over the hole. Refused by the strip's proof with the largest leg
/// whose strip stays on the top, 1 (to the hole's side at x = 44); that leg builds. The pin's
/// `a_hole_under_the_strip_between_the_stations_is_refused_with_the_leg_that_fits`.
#[test]
fn a_hole_under_the_strip_between_the_stations_names_the_leg_that_fits() {
    let hole = slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, LEG]);
    let r = leg_room(run_on(&[&web, &base], &[joint]));
    let BeadRefusal::ToeOffFace { room, at, .. } = r else {
        panic!("{r:?}")
    };
    // the hole's edge in the strip
    assert!(
        (40.0..=44.0).contains(&at.x) && (41.0..=49.0).contains(&at.y),
        "{at:?}"
    );
    let fit = room.mm();
    assert!(
        fit >= 1.0 - bracket(1.0) - zone() && fit <= 1.0 + zone() + SLACK,
        "{fit}"
    );
    let hole = slab([40.0, 41.0, -1.0], [4.0, 8.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(hole), [LEG, fit]);
    run_on(&[&web, &base], &[joint]).unwrap();
}

/// A notch through the base behind the web (x from 20 to 30, y from 40 to 60): a leg of 20
/// along the base puts the toes in it. Refused with the largest leg whose toes stay on the
/// top, 15 (to the notch's side at x = 30), which builds. The pin's
/// `a_toe_in_a_notch_of_the_other_body_s_face_is_refused_with_the_leg_that_fits`.
#[test]
fn a_toe_in_a_notch_of_the_other_part_s_face_names_the_leg_that_fits() {
    let notch = || slab([20.0, 40.0, -1.0], [10.0, 20.0, 12.0]);
    let (web, base, joint) = tee_parts(Some(notch()), [LEG, 20.0]);
    let r = leg_room(run_on(&[&web, &base], &[joint]));
    let BeadRefusal::ToeOffFace { room, .. } = r else {
        panic!("{r:?}")
    };
    let fit = room.mm();
    assert!(
        fit >= 15.0 - bracket(15.0) - zone() && fit <= 15.0 + zone() + SLACK,
        "{fit}"
    );
    let (web, base, joint) = tee_parts(Some(notch()), [LEG, fit]);
    run_on(&[&web, &base], &[joint]).unwrap();
}

/// Small legs on the tee, down to a tenth of a millimetre: the strip's proof starts from the
/// edges' and the joint's spans and halves only where it needs to, so it finishes as the
/// leg shrinks. The pin's `small_legs_on_the_tee_are_proved_on_the_faces`.
#[test]
fn small_legs_on_the_tee_are_proved_on_the_faces() {
    for leg in [0.5, 0.2, 0.1] {
        let (web, base, joint) = tee_parts(None, [leg, leg]);
        let got = run_on(&[&web, &base], &[joint]).unwrap_or_else(|e| panic!("leg {leg}: {e}"));
        close_to(solid(&got)[0], 0.5 * leg * leg * 100.0, 1e-6);
    }
}

/// A rod of radius 15 about (50, 50) from `from` to z = 60, with `cut` taken from it, on a
/// plate 100 by 100, 10 thick, as two parts: the joint round the rod's foot at z = 10
/// between the rod's face (parts[0]) and the plate's top (parts[1]), legs `legs_`.
fn rod_parts(from: f64, cut: Option<Brep>, legs_: [f64; 2]) -> (Brep, Brep, BeadJoint) {
    let d = doc();
    let axis = Frame::new(Point3::new(50.0, 50.0, from), Vec3::Z, Vec3::X).unwrap();
    let made =
        scx_make::cylinder(&axis, mm(15.0), mm(60.0 - from), &mut PlainCx::new().cx(&d)).unwrap();
    let mut rod = made.body;
    let mut side = made.faces.wall;
    if let Some(cut) = cut {
        rod = difference(&rod, &cut);
        side = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .unwrap();
    }
    let plate = slab([0.0; 3], [100.0, 100.0, 10.0]);
    let top = face_at(&plate, [0.0, 0.0, 10.0], Vec3::Z);
    let frame = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let circle = scx_curve::Circle::new(frame, mm(15.0), scx_num::frame::Sense::Forward).unwrap();
    let joint = BeadJoint::Faces {
        parts: [0, 1],
        faces: [side, top],
        legs: legs(legs_[0], legs_[1]),
        curve: Curve::Circle(circle),
        interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
    };
    (rod, plate, joint)
}

/// A rod sunk 2 into the plate (its foot at z = 8): the rod's face goes on past the joint on
/// the side away from the bead, and its bottom edge lies 2 below the root, inside the leg's
/// reach but not on the strip. On a curved support that edge is told off the strip by the
/// strip's enclosure, not refused. The pin's
/// `an_edge_of_a_curved_face_beyond_the_root_is_not_on_the_strip`.
#[test]
fn an_edge_of_a_curved_face_beyond_the_root_is_not_on_the_strip() {
    let (rod, plate, joint) = rod_parts(8.0, None, [LEG, LEG]);
    run_on(&[&rod, &plate], &[joint]).unwrap();
}

/// A pocket cut into the rod's face on the strip (x from 48 to 52, y from 62 to 68, z from
/// `bottom` to 14): its edges on the rod's face lie on the strip between `bottom - 10` and 4
/// from the root. The strip's enclosure clears only an edge outside it, so these stay on it
/// and the strip is refused with a leg within the margins of `bottom - 10`, which builds.
fn pocket_names_the_leg_that_fits(bottom: f64) {
    let pocket = || slab([48.0, 62.0, bottom], [4.0, 6.0, 14.0 - bottom]);
    let (rod, plate, joint) = rod_parts(10.0, Some(pocket()), [LEG, LEG]);
    let r = leg_room(run_on(&[&rod, &plate], &[joint]));
    let BeadRefusal::ToeOffFace { room, .. } = r else {
        panic!("{r:?}")
    };
    let fit = room.mm();
    let edge = bottom - 10.0;
    assert!(
        fit >= edge - 2.0 * SLACK - zone() && fit <= edge + zone() + SLACK,
        "{fit}"
    );
    let (rod, plate, joint) = rod_parts(10.0, Some(pocket()), [fit, LEG]);
    run_on(&[&rod, &plate], &[joint]).unwrap();
}

/// The pocket's lower edge 1 from the root. The pin's
/// `a_pocket_in_a_curved_face_on_the_strip_is_refused_with_the_leg_that_fits`.
#[test]
fn a_pocket_in_a_curved_face_on_the_strip_names_the_leg_that_fits() {
    pocket_names_the_leg_that_fits(11.0);
}

/// The pocket's lower edge 2.99 from the root: the first leg the search tries, half the leg
/// asked (3), reaches it within the strip's margin, where the proof does not finish. That
/// leg is taken as not holding and the search goes on below it, so the strip is refused
/// with the leg that fits (about 2.99), not as not proved. The pin's
/// `a_pocket_at_the_first_leg_tried_is_refused_with_the_leg_that_fits`.
#[test]
fn a_pocket_at_the_first_leg_tried_names_the_leg_that_fits() {
    pocket_names_the_leg_that_fits(12.99);
}

// ---- one entry picks the build per bead (PF86, #25102) ----------------------------------

/// The plate with a rod (radius 15 about (50, 50)) and a 20 block (from (10, 10)) standing
/// on it, one part: the rod's foot a circle, the block's feet straight between planes.
fn rod_and_block_on_plate() -> Brep {
    let d = doc();
    let axis = Frame::new(Point3::new(50.0, 50.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&axis, mm(15.0), mm(40.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let part = union(&slab([0.0; 3], [100.0, 100.0, 10.0]), &rod);
    union(&part, &slab([10.0, 10.0, 10.0], [20.0, 20.0, 20.0]))
}

/// The rod's foot on the plate: the circle edge at z = 10.
fn rod_foot(body: &Brep) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && (e.start().point().z - 10.0).abs() < 1e-9
        })
        .unwrap()
        .id()
}

/// The build is chosen per bead: in one call a straight joint between two planes (the
/// block's foot) is the closed form's bead while the rod's foot is built by the toes, each
/// the same body as when built alone, flat, legs 6: the block's foot a plane crown and the
/// triangle along its 20, the rod's the section turned about its axis. The pin's
/// `a_planar_and_a_curved_bead_in_one_call_are_each_built_as_alone`.
#[test]
fn a_planar_and_a_curved_bead_in_one_call_are_each_built_as_alone() {
    let part = rod_and_block_on_plate();
    let round = rod_foot(&part);
    let straight = edge_at(&part, [20.0, 10.0, 10.0]);
    let l = 6.0;
    let both = run(
        &part,
        &[joint(straight, l, l), joint(round, l, l)],
        Crown::Flat,
    )
    .unwrap();
    for (bead, edge) in both.iter().zip([straight, round]) {
        let alone = run(&part, &[joint(edge, l, l)], Crown::Flat).unwrap();
        assert_eq!(bytes(bead), bytes(&alone[0]), "{edge:?} not as alone");
    }
    assert_eq!(both[0].faces.crowns.len(), 1);
    assert!(matches!(
        both[0]
            .done
            .body
            .face(both[0].faces.crowns[0])
            .unwrap()
            .surface(),
        Surface::Plane(_)
    ));
    close(volume(&both[0].done.body), l * l / 2.0 * 20.0);
    let ring = l * l / 2.0 * 2.0 * core::f64::consts::PI * (15.0 + l / 3.0);
    let got = volume(&both[1].done.body);
    assert!((got - ring).abs() < 1e-3 * ring, "{got} {ring}");
}

/// A span over the whole edge, square at both ends, is the whole run: the same bead as no
/// span, the closed form's where the joint is straight between planes. On a face narrower
/// than the leg both name the room exactly. The pin (#25102) builds a named whole-edge span
/// by its foot blend instead, refused there with no toe at the leg; the closed form is the
/// exact bead, so scx keeps it (the pin's
/// `a_face_narrower_than_the_body_s_resolution_leaves_no_room`, its #25102 part).
#[test]
fn a_span_over_the_whole_edge_is_the_whole_bead() {
    let (part, e, top) = narrow_top(0.05);
    let whole = BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Square; 2]).unwrap();
    assert!(whole.is_whole());
    let named = alone(run_welds_on(
        &part,
        &[along_top(e, top, 1.0)],
        Crown::Flat,
        &whole,
    ));
    for r in [run(&part, &[along_top(e, top, 1.0)], Crown::Flat), named] {
        let BeadRefusal::LegPastFace { room, .. } = leg_room(r) else {
            panic!("not the closed form's room")
        };
        close(room.mm(), 0.05);
    }
}

/// A crown too large for both a planar and a curved bead in one call names the smallest
/// fit over both: legs 4, a sagitta of 3, the straight bead's bound the planar section's
/// and the rod's its overhang bound, `(c / 2) tan(22.5°)` (1.1716), which is the smaller.
/// Built at that fit, both beads are made. The pin's #25102 follow-up (the planar group's
/// fit named over the foot blend's joints too).
#[test]
fn a_crown_too_large_for_a_planar_and_a_curved_bead_names_the_smaller_fit() {
    let part = rod_and_block_on_plate();
    let js = [
        joint(edge_at(&part, [20.0, 10.0, 10.0]), 4.0, 4.0),
        joint(rod_foot(&part), 4.0, 4.0),
    ];
    let err = run(&part, &js, Crown::Convex(mm(3.0))).unwrap_err();
    let fit = err.largest_sagitta(mm(1e-5)).unwrap().mm();
    let bound = 0.5 * f64::sqrt(32.0) * fmath::tan(core::f64::consts::FRAC_PI_8);
    assert!(fit <= bound && fit >= bound - 2e-4, "{fit} {bound}");
    let ok = run(&part, &js, Crown::Convex(mm(fit))).unwrap();
    assert_eq!(ok.len(), 2);
}

// ---- a branch tube on a main tube (#23874) ------------------------------------------------

/// A main tube of diameter 40 along z from z = -60 to 60, and a branch of diameter 20 from its
/// axis along x, 60 long, united: the joint line is the edges lying on both cylinders, in
/// order along it. The pin's `tubes(branch_on_main(10, x))`, where the joint is one edge;
/// here the union cuts it at the tubes' seams into three edges that run on.
fn branch_on_main() -> (Brep, Vec<EdgeId>) {
    let d = doc();
    let main = Frame::new(Point3::new(0.0, 0.0, -60.0), Vec3::Z, Vec3::X).unwrap();
    let main = scx_make::cylinder(&main, mm(20.0), mm(120.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let branch = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let branch = scx_make::cylinder(&branch, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let part = union(&main, &branch);
    let joints: Vec<EdgeId> = part
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (fmath::hypot(p.x, p.y) - 20.0).abs() < 1e-5
                && (fmath::hypot(p.y, p.z) - 10.0).abs() < 1e-5
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(joints.len(), 3, "{joints:?}");
    (part, joints)
}

/// The joint's face on the main tube (`main`) or on the branch.
fn tube_face(part: &Brep, e: EdgeId, main: bool) -> FaceId {
    part.edge(e)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c)
                if ((c.radius().mm() - 20.0).abs() < 1e-9) == main)
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// Every joint of the tee, legs `leg` along the main tube's face (`main`) or the branch's,
/// and 4 along the other.
fn tee_joints(part: &Brep, es: &[EdgeId], main: bool, leg: f64) -> Vec<Joint> {
    es.iter()
        .map(|&e| Joint {
            edge: e,
            legs: legs(leg, 4.0),
            along: Some(tube_face(part, e, main)),
        })
        .collect()
}

/// Round the tee the flat bead with 4 mm legs is one weld of the joint's three edges, of
/// 526.83 mm3: the pin's `a_bead_body_runs_round_a_tube_joint` (526.83, against 526.847 by
/// independent slices of its true section times the step of its centroid along the joint).
/// The three edges run on along one curve, so they are one bead, as the pin's one edge:
/// the same body whichever order they are picked in.
#[test]
fn a_bead_body_runs_round_a_tube_joint() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let welds = run_welds(&part, &js, Crown::Flat).unwrap();
    let [weld] = &welds[..] else {
        panic!("{} welds", welds.len())
    };
    assert_eq!(weld.joints().as_ref(), &[0, 1, 2]);
    let got = volume(weld.body());
    assert!((got - 526.83).abs() <= 0.05, "{got}");
    let turned: Vec<Joint> = js.iter().rev().copied().collect();
    let again = run_welds(&part, &turned, Crown::Flat).unwrap();
    let [w] = &again[..] else {
        panic!("{} welds", again.len())
    };
    assert_eq!(
        scx_record::encode(w.body()).unwrap(),
        scx_record::encode(weld.body()).unwrap()
    );
}

/// A crown too large for the tee names the lower end of its bound enclosed over the whole
/// joint (the pin's `bound_over`), and a bead at it builds: concave and convex, legs 4. The
/// pin's `the_bound_enclosed_over_a_joint_is_below_the_bound_at_every_parameter` (its tee),
/// through the refusal; its check against the bound at 2001 parameters reads the foot blend's
/// own bound, which scx does not expose, and the rod's case is `bead`'s
/// `rod_bead_sagitta_past_its_bound_names_the_fit`.
#[test]
fn a_crown_too_large_for_a_tee_names_the_bound_enclosed_over_it() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    for crown in [Crown::Concave as fn(Length) -> Crown, Crown::Convex] {
        let err = run_welds(&part, &js, crown(mm(5.0))).unwrap_err();
        let fit = err
            .largest_sagitta(mm(1e-5))
            .unwrap_or_else(|| panic!("{err:?}"))
            .mm();
        assert!(fit > 0.0 && fit < 5.0, "{fit}");
        let welds =
            run_welds(&part, &js, crown(mm(fit))).unwrap_or_else(|e| panic!("{fit}: {e:?}"));
        assert_eq!(welds.len(), 1);
        println!("tee fit {fit}");
    }
}

/// The joint's three edges at `leg` along the main tube's face (`main`) or the branch's.
fn tee_welds(part: &Brep, es: &[EdgeId], main: bool, leg: f64) -> Result<Vec<Weld>, BeadsError> {
    run_welds(part, &tee_joints(part, es, main, leg), Crown::Flat)
}

/// A leg is named only where that side's feet are proved at it, and "no toe at the leg"
/// only where the face's section is proved not to reach the leg (#23874). Along the main
/// tube no point of its face in some station's plane is 45 from the root (its section across
/// the joint's side is a circle whose far side is 40 from it), so a leg of 45 is refused as
/// `NoToe` for the joint (each of its three edges), naming the main tube's face and a leg
/// below 45, and the bead at the leg named builds. Along the branch the toe at 45 lies past
/// its end, 40 from the root on top: scx refuses that as `ToeOffFace` with a room of 40 (the
/// pin's foot solve does not reach a toe on the face there and names `NoToeAtLeg`). The
/// pin's `a_leg_too_large_on_a_tee_names_a_leg_whose_feet_are_proved`.
#[test]
fn a_leg_too_large_on_a_tee_names_a_leg_whose_feet_are_proved() {
    let (part, es) = branch_on_main();
    let Err(BeadsError::Joints(all)) = tee_welds(&part, &es, true, 45.0) else {
        panic!("a leg of 45 along the main tube is not refused per joint")
    };
    assert_eq!(all.iter().map(|f| f.joint).collect::<Vec<_>>(), [0, 1, 2]);
    let BeadError::Refused(BeadRefusal::NoToe {
        face,
        fit: Some(fit),
        ..
    }) = all[0].error
    else {
        panic!("{all:?}")
    };
    assert!(all.iter().all(|f| f.error == all[0].error), "{all:?}");
    assert_eq!(face, tube_face(&part, es[0], true));
    let fit = fit.mm();
    assert!(fit > 0.0 && fit < 45.0, "{fit}");
    if let Err(r) = tee_welds(&part, &es, true, fit) {
        panic!("the bead at the leg named, {fit}: {r:?}");
    }
    let Err(BeadsError::Joints(all)) = tee_welds(&part, &es, false, 45.0) else {
        panic!("a leg of 45 along the branch is not refused per joint")
    };
    assert_eq!(all.len(), 3, "{all:?}");
    let BeadError::Refused(BeadRefusal::ToeOffFace { face, room, .. }) = all[0].error else {
        panic!("{all:?}")
    };
    assert_eq!(face, tube_face(&part, es[0], false));
    assert!(room.mm() > 40.0 - 1e-4 && room.mm() <= 40.0, "{room:?}");
}

/// A leg the face reaches is never refused for having no toe (#23874): round the tee every
/// station's section of each face reaches at least 40 from the root, so a leg of 22 has a
/// toe on both faces all along the joint. Whatever refuses it, it is not `NoToe`: along the
/// branch the bead builds, along the main tube its feet are not proved. The pin's
/// `a_leg_both_faces_of_a_tee_reach_is_not_refused_for_no_toe`.
#[test]
fn a_leg_both_faces_of_a_tee_reach_is_not_refused_for_no_toe() {
    let (part, es) = branch_on_main();
    tee_welds(&part, &es, false, 22.0).unwrap();
    let e = tee_welds(&part, &es, true, 22.0).unwrap_err();
    assert!(!format!("{e:?}").contains("NoToe"), "{e:?}");
}

/// A refusal's size is searched over the whole weld, not the failed piece's alone: round the
/// tee the concave bound changes along the joint, and a stitch of three short spans that is
/// too deep names the least depth any of its spans names alone, to the bit, and at exactly
/// that depth the stitch builds. Both ways round the joint, so that in one the first span
/// is not the tightest. The pin's `a_stitch_too_deep_names_the_least_depth_of_its_spans`.
#[test]
fn a_stitch_too_deep_names_the_least_depth_of_its_spans() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let bead = |spans: &[(f64, f64)], h: f64| {
        let along = BeadRun::new(spans, [BeadEnd::Square; 2]).unwrap();
        run_welds_on(&part, &js, Crown::Concave(mm(h)), &along)
    };
    for stitch in [
        [(0.02, 0.08), (0.10, 0.16), (0.18, 0.24)],
        [(0.76, 0.82), (0.84, 0.90), (0.92, 0.98)],
    ] {
        // a depth of 1.3 is too deep for every span here: each call is refused with a depth
        let depth = |spans: &[(f64, f64)]| {
            let Err(e) = bead(spans, 1.3) else {
                panic!("{spans:?} was built at a depth of 1.3")
            };
            e.largest_sagitta(mm(zone())).map_or_else(
                || panic!("{spans:?} refused without a depth: {e:?}"),
                Length::mm,
            )
        };
        let alone: Vec<f64> = stitch.iter().map(|&s| depth(&[s])).collect();
        let least = alone.iter().copied().fold(f64::INFINITY, f64::min);
        let together = depth(&stitch);
        println!("spans alone {alone:?}, together {together}");
        assert_eq!(
            together.to_bits(),
            least.to_bits(),
            "{together} against {alone:?}"
        );
        assert!(bead(&stitch, together).is_ok(), "{together}");
    }
}

/// Shaped ends round the tee (#18495): two spans of the joint, each with a taper at its start
/// and a round at its end, build as solids holding less than the square-ended spans and more
/// than half of them, flat and convex. A span too short for its two ends is refused as
/// `SpanShort` round the tube, and between the plates for either shape. The pin's
/// `shaped_ends_are_built_round_a_tube_and_short_spans_are_refused` (its face counts read the
/// pin's procedural definitions, which scx's bead faces do not carry: the volumes stand in).
#[test]
fn shaped_ends_are_built_round_a_tube_and_short_spans_are_refused() {
    let (part, es) = branch_on_main();
    let js: Vec<Joint> = es.iter().map(|&e| joint(e, 4.0, 4.0)).collect();
    let spans = [(0.1, 0.4), (0.6, 0.9)];
    let shaped = BeadRun::new(&spans, [BeadEnd::Taper, BeadEnd::Round]).unwrap();
    let square = BeadRun::new(&spans, [BeadEnd::Square; 2]).unwrap();
    let total = |welds: &[Weld]| -> f64 {
        welds
            .iter()
            .map(|w| {
                assert_eq!(class(w.body()), Class::Solid);
                volume(w.body())
            })
            .sum()
    };
    let short = BeadRun::new(&[(0.5, 0.52)], [BeadEnd::Taper, BeadEnd::Round]).unwrap();
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let got = total(&run_welds_on(&part, &js, crown, &shaped).unwrap());
        let full = total(&run_welds_on(&part, &js, crown, &square).unwrap());
        assert!(got < full && got > 0.5 * full, "{crown:?}: {got} of {full}");
        let err = run_welds_on(&part, &js, crown, &short).unwrap_err();
        assert!(
            format!("{err:?}").contains("SpanShort"),
            "{crown:?}: {err:?}"
        );
    }
    let t = tee();
    let j = [joint(edge_at(&t, [55.0, 50.0, 10.0]), LEG, LEG)];
    for e in [BeadEnd::Taper, BeadEnd::Round] {
        let short = BeadRun::new(&[(0.5, 0.52)], [e; 2]).unwrap();
        let err = run_welds_on(&t, &j, Crown::Convex(mm(1.0)), &short).unwrap_err();
        assert!(format!("{err:?}").contains("SpanShort"), "{e:?}: {err:?}");
    }
}
