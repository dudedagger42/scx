// Written for solidcorex. Apache-2.0.
//! `draft_faces` (research 78 LO11): a box side drafted about its bottom edge to the wedge, a
//! cylinder to the frustum, a pin that narrows and a hole that widens, each held to its
//! closed-form volume and surface and to the check, run twice for the same record bytes; the
//! hinge proof's refusals by name; and a draft whose wall meets a hole refused, naming both.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, with_cx, with_nurbs_image_over};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{DraftRefusal, Drafted, LocalError, LocalRefusal, ReplaceRefusal, draft_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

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

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// The plane through `o` with normal `n`.
fn neutral(o: [f64; 3], n: [f64; 3]) -> Plane {
    let z = Vec3::new(n[0], n[1], n[2]);
    let hint = if n[0].abs() < 0.9 { Vec3::X } else { Vec3::Z };
    Plane::new(Frame::new(Point3::new(o[0], o[1], o[2]), z, hint).unwrap())
}

fn floor() -> Plane {
    neutral([0.0; 3], [0.0, 0.0, 1.0])
}

fn up() -> UnitVec3 {
    UnitVec3::Z
}

fn draft(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
) -> Result<Done<Drafted>, LocalError> {
    with_cx(|cx| draft_faces(b, faces, n, pull, angle, cx))
}

/// The drafted face `f` in `done`: `f` itself, or the face made in its place (a whole round
/// wall contracting is rebuilt by a Boolean, its lineage `f`).
fn drafted_face(done: &Done<Drafted>, f: FaceId) -> scx_brep::Face<'_> {
    done.body.face(f).unwrap_or_else(|| {
        let made = done
            .changes
            .faces
            .created
            .iter()
            .find(|(_, os)| os.contains(scx_brep::Origin::Face(f)))
            .unwrap()
            .0;
        done.body.face(made).unwrap()
    })
}

/// Drafts, then holds the result to the check, its volume and a second run's bytes.
fn drafted(
    b: &Brep,
    faces: &[FaceId],
    n: &Plane,
    pull: UnitVec3,
    angle: f64,
    want: f64,
) -> Done<Drafted> {
    let done = draft(b, faces, n, pull, angle).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = draft(b, faces, n, pull, angle).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn refusal(r: Result<Done<Drafted>, LocalError>) -> DraftRefusal {
    match r {
        Err(LocalError::Refused(LocalRefusal::Draft(d))) => d,
        other => panic!("not a draft refusal: {:?}", other.map(|d| d.report.work)),
    }
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> scx_make::Made<scx_make::BlockFaces> {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc())).unwrap()
}

fn cube() -> scx_make::Made<scx_make::BlockFaces> {
    block_at([0.0; 3], [10.0; 3])
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// A square `size` x `size` block `h` high with a hole of radius `r` at `at` through it.
fn holed(size: f64, h: f64, at: [f64; 2], r: f64) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let outer = polygon(&[[0.0, 0.0], [size, 0.0], [size, size], [0.0, size]]);
    let hole = vec![Segment::circle(
        Point2::new(at[0], at[1]),
        r,
        Sense::Reversed,
    )];
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn plane_of(b: &Brep, f: FaceId) -> Plane {
    match b.face(f).unwrap().surface() {
        Surface::Plane(p) => *p,
        s => panic!("not a plane: {s:?}"),
    }
}

/// The plane holds `q` and has the unit normal `n` up to sign.
fn plane_is(p: &Plane, q: Point3, n: Vec3) {
    let z = p.frame().z().as_vec();
    assert!(
        (z.dot(n).abs() - 1.0).abs() < 1e-14,
        "normal {z:?} not {n:?}"
    );
    let d = (q - p.frame().origin()).dot(z);
    assert!(d.abs() < 1e-12, "{q:?} {d} off the plane");
}

fn frustum(h: f64, r_lo: f64, r_hi: f64) -> f64 {
    PI * h / 3.0 * (r_lo * r_lo + r_lo * r_hi + r_hi * r_hi)
}

/// Truth: a box side drafted 5 degrees about its bottom edge, pulled up, is the wedge's plane
/// `x = 10 - z tan 5`, through (10, 0, 0) with normal (cos 5, 0, sin 5); the volume loses
/// the wedge `500 tan 5`.
#[test]
fn a_side_turns_about_its_line_on_the_neutral_plane() {
    let b = cube();
    let side = b.faces.sides[1];
    let t = 5.0 * DEG;
    let done = drafted(
        &b.body,
        &[side],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    let p = plane_of(&done.body, side);
    let (s, c) = fmath::sin_cos(t);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::new(c, 0.0, s));
    plane_is(&p, Point3::new(10.0, 7.0, 0.0), Vec3::new(c, 0.0, s));
    // No face apart from the four neighbours stands near the new side: the break-through
    // check computes nothing beyond the replacement's own sections.
    let replaced =
        with_cx(|cx| scx_local::replace_faces(&b.body, &[(side, Surface::Plane(p))], cx)).unwrap();
    assert_eq!(done.report.work, replaced.report.work);
}

/// An oblique neutral plane `0.6 y + 0.8 z = 0`: the hinge is the side's trace on it, the
/// lean direction (0, 0.6, 0.8) at sin alpha = 0.8, so sin phi = sin 5 / 0.8 and the side
/// loses `tan phi * (0.6 * 500 + 0.8 * 500)`.
#[test]
fn an_oblique_neutral_plane_hinges_on_its_trace() {
    let b = cube();
    let side = b.faces.sides[1];
    let t = 5.0 * DEG;
    let sp = fmath::sin(t) / 0.8;
    let cp = (1.0 - sp * sp).sqrt();
    let want = 1000.0 - sp / cp * 700.0;
    let n = neutral([0.0; 3], [0.0, 0.6, 0.8]);
    let done = drafted(&b.body, &[side], &n, up(), t, want);
    let p = plane_of(&done.body, side);
    let normal = Vec3::new(cp, 0.6 * sp, 0.8 * sp);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), normal);
    // its trace on the neutral plane stays put
    plane_is(&p, Point3::new(10.0, -8.0, 6.0), normal);
    assert!((p.frame().z().dot(*up()).abs() - fmath::sin(t)).abs() < 1e-15);
}

#[test]
fn a_face_that_is_no_side_is_refused() {
    let b = cube();
    let (top, side) = (b.faces.top, b.faces.sides[1]);
    let t = 5.0 * DEG;
    assert_eq!(
        refusal(draft(&b.body, &[top], &floor(), up(), t)),
        DraftRefusal::PlaneAcrossPull { face: top }
    );
    let wall = neutral([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        refusal(draft(&b.body, &[side], &wall, up(), t)),
        DraftRefusal::PullInNeutralPlane { face: side }
    );
    // a side parallel to the neutral plane, the pull a hair off it: no hinge
    assert_eq!(
        refusal(draft(&b.body, &[side], &wall, unit(1e-7, 0.0, 1.0), t)),
        DraftRefusal::PlaneParallelToNeutral { face: side }
    );
    // the hinge along the pull: the side leans to neither side of it
    let along = neutral([0.0; 3], [0.6, 0.8, 0.0]);
    assert_eq!(
        refusal(draft(&b.body, &[side], &along, unit(1e-7, 0.0, 1.0), t)),
        DraftRefusal::HingeAlongPull { face: side }
    );
    let ball = scx_make::sphere(&plain(), mm(5.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let f = ball.faces.face;
    assert_eq!(
        refusal(draft(&ball.body, &[f], &floor(), up(), t)),
        DraftRefusal::NotPlaneOrCone { face: f }
    );
}

#[test]
fn bad_calls_are_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    for a in [f64::INFINITY, f64::NAN, PI / 2.0, -PI / 2.0] {
        assert_eq!(
            refusal(draft(&b.body, &[side], &floor(), up(), a)),
            DraftRefusal::AngleOutOfRange
        );
    }
    assert!(matches!(
        draft(&b.body, &[], &floor(), up(), 0.1),
        Err(LocalError::Refused(LocalRefusal::NoFaces))
    ));
    assert!(matches!(
        draft(&b.body, &[side, side], &floor(), up(), 0.1),
        Err(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::Repeated { face }
        ))) if face == side
    ));
    // angle 0: the faces are checked, the body comes back with no work
    let same = draft(&b.body, &[side], &floor(), up(), 0.0).unwrap();
    close(vol(&same.body), 1000.0);
    assert_eq!(same.report.work, 0);
}

/// Truth: a pin (cylinder r 5 about z, 10 high) drafted 5 degrees about its bottom narrows to
/// the frustum of radii 5 and 5 - 10 tan 5; a hole of radius 2 through a 10 cube widens to
/// the frustum of radii 2 and 2 + 10 tan 5.
#[test]
fn a_pin_narrows_and_a_hole_widens() {
    let t = 5.0 * DEG;
    let k = fmath::tan(t);
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let done = drafted(
        &pin.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(10.0, 5.0, 5.0 - 10.0 * k),
    );
    let Surface::Cone(c) = drafted_face(&done, wall).surface() else {
        panic!("not a cone");
    };
    // the cone keeps the cylinder's axis, its radius 5 on the neutral plane
    assert_eq!(c.frame().z().as_vec().cross(Vec3::Z).length(), 0.0);
    assert!((c.half_angle().abs() - t).abs() < 1e-15);
    assert!((c.radius().mm() - 5.0).abs() < 1e-12);

    let h = holed(10.0, 10.0, [5.0, 5.0], 2.0);
    let hole = h.faces.walls[1][0];
    let want = 1000.0 - PI * (40.0 + 200.0 * k + 1000.0 * k * k / 3.0);
    drafted(&h.body, &[hole], &floor(), up(), t, want);
}

/// The pull against a pin's axis: pulled down it narrows going down, so drafted about its
/// bottom it widens going up, radius 5 + z tan 5.
#[test]
fn a_pin_pulled_against_its_axis() {
    let t = 5.0 * DEG;
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let want = frustum(10.0, 5.0, 5.0 + 10.0 * fmath::tan(t));
    drafted(&pin.body, &[pin.faces.wall], &floor(), -up(), t, want);
}

/// A drafted cylinder keeps its source axis to the bit, about a neutral plane at its top
/// pulled either way.
#[test]
fn a_drafted_cylinder_keeps_its_source_axis() {
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let Surface::Cylinder(src) = pin.body.face(wall).unwrap().surface() else {
        panic!("not a cylinder");
    };
    let top = neutral([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    for (pull, deg) in [(up(), 3.0), (-up(), 5.0)] {
        let t = deg * DEG;
        // radius 5 at z = 10, slope -s tan t along +z for pull s z
        let s = pull.z;
        let want = frustum(10.0, 5.0 + 10.0 * s * fmath::tan(t), 5.0);
        let done = drafted(&pin.body, &[wall], &top, pull, t, want);
        let Surface::Cone(c) = drafted_face(&done, wall).surface() else {
            panic!("not a cone");
        };
        assert_eq!(c.frame().x(), src.frame().x());
        assert_eq!(
            c.frame()
                .z()
                .as_vec()
                .cross(src.frame().z().as_vec())
                .length(),
            0.0
        );
        assert_eq!(c.frame().origin(), Point3::new(0.0, 0.0, 10.0));
    }
}

/// A frustum r 10 to 8 over 20 drafted 5 degrees turns its generators from atan(-0.1) to
/// atan(-0.1) - 5 degrees; drafted by its own half-angle it becomes the cylinder r 10.
#[test]
fn a_cone_about_the_pull_turns_its_generators() {
    let made = scx_make::cone(
        &plain(),
        [mm(10.0), mm(8.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = made.faces.wall;
    let t = 5.0 * DEG;
    let k = fmath::tan(fmath::atan(-0.1) - t);
    drafted(
        &made.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(20.0, 10.0, 10.0 + 20.0 * k),
    );
    let Surface::Cone(c) = made.body.face(wall).unwrap().surface() else {
        panic!("not a cone");
    };
    let half = c.half_angle();
    // the angle that cancels the taper: half' = half - theta = 0 for a pin pulled along +z
    let s = c.sense().sign() * c.frame().z().z;
    let done = drafted(
        &made.body,
        &[wall],
        &floor(),
        up(),
        half * s,
        PI * 100.0 * 20.0,
    );
    let Surface::Cylinder(cyl) = drafted_face(&done, wall).surface() else {
        panic!("not a cylinder");
    };
    assert!((cyl.radius().mm() - 10.0).abs() < 1e-12);
}

/// A cone r 10 to 5 over 10 has its apex at z = 20: a neutral plane at 25 or 21 is past it,
/// at 15 (radius 2.5) the cone drafts about its circle there.
#[test]
fn a_cone_about_a_plane_at_or_past_its_apex_is_refused_as_such() {
    let made = scx_make::cone(
        &plain(),
        [mm(10.0), mm(5.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = made.faces.wall;
    let t = 5.0 * DEG;
    for z in [25.0, 21.0, 20.0] {
        assert_eq!(
            refusal(draft(
                &made.body,
                &[wall],
                &neutral([0.0, 0.0, z], [0.0, 0.0, 1.0]),
                up(),
                t
            )),
            DraftRefusal::NeutralPlanePastApex { face: wall }
        );
    }
    let k = fmath::tan(fmath::atan(-0.5) - t);
    let want = frustum(10.0, 2.5 - 15.0 * k, 2.5 - 5.0 * k);
    let n = neutral([0.0, 0.0, 15.0], [0.0, 0.0, 1.0]);
    drafted(&made.body, &[wall], &n, up(), t, want);
}

#[test]
fn a_cylinder_off_the_pull_is_refused() {
    let pin =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = pin.faces.wall;
    let t = 5.0 * DEG;
    let x = neutral([0.0; 3], [1.0, 0.0, 0.0]);
    assert_eq!(
        refusal(draft(&pin.body, &[wall], &x, UnitVec3::X, t)),
        DraftRefusal::AxisNotAlongPull { face: wall }
    );
    assert_eq!(
        refusal(draft(&pin.body, &[wall], &x, up(), t)),
        DraftRefusal::AxisInNeutralPlane { face: wall }
    );
}

/// The hinge `x = 10, 0.99 y + 0.141 z = 0` is at sin alpha = 0.141 / |(0.99, 0.141)| to
/// the pull: 10 degrees cannot be reached about it, and the refusal's bound is just under
/// asin(sin alpha); 5 degrees can, its new normal at sin 5 to the pull.
#[test]
fn a_draft_steeper_than_its_hinge_is_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    let n = neutral([0.0; 3], [0.0, 0.99, 0.141]);
    let sin_alpha = 0.141 / fmath::hypot(0.99, 0.141);
    let DraftRefusal::AngleTooSteep { face, clear } =
        refusal(draft(&b.body, &[side], &n, up(), 10.0 * DEG))
    else {
        panic!("not too steep");
    };
    assert_eq!(face, side);
    let clear = clear.unwrap();
    let truth = fmath::asin(sin_alpha);
    assert!(clear <= truth && clear > truth - 1e-12, "{clear} {truth}");
    // the bound itself passes the hinge
    assert!(!matches!(
        draft(&b.body, &[side], &n, up(), clear),
        Err(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::AngleTooSteep { .. }
        )))
    ));
    let t = 5.0 * DEG;
    let sp = fmath::sin(t) / sin_alpha;
    let tan_phi = sp / (1.0 - sp * sp).sqrt();
    let want = 1000.0 - tan_phi * (0.99 * 500.0 + 0.141 * 500.0) / fmath::hypot(0.99, 0.141);
    let done = drafted(&b.body, &[side], &n, up(), t, want);
    let p = plane_of(&done.body, side);
    assert!((p.frame().z().dot(*up()).abs() - fmath::sin(t)).abs() < 1e-15);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), p.frame().z().as_vec());
}

/// A face 1e-7 radians off parallel to a neutral plane that holds the pull to 1e-7: its
/// hinge is not proved to the condition, a typed refusal (never a NaN hinge); at 1e-170
/// radians `|n x N|^2` underflows and no hinge is proved either.
#[test]
fn an_ill_conditioned_hinge_is_refused() {
    let b = cube();
    let side = b.faces.sides[1];
    let pull = unit(1e-7, 0.0, 1.0);
    for n in [
        neutral([3.0, 0.0, 0.0], [1.0, 1e-7, 0.0]),
        neutral([0.0; 3], [1.0, 1e-170, 0.0]),
    ] {
        assert_eq!(
            refusal(draft(&b.body, &[side], &n, pull, 5.0 * DEG)),
            DraftRefusal::PlaneParallelToNeutral { face: side }
        );
    }
}

/// Truth: a 40 x 40 x 20 block with a hole r 1 at (37, 20); its side x = 40 drafted 30
/// degrees reaches the hole (the plane meets x = 38 at z = 20 from atan 0.1 on), refused
/// naming both faces with a bound just under atan 0.1; at 5 degrees it keeps clear and the
/// block loses the wedge `8000 tan 5`.
#[test]
fn a_draft_through_a_hole_near_the_side_is_refused() {
    let h = holed(40.0, 20.0, [37.0, 20.0], 1.0);
    let (side, hole) = (h.faces.walls[0][1], h.faces.walls[1][0]);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
    } = refusal(draft(&h.body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!((face, g), (side, hole));
    let clear = clear.unwrap();
    let truth = fmath::atan(0.1_f64);
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    let t = 5.0 * DEG;
    let want = 32000.0 - PI * 20.0 - 8000.0 * fmath::tan(t);
    let done = drafted(&h.body, &[side], &floor(), up(), t, want);
    // at 5 degrees the side's box (x from 40 - 20 tan 5) misses the hole's (x to 38), so
    // the check adds no section to the replacement's own work; no point sampling
    assert!(done.report.work > 0);
}

/// A pocket 5 deep into the side x = 40 (y 15..25, z 5..15): its faces share the side's
/// vertices, so the replacement judges them; at 5 degrees the side and the pocket close to
/// `31500 - 7000 tan 5`, at 30 degrees the pocket's ceiling would turn inside out and is no
/// break-through.
#[test]
fn a_draft_into_the_empty_space_of_a_pocket_is_not_a_break_through() {
    let block = block_at([0.0; 3], [40.0, 40.0, 20.0]);
    let cut = block_at([35.0, 15.0, 5.0], [6.0, 10.0, 10.0]);
    let body = with_cx(|cx| boolean(&block.body, &cut.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let side = body
        .faces()
        .find(|f| {
            let bb = f.bounding_box().unwrap();
            (bb.min().x - 40.0).abs() < 1e-3 && (bb.max().x - 40.0).abs() < 1e-3
        })
        .unwrap()
        .id();
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        31500.0 - 7000.0 * fmath::tan(t),
    );
    let steep = draft(&body, &[side], &floor(), up(), 30.0 * DEG);
    assert!(!matches!(
        steep,
        Err(LocalError::Refused(LocalRefusal::Draft(
            DraftRefusal::BreaksThrough { .. }
        )))
    ));
}

/// `body` with each of `faces` given as the NURBS image of its surface over its edges' box
/// widened by `pad` (`LO11n`'s truth bodies).
fn with_nurbs_images(body: &Brep, faces: &[FaceId], pad: f64) -> Brep {
    faces
        .iter()
        .fold(body.clone(), |b, &f| with_nurbs_image_over(&b, f, pad))
}

/// `LO11n`: the cube's side x = 10 drafted 5 degrees with every other face the NURBS image of
/// its plane. The neighbours' sections are traced (`LO3n`), the far side's box misses the new
/// side's, and the closed form is the analytic cube's: the wedge plane through (10, 0, 0)
/// with normal (cos 5, 0, sin 5), V = 1000 - 500 tan 5. The NURBS side x = 0, a plane's
/// image swept along the pull, drafted the same way is the mirror wedge on its wall.
#[test]
fn a_side_drafted_among_nurbs_neighbours_is_the_wedge() {
    let b = cube();
    let side = b.faces.sides[1];
    let others = [
        b.faces.top,
        b.faces.bottom,
        b.faces.sides[0],
        b.faces.sides[2],
        b.faces.sides[3],
    ];
    // trimmed patches: a section ending exactly at a patch's domain corner (the hinge's end
    // on an untrimmed front image) is left Unresolved by the trace (Open in research 78)
    let body = with_nurbs_images(&b.body, &others, 2.0);
    assert!(
        others
            .iter()
            .all(|&f| matches!(body.face(f).unwrap().surface(), Surface::Nurbs(_)))
    );
    let t = 5.0 * DEG;
    let done = drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    let p = plane_of(&done.body, side);
    let (s, c) = fmath::sin_cos(t);
    plane_is(&p, Point3::new(10.0, 0.0, 0.0), Vec3::new(c, 0.0, s));
    // The NURBS side x = 0, swept straight along the pull, takes its drafted wall (`PF866`):
    // the same wedge on the other side.
    let west = b.faces.sides[3];
    let done = drafted(
        &body,
        &[west],
        &floor(),
        up(),
        t,
        1000.0 - 500.0 * fmath::tan(t),
    );
    assert!(matches!(
        done.body.face(west).unwrap().surface(),
        Surface::Nurbs(_)
    ));
}

/// `PF866`: a pin of radius 5 and height 10 made of two half-round sides, each given as its
/// NURBS image (rational quadratic round the axis, linear along it), so each is swept along
/// the pull and takes the drafted wall. Drafted 5 degrees about its bottom it is the frustum
/// of radii 5 and 5 - 10 tan 5, the cylinder's own cone, to the walls' certified nets; the two
/// walls are tangent along their edges, which are given (no section). At 30 degrees the
/// section shrinks to the axis 5 / tan 30 = 8.66 up, under the top: the wall folds. The NURBS
/// image of the top, across the pull, is not swept along it.
#[test]
fn a_nurbs_pin_takes_the_drafted_wall() {
    let c = Point2::new(0.0, 0.0);
    let (e, w) = (Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0));
    let outline = vec![
        Segment::arc(c, e, w, Sense::Forward),
        Segment::arc(c, w, e, Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let pin = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = pin.faces.walls[0].clone();
    let body = with_nurbs_images(&pin.body, &sides, 0.0);
    let t = 5.0 * DEG;
    let done = draft(&body, &sides, &floor(), up(), t).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let want = frustum(10.0, 5.0, 5.0 - 10.0 * fmath::tan(t));
    let got = vol(&done.body);
    assert!((got - want).abs() <= 1e-7 * want, "{got} != {want}");
    for &f in &sides {
        assert!(matches!(
            done.body.face(f).unwrap().surface(),
            Surface::Nurbs(_)
        ));
    }
    assert!(matches!(
        refusal(draft(&body, &sides, &floor(), up(), 30.0 * DEG)),
        DraftRefusal::WallFolds { face } if sides.contains(&face)
    ));
    let top = pin.faces.end;
    let flat = with_nurbs_image_over(&pin.body, top, 6.0);
    assert_eq!(
        refusal(draft(&flat, &[top], &floor(), up(), t)),
        DraftRefusal::NotSweptAlongPull { face: top }
    );
}

/// A cubic's part of `x dy` round a loop and its length, by 5-point Gauss on 64 pieces (`x y'`
/// is of degree 5: exact).
fn cubic_area_length(cubic: &[Point2; 4]) -> (f64, f64) {
    let nodes = [
        -0.906_179_845_938_664,
        -0.538_469_310_105_683,
        0.0,
        0.538_469_310_105_683,
        0.906_179_845_938_664,
    ];
    let weights = [
        0.236_926_885_056_189,
        0.478_628_670_499_366,
        0.568_888_888_888_889,
        0.478_628_670_499_366,
        0.236_926_885_056_189,
    ];
    let at = |t: f64| {
        let s = 1.0 - t;
        let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        let db = [
            -3.0 * s * s,
            3.0 * s * (s - 2.0 * t),
            3.0 * t * (2.0 * s - t),
            3.0 * t * t,
        ];
        let (mut q, mut dq) = ([0.0; 2], [0.0; 2]);
        for k in 0..4 {
            let c = [cubic[k].x, cubic[k].y];
            for i in 0..2 {
                q[i] += b[k] * c[i];
                dq[i] += db[k] * c[i];
            }
        }
        (q, dq)
    };
    let (mut area, mut length) = (0.0, 0.0);
    for piece in 0..64 {
        let (a, w) = (f64::from(piece) / 64.0, 1.0 / 64.0);
        for (x, g) in nodes.iter().zip(weights) {
            let (q, dq) = at(a + 0.5 * w * (1.0 + x));
            area += 0.5 * w * g * q[0] * dq[1];
            length += 0.5 * w * g * fmath::hypot(dq[0], dq[1]);
        }
    }
    (area, length)
}

/// A D: the square's sides `y = 0` and `y = 10` and `x = 0`, and `round` running tangent from
/// (10, 0) to (10, 10) round the end, of area `area` and length `length` with the square's
/// sides, turning a half turn smoothly; 10 high, every side drafted about the bottom 3
/// degrees in and out. At height `z` the section is the outline moved in by
/// `d = z tan(theta)`: with its two square corners its area is
/// `area - length d + (2 + pi / 2) d^2`, so the solid is
/// `area h - length t h^2 / 2 + (2 + pi / 2) t^2 h^3 / 3`.
fn d_drafts(round: Vec<Segment>, area: f64, length: f64) {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let mut outline = vec![Segment::line(pt(0.0, 0.0), pt(10.0, 0.0))];
    outline.extend(round);
    outline.extend([
        Segment::line(pt(10.0, 10.0), pt(0.0, 10.0)),
        Segment::line(pt(0.0, 10.0), pt(0.0, 0.0)),
    ]);
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let h = 10.0;
    let d = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = d.faces.walls[0].clone();
    for sense in [1.0, -1.0] {
        let theta = sense * 3.0 * DEG;
        let t = fmath::tan(theta);
        let done = draft(&d.body, &sides, &floor(), up(), theta).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        let want = area * h - length * t * h * h / 2.0 + (2.0 + PI / 2.0) * t * t * h * h * h / 3.0;
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{sense}: {got} != {want}"
        );
    }
}

/// `PF866` beside planes: the D's end is two cubics, the halves of (10, 0), (15, 0),
/// (15, 10), (10, 10) ([`d_drafts`]). The planes meet the cubics' walls, and the walls each
/// other, along given edges (tangent, no section).
#[test]
fn a_d_of_planes_and_a_cubic_drafts_with_tangent_edges_given() {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let cubics = [
        [pt(10.0, 0.0), pt(12.5, 0.0), pt(13.75, 2.5), pt(13.75, 5.0)],
        [
            pt(13.75, 5.0),
            pt(13.75, 7.5),
            pt(12.5, 10.0),
            pt(10.0, 10.0),
        ],
    ];
    let (mut area, mut length) = (0.0, 30.0);
    for c in &cubics {
        let (a, l) = cubic_area_length(c);
        area += a;
        length += l;
    }
    let round = cubics
        .iter()
        .map(|c| Segment::cubic(c[0], c[1], c[2], c[3]))
        .collect();
    d_drafts(round, area, length);
}

/// `PF866` beside a cone: the D's end is a quarter circle about (10, 5) of radius 5 to
/// (15, 5), then a cubic (15, 5), (15, 7.5), (12.5, 10), (10, 10) ([`d_drafts`]). The arc's
/// side drafts to a cone, which meets the cubic's wall along a given edge (tangent, no
/// section). The arc's `x dy` is `50 + 25 pi / 4` and its length `5 pi / 2`.
#[test]
fn a_d_of_planes_an_arc_and_a_cubic_drafts_with_tangent_edges_given() {
    let pt = |x: f64, y: f64| Point2::new(x, y);
    let cubic = [pt(15.0, 5.0), pt(15.0, 7.5), pt(12.5, 10.0), pt(10.0, 10.0)];
    let (a, l) = cubic_area_length(&cubic);
    let round = vec![
        Segment::arc(pt(10.0, 5.0), pt(10.0, 0.0), pt(15.0, 5.0), Sense::Forward),
        Segment::cubic(cubic[0], cubic[1], cubic[2], cubic[3]),
    ];
    d_drafts(round, a + 50.0 + 25.0 * PI / 4.0, l + 30.0 + 5.0 * PI / 2.0);
}

/// A 40 x 40 x 20 block with a square hole `[x0, x0 + 2] x [y0, y0 + 2]` through it, the
/// hole's four walls given as the NURBS images of their planes.
fn square_holed(x0: f64, y0: f64) -> (Brep, FaceId, Vec<FaceId>) {
    let outer = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]]);
    let hole = polygon(&[
        [x0, y0],
        [x0, y0 + 2.0],
        [x0 + 2.0, y0 + 2.0],
        [x0 + 2.0, y0],
    ]);
    let region = Region::new(outer, vec![hole], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let side = m.faces.walls[0][1];
    let walls = m.faces.walls[1].clone();
    (with_nurbs_images(&m.body, &walls, 0.0), side, walls)
}

/// `LO11n` truth: the square hole `[36, 38] x [19, 21]` with NURBS walls. The side x = 40
/// drafted 30 degrees about z = 0 meets the wall x = 38 at z = 2 / tan 30 < 20: refused,
/// naming the side and a hole wall (the traced section, cut where it crosses the walls'
/// edges), with a bound just under the angle at which the side first reaches that wall's box
/// at z = 20 (atan 0.1 for the near wall and the y walls, atan 0.2 for the far wall). At 5
/// degrees the side keeps clear: V = 32000 - 80 - 8000 tan 5.
#[test]
fn a_draft_through_a_nurbs_walled_hole_is_refused_naming_both() {
    let (body, side, walls) = square_holed(36.0, 19.0);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
    } = refusal(draft(&body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!(face, side);
    assert!(walls.contains(&g), "{g:?}");
    assert!(matches!(body.face(g).unwrap().surface(), Surface::Nurbs(_)));
    // the bound is for the named wall's box: the side first reaches it at its largest x
    // (38 for the y walls and the near wall, 36 for the far one), z = 20
    let near_x = body
        .face(g)
        .unwrap()
        .bounding_box()
        .unwrap()
        .max()
        .x
        .round();
    let truth = fmath::atan((40.0 - near_x) / 20.0);
    let clear = clear.unwrap();
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        32000.0 - 80.0 - 8000.0 * fmath::tan(t),
    );
}

/// `LO11n` truth: the square hole `[36, 38] x [2, 4]` with NURBS walls, the side x = 40
/// drafted about the oblique neutral plane `0.6 y + 0.8 z = 0` until `tan phi = 0.08`
/// (`sin theta = 0.8 sin phi`). The side's box reaches x = 36.8, past the hole's, so each
/// wall's section is traced; but over the hole (y <= 4, z <= 20) the side stays at
/// x >= 40 - 0.08 (2.4 + 16) > 38, so none meets inside both faces:
/// V = 32000 - 80 - 0.08 (0.6 * 16000 + 0.8 * 8000) = 30640. At `tan phi = 0.15` the side
/// reaches x = 37.24 over the hole: refused, naming a wall.
#[test]
fn an_oblique_draft_past_a_nurbs_walled_hole_traces_and_keeps_clear() {
    let (body, side, walls) = square_holed(36.0, 2.0);
    let n = neutral([0.0; 3], [0.0, 0.6, 0.8]);
    let theta = |tan_phi: f64| fmath::asin(0.8 * fmath::sin(fmath::atan(tan_phi)));
    let done = drafted(&body, &[side], &n, up(), theta(0.08), 30640.0);
    let p = plane_of(&done.body, side);
    let replaced =
        with_cx(|cx| scx_local::replace_faces(&body, &[(side, Surface::Plane(p))], cx)).unwrap();
    // a traced section for each wall whose box the side's reaches (x = 38 and both y walls;
    // the x = 36 wall lies past the side's box at x >= 36.8), beyond the replacement's own work
    assert!(
        done.report.work >= replaced.report.work + 3,
        "{} {}",
        done.report.work,
        replaced.report.work
    );
    let DraftRefusal::BreaksThrough { face, hole: g, .. } =
        refusal(draft(&body, &[side], &n, up(), theta(0.15)))
    else {
        panic!("not a break-through");
    };
    assert_eq!(face, side);
    assert!(walls.contains(&g), "{g:?}");
}

/// `LO11n` truth with a NURBS top: the square-holed block of the test above with its top also
/// a NURBS image. Drafted, the side's top edge is a traced NURBS curve, and a wall's section
/// crosses the top's surface: a NURBS curve against a NURBS surface both ways, searched since
/// 80 `BO23g`. The geometry is the test above's, so the answer is too: at 30 degrees the side
/// breaks through, naming the side and a wall with the bound for that wall's box; at 5
/// degrees it keeps clear, V = 32000 - 80 - 8000 tan 5.
#[test]
fn a_draft_through_a_nurbs_hole_under_a_nurbs_top_is_refused_naming_both() {
    let (body, side, walls) = square_holed(36.0, 19.0);
    let top = body
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.min().z > 19.0 && b.max().x > 39.0)
        })
        .unwrap()
        .id();
    let body = with_nurbs_images(&body, &[top], 2.0);
    let DraftRefusal::BreaksThrough {
        face,
        hole: g,
        clear,
    } = refusal(draft(&body, &[side], &floor(), up(), 30.0 * DEG))
    else {
        panic!("not a break-through");
    };
    assert_eq!(face, side);
    assert!(walls.contains(&g), "{g:?}");
    let near_x = body
        .face(g)
        .unwrap()
        .bounding_box()
        .unwrap()
        .max()
        .x
        .round();
    let truth = fmath::atan((40.0 - near_x) / 20.0);
    let clear = clear.unwrap();
    assert!(clear <= truth && clear > truth - 1e-6, "{clear} {truth}");
    let t = 5.0 * DEG;
    drafted(
        &body,
        &[side],
        &floor(),
        up(),
        t,
        32000.0 - 80.0 - 8000.0 * fmath::tan(t),
    );
}

/// solidcore#23001 (issue #22807, pin 750a307f11, `draft_surface`'s span test): an R 10, height 100
/// cylinder drafted 6 degrees about its base would close to a point at z = 10 / tan 6 (about
/// 95.1), inside the face, so it is refused (the pin: `ConeCloses`; scx: the replace step's
/// `ConePastApex`, the top's vertices past the apex); drafted 5 degrees its apex is at
/// about 114.3, past the top, and it builds the frustum of radii 10 and 10 - 100 tan 5.
#[test]
fn a_cylinder_that_closes_before_its_top_is_refused() {
    let tall = scx_make::cylinder(
        &plain(),
        mm(10.0),
        mm(100.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let wall = tall.faces.wall;
    // scx refuses it where its replace step finds the top's vertices past the new apex.
    assert!(matches!(
        draft(&tall.body, &[wall], &floor(), up(), 6.0 * DEG),
        Err(LocalError::Refused(LocalRefusal::Replace(
            ReplaceRefusal::ConePastApex { .. }
        )))
    ));
    let t = 5.0 * DEG;
    drafted(
        &tall.body,
        &[wall],
        &floor(),
        up(),
        t,
        frustum(100.0, 10.0, 10.0 - 100.0 * fmath::tan(t)),
    );
}

/// The faces of `b` that reach the floor and are not horizontal.
fn floor_sides(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let low = f.bounding_box().unwrap().min().z.abs() < 1e-3;
            low && !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// Parts on z = 0 to 50 with a notch r 1.2, 10 deep, through the rim at (0, 10): a cylinder
/// r 10, a block 20 x 20 and a frustum r 25 to 10. Their sides drafted 3 degrees about the
/// floor pass the notch's wall at the top: leaning in to y 7.38 (frustum 7.14), short of the
/// wall's y 8.8, leaning out to 12.62 (12.79), past its 11.2. The refusal names the side,
/// the wall and a corner of the notch on the rim.
///
/// Truth for the bound: the side's radius (or y) `h0 - k z` is in the wall's 8.8 to 11.2 only
/// on one side of `z = zc`, so no common point is nearer than `|50 - zc|` to the corner
/// (+-1.2, 10, 50), and the one at y 8.8 or 11.2 is nearer than that and a step of 1.2 each
/// way across; the bound found is more than a third of that and no more than it.
#[test]
fn a_side_drafted_past_a_notch_in_its_rim_is_refused_naming_the_wall() {
    let d = doc();
    let cyl = |at: Point3, r: f64, h: f64| {
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&d))
            .unwrap()
            .body
    };
    let frustum = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let parts = [
        (cyl(Point3::new(0.0, 0.0, 0.0), 10.0, 50.0), 10.0, 0.0),
        (
            block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 50.0]).body,
            10.0,
            0.0,
        ),
        (frustum, 25.0, 0.3),
    ];
    let notch = cyl(Point3::new(0.0, 10.0, 40.0), 1.2, 10.0);
    for (i, (part, h0, k0)) in parts.iter().enumerate() {
        let body = with_cx(|cx| boolean(part, &notch, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let sides = floor_sides(&body);
        for angle in [3.0 * DEG, -3.0 * DEG] {
            let DraftRefusal::MissesWall {
                face,
                wall,
                vertex,
                clear,
            } = refusal(draft(&body, &sides, &floor(), up(), angle))
            else {
                panic!("part {i} at {angle}: not a wall missed");
            };
            let p = body.vertex(vertex).unwrap().point();
            assert!((p.x.abs() - 1.2).abs() < 0.2 && (p.z - 50.0).abs() < 1e-9);
            assert!(p.y > 9.0, "{p:?}");
            let on = |f: FaceId| {
                body.face(f)
                    .unwrap()
                    .uses()
                    .any(|u| u.start().id() == vertex)
            };
            assert!(sides.contains(&face) && on(face) && on(wall));
            let Surface::Cylinder(c) = body.face(wall).unwrap().surface() else {
                panic!("the wall is the notch's cylinder");
            };
            assert!((c.radius().mm() - 1.2).abs() < 1e-12);
            let k = fmath::tan(fmath::atan(*k0) + angle);
            let reach = if angle > 0.0 { 8.8 } else { 11.2 };
            let along = (50.0 - (h0 - reach) / k).abs();
            let most = (along * along + 2.0 * 1.44).sqrt();
            assert!(
                clear <= most && clear > along / 3.0,
                "part {i} at {angle}: {clear} {along}"
            );
        }
    }
}

/// Truth: the notched block's side x = 10 alone drafted meets no wall of the notch (which is
/// in the side y = 10), so the draft builds: the block and its notch less the side's wedge.
#[test]
fn a_draft_beside_a_notched_side_still_builds() {
    let d = doc();
    let block = block_at([-10.0, -10.0, 0.0], [20.0, 20.0, 50.0]).body;
    let f = Frame::new(Point3::new(0.0, 10.0, 40.0), Vec3::Z, Vec3::X).unwrap();
    let notch = scx_make::cylinder(&f, mm(1.2), mm(10.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let side = body
        .faces()
        .find(|f| f.bounding_box().unwrap().min().x > 9.99)
        .unwrap()
        .id();
    let t = fmath::tan(3.0 * DEG);
    let want = 20000.0 - PI * 1.44 * 0.5 * 10.0 - 0.5 * 50.0 * 50.0 * t * 20.0;
    drafted(&body, &[side], &floor(), up(), 3.0 * DEG, want);
}

/// The pin's `a_cylinder_whose_top_rounds_contracts_with_a_cap_on_its_rims_plane`
/// (`local_operation`, its `contract_complete_cone` route): a cylinder of radius 1 standing on
/// z = 0.3 to the height 0.7, drafted 1 in 10 about its bottom, its top rim's height
/// 0.3 + 0.7 not a double. The wall meets its end planes again as the frustum of radii 1 and
/// 0.93, `pi 0.7 (1 + 0.93 + 0.93^2) / 3`.
#[test]
fn a_cylinder_whose_top_rounds_drafts_to_its_frustum() {
    let o = Point3::new(0.1, 0.2, 0.3);
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let pin = scx_make::cylinder(&frame, mm(1.0), mm(0.7), &mut PlainCx::new().cx(&doc())).unwrap();
    let base = neutral([0.1, 0.2, 0.3], [0.0, 0.0, 1.0]);
    let t = fmath::atan(0.1);
    drafted(
        &pin.body,
        &[pin.faces.wall],
        &base,
        up(),
        t,
        frustum(0.7, 1.0, 1.0 - 0.7 * 0.1),
    );
}

/// The pin's `radial_sweeps_close_at_the_hinge_or_on_two_annular_caps` (`local_operation`):
/// a cylinder of radius 10 and height 20 drafted 1 in 10 about z = 0 (the hinge on the
/// bottom rim) and about z = -10 (below it, both rims moving in). The wall is the frustum of
/// radii `10 + 0.1 n` and `8 + 0.1 n` for the neutral height `n`.
#[test]
fn a_cylinder_drafted_about_its_rim_or_below_it_is_the_frustum() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    for n in [0.0, -10.0] {
        let at = neutral([0.0, 0.0, n], [0.0, 0.0, 1.0]);
        let want = frustum(20.0, 10.0 + 0.1 * n, 8.0 + 0.1 * n);
        drafted(
            &pin.body,
            &[pin.faces.wall],
            &at,
            up(),
            fmath::atan(0.1),
            want,
        );
    }
}

/// The pin's `contract_complete_cone` route (`local_operation`, its radial sweep): a cylinder
/// of radius 10 and height 20 with a ball cavity of radius 0.3 at radius 9.5 and height 18,
/// inside the annulus the draft takes away, drafted 1 in 10 about its bottom. The body less
/// the sweep loses the cavity with the annulus: the frustum of radii 10 and 8,
/// `pi 20 (100 + 80 + 64) / 3 = 5110.32`, a Solid of one shell.
#[test]
fn a_cavity_inside_the_annulus_a_contracting_draft_takes_goes_with_it() {
    let pin =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let at = Frame::new(Point3::new(9.5, 0.0, 18.0), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(0.3), &mut PlainCx::new().cx(&doc())).unwrap();
    let b = with_cx(|cx| boolean(&pin.body, &ball.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let want = frustum(20.0, 10.0, 8.0);
    close(want, 5_110.324_049_839_397);
    let done = drafted(&b, &[wall], &floor(), up(), fmath::atan(0.1), want);
    assert_eq!(done.body.shells().count(), 2);
    assert!(
        done.body
            .faces()
            .all(|f| !matches!(f.surface(), Surface::Sphere(_)))
    );
}
