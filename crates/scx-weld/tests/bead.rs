// Written for solidcorex. Apache-2.0.
//! `scx_weld::bead` (research 86 WE1) against closed-form truth. The corner is an arm
//! profile extruded along z, its inside edge on the z axis between a floor along +x and a
//! wall at the wedge `α` (both reaching `REACH`).
//!
//! The pin's `blend_bead_section.rs` rows as outcomes here, every expectation derived from
//! the section's closed forms (never the pin's printed numbers):
//! - the square and 60° chord triangles: [`square_flat_bead_is_the_right_triangle`],
//!   [`sixty_degree_chord_bead_is_equilateral`];
//! - section areas: [`convex_crown_is_the_cylinder_through_both_toes`],
//!   [`concave_crown_takes_the_segment_away`], [`distance_angle_legs_follow_the_law_of_sines`];
//! - the sagitta bounds: [`sagitta_past_its_bound_names_the_fit`];
//! - the leg past the face: [`leg_past_the_face_names_its_room`] (exact room 40, where the
//!   pin's halving gave about 40 less its tolerance);
//! - outside and tangent edges, an outside curved joint, the obtuse toe, a leg below the
//!   resolution, unequal legs along the picked face: one test each below.
//!
//! The pin's foot blend (#15129) along a curved joint, row `LP1a`: a rod standing in a plate,
//! the bead round its foot, against Pappus's volume of the section turned about the rod's
//! axis ([`rod_bead_is_the_section_turned_about_the_axis`]), its sagitta bound
//! ([`rod_bead_sagitta_past_its_bound_names_the_fit`]) and the legs it takes
//! ([`rod_bead_takes_two_distances`]).
//! - "the body is left unchanged": the signature takes `&Brep`; no test is needed.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    Bead, BeadEnd, BeadError, BeadRefusal, BeadRun, BeadUnsupported, Crown, Joint, Legs, bead,
};

const LENGTH: f64 = 30.0;
const REACH: f64 = 40.0;
const THICK: f64 = 10.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Segment {
    Segment::Line { start: a, end: b }
}

struct Corner {
    body: Brep,
    floor: FaceId,
    wall: FaceId,
    other: FaceId,
    edge: EdgeId,
    outside: EdgeId,
}

fn edge_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| (q.x - x).abs() < 1e-9 && (q.y - y).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The arm profile with an inside corner of `alpha` at the origin, extruded over `LENGTH`.
fn corner(alpha: f64) -> Corner {
    let (s, c) = fmath::sin_cos(alpha);
    let (hs, hc) = fmath::sin_cos(0.5 * alpha);
    let o = p(0.0, 0.0);
    let b = p(REACH, 0.0);
    let b2 = p(REACH, -THICK);
    let back = p(-2.0 * REACH * hc, -2.0 * REACH * hs);
    let a = p(REACH * c, REACH * s);
    let a2 = p(REACH * c - THICK * s, REACH * s + THICK * c);
    let outer = vec![
        line(o, b),
        line(b, b2),
        line(b2, back),
        line(back, a2),
        line(a2, a),
        line(a, o),
    ];
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let made = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(LENGTH)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let walls = &made.faces.walls[0];
    let (floor, wall, other) = (walls[0], walls[5], walls[1]);
    let edge = edge_at(&made.body, 0.0, 0.0);
    let outside = edge_at(&made.body, REACH, 0.0);
    Corner {
        body: made.body,
        floor,
        wall,
        other,
        edge,
        outside,
    }
}

fn run(body: &Brep, joint: Joint, crown: Crown) -> Result<Bead, BeadError> {
    run_along(body, joint, crown, &BeadRun::whole())
}

fn run_along(body: &Brep, joint: Joint, crown: Crown, along: &BeadRun) -> Result<Bead, BeadError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    bead(body, joint, crown, along, &mut cx)
}

fn joint(c: &Corner, legs: Legs) -> Joint {
    Joint {
        edge: c.edge,
        legs,
        along: Some(c.floor),
    }
}

fn legs(d1: f64, d2: f64) -> Legs {
    Legs::Distances([mm(d1), mm(d2)])
}

fn assert_solid(b: &Brep) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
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

fn built(c: &Corner, legs: Legs, crown: Crown) -> Bead {
    let b = run(&c.body, joint(c, legs), crown).unwrap();
    assert_solid(&b.done.body);
    b
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// The plane of `face` holds `q` (distance below 1e-9).
fn on_plane(b: &Brep, face: FaceId, q: Point3) {
    let Surface::Plane(pl) = b.face(face).unwrap().surface() else {
        panic!("not a plane")
    };
    let d = (q - pl.frame().origin()).dot(pl.frame().z().as_vec());
    assert!(d.abs() < 1e-9, "{d}");
}

/// The radius and turn of an arc of sagitta `h` over chord `c`.
fn arc(c: f64, h: f64) -> (f64, f64) {
    (
        (c * c / 4.0 + h * h) / (2.0 * h),
        4.0 * fmath::atan(2.0 * h / c),
    )
}

#[test]
fn square_flat_bead_is_the_right_triangle() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Flat);
    close(volume(&b.done.body), 12.5 * LENGTH, 1e-9);
    close(b.section.unwrap().area(), 12.5, 1e-14);
    close(b.section.unwrap().chord(), f64::sqrt(50.0), 1e-14);
    for z in [0.0, LENGTH] {
        on_plane(&b.done.body, b.faces.crowns[0], Point3::new(5.0, 0.0, z));
        on_plane(&b.done.body, b.faces.crowns[0], Point3::new(0.0, 5.0, z));
        on_plane(&b.done.body, b.faces.sides[0][0], Point3::new(5.0, 0.0, z));
        on_plane(&b.done.body, b.faces.sides[1][0], Point3::new(0.0, 5.0, z));
    }
    on_plane(&b.done.body, b.faces.ends[0], Point3::new(1.0, 1.0, 0.0));
    on_plane(&b.done.body, b.faces.ends[1], Point3::new(1.0, 1.0, LENGTH));
    assert!(b.done.report.work > 0);
}

#[test]
fn sixty_degree_chord_bead_is_equilateral() {
    let c = corner(FRAC_PI_3);
    let b = built(&c, Legs::Chord(mm(6.0)), Crown::Flat);
    for leg in b.section.unwrap().legs() {
        close(leg.mm(), 6.0, 1e-14);
    }
    let area = f64::sqrt(3.0) / 4.0 * 36.0;
    close(volume(&b.done.body), area * LENGTH, 1e-9);
}

#[test]
fn convex_crown_is_the_cylinder_through_both_toes() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Convex(mm(1.0)));
    let chord = f64::sqrt(50.0);
    let (r, turn) = arc(chord, 1.0);
    // The apex lies 1 past the chord's middle (2.5, 2.5) along (1, 1)/√2, the centre R
    // back from it.
    let k = (1.0 - r) / f64::sqrt(2.0);
    let centre = Point3::new(2.5 + k, 2.5 + k, 0.0);
    let Surface::Cylinder(cyl) = b.done.body.face(b.faces.crowns[0]).unwrap().surface() else {
        panic!("the crown is a cylinder")
    };
    close(cyl.radius().mm(), r, 1e-12);
    let axis = cyl.frame().z().as_vec();
    assert!((axis.dot(Vec3::new(0.0, 0.0, 1.0)).abs() - 1.0).abs() < 1e-14);
    let off = cyl.frame().origin() - centre;
    assert!(fmath::hypot(off.x, off.y) < 1e-9);
    for toe in [Point3::new(5.0, 0.0, 0.0), Point3::new(0.0, 5.0, 0.0)] {
        let d = toe - centre;
        close(fmath::hypot(d.x, d.y), r, 1e-12);
    }
    let area = 12.5 + 0.5 * r * r * (turn - fmath::sin(turn));
    close(b.section.unwrap().area(), area, 1e-13);
    close(volume(&b.done.body), area * LENGTH, 1e-9);
}

#[test]
fn concave_crown_takes_the_segment_away() {
    let c = corner(FRAC_PI_2);
    let b = built(&c, legs(5.0, 5.0), Crown::Concave(mm(1.0)));
    let (r, turn) = arc(f64::sqrt(50.0), 1.0);
    let area = 12.5 - 0.5 * r * r * (turn - fmath::sin(turn));
    close(volume(&b.done.body), area * LENGTH, 1e-9);
    assert!(matches!(
        b.done.body.face(b.faces.crowns[0]).unwrap().surface(),
        Surface::Cylinder(_)
    ));
}

#[test]
fn distance_angle_legs_follow_the_law_of_sines() {
    let c = corner(FRAC_PI_2);
    let b = built(
        &c,
        Legs::DistanceAngle {
            distance: mm(6.0),
            angle: FRAC_PI_6,
        },
        Crown::Flat,
    );
    // The toe angle 30° on the floor's leg 6 in a right corner: the wall's leg 6 tan 30°.
    let d2 = 6.0 * fmath::tan(FRAC_PI_6);
    close(b.section.unwrap().legs()[1].mm(), d2, 1e-14);
    close(volume(&b.done.body), 0.5 * 6.0 * d2 * LENGTH, 1e-9);
}

#[test]
fn unequal_legs_run_along_the_picked_face() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        along: Some(c.wall),
        ..joint(&c, legs(8.0, 3.0))
    };
    let b = run(&c.body, j, Crown::Flat).unwrap();
    on_plane(&b.done.body, b.faces.crowns[0], Point3::new(0.0, 8.0, 1.0));
    on_plane(&b.done.body, b.faces.crowns[0], Point3::new(3.0, 0.0, 1.0));
    close(volume(&b.done.body), 12.0 * LENGTH, 1e-9);
}

#[test]
fn sagitta_past_its_bound_names_the_fit() {
    let c = corner(FRAC_PI_2);
    let half = f64::sqrt(50.0) / 2.0;
    // Toe angles 45°: convex below (c/2) tan(67.5°), concave below (c/2) tan(22.5°).
    for (crown, bound) in [
        (
            Crown::Convex as fn(Length) -> Crown,
            half * fmath::tan(3.0 * PI / 8.0),
        ),
        (Crown::Concave, half * fmath::tan(PI / 8.0)),
    ] {
        let err = run(&c.body, joint(&c, legs(5.0, 5.0)), crown(mm(bound + 0.01))).unwrap_err();
        let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
            panic!("{err:?}")
        };
        close(asked.mm(), bound + 0.01, 1e-15);
        assert!(fit.mm() < bound);
        close(fit.mm(), bound, 1e-14);
        built(&c, legs(5.0, 5.0), crown(mm(0.99 * bound)));
    }
}

#[test]
fn leg_past_the_face_names_its_room() {
    let c = corner(FRAC_PI_2);
    for (d, face) in [([50.0, 5.0], c.floor), ([5.0, 50.0], c.wall)] {
        let err = run(&c.body, joint(&c, legs(d[0], d[1])), Crown::Flat).unwrap_err();
        let BeadError::Refused(BeadRefusal::LegPastFace { face: f, leg, room }) = err else {
            panic!("{err:?}")
        };
        assert_eq!(f, face);
        assert_eq!(leg.mm(), 50.0);
        close(room.mm(), REACH, 1e-12);
    }
    // The toe on the face's far edge fits.
    built(&c, legs(REACH, 5.0), Crown::Flat);
}

/// PF592: on spans a straight joint between planes is the toes' (the pin's
/// `beads_together`, its `planar_and_foot` only for whole runs), so a leg past its face is
/// refused as a toe off it, with the same room as the whole run's closed form, to the
/// face's accuracy, and that room builds on the spans.
#[test]
fn a_leg_past_its_face_on_spans_names_the_whole_runs_room() {
    let c = corner(FRAC_PI_2);
    let spans = BeadRun::new(&[(0.25, 0.75)], [BeadEnd::Square; 2]).unwrap();
    for (d, face) in [([50.0, 5.0], c.floor), ([5.0, 50.0], c.wall)] {
        let err = run_along(&c.body, joint(&c, legs(d[0], d[1])), Crown::Flat, &spans).unwrap_err();
        let BeadError::Refused(BeadRefusal::ToeOffFace {
            face: f, leg, room, ..
        }) = err
        else {
            panic!("{err:?}")
        };
        assert_eq!(f, face);
        assert_eq!(leg.mm(), 50.0);
        // the room less the face's accuracy (2.4e-6 here), so the size named builds
        assert!(room.mm() <= REACH && room.mm() > REACH - 1e-5, "{room:?}");
        let fits = if face == c.floor {
            legs(room.mm(), 5.0)
        } else {
            legs(5.0, room.mm())
        };
        run_along(&c.body, joint(&c, fits), Crown::Flat, &spans).unwrap();
    }
}

#[test]
fn outside_and_tangent_edges_are_refused() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        edge: c.outside,
        legs: legs(5.0, 5.0),
        along: None,
    };
    assert!(matches!(
        run(&c.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
    // A straight corner (the faces coplanar): the wedge is π, not inside.
    let flat = corner(PI - 1e-12);
    assert!(matches!(
        run(&flat.body, joint(&flat, legs(5.0, 5.0)), Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}

#[test]
fn outside_curved_joint_is_refused() {
    // A half disc extruded: its rim edges are circles, outside corners.
    let doc = Document::default();
    let outer = vec![
        line(p(-5.0, 0.0), p(5.0, 0.0)),
        Segment::Arc {
            centre: p(0.0, 0.0),
            start: p(5.0, 0.0),
            end: p(-5.0, 0.0),
            sense: Sense::Forward,
        },
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let made = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let rim = made
        .body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    let j = Joint {
        edge: rim,
        legs: legs(1.0, 1.0),
        along: None,
    };
    assert!(matches!(
        run(&made.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}

#[test]
fn obtuse_toe_is_built_by_the_foot() {
    // 60°, legs 8 and 3: 3 < 8 cos 60°, so the planar crown's toe on the wall is obtuse and
    // the foot blend lays the bead (the pin's `planar_and_foot`): its flat section is still
    // the triangle of the two legs, and its edges owe the foot's proofs.
    let c = corner(FRAC_PI_3);
    let b = run(&c.body, joint(&c, legs(8.0, 3.0)), Crown::Flat).unwrap();
    assert!(b.section.is_none());
    assert_solid(&b.done.body);
    let area = 0.5 * 8.0 * 3.0 * fmath::sin(FRAC_PI_3);
    close(volume(&b.done.body), area * LENGTH, 1e-6);
    assert!(
        b.done
            .body
            .edges()
            .any(|e| e.accuracy().is_some_and(|r| r.basis
                == Basis::Sampled {
                    owed: Owed::FootNet
                }))
    );
}

#[test]
fn leg_below_the_resolution_is_refused() {
    let c = corner(FRAC_PI_2);
    assert!(matches!(
        run(&c.body, joint(&c, legs(1e-9, 5.0)), Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::BelowResolution { .. }))
    ));
}

#[test]
fn hostile_sizes_are_refused() {
    let c = corner(FRAC_PI_2);
    let refused = |legs: Legs, crown: Crown| {
        matches!(
            run(&c.body, joint(&c, legs), crown),
            Err(BeadError::Refused(
                BeadRefusal::Size { .. } | BeadRefusal::Crown { .. }
            ))
        )
    };
    assert!(refused(legs(f64::NAN, 5.0), Crown::Flat));
    assert!(refused(legs(f64::INFINITY, 5.0), Crown::Flat));
    assert!(refused(legs(5.0, 5.0), Crown::Convex(mm(f64::NAN))));
    assert!(refused(legs(5.0, 5.0), Crown::Concave(mm(0.0))));
    for angle in [0.0, FRAC_PI_2, -1.0, f64::NAN] {
        let l = Legs::DistanceAngle {
            distance: mm(5.0),
            angle,
        };
        assert!(refused(l, Crown::Flat), "{angle}");
    }
}

#[test]
fn along_off_the_edge_is_refused() {
    let c = corner(FRAC_PI_2);
    let j = Joint {
        along: Some(c.other),
        ..joint(&c, legs(5.0, 5.0))
    };
    assert!(matches!(
        run(&c.body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::AlongNotOnEdge { .. }))
    ));
}

/// The rod's radius, and the legs along the plate (outward) and up the rod.
const ROD: f64 = 10.0;
const ON_PLATE: f64 = 3.0;
const UP_ROD: f64 = 4.0;

/// A rod of radius [`ROD`] about the z axis standing in a 60 square plate whose top is
/// z = 0, and the joint between them, the circle of radius [`ROD`] at z = 0.
fn rod_on_plate() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let rod = {
        let arc = |a: Point2, b: Point2| Segment::Arc {
            centre: p(0.0, 0.0),
            start: a,
            end: b,
            sense: Sense::Forward,
        };
        let outer = vec![
            arc(p(ROD, 0.0), p(-ROD, 0.0)),
            arc(p(-ROD, 0.0), p(ROD, 0.0)),
        ];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(-5.0), mm(20.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    on_plate(&rod)
}

/// A ball of radius [`ROD`] about the origin half sunk in the plate: the joint is its
/// equator and the ball rises [`ROD`] above the plate.
fn ball_on_plate() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let ball = scx_make::sphere(&Frame::WORLD, mm(ROD), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    on_plate(&ball)
}

/// `body` joined to a 60 square plate whose top is z = 0, the joint between them the
/// circle of radius [`ROD`] about the z axis at z = 0, and the plate's top.
fn on_plate(body: &Brep) -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let plate = {
        let r = [
            p(-30.0, -30.0),
            p(30.0, -30.0),
            p(30.0, 30.0),
            p(-30.0, 30.0),
        ];
        let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(-10.0), Length::ZERO),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&plate, body, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let (joint, plate_top) = foot_circle(&body);
    (body, joint, plate_top)
}

/// The circle of radius [`ROD`] about the z axis at z = 0 on `body`, and the plate's top
/// along it.
fn foot_circle(body: &Brep) -> (EdgeId, FaceId) {
    let joint = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| q.z.abs() < 1e-9 && (fmath::hypot(q.x, q.y) - ROD).abs() < 1e-9)
        })
        .unwrap();
    let plate_top = joint
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (joint.id(), plate_top)
}

/// The pin's `a_convex_bead_under_a_face_beyond_its_toe_is_refused`, scaled to the rod of
/// radius 10: a hook stands on the plate 8 beyond the rod and reaches back over the plate's
/// toe of legs 4, to 3 from the rod and 2.2 above the plate, above the chord there and below
/// the arc of a sagitta of 1, which would cut it. The convex bead is not built, naming a
/// face that is not one of its supports; the flat bead, under the chord, builds.
#[test]
fn a_convex_bead_under_a_face_beyond_its_toe_is_refused() {
    let doc = Document::default();
    let block = |o: [f64; 3], s: [f64; 3]| {
        let r = [
            p(o[0], o[1]),
            p(o[0] + s[0], o[1]),
            p(o[0] + s[0], o[1] + s[1]),
            p(o[0], o[1] + s[1]),
        ];
        let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(o[2]), mm(o[2] + s[2])),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let (mut part, _, _) = rod_on_plate();
    // the hook: a post sunk in the plate, and on it a lip back towards the rod
    for (o, s) in [
        ([ROD + 8.0, -8.0, -1.0], [3.0, 16.0, 3.3]),
        ([ROD + 3.0, -10.0, 2.2], [9.0, 20.0, 2.0]),
    ] {
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        part = scx_boolean::boolean(&part, &block(o, s), scx_boolean::BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
    }
    let (edge, plate) = foot_circle(&part);
    let joint = rod_joint(edge, plate, legs(4.0, 4.0));
    let err = run(&part, joint, Crown::Convex(mm(1.0))).unwrap_err();
    let BeadError::Unsupported(BeadUnsupported::FaceBeyondToe { face, .. }) = err else {
        panic!("{err:?}")
    };
    let supports: Vec<FaceId> = part
        .edge(edge)
        .unwrap()
        .uses()
        .map(|u| u.face().id())
        .collect();
    assert!(!supports.contains(&face), "{face:?}");
    let flat = run(&part, joint, Crown::Flat).unwrap();
    assert_solid(&flat.done.body);
}

fn rod_joint(edge: EdgeId, plate: FaceId, legs: Legs) -> Joint {
    Joint {
        edge,
        legs,
        along: Some(plate),
    }
}

/// The section in the (r, z) half plane: the triangle on the plate's toe `(R + z1, 0)`, the
/// rod's toe `(R, z2)` and the joint `(R, 0)`, with the crown's circular segment over the
/// chord added (convex) or taken away (concave). Pappus: the volume is the area times the
/// turn of its centroid, `2π r̄ A`.
fn turned_volume(sagitta: f64) -> f64 {
    let (z1, z2) = (ON_PLATE, UP_ROD);
    let triangle = 0.5 * z1 * z2;
    let mut moment = triangle * (ROD + z1 / 3.0);
    if sagitta != 0.0 {
        let h = sagitta.abs();
        let chord = fmath::hypot(z1, z2);
        let (r, turn) = arc(chord, h);
        let segment = 0.5 * r * r * (turn - fmath::sin(turn));
        // the segment's centroid lies from the chord's middle along the chord's normal
        // away from the joint, at `d - (r - h)`, `d` its distance from the arc's centre
        let d =
            4.0 * r * fmath::powi(fmath::sin(0.5 * turn), 3) / (3.0 * (turn - fmath::sin(turn)));
        let off = d - (r - h);
        // the unit normal away from the joint in (r, z): along (z2, z1) / chord
        let mid_r = ROD + 0.5 * z1;
        let sign = sagitta.signum();
        moment += sign * segment * (mid_r + sign * off * z2 / chord);
    }
    2.0 * PI * moment
}

#[test]
fn rod_bead_is_the_section_turned_about_the_axis() {
    let (body, edge, plate) = rod_on_plate();
    for crown in [Crown::Flat, Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown).unwrap();
        assert_solid(&b.done.body);
        let sagitta = match crown {
            Crown::Flat => 0.0,
            Crown::Convex(h) => h.mm(),
            Crown::Concave(h) => -h.mm(),
        };
        // the net holds to 0.01 mm at samples; its volume is within 2e-4 here
        close(volume(&b.done.body), turned_volume(sagitta), 5e-4);
        assert_eq!(b.faces.crowns.len(), 4, "a ring in four segments");
        assert_eq!(b.faces.sides[0].len(), 4);
        assert!(b.faces.ends.is_empty());
        assert!(b.section.is_none());
        for &f in &b.faces.sides[0] {
            assert!(matches!(
                b.done.body.face(f).unwrap().surface(),
                Surface::Plane(_)
            ));
        }
        for &f in &b.faces.sides[1] {
            assert!(matches!(
                b.done.body.face(f).unwrap().surface(),
                Surface::Cylinder(_)
            ));
        }
        assert!(b.done.report.work > 0);
    }
}

/// A bead on a curved joint keeps its faces' exact surfaces when the body is moved and when
/// it is written and read back: the pin keeps each foot blend face's definition to rebuild,
/// recertify and transform it (`FootBlendDefinition`); here the record and the move carry
/// the surfaces themselves. Moved by a turn and a shift, and read back, the bead stays a
/// solid of the same faces and volume, and reads back to the same bytes.
#[test]
fn a_rod_bead_moved_or_read_back_keeps_its_faces() {
    let (body, edge, plate) = rod_on_plate();
    let doc = Document::default();
    for crown in [Crown::Flat, Crown::Convex(mm(0.5)), Crown::Concave(mm(0.5))] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown).unwrap().done.body;
        let v = volume(&b);
        let kinds = |x: &Brep| {
            let mut k: Vec<String> = x
                .faces()
                .map(|f| {
                    let d = format!("{:?}", f.surface());
                    d.split(['(', ' ', '{']).next().unwrap_or("").to_string()
                })
                .collect();
            k.sort();
            k
        };
        let turn = Affine::translation(Vec3::new(4.0, -7.0, 2.5))
            * Affine::rotation(Point3::new(1.0, 2.0, -3.0), Vec3::new(0.3, -1.0, 0.8), 0.91)
                .unwrap();
        let mut d = b.edit();
        d.transform(&turn, &doc).unwrap();
        let moved = d.finish(&doc).unwrap().0;
        assert_solid(&moved);
        assert_eq!(kinds(&moved), kinds(&b), "{crown:?}: moved");
        close(volume(&moved), v, 1e-9);
        let bytes = scx_record::encode(&b).unwrap();
        let back = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
        assert_solid(&back);
        assert_eq!(kinds(&back), kinds(&b), "{crown:?}: read back");
        close(volume(&back), v, 1e-12);
        assert!(
            scx_record::encode(&back).unwrap() == bytes,
            "{crown:?}: the bytes read back differ"
        );
    }
}

#[test]
fn rod_bead_sagitta_past_its_bound_names_the_fit() {
    let (body, edge, plate) = rod_on_plate();
    // the chord (-3, 4) in (r, z): the toe angles atan(4/3) on the plate and atan(3/4) on
    // the rod, both bounds (c / 2) tan(atan(3/4) / 2) = 2.5 / 3; the fit is the lower end
    // enclosed over the joint (the pin's `bound_over`), below the bound and within 2e-4 of
    // it (the pin's share, 1e-4, where no limit runs out: the concave bound reaches the
    // parts' limit 1.5e-4 below), and a bead at it builds
    let bound = 2.5 / 3.0;
    for crown in [Crown::Convex as fn(Length) -> Crown, Crown::Concave] {
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let err = run(&body, j, crown(mm(bound + 0.01))).unwrap_err();
        let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
            panic!("{err:?}")
        };
        close(asked.mm(), bound + 0.01, 1e-15);
        assert!(fit.mm() < bound, "{}", fit.mm());
        close(fit.mm(), bound, 2e-4);
        let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
        let b = run(&body, j, crown(fit)).unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
        assert_solid(&b.done.body);
    }
}

/// Pin `a_leg_past_the_end_of_a_rod_is_refused_with_the_leg_that_fits` and
/// `a_toe_past_its_face_is_refused_with_the_leg_that_fits`: a leg past the face's end names
/// the largest leg that keeps its toe on the face, and that leg builds. The rod stands 20
/// above the plate and the plate reaches 20 past the rod's side along its axes.
#[test]
fn rod_leg_past_its_face_names_the_leg_that_fits() {
    let (body, edge, plate) = rod_on_plate();
    for (d, i) in [([ON_PLATE, 25.0], 1), ([25.0, UP_ROD], 0)] {
        let err = run(&body, rod_joint(edge, plate, legs(d[0], d[1])), Crown::Flat).unwrap_err();
        let BeadError::Refused(refusal) = &err else {
            panic!("{err:?}")
        };
        let fit = refusal
            .largest_leg(mm(0.0))
            .unwrap_or_else(|| panic!("{err:?}"));
        assert!(fit.mm() <= 20.0 && fit.mm() > 19.9, "{err:?}");
        let mut d = d;
        d[i] = fit.mm();
        let bead = run(&body, rod_joint(edge, plate, legs(d[0], d[1])), Crown::Flat)
            .unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
        assert_solid(&bead.done.body);
    }
}

/// Pin #23874: a leg up a ball past its reach finds no toe, and the refusal names the
/// largest leg with a toe found and its feet proved. On a ball the proof's chain from the
/// root to the toe (the pin's `prove_chain`) holds to a leg of about 0.42 of the radius:
/// the pin's own proof of this case names 4.23 (probed on the pin), and before the chain
/// was ported scx named 19.9, its feet proved but the toe not proved the leg gauge's.
/// A bead at the leg named builds.
#[test]
fn ball_leg_past_its_reach_names_the_leg_that_fits() {
    let (body, edge, plate) = ball_on_plate();
    let err = run(
        &body,
        rod_joint(edge, plate, legs(ON_PLATE, 25.0)),
        Crown::Flat,
    )
    .unwrap_err();
    let BeadError::Refused(refusal @ BeadRefusal::NoToe { .. }) = &err else {
        panic!("{err:?}")
    };
    let fit = refusal
        .largest_leg(mm(0.0))
        .unwrap_or_else(|| panic!("{err:?}"));
    assert!(fit.mm() > 0.42 * ROD && fit.mm() < 0.43 * ROD, "{err:?}");
    let bead = run(
        &body,
        rod_joint(edge, plate, legs(ON_PLATE, fit.mm())),
        Crown::Flat,
    )
    .unwrap_or_else(|e| panic!("{} fits: {e:?}", fit.mm()));
    assert_solid(&bead.done.body);
}

#[test]
fn rod_bead_takes_two_distances() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(
        edge,
        plate,
        Legs::DistanceAngle {
            distance: mm(ON_PLATE),
            angle: FRAC_PI_6,
        },
    );
    assert!(matches!(
        run(&body, j, Crown::Flat),
        Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint { .. }))
    ));
    // a leg past the rod's top: no toe there
    let j = rod_joint(edge, plate, legs(ON_PLATE, 25.0));
    let err = run(&body, j, Crown::Flat).unwrap_err();
    assert!(
        matches!(
            err,
            BeadError::Refused(BeadRefusal::NoToe { .. } | BeadRefusal::ToeOffFace { .. })
        ),
        "{err:?}"
    );
}

// ---- FB-c: spans and shaped ends -------------------------------------------------------

/// The square corner's bead with legs 5 along `spans`, each end `ends`.
fn along(crown: Crown, spans: &[(f64, f64)], ends: [BeadEnd; 2]) -> Result<Bead, BeadError> {
    let c = corner(FRAC_PI_2);
    let run = BeadRun::new(spans, ends)?;
    run_along(&c.body, joint(&c, legs(5.0, 5.0)), crown, &run)
}

/// The area of a circular segment of sagitta `h` over the square corner's chord, `sqrt(50)`.
fn segment_area(h: f64) -> f64 {
    let (r, turn) = arc(f64::sqrt(50.0), h);
    0.5 * r * r * (turn - fmath::sin(turn))
}

#[test]
fn a_run_refuses_bad_spans() {
    let refusal = |spans: &[(f64, f64)]| match BeadRun::new(spans, [BeadEnd::Square; 2]) {
        Err(BeadError::Refused(r)) => r,
        other => panic!("{other:?}"),
    };
    assert_eq!(refusal(&[]), BeadRefusal::NoSpan);
    for (from, to) in [
        (0.5, 0.5),
        (0.6, 0.5),
        (-0.1, 0.5),
        (0.5, 1.1),
        (f64::NAN, 1.0),
    ] {
        assert!(matches!(refusal(&[(from, to)]), BeadRefusal::Span { .. }));
    }
    assert_eq!(
        refusal(&[(0.0, 0.5), (0.4, 0.8)]),
        BeadRefusal::SpansOverlap { at: 1 }
    );
    // spans that meet are one
    let run = BeadRun::new(
        &[(0.0, 0.25), (0.25, 0.5), (0.75, 1.0)],
        [BeadEnd::Taper; 2],
    )
    .unwrap();
    assert_eq!(run.spans().len(), 2);
    assert_eq!((run.spans()[0].from(), run.spans()[0].to()), (0.0, 0.5));
    assert!(BeadRun::whole().is_whole());
    assert!(
        !BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Taper; 2])
            .unwrap()
            .is_whole()
    );
}

#[test]
fn square_spans_are_the_prism_over_their_lengths() {
    let b = along(
        Crown::Flat,
        &[(0.0, 0.2), (0.3, 0.5), (0.9, 1.0)],
        [BeadEnd::Square; 2],
    )
    .unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 12.5 * LENGTH * 0.5, 1e-9);
    assert_eq!(b.faces.ends.len(), 6);
    assert_eq!(b.faces.crowns.len(), 3);
}

#[test]
fn tapered_ends_take_a_third_of_their_zone() {
    // over a zone of the bead's height H the section is the whole one shrunk by s / H, its
    // area by (s / H)^2: each zone holds A H / 3, so the span (0.1, 0.6) holds A (15 - 4H / 3)
    let half = f64::sqrt(50.0) / 2.0;
    for (crown, area, height) in [
        (Crown::Flat, 12.5, half),
        (Crown::Convex(mm(1.0)), 12.5 + segment_area(1.0), half + 1.0),
        (Crown::Concave(mm(1.0)), 12.5 - segment_area(1.0), half),
    ] {
        let b = along(crown, &[(0.1, 0.6)], [BeadEnd::Taper; 2]).unwrap();
        assert_solid(&b.done.body);
        close(
            volume(&b.done.body),
            area * (15.0 - 4.0 * height / 3.0),
            1e-5,
        );
        assert!(b.faces.ends.is_empty(), "no caps at shaped ends");
    }
}

#[test]
fn rounded_ends_take_two_thirds_of_their_zone() {
    // over a zone of the reach R = 5 the legs shrink as sqrt(x (2 - x)), x = s / R, the area
    // as x (2 - x): each zone holds 2 A R / 3, so the span (0.1, 0.6) holds A (15 - 2R / 3)
    let b = along(Crown::Flat, &[(0.1, 0.6)], [BeadEnd::Round; 2]).unwrap();
    assert_solid(&b.done.body);
    // the zones' nets hold to 0.01 mm at samples (FootRamp, sampled): the volume misses by
    // 0.027 mm^3, 1.9e-4 of this short bead (the pin's miss on its longer one is as large)
    close(volume(&b.done.body), 12.5 * (15.0 - 10.0 / 3.0), 3e-4);
}

/// A rounded end's toes follow a round of the bead's reach (#18495, the pin's
/// `a_rounded_end_shrinks_the_section_to_the_tip_in_a_round`): on the square corner (legs 5,
/// the reach R = 5), each toe on the floor at its distance `d` from the edge, `b` back from
/// where its zone's full section stands, keeps `d^2 + b^2 = R^2`. The span (0.1, 0.6) of the
/// 30 long edge runs z 3 to 18, so the zones are z 3 to 8 and 13 to 18. Checked at 41 points
/// of each toe edge on the floor within a zone, to twice the zones' fit (0.01 mm, sampled).
#[test]
fn a_rounded_end_s_toes_follow_a_round_of_its_reach() {
    let reach = 5.0;
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let b = along(crown, &[(0.1, 0.6)], [BeadEnd::Round; 2]).unwrap();
        assert_solid(&b.done.body);
        let mut checked = 0;
        for e in b.done.body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 40.0);
            // a toe on the floor y = 0: not the root edge x = 0, nor a seam across at one z
            let (a, b) = (at(0), at(40));
            if !(0..=40).all(|i| at(i).y.abs() < 1e-6)
                || (0..=40).all(|i| at(i).x < 1e-6)
                || (a.z - b.z).abs() < 1e-6
            {
                continue;
            }
            for i in 0..=40 {
                let q = at(i);
                let back = if q.z > 3.0 && q.z < 8.0 {
                    8.0 - q.z
                } else if q.z > 13.0 && q.z < 18.0 {
                    q.z - 13.0
                } else {
                    continue;
                };
                checked += 1;
                let off = (q.x * q.x + back * back).sqrt() - reach;
                assert!(
                    off.abs() <= 2.0 * 0.01,
                    "{crown:?}: toe {q:?} is {off} off the round"
                );
            }
        }
        assert!(checked > 20, "{crown:?}: {checked} toe points in the zones");
    }
}

#[test]
fn mixed_ends_cap_only_the_square_one() {
    let b = along(
        Crown::Flat,
        &[(0.1, 0.6)],
        [BeadEnd::Square, BeadEnd::Taper],
    )
    .unwrap();
    assert_solid(&b.done.body);
    let half = f64::sqrt(50.0) / 2.0;
    close(volume(&b.done.body), 12.5 * (15.0 - 2.0 * half / 3.0), 1e-5);
    assert_eq!(b.faces.ends.len(), 1);
}

#[test]
fn a_span_shorter_than_its_ends_is_refused() {
    let err = along(Crown::Flat, &[(0.5, 0.52)], [BeadEnd::Taper; 2]).unwrap_err();
    let BeadError::Refused(BeadRefusal::SpanShort { length, needs }) = err else {
        panic!("{err:?}")
    };
    close(length.mm(), 0.6, 1e-9);
    close(needs.mm(), f64::sqrt(50.0), 1e-9);
}

#[test]
fn a_sagitta_too_high_for_the_span_names_the_fit() {
    // the convex bound is (c / 2) tan(67.5°) = 8.54; at 9 the zones (each about the section's
    // height, 3.54 + 9) outrun the span (0.4, 0.55), 4.5 long
    let half = f64::sqrt(50.0) / 2.0;
    let bound = half * fmath::tan(3.0 * PI / 8.0);
    let err = along(Crown::Convex(mm(9.0)), &[(0.4, 0.55)], [BeadEnd::Taper; 2]).unwrap_err();
    assert!(
        matches!(err, BeadError::Refused(BeadRefusal::SpanShort { .. })),
        "{err:?}"
    );
    // over (0.05, 0.95) the ends fit: the sagitta past the bound names a fit that builds
    let spans = [(0.05, 0.95)];
    let err = along(Crown::Convex(mm(9.0)), &spans, [BeadEnd::Taper; 2]).unwrap_err();
    let BeadError::Refused(BeadRefusal::BeadCutsFace { asked, fit }) = err else {
        panic!("{err:?}")
    };
    close(asked.mm(), 9.0, 1e-15);
    assert!(fit.mm() <= bound + 1e-9, "{fit:?}");
    let b = along(Crown::Convex(fit), &spans, [BeadEnd::Taper; 2]).unwrap();
    assert_solid(&b.done.body);
}

#[test]
fn rod_spans_across_the_seam_are_one_piece() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
    let run = BeadRun::new(&[(0.0, 0.3), (0.7, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let b = run_along(&body, j, Crown::Flat, &run).unwrap();
    assert_solid(&b.done.body);
    close(volume(&b.done.body), 0.6 * turned_volume(0.0), 5e-4);
    assert_eq!(b.faces.ends.len(), 2, "one piece, capped at its two ends");
}

#[test]
fn rod_shaped_spans_take_less_than_square() {
    let (body, edge, plate) = rod_on_plate();
    let j = rod_joint(edge, plate, legs(ON_PLATE, UP_ROD));
    let square = 0.4 * turned_volume(0.0);
    for ends in [[BeadEnd::Taper; 2], [BeadEnd::Round; 2]] {
        let run = BeadRun::new(&[(0.2, 0.6)], ends).unwrap();
        let b = run_along(&body, j, Crown::Flat, &run).unwrap();
        assert_solid(&b.done.body);
        let v = volume(&b.done.body);
        assert!(v < square && v > 0.5 * square, "{v} vs {square}");
    }
}

#[test]
fn a_tapered_end_s_toes_are_checked_under_its_leg_law() {
    // the floor cut back to x = 8 over the last 5 mm of the joint (z from 25): with square
    // ends the toe at leg 10 lies in the cut; tapered, the zone is the bead's height
    // 10 / sqrt(2) long and the toe at z is 10 (30 - z) / 7.07, below 7.08 in the cut
    let c = corner(FRAC_PI_2);
    let doc = Document::default();
    let r = [p(8.0, -12.0), p(45.0, -12.0), p(45.0, 1.0), p(8.0, 1.0)];
    let outer = (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let cut = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(25.0), mm(31.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&c.body, &cut, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let j = Joint {
        edge: edge_at(&body, 0.0, 0.0),
        legs: legs(10.0, 10.0),
        along: None,
    };
    let err = run(&body, j, Crown::Flat).unwrap_err();
    let BeadError::Refused(BeadRefusal::LegPastFace { room, .. }) = err else {
        panic!("{err:?}")
    };
    close(room.mm(), 8.0, 1e-9);
    let tapered = BeadRun::new(&[(0.0, 1.0)], [BeadEnd::Taper; 2]).unwrap();
    let b = run_along(&body, j, Crown::Flat, &tapered).unwrap();
    assert_solid(&b.done.body);
}

/// `c.body` with every plane written as its NURBS image over the face's box (some
/// exporters write every plane so), each net's first point moved `off` along the plane's
/// normal (0: exactly flat), and, with `lines`, every edge written as a NURBS line of
/// degree 1 over an interval that is not its length, its pcurves fitted again.
fn as_flat_nurbs(c: &Corner, off: f64, lines: bool) -> Brep {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let doc = Document::default();
    let mut draft = c.body.clone().into_draft();
    for f in c.body.faces() {
        let Surface::Plane(pl) = f.surface() else {
            continue;
        };
        let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let n = pl.frame().z().as_vec();
        let mut net = image.points().clone();
        let first = &mut net.row_mut(0).unwrap()[0];
        *first = [
            first[0] + n.x * off,
            first[1] + n.y * off,
            first[2] + n.z * off,
        ];
        draft.face_mut(f.id()).unwrap().surface =
            Surface::Nurbs(Arc::new(image.with_points(net).unwrap()));
    }
    if lines {
        for g in c.body.edges() {
            let ends = [g.start().point(), g.end().point()].map(|p| [p.x, p.y, p.z]);
            let knots = KnotVector::new(1, vec![12.9, 12.9, 38.7, 38.7]).unwrap();
            let line = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
            draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
                interval: line.domain(),
                curve: Curve::Nurbs(Arc::new(line)),
            };
        }
        for f in c.body.faces() {
            draft
                .write_pcurves_fitting(f.id(), &doc, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
        }
    }
    draft.finish(&doc).unwrap().0
}

/// The pin's `flat_faces_written_as_b_splines_get_the_bead_of_their_plane` (`flat_plane`,
/// `straight`): faces written as NURBS images of their planes, bent at most half the
/// approximation tolerance off them, and with `lines` every edge a NURBS line too, get the
/// closed-form bead of the planes (its section, the plain corner's volume, the room of the
/// faces' NURBS trims). Bent 1.5 times that far (inside the zone, so the part stands), they
/// are not proved flat and the bead is the toes', which do not prove it (typed unsupported),
/// as the pin refuses it (there as a curved joint).
#[test]
fn flat_faces_written_as_nurbs_get_the_bead_of_their_plane() {
    let c = corner(FRAC_PI_2);
    let approx = Document::default().resolution().approx().mm();
    for crown in [Crown::Flat, Crown::Convex(mm(1.0))] {
        let plain = built(&c, legs(5.0, 5.0), crown);
        let want = volume(&plain.done.body);
        for (times, lines) in [(0.0, false), (0.5, false), (0.0, true), (0.5, true)] {
            let body = as_flat_nurbs(&c, times * approx, lines);
            let b = run(&body, joint(&c, legs(5.0, 5.0)), crown)
                .unwrap_or_else(|e| panic!("{times} {lines} {crown:?}: {e:?}"));
            assert_solid(&b.done.body);
            assert_eq!(b.section, plain.section, "{times} {lines} {crown:?}");
            close(volume(&b.done.body), want, 1e-9);
        }
        let body = as_flat_nurbs(&c, 1.5 * approx, false);
        let err = run(&body, joint(&c, legs(5.0, 5.0)), crown).unwrap_err();
        // Flat: the toes' path is not certified; convex: the arc's clearance of a support
        // that is no plane is not proved.
        let refused = match crown {
            Crown::Flat => matches!(
                err,
                BeadError::Unsupported(BeadUnsupported::NotCertified { .. })
            ),
            _ => matches!(
                err,
                BeadError::Unsupported(BeadUnsupported::ArcOnSupport { .. })
            ),
        };
        assert!(refused, "{crown:?}: {err:?}");
        // The NURBS trims' room is the lines' own, in closed form.
        let body = as_flat_nurbs(&c, 0.0, true);
        let err = run(&body, joint(&c, legs(50.0, 5.0)), crown).unwrap_err();
        let BeadError::Refused(BeadRefusal::LegPastFace { face, room, .. }) = err else {
            panic!("{err:?}")
        };
        assert_eq!(face, c.floor);
        close(room.mm(), REACH, 1e-12);
    }
}

// ---- sheets (#24127) -------------------------------------------------------------------

/// `c`'s part with every face but `keep` taken away: a sheet of those two faces, turned over
/// with `turned` (the pin's `sheet`, `turn_over_sheet`).
fn sheet_of(c: &Corner, keep: [FaceId; 2], turned: bool) -> Brep {
    let doc = Document::default();
    let others: Vec<FaceId> = c
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    let mut body = scx_local::remove_faces(&c.body, &others, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    if turned {
        let mut d = body.edit();
        d.reverse_sheet(&doc).unwrap();
        body = d.finish(&doc).unwrap().0;
    }
    body
}

/// Whether every vertex of `b` lies where `side` holds it, within 1e-9.
fn all_vertices(b: &Brep, side: impl Fn(Point3) -> bool) -> bool {
    b.vertices().all(|v| side(v.point()))
}

/// The bead along `edge` of the sheet `body` with legs 5 between faces at a right angle,
/// flat and convex, with each face first or none named: built whole (the closed form) and
/// on half the edge (the toes along the joint), each the section's area along its length
/// and every vertex where `side` holds it.
fn sheet_beads(body: &Brep, edge: EdgeId, faces: [FaceId; 2], side: impl Fn(Point3) -> bool) {
    let half = BeadRun::new(&[(0.0, 0.5)], [BeadEnd::Square; 2]).unwrap();
    for along in [None, Some(faces[0]), Some(faces[1])] {
        for (crown, area) in [
            (Crown::Flat, 12.5),
            (Crown::Convex(mm(1.0)), 12.5 + segment_area(1.0)),
        ] {
            for (run, share) in [(BeadRun::whole(), 1.0), (half.clone(), 0.5)] {
                let what = format!("along {along:?}, {crown:?}, share {share}");
                let j = Joint {
                    edge,
                    legs: legs(5.0, 5.0),
                    along,
                };
                let b = run_along(body, j, crown, &run).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_solid(&b.done.body);
                let got = volume(&b.done.body);
                let want = area * LENGTH * share;
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{what}: {got} against {want}"
                );
                assert!(all_vertices(&b.done.body, &side), "{what}: off its corner");
            }
        }
    }
}

/// An L of two sheet faces, the corner's floor and wall: the bead lies in its right angle
/// (x, y > 0) with either face first or none named, as made and turned over, flat and
/// convex, exact. Before the pin read the face toward the other, one order was refused as
/// an outside corner. The pin's
/// `a_bead_on_an_l_of_sheets_builds_in_its_corner_with_either_face_first`.
#[test]
fn a_bead_on_an_l_of_sheets_builds_in_its_corner_with_either_face_first() {
    let c = corner(FRAC_PI_2);
    for turned in [false, true] {
        let body = sheet_of(&c, [c.floor, c.wall], turned);
        sheet_beads(&body, c.edge, [c.floor, c.wall], |q| {
            q.x >= -1e-9 && q.y >= -1e-9
        });
    }
}

/// The corner's outside edge on a sheet of its two faces (the floor and the face down from
/// its end): on the part the edge is outside, but a sheet's faces have the void on both
/// sides, so the bead lies in their right angle, where the part's material was
/// (x < `REACH`, y < 0).
#[test]
fn a_sheet_s_bead_lies_in_the_angle_under_180_degrees() {
    let c = corner(FRAC_PI_2);
    for turned in [false, true] {
        let body = sheet_of(&c, [c.floor, c.other], turned);
        sheet_beads(&body, c.outside, [c.floor, c.other], |q| {
            q.x <= REACH + 1e-9 && q.y <= 1e-9
        });
    }
}

/// Two sheet faces meeting flat (a straight corner): refused as not an inside corner.
#[test]
fn a_flat_sheet_joint_is_refused() {
    let c = corner(PI - 1e-12);
    let body = sheet_of(&c, [c.floor, c.wall], false);
    let j = Joint {
        edge: c.edge,
        legs: legs(5.0, 5.0),
        along: None,
    };
    assert!(matches!(
        run(&body, j, Crown::Flat),
        Err(BeadError::Refused(BeadRefusal::NotInsideCorner { .. }))
    ));
}
