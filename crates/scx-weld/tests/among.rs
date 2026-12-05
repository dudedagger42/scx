// Written for solidcorex. Apache-2.0.
//! One weld across several parts (the pin's `beads_among`, #25238), ported from the pin's
//! `blend_bead_section.rs` `mod among`: a gusset standing on a plate against a square post,
//! three separate bodies, with a bead on each pair (gusset and plate, gusset and post, post
//! and plate) meeting in the inside corner at the gusset's foot. The corner is found where
//! the joints' ends meet, not at a vertex the parts share (they share none), and joined as it
//! is at 90 degrees. Every part is the same after, in its bytes.
//!
//! The volume: each flat bead is a prism of the right triangle of legs `L`; two of them meet
//! in `{a, b, c >= 0: a + b <= L, b + c <= L}` (`L^3 / 3`), all three in
//! `{a + b, b + c, a + c <= L}` (`L^3 / 4`), so the union is
//! `L^2 / 2 (45 + 35 + 12) - 3 L^3 / 3 + L^3 / 4` = 1494 for `L` 6.
//!
//! The pin's `a_part_not_given_is_refused` is `beads.rs`'s `faces_joints_refuse_typed`
//! (`NoPart`). The pin's rebuild test also compares the section faces' foot blend records;
//! scx's records of a bead's faces are a separate row, so here the whole weld's bytes are
//! compared instead (stronger where it holds).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{BeadJoint, BeadRun, BeadsError, CornerWhy, Crown, Legs, Weld, beads};

const L: f64 = 6.0;

/// The parts' places in the list given to `beads`.
const PLATE: usize = 0;
const POST: usize = 1;
const GUSSET: usize = 2;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

/// A box with a corner at `o`, sized `s`.
fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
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

/// The plate (top at `z = 0`), the post (its face `x = 15` toward the gusset) and the
/// gusset (`y` from -3 to 3, its end on the post's face, its foot on the plate).
fn parts() -> Vec<Brep> {
    vec![
        block([-40.0, -40.0, -6.0], [110.0, 80.0, 6.0]),
        block([-15.0, -15.0, 0.0], [30.0, 30.0, 50.0]),
        block([15.0, -3.0, 0.0], [45.0, 6.0, 35.0]),
    ]
}

/// The plane face of `body` through `q` with normal `±n`.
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

fn line(a: [f64; 3], b: [f64; 3]) -> (Curve, Extent1d) {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    (
        Curve::Line(scx_curve::Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn joint(parts: [usize; 2], faces: [FaceId; 2], at: (Curve, Extent1d)) -> BeadJoint {
    BeadJoint::Faces {
        parts,
        faces,
        legs: Legs::Distances([mm(L), mm(L)]),
        curve: at.0,
        interval: at.1,
    }
}

/// The three joints on the gusset's `+y` side, all starting at the corner `(15, 3, 0)`.
fn joints(parts: &[Brep]) -> Vec<BeadJoint> {
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let post = face_at(&parts[POST], [15.0, 0.0, 0.0], Vec3::X);
    let side = face_at(&parts[GUSSET], [0.0, 3.0, 0.0], Vec3::Y);
    vec![
        joint(
            [GUSSET, PLATE],
            [side, top],
            line([15.0, 3.0, 0.0], [60.0, 3.0, 0.0]),
        ),
        joint(
            [GUSSET, POST],
            [side, post],
            line([15.0, 3.0, 0.0], [15.0, 3.0, 35.0]),
        ),
        joint(
            [POST, PLATE],
            [post, top],
            line([15.0, 3.0, 0.0], [15.0, 15.0, 0.0]),
        ),
    ]
}

fn crown(h: f64) -> Crown {
    if h > 0.0 {
        Crown::Convex(mm(h))
    } else if h < 0.0 {
        Crown::Concave(mm(-h))
    } else {
        Crown::Flat
    }
}

/// The welds of `joints` on `parts` at crown `h`, every part's bytes unchanged.
fn welds(parts: &[Brep], joints: &[BeadJoint], h: f64) -> Result<Vec<Weld>, BeadsError> {
    let before: Vec<Vec<u8>> = parts
        .iter()
        .map(|p| scx_record::encode(p).unwrap())
        .collect();
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let refs: Vec<&Brep> = parts.iter().collect();
    let r = beads(&refs, joints, crown(h), &BeadRun::whole(), &mut cx);
    let after: Vec<Vec<u8>> = parts
        .iter()
        .map(|p| scx_record::encode(p).unwrap())
        .collect();
    assert!(before == after, "a part changed");
    r
}

/// The one weld of the three joints.
fn weld(parts: &[Brep], h: f64) -> Brep {
    let ws = welds(parts, &joints(parts), h).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(&w.joints()[..], &[0, 1, 2]);
    w.body().clone()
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

/// One weld across a plate, a post and a gusset (three bodies): the three beads meet in the
/// inside corner at the gusset's foot, joined as they are; the flat weld's volume is the
/// closed form 1494, and no part changes.
#[test]
fn a_gusset_on_a_plate_against_a_post_is_one_weld_across_three_parts() {
    let parts = parts();
    let body = weld(&parts, 0.0);
    assert_eq!(class(&body), Class::Solid);
    let want = L * L / 2.0 * (45.0 + 35.0 + 12.0) - L * L * L + L * L * L / 4.0;
    let v = volume(&body);
    assert!((v - want).abs() <= 1e-8 * want, "{v} {want}");
}

/// The weld built again on the parts saved and read back is the same, at a flat, a convex
/// and a concave crown: as many faces, the same volume, and the same bytes.
#[test]
fn a_weld_across_parts_rebuilds_the_same_on_the_parts_read_back() {
    for h in [0.0, 1.0, -0.5] {
        let parts = parts();
        let first = weld(&parts, h);
        let back: Vec<Brep> = parts
            .iter()
            .map(|p| {
                let bytes = scx_record::encode(p).unwrap();
                scx_record::decode(&bytes, &doc(), scx_record::Limits::default()).unwrap()
            })
            .collect();
        let again = weld(&back, h);
        assert_eq!(class(&first), Class::Solid, "h {h}");
        assert_eq!(
            first.faces().count(),
            again.faces().count(),
            "h {h}: the faces"
        );
        let (v1, v2) = (volume(&first), volume(&again));
        assert!((v1 - v2).abs() <= 1e-8 * v1, "h {h}: {v1} {v2}");
        assert!(
            scx_record::encode(&first).unwrap() == scx_record::encode(&again).unwrap(),
            "h {h}: the welds' bytes differ"
        );
    }
}

/// Joint ends chained within the weld's fit (0.009 apart, the outer two 0.0127 apart) are
/// one group whatever the joints' order, and refused there as not all within the fit of
/// each other: listed any way round, the same refusal at the corner, before any bead.
#[test]
fn ends_linked_within_the_tolerance_are_grouped_whatever_their_order() {
    let parts = parts();
    let mut js = joints(&parts);
    // the gusset-and-plate joint starts 0.009 along +x, the post-and-plate one 0.009 along -y
    if let BeadJoint::Faces {
        curve, interval, ..
    } = &mut js[0]
    {
        (*curve, *interval) = line([15.009, 3.0, 0.0], [60.0, 3.0, 0.0]);
    }
    if let BeadJoint::Faces {
        curve, interval, ..
    } = &mut js[2]
    {
        (*curve, *interval) = line([15.0, 2.991, 0.0], [15.0, 15.0, 0.0]);
    }
    for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
        let listed: Vec<BeadJoint> = order.iter().map(|&i| js[i].clone()).collect();
        match welds(&parts, &listed, 0.0) {
            Err(BeadsError::Corner { joints, why, .. }) => {
                assert_eq!(joints, vec![0, 1, 2], "{order:?}");
                assert_eq!(why, CornerWhy::Spread, "{order:?}");
            }
            other => panic!("{order:?}: {other:?}"),
        }
    }
}
