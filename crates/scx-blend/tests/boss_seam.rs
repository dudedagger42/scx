// Written for solidcorex. Apache-2.0.
//! The pin's `a_blend_at_a_boss_s_foot_runs_on_across_a_seam_in_its_wall` (#3465, T-2485; its
//! `trimmed_box` and `rail_clear_of_within`): a boss whose wall is cut in two by a plane just
//! above its foot, its foot chamfered or rounded wider than the band below the cut. The contact
//! line on the wall leaves the band across the cut, a smooth edge where the same cylinder runs
//! on, and carries on across it on the wall above, as on a wall with no cut. The pin refused it
//! where it bounded the band over the uncut wall's whole domain; here the rail is classified
//! against each face's own trims. The volumes are the plate and boss plus the ring Pappus gives
//! for the section: a chamfer `d` adds the triangle `d^2 / 2` whose centroid lies `d / 3` out
//! from the wall, a round `r` the spandrel `r^2 (1 - pi / 4)` whose centroid lies
//! `r (5 / 6 - pi / 4) / (1 - pi / 4)` out.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The boss's radius.
const RADIUS: f64 = 8.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// A 40 x 40 x 5 plate with a boss of radius 8 standing 10 on its middle, the boss's wall cut
/// in two by the plane `z = seam`: a band from the plate up to the cut, and the rest of the
/// wall above it.
fn boss_with_a_seam(seam: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let corners = [
        p(-20.0, -20.0),
        p(20.0, -20.0),
        p(20.0, 20.0),
        p(-20.0, 20.0),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plate = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&frame, mm(RADIUS), mm(10.0), &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect();
    assert_eq!(walls.len(), 1);
    let cut = Frame::new(
        Point3::new(0.0, 0.0, seam),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let tool = Surface::Plane(Plane::new(cut));
    let split = with_cx(|cx| split_faces(&body, &walls, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let walls = split
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert!(walls >= 2, "the wall is cut");
    split
}

/// The edges of the boss's foot: those whose middle lies on the circle of radius [`RADIUS`]
/// about the axis at `z = 5` (the cut may leave it in more than one piece).
fn foot(body: &Brep) -> Vec<EdgeId> {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q.z - 5.0).abs() <= 1e-9 && (fmath::hypot(q.x, q.y) - RADIUS).abs() <= 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!found.is_empty());
    found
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

fn sound(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
}

#[test]
fn a_blend_at_a_boss_s_foot_runs_on_across_a_seam_in_its_wall() {
    let seam = 6.0;
    let solid = 40.0 * 40.0 * 5.0 + PI * RADIUS * RADIUS * 10.0;
    for (chamfer, size) in [(true, 0.9), (true, 2.0), (true, 3.0), (false, 3.0)] {
        let b = boss_with_a_seam(seam);
        let edges = foot(&b);
        let (size_of, section, area, out) = if chamfer {
            (
                Size::Chamfer(Chamfer::Equal(mm(size))),
                Section::Chord,
                0.5 * size * size,
                size / 3.0,
            )
        } else {
            let area = size * size * (1.0 - PI / 4.0);
            (
                Size::Radius(mm(size)),
                Section::Circle,
                area,
                size * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0),
            )
        };
        let asks = [BlendAsk {
            edges,
            size: size_of,
            section,
        }];
        let got = with_cx(|cx| blend(&b, &asks, cx))
            .unwrap_or_else(|err| panic!("{chamfer} {size}: {err:?}"))
            .done
            .body;
        sound(&got);
        let want = solid + 2.0 * PI * (RADIUS + out) * area;
        let v = vol(&got);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{chamfer} {size}: {v}, expected {want}"
        );
    }
}
