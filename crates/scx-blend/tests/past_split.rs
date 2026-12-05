// Written for solidcorex. Apache-2.0.
//! Row `PF899`, the pin's #15934 (`15934-round-cylinder-wall-edge-across-the-cylinders-split`):
//! a plate beside a cylinder of radius 5, rounded in their corner, where the cylinder's wall is
//! two faces with a straight split between them and the ball's contact lies past the split.
//! The volumes are in closed form, from the section.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, mirrored, moved, turned};

const R: f64 = 5.0;
const H: f64 = 11.0;
/// The plate's face.
const Y: f64 = 4.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn on(a: f64) -> Point2 {
    Point2::new(R * fmath::cos(a), R * fmath::sin(a))
}

/// The angle of the corner on the cylinder, at (3, 4).
fn corner() -> f64 {
    fmath::atan2(4.0, 3.0)
}

fn extruded(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The plate, x from -10 to 10 and y from 4 to 10, from z = 0 to `h`.
fn plate(h: f64) -> Brep {
    let p = Point2::new;
    let box_ = [
        p(-10.0, Y),
        p(10.0, Y),
        p(10.0, 10.0),
        p(-10.0, 10.0),
        p(-10.0, Y),
    ];
    let lines = box_.windows(2).map(|w| Segment::line(w[0], w[1]));
    extruded(lines.collect(), h)
}

/// The plate and the cylinder about the origin, z from 0 to 11, the cylinder's wall split at
/// the angles `splits`.
fn part(splits: &[f64]) -> Brep {
    // the wall's own seam is in the plate
    let (top, o) = (on(FRAC_PI_2), Point2::new(0.0, 0.0));
    let round = [(top, on(-FRAC_PI_2)), (on(-FRAC_PI_2), top)]
        .map(|(a, b)| Segment::arc(o, a, b, Sense::Forward));
    let whole = with_cx(|cx| {
        boolean(
            &plate(H),
            &extruded(round.to_vec(), H),
            BooleanOp::Union,
            cx,
        )
    });
    let mut body = whole.unwrap().body;
    for &a in splits {
        let walls: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(Face::id)
            .collect();
        // a plane along the axis through the split's place and the buried seam
        let (q, d) = (on(a), on(a) - top);
        let cut = Frame::new(
            Point3::new(q.x, q.y, 0.0),
            Vec3::new(d.y, -d.x, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let tool = Surface::Plane(Plane::new(cut.unwrap()));
        body = with_cx(|cx| split_faces(&body, &walls, &[Tool::Surface(&tool)], cx))
            .unwrap()
            .body;
    }
    body
}

/// The area of the plate and the cylinder.
fn area() -> f64 {
    let cap = R * R * fmath::acos(Y / R) - 3.0 * Y;
    20.0 * 6.0 + core::f64::consts::PI * R * R - cap
}

/// The ball's contact on the cylinder, as an angle: its centre is `r` under the plate and
/// `R + r` from the axis.
fn contact(r: f64) -> f64 {
    fmath::asin((Y - r) / (R + r))
}

/// The area a blend adds whose rails are the contacts of a ball of radius `r`: the round's, or
/// the chord's between them.
fn added(r: f64, round: bool) -> f64 {
    let b = contact(r);
    let cx = (R + r) * fmath::cos(b);
    let mut polygon = vec![Point2::new(3.0, Y), Point2::new(cx, Y), on(b)];
    let mut sector = 0.0;
    if round {
        polygon.insert(2, Point2::new(cx, Y - r));
        sector = 0.5 * r * r * (FRAC_PI_2 + b);
    }
    let twice: f64 = (0..polygon.len())
        .map(|i| {
            let (p, q) = (polygon[i], polygon[(i + 1) % polygon.len()]);
            p.x * q.y - q.x * p.y
        })
        .sum();
    let w = corner() - b;
    0.5 * twice.abs() - sector - 0.5 * R * R * (w - fmath::sin(w))
}

fn line_at(body: &Brep, at: Point2) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()].iter().all(|t| {
            let q = curve.point(*t);
            (Point2::new(q.x, q.y) - at).length() <= 1e-9
        }),
        EdgeShape::Collapsed => false,
    });
    let one = found.next().unwrap().id();
    assert!(found.next().is_none());
    one
}

fn ask(edge: EdgeId, size: Size) -> [BlendAsk; 1] {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }]
}

fn radius(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

fn blended(body: &Brep, edge: EdgeId, size: Size) -> Result<Blended, InsertError> {
    with_cx(|cx| blend(body, &ask(edge, size), cx))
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

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(Length::from_mm(d)))
}

/// The corpus case's split, at (4.0893, 2.8770).
const SPLIT: f64 = 0.6131;

/// A round and a chamfer whose contacts lie past the split. Radius 2.5 is the corpus case: the
/// pin leaves 2174.948769105242 and the chamfer of 2.5 on its part 2151.3979965839353, both
/// with 9 faces, 21 edges and 14 vertices, as here.
#[test]
fn a_blend_passes_the_split_of_its_cylinder() {
    let base = part(&[SPLIT]);
    assert_eq!(counts(&base), [9, 21, 14]);
    // a chamfer's setback is that of the ball touching the two tangent planes at the edge
    let ball = |d: f64| d * fmath::tan(0.5 * fmath::acos(Y / R));
    let cases = [
        (radius(1.0), 1.0, true, None),
        (radius(2.5), 2.5, true, Some(2_174.948_769_105_242)),
        (radius(3.5), 3.5, true, None),
        (
            chamfer(2.5),
            ball(2.5),
            false,
            Some(2_151.397_996_583_935_3),
        ),
        (chamfer(4.0), ball(4.0), false, None),
    ];
    for (size, r, round, pin) in cases {
        assert!(contact(r) < SPLIT);
        let want = H * (area() + added(r, round));
        assert!(pin.is_none_or(|p| (want - p).abs() <= 1e-12 * want));
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let body = moved(&base, &map).unwrap();
            let out = blended(&body, line_at(&base, on(corner())), size.clone())
                .unwrap()
                .done
                .body;
            sound(&out);
            let v = vol(&out);
            let shown = format!("{size:?} {}", map.name);
            assert!((v - want).abs() <= 1e-11 * want, "{shown}: {v} {want}");
            assert_eq!(counts(&out), [9, 21, 14], "{shown}");
        }
    }
}

/// The split is removed, and each pair it parted is told as one: the two faces, and the two
/// edges at each of its ends. What is left of each lies past the split, on its own curve.
#[test]
fn the_split_and_what_it_parted_are_told() {
    let base = part(&[SPLIT]);
    let split = base.edge(line_at(&base, on(SPLIT))).unwrap();
    let pair = |ids: [FaceId; 2]| (ids[0].min(ids[1]), vec![ids[0].max(ids[1])]);
    let faces: Vec<FaceId> = split.fins().map(|f| f.face).collect();
    let out = blended(&base, line_at(&base, on(corner())), radius(2.5)).unwrap();
    let changes = &out.done.changes;
    assert!(changes.edges.removed.contains(&split.id()));
    for v in split.ends() {
        assert!(changes.vertices.removed.contains(&v));
    }
    let merged: Vec<_> = changes
        .faces
        .merged
        .iter()
        .map(|m| (m.survivor, m.absorbed.clone()))
        .collect();
    assert_eq!(merged, [pair([faces[0], faces[1]])]);
    let mut want: Vec<(EdgeId, Vec<EdgeId>)> = split
        .ends()
        .iter()
        .map(|v| {
            let mut two: Vec<EdgeId> = base
                .vertex(*v)
                .unwrap()
                .edges()
                .map(Edge::id)
                .filter(|e| *e != split.id())
                .collect();
            two.sort_unstable();
            (two[0], vec![two[1]])
        })
        .collect();
    want.sort();
    let merged: Vec<_> = changes
        .edges
        .merged
        .iter()
        .map(|m| (m.survivor, m.absorbed.clone()))
        .collect();
    assert_eq!(merged, want);
    for (e, _) in want {
        let EdgeShape::Curve { curve, interval } = out.done.body.edge(e).unwrap().shape() else {
            panic!("{e:?}");
        };
        let mut at = [interval.min(), interval.max()].map(|t| {
            let p = curve.point(t);
            fmath::atan2(p.y, p.x)
        });
        at.sort_by(f64::total_cmp);
        let far = core::f64::consts::PI - corner();
        assert!((at[0] - contact(2.5)).abs() <= 1e-12 && (at[1] - far).abs() <= 1e-12);
    }
    let [made] = out.made.as_slice() else {
        panic!("{:?}", out.made);
    };
    assert_eq!(made.edge(), line_at(&base, on(corner())));
}

/// A split at the contact, within the body's zone past it or a little more, is passed, and one
/// short of it is not met. The volume is the same wherever the split is. For the splits
/// 2.5e-5 and 5e-5 past, the pin's body fails its own check
/// (`round-just-past-a-split-leaves-gaps`). The split 1e-5 past was refused until PF1118: the
/// face beyond, a cylinder face over more than one quarter arc, was read as folding under the
/// ball. It builds the same sound solid as the splits past it, to the same volume.
#[test]
fn a_split_at_the_contact_builds_wherever_it_lies() {
    let want = H * (area() + added(2.5, true));
    for (off, counted) in [
        (1e-5, [9, 21, 14]),
        (2.5e-5, [9, 21, 14]),
        (5e-5, [9, 21, 14]),
        (1e-3, [9, 21, 14]),
        (-1e-3, [10, 24, 16]),
    ] {
        let base = part(&[contact(2.5) + off / R]);
        let made = blended(&base, line_at(&base, on(corner())), radius(2.5));
        let out = made.unwrap_or_else(|e| panic!("{off}: {e:?}")).done.body;
        sound(&out);
        assert!((vol(&out) - want).abs() <= 1e-11 * want, "{off}");
        assert_eq!(counts(&out), counted, "{off}");
    }
}

/// One split is taken out: a second one past the contact stays, and a second one short of it
/// is refused as before.
#[test]
fn a_second_split_stays_or_refuses() {
    let want = H * (area() + added(2.5, true));
    let base = part(&[0.1, SPLIT]);
    let out = blended(&base, line_at(&base, on(corner())), radius(2.5)).unwrap();
    sound(&out.done.body);
    assert!((vol(&out.done.body) - want).abs() <= 1e-11 * want);
    let kept = line_at(&base, on(0.1));
    assert!(out.done.body.edge(kept).is_some());
    let base = part(&[0.3, 0.8]);
    let refused = blended(&base, line_at(&base, on(corner())), radius(2.5)).unwrap_err();
    assert_eq!(refused.kind(), ErrorKind::Unsupported);
}

/// Row `PF975`: the plate 8 high and the cylinder 11, whose wall is one closed face with its
/// own seam where the split was. The pin builds it at 1817.4003720048652 and its check passes.
/// A single open round turns the seam into the gap its edge leaves first (row `PF897`, pin
/// #24782), so it is built with the seam there as with the seam on the far side.
#[test]
fn a_contact_past_the_cylinders_own_seam_is_built_with_the_seam_turned() {
    let want = 8.0 * (area() + added(2.5, true)) + 3.0 * core::f64::consts::PI * R * R;
    assert!((want - 1_817.400_372_004_865_2).abs() <= 1e-12 * want);
    let doc = Document::default();
    for seam in [-FRAC_PI_2, SPLIT] {
        let q = on(seam);
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(q.x, q.y, 0.0),
        );
        let (r, h) = (Length::from_mm(R), Length::from_mm(H));
        let round = made::cylinder(&frame.unwrap(), r, h, &doc).unwrap().body;
        let whole = with_cx(|cx| boolean(&plate(8.0), &round, BooleanOp::Union, cx));
        let base = whole.unwrap().body;
        let made = blended(&base, line_at(&base, on(corner())), radius(2.5));
        let out = made.unwrap_or_else(|e| panic!("{seam}: {e:?}")).done.body;
        sound(&out);
        assert!((vol(&out) - want).abs() <= 1e-11 * want, "{seam}");
    }
}
