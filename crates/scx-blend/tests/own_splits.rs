// Written for solidcorex. Apache-2.0.
//! Rounds through vertices that only splits of one surface make (row `PF898`): the blend is
//! the one of the body without the split, with the volume in closed form.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn block(s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&Frame::WORLD, s.map(Length::from_mm), cx))
        .unwrap()
        .body
}

fn near(b: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// `b`'s faces on the plane z = `z`, split by the plane through `o` with normal `n`.
fn split(b: &Brep, z: f64, o: [f64; 3], n: [f64; 3]) -> Brep {
    let on = |s: &Surface| match s {
        Surface::Plane(p) => {
            p.frame().z().as_vec().z.abs() > 0.9 && (p.frame().origin().z - z).abs() < 1e-9
        }
        _ => false,
    };
    let faces: Vec<_> = b
        .faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(o, n, [0.0, 0.0, 1.0])));
    with_cx(|cx| split_faces(b, &faces, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body
}

fn round(b: &Brep, asks: &[(EdgeId, f64)]) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx))
}

fn assert_solid(b: &Brep, want: f64) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let got = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-11 * want, "{got} {want}");
}

/// The front edge of a block's top, in two pieces where a split of the top ends, rounded 2:
/// one face, `(4 - PI) L` less than the block, and the lineage of what went: the top's two
/// faces are the one left, the split is gone, and the round names the ask its edge was in.
#[test]
fn a_round_runs_through_a_split() {
    let b = split(
        &block([20.0, 10.0, 10.0]),
        10.0,
        [10.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    let picks = [near(&b, [5.0, 0.0, 10.0]), near(&b, [15.0, 0.0, 10.0])];
    let cut = near(&b, [10.0, 5.0, 10.0]);
    let tops: Vec<_> = b.edge(cut).unwrap().fins().map(|f| f.face).collect();
    let made = round(&b, &picks.map(|e| (e, 2.0))).unwrap();
    assert_solid(&made.done.body, 2000.0 - (4.0 - PI) * 20.0);
    assert_eq!(made.done.body.faces().len(), 7);
    assert_eq!(made.made.len(), 1);
    let m = &made.made[0];
    assert_eq!(picks[m.ask()], m.edge());
    let changes = &made.done.changes;
    let merged: Vec<_> = changes.faces.merged.iter().collect();
    assert_eq!(merged.len(), 1);
    assert_eq!(
        (merged[0].survivor, merged[0].absorbed.clone()),
        (tops[0].min(tops[1]), vec![tops[0].max(tops[1])])
    );
    assert!(changes.edges.removed.contains(&cut));
    // the round comes from the edge as it was given, both pieces
    let from = changes.faces.origins(m.face()).unwrap();
    for e in picks {
        assert!(from.as_slice().contains(&Origin::Edge(e)), "{from:?}");
        assert!(changes.edges.removed.contains(&e));
    }
}

/// A disc's top split across from its wall's seam: the rim is two half circles, and at the
/// seam's end the split, the seam and both halves meet. The face's own seam makes no corner of
/// it, so the split goes and the rim is the whole circle's: by Pappus the round takes
/// `2 PI (1 - PI/4) r^2 (R - x)`, its section's centroid `x = r (5/6 - PI/4) / (1 - PI/4)` in
/// from the wall.
#[test]
fn a_closed_face_s_own_seam_makes_no_corner() {
    let (big, r) = (10.0, 2.0);
    let disc = with_cx(|cx| {
        scx_make::cylinder(
            &Frame::WORLD,
            Length::from_mm(big),
            Length::from_mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let b = split(&disc, 10.0, [0.0; 3], [0.0, 1.0, 0.0]);
    let picks = [near(&b, [0.0, big, 10.0]), near(&b, [0.0, -big, 10.0])];
    let shared: Vec<_> = b.edge(picks[0]).unwrap().ends().to_vec();
    let star = |v| b.vertex(v).unwrap().edges().count();
    assert_eq!(shared.iter().map(|&v| star(v)).max(), Some(4));
    let made = round(&b, &picks.map(|e| (e, r))).unwrap();
    let section = (1.0 - PI / 4.0) * r * r;
    let arm = big - r * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
    assert_solid(
        &made.done.body,
        PI * big * big * 10.0 - 2.0 * PI * section * arm,
    );
    assert_eq!(made.done.body.faces().len(), 4);
}

/// A corner of a block where three rounds meet and a split of the top ends: the ball's corner,
/// with equal rounds `(1 - PI/4) r^2` along each edge past the corner's cube and that cube
/// less the ball's eighth.
#[test]
fn a_ball_s_corner_loses_the_split_that_ends_at_it() {
    let b = split(&block([20.0, 10.0, 10.0]), 10.0, [0.0; 3], [1.0, -2.0, 0.0]);
    let picks = [
        near(&b, [10.0, 0.0, 10.0]),
        near(&b, [0.0, 5.0, 10.0]),
        near(&b, [0.0, 0.0, 5.0]),
    ];
    let r = 2.0;
    let made = round(&b, &picks.map(|e| (e, r))).unwrap();
    let corner = r * r * r * (1.0 - PI / 6.0) + (1.0 - PI / 4.0) * r * r * (40.0 - 3.0 * r);
    assert_solid(&made.done.body, 2000.0 - corner);
    assert_eq!(made.done.body.faces().len(), 10);
}

/// Two sizes on the two pieces: nothing is joined, and each piece has its own round.
#[test]
fn two_sizes_on_the_pieces_are_not_joined() {
    let b = split(
        &block([20.0, 10.0, 10.0]),
        10.0,
        [10.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    let picks = [near(&b, [5.0, 0.0, 10.0]), near(&b, [15.0, 0.0, 10.0])];
    let made = round(&b, &[(picks[0], 2.0), (picks[1], 1.0)]).unwrap();
    for e in picks {
        assert!(made.made.iter().any(|m| m.edge() == e));
    }
}
