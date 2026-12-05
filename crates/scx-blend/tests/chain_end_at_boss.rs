// Written for solidcorex. Apache-2.0.
//! Solidcore #4365, row `PF901` group 14: a round along a tangent outline that ends where a
//! boss stands over a corner of it.
//!
//! A 60 x 40 x 10 plate with corners of radius 10 carries a boss of radius 10 and height 10
//! about (12, 32), and the eight edges of its top outline clear of the boss are rounded 2. On
//! the corner under the boss the ball's foot is clear of it for the first 12.8% from the
//! join alone, so that link starts at the join.
//!
//! The volume is worked out with no kernel output. The round ends on the boss's cylinder
//! carried on below the plate's top, so what it takes is the depth `r (1 - sin a)` at
//! `r (1 - cos a)` in from the outline, over the strip outside the boss's circle, times the
//! length of the inward copy of the outline left there, integrated over `a` by Gauss and
//! Legendre (10, 20 and 40 nodes agree to 1e-9): 140.676931234 off
//! `(2400 - (4 - pi) 100) 10 + 1000 pi`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Outcome};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate with its boss.
fn part() -> Brep {
    let at = |x: f64, y: f64| Point2::new(x, y);
    let arc = |cx: f64, cy: f64, start: Point2, end: Point2| Segment::Arc {
        centre: at(cx, cy),
        start,
        end,
        sense: Sense::Forward,
    };
    let outline = vec![
        Segment::line(at(10.0, 0.0), at(50.0, 0.0)),
        arc(50.0, 10.0, at(50.0, 0.0), at(60.0, 10.0)),
        Segment::line(at(60.0, 10.0), at(60.0, 30.0)),
        arc(50.0, 30.0, at(60.0, 30.0), at(50.0, 40.0)),
        Segment::line(at(50.0, 40.0), at(10.0, 40.0)),
        arc(10.0, 30.0, at(10.0, 40.0), at(0.0, 30.0)),
        Segment::line(at(0.0, 30.0), at(0.0, 10.0)),
        arc(10.0, 10.0, at(0.0, 10.0), at(10.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let plate = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(12.0, 32.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&axis, mm(10.0), mm(10.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&plate, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The plate's top outline clear of the boss, in the body's order.
fn outline(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                (p.z - 10.0).abs() < 1e-9
            }) && {
                let p = curve.point(interval.mid());
                fmath::hypot(p.x - 12.0, p.y - 32.0) > 10.0 + 1e-6
            }
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

#[test]
fn an_outline_round_ends_at_a_boss_over_its_corner() {
    let body = part();
    let mut edges = outline(&body);
    assert_eq!(edges.len(), 8);
    let want = (2400.0 - (4.0 - PI) * 100.0) * 10.0 + 1000.0 * PI - 140.676_931_234;
    for order in ["the body's order", "reversed"] {
        let b = rounded(&body, &edges, 2.0).unwrap();
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{order}: {report:?}");
        assert_eq!(b.faces().count(), body.faces().count() + 8, "{order}");
        let got = volume(
            &b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{order}: {got} vs {want}"
        );
        // what is sampled is on the boss's cylinder, where the rounds end: not the link
        // that starts at its join
        for w in sampled_warnings(&b) {
            let p = match w.entity {
                Entity::Edge(e) => {
                    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                        panic!("{order}: {w:?}");
                    };
                    curve.point(interval.mid())
                }
                Entity::Vertex(v) => b.vertex(v).unwrap().point(),
                _ => panic!("{order}: {w:?}"),
            };
            let off = fmath::hypot(p.x - 12.0, p.y - 32.0) - 10.0;
            assert!(off.abs() < 1e-4, "{order}: {w:?} at {p:?}");
        }
        edges.reverse();
    }
}

#[test]
fn the_round_is_the_same_on_the_part_turned_and_mirrored() {
    let body = part();
    let edges = outline(&body);
    for map in [rel::turned(), rel::mirrored()] {
        let out = rel::equivariant(&body, &map, |b, m| rounded(b, &edges, 2.0 * m.scale));
        assert!(matches!(out, Outcome::Holds), "{}: {out:?}", map.name);
    }
}
