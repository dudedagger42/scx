// Written for solidcorex. Apache-2.0.
//! Setbacks beside curved faces (#2343; the pin's `issue_2343_curved_setback.rs`), against
//! closed forms.
//!
//! **The D prism** (the pin's `d_prism_case`): a disc of radius 10 less `x > 4`, 10 high; its
//! top corner `V = (4, √84, 10)`, where the top, the flat and the convex cylinder meet, with
//! the top's chord, the upright and the top's arc rounded 2, 2.5 and 3. Every round's least is
//! under a quarter of its radius past 1.25 r, so the setbacks are the pin's `1.5 r`: 3, 3.75
//! and 4.5. Each round's ball at its setback is in closed form: the chord's between two planes,
//! the upright's `2.5` from the flat and `7.5` from the axis, the arc's on the circle of radius
//! 7 at height 7, `4.5` along the arc of radius 10 from `V`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Corner, CurvedFace, CurvedFillWhy, FillError, InsertError, SectionForm,
    SetBack, SetbackError, Size, SpringForm, plan, setback_fill, setback_hole, setbacks,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The disc of radius 10 about `(o, o)` less `x > o + 4`, from `z = o` up 10.
fn d_prism(o: f64) -> Brep {
    let c = with_cx(|cx| scx_make::cylinder(&up(p(o, o, o)), mm(10.0), mm(10.0), cx))
        .unwrap()
        .body;
    let cut = with_cx(|cx| {
        scx_make::block(
            &up(p(o + 4.0, o - 50.0, o - 50.0)),
            [mm(50.0), mm(100.0), mm(100.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&c, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(e: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// The D prism about `o`, its corner's rounds (the chord, the upright, the arc) and their
/// asks, planned.
struct Prism {
    o: f64,
    body: Brep,
    edges: [EdgeId; 3],
    asks: Vec<BlendAsk>,
    plan: scx_blend::Plan,
}

const SQRT84: f64 = 9.165_151_389_911_68;

impl Prism {
    fn new(o: f64) -> Self {
        let body = d_prism(o);
        let edges = [
            p(o + 4.0, o, o + 10.0),
            p(o + 4.0, o + SQRT84, o + 5.0),
            p(o - 10.0, o, o + 10.0),
        ]
        .map(|q| edge_at(&body, q));
        let asks: Vec<BlendAsk> = edges
            .iter()
            .zip([2.0, 2.5, 3.0])
            .map(|(&e, r)| ask(e, r))
            .collect();
        let plan = plan(
            &body,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        Self {
            o,
            body,
            edges,
            asks,
            plan,
        }
    }

    /// The corner at `V`.
    fn corner(&self) -> &Corner {
        let v = p(self.o + 4.0, self.o + SQRT84, self.o + 10.0);
        self.plan
            .corners()
            .iter()
            .find(|c| {
                self.body
                    .vertex(c.vertex())
                    .is_some_and(|x| (x.point() - v).length() < 1e-6)
            })
            .expect("the corner at V")
    }

    fn opts(&self, asked: &[(usize, f64)]) -> BlendOptions {
        BlendOptions {
            setbacks: asked
                .iter()
                .map(|&(i, d)| SetBack {
                    edge: self.edges[i],
                    vertex: Some(self.corner().vertex()),
                    distance: mm(d),
                })
                .collect(),
            ..BlendOptions::default()
        }
    }
}

fn near(a: Point3, b: Point3, tol: f64, what: &str) {
    assert!((a - b).length() <= tol, "{what}: {a:?} != {b:?}");
}

/// The setbacks at the D prism's corner are the pin's 3, 3.75 and 4.5, their rail ends the
/// balls' feet in closed form, at the origin and far from it (the pin's
/// `d_prism_corner_far_from_the_origin_is_a_setback`: the crossings are solved to the
/// rounding of the corner's coordinates).
#[test]
fn d_prism_setbacks_are_one_and_a_half_radii_with_their_feet() {
    for o in [0.0, 1.0e3, -4.0e3, 1.0e4] {
        let prism = Prism::new(o);
        let sets = setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &BlendOptions::default(),
        )
        .unwrap();
        assert_eq!(sets.len(), 3);
        let tol = 1e-9 * (1.0 + o.abs());
        for (i, want) in [3.0, 3.75, 4.5].into_iter().enumerate() {
            let s = sets.iter().find(|s| s.edge == prism.edges[i]).unwrap();
            assert!(
                (s.chosen.mm() - want).abs() <= 1e-9 * want,
                "at {o}, edge {i}: {}",
                s.chosen.mm()
            );
            assert!(s.least.mm() < s.chosen.mm() && s.least.mm() > 0.0);
            let feet: Vec<Point3> = match i {
                // the chord: at y = √84 - 3, its ball at (2, y, 8)
                0 => {
                    let y = SQRT84 - 3.0;
                    vec![p(2.0, y, 10.0), p(4.0, y, 8.0)]
                }
                // the upright: at z = 10 - 3.75, its ball at (1.5, √54, z)
                1 => {
                    let (y, z) = (54.0_f64.sqrt(), 6.25);
                    vec![p(4.0, y, z), p(2.0, y * 4.0 / 3.0, z)]
                }
                // the arc: 4.5 along the circle of radius 10 from V, its ball on radius 7 at 7
                _ => {
                    let t = fmath::atan2(SQRT84, 4.0) + 0.45;
                    let (c, s) = (fmath::cos(t), fmath::sin(t));
                    vec![p(7.0 * c, 7.0 * s, 10.0), p(10.0 * c, 10.0 * s, 7.0)]
                }
            };
            for f in feet {
                let f = p(f.x + o, f.y + o, f.z + o);
                assert!(
                    s.section.iter().any(|&x| (x - f).length() <= tol),
                    "at {o}, edge {i}: {:?} against {f:?}",
                    s.section
                );
            }
        }
    }
}

/// An asked setback is held within the edge's room measured along the edge (the pin's
/// `d_prism_corner_room_is_measured_along_its_edges`): the top arc's room is its arc length
/// `R (2π - 2 acos(a / R))`, 39.65, not its chord 18.33, so 30 along it is taken and 40 is
/// refused naming the arc less the room margin (1000 of the edge's tolerances, 0.01 here;
/// the far ends are no corners and claim nothing); under the least is refused naming the
/// least.
#[test]
fn d_prism_room_is_measured_along_the_edges() {
    let prism = Prism::new(0.0);
    let at = |asked: &[(usize, f64)]| {
        setbacks(
            &prism.body,
            &prism.plan,
            &prism.asks,
            prism.corner(),
            &prism.opts(asked),
        )
    };
    let arc = 10.0 * (2.0 * PI - 2.0 * fmath::acos(0.4));
    let sets = at(&[(2, 30.0)]).unwrap();
    let s = sets.iter().find(|s| s.edge == prism.edges[2]).unwrap();
    assert!((s.chosen.mm() - 30.0).abs() <= 1e-12);
    // 30 along the arc from V, the ball's foot on the top
    let t = fmath::atan2(SQRT84, 4.0) + 3.0;
    let foot = p(7.0 * fmath::cos(t), 7.0 * fmath::sin(t), 10.0);
    assert!(s.section.iter().any(|&x| (x - foot).length() <= 1e-9));
    let Err(SetbackError::TooLong { edge, largest }) = at(&[(2, 40.0)]) else {
        panic!("40 along the arc taken")
    };
    assert_eq!(edge, prism.edges[2]);
    let margin = |largest: f64, length: f64| length - largest;
    let m = margin(largest.mm(), arc);
    assert!(m > 0.0 && m <= 0.011, "{}", largest.mm());
    for (i, length) in [(0, 2.0 * SQRT84), (1, 10.0)] {
        let Err(SetbackError::TooLong { largest, .. }) = at(&[(i, length + 0.1)]) else {
            panic!("past edge {i}'s length taken")
        };
        let m = margin(largest.mm(), length);
        assert!(m > 0.0 && m <= 0.011, "{}", largest.mm());
    }
    let Err(SetbackError::TooShort { edge, least }) = at(&[(1, 0.5)]) else {
        panic!("0.5 along the upright taken")
    };
    assert_eq!(edge, prism.edges[1]);
    assert!(least.mm() > 0.5 && least.mm() < 3.75);
}

/// The D prism's hole: each section the arc of its ball, the springs on the top and the flat
/// parabolas, the one on the cylinder on it to 1e-12 of its radius, each tangent to its rails
/// at their ends (the upright's rail on the cylinder runs up it, the arc's round it).
#[test]
fn d_prism_hole_has_its_spring_on_the_cylinder() {
    let prism = Prism::new(0.0);
    let hole = setback_hole(
        &prism.body,
        &prism.plan,
        &prism.asks,
        prism.corner(),
        &BlendOptions::default(),
    )
    .unwrap();
    assert_eq!(hole.sections.len(), 3);
    for s in &hole.sections {
        let SectionForm::Arc { centre, radius } = s.form else {
            panic!("a section not an arc")
        };
        for e in s.ends {
            assert!(((e - centre).length() - radius.mm()).abs() <= 1e-9);
            assert!((e - centre).dot(s.along).abs() <= 1e-9);
        }
    }
    let curved: Vec<_> = hole
        .springs
        .iter()
        .filter(|s| matches!(s.form, SpringForm::Curved { .. }))
        .collect();
    assert_eq!(curved.len(), 1);
    assert_eq!(
        hole.springs
            .iter()
            .filter(|s| matches!(s.form, SpringForm::Parabola { .. }))
            .count(),
        2
    );
    let s = curved[0];
    let SpringForm::Curved {
        face: CurvedFace::Round { radius, slope, .. },
    } = s.form
    else {
        panic!("not on the cylinder")
    };
    assert!((radius - 10.0).abs() <= 1e-12 && slope == 0.0);
    let Curve::Nurbs(c) = &s.curve else {
        panic!("not a NURBS spring")
    };
    for i in 0..=64 {
        let x = c.point(f64::from(i) / 64.0, Approach::Above).unwrap();
        let rho = fmath::hypot(x[0], x[1]);
        assert!((rho - 10.0).abs() <= 1e-12 * 10.0, "{rho} at {i}");
    }
    let pts = c.points();
    let leave = Vec3::from_array(pts[1]) - Vec3::from_array(pts[0]);
    let n = pts.len() - 1;
    let reach = Vec3::from_array(pts[n]) - Vec3::from_array(pts[n - 1]);
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b).abs());
    // each end's rail: up the cylinder (the upright's), or round it (the arc's)
    for (end, d) in [(s.ends[0], leave), (s.ends[1], reach)] {
        let horizontal = Vec3::new(-end.y, end.x, 0.0);
        let rail = if (end.z - 7.0).abs() <= 1e-9 {
            horizontal
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        assert!(angle(d, rail) <= 1e-10, "{}", angle(d, rail));
    }
    near(
        s.base,
        Point3::from_array(c.point(0.5, Approach::Above).unwrap()),
        1e-12,
        "base",
    );
}

/// The D prism's hole filled: proved G1 to its rounds, its faces (the cylinder's spring side
/// against the cylinder itself) and between its own faces.
#[test]
fn d_prism_fill_is_g1_beside_the_cylinder() {
    let prism = Prism::new(0.0);
    let fill = setback_fill(
        &prism.body,
        &prism.plan,
        &prism.asks,
        prism.corner(),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fill.is_g1());
}

/// The blend pass builds the D prism's corner only where its fill is certified (#2343), as
/// the pin's is: the hole is made and filled G1, but the G1 fill bends both ways in its
/// first patch (beside the top and the chord's round, no curved face), so it is refused,
/// typed. The pin's fill is shaped to its convexity rows (its QP), which the G1 fill does
/// not do yet.
#[test]
fn d_prism_blend_pass_refuses_a_fill_not_certified() {
    let prism = Prism::new(0.0);
    let hole = setback_hole(
        &prism.body,
        &prism.plan,
        &prism.asks,
        prism.corner(),
        &BlendOptions::default(),
    );
    assert!(hole.is_ok());
    let made = with_cx(|cx| scx_blend::blend(&prism.body, &prism.asks, cx));
    let Err(e) = made else {
        panic!("the corner built before its certificates")
    };
    assert!(
        matches!(
            e,
            InsertError::Fill {
                cause: FillError::Curved(CurvedFillWhy::Bent { patch: 0 }),
                ..
            }
        ),
        "{e:?}"
    );
}
