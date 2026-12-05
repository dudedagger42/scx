// Written for solidcorex. Apache-2.0.
//! The routes of a corner with Gⁿ rounds (PF1005) and the G2 fill at a turn (row `BL14c`).
//! Truth is closed form: a plane's normal curvature is zero, so a G2 section meets it with
//! zero curvature at its foot; the refusals are the pin's `classify_setback`, decided from the
//! asks and the faces before any work.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, NetError, NetFit, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::{CornerFill, FillError, SetbackFill, corner_fill, setback_fill_g2};
use crate::{BlendAsk, BlendOptions, Corner, Plan, Size, plan};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

const G3: Section = Section::Smooth {
    order: SmoothOrder::G3,
    fullness: Fullness::EqualArea,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running into a quarter cylinder about `(10, 5)`, closed by two lines,
/// 4 high: the corner at `(15, 5, 4)` has the cylinder face beside two of its rounds.
fn line_and_arc() -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

/// Each edge nearest `at` asked with its size and section, and the plan.
fn asked(
    body: &Brep,
    at: &[Point3],
    sizes: &[Size],
    sections: &[Section],
) -> (Vec<BlendAsk>, Plan) {
    let asks: Vec<BlendAsk> = at
        .iter()
        .zip(sizes)
        .zip(sections)
        .map(|((q, size), section)| BlendAsk {
            edges: vec![edge_at(body, *q)],
            size: size.clone(),
            section: *section,
        })
        .collect();
    let doc = Document::default();
    let plan = plan(
        body,
        &asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (asks, plan)
}

fn corner_at<'a>(body: &Brep, plan: &'a Plan, v: Point3) -> &'a Corner {
    plan.corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|x| (x.point() - v).length() < 1e-6)
        })
        .unwrap()
}

fn radii(r: &[f64]) -> Vec<Size> {
    r.iter().map(|&r| Size::Radius(mm(r))).collect()
}

/// The block's top edges at `(10, 10, 10)`, along x and y: a turn across the upright edge.
const TURN: [Point3; 2] = [Point3::new(5.0, 10.0, 10.0), Point3::new(10.0, 5.0, 10.0)];

/// The block's three edges at `(10, 10, 10)`.
const CORNER: [Point3; 3] = [
    Point3::new(5.0, 10.0, 10.0),
    Point3::new(10.0, 5.0, 10.0),
    Point3::new(10.0, 10.0, 5.0),
];

/// [`corner_fill`] at `v` under `opts`, and the budget it used.
fn routed(
    body: &Brep,
    asks: &[BlendAsk],
    plan: &Plan,
    v: Point3,
    opts: &BlendOptions,
) -> (Result<CornerFill, FillError>, u64) {
    let mut budget = Budget::unlimited();
    let made = corner_fill(
        body,
        plan,
        asks,
        corner_at(body, plan, v),
        opts,
        &mut budget,
        &Stop::new(),
    );
    (made, budget.used())
}

/// The G2 fill of the turn of G2 rounds 1 and 2, and the budget it used.
fn turn_fill(body: &Brep) -> (SetbackFill, u64) {
    let (asks, plan) = asked(body, &TURN, &radii(&[1.0, 2.0]), &[G2, G2]);
    let mut budget = Budget::unlimited();
    let corner = corner_at(body, &plan, p(10.0, 10.0, 10.0));
    let fill = setback_fill_g2(
        body,
        &plan,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut budget,
        &Stop::new(),
    );
    (fill.unwrap(), budget.used())
}

fn plane_normal(body: &Brep, f: FaceId) -> Vec3 {
    match body.face(f).unwrap().surface() {
        Surface::Plane(pl) => pl.frame().z().as_vec(),
        other => panic!("not a plane: {other:?}"),
    }
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(s) => (**s).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

/// The point, first and second derivatives of `c` at `u` in `[0, 1]`.
fn jet(c: &NurbsCurve<3>, u: f64) -> [Vec3; 3] {
    let side = if u < 0.5 {
        Approach::Above
    } else {
        Approach::Below
    };
    c.derivs::<3>(u, side).unwrap().map(Vec3::from)
}

/// Each G2 round's side of a turn's fill is its Gⁿ section: from rail end to rail end, tangent
/// to both planes there, with zero curvature at both (G2 to a plane).
#[test]
fn each_g2_side_of_a_turn_is_the_rounds_section_with_zero_curvature_at_its_feet() {
    let body = block();
    let (fill, _) = turn_fill(&body);
    assert_eq!(fill.hole.sections.len(), 2);
    for s in &fill.hole.sections {
        let Curve::Nurbs(c) = &s.curve else {
            panic!("a G2 round's side is not its NURBS section: {:?}", s.curve);
        };
        assert_eq!((s.over.min(), s.over.max()), (0.0, 1.0));
        for (k, u) in [0.0, 1.0].into_iter().enumerate() {
            let [pt, d1, d2] = jet(c, u);
            let foot = s.ends[k].to_vec();
            assert!((pt - foot).length() < 1e-9, "foot {k}: {pt:?} vs {foot:?}");
            let n = plane_normal(&body, s.faces[k]);
            assert!(
                d1.normalized().unwrap().as_vec().dot(n).abs() < 1e-9,
                "not tangent at foot {k}"
            );
            let kappa = d1.cross(d2).length() / (d1.length() * d1.length() * d1.length());
            assert!(kappa < 1e-9, "curvature {kappa} at foot {k}");
        }
    }
}

/// A turn's G2 fill repeats to the bit and the budget.
#[test]
fn a_g2_turn_repeats_to_the_bit_and_the_budget() {
    let body = block();
    let (a, used) = turn_fill(&body);
    let (b, again) = turn_fill(&body);
    assert!(used > 0);
    assert_eq!(used, again);
    assert_eq!(a.hole, b.hole);
    assert_eq!(a.faces().len(), b.faces().len());
    for (x, y) in a.faces().iter().zip(b.faces()) {
        assert_eq!(nurbs_of(&a.sheet, *x), nurbs_of(&b.sheet, *y));
    }
}

/// A Gⁿ round under a fit other than exact is refused before any work: a bound proves a
/// position, not an order of contact (62 F16).
#[test]
fn a_gn_round_under_a_reduced_fit_is_refused_before_any_work() {
    let body = block();
    let (asks, plan) = asked(&body, &TURN, &radii(&[1.0, 2.0]), &[G2, G2]);
    let opts = BlendOptions {
        fit: NetFit::Reduce { bound: 1e-3 },
        ..BlendOptions::default()
    };
    let (made, used) = routed(&body, &asks, &plan, p(10.0, 10.0, 10.0), &opts);
    let Err(FillError::Net { cause, .. }) = made else {
        panic!("not refused: {made:?}");
    };
    assert!(matches!(cause, NetError::ContactNeedsExact { .. }));
    assert_eq!(used, 0);
}

/// G2 rounds beside a cylinder face: the pin sets back only circular rounds there
/// (`classify_setback`, smlib#85), so the corner is refused, naming that face, before any
/// work (PF1005; it was a G1 fill under a continuity option that never built).
#[test]
fn gn_rounds_beside_a_cylinder_are_refused_before_any_work() {
    let body = line_and_arc();
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let (asks, plan) = asked(&body, &at, &radii(&[0.5; 3]), &[G2; 3]);
    let cylinder = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(15.0, 5.0, 4.0),
        &BlendOptions::default(),
    );
    let Err(FillError::BelowG2 { face }) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((face, used), (cylinder, 0));
}

/// A circular round among G2 rounds where three rounds meet: the pin sets back only rounds of
/// one kind there, so the corner is refused, naming the circle's edge, before any work.
#[test]
fn a_circle_among_gn_rounds_is_refused_before_any_work() {
    let body = block();
    let (asks, plan) = asked(
        &body,
        &CORNER,
        &radii(&[1.0, 2.0, 3.0]),
        &[G2, Section::Circle, G2],
    );
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(10.0, 10.0, 10.0),
        &BlendOptions::default(),
    );
    let Err(FillError::UnlikeSections { edge }) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((edge, used), (asks[1].edges[0], 0));
}

/// A G2 round sized by its chord where three rounds meet: the pin's rounds there are of one
/// constant radius, so the corner is refused, naming that edge, before any work.
#[test]
fn a_gn_round_of_no_one_radius_is_refused_before_any_work() {
    let body = block();
    let sizes = [
        Size::Radius(mm(1.0)),
        Size::Radius(mm(2.0)),
        Size::ChordWidth(mm(2.0)),
    ];
    let (asks, plan) = asked(&body, &CORNER, &sizes, &[G2; 3]);
    let (made, used) = routed(
        &body,
        &asks,
        &plan,
        p(10.0, 10.0, 10.0),
        &BlendOptions::default(),
    );
    let Err(FillError::Hole(crate::setback::HoleError::NotCircle { edge })) = made else {
        panic!("not refused: {made:?}");
    };
    assert_eq!((edge, used), (asks[2].edges[0], 0));
}

/// Gⁿ rounds of unlike orders where three rounds meet between planes are the pin's one kind
/// (`SM_FSG_BLEND_CURVE`), so they take the order-2 fill, whose sides carry no span bounds
/// (the old fill's do), as rounds of one section do.
#[test]
fn unlike_gn_sections_take_the_order2_fill() {
    let body = block();
    for sections in [[G2, G2, G2], [G2, G2, G3]] {
        let (asks, plan) = asked(&body, &CORNER, &radii(&[1.0, 2.0, 3.0]), &sections);
        let (made, _) = routed(
            &body,
            &asks,
            &plan,
            p(10.0, 10.0, 10.0),
            &BlendOptions::default(),
        );
        let made = made.unwrap();
        assert!(made.sides.is_empty(), "{sections:?}");
        assert_eq!(made.rims.len(), 6, "{sections:?}");
    }
}
