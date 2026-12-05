// Written for solidcorex. Apache-2.0.
//! Stage 4 on blocks, cylinders and spheres: every answer worked by hand from the geometry.

use core::f64::consts::{PI, TAU};

use scx_brep::Brep;
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_ssi::analytic::Contact;
use scx_testkit::bodies::made::{cylinder, sphere};

use super::{cuboid, pt, run, unit};
use crate::boolean::{Interference, interfere};
use crate::faceface::{FaceFace, Section, face_face};
use crate::geom::{Operands, Side};

fn ff(a: &Brep, b: &Brep) -> (Interference, FaceFace) {
    let mut i = run(a, b).unwrap();
    let f = face_face(
        Operands { a, b },
        &mut i,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (i, f)
}

fn r(x: f64) -> f64 {
    let y = (x * 1e6).round() / 1e6;
    if y == 0.0 { 0.0 } else { y }
}

/// A section's length, by a fine polyline (the curves here are lines and circles).
fn length(s: &Section) -> f64 {
    let n = 4096;
    let at = |k: usize| {
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let f = k as f64 / n as f64;
        s.curve.point(s.t.min() + f * s.t.length())
    };
    (0..n).map(|k| at(k).distance(at(k + 1))).sum()
}

/// A section as the tests compare it: length, then its end points (sorted), then contact.
#[derive(Debug, PartialEq, PartialOrd)]
struct Cut {
    len: f64,
    ends: Option<[[f64; 3]; 2]>,
    tangent: bool,
}

fn cuts(i: &Interference, f: &FaceFace) -> Vec<Cut> {
    let p = |k: usize| {
        let q = i.points[k].at;
        [r(q.x), r(q.y), r(q.z)]
    };
    // The ends are merged points, and the curve runs between them.
    for s in &f.sections {
        if let Some([e0, e1]) = s.ends {
            assert!(s.curve.point(s.t.min()).distance(i.points[e0].at) < 1e-9);
            assert!(s.curve.point(s.t.max()).distance(i.points[e1].at) < 1e-9);
        }
    }
    let mut out: Vec<Cut> = f
        .sections
        .iter()
        .map(|s| Cut {
            len: r(length(s)),
            ends: s.ends.map(|[a, b]| {
                let mut e = [p(a), p(b)];
                e.sort_by(|x, y| x.partial_cmp(y).unwrap());
                e
            }),
            tangent: s.contact == Contact::Tangent,
        })
        .collect();
    out.sort_by(|x, y| x.partial_cmp(y).unwrap());
    out
}

fn cut(len: f64, ends: [[f64; 3]; 2]) -> Cut {
    let mut ends = ends.map(|e| e.map(r));
    ends.sort_by(|x, y| x.partial_cmp(y).unwrap());
    Cut {
        len: r(len),
        ends: Some(ends),
        tangent: false,
    }
}

fn sorted(mut v: Vec<Cut>) -> Vec<Cut> {
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    v
}

/// The lying pieces as (side, length, along a boundary edge), sorted.
fn lying(a: &Brep, b: &Brep, f: &FaceFace) -> Vec<(Side, f64, bool)> {
    let mut v: Vec<(Side, f64, bool)> = f
        .lying
        .iter()
        .map(|l| {
            let body = if l.side == Side::A { a } else { b };
            let ed = body.edge(l.edge).unwrap();
            let scx_brep::EdgeShape::Curve { curve, .. } = ed.shape() else {
                panic!("a lying edge has a curve");
            };
            let len = curve.point(l.t.min()).distance(curve.point(l.t.max()));
            (l.side, r(len), l.along.is_some())
        })
        .collect();
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    v
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        pt(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

pub(super) const Z: [f64; 3] = [0.0, 0.0, 1.0];
pub(super) const X: [f64; 3] = [1.0, 0.0, 0.0];

pub(super) fn cyl(
    o: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
    radius: f64,
    h: f64,
    doc: Document,
) -> Brep {
    cylinder(
        &frame(o, z, x),
        Length::from_mm(radius),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

pub(super) fn ball(o: [f64; 3], radius: f64, doc: Document) -> Brep {
    sphere(&frame(o, Z, X), Length::from_mm(radius), &doc)
        .unwrap()
        .body
}

#[test]
fn overlapping_cubes_meet_in_six_half_unit_lines() {
    // b = a + (0.5, 0.5, 0.5). Each face of a's corner (1, 1, 1) meets the two faces of
    // b's corner (0.5, 0.5, 0.5) it is not parallel to in a line from the edge-face
    // point where b's edge enters it to the one where a's edge leaves b's face: 0.5 long.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(0.5, [[1.0, 0.5, 0.5], [1.0, 0.5, 1.0]]),
        cut(0.5, [[1.0, 0.5, 0.5], [1.0, 1.0, 0.5]]),
        cut(0.5, [[0.5, 1.0, 0.5], [1.0, 1.0, 0.5]]),
        cut(0.5, [[0.5, 1.0, 0.5], [0.5, 1.0, 1.0]]),
        cut(0.5, [[0.5, 0.5, 1.0], [1.0, 0.5, 1.0]]),
        cut(0.5, [[0.5, 0.5, 1.0], [0.5, 1.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert!(f.coincident.is_empty());
    assert!(f.lying.is_empty());
    assert!(f.touches.is_empty());
}

#[test]
fn a_block_through_a_side_meets_in_three_lines_and_shares_its_top() {
    // b = [0.25, 0.75] x [-0.5, 0.5] x [0.5, 1] enters a's front face y = 0 through a
    // rectangle's three sides: x = 0.25 and x = 0.75 for z in [0.5, 1], and z = 0.5 for x
    // in [0.25, 0.75]. Its top lies in a's top, both facing +z; the top's other crossings
    // run along an edge of one of the faces, so they are lying pieces, not sections:
    // a's front top edge on b's top over x in [0.25, 0.75], b's x = 0.25 and x = 0.75 top
    // edges on a's top over y in [0, 0.5], and b's back top edge whole (0.5 long).
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.25, -0.5, 0.5], [0.75, 0.5, 1.0], doc));
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(0.5, [[0.25, 0.0, 0.5], [0.25, 0.0, 1.0]]),
        cut(0.5, [[0.75, 0.0, 0.5], [0.75, 0.0, 1.0]]),
        cut(0.5, [[0.25, 0.0, 0.5], [0.75, 0.0, 0.5]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert_eq!(f.coincident.len(), 1);
    assert!(f.coincident[0].same);
    assert_eq!(
        lying(&a, &b, &f),
        vec![
            (Side::A, 0.5, false),
            (Side::B, 0.5, false),
            (Side::B, 0.5, false),
            (Side::B, 0.5, false),
        ]
    );
}

#[test]
fn blocks_sharing_a_face_coincide_there_facing_apart() {
    // b = a + (1, 0, 0): a's x = 1 face is b's x = 1 face, the normals opposite. The other
    // pairs meet only along the shared face's edges: no sections, and no coincidence of
    // width between the tops (or bottoms, fronts, backs), which only touch along a line.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc));
    let (_, f) = ff(&a, &b);
    assert!(f.sections.is_empty());
    assert_eq!(f.coincident.len(), 1);
    assert!(!f.coincident[0].same);
    // Every lying edge runs along an edge of the face it lies on: the shared square's
    // four edges, each of both operands, each 1 long.
    let l = lying(&a, &b, &f);
    assert!(!l.is_empty());
    // Each edge of the square lies on two faces of the other: the shared one and the one
    // beyond its edge. 4 edges, 2 faces, 2 operands.
    assert_eq!(l.len(), 16);
    assert!(
        l.iter().all(|&(_, len, along)| along && len == 1.0),
        "{l:?}"
    );
    // The other pairs touch only at the square's corners, on both faces' boundaries.
    assert!(f.touches.is_empty(), "{:?}", f.touches);
}

#[test]
fn a_cylinder_through_a_block_meets_its_top_and_bottom_in_whole_circles() {
    // The unit cylinder from z = -1 to 2 through [-2, 2]^2 x [0, 1]: the wall meets the
    // top and bottom in unit circles inside both faces. Each is cut once, where the wall's
    // seam ruling (at +x) crosses the face, so each is one turn from that point to itself.
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(TAU, [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        cut(TAU, [[1.0, 0.0, 1.0], [1.0, 0.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert!(f.coincident.is_empty());
}

#[test]
fn a_cylinder_on_a_blocks_side_meets_it_in_half_circles_and_two_rulings() {
    // The unit cylinder about x = 2, y = 0 from z = -1 to 2, against [-2, 2]^2 x [0, 1]:
    // the top and bottom keep the half of each circle with x < 2 (pi long), cut where the
    // block's x = 2 edges cross the wall at y = +-1; the side x = 2 holds the axis, so it
    // meets the wall in the rulings y = +-1 over the face's z in [0, 1].
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([2.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(PI, [[2.0, -1.0, 0.0], [2.0, 1.0, 0.0]]),
        cut(PI, [[2.0, -1.0, 1.0], [2.0, 1.0, 1.0]]),
        cut(1.0, [[2.0, -1.0, 0.0], [2.0, -1.0, 1.0]]),
        cut(1.0, [[2.0, 1.0, 0.0], [2.0, 1.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn a_plane_through_a_spheres_centre_meets_it_in_two_half_great_circles() {
    // The unit sphere against [0, 2] x [-2, 2]^2: the face x = 0 holds the centre and the
    // poles (0, 0, +-1), which are the sphere's vertices on that face, so the great circle
    // is cut there into two halves, pi each.
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(PI, [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]]),
        cut(PI, [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn two_spheres_meet_in_a_circle_cut_at_a_seam() {
    // Unit spheres about the origin and (1, 0, 0) meet in the circle x = 1/2 of radius
    // sqrt(3)/2. a's seam meridian (y = 0, x > 0) crosses it at (1/2, 0, +-sqrt(3)/2);
    // b's (y = 0, x > 1) and both pairs of poles miss it. So two arcs between those
    // points, each half the circle: sqrt(3)/2 pi long.
    let doc = Document::default();
    let (a, b) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    let (i, f) = ff(&a, &b);
    let h = 3.0_f64.sqrt() / 2.0;
    let want = sorted(vec![
        cut(h * PI, [[0.5, 0.0, -h], [0.5, 0.0, h]]),
        cut(h * PI, [[0.5, 0.0, -h], [0.5, 0.0, h]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn a_plane_tangent_to_a_cylinder_meets_it_in_one_tangent_ruling() {
    // The unit cylinder from z = 0 to 1, seam turned to -x, against [1, 2] x [-1, 1] x
    // [0, 1]: the face x = 1 touches the wall along the ruling x = 1, y = 0, from rim to
    // rim. The caps lie in the block's bottom and top but share only that line with them,
    // and the rims touch the block's bottom and top only along the cylinder's own edges.
    let doc = Document::default();
    let a = cyl([0.0; 3], Z, [-1.0, 0.0, 0.0], 1.0, 1.0, doc);
    let b = cuboid([1.0, -1.0, 0.0], [2.0, 1.0, 1.0], doc);
    let (i, f) = ff(&a, &b);
    let mut want = cut(1.0, [[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]]);
    want.tangent = true;
    assert_eq!(cuts(&i, &f), vec![want]);
    assert!(f.coincident.is_empty(), "{:?}", f.coincident);
    // The wall meets the block's top and bottom only where the rims touch its x = 1 edges.
    assert!(f.touches.is_empty(), "{:?}", f.touches);
}

#[test]
fn crossed_cylinders_are_traced_into_two_loops() {
    // Perpendicular cylinders of unlike radii meet in a quartic: no closed form, so the
    // marcher traces it. The thin one passes through the wall in two loops, x = +-sqrt(1 -
    // y^2), which cross both seams where they meet at (1, 0, 1); the traced pieces lie on
    // both walls and add up to the two loops' length (73 §27). The thin wall also
    // touches the caps along the rulings y = 0, z = 0 and 1: closed-form lines.
    let doc = Document::default();
    let a = cyl([0.0; 3], Z, X, 1.0, 1.0, doc);
    let b = cyl([-2.0, 0.0, 0.5], X, Z, 0.5, 4.0, doc);
    let (_, f) = ff(&a, &b);
    let mut total = 0.0;
    for s in &f.sections {
        let n = 256;
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let at = |k: usize| {
            s.curve
                .point(s.t.min() + s.t.length() * k as f64 / n as f64)
        };
        let wall = (fmath::hypot(at(n / 2).x, at(n / 2).y) - 1.0).abs() < 1e-5;
        for k in 0..=n {
            let p = at(k);
            assert!((fmath::hypot(p.y, p.z - 0.5) - 0.5).abs() < 1e-5, "{p:?}");
            if wall {
                assert!((fmath::hypot(p.x, p.y) - 1.0).abs() < 1e-5, "{p:?}");
            } else {
                let cap = p.z.abs().min((p.z - 1.0).abs());
                assert!(p.y.abs() < 1e-9 && cap < 1e-9 && p.x.abs() <= 1.0, "{p:?}");
            }
        }
        if wall {
            total += length(s);
        }
    }
    // One loop: y = cos(u) / 2, z = (1 + sin(u)) / 2, x = sqrt(1 - y^2).
    let n = 1 << 16;
    let at = |k: usize| {
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let u = TAU * k as f64 / n as f64;
        let (y, z) = (0.5 * fmath::cos(u), 0.5 + 0.5 * fmath::sin(u));
        pt([(1.0 - y * y).sqrt(), y, z])
    };
    let one: f64 = (0..n).map(|k| at(k).distance(at(k + 1))).sum();
    assert!((total - 2.0 * one).abs() < 1e-4, "{total} vs {}", 2.0 * one);
}

#[test]
fn face_face_is_deterministic_and_mirrors_under_a_swap() {
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let once = |a: &Brep, b: &Brep| {
        let mut budget = Budget::unlimited();
        let ops = Operands { a, b };
        let mut i = interfere(ops, &mut budget, &Stop::new()).unwrap();
        let f = face_face(ops, &mut i, &mut budget, &Stop::new()).unwrap();
        (i, f, budget.used())
    };
    let (i1, f1, w1) = once(&a, &b);
    let (i2, f2, w2) = once(&a, &b);
    assert_eq!((&i1, &f1, w1), (&i2, &f2, w2));
    // Swapped, the same curves (the cuts compare positions, not ids or sides).
    let (j, g, _) = once(&b, &a);
    assert_eq!(cuts(&i1, &f1), cuts(&j, &g));
    for (s, t) in f1.sections.iter().zip(&g.sections) {
        assert_eq!(s.faces, [t.faces[1], t.faces[0]]);
    }
}

#[test]
fn a_plane_tangent_to_a_sphere_touches_it_at_one_point() {
    // The unit sphere against [-2, 2] x [1, 2] x [-2, 2]: the face y = 1 touches it at
    // (0, 1, 0), inside both faces and away from every edge, so no merged point is there.
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([-2.0, 1.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (_, f) = ff(&a, &b);
    assert!(f.sections.is_empty(), "{:?}", f.sections);
    assert_eq!(f.touches.len(), 1);
    let t = f.touches[0];
    assert!(t.at.distance(pt([0.0, 1.0, 0.0])) < 1e-9);
    assert_eq!(t.point, None);
}

/// `MR1e`: a circle along a circular boundary edge is a touch by certificate. The rim
/// `r 2` about `z` at height 5 lies on a cap's quarter arc of the same circle written in
/// another frame (turned a third of a turn, normal reversed): the quarter of the rim over
/// the arc is on it, the half that runs past it is not, and a rim `1e-6` wider is not on a
/// cap within `1e-7` but is within `1e-5`.
#[test]
fn circle_on_arc_is_certified_by_its_gap_and_angles() {
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    use crate::faceface::circle_on_arc;

    let at = |z: f64, x: Vec3| Frame::new(pt([0.0, 0.0, 5.0]), Vec3::new(0.0, 0.0, z), x).unwrap();
    let circle = |f, r| Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let rim = circle(at(1.0, Vec3::new(1.0, 0.0, 0.0)), 2.0);
    // The cap's frame: `x` at 120 degrees, `z` down, so its angle `u` is the rim's `120 - u`.
    let (c, s) = (fmath::cos(TAU / 3.0), fmath::sin(TAU / 3.0));
    let cap = circle(at(-1.0, Vec3::new(c, s, 0.0)), 2.0);
    // The cap's arc over `u` in [0, pi/2] is the rim's [30, 120] degrees.
    let arc = Extent1d::new(0.0, PI / 2.0).unwrap();
    let q = |a: f64, b: f64| Extent1d::new(a.to_radians(), b.to_radians()).unwrap();
    assert!(circle_on_arc(&rim, q(30.0, 120.0), &cap, arc, 1e-7));
    assert!(circle_on_arc(&rim, q(40.0, 100.0), &cap, arc, 1e-7));
    assert!(!circle_on_arc(&rim, q(30.0, 210.0), &cap, arc, 1e-7));
    assert!(!circle_on_arc(&rim, q(0.0, 90.0), &cap, arc, 1e-7));
    // A period on, the same piece.
    assert!(circle_on_arc(&rim, q(390.0, 480.0), &cap, arc, 1e-7));
    let whole = Extent1d::new(0.0, TAU).unwrap();
    let wide = circle(at(1.0, Vec3::new(1.0, 0.0, 0.0)), 2.0 + 1e-6);
    assert!(circle_on_arc(&rim, q(0.0, 360.0), &cap, whole, 1e-7));
    assert!(!circle_on_arc(&wide, q(0.0, 360.0), &cap, whole, 1e-7));
    assert!(circle_on_arc(&wide, q(0.0, 360.0), &cap, whole, 1e-5));
}

/// `PF872`: a traced curve whose ends are one place within the bar is a loop only if it leaves
/// that place. A round loop larger than the bar stays one, one whose ends alone are at the
/// point too; a speck is the merged point's only where its whole length is within reach.
#[test]
fn a_speck_is_not_a_loop() {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::faceface::{Speck, speck};
    use crate::points::Point;

    const TOL: f64 = 5e-6;
    const REACH: f64 = 1e-5;
    // A closed cubic: from the origin out to 3/4 of `size` and back (`size` the control
    // points' height), with `open` between its ends.
    let hook = |size: f64, open: f64| {
        let c = [
            [0.0; 3],
            [0.0, size, 0.0],
            [open, size, 0.0],
            [open, 0.0, 0.0],
        ];
        let knots = [[0.0; 4], [1.0; 4]].concat();
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, c.to_vec(), None).unwrap()))
    };
    let span = Extent1d::new(0.0, 1.0).unwrap();
    let at = |x: f64| Point {
        at: pt([x, 0.0, 0.0]),
        anchor: None,
        gap: 0.0,
        on: Default::default(),
        tangent: false,
    };
    let is = |c: &Curve, closed, p: &[Point]| speck(c, &span, closed, TOL, REACH, p);
    for size in [4.0 * TOL, 1.0] {
        assert_eq!(
            is(&hook(size, 0.0), true, &[at(0.0)]),
            Speck::Not,
            "{size:e}"
        );
    }
    let small = hook(1e-11, 2.5e-11);
    assert_eq!(is(&small, true, &[at(1.0), at(0.0)]), Speck::AtPoint);
    assert_eq!(is(&small, true, &[at(0.99 * REACH)]), Speck::AtPoint);
    assert_eq!(is(&small, true, &[at(1.01 * REACH)]), Speck::Loose);
    assert_eq!(is(&small, true, &[]), Speck::Loose);
    // An open curve is not asked.
    assert_eq!(is(&small, false, &[at(0.0)]), Speck::Not);
    // Both ends within reach of the point, the middle not.
    let tall = hook(TOL, 0.0);
    assert_eq!(is(&tall, true, &[at(0.99 * REACH)]), Speck::Loose);
}

/// `PF745`: an open end of a span beside a boundary edge, at the distance `READ` stage 2 read
/// the span at. The face is the plane `z = 0` over `y >= 0`, its edge the `x` axis, and the
/// piece a line along the edge, 10 long, that leaves both. Its end is accepted just under,
/// at and just over `READ` (the window's outer bound), at either end and in either direction.
/// It is not where the piece leaves the edge onto the face, where it leaves the edge before
/// the face, or where no place beside the end is within `READ` of the edge.
#[test]
fn an_open_end_beside_an_edge_is_judged_at_the_distance_it_was_read_at() {
    use core::convert::Infallible;

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;

    use crate::faceface::ends_beside;

    const READ: f64 = 1.45e-5;
    const ONE: f64 = 1e-5;
    // The piece from `(0, 0, 0)` to `(10, y, z)`, its far end the open one.
    let judged = |y: f64, z: f64| -> bool {
        let far = pt([10.0, y, z]);
        let answers = [false, true].map(|turned| {
            let (a, b) = if turned {
                (far, pt([0.0; 3]))
            } else {
                (pt([0.0; 3]), far)
            };
            let curve = Curve::Line(Line::new(a, b - a).unwrap());
            let t = Extent1d::new(0.0, 1.0).unwrap();
            let end = if turned { t.min() } else { t.max() };
            let face = |t: f64, _: &mut Budget| Ok::<_, Infallible>(curve.point(t).z.abs() <= READ);
            let edge = |t: f64, _: &mut Budget| {
                let p = curve.point(t);
                Ok(fmath::hypot(p.y, p.z) <= READ)
            };
            let mut budget = Budget::unlimited();
            ends_beside(&curve, t, end, ONE, &mut budget, edge, face).unwrap()
        });
        assert_eq!(
            answers[0], answers[1],
            "y {y:e} z {z:e}: one answer both ways"
        );
        answers[0]
    };
    for z in [0.5 * READ, READ - 4e-13, READ, READ + 4e-13] {
        assert!(judged(0.0, z), "z {z:e}");
        assert!(judged(0.0, -z), "z {:e}", -z);
    }
    // Off the edge and still on the face: the piece goes on over it.
    assert!(!judged(READ + 4e-13, 0.0));
    assert!(!judged(1.1 * READ, 0.5 * READ));
    // Off the edge at 0.95 of the way, off the face at 0.99: two places 0.4 apart.
    let z = READ / 0.99;
    let y = ((READ / 0.95) * (READ / 0.95) - z * z).sqrt();
    assert!(!judged(y, z));
    // Past `READ` from the edge at the last sample too: not an end beside it.
    assert!(!judged(0.0, 1.2 * READ));
}

/// `PF740`: only the piece is bounded, the whole of it. Two circles of radius 0.07 in one
/// plane, their centres 0.139985 apart, part by 0.14 on their far sides and lie within 1e-5 of
/// each other for a few degrees about the centre line. The farthest point of a piece is read
/// against the distance to the other circle in closed form.
#[test]
fn circle_on_arc_bounds_the_piece_and_not_the_circle() {
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    use crate::faceface::circle_on_arc;

    let (r, reach) = (0.07, 1e-5);
    let circle = |o: Vec3, z: Vec3, x: Vec3, r: f64| {
        Circle::new(
            Frame::new(pt([o.x, o.y, o.z]), z, x).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    };
    let (ex, ey, ez) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let piece = |from: f64, to: f64| Extent1d::new(from, to).unwrap();
    let whole = piece(0.0, TAU);

    // `a` about the origin, `b` beyond its x side; `a`'s angle `s` is `pi - s` on `b`.
    let c = 2.0 * r - reach / 2.0;
    let a = circle(ez * 0.0, ez, ex, r);
    let b = circle(ex * c, ez, ex, r);
    let off = |s: f64| (fmath::hypot(c - r * fmath::cos(s), r * fmath::sin(s)) - r).abs();
    // The angle where `a` leaves the reach, by bisection of the closed form.
    let (mut lo, mut hi) = (0.005_f64, 0.1_f64);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if off(m) <= reach { lo = m } else { hi = m }
    }
    assert!(lo > 0.012 && off(0.0) <= reach);
    for (w, on) in [(lo * (1.0 - 1e-6), true), (lo * (1.0 + 1e-6), false)] {
        assert_eq!(circle_on_arc(&a, piece(-w, 0.002), &b, whole, reach), on);
        assert_eq!(circle_on_arc(&a, piece(-0.002, w), &b, whole, reach), on);
    }
    assert!(!circle_on_arc(&a, whole, &b, whole, reach));

    // Past the arc's end: the arc of `b` stops at the piece's middle, or covers it.
    let on_b = |from: f64, to: f64| piece(PI - to, PI - from);
    assert!(circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(-0.011, 0.011),
        reach
    ));
    assert!(!circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(-0.011, 0.0),
        reach
    ));
    assert!(!circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(0.0, 0.011),
        reach
    ));

    // Leaving the arc inside its span: a flatter arc through two points of `b` a radian apart
    // is on it at both ends and 0.0086 off it between them.
    let (h, flat) = (r * fmath::sin(0.5), 0.5);
    let w = fmath::asin(h / flat);
    let bow = circle(
        ex * (r * fmath::cos(0.5) - flat * fmath::cos(w)),
        ez,
        ex,
        flat,
    );
    assert!(circle_on_arc(&bow, piece(w - 1e-6, w), &a, whole, reach));
    assert!(circle_on_arc(&bow, piece(-w, 1e-6 - w), &a, whole, reach));
    assert!(!circle_on_arc(&bow, piece(-w, w), &a, whole, reach));

    // The same with the planes square to each other, touching at (r, 0, 0): `a`'s height off
    // the other's plane is what parts them.
    let up = circle(ez * 0.0, ey, ex, r);
    assert!(circle_on_arc(&a, piece(-1.4e-4, 1.4e-4), &up, whole, reach));
    assert!(!circle_on_arc(
        &a,
        piece(-1.5e-4, 1.5e-4),
        &up,
        whole,
        reach
    ));

    // A long piece: 350 degrees of the circle itself is on its own 350 degrees, not on 340.
    let long = piece(0.0, 350.0_f64.to_radians());
    assert!(circle_on_arc(&a, long, &a, long, reach));
    assert!(!circle_on_arc(
        &a,
        long,
        &a,
        piece(0.0, 340.0_f64.to_radians()),
        reach
    ));
}
