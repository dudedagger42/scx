// Written for solidcorex. Apache-2.0.
//! The cost of a long NURBS face (the pin's #2091, `a_long_face_costs_linearly_in_its_knot_spans`
//! and `a_dense_grid_face_costs_few_evaluations_per_cell`): a block's top face replaced by a
//! degree-2 NURBS surface with the same boundary and a bump over `n` simple knot spans in `u`,
//! its volume the block's plus the bump's closed form at every `n`, and the work the
//! integration is charged (`Budget::used`, one unit per piece evaluation) growing in step with
//! `n`: the cost of one more span does not itself grow with the spans already there.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceSide};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};

/// The bump's height.
const H: f64 = 0.4;

/// Clamped degree-2 knots on `[0, 1]` with `n` equal spans.
fn knots(n: usize) -> Vec<f64> {
    let mut k = vec![0.0; 3];
    k.extend((1..n).map(|i| i as f64 / n as f64));
    k.extend([1.0; 3]);
    k
}

/// A bump coefficient per basis function: zero at both ends (the boundary stays the
/// block's), varying between.
fn coefficients(count: usize, phase: f64) -> Vec<f64> {
    (0..count)
        .map(|i| {
            if i == 0 || i + 1 == count {
                0.0
            } else {
                0.6 + 0.4 * scx_num::fmath::sin(1.7 * i as f64 + phase)
            }
        })
        .collect()
}

/// The degree-2 Greville abscissae and basis integrals of `knots` over `[lo, hi]`.
fn greville(knots: &[f64], lo: f64, hi: f64) -> (Vec<f64>, Vec<f64>) {
    let s = |t: f64| lo + t * (hi - lo);
    let n = knots.len() - 3;
    let xi = (0..n)
        .map(|i| s(0.5 * (knots[i + 1] + knots[i + 2])))
        .collect();
    let int = (0..n)
        .map(|i| (knots[i + 3] - knots[i]) * (hi - lo) / 3.0)
        .collect();
    (xi, int)
}

/// The seed-0 block with its top bumped over `nu` spans in `u` and `nv` in `v`, and the volume
/// the bump adds.
fn long_top([nu, nv]: [usize; 2]) -> (Brep, f64) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let outward = top.shell(FaceSide::Back).region().is_solid();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let normal = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap();
    let nrm: Vec3 = normal.into();
    let (ku, kv) = (knots(nu), knots(nv));
    let (cu, cv) = (coefficients(nu + 2, 0.0), coefficients(nv + 2, 0.5));
    let (xu, iu) = greville(&ku, uv.x_min(), uv.x_max());
    let (xv, iv) = greville(&kv, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + nrm * (H * cu[i] * cv[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&ku, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&kv, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    let added: f64 = H
        * iu.iter().zip(&cu).map(|(a, c)| a * c).sum::<f64>()
        * iv.iter().zip(&cv).map(|(a, c)| a * c).sum::<f64>();
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let sign = if outward { 1.0 } else { -1.0 };
    (b, sign * added)
}

fn measured(n: [usize; 2]) -> (f64, f64, u64) {
    let (b, added) = long_top(n);
    let mut budget = Budget::unlimited();
    let v = volume(
        &b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    (v.value, 1.0 + added, budget.used())
}

#[test]
fn a_long_faces_volume_holds_and_its_cost_grows_with_its_spans() {
    // Long in `u`; and long in `v`, where each face of these is taken in bands.
    for (in_v, sizes) in [(false, [4, 16, 64]), (true, [16, 64, 256])] {
        let long = |n| if in_v { [4, n] } else { [n, 4] };
        let mut rows = Vec::new();
        for n in sizes {
            let (got, want, used) = measured(long(n));
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{:?} spans: {got} against {want}",
                long(n)
            );
            rows.push((n, used));
        }
        let slope =
            |a: (usize, u64), b: (usize, u64)| (b.1 as f64 - a.1 as f64) / (b.0 - a.0) as f64;
        let (s1, s2) = (slope(rows[0], rows[1]), slope(rows[1], rows[2]));
        assert!(
            s2 <= 1.25 * s1,
            "a span costs {s1} between the first two of {rows:?} and {s2} after: not linear"
        );
    }
}

/// A body of thousands of faces (a modelled thread is like that; the pin's
/// `measure_of_a_body_with_many_faces` took 13 s on a per-face recomputation of the body's
/// size): a prism over a regular `n`-gon holds its closed-form volume and area, and the work
/// charged per face is the same at 250 faces as at 1000.
#[test]
fn a_body_of_many_faces_costs_the_same_per_face() {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made::{Span, extrude};
    let doc = Document::default();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let mut per_face = Vec::new();
    for n in [250_usize, 1000] {
        let pts: Vec<Point2> = (0..n)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / n as f64;
                Point2::new(20.0 * scx_num::fmath::cos(a), 20.0 * scx_num::fmath::sin(a))
            })
            .collect();
        let outer: Vec<Segment> = (0..n)
            .map(|i| Segment::line(pts[i], pts[(i + 1) % n]))
            .collect();
        let region = Region::new(outer, vec![], doc.resolution()).unwrap();
        let body = extrude(
            &region,
            &frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            &doc,
        )
        .unwrap()
        .body;
        // The regular n-gon: area n/2 r^2 sin(2 pi / n), side 2 r sin(pi / n).
        let nf = n as f64;
        let poly = nf / 2.0 * 400.0 * scx_num::fmath::sin(std::f64::consts::TAU / nf);
        let side = 2.0 * 20.0 * scx_num::fmath::sin(std::f64::consts::PI / nf);
        let acc = RelAccuracy::new(1e-10).unwrap();
        let mut budget = Budget::unlimited();
        let v = volume(&body, acc, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap();
        assert!(
            (v.value - 10.0 * poly).abs() <= 1e-9 * 10.0 * poly,
            "{n}: {v:?}"
        );
        let a = area(
            &body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let want = 2.0 * poly + nf * side * 10.0;
        assert!(
            (a.value - want).abs() <= 1e-9 * want,
            "{n}: {a:?} against {want}"
        );
        per_face.push(budget.used() as f64 / (nf + 2.0));
    }
    assert!(
        per_face[1] <= 1.1 * per_face[0],
        "work per face {per_face:?}: the cost per face grew with the faces"
    );
}
