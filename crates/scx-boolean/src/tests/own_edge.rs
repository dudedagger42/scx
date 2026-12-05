// Written for solidcorex. Apache-2.0.
//! PF693: an edge that is a boundary edge of the face it meets lies on that face, answered from
//! the two curves alone. The edge is the traced curve of two crossed cylinders of unlike radii,
//! as two halves of one cut each carry it.

use std::sync::Arc;

use scx_brep::{Document, EdgeShape};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::face_face::{X, Z, cyl};
use super::whole::{SUBTRACT, op};
use crate::contact::{Parts, own_edge};

const REACH: f64 = 1e-5;

/// `c` with control point `i` moved by `by` along x, and every knot shifted by `shift`.
fn changed(c: &NurbsCurve<3>, i: usize, by: f64, shift: f64) -> Curve {
    let mut points = c.points().to_vec();
    points[i][0] += by;
    let knots = c.knots().iter().map(|k| k + shift).collect();
    let knots = KnotVector::new(c.degree(), knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, c.weights().map(<[f64]>::to_vec)).unwrap(),
    ))
}

#[test]
fn an_edge_that_is_a_boundary_edge_of_the_face_lies_on_it_whole() {
    let doc = Document::default();
    let a = cyl([0.0, 0.0, -20.0], Z, X, 10.0, 40.0, doc);
    let b = cyl([-20.0, 0.0, 0.0], X, Z, 6.0, 40.0, doc);
    let body = op(&a, &b, SUBTRACT, doc).unwrap().body;
    let (edge, k, interval) = body
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(k),
                interval,
            } => Some((e, k, *interval)),
            _ => None,
        })
        .expect("a traced edge");
    let uses: Vec<_> = body
        .faces()
        .filter(|f| f.uses().any(|u| u.edge().id() == edge.id()))
        .map(scx_brep::Face::id)
        .collect();
    let parts = Parts::of(body.face(uses[0]).unwrap());
    let own = |c: &Curve, t: Extent1d| own_edge(&body, &parts, c, &t, REACH);
    let same = Curve::Nurbs(Arc::clone(k));
    assert_eq!(own(&same, interval), Some(interval));

    // Another cut's trace: a net and a parameter a rounding away.
    let [lo, hi] = [interval.min(), interval.max()];
    let near = changed(k, 1, 1e-12, 0.0);
    assert_eq!(own(&near, interval), Some(interval));
    let slack = (hi - lo) * 1e-13;
    let within = own(&same, Extent1d::new(lo + slack, hi).unwrap());
    assert_eq!(within, Extent1d::new(lo + slack, hi));

    // A net off by more than the reach in one point is another curve, and so is the same net
    // at parameters that run elsewhere.
    assert_eq!(
        own(&changed(k, k.points().len() / 2, 1e-3, 0.0), interval),
        None
    );
    let half = (hi - lo) / 2.0;
    assert_eq!(
        own(
            &changed(k, 1, 0.0, half),
            Extent1d::new(lo + half, hi + half).unwrap()
        ),
        None
    );

    // A face that edge does not bound has no such edge.
    let other = body.faces().find(|f| !uses.contains(&f.id())).unwrap();
    assert_eq!(
        own_edge(&body, &Parts::of(other), &same, &interval, REACH),
        None
    );
}
