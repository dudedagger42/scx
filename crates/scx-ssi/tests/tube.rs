// Written for solidcorex. Apache-2.0.
//! Row `BL15s` (research 80): a ring torus and a cylinder on parallel axes, against the
//! closed form `w = +- sqrt(r^2 - (rho(t) - R)^2)`: every branch's points lie within its
//! claim of both surfaces, every closed-form point inside the extents lies within the branch's claim, a
//! tangent node splits the branches, a single touch is a touch, and the coaxial tangent
//! circle stays the closed forms' circle.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::TAU;

use common::{Side, cylinder, frame, p, torus, v, world};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::general::{End, Ends, NodeKind, Traced};
use scx_ssi::{Answer, intersect};

const TOL: f64 = 1e-6;
const BIG: f64 = 10.0;
const SMALL: f64 = 2.0;
/// The resolution of the node case: at `1e-6` the node's place, `sqrt` of the rounding of
/// the torus's equation, is past a quarter of the bar (80 BL15s as built, Open).
const NODE_TOL: f64 = 1e-4;

fn root(p: &mut [usize], mut i: usize) -> usize {
    while p[i] != i {
        i = p[i];
    }
    i
}

/// The closed curves the branches make, joined where their ends meet (at a seam node, or on
/// a rim along a periodic seam); every node is a seam's.
fn curves(t: &Traced) -> usize {
    assert!(
        t.nodes.iter().all(|n| n.kind == NodeKind::Seam),
        "{:?}",
        t.nodes
    );
    let mut ends: Vec<Point3> = Vec::new();
    let mut parent: Vec<usize> = Vec::new();
    let mut closed = 0;
    for br in &t.branches {
        if br.ends == Ends::Closed {
            closed += 1;
            continue;
        }
        let pts = br.curve.points();
        let (f, l) = (pts.first().unwrap(), pts.last().unwrap());
        let mut ix = [0, 0];
        for (k, q) in [p(f[0], f[1], f[2]), p(l[0], l[1], l[2])]
            .into_iter()
            .enumerate()
        {
            ix[k] = ends
                .iter()
                .position(|e| (*e - q).length() <= 1e-6)
                .unwrap_or_else(|| {
                    ends.push(q);
                    parent.push(parent.len());
                    ends.len() - 1
                });
        }
        let (ra, rb) = (root(&mut parent, ix[0]), root(&mut parent, ix[1]));
        parent[ra] = rb;
    }
    let roots = (0..ends.len())
        .filter(|&i| root(&mut parent, i) == i)
        .count();
    closed + roots
}

fn ask(a: &Side, b: &Side, tol: f64) -> Answer {
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
        res.approx(),
        &mut Budget::new(2_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn ring() -> Side {
    torus(world(), BIG, SMALL, Sense::Forward, [0.0, TAU], [0.0, TAU])
}

/// A cylinder parallel to the torus's axis, its axis through `(cx, cy)`, from `z = -5` to 5.
fn post(cx: f64, cy: f64, rk: f64, sense: Sense) -> Side {
    let f = frame(p(cx, cy, -5.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let w = if sense == Sense::Forward {
        [0.0, 10.0]
    } else {
        [-10.0, 0.0]
    };
    cylinder(f, rk, sense, [0.0, TAU], w)
}

fn on_torus(q: Point3) -> f64 {
    (hypot(hypot(q.x, q.y) - BIG, q.z) - SMALL).abs()
}

/// The closed form's points of the cylinder through `(cx, cy)`, radius `rk`.
fn truth(cx: f64, cy: f64, rk: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    for i in 0..720 {
        let t = TAU * f64::from(i) / 720.0;
        let (x, y) = (cx + rk * cos(t), cy + rk * sin(t));
        let rho = hypot(x, y);
        let q = SMALL * SMALL - (rho - BIG) * (rho - BIG);
        if q >= 0.0 {
            out.push(p(x, y, q.sqrt()));
            out.push(p(x, y, -q.sqrt()));
        }
    }
    out
}

fn seg_dist(q: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let l = d.dot(d);
    let s = if l == 0.0 {
        0.0
    } else {
        ((q - a).dot(d) / l).clamp(0.0, 1.0)
    };
    (a + d * s - q).length()
}

/// Checks the answer's branches against the closed form and hands back the traced answer.
fn check(name: &str, a: &Side, b: &Side, cx: f64, cy: f64, rk: f64, tol: f64) -> Traced {
    let ans = ask(a, b, tol);
    let again = ask(a, b, tol);
    assert_eq!(
        format!("{ans:?}"),
        format!("{again:?}"),
        "{name}: not deterministic"
    );
    let Answer::Traced(t) = ans else {
        panic!("{name}: {ans:?}")
    };
    let polys: Vec<(Vec<Point3>, f64)> = t
        .branches
        .iter()
        .map(|br| {
            let claim = br.certificate.curve.to_surfaces().mm();
            assert!(claim <= tol, "{name}: claim {claim}");
            // The curve itself, 128 points a span (a cubic's control points are no
            // points of it).
            let mut ks = br.curve.knots().to_vec();
            ks.dedup();
            let mut pts: Vec<Point3> = Vec::new();
            for w in ks.windows(2) {
                for i in 0..128 {
                    let t = w[0] + (w[1] - w[0]) * f64::from(i) / 128.0;
                    let q = br.curve.point(t, scx_nurbs::Approach::Above).unwrap();
                    pts.push(p(q[0], q[1], q[2]));
                }
            }
            if let Some(&t) = ks.last() {
                let q = br.curve.point(t, scx_nurbs::Approach::Below).unwrap();
                pts.push(p(q[0], q[1], q[2]));
            }
            for q in &pts {
                assert!(
                    on_torus(*q) <= claim.max(1e-9),
                    "{name}: off the torus {}",
                    on_torus(*q)
                );
                let ck = (hypot(q.x - cx, q.y - cy) - rk).abs();
                assert!(ck <= claim.max(1e-9), "{name}: off the cylinder {ck}");
            }
            (pts, claim)
        })
        .collect();
    for q in truth(cx, cy, rk) {
        let near = polys
            .iter()
            .map(|(pts, claim)| {
                pts.windows(2)
                    .map(|w| seg_dist(q, w[0], w[1]))
                    .fold(f64::INFINITY, f64::min)
                    - claim
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= 1e-9,
            "{name}: truth point {q:?} {near} past every claim"
        );
    }
    t
}

/// Inside the annulus all round: two closed loops, above and below the torus's plane. With no
/// tangency the general method answers (80 BL15s-perf as built), checked against the closed
/// form all the same.
#[test]
fn generic_crossing_two_loops() {
    let (a, b) = (ring(), post(0.0, 10.0, 1.0, Sense::Forward));
    let t = check("loops", &a, &b, 0.0, 10.0, 1.0, TOL);
    assert_eq!(curves(&t), 2);
    assert!(t.touches.is_empty());
    // swapped operands answer the same curves
    let Answer::Traced(s) = ask(&b, &a, TOL) else {
        panic!("swapped")
    };
    assert_eq!(curves(&s), 2);
}

/// Crossing the outer equator: one loop through both turning points.
#[test]
fn generic_crossing_one_loop() {
    let (a, b) = (ring(), post(8.0, 8.0, 1.5, Sense::Reversed));
    let t = check("arc", &a, &b, 8.0, 8.0, 1.5, TOL);
    assert_eq!(curves(&t), 1);
}

/// Tangent to the inner equator from the annulus: a node splits the curve into two branches,
/// each from the node back to it.
#[test]
fn tangent_node_splits() {
    let (a, b) = (ring(), post(0.0, 9.0, 1.0, Sense::Forward));
    let t = check("node", &a, &b, 0.0, 9.0, 1.0, NODE_TOL);
    let crossing: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| t.nodes[i].kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossing.len(), 1, "{:?}", t.nodes);
    let k = crossing[0];
    let n = &t.nodes[k];
    assert!(
        (n.point - p(0.0, 8.0, 0.0)).length() <= 1e-12,
        "{:?}",
        n.point
    );
    // four branch ends meet at the node (two curves cross there); the rest are seams'
    let mut at_node = 0;
    for br in &t.branches {
        let Ends::Open { start, end } = br.ends else {
            panic!("a closed branch through the node")
        };
        for e in [start, end] {
            match e {
                End::Node(i) if i == k => at_node += 1,
                End::Node(i) => assert_eq!(t.nodes[i].kind, NodeKind::Seam),
                other @ End::Rim(_) => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(at_node, 4);
}

/// Outside the torus, touching the outer equator: one touch, no curve.
#[test]
fn single_tangent_point() {
    let (a, b) = (ring(), post(13.0, 0.0, 1.0, Sense::Forward));
    let Answer::Traced(t) = ask(&a, &b, TOL) else {
        panic!("touch")
    };
    assert!(t.branches.is_empty());
    assert_eq!(t.touches.len(), 1);
    assert!((t.touches[0].point - p(12.0, 0.0, 0.0)).length() <= 1e-12);
}

/// Coaxial, on the inner equator: tangent along the whole circle, which is one closed-form
/// circle, never a cloud of nodes.
#[test]
fn tangent_along_a_circle() {
    let (a, b) = (ring(), post(0.0, 0.0, BIG - SMALL, Sense::Forward));
    match ask(&a, &b, TOL) {
        Answer::Closed(_) => {}
        other @ Answer::Traced(_) => panic!("coaxial: {other:?}"),
    }
}
