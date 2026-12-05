// Written for solidcorex. Apache-2.0.
//! Sections that run straight through a crossing node (row `PF772`).
//!
//! The general intersector ends its arcs at a node where two branches cross (73 §4.6). An edge
//! there may run on through the node: the corner between two walls of a loft from a circle to a
//! rectangle, whose offsets touch at the circle's end, is met by a second branch close beside
//! that end. The two arcs that leave the node along opposite directions are one curve, so they
//! are joined.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_ssi::analytic::IntersectionCurve;
use scx_ssi::general::{End, Ends, Node};

/// The cosine two directions out of a node are opposite at: they are the two ways along one
/// null direction of the node's form, equal to rounding.
const OPPOSITE: f64 = -1.0 + 1.0e-9;

/// `arcs` with each pair that runs straight through a crossing node joined, and the joined
/// curves. A pair that the join would close on itself is left as it is: it has two ways round.
pub(super) fn through(
    mut arcs: Vec<(IntersectionCurve, Ends)>,
    nodes: &[Node],
) -> (Vec<IntersectionCurve>, Vec<Arc<NurbsCurve<3>>>) {
    let mut joined: Vec<Arc<NurbsCurve<3>>> = Vec::new();
    for (n, _) in nodes.iter().enumerate().filter(|(_, n)| n.kind.meets()) {
        while let Some((i, j, one)) = pair(&arcs, End::Node(n)) {
            // `j > i`, so `i` stays in place.
            let (b, _) = arcs.remove(j);
            let (a, _) = arcs.remove(i);
            let (curve, ends) = one;
            joined.retain(|c| ![&a, &b].iter().any(|p| is(&p.curve, c)));
            joined.push(Arc::clone(&curve));
            arcs.insert(
                i,
                (
                    IntersectionCurve {
                        span: curve.domain(),
                        curve: Curve::Nurbs(curve),
                        contact: a.contact,
                        near: Length::ZERO,
                    },
                    ends,
                ),
            );
        }
    }
    (arcs.into_iter().map(|(c, _)| c).collect(), joined)
}

/// Whether `c` is the curve `n`, by its place in memory.
pub(super) fn is(c: &Curve, n: &Arc<NurbsCurve<3>>) -> bool {
    matches!(c, Curve::Nurbs(m) if Arc::ptr_eq(m, n))
}

/// The first two arcs that leave the node `at` along opposite directions, and the one curve
/// they are, with its ends.
#[allow(clippy::type_complexity)]
fn pair(
    arcs: &[(IntersectionCurve, Ends)],
    at: End,
) -> Option<(usize, usize, (Arc<NurbsCurve<3>>, Ends))> {
    // Each arc with one end at the node, run into it, with where it comes from.
    let into: Vec<(usize, IntersectionCurve, Arc<NurbsCurve<3>>, End)> = arcs
        .iter()
        .enumerate()
        .filter_map(|(i, (c, ends))| {
            let Ends::Open { start, end } = *ends else {
                return None;
            };
            let (curve, from) = match (start == at, end == at) {
                (false, true) => (c.curve.clone(), start),
                (true, false) => (c.curve.reversed(), end),
                _ => return None,
            };
            let Curve::Nurbs(n) = &curve else { return None };
            let n = Arc::clone(n);
            Some((i, c.clone(), n, from))
        })
        .collect();
    for (k, (i, a, ca, from)) in into.iter().enumerate() {
        for (j, b, cb, to) in into.iter().skip(k + 1) {
            let same_node = matches!((from, to), (End::Node(x), End::Node(y)) if x == y);
            if same_node || a.contact != b.contact {
                continue;
            }
            let way = |c: &Arc<NurbsCurve<3>>| {
                Curve::Nurbs(Arc::clone(c))
                    .jet::<1>(c.domain().max(), Approach::Below)
                    .d[0]
                    .normalized()
                    .map(Vec3::from)
            };
            let (Some(da), Some(db)) = (way(ca), way(cb)) else {
                continue;
            };
            if da.dot(db) > OPPOSITE {
                continue;
            }
            // Both end at the node's own point.
            let Curve::Nurbs(out) = Curve::Nurbs(Arc::clone(cb)).reversed() else {
                continue;
            };
            let Ok(one) = ca.joined(&out, 0.0) else {
                continue;
            };
            let ends = Ends::Open {
                start: *from,
                end: *to,
            };
            return Some((*i, *j, (Arc::new(one), ends)));
        }
    }
    None
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_ssi::analytic::Contact;
    use scx_ssi::general::{NodeKind, Rim};

    use super::*;

    fn arc(p: [f64; 3], q: [f64; 3], start: End, end: End) -> (IntersectionCurve, Ends) {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = Arc::new(NurbsCurve::new(knots, vec![p, q], None).unwrap());
        let c = IntersectionCurve {
            span: n.domain(),
            curve: Curve::Nurbs(n),
            contact: Contact::Transversal,
            near: Length::ZERO,
        };
        (c, Ends::Open { start, end })
    }

    fn node(kind: NodeKind) -> Node {
        Node {
            point: Point3::ORIGIN,
            uv: [Point2::new(0.0, 0.0); 2],
            kind,
        }
    }

    /// Four arcs at a crossing, two into it and two out of it, are the two lines through it,
    /// whichever way each arc runs. At a pole or seam they stay arcs.
    #[test]
    fn arcs_straight_through_a_crossing_are_one_curve() {
        let o = [0.0; 3];
        let (rim, at) = (End::Rim(Rim::A), End::Node(0));
        let arcs = || {
            vec![
                arc([-1.0, 0.0, 0.0], o, rim, at),
                arc(o, [0.0, 2.0, 0.0], at, rim),
                arc([1.0, 0.0, 0.0], o, rim, at),
                arc(o, [0.0, -2.0, 0.0], at, rim),
            ]
        };
        let (got, joined) = through(arcs(), &[node(NodeKind::Crossing)]);
        assert_eq!((got.len(), joined.len()), (2, 2));
        for (c, half) in got.iter().zip([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]]) {
            let [x, y, z] = half;
            let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
            let [a, b] = ends;
            assert!((a - Point3::ORIGIN + (b - Point3::ORIGIN)).length() < 1e-15);
            assert!(
                a.distance(Point3::new(x, y, z))
                    .min(b.distance(Point3::new(x, y, z)))
                    < 1e-15
            );
            assert!(c.curve.point(c.span.mid()).distance(Point3::ORIGIN) < 1e-15);
            assert!(joined.iter().any(|n| is(&c.curve, n)));
        }
        let (got, joined) = through(arcs(), &[node(NodeKind::Pole)]);
        assert_eq!((got.len(), joined.len()), (4, 0));
    }

    /// Two arcs between the same two crossings have two ways round: they are left apart.
    #[test]
    fn arcs_that_would_close_are_left() {
        let (a, b) = ([0.0; 3], [1.0, 0.0, 0.0]);
        let (na, nb) = (End::Node(0), End::Node(1));
        let nodes = [node(NodeKind::Crossing), node(NodeKind::Crossing)];
        let back = arc(a, [-1.0, 0.0, 0.0], na, nb);
        let (got, joined) = through(vec![arc(a, b, na, nb), back], &nodes);
        assert_eq!((got.len(), joined.len()), (2, 0));
    }
}
