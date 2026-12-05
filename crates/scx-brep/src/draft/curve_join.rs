// Written for solidcorex. Apache-2.0.
//! The one curve two edges on different curves become when the vertex between them goes
//! ([`Draft::join_curves_at`](super::Draft::join_curves_at)): the pin's
//! `DeleteTopologicalVertex` (`topology/brep/p5.rs`, `prepare_vertex_join` with
//! `join_copied_curves`, `exact_bspline_of_edge` and `remove_join_knot`).
//!
//! The pin keeps the longer edge (its five-step polygon length, `approximate_length(.., 5,
//! ..)`) and joins the shorter one's curve onto the longer one's by the longer one's kind:
//!
//! - **a line** takes a straight curve on it: the line is kept, run on to the far end of
//!   the other (`Line::join_with`: the common point within the gap of the chord between
//!   the two far ends); any other curve is not joined;
//! - **a circle or ellipse** takes an arc of the same conic: the conic is kept, run on to
//!   the other's far end (`Ellipse::join_with`: radii, centre, normal and, for an ellipse,
//!   axes within the gap); any other curve is not joined;
//! - **any other kind** (a NURBS curve, and the open conics, which are B-spline kinds
//!   there) is joined as B-splines: both curves' exact nets over their edges joined end to
//!   start, the joint knot taken out where the two pieces are one span, and a joined curve
//!   that is a line or a circular arc read back as one (`create_analytic_curve`: the arc
//!   proved within the pin's scaled zero, [`Curve::as_arc`]).
//!
//! Where the two edges are on one curve value the pin's coincidence branch extends the
//! interval; here that is [`Draft::join_edges_at`](super::Draft::join_edges_at)'s run-on,
//! used first. The line route takes another curve only when it is exactly straight (a
//! line, or a NURBS curve that is one, [`Curve::as_line`]); the pin's five-sample
//! straightness test of a curved kind is not repeated (no sampled bound is recorded).
//!
//! Each route returns how far the kept curve may lie from the edges it replaces, which
//! grows the joined edge's recorded accuracy.

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::heal::Why;

/// The pin's sample count for the edges' lengths (`approximate_length(.., 5, ..)`).
const LENGTH_STEPS: u32 = 5;

/// One edge of the pair: its curve and interval.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub curve: &'a Curve,
    pub interval: Extent1d,
}

/// The joined curve, its interval, and a bound on how far it lies from the two curves it
/// replaces.
pub(super) struct Joined {
    pub curve: Curve,
    pub interval: Extent1d,
    pub grown: f64,
}

/// The curve `first` (running into the vertex) and `second` (running out of it) become,
/// within `gap` (the larger of the edges' and the vertex's accuracies). `recorded` says
/// whether the joined edge keeps a recorded accuracy: without one, only a joint knot whose
/// removal moves nothing is taken out.
///
/// # Errors
///
/// [`Why::Curves`] where the longer edge's kind does not take the other's curve (module
/// docs) or the curves are not one conic; [`Why::Interval`] where the ends are further
/// apart than `gap` or the run-on interval is not one.
pub(super) fn join(first: Piece, second: Piece, gap: f64, recorded: bool) -> Result<Joined, Why> {
    let into = length(first) >= length(second);
    let (keep, other) = if into {
        (first, second)
    } else {
        (second, first)
    };
    match keep.curve {
        Curve::Line(l) => onto_line(l, keep.interval, other, into, gap),
        Curve::Circle(_) | Curve::Ellipse(_) => onto_conic(keep, other, into, gap),
        _ => as_splines(first, second, gap, recorded),
    }
}

/// The polygon length of a piece over [`LENGTH_STEPS`] steps, the pin's estimate.
fn length(p: Piece) -> f64 {
    let (a, b) = (p.interval.min(), p.interval.max());
    let at = |i: u32| {
        p.curve
            .point(a + (b - a) * f64::from(i) / f64::from(LENGTH_STEPS))
    };
    (0..LENGTH_STEPS)
        .map(|i| (at(i + 1) - at(i)).length())
        .sum()
}

/// The ends of `p`: at the vertex, and away from it. `into` says it runs into the vertex.
fn ends(p: Piece, into: bool) -> (Point3, Point3) {
    let (s, e) = (
        p.curve.point(p.interval.min()),
        p.curve.point(p.interval.max()),
    );
    if into { (e, s) } else { (s, e) }
}

/// The distance from `q` to the line through `a` along `d`.
fn off_line(q: Point3, a: Point3, d: Vec3) -> f64 {
    let n = d.dot(d);
    if n == 0.0 {
        return (q - a).length();
    }
    let w = q - a;
    (w - d * (w.dot(d) / n)).length()
}

/// The line `l` over `interval` run on over a straight `other` (`Line::join_with`). `into`
/// says the kept line runs into the vertex.
fn onto_line(
    l: &Line,
    interval: Extent1d,
    other: Piece,
    into: bool,
    gap: f64,
) -> Result<Joined, Why> {
    if other.curve.as_line().is_none() {
        return Err(Why::Curves);
    }
    let keep = Piece {
        curve: &Curve::Line(*l),
        interval,
    };
    let (common, far_keep) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // collinear: the common point within the gap of the chord between the far ends
    if off_line(common, far_keep, far - far_keep) > gap {
        return Err(Why::Curves);
    }
    let d = l.direction();
    let t = (far - l.origin()).dot(d) / d.dot(d);
    let run = if into {
        (t > interval.max()).then(|| Extent1d::new(interval.min(), t))
    } else {
        (t < interval.min()).then(|| Extent1d::new(t, interval.max()))
    };
    let interval = run.flatten().ok_or(Why::Interval)?;
    // the other's segment lies within the larger of its ends' distances from the line
    let grown = off_line(common_other, l.origin(), d).max(off_line(far, l.origin(), d));
    Ok(Joined {
        curve: Curve::Line(*l),
        interval,
        grown,
    })
}

/// A circle or ellipse as `centre + a cos t x + b sin t y`, `y` carrying its sense.
struct Conic {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    a: f64,
    b: f64,
}

fn conic(c: &Curve) -> Option<Conic> {
    let (frame, a, b, sense) = match c {
        Curve::Circle(k) => (k.frame(), k.radius().mm(), k.radius().mm(), k.sense()),
        Curve::Ellipse(k) => (k.frame(), k.semi_x().mm(), k.semi_y().mm(), k.sense()),
        _ => return None,
    };
    let s = if sense == Sense::Forward { 1.0 } else { -1.0 };
    Some(Conic {
        centre: frame.origin(),
        x: *frame.x(),
        y: *frame.y() * s,
        z: *frame.z() * s,
        a,
        b,
    })
}

/// The conic of `keep` run on over an arc of the same conic, `other`
/// (`Ellipse::join_with`). `into` says `keep` runs into the vertex.
fn onto_conic(keep: Piece, other: Piece, into: bool, gap: f64) -> Result<Joined, Why> {
    let (Some(k), Some(o)) = (conic(keep.curve), conic(other.curve)) else {
        return Err(Why::Curves);
    };
    let radii = (k.a - o.a).abs().max((k.b - o.b).abs());
    let centre = (k.centre - o.centre).length();
    // the same plane, either way round
    let normal = k.z.cross(o.z).length();
    let circular = (k.b - k.a).abs() <= gap;
    let axes = if circular {
        0.0
    } else {
        k.x.cross(o.x).length().max(k.y.cross(o.y).length())
    };
    if radii > gap || centre > gap || normal > gap || axes > gap {
        return Err(Why::Curves);
    }
    let (common, _) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // the far end's angle on the kept conic, past the kept arc's end at the vertex
    let w = far - k.centre;
    let t = fmath::atan2(w.dot(k.y) / k.b, w.dot(k.x) / k.a);
    let turn = core::f64::consts::TAU;
    let iv = keep.interval;
    let run = if into {
        let t = iv.max() + (t - iv.max()).rem_euclid(turn);
        (t > iv.max() && t - iv.min() <= turn).then(|| Extent1d::new(iv.min(), t))
    } else {
        let t = iv.min() - (iv.min() - t).rem_euclid(turn);
        (t < iv.min() && iv.max() - t <= turn).then(|| Extent1d::new(t, iv.max()))
    };
    let interval = run.flatten().ok_or(Why::Interval)?;
    // how far an arc of the other conic lies from the kept one: the centres, the radii and
    // the tilt of the plane and axes at the larger radius, and the far end's distance
    let reach = k.a.max(k.b);
    let grown = centre
        + radii
        + reach * (normal + axes)
        + (keep.curve.point(t_of(interval, into)) - far).length();
    Ok(Joined {
        curve: keep.curve.clone(),
        interval,
        grown,
    })
}

/// The end of a run-on interval at the far vertex: its max when the kept curve runs into
/// the vertex, else its min.
fn t_of(i: Extent1d, into: bool) -> f64 {
    if into { i.max() } else { i.min() }
}

/// Both curves' exact nets joined end to start (`NurbsCurve::joined`), the joint knot taken
/// out where it can be, and a line or a circular arc read back as one (the pin's
/// `create_analytic_curve`, its arc within the scaled zero `EFF_ZERO (1 + |C|∞)` of the
/// point at `0.456789` of the interval, the pin's constants). The arc is read back only
/// onto an edge with a recorded accuracy, which grows by the scaled zero: an exact edge
/// has nowhere to record that the circle is not its curve to the bit, so it keeps the
/// joined B-spline.
fn as_splines(first: Piece, second: Piece, gap: f64, recorded: bool) -> Result<Joined, Why> {
    let (Ok(a), Ok(b)) = (
        first.curve.nurbs_over(first.interval),
        second.curve.nurbs_over(second.interval),
    ) else {
        return Err(Why::Interval);
    };
    let moved = (first.curve.point(first.interval.max())
        - second.curve.point(second.interval.min()))
    .length();
    let joined = a.joined(&b, gap).map_err(|_| Why::Interval)?;
    let (joined, merged) = merge_joint(joined, a.domain().max(), gap, recorded);
    let interval = joined.domain();
    let curve = Curve::Nurbs(Arc::new(joined));
    if let Some(line) = curve.as_line() {
        return Ok(Joined {
            curve: Curve::Line(line),
            interval,
            grown: 0.5 * moved + merged,
        });
    }
    let probe = curve.point(interval.min() + 0.456_789 * interval.length());
    let scaled_zero = EFF_ZERO * (1.0 + probe.max_dimension());
    if recorded && let Some((circle, angles)) = curve.as_arc(interval, scaled_zero) {
        return Ok(Joined {
            curve: Curve::Circle(circle),
            interval: angles,
            grown: 0.5 * moved + merged + scaled_zero,
        });
    }
    Ok(Joined {
        curve,
        interval,
        grown: 0.5 * moved + merged,
    })
}

/// The joined curve with the joint at `u` taken out where its two pieces are one polynomial
/// (or rational) piece, and how far that moved it: the pin's `remove_join_knot`, which
/// merges the two Bezier spans of a join when the shorter is a piece of the longer
/// continued, to a thousandth of the join's gap (its constant, `1e-3 * max_gap`). Here
/// every copy of the joint knot must come out within that ([`NurbsCurve::remove_knot`],
/// whose bound is the moved distance), or the joint is kept. Without a recorded accuracy
/// (`recorded` false) only a removal that moves nothing is taken, as no bound records the
/// move.
fn merge_joint(joined: NurbsCurve<3>, u: f64, gap: f64, recorded: bool) -> (NurbsCurve<3>, f64) {
    let p = joined.degree();
    match joined.remove_knot(u, p, 1e-3 * gap) {
        Ok(r) if r.removed == p && (recorded || r.bound == 0.0) => (r.curve, r.bound),
        _ => (joined, 0.0),
    }
}
