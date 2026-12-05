// Written for solidcorex. Apache-2.0.
//! The points of a curve that answer a question about one point (rows `PT410`'s point
//! half, the pin's `Curve::global_point_solve` and its `CpGlobalSolver`): the nearest, the
//! farthest, every foot, the points at a distance, the points on the point, the points seen
//! on a ray, and the nearest and farthest seen along a view.
//!
//! Every answer comes from a certified zero search ([`Curve::property_zeros`]), never from
//! guesses: an extreme of a distance over a closed range is at an end of it or where the
//! distance is stationary, and the stationary points are the zeros of a property whose sign
//! changes there ([`Property::Foot`] for the distance, [`Property::LineFoot`] for the
//! distance seen along a view). So the nearest point is the least of the ends and the feet,
//! and no foot is missed. The points on a plane or at a distance are the zeros of
//! [`Property::Plane`] and [`Property::Sphere`].
//!
//! | pin `SolverOperation` | here ([`PointQuery`]) |
//! |---|---|
//! | `Minimize`, `Maximize` | [`PointQuery::Nearest`], [`PointQuery::Farthest`]: every point within the tolerance of the extreme distance |
//! | `Normalize` | [`PointQuery::Feet`] |
//! | `AtDistance` with its target distance | [`PointQuery::AtDistance`] |
//! | `Intersect` within `dist_tol` | [`PointQuery::On`]: the feet and ends within the tolerance |
//! | `Rayfire`, `Signed3dDirectedMinimize` with `opt_vectors[0]` and a distance tolerance | [`PointQuery::Ray`]: every point seen on the line through the point along the direction, within the tolerance, by its place along the ray |
//! | `DirectedMinimize`, `DirectedMaximize`, `SignedDirectedMinimize` (view `opt_vectors[0]`, direction `opt_vectors[1]`) | [`PointQuery::Directed`]: the points on the plane through the point spanned by the view and the direction, by their signed distance seen along the view |
//! | `ProjectedMinimize`, `ProjectedMaximize` | [`PointQuery::Projected`]: the ends and the stationary points of the distance seen along the view |
//! | `SolutionRequested::Single` or `All` | every answer, the extreme ones first where the query has an order; one is the first |
//! | the line drop, the cache's analytic replacement, the span tree, Newton from the chord's foot, the span's ends and middle | one certified search over the curve's pieces |
//!
//! [`Curve::drop_point`] is the pin's `Curve::drop_point` (`SmCurve::DropPoint`): the one
//! nearest point, point on, or foot, kept only when it is not at an end the caller does not
//! want (`vec_to_inside`), and moved onto the end it is within the tolerance of when that
//! end is wanted (`sm_SnapSolToSpecifiedEndpoint`).
//!
//! | `SignedPivotMinimize` (pivot `opt_vectors[1]`, normal `opt_vectors[0]`, side `opt_vectors[2]`) | [`PointQuery::Pivot`]: the points as far from the pivot as the point, seen along the normal, on the side, by the angle turned from the point about the pivot; the least first |
//! | `ProjectedTangentThroughPoint` (view `opt_vectors[0]`) | [`PointQuery::TangentThrough`]: the points whose tangent, seen along the view, passes through the point |
//!
//! The pin's curve against curve operations are [`Curve::pair_zeros`] and its kin. Its
//! `ProjectedIntersect`, `RotatedProjectedIntersect` and `PerspectiveIntersect` have no
//! point form of their own: given a point, the pin's point solve falls through to its
//! distance foot. Seen along a view or from an eye, the point's line is
//! [`PointQuery::Ray`].

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use crate::{Curve, Property, PropertyError, Zero};

/// A question about one point ([`Curve::point_solve`]).
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PointQuery {
    /// The nearest points to the point.
    Nearest(Point3),
    /// The farthest points from the point.
    Farthest(Point3),
    /// Every point whose distance from the point is stationary.
    Feet(Point3),
    /// The points at `distance` from the point.
    AtDistance {
        /// The point.
        at: Point3,
        /// The distance.
        distance: f64,
    },
    /// The points within the tolerance of the point.
    On(Point3),
    /// The points within the tolerance of the line through `at` along `dir`, seen along it.
    Ray {
        /// The point.
        at: Point3,
        /// The direction of the ray.
        dir: UnitVec3,
    },
    /// The points that lie, seen along `view`, on the line through `at` along `dir`.
    Directed {
        /// The point.
        at: Point3,
        /// The direction of the view.
        view: UnitVec3,
        /// The direction the distance is signed by.
        dir: UnitVec3,
        /// Which of them.
        pick: Pick,
    },
    /// The nearest or farthest points to the point seen along `view`.
    Projected {
        /// The point.
        at: Point3,
        /// The direction of the view.
        view: UnitVec3,
        /// The farthest, not the nearest.
        farthest: bool,
    },
    /// The points as far from `pivot` as `at`, seen along `normal`, whose offset from the
    /// pivot does not point against `side` (a zero `side` takes all), each valued by the
    /// angle turned about `normal` from `at` to it, in `[-π, π]`; the least first
    /// (`SignedPivotMinimize`).
    Pivot {
        /// The point.
        at: Point3,
        /// The point turned about.
        pivot: Point3,
        /// The axis turned about, and the view.
        normal: UnitVec3,
        /// The side of the pivot the answers lie on.
        side: Vec3,
    },
    /// The points whose tangent, seen along `view`, passes through `at`
    /// (`ProjectedTangentThroughPoint`).
    TangentThrough {
        /// The point.
        at: Point3,
        /// The direction of the view.
        view: UnitVec3,
    },
}

/// Which points of a [`PointQuery::Directed`] are asked.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pick {
    /// The nearest (`DirectedMinimize`).
    Nearest,
    /// The farthest (`DirectedMaximize`).
    Farthest,
    /// The least signed distance (`SignedDirectedMinimize`).
    LeastSigned,
}

/// One answer of [`Curve::point_solve`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PointAnswer {
    /// Where.
    pub at: Zero,
    /// Its value at the answer's middle: the distance from the point; for a ray the place
    /// along it; for [`PointQuery::Directed`] the signed distance seen along the view; for
    /// [`PointQuery::Projected`] and [`PointQuery::TangentThrough`] the distance seen along
    /// the view; for [`PointQuery::Pivot`] the angle turned.
    pub value: f64,
}

/// What [`Curve::drop_point`] drops a point to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DropTo {
    /// The nearest point (`Minimize`).
    Nearest,
    /// The nearest point, if it is within the tolerance (`Intersect`).
    On,
    /// A foot (`Normalize`).
    Foot,
}

/// The answer of [`Curve::drop_point`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dropped {
    /// Its parameter.
    pub at: f64,
    /// Its distance from the point, before any move onto an end.
    pub distance: f64,
}

/// The middle of an answer.
fn mid(z: &Zero) -> f64 {
    match *z {
        Zero::At(t) | Zero::Near(t) => t,
        Zero::Along(e) => e.mid(),
    }
}

impl Curve {
    /// The points over `over` answering `query`, to `tol` (a length), each with its value
    /// ([`PointAnswer`]): the pin's `Curve::global_point_solve` (module docs). Answers come in
    /// increasing parameter order, except for the nearest and farthest kinds, whose extreme
    /// answer comes first.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::property_zeros`]; [`PropertyError::Tolerance`] for a distance asked
    /// that is not finite; [`PropertyError::Parallel`] for a directed query whose view and
    /// direction are parallel, and for a pivot query whose point lies on the axis.
    pub fn point_solve(
        &self,
        over: Extent1d,
        query: PointQuery,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PointAnswer>, PropertyError> {
        let distance = |at: Point3| move |c: &Self, t: f64| c.point(t).distance(at);
        match query {
            PointQuery::Nearest(at) => {
                let all = self.stationary(over, Property::Foot(at), tol, budget, stop)?;
                Ok(extreme(self, all, distance(at), false, tol))
            }
            PointQuery::Farthest(at) => {
                let all = self.stationary(over, Property::Foot(at), tol, budget, stop)?;
                Ok(extreme(self, all, distance(at), true, tol))
            }
            PointQuery::Feet(at) => {
                let zeros = self.property_zeros(over, Property::Foot(at), tol, budget, stop)?;
                Ok(valued(self, zeros, distance(at)))
            }
            PointQuery::AtDistance { at, distance: d } => {
                if !d.is_finite() {
                    return Err(PropertyError::Tolerance { tol: d });
                }
                let sphere = Property::Sphere {
                    center: at,
                    radius: d,
                };
                let zeros = self.property_zeros(over, sphere, tol, budget, stop)?;
                Ok(valued(self, zeros, distance(at)))
            }
            PointQuery::On(at) => {
                let all = self.stationary(over, Property::Foot(at), tol, budget, stop)?;
                let mut out = valued(self, all, distance(at));
                out.retain(|a| a.value <= tol);
                Ok(out)
            }
            PointQuery::Ray { at, dir } => {
                let foot = Property::LineFoot { at, dir };
                let all = self.stationary(over, foot, tol, budget, stop)?;
                let mut out = valued(self, all, |c, t| {
                    let w = c.point(t) - at;
                    (w - dir.as_vec() * w.dot(dir.as_vec())).length()
                });
                out.retain(|a| a.value <= tol);
                for a in &mut out {
                    a.value = (self.point(mid(&a.at)) - at).dot(dir.as_vec());
                }
                Ok(out)
            }
            PointQuery::Directed {
                at,
                view,
                dir,
                pick,
            } => {
                let Some(normal) = dir.cross(*view).normalized() else {
                    return Err(PropertyError::Parallel);
                };
                let plane = Property::Plane { origin: at, normal };
                let zeros = self.property_zeros(over, plane, tol, budget, stop)?;
                let signed = |c: &Self, t: f64| {
                    let w = c.point(t) - at;
                    let seen = (w - view.as_vec() * w.dot(view.as_vec())).length();
                    if w.dot(dir.as_vec()) >= 0.0 {
                        seen
                    } else {
                        -seen
                    }
                };
                let all = valued(self, zeros, signed);
                Ok(match pick {
                    Pick::Nearest => ordered(all, |a| a.value.abs(), false, tol),
                    Pick::Farthest => ordered(all, |a| a.value.abs(), true, tol),
                    Pick::LeastSigned => ordered(all, |a| a.value, false, tol),
                })
            }
            PointQuery::Projected { at, view, farthest } => {
                let foot = Property::LineFoot { at, dir: view };
                let all = self.stationary(over, foot, tol, budget, stop)?;
                let seen = move |c: &Self, t: f64| {
                    let w = c.point(t) - at;
                    (w - view.as_vec() * w.dot(view.as_vec())).length()
                };
                Ok(extreme(self, all, seen, farthest, tol))
            }
            PointQuery::Pivot {
                at,
                pivot,
                normal,
                side,
            } => {
                let n = normal.as_vec();
                let across = |p: Point3| {
                    let w = p - pivot;
                    w - n * w.dot(n)
                };
                let from = across(at);
                let radius = from.length();
                if !(radius > 0.0 && radius.is_finite()) {
                    return Err(PropertyError::Parallel);
                }
                let cylinder = Property::Cylinder {
                    center: pivot,
                    axis: normal,
                    radius,
                };
                let zeros = self.property_zeros(over, cylinder, tol, budget, stop)?;
                let mut all: Vec<PointAnswer> = zeros
                    .into_iter()
                    .filter_map(|z| {
                        let to = self.point(mid(&z)) - pivot;
                        let turned = n.ccw_angle_between(from, to).ok()?;
                        (to.dot(side) >= 0.0).then_some(PointAnswer {
                            at: z,
                            value: turned,
                        })
                    })
                    .collect();
                all.sort_by(|x, y| mid(&x.at).total_cmp(&mid(&y.at)));
                // the tolerance, a length, as a turn at the radius
                Ok(ordered(all, |a| a.value, false, tol / radius))
            }
            PointQuery::TangentThrough { at, view } => {
                let through = Property::TangentThrough { at, normal: view };
                let zeros = self.property_zeros(over, through, tol, budget, stop)?;
                Ok(valued(self, zeros, |c, t| {
                    let w = c.point(t) - at;
                    (w - view.as_vec() * w.dot(view.as_vec())).length()
                }))
            }
        }
    }

    /// The point dropped onto the curve over `over` ([`DropTo`]), to `tol` (a length): the
    /// first answer of [`Curve::point_solve`] that passes the end test, `None` when none
    /// does. With `inside`, the tangent pointing from the end wanted into the curve, an
    /// answer within `tol` of an end of `over` is moved onto that end when the curve leaves
    /// the end along `inside`, and refused when it leaves against it (the start is tried
    /// first): on a closed curve, whose ends are one point, this picks the end. The pin's
    /// `Curve::drop_point`.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::point_solve`].
    #[allow(clippy::too_many_arguments)]
    pub fn drop_point(
        &self,
        over: Extent1d,
        at: Point3,
        drop: DropTo,
        inside: Option<Vec3>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Dropped>, PropertyError> {
        let query = match drop {
            DropTo::Nearest => PointQuery::Nearest(at),
            DropTo::On => PointQuery::On(at),
            DropTo::Foot => PointQuery::Feet(at),
        };
        let answers = self.point_solve(over, query, tol, budget, stop)?;
        Ok(answers.iter().find_map(|a| {
            let t = mid(&a.at);
            let at = match inside {
                Some(inside) => self.to_wanted_end(over, t, inside, tol)?,
                None => t,
            };
            Some(Dropped {
                at,
                distance: a.value,
            })
        }))
    }

    /// `t` moved onto the end of `over` it is within `tol` of when the curve leaves that
    /// end along `inside`, `None` when it leaves it against `inside`
    /// (`sm_SnapSolToSpecifiedEndpoint`).
    fn to_wanted_end(&self, over: Extent1d, t: f64, inside: Vec3, tol: f64) -> Option<f64> {
        let p = self.point(t);
        let start = self.jet::<1>(over.min(), Approach::Above);
        let mut refused = false;
        if start.point.distance(p) < tol {
            let [d] = start.d;
            if inside.dot(d) >= 0.0 {
                return Some(over.min());
            }
            refused = true;
        }
        let end = self.jet::<1>(over.max(), Approach::Below);
        if end.point.distance(p) < tol {
            let [d] = end.d;
            return (inside.dot(-d) >= 0.0).then_some(over.max());
        }
        (!refused).then_some(t)
    }

    /// The zeros of the stationarity property `prop` over `over`, and the ends of `over`
    /// where no zero is: every place an extreme of its distance can be.
    fn stationary(
        &self,
        over: Extent1d,
        prop: Property,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Zero>, PropertyError> {
        let mut zeros = self.property_zeros(over, prop, tol, budget, stop)?;
        let (a, b) = (over.min(), over.max());
        if zeros.first().is_none_or(|z| z.start() > a) {
            zeros.insert(0, Zero::At(a));
        }
        if zeros.last().is_none_or(|z| z.end() < b) {
            zeros.push(Zero::At(b));
        }
        Ok(zeros)
    }
}

/// Each zero with `f` at its middle.
fn valued(curve: &Curve, zeros: Vec<Zero>, f: impl Fn(&Curve, f64) -> f64) -> Vec<PointAnswer> {
    zeros
        .into_iter()
        .map(|at| PointAnswer {
            at,
            value: f(curve, mid(&at)),
        })
        .collect()
}

/// The candidates valued by `f`, those within `tol` of the least (`greatest`: the
/// greatest), the extreme first, the rest in parameter order.
fn extreme(
    curve: &Curve,
    candidates: Vec<Zero>,
    f: impl Fn(&Curve, f64) -> f64,
    greatest: bool,
    tol: f64,
) -> Vec<PointAnswer> {
    ordered(valued(curve, candidates, f), |a| a.value, greatest, tol)
}

/// The answers whose `key` is within `tol` of the least (`greatest`: the greatest), the
/// extreme first, the rest in parameter order.
fn ordered(
    answers: Vec<PointAnswer>,
    key: impl Fn(&PointAnswer) -> f64,
    greatest: bool,
    tol: f64,
) -> Vec<PointAnswer> {
    let sign = if greatest { -1.0 } else { 1.0 };
    let Some(best) = answers
        .iter()
        .enumerate()
        .min_by(|(_, x), (_, y)| (sign * key(x)).total_cmp(&(sign * key(y))))
        .map(|(i, a)| (i, sign * key(a)))
    else {
        return answers;
    };
    let (first, value) = best;
    let mut out: Vec<PointAnswer> = Vec::new();
    out.extend(answers.get(first).copied());
    out.extend(
        answers
            .iter()
            .enumerate()
            .filter(|&(i, a)| i != first && sign * key(a) <= value + tol)
            .map(|(_, a)| *a),
    );
    out
}
