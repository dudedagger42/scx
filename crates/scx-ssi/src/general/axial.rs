// Written for solidcorex. Apache-2.0.
//! Certified meetings of two axial quadrics and a plane, and how two of them stand when they
//! are parallel surfaces (the pin's `offset_executive::reach::quadric` and its
//! `quadric_pair`; offset-loops reach slice R2, research 88).
//!
//! An [`Axial`] is a cone (a cylinder at slope zero) or a sphere held by its axis, as the
//! offset's local reach reads them: the cone `|v|^2 - z^2 - (r + t z)^2` with `v = x - o` and
//! `z = a.v`, its axis `a` as stored ([`Implicit::axial`] takes it from the form's frame).
//! The equation does not assume `a.a = 1`: its small defect is carried exactly
//! ([`norm_defect`]). Every value, gradient and rate is enclosed in rounded intervals, in
//! [`Jet2`] where a point moves along an edge (the value and its rate over the edge's
//! parameter; the second derivative is carried and not read).
//!
//! - [`meet`]: Krawczyk's operator (Krawczyk 1969; Moore 1977) proves a displacement `d`
//!   with `Q_a(p + d) = Q_b(p + d) = 0` and `n.d = h` for every section of a piece of edge
//!   ([`Section::edge`], `h = 0`) or at a corner ([`Section::corner`]). Newton gives only the
//!   centre; a tangent, separated or unproved meeting, or one on a cone's other nappe, is no
//!   meeting, never a separation.
//! - [`Radical`]: two cylinders on one axis direction, or a cone and a cylinder on one axis
//!   line, meet where one of them meets a plane, in closed form (a tangent meeting
//!   included, which [`meet`] cannot prove).
//! - [`quadric_pair`]: two spheres about one centre, or two cones on one axis direction at
//!   one slope, are one surface within the tolerance or apart beyond it, decided once.
//!
//! How far from a point two near-parallel cones, or a plane and a cone, share no point (the
//! pin's `quadric::apart_near` and `plane_apart_near`) is `scx_local::draft`'s `Round::clear`.

use scx_algo::krawczyk::{Invert, krawczyk, newton};
use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, round_up};
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::vector3d::Vec3;

type I3 = [Ivl; 3];

/// A cone (a cylinder at `slope` zero) or a sphere, held by its axis (module docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Axial {
    /// `|v|^2 - z^2 - (radius + slope z)^2`, `v = x - origin`, `z = axis.v`.
    Cone {
        /// A point of the axis line, where the radius is `radius`.
        origin: Vec3,
        /// The axis as stored: unit to rounding.
        axis: Vec3,
        /// The radius at `origin`; below zero, the other nappe's.
        radius: f64,
        /// The radius's rate along `axis`.
        slope: f64,
    },
    /// `|x - centre|^2 - radius^2`.
    Sphere {
        /// The centre.
        centre: Vec3,
        /// The radius.
        radius: f64,
    },
}

/// A constant jet.
fn c(x: f64) -> Jet2 {
    Jet2::lift(x)
}

/// A constant point or vector as jets.
#[must_use]
pub fn fixed(v: Vec3) -> Vec3<Jet2> {
    Vec3::new(c(v.x), c(v.y), c(v.z))
}

fn values(x: Vec3<Jet2>) -> I3 {
    [x.x.f, x.y.f, x.z.f]
}

fn enclosed(x: I3) -> Vec3<Jet2> {
    let [x, y, z] = x.map(Jet2::lift_ivl);
    Vec3::new(x, y, z)
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// `1 - axis.axis`, enclosed without losing its small value to the rounding of a unit
/// norm: the exact sum as an [`Expansion`], read once. Exactly zero where it is zero (a
/// cardinal axis). `None` for an axis not finite.
#[must_use]
pub fn norm_defect(axis: Vec3) -> Option<Ivl> {
    let mut sum = Expansion::of(1.0);
    for a in [axis.x, axis.y, axis.z] {
        if !a.is_finite() {
            return None;
        }
        let e = Expansion::of(a);
        sum = sum.sub(&e.mul(&e));
    }
    if sum.sign() == 0 {
        return Some(Ivl::from(0.0));
    }
    // the quotient is within a few units in its last place
    let q = sum.quotient(&Expansion::of(1.0));
    let pad = round_up(q.abs() * f64::EPSILON * 8.0);
    let d = Ivl::from(q) + Ivl::new(-pad, pad);
    d.is_finite().then_some(d)
}

/// The value, gradient and radius (`r + t z` for a cone, one for a sphere) of `q` over
/// `x`, enclosed; `None` for an axis not finite.
fn evaluate(q: &Axial, x: Vec3<Jet2>) -> Option<(Jet2, Vec3<Jet2>, Jet2)> {
    let two = c(2.0);
    match *q {
        Axial::Cone {
            origin,
            axis,
            radius,
            slope,
        } => {
            let v = x - fixed(origin);
            let a = fixed(axis);
            let z = v.dot(a);
            let t = c(slope);
            let r = c(radius) + t * z;
            let pv = v - a * z;
            // |pv|^2 = v.v - (2 - a.a) z^2: the defect brings it to v.v - z^2, and the
            // gradient of the two defect terms cancels
            let defect = norm_defect(axis)?;
            let base = pv.dot(pv) - r * r;
            let f = if defect.lo == 0.0 && defect.hi == 0.0 {
                base
            } else {
                base + Jet2::lift_ivl(defect) * z * z
            };
            Some((f, pv * two - a * (two * r * t), r))
        }
        Axial::Sphere { centre, radius } => {
            let v = x - fixed(centre);
            let r = c(radius);
            Some((v.dot(v) - r * r, v * two, c(1.0)))
        }
    }
}

/// The gradient of `q` over `x`, with its rate (not unit).
#[must_use]
pub fn gradient(q: &Axial, x: Vec3<Jet2>) -> Option<Vec3<Jet2>> {
    evaluate(q, x).map(|(_, g, _)| g)
}

/// The value and gradient of `q` over the box `x`, enclosed (the pin's
/// `quadric::value_and_gradient`); `None` for an axis not finite.
#[must_use]
pub fn value_and_gradient(q: &Axial, x: I3) -> Option<(Ivl, I3)> {
    evaluate(q, enclosed(x)).map(|(f, g, _)| (f.f, values(g)))
}

/// Whether every point of `x` is on `q`'s own nappe where it is on its equation: a cone's
/// radius proved non-negative there (the equation holds the other nappe too); a sphere's
/// always.
#[must_use]
pub fn on_nappe(q: &Axial, x: I3) -> bool {
    evaluate(q, enclosed(x)).is_some_and(|(_, _, r)| r.f.lo >= 0.0)
}

/// The mean-value enclosure of `g` over a piece: `g(t) in g(tm) + g'(xi) (t - tm)`, `g'`
/// enclosed over the piece by `over.d1` and `t - tm` by `dt`, met with the plain enclosure
/// `over.f`.
#[must_use]
pub fn mean_value(over: Jet2, mid: Jet2, dt: Ivl) -> Ivl {
    let centred = mid.f + over.d1 * dt;
    let lo = over.f.lo.max(centred.lo);
    let hi = over.f.hi.min(centred.hi);
    if lo <= hi { Ivl::new(lo, hi) } else { over.f }
}

/// The radical plane of two cylinders on one axis direction, or of a cone and a cylinder
/// on one axis line: where they meet is where [`Radical::quadric`] meets the plane.
///
/// For the axis `a` (the second's the same, or its exact negation) and `P v = v - a (a.v)`,
/// each cylinder is `|P (x - o)|^2 - r^2`, and `|P v|^2 = v.v - (2 - a.a)(a.v)^2` has the
/// same quadratic part for both, so their difference is affine: `2 (x - o1).n - (r1^2 -
/// r2^2 + |P w|^2)` with `w = o2 - o1` and `n = w - (2 - a.a) a (a.w)`. A cone and a
/// cylinder whose origin is shown on the cone's axis line ([`on_one_line`], error-free)
/// differ by `r2^2 - (r1 + t z)^2`, zero on the cone's own nappe at `t a.(x - o1) = r2 - r1`
/// alone, a circle of radius `r2` on the cylinder wherever the cone's apex lies (Newton from
/// an edge past the apex would converge on the other nappe). The normal and height are
/// enclosed, so the plane is the exact one.
///
/// Not for two cones, a cone and a cylinder not shown on one line, a negative radius (or a
/// cone's cylinder at radius zero), or axes that differ in any bit: [`meet`] decides those.
#[derive(Clone, Copy, Debug)]
pub struct Radical {
    origin: Vec3,
    normal: Vec3<Jet2>,
    height: Jet2,
    on: Axial,
}

impl Radical {
    /// The radical plane of `a` and `b`; `None` for any other pair (above).
    #[must_use]
    pub fn of(a: &Axial, b: &Axial) -> Option<Self> {
        let (
            Axial::Cone {
                origin: oa,
                axis: aa,
                radius: ra,
                slope: ta,
            },
            Axial::Cone {
                origin: ob,
                axis: ab,
                radius: rb,
                slope: tb,
            },
        ) = (*a, *b)
        else {
            return None;
        };
        if !(ab == aa || ab == -aa) {
            return None;
        }
        let axis = fixed(aa);
        let w = fixed(ob) - fixed(oa);
        let z = w.dot(axis);
        let pw = w - axis * z;
        match (ta == 0.0, tb == 0.0) {
            (true, true) => {
                if !(ra >= 0.0 && rb >= 0.0) {
                    return None;
                }
                let k = c(2.0) - axis.dot(axis);
                let (ra, rb) = (c(ra), c(rb));
                Some(Self {
                    origin: oa,
                    normal: w - axis * (k * z),
                    height: (ra * ra - rb * rb + pw.dot(pw)) * c(0.5),
                    on: *a,
                })
            }
            (false, true) => {
                Self::cone_and_cylinder(oa, axis, ra, ta, on_one_line(oa, ob, aa), rb, *b)
            }
            (true, false) => {
                Self::cone_and_cylinder(ob, fixed(ab), rb, tb, on_one_line(oa, ob, aa), ra, *a)
            }
            (false, false) => None,
        }
    }

    /// The cone `(o, axis, r1, t)` and `cylinder` of radius `r2`, `one_line` whether their
    /// axis lines are shown one.
    fn cone_and_cylinder(
        o: Vec3,
        axis: Vec3<Jet2>,
        r1: f64,
        t: f64,
        one_line: bool,
        r2: f64,
        cylinder: Axial,
    ) -> Option<Self> {
        if !(r2 > 0.0 && one_line) {
            return None;
        }
        Some(Self {
            origin: o,
            normal: axis * c(t),
            height: c(r2) - c(r1),
            on: cylinder,
        })
    }

    /// The plane's normal and its height `n.(x - p)` over `p`.
    #[must_use]
    pub fn over(&self, p: Vec3<Jet2>) -> (Vec3<Jet2>, Jet2) {
        let height = self.height - (p - fixed(self.origin)).dot(self.normal);
        (self.normal, height)
    }

    /// The quadric whose meeting with the plane is the two quadrics' meeting.
    #[must_use]
    pub const fn quadric(&self) -> &Axial {
        &self.on
    }
}

/// Whether `w - a (a.w)`, `w = ob - oa`, is zero exactly, in error-free arithmetic: rounded
/// intervals never show it zero, even for origins on one line.
fn on_one_line(oa: Vec3, ob: Vec3, a: Vec3) -> bool {
    let w = [
        Expansion::difference(ob.x, oa.x),
        Expansion::difference(ob.y, oa.y),
        Expansion::difference(ob.z, oa.z),
    ];
    let axis = [a.x, a.y, a.z];
    if !axis
        .iter()
        .chain(&[oa.x, oa.y, oa.z, ob.x, ob.y, ob.z])
        .all(|x| x.is_finite())
    {
        return false;
    }
    let along = w
        .iter()
        .zip(axis)
        .fold(Expansion::default(), |s, (wi, ai)| {
            s.add(&wi.mul(&Expansion::of(ai)))
        });
    w.iter()
        .zip(axis)
        .all(|(wi, ai)| wi.sub(&along.mul(&Expansion::of(ai))).sign() == 0)
}

fn i3(v: Vec3) -> I3 {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

fn dot3(v: I3, w: I3) -> Ivl {
    v[0] * w[0] + v[1] * w[1] + v[2] * w[2]
}

fn less3(v: I3, w: I3) -> I3 {
    [v[0] - w[0], v[1] - w[1], v[2] - w[2]]
}

/// A plane through a displacement `d`, `normal.d = height`, based at `point`.
#[derive(Clone, Copy, Debug)]
pub struct Section {
    /// The base point, moving along the edge.
    pub point: Vec3<Jet2>,
    /// The plane's normal.
    pub normal: Vec3<Jet2>,
    /// Its height over `point`.
    pub height: Jet2,
}

impl Section {
    /// A normal section of an edge: its point and tangent.
    #[must_use]
    pub fn edge(point: Vec3<Jet2>, tangent: Vec3<Jet2>) -> Self {
        Self {
            point,
            normal: tangent,
            height: c(0.0),
        }
    }

    /// A third face's plane (through `origin`, normal `normal`) at the vertex `point`.
    #[must_use]
    pub fn corner(point: Vec3, origin: Vec3, normal: Vec3) -> Self {
        let (point, normal) = (fixed(point), fixed(normal));
        Self {
            point,
            normal,
            height: (fixed(origin) - point).dot(normal),
        }
    }

    fn equations(
        self,
        a: &Axial,
        b: &Axial,
        d: Vec3<Jet2>,
    ) -> Option<([Jet2; 3], [Vec3<Jet2>; 3])> {
        let x = self.point + d;
        let (fa, ga, _) = evaluate(a, x)?;
        let (fb, gb, _) = evaluate(b, x)?;
        Some((
            [fa, fb, self.normal.dot(d) - self.height],
            [ga, gb, self.normal],
        ))
    }
}

/// A proved meeting: its distance from the section's point, enclosed, and whether both
/// surfaces cross the section transversely there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Meeting {
    /// `|d|`, enclosed.
    pub distance: Ivl,
    /// The two gradients and the section's normal proved independent.
    pub transverse: bool,
}

/// Columns of the three gradients as numbers (the Jacobian in `d`).
fn columns(g: &[Vec3<Jet2>; 3]) -> [[f64; 3]; 3] {
    let [a, b, n] = g.map(|v| values(v).map(Ivl::mid));
    [[a[0], b[0], n[0]], [a[1], b[1], n[1]], [a[2], b[2], n[2]]]
}

/// Proves one meeting of `a` and `b` for every section in `over`: one displacement box
/// holds every section's root. `mid` and `dt` give the mean-value enclosures about the
/// piece's middle (their rates hold the displacement fixed, as Krawczyk's value needs).
/// `None` where Newton does not settle, the box is not proved, or a cone's nappe is not
/// proved its own: no meeting, never a separation.
#[must_use]
pub fn meet(a: &Axial, b: &Axial, over: Section, mid: Section, dt: Ivl) -> Option<Meeting> {
    let at = |y: [f64; 3]| -> Result<_, core::convert::Infallible> {
        Ok(mid
            .equations(a, b, fixed(Vec3::new(y[0], y[1], y[2])))
            .map(|(f, g)| (f.map(|v| v.f.mid()), columns(&g))))
    };
    let root = newton([0.0; 3], at).ok()??;
    let (_, j) = at(root).ok()??;
    let inverse = j.inverse_of_columns()?;
    let value = |y: I3| -> Result<_, core::convert::Infallible> {
        let d = enclosed(y);
        Ok(over
            .equations(a, b, d)
            .zip(mid.equations(a, b, d))
            .map(|((f, _), (m, _))| {
                [
                    mean_value(f[0], m[0], dt),
                    mean_value(f[1], m[1], dt),
                    mean_value(f[2], m[2], dt),
                ]
            }))
    };
    let jacobian = |y: I3| -> Result<_, core::convert::Infallible> {
        Ok(over.equations(a, b, enclosed(y)).map(|(_, g)| {
            let [ga, gb, n] = g.map(values);
            [
                [ga[0], gb[0], n[0]],
                [ga[1], gb[1], n[1]],
                [ga[2], gb[2], n[2]],
            ]
        }))
    };
    let root = krawczyk(root, inverse, value, jacobian).ok()??;
    let x = over.point + enclosed(root);
    let ((_, ga, ra), (_, gb, rb)) = (evaluate(a, x)?, evaluate(b, x)?);
    if !(ra.f.lo >= 0.0 && rb.f.lo >= 0.0) {
        return None;
    }
    let squared = root.into_iter().fold(Ivl::from(0.0), |sum, x| {
        let m = Ivl::new(x.mig(), x.mag());
        sum + m * m
    });
    let distance = squared.sqrt();
    if !distance.is_finite() {
        return None;
    }
    Some(Meeting {
        distance,
        transverse: excludes_zero(ga.cross(gb).dot(over.normal).f),
    })
}

/// How two surfaces beside an edge stand, decided once for the whole edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pair {
    /// They meet on a line.
    Line,
    /// One surface, within the tolerance.
    One,
    /// Parallel and apart: they meet nowhere.
    Apart,
}

/// How two quadrics that are parallel surfaces stand: two spheres about one centre, or two
/// cones on one axis direction (the same, or its exact negation) at one slope along it,
/// exactly. Their radii differ by one radial gap `g` at every height and the second's
/// centre or axis lies `e` off the first's, so the surfaces lie between `|g| / sqrt(1 +
/// t^2) - e` and `|g| + e` apart along their normals: [`Pair::One`] where `|g| + e <= tol`,
/// [`Pair::Apart`] where `|g| / sqrt(1 + t^2) > tol + e`, on outward enclosures. `None` for
/// any other pair, a gap between those bounds, or `e` past the tolerance ([`meet`] decides
/// it). Coaxial cones a small angle apart (a half drafted 0.3 degrees) meet and are not
/// decided here.
#[must_use]
pub fn quadric_pair(a: &Axial, b: &Axial, tol: f64) -> Option<Pair> {
    let i = Ivl::from;
    let (gap, scale, off) = match (*a, *b) {
        (
            Axial::Sphere {
                centre: ca,
                radius: ra,
            },
            Axial::Sphere {
                centre: cb,
                radius: rb,
            },
        ) => {
            let v = less3(i3(cb), i3(ca));
            (i(rb) - i(ra), i(1.0), dot3(v, v).sqrt())
        }
        (
            Axial::Cone {
                origin: oa,
                axis: aa,
                radius: ra,
                slope: ta,
            },
            Axial::Cone {
                origin: ob,
                axis: ab,
                radius: rb,
                slope: tb,
            },
        ) => {
            let sense = if ab == aa {
                1.0
            } else if ab == -aa {
                -1.0
            } else {
                return None;
            };
            if tb * sense != ta {
                return None;
            }
            let axis = i3(aa);
            let v = less3(i3(ob), i3(oa));
            let z = dot3(v, axis);
            let perp = less3(v, axis.map(|x| x * z));
            // at height h on the first's axis the radii are ra + ta h and rb + ta (h - z)
            let slope = i(ta) * i(ta) * dot3(axis, axis);
            (
                i(rb) - i(ta) * z - i(ra),
                (i(1.0) + slope).sqrt(),
                dot3(perp, perp).sqrt(),
            )
        }
        _ => return None,
    };
    let e = off.hi;
    if !(e.is_finite() && gap.is_finite()) || e > tol {
        return None;
    }
    if round_up(gap.mag() + e) <= tol {
        Some(Pair::One)
    } else if (i(gap.mig()) / scale).lo > round_up(tol + e) {
        Some(Pair::Apart)
    } else {
        None
    }
}

#[cfg(test)]
mod tests;
