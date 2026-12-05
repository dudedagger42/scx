// Written for solidcorex. Apache-2.0.
//! A round's end rows from its geometry, whether its spine is a line, and its least normal
//! curvature along its end row (the pin's `curved.rs` `geometric_rows`, `line_spine` and
//! `round_row_k`, the fork's `sm_SbGeometricRows`, `sm_SbLineSpine` and `sm_SbRoundRowK`).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_algo::bernstein::{Bernstein2, Bounded, Nonneg};
use scx_num::vector3d::{Point3, Vec3, sqrt};

use super::super::{HomNet, algebra};
use super::{DEPTH, Strict, certified_sign, comps, det_with, first_form, why};
use crate::corner::curved::certify::CurvedFillWhy;
use crate::fill::{FillError, defect};
use crate::planar_fill::certify::fundamentals;
use crate::setback::spring_on::{CurvedFace, SpringFace};

/// A homogeneous point's Euclidean point.
fn pt(h: [f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// `a + s b`, componentwise.
fn plus(a: [f64; 4], b: [f64; 4], s: f64) -> [f64; 4] {
    let mut o = a;
    for (oc, bc) in o.iter_mut().zip(b) {
        *oc += s * bc;
    }
    o
}

/// Component `c` of a homogeneous Bezier row as a one-variable polynomial.
fn component(row: &[[f64; 4]], c: usize) -> Result<Bernstein2, FillError> {
    let coefficients = row
        .iter()
        .map(|h| h.get(c).copied().ok_or(defect("a homogeneous point")))
        .collect::<Result<Vec<f64>, FillError>>()?;
    line(coefficients)
}

/// A homogeneous Bezier row at `t` (the pin's `row_middle` at `t = 1/2`).
fn hom_at(row: &[[f64; 4]], t: f64) -> Result<[f64; 4], FillError> {
    let mut h = [0.0; 4];
    for (c, hc) in h.iter_mut().enumerate() {
        *hc = component(row, c)?.eval(0.0, t);
    }
    Ok(h)
}

/// Sets component `c` of each point of `row` to the coefficients of `b`, plus `shift`.
fn set_component(row: &mut [[f64; 4]], c: usize, b: &Bernstein2, shift: f64) {
    for (h, &x) in row.iter_mut().zip(b.coefficients()) {
        if let Some(slot) = h.get_mut(c) {
            *slot = shift + x;
        }
    }
}

/// The circumcentre of three points, `None` where they are collinear (the pin's
/// `circumcentre`).
fn circumcentre(a: Point3, m: Point3, b: Point3) -> Option<Point3> {
    let a0 = a - b;
    let b0 = m - b;
    let axb = a0.cross(b0);
    let axb2 = axb.dot(axb);
    if !(axb2 > 0.0) {
        return None;
    }
    Some(b + (b0 * a0.dot(a0) - a0 * b0.dot(b0)).cross(axb) * (0.5 / axb2))
}

/// A one-variable Bernstein polynomial (degree `(0, n)`).
fn line(c: Vec<f64>) -> Result<Bernstein2, FillError> {
    let n = c
        .len()
        .checked_sub(1)
        .ok_or(defect("an empty polynomial"))?;
    Bernstein2::new(0, n, c).map_err(algebra)
}

/// A unit vector, or the refusal `not`.
fn unit(v: Vec3, not: CurvedFillWhy) -> Result<Vec3, FillError> {
    v.normalized()
        .map(scx_num::math::UnitVec3::as_vec)
        .ok_or_else(|| why(not))
}

/// A round's end rows from its geometry (the pin's `geometric_rows`; owner, section 24):
/// `j0` and `j1` (its row at its end and its derivative across, of degree `q`) give way to
/// its end section as the rational quadratic arc about its ball's centre (raised to the degree
/// of the derivative's) and its derivative across the end `T + beta(t) V(t)` in the round's
/// tangent plane (`T` the unit normal of the section's plane toward the rails' increasing
/// parameter, `V` the arc's homogeneous tangent, `beta` linear, set so that it runs along the
/// rails at the ends): two parametrizations of one round give the same rows. `round` names
/// the round in a refusal.
///
/// # Errors
///
/// [`CurvedFillWhy::SectionNotArc`], [`CurvedFillWhy::SectionTooWide`] and
/// [`CurvedFillWhy::RailTurnsBack`].
pub(crate) fn geometric_rows(
    j0: &[[f64; 4]],
    j1: &[[f64; 4]],
    round: usize,
) -> Result<[Vec<[f64; 4]>; 2], FillError> {
    let not_arc = CurvedFillWhy::SectionNotArc { round };
    let (Some(&first), Some(&last)) = (j0.first(), j0.last()) else {
        return Err(defect("a round's end row"));
    };
    let q = j0.len() - 1;
    let (a, m, b) = (pt(first), pt(hom_at(j0, 0.5)?), pt(last));
    let c = circumcentre(a, m, b).ok_or_else(|| why(not_arc))?;
    let rr = (a - c).length();
    let ua = unit(a - c, not_arc)?;
    let ub = unit(b - c, not_arc)?;
    let cos = ua.dot(ub);
    if !(cos > -1.0 + 1.0e-9) {
        return Err(why(CurvedFillWhy::SectionTooWide { round }));
    }
    let mut t = unit(ua.cross(ub), not_arc)?;
    // T toward the round's rails' increasing parameter (its raw derivative along, at the
    // middle)
    let dm = hom_at(j1, 0.5)?;
    let dx = Vec3::new(
        dm[0] - dm[3] * m.x,
        dm[1] - dm[3] * m.y,
        dm[2] - dm[3] * m.z,
    );
    if dx.dot(t) < 0.0 {
        t *= -1.0;
    }
    let w1 = sqrt(0.5 * (1.0 + cos));
    let p1 = c + (ua + ub) * (rr / (1.0 + cos));
    // the arc, degree 2, and its homogeneous tangent V = w H' - w' H (spatial, degree 3)
    let comp = |x: [f64; 3]| [x[0], x[1] * w1, x[2]];
    let hc: [Bernstein2; 4] = [
        line(comp([a.x, p1.x, b.x]).to_vec())?,
        line(comp([a.y, p1.y, b.y]).to_vec())?,
        line(comp([a.z, p1.z, b.z]).to_vec())?,
        line(vec![1.0, w1, 1.0])?,
    ];
    let w = &hc[3];
    let mut sv = Vec::with_capacity(3);
    for hcc in hc.iter().take(3) {
        sv.push(
            w.mul(&hcc.deriv_v())
                .and_then(|s| s.sub(&w.deriv_v().mul(hcc)?))
                .map_err(algebra)?,
        );
    }
    // the derivative across the end: T + beta(t) V(t), beta's ends set so that it runs along
    // the rails there (the raw derivative's direction at each rail end)
    let mut beta = [0.0; 2];
    for (e, be) in beta.iter_mut().enumerate() {
        let col = if e == 0 { 0 } else { q };
        let (Some(&h0), Some(&h1)) = (j0.get(col), j1.get(col)) else {
            return Err(defect("a round's end row"));
        };
        let p0 = pt(h0);
        let d1 = Vec3::new(
            h1[0] - h1[3] * p0.x,
            h1[1] - h1[3] * p0.y,
            h1[2] - h1[3] * p0.z,
        );
        let at = |s: &Bernstein2| -> Result<f64, FillError> {
            let c = s.coefficients();
            let i = if e == 0 { 0 } else { c.len() - 1 };
            c.get(i).copied().ok_or(defect("an arc's tangent"))
        };
        let [s0, s1, s2] = sv.as_slice() else {
            return Err(defect("an arc's tangent"));
        };
        let v0 = Vec3::new(at(s0)?, at(s1)?, at(s2)?);
        let along = d1.dot(t);
        if !(along > 0.0) {
            return Err(why(CurvedFillWhy::RailTurnsBack { round }));
        }
        *be = d1.dot(v0) / (v0.dot(v0) * along);
    }
    let beta = line(beta.to_vec())?;
    // beta V's degree
    let deg = sv.first().map_or(0, |s| s.degrees().1) + 1;
    let mut row = vec![[0.0; 4]; deg + 1];
    for (cc, hcc) in hc.iter().enumerate() {
        set_component(&mut row, cc, &hcc.elevate(0, deg).map_err(algebra)?, 0.0);
    }
    let mut across = vec![[0.0; 4]; deg + 1];
    for (cc, (svc, tc)) in sv.iter().zip([t.x, t.y, t.z]).enumerate() {
        set_component(&mut across, cc, &beta.mul(svc).map_err(algebra)?, tc);
    }
    Ok([row, across])
}

/// A face as [`line_spine`] reads it: a plane's normal, or a cylinder's axis through its
/// origin (its offset through the ball's centre not collapsed).
enum SpineRead {
    Plane(Vec3),
    Cylinder(Point3, Vec3),
}

/// Whether a constant round between `faces[0]` (its row's start `ends[0]` on it) and
/// `faces[1]` (`ends[1]`) has a line for its spine (the pin's `line_spine`, by the one
/// classification `classify_blend_spine`): the faces offset through the ball's centre `c`
/// (the circumcentre of the row's ends and middle) meet in a line. That is two planes not
/// parallel; a plane and a cylinder whose axis is parallel to it; or two cylinders with
/// parallel axes, not coaxial; parallel within the pin's angle `tol / reach` (`reach` the
/// ball's radius, or a cylinder's axis point's distance from `c`, at least `tol`). A cylinder
/// whose offset collapses onto its axis (`c` within `tol` of it), a cone or a sphere gives no
/// line; nor does a row whose three points are collinear.
pub(crate) fn line_spine(
    faces: [SpringFace; 2],
    ends: [Point3; 2],
    row: &[[f64; 4]],
    tol: f64,
) -> Result<bool, FillError> {
    let mid = pt(hom_at(row, 0.5)?);
    let Some(c) = circumcentre(ends[0], mid, ends[1]) else {
        return Ok(false);
    };
    let mut reach = tol.max((ends[0] - c).length());
    let mut reads = Vec::with_capacity(2);
    for face in faces {
        let read = match face {
            SpringFace::Plane { normal, .. } => SpineRead::Plane(normal),
            SpringFace::Curved(CurvedFace::Round {
                origin,
                axis,
                slope: 0.0,
                ..
            }) => {
                let u = c - origin;
                let off_axis = (u - axis * u.dot(axis)).length();
                if !(off_axis > tol) {
                    return Ok(false);
                }
                reach = reach.max(u.length());
                SpineRead::Cylinder(origin, axis)
            }
            SpringFace::Curved(_) => return Ok(false),
        };
        reads.push(read);
    }
    let ang_tol = tol / reach.max(tol);
    Ok(match reads.as_slice() {
        [SpineRead::Plane(a), SpineRead::Plane(b)] => a.cross(*b).length() > ang_tol,
        [SpineRead::Plane(n), SpineRead::Cylinder(_, a)]
        | [SpineRead::Cylinder(_, a), SpineRead::Plane(n)] => n.dot(*a).abs() <= ang_tol,
        [SpineRead::Cylinder(pa, a), SpineRead::Cylinder(pb, b)] => {
            // coaxial: the second's axis point within `tol` of the first's axis
            let d = *pb - *pa;
            let apart = (d - *a * d.dot(*a)).length() > tol;
            a.cross(*b).length() <= ang_tol && apart
        }
        _ => false,
    })
}

/// A round's least normal curvature along its end row, II with the unit normal toward `e`'s
/// side, to rounding (the pin's `round_row_k`; the owner's ruling (a), the rounds' part of
/// `k`). `jets` are its jets there to order 2, the row a circular arc about the ball's centre
/// `C`, radius `r`: its unit normal `(P - C) / r` exactly. On the degree 2 net with those
/// jets at `u = 0` restricted to `u = 0`, `k` is a certified lower bound where
/// `s w^4 r (l, m, n) - k sigma Dc J` is positive semidefinite on the row (`sigma Dc =
/// |det(H, Hs, Ht, (H_xyz - w C, 0))|`, `s` the side of `o`); the largest such `k` (bisection
/// to `1e-13` of it, each step certified) is taken, 0 where the row is certified not concave.
/// An end on a plane face is exactly 0 along its rail (`plane_end`); a round whose spine is a
/// line (`line`), a cylinder, is 0 along its rails everywhere.
///
/// # Errors
///
/// [`CurvedFillWhy::SectionNotArc`], [`CurvedFillWhy::SectionAcrossAxis`] and
/// [`CurvedFillWhy::CurvatureUnbounded`].
pub(crate) fn round_row_k(
    jets: [&[[f64; 4]]; 3],
    e: Vec3,
    plane_end: [bool; 2],
    line_spine: bool,
    round: usize,
) -> Result<f64, FillError> {
    let not_arc = || why(CurvedFillWhy::SectionNotArc { round });
    let [j0, j1, j2] = jets;
    let q = j0.len().checked_sub(1).ok_or(defect("a round's end row"))?;
    if j1.len() != q + 1 || j2.len() != q + 1 {
        return Err(defect("a round's jets"));
    }
    let mut pts = Vec::with_capacity(3 * (q + 1));
    pts.extend_from_slice(j0);
    pts.extend(j0.iter().zip(j1).map(|(&h, &hs)| plus(h, hs, 0.5)));
    pts.extend(
        j0.iter()
            .zip(j1)
            .zip(j2)
            .map(|((&h, &hs), &hss)| plus(plus(h, hs, 1.0), hss, 0.5)),
    );
    let net = HomNet { p: 2, q, pts };
    // the arc's centre: the circumcentre of its ends and its middle
    let at = |t: f64| hom_at(j0, t).map(pt);
    let (a0, am, a1) = (at(0.0)?, at(0.5)?, at(1.0)?);
    let c = circumcentre(a0, am, a1).ok_or_else(not_arc)?;
    let r = (a0 - c).length();
    let h = comps(&net)?.map(Bounded::exact);
    let w = &h[3];
    let su: [Bounded; 3] = [
        h[0].add_scaled(w, -c.x).map_err(algebra)?,
        h[1].add_scaled(w, -c.y).map_err(algebra)?,
        h[2].add_scaled(w, -c.z).map_err(algebra)?,
    ];
    // the restriction to u = 0: its first coefficients, within the same bound
    let row = |t: &Bounded| -> Result<Bounded, FillError> {
        let (_, dv) = t.f.degrees();
        let c = t.f.coefficients().get(..=dv).ok_or(defect("a row"))?;
        let f = Bernstein2::new(0, dv, c.to_vec()).map_err(algebra)?;
        Ok(Bounded { f, err: t.err })
    };
    let mul = |a: &Bounded, b: &Bounded| a.mul(b).map_err(algebra);
    {
        // on the sphere about C of radius r along the row (the section a circular arc)
        let mut sq = Bernstein2::constant(0.0);
        for u in &su {
            let ru = row(u)?.f;
            sq = sq
                .add_scaled(&ru.mul(&ru).map_err(algebra)?, 1.0)
                .map_err(algebra)?;
        }
        let rw = row(w)?.f;
        let r2 = rw.mul(&rw).map_err(algebra)?;
        let scale = sq.max_abs_coefficient() + r * r * r2.max_abs_coefficient();
        sq = sq.add_scaled(&r2, -r * r).map_err(algebra)?;
        if sq.max_abs_coefficient() > 1.0e-11 * scale {
            return Err(not_arc());
        }
    }
    let f = fundamentals(&net, e)?;
    let dc = row(&det_with(&h, &su)?)?;
    let o = row(&f[3])?;
    let s = certified_sign(&o, Strict::PLAIN);
    let sigma = certified_sign(&dc, Strict::PLAIN);
    if s == 0.0 || sigma == 0.0 {
        return Err(why(CurvedFillWhy::SectionAcrossAxis { round }));
    }
    let jj = first_form(&h)?;
    let w4 = row(&mul(&mul(w, w)?, &mul(w, w)?)?)?;
    let mut sa = Vec::with_capacity(3);
    let mut sb = Vec::with_capacity(3);
    for (fk, jk) in f.iter().zip(&jj) {
        sa.push(mul(&w4, &row(fk)?)?.scale(s * r));
        sb.push(mul(&dc, &row(jk)?)?.scale(sigma));
    }
    // an end on a PLANE face: the round is G1 to the plane along its rail, so its (rail,
    // rail) and (rail, across) entries are 0 at that end exactly (Meusnier); a line spine's
    // round, a cylinder, has them 0 all along (0 exactly: the bound still holds)
    let zeroed = |t: &Bounded| -> Result<Bounded, FillError> {
        let (du, dv) = t.f.degrees();
        let mut c = t.f.coefficients().to_vec();
        if line_spine {
            c.fill(0.0);
        } else {
            if plane_end[0]
                && let Some(x) = c.first_mut()
            {
                *x = 0.0;
            }
            if plane_end[1]
                && let Some(x) = c.last_mut()
            {
                *x = 0.0;
            }
        }
        let f = Bernstein2::new(du, dv, c).map_err(algebra)?;
        Ok(Bounded { f, err: t.err })
    };
    for sak in sa.iter_mut().take(2) {
        *sak = zeroed(sak)?;
    }
    // whether sA - k sB is certified positive semidefinite on the row
    let certified = |k: f64| -> Result<bool, FillError> {
        let mut cm = Vec::with_capacity(3);
        let mut dt = [0.0; 3];
        for ((a, b), d) in sa.iter().zip(&sb).zip(&mut dt) {
            cm.push(a.add_scaled(b, -k).map_err(algebra)?);
            *d = a.f.max_abs_coefficient() + k.abs() * b.f.max_abs_coefficient();
        }
        let [c11, c12, c22] = cm.as_slice() else {
            return Err(defect("a curvature"));
        };
        let [d11, d12, d22] = dt;
        let disc = mul(c11, c22)?
            .add_scaled(&mul(c12, c12)?, -1.0)
            .map_err(algebra)?;
        Ok(c11.nonneg(1.0e-12 * d11, DEPTH) == Nonneg::Proved
            && c22.nonneg(1.0e-12 * d22, DEPTH) == Nonneg::Proved
            && disc.nonneg(1.0e-12 * (d11 * d22 + d12 * d12), DEPTH) == Nonneg::Proved)
    };
    if certified(0.0)? {
        return Ok(0.0);
    }
    let mut lo = -1.0 / r;
    let mut hi = 0.0;
    for _ in 0..64 {
        if certified(lo)? {
            break;
        }
        hi = lo;
        lo *= 2.0;
    }
    if !certified(lo)? {
        return Err(why(CurvedFillWhy::CurvatureUnbounded { round }));
    }
    while hi - lo > 1.0e-13 * lo.abs() {
        let mid = 0.5 * (lo + hi);
        if certified(mid)? {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(lo)
}
