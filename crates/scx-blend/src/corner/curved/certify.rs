// Written for solidcorex. Apache-2.0.
//! The certificate of a setback fill beside curved faces (#2343; the pin's
//! `blend_setback/curved.rs` `net_monotone`, `containment_curved` and the convexity rows of
//! `graph_g1_curved`, the owner's ruling (a) on smlib#85 at `k = 0`), proved on the patch
//! [`scx_make::n_sided_tangent`] made rather than shaped into it: every patch one rational
//! Bezier span whose net never turns back, inside every face of the corner, and bending one
//! way, away from the corner's axis.
//!
//! **Contained.** Each face's implicit form at a patch, signed so that it is not negative on
//! the fill's side (in the material at a convex corner, out of it at a concave one), about
//! the corner's vertex, with `U = H_xyz - w o`: a plane's `U . n`; a cylinder's or cone's
//! `|U - h z|^2 - (r w + k h)^2`, `h = U . z` (its radius `r w + k h` certified positive over
//! the patch, so the form's sign is the distance's); a sphere's `|U|^2 - r^2 w^2`. It is
//! decided from Bernstein coefficients, halved up to [`DEPTH`] times, to [`SLACK`] of its
//! scale. Along the patch's side on the face (the spring's half) the form vanishes to second
//! order, the patch G1 to the face there: its two outer lines of coefficients are rounding
//! (within [`DROPPED`] of its scale), set to zero, and the form divided by the square of the
//! side's distance (exact in Bernstein form); the quotient is decided instead (the pin's
//! division by `v^2`).
//!
//! **Bent one way.** With `l`, `m`, `n` and `o` the second fundamental form and the axis's
//! determinants of the homogeneous patch ([`crate::planar_fill`]'s certificate's), `o`
//! one-signed (`s`), `s l`, `s n` and `l n - m^2` not negative: the patch's second form is
//! semidefinite, curving away from the axis `e` (the faces' outward normals at the vertex
//! summed, into the material at a convex corner). This is ruling (a) where `k = 0`: no face
//! curved against the fill. Along a side on a plane, `l` and `m` (or `n` and `m` across `u`)
//! vanish identically and are set to zero there, as between planes.
//!
//! **Refused.** A corner where a curved face bends against the fill (a bore at a convex
//! corner: `k < 0`, the pin's normal-field certificate, not yet ported) is
//! [`CurvedFillWhy::ConcaveFace`] before any patch is read.

use scx_algo::bernstein::{Bernstein2, Nonneg};
use scx_brep::{Brep, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, net_turns_back};

use super::super::quadric_ball::Quadric;
use super::CurvedCorner;

/// How many times a piece is halved each way (the pin's `GRAPH_DEPTH`).
const DEPTH: usize = 6;

/// The slack a form may fall below zero, relative to its scale (the pin's `1e-12`).
const SLACK: f64 = 1.0e-12;

/// The size, relative to its scale, of a form's coefficients on a side of the patch lying
/// on the face, read as rounding (the pin's `1e-11`).
const DROPPED: f64 = 1.0e-11;

/// Why a fill beside curved faces is not certified.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CurvedFillWhy {
    /// A curved face bends against the fill (`k < 0`): its certificate by the faces' normal
    /// field is not ported.
    ConcaveFace {
        /// The face.
        face: FaceId,
    },
    /// The faces' normals at the vertex sum to no axis.
    NoAxis,
    /// A patch is not one rational Bezier span of positive weights.
    Span {
        /// The patch, in the fill's order of faces.
        patch: usize,
    },
    /// A patch's control net turns back.
    TurnsBack {
        /// The patch.
        patch: usize,
    },
    /// A patch is not proved inside a face.
    Outside {
        /// The patch.
        patch: usize,
        /// The face.
        face: FaceId,
    },
    /// A patch is not proved to bend one way, away from the corner's axis.
    Bent {
        /// The patch.
        patch: usize,
    },
    /// A round's end section is not a circular arc (its ends and middle collinear, or off
    /// the sphere about their circumcentre).
    SectionNotArc {
        /// The round, in the fill's order.
        round: usize,
    },
    /// A round's end section turns through a half circle or more.
    SectionTooWide {
        /// The round.
        round: usize,
    },
    /// A rail turns back against its round's end section's plane.
    RailTurnsBack {
        /// The round.
        round: usize,
    },
    /// A round's end row crosses the corner's axis or its ball's centre (no certified sign).
    SectionAcrossAxis {
        /// The round.
        round: usize,
    },
    /// No curvature bound of a round's end row is certified.
    CurvatureUnbounded {
        /// The round.
        round: usize,
    },
    /// A spring half's tangent does not agree with its round's at the rail end.
    SpringUnmatched {
        /// The half, in the fill's order.
        side: usize,
    },
    /// A spring half's weight would not stay positive at the base point.
    SpringWeight {
        /// The half.
        side: usize,
    },
}

impl CurvedFillWhy {
    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::ConcaveFace { .. } => "curved_fill_concave_face",
            Self::NoAxis => "curved_fill_no_axis",
            Self::Span { .. } => "curved_fill_span",
            Self::TurnsBack { .. } => "curved_fill_turns_back",
            Self::Outside { .. } => "curved_fill_outside",
            Self::Bent { .. } => "curved_fill_bent",
            Self::SectionNotArc { .. } => "curved_fill_section_not_arc",
            Self::SectionTooWide { .. } => "curved_fill_section_too_wide",
            Self::RailTurnsBack { .. } => "curved_fill_rail_turns_back",
            Self::SectionAcrossAxis { .. } => "curved_fill_section_across_axis",
            Self::CurvatureUnbounded { .. } => "curved_fill_curvature_unbounded",
            Self::SpringUnmatched { .. } => "curved_fill_spring_unmatched",
            Self::SpringWeight { .. } => "curved_fill_spring_weight",
        }
    }
}

impl core::fmt::Display for CurvedFillWhy {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::ConcaveFace { .. } => {
                write!(
                    f,
                    "a curved face bends against the fill (not yet certified)"
                )
            }
            Self::NoAxis => write!(f, "the faces' normals at the vertex sum to no axis"),
            Self::Span { patch } => {
                write!(
                    f,
                    "patch {patch} is not one Bezier span of positive weights"
                )
            }
            Self::TurnsBack { patch } => write!(f, "patch {patch}'s control net turns back"),
            Self::Outside { patch, .. } => {
                write!(f, "patch {patch} is not proved inside the corner's faces")
            }
            Self::Bent { patch } => write!(f, "patch {patch} is not proved to bend one way"),
            Self::SectionNotArc { round } => {
                write!(f, "round {round}'s end section is not a circular arc")
            }
            Self::SectionTooWide { round } => {
                write!(f, "round {round}'s end section turns through a half circle")
            }
            Self::RailTurnsBack { round } => write!(f, "a rail of round {round} turns back"),
            Self::SectionAcrossAxis { round } => {
                write!(f, "round {round}'s end row has no certified side")
            }
            Self::CurvatureUnbounded { round } => {
                write!(
                    f,
                    "no curvature bound of round {round}'s end row is certified"
                )
            }
            Self::SpringUnmatched { side } => {
                write!(f, "spring half {side} cannot be matched to its round's end")
            }
            Self::SpringWeight { side } => {
                write!(f, "spring half {side}'s weight would not stay positive")
            }
        }
    }
}

impl core::error::Error for CurvedFillWhy {}

/// Whether `faces` of `sheet`, a fill of `corner`'s hole, are certified (module docs).
///
/// # Errors
///
/// The first certificate not proved, in the order of the module docs.
pub(crate) fn certify(
    corner: &CurvedCorner,
    sheet: &Brep,
    faces: &[FaceId],
) -> Result<(), CurvedFillWhy> {
    let s = corner.s;
    for &(face, q) in &corner.forms {
        let sign = match q {
            Quadric::Plane { .. } => continue,
            Quadric::Round { sign, .. } | Quadric::Sphere { sign, .. } => sign,
        };
        if !(sign * s > 0.0) {
            return Err(CurvedFillWhy::ConcaveFace { face });
        }
    }
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let mut sum = zero;
    for (_, q) in &corner.forms {
        sum += q.normal(zero).ok_or(CurvedFillWhy::NoAxis)?;
    }
    let e = (sum * -s)
        .normalized()
        .ok_or(CurvedFillWhy::NoAxis)?
        .as_vec();
    for (patch, &f) in faces.iter().enumerate() {
        let span = CurvedFillWhy::Span { patch };
        let Some(Surface::Nurbs(n)) = sheet.face(f).map(scx_brep::Face::surface) else {
            return Err(span);
        };
        if net_turns_back(n) {
            return Err(CurvedFillWhy::TurnsBack { patch });
        }
        let form = n.bernstein_over(&n.domain()).map_err(|_| span)?;
        let w = form
            .weight()
            .cloned()
            .unwrap_or_else(|| Bernstein2::constant(1.0));
        if !w.coefficients().iter().all(|&x| x > 0.0) {
            return Err(span);
        }
        let [x, y, z] = form.coordinates() else {
            return Err(span);
        };
        let at = corner.at;
        let h = about(&[x, y, z], &w, at).ok_or(span)?;
        let mut planes = [false; 4];
        for &(face, q) in &corner.forms {
            let outside = CurvedFillWhy::Outside { patch, face };
            let (g, scale) = implicit(&h, &q, s).ok_or(outside)?;
            let (g, on) = off_side(&g, scale).ok_or(outside)?;
            if let (Some(side), Quadric::Plane { .. }) = (on, q)
                && let Some(slot) = planes.get_mut(side)
            {
                *slot = true;
            }
            if g.nonneg(SLACK * scale, DEPTH) != Nonneg::Proved {
                return Err(outside);
            }
        }
        if !bends_one_way(&h, e, planes).unwrap_or(false) {
            return Err(CurvedFillWhy::Bent { patch });
        }
    }
    Ok(())
}

/// The homogeneous patch `(w P - w at, w)`: about the vertex `at`.
fn about(xyz: &[&Bernstein2; 3], w: &Bernstein2, at: Point3) -> Option<[Bernstein2; 4]> {
    let [x, y, z] = *xyz;
    let moved = |c: &Bernstein2, a: f64| c.add_scaled(w, -a).ok();
    Some([moved(x, at.x)?, moved(y, at.y)?, moved(z, at.z)?, w.clone()])
}

/// The face's implicit form at the patch `h` (about the vertex), not negative on the fill's
/// side (`s`), and its scale (module docs). `None` where a cone's radius is not proved
/// positive over the patch, or the algebra fails.
fn implicit(h: &[Bernstein2; 4], q: &Quadric, s: f64) -> Option<(Bernstein2, f64)> {
    let [x, y, z, w] = h;
    let u = |o: Vec3| -> Option<[Bernstein2; 3]> {
        Some([
            x.add_scaled(w, -o.x).ok()?,
            y.add_scaled(w, -o.y).ok()?,
            z.add_scaled(w, -o.z).ok()?,
        ])
    };
    let dot = |a: &[Bernstein2; 3], d: Vec3| -> Option<Bernstein2> {
        Bernstein2::constant(0.0)
            .add_scaled(&a[0], d.x)
            .ok()?
            .add_scaled(&a[1], d.y)
            .ok()?
            .add_scaled(&a[2], d.z)
            .ok()
    };
    let square = |a: &[Bernstein2; 3]| -> Option<Bernstein2> {
        let mut out = Bernstein2::constant(0.0);
        for c in a {
            out = out.add(&c.mul(c).ok()?).ok()?;
        }
        Some(out)
    };
    let (f, scale) = match *q {
        Quadric::Plane { o, n } => {
            let u = u(o)?;
            let scale = u
                .iter()
                .zip([n.x, n.y, n.z])
                .map(|(c, k)| k.abs() * c.max_abs_coefficient())
                .sum();
            (dot(&u, n)?, scale)
        }
        Quadric::Round { o, z, r, k, sign } => {
            let u = u(o)?;
            let along = dot(&u, z)?;
            let radial = [
                u[0].add_scaled(&along, -z.x).ok()?,
                u[1].add_scaled(&along, -z.y).ok()?,
                u[2].add_scaled(&along, -z.z).ok()?,
            ];
            let rho = w.scale(r).add_scaled(&along, k).ok()?;
            if !rho.coefficients().iter().all(|&c| c > 0.0) {
                return None;
            }
            let (a, b) = (square(&radial)?, rho.mul(&rho).ok()?);
            let scale = a.max_abs_coefficient() + b.max_abs_coefficient();
            (a.sub(&b).ok()?.scale(sign), scale)
        }
        Quadric::Sphere { o, r, sign } => {
            let u = u(o)?;
            let (a, b) = (square(&u)?, w.mul(w).ok()?.scale(r * r));
            let scale = a.max_abs_coefficient() + b.max_abs_coefficient();
            (a.sub(&b).ok()?.scale(sign), scale)
        }
    };
    Some((f.scale(-s), scale))
}

/// `g` turned so that side `side` of the square (0 `v = 0`, 1 `v = 1`, 2 `u = 0`, 3 `u = 1`)
/// is its `v = 1`.
fn to_top(g: &Bernstein2, side: usize) -> Bernstein2 {
    match side {
        0 => g.flip_v(),
        2 => g.transpose_uv().flip_v(),
        3 => g.transpose_uv(),
        _ => g.clone(),
    }
}

/// [`to_top`] undone.
fn from_top(g: &Bernstein2, side: usize) -> Bernstein2 {
    match side {
        0 => g.flip_v(),
        2 => g.flip_v().transpose_uv(),
        3 => g.transpose_uv(),
        _ => g.clone(),
    }
}

/// `g` divided by the square of the distance from the side of the square it vanishes on to
/// second order (module docs), and that side; `g` itself where it vanishes so on none.
/// `None` where the division fails.
fn off_side(g: &Bernstein2, scale: f64) -> Option<(Bernstein2, Option<usize>)> {
    for side in 0..4 {
        let t = to_top(g, side);
        let (du, dv) = t.degrees();
        if dv < 2 {
            continue;
        }
        let top = |j: usize| j + 2 > dv;
        let c = t.coefficients();
        let on = c.chunks(dv + 1).all(|row| {
            row.iter()
                .enumerate()
                .all(|(j, &x)| !top(j) || x.abs() <= DROPPED * scale)
        });
        if !on {
            continue;
        }
        let mut kept = c.to_vec();
        for row in kept.chunks_mut(dv + 1) {
            for (j, x) in row.iter_mut().enumerate() {
                if top(j) {
                    *x = 0.0;
                }
            }
        }
        // the first quotient's column at `v = 1` is the zeroed one next to the top, times
        // `dv`: zero too, so `1 - v` divides it again
        let q = Bernstein2::new(du, dv, kept).ok()?.div_v1()?.div_v1()?;
        return Some((q, Some(side)));
    }
    Some((g.clone(), None))
}

/// Whether the patch `h` bends one way, away from `e` (module docs), `planes` marking its
/// sides on planes. `None` where the algebra fails.
fn bends_one_way(h: &[Bernstein2; 4], e: Vec3, planes: [bool; 4]) -> Option<bool> {
    let du = |r: &[Bernstein2; 4]| r.each_ref().map(Bernstein2::deriv_u);
    let dv = |r: &[Bernstein2; 4]| r.each_ref().map(Bernstein2::deriv_v);
    let (hu, hv) = (du(h), dv(h));
    let (huu, huv, hvv) = (du(&hu), dv(&hu), dv(&hv));
    let axis = [e.x, e.y, e.z, 0.0].map(Bernstein2::constant);
    let minors = Bernstein2::det4_minors([h, &hu, &hv]).ok()?;
    let along = |[a, b, c, d]: &[Bernstein2; 4]| Bernstein2::det4_along([a, b, c, d], &minors).ok();
    let (mut l, mut m, mut n, o) = (along(&huu)?, along(&huv)?, along(&hvv)?, along(&axis)?);
    for (side, &on) in planes.iter().enumerate() {
        if !on {
            continue;
        }
        // along a side on a plane the normal is the plane's: the form along it and across
        // it vanish there
        let along_side = if side < 2 { &mut l } else { &mut n };
        *along_side = zero_side(along_side, side)?;
        m = zero_side(&m, side)?;
    }
    let scale = o.max_abs_coefficient();
    let sign = if o.nonneg(SLACK * scale, DEPTH) == Nonneg::Proved {
        1.0
    } else if o.scale(-1.0).nonneg(SLACK * scale, DEPTH) == Nonneg::Proved {
        -1.0
    } else {
        return Some(false);
    };
    let disc = l.mul(&n).ok()?.add_scaled(&m.mul(&m).ok()?, -1.0).ok()?;
    for check in [l.scale(sign), n.scale(sign), disc] {
        let eps = SLACK * check.max_abs_coefficient();
        if check.nonneg(eps, DEPTH) != Nonneg::Proved {
            return Some(false);
        }
    }
    Some(true)
}

/// `f` with its coefficients on side `side` of the square ([`to_top`]'s numbering) set to 0.
fn zero_side(f: &Bernstein2, side: usize) -> Option<Bernstein2> {
    let t = to_top(f, side);
    let (du, dv) = t.degrees();
    let mut c = t.coefficients().to_vec();
    for row in c.chunks_mut(dv + 1) {
        if let Some(x) = row.last_mut() {
            *x = 0.0;
        }
    }
    Some(from_top(&Bernstein2::new(du, dv, c).ok()?, side))
}

#[cfg(test)]
mod tests;
