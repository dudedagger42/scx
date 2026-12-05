// Written for solidcorex. Apache-2.0.
//! [`subdivide_face`]: a face cut along the iso lines of its surface's knots (the pin's
//! `SmBrep::SubdivideFaceAtDiscontinuities` and `subdivide_face_at_knots`, `brep::p10`).
//!
//! The knots are picked by [`KnotLines`]:
//!
//! - [`KnotLines::Every`]: every interior knot of a NURBS surface, both directions (the pin
//!   at `SM_CT_CINFINITY`).
//! - [`KnotLines::UpTo`]: the interior knots whose join ([`knot_joins`], the pin's
//!   `CalculateContinuities`) is at most the given one, on the pin's ladder: by parametric
//!   order first, then geometric (`C0 < G1 < G1G2 < C1 < C1G2 < C2`), a knot no iso line
//!   was read across counting as below all. The joins are read at samples, so the result
//!   is [`Basis::Sampled`], owed
//!   [`Owed::SurfaceClosure`](scx_num::cert::Owed::SurfaceClosure) as theirs are.
//! - [`KnotLines::At`]: the given parameters strictly inside the surface's domain (the
//!   pin's `subdivide_face_at_knots`). On a surface that is not NURBS the iso lines are
//!   those of its exact NURBS image over the face's uv box, which keeps its uv
//!   ([`Surface::to_nurbs`]).
//!
//! Each iso line is the surface's own ([`NurbsSurface::iso`](scx_nurbs_surface::NurbsSurface::iso))
//! across the whole domain, and all of them are imprinted at once ([`imprint_curves`]): the
//! face's edges cut where a line meets them, the lines crossed with each other, the face
//! traced into the regions. An iso line that closes on itself (across a seam: a cylinder's
//! circle at one height) is [`SubdivideUnsupported::ClosedIso`], decided before the imprint,
//! which does not yet give such a line its pcurve in one piece. A
//! surface with no knot picked leaves the body as it was, and the face is the one region,
//! as the pin returns it.
//!
//! Differences from the pin:
//!
//! - The pin's V pass counts the U knots (WR-589); every V knot is cut here, as the pin's
//!   default path does.
//! - The pin first trims and splits the null spans (spans of an edge curve that map to one
//!   point) out of the face's edges, so that its 3-D merge meets the iso lines with them.
//!   The imprint here meets the lines with the edges' pcurves in uv, where such a span
//!   still runs, so nothing is trimmed first.
//! - Joins above C2 are not told apart ([`knot_joins`] reads up to second order), so
//!   [`KnotLines::UpTo`] at [`Join::TOP`] cuts every knot, as the pin's C2 and above do
//!   where a simple knot of a cubic is C2 and no higher.
//! - A surface that is not NURBS has no knots: the pin reads the knots of its NURBS
//!   image, whose joins are smooth across them.

use core::fmt;
use std::borrow::Cow;
use std::sync::Arc;

use scx_boolean::curve_sweep::closes;
use scx_boolean::{BooleanError, Cut, imprint_curves};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, FaceId};
use scx_curve::Curve;
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_nurbs_surface::closure::{Join, knot_joins};
use scx_nurbs_surface::{NurbsSurfaceError, ParamAxis};
use scx_surface::{Surface, SurfaceError};

use crate::remove::NoItems;

/// Which knots of the face's surface to cut along.
#[derive(Debug, Clone, PartialEq)]
pub enum KnotLines<'a> {
    /// Every interior knot.
    Every,
    /// The interior knots whose join is at most this one (module docs).
    UpTo(Join),
    /// These parameters of `u` and of `v`, those strictly inside the domain.
    At {
        /// The `u` parameters.
        u: &'a [f64],
        /// The `v` parameters.
        v: &'a [f64],
    },
}

/// The cut body and the faces the face became.
#[derive(Debug, Clone)]
pub struct Subdivided {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The faces the face became, ascending: the face itself when nothing was cut.
    pub faces: Vec<FaceId>,
    /// The `u` and `v` parameters cut along.
    pub cut: [Vec<f64>; 2],
    /// `None` where the knots picked are exact; [`Basis::Sampled`] where joins picked them.
    pub basis: Option<Basis>,
}

impl Outcome for Subdivided {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why a subdivision is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubdivideRefusal {
    /// The face is not the body's.
    NoFace,
    /// A parameter given is not a finite number.
    NotFinite,
    /// The face has no uv box to take a surface's NURBS image over (its pcurves have no
    /// extent).
    NoBox,
}

impl fmt::Display for SubdivideRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoFace => "no such face in the body",
            Self::NotFinite => "a parameter is not a finite number",
            Self::NoBox => "the face has no uv box",
        })
    }
}

/// What a subdivision does not do yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubdivideUnsupported {
    /// An iso line closes on itself (across a closed direction of the surface, a seam):
    /// the imprint does not yet give such a line its pcurve in one piece.
    ClosedIso,
}

impl fmt::Display for SubdivideUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::ClosedIso => "an iso line closes on itself across the surface's seam",
        })
    }
}

/// Why a subdivision failed.
#[derive(Debug, Clone, PartialEq)]
pub enum SubdivideError {
    /// Refused.
    Refused(SubdivideRefusal),
    /// Not done yet.
    Unsupported(SubdivideUnsupported),
    /// The surface's NURBS image over the face.
    Form(SurfaceError),
    /// An iso line.
    Iso(NurbsSurfaceError),
    /// The imprint of the iso lines.
    Imprint(BooleanError),
}

impl SubdivideError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Form(e) => e.kind(),
            Self::Iso(e) => e.kind(),
            Self::Imprint(e) => e.kind(),
        }
    }
}

impl fmt::Display for SubdivideError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "subdivide a face: {r}"),
            Self::Unsupported(u) => write!(f, "subdivide a face: {u}"),
            Self::Form(e) => write!(f, "subdivide a face: the surface's NURBS form: {e}"),
            Self::Iso(e) => write!(f, "subdivide a face: an iso line: {e}"),
            Self::Imprint(e) => write!(f, "subdivide a face: the imprint: {e}"),
        }
    }
}

impl core::error::Error for SubdivideError {}

impl From<SubdivideRefusal> for SubdivideError {
    fn from(r: SubdivideRefusal) -> Self {
        Self::Refused(r)
    }
}

/// `face` of `body` cut along the iso lines of the knots `lines` picks (module docs), built
/// in `body.edit()` by one imprint.
///
/// # Errors
///
/// - [`SubdivideRefusal`]: a face that is not the body's, a parameter not finite.
/// - [`SubdivideUnsupported::ClosedIso`]: an iso line that closes on itself, decided before
///   the imprint.
/// - [`SubdivideError::Form`]: no NURBS image of a surface that is not NURBS, for
///   [`KnotLines::At`].
/// - [`SubdivideError::Iso`], [`SubdivideError::Imprint`]: the iso lines' and the
///   imprint's own errors.
pub fn subdivide_face(
    body: &Brep,
    face: FaceId,
    lines: &KnotLines<'_>,
    cx: &mut Cx<'_>,
) -> Result<Subdivided, SubdivideError> {
    let Some(f) = body.face(face) else {
        return Err(SubdivideRefusal::NoFace.into());
    };
    if let KnotLines::At { u, v } = lines
        && u.iter().chain(v.iter()).any(|t| !t.is_finite())
    {
        return Err(SubdivideRefusal::NotFinite.into());
    }
    let surface = f.surface();
    let (net, basis) = match (surface, lines) {
        (Surface::Nurbs(n), _) => (Cow::Borrowed(&**n), None),
        (_, KnotLines::At { .. }) => {
            let over = f
                .uv_extent()
                .or_else(|| f.uv_box())
                .ok_or(SubdivideRefusal::NoBox)?;
            (
                Cow::Owned(surface.to_nurbs(&over).map_err(SubdivideError::Form)?),
                None,
            )
        }
        // No knots: nothing to cut.
        _ => return Ok(unchanged(body, face)),
    };
    let mut basis = basis;
    let mut cut: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    for (axis, out) in [ParamAxis::U, ParamAxis::V].into_iter().zip(cut.iter_mut()) {
        let kv = net.knot_vector(axis);
        let (lo, hi) = kv.ends();
        *out = match lines {
            KnotLines::Every => kv
                .breakpoints()
                .map(|(t, _)| t)
                .filter(|&t| lo < t && t < hi)
                .collect(),
            KnotLines::UpTo(most) => {
                let joins = knot_joins(&net, axis);
                basis = Some(joins.basis);
                joins.knots_up_to(*most, false)
            }
            KnotLines::At { u, v } => {
                let given = if axis == ParamAxis::U { u } else { v };
                let mut ts: Vec<f64> = given
                    .iter()
                    .copied()
                    .filter(|&t| lo < t && t < hi)
                    .collect();
                ts.sort_by(f64::total_cmp);
                ts.dedup();
                ts
            }
        };
    }
    if cut.iter().all(Vec::is_empty) {
        let mut done = unchanged(body, face);
        done.basis = basis;
        return Ok(done);
    }
    let mut cuts = Vec::new();
    let domain = net.domain();
    for (axis, ts) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&cut) {
        // An iso line of `u` runs along `v`, and the other way.
        let span = match axis {
            ParamAxis::U => domain.y_interval(),
            ParamAxis::V => domain.x_interval(),
        };
        for &t in ts {
            let iso = Curve::Nurbs(Arc::new(net.iso(axis, t).map_err(SubdivideError::Iso)?));
            if closes(iso.point(span.min()), iso.point(span.max())) {
                return Err(SubdivideError::Unsupported(SubdivideUnsupported::ClosedIso));
            }
            cuts.push(Cut::over(iso, span));
        }
    }
    let imprinted = imprint_curves(body, face, &cuts, cx).map_err(SubdivideError::Imprint)?;
    let faces = imprinted.regions.iter().map(|r| r.face).collect();
    let d = imprinted.done;
    Ok(Subdivided {
        done: Done::new(d.body, d.changes, Report::empty(d.report.work)),
        faces,
        cut,
        basis,
    })
}

/// The body as it was, the face its one region.
fn unchanged(body: &Brep, face: FaceId) -> Subdivided {
    Subdivided {
        done: Done::new(body.clone(), Changes::default(), Report::empty(0)),
        faces: vec![face],
        cut: [Vec::new(), Vec::new()],
        basis: None,
    }
}
