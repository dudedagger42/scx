// Written for solidcorex (docs/research/78-step8-idiom-prep.md §2.5, LO1). Apache-2.0.
//! A surface over a wider face domain, exactly: [`extend`].
//!
//! - A plane, cylinder, cone, sphere or torus is unbounded (or closed) already: its face
//!   domain widens and the surface is itself. The ask is checked against the kind's domain:
//!   past a sphere's pole or a cone's apex, or more than a period around, it is refused.
//! - A NURBS surface is continued past each end the ask reaches beyond by its end spans'
//!   own polynomial pieces ([`NurbsSurface::extended`]): the same surface, not a fit. Its
//!   net on the old domain is kept bit for bit where the end knots are clamped, and each
//!   continued end is a [`Joint`]. A direction it repeats along has no end to continue: any
//!   ask there is met by whole periods.
//! - A procedural surface carries its definition: an extrusion's or revolution's generator
//!   (a line widened, a conic out to the whole quarter arcs that cover the ask, a NURBS
//!   generator continued as above) and an extrusion's `v`. A sweep's turn and a surface
//!   carried through a volume map have no exact continuation yet and are named
//!   ([`SurfaceError::NotExtendable`]).
//!
//! Continuity across a joint is reported, never requested: a continued piece is the end
//! span's polynomial, so the joint's knot of multiplicity equal to the degree is the
//! representation's, not a crease ([`Continuity::SamePiece`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Surface::extended_by_distance` (`surface/extend.rs`), Natural mode on the NURB | [`extend_by_distance`]: the length across the side at its middle met by the continued middle iso curve's arc length, then [`extend`] to that box |
//! | its Tangent, Curvature and Ruled modes (a requested continuity, the boundary piece mirrored or a ruled span) | [`scx_nurbs_surface::SideRows::grown`] on the NURB, one side by a parameter step, with the pin's rounding bound; [`extend_by_distance`] does not take these modes yet |
//! | `extended_sides` (`surface/extend.rs`) on an analytic kind's NURB | the analytic kind itself, its face domain widened |
//! | `extended_by_margin`, `shortest_across` (`offset_executive/reach.rs`) | [`extend_by_margin`]: a face's box grown by a length, asked again where the rows narrow (rows `PT80`, `PT80c`) |

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_nurbs::arc_length::AtLength;
use scx_nurbs_surface::{Boundary, NurbsSurfaceError, ParamAxis};

use crate::procedural::{Definition, Offset, Procedural};
use crate::{Result, Surface, SurfaceError};

mod mirror;

/// A surface over a wider domain ([`extend`]): the surface and where continued pieces meet
/// the old ones.
#[derive(Debug, Clone, PartialEq)]
pub struct Extended {
    /// The surface: the same parameters, over a domain that covers the ask.
    pub surface: Surface,
    /// Where a continued piece meets the old surface: one per continued end of a NURBS
    /// surface or NURBS generator, none for an analytic kind.
    pub joints: Vec<Joint>,
}

/// Where a continued piece meets the old surface: the iso line `axis = at`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// The direction continued.
    pub axis: ParamAxis,
    /// The old end of the domain in that direction.
    pub at: f64,
    /// How the surface continues across it.
    pub continuity: Continuity,
}

/// How a surface continues across a [`Joint`], as built (reported, not requested).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Continuity {
    /// The piece past the joint is the end piece's own polynomial (rational: on the
    /// homogeneous points): smooth to every order, a knot of the representation only.
    SamePiece,
    /// Tangent continuous: the homogeneous surface is C1 across the joint (a mirror of the
    /// boundary piece, or a ruled span along the side's end tangent).
    Tangent,
    /// Curvature continuous: the homogeneous surface is C2 across the joint (the mirror with
    /// its second row from the C2 condition).
    Curvature,
}

/// Whether `e` lies in `d`: inside its ends, and no longer than its period.
pub(crate) fn within(d: ParamDomain, e: Extent1d) -> bool {
    match d {
        ParamDomain::Bounded(b) => b.min() <= e.min() && e.max() <= b.max(),
        ParamDomain::AtLeast { from, .. } => from <= e.min(),
        ParamDomain::AtMost { to, .. } => e.max() <= to,
        ParamDomain::Periodic { period, .. } => e.max() - e.min() <= period,
        ParamDomain::Unbounded => true,
    }
}

/// `surface` over a domain that covers `to`, on the same parameters (module docs): an
/// analytic kind is itself, a NURBS surface continued by its end pieces, a procedural one
/// by its definition. The surface on the old domain is unchanged; where `to` lies inside
/// the domain the surface comes back as it is (the same `Arc`), with no joints.
///
/// # Errors
///
/// `Refused`: [`SurfaceError::EmptyExtent`] for a `to` that is a single value in a
/// direction; [`SurfaceError::OutsideDomain`] past a sphere's pole or a cone's apex, or for
/// more than a period of a periodic direction (more than a turn of a conic generator);
/// [`SurfaceError::Nurbs`] where a continuation is refused (a rational one whose new weight
/// is not positive: its denominator may vanish past the domain) or overflows, or where a
/// surface that repeats the other way no longer closes past its end.
/// `Unsupported`: [`SurfaceError::NotExtendable`] past a sweep's turn or a surface carried
/// through a volume map. [`SurfaceError::Procedural`] where an extended definition's net
/// cannot be built.
pub fn extend(surface: &Surface, to: Extent2d) -> Result<Extended> {
    let sides = [
        (ParamAxis::U, to.x_interval()),
        (ParamAxis::V, to.y_interval()),
    ];
    for (axis, e) in sides {
        if e.min() == e.max() {
            return Err(SurfaceError::EmptyExtent { axis, at: e.min() });
        }
    }
    let same = |surface: Surface| Extended {
        surface,
        joints: Vec::new(),
    };
    let joints = |at: Vec<(ParamAxis, f64)>| {
        at.into_iter()
            .map(|(axis, at)| Joint {
                axis,
                at,
                continuity: Continuity::SamePiece,
            })
            .collect()
    };
    match surface {
        Surface::Nurbs(n) => {
            let d = n.domain();
            let mut at = Vec::new();
            let mut asked = [d.x_interval(), d.y_interval()];
            let mut round = Vec::new();
            for ((axis, e), have) in sides.into_iter().zip(&mut asked) {
                if n.period(axis).is_some() {
                    round.push(axis);
                    continue;
                }
                if e.min() < have.min() {
                    at.push((axis, have.min()));
                }
                if e.max() > have.max() {
                    at.push((axis, have.max()));
                }
                *have = e;
            }
            if at.is_empty() {
                return Ok(same(surface.clone()));
            }
            let [u, v] = asked;
            let mut s = n
                .extended(Extent2d::from_intervals(u, v))
                .map_err(SurfaceError::Nurbs)?;
            // The two edges are continued alike; whether they still meet is proved again.
            for axis in round {
                s = s.with_period(axis).map_err(SurfaceError::Nurbs)?;
            }
            Ok(Extended {
                surface: Surface::Nurbs(Arc::new(s)),
                joints: joints(at),
            })
        }
        Surface::Procedural(p) => match p.extended(to)? {
            None => Ok(same(surface.clone())),
            Some((s, at)) => Ok(Extended {
                surface: Surface::Procedural(Arc::new(s)),
                joints: joints(at),
            }),
        },
        _ => {
            let d = surface.domain();
            for ((axis, e), dom) in sides.into_iter().zip([d.u, d.v]) {
                if !within(dom, e) {
                    return Err(SurfaceError::OutsideDomain {
                        axis,
                        min: e.min(),
                        max: e.max(),
                    });
                }
            }
            Ok(same(surface.clone()))
        }
    }
}

/// The stations each side of a box is read at by [`extend_by_margin`] (the pin's
/// `EDGE_SAMPLES` intervals).
pub const MARGIN_STATIONS: u32 = 8;

/// The basis of the extension margins scx reads at stations where the pin bounds them:
/// `scx_local`'s local reach round a replacement, read at [`MARGIN_STATIONS`] stations per
/// edge and at the vertices (the pin bounds it over each edge piece and corner,
/// `local_extension_reach`, `corner`), and the length across a side ([`extend_by_margin`]'s,
/// read at stations of the box where the pin bounds it from the control rows,
/// `shortest_across`). Each sizes the continuation only; a short margin is the gap refusal,
/// never a wrong body. (`scx_offset`'s face reach is read at stations as the pin reads it,
/// `extension_reach`: no proof is owed there.)
pub const MARGIN_BASIS: Basis = Basis::Sampled {
    owed: Owed::ReachSampled,
};

/// The angle within which two faces, or two edges at a corner, are taken as tangent when an
/// extension margin is sized (they add no reach): the pin's executive default, two degrees.
pub const MARGIN_ANGLE: f64 = 2.0 * core::f64::consts::PI / 180.0;

/// The least distance from the side of `fb` to the same side of `to` on `s`, over stations
/// along each side that `to` moved (the pin's `shortest_across`, read at stations of the
/// box rather than bounded from the control rows); `None` where no side moved or the least
/// is not positive.
fn shortest_across(s: &Surface, fb: Extent2d, to: Extent2d) -> Option<f64> {
    let (u, v, tu, tv) = (
        fb.x_interval(),
        fb.y_interval(),
        to.x_interval(),
        to.y_interval(),
    );
    let stations = |e: Extent1d| {
        (0..=MARGIN_STATIONS)
            .map(move |i| e.min() + e.length() * f64::from(i) / f64::from(MARGIN_STATIONS))
    };
    let mut least = f64::INFINITY;
    let mut side = |near: f64, far: f64, along: Extent1d, swap: bool| {
        if near == far {
            return;
        }
        for t in stations(along) {
            let at = |a: f64| {
                if swap {
                    s.point(Point2::new(t, a))
                } else {
                    s.point(Point2::new(a, t))
                }
            };
            least = least.min(at(near).distance(at(far)));
        }
    };
    side(u.min(), tu.min(), v, false);
    side(u.max(), tu.max(), v, false);
    side(v.min(), tv.min(), u, true);
    side(v.max(), tv.max(), u, true);
    (least.is_finite() && least > 0.0).then_some(least)
}

/// The face's box `fb` grown on every side by `margin` (in model length) at the face's
/// least chord speed across the box in each direction, the same `scale` in both. A direction
/// that repeats is grown to one period at most, and a side that is one point (a pole) is
/// not grown: past it the surface turns over itself.
#[must_use]
pub fn grown_by(s: &Surface, fb: Extent2d, margin: f64) -> Extent2d {
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
    // The least chord speed across the box in one direction, at the other's ends and middle.
    let speed = |across: Extent1d, along: Extent1d, swap: bool| {
        let at = |a: f64, b: f64| {
            if swap {
                s.point(Point2::new(b, a))
            } else {
                s.point(Point2::new(a, b))
            }
        };
        let w = across.length();
        [along.min(), mid(along), along.max()]
            .iter()
            .map(|&b| at(across.max(), b).distance(at(across.min(), b)) / w)
            .fold(f64::INFINITY, f64::min)
    };
    // A direction with no speed (a box collapsed to a pole) is not grown.
    let by = |sp: f64| {
        if sp.is_finite() && sp > 0.0 {
            margin / sp
        } else {
            0.0
        }
    };
    let room = |d: ParamDomain, e: Extent1d| {
        d.period()
            .map_or(f64::INFINITY, |p| (0.5 * (p - e.length())).max(0.0))
    };
    let d = s.domain();
    let mu = by(speed(u, v, false)).min(room(d.u, u));
    let mv = by(speed(v, u, true)).min(room(d.v, v));
    let past = |side: Boundary, by: f64| if s.collapsed_side(side) { 0.0 } else { by };
    Extent2d::from_bounds(
        u.min() - past(Boundary::UMin, mu),
        v.min() - past(Boundary::VMin, mv),
        u.max() + past(Boundary::UMax, mu),
        v.max() + past(Boundary::VMax, mv),
    )
    .unwrap_or(fb)
}

/// `s` continued past a face's box `fb` by `margin` (model length) on every side, and the
/// box it is continued over (the pin's `extended_by_margin`): the box is grown at the
/// face's least chord speed across it, and where the continuation reaches less than
/// `margin` at some station of a side ([`MARGIN_STATIONS`]), it is asked again by
/// `margin^2 / shortest`; a continuation refused that far keeps the first. A margin of 0,
/// or a continuation refused, is `s` over `fb`.
///
/// **Sampled sizing.** The chord speeds and the shortest reach are read at stations, as the
/// pin reads them. The result is the same surface over a wider domain ([`extend`]); callers
/// certify whatever they build on it over the domain it has, so a short continuation costs
/// them a refusal, never a wrong result.
#[must_use]
pub fn extend_by_margin(s: &Surface, fb: Extent2d, margin: f64) -> (Surface, Extent2d) {
    if !(margin.is_finite() && margin > 0.0) {
        return (s.clone(), fb);
    }
    let to = grown_by(s, fb, margin);
    let Ok(made) = extend(s, to) else {
        return (s.clone(), fb);
    };
    let first = (made.surface, to);
    match shortest_across(&first.0, fb, to) {
        Some(shortest) if shortest < margin * (1.0 - 1.0e-9) => {
            let wider = grown_by(s, fb, margin * margin / shortest);
            extend(s, wider).map_or(first, |x| (x.surface, wider))
        }
        _ => first,
    }
}

/// The pin's `STOP` (`surface/extend.rs`): the length across the side is enclosed within
/// this share of the distance.
pub const ACROSS_STOP: f64 = 1e-9;

/// The pin's `BRACKET_TRIES`: doublings of the trial extension before the distance is taken
/// as not reached.
const BRACKET_TRIES: usize = 60;

/// How a surface continues past its side when extended by a distance ([`extend_by_distance`]):
/// the pin's `surface::extend::Continuity`, asked for (where [`Continuity`] reports what was
/// built).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ContinueAs {
    /// The surface itself, continued: its boundary span's polynomial.
    Natural,
    /// Tangent continuous: the boundary piece mirrored.
    Tangent,
    /// Curvature continuous: the mirror with its second row from the C2 condition.
    Curvature,
    /// Tangent continuous and ruled: each row continued along its end tangent.
    Ruled,
}

/// A surface extended past one side by a distance ([`extend_by_distance`]).
#[derive(Debug, Clone, PartialEq)]
pub struct ByDistance {
    /// The extension.
    pub extended: Extended,
    /// The face box, grown past the side to where the length across it is the distance.
    pub to: Extent2d,
    /// A bound on how far the length across, at the side's middle, may lie from the
    /// distance: at most [`ACROSS_STOP`] of it (a mirror's or a ruled span's, held wider by
    /// its rounding, at most `1e-6` of it).
    pub bound: f64,
    /// A certified bound on the 3D distance of the part past the side from its construction
    /// (the mirror, the C2 row, the line): [`scx_nurbs_surface::SideExtension::extension`].
    /// `None` for Natural, the surface's own continuation.
    pub extension: Option<f64>,
    /// A certified bound on the 3D distance of the result over the source's box from the
    /// source: 0 but for a Ruled span past its rows' reach, which writes the source in its
    /// product form ([`scx_nurbs_surface::SideExtension::source`]).
    pub source: f64,
}

/// A NURBS surface continued past side `side` of its face box `dom` by `distance`, measured
/// across the side at its middle (the pin's `Surface::extended_by_distance`), as `how` says.
///
/// Natural: the box grown to the parameter where the iso curve across the side's middle, continued as
/// its end piece's polynomial, has run `distance` from the side, and the surface
/// [`extend`]ed to that box. The iso curve of the continued surface is the continued iso
/// curve (both carry on the same end pieces, linear in the rows), so the length is the
/// surface's own.
///
/// Against the pin: the parameter is found by [`scx_nurbs::NurbsCurve::parameter_at_length`]'s
/// certified bisection rather than the pin's Illinois steps on the measured length, both
/// stopping at `1e-9` of the distance ([`ACROSS_STOP`]); the trial extension doubles as the
/// pin's bracket does, from the box's own length across. A continued weight that is not
/// positive is refused as [`extend`] refuses it; the pin names the longest distance whose
/// weights are, which this does not.
///
/// Tangent, Curvature and Ruled: the pin's mirror and ruled constructions
/// ([`scx_nurbs_surface::SideRows::grown`]) past the side, which must be the end of the net,
/// one parameter step per ask, the step solved by the pin's bracket and Illinois steps on the
/// certified length of the grown surface's iso curve across (module `mirror`'s docs). A Ruled
/// span whose rows saturate short of the distance is the ruled surface itself past their reach
/// ([`scx_nurbs_surface::SideRows::ruled_product`]).
///
/// # Errors
///
/// For Tangent, Curvature and Ruled: [`SurfaceError::SideNotAtFormEnd`] where `dom`'s side is
/// not the net's end; [`SurfaceError::BelowLeastStep`] for a distance the side's least step is
/// proved past; [`SurfaceError::WeightVanishes`] and [`SurfaceError::NotExact`], each naming
/// a distance that works where one was found; those of the construction.
/// [`SurfaceError::NotReached`] for a distance not finite and positive, or not reached in
/// [`BRACKET_TRIES`] doublings; [`SurfaceError::NotExtendable`] for a kind other than a
/// NURBS surface (an analytic face is grown by its own closed forms); [`SurfaceError::Across`]
/// where the length cannot be enclosed to the stop; those of the iso curve, its continuation
/// and [`extend`].
pub fn extend_by_distance(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<ByDistance> {
    let across = match side {
        Boundary::UMin | Boundary::UMax => ParamAxis::U,
        Boundary::VMin | Boundary::VMax => ParamAxis::V,
    };
    if !(distance.is_finite() && distance > 0.0) {
        return Err(SurfaceError::NotReached { distance });
    }
    let Surface::Nurbs(n) = surface else {
        return Err(SurfaceError::NotExtendable {
            axis: across,
            kind: "surface other than a NURBS one, by a distance",
        });
    };
    if how != ContinueAs::Natural {
        return mirror::by_distance(n, dom, side, distance, how);
    }
    let (row, span) = match across {
        ParamAxis::U => (
            n.iso(ParamAxis::V, dom.y_interval().mid())?,
            dom.x_interval(),
        ),
        ParamAxis::V => (
            n.iso(ParamAxis::U, dom.x_interval().mid())?,
            dom.y_interval(),
        ),
    };
    let high = matches!(side, Boundary::UMax | Boundary::VMax);
    let (b, along) = if high {
        (span.max(), distance)
    } else {
        (span.min(), -distance)
    };
    let have = row.domain();
    let mut e = span.length();
    for _ in 0..BRACKET_TRIES {
        let reach = if high {
            Extent1d::new(have.min(), (b + e).max(have.max()))
        } else {
            Extent1d::new((b - e).min(have.min()), have.max())
        }
        .ok_or(SurfaceError::NotReached { distance })?;
        let longer = row
            .extended(reach)
            .map_err(|cause| NurbsSurfaceError::Edit {
                axis: across,
                cause,
            })?;
        match longer
            .parameter_at_length(b, along, ACROSS_STOP * distance)
            .map_err(SurfaceError::Across)?
        {
            AtLength::Reached { param, bound } => {
                let grown = if high {
                    Extent1d::new(span.min(), param)
                } else {
                    Extent1d::new(param, span.max())
                }
                .ok_or(SurfaceError::NotReached { distance })?;
                let to = match across {
                    ParamAxis::U => Extent2d::from_intervals(grown, dom.y_interval()),
                    ParamAxis::V => Extent2d::from_intervals(dom.x_interval(), grown),
                };
                return Ok(ByDistance {
                    extended: extend(surface, to)?,
                    to,
                    bound,
                    extension: None,
                    source: 0.0,
                });
            }
            AtLength::PastEnd { .. } => e *= 2.0,
        }
    }
    Err(SurfaceError::NotReached { distance })
}

/// An offset surface continued past side `side` of its face box `dom` by `distance` (the
/// pin's `offset_extended`): its base continued past the same side by
/// [`extend_by_distance`] (over the base's uv, each direction negated where the offset runs
/// against its base), and offset again by the same distance, its net fitted within the
/// offset's own aim over the grown box. The result is the offset of that base, so it is exact
/// by construction as the pin's is.
///
/// The joints are the base's, in the offset's uv, with the base's continuity across them (the
/// offset's normal and principal curvatures follow the base's, so the offset is as
/// geometrically smooth there; its fitted net is a refit, not continued).
///
/// The bounds are the base's, as the pin's: `bound` holds the length across measured on the
/// base (the offset's own length across differs from it by the offset's curvature term, which
/// is not measured), `extension` and `source` the base's construction bounds. The new net has
/// its own certified bound ([`crate::Offset::bound`]) and proof.
///
/// # Errors
///
/// [`SurfaceError::NotExtendable`] for a surface that is not an offset; those of
/// [`extend_by_distance`] on the base (a base that is not a NURBS surface among them); and
/// [`SurfaceError::Procedural`] with those of [`crate::Offset::new`] (a fold over the grown
/// box, the fit's budget and stop) and of the placement.
pub fn extend_offset_by_distance(
    surface: &Surface,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByDistance> {
    let not_offset = || SurfaceError::NotExtendable {
        axis: match side {
            Boundary::UMin | Boundary::UMax => ParamAxis::U,
            Boundary::VMin | Boundary::VMax => ParamAxis::V,
        },
        kind: "surface other than an offset one, by an offset's base",
    };
    let Surface::Procedural(p) = surface else {
        return Err(not_offset());
    };
    let Definition::Offset(o) = p.definition() else {
        return Err(not_offset());
    };
    let flip = o.flip();
    let base_dom = flipped(dom, flip);
    let base_side = match (side, flip) {
        (Boundary::UMin, [true, _]) => Boundary::UMax,
        (Boundary::UMax, [true, _]) => Boundary::UMin,
        (Boundary::VMin, [_, true]) => Boundary::VMax,
        (Boundary::VMax, [_, true]) => Boundary::VMin,
        (s, _) => s,
    };
    let base = extend_by_distance(o.base(), base_dom, base_side, distance, how)?;
    let mut grown = Offset::new(
        base.extended.surface.clone(),
        o.distance(),
        base.to,
        o.aim(),
        budget,
        stop,
    )
    .map_err(SurfaceError::Procedural)?;
    for (axis, f) in [ParamAxis::U, ParamAxis::V].into_iter().zip(flip) {
        if f {
            grown = grown.reversed(axis);
        }
    }
    let grown = grown.transformed(o.place())?;
    let made = Procedural::new(grown).map_err(SurfaceError::Procedural)?;
    let to = flipped(base.to, flip);
    Ok(ByDistance {
        extended: Extended {
            surface: Surface::Procedural(Arc::new(made)),
            joints: base
                .extended
                .joints
                .into_iter()
                .map(|j| {
                    let f = match j.axis {
                        ParamAxis::U => flip[0],
                        ParamAxis::V => flip[1],
                    };
                    Joint {
                        at: if f { -j.at } else { j.at },
                        ..j
                    }
                })
                .collect(),
        },
        to,
        bound: base.bound,
        extension: base.extension,
        source: base.source,
    })
}

/// `b` with each direction negated where `flip` says.
fn flipped(b: Extent2d, flip: [bool; 2]) -> Extent2d {
    let (lo, hi) = (b.min(), b.max());
    let u = if flip[0] {
        [-hi.x, -lo.x]
    } else {
        [lo.x, hi.x]
    };
    let v = if flip[1] {
        [-hi.y, -lo.y]
    } else {
        [lo.y, hi.y]
    };
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap_or(b)
}
