// Written for solidcorex. Apache-2.0.
//! The distance solve of the pin's `Surface::extended_by_distance` (`surface/extend.rs`) for
//! the constructions that are not the surface's own continuation: Tangent, Curvature and
//! Ruled, made by [`SideRows::grown`] and [`SideRows::ruled_product`] one parameter step at a
//! time.
//!
//! The extension parameter `e` is solved so that the length across the side at the middle of
//! the face box, from the side to the extension's end, is the distance `d`: bracketed by
//! scaling the ask by `d` over what it gave, overshooting by a margin that doubles each try,
//! then Illinois false position on the enclosures' middles, until an enclosure is measured to
//! the stop and lies within it of `d` ([`Says::Met`]). Each ask is made afresh: a mirror's
//! rows past the side change with the step (the steps mirror the last), so no one curve
//! carries every ask, as the Natural continuation's does.
//!
//! **Measured.** The length is the grown surface's length across the side at the box's
//! middle, [`NurbsSurface::length_across_side`] (the pin's), its leaves cut to `REL = STOP / 2`
//! of their own length. It is measured to the stop (the pin's `exact`) where every leaf
//! converged, its truncation part is at most `STOP d` and its rounding part at most `1e-6 d`
//! (`ROUNDING`); the construction's own rounding bound ([`SideExtension::extension`]) must
//! also be at most `1e-6 d`. A length past the measure's leaf budget
//! ([`AcrossError::Leaves`]) is no measurement, as a leaf not converged.
//!
//! **Refusals**, each naming a distance that works where one was found (one extension of that
//! length was measured to the stop; asking for it solves anew):
//! - a weight not positive past the side bounds the bracket; where even the longest positive
//!   ask is short of `d`, [`SurfaceError::WeightVanishes`], naming the longest workable
//!   distance found by backing off from it;
//! - a length not measured to the stop bounds the bracket where a shorter measured ask reaches
//!   `d`; otherwise, and where every ask runs short and the length saturates (a Ruled net
//!   whose rows' end weight ratios differ), [`SurfaceError::NotExact`]. Ruled then tries the
//!   ruled surface itself ([`SideRows::ruled_product`]), which reaches any distance, and names
//!   the longer of the two forms' distances where that is refused too;
//! - a distance the side's least step is proved past ([`SideRows::least_step`]) is below the
//!   side's resolution: [`SurfaceError::BelowLeastStep`] (the pin answers `None`, the side
//!   left as it is).
//!
//! | solidcore at the pin (`surface/extend.rs`) | here |
//! |---|---|
//! | `solve`, `reaches`, `finish`, `Moved`, `Asked`, `Try`, `Made` | [`solve`] and its private names |
//! | `exact`, `Says`, `says`, `stop_allowance`, `workable` | [`exact`], [`Says`], [`says`], [`allowance`], [`workable`], on an [`Across`] |
//! | `below_resolution`, `below_least_step` | [`below_least_step`] |
//! | `Surface::length_across_side` (the `Across` enclosure, its truncation and rounding parts) | [`NurbsSurface::length_across_side`] on the grown surface |
//! | `keeps` (the source's net kept bit for bit) | not here: [`SideRows::grown`] keeps it, tested there |

// `!(lo < m && m < hi)` is the test that stops on a NaN too, as the pin's.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::cmp::Ordering;
use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::{
    Across, AcrossError, Boundary, ExactContinuity, Growth, NurbsSurface, ParamAxis, SideExtension,
    SideRows,
};

use super::{ByDistance, ContinueAs, Continuity, Extended, Joint};
use crate::{Result, Surface, SurfaceError};

/// The pin's `STOP`: the length is met within this share of the distance.
const STOP: f64 = super::ACROSS_STOP;

/// The pin's `REL`: the bracket is halved to this share of the distance.
const REL: f64 = 0.5 * STOP;

/// The pin's `ROUNDING`: the rounding a measured length and the construction may carry, as
/// a share of the distance.
const ROUNDING: f64 = 1e-6;

/// The pin's `SOLVE_TRIES`: Illinois steps after the bracket.
const SOLVE_TRIES: usize = 200;

/// The pin's `BACK_OFFS`: asks backing off from the longest positive one.
const BACK_OFFS: usize = 30;

/// The pin's `BISECTIONS`: halvings to find the longest positive or workable ask.
const BISECTIONS: usize = 60;

/// An extension made: its surface (none where its net overflowed) and the construction's
/// rounding bound (infinite: none).
type Made = (Option<SideExtension>, f64);

/// An ask made: the ask, its extension and its length (none: not measured).
type Asked = (f64, Made, Option<Across>);

/// An ask and its length's middle less the distance.
type Try = Option<(f64, f64)>;

/// Whether a length `b` of an extension whose bound is `extension` is measured to the stop at
/// `d` (the pin's `exact`): every leaf converged, its truncation part at most `STOP d`, and
/// its rounding part and the bound each at most `1e-6 d`.
fn exact(b: &Across, extension: f64, d: f64) -> bool {
    b.converged
        && b.truncation <= STOP * d
        && b.rounding <= ROUNDING * d
        && extension <= ROUNDING * d
}

/// How near `d` a length counts as at `d` (the pin's `stop_allowance`): the stop, or the
/// enclosure's own truncation and rounding parts where wider.
fn allowance(b: &Across, d: f64) -> f64 {
    (STOP * d).max(b.truncation + b.rounding)
}

/// What a length proves of the distance.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Says {
    /// Measured to the stop, within its allowance of `d`.
    Met,
    /// Proved short of `d`, by its middle less `d`.
    Short(f64),
    /// Proved past `d`, by its middle less `d`.
    Past(f64),
    /// It holds `d` but is not measured to the stop, or it is no measurement.
    Unproved,
}

/// What the length `b` (none: no measurement) of an extension whose bound is `extension`
/// proves of `d` (the pin's `says`).
fn says(b: Option<&Across>, extension: f64, d: f64) -> Says {
    let Some(b) = b else {
        return Says::Unproved;
    };
    if !b.converged || !extension.is_finite() {
        return Says::Unproved;
    }
    let tol = allowance(b, d);
    if exact(b, extension, d) && b.lower >= d - tol && b.upper <= d + tol {
        Says::Met
    } else if b.upper < d {
        Says::Short(b.mid() - d)
    } else if b.lower > d {
        Says::Past(b.mid() - d)
    } else {
        Says::Unproved
    }
}

/// The distance an ask works for, where its length is measured to the stop at its own lower
/// end (the pin's `workable`): asking for that distance is met by this very extension.
fn workable(b: Option<&Across>, extension: f64) -> Option<f64> {
    let l = b?.lower;
    (l > 0.0 && says(b, extension, l) == Says::Met).then_some(l)
}

/// Whether the length `b` is measured and proved to reach `d` within its allowance (the pin's
/// `reaches`): at the least step, the shortest the side carries.
fn reaches(b: Option<&Across>, extension: f64, d: f64) -> bool {
    b.is_some_and(|b| b.converged && extension.is_finite() && b.lower >= d - allowance(b, d))
}

/// The side's least step made and measured is proved past `d` (the pin's `below_least_step`
/// with `below_resolution`).
fn below_least_step(
    made: &dyn Fn(f64) -> Result<Option<Made>>,
    across: &dyn Fn(&Made) -> Result<Option<Across>>,
    least: f64,
    d: f64,
) -> Result<bool> {
    Ok(match made(least)? {
        Some(s) => matches!(says(across(&s)?.as_ref(), s.1, d), Says::Past(_)),
        None => false,
    })
}

/// The extension parameter solved for the distance `d` (module docs; the pin's `solve`).
///
/// # Errors
///
/// [`SurfaceError::BelowLeastStep`], [`SurfaceError::WeightVanishes`],
/// [`SurfaceError::NotExact`] and [`SurfaceError::NotReached`] (module docs); those of the
/// construction and the measure.
#[allow(clippy::too_many_lines)]
fn solve(
    made: &dyn Fn(f64) -> Result<Option<Made>>,
    across: &dyn Fn(&Made) -> Result<Option<Across>>,
    least: f64,
    range: f64,
    d: f64,
) -> Result<(Made, Across)> {
    if below_least_step(made, across, least, d)? {
        return Err(SurfaceError::BelowLeastStep { distance: d });
    }
    let finish = |s: Made, b: Option<Across>| -> Result<(Made, Across)> {
        let b = b.ok_or(SurfaceError::Defect {
            reason: "a length met is a length measured",
        })?;
        Ok((s, b))
    };
    // the first ask: the parameter range times d over the source's length across it
    let mut ask = match made(range)? {
        Some(s) => {
            let l = across(&s)?.map_or(0.0, |b| b.mid());
            if l > 0.0 && l.is_finite() {
                (range * d / l).max(least)
            } else {
                range
            }
        }
        None => range,
    };
    // the longest ask below `e` measured to the stop at its own length, by halving, stopping
    // at one that reaches d: its ask, its length's lower end and its middle
    let longest_workable = |e: f64| -> Result<Option<(f64, f64, f64)>> {
        let (mut lo, mut hi) = (0.0_f64, e);
        let mut found = None;
        for _ in 0..BISECTIONS {
            let m = (0.5 * (lo + hi)).max(least);
            if !(m > lo && m < hi) {
                break;
            }
            let at = match made(m)? {
                Some(s) => {
                    let b = across(&s)?;
                    workable(b.as_ref(), s.1).map(|l| (l, b.map_or(0.0, |b| b.mid())))
                }
                None => None,
            };
            if let Some((l, mid)) = at {
                lo = m;
                found = Some((m, l, mid));
                if l >= d {
                    break;
                }
            } else {
                hi = m;
            }
        }
        Ok(found)
    };
    // the longest ask known to give positive weights, and the shortest known not to
    let (mut good, mut bad) = (0.0_f64, f64::INFINITY);
    // an ask, or the longest positive one below it where its weights are not
    let mut try_ask = |e: f64| -> Result<Asked> {
        let e = if e >= bad { 0.5 * (good + bad) } else { e }.max(least);
        if let Some(s) = made(e)? {
            good = good.max(e);
            let b = across(&s)?;
            return Ok((e, s, b));
        }
        bad = e;
        let (mut lo, mut hi) = (good, e);
        for _ in 0..BISECTIONS {
            let m = (0.5 * (lo + hi)).max(least);
            if !(m > lo && m < hi) {
                break;
            }
            if made(m)?.is_some() {
                lo = m;
            } else {
                hi = m;
            }
        }
        good = lo;
        bad = hi;
        let longest = if lo > 0.0 { made(lo)? } else { None };
        let Some(s) = longest else {
            return Err(SurfaceError::WeightVanishes { workable: None });
        };
        let b = across(&s)?;
        if matches!(says(b.as_ref(), s.1, d), Says::Met | Says::Past(_)) {
            return Ok((lo, s, b));
        }
        // not proved to reach d at the longest positive ask: the asks backing off from it are
        // measured; one measured to the stop that reaches d bounds the solve from above, else
        // the refusal names the longest workable one
        let mut longest = workable(b.as_ref(), s.1);
        let mut reaching: Option<Asked> = None;
        let mut back = 0.5;
        for _ in 0..BACK_OFFS {
            let ask = (lo * (1.0 - back)).max(least);
            if let Some(s) = made(ask)? {
                let b = across(&s)?;
                if let Some(l) = workable(b.as_ref(), s.1) {
                    longest = Some(longest.map_or(l, |x: f64| x.max(l)));
                    let tighter = reaching
                        .as_ref()
                        .and_then(|r| r.2.as_ref())
                        .is_none_or(|r| l < r.lower);
                    let meets = says(b.as_ref(), s.1, d) == Says::Met;
                    if (l >= d || meets) && tighter {
                        reaching = Some((ask, s, b));
                    }
                }
            }
            back *= 0.5;
        }
        if let Some(r) = reaching {
            return Ok(r);
        }
        if longest.is_none()
            && let Some((m, l, _)) = longest_workable(lo)?
        {
            if l >= d
                && let Some(s) = made(m)?
            {
                let b = across(&s)?;
                return Ok((m, s, b));
            }
            longest = Some(l);
        }
        Err(SurfaceError::WeightVanishes { workable: longest })
    };
    // an ask not measured to the stop: the longest ask below it that is. Reaching d it bounds
    // the bracket from above; short of d the extension is refused naming its distance.
    let unproved = |e: f64| -> Result<(f64, f64)> {
        match longest_workable(e)? {
            Some((m, l, mid)) if l >= d => Ok((m, mid - d)),
            other => Err(SurfaceError::NotExact {
                workable: other.map(|(_, l, _)| l),
            }),
        }
    };
    let (mut short, mut past): (Try, Try) = (None, None);
    // the longest short ask's distance measured to the stop: what a saturating length reaches
    let mut reach: Option<f64> = None;
    let mut overshoot = 1e-6;
    for _ in 0..super::BRACKET_TRIES {
        let (made_ask, s, b) = try_ask(ask)?;
        ask = made_ask;
        let f = match says(b.as_ref(), s.1, d) {
            Says::Met => return finish(s, b),
            Says::Past(_) | Says::Unproved if ask <= least && reaches(b.as_ref(), s.1, d) => {
                return finish(s, b);
            }
            Says::Short(f) => {
                short = Some((ask, f));
                if let Some(l) = workable(b.as_ref(), s.1) {
                    reach = Some(reach.map_or(l, |r: f64| r.max(l)));
                }
                f
            }
            Says::Past(f) => {
                past = Some((ask, f));
                f
            }
            Says::Unproved => {
                let (x, f) = unproved(ask)?;
                past = Some((x, f));
                ask = x;
                f
            }
        };
        if short.is_some() && past.is_some() {
            break;
        }
        // scaled by d over what it gave, overshooting by a margin that doubles each try
        let got = f + d;
        overshoot *= 2.0;
        let push = 1.0 + overshoot;
        ask = if got > 0.0 {
            if got < d {
                ask * d / got * push
            } else {
                ask * d / got / push
            }
        } else {
            2.0 * ask
        };
        if !ask.is_finite() {
            break;
        }
    }
    let (Some((mut lo, mut flo)), Some((mut hi, mut fhi))) = (short, past) else {
        // every ask short of d, the length saturating: refused, naming the longest reached
        if past.is_none() && reach.is_some() {
            return Err(SurfaceError::NotExact { workable: reach });
        }
        return Err(SurfaceError::NotReached { distance: d });
    };
    // which end of the bracket moved last: Some(true) the low end
    let mut moved: Option<bool> = None;
    for _ in 0..SOLVE_TRIES {
        let x = hi - fhi * (hi - lo) / (fhi - flo);
        let inside = |x: f64| x > lo.min(hi) && x < lo.max(hi);
        let x = if inside(x) { x } else { 0.5 * (lo + hi) };
        if !inside(x) {
            // the bracket closed on two neighbouring asks, one short and one past, none
            // meeting d: the net's lengths jump over it
            return Err(SurfaceError::NotExact { workable: reach });
        }
        let (x, s, b) = try_ask(x)?;
        let (x, f) = match says(b.as_ref(), s.1, d) {
            Says::Met => return finish(s, b),
            Says::Short(f) => {
                if let Some(l) = workable(b.as_ref(), s.1) {
                    reach = Some(reach.map_or(l, |r: f64| r.max(l)));
                }
                (x, f)
            }
            Says::Past(f) => (x, f),
            Says::Unproved => unproved(x)?,
        };
        if f < 0.0 {
            (lo, flo) = (x, f);
            if moved == Some(true) {
                fhi *= 0.5;
            }
            moved = Some(true);
        } else {
            (hi, fhi) = (x, f);
            if moved == Some(false) {
                flo *= 0.5;
            }
            moved = Some(false);
        }
    }
    Err(SurfaceError::NotReached { distance: d })
}

/// The direction across `side`.
const fn across_axis(side: Boundary) -> ParamAxis {
    match side {
        Boundary::UMin | Boundary::UMax => ParamAxis::U,
        Boundary::VMin | Boundary::VMax => ParamAxis::V,
    }
}

const fn is_high(side: Boundary) -> bool {
    matches!(side, Boundary::UMax | Boundary::VMax)
}

/// `n` continued past side `side` of its face box `dom` by `distance` as `how` says, a
/// mirror or a ruled span ([`super::extend_by_distance`] for `how` other than Natural).
///
/// # Errors
///
/// [`SurfaceError::SideNotAtFormEnd`] where `dom`'s side is not the end of the net; those of
/// [`SideRows::of`] and [`SideRows::grown`]; [`solve`]'s.
pub(super) fn by_distance(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    side: Boundary,
    distance: f64,
    how: ContinueAs,
) -> Result<ByDistance> {
    let construction = match how {
        ContinueAs::Natural => ExactContinuity::Natural,
        ContinueAs::Tangent => ExactContinuity::Tangent,
        ContinueAs::Curvature => ExactContinuity::Curvature,
        ContinueAs::Ruled => ExactContinuity::Ruled,
    };
    let axis = across_axis(side);
    let high = is_high(side);
    let rows = SideRows::of(n, side)?;
    let end = rows.end()?;
    let span = match axis {
        ParamAxis::U => dom.x_interval(),
        ParamAxis::V => dom.y_interval(),
    };
    let at = if high { span.max() } else { span.min() };
    if at.partial_cmp(&end) != Some(Ordering::Equal) {
        return Err(SurfaceError::SideNotAtFormEnd { at, end });
    }
    let made = |product: bool, e: f64| -> Result<Option<Made>> {
        let grown = if product {
            rows.ruled_product(e)?
        } else {
            rows.grown(construction, e)?
        };
        Ok(match grown {
            Growth::Grown(x) => {
                let bound = x.extension;
                Some((Some(*x), bound))
            }
            Growth::WeightNotPositive => None,
            Growth::Unproved => Some((None, f64::INFINITY)),
        })
    };
    let across = |m: &Made| -> Result<Option<Across>> {
        let Some(x) = &m.0 else {
            return Ok(None);
        };
        match x.surface.length_across_side(&dom, side, REL) {
            Ok(b) => Ok(Some(b)),
            // past the measure's leaf budget: no measurement, as a leaf not converged
            Err(AcrossError::Leaves) => Ok(None),
            Err(e) => Err(SurfaceError::AcrossSide(e)),
        }
    };
    let least = rows.least_step()?;
    let range = rows.range()?;
    let solved = match solve(&|e| made(false, e), &across, least, range, distance) {
        // past the rows' reach: the ruled surface itself, or the refusal naming the longer of
        // the two forms' distances
        Err(SurfaceError::NotExact { workable: named })
            if how == ContinueAs::Ruled && rows.has_product_form() =>
        {
            match solve(&|e| made(true, e), &across, least, range, distance) {
                Err(SurfaceError::NotExact { workable: reached }) => Err(SurfaceError::NotExact {
                    workable: match (named, reached) {
                        (Some(x), Some(y)) => Some(x.max(y)),
                        (x, y) => x.or(y),
                    },
                }),
                other => other,
            }
        }
        other => other,
    };
    let ((grown, extension), length) = solved?;
    let grown = grown.ok_or(SurfaceError::Defect {
        reason: "a length met is a surface made",
    })?;
    // a bound that is not finite certifies nothing of the extension
    if !extension.is_finite() {
        return Err(SurfaceError::NotExact { workable: None });
    }
    let reached = grown.surface.domain();
    let new = match axis {
        ParamAxis::U => reached.x_interval(),
        ParamAxis::V => reached.y_interval(),
    };
    let grown_span = if high {
        Extent1d::new(span.min(), new.max())
    } else {
        Extent1d::new(new.min(), span.max())
    }
    .ok_or(SurfaceError::Defect {
        reason: "a grown surface's domain reaches past the side",
    })?;
    let to = match axis {
        ParamAxis::U => Extent2d::from_intervals(grown_span, dom.y_interval()),
        ParamAxis::V => Extent2d::from_intervals(dom.x_interval(), grown_span),
    };
    let continuity = if how == ContinueAs::Curvature {
        Continuity::Curvature
    } else {
        Continuity::Tangent
    };
    Ok(ByDistance {
        extended: Extended {
            surface: Surface::Nurbs(Arc::new(grown.surface)),
            joints: vec![Joint {
                axis,
                at: end,
                continuity,
            }],
        },
        to,
        bound: (length.upper - distance).max(distance - length.lower),
        extension: Some(extension),
        source: grown.source,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A length with its enclosure, its truncation and rounding parts, and whether every
    /// leaf converged.
    fn m(lower: f64, upper: f64, truncation: f64, rounding: f64, converged: bool) -> Across {
        Across {
            lower,
            upper,
            truncation,
            rounding,
            converged,
            resolution: 0.0,
        }
    }

    /// An exact length of `x`.
    fn at(x: f64) -> Across {
        m(x, x, 0.0, 0.0, true)
    }

    /// The pin's `says` and `workable` on the enclosure's parts: met within the stop, short,
    /// past, and a length whose leaves did not converge unproved; the truncation part held to
    /// the stop and the rounding part to `1e-6 d`.
    #[test]
    fn a_length_says_met_short_past_or_unproved() {
        let d = 2.0;
        assert_eq!(
            says(Some(&m(2.0 - 1e-10, 2.0 + 1e-10, 2e-10, 0.0, true)), 0.0, d),
            Says::Met
        );
        assert!(matches!(says(Some(&at(1.0)), 0.0, d), Says::Short(f) if f == -1.0));
        assert!(matches!(says(Some(&at(3.0)), 0.0, d), Says::Past(f) if f == 1.0));
        assert_eq!(
            says(Some(&m(1.9, 2.1, 0.0, 0.0, false)), 0.0, d),
            Says::Unproved
        );
        assert_eq!(says(None, 0.0, d), Says::Unproved);
        // the rounding part: met where it is at most 1e-6 d, its width then the allowance
        assert_eq!(
            says(Some(&m(2.0 - 1e-7, 2.0 + 1e-7, 0.0, 2e-7, true)), 0.0, d),
            Says::Met
        );
        assert_eq!(
            says(Some(&m(2.0 - 1e-5, 2.0 + 1e-5, 0.0, 2e-5, true)), 0.0, d),
            Says::Unproved
        );
        // the truncation part past the stop is not measured to it
        assert_eq!(
            says(Some(&m(2.0 - 1e-8, 2.0 + 1e-8, 2e-8, 0.0, true)), 0.0, d),
            Says::Unproved
        );
        // the construction's bound counts as rounding
        assert_eq!(says(Some(&at(2.0)), 1e-5, d), Says::Unproved);
        assert_eq!(says(Some(&at(2.0)), f64::INFINITY, d), Says::Unproved);
        // a workable distance is the lower end, met by the same extension
        assert_eq!(
            workable(Some(&m(1.0, 1.0 + 1e-10, 1e-10, 0.0, true)), 0.0),
            Some(1.0)
        );
        assert_eq!(workable(Some(&m(1.0, 1.1, 0.0, 0.0, false)), 0.0), None);
        assert!(reaches(Some(&m(2.0, 2.5, 0.5, 0.0, true)), 0.0, d));
        assert!(!reaches(Some(&m(1.0, 2.5, 0.0, 0.0, true)), 0.0, d));
    }
}
