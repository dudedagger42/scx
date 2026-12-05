// Written for solidcorex. Apache-2.0.
//! Regions with their narrow parts worn away: the pin's ops `mid_sheet::eroded`, with the
//! kernel's `surface::mid_sheet::eroding_copies`.
//!
//! | pin | here |
//! |---|---|
//! | `eroding_copies`: the regions and eight copies moved `width / 2` along directions 45 degrees apart (the first along x) | [`eroding_copies`] |
//! | `eroded`: the copies' common part by exact region Booleans at a tolerance, empty as soon as one step is | [`eroded`], by [`boolean_chorded`] at the caller's resolution |
//! | `Region2::translated` | [`Region`]s rebuilt from [`Segment::translated`] |

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::fmath::{cos, sin};
use scx_num::units::Resolution;
use scx_num::vector2d::Vec2;

use crate::boolean::{RegionBooleanError, RegionOp, boolean_chorded};
use crate::error::PlanarError;
use crate::region::Region;
use crate::segment::Segment;

/// Why [`eroded`] or [`eroding_copies`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ErodeError {
    /// A width that is not finite or not above zero.
    Width,
    /// A moved copy of a region is not one (a coordinate past the representable range).
    Moved(PlanarError),
    /// The Boolean of the copies did not answer.
    Boolean(RegionBooleanError),
}

impl core::fmt::Display for ErodeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Width => f.write_str("the width is not finite and above zero"),
            Self::Moved(e) => write!(f, "a moved copy is no region: {e}"),
            Self::Boolean(e) => write!(f, "the copies' common part: {e}"),
        }
    }
}

impl core::error::Error for ErodeError {}

/// Nine copies of `regions` whose common part keeps every part of them wider than `width`:
/// the regions themselves, and eight copies each moved `width / 2` along one of eight
/// directions 45 degrees apart (the first along x). A disc of the regions wider than `width`
/// keeps its centre in all nine; a straight strip no wider than `width cos 22.5 deg` (about
/// 0.92 `width`) in any direction keeps none, as two opposite copies stand at least that far
/// apart across it. The directions sample the disc's, so a narrow part that bends or
/// branches may keep some area: the common part errs toward keeping.
///
/// # Errors
///
/// [`ErodeError::Width`] for a `width` that is not finite or not above zero;
/// [`ErodeError::Moved`] where a moved copy is no region.
pub fn eroding_copies(
    regions: &[Region],
    width: f64,
    res: Resolution,
) -> Result<Vec<Vec<Region>>, ErodeError> {
    if !(width.is_finite() && width > 0.0) {
        return Err(ErodeError::Width);
    }
    let step = width * 0.5;
    let mut copies = Vec::with_capacity(9);
    copies.push(regions.to_vec());
    for k in 0..8_u8 {
        let angle = f64::from(k) * core::f64::consts::FRAC_PI_4;
        let shift = Vec2::new(cos(angle) * step, sin(angle) * step);
        let moved = regions
            .iter()
            .map(|r| translated(r, shift, res))
            .collect::<Result<Vec<_>, _>>()?;
        copies.push(moved);
    }
    Ok(copies)
}

/// What [`eroded`] left, and on what basis.
#[derive(Debug, Clone)]
pub struct Eroded {
    /// The regions left.
    pub regions: Vec<Region>,
    /// `None` where every Boolean was exact; [`crate::boolean::CHORDED`] where an ellipse arc
    /// or a cubic in the regions was read off chords in one.
    pub basis: Option<Basis>,
}

/// What is left of `regions` with their narrow parts worn away: the common part of
/// [`eroding_copies`], by region Booleans at `res` (exact; an ellipse arc or a cubic is read off chords, and the answer's `basis` says so). Never empty when a part is wider
/// than `width`; empty when every part is a straight strip no wider than about 0.92 `width`,
/// and for no regions.
///
/// # Errors
///
/// As [`eroding_copies`]; [`ErodeError::Boolean`] where a Boolean of the copies does not
/// answer (an undecided meet, the budget or stop).
pub fn eroded(
    regions: &[Region],
    width: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Eroded, ErodeError> {
    if regions.is_empty() {
        return Ok(Eroded {
            regions: Vec::new(),
            basis: None,
        });
    }
    let mut basis = None;
    let mut copies = eroding_copies(regions, width, res)?.into_iter();
    let mut common = copies.next().unwrap_or_default();
    for copy in copies {
        let a: Vec<&Region> = common.iter().collect();
        let b: Vec<&Region> = copy.iter().collect();
        let pieces = boolean_chorded(&a, &b, RegionOp::Intersect, res, budget, stop)
            .map_err(ErodeError::Boolean)?;
        basis = basis.or_else(|| pieces.first().and_then(|p| p.basis));
        common = pieces.into_iter().map(|p| p.region).collect();
        if common.is_empty() {
            break;
        }
    }
    Ok(Eroded {
        regions: common,
        basis,
    })
}

/// `r` moved by `shift`, validated again at `res`.
fn translated(r: &Region, shift: Vec2, res: Resolution) -> Result<Region, ErodeError> {
    let moved = |segments: &[Segment]| -> Vec<Segment> {
        segments.iter().map(|s| s.translated(shift)).collect()
    };
    Region::new(
        moved(r.outer().segments()),
        r.holes().iter().map(|h| moved(h.segments())).collect(),
        res,
    )
    .map_err(ErodeError::Moved)
}
