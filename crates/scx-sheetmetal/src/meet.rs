// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09 (`feature-sheet-metal` `flat/meet.rs`).
//! How the pieces of a sheet's flat meet a flange laid out in a hole (an internal flange, or
//! tongue): the middle of a bend's zone, whether two bends' lines cross, how far a piece hanging
//! from a bend runs into another across that bend, and which way the straight edges two pieces
//! share run. An application refuses a tongue whose flat does not lie clear in its hole from
//! these; the pieces' common part comes from its planar booleans.
//!
//! [`shared_edge_ways`] reads each pair of its outlines' lines once; [`overlap_across`] reads each
//! segment of its outlines' outer loops once, halving a curve's span until its reach is known to
//! [`REACH`].
//!
//! | pin | here |
//! |---|---|
//! | `Option<(f64, f64)>`, `None` for a zone of no length or a reach not measured | [`Overrun`] and [`SharedEdges`], refused by a [`MeetRefusal`] |
//! | `Region2`, `Vec2` | [`Outline`], [`Point2`] |
//! | `region_extent_along` from the kernel | the crate's own reach along a way, read off the curves |

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

use crate::cross::{extent_along, extremes};
use crate::develop::Zone;
use crate::outline::Outline;
use crate::seg::{Seg, cross};

/// How far (mm) a point may lie off a line and still lie on it, and how long a stretch two
/// edges share must be to count: the planar booleans' rounding of the edges they cut.
const ON_LINE: f64 = 1e-7;

/// How closely (mm) [`overlap_across`] measures how far a curved edge reaches across a bend:
/// well inside [`ON_LINE`], the planar booleans' rounding.
const REACH: f64 = 1e-9;

/// The sine of the angle below which two bends' lines are parallel ([`zones_cross`]).
const PARALLEL: f64 = 1e-6;

/// How far (the sine or the cosine of the angle) an edge may turn from a bend's line and still
/// run along it or across it ([`shared_edge_ways`]).
const SQUARE: f64 = 0.1;

/// Why [`overlap_across`] or [`shared_edge_ways`] gives no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeetRefusal {
    /// The zone's near edge has no length: no way along the bend.
    ZoneLength,
    /// A curve's reach across the bend did not tighten to [`REACH`], or an outline's box is not
    /// known.
    Reach,
}

impl core::fmt::Display for MeetRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::ZoneLength => "the bend's zone has no length",
            Self::Reach => "a curve's reach across the bend is not measured",
        })
    }
}

impl core::error::Error for MeetRefusal {}

/// How a piece hanging from a bend runs into another across it ([`overlap_across`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Overrun {
    /// How far the piece's far end lies past where the common part begins: 0 at least.
    pub past: f64,
    /// How far the common part reaches: 0 at least.
    pub overlap: f64,
}

/// How long the straight edges two pieces share run along a bend and across it
/// ([`shared_edge_ways`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SharedEdges {
    /// Along the bend's line: a piece's tip on another's edge.
    pub along: f64,
    /// Square to it: a piece's side along another's.
    pub across: f64,
}

/// The middle of a bend's zone in the flat: the mean of its edges' ends.
#[must_use]
pub fn zone_middle(zone: &Zone) -> Point2 {
    let ([n0, n1], [f0, f1]) = (zone.near, zone.far);
    Point2::new(
        (n0.x + n1.x + f0.x + f1.x) * 0.25,
        (n0.y + n1.y + f0.y + f1.y) * 0.25,
    )
}

/// The way along a bend's zone: along its near edge, from its first end to its second. `None`
/// for an edge of no length.
fn way(zone: &Zone) -> Option<UnitVec2> {
    let [n0, n1] = zone.near;
    (n1 - n0).normalized()
}

/// Whether the lines of two bends in the flat cross: both have a length, and they are not
/// parallel (the sine of the angle between them above [`PARALLEL`]).
#[must_use]
pub fn zones_cross(a: &Zone, b: &Zone) -> bool {
    match (way(a), way(b)) {
        (Some(d), Some(e)) => cross(*d, *e).abs() > PARALLEL,
        _ => false,
    }
}

/// How piece `a` of a flat, hanging from the bend whose zone is `zone`, runs into another piece
/// where they overlap (`common`, their common part): measured across the bend, away from it on
/// `a`'s side (the side its box's middle lies on), how far `a`'s far end lies past where `common`
/// begins, and how far `common` reaches. Each is read off the outlines' own edges, curves
/// included, not a curve's control points; holes lie inside an outline, so its outer loop is
/// read.
///
/// # Errors
/// [`MeetRefusal::ZoneLength`] for a zone of no length; [`MeetRefusal::Reach`] for an outline
/// whose reach is not measured.
pub fn overlap_across(
    a: &Outline,
    common: &[Outline],
    zone: &Zone,
) -> Result<Overrun, MeetRefusal> {
    let e = way(zone).ok_or(MeetRefusal::ZoneLength)?;
    let m = zone_middle(zone);
    let centre = loop_box(a.outer()).ok_or(MeetRefusal::Reach)?.mid();
    let side = if (centre - m).dot(*e.perp()) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let n = *e.perp() * side;
    let reach = |o: &Outline| extent_along(o.outer(), n, REACH).ok_or(MeetRefusal::Reach);
    let (_, far) = reach(a)?;
    let (lo, hi) = common
        .iter()
        .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), o| {
            let (l, h) = reach(o)?;
            Ok((lo.min(l), hi.max(h)))
        })?;
    Ok(Overrun {
        past: (far - lo).max(0.0),
        overlap: (hi - lo).max(0.0),
    })
}

/// The box of a loop: its segments' ends and their furthest points along `x` and `y` (the pin's
/// `loop_box`). `None` for an empty loop.
fn loop_box(segs: &[Seg]) -> Option<Extent2d> {
    let ways = [Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)];
    Extent2d::hull(segs.iter().flat_map(|s| extremes(s, &ways)))
}

/// How long the straight edges that pieces `a` and `b` of a flat share run along the bend whose
/// zone is `zone` (a piece's tip on another's edge), and across it (a piece's sides along
/// another's), each within [`SQUARE`] of the bend's line or of square to it. Two edges share
/// what of them lies on one line, within [`ON_LINE`].
///
/// # Errors
/// [`MeetRefusal::ZoneLength`] for a zone of no length.
pub fn shared_edge_ways(a: &Outline, b: &Outline, zone: &Zone) -> Result<SharedEdges, MeetRefusal> {
    let e = *way(zone).ok_or(MeetRefusal::ZoneLength)?;
    let lines = |o: &Outline| -> Vec<(Point2, Point2)> {
        o.loops()
            .flatten()
            .filter_map(|s| match *s {
                Seg::Line { start, end } => Some((start, end)),
                _ => None,
            })
            .collect()
    };
    let others = lines(b);
    let mut shared = SharedEdges {
        along: 0.0,
        across: 0.0,
    };
    for (p, q) in lines(a) {
        let Some(d) = (q - p).normalized() else {
            continue;
        };
        let d = *d;
        let len = p.distance(q);
        for &(u, v) in &others {
            if cross(d, u - p).abs() > ON_LINE || cross(d, v - p).abs() > ON_LINE {
                continue;
            }
            let (s, t) = ((u - p).dot(d), (v - p).dot(d));
            let common = s.max(t).min(len) - s.min(t).max(0.0);
            if common > ON_LINE {
                if cross(d, e).abs() < SQUARE {
                    shared.along += common;
                } else if d.dot(e).abs() < SQUARE {
                    shared.across += common;
                }
            }
        }
    }
    Ok(shared)
}
