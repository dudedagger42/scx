// Written for solidcorex. Apache-2.0.
//! A strip of a plane where a straight silhouette is suppressed, for example where a cut on
//! either side of a section jog hides an apparent contour between the cut faces (#23856; the
//! pin's `hlr::silhouette::SilhouetteClip`).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `SilhouetteClip::new` (`None` for a bad strip) | [`SilhouetteClip::new`] ([`BadClip`], typed) |
//! | `SilhouetteClip::remaining` | [`SilhouetteClip::remaining`] (whole; the box test `slab` is the strip's two axes: the strip has no extent across its normal) |
//! | `Prepared::clip_silhouettes`, `omit_edges`, `restrict_line_edge` | [`Omissions`], handed to [`crate::Scene::hidden_lines_without`]: by body and edge, not a prepared body's record index; a range on an edge that is no line is [`crate::HlrError::NotALineEdge`] where the drawing is made (the pin answered `false` at the call) |

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;

use scx_num::vector3d::{Point3, Vec3};

/// Why a strip is not one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BadClip {
    /// `start` and `end` are the same point, or `up` has no length.
    NoDirection,
    /// The base and `up` are not perpendicular.
    NotPerpendicular,
    /// The tolerance is negative or not finite.
    BadTolerance,
    /// A height range that is not finite and increasing, or ranges that are not sorted and
    /// disjoint.
    BadHeights,
}

impl fmt::Display for BadClip {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoDirection => "a strip of no base or no up direction",
            Self::NotPerpendicular => "the strip's base and up are not perpendicular",
            Self::BadTolerance => "the tolerance must be finite and not negative",
            Self::BadHeights => "the heights must be finite, increasing, sorted and disjoint",
        })
    }
}

impl core::error::Error for BadClip {}

/// A strip of a plane where a straight silhouette is suppressed.
#[derive(Debug, Clone, PartialEq)]
pub struct SilhouetteClip {
    origin: Point3,
    along: Vec3,
    up: Vec3,
    normal: Vec3,
    width: f64,
    heights: Vec<[f64; 2]>,
    tolerance: f64,
}

impl SilhouetteClip {
    /// The strip spans from `start` to `end` along its base, and across sorted disjoint
    /// `heights` along `up`. The two directions must be perpendicular.
    ///
    /// # Errors
    ///
    /// [`BadClip`] for a base or `up` of no length, directions not perpendicular, a tolerance
    /// that is negative or not finite, or heights not finite, increasing, sorted and disjoint.
    pub fn new(
        start: Point3,
        end: Point3,
        up: Vec3,
        heights: Vec<[f64; 2]>,
        tolerance: f64,
    ) -> Result<Self, BadClip> {
        let base = end - start;
        let (Some(along), Some(up)) = (base.normalized(), up.normalized()) else {
            return Err(BadClip::NoDirection);
        };
        let (along, up) = (along.as_vec(), up.as_vec());
        // perpendicular within the pin's 1e-9 (a cosine)
        if along.dot(up).abs() > 1e-9 {
            return Err(BadClip::NotPerpendicular);
        }
        if !(tolerance.is_finite() && tolerance >= 0.0) {
            return Err(BadClip::BadTolerance);
        }
        if !heights
            .iter()
            .all(|&[lo, hi]| lo.is_finite() && hi.is_finite() && lo < hi)
            || !heights
                .windows(2)
                .all(|w| matches!(w, [[_, hi], [lo, _]] if hi <= lo))
        {
            return Err(BadClip::BadHeights);
        }
        Ok(Self {
            origin: start,
            along,
            up,
            normal: along.cross(up),
            width: base.length(),
            heights,
            tolerance,
        })
    }

    /// The strip moved by `by` (a scene's offset).
    #[must_use]
    pub fn moved(mut self, by: Vec3) -> Self {
        self.origin += by;
        self
    }

    /// Keep the parts of a line's sorted, disjoint parameter ranges that fall outside the
    /// strip. Parameters run from 0 at `a` to 1 at `b`, with all ranges inside `[0, 1]`.
    #[must_use]
    pub fn remaining(&self, a: Point3, b: Point3, ranges: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        if ranges.is_empty() {
            return ranges;
        }
        let (a, b) = (a - self.origin, b - self.origin);
        if !(self.normal.dot(a).abs() <= self.tolerance
            && self.normal.dot(b).abs() <= self.tolerance)
        {
            return ranges;
        }
        // the line in the strip's plane: (along, up) coordinates
        let local = |p: Vec3| [self.along.dot(p), self.up.dot(p)];
        let (p, d) = (local(a), local(b - a));
        let len = (b - a).length();
        if !(len.is_finite() && len > 0.0) {
            return ranges;
        }
        let tol = self.tolerance;
        let mut cuts: Vec<[f64; 2]> = self
            .heights
            .iter()
            .filter_map(|&[lo, hi]| {
                slab(p, d, [-tol, lo], [self.width + tol, hi]).filter(|&[lo, hi]| lo < hi)
            })
            .collect();
        if cuts.is_empty() {
            return ranges;
        }
        // The heights map to parameters in reverse order when the silhouette runs down.
        if d[1] < 0.0 {
            cuts.reverse();
        }
        let eps = tol / len;
        let mut kept = Vec::new();
        for [lo, hi] in ranges {
            let first = cuts.partition_point(|&[_, end]| end <= lo);
            if cuts.get(first).is_none_or(|&[start, _]| start >= hi) {
                kept.push([lo, hi]);
                continue;
            }
            let mut cursor = lo;
            for &[a, b] in cuts
                .iter()
                .skip(first)
                .take_while(|&&[start, _]| start < hi)
            {
                if a > cursor + eps {
                    kept.push([cursor, a]);
                }
                cursor = cursor.max(b);
            }
            if hi > cursor + eps {
                kept.push([cursor, hi]);
            }
        }
        kept
    }
}

/// The ray parameter range, from 0 on, inside the box `lo`..`hi` (the pin's `slab`, in the
/// strip's two axes).
fn slab(p: [f64; 2], d: [f64; 2], lo: [f64; 2], hi: [f64; 2]) -> Option<[f64; 2]> {
    let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..2 {
        let (Some(&o), Some(&dd), Some(&a), Some(&b)) = (p.get(k), d.get(k), lo.get(k), hi.get(k))
        else {
            return None;
        };
        if dd.abs() < 1e-300 {
            if o < a || o > b {
                return None;
            }
        } else {
            let (x, y) = ((a - o) / dd, (b - o) / dd);
            t0 = t0.max(x.min(y));
            t1 = t1.min(x.max(y));
        }
    }
    (t1 >= t0.max(0.0)).then_some([t0.max(0.0), t1])
}

/// The most ranges one edge is restricted to (the pin's `MAX_ITEMS`).
pub const MAX_RANGES: usize = 100_000;

/// Why ranges of an edge are not taken.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BadRanges {
    /// More than [`MAX_RANGES`].
    TooMany,
    /// A range not inside `[0, 1]` with its start below its end, or ranges not sorted and
    /// disjoint.
    NotSorted,
}

impl fmt::Display for BadRanges {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::TooMany => "too many ranges for one edge",
            Self::NotSorted => "ranges must lie in 0..1, increase, and be sorted and disjoint",
        })
    }
}

impl core::error::Error for BadRanges {}

/// What a drawing leaves out besides what the view hides (the pin's `Prepared::omit_edges`,
/// `restrict_line_edge` and `clip_silhouettes`): whole edges, parts of straight edges, and the
/// parts of straight silhouettes inside coplanar strips. A left-out part takes no part in the
/// drawing's crossings, visibility or coincidence, and does not cover a coincident line; the
/// faces beside it still occlude.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Omissions {
    omitted: BTreeSet<(usize, EdgeId)>,
    ranges: BTreeMap<(usize, EdgeId), Vec<[f64; 2]>>,
    clips: Vec<(usize, SilhouetteClip)>,
}

impl Omissions {
    /// Leave the edges of the scene's body `body` out of the drawing.
    pub fn omit_edges(&mut self, body: usize, edges: impl IntoIterator<Item = EdgeId>) {
        self.omitted.extend(edges.into_iter().map(|e| (body, e)));
    }

    /// Draw only the sorted, disjoint `ranges` of a straight edge of body `body`, each
    /// measured from 0 at the edge's start to 1 at its end. The edge is checked to be a line
    /// when the drawing is made.
    ///
    /// # Errors
    ///
    /// [`BadRanges`].
    pub fn restrict_line_edge(
        &mut self,
        body: usize,
        edge: EdgeId,
        ranges: &[[f64; 2]],
    ) -> Result<(), BadRanges> {
        if ranges.len() > MAX_RANGES {
            return Err(BadRanges::TooMany);
        }
        let sorted = ranges
            .iter()
            .all(|&[lo, hi]| 0.0 <= lo && lo < hi && hi <= 1.0)
            && ranges
                .windows(2)
                .all(|pair| matches!(pair, [[_, end], [start, _]] if end <= start));
        if !sorted {
            return Err(BadRanges::NotSorted);
        }
        self.ranges.insert((body, edge), ranges.to_vec());
        Ok(())
    }

    /// Suppress the straight silhouettes of body `body` inside `clips`.
    pub fn clip_silhouettes(
        &mut self,
        body: usize,
        clips: impl IntoIterator<Item = SilhouetteClip>,
    ) {
        self.clips.extend(clips.into_iter().map(|c| (body, c)));
    }

    pub(crate) fn omits(&self, body: usize, edge: EdgeId) -> bool {
        self.omitted.contains(&(body, edge))
    }

    pub(crate) fn restriction(&self, body: usize, edge: EdgeId) -> Option<&[[f64; 2]]> {
        self.ranges.get(&(body, edge)).map(Vec::as_slice)
    }

    /// The parameter `ranges` of a straight silhouette of body `body` through `a` at `t0`
    /// and `b` at `t1` (the curve's parameter is linear in between), less the strips.
    pub(crate) fn clipped(
        &self,
        body: usize,
        (a, t0): (Point3, f64),
        (b, t1): (Point3, f64),
        ranges: Vec<[f64; 2]>,
    ) -> Vec<[f64; 2]> {
        let span = t1 - t0;
        if span.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater)
            || !span.is_finite()
            || !self.clips.iter().any(|(i, _)| *i == body)
        {
            return ranges;
        }
        let mut unit: Vec<[f64; 2]> = ranges
            .iter()
            .map(|r| [(r[0] - t0) / span, (r[1] - t0) / span])
            .collect();
        for (_, clip) in self.clips.iter().filter(|(i, _)| *i == body) {
            unit = clip.remaining(a, b, unit);
        }
        unit.into_iter()
            .map(|r| [t0 + r[0] * span, t0 + r[1] * span])
            .collect()
    }
}
