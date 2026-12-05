// Written for solidcorex. Apache-2.0.
//! A point inside a face (the pin's `CalculateAnInternalPoint`, `face::p2::internal_point`):
//! the one scan the Boolean classifies its faces by and a caller asks for a face's
//! interior point with.
//!
//! | pin (`topology::face::p2`) | here |
//! |---|---|
//! | 20 constant-v then 20 constant-u lines over the face's uv domain, at `j / 21` | the scan lines of [`SCANS`] over the box of the loops, along then across |
//! | each line classified against the face (`sm_FaceClassifyUVLine`), the first interval inside the face | each line cut by the loops' samples, its runs widest first, the first whose middle the face's own test proves inside ([`FaceRecord::contains_uv`]) |
//! | the point at `0.45` of that interval | the run's middle |
//! | a face no line meets inside: `NoInteriorPoint` | `None`, after the loops are sampled finer ([`DENSITIES`]) |
//!
//! Any point the face's own test proves inside is a point of the face, so the two routes
//! answer the same question; the point itself may differ.

use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::boundary::UvSide;
use crate::record::{FaceRecord, LoopRecord, UseGeom};
use crate::view::{Face, Stage};

/// Samples per use when a loop is measured in uv.
const SAMPLES: usize = 16;

/// The scan lines' fractions of the box, in order: off the middle by an odd step, so a
/// line seldom runs through a vertex.
const SCANS: [f64; 5] = [0.513_791, 0.381_966, 0.618_034, 0.257_135, 0.742_865];

/// [`SCANS`] and then lines nearer the box's sides, for [`FaceRecord::inner_uvs`]: a wall
/// that thins from one side of the face to the other is thickest near a side (CO7).
const SCANS_ACROSS: [f64; 9] = [
    0.513_791, 0.381_966, 0.618_034, 0.257_135, 0.742_865, 0.097_014, 0.902_986, 0.031_623,
    0.968_377,
];

/// The samples per use [`FaceRecord::inner_uv`] tries, in order: a region narrower than its
/// loops' chords' sag at the first (a ring 0.01 wide between circles of radius 4, whose
/// 16-chord polygons cross) is found at a finer one (research 75, BO29). Each finer try runs
/// only when the coarser found no point.
const DENSITIES: [usize; 3] = [SAMPLES, 16 * SAMPLES, 256 * SAMPLES];

impl FaceRecord {
    /// A uv point inside the region the record's loops bound: the middle of the widest run
    /// of a scan line across its loops' samples that [`FaceRecord::contains_uv`] proves
    /// inside, at the first of the sampling densities that finds one. `None` when no scan
    /// line finds such a run (a region the test cannot prove, a sliver the scans miss).
    #[must_use]
    pub fn inner_uv(&self) -> Option<Point2> {
        DENSITIES.into_iter().find_map(|n| {
            let mut got = None;
            scan_each(self, n, &SCANS, |uv| {
                got = Some(uv);
                true
            });
            got
        })
    }

    /// Points inside the record's region, one for each scan line that finds one, along then
    /// across, with lines nearer the box's sides after the middle ones, at the first sampling
    /// density that finds any: the first is [`FaceRecord::inner_uv`]'s point.
    #[must_use]
    pub fn inner_uvs(&self) -> Vec<Point2> {
        DENSITIES
            .into_iter()
            .map(|n| {
                let mut uvs = Vec::new();
                scan_each(self, n, &SCANS_ACROSS, |uv| {
                    uvs.push(uv);
                    false
                });
                uvs
            })
            .find(|uvs| !uvs.is_empty())
            .unwrap_or_default()
    }
}

impl<S: Stage> Face<'_, S> {
    /// A uv point inside the face: [`FaceRecord::inner_uv`].
    #[must_use]
    pub fn inner_uv(self) -> Option<Point2> {
        self.rec.inner_uv()
    }

    /// A point of the face away from its boundary (the pin's `CalculateAnInternalPoint`):
    /// its surface at [`Face::inner_uv`]. `None` where that is.
    #[must_use]
    pub fn inner_point(self) -> Option<Point3> {
        self.rec.inner_uv().map(|uv| self.rec.surface.point(uv))
    }
}

/// A loop's `samples` per use in uv, in its own direction.
fn ring_of(lp: &LoopRecord, samples: usize) -> Vec<Point2> {
    let mut out = Vec::with_capacity(lp.uses.len() * samples);
    for u in &lp.uses {
        match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                for k in 0..samples {
                    let f = k as f64 / samples as f64;
                    let t = match u.sense {
                        Sense::Forward => interval.min() + f * interval.length(),
                        Sense::Reversed => interval.max() - f * interval.length(),
                    };
                    out.push(curve.point(t));
                }
            }
            UseGeom::Point(p) => out.push(*p),
        }
    }
    out
}

/// Gives `take` points inside `face`'s region with its loops sampled `samples` times per
/// use, until it returns true: on each line of `scans` (along, then across), the middle of
/// the widest run the face's own test proves inside.
fn scan_each(
    face: &FaceRecord,
    samples: usize,
    scans: &[f64],
    mut take: impl FnMut(Point2) -> bool,
) {
    let rings: Vec<Vec<Point2>> = face.loops.iter().map(|lp| ring_of(lp, samples)).collect();
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in rings.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    if !(lo.x <= hi.x && lo.y <= hi.y) {
        return;
    }
    for across in [false, true] {
        for &f in scans {
            let mut hits = Vec::new();
            let at = if across {
                lo.x + f * (hi.x - lo.x)
            } else {
                lo.y + f * (hi.y - lo.y)
            };
            for r in &rings {
                let n = r.len();
                for i in 0..n {
                    let (Some(a), Some(b)) = (r.get(i), r.get((i + 1) % n)) else {
                        continue;
                    };
                    let (a0, a1, b0, b1) = if across {
                        (a.x, a.y, b.x, b.y)
                    } else {
                        (a.y, a.x, b.y, b.x)
                    };
                    if (a0 > at) != (b0 > at) {
                        hits.push(a1 + (at - a0) / (b0 - a0) * (b1 - a1));
                    }
                }
            }
            hits.sort_by(f64::total_cmp);
            let mut runs: Vec<(f64, f64)> = hits
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&[s, e]| (s, e))
                .collect();
            runs.sort_by(|p, q| (q.1 - q.0).total_cmp(&(p.1 - p.0)));
            for (s, e) in runs {
                let mid = 0.5 * (s + e);
                let uv = if across {
                    Point2::new(at, mid)
                } else {
                    Point2::new(mid, at)
                };
                if face.contains_uv(uv) == Some(UvSide::Inside) {
                    if take(uv) {
                        return;
                    }
                    break;
                }
            }
        }
    }
}
