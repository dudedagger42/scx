// Written for solidcorex. Apache-2.0.
//! A face long in `v` taken in bands between its surface's `v` breaks (the pin's
//! `boundary_properties`, #14460).
//!
//! The boundary integral reads `G(u, v) = ∫_base^v F(u, s) ds` at each sample of a trim. From
//! one base that integral crosses every knot span below the sample, so a face with a trim
//! sample in each of its spans costs the square of them. With a floor at each `v` break, a
//! piece of a trim in band `j` integrates from the floor of `j` only. What is left out is the
//! full height of each band `i` below it, `G_i(u)`, a function of `u` alone, so its integral
//! along the piece is `H_i(u_end) - H_i(u_start)` with `H_i' = G_i`: the piece's ends decide
//! it. Over all the loops band `i` adds `Σ c ∫ G_i du`, `c` the signed count of the ends at or
//! before `u`, one cell between each two ends where `c` is not zero.
//!
//! Which band a piece is given moves only where the work falls, never the sum: the regrouping
//! is exact for any floor, also where a crossing is missed or found a little off.

/// The fewest `v` breaks above the base for which a face is banded (the pin's): with fewer the
/// inner integrals are short already and the cells cost more than they save.
const MIN_BANDS: usize = 12;

/// A trim entering or leaving the part of the face above a band.
#[derive(Clone, Copy, Debug, PartialEq)]
struct End {
    band: usize,
    u: f64,
    /// What the count changes by at `u`.
    step: i32,
    /// A bound of the rounding of `u`.
    off: f64,
}

/// The bands of one face and where its trims cross them.
#[derive(Debug)]
pub(crate) struct Bands {
    /// The base, then each `v` break above it; the base alone where the face is not banded.
    floors: Vec<f64>,
    ends: Vec<End>,
}

/// A cell `[u.0, u.1]` of a band, under `count` trims more to one side than the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Cell {
    pub(crate) u: (f64, f64),
    pub(crate) count: i32,
}

/// The whole height of one band, as far as it lies under the trims.
#[derive(Debug)]
pub(crate) struct Band {
    pub(crate) v: (f64, f64),
    pub(crate) cells: Vec<Cell>,
    /// An end of the band's, and the sum of the ends' roundings: moving an end by its rounding
    /// moves the sum by that times `G_i` there.
    pub(crate) end: f64,
    pub(crate) off: f64,
}

impl Bands {
    /// The bands of a face whose inner integrals run from `base`, its surface's `v` breaks
    /// being `lines`, in order.
    pub(crate) fn new(base: f64, lines: &[f64]) -> Self {
        let mut floors = vec![base];
        if lines.len() >= MIN_BANDS {
            floors.extend(lines.iter().copied().filter(|&l| l > base));
        }
        Self {
            floors,
            ends: Vec::new(),
        }
    }

    /// The band `v` lies in, a floor belonging to the band above it. Band 0 reaches down
    /// without end.
    pub(crate) fn of(&self, v: f64) -> usize {
        self.floors.partition_point(|&f| f <= v).saturating_sub(1)
    }

    /// The `v` the inner integrals of band `band` run from.
    pub(crate) fn floor(&self, band: usize) -> f64 {
        self.floors.get(band).copied().unwrap_or(f64::NAN)
    }

    /// Records a trim passing from band `from` to band `to` at `u`, `u` rounded by at most
    /// `off`. A trim starts from band 0 and ends in it: nothing lies below band 0.
    pub(crate) fn pass(&mut self, from: usize, to: usize, u: f64, off: f64) {
        let (bands, step) = if from < to {
            (from..to, -1)
        } else {
            (to..from, 1)
        };
        self.ends
            .extend(bands.map(|band| End { band, u, step, off }));
    }

    /// Each band with a trim above it, from the lowest, its cells split at the `u_lines` (the
    /// surface's `u` breaks, in order).
    pub(crate) fn full(mut self, u_lines: &[f64]) -> Vec<Band> {
        self.ends
            .sort_by(|a, b| a.band.cmp(&b.band).then(a.u.total_cmp(&b.u)));
        let mut out = Vec::new();
        for ends in self.ends.chunk_by(|a, b| a.band == b.band) {
            let Some(&End { band, u: end, .. }) = ends.first() else {
                continue;
            };
            let (Some(&lo), Some(&hi)) = (self.floors.get(band), self.floors.get(band + 1)) else {
                continue;
            };
            out.push(Band {
                v: (lo, hi),
                cells: cells(ends, u_lines),
                end,
                off: ends.iter().map(|e| e.off).sum(),
            });
        }
        out
    }
}

/// The cells between one band's `ends`, in order of `u`. An interval is split where its count
/// changes and at the `u_lines`, not at every end inside it.
fn cells(ends: &[End], u_lines: &[f64]) -> Vec<Cell> {
    let mut steps: Vec<(f64, i32)> = Vec::new();
    let mut count = 0;
    for at in ends.chunk_by(|a, b| a.u == b.u) {
        let step: i32 = at.iter().map(|e| e.step).sum();
        if let (Some(e), true) = (at.first(), step != 0) {
            count += step;
            steps.push((e.u, count));
        }
    }
    let mut out = Vec::new();
    for w in steps.windows(2) {
        let [(from, count), (to, _)] = *w else {
            continue;
        };
        if count == 0 {
            continue;
        }
        let first = u_lines.partition_point(|&l| l <= from);
        let inside = u_lines.iter().skip(first).take_while(|&&l| l < to);
        let mut at = from;
        for &next in inside.chain([&to]) {
            out.push(Cell {
                u: (at, next),
                count,
            });
            at = next;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lines(n: u32) -> Vec<f64> {
        (1..=n).map(f64::from).collect()
    }

    /// The pin's threshold: eleven lines keep the one base, twelve make thirteen bands.
    #[test]
    fn twelve_lines_make_bands() {
        let few = Bands::new(0.5, &lines(11));
        assert_eq!((few.of(7.5), few.floor(0)), (0, 0.5));
        let many = Bands::new(0.5, &lines(12));
        assert_eq!(many.floors.len(), 13);
        assert_eq!(
            [0.2, 0.5, 0.9, 1.0, 12.0, 40.0].map(|v| many.of(v)),
            [0, 0, 0, 1, 12, 12]
        );
        assert_eq!(many.floor(3), 3.0);
    }

    /// A counter-clockwise box over `u` in `[1, 4]` up to band 2: each band below its top is
    /// one interval, split at the `u` line inside it, counted once.
    #[test]
    fn a_box_covers_the_bands_under_it_once() {
        let mut b = Bands::new(0.0, &lines(12));
        // The bottom in band 0, up the right side, back along the top, down the left side.
        b.pass(0, 1, 4.0, 0.25);
        b.pass(1, 2, 4.0, 0.25);
        b.pass(2, 0, 4.0, 0.0);
        b.pass(0, 2, 4.0, 0.0);
        b.pass(2, 0, 1.0, 0.0);
        b.pass(0, 2, 1.0, 0.0);
        b.pass(2, 1, 1.0, 0.5);
        b.pass(1, 0, 1.0, 0.5);
        let full = b.full(&[0.0, 1.0, 2.0, 4.0, 5.0]);
        assert_eq!(full.len(), 2);
        for (i, band) in full.iter().enumerate() {
            assert_eq!(band.v, (f64::from(i as u32), f64::from(i as u32 + 1)));
            let cell = |a, b| Cell {
                u: (a, b),
                count: 1,
            };
            assert_eq!(band.cells, [cell(1.0, 2.0), cell(2.0, 4.0)]);
            assert_eq!(band.off, 0.75);
        }
    }

    /// Two trims that meet at one `u` from either side leave no cell, only their rounding.
    #[test]
    fn ends_that_cancel_leave_their_rounding() {
        let mut b = Bands::new(0.0, &lines(12));
        b.pass(0, 1, 3.0, 0.5);
        b.pass(1, 0, 3.0, 0.5);
        let full = b.full(&[]);
        let [band] = full.as_slice() else {
            panic!("{full:?}")
        };
        assert!(band.cells.is_empty());
        assert_eq!((band.end, band.off), (3.0, 1.0));
    }
}
