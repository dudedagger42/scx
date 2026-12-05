// Written for solidcorex. Apache-2.0.
//! An edge's enclosures over parameter ranges. A NURBS edge can have thousands of spans, and
//! a search that halves it would read all of them again at every level: here each span is
//! enclosed once, and a range is the hull of a few nodes of a binary tree over the spans
//! and of the two spans it meets in part.

use std::cell::OnceCell;

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::vector3d::{Point3, Vec3};

/// The point and its first `K` derivatives over a range.
type Over<const K: usize> = CurveJet<K, Ivl>;

/// A curve over an edge's interval.
pub(super) struct Spans<'a> {
    curve: &'a Curve,
    /// The interval's ends and the distinct knots inside it.
    breaks: Vec<f64>,
    first: OnceCell<Vec<Over<1>>>,
    second: OnceCell<Vec<Over<2>>>,
}

fn join3(a: Point3<Ivl>, b: Point3<Ivl>) -> Point3<Ivl> {
    Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

fn join<const K: usize>(a: Over<K>, b: &Over<K>) -> Over<K> {
    let mut d = a.d;
    for (x, y) in d.iter_mut().zip(&b.d) {
        *x = Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
    }
    CurveJet {
        point: join3(a.point, b.point),
        d,
    }
}

impl<'a> Spans<'a> {
    pub(super) fn new(curve: &'a Curve, lo: f64, hi: f64) -> Self {
        let mut breaks = vec![lo];
        if let Curve::Nurbs(n) = curve {
            breaks.extend(n.knots().iter().copied().filter(|t| lo < *t && *t < hi));
            breaks.dedup();
        }
        breaks.push(hi);
        Self {
            curve,
            breaks,
            first: OnceCell::new(),
            second: OnceCell::new(),
        }
    }

    /// How many spans there are.
    pub(super) const fn count(&self) -> usize {
        self.breaks.len() - 1
    }

    /// [`Curve::enclose_jet_over`]'s enclosure over `[lo, hi]`.
    pub(super) fn jet(&self, lo: f64, hi: f64) -> Over<1> {
        self.over(
            &self.first,
            |a, b| self.curve.enclose_jet_over(a, b),
            lo,
            hi,
        )
    }

    /// [`Curve::enclose_derivs_over`]'s to the second order over `[lo, hi]`.
    pub(super) fn jet2(&self, lo: f64, hi: f64) -> Over<2> {
        let read = |a, b| self.curve.enclose_derivs_over::<2>(Ivl::new(a, b));
        self.over(&self.second, read, lo, hi)
    }

    /// `tree[n + i]` is span `i`, `tree[k]` the hull of `tree[2 k]` and `tree[2 k + 1]`.
    fn over<const K: usize>(
        &self,
        tree: &OnceCell<Vec<Over<K>>>,
        read: impl Fn(f64, f64) -> Over<K>,
        lo: f64,
        hi: f64,
    ) -> Over<K> {
        let n = self.count();
        // The whole spans inside: from break `i` to break `j`.
        let i = self.breaks.partition_point(|t| *t < lo);
        let j = self.breaks.partition_point(|t| *t <= hi);
        let (Some(from), Some(to)) = (
            self.breaks.get(i).copied(),
            j.checked_sub(1).and_then(|j| self.breaks.get(j)).copied(),
        ) else {
            return read(lo, hi);
        };
        if n == 1 || from >= to {
            return read(lo, hi);
        }
        let tree = tree.get_or_init(|| {
            let leaves = self.breaks.iter().zip(self.breaks.iter().skip(1));
            let leaves: Vec<Over<K>> = leaves.map(|(a, b)| read(*a, *b)).collect();
            // From the leaves up, the nodes in reverse: the hull of each pair below.
            let mut up = leaves;
            up.reverse();
            let mut k = 0;
            while up.len() < 2 * n - 1 {
                if let (Some(r), Some(l)) = (up.get(k).copied(), up.get(k + 1)) {
                    up.push(join(r, l));
                }
                k += 2;
            }
            // Node 0 is none; it repeats the root.
            up.extend(up.last().copied());
            up.reverse();
            up
        });
        let (mut l, mut r) = (n + i, n + j - 1);
        let mut all: Option<Over<K>> = None;
        let mut add = |x: &Over<K>| all = Some(all.map_or(*x, |a| join(a, x)));
        while l < r {
            if l % 2 == 1 {
                tree.get(l).into_iter().for_each(&mut add);
                l += 1;
            }
            if r % 2 == 1 {
                r -= 1;
                tree.get(r).into_iter().for_each(&mut add);
            }
            l /= 2;
            r /= 2;
        }
        if lo < from {
            add(&read(lo, from));
        }
        if to < hi {
            add(&read(to, hi));
        }
        all.unwrap_or_else(|| read(lo, hi))
    }
}
