// Written for solidcorex. Apache-2.0.
//! The pin's coincidence tests of two saddles (`surface::p8` `quarter_turned_saddles`, #19957),
//! asked of the general intersection, which replaces `Surface::coincidence_check` (row PT65):
//! the pin asks whether two surfaces coincide anywhere, scx asks where they meet and gets the
//! shared region with the rest.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{SharedRegion, intersect_sampled};
use super::{acc, mm};

/// The pin's tolerance for these cases.
const TOL: f64 = 1e-5;

type Patch = (Surface, Extent2d);

/// The bilinear patch through the corners `p00, p10, p01, p11` over the unit square.
fn bilinear(c: [[f64; 3]; 4]) -> Patch {
    let [p00, p10, p01, p11] = c;
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 2, [p00, p01, p10, p11].to_vec()).unwrap(),
        None,
    )
    .unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// The strip along x, `z = -xy/100` (|x| <= 50, |y| <= 1), and the one along y, `z = xy/100`
/// (|x| <= 1, |y| <= 50): bilinear patches are exact saddles.
fn quarter_turned_saddles() -> [Patch; 2] {
    [
        bilinear([
            [-50.0, -1.0, -0.5],
            [50.0, -1.0, 0.5],
            [-50.0, 1.0, 0.5],
            [50.0, 1.0, -0.5],
        ]),
        bilinear([
            [-1.0, -50.0, 0.5],
            [1.0, -50.0, -0.5],
            [-1.0, 50.0, -0.5],
            [1.0, 50.0, 0.5],
        ]),
    ]
}

fn meet(a: &Patch, b: &Patch) -> Result<super::super::Traced, crate::SsiError> {
    intersect_sampled(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        Resolution::new(mm(TOL)).unwrap(),
        mm(1e-3),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(t, _)| t)
}

/// `saddles_that_cross_at_a_point_are_not_coincident`: the saddles meet along the axes only,
/// where they cross, and part by `2|xy|/100` (0.02 at the corners of their common square).
/// They share no region in either order: the answer is curves along the axes only.
#[test]
fn saddles_that_cross_meet_along_the_axes_only() {
    let [a, b] = quarter_turned_saddles();
    for (p, q) in [(&a, &b), (&b, &a)] {
        let t = meet(p, q).unwrap();
        assert!(t.coincident.is_empty(), "{t:?}");
        assert!(!t.branches.is_empty(), "{t:?}");
        for b in &t.branches {
            let (lo, hi) = b.curve.knot_vector().ends();
            for i in 0..=8 {
                let s = lo + (hi - lo) * f64::from(i) / 8.0;
                let x = b.curve.point(s, scx_nurbs::Approach::Below).unwrap();
                assert!(
                    x[0].abs().min(x[1].abs()) < 1e-3 && x[2].abs() < 1e-3,
                    "{x:?}"
                );
            }
        }
    }
}

/// `a_saddle_is_coincident_with_itself_reparameterised`: the first saddle with its
/// parameters swapped is one surface with it, so the two share their whole square, in either
/// order, and nothing else is found.
#[test]
fn a_saddle_reparameterised_shares_its_whole_square() {
    let [a, _] = quarter_turned_saddles();
    let swapped = bilinear([
        [-50.0, -1.0, -0.5],
        [-50.0, 1.0, 0.5],
        [50.0, -1.0, 0.5],
        [50.0, 1.0, -0.5],
    ]);
    for (p, q) in [(&a, &swapped), (&swapped, &a)] {
        let t = meet(p, q).unwrap();
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        let [SharedRegion::InBothFaces(at)] = &t.coincident[..] else {
            panic!("{t:?}");
        };
        for [u, v] in at {
            assert!((p.0.point(*u) - q.0.point(*v)).length() < TOL);
        }
    }
}
