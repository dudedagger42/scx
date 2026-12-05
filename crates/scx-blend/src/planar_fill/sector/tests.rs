// Written for solidcorex. Apache-2.0.
//! The sector rows on a bump (the pin's `convexity.rs` tests): one way of it is convex, the
//! other not, and the scan's cheap bound skips no violated row.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::Bernstein2;
use scx_num::qp::QpRows;
use scx_num::vector3d::Vec3;

use super::{DIRECTIONS, SectorRows, curvatures};
use crate::planar_fill::HomNet;
use crate::planar_fill::affine::AffinePatch;

/// A planar degree (2, 2) net over the unit square, moved along z by one unknown times the
/// bump `u^2 + v^2` (Bernstein coefficients `b_i + b_j`, `b = (0, 0, 1)`).
fn bump() -> AffinePatch {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            pts.push([f64::from(i) / 2.0, f64::from(j) / 2.0, 0.0, 1.0]);
        }
    }
    let b = [0.0, 0.0, 1.0];
    let z = b
        .iter()
        .flat_map(|bi| b.iter().map(move |bj| bi + bj))
        .collect();
    AffinePatch {
        base: HomNet { p: 2, q: 2, pts },
        shares: vec![(0, Bernstein2::new(2, 2, z).unwrap())],
    }
}

/// Every row of the source, dense.
fn dense(rows: &SectorRows) -> Vec<(Vec<f64>, f64)> {
    let mut out = Vec::new();
    let mut row = Vec::new();
    for slot in 0..rows.slot_count() {
        if let Some(b) = rows.row(slot, &mut row) {
            out.push((row.clone(), b));
        }
    }
    out
}

fn met(rows: &[(Vec<f64>, f64)], t: f64) -> bool {
    rows.iter().all(|(c, b)| c[0] * t >= *b)
}

#[test]
fn a_bump_is_convex_one_way_only() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curvatures(&patches, e, 6).unwrap().unwrap();
    assert_eq!(curv[0].side.abs(), 1.0);
    let rows = SectorRows::new(&patches, &curv, &[None], &[0.0], &[vec![1.0]]).unwrap();
    // 4 pieces, the fan of 16 directions and its closing one in pairs
    // at the largest degrees of l, m and n
    let (dp, dq) = curv[0]
        .fundamentals
        .at_zero
        .iter()
        .map(Bernstein2::degrees)
        .fold((0, 0), |(a, b), (p, q)| (a.max(p), b.max(q)));
    assert_eq!((dp, dq), (7, 7));
    assert_eq!(rows.slot_count(), 4 * (dp + 1) * (dq + 1) * 2 * DIRECTIONS);
    let all = dense(&rows);
    assert!(!all.is_empty());
    // z = t (u^2 + v^2) bends one way for t > 0 and the other for t < 0: exactly one meets
    // every row, and the flat patch, held a little inside, meets none of them all
    assert_ne!(met(&all, 1.0), met(&all, -1.0));
    assert!(!met(&all, 0.0));
}

#[test]
fn the_scan_finds_every_violated_row() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curvatures(&patches, e, 6).unwrap().unwrap();
    let rows = SectorRows::new(&patches, &curv, &[Some(0.3)], &[0.0], &[vec![1.0]]).unwrap();
    let taken = vec![false; rows.slot_count()];
    for t in [-1.0, -1.0e-3, 0.0, 1.0e-3, 1.0] {
        let mut row = Vec::new();
        let mut expected = Vec::new();
        for slot in 0..rows.slot_count() {
            if let Some(b) = rows.row(slot, &mut row) {
                let slack = row[0] * t - b;
                if slack < -1.0e-9 {
                    expected.push(slot);
                }
            }
        }
        let found: Vec<usize> = rows
            .violated(&[t], 0.0, &taken)
            .unwrap()
            .into_iter()
            .map(|(_, s)| s)
            .collect();
        for slot in &expected {
            assert!(found.contains(slot), "t {t}: slot {slot} missed");
        }
    }
}
