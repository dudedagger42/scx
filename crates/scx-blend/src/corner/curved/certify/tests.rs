// Written for solidcorex. Apache-2.0.
//! The curved fill's certificate on patches of closed form (the pin's `curved.rs` tests of
//! `containment_curved`), each patch the quarter circle about the z axis in `u` swept along
//! `v` by rows `(rho, z, weight)`: control point `(i, j)` at `(rho_j QX_i, rho_j QY_i, z_j)`
//! of weight `QW_i weight_j`, so its points at height `z(v)` lie at `rho(v)` from the axis.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::{Bernstein2, Nonneg};
use scx_num::vector3d::Vec3;

use super::{DEPTH, SLACK, bends_one_way, implicit, off_side, zero_side};
use crate::corner::quadric_ball::Quadric;

const QX: [f64; 3] = [1.0, 1.0, 0.0];
const QY: [f64; 3] = [0.0, 1.0, 1.0];

/// The homogeneous swept patch (module docs).
fn swept(rows: &[[f64; 3]]) -> [Bernstein2; 4] {
    let qw = [1.0, 0.5_f64.sqrt(), 1.0];
    let q = rows.len() - 1;
    let comp = |k: usize| {
        let mut c = Vec::new();
        for i in 0..3 {
            for row in rows {
                let w = qw[i] * row[2];
                c.push(match k {
                    0 => row[0] * QX[i] * w,
                    1 => row[0] * QY[i] * w,
                    2 => row[1] * w,
                    _ => w,
                });
            }
        }
        Bernstein2::new(2, q, c).unwrap()
    };
    [comp(0), comp(1), comp(2), comp(3)]
}

/// A side of the unit square as a map from `[0, 1]`.
type Side = fn(f64) -> (f64, f64);

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);
const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Whether the patch is proved inside `q` at a corner of bend `s`, and the side it was
/// divided off.
fn contained(h: &[Bernstein2; 4], q: &Quadric, s: f64) -> Option<(bool, Option<usize>)> {
    let (g, scale) = implicit(h, q, s)?;
    let (g, on) = off_side(&g, scale)?;
    Some((g.nonneg(SLACK * scale, DEPTH) == Nonneg::Proved, on))
}

/// Beside a concave quadric about the z axis at a convex corner (the material outside it):
/// a bore of radius 5 and a countersink of radius `4 + z`. A quarter patch 0.5 into the
/// material (z 0 to 3, following the face) is contained, 0.5 into the hole is not; where
/// the cone's radius is not positive over the patch (past its apex) nothing is decided.
#[test]
fn a_patch_past_a_bore_or_a_countersink_is_not_contained() {
    let bore = Quadric::Round {
        o: ZERO,
        z: UP,
        r: 5.0,
        k: 0.0,
        sign: -1.0,
    };
    let countersink = Quadric::Round {
        o: ZERO,
        z: UP,
        r: 4.0,
        k: 1.0,
        sign: -1.0,
    };
    for (name, q, r, k) in [
        ("bore", bore, 5.0, 0.0),
        ("countersink", countersink, 4.0, 1.0),
    ] {
        for off in [0.5, -0.5] {
            let rows: Vec<[f64; 3]> = [0.0, 3.0]
                .iter()
                .map(|&z| [r + k * z + off, z, 1.0])
                .collect();
            let (inside, on) = contained(&swept(&rows), &q, 1.0).unwrap();
            assert_eq!(inside, off > 0.0, "{name}, {off}");
            assert_eq!(on, None, "{name}, {off}");
        }
    }
    let past = swept(&[[1.0, -6.0, 1.0], [1.0, -5.0, 1.0]]);
    assert!(implicit(&past, &countersink, 1.0).is_none());
}

/// A patch leaving a sphere of radius 5 (the material inside) at a concave corner (the fill
/// outside it) along its column `v = 0` on the equator, rows `(5, 0)`, `(5 + b, 1)`,
/// `(5 + c, 2)`: `rho = 5 + 2 b v + (c - 2 b) v^2`, `z = 2 v`.
/// - `b = 0, c = 1`: tangent to the sphere there and outside it (`14 v^2 + v^4`): the form's
///   `v^2` is divided off the column and the rest proved;
/// - `b = 0, c = -1`: tangent there but inside it (`-6 v^2 + v^4`): refuted after the
///   division;
/// - `b = 1/2, c = 1`: outside it but not tangent (`10 v + 5 v^2`): nothing divided, and the
///   form itself proved (the pin refuses it as not G1 there; containment holds, and G1 is
///   the fill's own certificate).
#[test]
fn a_column_on_a_sphere_is_divided_off() {
    let sphere = Quadric::Sphere {
        o: ZERO,
        r: 5.0,
        sign: 1.0,
    };
    for (b, c, inside, on) in [
        (0.0, 1.0, true, Some(0)),
        (0.0, -1.0, false, Some(0)),
        (0.5, 1.0, true, None),
    ] {
        let h = swept(&[[5.0, 0.0, 1.0], [5.0 + b, 1.0, 1.0], [5.0 + c, 2.0, 1.0]]);
        assert_eq!(
            contained(&h, &sphere, -1.0).unwrap(),
            (inside, on),
            "b {b}, c {c}"
        );
    }
}

/// A quarter of a convex cylinder (radius 5, z 0 to 4) bends away from the axis into it, and
/// not away from the axis out of it.
#[test]
fn a_convex_quarter_cylinder_bends_one_way() {
    let h = swept(&[[5.0, 0.0, 1.0], [5.0, 4.0, 1.0]]);
    let into = Vec3::new(-1.0, -1.0, 0.0) * 0.5_f64.sqrt();
    assert_eq!(bends_one_way(&h, into, [false; 4]), Some(true));
    assert_eq!(bends_one_way(&h, into * -1.0, [false; 4]), Some(false));
}

/// [`zero_side`] zeroes the polynomial on the side asked and keeps the opposite side.
#[test]
fn zero_side_zeroes_that_side() {
    let f = Bernstein2::new(2, 3, (1..=12).map(f64::from).collect()).unwrap();
    let sides: [(usize, Side); 4] = [
        (0, |t| (t, 0.0)),
        (1, |t| (t, 1.0)),
        (2, |t| (0.0, t)),
        (3, |t| (1.0, t)),
    ];
    for (side, at) in sides {
        let g = zero_side(&f, side).unwrap();
        assert_eq!(g.degrees(), f.degrees());
        for k in 0..=4 {
            let (u, v) = at(f64::from(k) / 4.0);
            assert_eq!(g.eval(u, v), 0.0, "side {side}");
        }
        // the opposite side is untouched
        let (_, opposite) = sides[side ^ 1];
        for k in 0..=4 {
            let (u, v) = opposite(f64::from(k) / 4.0);
            assert_eq!(g.eval(u, v), f.eval(u, v), "side {side}");
        }
    }
}
