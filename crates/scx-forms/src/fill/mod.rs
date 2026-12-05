// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_fill.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: the Coons blend is `scx_nurbs_surface::coons`, shared with `scx_make::patch`; the
// pin's Cartesian points and separate weights are a `NurbsSurface`.
//! Compatible rational boundary rows blended into a bounded Coons tensor net. Boundary rows
//! are used without fitting; the bottom and top rows own tolerated corner joins.

pub mod basis;
pub mod linkage;
pub mod quad_cap;
pub mod rechart;
pub mod regularity;

use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::coons::{self, Homogeneous, Rows};

use crate::error::{FormsError, Result, invalid};

const OP: &str = "fill::coons";
/// The most controls a Coons net may have (the pin's `MAX_POINTS`).
pub const MAX_POINTS: usize = 1 << 20;
/// How far apart two rows' corner points may be and still be joined (the pin's
/// `CORNER_JOIN_MM`, model units).
pub const CORNER_JOIN: f64 = 1e-9;
/// How far apart, relative to the larger, two rows' corner weights may be (the pin's
/// `CORNER_WEIGHT_ULPS`, `256 eps`).
pub const CORNER_WEIGHT: f64 = 256.0 * f64::EPSILON;

/// The fairing weight of a fill held to `guides`: ordinary fairing (`1e-7`) with no guide,
/// otherwise scaled down by the tolerance over the diagonal of every control and guide point.
#[must_use]
pub fn guide_regularization(
    controls: impl Iterator<Item = Point3>,
    mut guides: impl Iterator<Item = Point3>,
    tolerance: f64,
) -> f64 {
    const UNCONSTRAINED: f64 = 1e-7;
    let Some(first) = guides.next() else {
        return UNCONSTRAINED;
    };
    let (mut lo, mut hi) = (first, first);
    for p in controls.chain(guides) {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    UNCONSTRAINED.min(0.01 * tolerance / lo.distance(hi).max(tolerance))
}

/// Whether a homogeneous point has finite coordinates, a weight above `f64::MIN_POSITIVE` and
/// a finite projection.
pub(super) fn usable(&[x, y, z, w]: &Homogeneous) -> bool {
    [x, y, z, w].into_iter().all(f64::is_finite)
        && w > f64::MIN_POSITIVE
        && [x / w, y / w, z / w].into_iter().all(f64::is_finite)
}

/// Whether two rows' corners join: points within [`CORNER_JOIN`] and weights within
/// [`CORNER_WEIGHT`] relative.
pub(super) fn compatible_corner(a: Homogeneous, b: Homogeneous) -> bool {
    let [ax, ay, az, aw] = a;
    let [bx, by, bz, bw] = b;
    Point3::new(ax / aw, ay / aw, az / aw).distance(Point3::new(bx / bw, by / bw, bz / bw))
        <= CORNER_JOIN
        && (aw - bw).abs() <= CORNER_WEIGHT * aw.max(bw)
}

/// The Coons patch of four directed rows, homogeneous, on clamped knot vectors of the unit
/// domain ([`scx_nurbs_surface::coons`]): every control finite with a weight above
/// `f64::MIN_POSITIVE`, the rows' corners joined within [`CORNER_JOIN`] and [`CORNER_WEIGHT`],
/// the bottom and top rows owning them.
///
/// # Errors
///
/// [`FormsError::Invalid`] for knots outside [`basis::validate_space`], rows that do not match
/// them or are not usable, corners that do not join; [`FormsError::TooLarge`] past
/// [`MAX_POINTS`]; [`FormsError::Coons`] where the blend refuses (a domain not `[0, 1]`, a
/// weight of the net not positive).
pub fn coons(ku: KnotVector, kv: KnotVector, rows: Rows<'_>) -> Result<NurbsSurface<3>> {
    let nu = basis::validate_space(&ku)?;
    let nv = basis::validate_space(&kv)?;
    if [rows.bottom.len(), rows.top.len()] != [nu; 2]
        || [rows.left.len(), rows.right.len()] != [nv; 2]
        || [rows.bottom, rows.top, rows.left, rows.right]
            .iter()
            .any(|row| !row.iter().all(usable))
    {
        return Err(invalid(OP, "Coons rows do not match their knot spaces"));
    }
    if nu.checked_mul(nv).is_none_or(|n| n > MAX_POINTS) {
        return Err(FormsError::TooLarge { op: OP });
    }
    let first = |row: &[Homogeneous]| row.first().copied();
    let last = |row: &[Homogeneous]| row.last().copied();
    let corners = [
        (first(rows.bottom), first(rows.left)),
        (last(rows.bottom), first(rows.right)),
        (first(rows.top), last(rows.left)),
        (last(rows.top), last(rows.right)),
    ];
    if corners.into_iter().any(|(owned, supplied)| {
        !matches!((owned, supplied), (Some(a), Some(b)) if compatible_corner(a, b))
    }) {
        return Err(invalid(OP, "Coons corner positions or homogeneous weights disagree"));
    }
    Ok(coons::coons(ku, kv, rows)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kv(p: usize, knots: &[f64]) -> KnotVector {
        KnotVector::new(p, knots.to_vec()).unwrap()
    }

    fn rows<'a>(sides: &'a [&'a [Homogeneous]; 4]) -> Rows<'a> {
        Rows {
            bottom: sides[0],
            top: sides[1],
            left: sides[2],
            right: sides[3],
        }
    }

    #[test]
    fn guided_fairing_scales_with_the_diagonal_of_the_whole_fit() {
        let controls = [Point3::ORIGIN];
        let guides = [Point3::new(3000.0, 4000.0, 0.0)];
        let weight = guide_regularization(controls.into_iter(), guides.into_iter(), 0.001);
        assert!((weight - 2e-9).abs() < 1e-22);
        assert_eq!(
            guide_regularization(controls.into_iter(), [].into_iter(), 0.001),
            1e-7
        );
    }

    #[test]
    fn coons_preserves_directed_rational_quarter_cylinder_rows() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let bottom = [[1., 0., 0., 1.], [w, w, 0., w], [0., 1., 0., 1.]];
        let top = bottom.map(|[x, y, z, w]| [x, y, z + 2. * w, w]);
        let left = [bottom[0], top[0]];
        let right = [bottom[2], top[2]];
        let u = kv(2, &[0., 0., 0., 1., 1., 1.]);
        let v = kv(1, &[0., 0., 1., 1.]);
        let s = coons(u, v, rows(&[&bottom, &top, &left, &right])).unwrap();
        // The pin's u-fastest order (v outer) is the transpose of the net's rows.
        let weights = s.weights().unwrap();
        let points = s.points();
        let mut got_w = Vec::new();
        let mut got_p = Vec::new();
        for j in 0..2 {
            for i in 0..3 {
                got_w.push(*weights.get(i, j).unwrap());
                got_p.push(*points.get(i, j).unwrap());
            }
        }
        assert_eq!(got_w, [1., w, 1., 1., w, 1.]);
        let want = [
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [1., 0., 2.],
            [1., 1., 2.],
            [0., 1., 2.],
        ];
        for (g, e) in got_p.iter().zip(want) {
            assert!(
                g.iter().zip(e).all(|(a, b)| (a - b).abs() <= 1e-15),
                "{g:?} {e:?}"
            );
        }
        assert!(s.is_rational());
    }

    #[test]
    fn coons_has_exact_bilinear_reproduction_and_checked_input_budgets() {
        let k = kv(3, &[0., 0., 0., 0., 1., 1., 1., 1.]);
        let t = [0., 1. / 3., 2. / 3., 1.];
        let bottom = t.map(|x| [x, 0., 0., 1.]);
        let top = t.map(|x| [x, 1., x, 1.]);
        let left = t.map(|y| [0., y, 0., 1.]);
        let right = t.map(|y| [1., y, y, 1.]);
        let s = coons(k.clone(), k.clone(), rows(&[&bottom, &top, &left, &right])).unwrap();
        for i in 0..4 {
            for j in 0..4 {
                let p = s.points().get(i, j).unwrap();
                let (x, y) = (t[i], t[j]);
                assert!((p[0] - x).abs() < 1e-15);
                assert!((p[1] - y).abs() < 1e-15);
                assert!((p[2] - x * y).abs() < 1e-15);
            }
        }
        assert!(!s.is_rational());
        assert!(
            coons(
                k.clone(),
                k.clone(),
                rows(&[&bottom[..3], &top, &left, &right])
            )
            .is_err()
        );
        let mut bad = bottom;
        bad[0][3] = -1.;
        assert!(coons(k.clone(), k, rows(&[&bad, &top, &left, &right])).is_err());
    }

    #[test]
    fn coons_refuses_nonunit_domains_and_every_invalid_overwritten_endpoint() {
        let k = kv(1, &[0., 0., 1., 1.]);
        let bottom = [[0., 0., 0., 1.], [1., 0., 0., 1.]];
        let top = [[0., 1., 0., 1.], [1., 1., 0., 1.]];
        let left = [bottom[0], top[0]];
        let right = [bottom[1], top[1]];
        assert!(
            coons(
                kv(1, &[2., 2., 3., 3.]),
                k.clone(),
                rows(&[&bottom, &top, &left, &right])
            )
            .is_err()
        );
        for endpoint in 0..2 {
            for weight in [0., -1., f64::NAN, f64::INFINITY] {
                let mut invalid = left;
                invalid[endpoint][3] = weight;
                assert!(
                    coons(
                        k.clone(),
                        k.clone(),
                        rows(&[&bottom, &top, &invalid, &right])
                    )
                    .is_err()
                );
                let mut invalid = right;
                invalid[endpoint][3] = weight;
                assert!(
                    coons(
                        k.clone(),
                        k.clone(),
                        rows(&[&bottom, &top, &left, &invalid])
                    )
                    .is_err()
                );
            }
        }
    }

    #[test]
    fn coons_qualifies_tolerated_corner_joins_and_preserves_their_existing_owner() {
        let k = kv(1, &[0., 0., 1., 1.]);
        let bottom = [[0., 0., 0., 1.], [1., 0., 0., 1.]];
        let top = [[0., 1., 0., 1.], [1., 1., 0., 1.]];
        let mut left = [bottom[0], top[0]];
        let right = [bottom[1], top[1]];
        left[0][0] = 1e-10;
        left[0][3] = 1. + 128. * f64::EPSILON;
        let accepted = coons(k.clone(), k.clone(), rows(&[&bottom, &top, &left, &right])).unwrap();
        assert_eq!(*accepted.points().get(0, 0).unwrap(), [0., 0., 0.]);
        assert!(accepted.weights().is_none());
        left[0][0] = 1e-3;
        assert!(coons(k.clone(), k.clone(), rows(&[&bottom, &top, &left, &right])).is_err());
        left[0][0] = 0.;
        left[0][3] = 1. + 512. * f64::EPSILON;
        assert!(coons(k.clone(), k, rows(&[&bottom, &top, &left, &right])).is_err());
    }
}
