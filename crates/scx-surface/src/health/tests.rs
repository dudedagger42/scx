// Written for solidcorex. Apache-2.0.
//! Truth tests of [`nurbs_health`]: each flagged net is built so the flaw is a fact of the
//! surface, checked here from the surface itself, and each healthy one is shown free of it.

use scx_num::cert::{Basis, Owed};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::{Flaw, net_turns_back, nurbs_health};

fn clamped(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(degree, k).unwrap()
}

/// The surface over `u` and `v` whose control point `(i, j)` is `f(i, j)`.
fn surface(u: KnotVector, v: KnotVector, f: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let (rows, cols) = (u.point_count(), v.point_count());
    let points = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| f(i, j))
        .collect();
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), None).unwrap()
}

/// A bicubic Bezier patch over `x(i)` along U (row `i`), `y = j` along V, flat.
fn cubic_in_u(x: [f64; 4]) -> NurbsSurface<3> {
    surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        [x[i], y, 0.0]
    })
}

/// `dS/du . (1, 0, 0)` at `(u, 0.5)`.
fn dx_du(s: &NurbsSurface<3>, u: f64) -> f64 {
    s.jet::<1>([u, 0.5], [Approach::Above; 2])
        .unwrap()
        .get(1, 0)
        .unwrap()[0]
}

#[test]
fn clean_patch_is_healthy() {
    // a bicubic patch with a bump: every control line advances, nothing collapses
    let s = surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        let z = if (1..=2).contains(&i) && (1..=2).contains(&j) {
            0.5
        } else {
            0.0
        };
        [x, y, z]
    });
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    assert_eq!(
        h.basis,
        Basis::Sampled {
            owed: Owed::SurfaceHealth
        }
    );
}

#[test]
fn net_that_folds_is_flagged() {
    // x(u) over controls 0, 2, -1, 1: forward at both ends and backward at u = 1/2, so the
    // flat sheet lies over itself (two u give the same x on every v line)
    let s = cubic_in_u([0.0, 2.0, -1.0, 1.0]);
    assert!(dx_du(&s, 0.0) > 0.0 && dx_du(&s, 0.5) < 0.0 && dx_du(&s, 1.0) > 0.0);
    let x = |u: f64| s.point([u, 0.5], [Approach::Above; 2]).unwrap()[0];
    // x(1/2) = 1/2 lies between x(0) = 0 and x(1) = 1 inside the backward stretch, and so
    // is reached again on the forward stretches: the sheet crosses itself
    assert!(x(0.5) > x(0.0) && x(0.5) < x(1.0));
    assert_eq!(nurbs_health(&s).flaws, vec![Flaw::Folds]);
    assert!(net_turns_back(&s));
}

#[test]
fn zigzag_boundary_line_of_monotone_surface_passes() {
    // linear in v between two cubic boundary lines along u: x = 0, 1, 2, 3 at v = 0 and
    // x = 0, 2, 1.5, 3 at v = 1. The second turns back, but x'(t) = 3 (2 - 5 t + 4.5 t^2)
    // has no real root, so every v line is monotone in u and refinement shows it. Only a
    // boundary line may zigzag: an interior one keeps the rejection (the pin's rule)
    let x1 = [0.0, 2.0, 1.5, 3.0];
    let s = surface(clamped(3, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x0, y) = (i as f64, j as f64);
        [if j == 0 { x0 } else { x1[i] }, y, 0.0]
    });
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        for v in [0.0, 0.5, 1.0] {
            let d = s.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
            assert!(d.get(1, 0).unwrap()[0] > 0.0);
        }
    }
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    // the same zigzag on interior lines is flagged
    assert_eq!(nurbs_health(&cubic_in_u(x1)).flaws, vec![Flaw::Folds]);
}

#[test]
fn coincident_points_at_a_knot_are_a_pole() {
    // degree 2 in u with the knot 1/2 doubled: the row through it alone carries the iso
    // line u = 1/2, and its points coincide
    let s = surface(clamped(2, &[0.5, 0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 2 { [2.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    let a = s.point([0.5, 0.0], [Approach::Above; 2]).unwrap();
    let b = s.point([0.5, 1.0], [Approach::Above; 2]).unwrap();
    assert_eq!(a, b);
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::InternalPole {
            axis: ParamAxis::U,
            knot: 0.5
        }]
    );
}

#[test]
fn collapsed_interior_row_is_flagged() {
    // degree 2 in u over one interior knot: row 1 collapses but row 2 does not, so no iso
    // line at the knot is a point; the row is degenerate
    let s = surface(clamped(2, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 1 { [1.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::DegenerateRow {
            axis: ParamAxis::U,
            index: 1
        }]
    );
}

#[test]
fn point_and_curve_are_flagged() {
    let point = surface(clamped(1, &[]), clamped(1, &[]), |_, _| [3.0, 4.0, 5.0]);
    assert_eq!(nurbs_health(&point).flaws, vec![Flaw::Point]);
    // every column the same: S does not move with v
    let curve = surface(clamped(2, &[]), clamped(1, &[]), |i, _| {
        #[allow(clippy::cast_precision_loss)]
        let x = i as f64;
        [x, x * x, 0.0]
    });
    assert_eq!(nurbs_health(&curve).flaws, vec![Flaw::Curve]);
}

/// The unit normal of `s` at `uv` from the side `side`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2], side: Approach) -> [f64; 3] {
    let j = s.jet::<1>(uv, [side; 2]).unwrap();
    let (a, b) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
    let n = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    [n[0] / l, n[1] / l, n[2] / l]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[test]
fn flat_corner_is_flagged() {
    // a biquadratic sheet whose first control row and column leave the corner along x both:
    // there Su = Sv = (2, 0, 0), parallel and not zero, so the corner has no normal
    let s = surface(clamped(2, &[]), clamped(2, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64 + j as f64, j as f64);
        if (i, j) == (0, 1) {
            [1.0, 0.0, 0.0]
        } else {
            [x, y, 0.0]
        }
    });
    let j = s.jet::<1>([0.0, 0.0], [Approach::Above; 2]).unwrap();
    assert_eq!(j.get(1, 0).unwrap(), [2.0, 0.0, 0.0]);
    assert_eq!(j.get(0, 1).unwrap(), [2.0, 0.0, 0.0]);
    let flaws = nurbs_health(&s).flaws;
    assert_eq!(
        flaws.first(),
        Some(&Flaw::FlatCorner {
            u_max: false,
            v_max: false
        }),
        "{flaws:?}"
    );
}

/// The pin's `face_flat_corners` (ops `check.rs`): the flat corner of the sheet above as its
/// point, the corner (0, 0, 0); a sheet whose four corners all turn has none, and so has a
/// sphere, whose corners are its poles (`Su` vanishes there).
#[test]
fn flat_corners_name_their_points() {
    use crate::{Sphere, Surface, flat_corners};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use std::sync::Arc;
    let flat = surface(clamped(2, &[]), clamped(2, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64 + j as f64, j as f64);
        if (i, j) == (0, 1) {
            [1.0, 0.0, 0.0]
        } else {
            [x, y, 0.0]
        }
    });
    assert_eq!(
        flat_corners(&Surface::Nurbs(Arc::new(flat))),
        vec![Point3::new(0.0, 0.0, 0.0)]
    );
    let square = surface(clamped(1, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        [x, y, 0.0]
    });
    assert!(flat_corners(&Surface::Nurbs(Arc::new(square))).is_empty());
    let ball: Surface = Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    assert!(flat_corners(&ball).is_empty());
}

/// A sheet linear in u over `x` (with heights `z`), one knot doubled at 1/2, and v along y.
fn bent(x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> NurbsSurface<3> {
    surface(clamped(1, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let w = j as f64;
        [x[i], y[i] + w, z[i]]
    })
}

#[test]
fn crease_across_a_knot_is_flagged_and_herringbone_is_not() {
    // a sheet folded up by 45 degrees at u = 1/2: the normals of the two halves differ
    let s = bent([0.0, 1.0, 2.0], [0.0; 3], [0.0, 0.0, 1.0]);
    let (nb, na) = (
        normal(&s, [0.5, 0.5], Approach::Below),
        normal(&s, [0.5, 0.5], Approach::Above),
    );
    assert!(dot(nb, na) < 0.75, "{nb:?} {na:?}");
    assert!(nurbs_health(&s).flaws.contains(&Flaw::Crease {
        axis: ParamAxis::U,
        knot: 0.5
    }));
    // the iso line turns in the plane at u = 1/2, but the sheet is flat: one normal
    let flat = bent([0.0, 1.0, 2.0], [0.0, 0.0, 1.0], [0.0; 3]);
    assert_eq!(
        normal(&flat, [0.5, 0.5], Approach::Below),
        normal(&flat, [0.5, 0.5], Approach::Above)
    );
    let flaws = nurbs_health(&flat).flaws;
    assert!(
        !flaws.iter().any(|f| matches!(f, Flaw::Crease { .. })),
        "{flaws:?}"
    );
    // and a straight sheet whose speed alone changes at the knot is smooth
    let straight = bent([0.0, 1.0, 3.0], [0.0; 3], [0.0; 3]);
    assert!(nurbs_health(&straight).is_healthy());
}

#[test]
fn nearly_singular_side_is_flagged_and_a_pole_is_not() {
    // the side u = 0 is 1e-6 long: within the approximation tolerance (half the default
    // zone, 5e-6) of a point, yet far from a pole
    let side = |gap: f64| {
        surface(clamped(2, &[]), clamped(2, &[]), move |i, j| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            [x, y * if i == 0 { gap } else { 1.0 }, 0.0]
        })
    };
    let near = side(0.5e-6);
    let a = near.point([0.0, 0.0], [Approach::Above; 2]).unwrap();
    let b = near.point([0.0, 1.0], [Approach::Above; 2]).unwrap();
    assert!((b[1] - a[1] - 1e-6).abs() < 1e-18);
    assert!(nurbs_health(&near).flaws.contains(&Flaw::NearlySingular {
        axis: ParamAxis::U,
        at_max: false
    }));
    let pole = nurbs_health(&side(0.0)).flaws;
    assert!(
        !pole
            .iter()
            .any(|f| matches!(f, Flaw::NearlySingular { .. })),
        "{pole:?}"
    );
}

#[test]
fn open_sides_that_overlap_are_flagged() {
    // a square tube, linear in u around its four walls, whose last wall comes back to the
    // first edge raised by 1/2: u is open (the ends are 1/2 apart) yet the sides u = 0 and
    // u = 1 share z in [1/2, 1] on the line x = y = 0
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let s = surface(clamped(1, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let z = j as f64 + if i == 4 { 0.5 } else { 0.0 };
        [corners[i][0], corners[i][1], z]
    });
    let p0 = s.point([0.0, 1.0], [Approach::Above; 2]).unwrap();
    let p1 = s.point([1.0, 0.5], [Approach::Below; 2]).unwrap();
    assert_eq!(p0, [0.0, 0.0, 1.0]);
    assert_eq!(p1, [0.0, 0.0, 1.0]);
    assert!(
        nurbs_health(&s)
            .flaws
            .contains(&Flaw::SidesOverlap { axis: ParamAxis::U })
    );
    // the same tube closing with no rise is closed, and two sides apart are no overlap
    let shut = surface(clamped(1, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let z = j as f64;
        [corners[i][0], corners[i][1], z]
    });
    let flaws = nurbs_health(&shut).flaws;
    assert!(
        !flaws.iter().any(|f| matches!(f, Flaw::SidesOverlap { .. })),
        "{flaws:?}"
    );
}
