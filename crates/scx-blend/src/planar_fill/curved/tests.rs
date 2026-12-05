// Written for solidcorex. Apache-2.0.
//! The pin's `curved.rs` tests of `no_more_concave` and `round_end_curvature` (the latter on
//! the round's jets, which the pin takes from its surface), and of the geometric rows and the
//! spring matching.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::setback::spring_on::spring_halves;
use scx_num::vector3d::sqrt;

/// The quarter circle about the z axis from (1, 0) to (0, 1): its rational quadratic control
/// points' (x, y) and weights.
const QX: [f64; 3] = [1.0, 1.0, 0.0];
const QY: [f64; 3] = [0.0, 1.0, 1.0];

fn qw() -> [f64; 3] {
    [1.0, sqrt(0.5), 1.0]
}

/// A one-span patch of degree (2, q) swept about the z axis: u the quarter circle, v the rows
/// `(rho, z, weight)` (`q + 1` of them), control point `(i, j)` at `(rho_j QX_i, rho_j QY_i,
/// z_j)` of weight `QW_i weight_j`.
fn swept(rows: &[[f64; 3]]) -> HomNet {
    let q = rows.len() - 1;
    let mut pts = Vec::new();
    for i in 0..3 {
        for row in rows {
            let w = qw()[i] * row[2];
            pts.push([row[0] * QX[i] * w, row[0] * QY[i] * w, row[1] * w, w]);
        }
    }
    HomNet { p: 2, q, pts }
}

fn round(radius: f64, slope: f64) -> SpringFace {
    SpringFace::Curved(CurvedFace::Round {
        origin: Point3::ORIGIN,
        axis: Vec3::new(0.0, 0.0, 1.0),
        radius,
        slope,
    })
}

/// `no_more_concave` on patches lying ON a concave face, so G1 to it along both columns: a
/// quarter of a bore (cylinder R 5, z 0 to 4), a piece of a spherical cavity (R 5, latitudes
/// 0 to 45 degrees) and a quarter of a countersink (cone of radius `4 + z`, z 0 to 3), the
/// material outside each. `II + |k| I` is singular wherever the face's least normal curvature
/// is reached, so the certificate must accept that curvature (-1/5, -1/5, and the cone's
/// `-1 / (rho sqrt(1 + slope^2))` at rho 4): an equality. It must refuse a k of smaller size
/// (-1/10, -1/10, 0.9 x the cone's): the check is not vacuous. A k that is not negative, NaN
/// included, is refused as invalid input.
#[test]
fn no_more_concave_accepts_the_equality_and_refuses_a_smaller_k_on_quadrics() {
    let c45 = sqrt(0.5);
    let t22 = scx_num::fmath::tan(core::f64::consts::PI / 8.0);
    let c22 = scx_num::fmath::cos(core::f64::consts::PI / 8.0);
    let k_round = -1.0 / 5.0;
    let k_cone = -1.0 / (4.0 * sqrt(2.0));
    let cases = [
        (
            "bore",
            round(5.0, 0.0),
            vec![[5.0, 0.0, 1.0], [5.0, 4.0, 1.0]],
            k_round,
            0.5 * k_round,
        ),
        (
            "spherical cavity",
            SpringFace::Curved(CurvedFace::Sphere {
                centre: Point3::ORIGIN,
                radius: 5.0,
            }),
            vec![
                [5.0, 0.0, 1.0],
                [5.0, 5.0 * t22, c22],
                [5.0 * c45, 5.0 * c45, 1.0],
            ],
            k_round,
            0.5 * k_round,
        ),
        (
            "countersink",
            round(4.0, 1.0),
            vec![[4.0, 0.0, 1.0], [7.0, 3.0, 1.0]],
            k_cone,
            0.9 * k_cone,
        ),
    ];
    // into the material (outside the cavity)
    let into = Vec3::new(c45, c45, 0.0);
    for (name, face, rows, k, smaller) in cases {
        let net = swept(&rows);
        let check = |k| no_more_concave(&net, face, face, into, k, Strict::PLAIN);
        assert_eq!(check(k).unwrap(), Nonneg::Proved, "{name}: k {k}");
        assert_eq!(
            check(smaller).unwrap(),
            Nonneg::Refuted,
            "{name}: k {smaller}"
        );
        for bad in [0.0, 0.1, f64::NAN] {
            assert!(check(bad).is_err(), "{name}: k {bad} is invalid input");
        }
    }
}

/// A torus round's end jets: axis z, the tube's centre circle radius 10, tube radius 2, its
/// section from -45 to 45 degrees about the tube's innermost point (rho 8), the rails along
/// u (the circumferential quarter circle), at u = 0. Its row `H`, `Hs` and `Hss` there are
/// the net's first row and its first and second differences, times 2 and 2.
fn torus_jets() -> [Vec<[f64; 4]>; 3] {
    let (big_a, a) = (10.0, 2.0);
    let s2 = sqrt(2.0);
    let net = swept(&[
        [big_a - a / s2, -a / s2, 1.0],
        [big_a - a * s2, 0.0, sqrt(0.5)],
        [big_a - a / s2, a / s2, 1.0],
    ]);
    let row = |i: usize| net.pts[i * 3..i * 3 + 3].to_vec();
    let (r0, r1, r2) = (row(0), row(1), row(2));
    let mut j1 = Vec::new();
    let mut j2 = Vec::new();
    for j in 0..3 {
        j1.push(core::array::from_fn(|c| 2.0 * (r1[j][c] - r0[j][c])));
        j2.push(core::array::from_fn(|c| {
            2.0 * (r2[j][c] - 2.0 * r1[j][c] + r0[j][c])
        }));
    }
    [r0, j1, j2]
}

/// The pin's `round_end_curvature_of_a_torus_round_in_a_bore`: with the normal toward the
/// tube's centre the section's own curvature is +1/2 and the circumferential `-cos(phi) /
/// (10 - 2 cos phi)`, least -1/8 at the section's middle (not an end): k = -1/8. Turned the
/// other way the section is concave across: k = -1/2. Each within `1e-11` of itself (the
/// least point at the first split, so the slack is not spent on the enclosure).
#[test]
fn round_end_curvature_of_a_torus_round_in_a_bore() {
    let [j0, j1, j2] = torus_jets();
    let k = |e| round_row_k([&j0, &j1, &j2], e, [false; 2], false, 0).unwrap();
    let k_in = k(Vec3::new(1.0, 0.0, 0.0));
    let k_out = k(Vec3::new(-1.0, 0.0, 0.0));
    assert!(
        (k_in + 0.125).abs() <= 1e-11 * 0.125,
        "toward the tube's centre: {k_in}"
    );
    assert!((k_out + 0.5).abs() <= 1e-11 * 0.5, "away from it: {k_out}");
    // a line spine's round (a cylinder) is 0 along its rails: only the section's -1/2 is left
    let k_line = round_row_k(
        [&j0, &j1, &j2],
        Vec3::new(-1.0, 0.0, 0.0),
        [false; 2],
        true,
        0,
    );
    assert!((k_line.unwrap() + 0.5).abs() <= 1e-11 * 0.5);
    // a row off its circle is not an arc
    let mut bent = j0.clone();
    bent[1][0] += 0.1;
    assert_eq!(
        round_row_k(
            [&bent, &j1, &j2],
            Vec3::new(1.0, 0.0, 0.0),
            [false; 2],
            false,
            3
        ),
        Err(FillError::Curved(CurvedFillWhy::SectionNotArc { round: 3 }))
    );
}

/// A homogeneous Bezier curve's Euclidean point at `t`.
fn at(h: &[[f64; 4]], t: f64) -> Point3 {
    let n = h.len() - 1;
    let mut s = [0.0; 4];
    for (j, hj) in h.iter().enumerate() {
        #[allow(clippy::cast_possible_wrap, clippy::cast_possible_truncation)]
        let f = binomial(n, j)
            * scx_num::fmath::powi(t, j as i32)
            * scx_num::fmath::powi(1.0 - t, (n - j) as i32);
        for c in 0..4 {
            s[c] += f * hj[c];
        }
    }
    Point3::new(s[0] / s[3], s[1] / s[3], s[2] / s[3])
}

/// The torus round's geometric rows: the row is its end section (ends and middle on the
/// tube's circle about (8 + 2, 0, 0)... radius 2), and the derivative across runs along the
/// rails at both ends (the circumferential direction, y).
#[test]
fn geometric_rows_of_a_torus_round_are_its_arc_and_its_rails() {
    let [j0, j1, _] = torus_jets();
    let [row, across] = geometric_rows(&j0, &j1, 0).unwrap();
    assert_eq!(row.len(), across.len());
    let c = Point3::new(10.0, 0.0, 0.0);
    for i in 0..=8 {
        let x = at(&row, f64::from(i) / 8.0);
        assert!(((x - c).length() - 2.0).abs() <= 1e-13, "{i}: {x:?}");
        assert!(x.y.abs() <= 1e-15);
    }
    assert!(at(&row, 0.0).distance(at(&j0, 0.0)) <= 1e-14);
    assert!(at(&row, 1.0).distance(at(&j0, 1.0)) <= 1e-14);
    for end in [0, across.len() - 1] {
        let d = Vec3::new(across[end][0], across[end][1], across[end][2]);
        assert!(d.x.abs() + d.z.abs() <= 1e-13 * d.y.abs(), "{end}: {d:?}");
        assert!(d.y > 0.0);
    }
    // a section that turns back on itself (its middle at an end) is not an arc
    let mut flat = j0.clone();
    flat[1] = core::array::from_fn(|c| 0.5 * (flat[0][c] + flat[2][c]));
    assert_eq!(
        geometric_rows(&flat, &j1, 2),
        Err(FillError::Curved(CurvedFillWhy::SectionNotArc { round: 2 }))
    );
}

/// A spring half on a cylinder matched to a round's end: the column keeps the half's first
/// two control points' directions, ends at weight 1 twice, and its points stay on the face
/// (the factor is a reparametrization and a scale only); a round running the other way is
/// refused.
#[test]
fn a_spring_half_matched_to_its_round_stays_on_its_face() {
    let face = round(10.0, 0.0);
    let pt = |t: f64, z: f64| {
        Point3::new(
            10.0 * scx_num::fmath::cos(t),
            10.0 * scx_num::fmath::sin(t),
            z,
        )
    };
    let (p, q) = (pt(0.3, 2.0), pt(0.9, 3.0));
    // along theta 0.3 + 0.6 s, h 2 + s + s (1 - s) / 2 (the spring tests' rail)
    let tp = Vec3::new(
        -6.0 * scx_num::fmath::sin(0.3),
        6.0 * scx_num::fmath::cos(0.3),
        1.5,
    );
    let tq = Vec3::new(
        -6.0 * scx_num::fmath::sin(0.9),
        6.0 * scx_num::fmath::cos(0.9),
        0.5,
    );
    let [left, _] = spring_halves(face, p, tp, q, tq).unwrap();
    // the round's end: weight 2 there, along tp
    let r0 = [2.0 * p.x, 2.0 * p.y, 2.0 * p.z, 2.0];
    let r1 = [tp.x + 0.5 * p.x, tp.y + 0.5 * p.y, tp.z + 0.5 * p.z, 0.5];
    let side: Side = match_side(&left, r0, r1, 0).unwrap();
    assert_eq!(side.deg, left.curve.len() + 2);
    assert_eq!(
        (side.col[side.deg][3], side.col[side.deg - 1][3]),
        (1.0, 1.0)
    );
    assert!(side.lambda > 0.0);
    assert!(at(&side.col, 0.0).distance(p) <= 1e-12 * 10.0);
    assert!(side.base.distance(at(&left.curve, 1.0)) <= 1e-12 * 10.0);
    for i in 0..=16 {
        let x = at(&side.col, f64::from(i) / 16.0);
        let rho = (x.x * x.x + x.y * x.y).sqrt();
        assert!((rho - 10.0).abs() <= 1e-11, "{i}: {rho}");
    }
    let back = [-r1[0], -r1[1], -r1[2], -r1[3]];
    assert_eq!(
        match_side(&left, r0, back, 4),
        Err(FillError::Curved(CurvedFillWhy::SpringUnmatched {
            side: 4
        }))
    );
}

/// `fairness_rows` sees a net's own bending: none on a bilinear net (all its second
/// differences 0), some where one control point is lifted, across the net's every second
/// difference through it.
#[test]
fn fairness_rows_vanish_on_a_flat_net_only() {
    let flat: Vec<[f64; 4]> = (0..3)
        .flat_map(|i| (0..4).map(move |j| [f64::from(i), f64::from(j), 0.0, 1.0]))
        .collect();
    let net = HomNet {
        p: 2,
        q: 3,
        pts: flat,
    };
    assert!(
        fairness_rows(&net)
            .unwrap()
            .iter()
            .all(|&r| r.abs() <= 1e-15)
    );
    let mut bent = net.clone();
    bent.pts[5][2] = 1.0;
    let energy: f64 = fairness_rows(&bent).unwrap().iter().map(|r| r * r).sum();
    assert!(energy > 0.0);
}

/// `net` degree-elevated to `(p, q)`: the same surface.
fn elevated(net: &HomNet, p: usize, q: usize) -> HomNet {
    let h = comps(net).unwrap().map(|c| c.elevate(p, q).unwrap());
    let pts = (0..(p + 1) * (q + 1))
        .map(|i| h.each_ref().map(|c| c.coefficients()[i]))
        .collect();
    HomNet { p, q, pts }
}

/// `no_more_concave`'s polynomials with their running error bound
/// ([`scx_algo::bernstein::Bounded`]) from the net on, as the certificate takes them. Returns,
/// per check (`s C11`, `s C22`, `disc`), the bound over the pin's slack.
fn wide_rounding(net: &HomNet, face: SpringFace, e: Vec3, k: f64) -> [f64; 3] {
    use scx_algo::bernstein::Bounded;
    let f = fundamentals(net, e).unwrap();
    let (v, g) = normal_field(net, face, face, e).unwrap();
    let h = comps(net).unwrap().map(Bounded::exact);
    let ot = det_with(&h, &v).unwrap();
    let j = first_form(&h).unwrap();
    let w = h[3].clone();
    let mul = |a: &Bounded, b: &Bounded| a.mul_wide(b).unwrap();
    let w2 = mul(&w, &w);
    let ss = mul(&j[0], &j[2]).sub(&mul(&j[1], &j[1])).unwrap();
    let d = mul(&w2, &mul(&ot, &ot))
        .add(&mul(&mul(&g, &g), &ss))
        .unwrap();
    let dw3 = mul(&d, &mul(&w2, &w));
    let lift = mul(&mul(&ot, &g), &ss);
    let mut cm = Vec::new();
    let mut term = [0.0; 3];
    for ((fk, jk), tk) in f.iter().zip(&j).zip(&mut term) {
        let sa = mul(&dw3, fk);
        let sb = mul(&lift, jk);
        *tk = sa.f.max_abs_coefficient() + 2.0 * k.abs() * sb.f.max_abs_coefficient();
        cm.push(sa.add_scaled(&sb, -2.0 * k).unwrap());
    }
    let disc = mul(&cm[0], &cm[2]).sub(&mul(&cm[1], &cm[1])).unwrap();
    println!(
        "degrees C11 {:?} disc {:?}",
        cm[0].f.degrees(),
        disc.f.degrees()
    );
    let s = Strict::PLAIN;
    [
        cm[0].err / s.eps(term[0]),
        cm[2].err / s.eps(term[2]),
        disc.err / s.eps(term[0] * term[2] + term[1] * term[1]),
    ]
}

/// The certificate at a setback patch's real degrees: the quadric patches of
/// [`no_more_concave_accepts_the_equality_and_refuses_a_smaller_k_on_quadrics`] raised to
/// `(12, 9)` (the same surfaces) are still certified at the equality and refused below it, and
/// the running error bound of the wide products is reported against the pin's slack.
#[test]
fn no_more_concave_at_a_setback_patch_degree() {
    let into = Vec3::new(sqrt(0.5), sqrt(0.5), 0.0);
    let k_round = -1.0 / 5.0;
    let k_cone = -1.0 / (4.0 * sqrt(2.0));
    for (name, face, rows, k) in [
        (
            "bore",
            round(5.0, 0.0),
            vec![[5.0, 0.0, 1.0], [5.0, 4.0, 1.0]],
            k_round,
        ),
        (
            "countersink",
            round(4.0, 1.0),
            vec![[4.0, 0.0, 1.0], [7.0, 3.0, 1.0]],
            k_cone,
        ),
    ] {
        let net = elevated(&swept(&rows), 12, 9);
        let check = |k| no_more_concave(&net, face, face, into, k, Strict::PLAIN).unwrap();
        let at = check(k);
        println!(
            "{name}: bound / slack {:?}",
            wide_rounding(&net, face, into, k)
        );
        assert_eq!(at, Nonneg::Proved, "{name}");
        assert_eq!(check(0.5 * k), Nonneg::Refuted, "{name}");
    }
}

/// The quarter arc about `c` from `c + r a` to `c + r b` (`a`, `b` unit and square), a
/// rational quadratic row.
fn quarter_row(c: Point3, r: f64, a: Vec3, b: Vec3) -> Vec<[f64; 4]> {
    let (p, q, m) = (c + a * r, c + b * r, c + (a + b) * r);
    let w = sqrt(0.5);
    vec![
        [p.x, p.y, p.z, 1.0],
        [w * m.x, w * m.y, w * m.z, w],
        [q.x, q.y, q.z, 1.0],
    ]
}

/// The pin's `line_spine` cases: a round of radius 1 whose ball sits at `(1, 1, 0)` against
/// the plane `y = 0` (its foot `(1, 0, 0)`) and a second face touching it at `(0, 1, 0)`.
/// Its spine is a line beside the plane `x = 0`, and beside a cylinder whose axis is along z
/// (parallel to the first plane); not beside a cylinder whose axis is along y (square to the
/// plane, the spine a conic), a cone or a sphere. Two cylinders with parallel axes give a
/// line; coaxial ones, or one whose offset collapses onto its axis (the ball as wide as the
/// bore), do not. A row of collinear points is no arc: no line.
#[test]
fn line_spine_of_the_quadric_pairs() {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let c = Point3::new(1.0, 1.0, 0.0);
    let ends = [Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
    let row = quarter_row(c, 1.0, y * -1.0, x * -1.0);
    let plane = |point: Point3, normal: Vec3| SpringFace::Plane { point, normal };
    let floor = plane(Point3::ORIGIN, y * -1.0);
    let cyl = |origin: Point3, axis: Vec3, radius: f64| {
        SpringFace::Curved(CurvedFace::Round {
            origin,
            axis,
            radius,
            slope: 0.0,
        })
    };
    let tol = 1.0e-9;
    let spine = |a, b| line_spine([a, b], ends, &row, tol).unwrap();
    assert!(spine(floor, plane(Point3::ORIGIN, x * -1.0)), "two planes");
    // a boss of radius 3 about (-3, 1, *), along z: its surface through (0, 1, 0)
    let boss_z = cyl(Point3::new(-3.0, 1.0, 0.0), z, 3.0);
    assert!(spine(floor, boss_z), "plane and a cylinder parallel to it");
    assert!(spine(boss_z, floor), "either order");
    let boss_y = cyl(Point3::new(-3.0, 0.0, 0.0), y, 3.0);
    assert!(!spine(floor, boss_y), "a cylinder square to the plane");
    let cone = SpringFace::Curved(CurvedFace::Round {
        origin: Point3::new(-3.0, 1.0, 0.0),
        axis: z,
        radius: 3.0,
        slope: 0.5,
    });
    assert!(!spine(floor, cone), "a cone");
    let ball = SpringFace::Curved(CurvedFace::Sphere {
        centre: Point3::new(-3.0, 1.0, 0.0),
        radius: 3.0,
    });
    assert!(!spine(floor, ball), "a sphere");
    let other_z = cyl(Point3::new(1.0, -3.0, 0.0), z, 3.0);
    assert!(spine(other_z, boss_z), "two cylinders, parallel axes");
    let coaxial = cyl(Point3::new(-3.0, 1.0, 5.0), z, 4.0);
    assert!(!spine(coaxial, boss_z), "two coaxial cylinders");
    // a bore of radius 1 about the ball's centre's line: the offset collapses
    let bore = cyl(Point3::new(1.0, 1.0, 0.0), z, 1.0);
    assert!(!spine(floor, bore), "an offset collapsed onto its axis");
    let flat = vec![
        [1.0, 0.0, 0.0, 1.0],
        [0.5, 0.5, 0.0, 1.0],
        [0.0, 1.0, 0.0, 1.0],
    ];
    assert!(
        !line_spine([floor, boss_z], ends, &flat, tol).unwrap(),
        "no arc"
    );
}
