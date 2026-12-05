// Written for solidcorex. Apache-2.0.
//! The pin's quadric reach tests (its `offset_executive::reach` tests on `quadric::meet`,
//! `quadric::Radical` and `quadric_pair`), against their closed forms.

use super::*;
use scx_num::fmath::{cos, powi, sin, tan};

fn cylinder(origin: Vec3, axis: Vec3, radius: f64) -> Axial {
    Axial::Cone {
        origin,
        axis,
        radius,
        slope: 0.0,
    }
}

fn cone(origin: Vec3, axis: Vec3, radius: f64, slope: f64) -> Axial {
    Axial::Cone {
        origin,
        axis,
        radius,
        slope,
    }
}

fn ball(centre: Vec3, radius: f64) -> Axial {
    Axial::Sphere { centre, radius }
}

fn on_z(z: f64) -> Vec3 {
    Vec3::new(0.0, 0.0, z)
}

const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

#[test]
fn a_cardinal_axis_has_no_defect_and_a_rounded_one_keeps_its_small_value() {
    assert_eq!(norm_defect(Z), Some(Ivl::from(0.0)));
    assert_eq!(norm_defect(-Z), Some(Ivl::from(0.0)));
    // (0.6, 0.8, 0): 0.36 + 0.64 rounds to 1, the exact sum is not 1
    let d = norm_defect(Vec3::new(0.6, 0.8, 0.0)).unwrap();
    assert!(d.mag() < 1e-15 && d.lo <= d.hi);
    let exact = 1.0 - (0.6_f64 * 0.6 + 0.8 * 0.8);
    assert!(d.lo <= exact + 1e-16 && exact - 1e-16 <= d.hi, "{d:?}");
    assert!(norm_defect(Vec3::new(f64::NAN, 0.0, 1.0)).is_none());
}

/// A cylinder of radius -1 is the other nappe's: its meeting with a sphere is refused.
#[test]
fn a_quadric_meeting_on_the_wrong_cone_nappe_is_not_certified() {
    let wrong = cone(Vec3::ZERO, Z, -1.0, 0.0);
    let sphere = ball(Vec3::ZERO, 3.0);
    let section = Section::corner(
        Vec3::new(1.0, 0.0, 8.0_f64.sqrt()),
        Vec3::ZERO,
        Vec3::new(0.0, 1.0, 0.0),
    );
    assert!(meet(&wrong, &sphere, section, section, Ivl::from(0.0)).is_none());
    // the same cylinder on its own nappe meets the sphere on the circle z = sqrt(8)
    let right = cone(Vec3::ZERO, Z, 1.0, 0.0);
    let m = meet(&right, &sphere, section, section, Ivl::from(0.0)).unwrap();
    assert!(m.distance.lo <= 1e-12 && m.distance.hi < 1e-9, "{m:?}");
}

/// A round tangent to a bore meets it along a line, where the three-equation certificate
/// proves nothing (the gradients are parallel); their radical plane holds it, at x = 12.
#[test]
fn a_round_tangent_to_a_bore_meets_it_on_their_radical_plane() {
    let bore = cylinder(Vec3::ZERO, Z, 12.0);
    let round = cylinder(Vec3::new(15.5, 0.0, 0.0), -Z, 3.5);
    let p = Vec3::new(12.5, 0.25, 0.0);
    let section = Section::corner(p, on_z(2.0), Z);
    assert!(meet(&bore, &round, section, section, Ivl::from(0.0)).is_none());
    let radical = Radical::of(&bore, &round).unwrap();
    assert_eq!(radical.quadric(), &bore);
    // the plane is x = 12: n.(x - p) = h, with n along x
    let (n, h) = radical.over(fixed(p));
    let n = values(n);
    let x = h.f / n[0];
    assert!(n[1].mag() < 1e-12 && n[2].mag() < 1e-12, "{n:?}");
    assert!(x.lo <= -0.5 + 1e-12 && -0.5 - 1e-12 <= x.hi, "{x:?}");
    // cylinders on Z about (-1, 0, 0) and (1, 0, 0) of one radius: the plane x = 0
    let left = cylinder(Vec3::new(-1.0, 0.0, 0.0), Z, 2.0);
    let right = cylinder(Vec3::new(1.0, 0.0, 0.0), Z, 2.0);
    let (n, h) = Radical::of(&left, &right)
        .unwrap()
        .over(fixed(Vec3::new(0.0, 1.0, 0.0)));
    let x = h.f / values(n)[0];
    assert!(x.mag() < 1e-12, "{x:?}");
    // a cone, or an axis a rounding off, is left to the certificate
    let tilted = cylinder(
        Vec3::new(15.5, 0.0, 0.0),
        Vec3::new(1.44e-13, 0.0, 1.0),
        3.5,
    );
    assert!(Radical::of(&bore, &tilted).is_none());
    assert!(Radical::of(&bore, &cone(Vec3::new(15.5, 0.0, 0.0), Z, 3.5, 0.1)).is_none());
}

/// A countersink's 45 degree cone moved 2 off the material, `r = 5.5 - 2 sqrt 2 - z`, its
/// apex below the hole's edge (r 2, z 3.5): Newton from the edge converges on the other
/// nappe and is refused; the cone and the hole on one axis line meet on the plane
/// `z = 3.5 - 2 sqrt 2`, either axis sense and either order. A cylinder off the line, or of
/// radius zero, is left to the certificate.
#[test]
fn a_countersinks_cone_meets_its_hole_past_its_apex_in_closed_form() {
    let root = 2.0_f64.sqrt();
    let hole = cylinder(on_z(-5.0), Z, 2.0);
    let sink = cone(Vec3::ZERO, Z, 5.5 - 2.0 * root, -1.0);
    let section = Section::edge(
        fixed(Vec3::new(2.0, 0.0, 3.5)),
        fixed(Vec3::new(0.0, 1.0, 0.0)),
    );
    assert!(meet(&sink, &hole, section, section, Ivl::from(0.0)).is_none());
    let reversed = cylinder(on_z(-5.0), -Z, 2.0);
    let want = 3.5 - 2.0 * root;
    for (a, b, on) in [
        (&sink, &hole, &hole),
        (&hole, &sink, &hole),
        (&sink, &reversed, &reversed),
        (&reversed, &sink, &reversed),
    ] {
        let radical = Radical::of(a, b).unwrap();
        assert_eq!(radical.quadric(), on);
        // the plane's height over the origin, along z
        let (n, h) = radical.over(fixed(Vec3::ZERO));
        let z = h.f / values(n)[2];
        assert!(z.lo <= want + 1e-12 && want - 1e-12 <= z.hi, "{z:?}");
    }
    assert!(Radical::of(&sink, &cylinder(Vec3::new(1e-3, 0.0, -5.0), Z, 2.0)).is_none());
    assert!(Radical::of(&sink, &cylinder(on_z(-5.0), Z, 0.0)).is_none());
}

#[test]
fn a_rotated_quadric_corner_far_from_the_origin_keeps_its_distance_enclosure() {
    let axis = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let radial = axis
        .cross(Vec3::new(1.0, 0.0, 0.0))
        .normalized()
        .unwrap()
        .as_vec();
    let normal = axis.cross(radial);
    let centre = Vec3::new(10000.0, -20000.0, 30000.0);
    let p = centre + radial + axis * 8.0_f64.sqrt();
    let c = cone(centre, axis, 1.0, 0.05);
    let sphere = ball(centre, 3.0);
    let section = Section::corner(p, centre, normal);
    let m = meet(&c, &sphere, section, section, Ivl::from(0.0)).unwrap();
    let z = (-0.05 + (8.0 + 9.0 * 0.05 * 0.05_f64).sqrt()) / (1.0 + 0.05 * 0.05);
    let (dr, dz) = (0.05 * z, z - 8.0_f64.sqrt());
    let want = (dr * dr + dz * dz).sqrt();
    assert!(
        m.distance.lo <= want + 1e-8 && m.distance.hi >= want - 1e-8,
        "{m:?}"
    );
    assert!(m.distance.hi - m.distance.lo < 1e-8);
    assert!(m.transverse);
}

/// Spheres about one centre, and cones or cylinders about one axis at one slope (either
/// sense, the origin anywhere along it), are one surface within the tolerance or apart
/// beyond it, the axis's or centre's offset counted either side; a drafted cone beside a
/// cylinder, a tilted or shifted axis, or two centres are left to [`meet`].
#[test]
fn parallel_quadrics_are_one_or_apart() {
    let tol = 1e-3;
    let pair = |a: &Axial, b: &Axial| (quadric_pair(a, b, tol), quadric_pair(b, a, tol));
    let both = |p: Option<Pair>| (p, p);
    let r50 = cylinder(Vec3::ZERO, Z, 50.0);
    assert_eq!(
        pair(&r50, &cylinder(Vec3::ZERO, Z, 54.0)),
        both(Some(Pair::Apart))
    );
    assert_eq!(
        pair(&r50, &cylinder(on_z(100.0), -Z, 54.0)),
        both(Some(Pair::Apart))
    );
    assert_eq!(
        pair(&r50, &cylinder(on_z(7.0), Z, 50.0 + 1e-4)),
        both(Some(Pair::One))
    );
    let off = |e: f64, r: f64| cylinder(Vec3::new(e, 0.0, 0.0), Z, r);
    assert_eq!(pair(&r50, &off(0.0, 50.0015)), both(Some(Pair::Apart)));
    assert_eq!(pair(&r50, &off(8e-4, 50.0015)), both(None));
    assert_eq!(pair(&r50, &off(8e-4, 50.0005)), both(None));
    assert_eq!(pair(&r50, &off(1e-4, 50.0001)), both(Some(Pair::One)));
    assert_eq!(pair(&r50, &off(8e-4, 54.0)), both(Some(Pair::Apart)));
    let rounded = Vec3::new(1.44e-13, 0.0, 1.0);
    assert_eq!(pair(&r50, &cylinder(Vec3::ZERO, rounded, 54.0)), both(None));
    assert_eq!(pair(&r50, &cone(Vec3::ZERO, Z, 54.0, 1e-15)), both(None));
    // far along the axis the radial gap's rounding is enclosed
    let (t, z) = (1.0 + powi(2.0, -27), powi(2.0, 40) + powi(2.0, 13));
    let near = cone(on_z(z), Z, powi(2.0, 40) + powi(2.0, 14) + 1.0, t);
    assert_ne!(
        quadric_pair(&cone(Vec3::ZERO, Z, 1.0, t), &near, 1e-6),
        Some(Pair::One)
    );
    let t = 0.1_f64;
    let slope = (1.0 + t * t).sqrt();
    let c10 = cone(Vec3::ZERO, Z, 10.0, t);
    assert_eq!(
        pair(&c10, &cone(Vec3::ZERO, Z, 10.0 + 4.0 * slope, t)),
        both(Some(Pair::Apart))
    );
    assert_eq!(
        pair(&c10, &cone(on_z(5.0), Z, 10.5, t)),
        both(Some(Pair::One))
    );
    assert_eq!(
        pair(&c10, &cone(on_z(5.0), -Z, 10.5, -t)),
        both(Some(Pair::One))
    );
    assert_eq!(pair(&c10, &cone(on_z(5.0), -Z, 10.5, t)), both(None));
    let r10 = cylinder(Vec3::ZERO, Z, 10.0);
    for degrees in [3.0_f64, 0.3] {
        let drafted = cone(on_z(10.0), Z, 10.0, -tan(degrees.to_radians()));
        assert_eq!(pair(&r10, &drafted), both(None), "{degrees}");
    }
    let a = 0.3_f64.to_radians();
    let tilted = Vec3::new(sin(a), 0.0, cos(a));
    assert_eq!(pair(&r50, &cylinder(Vec3::ZERO, tilted, 54.0)), both(None));
    assert_eq!(
        pair(&r50, &cylinder(Vec3::new(0.01, 0.0, 0.0), Z, 54.0)),
        both(None)
    );
    let b50 = ball(Vec3::ZERO, 50.0);
    assert_eq!(pair(&b50, &ball(Vec3::ZERO, 54.0)), both(Some(Pair::Apart)));
    assert_eq!(
        pair(&b50, &ball(Vec3::new(0.0, 1e-4, 0.0), 50.0)),
        both(Some(Pair::One))
    );
    assert_eq!(pair(&b50, &ball(on_z(8e-4), 54.0)), both(Some(Pair::Apart)));
    assert_eq!(pair(&b50, &ball(on_z(8e-4), 50.0015)), both(None));
    assert_eq!(pair(&b50, &ball(on_z(0.01), 54.0)), both(None));
    assert_eq!(pair(&b50, &r50), both(None));
}

/// A cone's value is zero on it, its gradient points away from its axis, and only its
/// own nappe is taken.
#[test]
fn a_cones_value_gradient_and_nappe() {
    let c = cone(Vec3::ZERO, Z, 1.0, 0.5);
    // on the cone at z = 2: radius 2
    let (f, g, _) = evaluate(&c, fixed(Vec3::new(2.0, 0.0, 2.0))).unwrap();
    let (f, g) = (f.f, values(g));
    assert!(f.mag() < 1e-12, "{f:?}");
    assert!(g[0].lo > 0.0 && g[2].hi < 0.0, "{g:?}");
    assert!(on_nappe(&c, i3(Vec3::new(2.0, 0.0, 2.0))));
    // the other nappe, below the apex at z = -2
    assert!(!on_nappe(&c, i3(Vec3::new(1.0, 0.0, -4.0))));
    let at = gradient(&c, fixed(Vec3::new(2.0, 0.0, 2.0))).unwrap();
    assert_eq!(values(at), g);
}

/// The mean-value form is met with the plain enclosure.
#[test]
fn the_mean_value_form_is_the_tighter() {
    let over = Jet2::new(Ivl::new(-10.0, 10.0), Ivl::new(1.0, 2.0), Ivl::from(0.0));
    let mid = Jet2::new(Ivl::from(3.0), Ivl::from(1.5), Ivl::from(0.0));
    let m = mean_value(over, mid, Ivl::new(-1.0, 1.0));
    assert!(
        m.lo <= 1.0 && m.lo > 1.0 - 1e-12 && m.hi >= 5.0 && m.hi < 5.0 + 1e-12,
        "{m:?}"
    );
}
