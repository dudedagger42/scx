// Written for solidcorex. Apache-2.0.
//! A face's surface grown to cover a region past its domain: sheets continued smoothly and
//! past a reversal, a region past the reach, an extrusion grown along its sweep and a cone
//! continued through its apex, each against the surface's own continuation (distance 0).
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NotProvedReason, NurbsSurface};

use crate::{Cover, Extrusion, GrownCover, Procedural, Revolution, Surface};

const TOL: f64 = 1e-6;

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// `S(u, v) = (x(u), v, z(u))` for the cubics whose Bernstein coefficients on [0, 1] are
/// `x`, `z`, over [0, 1]^2, or continued to `to`.
fn sheet(x: [f64; 4], z: [f64; 4], to: Option<Extent2d>) -> Surface {
    let points: Vec<[f64; 3]> = (0..4)
        .flat_map(|i| [[x[i], 0.0, z[i]], [x[i], 1.0, z[i]]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(match to {
        Some(to) => s.extended(to).unwrap(),
        None => s,
    }))
}

/// `x = u`, `z = u^2` (Bernstein): `N = (-2u, 0, 1)`, never zero.
const SMOOTH: ([f64; 4], [f64; 4]) = ([0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], [0.0, 0.0, 1.0 / 3.0, 1.0]);
/// `x = u^2`, `z = u^3`: `N = u (-3u, 0, 2)`, reversing across `u = 0`.
const REVERSING: ([f64; 4], [f64; 4]) = ([0.0, 0.0, 1.0 / 3.0, 1.0], [0.0, 0.0, 0.0, 1.0]);

fn grown(a: &Surface, b: &Surface, region: &Extent2d) -> GrownCover {
    a.covers_grown(b, region, TOL, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn near(a: &Extent2d, b: &Extent2d) -> bool {
    (a.min() - b.min()).length() < 1e-6 && (a.max() - b.max()).length() < 1e-6
}

#[test]
fn a_sheet_grows_over_a_smooth_continuation_and_no_further() {
    let face = sheet(SMOOTH.0, SMOOTH.1, None);
    let other = sheet(SMOOTH.0, SMOOTH.1, Some(uv(-1.0, 0.0, 2.0, 1.0)));
    let region = uv(1.1, 0.2, 1.4, 0.8);
    // over its own domain the region is not covered (its nearest points are on the edge)
    let plain = face
        .covers(&other, &region, TOL, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(!matches!(plain, Cover::Within { .. }), "{plain:?}");
    let GrownCover::Within {
        max,
        domain,
        surface,
        basis,
        ..
    } = grown(&face, &other, &region)
    else {
        panic!("not grown");
    };
    assert!(max <= 1e-9, "{max}");
    // the old domain with the feet's
    assert!(near(&domain, &uv(0.0, 0.0, 1.4, 1.0)), "{domain:?}");
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::SurfaceCover
        }
    );
    // the grown surface is the continuation: the other's points, its domain over `domain`
    for (u, v) in [(1.3, 0.5), (0.5, 0.5), (0.0, 0.0)] {
        let at = scx_num::vector2d::Point2::new(u, v);
        assert!(surface.point(at).distance(other.point(at)) < 1e-12);
    }
    // past the reach (degree 3: half the length each way) the nearest points are on its
    // edge, apart
    let far = uv(1.6, 0.2, 1.9, 0.8);
    assert!(
        matches!(
            grown(&face, &other, &far),
            GrownCover::Not(Cover::Apart { .. })
        ),
        "{:?}",
        grown(&face, &other, &far)
    );
}

#[test]
fn a_region_inside_the_domain_grows_nothing() {
    let face = sheet(SMOOTH.0, SMOOTH.1, None);
    let region = uv(0.2, 0.3, 0.7, 0.6);
    let GrownCover::Within {
        domain, surface, ..
    } = grown(&face, &face, &region)
    else {
        panic!("not covered");
    };
    // the domain the surface had (the pin's union with it)
    assert!(near(&domain, &uv(0.0, 0.0, 1.0, 1.0)), "{domain:?}");
    assert_eq!(surface, face);
}

#[test]
fn a_continuation_that_reverses_is_refused() {
    let face = sheet(REVERSING.0, REVERSING.1, None);
    let other = sheet(REVERSING.0, REVERSING.1, Some(uv(-1.0, 0.0, 1.0, 1.0)));
    let got = grown(&face, &other, &uv(-0.4, 0.2, -0.1, 0.8));
    assert!(
        matches!(
            got,
            GrownCover::Folds {
                reason: NotProvedReason::Reversal,
                at
            } if at.x < 0.0
        ),
        "{got:?}"
    );
}

#[test]
fn an_extrusion_grows_along_its_sweep() {
    // the plane y = x swept up z, v over [0, 1]; the region reaches z = 5
    let g = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(1.0, 1.0, 0.0)).unwrap());
    let short = Surface::Procedural(Arc::new(
        Procedural::new(Extrusion::new(&g, ext(0.0, 1.0), Vec3::Z, ext(0.0, 1.0)).unwrap())
            .unwrap(),
    ));
    let tall = Surface::Procedural(Arc::new(
        Procedural::new(Extrusion::new(&g, ext(0.0, 1.0), Vec3::Z, ext(0.0, 6.0)).unwrap())
            .unwrap(),
    ));
    let GrownCover::Within {
        domain, surface, ..
    } = grown(&short, &tall, &uv(0.2, 4.0, 0.8, 5.0))
    else {
        panic!("not grown");
    };
    assert!(near(&domain, &uv(0.0, 0.0, 1.0, 5.0)), "{domain:?}");
    let top = scx_num::vector2d::Point2::new(0.5, 5.0);
    assert!(surface.point(top).distance(tall.point(top)) < 1e-12);
}

#[test]
fn a_cone_continued_through_its_apex_is_refused() {
    // the pin's cone: the line (2, 0, 0) to (1, 0, 3) about z, meeting the axis at v = 2
    let line = |to: f64| {
        let g = Curve::Line(
            Line::through(Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0)).unwrap(),
        );
        Surface::Procedural(Arc::new(
            Procedural::new(Revolution::new(&g, ext(0.0, to), Point3::ORIGIN, Vec3::Z).unwrap())
                .unwrap(),
        ))
    };
    let (face, other) = (line(1.0), line(3.0));
    // short of the apex it grows
    assert!(
        matches!(
            grown(&face, &other, &uv(0.1, 1.2, 0.4, 1.8)),
            GrownCover::Within { .. }
        ),
        "{:?}",
        grown(&face, &other, &uv(0.1, 1.2, 0.4, 1.8))
    );
    // past it, the other nappe, it is refused
    let got = grown(&face, &other, &uv(0.1, 2.2, 0.4, 2.8));
    assert!(
        matches!(
            got,
            GrownCover::Folds {
                reason: NotProvedReason::GeneratorTurns,
                ..
            }
        ),
        "{got:?}"
    );
}
