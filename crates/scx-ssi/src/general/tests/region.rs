// Written for solidcorex. Apache-2.0.
//! Two NURBS patches that are one surface over a region their own sides bound (row PF694), the
//! near misses that must not be read so, and what they have in common elsewhere. Each case is
//! asked in both orders, in place and turned.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{SharedRegion, Traced, intersect_sampled};
use super::{acc, frame, mm};
use crate::SsiError;

const TOL: f64 = 1e-6;

type Patch = (Surface, Extent2d);

/// What is asked in both orders, in place and turned.
fn each(
    make: impl Fn(&Frame) -> [Patch; 2],
    check: impl Fn([&Patch; 2], &dyn Fn(Point3) -> [f64; 3], Result<(Traced, Option<Owed>), SsiError>),
) {
    for f in [
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([7.0, -3.0, 11.0], [1.0, 2.0, 3.0], [2.0, -1.0, 0.3]),
    ] {
        let [a, b] = make(&f);
        let local = |p: Point3| {
            let d: Vec3 = p - f.origin();
            [f.x(), f.y(), f.z()].map(|x| d.dot(x.as_vec()))
        };
        for pair in [[&a, &b], [&b, &a]] {
            let [p, q] = pair;
            let got = intersect_sampled(
                &p.0,
                &p.1,
                &q.0,
                &q.1,
                acc(),
                Resolution::new(mm(TOL)).unwrap(),
                mm(1e-3),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            check(pair, &local, got);
        }
    }
}

/// The patch `(section(u), y)` of the section's B-spline of degree `d` over `0..` (simple inner
/// knots a unit apart, control points in the frame's `x` and `z`), and its own bend along `y`;
/// `x` grows by `lean` times `y`.
fn askew(
    f: &Frame,
    d: usize,
    section: &[[f64; 2]],
    y: [f64; 2],
    rise: [f64; 4],
    lean: f64,
) -> Patch {
    let spans = section.len() - d;
    let mut ku = vec![0.0; d];
    ku.extend((0..=spans).map(|i| i as f64));
    ku.extend(vec![spans as f64; d]);
    let mut points = Vec::new();
    for [x, z] in section {
        for (j, r) in rise.iter().enumerate() {
            let at = y[0] + (y[1] - y[0]) * j as f64 / 3.0;
            let p = f.origin() + *f.x() * (x + lean * at) + *f.y() * at + *f.z() * (z + r);
            points.push([p.x, p.y, p.z]);
        }
    }
    let kv = KnotVector::new(3, [[y[0]; 4], [y[1]; 4]].concat()).unwrap();
    let n = NurbsSurface::new(
        KnotVector::new(d, ku).unwrap(),
        kv,
        Net::new(section.len(), 4, points).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, y[0], spans as f64, y[1]).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

fn extruded(f: &Frame, d: usize, section: &[[f64; 2]], y: [f64; 2], rise: [f64; 4]) -> Patch {
    askew(f, d, section, y, rise, 0.0)
}

/// The arch `z = x^2 / 8` over `x` and `y`, risen by the cubic in `y` of the given values.
fn arch(f: &Frame, [a, b]: [f64; 2], y: [f64; 2], rise: [f64; 4]) -> Patch {
    let section = [
        [a, a * a / 8.0],
        [0.5 * (a + b), a * b / 8.0],
        [b, b * b / 8.0],
    ];
    extruded(f, 2, &section, y, rise)
}

/// The points given with a region.
fn beside(t: &Traced) -> &[[scx_num::vector2d::Point2; 2]] {
    match &t.coincident[..] {
        [SharedRegion::InBothFaces(at)] => at,
        c => panic!("{c:?}"),
    }
}

/// Overlapping corners, one inside the other, and one that reaches across: one region, no
/// curve, and a point of both patches on each side that bounds it.
#[test]
fn patches_of_one_surface_share_a_region() {
    for (x, y, sides) in [
        ([-2.0, 6.0], [-1.0, 7.0], 4),
        ([-2.0, 2.0], [-1.0, 3.0], 4),
        ([-2.0, 2.0], [-6.0, 7.0], 4),
    ] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, x, y, [0.0; 4]),
                ]
            },
            |[a, b], local, got| {
                let (t, owed) = got.unwrap();
                assert_eq!(owed, Some(Owed::CoincidentPatches));
                assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
                let at = beside(&t);
                assert_eq!(at.len(), sides);
                for [p, q] in at {
                    let (p, q) = (a.0.point(*p), b.0.point(*q));
                    assert!((p - q).length() < TOL);
                    let p = local(p);
                    assert!((p[2] - p[0] * p[0] / 8.0).abs() < 1e-9);
                }
            },
        );
    }
}

/// Patches that share a region and cross elsewhere: a floor, and a sheet that lies on it, turns
/// up and over, and comes down through it again beside the region. Its lines are askew to the
/// floor's: a side along one of the other patch's parameter lines is not always decided.
#[test]
fn a_crossing_away_from_a_shared_region_is_found() {
    let hook = [
        [2.0, 0.0],
        [3.0, 0.0],
        [4.0, 0.0],
        [5.0, 0.0],
        [6.0, 0.0],
        [8.0, 1.0],
        [8.0, 4.0],
        [4.0, 6.0],
        [1.0, 3.0],
        [1.0, -2.0],
    ];
    each(
        |f| {
            [
                extruded(f, 1, &[[0.0, 0.0], [4.0, 0.0]], [0.0, 4.0], [0.0; 4]),
                askew(f, 3, &hook, [1.0, 6.0], [0.0; 4], 0.2),
            ]
        },
        |_, local, got| {
            let (t, owed) = got.unwrap();
            assert_eq!(owed, Some(Owed::CoincidentPatches));
            assert!(!beside(&t).is_empty());
            let [b] = &t.branches[..] else {
                panic!("{:?}", t.branches);
            };
            let (lo, hi) = b.curve.knot_vector().ends();
            let mut y = [lo, 0.5 * (lo + hi), hi].map(|s| {
                let p = b.curve.point(s, scx_nurbs::Approach::Below).unwrap();
                let p = local(Point3::new(p[0], p[1], p[2]));
                assert!(p[2].abs() < TOL && p[0] > 0.5 && p[0] < 2.5, "{p:?}");
                p[1]
            });
            y.sort_by(f64::total_cmp);
            assert!(
                (y[0] - 1.0).abs() < TOL && (y[2] - 4.0).abs() < TOL,
                "{y:?}"
            );
        },
    );
}

/// Patches that touch along a stretch with equal normals, and part from it by a curvature the
/// stretch's kind does not tell (under 1e-4) or tells.
#[test]
fn patches_of_other_curvature_share_nothing() {
    for bend in [5e-5, 1e-2] {
        // `bend y^2 / 2` over `[0, 4]`.
        let top = 8.0 * bend;
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, [-2.0, 2.0], [0.0, 4.0], [0.0, 0.0, top / 3.0, top]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{bend} {t:?}");
                    assert!(!t.branches.is_empty(), "{bend}");
                }
            },
        );
    }
}

/// Patches alike to the second order where they are asked, whose distance grows past the
/// tolerance away from there.
#[test]
fn patches_that_part_away_from_the_stretch_share_nothing() {
    for off in [1.1 * TOL, 1e-4] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 5.0], [0.0; 4]),
                    arch(f, [-2.0, 2.0], [0.0, 4.0], [0.0, 0.0, 0.0, off]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{off:e} {t:?}");
                }
            },
        );
    }
}

/// Patches of one surface that only continue each other, across a whole side and part of one: a
/// curve or a refusal.
#[test]
fn patches_that_continue_each_other_share_nothing() {
    for x in [[-4.0, 4.0], [-2.0, 6.0], [-2.0, 2.0]] {
        each(
            |f| {
                [
                    arch(f, [-4.0, 4.0], [-5.0, 0.0], [0.0; 4]),
                    arch(f, x, [0.0, 4.0], [0.0; 4]),
                ]
            },
            |_, _, got| {
                if let Ok((t, _)) = got {
                    assert!(t.coincident.is_empty(), "{t:?}");
                    assert_eq!(t.branches.len(), 1, "{x:?}");
                }
            },
        );
    }
}
