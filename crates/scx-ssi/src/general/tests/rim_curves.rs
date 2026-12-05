// Written for solidcorex. Apache-2.0.
//! The answer from two NURBS patches' sides (row PF693): the curves along which a side lies on
//! the other patch, the touches, and what crosses away from both. Every patch is biquadratic
//! with closed-form answers, asked in both orders, in place and turned.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::rim_curves::trace;
use super::super::rims::normal;
use super::super::{
    Branch, End, Ends, NodeKind, OnSurface, Rim, Traced, intersect, intersect_sampled,
};
use super::rims::{Patch, TOL, floor, fold, frames, line, near, patch, place, res, wall};
use super::tpipe;
use crate::SsiError;
use crate::analytic::Contact;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

fn ask(a: &Patch, b: &Patch) -> Option<Traced> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    trace([&a.0, &b.0], [&a.1, &b.1], ACC, res(), &mut budget, &stop)
        .unwrap()
        .map(|(t, _)| t)
}

/// `check` of the step's answer, in place and turned and in both orders. The two orders have
/// the same touches and the same `sides` curves along a side to the bit, up to the way a curve
/// runs, and the marched curves before those from end to end.
fn each(sides: usize, make: impl Fn(&Frame) -> [Patch; 2], check: impl Fn(&Frame, &Traced)) {
    for f in frames() {
        let [a, b] = make(&f);
        let there = ask(&a, &b).unwrap();
        let back = ask(&b, &a).unwrap();
        for (pair, t) in [([&a, &b], &there), ([&b, &a], &back)] {
            for b in &t.branches {
                holds(pair, b);
            }
            check(&f, t);
        }
        let touches = |t: &Traced| t.touches.iter().map(|p| p.point).collect::<Vec<_>>();
        assert_eq!(touches(&there), touches(&back));
        assert_eq!(there.branches.len(), back.branches.len());
        let marched = there.branches.len() - sides;
        for (i, (p, q)) in there.branches.iter().zip(&back.branches).enumerate() {
            if i < marched {
                let [s, e] = [0.0, 1.0].map(|s| at(q, s));
                ends_at(p, s, e, TOL);
            } else {
                assert!(p.curve == q.curve || *p.curve == q.curve.reversed());
                assert_eq!(p.certificate.curve, q.certificate.curve);
            }
        }
    }
}

fn at(b: &Branch, s: f64) -> Point3 {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    let [x, y, z] = b.curve.point(over.evaluate(s), Approach::Above).unwrap();
    Point3::new(x, y, z)
}

/// A pcurve's image is the curve within its bound, and a crossing runs along `n_a x n_b`.
fn holds(pair: [&Patch; 2], b: &Branch) {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    for k in 0..2 {
        let OnSurface::Within(reach) = b.certificate.on_surface[k] else {
            panic!("{b:?}");
        };
        assert!(reach <= b.certificate.curve.to_surfaces());
        for i in 0..=32 {
            let s = f64::from(i) / 32.0;
            let p = pair[k].0.point(b.pcurves[k].point(over.evaluate(s)));
            assert!((p - at(b, s)).length() <= reach.mm() + 1e-13);
        }
    }
    if b.contact() == Contact::Transversal {
        let n = |k: usize| -> Vec3 { normal(&pair[k].0, b.pcurves[k].point(over.mid())).unwrap() };
        let along = at(b, 0.501) - at(b, 0.499);
        assert!(n(0).cross(n(1)).dot(along) > 0.0);
    }
}

/// The ends of `b` are `p` and `q`, either way round, each on the boundary `rim` allows.
fn ends_at(b: &Branch, p: Point3, q: Point3, tol: f64) {
    let (s, e) = (at(b, 0.0), at(b, 1.0));
    assert!(
        near(s, p, tol) && near(e, q, tol) || near(s, q, tol) && near(e, p, tol),
        "{s:?} {e:?}"
    );
    let Ends::Open { start, end } = b.ends else {
        panic!("{:?}", b.ends);
    };
    assert!(matches!((start, end), (End::Rim(_), End::Rim(_))));
}

/// How far in `x` the sheets beside a floor lean for each unit of `y`.
const LEAN: f64 = 0.25;

/// A floor and a patch over four units of `y` whose section `z` has the control values `c`, which
/// share the side `y = x (10 - x) / 50`, `z = 0`. The patch leans by `LEAN`, so no side of it
/// runs along a side or a parameter line of the floor.
fn beside(f: &Frame, c: [f64; 3]) -> [Patch; 2] {
    let bow = [0.0, 1.0, 0.0];
    [
        patch(f, [0.0, 10.0], [-4.0, 0.0], |i, j| {
            [line([0.0, 10.0], i), line([-4.0, 0.0], j) + bow[i], 0.0]
        }),
        patch(f, [0.0, 10.0], [0.0, 4.0], |i, j| {
            let y = line([0.0, 4.0], j);
            [line([0.0, 10.0], i) + LEAN * y, y + bow[i], c[j]]
        }),
    ]
}

/// One side in common, along which the two cross, touch or run on: one curve from corner to
/// corner, and nothing else.
#[test]
fn a_shared_side_is_one_curve() {
    for (c, contact) in [
        ([0.0, 2.0, 4.0], Contact::Transversal),
        ([0.0, 0.0, 8.0], Contact::Tangent),
        ([0.0, 0.0, 0.0], Contact::Tangent),
    ] {
        each(
            1,
            |f| beside(f, c),
            |f, t| {
                let [b] = &t.branches[..] else {
                    panic!("{c:?} {t:?}");
                };
                assert_eq!(b.contact(), contact);
                ends_at(b, place(f, [0.0; 3]), place(f, [10.0, 0.0, 0.0]), 1e-12);
                let Ends::Open { start, end } = b.ends else {
                    unreachable!()
                };
                assert_eq!([start, end], [End::Rim(Rim::Both); 2]);
                assert!(b.certificate.curve.to_surfaces().mm() < 1e-2 * TOL);
                assert!(t.touches.is_empty() && t.coincident.is_empty() && t.nodes.is_empty());
            },
        );
    }
}

/// A wall standing in a floor: its foot, whose ends leave the wall's boundary alone.
#[test]
fn a_foot_inside_the_other_patch_ends_on_one_boundary() {
    for f in frames() {
        let (w, fl) = (
            wall(&f, [2.0, 8.0], [0.0, 3.0]),
            floor(&f, [0.0, 10.0], [-5.0, 5.0], 0.0),
        );
        for (a, b, rim) in [(&w, &fl, Rim::A), (&fl, &w, Rim::B)] {
            let t = ask(a, b).unwrap();
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            ends_at(
                b,
                place(&f, [2.0, 0.0, 0.0]),
                place(&f, [8.0, 0.0, 0.0]),
                1e-12,
            );
            let Ends::Open { start, end } = b.ends else {
                unreachable!()
            };
            assert_eq!([start, end], [End::Rim(rim); 2]);
        }
    }
}

/// `z = y^2 + x (k - x)` over `x` in `0..to`: its side `x = 0` touches the floor at the origin,
/// and for `to` past `k` it crosses the floor along `y^2 = x (x - k)`, through `(k, 0, 0)`.
fn saddle(f: &Frame, k: f64, to: f64) -> [Patch; 2] {
    [
        patch(f, [0.0, to], [-1.0, 1.0], |i, j| {
            let x = [0.0, 0.5 * k * to, (k - to) * to][i];
            let y = [1.0, -1.0, 1.0][j];
            [line([0.0, to], i), line([-1.0, 1.0], j), x + y]
        }),
        floor(f, [-3.0, 5.0], [-4.0, 4.0], 0.0),
    ]
}

/// A side that touches the floor and leaves it: one touch, and no curve.
#[test]
fn a_touch_alone() {
    each(
        0,
        |f| saddle(f, 2.0, 1.0),
        |f, t| {
            assert!(t.branches.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(near(p.point, place(f, [0.0; 3]), 2.0 * TOL.sqrt()));
        },
    );
}

/// The same with a crossing farther in: the search after the touch still finds it.
#[test]
fn a_crossing_beside_a_touch_is_found() {
    each(
        0,
        |f| saddle(f, 2.0, 2.4),
        |f, t| {
            assert_eq!(t.touches.len(), 1, "{t:?}");
            assert!(near(
                t.touches[0].point,
                place(f, [0.0; 3]),
                2.0 * TOL.sqrt()
            ));
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            assert_eq!(b.contact(), Contact::Transversal);
            // `y^2 = x (x - 2)` at `x = 2.4`.
            let y = 0.96_f64.sqrt();
            ends_at(
                b,
                place(f, [2.4, -y, 0.0]),
                place(f, [2.4, y, 0.0]),
                10.0 * TOL,
            );
        },
    );
}

/// A sheet that meets the floor along its side and again at `y = 3`: the rest is searched after
/// a stretch, one along which the two cross (`z = y (y - 3)`) and a tangent one
/// (`z = y^2 (3 - y)`) alike.
#[test]
fn a_crossing_beside_a_side_is_found() {
    for (c, contact) in [
        (&[0.0, -6.0, 4.0][..], Contact::Transversal),
        (&[0.0, 0.0, 16.0, -16.0], Contact::Tangent),
    ] {
        each(
            1,
            |f| {
                [
                    floor(f, [-1.0, 12.0], [-4.0, 6.0], 0.0),
                    sheet(f, [0.0, 10.0], [0.0, 4.0], LEAN, c),
                ]
            },
            |f, t| {
                assert_eq!(t.branches.len(), 2, "{t:?}");
                assert!(t.touches.is_empty(), "{t:?}");
                let mut found: Vec<(f64, Contact)> = t
                    .branches
                    .iter()
                    .map(|b| {
                        let y = (at(b, 0.5) - f.origin()).dot(f.y().as_vec());
                        (y, b.contact())
                    })
                    .collect();
                found.sort_by(|p, q| p.0.total_cmp(&q.0));
                let [side, far] = found[..] else {
                    unreachable!()
                };
                assert!(
                    side.0.abs() < 1e-9 && (far.0 - 3.0).abs() < TOL,
                    "{found:?}"
                );
                assert_eq!([side.1, far.1], [contact, Contact::Transversal]);
            },
        );
    }
}

/// The patch over `x`, which leans by `lean` for each unit of `y`, and `y`, whose height has the
/// Bézier values `c` along `y`. Of degree 1 in `x`.
pub(super) fn sheet(f: &Frame, x: [f64; 2], y: [f64; 2], lean: f64, c: &[f64]) -> Patch {
    let d = c.len() - 1;
    let kv = |n: usize, [a, b]: [f64; 2]| {
        KnotVector::new(n, [vec![a; n + 1], vec![b; n + 1]].concat()).unwrap()
    };
    let points = x
        .iter()
        .flat_map(|&x| c.iter().enumerate().map(move |(j, &z)| (x, j, z)))
        .map(|(x, j, z)| {
            let y = y[0] + (y[1] - y[0]) * j as f64 / d as f64;
            let p = place(f, [x + lean * y, y, z]);
            [p.x, p.y, p.z]
        })
        .collect();
    let net = Net::new(2, d + 1, points).unwrap();
    let n = NurbsSurface::new(kv(1, x), kv(d, y), net, None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(x[0], y[0], x[1], y[1]).unwrap(),
    )
}

/// A wall through a floor has starts and neither a stretch nor a touch: the curve is marched
/// from them, as the pin traces from its boundary start points (`z = 0` on the wall, `x` from
/// 2 to 8).
#[test]
fn a_plain_crossing_is_marched_from_its_starts() {
    each(
        0,
        |f| {
            [
                wall(f, [2.0, 8.0], [-1.0, 3.0]),
                floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
            ]
        },
        |f, t| {
            assert_eq!(t.branches.len(), 1, "{t:?}");
            assert!(t.touches.is_empty(), "{t:?}");
            let b = &t.branches[0];
            ends_at(b, place(f, [2.0, 0.0, 0.0]), place(f, [8.0, 0.0, 0.0]), TOL);
            assert_eq!(b.contact(), Contact::Transversal);
        },
    );
}

/// A sheet at `z = 1` whose `y` runs from -1 to 1 over two quadratic spans, so that the line
/// `y = 0` where it crosses the wall is its knot line `v = 1`, from corner to corner of both
/// (booleans/3604, a swept tool's face through a box's wall). Every piece of the sheet ends on
/// the curve, so the survey refuses it; the step marches it from the corners.
fn along_knot(f: &Frame) -> [Patch; 2] {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let ku = KnotVector::new(1, vec![2.0, 2.0, 8.0, 8.0]).unwrap();
    let points = [2.0, 8.0]
        .iter()
        .flat_map(|&x| [-1.0, -0.5, 0.5, 1.0].map(|y| place(f, [x, y, 1.0])))
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(2, 4, points).unwrap(), None).unwrap();
    [
        wall(f, [2.0, 8.0], [-1.0, 3.0]),
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(2.0, 0.0, 8.0, 2.0).unwrap(),
        ),
    ]
}

#[test]
fn a_crossing_along_a_knot_line_is_marched_from_the_corners() {
    each(0, along_knot, |f, t| {
        assert_eq!(t.branches.len(), 1, "{t:?}");
        assert!(t.touches.is_empty(), "{t:?}");
        ends_at(
            &t.branches[0],
            place(f, [2.0, 0.0, 1.0]),
            place(f, [8.0, 0.0, 1.0]),
            TOL,
        );
    });
    for f in frames() {
        let [a, b] = along_knot(&f);
        let (proved, sampled) = both(&a, &b);
        assert!(proved.is_err(), "{proved:?}");
        assert_eq!(sampled.unwrap().1, Some(Owed::BoundaryCurve));
    }
}

type Sampled = (Traced, Option<Owed>);

/// What `intersect` and `intersect_sampled` say of a pair.
fn both(a: &Patch, b: &Patch) -> (Result<Traced, SsiError>, Result<Sampled, SsiError>) {
    let (mut p, mut q, stop) = (Budget::unlimited(), Budget::unlimited(), Stop::new());
    let within = res().approx();
    (
        intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, &stop),
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut q, &stop),
    )
}

/// A pair `intersect` answers has that answer to the bit and owes nothing, at the same cost.
#[test]
fn a_proved_answer_is_kept() {
    let f = &frames()[1];
    let pairs = [
        [
            wall(f, [2.0, 8.0], [-1.0, 3.0]),
            floor(f, [0.0, 10.0], [-5.0, 5.0], 0.0),
        ],
        tpipe(),
    ];
    for [a, b] in pairs {
        let (mut p, mut q, stop) = (Budget::unlimited(), Budget::unlimited(), Stop::new());
        let within = res().approx();
        let t = intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, &stop).unwrap();
        let (s, owed) =
            intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut q, &stop).unwrap();
        assert_eq!((t, None), (s, owed));
        assert_eq!(p.used(), q.used());
    }
}

/// Where `intersect` refuses and the sides answer, the answer is the sides' and owes
/// `BoundaryCurve`.
#[test]
fn a_refused_pair_owes_the_boundary_curve() {
    for f in frames() {
        for [a, b] in [beside(&f, [0.0, 0.0, 8.0]), saddle(&f, 2.0, 1.0)] {
            let (proved, sampled) = both(&a, &b);
            assert!(proved.is_err(), "{proved:?}");
            let (t, owed) = sampled.unwrap();
            assert_eq!(owed, Some(Owed::BoundaryCurve));
            assert_eq!(t.branches.len() + t.touches.len(), 1);
        }
    }
}

/// A trough that touches the floor along a line inside both has no answer from the sides: they
/// only say where that line starts. The call's answer is the tangent curve pass's
/// (tests/tangent.rs).
#[test]
fn the_sides_have_no_answer_for_a_line_inside_both() {
    let f = &frames()[0];
    let trough = patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [
            line([-1.0, 1.0], i),
            line([-1.0, 1.0], j),
            [1.0, -1.0, 1.0][j],
        ]
    });
    let fl = floor(f, [-3.0, 3.0], [-3.0, 3.0], 0.0);
    assert!(ask(&trough, &fl).is_none());
    let (proved, sampled) = both(&trough, &fl);
    assert!(proved.is_err(), "{proved:?}");
    assert_eq!(sampled.unwrap().1, Some(Owed::TangentTrace));
}

/// The budget and the stop end the step as they end `intersect`: no answer is tried past them.
#[test]
fn the_budget_and_the_stop_end_the_step() {
    let f = &frames()[0];
    let [a, b] = beside(f, [0.0, 0.0, 8.0]);
    let (mut spent, stop) = (Budget::unlimited(), Stop::new());
    let within = res().approx();
    let call = |budget: &mut Budget, stop: &Stop| {
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, budget, stop)
    };
    call(&mut spent, &stop).unwrap();
    // The step is charged to the call's own budget: one unit short ends it.
    call(&mut Budget::new(spent.used()), &stop).unwrap();
    let out = call(&mut Budget::new(spent.used() - 1), &stop);
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    stop.set();
    let out = call(&mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// A plane over `x` in `[0, 10]` and `y` in `[-4, 1]`, at `z = 0`, its parameters the
/// coordinates.
fn plane(f: &Frame) -> Patch {
    (
        Surface::Plane(Plane::new(*f)),
        Extent2d::from_bounds(0.0, -4.0, 10.0, 1.0).unwrap(),
    )
}

/// A plane and a patch one of whose sides lies in it (row PF907, the pin's plane in its
/// boundary step): the side is the one curve, the plane worked as its exact image, and the
/// curve's bounds on the plane hold the image's rounding.
#[test]
fn a_side_lying_in_a_plane_is_one_curve() {
    each(
        1,
        |f| {
            let [_, sheet] = beside(f, [0.0, 2.0, 4.0]);
            [plane(f), sheet]
        },
        |f, t| {
            let [b] = &t.branches[..] else {
                panic!("{t:?}");
            };
            assert_eq!(b.contact(), Contact::Transversal);
            ends_at(b, place(f, [0.0; 3]), place(f, [10.0, 0.0, 0.0]), 1e-12);
            for on in b.certificate.on_surface {
                let OnSurface::Within(reach) = on else {
                    panic!("{b:?}");
                };
                assert!(reach.mm() > 0.0 && reach.mm() < 1e-2 * TOL);
            }
            assert!(t.touches.is_empty() && t.coincident.is_empty() && t.nodes.is_empty());
        },
    );
}

/// Two pieces of the bowl `z = (x^2 + y^2) / 8` that meet in a corner only, at the origin:
/// one touch there and no curve, though the two agree to every order.
#[test]
fn pieces_of_one_bowl_that_meet_in_a_corner_touch() {
    let piece = |f: &Frame, x: [f64; 2], y: [f64; 2]| {
        patch(f, x, y, |i, j| {
            let (px, py) = (line(x, i), line(y, j));
            // The control heights of `x^2 / 8` and `y^2 / 8` over the ranges.
            let h = |[a, b]: [f64; 2], k: usize| [a * a, a * b, b * b][k] / 8.0;
            [px, py, h(x, i) + h(y, j)]
        })
    };
    each(
        0,
        |f| {
            [
                piece(f, [0.0, 2.0], [0.0, 2.0]),
                piece(f, [-2.0, 0.0], [-2.0, 0.0]),
            ]
        },
        |f, t| {
            assert!(t.branches.is_empty(), "{t:?}");
            let [p] = &t.touches[..] else {
                panic!("{t:?}");
            };
            assert!(near(p.point, place(f, [0.0; 3]), TOL));
        },
    );
}

/// The fold's crossing (`y = (5 - x) / 5` on the floor) is marched from the point where the
/// sheet comes back through the shared side, as the pin traces from its start there (row
/// PF1053): the side, and the crossing from `(5, 0, 0)` to `(0, 1, 0)`.
#[test]
fn a_crossing_from_where_a_sheet_folds_back_through_a_shared_side_is_found() {
    each(1, fold, |f, t| {
        assert_eq!(t.branches.len(), 2, "{t:?}");
        assert!(t.touches.is_empty(), "{t:?}");
        let b = &t.branches[0];
        ends_at(b, place(f, [5.0, 0.0, 0.0]), place(f, [0.0, 1.0, 0.0]), TOL);
        assert_eq!(b.contact(), Contact::Transversal);
    });
}

/// A sheet whose side lies on a floor, crossing it there, and which crosses the floor again
/// along `x = 6` (`z = y (x - 6) / 5`): that line runs into the side. It is marched from the
/// sheet's far side to a node on the side, which is cut there in two (row PF1053, the stretch
/// as a seed for an exit).
#[test]
fn a_crossing_that_runs_into_a_side_ends_at_a_node_that_cuts_it() {
    for f in frames() {
        let a = floor(&f, [-1.0, 12.0], [-4.0, 6.0], 0.0);
        let b = patch(&f, [0.0, 10.0], [0.0, 4.0], |i, j| {
            let (x, y) = (line([0.0, 10.0], i), line([0.0, 4.0], j));
            [x, y, y * (x - 6.0) / 5.0]
        });
        for (pair, t) in [([&a, &b], ask(&a, &b)), ([&b, &a], ask(&b, &a))] {
            let t = t.unwrap();
            for br in &t.branches {
                holds(pair, br);
            }
            assert!(t.touches.is_empty(), "{t:?}");
            let [node] = &t.nodes[..] else {
                panic!("{:?}", t.nodes);
            };
            assert_eq!(node.kind, NodeKind::Stretch);
            assert!(
                near(node.point, place(&f, [6.0, 0.0, 0.0]), TOL),
                "{node:?}"
            );
            assert_eq!(t.branches.len(), 3, "{t:?}");
            for br in &t.branches {
                let Ends::Open { start, end } = br.ends else {
                    panic!("{:?}", br.ends);
                };
                assert!(start == End::Node(0) || end == End::Node(0), "{br:?}");
            }
        }
    }
}
