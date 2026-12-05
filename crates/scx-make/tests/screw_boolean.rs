// Written for solidcorex. Apache-2.0.
//! BO32: the Boolean on a screw's procedural walls (research 75 row BO32). The thread is
//! MK6's square thread, 1 x 1 from radius 5 to 6 about the y axis, at pitch 2 (one turn
//! unless said):
//! at the angle `theta` it fills `5 <= r <= 6`, `lambda theta <= y <= 1 + lambda theta`,
//! `lambda = 1 / pi`, so Pappus gives `V = 2 pi (36 - 25) / 2 = 11 pi`. Each cut's truth is
//! the same integral over the part kept:
//!
//! - the rod about the axis, radius `5.5`, cuts the walls along helices: outside it
//!   `turns pi (36 - 30.25)`;
//! - the plane `y = 1.5` cuts them along rulings: below it `5.5 int clamp(1.5 - theta / pi,
//!   0, 1) d theta` over the turn, `5.5 pi`, and the same above.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_bodyq::{PointClass, classify_point, pick};
use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeShape, Entity, EntityKind};
use scx_curve::Curve;
use scx_make::{Screw, ScrewAxis, Span, Turn, Walls, block, cylinder, extrude, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The square thread, one turn at pitch 2 about the y axis.
fn thread(walls: Walls, turns: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(5.0, 0.0), p(6.0, 0.0), p(6.0, 1.0), p(5.0, 1.0)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.0,
        turns,
        law: vec![],
        walls,
    };
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The rod about the y axis, radius `r`, from `y = -10` to `10`.
fn rod(r: f64) -> Brep {
    rod_with_seam(r, [0.6, 0.0, 0.8])
}

/// [`rod`] with its seam in the direction `x`.
fn rod_with_seam(r: f64, x: [f64; 3]) -> Brep {
    let f = frame([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], x);
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The slab `-10 <= x, z <= 10`, `lo <= y <= hi`.
fn slab(lo: f64, hi: f64) -> Brep {
    let f = frame([-10.0, lo, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let size = [20.0, hi - lo, 20.0].map(Length::from_mm);
    block(&f, size, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, which: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

fn procedural(body: &Brep) -> usize {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count()
}

/// The result is a valid body, keeps procedural walls, and has the closed form's volume.
fn assert_cut(what: &str, got: &Brep, want: f64) {
    assert_cut_within(what, got, want, 1e-9);
}

/// [`assert_cut`], the pcurves of a loop joining within `uv`.
fn assert_cut_within(what: &str, got: &Brep, want: f64, uv: f64) {
    // Within the zone: a screw wall's edges lie on its net, within the net's bound of the
    // definition (the operand itself is off by that at the default 1e-7).
    let zone = Tolerance { space: 1e-5, uv };
    let bad = violations(&got.edit(), zone);
    assert!(bad.is_empty(), "{what}: {bad:?}");
    assert!(procedural(got) > 0, "{what}: no procedural wall kept");
    let v = volume(got);
    assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} vs {want}");
}

/// A rod about the axis, radius `5.5`, cuts the walls along helices, which leave their faces
/// at the wall's end, at a piece's break and at the rod's seam (`BO32b`). Under a turn both
/// wall cuts build, certified, with the closed form's volume (`turns pi (36 - 30.25)`
/// outside the rod). At a whole turn the rod's parts are placed by a body query whose ray
/// meets a screw wall's certified net within its bound (`BO32c`), and the cut builds too.
#[test]
fn a_rod_about_the_axis_cuts_the_walls_along_helices() {
    for walls in [Walls::Pieces, Walls::Joined] {
        let t = thread(walls, 0.75);
        assert_cut(
            &format!("{walls:?} 0.75"),
            &run(&t, &rod(5.5), BooleanOp::Subtract),
            0.75 * PI * (36.0 - 30.25),
        );
        let t = thread(walls, 1.0);
        assert_cut(
            &format!("{walls:?} 1"),
            &run(&t, &rod(5.5), BooleanOp::Subtract),
            PI * (36.0 - 30.25),
        );
    }
}

/// The same rod through a thread a hair over a turn long, the rod's seam at the thread's start
/// (PF940). Its wall outside the thread is a strip winding once round with its two ends
/// overlapping in height, so it spans more than the rod's period while it covers each place
/// once. The check read the span and refused the body. Outside the rod is
/// `turns pi (36 - 30.25)`, inside it `turns pi (30.25 - 25)`.
#[test]
fn a_rod_through_a_thread_a_hair_over_a_turn() {
    let core = PI * 30.25 * 20.0;
    for walls in [Walls::Pieces, Walls::Joined] {
        for turns in [1.001, 1.0058, 1.02] {
            let (t, r) = (thread(walls, turns), rod_with_seam(5.5, [1.0, 0.0, 0.0]));
            let (over, inside) = (turns * PI * 5.75, turns * PI * 5.25);
            for (what, a, b, op, want) in [
                ("united", &t, &r, BooleanOp::Union, core + over),
                ("rod less", &r, &t, BooleanOp::Subtract, core - inside),
                ("thread less", &t, &r, BooleanOp::Subtract, over),
                ("common", &t, &r, BooleanOp::Intersect, inside),
            ] {
                let what = format!("{walls:?} {turns} {what}");
                assert_cut_within(&what, &run(a, b, op), want, 1e-6);
            }
        }
    }
}

/// The pin's #23611 case: a square groove `4 <= r <= 4.4`, `0.5 <= y <= 0.9`, three turns at
/// pitch 1 (joined walls), cut from a rod of radius 4.2 about the axis from `y = 0` to `6`.
/// The flanks meet the rod along exact helices (`PF19-a4`, the closed form of
/// `scx_ssi::analytic`): each such edge on the rod lies at its radius to rounding, not to a
/// trace's tolerance, and climbs one pitch a turn from a flank's height. The volume is the
/// rod's less the groove's part inside it, `0.2 x 0.4` at centroid radius 4.1 over three
/// turns (Pappus).
#[test]
fn a_grooved_rod_meets_the_flanks_along_exact_helices() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(4.0, 0.5), p(4.4, 0.5), p(4.4, 0.9), p(4.0, 0.9)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 1.0,
        turns: 3.0,
        law: vec![],
        walls: Walls::Joined,
    };
    let plain = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let groove = screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let rod = cylinder(
        &f,
        Length::from_mm(4.2),
        Length::from_mm(6.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = run(&rod, &groove, BooleanOp::Subtract);
    let want = PI * 4.2 * 4.2 * 6.0 - 0.2 * 0.4 * 2.0 * PI * 4.1 * 3.0;
    let v = volume(&cut);
    assert!((v - want).abs() <= 1e-7 * want, "volume {v}, want {want}");
    let mut helices = 0;
    for face in cut.faces() {
        let Surface::Cylinder(c) = face.surface() else {
            continue;
        };
        if (c.radius().mm() - 4.2).abs() > 1e-12 {
            continue;
        }
        for u in face.uses() {
            let EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } = u.edge().shape()
            else {
                continue;
            };
            helices += 1;
            for i in 0..=16 {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                let q = n.point(t, Approach::Above).unwrap();
                let r = fmath::hypot(q[0], q[2]);
                assert!((r - 4.2).abs() <= 1e-12, "radius {r} at {t}");
                // Right handed about +y from the profile's plane (`+x`): `x` turns towards `-z`.
                let turn = fmath::atan2(-q[2], q[0]) / (2.0 * PI);
                let lag = |flank: f64| {
                    let d = (q[1] - turn - flank).rem_euclid(1.0);
                    d.min(1.0 - d)
                };
                let miss = lag(0.5).min(lag(0.9));
                assert!(miss <= 1e-5, "pitch: {miss} off a flank at {t}");
            }
        }
    }
    assert!(
        helices >= 2,
        "the flanks meet the rod along helices: {helices}"
    );
}

/// Points classify against the thread by the walls' certified nets (`BO32c`): a body query's
/// ray meets a screw wall's net within its bound, so each point's answer is the closed
/// form's. At the half turn (`x < 0` on `z = 0`) the thread fills `1 <= y <= 2` for `5 <= r
/// <= 6`; a quarter turn either way of it (`x = 0`, `z = +-5.5`) it fills `0.5 <= y <= 1.5`
/// on one side and `1.5 <= y <= 2.5` on the other, so of `y = 1.2` exactly one is inside.
#[test]
fn points_classify_against_the_walls_nets() {
    for walls in [Walls::Pieces, Walls::Joined] {
        let t = thread(walls, 1.0);
        let inside = |p: [f64; 3]| {
            let class = classify_point(
                &t,
                Point3::new(p[0], p[1], p[2]),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{walls:?} {p:?}: {e:?}"));
            match class {
                PointClass::In(r) => r != t.outside().id(),
                PointClass::On(e) => panic!("{walls:?} {p:?}: on {e:?}"),
                _ => panic!("{walls:?} {p:?}: {class:?}"),
            }
        };
        assert!(inside([-5.5, 1.5, 0.0]), "{walls:?}: in the half turn");
        for p in [
            [-5.5, 0.5, 0.0],
            [-5.5, 2.5, 0.0],
            [-4.5, 1.5, 0.0],
            [-6.5, 1.5, 0.0],
        ] {
            assert!(!inside(p), "{walls:?} {p:?}: outside the half turn");
        }
        let (a, b) = (inside([0.0, 1.2, 5.5]), inside([0.0, 1.2, -5.5]));
        assert!(a != b, "{walls:?}: a quarter turn either way ({a}, {b})");
    }
}

/// A pick ray meets a screw wall through its net (`BO32f`). A quarter turn either way of the
/// half turn (`x = 0`, `z = +-5.5`) the thread fills `0.5 <= y <= 1.5` on one side and
/// `1.5 <= y <= 2.5` on the other, so a ray along `+y` from `y = -5` enters the lower wall
/// and leaves by the upper at depths `5.5` and `6.5` on one side, `6.5` and `7.5` on the
/// other, each within the net's bound of the definition, on a procedural face. The walls
/// the ray misses (the other piece of each, every hull of which it clears) are no dip.
#[test]
fn a_pick_ray_meets_the_walls_through_their_nets() {
    for walls in [Walls::Pieces, Walls::Joined] {
        let t = thread(walls, 1.0);
        let depths = |z: f64| {
            let hits = pick(
                &t,
                Point3::new(0.0, -5.0, z),
                Vec3::new(0.0, 1.0, 0.0),
                EntityKind::Face,
                Length::from_mm(0.0),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{walls:?} {z}: {e:?}"));
            for h in &hits {
                let Entity::Face(f) = h.entity else {
                    panic!("{walls:?} {z}: {h:?}")
                };
                assert!(h.distance == 0.0, "{walls:?} {z}: {h:?}");
                assert!(
                    matches!(t.face(f).unwrap().surface(), Surface::Procedural(_)),
                    "{walls:?} {z}: {h:?}"
                );
            }
            hits.iter().map(|h| h.depth).collect::<Vec<_>>()
        };
        let (a, b) = (depths(5.5), depths(-5.5));
        let is = |d: &[f64], lo: f64| {
            d.len() == 2 && (d[0] - lo).abs() < 1e-5 && (d[1] - lo - 1.0).abs() < 1e-5
        };
        assert!(
            is(&a, 5.5) && is(&b, 6.5) || is(&a, 6.5) && is(&b, 5.5),
            "{walls:?}: {a:?} {b:?}"
        );
    }
}

#[test]
fn a_plane_square_to_the_axis_cuts_the_thread_along_rulings() {
    for walls in [Walls::Pieces, Walls::Joined] {
        let t = thread(walls, 1.0);
        let below = slab(-10.0, 1.5);
        assert_cut(
            "below the plane",
            &run(&t, &below, BooleanOp::Intersect),
            5.5 * PI,
        );
        assert_cut(
            "above the plane",
            &run(&t, &below, BooleanOp::Subtract),
            5.5 * PI,
        );
    }
}

/// The bbench `coil` (CO33): a disk of radius 0.5 at (7, 0.75), screwed two turns at pitch
/// 2.5 about the y axis, joined into one tube, and a rod of radius 2 and length 15 leaning
/// through it. The tube's walls close round the profile, so each face's box spans the period
/// of the profile's direction and a few ulps more; the net is read over that period.
fn coil_and_rod() -> (Brep, Brep) {
    let doc = Document::default();
    let disk = Segment::circle(Point2::new(7.0, 0.75), 0.5, Sense::Forward);
    let region = Region::new(vec![disk], vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 2.5,
        turns: 2.0,
        law: vec![],
        walls: Walls::Joined,
    };
    let down = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let coil = screw(
        &region,
        &down,
        ScrewAxis::of(&down),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let unit = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let d = unit([-1.0, 2.5, 1.0]);
    let x = unit([1.0 - d[0] * d[0], -d[0] * d[1], -d[0] * d[2]]);
    let rod = cylinder(
        &frame([2.5, -6.5, 0.5], d, x),
        Length::from_mm(2.0),
        Length::from_mm(15.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    (coil, rod)
}

/// The coil unites with the rod into a valid body that keeps its screw walls. The common part
/// is not built yet: a cut wall's trimming curve has no certified pcurve, refused as `Pcurve`
/// by name. The volumes are checked by the ignored test below (their integrals are slow).
#[test]
fn the_coil_unites_with_a_leaning_rod() {
    let (coil, rod) = coil_and_rod();
    let united = run(&coil, &rod, BooleanOp::Union);
    let bad = violations(
        &united.edit(),
        Tolerance {
            space: 1e-5,
            uv: 1e-9,
        },
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert!(procedural(&united) > 0, "no procedural wall kept");
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let common = boolean(&coil, &rod, BooleanOp::Intersect, &mut cx);
    assert!(
        matches!(
            common,
            Err(BooleanError::Unsupported(BooleanUnsupported::Pcurve { .. }))
        ),
        "{common:?}"
    );
}

/// The coil's union against truth: the tube is `7 pi^2` (Pappus: the disk's area times its
/// centre's path round the axis, two turns) and the rod `60 pi`, so the union lies between
/// the rod and their sum, and within the walls' read bound times their area (1e-5 x 480) of
/// the brep-bench oracle's volume, 255.25976710721136 (`corpus/brep-bench.tsv`). Ignored for
/// time: the volume integrals over the screw walls take about 15 s at `1e-9` (CO33 Open).
/// Run it with
/// `cargo nextest run -p scx-make --run-ignored only -E 'test(screw_boolean::the_coil_union_has)'`.
#[test]
#[ignore = "slow (about 15 s of volume integrals over screw walls); run with --run-ignored only (CO33)"]
fn the_coil_union_has_its_truth_volume() {
    let (coil, rod) = coil_and_rod();
    let tube = 7.0 * PI * PI;
    let bar = 60.0 * PI;
    let (zone, area) = (1e-5, 480.0);
    assert!((volume(&coil) - tube).abs() <= zone * area, "tube");
    let u = volume(&run(&coil, &rod, BooleanOp::Union));
    assert!(u > bar && u < tube + bar, "the rod meets the tube: {u}");
    assert!((u - 255.259_767_107_211_36).abs() <= zone * area, "{u}");
}

/// brep-bench's `parts/knurled-cap-threaded-inside` (`corpus/brep-bench.tsv`): a cap
/// revolved from its section, 90 knurls on its rim, and a trapezoid ridge screwed five turns
/// at pitch 2.7 inside the skirt, cut to `2 <= z <= 8.8`, all united at once. The ridge
/// runs past the skirt's inner wall (radius 13.85) to 14, so its flanks meet that wall along
/// exact helices (`PF19-a4`), each a row of the flank's net inside its span; the flank's
/// pcurve of such a helix is that row's line (`PF104`). The volume and area are the case's
/// closed form, within the relative `1e-6` of [`assert_cut`].
#[test]
fn a_knurled_cap_unites_with_its_inner_thread() {
    let doc = Document::default();
    let region = |pts: &[[f64; 2]]| {
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        Region::new(segs, vec![], doc.resolution()).unwrap()
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let section = region(&[
        [0.0, 10.4],
        [13.85, 10.4],
        [13.85, 0.0],
        [14.75, 0.0],
        [14.75, 11.6],
        [0.0, 11.6],
    ]);
    let shell = revolve(&section, &xz, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let th = 4f64.to_radians();
    let p = |r: f64, a: f64| [r * fmath::cos(a), r * fmath::sin(a)];
    let mut parts: Vec<Brep> = (0..90)
        .map(|n| {
            let n = f64::from(n);
            let q = region(&[
                p(14.75, (n + 0.5) * th),
                p(15.05, (n + 0.625) * th),
                p(15.05, (n + 0.875) * th),
                p(14.75, (n + 1.0) * th),
            ]);
            let span = Span::new(Length::from_mm(1.0), Length::from_mm(10.2));
            extrude(&q, &up, span, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
        .collect();
    let w = |r: f64| 0.675 + (r - 12.8) * 2.0 / 3f64.sqrt();
    let (r0, r1, z0) = (12.8, 14.0, 2.0 - 2.7);
    let trapezoid = region(&[
        [r0, z0 - w(r0) / 2.0],
        [r1, z0 - w(r1) / 2.0],
        [r1, z0 + w(r1) / 2.0],
        [r0, z0 + w(r0) / 2.0],
    ]);
    let motion = Screw {
        pitch: 2.7,
        turns: 5.0,
        law: vec![],
        walls: Walls::Pieces,
    };
    let ridge = screw(
        &trapezoid,
        &xz,
        ScrewAxis::of(&xz),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let axis = frame([0.0, 0.0, 2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cutter = cylinder(
        &axis,
        Length::from_mm(14.5),
        Length::from_mm(6.8),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    parts.push(run(&ridge, &cutter, BooleanOp::Intersect));
    let rest: Vec<&Brep> = parts.iter().collect();
    let mut scratch = Scratch::new();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cap = boolean_all(&shell, &rest, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("union: {e}"))
        .body;
    let v = volume(&cap);
    let want = 2_043.077_514_290_772_5;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    let a = scx_mass::area(
        &cap,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value;
    let want = 4_019.180_497_004_964_3;
    assert!((a - want).abs() <= 1e-6 * want, "area {a}, want {want}");
}

/// A cut that cannot be closed is refused by name and never answers the body unchanged (the
/// pin's #23768, its `a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_
/// unchanged`). A ring sector `8 <= r <= 12`, `-1 <= z <= 1` over `0 <= theta <= pi / 3` has a
/// screwed groove `9 <= r <= 11`, half a millimetre each side of its helix (lead 0.5, from
/// -140 degrees over 280): `80 pi / 3 - 20 pi / 3`. It is cut by the screw sweep of a disc of
/// radius 1 lying square to the axis on the groove's top or bottom wall, which touches both
/// its side walls and takes `pi / 24`. The pin refuses both; scx refuses the sweep's NURBS.
#[test]
fn a_cut_by_a_screwed_disc_touching_a_groove_is_refused_or_exact() {
    let doc = Document::default();
    let (lead, a0, turns) = (0.5, (-140_f64).to_radians(), 280.0 / 360.0);
    let lift = lead * a0 / (2.0 * PI);
    let start = Vec3::new(fmath::cos(a0), fmath::sin(a0), 0.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let rect = |x: [f64; 2], y: [f64; 2]| {
        let c = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]
            .map(|[x, y]| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
        Region::new(sides.collect(), vec![], doc.resolution()).unwrap()
    };
    let turn = Turn::Partial {
        from: 0.0,
        to: PI / 3.0,
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sector = revolve(
        &rect([8.0, 12.0], [-1.0, 1.0]),
        &xz,
        turn,
        &mut PlainCx::new().cx(&doc),
    );
    let axis = ScrewAxis {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: up,
    };
    let motion = Screw {
        pitch: lead,
        turns,
        law: vec![],
        walls: Walls::Pieces,
    };
    let origin = Point3::new(0.0, 0.0, lift);
    let section = Frame::new(origin, start.cross(up), start).unwrap();
    let groove = screw(
        &rect([9.0, 11.0], [-0.5, 0.5]),
        &section,
        axis,
        &motion,
        &mut PlainCx::new().cx(&doc),
    );
    let cut = run(
        &sector.unwrap().body,
        &groove.unwrap().body,
        BooleanOp::Subtract,
    );
    let want = 20.0 * PI;
    assert!((volume(&cut) - want).abs() <= 1e-6 * want);
    for wall in [0.5, -0.5] {
        let circle = Segment::circle(Point2::new(10.0, 0.0), 1.0, Sense::Forward);
        let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
        let at = Frame::new(origin + up * wall, up, start).unwrap();
        let ramp = screw(&disc, &at, axis, &motion, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match boolean(&cut, &ramp, BooleanOp::Subtract, &mut cx) {
            Ok(d) => {
                let (got, want) = (volume(&d.body), 479.0 * PI / 24.0);
                assert!((got - want).abs() <= 1e-6 * want, "{wall}: {got}, {want}");
            }
            Err(e) => assert!(
                matches!(
                    e,
                    BooleanError::Unsupported(BooleanUnsupported::Nurbs { .. })
                ),
                "{wall}: {e:?}"
            ),
        }
    }
}

/// The thread with a block grown from its start face (PF660, the shape of the pin's "extrude
/// the start face of a coil"). The outer helices are tangent to the block's wall `x = 6` at
/// the corners the two bodies share. The two vertices place each corner, so nothing in the
/// union rests on a foot on a helix and nothing is Sampled: `V = turns 11 pi + 1`, whichever
/// body comes first (PF661).
#[test]
fn a_block_grown_from_the_start_face_owes_no_edge_foot() {
    for turns in [0.5, 0.75] {
        let at = frame([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let grown = block(
            &at,
            [1.0; 3].map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(Walls::Pieces, turns);
        for (what, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let what = format!("turns {turns}, {what}");
            let got = run(a, b, BooleanOp::Union);
            assert_cut(&what, &got, turns * 11.0 * PI + 1.0);
            let owed = sampled_warnings(&got);
            assert!(owed.is_empty(), "{what}: {owed:?}");
        }
    }
}

/// The same union with a block whose edges run on other parameters than the thread's: the
/// same box set out from its far corner (its edges run the other way), a box twice as wide and
/// one from a millimetre below (an edge is split at the thread's corner, so its piece is part
/// of it), and the box a fifth of the zone aside (the two lines stand apart by that, and so do
/// a face's pcurves where one edge is the thread's and the next the block's). The thread's
/// walls keep their own pcurves, carried onto the block's edges (PF661).
#[test]
fn a_block_grown_from_the_start_face_builds_on_any_edge_parameter() {
    let aside = Document::default().resolution().zone().mm() / 5.0;
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let back = [-1.0, 0.0, 0.0];
    let exact = 1e-9;
    for (what, at, size, gain, uv) in [
        (
            "far corner",
            frame([6.0, 1.0, 0.0], z, back),
            [1.0; 3],
            1.0,
            exact,
        ),
        (
            "wide",
            frame([5.0, 0.0, 0.0], z, x),
            [2.0, 1.0, 1.0],
            2.0,
            exact,
        ),
        (
            "below",
            frame([5.0, -1.0, 0.0], z, x),
            [1.0, 2.0, 1.0],
            2.0,
            exact,
        ),
        (
            "aside",
            frame([5.0, aside, 0.0], z, x),
            [1.0; 3],
            1.0,
            aside + exact,
        ),
    ] {
        let grown = block(
            &at,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(Walls::Pieces, 0.5);
        for (order, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let got = run(a, b, BooleanOp::Union);
            assert_cut_within(&format!("{what}, {order}"), &got, 5.5 * PI + gain, uv);
        }
    }
}

/// A block on the start face that runs past the thread's inner corner `x = 5` (`PF745`). The
/// inner helix leaves that corner along the block's wall `z = 0`, so stage 2 reads a short span
/// of the helix on the wall. It reads it through the screw wall's net, so a net's gap farther
/// than the coincidence, and the span's open end stands that much off the wall's edge. The two
/// bodies share no volume: `V = turns 11 pi + 2`, whichever comes first.
#[test]
fn a_block_past_the_threads_inner_corner_is_united() {
    for (turns, x) in [(0.5, 4.0), (0.5, 4.5), (0.75, 4.0)] {
        let grown = block(
            &frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [2.0, 1.0, 1.0].map(Length::from_mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let wound = thread(Walls::Pieces, turns);
        for (what, a, b) in [
            ("thread first", &wound, &grown),
            ("block first", &grown, &wound),
        ] {
            let got = run(a, b, BooleanOp::Union);
            let what = format!("turns {turns}, x {x}, {what}");
            assert_cut(&what, &got, turns * 11.0 * PI + 2.0);
        }
    }
}

/// The volume of the half turn of the thread united with the block `lo..hi`: the two bodies'
/// own, less the block's share of each ray of the thread, by the midpoint rule in the turn.
fn half_turn_and_block(lo: [f64; 3], hi: [f64; 3]) -> f64 {
    const RAYS: u32 = 400_000;
    let step = PI / f64::from(RAYS);
    let shared: f64 = (0..RAYS)
        .map(|i| {
            let turn = (f64::from(i) + 0.5) * step;
            let (c, s) = (fmath::cos(turn), -fmath::sin(turn));
            let mut r = [5.0_f64, 6.0];
            for (d, a, b) in [(c, lo[0], hi[0]), (s, lo[2], hi[2])] {
                let (p, q) = (a / d, b / d);
                r = [r[0].max(p.min(q)), r[1].min(p.max(q))];
            }
            let y = turn / PI;
            let rise = (y + 1.0).min(hi[1]) - y.max(lo[1]);
            let across = if r[1] > r[0] {
                r[1] * r[1] - r[0] * r[0]
            } else {
                0.0
            };
            0.5 * across * rise.max(0.0) * step
        })
        .sum();
    let block: f64 = (0..3).map(|k| hi[k] - lo[k]).product();
    5.5 * PI + block - shared
}

/// A block a few micrometres into the thread's start face (PF800). Its edge on `x = 6` stands
/// up to a resolution off the outer cylinder, so the line it becomes there is a near form and
/// the two faces part by a step. The use records that step and the merged vertex records its
/// move, inside the resolution, so the volume closes the faces onto the edge. Unrecorded, the
/// step's leak was up to 2.5e-5 of volume, and it moved with the body.
#[test]
fn a_step_inside_the_resolution_is_recorded_and_closed() {
    let doc = Document::default();
    let zone = doc.resolution().zone();
    for (x, wide, deep) in [
        (4.0, 2.0, 0.003),
        (4.0, 2.0, 0.009),
        (4.0, 2.0, 0.01),
        (4.0, 2.0, 0.0109),
        (5.0, 1.0, 0.009),
    ] {
        let grown = block(
            &frame([x, 0.0, -deep], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [wide, 1.0, 1.0].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let wound = thread(Walls::Pieces, 0.5);
        let want = half_turn_and_block([x, 0.0, -deep], [x + wide, 1.0, 1.0 - deep]);
        for (order, a, b) in [
            ("block first", &grown, &wound),
            ("thread first", &wound, &grown),
        ] {
            let what = format!("x {x}, {deep} deep, {order}");
            let got = run(a, b, BooleanOp::Union);
            let near = |v: f64, what: &str| {
                assert!((v - want).abs() <= 2e-7, "{what}: {v} vs {want}");
            };
            near(volume(&got), &what);

            // Every line on a cylinder records the distance it stands off it, greatest at an end;
            // one on the cylinder records nothing.
            let mut farthest = 0.0_f64;
            for face in got.faces() {
                let Surface::Cylinder(c) = face.surface() else {
                    continue;
                };
                for u in face.uses() {
                    let EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval,
                    } = u.edge().shape()
                    else {
                        continue;
                    };
                    let off = [interval.min(), interval.max()]
                        .map(|t| {
                            let p = line.point(t);
                            (fmath::hypot(p.x, p.z) - c.radius().mm()).abs()
                        })
                        .into_iter()
                        .fold(0.0, f64::max);
                    farthest = farthest.max(off);
                    match u.bound() {
                        None => assert!(off < 1e-13, "{what}: {off} unrecorded"),
                        Some(r) => {
                            let r = r.acc.length().mm();
                            assert!(
                                r >= off && r <= 1.05 * off + zone.mm() / 512.0,
                                "{what}: {r} for a step of {off}"
                            );
                        }
                    }
                }
            }
            // The block's line `x = 6`, `z = -deep` is among them.
            let step = fmath::hypot(6.0, deep) - 6.0;
            assert!(farthest > step - 1e-13, "{what}: {farthest}");

            // Moved, the records go along, and the volume with them.
            let mut moved = got.edit();
            let by = Affine::translation(Vec3::new(10.0, 10.0, 10.0));
            moved.transform(&by, &doc).unwrap();
            let (moved, _) = moved
                .finish(&doc)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(volume(&moved), &format!("{what}, moved"));
        }
    }
}
