// Written for solidcorex. Apache-2.0.
//! The blend scenarios of the pin move's table PM1-3c-b (research 80 `PM1-3cbd as built`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamferCorner, CornerKind, InsertError, Size, TurnChoice,
    blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn blended(case: &str, b: &Brep, edges: Vec<EdgeId>, size: &Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size: size.clone(),
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines and arcs, sampled evenly in length), `p` not at either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The part of solidcore #23105 (SolidCraft #22798): the block `[-30, 30] x [-20, 20] x [0, 25]`
/// cut by the sphere of radius 35.75 about `(0, 0, 12.5)`, which trims its four upright edges
/// away; its top edges `+x`, `-x`, `-y`, `+y`.
fn sphere_trimmed_block() -> (Brep, [EdgeId; 4]) {
    let blk = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let ball = scx_make::sphere(
        &frame([0.0, 0.0, 12.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(35.75),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let part = op(&blk, &ball, BooleanOp::Intersect);
    let top = [
        [30.0, -10.0, 25.0],
        [-30.0, 10.0, 25.0],
        [-15.0, -20.0, 25.0],
        [15.0, 20.0, 25.0],
    ]
    .map(|p| edge_at(&part, p));
    (part, top)
}

/// The pin's closed form (`mitred_sphere_block_volume`, solidcore-ops `tests/blend_crossing.rs`)
/// of [`sphere_trimmed_block`] with the top edges on the sides `rounded` (`+x`, `-x`, `+y`, `-y`)
/// rounded `r`, neighbouring rounds meeting in mitres where their bands cross. The section at
/// height `z` is the block's rectangle, each rounded side moved in by `g(z)` (0 below
/// `z = 25 - r`, the round's quarter circle above), cut by the sphere's disc of radius
/// `rho(z)`; the area of an axis-aligned rectangle in a centred disc is closed form, and the
/// volume its integral over `z` by Simpson's rule in 20 000 steps, below the rounds in `z`
/// and across them in `t` with `z = 25 - r + r sin t`.
fn mitred_sphere_block_volume(r: f64, rounded: [bool; 4]) -> f64 {
    // the area under the circle y = sqrt(rho^2 - x^2) from 0 to x
    let f = |x: f64, rho: f64| {
        let x = x.clamp(-rho, rho);
        0.5 * (x * (rho * rho - x * x).max(0.0).sqrt() + rho * rho * fmath::asin(x / rho))
    };
    // the area of [xl, xh] x [yl, yh] inside the disc of radius rho
    let area = |rho: f64, [xl, xh, yl, yh]: [f64; 4]| {
        if rho <= 0.0 {
            return 0.0;
        }
        let mut cuts = vec![xl, xh, -rho, rho];
        for b in [yl, yh] {
            if b.abs() < rho {
                let w = (rho * rho - b * b).sqrt();
                cuts.extend([w, -w]);
            }
        }
        cuts.retain(|&c| (xl..=xh).contains(&c));
        cuts.sort_by(f64::total_cmp);
        let mut sum = 0.0;
        for w in cuts.windows(2) {
            let (a, c) = (w[0], w[1]);
            let m = 0.5 * (a + c);
            if m.abs() >= rho {
                continue;
            }
            let h = (rho * rho - m * m).sqrt();
            let upper = if yh <= h {
                yh * (c - a)
            } else {
                f(c, rho) - f(a, rho)
            };
            let lower = if yl >= -h {
                yl * (c - a)
            } else {
                f(a, rho) - f(c, rho)
            };
            sum += upper - lower;
        }
        sum
    };
    let section = |z: f64, g: f64| {
        let rho = (fmath::powi(35.75, 2) - fmath::powi(z - 12.5, 2))
            .max(0.0)
            .sqrt();
        let [px, mx, py, my] = rounded.map(|on| if on { g } else { 0.0 });
        area(rho, [-30.0 + mx, 30.0 - px, -20.0 + my, 20.0 - py])
    };
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let n = 20_000;
        let h = (b - a) / f64::from(n);
        let mut sum = f(a) + f(b);
        for i in 1..n {
            sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h);
        }
        sum * h / 3.0
    };
    let below = simpson(&|z| section(z, 0.0), 0.0, 25.0 - r);
    let across = simpson(
        &|t: f64| section(25.0 - r + r * fmath::sin(t), r - r * fmath::cos(t)) * r * fmath::cos(t),
        0.0,
        core::f64::consts::FRAC_PI_2,
    );
    below + across
}

fn rel(got: f64, want: f64) -> f64 {
    ((got - want) / want).abs()
}

/// Where two neighbouring rounds' rails, running on past their edges' ends as `x = 30 - r`
/// and `y = 20 - r`, cross inside the sphere on the top face: `r` above
/// `25 - sqrt(625 - (1300 - rho^2) / 2)`, about 1.850.
fn crossing_fit() -> f64 {
    let rho2 = fmath::powi(35.75, 2) - fmath::powi(12.5, 2);
    25.0 - (625.0 - (1300.0 - rho2) / 2.0).sqrt()
}

/// solidcore #23105 (`rounds_whose_rails_cross_past_their_edges_ends_on_a_sphere_are_mitred`),
/// below the crossing and on opposite edges: the rounds' bands lie apart, and each build is
/// a valid solid at the closed form's volume (all four, two neighbours in either order, two
/// opposite edges; opposite edges never cross, so also at 2).
#[test]
fn rounds_on_a_sphere_trimmed_blocks_all_four_top_edges_meet_the_closed_form() {
    top_edges_below_the_crossing(0);
}

#[test]
fn rounds_on_a_sphere_trimmed_blocks_top_edges_0_and_3_meet_the_closed_form() {
    top_edges_below_the_crossing(1);
}

#[test]
fn rounds_on_a_sphere_trimmed_blocks_top_edges_3_and_0_meet_the_closed_form() {
    top_edges_below_the_crossing(2);
}

#[test]
fn rounds_on_a_sphere_trimmed_blocks_top_edges_0_and_1_meet_the_closed_form() {
    top_edges_below_the_crossing(3);
}

/// Case `which` of the four above (a test each since TB7; one test before), with the same setup
/// checks: the crossing fit, and the block's volume before and after.
fn top_edges_below_the_crossing(which: usize) {
    let fit = crossing_fit();
    assert!((fit - 1.850).abs() < 1e-3, "{fit}");
    let all = [true; 4];
    assert!(rel(mitred_sphere_block_volume(0.0, all), 59_826.976_152_287) < 1e-9);
    let (part, top) = sphere_trimmed_block();
    assert!(rel(vol(&part), 59_826.976_152_287) < 1e-9, "{}", vol(&part));
    let cases: [(Vec<EdgeId>, [bool; 4], &[f64]); 4] = [
        (top.to_vec(), all, &[1.0, fit - 0.01]),
        (
            vec![top[0], top[3]],
            [true, false, true, false],
            &[1.0, fit - 0.01],
        ),
        (
            vec![top[3], top[0]],
            [true, false, true, false],
            &[1.0, fit - 0.01],
        ),
        (
            vec![top[0], top[1]],
            [true, true, false, false],
            &[1.0, fit - 0.01, fit + 0.01, 2.0],
        ),
    ];
    let (edges, rounded, radii) = cases.into_iter().nth(which).unwrap();
    for &r in radii {
        let case = format!("{edges:?} round {r}");
        let b = blended(
            &case,
            &part,
            edges.clone(),
            &Size::Radius(mm(r)),
            Section::Circle,
        );
        assert_eq!(class(&b), Class::Solid, "{case}");
        let want = mitred_sphere_block_volume(r, rounded);
        assert!(
            rel(vol(&b), want) < 1e-9,
            "{case}: {} against {want}",
            vol(&b)
        );
    }
}

/// solidcore #23105, past the crossing (`bug:crossing-rounds-mitred`): the pin builds two neighbouring rounds in turns and
/// mitres them where their bands cross (volume [`mitred_sphere_block_volume`], 59677.6979 on
/// all four at 2). scx refuses them where their rails cross, at `x = 30 - r`, `y = ±(20 - r)`
/// on the top face: neighbours share a vertex, so the pin's band fit names none, and the
/// crossing is refused as it is (coordinator 12-04; before, a search of trial builds named
/// the crossing's radius as too large). Built in turns by hand (`+x`, then `+y` on the
/// result), scx builds at 1 (the closed form) but the second turn stops at 2 on
/// `RibNeedsGeneral` across the first round (row `PT11`); the mitre is carried by row `PT8`
/// (research 80 `PM1-3cbd as built`).
#[test]
fn neighbouring_rounds_crossing_past_their_ends_are_refused_at_the_crossing() {
    let fit = crossing_fit();
    assert!(rel(mitred_sphere_block_volume(2.0, [true; 4]), 59_677.697_9) < 1e-9);
    let (part, top) = sphere_trimmed_block();
    for edges in [top.to_vec(), vec![top[0], top[3]]] {
        for r in [fit + 0.01, 2.0] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            match with_cx(|cx| blend(&part, &[ask], cx)) {
                Err(InsertError::BandsCross { at, .. }) => {
                    let (x, y) = (30.0 - r, 20.0 - r);
                    assert!(
                        (at.x - x).abs() < 1e-6 && (at.y.abs() - y).abs() < 1e-6,
                        "{edges:?} round {r}: crosses at {at:?}, not ({x}, ±{y})"
                    );
                    assert!((at.z - 25.0).abs() < 1e-9, "{edges:?} round {r}: {at:?}");
                }
                other => panic!(
                    "{edges:?} round {r}: {:?}",
                    other.map(|d| d.done.body.faces().len())
                ),
            }
        }
    }
}

/// The L block of solidcore #23152: `40 x 30 x 20` less the notch `x > 20, y > 15`; its
/// inside upright edge at `(20, 15)` and the two top edges that meet it there.
fn l_block() -> (Brep, [EdgeId; 3]) {
    let blk = block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    let notch = block([20.0, 15.0, -1.0], [21.0, 16.0, 22.0]);
    let l = op(&blk, &notch, BooleanOp::Subtract);
    let up = edge_at(&l, [20.0, 15.0, 10.0]);
    let ex = edge_at(&l, [30.0, 15.0, 20.0]);
    let ey = edge_at(&l, [20.0, 22.5, 20.0]);
    (l, [up, ex, ey])
}

/// solidcore #23152 (`blend_chamfer_corner.rs`): a concave chamfer (size `c`, on the upright
/// edge) and two convex ones (`a` along `x`, `b` along `y`) meeting at the L's top inside
/// corner. The top's angle there is reflex, so the convex chamfers' rails on it lie on the
/// far side of their edges from the other edge. The pin mitres them on the three chamfer
/// planes meeting at one point `M` (2, 2, 2: 11 faces, `18000 - 15 s^2 / 2 - 11 s^3 / 12` =
/// 17962.6667; 3, 1, 2: 18041) and refuses 0.5, 1, 2, where `M` leaves the concave
/// chamfer's rails (the 2 fits up to `a + c` = 1.5); a facet there it refuses. scx builds
/// the pin's mitre (row `BL22b`, research 80 `BL22b as built`).
#[test]
fn a_concave_and_two_convex_chamfers_mitre_at_the_point_their_planes_meet() {
    let (l, [up, ex, ey]) = l_block();
    assert!(rel(vol(&l), 18_000.0) < 1e-12);
    let s: f64 = 2.0;
    let equal = 18_000.0 - 15.0 * s * s / 2.0 - 11.0 * fmath::powi(s, 3) / 12.0;
    assert!((equal - 17_962.666_666_666_67).abs() < 1e-9);
    let chamfered = |[c, a, b]: [f64; 3], opts: &BlendOptions| {
        let ask = |e: EdgeId, x: f64| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Equal(mm(x))),
            section: Section::Chord,
        };
        let asks = [ask(up, c), ask(ex, a), ask(ey, b)];
        with_cx(|cx| blend_with(&l, &asks, opts, cx)).map(|d| d.done.body)
    };
    let mitre = BlendOptions::default();
    for (sizes, truth) in [([2.0, 2.0, 2.0], equal), ([3.0, 1.0, 2.0], 18_041.0)] {
        let out = chamfered(sizes, &mitre).unwrap_or_else(|e| panic!("{sizes:?}: {e:?}"));
        assert_eq!(class(&out), Class::Solid, "{sizes:?}");
        assert_eq!(out.faces().len(), 11, "{sizes:?}");
        let got = vol(&out);
        assert!(rel(got, truth) < 1e-10, "{sizes:?}: {got} against {truth}");
        // the same body again, bit for bit
        let again = chamfered(sizes, &mitre).unwrap();
        assert_eq!(vol(&again).to_bits(), got.to_bits(), "{sizes:?}");
    }
    match chamfered([0.5, 1.0, 2.0], &mitre) {
        Err(InsertError::TooLarge { edge, fits, .. }) => {
            assert_eq!(edge, ey);
            assert!(fits < 1.5 && fits > 1.5 - 1e-4, "{fits}");
        }
        other => panic!("{:?}", other.map(|b| b.faces().len())),
    }
    let facet = BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    };
    match chamfered([2.0, 2.0, 2.0], &facet) {
        Err(InsertError::Corner {
            kind: CornerKind::Meet { bend: None },
            ..
        }) => {}
        other => panic!("{:?}", other.map(|b| b.faces().len())),
    }
}

/// solidcore #22955 (`auto_turns_swept_at_a_notch_far_from_the_origin_pass_the_check`,
/// SolidCraft #22795): a 100 x 200 x 1 plate with a 1 x 1 notch 0.5 deep centred on its
/// top's `+y` edge (at `y = 100`), the top's outer loop rounded 0.2 with `Auto` turns, which
/// sweep the two concave upright edges of the notch by horn tori 100 from the origin. The
/// pin took the tori's axis from the side edge's line point, which can lie far along it, and
/// tilted the torus; scx takes the balls' feet from the corner's vertex (`corner/swept.rs`),
/// as the pin's fix does. The pin's closed form: the rounds take off the integral of
/// `g(t) P(t)` over `0..r`, `g(t) = r - sqrt(r^2 - (r - t)^2)`, `P(t) = 601 - (12 - pi) t`
/// (six mitred convex corners, two swept reflex ones), so
/// `V = 19999.75 - 601 r^2 (1 - pi/4) + (12 - pi) r^3 (5/6 - pi/4)`.
#[test]
fn auto_turns_swept_at_a_notch_far_from_the_origin_meet_the_closed_form() {
    let plate = block([-50.0, -100.0, 0.0], [100.0, 200.0, 1.0]);
    let notch = block([-0.5, 99.5, 0.5], [1.0, 1.0, 0.5]);
    let b = op(&plate, &notch, BooleanOp::Subtract);
    let edges = [
        [0.0, -100.0, 1.0],
        [50.0, 0.0, 1.0],
        [-50.0, 0.0, 1.0],
        [-25.0, 100.0, 1.0],
        [25.0, 100.0, 1.0],
        [0.0, 99.5, 1.0],
        [-0.5, 99.75, 1.0],
        [0.5, 99.75, 1.0],
    ]
    .map(|p| edge_at(&b, p))
    .to_vec();
    let r: f64 = 0.2;
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Auto,
        ..BlendOptions::default()
    };
    let made = with_cx(|cx| blend_with(&b, &[ask], &opts, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(class(&made), Class::Solid);
    let want = 19_999.75 - 601.0 * r * r * (1.0 - PI / 4.0)
        + (12.0 - PI) * fmath::powi(r, 3) * (5.0 / 6.0 - PI / 4.0);
    assert!(
        rel(vol(&made), want) < 1e-9,
        "{} against {want}",
        vol(&made)
    );
}
