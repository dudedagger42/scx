// Written for solidcorex. Apache-2.0.
//! The shell and move-face scenarios of the pin move of research 80 `PM1-8a-c` (row PF111),
//! each against its closed form:
//!
//! - #25159 (solidcraft#25010): a stepped pad shelled closed at a wall of half its width.
//! - #25230 (solidcraft#25012): a cube on a cylinder shelled closed, thinner than two walls.
//! - #25171 (solidcraft#20446): a pipe whose branch has a chord round, shelled open at its
//!   three ends.
//! - #25285 (solidcraft#24992): a block's bottom moved past two pins overlapping by a hair,
//!   and the overlaps and gap beside it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, FaceSide};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, Motion, ReplaceRefusal, ReplaceUnsupported, move_faces,
};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::fmath::{acos, cos, sin, sin_cos, tan};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;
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

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, o, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn cylinder(on: &Frame, r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        on,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The plane face through `p` square to `n`.
fn plane_face(b: &Brep, p: [f64; 3], n: [f64; 3]) -> Option<FaceId> {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
}

/// The 32-point Gauss-Legendre rule on `[a, b]` of `f`, in 16 pieces.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 32;
    let mut nodes = [(0.0, 0.0); N / 2];
    for (i, node) in nodes.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let mut x = cos(PI * (i as f64 + 0.75) / (N as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                #[allow(clippy::cast_precision_loss)]
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            #[allow(clippy::cast_precision_loss)]
            let n = N as f64;
            dp = n * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        *node = (x, 2.0 / ((1.0 - x * x) * dp * dp));
    }
    let pieces = 16;
    let h = (b - a) / f64::from(pieces);
    let mut sum = 0.0;
    for j in 0..pieces {
        let (lo, hi) = (a + h * f64::from(j), a + h * f64::from(j + 1));
        let (half, mid) = (0.5 * (hi - lo), 0.5 * (hi + lo));
        for &(x, w) in &nodes {
            sum += w * half * (f(mid + half * x) + f(mid - half * x));
        }
    }
    sum
}

/// The body shelled closed by the wall `t` inward, graded against the volume `want` within
/// the relative error `within`.
fn closed_shell(case: &str, body: &Brep, t: f64, want: f64, within: f64, fails: &mut Vec<String>) {
    match with_cx(|cx| shell(body, &[], mm(-t), Join::Extend, cx)) {
        Err(e) => fails.push(format!("{case}: {e:?}")),
        Ok(done) => {
            let (got, class) = (vol(&done.body), class(&done.body));
            if class != Class::Solid || rel(got, want) > within {
                fails.push(format!("{case}: {class:?}, {got} vs {want}"));
            }
        }
    }
}

// ------------------------------------------------------------------- #25159

/// #25159 (solidcraft#25010): two 2 x 2 bosses side by side on a 20 x 20 x 10 block, one
/// `high` tall at y in [-2, 0] and one `low` tall at y in [0, 2], shelled closed. From a wall
/// of half the boss's width (1) on, every point of it lies within the wall of its x = -1 or
/// x = 1 side, so the cavity is the block's alone: `(20 - 2t)^2 (10 - 2t)`. Below half, at
/// 0.9, the boss keeps its mitred cavity, 0.2 wide in x, from the block's (z = 9.1) to 0.9
/// under each top: y in [-1.1, 1.1] up to `low - 0.9` and the strip y in [-1.1, -0.9] on up
/// to `high - 0.9`.
#[test]
fn a_stepped_boss_inset_by_half_its_width_stays_solid() {
    let mut fails = Vec::new();
    for (high, low) in [(2.0, 1.6), (2.000_03, 2.0)] {
        stepped_boss(high, low, 1e-9, 0.0, &mut fails);
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// A step of two zones, the largest this path once joined: both tops of the cavity stay, a
/// wall under each boss.
#[test]
fn a_boss_stepped_by_two_zones_keeps_both_its_cavitys_tops() {
    let mut fails = Vec::new();
    stepped_boss(2.000_02, 2.0, 1e-12, 0.0, &mut fails);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// Row PF744. The stepped boss of #25159 with one half `s` higher, shelled closed at four
/// walls, united in either order of bosses and operands, and turned. For `t < 1` the cavity is
/// the block's and, over `w = 2 - 2t` of x, up to a wall under the low top over `4 - 2t` of y
/// and `s` further over `w` of it; from `t = 1` on it is the block's alone.
///
/// A step over the zone is two faces, and the volume is exact. One within it may be read as
/// one top at either height, so the volume may be off by the step over the area that moves:
/// at most the low half's, 4 of the solid and `2w` of the cavity. The solid is measured
/// unturned: its joined top stands off some of its corners by the step, and what leaks from
/// the volume there depends on the turn (by up to 4e-5 at half a zone, `PF783`), the same for
/// the solid and its shell.
///
/// The pin's cavity is too big here: `bug:thin-step-shell-cavity-too-big`.
#[test]
fn a_stepped_boss_shells_to_its_step_at_every_wall() {
    let zone = Document::default().resolution().zone().mm();
    let mut fails = Vec::new();
    for zones in [0.5, 0.99, 1.0, 1.01, 1.1, 1.5, 1.9, 2.0, 2.1, 3.0, 10.0] {
        let s = zones * zone;
        let moved = if zones > 1.005 { 0.0 } else { s };
        for (by, body) in stepped_bosses(s) {
            let case = format!("{zones} zones, {by}");
            let solid = vol(&body);
            let off = solid - (4000.0 + 4.0 * (4.0 + s));
            if !by.ends_with("turned") && off.abs() > 4.0 * moved + 1e-10 {
                fails.push(format!("{case}: the solid is off by {off:e}"));
            }
            for t in [0.5_f64, 0.9, 1.0, 1.2] {
                let (w, inner) = ((2.0 - 2.0 * t).max(0.0), 20.0 - 2.0 * t);
                let cavity = inner * inner * (10.0 - 2.0 * t) + w * (2.0 * (4.0 - 2.0 * t) + w * s);
                match with_cx(|cx| shell(&body, &[], mm(-t), Join::Extend, cx)) {
                    Err(e) => fails.push(format!("{case}, wall {t}: {e:?}")),
                    Ok(done) => {
                        let off = vol(&done.body) - (solid - cavity);
                        let class = class(&done.body);
                        if class != Class::Solid || off.abs() > 2.0 * w * moved + 1e-10 {
                            fails.push(format!("{case}, wall {t}: {class:?}, off by {off:e}"));
                        }
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The 20 x 20 x 10 block with the two bosses of #25159, 2 and `2 + s` tall, however it is
/// made: each order of the bosses and of the operands, and each turned about a skew axis and
/// moved.
fn stepped_bosses(s: f64) -> Vec<(String, Brep)> {
    let slab = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let high = block([-1.0, -2.0, 10.0], [2.0, 2.0, 2.0 + s]);
    let low = block([-1.0, 0.0, 10.0], [2.0, 2.0, 2.0]);
    let mut made = Vec::new();
    for (order, first, then) in [("high first", &high, &low), ("low first", &low, &high)] {
        for swapped in [false, true] {
            let unite = |a: &Brep, b: &Brep| {
                let (a, b) = if swapped { (b, a) } else { (a, b) };
                op(a, b, BooleanOp::Union).unwrap()
            };
            let body = unite(&unite(&slab, first), then);
            let turned = turned(&body);
            let by = format!("{order}{}", if swapped { ", operands swapped" } else { "" });
            made.push((format!("{by}, turned"), turned));
            made.push((by, body));
        }
    }
    made
}

/// `b` turned about a skew axis and moved.
fn turned(b: &Brep) -> Brep {
    let doc = Document::default();
    let turn =
        Affine::rotation(Point3::new(3.7, -11.3, 5.9), Vec3::new(0.3, -0.5, 0.8), 0.7).unwrap();
    let mut d = b.edit();
    d.transform(&turn, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The pin's own second step, exactly the resolution high.
///
/// The pin keeps two tops here and its volumes are exact; its own test allows 1e-8 of them.
/// Ours joins the tops, as it joins any two within the zone, and is off by up to 4e-5 mm^3,
/// 1e-8 of the solid and 2 to 3e-8 of its shells. So the bound is not the pin's but the one
/// of `a_stepped_boss_shells_to_its_step_at_every_wall`: the step over the area that moves.
#[test]
fn a_boss_stepped_by_the_zone_stays_solid() {
    let mut fails = Vec::new();
    stepped_boss(2.000_01, 2.0, 1e-12, 2.000_01 - 2.0, &mut fails);
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The bosses `high` and `low` tall, shelled at every wall of #25159's test. The volumes are
/// right to `within` of them, and `moved` over the area that moves where the tops join: the
/// low half's 4 of the solid, and `2 w` of a cavity `w` wide in the boss.
fn stepped_boss(high: f64, low: f64, within: f64, moved: f64, fails: &mut Vec<String>) {
    let body = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &block([-1.0, -2.0, 10.0], [2.0, 2.0, high]),
        BooleanOp::Union,
    )
    .and_then(|b| {
        op(
            &b,
            &block([-1.0, 0.0, 10.0], [2.0, 2.0, low]),
            BooleanOp::Union,
        )
    })
    .unwrap();
    let solid = 4000.0 + 4.0 * (high + low);
    let got = vol(&body);
    assert!(
        (got - solid).abs() < 1e-12 * solid + 4.0 * moved,
        "pads {high}/{low}: {got} vs {solid}"
    );
    for t in [1.0, 1.2, 1.5] {
        let cavity = (20.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - 2.0 * t);
        let case = format!("pads {high}/{low}, wall {t}");
        let want = solid - cavity;
        let within = within + 4.0 * moved / want;
        closed_shell(&case, &body, t, want, within, fails);
    }
    let boss = 0.2 * (2.2 * low + 0.2 * (high - low));
    let case = format!("pads {high}/{low}, wall 0.9");
    let want = solid - (18.2 * 18.2 * 8.2 + boss);
    let within = within + (4.0 + 2.0 * 0.2) * moved / want;
    closed_shell(&case, &body, 0.9, want, within, fails);
}

// ------------------------------------------------------------------- #25230

/// #25230 (solidcraft#25012): a 4.8 cube centred on the top of a cylinder of radius `r` and
/// height `h`, shelled closed at `t`, over half the cube's width: the cube holds no cavity,
/// so the shell is `pi (r^2 h - (r - t)^2 (h - 2t)) + 4.8^3`.
#[test]
fn a_cube_on_a_cylinder_thinner_than_twice_the_wall_stays_solid() {
    let mut fails = Vec::new();
    for (r, h, t) in [
        (30.0, 60.0, 3.0),
        (30.0, 60.0, 2.5),
        (30.0, 60.0, 4.0),
        (30.0, 30.0, 3.0),
        (31.0, 62.0, 3.0),
        (20.0, 40.0, 3.0),
        (30.0, 50.0, 3.0),
    ] {
        let body = op(
            &cylinder(&up([0.0; 3]), r, h),
            &block([-2.4, -2.4, h], [4.8; 3]),
            BooleanOp::Union,
        )
        .unwrap();
        let want = PI * (r * r * h - (r - t) * (r - t) * (h - 2.0 * t)) + 4.8 * 4.8 * 4.8;
        let case = format!("cylinder {r} x {h}, wall {t}");
        closed_shell(&case, &body, t, want, 1e-9, &mut fails);
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

// ------------------------------------------------------------------- #25171

/// #25171 (solidcraft#20446): a pipe r 20 along x from -120 to 120 with a branch r 8 up the z
/// axis to z = 75, united, the junction chord-rounded 3, shelled 2 in, open at both pipe ends
/// and the branch's top.
///
/// The volume lies between closed forms. The sharp tee shelled: the pipe's and the branch's
/// walls, the branch above the pipe `75 pi r^2 - integral of 2 sqrt(r^2 - y^2) sqrt(R^2 - y^2)`.
/// The round adds at most its section times the junction's length to the outside and takes
/// the cavity's round, of radius r + 2, away: a section of chord c between faces opening at
/// 90 degrees or more is at most the 90 degree one, `r^2 (tan(a/2) - a/2)` with
/// `r = c / (2 sin(a/2))`, and the cavity's with r + 2 at its largest over a <= 90 degrees.
/// Its points lie within the tangent length (`c / sqrt 2` outside, plus the wall inside) of
/// the junction, so the length is the junction curve's grown in that ratio about the branch's
/// axis.
#[test]
fn a_pipe_with_a_chord_rounded_branch_shells_inward() {
    let (pipe, branch, chord, wall) = (20.0_f64, 8.0_f64, 3.0_f64, 2.0_f64);
    let body = pipe_with_branch(pipe, branch);
    assert!(rel(vol(&body), tee_volume(pipe, branch)) < 1e-9);
    let rounded = &chord_rounded(&body, chord);
    smooth_across_its_seam(rounded);
    let volume = moved_volume(rounded);
    moves_far_in(rounded, volume(-7.0));
    let open = [
        plane_face(rounded, [-120.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap(),
        plane_face(rounded, [120.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap(),
        plane_face(rounded, [0.0, 0.0, 75.0], [0.0, 0.0, 1.0]).unwrap(),
    ];
    let made = with_cx(|cx| shell(rounded, &open, mm(-wall), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(class(&made), Class::Solid);
    // bug:chord-round-low-volume
    let (got, want) = (
        vol(rounded),
        tee_volume(pipe, branch) + chord_round_volume(pipe, branch, chord),
    );
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    let (got, want) = (vol(&made), vol(rounded) - volume(-wall));
    assert!((got - want).abs() < 1e-3, "{got} vs {want}");

    let sharp = tee_volume(pipe, branch) - tee_volume(pipe - wall, branch - wall);
    let junction_length = |big: f64, r: f64| {
        integral(0.0, 2.0 * PI, |t| {
            let (s, c) = sin_cos(t);
            let dz = -r * r * s * c / (big * big - r * r * s * s).sqrt();
            (r * r + dz * dz).sqrt()
        })
    };
    let section = |radius: f64, a: f64| radius * radius * (tan(0.5 * a) - 0.5 * a);
    let quarter = 0.5 * PI;
    let outside = section(chord / (2.0 * sin(0.5 * quarter)), quarter);
    let inside = (1..=1000)
        .map(|i| {
            let a = quarter * f64::from(i) / 1000.0;
            section(chord / (2.0 * sin(0.5 * a)) + wall, a)
        })
        .fold(0.0_f64, f64::max);
    let reach = chord / 2.0_f64.sqrt();
    let lo = sharp
        - inside * junction_length(pipe - wall, branch - wall) * (branch + reach) / (branch - wall);
    let hi = sharp + outside * junction_length(pipe, branch) * (branch + reach) / branch;
    assert!(
        lo < got && got < hi,
        "volume {got} outside [{lo}, {hi}] (sharp tee shelled {sharp})"
    );
}

/// The volume a round `chord` wide adds where a branch of radius `branch` up from a pipe's axis
/// meets the pipe of radius `pipe`, by the divergence theorem over the round and the two strips
/// of cylinder under it, from no body. A ball of radius `r` outside both touches the branch in
/// the direction `(cos t, sin t, 0)` from the branch's axis, its centre `branch + r` from that
/// axis and `pipe + r` from the pipe's; `r` is where its two contacts are `chord` apart. All is
/// smooth and periodic in `t`, so even steps, and the derivative of the trigonometric
/// polynomial through them, converge at once (64 steps give what 256 do, to 1e-11).
#[allow(clippy::cast_precision_loss)]
fn chord_round_volume(pipe: f64, branch: f64, chord: f64) -> f64 {
    const N: usize = 64;
    let step = 2.0 * PI / N as f64;
    let slope = |f: &[f64]| -> Vec<f64> {
        let w = |k: usize| {
            let sign = if k.is_multiple_of(2) { 0.5 } else { -0.5 };
            sign / tan(0.5 * step * k as f64)
        };
        (0..N)
            .map(|i| (1..N).map(|k| w(k) * f[(i + N - k) % N]).sum())
            .collect()
    };
    let curve_slope = |x: &[Vec3]| -> Vec<Vec3> {
        let [a, b, c] = [|p: &Vec3| p.x, |p: &Vec3| p.y, |p: &Vec3| p.z]
            .map(|of| slope(&x.iter().map(of).collect::<Vec<_>>()));
        (0..N).map(|i| Vec3::new(a[i], b[i], c[i])).collect()
    };
    let ball = |t: f64, r: f64| {
        let (sn, cs) = sin_cos(t);
        let y = (branch + r) * sn;
        let z = ((pipe + r) * (pipe + r) - y * y).sqrt();
        let to = [
            Vec3::new(cs, sn, 0.0),
            Vec3::new(0.0, y, z) * (1.0 / (pipe + r)),
        ];
        (Vec3::new((branch + r) * cs, y, z), to, r)
    };
    let balls: Vec<_> = (0..N)
        .map(|i| {
            let t = step * i as f64;
            let (mut lo, mut hi) = (0.0, pipe);
            for _ in 0..80 {
                let r = 0.5 * (lo + hi);
                let (_, [a, b], _) = ball(t, r);
                if r * (a - b).length() > chord {
                    hi = r;
                } else {
                    lo = r;
                }
            }
            ball(t, 0.5 * (lo + hi))
        })
        .collect();
    // the round: the arc from contact to contact about each centre, the fill on the ball's far
    // side, so outward is toward the centre
    let round = integral(0.0, 1.0, |s| {
        let (x, ds): (Vec<Vec3>, Vec<Vec3>) = balls
            .iter()
            .map(|&(c, [a, b], r)| {
                let w = acos(a.dot(b));
                let k = r / sin(w);
                (
                    c - (a * sin((1.0 - s) * w) + b * sin(s * w)) * k,
                    (a * cos((1.0 - s) * w) - b * cos(s * w)) * (k * w),
                )
            })
            .unzip();
        let dt = curve_slope(&x);
        (0..N)
            .map(|i| {
                let n = dt[i].cross(ds[i]);
                let toward = n.dot(balls[i].0 - x[i]).signum();
                step * toward * x[i].dot(n)
            })
            .sum()
    });
    // the strips under it, outward from the fill toward the cylinders' axes
    let on_branch: f64 = balls
        .iter()
        .enumerate()
        .map(|(i, &(c, [a, _], r))| {
            let y = branch * sin(step * i as f64);
            step * branch * ((c - a * r).z - (pipe * pipe - y * y).sqrt())
        })
        .sum();
    let inside = |at: &[Vec3]| -> f64 {
        let turn: Vec<f64> = at.iter().map(|p| scx_num::fmath::atan2(p.y, p.z)).collect();
        let d = slope(&turn);
        (0..N)
            .map(|i| step * pipe * at[i].x * d[i])
            .sum::<f64>()
            .abs()
    };
    let foot: Vec<Vec3> = balls.iter().map(|&(c, [_, b], r)| c - b * r).collect();
    let corner: Vec<Vec3> = (0..N)
        .map(|i| {
            let (sn, cs) = sin_cos(step * i as f64);
            let y = branch * sn;
            Vec3::new(branch * cs, y, (pipe * pipe - y * y).sqrt())
        })
        .collect();
    (round - branch * on_branch - pipe * (inside(&foot) - inside(&corner))) / 3.0
}

/// By `d`, the volume of `body`, bounded by planes, cylinders and rounds, with every face but the planes
/// moved out by `d` (in where negative), from `body` alone (Steiner): a face moved along its
/// outward normals sweeps `d A + d^2 M + d^3 G / 3`, `M` the integral of the mean curvature
/// (positive where the body is convex) and `G` of the Gauss curvature. Where smooth faces meet
/// they sweep to one wall, and a plane end holds its neighbours' normals.
fn moved_volume(body: &Brep) -> impl Fn(f64) -> f64 {
    // the coefficients of 1, d, d^2 and d^3
    let mut sum = [vol(body), 0.0, 0.0, 0.0];
    for f in body.faces() {
        let s = f.surface();
        let out = if f.shell(FaceSide::Back).region().is_solid() {
            1.0
        } else {
            -1.0
        };
        match s {
            Surface::Plane(_) => {}
            Surface::Cylinder(c) => {
                let area = face_area(
                    f,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                sum[1] += area;
                sum[2] += 0.5 * area / c.radius().mm();
            }
            _ => {
                // the round covers its box; Gauss's three points in each of its cells
                let b = f.uv_box().unwrap();
                let gauss = [
                    (-0.6_f64.sqrt(), 5.0 / 18.0),
                    (0.0, 8.0 / 18.0),
                    (0.6_f64.sqrt(), 5.0 / 18.0),
                ];
                let nodes = |e: scx_num::extent1d::Extent1d, n: u32| {
                    let h = (e.max() - e.min()) / f64::from(n);
                    (0..n)
                        .flat_map(move |i| {
                            gauss
                                .map(|(x, w)| (e.min() + h * (f64::from(i) + 0.5 + 0.5 * x), h * w))
                        })
                        .collect::<Vec<_>>()
                };
                let (us, vs) = (nodes(b.x_interval(), 400), nodes(b.y_interval(), 8));
                for &(u, wu) in &us {
                    for &(v, wv) in &vs {
                        let j = s.jet::<2>(Point2::new(u, v), [Approach::Above; 2]);
                        let [su, sv, suu, suv, svv] = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
                            .map(|(i, k)| j.get(i, k).unwrap());
                        let n = su.cross(sv);
                        let area = n.length();
                        let n = n * (out / area);
                        let [l, m, p] = [suu, suv, svv].map(|w| w.dot(n));
                        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
                        let det = area * area;
                        let mean = -0.5 * (l * g - 2.0 * m * f + p * e) / det;
                        let k = (l * p - m * m) / det;
                        let weight = wu * wv * area;
                        sum[1] += weight;
                        sum[2] += weight * mean;
                        sum[3] += weight * k / 3.0;
                    }
                }
            }
        }
    }
    move |d| sum[0] + d * (sum[1] + d * (sum[2] + d * sum[3]))
}

/// Half the same tee, cut through the branch's axis and along the pipe's: its round is open
/// and moves in place without a seam, in and out, each to Steiner's volume (`moved_volume`).
fn moves_with_both_its_cylinders(b: &Brep) {
    let volume = moved_volume(b);
    for d in [-2.0, 1.0] {
        let asks: Vec<_> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(|f| (f.id(), mm(d)))
            .collect();
        let made = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
            .unwrap()
            .body;
        assert_eq!(class(&made), Class::Solid, "{d}");
        let (got, want) = (vol(&made), volume(d));
        assert!(rel(got, want) < 1e-8, "{d}: {got} vs {want}");
    }
}

/// The whole tee's chord round moves in by 7, to a net whose radius is more than three times the
/// round's: the offset has the `volume` Steiner's formula gives, and the whole check finds
/// nothing wrong with it. It leaves the round against each moved cylinder
/// undecided, as at -2: they touch along a rail. They can't cross, since each point of the moved
/// round is on a ball that touches both moved cylinders from outside.
fn moves_far_in(b: &Brep, volume: f64) {
    let asks: Vec<_> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| (f.id(), mm(-7.0)))
        .collect();
    let moved = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap()
        .body;
    let found = with_cx(|cx| scx_check::check(&moved, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    let got = vol(&moved);
    assert!(rel(got, volume) < 1e-7, "{got} vs {volume}");
}

/// A pipe of radius `pipe` along x in [-120, 120] with a branch of radius `branch` up from its
/// axis to z = 75.
fn pipe_with_branch(pipe: f64, branch: f64) -> Brep {
    let along_x = Frame::new(
        Point3::new(-120.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    op(
        &cylinder(&along_x, pipe, 240.0),
        &cylinder(&up([0.0; 3]), branch, 75.0),
        BooleanOp::Union,
    )
    .unwrap()
}

/// `body` with the edges between its cylinders rounded by a round `chord` wide.
fn chord_rounded(body: &Brep, chord: f64) -> Brep {
    let junction = edges_between_cylinders(body);
    assert!(!junction.is_empty());
    let ask = BlendAsk {
        edges: junction,
        size: Size::ChordWidth(mm(chord)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

/// The volume of a pipe of radius `big` 240 long with a branch of radius `r` up to 75 from its
/// axis.
fn tee_volume(big: f64, r: f64) -> f64 {
    let under = integral(-0.5 * PI, 0.5 * PI, |a| {
        // y = r sin a, so the ends are smooth
        let (s, c) = sin_cos(a);
        2.0 * r * r * c * c * (big * big - r * r * s * s).sqrt()
    });
    PI * big * big * 240.0 + 75.0 * PI * r * r - under
}

/// Half the pipe, cut along the plane of its two axes, takes the same round along the half
/// junction left. The round's run once started a rounding before its edge's curve, and
/// the net was refused (row `PF912`).
/// The plane is the tee's and the round's plane of symmetry and both meet it square, so the
/// volume is half the whole's, which is integrated from no body.
#[test]
fn half_a_pipe_with_a_branch_takes_a_chord_round() {
    let (pipe, branch, chord) = (20.0_f64, 8.0_f64, 3.0_f64);
    let half = op(
        &pipe_with_branch(pipe, branch),
        &block([-130.0, -40.0, -40.0], [260.0, 40.0, 160.0]),
        BooleanOp::Subtract,
    )
    .unwrap();
    let rounded = &chord_rounded(&half, chord);
    assert_eq!(class(rounded), Class::Solid);
    let want = 0.5 * (tee_volume(pipe, branch) + chord_round_volume(pipe, branch, chord));
    let got = vol(rounded);
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    moves_with_both_its_cylinders(rounded);
}

/// The round of the same pipe closes on itself without a gap or a kink: at its seam the limits
/// from both sides agree to 1e-9 in place and in normal (the cause of #25171 at the pin, whose
/// fitted round had a kink of 1.7e-5 there).
fn smooth_across_its_seam(b: &Brep) {
    let round = b
        .faces()
        .map(scx_brep::Face::surface)
        .find(|s| !matches!(s, Surface::Plane(_) | Surface::Cylinder(_)))
        .unwrap();
    let ParamDomain::Bounded(along) = round.domain().u else {
        panic!("the round has a seam along its spine: {:?}", round.domain());
    };
    for i in 1..8 {
        let v = f64::from(i) / 8.0;
        let at = |u: f64, side: Approach| {
            let jet = round.jet::<1>(Point2::new(u, v), [side, Approach::Above]);
            let n = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap());
            (jet.get(0, 0).unwrap(), n * (1.0 / n.length()))
        };
        let (p, n) = at(along.max(), Approach::Below);
        let (q, m) = at(along.min(), Approach::Above);
        assert!((p - q).length() < 1e-9, "v {v}: {p:?} vs {q:?}");
        assert!(
            n.cross(m).length() < 1e-9 && n.dot(m) > 0.0,
            "v {v}: {n:?} vs {m:?}"
        );
    }
}

/// The edges with a cylinder on both sides, two different faces.
fn edges_between_cylinders(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let f: Vec<FaceId> = e.fins().map(|x| x.face).collect();
            f.len() == 2
                && f[0] != f[1]
                && f.iter()
                    .all(|&x| matches!(b.face(x).unwrap().surface(), Surface::Cylinder(_)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

// ------------------------------------------------------------------- #25285

/// The block `[-2, 2]^2 x [0, 1]` with two pins r 0.07 down to z -0.14 about (1.5, -+y).
fn block_with_two_pins(y: f64) -> Result<Brep, String> {
    let pin = |cy: f64| cylinder(&up([1.5, cy, -0.14]), 0.07, 0.14);
    let b = op(
        &block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]),
        &pin(-y),
        BooleanOp::Union,
    )?;
    op(&b, &pin(y), BooleanOp::Union)
}

/// The area two circles of radius `r` with centres `2 y` apart have in common:
/// `2 r^2 acos(y / r) - 2 y sqrt(r^2 - y^2)`; none for circles apart.
fn lens(r: f64, y: f64) -> f64 {
    if y >= r {
        return 0.0;
    }
    2.0 * r * r * acos(y / r) - 2.0 * y * (r * r - y * y).sqrt()
}

/// #25285 (solidcraft#24992): the block's bottom moved by each `d` along its outward normal,
/// the pins staying: the block is `4 x 4 x (1 + d)` and the pins stand `0.14 - d` below it,
/// their section the two disks less the lens they share.
fn bottom_moved_past_two_pins(cases: &[(f64, f64)]) {
    let mut fails = Vec::new();
    for &(y, d) in cases {
        let section = 2.0 * PI * 0.07 * 0.07 - lens(0.07, y);
        let b = match block_with_two_pins(y) {
            Ok(b) => b,
            Err(e) => {
                fails.push(format!("y {y}: input: {e}"));
                continue;
            }
        };
        let built = 16.0 + 0.14 * section;
        if class(&b) != Class::Solid || rel(vol(&b), built) > 1e-9 {
            fails.push(format!("y {y}: built {} vs {built}", vol(&b)));
            continue;
        }
        let bottom = plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
        let moved = with_cx(|cx| move_faces(&b, &[bottom], Motion::Offset(mm(d)), cx))
            .map(|m| m.body)
            .map_err(|e| format!("{e:?}"));
        let offset = with_cx(|cx| offset_faces(&b, &[(bottom, mm(d))], Join::Extend, cx))
            .map(|m| m.body)
            .map_err(|e| format!("{e:?}"));
        for (by, made) in [("move", moved), ("offset", offset)] {
            match made {
                Err(e) => fails.push(format!("{by}, y {y}, d {d}: {e}")),
                Ok(made) => {
                    let want = 16.0 * (1.0 + d) + (0.14 - d) * section;
                    let got = vol(&made);
                    if class(&made) != Class::Solid || rel(got, want) > 1e-9 {
                        fails.push(format!("{by}, y {y}, d {d}: {got} vs {want}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The pins overlapping by 0.000006 and by 0.000002, and touching, the bottom moved out 0.07 and in 0.05.
#[test]
fn a_bottom_moves_past_two_pins_overlapping_by_a_hair() {
    bottom_moved_past_two_pins(&[
        (0.069_997, 0.07),
        (0.069_999, 0.07),
        (0.069_997, -0.05),
        (0.069_999, -0.05),
        (0.07, 0.07),
        (0.07, -0.05),
    ]);
}

/// The pins overlapping by 0.00002 and 0.0002, and 0.00001 and 0.00002 apart.
#[test]
fn a_bottom_moves_past_two_pins_overlapping_by_more_or_apart() {
    bottom_moved_past_two_pins(&[
        (0.069_99, 0.07),
        (0.0699, 0.07),
        (0.070_005, 0.07),
        (0.070_01, 0.07),
        (0.069_99, -0.05),
        (0.0699, -0.05),
        (0.070_005, -0.05),
        (0.070_01, -0.05),
    ]);
}

/// The pin's own pair, overlapping by exactly the resolution.
#[test]
fn a_bottom_moves_past_two_pins_overlapping_by_the_zone() {
    bottom_moved_past_two_pins(&[(0.069_995, 0.07), (0.069_995, -0.05)]);
}

/// Touching pins do not hide the rest of the moved bottom from the loop check: a spike beside
/// them, 0.05 wide at the bottom and 0.0607 wide 0.05 further in, stands 0.005 clear of the
/// first pin where the bottom is, and 0.0057 inside it where the bottom would move to.
#[test]
fn a_bottom_moved_where_a_third_feature_meets_a_touching_pin_is_refused() {
    for y in [0.07, 0.069_997] {
        let spike = scx_make::cone(
            &up([1.5, -y - 0.125, -0.14]),
            [mm(0.02), mm(0.05)],
            mm(0.14),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let b = op(&block_with_two_pins(y).unwrap(), &spike, BooleanOp::Union).unwrap();
        assert_eq!(class(&b), Class::Solid);
        let bottom = plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
        let moved = |d: f64| with_cx(|cx| move_faces(&b, &[bottom], Motion::Offset(mm(d)), cx));
        // Out, and in by less than the gap: built, the spike's frustum and the pins' prisms
        // longer or shorter.
        for d in [0.07, -0.01] {
            let r1 = 0.05 - 0.03 * d / 0.14;
            let frustum = PI * (0.14 - d) * (0.02 * 0.02 + 0.02 * r1 + r1 * r1) / 3.0;
            let pins = (0.14 - d) * (2.0 * PI * 0.07 * 0.07 - lens(0.07, y));
            let want = 16.0 * (1.0 + d) + pins + frustum;
            let done = moved(d).unwrap();
            assert_eq!(class(&done.body), Class::Solid);
            assert!(rel(vol(&done.body), want) < 1e-9, "y {y}, d {d}");
        }
        let refused = moved(-0.05).map(|m| vol(&m.body));
        assert!(
            matches!(
                refused,
                Err(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::LoopsCross { face }
                ))) if face == bottom
            ),
            "y {y}: {refused:?}"
        );
        assert!(
            with_cx(|cx| offset_faces(&b, &[(bottom, mm(-0.05))], Join::Extend, cx)).is_err(),
            "y {y}"
        );
    }
}

/// #25285's review: the bottom and the first pin's side moved in 0.01 part touching pins:
/// `16 x 0.99 + 0.15 pi (0.07^2 + 0.06^2)`, the moved bottom bounded by three loops.
#[test]
fn a_bottom_moved_in_with_one_touching_pins_side_parts_the_pins() {
    let b = block_with_two_pins(0.07).unwrap();
    let bottom = plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
    let done =
        with_cx(|cx| move_faces(&b, &[bottom, first_side(&b)], Motion::Offset(mm(-0.01)), cx))
            .unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    assert!(rel(vol(&done.body), 16.0 * 0.99 + 0.15 * PI * (0.0049 + 0.0036)) < 1e-9);
    let top = plane_face(&done.body, [0.0, 0.0, 0.01], [0.0, 0.0, 1.0]).unwrap();
    assert_eq!(done.body.face(top).unwrap().loops().count(), 3);
}

/// `faces` moved along their normals by `d`, as a face move and as an offset that extends:
/// the two build the same volume or both refuse. The face move's answer.
fn moved_both_ways(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, LocalError> {
    let made = with_cx(|cx| move_faces(b, faces, Motion::Offset(mm(d)), cx));
    let by: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    let offset = with_cx(|cx| offset_faces(b, &by, Join::Extend, cx));
    assert_eq!(made.is_ok(), offset.is_ok(), "{} faces, d {d}", faces.len());
    if let (Ok(m), Ok(o)) = (&made, &offset) {
        assert_eq!(class(&o.body), Class::Solid, "{} faces, d {d}", faces.len());
        assert!(rel(vol(&m.body), vol(&o.body)) < 1e-12);
    }
    made.map(|m| m.body)
}

/// Whether the replacement refused its walls touching along an edge.
const fn is_a_touch(made: &Result<Brep, LocalError>) -> bool {
    matches!(
        made,
        Err(LocalError::Unsupported(LocalCause::Replace(
            ReplaceUnsupported::NonManifold { .. }
        )))
    )
}

/// A disc's area.
fn disc(r: f64) -> f64 {
    PI * r * r
}

/// Touching pins part where a side, or both, moves in, the bottom with them or not, by as
/// little as the zone takes; where the walls stay within the zone of each other, or move into
/// each other (PF780), the move is refused and never a solid.
#[test]
fn a_touching_pins_side_moved_in_parts_the_pins_past_the_zone() {
    let b = block_with_two_pins(0.07).unwrap();
    let bottom = plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
    let sides: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 2);
    for (k, side) in sides.iter().enumerate() {
        for d in [-0.01, -1e-4, -2e-5, -1.1e-5] {
            let pins = disc(0.07) + disc(0.07 + d);
            let made = moved_both_ways(&b, &[*side], d).unwrap();
            assert_eq!(class(&made), Class::Solid, "pin {k}, d {d}");
            assert!(
                rel(vol(&made), 16.0 + 0.14 * pins) < 1e-12,
                "pin {k}, d {d}"
            );
            let made = moved_both_ways(&b, &[bottom, *side], d).unwrap();
            let want = 16.0 * (1.0 + d) + (0.14 - d) * pins;
            assert_eq!(class(&made), Class::Solid, "pin {k} and the bottom, d {d}");
            assert!(
                rel(vol(&made), want) < 1e-12,
                "pin {k} and the bottom, d {d}"
            );
        }
        for d in [-1e-5, -5e-6, -1e-6, 5e-6, 1e-4, 0.01] {
            assert!(
                is_a_touch(&moved_both_ways(&b, &[*side], d)),
                "pin {k}, d {d}"
            );
            assert!(
                is_a_touch(&moved_both_ways(&b, &[bottom, *side], d)),
                "pin {k} and the bottom, d {d}"
            );
        }
    }
    let made = moved_both_ways(&b, &sides, -0.01).unwrap();
    assert_eq!(class(&made), Class::Solid);
    assert!(rel(vol(&made), 16.0 + 0.28 * disc(0.06)) < 1e-12);
}

/// The other way: pins 0.01 apart whose side moves out. Short of the zone it is built; once
/// the walls touch, stand within the zone or overlap, it is refused and never a solid.
#[test]
fn parted_pins_moved_until_they_touch_or_overlap_are_refused() {
    let b = block_with_two_pins(0.075).unwrap();
    let bottom = plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
    let side = first_side(&b);
    for d in [0.005, 0.00998] {
        let made = moved_both_ways(&b, &[side], d).unwrap();
        assert_eq!(class(&made), Class::Solid, "d {d}");
        let want = 16.0 + 0.14 * (disc(0.07) + disc(0.07 + d));
        assert!(rel(vol(&made), want) < 1e-12, "d {d}");
    }
    for d in [0.009995, 0.01, 0.010005, 0.012, 0.05] {
        let made = moved_both_ways(&b, &[side], d);
        assert!(
            matches!(
                made,
                Err(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::LoopsCross { face }
                ))) if face == bottom
            ),
            "d {d}"
        );
    }
}

/// Three pins in a row, each touching the next, however they were joined: the middle one's
/// side is two faces between its touches. Moved in, it parts from both; moved out, it is
/// refused.
#[test]
fn the_middle_of_three_touching_pins_moved_in_parts_from_both() {
    for order in [[-0.14, 0.0, 0.14], [0.0, -0.14, 0.14], [-0.14, 0.14, 0.0]] {
        let mut b = block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        for y in order {
            let pin = cylinder(&up([1.5, y, -0.14]), 0.07, 0.14);
            b = op(&b, &pin, BooleanOp::Union).unwrap();
        }
        let mut faces: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(c)
                    if c.frame().origin().y.abs() < 0.01)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(faces.len(), 2, "{order:?}");
        let pins = |d: f64| 2.0 * disc(0.07) + disc(0.07 + d);
        let made = moved_both_ways(&b, &faces, -0.01).unwrap();
        assert_eq!(class(&made), Class::Solid, "{order:?}");
        assert!(
            rel(vol(&made), 16.0 + 0.14 * pins(-0.01)) < 1e-12,
            "{order:?}"
        );
        assert!(is_a_touch(&moved_both_ways(&b, &faces, 0.01)), "{order:?}");
        // An end one moved in parts from the middle one, which touches the other still.
        let end = first_side(&b);
        let made = moved_both_ways(&b, &[end], -0.01).unwrap();
        assert_eq!(class(&made), Class::Solid, "{order:?}, an end");
        assert!(
            rel(vol(&made), 16.0 + 0.14 * pins(-0.01)) < 1e-12,
            "{order:?}, an end"
        );
        faces.push(plane_face(&b, [0.0; 3], [0.0, 0.0, 1.0]).unwrap());
        let made = moved_both_ways(&b, &faces, -0.01).unwrap();
        assert_eq!(class(&made), Class::Solid, "{order:?}, the bottom");
        let want = 16.0 * 0.99 + 0.15 * pins(-0.01);
        assert!(rel(vol(&made), want) < 1e-12, "{order:?}, the bottom");
    }
}

/// Two holes through a block that touch: the void is on each side of the touch, so they part
/// where a hole's wall moves out of its material and is refused where it moves in to it.
#[test]
fn a_touching_holes_wall_moved_out_parts_the_holes() {
    let mut b = block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
    for y in [-0.3, 0.3] {
        let hole = cylinder(&up([1.0, y, -1.0]), 0.3, 3.0);
        b = op(&b, &hole, BooleanOp::Subtract).unwrap();
    }
    let made = moved_both_ways(&b, &[first_side(&b)], 0.01).unwrap();
    assert_eq!(class(&made), Class::Solid);
    assert!(rel(vol(&made), 16.0 - disc(0.3) - disc(0.29)) < 1e-12);
    assert!(is_a_touch(&moved_both_ways(&b, &[first_side(&b)], -0.01)));
}

/// Two tapered bosses whose rims meet at one point, and no edge: the vertex alone is parted,
/// as a hole's is that meets an outer rim (the pin's #18301, whose own body the boolean here
/// refuses). Moved out, the rims cross and the move is refused.
#[test]
fn a_tapered_boss_moved_in_off_anothers_rim_parts_their_vertex() {
    let mut b = block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
    for y in [-0.07, 0.07] {
        let at = up([1.5, y, -0.14]);
        let boss = with_cx(|cx| scx_make::cone(&at, [mm(0.05), mm(0.07)], mm(0.14), cx))
            .unwrap()
            .body;
        b = op(&b, &boss, BooleanOp::Union).unwrap();
    }
    let side = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(c) if c.frame().origin().y < 0.0))
        .unwrap()
        .id();
    // The side leans 1 in 7, so each radius changes by the distance over its cosine.
    let boss = |d: f64| {
        let by = d * (1.0 + 1.0 / 49.0_f64).sqrt();
        let (r0, r1) = (0.05 + by, 0.07 + by);
        PI * 0.14 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
    };
    for d in [-0.01, -1e-4, -1.5e-5] {
        let made = moved_both_ways(&b, &[side], d).unwrap();
        assert_eq!(class(&made), Class::Solid, "d {d}");
        assert!(rel(vol(&made), 16.0 + boss(0.0) + boss(d)) < 1e-12, "d {d}");
    }
    // Within the zone the one vertex is on both rims still, and stays.
    for d in [-5e-6, 5e-6] {
        let made = moved_both_ways(&b, &[side], d).unwrap();
        assert_eq!(class(&made), Class::Solid, "d {d}");
        assert_eq!(made.vertices().len(), b.vertices().len(), "d {d}");
        assert!(rel(vol(&made), 16.0 + boss(0.0) + boss(d)) < 1e-12, "d {d}");
    }
    assert!(moved_both_ways(&b, &[side], 0.01).is_err());
}

/// Two pins that touch and stand on nothing: parted they are two bodies, which a face move
/// does not make.
#[test]
fn touching_pins_alone_are_not_parted_into_two_bodies() {
    let [a, b] = [-0.07, 0.07].map(|y| cylinder(&up([1.5, y, -0.14]), 0.07, 0.14));
    let b = op(&a, &b, BooleanOp::Union).unwrap();
    assert!(is_a_touch(&moved_both_ways(&b, &[first_side(&b)], -0.01)));
}

/// The side of the pin about y -0.07.
fn first_side(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().origin().y < 0.0))
        .unwrap()
        .id()
}
