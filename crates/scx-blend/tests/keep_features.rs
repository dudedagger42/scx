// Written for solidcorex. Apache-2.0.
//! A boss or a cut standing in a round's band is kept (row `PT202`, the pin's
//! `keep_features.rs`, the SolidCraft fork's WR-703): the pin's
//! `fork_eb883ad_keep_features.rs` and `issue_2370_keep_features_band_clear_of_boss.rs`, on
//! their closed forms.
//!
//! A 40 x 30 x 20 block, its front top edge (y = 0, z = 20) rounded r 8, with a feature about
//! (20, 4) on the top: the round's band on the top runs y 0..8, so a footprint 2..6 lies in it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// How far a volume may lie from its closed form, relative: the pin's `CLOSED_FORM_REL`.
const CLOSED_FORM_REL: f64 = 1e-9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with z along `z`.
fn at(o: [f64; 3], z: [f64; 3]) -> Frame {
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = if z.x.abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&at(o, UP), size.map(mm), &doc).unwrap().body
}

fn cylinder(o: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&at(o, axis), mm(r), mm(h), &doc)
        .unwrap()
        .body
}

fn cone(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cone(&at(o, UP), [mm(r0), mm(r1)], mm(h), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
}

/// The 40 x 30 x 20 block.
fn the_block() -> Brep {
    block([0.0; 3], [40.0, 30.0, 20.0])
}

/// The edge whose middle is `q`, within 0.1.
fn pick(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() < 0.1
        })
        .expect("an edge there")
        .id()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut plain.cx(&doc))
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is a solid that checks clean.
fn sound(b: &Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// The front top edge of `body` rounded r: one sound solid, the same twice; its volume and
/// face count.
fn rounded(body: &Brep, r: f64) -> Result<(f64, usize), InsertError> {
    let e = pick(body, [20.0, 0.0, 20.0]);
    let out = round(body, vec![e], r)?.done.body;
    sound(&out);
    let again = round(body, vec![e], r).unwrap().done.body;
    assert_eq!(
        format!(
            "{:?}",
            again
                .faces()
                .map(scx_brep::Face::surface)
                .collect::<Vec<_>>()
        ),
        format!(
            "{:?}",
            out.faces().map(scx_brep::Face::surface).collect::<Vec<_>>()
        ),
        "not deterministic"
    );
    Ok((volume_of(&out), out.faces().count()))
}

fn assert_near_closed_form(v: f64, want: f64) {
    assert!(
        (v - want).abs() <= CLOSED_FORM_REL * want,
        "volume {v:.17}, closed form {want:.17}"
    );
}

fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// The block less its round r, with the cylinder boss's 20 pi on it or the hole's 20 pi out.
fn featured_rounded(boss: bool, r: f64) -> f64 {
    24000.0 - 40.0 * spandrel(r) + if boss { 20.0 * PI } else { -20.0 * PI }
}

/// The block less its round r 8, with no feature.
fn rounded_r8() -> f64 {
    24000.0 - 40.0 * spandrel(8.0)
}

/// The column between the top and the round r 8 under the footprint r 2 about (20, 4): the
/// round's surface is z = 12 + sqrt(64 - (8 - y)^2), so the column's depth at y is
/// 8 - sqrt(64 - (8 - y)^2); with y = 4 + 2 sin t the chord's width is 4 cos t. Simpson's rule
/// over t, 4000 spans (the pin's figure).
fn column_under_footprint() -> f64 {
    let f = |t: f64| {
        let y = 4.0 + 2.0 * fmath::sin(t);
        8.0 * fmath::cos(t) * fmath::cos(t) * (8.0 - (64.0 - (8.0 - y) * (8.0 - y)).sqrt())
    };
    simpson(f, -PI / 2.0, PI / 2.0, 4000)
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, spans: u32) -> f64 {
    let h = (b - a) / f64::from(spans);
    let inner: f64 = (1..spans)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The round r 8's surface over the prisms' footprint 2 <= y <= 6: with u = 8 - y,
/// `[u sqrt(64 - u^2) / 2 + 32 asin(u / 8)]` from 2 to 6, the area between z = 12 and the
/// round, less 4 x 12.
fn round_over_prism() -> f64 {
    let f = |u: f64| 0.5 * u * (64.0 - u * u).sqrt() + 32.0 * fmath::asin(u / 8.0);
    48.0 + f(6.0) - f(2.0)
}

fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// The cone pit's void left under the round r 8 (the pin's `cone_pit_void`): its slice at
/// height z (radius 1 + (z - 15) / 5.5 about y = 4) holds void only for
/// y <= 8 - sqrt(64 - (z - 12)^2), a circular segment, integrated over z, split where that
/// line enters and leaves the disc.
fn cone_pit_void() -> f64 {
    let radius = |z: f64| 1.0 + (z - 15.0) / 5.5;
    let front = |z: f64| 8.0 - (64.0 - (z - 12.0) * (z - 12.0)).max(0.0).sqrt();
    let segment = |z: f64| {
        let (r, d) = (radius(z), front(z) - 4.0);
        if d <= -r {
            PI * r * r
        } else if d >= r {
            0.0
        } else {
            r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
        }
    };
    let crossing = |g: &dyn Fn(f64) -> f64| {
        let (mut lo, mut hi) = (15.0, 20.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (g(mid) > 0.0) == (g(lo) > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let enters = crossing(&|z| front(z) - 4.0 + radius(z));
    let leaves = crossing(&|z| front(z) - 4.0 - radius(z));
    simpson(segment, 15.0, enters, 20000) + simpson(segment, enters, leaves, 20000)
}

fn with(feature: &Brep, how: BooleanOp) -> Brep {
    op(&the_block(), feature, how)
}

fn cylinder_boss() -> Brep {
    with(&cylinder([20.0, 4.0, 20.0], UP, 2.0, 5.0), BooleanOp::Union)
}

fn cylinder_hole() -> Brep {
    with(
        &cylinder([20.0, 4.0, 15.0], UP, 2.0, 6.0),
        BooleanOp::Subtract,
    )
}

#[test]
fn the_boss_in_the_band_is_kept() {
    let (v, n) = rounded(&cylinder_boss(), 8.0).unwrap();
    assert_near_closed_form(v, featured_rounded(true, 8.0) + column_under_footprint());
    assert_eq!(n, 9);
}

#[test]
fn the_hole_in_the_band_is_kept() {
    let (v, n) = rounded(&cylinder_hole(), 8.0).unwrap();
    assert_near_closed_form(v, featured_rounded(false, 8.0) + column_under_footprint());
    assert_eq!(n, 9);
}

#[test]
fn a_band_short_of_the_feature_leaves_it() {
    for (boss, body) in [(true, cylinder_boss()), (false, cylinder_hole())] {
        let (v, n) = rounded(&body, 1.9).unwrap();
        assert_near_closed_form(v, featured_rounded(boss, 1.9));
        assert_eq!(n, 9);
    }
}

#[test]
fn prisms_are_kept() {
    let under = round_over_prism();
    let boss = with(&block([18.0, 2.0, 20.0], [4.0, 4.0, 5.0]), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() + 4.0 * (25.0 * 4.0 - under));
    assert_eq!(n, 12);
    let pocket = with(
        &block([18.0, 2.0, 15.0], [4.0, 4.0, 6.0]),
        BooleanOp::Subtract,
    );
    let (v, n) = rounded(&pocket, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() - 4.0 * (under - 15.0 * 4.0));
    assert_eq!(n, 12);
}

#[test]
fn cones_are_kept() {
    let boss = with(&cone([20.0, 4.0, 20.0], 2.0, 1.0, 5.0), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    assert_near_closed_form(
        v,
        rounded_r8() + frustum(2.0, 1.0, 5.0) + column_under_footprint(),
    );
    // the pin has 11; here the column's wall is one cylinder face
    assert_eq!(n, 10);
    let pit = with(&cone([20.0, 4.0, 15.0], 1.0, 2.0, 5.5), BooleanOp::Subtract);
    let (v, n) = rounded(&pit, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() - cone_pit_void());
    assert_eq!(n, 9);
}

/// A boss leaning 19, 30 and 45 degrees: each kept, its footprint's column carried down to
/// the round. The pin keeps 19 and refuses 30 and 45, past its fillet's angular tolerance; a
/// cone narrowing away from the top lies inside its footprint's column at any lean, so the
/// closed form holds for each (a departure from the pin, docs/research/88).
#[test]
fn a_leaning_boss_is_kept_at_any_lean() {
    for h in [2.9, 1.732, 1.0] {
        let boss = with(&cone([20.0, 4.0, 20.0], 2.0, 1.0, h), BooleanOp::Union);
        let (v, n) = rounded(&boss, 8.0).unwrap();
        assert_near_closed_form(
            v,
            rounded_r8() + frustum(2.0, 1.0, h) + column_under_footprint(),
        );
        assert_eq!(n, 10, "lean of height {h}");
    }
}

/// A box boss astride the round's contact line (y 6..10, the band 0..8) is not kept by this
/// row: the pin refuses it; the blend as it was builds the round as if the boss were not there
/// and leaves the boss whole, standing over the round where the band takes the top (13 faces):
/// the block less its round plus the boss's 80.
#[test]
fn a_boss_astride_the_contact_line_stands_whole_over_the_round() {
    let boss = with(&block([18.0, 6.0, 20.0], [4.0, 4.0, 5.0]), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() + 80.0);
    assert_eq!(n, 13);
}

/// A pocket astride the contact line: the blend as it was builds the pin's figure (its cliff
/// overflow, 23371.292358869621, 12 faces).
#[test]
fn a_pocket_astride_the_contact_line_matches_the_pin() {
    let pocket = with(
        &block([18.0, 6.0, 15.0], [4.0, 4.0, 6.0]),
        BooleanOp::Subtract,
    );
    let (v, n) = rounded(&pocket, 8.0).unwrap();
    assert!((v - 23371.292358869621).abs() <= 1e-9 * v, "volume {v:.17}");
    assert_eq!(n, 12);
}

/// A pocket and a boss in one round's band, each as `prisms_are_kept` keeps it alone:
/// together they keep the same volumes (the pin's `walls_are_read_from_one_copy_per_body`).
#[test]
fn a_pocket_and_a_boss_in_one_band_are_kept() {
    let pocket = block([8.0, 2.0, 15.0], [4.0, 4.0, 6.0]);
    let b = op(&the_block(), &pocket, BooleanOp::Subtract);
    let boss = block([28.0, 2.0, 20.0], [4.0, 4.0, 5.0]);
    let b = op(&b, &boss, BooleanOp::Union);
    let (v, n) = rounded(&b, 8.0).unwrap();
    let under = round_over_prism();
    let want = rounded_r8() + 4.0 * (25.0 * 4.0 - under) - 4.0 * (under - 15.0 * 4.0);
    assert_near_closed_form(v, want);
    assert_eq!(n, 17);
}

/// A 20 x 10 cylinder, its top rim rounded r 1.5, with a boss on the top (the pin's
/// `rounded_rim_with_boss`): one sound solid of 6 faces, 8 edges, 5 vertices; its volume and
/// the round's take (the spandrel revolved about its centroid, Pappus).
fn rounded_rim_with_boss(boss: &Brep) -> (f64, f64) {
    let b = op(&cylinder([0.0; 3], UP, 20.0, 10.0), boss, BooleanOp::Union);
    let e = pick_on_rim(&b, 20.0, 10.0);
    let out = round(&b, vec![e], 1.5).unwrap().done.body;
    sound(&out);
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (6, 8, 5)
    );
    let r = 1.5;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    (volume_of(&out), 2.0 * PI * centroid * spandrel(r))
}

/// The circular edge of radius `r` about the z axis at height `z`.
fn pick_on_rim(b: &Brep, r: f64, z: f64) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            ((p.x * p.x + p.y * p.y).sqrt() - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
        })
        .expect("the rim")
        .id()
}

#[test]
fn a_leaning_boss_clear_of_a_rim_round_is_left_alone() {
    let (v, taken) = rounded_rim_with_boss(&cone([8.0, 0.0, 10.0], 3.0, 1.5, 4.0));
    let want = PI * 400.0 * 10.0 + frustum(3.0, 1.5, 4.0) - taken;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

#[test]
fn an_upright_boss_clear_of_a_rim_round_is_left_alone() {
    let (v, taken) = rounded_rim_with_boss(&cylinder([8.0, 0.0, 10.0], UP, 3.0, 4.0));
    let want = PI * 400.0 * 10.0 + PI * 9.0 * 4.0 - taken;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// A leaning boss standing partly on a rim round's band (the ring r 18.5 to 20; the boss's
/// base r 2 about (17, 0), out to 19): the pin refuses it (`RoundIntoMaterial`); the blend as
/// it was leaves the boss whole over the round, as the boss astride a straight round's
/// contact line. Never an open body: a sound solid of 7 faces, the cylinder less its round
/// plus the frustum.
#[test]
fn a_leaning_boss_on_a_rim_round_stands_whole_over_it() {
    let b = op(
        &cylinder([0.0; 3], UP, 20.0, 10.0),
        &cone([17.0, 0.0, 10.0], 2.0, 1.0, 4.0),
        BooleanOp::Union,
    );
    let e = pick_on_rim(&b, 20.0, 10.0);
    let out = round(&b, vec![e], 1.5).unwrap().done.body;
    sound(&out);
    assert_eq!(out.faces().count(), 7);
    let r = 1.5;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = PI * 400.0 * 10.0 + frustum(2.0, 1.0, 4.0) - 2.0 * PI * centroid * spandrel(r);
    let v = volume_of(&out);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// One round r 1 on two chains that share no face (pin #22144): the block's front top edge,
/// clear of a boss r 2 at (20, 15), and the bottom rim of a blind hole r 1.5 under that boss.
/// The boss is in neither band; the one round is the two closed forms.
fn assert_two_chains_on_their_closed_forms(boss: &Brep, boss_volume: f64) {
    let b = op(&the_block(), boss, BooleanOp::Union);
    let hole = cylinder([20.0, 15.0, -1.0], UP, 1.5, 7.0);
    let b = op(&b, &hole, BooleanOp::Subtract);
    let edges = vec![
        pick(&b, [20.0, 0.0, 20.0]),
        pick_on_rim_about(&b, [20.0, 15.0], 1.5, 0.0),
    ];
    let out = round(&b, edges, 1.0)
        .expect("two chains clear of each other and of the boss")
        .done
        .body;
    sound(&out);
    assert_eq!(out.faces().count(), 12);
    let (a, r) = (1.5, 1.0);
    let centroid = a + r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want =
        24000.0 + boss_volume - 13.5 * PI - 40.0 * spandrel(r) - 2.0 * PI * centroid * spandrel(r);
    let v = volume_of(&out);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// The circular edge of radius `r` about the vertical through `c` at height `z`.
fn pick_on_rim_about(b: &Brep, c: [f64; 2], r: f64, z: f64) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (fmath::hypot(p.x - c[0], p.y - c[1]) - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
        })
        .expect("the rim")
        .id()
}

#[test]
fn a_boss_beside_one_chain_is_not_reached_by_another_chain_s_round() {
    assert_two_chains_on_their_closed_forms(&cylinder([20.0, 15.0, 20.0], UP, 2.0, 5.0), 20.0 * PI);
}

#[test]
fn a_leaning_boss_beside_one_chain_is_not_reached_by_another_chain_s_round() {
    assert_two_chains_on_their_closed_forms(
        &cone([20.0, 15.0, 20.0], 2.0, 1.0, 1.0),
        frustum(2.0, 1.0, 1.0),
    );
}

/// A hole r 5 drilled across a cylinder r 20, 60 tall, at mid-height, one rim rounded r 2.
/// The other rim is an inner loop of the face the round rolls on, a cut whose wall the round
/// rolls on too: the body is a sound solid of 5 faces and the pin's volume (SolidCraft's
/// measured 72235.52478404697, to 1e-6).
#[test]
fn a_cut_whose_wall_the_round_rolls_on_is_left_alone() {
    let body = cylinder([0.0; 3], UP, 20.0, 60.0);
    let drill = cylinder([0.0, -25.0, 30.0], [0.0, 1.0, 0.0], 5.0, 50.0);
    let b = op(&body, &drill, BooleanOp::Subtract);
    let e = b
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            p.y > 0.0 && (fmath::hypot(p.x, p.z - 30.0) - 5.0).abs() < 1e-6
        })
        .expect("the near rim")
        .id();
    let out = round(&b, vec![e], 2.0).unwrap().done.body;
    sound(&out);
    let v = volume_of(&out);
    let want = 72235.52478404697;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    assert_eq!(out.faces().count(), 5);
}

/// #2370: a 30 x 20 x 8 block with a boss r 6 about (10, 10) standing to z 20, its front top
/// edge rounded r 3: the band runs y 0..3, the boss's footprint y 4..16. With and without a
/// through hole r 2.5 about (20, 10). One sound solid of the closed form's volume.
#[test]
fn a_band_clear_of_a_boss_leaves_it() {
    for hole in [false, true] {
        let b = op(
            &block([0.0; 3], [30.0, 20.0, 8.0]),
            &cylinder([10.0, 10.0, 0.0], UP, 6.0, 20.0),
            BooleanOp::Union,
        );
        let b = if hole {
            op(
                &b,
                &cylinder([20.0, 10.0, -1.0], UP, 2.5, 10.0),
                BooleanOp::Subtract,
            )
        } else {
            b
        };
        let e = pick(&b, [15.0, 0.0, 8.0]);
        let out = round(&b, vec![e], 3.0).unwrap().done.body;
        sound(&out);
        let bore = if hole { PI * 6.25 * 8.0 } else { 0.0 };
        let want = 4800.0 - spandrel(3.0) * 30.0 + PI * 36.0 * 12.0 - bore;
        let v = volume_of(&out);
        assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
    }
}

/// A 20 x 10 cylinder, its top rim rounded r 3, with a feature on the top inside the ring
/// r 17..20 the round takes (PF1076, a rim round; the pin keeps a hole there but loses its
/// void, `bug:kept-hole-in-rim-band-loses-void`, and refuses a boss as `RoundNotSewn`): one
/// sound solid, the same twice; its volume and face count.
fn rim_rounded_with(feature: &Brep, how: BooleanOp) -> (f64, usize) {
    let b = op(&cylinder([0.0; 3], UP, 20.0, 10.0), feature, how);
    let e = pick_on_rim(&b, 20.0, 10.0);
    let out = round(&b, vec![e], 3.0).unwrap().done.body;
    sound(&out);
    let again = round(&b, vec![e], 3.0).unwrap().done.body;
    assert_eq!(volume_of(&again), volume_of(&out));
    (volume_of(&out), out.faces().count())
}

/// The cylinder less its rim round r 3: the spandrel revolved about its centroid (Pappus).
fn rim_rounded_r3() -> f64 {
    let r = 3.0;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    PI * 400.0 * 10.0 - 2.0 * PI * centroid * spandrel(r)
}

/// The depth of the rim round r 3 below the top at distance `rho` from the axis: the round's
/// surface is z = 7 + sqrt(9 - (rho - 17)^2).
fn rim_depth(rho: f64) -> f64 {
    3.0 - (9.0 - (rho - 17.0) * (rho - 17.0)).sqrt()
}

/// The column between the top and the rim round under the disc r 0.5 about (18.5, 0), in the
/// disc's polar coordinates, Simpson's rule 400 x 400 spans.
fn rim_column_under_disc() -> f64 {
    simpson(
        |s| {
            s * simpson(
                |t| {
                    let (x, y) = (18.5 + s * fmath::cos(t), s * fmath::sin(t));
                    rim_depth((x * x + y * y).sqrt())
                },
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.5,
        400,
    )
}

/// The same column under the square 18..19 x -0.5..0.5.
fn rim_column_under_square() -> f64 {
    simpson(
        |x| simpson(|y| rim_depth((x * x + y * y).sqrt()), -0.5, 0.5, 400),
        18.0,
        19.0,
        400,
    )
}

#[test]
fn a_hole_in_a_rim_round_s_band_is_kept() {
    let hole = cylinder([18.5, 0.0, 8.0], UP, 0.5, 3.0);
    let (v, faces) = rim_rounded_with(&hole, BooleanOp::Subtract);
    println!("rim hole: volume {v:.17}, faces {faces}");
    // the hole 2 deep less the column the round takes over it
    assert_near_closed_form(
        v,
        rim_rounded_r3() - (PI * 0.25 * 2.0 - rim_column_under_disc()),
    );
    assert_eq!(faces, 6);
}

#[test]
fn bosses_in_a_rim_round_s_band_are_kept() {
    let boss = cylinder([18.5, 0.0, 10.0], UP, 0.5, 2.0);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(
        v,
        rim_rounded_r3() + PI * 0.25 * 2.0 + rim_column_under_disc(),
    );
    assert_eq!(faces, 6);
    let boss = cone([18.5, 0.0, 10.0], 0.5, 0.25, 2.0);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim cone boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(
        v,
        rim_rounded_r3() + frustum(0.5, 0.25, 2.0) + rim_column_under_disc(),
    );
    assert_eq!(faces, 7);
    let boss = block([18.0, -0.5, 10.0], [1.0, 1.0, 2.0]);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim box boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(v, rim_rounded_r3() + 2.0 + rim_column_under_square());
    assert_eq!(faces, 9);
}

/// The 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half, the concave edge at its
/// foot (y = 10, z = 20) rounded r 3 with a feature on the top inside the strip y 10..13 the
/// round fills (PF1076, a concave edge): its volume and face count, or the refusal.
fn step_rounded_with(feature: &Brep, how: BooleanOp) -> Result<(f64, usize), InsertError> {
    let step = op(
        &the_block(),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let b = op(&step, feature, how);
    let e = pick(&b, [20.0, 10.0, 20.0]);
    let out = round(&b, vec![e], 3.0)?.done.body;
    sound(&out);
    let again = round(&b, vec![e], 3.0).unwrap().done.body;
    assert_eq!(volume_of(&again), volume_of(&out));
    Ok((volume_of(&out), out.faces().count()))
}

/// The concave round r 3's material over the disc r 0.5 about (20, 12): the round's surface
/// is z = 23 - sqrt(9 - (13 - y)^2), in the disc's polar coordinates, Simpson's rule.
fn fill_over_disc() -> f64 {
    simpson(
        |s| {
            s * simpson(
                |t| {
                    let u = 13.0 - (12.0 + s * fmath::sin(t));
                    3.0 - (9.0 - u * u).sqrt()
                },
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.5,
        400,
    )
}

/// A boss in a concave round's band stands through the round: the step, the round's fill and
/// the boss above it. The pin's figure is the step and its fill alone (the boss is lost; a
/// concave round only adds material; `bug:concave-band-boss-lost`).
#[test]
fn a_boss_in_a_concave_round_s_band_stands_through_it() {
    let boss = cylinder([20.0, 12.0, 20.0], UP, 0.5, 2.0);
    let (v, faces) = step_rounded_with(&boss, BooleanOp::Union).unwrap();
    println!("concave boss: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) + PI * 0.25 * 2.0 - fill_over_disc();
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
}

/// A hole under a concave round's fill has no one answer (closed in as a cavity, or filled as
/// the pin fills it): the blend as it was refuses its footprint.
#[test]
fn a_hole_in_a_concave_round_s_band_is_refused() {
    let hole = cylinder([20.0, 12.0, 18.0], UP, 0.5, 3.0);
    let refused = step_rounded_with(&hole, BooleanOp::Subtract).unwrap_err();
    assert!(
        matches!(refused, InsertError::Consumed { .. }),
        "{refused:?}"
    );
}

/// A boss the concave round's fill covers in part (its top under the fill near the wall) has
/// no one answer (the ball rolled over it, or the boss standing through): refused.
#[test]
fn a_boss_the_concave_fill_covers_in_part_is_refused() {
    let boss = cylinder([20.0, 10.8, 20.0], UP, 0.5, 2.0);
    let refused = step_rounded_with(&boss, BooleanOp::Union).unwrap_err();
    assert!(
        matches!(refused, InsertError::Consumed { .. }),
        "{refused:?}"
    );
}
