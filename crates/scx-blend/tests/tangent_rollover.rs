// Written for solidcorex. Apache-2.0.
//! The whole-length tangent roll-over (row `BL25`'s truth): a round whose ball is wider than
//! the strip beside it, where the strip's far edge runs on smoothly into a rounded rim, rolls
//! over onto the rim's cylinder. The round is then the one between the kept face and that
//! cylinder; the strip is consumed. Each case is a prism along `z`, `L` long, so the volume
//! is `L` times the section's area, and the section's change is the region between the old
//! corner, the strip, the rim's arc to the contact and the ball's arc, by Green's theorem
//! on its boundary (lines and circular arcs, all in closed form). Each result passes the
//! check as a solid and its contract. A convex round larger than the rim it would roll
//! inside is not rolled over, since the rim's offset by the ball folds (row `PF80`'s route,
//! the pin's fold proof), and is refused as asked ([`RollWhy::Folds`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Overflow, RollWhy, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::seam::{Gap, SeamRoom, seam_frame, turn_seam};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const L: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(L)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `(x, y, L/2)` at its middle.
fn edge_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    let q = Point3::new(x, y, L / 2.0);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// `½∮(x dy - y dx)` along the segment `a b`.
fn line(a: (f64, f64), b: (f64, f64)) -> f64 {
    0.5 * (a.0 * b.1 - b.0 * a.1)
}

/// `½∮(x dy - y dx)` along the arc of the circle about `c` of radius `r` from angle `t0`
/// to `t1` (either way).
fn arc(c: (f64, f64), r: f64, t0: f64, t1: f64) -> f64 {
    0.5 * (r * r * (t1 - t0) + c.0 * r * (fmath::sin(t1) - fmath::sin(t0))
        - c.1 * r * (fmath::cos(t1) - fmath::cos(t0)))
}

/// The section a round `r` of the corner at the origin changes, after the rim round `r1`
/// of the strip `0 <= x <= a + r1` along `y = 0`: the corner `P`, the strip to `Q = (a,0)`,
/// the rim's arc about `(a, -r1)` to the contact `T`, the ball's arc to its foot `W` on
/// `x = 0`, and back. `outside`: the ball outside the rim (a concave round, the wall
/// `x = 0` above the strip); else inside it (a convex round, the side `x = 0` below).
fn changed(a: f64, r1: f64, r: f64, outside: bool) -> f64 {
    let rim = (a, -r1);
    // the ball's centre is `r` from x = 0 and `r1 ± r` from the rim's axis
    let reach: f64 = if outside { r1 + r } else { r1 - r };
    let cy = rim.1 + (reach * reach - (r - a) * (r - a)).sqrt();
    let ball = (r, cy);
    let tt = fmath::atan2(cy - rim.1, r - a);
    // the ball's arc from T: outside, T is opposite the rim's direction from the ball
    let from = if outside { tt - PI } else { tt };
    let w = (0.0, cy);
    let total = line((0.0, 0.0), (a, 0.0))
        + arc(rim, r1, PI / 2.0, tt)
        + arc(ball, r, from, if outside { -PI } else { PI })
        + line(w, (0.0, 0.0));
    total.abs()
}

/// The L step `w` wide below a wall at `x = 0`, its rim at `(w, 0)` rounded `r1`, then the
/// wall's foot rounded `r`.
fn step(w: f64, r1: f64, r: f64) -> (Result<Blended, InsertError>, Brep, f64) {
    let body = prism(&[
        [-10.0, -5.0],
        [w, -5.0],
        [w, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ]);
    let base = L * ((10.0 + w) * 5.0 + 100.0);
    let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
    let after_rim = base - L * r1 * r1 * (1.0 - PI / 4.0);
    close(vol(&rim), after_rim);
    let got = run(&rim, edge_at(&rim, 0.0, 0.0), r);
    (got, rim, after_rim)
}

/// The block `w` wide and 10 deep below `y = 0`, its rim at `(w, 0)` rounded `r1`, then the
/// edge at the origin rounded `r`.
fn block(w: f64, r1: f64, r: f64) -> (Result<Blended, InsertError>, Brep, f64) {
    let body = prism(&[[0.0, -10.0], [w, -10.0], [w, 0.0], [0.0, 0.0]]);
    let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
    let after_rim = L * (10.0 * w - r1 * r1 * (1.0 - PI / 4.0));
    close(vol(&rim), after_rim);
    let got = run(&rim, edge_at(&rim, 0.0, 0.0), r);
    (got, rim, after_rim)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

#[test]
fn a_concave_round_past_a_rounded_rim_rolls_onto_the_rim() {
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.5),
        (3.0, 2.0, 3.0),
        (2.0, 1.0, 2.0),
    ] {
        let (got, rim, before) = step(w, r1, r);
        let got = got.unwrap_or_else(|e| panic!("{w} {r1} {r}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before + L * changed(w - r1, r1, r, true),
        );
        // the strip is consumed: one face fewer, the round in its place
        assert_eq!(got.done.body.faces().count(), rim.faces().count());
    }
}

#[test]
fn a_convex_round_past_a_rounded_rim_rolls_inside_the_rim() {
    for (w, r1, r) in [(3.0, 2.0, 1.1), (3.0, 2.0, 1.4), (4.0, 3.0, 1.8)] {
        let (got, rim, before) = block(w, r1, r);
        let got = got.unwrap_or_else(|e| panic!("{w} {r1} {r}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before - L * changed(w - r1, r1, r, false),
        );
        assert_eq!(got.done.body.faces().count(), rim.faces().count());
    }
}

#[test]
fn a_round_within_its_strip_is_not_rolled_over() {
    // the control: the strip is wider than the ball reaches, so it stays a plain round
    let (got, _, before) = block(3.0, 2.0, 0.8);
    let got = got.unwrap();
    sound(&got.done.body);
    close(
        vol(&got.done.body),
        before - L * 0.8 * 0.8 * (1.0 - PI / 4.0),
    );
}

#[test]
fn a_convex_round_larger_than_the_rim_beyond_is_refused_by_name() {
    // the rim's offset by the ball folds, so the strip is not rolled over (the pin's
    // `offset_folds` and `carried`) and the ball, off the strip, is refused as asked
    for (w, r1, r) in [(3.0, 1.0, 2.5), (3.0, 2.0, 2.4)] {
        let (got, _, _) = block(w, r1, r);
        let err = got.unwrap_err();
        let InsertError::Unrolled { overflow, why } = &err else {
            panic!("{err:?}");
        };
        assert!(matches!(**overflow, Overflow::Off { .. }), "{err:?}");
        assert!(matches!(why, RollWhy::Folds { .. }), "{err:?}");
        assert_eq!(err.kind(), ErrorKind::Refused);
    }
}

/// `body` with the rim cylinder's seam turned by `by` turns (row `SE1c`): the same point
/// set, the parameterisation moved, so the seam may lie anywhere on the rim's arc or off it.
fn seam_turned(body: &Brep, by: f64) -> Brep {
    let doc = Document::default();
    let rim = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut draft = body.edit();
    let room = SeamRoom::Turn {
        by,
        gap: Gap::WHOLE,
    };
    turn_seam(&mut draft, rim, &room, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

#[test]
fn the_roll_over_holds_wherever_the_rim_s_seam_lies() {
    // row `SE1c`: no seam step is needed here. The direct draft re-ends the rim's arcs inside
    // their own interval, so every placement of the seam, between the far edge and the
    // contact included, gives the same body (the pin's seam turn, #19505, is its corner
    // Roll-over's, not this roll's)
    let mut between = [0_usize; 2];
    for k in 0..64 {
        let by = f64::from(k) / 64.0;
        for (w, r1, r, outside) in [(3.0, 2.0, 1.5, true), (3.0, 2.0, 1.4, false)] {
            let body = if outside {
                prism(&[
                    [-10.0, -5.0],
                    [w, -5.0],
                    [w, 0.0],
                    [0.0, 0.0],
                    [0.0, 10.0],
                    [-10.0, 10.0],
                ])
            } else {
                prism(&[[0.0, -10.0], [w, -10.0], [w, 0.0], [0.0, 0.0]])
            };
            let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
            let rim = if k == 0 { rim } else { seam_turned(&rim, by) };
            between[usize::from(outside)] +=
                usize::from(seam_in_the_roll(&rim, w - r1, r1, r, outside));
            let before = vol(&rim);
            let got = run(&rim, edge_at(&rim, 0.0, 0.0), r)
                .unwrap_or_else(|e| panic!("turn {by} {outside}: {e:?}"));
            sound(&got.done.body);
            let d = L * changed(w - r1, r1, r, outside);
            close(
                vol(&got.done.body),
                if outside { before + d } else { before - d },
            );
            assert_eq!(got.done.body.faces().count(), rim.faces().count());
        }
    }
    // on both sides, the seam lay inside the rim's arc the roll consumes in some placements
    assert!(between.iter().all(|n| *n >= 1), "{between:?}");
}

/// Whether the rim cylinder's seam (its frame's `x`) points into the arc the roll consumes,
/// from the far edge `Q = (a, 0)` to the contact, about the rim's axis `(a, -r1)`.
fn seam_in_the_roll(body: &Brep, a: f64, r1: f64, r: f64, outside: bool) -> bool {
    let f = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap();
    let x = seam_frame(f.surface(), f.id()).unwrap().x();
    let seam = fmath::atan2(x.y, x.x);
    let reach: f64 = if outside { r1 + r } else { r1 - r };
    let cy = -r1 + (reach * reach - (r - a) * (r - a)).sqrt();
    let tt = fmath::atan2(cy + r1, r - a);
    seam > tt.min(PI / 2.0) && seam < tt.max(PI / 2.0)
}

/// The section area a chamfer at equal distances `d` at the wall's foot adds (the pin's
/// `chamfer_added_area`, #3465): the strip flat for `a`, then the rim's round of radius `r1`
/// about `(a, -r1)`. Within the flat it is the triangle `d^2 / 2`. Past it the chamfer runs on
/// onto the round as a round rolls: its feet are those of the point `P = (d, c)` a distance `d`
/// from the wall and `r1 + d` from the round's axis, `(d - a)^2 + (c + r1)^2 = (r1 + d)^2`, so
/// it runs from `(0, c)` on the wall to `F = centre + r1 (P - centre) / (r1 + d)` on the
/// round. The region under it is the polygon `(0, 0), (0, c), F, (a, 0)` less the round's
/// segment between `F` and `(a, 0)`.
fn chamfer_added(a: f64, r1: f64, d: f64) -> f64 {
    if d <= a {
        return 0.5 * d * d;
    }
    let c = ((r1 + d) * (r1 + d) - (d - a) * (d - a)).sqrt() - r1;
    let s = r1 / (r1 + d);
    let (fx, fy) = (a + s * (d - a), -r1 + s * (c + r1));
    // the shoelace over (0, 0), (0, c), F, (a, 0)
    let polygon = 0.5 * (fx * c + a * fy);
    let angle = fmath::atan2(fx - a, fy + r1);
    polygon - 0.5 * r1 * r1 * (angle - fmath::sin(angle))
}

/// [`chamfer_added`] against a fine polygon of the same boundary: the wall, the flat, the
/// rim's round from its top to the chamfer's foot, and the chamfer back to the wall.
#[test]
fn the_chamfer_area_oracle_agrees_with_a_polygon() {
    for (a, r1, d) in [
        (1.0_f64, 2.0_f64, 1.5_f64),
        (1.0, 2.0, 2.0),
        (1.0, 2.0, 3.0),
        (0.5, 1.0, 2.0),
    ] {
        let c = ((r1 + d) * (r1 + d) - (d - a) * (d - a)).sqrt() - r1;
        let s = r1 / (r1 + d);
        let end = fmath::atan2(s * (c + r1), s * (d - a));
        let mut pts = vec![(0.0, c), (0.0, 0.0), (a, 0.0)];
        let n = 20_000;
        for i in 1..=n {
            let t = PI / 2.0 + (end - PI / 2.0) * f64::from(i) / f64::from(n);
            pts.push((a + r1 * fmath::cos(t), -r1 + r1 * fmath::sin(t)));
        }
        let mut twice = 0.0;
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            twice += p.0 * q.1 - q.0 * p.1;
        }
        let polygon = 0.5 * f64::abs(twice);
        let closed = chamfer_added(a, r1, d);
        assert!(
            (polygon - closed).abs() < 1e-6,
            "{a} {r1} {d}: {polygon} vs {closed}"
        );
    }
}

/// The pin's `a_chamfer_past_the_flat_rolls_onto_the_rim_s_round` (#3465, row `PF80`'s
/// chamfer): a chamfer at the wall's foot past the flat rolls on onto the rim's round, as a
/// round does ([`a_concave_round_past_a_rounded_rim_rolls_onto_the_rim`]): its floor's
/// contact line carries on across the smooth edge where the flat runs into the round. Built
/// sound, its volume the closed form, within the flat (`0.8`) and past it.
#[test]
fn a_chamfer_past_the_flat_rolls_onto_the_rim_s_round() {
    let (w, r1) = (3.0, 2.0);
    for d in [0.8, 1.5, 2.0, 3.0] {
        let (_, rim, before) = step(w, r1, 1.0);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(&rim, 0.0, 0.0)],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        let got = blend(&rim, &asks, &mut cx).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before + L * chamfer_added(w - r1, r1, d),
        );
    }
}
