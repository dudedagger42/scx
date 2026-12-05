// Written for solidcorex. Apache-2.0.
//! Features about one zone (the document's resolution, 1e-5 mm) apart, swept over the gap at
//! and beside half a zone, one and two, each body turned in space and the operands taken both
//! ways round (PF740; research 88 "PF740 as built").
//!
//! Each row must give a body that meets the whole contract (`scx_check::contract`) and has
//! either the closed-form volume or, at most one zone apart, a volume no further from it than
//! the gap over the area the two features share. The rows still open are named where they are.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const ZONE: f64 = 1e-5;

/// The gaps, in zones: at and beside 0.5, 1 and 2.
fn zones() -> Vec<f64> {
    [0.5, 1.0, 2.0]
        .into_iter()
        .flat_map(|k| {
            [
                0.0, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2,
            ]
            .into_iter()
            .flat_map(move |e| [k - e, k + e])
        })
        .collect()
}

/// Where a case stands: the axes of its own frame, and its origin.
struct Turn {
    origin: Vec3,
    axes: [Vec3; 3],
}

impl Turn {
    /// As it is written, and turned about a skew axis and moved.
    fn all() -> [Self; 2] {
        let z = Vec3::new(0.36, -0.48, 0.8);
        let x = Vec3::new(0.8, 0.6, 0.0);
        [
            Self {
                origin: Vec3::new(0.0, 0.0, 0.0),
                axes: [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                ],
            },
            Self {
                origin: Vec3::new(3.0, -7.0, 2.0),
                axes: [x, z.cross(x), z],
            },
        ]
    }

    fn at(&self, o: [f64; 3]) -> Frame {
        let [x, y, z] = self.axes;
        let p = self.origin + x * o[0] + y * o[1] + z * o[2];
        Frame::new(Point3::new(p.x, p.y, p.z), z, x).unwrap()
    }

    fn block(&self, o: [f64; 3], size: [f64; 3]) -> Brep {
        let doc = scx_brep::Document::default();
        block(&self.at(o), size.map(Length::from_mm), &doc)
            .unwrap()
            .body
    }

    fn cylinder(&self, o: [f64; 3], r: f64, h: f64) -> Brep {
        let doc = scx_brep::Document::default();
        cylinder(&self.at(o), Length::from_mm(r), Length::from_mm(h), &doc)
            .unwrap()
            .body
    }
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = scx_brep::Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The union, `swap` taking `b` first.
fn union(a: &Brep, b: &Brep, swap: bool) -> Result<Brep, String> {
    let (a, b) = if swap { (b, a) } else { (a, b) };
    run(a, b, BooleanOp::Union)
}

/// What is wrong with `made`, its volume to be `want`, or within `slack` of it.
fn fault(made: &Result<Brep, String>, want: f64, slack: f64) -> Option<String> {
    let body = match made {
        Ok(b) => b,
        Err(e) => return Some(e.clone()),
    };
    let doc = scx_brep::Document::default();
    if let Err(e) = scx_check::contract(body, &mut PlainCx::new().cx(&doc), Contacts::Radial) {
        return Some(format!("{e:?}"));
    }
    let v = scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let off = (v - want).abs();
    (off > 1e-12 * want + slack).then(|| format!("{v} against {want}, off {off:e}"))
}

/// The area two circles of radius `r`, `c` apart, share.
fn lens(r: f64, c: f64) -> f64 {
    if c >= 2.0 * r {
        return 0.0;
    }
    // By the half angle's sine: its cosine is 1 to the last bits here.
    let s = ((2.0 * r - c) * (2.0 * r + c)).sqrt() / (2.0 * r);
    let a = s.asin();
    // a - sin a cos a, by its series where the two agree.
    let rest = if a < 0.05 {
        let a2 = a * a;
        a * a2 * (2.0 / 3.0 - a2 * (2.0 / 15.0 - a2 * 4.0 / 315.0))
    } else {
        a - s * a.cos()
    };
    2.0 * r * r * rest
}

/// PF740: two pins under a plate, their walls overlapping by the gap or standing clear by it.
/// Their rims lie in one plane, within a zone of each other for a few degrees about the
/// nearest place and 0.14 apart beyond it: what the uv window cuts off past the crossing is on
/// the other rim by the bound over that piece, not over the circles
/// (`faceface::circle_on_arc`).
#[test]
fn two_pins_a_zone_apart_join_a_plate() {
    let (mut fails, mut open) = (Vec::new(), 0);
    let r = 0.07;
    for (k, turn) in Turn::all().iter().enumerate() {
        let plate = turn.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        for z in zones() {
            for d in [z * ZONE, -z * ZONE] {
                // The pins' axes `2 r - d` apart.
                let y = r - 0.5 * d;
                let pin = |y: f64| turn.cylinder([1.5, y, -2.0 * r], r, 2.0 * r);
                let shared = 2.0 * r * lens(r, 2.0 * y);
                let want = 16.0 + 4.0 * PI * r * r * r - shared;
                // Walls that meet in a zone keep what they share in both pins.
                let slack = if z < 1.0 + 1e-3 { shared } else { 0.0 };
                for swap in [false, true] {
                    let made = union(&plate, &pin(-y), swap).and_then(|b| union(&b, &pin(y), swap));
                    // Open (PF605): the overlap a few units in its last places off a zone, in
                    // the turned pins one way round. One gap is measured several ways, each
                    // rounded its own way, and they disagree on which side of the zone it is.
                    // The loops' writer reads an edge off a face past the zone, and its
                    // certified distance straddles the zone: unproven, not a defect (PF1022).
                    let at_zone = k == 1 && !swap && d > 0.0 && (z - 1.0).abs() < 2e-11;
                    if at_zone
                        && made
                            .as_ref()
                            .is_err_and(|e| e.starts_with("Unsupported(Pcurve"))
                    {
                        open += 1;
                        continue;
                    }
                    if let Some(f) = fault(&made, want, slack) {
                        fails.push(format!("turn {k}, overlap {d:e}, swap {swap}: {f}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
    assert_eq!(open, 6, "the open rows");
}

/// PF605, PF740: two bosses side by side on a block, one higher by the gap. Up to one zone
/// their tops join, and the joined top's edges up to a zone off its plane have no exact
/// pcurve; its straight runs still lose the vertices the two bosses met at, as they do where
/// every edge is on the plane. Over one zone both tops stay, with a riser.
///
/// The solid is measured unturned only: how much leaks from a joined top's volume depends on
/// the turn (PF783).
#[test]
fn a_step_by_about_the_zone_keeps_no_vertex_inside_a_straight_run() {
    let (mut fails, mut open, mut unproven, mut stray) = (Vec::new(), 0, 0, 0);
    for (k, turn) in Turn::all().iter().enumerate() {
        let slab = turn.block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
        let low = turn.block([-1.0, 0.0, 10.0], [2.0, 2.0, 2.0]);
        for z in zones() {
            let s = z * ZONE;
            let high = turn.block([-1.0, -2.0, 10.0], [2.0, 2.0, 2.0 + s]);
            for (order, first, then) in [("high first", &high, &low), ("low first", &low, &high)] {
                for swap in [false, true] {
                    let made = union(&slab, first, swap).and_then(|b| union(&b, then, swap));
                    let case = format!("turn {k}, step {z} zones, {order}, swap {swap}");
                    // Open (PF605): the step within 1e-9 of one zone, in the turned frame. The pin
                    // builds the one it was asked, exactly one, with both tops.
                    let at_zone = k == 1 && (z - 1.0).abs() < 1e-9;
                    if at_zone && made.as_ref().is_err_and(|e| e.starts_with("Defect(Trace")) {
                        open += 1;
                        continue;
                    }
                    // A step 1e-10 under one zone: since PF990 the two tops' front edges run
                    // along each other, and in two of the four orders one top's plane takes
                    // the other's edge, its certified distance straddling the zone: unproven,
                    // not a defect (PF1022).
                    if at_zone
                        && made
                            .as_ref()
                            .is_err_and(|e| e.starts_with("Unsupported(Pcurve"))
                    {
                        unproven += 1;
                        continue;
                    }
                    let slack = match (k, z < 1.0 + 1e-9) {
                        (_, false) => 0.0,
                        (0, true) => 4.0 * s,
                        (_, true) => f64::INFINITY,
                    };
                    if let Some(f) = fault(&made, 4016.0 + 4.0 * s, slack) {
                        fails.push(format!("{case}: {f}"));
                        continue;
                    }
                    let Ok(b) = made else { continue };
                    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
                    let (joined, apart) = ([11, 24, 16], [13, 30, 20]);
                    // Nearer one zone than the heights' rounding, either is right.
                    let ok = match z {
                        z if (z - 1.0).abs() < 1e-9 => got == joined || got == apart,
                        z if z < 1.0 => got == joined,
                        _ => got == apart,
                    };
                    if !ok && at_zone && got == [12, 27, 18] {
                        // Open (PF605) too: one top joined in part, one vertex left on its run.
                        stray += 1;
                    } else if !ok {
                        fails.push(format!("{case}: {got:?}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
    assert_eq!(open, 24, "the open rows");
    assert_eq!(unproven, 2, "the rows at the tie whose pcurve is unproven");
    assert_eq!(stray, 2, "the rows at the tie with a vertex left");
}
