// Written for solidcorex. Apache-2.0.
//! A round on a sphere's flat rim with a notch at the sphere's seam (the pin's case
//! `19679-fillet-sphere-rim-notched-at-its-seam-r0-22`, PR #23810, row `PF39`).
//!
//! A sphere of radius 2 is cut flat at `z = 1.2` (a cap of radius 1.6), and a notch of
//! radius 0.19 about `(1.5887296, 0.1895736)` is cut down from the cap to `z = -0.4`. The
//! notch takes the seam: the rim is two arcs from `(-1.6, 0)` to the notch's ends, one of
//! them 0.00009 past the seam. The rim rounded with radius 0.22 has the pin's analytic
//! volume 29.8314709 (its case file gives the quadratures), within its 1e-4. scx turns the
//! sphere's seam off the notch's wall onto the rim's far side before the blend
//! (`seam_pieces::off_near_ends`), where the pin wraps its section's parameter across it.
//! The rim here is one arc between the notch's ends (the pin's has a vertex at `(-1.6, 0)`
//! as well). Each built body passes the check as a solid and repeats bit for bit.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

fn prism(region: &Region, from: f64, to: f64) -> Brep {
    let doc = Document::default();
    extrude(
        region,
        &Frame::WORLD,
        Span::new(mm(from), mm(to)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The sphere cut flat at `z = 1.2`, then notched at its seam.
fn notched(turn: f64) -> Brep {
    let doc = Document::default();
    let ball = sphere(&Frame::WORLD, mm(2.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let square = Region::new(
        vec![
            Segment::line(pt(-3.0, -3.0), pt(3.0, -3.0)),
            Segment::line(pt(3.0, -3.0), pt(3.0, 3.0)),
            Segment::line(pt(3.0, 3.0), pt(-3.0, 3.0)),
            Segment::line(pt(-3.0, 3.0), pt(-3.0, -3.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let capped = subtract(&ball, &prism(&square, 1.2, 3.2));
    let disc = Region::new(
        vec![Segment::circle(
            {
                let (x, y) = (1.588_729_631_161_595, 0.189_573_624_402_610_83);
                let (s, c) = scx_num::fmath::sin_cos(turn);
                pt(c * x - s * y, s * x + c * y)
            },
            0.19,
            Sense::Forward,
        )],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    subtract(&capped, &prism(&disc, -0.4, 1.2))
}

fn vol(b: &Brep) -> f64 {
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

#[test]
fn a_round_on_a_sphere_rim_notched_at_its_seam_builds() {
    rounded(0.0);
}

/// The notch turned about the axis away from the seam: at 2 turns of a radian the notch's
/// wall has its own seam within the round's reach of the rim's end, and is turned off it
/// the same way.
#[test]
fn a_round_on_a_sphere_rim_notched_anywhere_builds() {
    for turn in [0.5, 1.0, 2.0, 3.0, -1.0] {
        rounded(turn);
    }
}

fn rounded(turn: f64) {
    let body = notched(turn);
    // the rim: the cap's edges on the circle of radius 1.6, not the notch's
    let rim: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - 1.2).abs() < 1e-9 && (scx_num::fmath::hypot(p.x, p.y) - 1.6).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    // one arc between the notch's ends (the pin splits it in two at (-1.6, 0))
    assert!(!rim.is_empty());
    let asks = [BlendAsk {
        edges: rim,
        size: Size::Radius(mm(0.22)),
        section: Section::Circle,
    }];
    let run = || {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&body, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let (a, b) = (run(), run());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    let v = vol(&a);
    assert!((v - 29.831_470_9).abs() <= 1e-4, "turn {turn}: {v}");
}
