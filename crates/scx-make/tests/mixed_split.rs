// Written for solidcorex. Apache-2.0.
//! A sheet partly lying on a face of the body it cuts (PF1071, the boolean's reading of
//! `Intersection::Mixed`): the ruled sheet over a polyline swept along z, whose first
//! stretch lies on the block's face `x = 0` and whose last crosses it, splits off the
//! prism between the polyline and that face. The face pair is one answer with both a
//! coincident piece and a crossing line (the pin's `plane_patch`); the pocket's volume is
//! its triangle's area times the height.
//!
//! Ignored for now (PF1075): the face pair is read, but the sheet's section with the
//! block's bottom face, the polyline at `z = 0`, runs along that face's edge `x = 0` over the
//! coincident stretch, and the bottom face's imprint stops there (`Defect(Trace)`, named
//! `Unsupported(Nurbs)` at that face). The same sheet moved off the face (`x = 0.5` for the
//! stretch) splits as its closed form (probed: 128.714 against 901/7).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{Tool, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_curve::Curve;
use scx_make::{Join, RuledSide, block, ruled};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};

/// The polyline through `pts` (degree 1, a knot at each vertex) at height `z`.
fn polyline(pts: &[[f64; 2]], z: f64) -> RuledSide {
    let n = pts.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let ctrl: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], z]).collect();
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), ctrl, None).unwrap();
    let d = c.domain();
    RuledSide::new(
        Curve::Nurbs(Arc::new(c)),
        Extent1d::new(d.min(), d.max()).unwrap(),
    )
}

/// A region's volume: the midpoints of its shells' enclosures, each at most `1e-4` wide.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    let region = b.region(r).unwrap();
    let mut v = 0.0;
    for s in region.shells() {
        let e = scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        v += 0.5 * (e.lo + e.hi);
    }
    v
}

fn side_volume(b: &Brep, regions: &[RegionId]) -> f64 {
    regions.iter().map(|&r| region_volume(b, r)).sum()
}

#[test]
#[ignore = "PF1075: a section along the bottom face's rim over the coincident stretch stops its imprint"]
fn a_sheet_partly_on_the_face_it_cuts_splits_off_the_pocket() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx)
        .unwrap()
        .body;
    // Along x = 0 from y = -3 to 4 (on the face from y = 0), into the block to (5, 7), and
    // back out across x = 0 at y = 7 + 2 * 5/7 = 59/7.
    let pts = [[0.0, -3.0], [0.0, 4.0], [5.0, 7.0], [-2.0, 9.0]];
    let sheet = ruled(
        &polyline(&pts, -1.0),
        &polyline(&pts, 11.0),
        Join::Same,
        &mut cx,
    )
    .unwrap();
    let s = split(
        &body,
        &Tool::Sheet {
            sheet: &sheet.body,
            facing: sheet.faces,
        },
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let b = &s.done.body;
    let (front, back) = (side_volume(b, &s.front), side_volume(b, &s.back));
    // The triangle (0, 4), (5, 7), (0, 59/7): base 31/7 along x = 0, height 5.
    let pocket = 0.5 * (31.0 / 7.0) * 5.0 * 10.0;
    let (small, large) = if front < back {
        (front, back)
    } else {
        (back, front)
    };
    assert!((small - pocket).abs() <= 1e-6 * pocket, "{small} {pocket}");
    assert!(
        (large - (1000.0 - pocket)).abs() <= 1e-6 * 1000.0,
        "{large}"
    );
}
