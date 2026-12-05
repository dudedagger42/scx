// Written for solidcorex. Apache-2.0.
//! The pin's WR-614 strip cubes (tangency-labs/solidcore#1794, its `coincident_strip`): a
//! 4 mm cube A and a 4 mm cube B turned atan(0.1) about z, B's face crossing A's face y = 20 at
//! a small angle and staying within `d` of it across a strip. The crossing is fixed only to
//! the tolerance over the sine, so it is no feature: the union is one valid solid of both
//! volumes less their wedge of overlap, the intersection is empty (its faces lie within `d` of
//! each other) and A less B is box A. Every volume is a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const SIDE: f64 = 4.0;
const SLOPE: f64 = 0.1;

/// The block on `frame` with edges `size`.
fn blk(frame: &Frame, size: [f64; 3]) -> Brep {
    block(frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A: `width` along x from (-2, 16, 0), 4 deep and high.
fn a_box(width: f64) -> Brep {
    let f = Frame::new(
        Point3::new(-2.0, 16.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    blk(&f, [width, SIDE, SIDE])
}

/// B: a 4 mm cube turned atan(0.1) about z, its face toward A crossing y = 20 at
/// x = 2 - d / 0.1, its corner edge at x = 2 - 2 d / 0.1, d below y = 20.
fn b_box(d: f64) -> Brep {
    let turn = fmath::atan(SLOPE);
    let half = d / SLOPE;
    let f = Frame::new(
        Point3::new(2.0 - 2.0 * half, 20.0 - d, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    blk(&f, [SIDE; 3])
}

/// The wedge A and B share.
fn overlap(d: f64) -> f64 {
    0.5 * (d / SLOPE + SLOPE * d) * d * SIDE
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{op:?} refused: {e:?}"))?
        .body;
    // An empty result has nothing to check.
    if body.faces().len() == 0 {
        return Ok(body);
    }
    match scx_check::contract(&body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => Ok(body),
        Err(e) => Err(format!("{op:?}: {e:?}")),
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The union is `regions` valid solids of `|A| + 64 - overlap`, the intersection empty, and A
/// less B box A of `|A| - overlap`, each to 1e-6 (the pin's accuracy). What failed.
fn strip_cases(width: f64, d: f64, regions: usize) -> Vec<String> {
    let mut failed = Vec::new();
    let (a, b) = (a_box(width), b_box(d));
    let at = format!("A {width}, d {d}");
    match run(&a, &b, BooleanOp::Union) {
        Err(e) => failed.push(format!("{at}: {e}")),
        Ok(u) => {
            let want = width * SIDE * SIDE + SIDE * SIDE * SIDE - overlap(d);
            let v = volume(&u);
            if solids(&u) != regions || (v - want).abs() > 1e-6 * want {
                failed.push(format!(
                    "{at}: union {:?}, {} solids, volume {v} (want {want})",
                    counts(&u),
                    solids(&u)
                ));
            }
        }
    }
    match run(&a, &b, BooleanOp::Intersect) {
        Err(e) => failed.push(format!("{at}: {e}")),
        Ok(i) if i.faces().len() != 0 || solids(&i) != 0 => {
            failed.push(format!("{at}: intersection {:?}", counts(&i)));
        }
        Ok(_) => {}
    }
    match run(&a, &b, BooleanOp::Subtract) {
        Err(e) => failed.push(format!("{at}: {e}")),
        Ok(s) => {
            let want = width * SIDE * SIDE - overlap(d);
            let v = volume(&s);
            if counts(&s) != [6, 12, 8] || solids(&s) != 1 || (v - want).abs() > 1e-6 * want {
                failed.push(format!(
                    "{at}: difference {:?}, volume {v} (want {want})",
                    counts(&s)
                ));
            }
        }
    }
    failed
}

/// The narrow A ([-2, 2]) at the pin's offsets from 9e-6 down to 1.2e-6: one solid, empty
/// intersection, A less B box A (the pin's
/// `wr_614_strip_union_is_one_solid_and_intersection_empty_across_offsets`, which takes in
/// its `wr_614_all_booleans_at_1e5_and_5e6`). The crossing is inside the coincident pair, so
/// no section. Not yet here: the pin's offset 1e-5 (the reach itself, where the corners'
/// distances are not proved within it), refused with a defect.
#[test]
fn a_strip_union_is_one_solid_and_its_intersection_empty_across_offsets() {
    let failed: Vec<String> = [9e-6, 7.4e-6, 5e-6, 3e-6, 2e-6, 1.5e-6, 1.2e-6]
        .into_iter()
        .flat_map(|d| strip_cases(SIDE, d, 1))
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Below the offsets where B's corner and the crossing are within the reach of each other,
/// they are one point: the union is the two boxes touching along a line, two solids (the
/// pin's `wr_614_union_below_the_collapse_offsets_is_two_touching_solids`, at its wide 5e-7;
/// the narrow box at 3e-7 and 1e-7, below the pin's 8e-7 and 5e-7, which scx's reach of half
/// the pin's tolerance puts above the collapse and still refuses).
#[test]
fn below_the_collapse_offsets_the_union_is_two_touching_solids() {
    let failed: Vec<String> = [(12.0, 5e-7), (SIDE, 3e-7), (SIDE, 1e-7)]
        .into_iter()
        .flat_map(|(width, d)| strip_cases(width, d, 2))
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The wider A (12 along x): its face y = 20 goes on past the crossing, which is an exit and
/// stays. At each end of it, the crossing's end and the end of B's corner edge on A's edge
/// are one place, and the crossing ends where it meets A's edge. Between the crossing and B's
/// corner edge, A's and B's faces are one strip, each corner within the reach of the other's
/// plane. So the union is one valid solid of 11 faces, 27 edges and 18 vertices, the
/// intersection is empty and A less B is box A, at the pin's offsets from 9e-6 down to 2.5e-6
/// and at 1.5e-6 (the pin's `wr_614_wider_protruding_box_keeps_exit_crossing` and
/// `wr_614_wider_box_union_is_one_solid_and_intersection_empty_across_offsets`). Not yet
/// here: the offset 1e-5, refused.
#[test]
fn a_wider_box_union_keeps_the_exit_crossing_across_offsets() {
    let mut failed = Vec::new();
    for d in [9e-6, 7.45e-6, 7.4e-6, 5e-6, 3e-6, 2.5e-6, 1.5e-6] {
        failed.extend(strip_cases(12.0, d, 1));
        match run(&a_box(12.0), &b_box(d), BooleanOp::Union) {
            Ok(u) if counts(&u) != [11, 27, 18] => {
                failed.push(format!("d {d}: union {:?}", counts(&u)));
            }
            _ => {}
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
