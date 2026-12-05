// Written for solidcorex. Apache-2.0.
//! Two equal blocks, the second turned by about 6e-6 rad and moved by about 1e-5
//! (brep-conformance `near-coincident-boxes-c645e38a040089e1`, `PF942`). Each face of one
//! lies within the resolution of the other's over part of it and crosses it along a line:
//! a box edge meets the other's face plane at a shallow angle, 1.19 mm from its end.
//!
//! The truth is the clipped-polygon route of `scx_testkit::recipe::convex`, which shares
//! nothing with the Boolean, checked against an exact rational calculation on the same
//! twelve planes (each face polygon clipped by the other block's planes in fractions):
//! intersection 505.725990701643, union 505.731830949693 (`data/boxes_a_hair_apart.py`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the truth the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanDefect, BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::UnitVec3;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::analytic::Frame as Given;
use scx_testkit::bodies::made::block;
use scx_testkit::recipe::convex::{Hull, overlap};

const SIZE: [f64; 3] = [7.685332536139674, 8.590271177899252, 7.66034349155276];

fn frames() -> [Frame; 2] {
    let a = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = Frame::new(
        Point3::new(
            3.953_109_549_481_581_6e-6,
            6.647_551_698_435_45e-6,
            -1.142_051_176_250_547e-5,
        ),
        Vec3::new(
            -7.315_081_581_907_896e-6,
            3.885_566_226_660_978e-6,
            0.999_999_999_965_696,
        ),
        Vec3::new(
            0.999_999_999_957_548_7,
            -5.602_838_324_909_247e-6,
            7.315_103_352_049_47e-6,
        ),
    )
    .unwrap();
    [a, b]
}

fn body(f: &Frame, doc: Document) -> Brep {
    block(f, SIZE.map(Length::from_mm), &doc).unwrap().body
}

fn hull(f: &Frame) -> Hull {
    let v = |u: UnitVec3| {
        let u = u.as_vec();
        [u.x, u.y, u.z]
    };
    let o = f.origin();
    let given = Given {
        origin: [o.x, o.y, o.z],
        x: v(f.x()),
        y: v(f.y()),
        z: v(f.z()),
    };
    Hull::block(&given, SIZE)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The union and the intersection with `a` first, each through the contract, at the truth.
/// With `b` first, and in both differences, the near-coincident top faces are still decided
/// apart in different sections (`Seeds`, `Build`): one decision per such pair is PF941's.
#[test]
fn turned_a_hair_the_union_and_the_common_are_exact() {
    let doc = Document::default();
    let [fa, fb] = frames();
    let (a, b) = (body(&fa, doc), body(&fb, doc));
    let (ha, hb) = (hull(&fa), hull(&fb));
    let o = overlap(&ha, &hb).unwrap();
    let (common, _) = o.intersection();
    let (union, _) = o.union(&ha, &hb);
    // The clipped-polygon route agrees with the exact rational one, to its rounding where
    // planes 6e-6 rad apart are clipped against each other (8.9e-9, 1.8e-11 of the volume).
    assert!(
        (common / 505.725_990_701_643 - 1.0).abs() < 1e-10,
        "{common}"
    );
    assert!((union / 505.731_830_949_693 - 1.0).abs() < 1e-10, "{union}");
    for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
        let v = volume(&done.body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{op:?}: {v} against {want}"
        );
    }
}

/// Two axis-aligned blocks whose faces lie 1e-10 to 1e-5 apart, some exactly at the
/// resolution (brep-conformance `near-coincident-boxes-c9bc03df1c67d591` and `-dbdf7af7224bb68e`,
/// `PF941`). An edge of one hits the other's near face past its corner, by just over the
/// reach: no contact, not a defect. The union and the common in either order come back as
/// one block, within the resolution over the area of the truth (the intervals' overlap).
/// Their differences, slabs thinner than the resolution, are refused (`ThinnerThanResolution`).
#[test]
fn blocks_a_hair_apart_unite_and_meet_within_the_resolution() {
    let cases: [([f64; 3], [f64; 3], [f64; 3]); 2] = [
        (
            [
                2.068_364_799_304_868_4,
                6.271_660_551_222_19,
                5.314_753_654_122_437,
            ],
            [1e-7, 1e-7, 2e-7],
            [
                2.068_374_699_304_868_6,
                6.271_660_401_222_19,
                5.314_753_454_222_437,
            ],
        ),
        (
            [
                1.903_191_526_405_597_6,
                9.951_704_303_429_239,
                3.308_807_553_663_422_5,
            ],
            [-1e-10, 2e-7, -1e-9],
            [
                1.903_181_526_505_597_6,
                9.951_704_053_429_237,
                3.308_807_354_663_422_5,
            ],
        ),
    ];
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    for (sa, ob, sb) in cases {
        let fa = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let fb = Frame::new(Point3::new(ob[0], ob[1], ob[2]), Vec3::Z, Vec3::X).unwrap();
        let blk = |f: &Frame, s: [f64; 3]| block(f, s.map(Length::from_mm), &doc).unwrap().body;
        let (a, b) = (blk(&fa, sa), blk(&fb, sb));
        let span = |i: usize| (sa[i].min(ob[i] + sb[i]) - 0.0_f64.max(ob[i])).max(0.0);
        let common = span(0) * span(1) * span(2);
        let (va, vb) = (sa.iter().product::<f64>(), sb.iter().product::<f64>());
        let area = 2.0 * (sa[0] * sa[1] + sa[1] * sa[2] + sa[0] * sa[2]);
        let union = va + vb - common;
        for (x, y) in [(&a, &b), (&b, &a)] {
            for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(x, y, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
                scx_check::contract(&done.body, &mut cx, Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
                let v = volume(&done.body);
                assert!(
                    (v - want).abs() <= zone * area,
                    "{op:?}: {v} against {want}"
                );
            }
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let e = boolean(x, y, BooleanOp::Subtract, &mut cx)
                .map(|_| ())
                .unwrap_err();
            assert!(
                matches!(
                    e,
                    BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
                ),
                "{e:?}"
            );
        }
    }
}

/// Two axis-aligned blocks with one pair of faces apart by the resolution itself:
/// 9.9999999997612e-6 in x (`near-coincident-boxes-b2a6bedeadac7d2e`), and
/// 1.0000000000126e-5 in y (`-fc7ea200423beafb`). The other pairs are 1e-7 or less apart
/// (`PF941`). These are known refusals, and this test pins them. The pair stage takes the near
/// faces as coincident, but a corner of one block lies 1.00025e-5 from the other block's
/// corner and edge, just past the reach, so the merge keeps them apart. The edge from that
/// corner then lies on the other block's face 1e-5 inside its edge, and the face is cut twice
/// beside that edge (`Trace`). Reading that edge as the edge it lies along, because its face
/// is coincident with that edge's other face, leaves the corner off the edge (`Piece`).
/// Closing it needs the merge to join the two corners from the pairs' decisions, so it waits
/// for its own row. The truths: b2a6 common 62.70198839028115, union 62.70215507700043; fc7e
/// common 69.28123882986952, union 69.28146676592175 (the intervals' overlap). solidcore
/// returns the first operand for the union and the common, within the resolution times the
/// area, and empty differences (docs/12 `boxes-a-hair-apart-difference-empty`).
#[test]
fn blocks_apart_by_the_resolution_itself_are_known_refusals() {
    let cases: [([f64; 3], [f64; 3], [f64; 3]); 2] = [
        (
            [
                4.266_370_500_267_566,
                4.757_442_155_656_715,
                3.089_230_894_641_030_3,
            ],
            [1e-6, 5e-8, -1e-7],
            [
                4.266_359_500_267_566_5,
                4.757_442_005_656_715,
                3.089_230_944_641_03,
            ],
        ),
        (
            [
                4.989_097_128_086_222,
                3.046_264_560_839_283_3,
                4.558_558_090_491_873,
            ],
            [-1e-8, -1e-8, 0.0],
            [
                4.989_097_148_086_222,
                3.046_254_570_839_283,
                4.558_558_090_491_873,
            ],
        ),
    ];
    let doc = Document::default();
    for (sa, ob, sb) in cases {
        let fa = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let fb = Frame::new(Point3::new(ob[0], ob[1], ob[2]), Vec3::Z, Vec3::X).unwrap();
        let blk = |f: &Frame, s: [f64; 3]| block(f, s.map(Length::from_mm), &doc).unwrap().body;
        let (a, b) = (blk(&fa, sa), blk(&fb, sb));
        for (x, y) in [(&a, &b), (&b, &a)] {
            for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let e = boolean(x, y, op, &mut cx).map(|_| ()).unwrap_err();
                assert!(
                    matches!(e, BooleanError::Defect(BooleanDefect::Trace { .. })),
                    "{op:?}: {e:?}"
                );
            }
        }
    }
}
