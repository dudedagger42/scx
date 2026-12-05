// Written for solidcorex. Apache-2.0.
//! Row `PF1029`: a round that runs on into an earlier one, its edge curving tighter than its
//! ball's centre lies from it, so the edge's own stations fold; the link is traced along the
//! curve of the ball's centres, end to end. Where the next link joins at the smooth crossing
//! itself, no roll-on piece is built: the join is the chain's own.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    missing_docs
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn block(size: [f64; 3]) -> Brep {
    made::block(
        &Frame::WORLD,
        size.map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The edge nearest `q` (sampled along it), within half a millimetre.
fn edge_near(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (0..=64)
                .map(|i| {
                    let t =
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.5, "no edge near {q:?}");
    best.1.unwrap()
}

fn ask(body: &Brep, at: &[[f64; 3]], r: f64) -> BlendAsk {
    BlendAsk {
        edges: at.iter().map(|q| edge_near(body, *q)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

fn round(body: &Brep, ask: BlendAsk) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, &[ask], &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A block 60 x 40 x 20 with its back top edge rounded 5 and its right top edge rounded 3,
/// and the ask rounding 2 the back right upright, the first round's end arc and the two
/// rounds' meeting edge, one chain.
fn ladder() -> (Brep, BlendAsk) {
    let b = block([60.0, 40.0, 20.0]);
    let b = round(&b, ask(&b, &[[30.0, 40.0, 20.0]], 5.0)).unwrap();
    let b = round(&b, ask(&b, &[[60.0, 20.0, 20.0]], 3.0)).unwrap();
    let third = ask(
        &b,
        &[
            [60.0, 40.0, 7.5],
            [60.0, 39.791_287_847_477_925, 16.0],
            [
                58.931_891_825_700_944,
                37.559_849_485_548_405,
                19.294_016_994_391_79,
            ],
        ],
        2.0,
    );
    (b, third)
}

#[test]
fn a_round_running_on_into_an_earlier_one_builds_past_its_fold() {
    let (b, third) = ladder();
    // the link on the earlier round's end arc folds at its own stations; traced along its
    // centres it plans
    let plan = scx_blend::plan(
        &b,
        core::slice::from_ref(&third),
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(plan.is_ok(), "{:?}", plan.err());
    let got = round(&b, third.clone()).unwrap_or_else(|e| panic!("{e:?}"));
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&got, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&got, &mut cx, Contacts::Refused).unwrap();
    // one face for each of the three links, no roll-on piece: the block's six and the two
    // rounds', and three
    assert_eq!(got.faces().len(), 6 + 2 + 3);
    // the upright's round alone takes the corner's sliver, (4 - pi) r^2 / 4 a unit length,
    // over the upright's 15 below the first round; the end arc (5 x 0.41 rad) and the
    // meeting edge (under 7) take at most twice that again along their length
    let removed = vol(&b) - vol(&got);
    let sliver = (4.0 - PI) * 2.0 * 2.0 / 4.0;
    assert!(
        removed > sliver * 15.0 && removed < sliver * (15.0 + 2.0 * (2.1 + 7.0)),
        "removed {removed}"
    );
    // the same body again, bit for bit
    let again = round(&b, third).unwrap();
    assert_eq!(
        scx_record::encode(&got).unwrap(),
        scx_record::encode(&again).unwrap()
    );
}
