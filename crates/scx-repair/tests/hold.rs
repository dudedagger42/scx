// Written for solidcorex. Apache-2.0.
//! Holding measured gaps (the pin's `heal::bad_gaps`, its test
//! `heals_lifted_edge_and_displaced_vertex_on_box`), on the unit block. The truths are
//! constructions: a block edge moved `delta` along its first face's normal is off that face by
//! exactly `delta` (the faces are planes) and on the other, so the accuracy that holds it is
//! `delta`, and scx-check then finds the body clean where it found the edge off its face.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_check::{Finding, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_nurbs::Approach;
use scx_repair::{
    HoldCause, OnItemFailure, RepairCause, RepairError, Step, heal, hold_gaps, repair,
};
use scx_testkit::bodies::{Kind, generate};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn plain() -> Brep {
    generate(Kind::Block, 0, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The zone and the ratio limit of the block's resolution.
fn limit() -> (f64, f64) {
    let zone = plain().resolution().zone().mm();
    (zone, 1000.0 * zone)
}

/// The block with its first edge moved `delta` along its first face's normal; its vertices
/// and uses are given `delta` and a little, so the body finishes and only the face gap is
/// past its allowance (scx-check's `off_face`).
fn off_face(delta: f64) -> (Brep, EdgeId, FaceId) {
    let b = plain();
    let e = b.edges().next().unwrap();
    let u = e.uses().next().unwrap();
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        panic!("a block's use is a pcurve");
    };
    let uv = curve.point(0.5 * (interval.min() + interval.max()));
    let n = u
        .face()
        .surface()
        .normal(uv, [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let (id, face) = (e.id(), u.face().id());
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let slack = delta * 1.01 + 1e-12;
    let g = d.edge_mut(id).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        ..
    } = &mut g.shape
    else {
        panic!("a block's edge is a line");
    };
    *l = Line::new(l.origin() + n * delta, l.direction()).unwrap();
    for v in g.ends {
        d.vertex_mut(v).unwrap().accuracy = recorded(slack);
    }
    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in &mut lp.uses {
                if u.edge == id {
                    u.bound = recorded(slack);
                }
            }
        }
    }
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (b, id, face)
}

fn run<T>(b: &Brep, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(b, &mut cx)
}

fn check(b: &Brep) -> scx_check::Findings {
    run(b, |b, cx| scx_check::check(b, cx, Scope::Full)).unwrap()
}

fn off_its_face(b: &Brep, edge: EdgeId) -> bool {
    check(b)
        .list
        .iter()
        .any(|f| matches!(f, Finding::EdgeOffFace { edge: e, .. } if *e == edge))
}

/// The pin's `heals_lifted_edge_and_displaced_vertex_on_box`, its edge half (a displaced
/// vertex is refused by finish here, see the module doc of `hold_gaps`): the edge off its
/// face is given the accuracy of its gap, `delta` to within the bracket's width, recorded
/// `Measured` and reported raised, and the body checks clean.
#[test]
fn an_edge_off_its_face_is_held_at_its_gap() {
    let (zone, limit) = limit();
    for delta in [0.1 * limit, 0.01 * limit] {
        let (b, edge, _) = off_face(delta);
        assert!(off_its_face(&b, edge), "{delta}");
        let max_gap = Length::from_mm(0.5 * limit);
        let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
        assert!(done.report.skipped.is_empty());
        let after = done.body.edge(edge).unwrap();
        let rec = after.accuracy().unwrap();
        assert_eq!(rec.basis, Basis::Measured);
        let acc = rec.acc.length().mm();
        assert!(
            delta <= acc && acc <= delta + 1e-3 * 0.5 * limit,
            "{delta}: {acc}"
        );
        let [raise] = done.report.raised[..] else {
            panic!("{:?}", done.report.raised);
        };
        assert_eq!(raise.entity, Entity::Edge(edge));
        assert_eq!(raise.before.length().mm(), zone);
        assert_eq!(raise.after, rec.acc);
        let f = check(&done.body);
        assert!(f.is_clean(), "{delta}: {:?} {:?}", f.list, f.undecided);
    }
}

/// The pin's `ExceedsMaxGap`: a gap past `max_gap` is refused under `Stop` with its
/// bracket, left as it was and reported under `Skip`, listed under `Collect`.
#[test]
fn a_gap_past_the_limit_is_left_as_it_was() {
    let (_, limit) = limit();
    let delta = 0.1 * limit;
    let (b, edge, _) = off_face(delta);
    let max_gap = Length::from_mm(0.5 * delta);
    let e = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap_err();
    let RepairError::Cause(RepairCause::Hold(HoldCause::TooFar { edge: e, gap, .. })) = e else {
        panic!("{e:?}");
    };
    assert_eq!(e, edge);
    assert!(gap.lower() <= delta && delta <= gap.upper(), "{gap:?}");

    let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Skip, cx)).unwrap();
    assert!(done.report.raised.is_empty());
    assert!(done.changes.is_empty());
    let [s] = &done.report.skipped[..] else {
        panic!("{:?}", done.report.skipped);
    };
    assert_eq!(s.cause.edge(), edge);
    assert!(off_its_face(&done.body, edge));

    let e = run(&b, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Collect, cx)
    })
    .unwrap_err();
    assert!(
        matches!(e, RepairError::Items(ref v) if v.len() == 1),
        "{e:?}"
    );
}

/// A body with no gap past its reach has nothing to hold: it comes back as it was, and a
/// list of only this step is `NothingToRepair`.
#[test]
fn a_clean_body_has_nothing_to_hold() {
    let (_, limit) = limit();
    let b = plain();
    let max_gap = Length::from_mm(0.5 * limit);
    let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
    assert!(done.changes.is_empty() && done.report.raised.is_empty());
    let e = run(&b, |b, cx| {
        repair(b, &[Step::Hold { gap: max_gap }], OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert_eq!(e, RepairError::Cause(RepairCause::NothingToRepair));
}

/// The step in a list is the entry run by hand, bit for bit.
#[test]
fn the_step_is_the_entry() {
    let (_, limit) = limit();
    let (b, edge, _) = off_face(0.1 * limit);
    let max_gap = Length::from_mm(0.5 * limit);
    let by_hand = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
    let listed = run(&b, |b, cx| {
        repair(b, &[Step::Hold { gap: max_gap }], OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert_eq!(
        by_hand.body.edge(edge).unwrap().accuracy(),
        listed.body.edge(edge).unwrap().accuracy()
    );
    assert_eq!(by_hand.report.raised, listed.report.raised);
    assert_eq!(by_hand.report.work, listed.report.work);
}

/// The heal still grows no accuracy (04, 11-28): on the body with its edge off its face it
/// raises nothing and leaves the edge as it was; only the hold covers the gap.
#[test]
fn heal_alone_grows_no_accuracy() {
    let (_, limit) = limit();
    let (b, edge, _) = off_face(0.1 * limit);
    let before = b.edge(edge).unwrap().accuracy().cloned();
    match run(&b, |b, cx| heal(b, OnItemFailure::Skip, cx)) {
        Ok(done) => {
            assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
            assert_eq!(done.body.edge(edge).unwrap().accuracy().cloned(), before);
            assert!(off_its_face(&done.body, edge));
        }
        Err(e) => assert_eq!(e, RepairError::Cause(RepairCause::NothingToRepair), "{e:?}"),
    }
}

/// The gap is checked first: not above zero, or at the ratio limit, is refused.
#[test]
fn a_gap_outside_its_range_is_refused() {
    let (_, limit) = limit();
    let b = plain();
    for g in [0.0, -1.0, limit, f64::NAN] {
        let e = run(&b, |b, cx| {
            hold_gaps(b, Length::from_mm(g), OnItemFailure::Stop, cx)
        })
        .unwrap_err();
        assert!(
            matches!(e, RepairError::Cause(RepairCause::Gap { .. })),
            "{g}: {e:?}"
        );
    }
}
