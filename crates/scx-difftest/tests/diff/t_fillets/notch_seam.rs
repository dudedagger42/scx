// Written for solidcorex. Apache-2.0.
//! A notch cut just past the seam of an extruded spline outline (SolidCraft #19691): the
//! seam leaves a 0.0001 mm piece of the rim between it and the notch, and the chamfer of the
//! rim and the notch's arc builds once the seam is turned off the piece
//! (`seam_pieces::off_short_pieces`) and the rim's chamfer, a net, is mitred against the
//! arc's, a cone (`turn::net_mitre`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size, blend, edge_faces_along};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

const CASE: &str = "19691-chamfer-notch-beside-a-spline-s-seam-0-4-by-0-2";

/// The case's analytic volume and its tolerance.
const TRUTH: f64 = 160_478.041_958_7;
const TOL: f64 = 0.002;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// Whether both ends of `e` lie in the outline's top plane.
fn on_top(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|g| {
        g.ends().iter().all(|v| {
            body.vertex(*v)
                .is_some_and(|v| (v.point().z - 1.0).abs() < 1e-6)
        })
    })
}

/// The pin's case, rebuilt from its records: the notch (`b3`) cut from the extruded outline
/// (`b4`), and its three top edges (the 0.0001 mm piece, the rim and the notch's arc)
/// chamfered 0.4 along the top and 0.2 down. scx builds it to the case's analytic volume.
#[test]
fn the_notch_beside_the_seam_is_chamfered_to_its_truth() {
    let path = super::corpus().join(format!("{CASE}.json"));
    let case: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let recs = super::records(&case);
    let notch = super::open(&recs["b3"]).unwrap().body;
    let outline = super::open(&recs["b4"]).unwrap().body;
    let body = with_cx(|cx| boolean(&outline, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top: Vec<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| on_top(&body, e))
        .collect();
    assert_eq!(top.len(), 3);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let asks: Vec<BlendAsk> = top
        .iter()
        .map(|&e| {
            let [p, q] =
                edge_faces_along(&body, e, up, &mut Budget::unlimited(), &Stop::new()).unwrap();
            BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(Chamfer::Distances {
                    first: Length::from_mm(0.4),
                    second: Length::from_mm(0.2),
                    along: if p.1 >= q.1 { p.0 } else { q.0 },
                }),
                section: Section::Chord,
            }
        })
        .collect();
    let done = with_cx(|cx| blend(&body, &asks, cx)).unwrap();
    let v = volume(&done.done.body);
    assert!((v - TRUTH).abs() <= TOL, "volume {v}, truth {TRUTH}");
}
