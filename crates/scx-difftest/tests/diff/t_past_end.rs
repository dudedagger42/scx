// Written for solidcorex. Apache-2.0.
//! The pin's past-an-end refusal (#14846, `fillet_exact::ball_past_an_end`) on its own body:
//! SolidCraft's fuzz `atomic_commands` seed 2, `b27`, as the pin's `tangent_rollover` tests
//! read it. Edge 28 there is the crease of an R3 convex round (the cylinder about the line
//! x = 3, z = 4.5 along y, between the planes x = 0 and z = 7.5, which it meets tangentially
//! along x = 0, z = 4.5 and x = 3, z = 7.5) with a spherical pocket (radius 10 about
//! (2.5, 50, 0)).

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn b27() -> Brep {
    let doc = Document::default();
    let gz =
        std::fs::File::open(super::pin_cases::ops_data().join("atomic_seed2_b27.bodies.json.gz"))
            .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b27"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 64.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn round(body: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).map(|d| d.done.body)
}

/// Edge 28 of `b27`.
fn edge_28(body: &Brep) -> EdgeId {
    edge_at(body, [0.879, 42.683, 6.621])
}

/// The fit margin: a thousand of edge 28's tolerance, 1e-5.
const B27_FIT_MARGIN: f64 = 1000.0 * 1e-5;

/// In closed form, the radius above which no ball touching both of edge 28's faces lies
/// between the edge's ends (the pin's derivation). Its end V = (0, 50 - sqrt(73.5), 4.5) on
/// the plane x = 0 has tangent along (0, 4.5, sqrt(73.5)): its End's plane is
/// 4.5 (y - `V_y`) + sqrt(73.5) (z - 4.5) = 0. A ball of radius r touching the round along
/// its far tangent edge (x = 3, z = 7.5) has its centre at (3, y, 7.5 - r), and touching the
/// pocket from outside (y - 50)^2 = 43.5 + 35 r. That centre lies in V's plane where
/// 98 r^2 - 2415 r + 4338 = 0, whose smaller root is (2415 - sqrt(4131729)) / 196 = 1.950686...
fn b27_edge_28_cutoff() -> f64 {
    (2415.0 - 4_131_729.0_f64.sqrt()) / 196.0
}

/// The trace's refusal of edge 28 rounded `r`, or `None` where it is not one.
fn refusal(body: &Brep, r: f64) -> Option<TraceError> {
    match round(body, edge_28(body), r) {
        Err(InsertError::Plan(PlanError::Trace { cause, .. })) => Some(cause),
        _ => None,
    }
}

/// Edge 28 of `b27` rounded at or above the cutoff (and up to r 3, where the round's offset
/// collapses onto its axis) is refused: every ball on its faces lies past its end on x = 0,
/// so the round has no section between its ends. Each refusal names the closed-form cutoff
/// less the fit margin; at r 3 the collapsed offset's refusal names it too, as the size below
/// the face's radius that first has a section (the pin's test of the same name).
#[test]
fn a_round_whose_every_ball_lies_past_an_end_names_the_radius_that_has_a_section() {
    let b = b27();
    let want = b27_edge_28_cutoff() - B27_FIT_MARGIN;
    match refusal(&b, 3.0) {
        Some(TraceError::OffsetCollapses { fits, .. }) => {
            assert!((fits - want).abs() <= 1e-9, "r 3: {fits} against {want}");
        }
        other => panic!("r 3: {other:?}"),
    }
    for r in [2.99, 2.5, 2.0, 1.97] {
        match refusal(&b, r) {
            Some(TraceError::RollsPastEnd {
                fits: Some(fits),
                at,
                ..
            }) => {
                assert!((fits - want).abs() <= 1e-9, "r {r}: {fits} against {want}");
                assert!(at.x.abs() <= 1e-9, "r {r}: the end on x = 0, not {at:?}");
            }
            other => panic!("r {r}: {other:?}"),
        }
    }
}

/// The premise of those refusals, sampled across the whole of the R3 round: below r 3 and at
/// or above the cutoff, the ball touching the round at angle t about its axis (t from 90
/// degrees, its tangent edge z = 7.5, to 180, its tangent edge x = 0) and the pocket from
/// outside has its centre past the End's plane at V, at 4001 angles each. Below the cutoff
/// the ball on the tangent edge z = 7.5 is on the span's side (the pin's test).
#[test]
fn every_ball_on_the_r3_round_lies_past_the_end_at_or_above_the_cutoff() {
    use core::f64::consts::PI;
    let rc = b27_edge_28_cutoff();
    let vy = 50.0 - 73.5_f64.sqrt();
    // the End's plane through V, its normal along the edge into the span
    let past = |c: [f64; 3]| -(4.5 * (c[1] - vy) + 73.5_f64.sqrt() * (c[2] - 4.5));
    let centre = |r: f64, t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let (x, z) = (3.0 + (3.0 - r) * c, 4.5 + (3.0 - r) * s);
        let y = 50.0 - ((10.0 + r) * (10.0 + r) - (x - 2.5) * (x - 2.5) - z * z).sqrt();
        [x, y, z]
    };
    for r in [rc, 1.97, 2.0, 2.5, 2.99] {
        for i in 0..=4000 {
            let t = PI / 2.0 + PI / 2.0 * f64::from(i) / 4000.0;
            let d = past(centre(r, t));
            assert!(d >= -1e-12, "r {r}, t {t}: {d} on the span's side");
        }
    }
    assert!(past(centre(rc - B27_FIT_MARGIN, PI / 2.0)) < 0.0);
}

/// A radius part of whose round lies between the edge's ends is not refused as rolling past
/// an end: the size the refusal names, 1.94, 1.9 and 1.7 (the pin's
/// `the_size_the_past_an_end_refusal_names_builds` and
/// `a_round_partly_between_the_ends_is_not_refused_past_an_end`, which build each; here the
/// trace does not yet build them).
#[test]
fn a_round_partly_between_the_ends_is_not_refused_past_an_end() {
    let b = b27();
    for r in [b27_edge_28_cutoff() - B27_FIT_MARGIN, 1.94, 1.9, 1.7] {
        assert!(r < b27_edge_28_cutoff());
        let why = refusal(&b, r);
        assert!(
            !matches!(
                why,
                Some(TraceError::RollsPastEnd { .. } | TraceError::OffsetCollapses { .. })
            ),
            "r {r}: {why:?}"
        );
    }
}

/// Row `PF1087` (c) and (b): below the cutoff, edge 28's middle plane holds no ball at the
/// sizes 1.9 and 1.7 (its planes fold over the link: the balls lie only in planes nearer its
/// ends), and at the size named and 1.94 the first station is not proved there either. The
/// run starts on the centre curve instead, as the pin traces it from its end sections: none
/// of these is refused for want of a first station, and none stalls. On the centre curve the
/// ball rolls over the R3 round's far tangent edge (x = 3, z = 7.5) onto the plane z = 7.5
/// part way along, which the pin builds by splitting the run there (`ProcessRollOver`); that
/// split is not built here, and each is refused by name before the march: the roll-on over
/// that edge onto that plane.
#[test]
fn a_round_partly_between_the_ends_starts_where_a_section_is_proved() {
    let b = b27();
    let tangent = edge_at(&b, [3.0, 43.0, 7.5]);
    for r in [b27_edge_28_cutoff() - B27_FIT_MARGIN, 1.94, 1.9, 1.7] {
        match refusal(&b, r) {
            Some(TraceError::RollOn {
                edge,
                boundary,
                face,
            }) => {
                assert_eq!(edge, edge_28(&b), "r {r}");
                assert_eq!(boundary, tangent, "r {r}: the seam x = 3, z = 7.5");
                let beyond = b.face(face).unwrap();
                let Surface::Plane(p) = beyond.surface() else {
                    panic!("r {r}: {face:?} is no plane");
                };
                let n = p.normal(Point2::new(0.0, 0.0));
                assert!((n.z.abs() - 1.0).abs() <= 1e-12, "r {r}: {n:?}");
                assert!(
                    b.edge(tangent).unwrap().fins().any(|f| f.face == face),
                    "r {r}: {face:?} beyond the seam"
                );
            }
            other => panic!("r {r}: {other:?}"),
        }
    }
}

/// Row `PF1087` (a): at r 1.0 the middle has a section, and the march along the edge's
/// planes runs on past both ends with the R3 round's rail already off its face. Past the end
/// on x = 0 the planes turn tangent to the centre's path (a limit point of the sections,
/// which the fold test cannot see) and every step is shorter than the last: the march crept
/// there to its span limit (65,536 spans of about 1e-14, close to a minute). It now stops
/// at the first span whose feet each move less than the tolerance, with the same refusal.
#[test]
fn a_round_whose_planes_turn_tangent_past_an_end_stalls_at_once() {
    let b = b27();
    match refusal(&b, 1.0) {
        Some(TraceError::Stalled { edge, t, .. }) => {
            assert_eq!(edge, edge_28(&b));
            assert!(t < 0.0, "past the end on x = 0: {t}");
        }
        other => panic!("{other:?}"),
    }
}
