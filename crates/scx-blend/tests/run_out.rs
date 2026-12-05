// Written for solidcorex. Apache-2.0.
//! Ends that run out on a smooth face at an end face (row `BL35`) against closed forms.
//!
//! A box 40 × 40 × 20 joined with a cylinder `R = 12` stood on its side face about
//! `(40, 20)`: the round on the cylinder's exposed bottom half circle runs out at both ends,
//! where the bottom (one face across box and boss) runs on past the vertex and the round
//! ends on the box's side plane `x = 40` through the axis. The round removes its corner
//! section over exactly half a revolution, by Pappus `A π (R − x̄)` with
//! `A = (1 − π/4) r²` and the section's centroid `x̄ = r (5/6 − π/4) / (1 − π/4)` in from
//! the wall. (The half circle is two edges, split at the cylinder's seam; the round takes
//! both, a tangent chain.)
//!
//! Each body passes the check as a solid, a repeat run gives the same record bytes, and the
//! run-out corners route to the end face's cut.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, Blended, CornerEvent, CornerKind, CornerRoute, EndKind, GeomError, InsertError, Size,
    blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn rect(x: f64, y: f64) -> Vec<Segment> {
    let c = [q(0.0, 0.0), q(x, 0.0), q(x, y), q(0.0, y)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// The box with the cylinder `R = 12`, 40 high, on its side face about `(40, 20)`.
fn boss() -> Brep {
    let block = extrude(rect(40.0, 40.0), 0.0, 20.0);
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 20.0), 12.0, Sense::Forward)],
        0.0,
        40.0,
    );
    unite(&block, &cyl)
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

/// Blends `asks` twice: both runs pass the check as solids and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap().done.body;
    let b = run(body, asks).unwrap().done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

/// Every run-out corner of `asks` on `body` routes to the end face's cut, and there is one.
fn routes_built(body: &Brep, asks: &[BlendAsk]) {
    let pl = plan(
        body,
        asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen = 0;
    for c in pl.corners() {
        if matches!(c.kind(), CornerKind::End(EndKind::RunsOut)) {
            seen += 1;
            let route = classify(body, &pl, asks, c, &scx_blend::BlendOptions::default());
            assert!(
                matches!(
                    route,
                    CornerRoute::Built(CornerEvent::End(EndKind::RunsOut))
                ),
                "{route:?}"
            );
        }
    }
    assert!(seen > 0, "no run-out corner");
}

#[test]
fn a_round_on_a_boss_s_bottom_half_circle_runs_out_onto_the_box_side() {
    let body = boss();
    let before = vol(&body);
    let s = core::f64::consts::FRAC_1_SQRT_2 * 12.0;
    let halves = vec![
        edge_at(&body, p(40.0 + s, 20.0 - s, 0.0)),
        edge_at(&body, p(40.0 + s, 20.0 + s, 0.0)),
    ];
    for r in [0.5, 0.8, 2.0] {
        let asks = [BlendAsk {
            edges: halves.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        routes_built(&body, &asks);
        let out = twice(&body, &asks);
        // each half of the rail has one place on the end face, proved
        assert!(out.vertices().all(|v| v.accuracy().is_none()), "r {r}");
        let area = (1.0 - FRAC_PI_4) * r * r;
        let inset = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
        let removed = area * PI * (12.0 - inset);
        let got = before - vol(&out);
        assert!(
            (got - removed).abs() <= 1e-7 * before,
            "r {r}: {got} != {removed}"
        );
    }
}

fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(q(a.0, a.1), q(b.0, b.1))
        })
        .collect()
}

/// The pin's `round_end_past_side_edge.rs` blocks: a step (the profile below, 20 deep) whose
/// raised top-front edge is rounded `r`, and the same with its lower part sheared (its left
/// end then the plane `x + y = 12` and its riser `x + y = 32`). At the step the end face is
/// the riser, whose side edge on the front face is 2 long: a round of `r <= 2` crosses it
/// (the cliff's cut), and a larger one's front rail crosses only that edge's line, below its
/// end, where the cut beyond the lower top is a face of its own on the riser's plane (row
/// `BL35s`, the spoke end). Either way the round removes its section `A = (1 - pi/4) r^2`
/// between two parallel end planes 20 apart: `20 A`.
#[test]
fn a_run_out_rail_crossing_its_side_edge_s_line_past_its_end_grows_the_end_face() {
    let step = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (20.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    let sheared = [
        (12.0, 0.0),
        (52.0, 0.0),
        (42.0, 10.0),
        (22.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    for profile in [step, sheared] {
        for r in [1.5, 2.5, 3.0, 4.0, 6.0] {
            let b = extrude(poly(&profile), 0.0, 20.0);
            let e = edge_at(&b, p(10.0, 12.0, 0.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let before = vol(&b);
            let want = 20.0 * r * r * (1.0 - FRAC_PI_4);
            let got = before - vol(&twice(&b, &[ask]));
            assert!(
                (got - want).abs() <= 1e-9 * before,
                "r {r}: {got} vs {want}"
            );
        }
    }
}

/// A wall 200 x 20 x 8 with a bar on its side, the bar's end face slanted: it meets the wall
/// along the line from `(40 - 10 k, 0)` to `(40, 10)`. The round of radius 2 in the edge the
/// bar's top makes with the wall has its wall rail 2 above the bar, so it passes the vertex
/// `(40, 10)` and ends on that line run on, at `x = 40 + 2 k`.
fn slant(k: f64) -> (Brep, Result<Blended, InsertError>) {
    let wall = [(-100.0, 0.0), (100.0, 0.0), (100.0, 20.0), (-100.0, 20.0)];
    let wall = extrude(poly(&wall), 8.0, 16.0);
    let bar = [
        (-60.0, 0.0),
        (40.0 - 10.0 * k, 0.0),
        (40.0, 10.0),
        (-60.0, 10.0),
    ];
    let body = unite(&wall, &extrude(poly(&bar), 0.0, 8.0));
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(-10.0, 10.0, 8.0))],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = run(&body, &[ask]);
    (body, got)
}

/// Row `PF853`: a rail that ends on its side edge's line run on past the vertex is proved to
/// meet it once, as far as the rail was traced (12.2 mm past the vertex at `k = 6`). A rail that
/// would end further on is refused, and so is one the slant takes back past the trace's
/// other end.
#[test]
fn a_rail_s_end_past_its_side_edge_s_vertex_is_proved_as_far_as_it_was_traced() {
    let area = 4.0 * (1.0 - FRAC_PI_4);
    for k in [-2.0, -1.0, 0.0, 1.0, 3.5, 5.0, 6.0] {
        let (body, got) = slant(k);
        let out = got.unwrap().done.body;
        let owed = scx_brep::op::sampled_warnings(&out);
        assert!(owed.is_empty(), "k {k}: {owed:?}");
        let want = 100.0 * area + k * 8.0 * (5.0 / 6.0 - FRAC_PI_4);
        let got = vol(&out) - vol(&body);
        assert!((got - want).abs() <= 1e-9 * want, "k {k}: {got} vs {want}");
    }
    for k in [-3.1, 7.0, 8.0] {
        let (_, got) = slant(k);
        assert!(
            matches!(
                got,
                Err(InsertError::Geom {
                    cause: GeomError::RunOut { .. },
                    ..
                })
            ),
            "k {k}: {:?}",
            got.err()
        );
    }
}

/// The slant's wall with the bar's end a convex cylinder of radius 10.5 about `(40, 0)`
/// instead: the round of radius 2 has its wall rail at `y = 12`, above the cylinder's highest
/// line `y = 10.5`, so that rail never meets the end face's surface and the round would run
/// on past it. It is refused `PassesOverEndFace` (the pin's
/// `largest_ball_ending_on_end_face`) with the radius whose wall rail still meets the
/// cylinder, `0.5` less the fit margin.
#[test]
fn a_rail_passing_over_its_end_face_is_refused_with_the_radius_that_ends_on_it() {
    let wall = [(-100.0, 0.0), (100.0, 0.0), (100.0, 20.0), (-100.0, 20.0)];
    let wall = extrude(poly(&wall), 8.0, 16.0);
    let (c, rad) = (q(40.0, 0.0), 10.5);
    let top = q(40.0 + (rad * rad - 100.0_f64).sqrt(), 10.0);
    let bar = vec![
        Segment::line(q(-60.0, 0.0), q(40.0 + rad, 0.0)),
        Segment::arc(c, q(40.0 + rad, 0.0), top, Sense::Forward),
        Segment::line(top, q(-60.0, 10.0)),
        Segment::line(q(-60.0, 10.0), q(-60.0, 0.0)),
    ];
    let body = unite(&wall, &extrude(bar, 0.0, 8.0));
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(0.5 * (top.x - 60.0), 10.0, 8.0))],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = run(&body, &[ask]);
    let Err(InsertError::Geom {
        cause: GeomError::PassesOverEndFace { fits, .. },
        ..
    }) = got
    else {
        panic!("{:?}", got.err());
    };
    // the wall rail at the cylinder's top line, less a thousand of the zone
    assert!((fits - 0.49).abs() <= 1e-6, "fits {fits}");
}

/// The same past the vertex of a circle (the pin's `556` fillet): the round of radius 0.5 in
/// the box's edge `x = 40, z = 0` ends on the boss. Its rail on the bottom, `x = 39.5`, passes
/// the vertex `(40, 8)` and ends on the boss's circle run on, half a millimetre past it.
#[test]
fn a_rail_s_end_past_its_side_circle_s_vertex_is_proved() {
    let body = boss();
    let r = 0.5;
    let ask = BlendAsk {
        edges: vec![edge_at(&body, p(40.0, 4.0, 0.0))],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let out = run(&body, &[ask]).unwrap().done.body;
    // the cut on the boss is a fitted curve, which owes its own proof; the rail's end owes none
    let owed = scx_brep::op::sampled_warnings(&out);
    assert!(
        owed.iter().all(|w| !matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd | Owed::RailMeetings
            }
        )),
        "{owed:?}"
    );
    let end = p(39.5, 20.0 - (144.0_f64 - 0.25).sqrt(), 0.0);
    let v = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .min_by(|a, b| (*a - end).length().total_cmp(&(*b - end).length()))
        .unwrap();
    assert!((v - end).length() <= 1e-9);
    // the section's height at `r (1 - sin a)` from the edge is `r (1 - cos a)`, and the length
    // there ends on the circle of radius 12
    let g = |a: f64| {
        let u = r * (1.0 - fmath::sin(a));
        (20.0 - (144.0 - u * u).sqrt()) * r * (1.0 - fmath::cos(a)) * r * fmath::cos(a)
    };
    let n = 400;
    let h = 0.5 * PI / f64::from(n);
    let want: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i % 2))
            };
            w * g(h * f64::from(i)) * h / 3.0
        })
        .sum();
    let got = vol(&body) - vol(&out);
    assert!((got - want).abs() <= 1e-9 * vol(&body), "{got} vs {want}");
}
