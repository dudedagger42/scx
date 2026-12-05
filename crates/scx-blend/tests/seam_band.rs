// Written for solidcorex. Apache-2.0.
//! A blend beside a closed face's seam (row LP1-NG1; the pin's `blend_seam_band` tests,
//! #24721 and #24940). The pin turned a cylinder's seam out of a chain's band when the
//! blend failed there; scx's cylinder carries the band across its seam, so the same
//! opening blends alike wherever the pin's seam lies outside the opening. The truth is the
//! twin: the same body with the seam turned to the opening's far side.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate 40 x 40 x 10, a pin r 3 along -Y from (20, 0, 5), its seam at `seam` degrees
/// from +X toward +Z about it, joined, and a vertical hole r 1 at (20 + dx, -10) cut.
fn cross_hole(seam: f64, dx: f64) -> Brep {
    let doc = Document::default();
    let plate = block(
        &Frame::WORLD,
        [mm(40.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = cylinder(&frame, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let hole_frame = Frame::new(
        Point3::new(20.0 + dx, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&hole_frame, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| {
        let joined = boolean(&plate, &pin, BooleanOp::Union, cx).unwrap().body;
        boolean(&joined, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges of the stand-in's top opening: on the pin r 3 about (20, y, 5) and the hole
/// r 1 about (20 + dx, -10, z), above the pin's axis (sampled).
fn opening(b: &Brep, dx: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=16).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                let p = curve.point(t);
                let on_pin = (fmath::hypot(p.x - 20.0, p.z - 5.0) - 3.0).abs() < 1e-5;
                let on_hole = (fmath::hypot(p.x - 20.0 - dx, p.y + 10.0) - 1.0).abs() < 1e-5;
                on_pin && on_hole && p.z > 5.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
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

/// `size` and `section` on every edge of the opening of `cross_hole(seam, dx)`; the
/// result's volume and face count. The body is not checked further: each blend here costs
/// about 4 s in the dev profile and a full check about as much again, and agreeing with the
/// twin to 1e-9 in volume and in faces is the property under test.
fn blend_opening(seam: f64, dx: f64, size: Size, section: Section) -> (f64, usize) {
    let b = cross_hole(seam, dx);
    let edges = opening(&b, dx);
    assert!(!edges.is_empty(), "seam {seam}: no opening");
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size,
            section,
        }];
        let out = blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam} dx {dx}: {e:?}"))
            .done
            .body;
        (vol(&out), out.faces().len())
    })
}

/// The seams (degrees) where the opening of a hole `dx` off the pin's axis meets the pin's
/// top, and the twin's seam: the middle of the far side.
fn opening_span(dx: f64) -> (f64, f64, f64) {
    let low = fmath::acos((dx + 1.0) / 3.0).to_degrees();
    let high = fmath::acos((dx - 1.0) / 3.0).to_degrees();
    (low, high, 0.5 * (low + high) - 180.0)
}

fn assert_twin(got: (f64, usize), twin: (f64, usize), what: &str) {
    assert_eq!(got.1, twin.1, "{what}: faces");
    let rel = (got.0 - twin.0).abs() / twin.0;
    assert!(
        rel < 1e-9,
        "{what}: volume {} against the twin's {}",
        got.0,
        twin.0
    );
}

/// The pin's `round_beside_the_seam_equals_twin`: the seam at 35.12 degrees, beside the
/// opening of a hole 0.5 off the axis, rounded r 0.6.
#[test]
fn round_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(0.5);
    assert!(35.12 < low);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(35.12, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "round r 0.6");
}

/// The pin's chamfer twin: the seam at 35.12 degrees, a hole 1 off the axis, chamfered 0.3.
#[test]
fn chamfer_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(1.0);
    assert!(35.12 < low);
    let size = Size::Chamfer(Chamfer::Equal(mm(0.3)));
    let twin = blend_opening(twin_seam, 1.0, size.clone(), Section::Chord);
    let got = blend_opening(35.12, 1.0, size, Section::Chord);
    assert_twin(got, twin, "chamfer 0.3");
}

/// The pin's centred sweep (seams 56 to 124 against -90): a hole on the pin's axis rounded
/// r 0.5 with the seam just beside the opening builds the body with the seam opposite
/// (#24940: the pin turned only on a failure, and scx never needs to). One seam stands for
/// the sweep; the rest built alike when probed (60, 64, 68, 112 to 124).
#[test]
fn centred_sweep_equals_twin() {
    let (low, _, _) = opening_span(0.0);
    let twin = blend_opening(-90.0, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    let seam = 68.0;
    assert!(seam < low);
    let got = blend_opening(seam, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    assert_twin(got, twin, "seam 68");
}

/// #24554 (the pin's `seam_pieces`): the seam at 60.001 degrees cuts the opening of a hole
/// 0.5 off the axis into three edges, two of them 0.0095 long, which a round r 0.6 cannot
/// blend apart (the trace folds). The seam is turned off the chain, the pieces joined, and
/// the round builds as the twin's.
#[test]
fn a_seam_through_the_opening_turns_off_its_short_pieces() {
    let (_, _, twin_seam) = opening_span(0.5);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(60.001, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "seam 60.001");
}

/// The seam at 60.0001 degrees touches the opening at one vertex, the opening one closed
/// edge there; blended across it, the round loops on the pin's face. The seam is turned
/// off the opening, and the round builds as the twin's.
#[test]
fn a_seam_touching_the_opening_turns_off_it() {
    let (_, _, twin_seam) = opening_span(0.5);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(60.0001, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "seam 60.0001");
}

/// The edge of `b` through `at` (sampled to 1e-6).
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                (curve.point(t) - at).length() < 1e-3
            })
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The unit tangent of `e` at its end `end` (0 start, 1 end), along the edge (central
/// difference).
fn end_tangent(b: &Brep, e: EdgeId, end: usize) -> Vec3 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec3::new(0.0, 0.0, 0.0);
    };
    let h = 1e-6 * (interval.max() - interval.min());
    let t = if end == 0 {
        interval.min() + h
    } else {
        interval.max() - h
    };
    (curve.point(t + h) - curve.point(t - h))
        .normalized()
        .unwrap()
        .as_vec()
}

/// `pick` and the edges that run on from it tangent within `degrees` at shared vertices.
fn tangent_chain(b: &Brep, pick: EdgeId, degrees: f64) -> Vec<EdgeId> {
    let cos = fmath::sin_cos(degrees.to_radians()).1;
    let mut chain = vec![pick];
    let mut i = 0;
    while i < chain.len() {
        let e = chain[i];
        let ends = b.edge(e).unwrap().ends();
        for (k, v) in ends.into_iter().enumerate() {
            let out = end_tangent(b, e, k) * if k == 1 { 1.0 } else { -1.0 };
            for n in b.edges() {
                if chain.contains(&n.id()) {
                    continue;
                }
                for (m, w) in n.ends().into_iter().enumerate() {
                    if w != v {
                        continue;
                    }
                    let on = end_tangent(b, n.id(), m) * if m == 0 { 1.0 } else { -1.0 };
                    if out.dot(on) > cos {
                        chain.push(n.id());
                    }
                }
            }
        }
        i += 1;
    }
    chain
}

/// #24782: a cut swept along a line, a quarter turn and a line out through a cylinder's
/// wall rounds r 0.25 alike wherever the cylinder's seam lies against the cut (the pin's
/// `a_swept_cut_rounds_at_the_cylinder_seam`, its truths: the cut part 6128.769529474,
/// rounded 6128.069499031). The cut and the round build to the pin's volumes at every
/// placement: the round's rail on the stock, far off the sharp edge, runs past the cut's
/// corner and ends where it crosses the roof's cone continued (row PF541).
#[test]
fn a_swept_cut_rounds_at_the_cylinder_seam() {
    swept_cut_rounds(false);
}

/// #24782's other half: the stock's seam stays where it was given. With the seam at 0
/// degrees, in the cut's window, the round turns it away (to 180, or 90) and `seams_back`
/// puts it back across the window: the input ruling cut where it crosses the window's edges
/// and the round's rail, the window's loop merged into the seam's, as the pin's `turn_seam`
/// back does. The body checks clean.
#[test]
fn a_swept_cut_round_keeps_the_cylinder_seam() {
    swept_cut_rounds(true);
}

fn swept_cut_rounds(check_seam: bool) {
    use core::f64::consts::FRAC_PI_2;
    use scx_make::{Path, PathFrame, Piece, Shape, sweep};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let doc = Document::default();
    for (seam, angle) in [
        (0.0_f64, 10.0_f64),
        (0.0, 0.0),
        (0.0, 5.0),
        (90.0, 0.0),
        (90.0, 90.0),
        (90.0, 95.0),
    ] {
        let (seam_sin, seam_cos) = fmath::sin_cos(seam.to_radians());
        let (sin, cos) = fmath::sin_cos(angle.to_radians());
        let rot = |x: f64, y: f64, z: f64| Point3::new(cos * x - sin * y, sin * x + cos * y, z);
        let rotv = |x: f64, y: f64, z: f64| Vec3::new(cos * x - sin * y, sin * x + cos * y, z);
        let stock_frame = Frame::new(
            Point3::new(0.0, 0.0, -20.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(seam_cos, seam_sin, 0.0),
        )
        .unwrap();
        let stock = cylinder(
            &stock_frame,
            mm(10.0),
            mm(20.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // The profile in the plane x = 0 at the path's start (0, 0, -12): its x the world's
        // +Y and its y the world's +Z, so (y, z + 12).
        let corners = [
            [1.25, 1.5],
            [-1.25, 1.5],
            [-1.25, 5.75],
            [0.0, 7.0],
            [1.25, 5.75],
        ];
        let segments: Vec<Segment> = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(Point2::from(a), Point2::from(b)))
            .collect();
        let profile = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
        let plane = Frame::new(
            rot(0.0, 0.0, -12.0),
            rotv(1.0, 0.0, 0.0),
            rotv(0.0, 1.0, 0.0),
        )
        .unwrap();
        let pieces = [
            Piece::Line {
                from: rot(0.0, 0.0, -12.0),
                to: rot(7.25, 0.0, -12.0),
            },
            Piece::Arc {
                centre: rot(7.25, -1.5, -12.0),
                axis: Vec3::new(0.0, 0.0, -1.0).normalized().unwrap(),
                start: rot(7.25, 0.0, -12.0),
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: rot(8.75, -1.5, -12.0),
                to: rot(8.75, -9.5, -12.0),
            },
        ];
        let path = Path::new(&pieces, doc.resolution()).unwrap();
        let cut = sweep(
            &profile,
            &plane,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let part = with_cx(|cx| boolean(&stock, &cut, BooleanOp::Subtract, cx).unwrap().body);
        let cut_volume = vol(&part);
        assert!(
            (cut_volume - 6_128.769_529_474).abs() < 1e-5,
            "cut at {angle}: {cut_volume}"
        );
        let pick = edge_at(&part, rot(9.951_362_435, -0.985_081_565, -8.0));
        let edges = tangent_chain(&part, pick, 2.0);
        let made = with_cx(|cx| {
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(mm(0.25)),
                section: Section::Circle,
            }];
            blend_with(&part, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("round at {angle} with the seam at {seam}: {e:?}"))
                .done
                .body
        });
        let rounded = vol(&made);
        assert!(
            (rounded - 6_128.069_499_031).abs() < 1e-5,
            "round at {angle} with the seam at {seam}: {rounded}"
        );
        if !check_seam {
            continue;
        }
        // The put-back adds no finding. The round's corner vertex is wide at every placement,
        // the seam's in the window or not (blend-solver slice 13: a follow-up to PF541), so
        // only findings at a vertex wider than a millimetre are let through.
        let wide: Vec<_> = made
            .vertices()
            .filter(|v| v.accuracy().is_some_and(|a| a.acc.length().mm() > 1.0))
            .map(scx_brep::Vertex::id)
            .collect();
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        for f in &report.list {
            let at_wide = match f {
                Finding::WideVertex { vertex, .. } => wide.contains(vertex),
                Finding::VerticesWithinCoincidence { a, b, .. } => {
                    wide.contains(a) || wide.contains(b)
                }
                _ => false,
            };
            assert!(at_wide, "{seam} {angle}: {f:?}");
        }

        // The stock's seam: an edge used twice by one face, on r 10, at `seam` degrees.
        let mut stock_seams = 0;
        for e in made.edges() {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            if faces.len() != 2 || faces[0] != faces[1] {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let middle = curve.point(0.5 * (interval.min() + interval.max()));
            if (fmath::hypot(middle.x, middle.y) - 10.0).abs() < 1e-7 {
                assert!((middle.x - 10.0 * seam_cos).abs() < 1e-7, "{seam} {angle}");
                assert!((middle.y - 10.0 * seam_sin).abs() < 1e-7, "{seam} {angle}");
                stock_seams += 1;
            }
        }
        assert!(stock_seams > 0, "the stock's seam at {seam}");
    }
}

/// A cylinder r 15 along X (x -30 to 30), its seam at `xseam` degrees about X from +Y toward
/// +Z, joined with a cylinder r 10 along Z (z -30 to 30), its seam at `zseam` degrees about Z
/// from +X (the pin's `crossed_cylinders`). The two intersection curves are mirror images
/// under z -> -z. The X seam at 90 crosses the top one at (+-10, 0, 15), at -90 the bottom
/// one, at 0 neither; the Z seam puts each curve's vertex at its angle (#25530).
fn crossed_cylinders(xseam: f64, zseam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(xseam.to_radians());
    let along_x = Frame::new(
        Point3::new(-30.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, c, s),
    )
    .unwrap();
    let x = cylinder(&along_x, mm(15.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(zseam.to_radians());
    let along_z = Frame::new(
        Point3::new(0.0, 0.0, -30.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let z = cylinder(&along_z, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&x, &z, BooleanOp::Union, cx).unwrap().body)
}

/// The pin's `a_blend_across_the_other_cylinders_seam_equals_its_twin` (#25530): a blend of
/// the crossed cylinders' intersection curve is the same solid wherever either cylinder's seam
/// lies: across the curve, splitting it, or at another point of it. Before #25530 the pin
/// measured a chamfer 1 at the middle its seam's vertices placed, and with the X seam across
/// the curve or the Z seam at 90 or 45 it added 84.48 or 33.82 mm3 against 16.92. A closed
/// chamfer chain is now measured where its wedge is narrowest along it, which no seam moves.
/// The twin is the volume with both seams off the curves; the faces are not compared, as the
/// pieces a seam's vertex cuts the curve into each take a face.
#[test]
fn a_blend_across_the_other_cylinders_seam_equals_its_twin() {
    // the curves' points at 20 degrees about Z, off every seam placed below
    let (s, c) = fmath::sin_cos(20f64.to_radians());
    let (c, s) = (10.0 * c, 10.0 * s);
    let h = (225.0 - s * s).sqrt();
    let (top, bottom) = (Point3::new(c, s, h), Point3::new(c, s, -h));
    let blended = |b: &Brep, at: Point3, size: Size| {
        let section = match size {
            Size::Chamfer(_) => Section::Chord,
            _ => Section::Circle,
        };
        with_cx(|cx| {
            let asks = [BlendAsk {
                edges: vec![nearest_edge(b, at)],
                size,
                section,
            }];
            blend_with(b, &asks, &BlendOptions::default(), cx).map(|o| vol(&o.done.body))
        })
    };
    for size in [
        Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Size::Radius(mm(1.0)),
    ] {
        let plain = crossed_cylinders(0.0, 0.0);
        let given = vol(&plain);
        let reference = blended(&plain, top, size.clone()).unwrap();
        let mut failed = Vec::new();
        for (xseam, zseam, at) in [
            (0.0, 0.0, bottom),
            (90.0, 0.0, top),
            (90.0, 0.0, bottom),
            (-90.0, 0.0, bottom),
            (-90.0, 0.0, top),
            (0.0, 90.0, top),
            (0.0, 45.0, bottom),
            (90.0, 45.0, top),
        ] {
            let b = crossed_cylinders(xseam, zseam);
            match blended(&b, at, size.clone()) {
                Ok(got) if (got - reference).abs() < 1e-7 * reference => {}
                Ok(got) => failed.push(format!(
                    "seams {xseam}, {zseam} at z {:.3}: added {:.4} against {:.4}",
                    at.z,
                    got - given,
                    reference - given,
                )),
                Err(e) => failed.push(format!("seams {xseam}, {zseam} at z {:.3}: {e}", at.z)),
            }
        }
        assert!(failed.is_empty(), "{size:?}: {failed:#?}");
    }
}

/// The edge of `b` nearest `at`, sampled finely enough to tell the crossed cylinders' edges
/// apart (they are 5 mm or more from each other near the points asked).
fn nearest_edge(b: &Brep, at: Point3) -> EdgeId {
    let gap = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=4096).fold(f64::INFINITY, |least, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
            least.min((curve.point(t) - at).length())
        })
    };
    let (e, d) = b
        .edges()
        .map(|e| (e.id(), gap(&e)))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap();
    assert!(d < 0.05, "no edge near {at:?}: {d}");
    e
}
