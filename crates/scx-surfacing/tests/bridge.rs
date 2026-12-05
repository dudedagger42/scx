// Written for solidcorex. Apache-2.0.
//! Bridges, boundary patches and boundary surfaces (`scx_surfacing::bridge`, research 88
//! PT37), judged against closed forms: planar bridges, a circle held to G2, ruled and Hermite
//! blends between block edges, the Coons and Gordon sheets of straight curves, and the pin's
//! refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_make::{EndOrder, Made, SectionFrame};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surfacing::bridge::{
    Boundary, BoundaryCurve, BridgeError, BridgeUnsupported, Bridged, ChainSide, CurveSource,
    blend_between, boundary_join, boundary_patch, boundary_surface, loft_blend,
};
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn at_point(q: Point3, x: f64, y: f64, z: f64, tol: f64) {
    assert!(
        q.distance(p(x, y, z)) <= tol,
        "{q:?} against ({x}, {y}, {z})"
    );
}

/// The surface of the sheet's one face, at `(u, v)`.
fn on(made: &Made<FaceId>, u: f64, w: f64) -> Point3 {
    let f = made.body.face(made.faces).unwrap();
    let Surface::Nurbs(s) = f.surface() else {
        panic!("not a NURBS face")
    };
    Point3::from_array(s.point([u, w], [Approach::Above; 2]).unwrap())
}

/// A bridge's surface at `(u, v)`.
fn at(out: &Bridged, u: f64, w: f64) -> Point3 {
    Point3::from_array(out.surface.point([u, w], [Approach::Above; 2]).unwrap())
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Stations along a straight run from `a` to `b`, leaving in `leave` with `bend`.
fn run(a: Point3, b: Point3, n: usize, leave: Vec3, bend: Vec3) -> Vec<SectionFrame> {
    (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            SectionFrame {
                p: p(
                    a.x + (b.x - a.x) * t,
                    a.y + (b.y - a.y) * t,
                    a.z + (b.z - a.z) * t,
                ),
                leave,
                bend,
                bend_change: v(0.0, 0.0, 0.0),
            }
        })
        .collect()
}

// ---- boundary patches ----

#[test]
fn a_g1_bridge_between_parallel_lines_is_their_plane() {
    let a = Boundary {
        frames: run(
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 0.0),
            9,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G1,
    };
    let b = Boundary {
        frames: run(
            p(0.0, 10.0, 0.0),
            p(10.0, 10.0, 0.0),
            9,
            v(0.0, -1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G1,
    };
    let out = boundary_patch(&[a, b], 0.0, 9, &mut PlainCx::new().cx(&doc())).unwrap();
    for (u, w) in [(0.0, 0.0), (0.5, 0.25), (0.3, 0.9), (1.0, 1.0)] {
        let q = at(&out, u, w);
        near(q.z, 0.0, 1e-9);
        near(q.x, 10.0 * w, 1e-9);
    }
    near(at(&out, 0.5, 0.5).y, 5.0, 1e-9);
    near(area_of(&out.made.as_ref().unwrap().body), 100.0, 1e-6);
    assert!(out.through < 1e-9);
}

#[test]
fn a_g2_bridge_holds_the_tangent_and_curvature_of_a_circle_at_both_ends() {
    // the circle x^2 + (z - r)^2 = r^2 left at the origin along +x and arrived at, from the
    // other boundary, at angle phi: tangent, curvature vector (centre - p) / r^2
    let (r, phi) = (10.0_f64, 0.6_f64);
    let n = 9;
    let a_frames = run(
        p(0.0, 0.0, 0.0),
        p(0.0, 8.0, 0.0),
        n,
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0 / r),
    );
    let end = p(r * phi.sin(), 0.0, r * (1.0 - phi.cos()));
    let b_frames = run(
        end,
        p(end.x, 8.0, end.z),
        n,
        v(-phi.cos(), 0.0, -phi.sin()),
        v(-phi.sin() / r, 0.0, phi.cos() / r),
    );
    let out = boundary_patch(
        &[
            Boundary {
                frames: a_frames,
                order: EndOrder::G2,
            },
            Boundary {
                frames: b_frames,
                order: EndOrder::G2,
            },
        ],
        0.0,
        n,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    at_point(at(&out, 0.0, 0.5), 0.0, 4.0, 0.0, 1e-9);
    at_point(at(&out, 1.0, 0.5), end.x, 4.0, end.z, 1e-9);
    // the section curve leaves each end along its tangent with the circle's curvature: from a
    // point a small step in, `2 (d . n) / (d . t)^2` is the curvature, to the step's order
    for (u0, du, tangent, normal) in [
        (0.0, 1.0, v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0)),
        (
            1.0,
            -1.0,
            v(-phi.cos(), 0.0, -phi.sin()),
            v(-phi.sin(), 0.0, phi.cos()),
        ),
    ] {
        let q0 = at(&out, u0, 0.5);
        let curvature = |h: f64| {
            let d = at(&out, u0 + du * h, 0.5) - q0;
            2.0 * d.dot(normal) / d.dot(tangent).powi(2)
        };
        let k = 2.0 * curvature(5e-4) - curvature(1e-3);
        near(k, 1.0 / r, 2e-3);
        let d = at(&out, u0 + du * 1e-4, 0.5) - q0;
        near(d.dot(normal) / d.dot(tangent), 0.0, 1e-3);
    }
}

#[test]
fn a_patch_refuses_what_the_pin_refuses() {
    let line = |y: f64, order| Boundary {
        frames: run(
            p(0.0, y, 0.0),
            p(10.0, y, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order,
    };
    let two = [line(0.0, EndOrder::G1), line(10.0, EndOrder::G1)];
    assert!(
        boundary_patch(&two[..1], 0.0, 5, &mut PlainCx::new().cx(&doc()))
            .is_err_and(|e| e == BridgeError::BoundaryCount(1))
    );
    assert_eq!(
        boundary_patch(&two, 0.0, 1, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::Samples(1)
    );
    for c in [4.0, -1.0, f64::NAN] {
        assert!(matches!(
            boundary_patch(&two, c, 5, &mut PlainCx::new().cx(&doc())),
            Err(BridgeError::Crown(_))
        ));
    }
    assert!(matches!(
        boundary_patch(&two, 0.0, 6, &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::StationCount {
            boundary: 0,
            count: 5,
            samples: 6
        })
    ));
    let mut nan = two.clone();
    nan[1].frames[2].p.x = f64::NAN;
    assert_eq!(
        boundary_patch(&nan, 0.0, 5, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NotFinite { boundary: 1 }
    );
    let mut noleave = two.clone();
    noleave[0].frames[1].leave = v(0.0, 0.0, 0.0);
    assert_eq!(
        boundary_patch(&noleave, 0.0, 5, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NoLeave { boundary: 0 }
    );
    let point = Boundary {
        frames: run(
            p(1.0, 1.0, 0.0),
            p(1.0, 1.0, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        ),
        order: EndOrder::G0,
    };
    assert_eq!(
        boundary_patch(
            &[two[0].clone(), point],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        )
        .unwrap_err(),
        BridgeError::NoLength { boundary: 1 }
    );
    // three boundaries running on into one another: the pin's Gregory corner, refused by name
    let tri = |a: Point3, b: Point3| Boundary {
        frames: run(a, b, 5, v(0.0, 1.0, 0.0), v(0.0, 0.0, 0.0)),
        order: EndOrder::G0,
    };
    let (x, y, z) = (p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0), p(5.0, 8.0, 0.0));
    assert_eq!(
        boundary_patch(
            &[tri(x, y), tri(y, z), tri(z, x)],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        )
        .unwrap_err(),
        BridgeError::Unsupported(BridgeUnsupported::GregoryCorner { sides: 3 })
    );
    // and a loop that does not close
    assert!(matches!(
        boundary_patch(
            &[tri(x, y), tri(y, z), tri(p(0.0, 5.0, 0.0), x)],
            0.0,
            5,
            &mut PlainCx::new().cx(&doc())
        ),
        Err(BridgeError::LoopGap { boundary: 1, .. })
    ));
}

#[test]
fn a_loft_blend_passes_through_every_section() {
    let sec = |y: f64| {
        run(
            p(0.0, y, 0.0),
            p(10.0, y, 0.0),
            5,
            v(0.0, 1.0, 0.0),
            v(0.0, 0.0, 0.0),
        )
    };
    let out = loft_blend(
        &[sec(0.0), sec(3.0), sec(10.0)],
        [EndOrder::G0, EndOrder::G0],
        [0.0, 0.0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    for (u, y) in [(0.0, 0.0), (0.5, 3.0), (1.0, 10.0)] {
        for w in [0.0, 0.3, 1.0] {
            let q = at(&out, u, w);
            near(q.y, y, 1e-9);
            near(q.z, 0.0, 1e-9);
            near(q.x, 10.0 * w, 1e-9);
        }
    }
}

// ---- blends between chains ----

fn slab(x: f64, h: f64) -> Brep {
    block(
        &Frame::new(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        [10.0, 10.0, h].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

fn side<'a>(body: &'a Brep, edge: &'a EdgeId, order: EndOrder) -> ChainSide<'a> {
    ChainSide {
        body,
        chain: std::slice::from_ref(edge),
        order,
        align: None,
        seam: None,
    }
}

/// The edge of `b` whose ends are both on the plane `axis = value`... picked by its middle.
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| {
            let mids: Vec<_> = b
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        Some(curve.point(0.5 * (interval.min() + interval.max())))
                    }
                    EdgeShape::Collapsed => None,
                })
                .collect();
            panic!("no edge through {at:?}: middles {mids:?}")
        })
        .id()
}

/// The edges of `b` lying in the plane `z = h`, run on from one another.
fn rim(b: &Brep, h: f64) -> Vec<EdgeId> {
    let flat: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve.point(interval.min()).z == h && curve.point(interval.max()).z == h
            }
            EdgeShape::Collapsed => false,
        })
        .collect();
    assert_eq!(flat.len(), 4);
    let mut out = vec![flat[0].id()];
    let mut end = flat[0].ends()[1];
    while out.len() < 4 {
        let next = flat
            .iter()
            .find(|e| !out.contains(&e.id()) && e.ends().contains(&end))
            .unwrap();
        end = if next.ends()[0] == end {
            next.ends()[1]
        } else {
            next.ends()[0]
        };
        out.push(next.id());
    }
    out
}

#[test]
fn a_ruled_blend_between_two_edges_is_the_strip_between_them() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let (ea, eb) = (
        edge_at(&a, p(10.0, 5.0, 10.0)),
        edge_at(&b, p(20.0, 5.0, 5.0)),
    );
    let out = blend_between(
        &side(&a, &ea, EndOrder::G0),
        &side(&b, &eb, EndOrder::G0),
        [0.0, 0.0],
        9,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(!out.closed);
    // a strip from z = 10 down to z = 5 across 10 in x: sqrt(10^2 + 5^2) by 10
    near(
        area_of(&out.blend.made.as_ref().unwrap().body),
        10.0 * 125.0_f64.sqrt(),
        1e-6,
    );
    let m = at(&out.blend, 0.5, 0.5);
    at_point(m, 15.0, 5.0, 7.5, 1e-9);
}

#[test]
fn a_g1_blend_leaves_each_top_face_flat_and_meets_halfway() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let (ea, eb) = (
        edge_at(&a, p(10.0, 5.0, 10.0)),
        edge_at(&b, p(20.0, 5.0, 5.0)),
    );
    let out = blend_between(
        &side(&a, &ea, EndOrder::G1),
        &side(&b, &eb, EndOrder::G1),
        [0.0, 0.0],
        9,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // symmetric in x and z about the middle (15, 7.5): every station is on the S-curve's centre
    for w in [0.0, 0.3, 1.0] {
        let q = at(&out.blend, 0.5, w);
        at_point(q, 15.0, 10.0 * w, 7.5, 1e-6);
        // near its ends it runs flat along the top faces
        near(at(&out.blend, 0.02, w).z, 10.0, 0.01);
        near(at(&out.blend, 0.98, w).z, 5.0, 0.01);
    }
}

#[test]
fn two_closed_rims_pair_corner_to_corner_whichever_way_they_run() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let ra = rim(&a, 10.0);
    let mut rb = rim(&b, 5.0);
    for reversed in [false, true] {
        if reversed {
            rb.reverse();
        }
        let sa = ChainSide {
            body: &a,
            chain: &ra,
            order: EndOrder::G0,
            align: None,
            seam: None,
        };
        let sb = ChainSide {
            body: &b,
            chain: &rb,
            order: EndOrder::G0,
            align: None,
            seam: None,
        };
        let out = blend_between(&sa, &sb, [0.0, 0.0], 17, &mut PlainCx::new().cx(&doc())).unwrap();
        assert!(out.closed);
        // The tube has its sheet, one face with a seam: its area is the ruled strip between the
        // rims. Each side of the square moves by (20, 0, -5), so a side along x adds
        // |x cross d| = 5 a mm and a side along y 20.6155 a mm: 2 * 10 * 5 + 2 * 10 * sqrt(425)
        // (the cubic through the stations overshoots a little at each corner).
        let made = out.blend.made.as_ref().unwrap();
        let strip = 20.0 * 5.0 + 20.0 * (20.0f64 * 20.0 + 5.0 * 5.0).sqrt();
        assert!(
            (area_of(&made.body) - strip).abs() < 0.04 * strip,
            "{} vs {strip}",
            area_of(&made.body)
        );
        assert_eq!(made.body.faces().len(), 1);
        // every station of the first rim meets its partner 20 along x and 5 down: no twist
        for w in [0.0, 0.1, 0.35, 0.5, 0.8] {
            let (q0, q1) = (at(&out.blend, 0.0, w), at(&out.blend, 1.0, w));
            at_point(q1, q0.x + 20.0, q0.y, q0.z - 5.0, 1e-6);
        }
    }
}

#[test]
fn a_blend_refuses_what_the_pin_refuses() {
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 5.0));
    let ea = edge_at(&a, p(10.0, 5.0, 10.0));
    let eb = edge_at(&b, p(20.0, 5.0, 5.0));
    let ra = rim(&a, 10.0);
    let sa = side(&a, &ea, EndOrder::G0);
    let sb = side(&b, &eb, EndOrder::G0);
    assert_eq!(
        blend_between(&sa, &sb, [0.0, 0.0], 4, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::BetweenStations(4)
    );
    let mut bad = sb;
    bad.seam = Some(p(f64::NAN, 0.0, 0.0));
    assert_eq!(
        blend_between(&sa, &bad, [0.0, 0.0], 9, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::AlignSeam
    );
    let closed = ChainSide {
        body: &a,
        chain: &ra,
        order: EndOrder::G0,
        align: None,
        seam: None,
    };
    assert_eq!(
        blend_between(&closed, &sb, [0.0, 0.0], 9, &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::ClosedOpen
    );
}

// ---- boundary surfaces ----

fn pts(points: &[(f64, f64, f64)]) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Points(points.iter().map(|&(x, y, z)| p(x, y, z)).collect()),
        order: EndOrder::G0,
        strength: 1.0,
    }
}

fn surface(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Result<Made<FaceId>, BridgeError> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc()))?;
    assert_eq!(m.faces.basis, None, "a G0 surface is proved");
    Ok(Made {
        body: m.body,
        faces: m.faces.face,
    })
}

#[test]
fn four_straight_curves_make_a_coons_rectangle() {
    let us = [
        pts(&[(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)]),
        pts(&[(0.0, 6.0, 0.0), (10.0, 6.0, 0.0)]),
    ];
    let vs = [
        pts(&[(0.0, 0.0, 0.0), (0.0, 6.0, 0.0)]),
        pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]),
    ];
    let made = surface(&us, &vs).unwrap();
    near(area_of(&made.body), 60.0, 1e-8);
    let q = on(&made, 0.5, 0.5);
    at_point(q, 5.0, 3.0, 0.0, 1e-9);
}

#[test]
fn a_grid_of_curves_makes_a_gordon_plane() {
    let hs: Vec<BoundaryCurve> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&y| pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]))
        .collect();
    let vs: Vec<BoundaryCurve> = [0.0, 5.0, 10.0]
        .iter()
        .map(|&x| pts(&[(x, 0.0, 0.0), (x, 10.0, 0.0)]))
        .collect();
    let made = surface(&hs, &vs).unwrap();
    near(area_of(&made.body), 100.0, 1e-7);
}

#[test]
fn a_boundary_surface_refuses_what_it_does_not_build_by_name() {
    let line = || pts(&[(0.0, 0.0, 0.0), (10.0, 0.0, 0.0)]);
    let other = || pts(&[(0.0, 5.0, 0.0), (10.0, 5.0, 0.0)]);
    assert_eq!(
        surface(&[line()], &[line(), other()]).unwrap_err(),
        BridgeError::Curves { us: 1, vs: 2 }
    );
    let mut g1 = line();
    g1.order = EndOrder::G1;
    // Points have no face to hold against.
    assert_eq!(
        surface(&[g1.clone(), other()], &[line(), other()]).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    // Held curves both ways are built (#23840): the points still have no face.
    assert_eq!(
        surface(&[g1.clone(), other()], &[g1, other()]).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    assert!(matches!(
        surface(&[pts(&[(0.0, 0.0, 0.0)]), other()], &[line(), other()]),
        Err(BridgeError::Points { curve: 0 })
    ));
}

fn rectangle(x0: f64, x1: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let plane = scx_surface::Plane::new(
        Frame::new(p(x0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, x1 - x0).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_join_sews_sheets_that_share_an_edge_and_refuses_those_that_do_not() {
    let (a, b) = (rectangle(0.0, 10.0), rectangle(10.0, 20.0));
    let joined = with_cx(|cx| boundary_join(&a, &b, cx)).unwrap();
    near(area_of(&joined), 120.0, 1e-7);
    let apart = rectangle(30.0, 40.0);
    assert_eq!(
        with_cx(|cx| boundary_join(&a, &apart, cx)).unwrap_err(),
        BridgeError::NoSharedEdge
    );
}

fn box_at(x: f64, y: f64) -> Brep {
    block(
        &Frame::new(p(x, y, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        [10.0, 8.0, 6.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

/// The top-front edge, the front-right upright and the bottom-right edge of the block at `(x, y)`:
/// no one face bounds all three.
fn three_faces(b: &Brep, x: f64, y: f64) -> Vec<EdgeId> {
    vec![
        edge_at(b, p(x + 5.0, y, 6.0)),
        edge_at(b, p(x + 10.0, y, 3.0)),
        edge_at(b, p(x + 10.0, y + 4.0, 0.0)),
    ]
}

#[test]
fn a_blend_between_chains_along_several_faces_builds() {
    let (a, b) = (box_at(0.0, 0.0), box_at(20.0, 16.0));
    let (ca, cb) = (three_faces(&a, 0.0, 0.0), three_faces(&b, 20.0, 16.0));
    let side = |body, chain: &'static [EdgeId]| ChainSide {
        body,
        chain,
        order: EndOrder::G0,
        align: None,
        seam: None,
    };
    let (ca, cb): (&'static [EdgeId], &'static [EdgeId]) = (
        Box::leak(ca.into_boxed_slice()),
        Box::leak(cb.into_boxed_slice()),
    );
    let out = blend_between(
        &side(&a, ca),
        &side(&b, cb),
        [0.0, 0.0],
        25,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(!out.closed);
    // The first boundary runs from the chain's start to its end, and meets its partner chain
    // station by station: the chains differ by (20, 16, 0).
    at_point(at(&out.blend, 0.0, 0.0), 0.0, 0.0, 6.0, 1e-6);
    at_point(at(&out.blend, 0.0, 1.0), 10.0, 8.0, 0.0, 1e-6);
    at_point(at(&out.blend, 1.0, 0.0), 20.0, 16.0, 6.0, 1e-6);
    at_point(at(&out.blend, 1.0, 1.0), 30.0, 24.0, 0.0, 1e-6);
    // Ruled between partners, each station moving by d = (20, 16, 0): the area is the integral
    // of |tangent x d| along the chain: the top-front edge (x, 10 long) gives 10 * 16, the
    // upright (down z, 6 long) 6 * |(16, -20, 0)| = 6 * sqrt(656), the bottom edge (y, 8 long) 8 * 20.
    let want = 160.0 + 6.0 * 656.0f64.sqrt() + 160.0;
    let made = out.blend.made.as_ref().unwrap();
    assert!(
        (area_of(&made.body) - want).abs() < 0.03 * want,
        "{} vs {want}",
        area_of(&made.body)
    );
}

fn chain_of(body: &Brep, edges: Vec<EdgeId>) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Chain {
            body: body.clone(),
            edges,
        },
        order: EndOrder::G0,
        strength: 1.0,
    }
}

#[test]
fn curves_in_one_direction_are_skinned() {
    // Three parallel lines of length 10 at y = 0, 4 and 10, z = 0: the skin is the plane z = 0,
    // x = 10 u, area 10 * 10, and every line is on it.
    let l = |y: f64| pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]);
    let out = surface(&[l(0.0), l(4.0), l(10.0)], &[]).unwrap();
    near(area_of(&out.body), 100.0, 1e-9);
    at_point(on(&out, 0.0, 0.0), 0.0, 0.0, 0.0, 1e-9);
    at_point(on(&out, 1.0, 1.0), 10.0, 10.0, 0.0, 1e-9);
    // The middle line is at the parameter 4 / 10 (chord length across).
    at_point(on(&out, 0.3, 0.4), 3.0, 4.0, 0.0, 1e-9);
    // A curve run the other way is turned to run with the rest.
    let back = pts(&[(10.0, 4.0, 0.0), (0.0, 4.0, 0.0)]);
    let out = surface(&[l(0.0), back, l(10.0)], &[]).unwrap();
    near(area_of(&out.body), 100.0, 1e-9);
    // Arcs of a quarter circle at heights 0 and 6 make the quarter cylinder: area (pi / 2) r h.
    let arc = |z: f64| {
        let pts: Vec<(f64, f64, f64)> = (0..=8)
            .map(|i| {
                let a = core::f64::consts::FRAC_PI_2 * f64::from(i) / 8.0;
                (3.0 * a.cos(), 3.0 * a.sin(), z)
            })
            .collect();
        pts
    };
    let cyl = surface(&[pts(&arc(0.0)), pts(&arc(6.0))], &[]).unwrap();
    let want = core::f64::consts::FRAC_PI_2 * 3.0 * 6.0;
    assert!(
        (area_of(&cyl.body) - want).abs() < 2e-3 * want,
        "{} vs {want}",
        area_of(&cyl.body)
    );
}

#[test]
fn a_side_of_several_edges_is_one_curve() {
    // The top-front edge and the front-right upright of two slabs 20 apart in x, each pair an
    // L (0,0,10) - (10,0,10) - (10,0,0) of two edges, lofted: the skin is ruled between the
    // two Ls, each point moving by (20, 0, 0). A piece along x adds nothing (its tangent is
    // along the move), the upright adds |(0, 0, -1) x (20, 0, 0)| = 20 a mm over 10 mm: 200. The
    // joint of the L is the middle of the chain's parameter.
    let (a, b) = (slab(0.0, 10.0), slab(20.0, 10.0));
    let l_a = chain_of(
        &a,
        vec![
            edge_at(&a, p(5.0, 0.0, 10.0)),
            edge_at(&a, p(10.0, 0.0, 5.0)),
        ],
    );
    let l_b = chain_of(
        &b,
        vec![
            edge_at(&b, p(25.0, 0.0, 10.0)),
            edge_at(&b, p(30.0, 0.0, 5.0)),
        ],
    );
    let out = surface(&[l_a, l_b], &[]).unwrap();
    near(area_of(&out.body), 200.0, 1e-9);
    at_point(on(&out, 0.0, 0.0), 0.0, 0.0, 10.0, 1e-9);
    at_point(on(&out, 0.5, 0.0), 10.0, 0.0, 10.0, 1e-9);
    at_point(on(&out, 1.0, 0.0), 10.0, 0.0, 0.0, 1e-9);
    at_point(on(&out, 0.5, 1.0), 30.0, 0.0, 10.0, 1e-9);
}

#[test]
fn a_point_side_makes_a_three_sided_patch() {
    // A quarter disc: the arc from (5, 0) to (0, 5) (a cubic through points of the circle), the
    // centre as a point, the two radii. Over the plane the patch is the sector: area 25 pi / 4
    // up to the arc's fit; the apex is a collapsed edge.
    let arc: Vec<(f64, f64, f64)> = (0..=16)
        .map(|i| {
            let a = core::f64::consts::FRAC_PI_2 * f64::from(i) / 16.0;
            (5.0 * a.cos(), 5.0 * a.sin(), 0.0)
        })
        .collect();
    let apex = BoundaryCurve {
        source: CurveSource::Point(p(0.0, 0.0, 0.0)),
        order: EndOrder::G0,
        strength: 1.0,
    };
    let x = pts(&[(5.0, 0.0, 0.0), (0.0, 0.0, 0.0)]);
    let y = pts(&[(0.0, 5.0, 0.0), (0.0, 0.0, 0.0)]);
    let out = surface(&[pts(&arc), apex], &[x, y]).unwrap();
    let want = 25.0 * core::f64::consts::PI / 4.0;
    assert!(
        (area_of(&out.body) - want).abs() < 2e-3 * want,
        "{} vs {want}",
        area_of(&out.body)
    );
    assert_eq!(out.body.faces().len(), 1);
    // Two points are no patch.
    let nope = BoundaryCurve {
        source: CurveSource::Point(p(f64::NAN, 0.0, 0.0)),
        order: EndOrder::G0,
        strength: 1.0,
    };
    assert!(matches!(
        surface(
            &[pts(&arc), nope],
            &[
                pts(&[(5.0, 0.0, 0.0), (0.0, 0.0, 0.0)]),
                pts(&[(0.0, 5.0, 0.0), (0.0, 0.0, 0.0)])
            ]
        ),
        Err(BridgeError::Points { curve: 1 })
    ));
}

// ---- G1 and G2 against an edge's face (row PT37c) ----

/// A flat sheet `x0..x1` by `0..6` at height `z`, its normal +z.
fn flat(x0: f64, x1: f64, z: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let plane = scx_surface::Plane::new(
        Frame::new(p(x0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, x1 - x0).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A quarter of a cylinder of radius `r` about the z axis, from `x` to `y` (angles 0 to
/// pi/2), 6 tall: its open edge at angle pi/2 is the line `x = 0, y = r`.
fn quarter(r: f64) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Sense;
    let cyl = scx_surface::Cylinder::new(
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        // The cylinder's u is arc length.
        Extent1d::new(0.0, core::f64::consts::FRAC_PI_2 * r).unwrap(),
        Extent1d::new(0.0, 6.0).unwrap(),
    ));
    face(
        &Surface::Cylinder(cyl),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn held(body: &Brep, at: Point3, order: EndOrder) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Edge {
            body: body.clone(),
            edge: edge_at(body, at),
        },
        order,
        strength: 1.0,
    }
}

fn held_surface(u: &[BoundaryCurve]) -> Made<FaceId> {
    held_network(u, &[])
}

/// A held surface that builds, without the import check: a strength near a fold leaves the
/// surface regular but nearly singular across a line, which the sampled health check calls a
/// fold (the pin's tests measure the section's slope instead).
fn held_near_fold(u: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, &[], &mut PlainCx::new().cx(&doc())).unwrap();
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

fn held_network(u: &[BoundaryCurve], w: &[BoundaryCurve]) -> Made<FaceId> {
    let m = boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_eq!(
        m.faces.basis.and_then(|b| b.owed()),
        Some(scx_num::cert::Owed::BoundaryContinuity)
    );
    let clean = with_cx(|cx| scx_check::check(&m.body, cx, scx_check::Scope::Import)).unwrap();
    assert!(clean.list.is_empty(), "{clean:?}");
    Made {
        body: m.body,
        faces: m.faces.face,
    }
}

/// The patch's unit normal and its normal curvature across (along `S_v`) at `(u, w)`.
fn across(made: &Made<FaceId>, u: f64, w: f64) -> (Vec3, f64) {
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let uv = scx_num::vector2d::Point2::new(u, w);
    let side = [Approach::Above; 2];
    let n = s.normal(uv, side).unwrap().as_vec();
    let sv = s.jet::<1>(uv, side).get(0, 1).unwrap();
    (n, s.normal_curvature(uv, side, sv).unwrap().along)
}

#[test]
fn a_loft_held_g1_between_two_flat_sheets_leaves_each_flat() {
    // Sheet A ends at x = 10 (z = 0), sheet B starts at x = 20 (z = 5): the G1 loft from A's
    // edge to B's leaves each with its normal, +-z; the G0 loft is the straight ramp between.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G1);
    let made = held_surface(&[ea.clone(), eb.clone()]);
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        for w in [0.0, 1.0] {
            let (n, _) = across(&made, u, w);
            assert!(
                n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
                "normal {n:?} at ({u}, {w})"
            );
        }
    }
    let ramp = surface(
        &[
            BoundaryCurve {
                order: EndOrder::G0,
                ..ea
            },
            BoundaryCurve {
                order: EndOrder::G0,
                ..eb
            },
        ],
        &[],
    )
    .unwrap();
    let (n, _) = across(&ramp, 0.5, 0.0);
    assert!(n.cross(v(0.0, 0.0, 1.0)).length() > 0.1, "{n:?}");
}

/// The fit across a held curve is refined only where it misses (the pin's #24605): a loft
/// from sheet A's edge to a line with a narrow bump near a quarter of the way along. The
/// derivative across follows the bump, so the spans there are split, while the far quarter,
/// where the neighbour is straight, keeps the start mesh's eighths. The patch still leaves A
/// flat along the whole edge.
#[test]
fn a_held_fit_is_refined_only_where_it_misses() {
    let a = flat(0.0, 10.0, 0.0);
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    // x = 20, z = 5, y from 0 to 6, pushed to x = 23 by the middle control point
    let knots = scx_nurbs::KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.25, 0.3, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let ys = [0.0, 0.6, 1.2, 1.5, 1.8, 2.4, 6.0];
    let pts: Vec<[f64; 3]> = ys
        .iter()
        .enumerate()
        .map(|(i, &y)| [if i == 3 { 23.0 } else { 20.0 }, y, 5.0])
        .collect();
    let bump = scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap();
    let nb = curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(bump)), 0.0, 1.0);
    let made = held_surface(&[ea, nb]);
    for i in 0..=64 {
        let u = f64::from(i) / 64.0;
        let (n, _) = across(&made, u, 0.0);
        assert!(
            n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
            "normal {n:?} at {u}"
        );
    }
    let f = made.body.face(made.faces).unwrap();
    let Surface::Nurbs(s) = f.surface() else {
        panic!("not a NURBS face");
    };
    let mut ku: Vec<f64> = s.knots(scx_nurbs_surface::ParamAxis::U).to_vec();
    ku.dedup();
    // the grading widens the spans by at most a factor two a span away from the bump; the
    // last quarter keeps the start mesh's eighths
    let far: Vec<f64> = ku.iter().copied().filter(|&x| x >= 0.75).collect();
    assert_eq!(far, [0.75, 0.875, 1.0], "{ku:?}");
    let near = ku
        .windows(2)
        .filter(|w| w[0] >= 0.1 && w[1] <= 0.4)
        .map(|w| w[1] - w[0])
        .fold(1.0_f64, f64::min);
    assert!(near <= 1.0 / 32.0, "{ku:?}");
    // fewer spans than equal spans of the finest width
    assert!(((ku.len() - 1) as f64) < 0.5 / near, "{ku:?}");
}

#[test]
fn a_loft_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge() {
    // The cylinder of radius 10 about z, its open edge the line x = 0, y = 10; the loft runs
    // from it to the line x = -12, y = 0. Held G2, the patch's normal at the edge is the
    // cylinder's (+-y) and its normal curvature across is the cylinder's, -1/R about the
    // outward normal; held G1 only the normal is.
    let r = 10.0;
    let c = quarter(r);
    let far = || pts(&[(-12.0, 0.0, 0.0), (-12.0, 0.0, 6.0)]);
    let check = |order: EndOrder| {
        let made = held_surface(&[held(&c, p(0.0, r, 3.0), order), far()]);
        let mut worst: f64 = 0.0;
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            let (n, bend) = across(&made, u, 0.0);
            assert!(n.cross(v(0.0, 1.0, 0.0)).length() <= 1e-6, "normal {n:?}");
            // The curvature about the outward normal +y.
            let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
            worst = worst.max((k + 1.0 / r).abs());
        }
        worst
    };
    let g2 = check(EndOrder::G2);
    assert!(g2 <= 1e-3 / r, "G2 curvature off by {g2}");
    let g1 = check(EndOrder::G1);
    assert!(g1 > 1e-2 / r, "G1 alone matched the curvature to {g1}");
}

#[test]
fn a_held_loft_refuses_what_has_no_face_or_more_than_one() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G0);
    // Points have no face.
    let mut g1 = pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]);
    g1.order = EndOrder::G1;
    assert_eq!(
        boundary_surface(&[g1, eb.clone()], &[], &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::NoFace { curve: 0 }
    );
    // An edge between two faces of a block.
    let blk = box_at(0.0, 0.0);
    let inner = held(&blk, p(10.0, 4.0, 6.0), EndOrder::G1);
    assert!(matches!(
        boundary_surface(&[inner, eb.clone()], &[], &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::Patch(scx_make::PatchError::Refused(
            scx_make::PatchRefusal::NotOpen { curve: 0 }
        )))
    ));
    // An inner curve of a loft.
    let mid = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let ends = || pts(&[(0.0, 20.0, 0.0), (6.0, 20.0, 0.0)]);
    assert_eq!(
        boundary_surface(&[ends(), mid, eb], &[], &mut PlainCx::new().cx(&doc())).unwrap_err(),
        BridgeError::InnerHeld { curve: 1 }
    );
    // G3 is not held.
    let g3 = held(&a, p(10.0, 3.0, 0.0), EndOrder::G3);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G0);
    assert!(matches!(
        boundary_surface(&[g3, eb], &[], &mut PlainCx::new().cx(&doc())),
        Err(BridgeError::Patch(scx_make::PatchError::Unsupported(
            scx_make::PatchUnsupported::AcrossOrder
        )))
    ));
}

// ---- G1 and G2 on a network (row PT37d) ----

/// A side along `curve` over `lo..hi`.
fn curve_side(curve: scx_curve::Curve, lo: f64, hi: f64) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(scx_make::PatchSide::new(
            curve,
            scx_num::extent1d::Extent1d::new(lo, hi).unwrap(),
        )),
        order: EndOrder::G0,
        strength: 1.0,
    }
}

/// The cubic from `(10, y, 0)` to `(20, y, 5)` level at both ends: `x` linear, `z` five
/// times the smoothstep.
fn s_curve(y: f64) -> BoundaryCurve {
    let knots = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let third = 10.0 / 3.0;
    let c = scx_nurbs::NurbsCurve::new(
        knots.unwrap(),
        vec![
            [10.0, y, 0.0],
            [10.0 + third, y, 0.0],
            [20.0 - third, y, 5.0],
            [20.0, y, 5.0],
        ],
        None,
    )
    .unwrap();
    curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(c)), 0.0, 1.0)
}

#[test]
fn a_network_held_g1_between_two_flat_sheets_leaves_each_flat() {
    // The two sheets of the loft test, with level S-curves across at y = 0 and y = 6: held
    // G1 both ways along x, the patch's normal on each held edge is +-z.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = held(&b, p(20.0, 3.0, 5.0), EndOrder::G1);
    // Coons (two each way), then Gordon through the S-curves' middle line as well.
    let mid = pts(&[(15.0, 0.0, 2.5), (15.0, 6.0, 2.5)]);
    for u in [vec![ea.clone(), eb.clone()], vec![ea, mid, eb]] {
        let made = held_network(&u, &[s_curve(0.0), s_curve(6.0)]);
        for i in 0..=8 {
            let u = f64::from(i) / 8.0;
            for w in [0.0, 1.0] {
                let (n, _) = across(&made, u, w);
                assert!(
                    n.cross(v(0.0, 0.0, 1.0)).length() <= 1e-6,
                    "normal {n:?} at ({u}, {w})"
                );
            }
        }
    }
}

/// The arc of the circle of radius `r` about z at height `z`, from angle pi/2 on by `turn`.
fn arc(r: f64, z: f64, turn: f64) -> BoundaryCurve {
    use scx_num::frame::Sense;
    let c = scx_curve::Circle::new(
        Frame::new(p(0.0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let start = core::f64::consts::FRAC_PI_2;
    curve_side(scx_curve::Curve::Circle(c), start, start + turn)
}

#[test]
fn a_network_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge() {
    // The cylinder of radius 10 continued past its open edge (x = 0, y = 10) by arcs at
    // z = 0 and z = 6 to the line at angle pi/2 + 0.6: held G2, the patch's normal at the
    // edge is the cylinder's and its normal curvature across is -1/R about the outward
    // normal, and the patch keeps to the cylinder.
    let (r, turn) = (10.0, 0.6);
    let c = quarter(r);
    let end = core::f64::consts::FRAC_PI_2 + turn;
    let (x, y) = (r * end.cos(), r * end.sin());
    let made = held_network(
        &[
            held(&c, p(0.0, r, 3.0), EndOrder::G2),
            pts(&[(x, y, 0.0), (x, y, 6.0)]),
        ],
        &[arc(r, 0.0, turn), arc(r, 6.0, turn)],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        let (n, bend) = across(&made, u, 0.0);
        assert!(n.cross(v(0.0, 1.0, 0.0)).length() <= 1e-6, "normal {n:?}");
        let k = bend * n.dot(v(0.0, 1.0, 0.0)).signum();
        assert!((k + 1.0 / r).abs() <= 1e-3 / r, "curvature {k} at {u}");
        for j in 0..=8 {
            let w = f64::from(j) / 8.0;
            let q = s.point(scx_num::vector2d::Point2::new(u, w));
            let off = (q.x.hypot(q.y) - r).abs();
            assert!(off <= 1e-3, "{off} off the cylinder at ({u}, {w})");
        }
    }
}

#[test]
fn a_held_network_refuses_what_the_pin_refuses() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let ea = || held(&a, p(10.0, 3.0, 0.0), EndOrder::G1);
    let eb = || held(&b, p(20.0, 3.0, 5.0), EndOrder::G2);
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let refused = |r| BridgeError::Patch(scx_make::PatchError::Refused(r));
    // A straight ramp across leaves the sheets at an angle.
    let ramp = |y: f64| pts(&[(10.0, y, 0.0), (20.0, y, 5.0)]);
    assert_eq!(
        run(&[ea(), eb()], &[ramp(0.0), ramp(6.0)]),
        refused(scx_make::PatchRefusal::CrossNotTangent { curve: 2 })
    );
    // The level S-curves meet B's flat sheet tangent but curved: held G2 against a plane.
    assert_eq!(
        run(&[ea(), eb()], &[s_curve(0.0), s_curve(6.0)]),
        refused(scx_make::PatchRefusal::CrossCurvature { curve: 2 })
    );
    // An inner held curve of a network.
    let mut inner = pts(&[(15.0, 0.0, 2.5), (15.0, 6.0, 2.5)]);
    inner.order = EndOrder::G1;
    assert_eq!(
        run(
            &[pts(&[(10.0, 0.0, 0.0), (10.0, 6.0, 0.0)]), inner, eb()],
            &[s_curve(0.0), s_curve(6.0)]
        ),
        BridgeError::InnerHeld { curve: 1 }
    );
}

/// The S-curve's sheet from `y = y0` to `y1` along the S-curve at `y = edge`: `z` five times
/// the smoothstep along `x` from 10 to 20, plus `lean (y - edge)` on the inner control points
/// (on all of them with `ends`): leaning across the S-curve, level at its ends unless `ends`.
fn s_sheet(y0: f64, y1: f64, edge: f64, lean: f64, ends: bool) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let cubic = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let linear = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    let third = 10.0 / 3.0;
    let mut points = Vec::new();
    for (i, (x, z)) in [
        (10.0, 0.0),
        (10.0 + third, 0.0),
        (20.0 - third, 5.0),
        (20.0, 5.0),
    ]
    .into_iter()
    .enumerate()
    {
        let k = if ends || (i == 1 || i == 2) {
            lean
        } else {
            0.0
        };
        for y in [y0, y1] {
            points.push([x, y, z + k * (y - edge)]);
        }
    }
    let s = NurbsSurface::new(
        cubic.unwrap(),
        linear.unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    ));
    face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_network_held_g1_both_ways_takes_each_face_s_tangent_plane() {
    // The flat sheets of the loft test hold the lines at x = 10 and x = 20; the S-curves'
    // own sheets beside y = 0 and y = 6 hold the S-curves (#23840). The faces meet the
    // corners level, so the patch is the S-curves' sheet continued: its normal on every held
    // edge is the face's.
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 0.0, false),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let line = |x: f64, z: f64, body: &Brep| held(body, p(x, 3.0, z), EndOrder::G1);
    let side = |y: f64, body: &Brep| held(body, p(15.0, y, 2.5), EndOrder::G1);
    let made = held_network(
        &[line(10.0, 0.0, &a), line(20.0, 5.0, &b)],
        &[side(0.0, &c), side(6.0, &d)],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let side2 = [Approach::Above; 2];
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        for (uv, want) in [
            // u runs along the lines (y), v across them (x)
            ((t, 0.0), Some(v(0.0, 0.0, 1.0))),
            ((t, 1.0), Some(v(0.0, 0.0, 1.0))),
            ((0.0, t), None),
            ((1.0, t), None),
        ] {
            let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
            let n = s.normal(uv, side2).unwrap().as_vec();
            // On the S-curves' edges the sheet's normal is (-z'(x), 0, 1) normalised.
            let want = want.unwrap_or_else(|| {
                let q = s.point(uv);
                let x = (q.x - 10.0) / 10.0;
                let slope = 5.0 * 6.0 * x * (1.0 - x) / 10.0;
                v(-slope, 0.0, 1.0).normalized().unwrap().as_vec()
            });
            assert!(n.cross(want).length() <= 1e-5, "normal {n:?} at {uv:?}");
        }
        for j in 0..=8 {
            let w = f64::from(j) / 8.0;
            let q = s.point(scx_num::vector2d::Point2::new(t, w));
            let x = (q.x - 10.0) / 10.0;
            let z = 5.0 * x * x * (3.0 - 2.0 * x);
            assert!(
                (q.z - z).abs() <= 1e-4,
                "{} off the sheet at ({t}, {w})",
                q.z - z
            );
        }
    }
}

#[test]
fn a_network_held_both_ways_refuses_a_creased_corner_and_g2() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let run = |u: &[BoundaryCurve], w: &[BoundaryCurve]| {
        boundary_surface(u, w, &mut PlainCx::new().cx(&doc())).unwrap_err()
    };
    let line = |x: f64, z: f64, body: &Brep, o| held(body, p(x, 3.0, z), o);
    // The sheet beside y = 0 leans 45 degrees across the S-curve: at the corner with the flat
    // sheet A the two tangent planes are 45 degrees apart.
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 1.0, true),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let side = |y: f64, body: &Brep, o| held(body, p(15.0, y, 2.5), o);
    let err = run(
        &[
            line(10.0, 0.0, &a, EndOrder::G1),
            line(20.0, 5.0, &b, EndOrder::G1),
        ],
        &[side(0.0, &c, EndOrder::G1), side(6.0, &d, EndOrder::G1)],
    );
    let BridgeError::Patch(scx_make::PatchError::Refused(scx_make::PatchRefusal::CreasedCorner {
        u,
        v: vv,
        degrees,
    })) = err
    else {
        panic!("{err:?}");
    };
    assert_eq!((u, vv), (0, 2));
    assert!((degrees - 45.0).abs() < 1e-6, "{degrees}");
    // G2 on a curve of either family, held both ways: not built (the pin's too).
    let level = s_sheet(-6.0, 0.0, 0.0, 0.0, false);
    assert_eq!(
        run(
            &[
                line(10.0, 0.0, &a, EndOrder::G2),
                line(20.0, 5.0, &b, EndOrder::G1)
            ],
            &[side(0.0, &level, EndOrder::G1), side(6.0, &d, EndOrder::G1)],
        ),
        BridgeError::Patch(scx_make::PatchError::Unsupported(
            scx_make::PatchUnsupported::CurvatureBothWays
        ))
    );
}

#[test]
fn a_network_held_both_ways_follows_faces_that_lean_between_the_corners() {
    // As above, but the S-curves' sheets lean across them between the corners (level at
    // them): the fields' residuals over their coarse parts are not zero, and the weighted fit
    // carries them. The patch's normal on each S-curve is its sheet's, `(-z', -10 L, 10)` at
    // `s = (x - 10) / 10` with `z' = 30 s (1 - s)`, `L = 3 lean s (1 - s)`; on the lines +z.
    let lean = 0.4;
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, lean, false),
        s_sheet(6.0, 12.0, 6.0, lean, false),
    );
    let made = held_network(
        &[
            held(&a, p(10.0, 3.0, 0.0), EndOrder::G1),
            held(&b, p(20.0, 3.0, 5.0), EndOrder::G1),
        ],
        &[
            held(&c, p(15.0, 0.0, 2.5), EndOrder::G1),
            held(&d, p(15.0, 6.0, 2.5), EndOrder::G1),
        ],
    );
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    let side = [Approach::Above; 2];
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        for (uv, line) in [
            ((t, 0.0), true),
            ((t, 1.0), true),
            ((0.0, t), false),
            ((1.0, t), false),
        ] {
            let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
            let n = s.normal(uv, side).unwrap().as_vec();
            let want = if line {
                v(0.0, 0.0, 1.0)
            } else {
                let x = (s.point(uv).x - 10.0) / 10.0;
                let (dz, l) = (30.0 * x * (1.0 - x), 3.0 * lean * x * (1.0 - x));
                v(-dz, -10.0 * l, 10.0).normalized().unwrap().as_vec()
            };
            assert!(
                n.cross(want).length() <= 1e-4,
                "normal {n:?} want {want:?} at {uv:?}"
            );
        }
    }
}

/// The bilinear sheet through the corners `p00`, `p01` (along v), `p10` (along u) and `p11`.
fn bilinear(p00: [f64; 3], p01: [f64; 3], p10: [f64; 3], p11: [f64; 3]) -> Brep {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let linear = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(
        linear(),
        linear(),
        Net::new(2, 2, vec![p00, p01, p10, p11]).unwrap(),
        None,
    )
    .unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    ));
    face(
        &Surface::Nurbs(std::sync::Arc::new(s)),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The polynomial quadratic through the control points `a`, `b`, `c`.
fn quadratic(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> BoundaryCurve {
    let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let q = scx_nurbs::NurbsCurve::new(knots, vec![a, b, c], None).unwrap();
    curve_side(scx_curve::Curve::Nurbs(std::sync::Arc::new(q)), 0.0, 1.0)
}

/// The pin's `conditions_on_both_ways_leave_both_faces_tangent` (#23840) on real faces: the
/// first u-curve (y = 0) and the first v-curve (x = 0) of the square [0, 10]^2 held G1, the
/// far curves `z = 2 t^2` rising from the plane z = 0. With `c` = 0 both faces are that plane;
/// with `c` = 0.01 the face beside the first v-curve is the saddle `z = c x y` over x < 0,
/// tangent to the plane at the corner but bending differently there, and the last u-curve
/// starts along its slope, `dz/dx = 10 c` at (0, 10). The patch leaves both faces tangent all
/// along both edges, within 0.01 degrees (the pin's bound).
#[test]
fn conditions_on_both_ways_leave_both_faces_tangent() {
    for c in [0.0, 0.01] {
        let plane = bilinear(
            [0.0, -10.0, 0.0],
            [0.0, 0.0, 0.0],
            [10.0, -10.0, 0.0],
            [10.0, 0.0, 0.0],
        );
        let z = |x: f64, y: f64| c * x * y;
        let saddle = bilinear(
            [-10.0, 0.0, z(-10.0, 0.0)],
            [-10.0, 10.0, z(-10.0, 10.0)],
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
        );
        let made = held_network(
            &[
                held(&plane, p(5.0, 0.0, 0.0), EndOrder::G1),
                quadratic(
                    [0.0, 10.0, 0.0],
                    [5.0, 10.0, 50.0 * c],
                    [10.0, 10.0, 100.0 * c + 2.0],
                ),
            ],
            &[
                held(&saddle, p(0.0, 5.0, 0.0), EndOrder::G1),
                quadratic(
                    [10.0, 0.0, 0.0],
                    [10.0, 5.0, 0.0],
                    [10.0, 10.0, 2.0 + 100.0 * c],
                ),
            ],
        );
        let f = made.body.face(made.faces).unwrap();
        let s = f.surface();
        let side = [Approach::Above; 2];
        let mut seen = [0, 0];
        for k in 0..=40 {
            let t = f64::from(k) / 40.0;
            for uv in [(t, 0.0), (t, 1.0), (0.0, t), (1.0, t)] {
                let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
                let q = s.point(uv);
                let n = s.normal(uv, side).unwrap().as_vec();
                let off = |want: Vec3| {
                    let want = want.normalized().unwrap().as_vec();
                    n.cross(want).length().asin().to_degrees()
                };
                if q.y.abs() < 1e-9 {
                    seen[0] += 1;
                    let o = off(v(0.0, 0.0, 1.0));
                    assert!(o < 0.01, "c = {c}: {o} degrees off the plane at {q:?}");
                }
                if q.x.abs() < 1e-9 {
                    seen[1] += 1;
                    let o = off(v(-c * q.y, 0.0, 1.0));
                    assert!(o < 0.01, "c = {c}: {o} degrees off the saddle at {q:?}");
                }
            }
        }
        assert!(seen.iter().all(|n| *n >= 41), "{seen:?}");
    }
}

/// The pin's `conditions_on_both_ways_with_curves_inside` (#23840): five u-curves and two
/// v-curves of the flat square [0, 10]^2, the first of each held G1 against the plane z = 0.
/// The u-curves put breaks inside the v-direction's interpolation, which the weighted fit
/// takes with its other breaks. The surface is the plane.
#[test]
fn conditions_on_both_ways_with_curves_inside() {
    let below = bilinear(
        [0.0, -10.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    );
    let left = bilinear(
        [-10.0, 0.0, 0.0],
        [-10.0, 10.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
    );
    let mut us = vec![held(&below, p(5.0, 0.0, 0.0), EndOrder::G1)];
    for y in [2.5, 5.0, 7.5, 10.0] {
        us.push(pts(&[(0.0, y, 0.0), (10.0, y, 0.0)]));
    }
    let vs = [
        held(&left, p(0.0, 5.0, 0.0), EndOrder::G1),
        pts(&[(10.0, 0.0, 0.0), (10.0, 10.0, 0.0)]),
    ];
    let made = held_network(&us, &vs);
    let f = made.body.face(made.faces).unwrap();
    let s = f.surface();
    for i in 0..=10 {
        for j in 0..=10 {
            let q = s.point(scx_num::vector2d::Point2::new(
                f64::from(i) / 10.0,
                f64::from(j) / 10.0,
            ));
            assert!(q.z.abs() < 1e-9, "{q:?} off the plane");
        }
    }
}

// Tangent strength (#24168) and the fold check (#24168 review), the pin's
// `nurbs::network` tests on the flat sheets: the held edge of `flat(0, 10, 0)` runs along y at
// x = 10, its face behind it (outward +x), so a far line at x = 20 in the plane is the step
// `D = (10, 0, 0)` and the loft's section is `x(v) = 10 + 10 (sigma v + (1 - sigma) v^2)`.

/// `c` at the tangent strength `strength`.
fn strong(c: BoundaryCurve, strength: f64) -> BoundaryCurve {
    BoundaryCurve { strength, ..c }
}

/// The held edge of `flat(0, 10, 0)` at the strength `sigma`.
fn plane_edge(body: &Brep, sigma: f64) -> BoundaryCurve {
    strong(held(body, p(10.0, 3.0, 0.0), EndOrder::G1), sigma)
}

/// The line along y at `x`, height `z`.
fn y_line(x: f64, z: f64) -> BoundaryCurve {
    pts(&[(x, 0.0, z), (x, 6.0, z)])
}

/// The strength and largest that fits of a fold refusal of `curve`.
fn folds(r: Result<Made<FaceId>, BridgeError>, curve: usize) -> (f64, f64) {
    match r {
        Err(BridgeError::Patch(scx_make::PatchError::Refused(
            scx_make::PatchRefusal::StrengthFolds {
                curve: c,
                strength,
                largest,
            },
        ))) if c == curve => (strength, largest),
        other => panic!("not a fold of {curve}: {:?}", other.map(|m| m.faces)),
    }
}

/// `S_v` at `(u, w)` of the sheet's one face.
fn sv(made: &Made<FaceId>, u: f64, w: f64) -> Vec3 {
    let f = made.body.face(made.faces).unwrap();
    let uv = scx_num::vector2d::Point2::new(u, w);
    f.surface()
        .jet::<1>(uv, [Approach::Above; 2])
        .get(0, 1)
        .unwrap()
}

/// The least of `S_v . x` over a grid (21 along, 801 across): how fast the section runs
/// along the step.
fn least_along_x(made: &Made<FaceId>) -> f64 {
    let mut least = f64::INFINITY;
    for i in 0..=20 {
        for j in 0..=800 {
            let (u, w) = (f64::from(i) / 20.0, f64::from(j) / 800.0);
            least = least.min(sv(made, u, w).x);
        }
    }
    least
}

/// The pin's `strengths_out_of_range_are_refused`: a strength that is not a number from 0.1
/// to 3 is refused naming the curve, on a loft and on a network; the bounds build. A strength
/// on a curve not held is refused by the bridge.
#[test]
fn strengths_out_of_range_are_refused() {
    let a = flat(0.0, 10.0, 0.0);
    for sigma in [
        0.0,
        0.099,
        -1.0,
        3.001,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        let r = surface(&[y_line(20.0, 5.0), plane_edge(&a, sigma)], &[]);
        assert!(
            matches!(&r, Err(BridgeError::Patch(scx_make::PatchError::Refused(
                scx_make::PatchRefusal::StrengthOutOfRange { curve: 1, strength }
            ))) if strength.to_bits() == sigma.to_bits()),
            "{sigma}: {:?}",
            r.map(|m| m.faces)
        );
        let r = surface(
            &[plane_edge(&a, sigma), y_line(20.0, 5.0)],
            &[s_curve(0.0), s_curve(6.0)],
        );
        assert!(
            matches!(
                &r,
                Err(BridgeError::Patch(scx_make::PatchError::Refused(
                    scx_make::PatchRefusal::StrengthOutOfRange { curve: 0, .. }
                )))
            ),
            "{sigma}: {:?}",
            r.map(|m| m.faces)
        );
    }
    for sigma in [scx_make::MIN_STRENGTH, scx_make::MAX_STRENGTH] {
        held_surface(&[plane_edge(&a, sigma), y_line(20.0, 20.0)]);
    }
    let r = surface(&[strong(y_line(0.0, 5.0), 2.0), plane_edge(&a, 1.0)], &[]);
    assert!(
        matches!(r, Err(BridgeError::StrengthUnheld { curve: 0 })),
        "{:?}",
        r.map(|m| m.faces)
    );
}

/// The pin's `a_weaker_tangent_rises_less_above_a_neighbour_beside_a_wall`: the edge at the
/// top of a wall in the plane x = 10 (the surface leaves it straight up), the neighbouring
/// line 10 mm along x at the same height. The section is the quadratic with the edge's value,
/// the tangent `sigma` times the step's length up and the neighbour's value, so it rises
/// `2.5 sigma` mm above the neighbour, falling with the strength.
#[test]
fn a_weaker_tangent_rises_less_above_a_neighbour_beside_a_wall() {
    use scx_make::{Bound, face};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    // the plane x = 10, u along y and v along -z, below z = 0
    let plane = scx_surface::Plane::new(
        Frame::new(p(10.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)).unwrap(),
    );
    let bound = Bound::Box(Extent2d::from_intervals(
        Extent1d::new(0.0, 6.0).unwrap(),
        Extent1d::new(-6.0, 0.0).unwrap(),
    ));
    let wall = face(
        &Surface::Plane(plane),
        &bound,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mut last = f64::INFINITY;
    for sigma in [3.0, 2.0, 1.0, 0.5, 0.25, 0.1] {
        let edge = strong(held(&wall, p(10.0, 3.0, 0.0), EndOrder::G1), sigma);
        let made = held_surface(&[edge, y_line(20.0, 0.0)]);
        let top = (0..=200)
            .map(|k| on(&made, 0.5, f64::from(k) / 200.0).z)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!((top - 2.5 * sigma).abs() < 1e-9, "{sigma}: {top}");
        assert!(top < last, "{sigma}: {top} not below {last}");
        last = top;
    }
}

/// The pin's `tangent_strength_scales_the_cross_derivative_one_way` and
/// `strength_one_is_the_construction_without_it` on a loft from the flat sheet's edge to a
/// line above it: `S_v` along the edge is `sigma` times strength 1's (the field is the natural
/// tangent, scaled), to rounding, and a strength one part in 2^40 above 1 is the surface at 1
/// to 1e-9 mm. On a network across S-curves the field at 2 is twice the field just above 1
/// (both refitted, the strands' ends placed at the strength).
#[test]
fn tangent_strength_scales_the_cross_derivative_one_way() {
    let a = flat(0.0, 10.0, 0.0);
    let near = 1.0 + 2.0_f64.powi(-40);
    let loft = |sigma: f64| held_surface(&[plane_edge(&a, sigma), y_line(20.0, 5.0)]);
    let one = loft(1.0);
    for sigma in [0.25, 0.5, 2.0, 3.0] {
        let s = loft(sigma);
        for k in 0..=40 {
            let u = f64::from(k) / 40.0;
            let (d, d1) = (sv(&s, u, 0.0), sv(&one, u, 0.0));
            assert!(
                d.z.abs() <= 1e-9 * d.length() && d.x > 0.0,
                "{sigma}: {d:?}"
            );
            let off = (d - d1 * sigma).length() / (sigma * d1.length());
            assert!(off < 1e-9, "{sigma}, u = {u}: {off:e}");
        }
    }
    let nearly = loft(near);
    for i in 0..=20 {
        for j in 0..=20 {
            let (u, w) = (f64::from(i) / 20.0, f64::from(j) / 20.0);
            let gap = on(&one, u, w).distance(on(&nearly, u, w));
            assert!(gap < 1e-9, "({u}, {w}): {gap:e}");
        }
    }
    let net = |sigma: f64| {
        held_network(
            &[plane_edge(&a, sigma), y_line(20.0, 5.0)],
            &[s_curve(0.0), s_curve(6.0)],
        )
    };
    let (base, two) = (net(near), net(2.0));
    let mut worst = 0.0_f64;
    for k in 0..=40 {
        let u = f64::from(k) / 40.0;
        let (d, d1) = (sv(&two, u, 0.0), sv(&base, u, 0.0));
        let tilt = d.z.abs() / d.length();
        assert!(tilt < 1e-6 && d.x > 0.0, "u = {u}: {d:?}");
        worst = worst.max((d - d1 * 2.0).length() / (2.0 * d1.length()));
    }
    eprintln!("network: S_v at 2 off twice S_v at 1 + 2^-40 by {worst:e}");
    assert!(worst < 1e-6, "{worst:e}");
}

/// The pin's `tangent_strength_both_ways_leaves_both_faces_tangent` on the network of
/// `a_network_held_g1_both_ways_takes_each_face_s_tangent_plane`: at strengths 0.5 and 2 on
/// the first line, on the first S-curve and on both, and 0.5 with 2, the patch's normal on the
/// held edges is the faces'.
#[test]
fn tangent_strength_both_ways_leaves_both_faces_tangent() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 5.0));
    let (c, d) = (
        s_sheet(-6.0, 0.0, 0.0, 0.0, false),
        s_sheet(6.0, 12.0, 6.0, 0.0, false),
    );
    let mut cases: Vec<[f64; 2]> = Vec::new();
    for s in [0.5, 2.0] {
        cases.extend([[s, 1.0], [1.0, s], [s, s]]);
    }
    cases.extend([[0.5, 2.0], [2.0, 0.5]]);
    for [su, sv_] in cases {
        let line =
            |x: f64, z: f64, body: &Brep, s: f64| strong(held(body, p(x, 3.0, z), EndOrder::G1), s);
        let side =
            |y: f64, body: &Brep, s: f64| strong(held(body, p(15.0, y, 2.5), EndOrder::G1), s);
        let made = boundary_surface(
            &[line(10.0, 0.0, &a, su), line(20.0, 5.0, &b, 1.0)],
            &[side(0.0, &c, sv_), side(6.0, &d, 1.0)],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("[{su}, {sv_}]: {e:?}"));
        let made = Made {
            body: made.body,
            faces: made.faces.face,
        };
        let f = made.body.face(made.faces).unwrap();
        let s = f.surface();
        let side2 = [Approach::Above; 2];
        for i in 0..=8 {
            let t = f64::from(i) / 8.0;
            for (uv, want) in [((t, 0.0), Some(v(0.0, 0.0, 1.0))), ((0.0, t), None)] {
                let uv = scx_num::vector2d::Point2::new(uv.0, uv.1);
                let n = s.normal(uv, side2).unwrap().as_vec();
                let want = want.unwrap_or_else(|| {
                    let q = s.point(uv);
                    let x = (q.x - 10.0) / 10.0;
                    let slope = 5.0 * 6.0 * x * (1.0 - x) / 10.0;
                    v(-slope, 0.0, 1.0).normalized().unwrap().as_vec()
                });
                assert!(
                    n.cross(want).length() <= 1e-4,
                    "[{su}, {sv_}]: normal {n:?} at {uv:?}"
                );
            }
        }
    }
}

/// The pin's `a_strength_that_would_fold_a_loft_is_refused`: the far line at x = 20 in the
/// plane. At 1.9 the section's slope `10 (2 - sigma)` at the far line is 1 and it builds;
/// at 2 it is 0 there, at 2.5 and 3 inside: refused, the largest strength that fits 2 less
/// the field's tolerance.
#[test]
fn a_strength_that_would_fold_a_loft_is_refused() {
    let a = flat(0.0, 10.0, 0.0);
    let least = least_along_x(&held_surface(&[plane_edge(&a, 1.9), y_line(20.0, 0.0)]));
    assert!((least - 1.0).abs() < 1e-6, "{least}");
    for sigma in [2.0, 2.5, 3.0] {
        let r = surface(&[plane_edge(&a, sigma), y_line(20.0, 0.0)], &[]);
        let (strength, largest) = folds(r, 0);
        assert!(
            strength == sigma && largest < 2.0 && largest > 2.0 - 2e-3,
            "{sigma}: {largest}"
        );
    }
}

/// The pin's `both_ends_and_three_curves_fold_at_three`: both ends held at 3 stand still at
/// the midline, refused with the largest that fits just below 3, while 3 and 2.9 build; three
/// lines at x = 10, 15, 20 with the edge at 3 stand still at the inner line, refused, and 2.9
/// builds with the slope at least 0.5 there.
#[test]
fn both_ends_and_three_curves_fold_at_three() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 0.0));
    let far = |sigma: f64| strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), sigma);
    let (_, largest) = folds(surface(&[plane_edge(&a, 3.0), far(3.0)], &[]), 0);
    assert!(largest < 3.0 && largest > 3.0 - 3e-3, "{largest}");
    let least = least_along_x(&held_near_fold(&[plane_edge(&a, 3.0), far(2.9)]));
    assert!(least > 0.0, "{least}");
    let three = |sigma: f64| [plane_edge(&a, sigma), y_line(15.0, 0.0), y_line(20.0, 0.0)];
    let (_, largest) = folds(surface(&three(3.0), &[]), 0);
    assert!(largest < 3.0 && largest > 3.0 - 3e-3, "{largest}");
    let least = least_along_x(&held_near_fold(&three(2.9)));
    assert!((least - 0.5).abs() < 1e-6, "{least}");
}

/// The pin's `a_fold_past_the_first_neighbour_is_refused`: lines at x = 10 (held), 12.5 and
/// 20, at the parameters 0, 1/4 and 1. The section's least slope `10 - 65 (sigma - 1) / 6`
/// is 0 at 25/13, past the end segment: at 2 refused with the largest just below 25/13, at
/// 1.9 it builds with the least slope 0.25.
#[test]
fn a_fold_past_the_first_neighbour_is_refused() {
    let a = flat(0.0, 10.0, 0.0);
    let loft = |sigma: f64| [plane_edge(&a, sigma), y_line(12.5, 0.0), y_line(20.0, 0.0)];
    let (strength, largest) = folds(surface(&loft(2.0), &[]), 0);
    let fold = 25.0 / 13.0;
    assert!(
        strength == 2.0 && largest < fold && largest > fold - 1e-3,
        "{largest}"
    );
    let least = least_along_x(&held_near_fold(&loft(1.9)));
    assert!(least > 0.25 && least < 0.25 + 1e-4, "{least}");
}

/// The pin's `a_strength_on_the_far_curve`: the near line at x = 10, z = 5 and the held edge
/// of `flat(20, 30, 0)` at x = 20, its face beyond. `S_v` along the edge is `sigma L` along
/// +x, `L = |D| = sqrt(125)`; at 3 the section overhangs and comes back, and it builds.
#[test]
fn a_strength_on_the_far_curve() {
    let b = flat(20.0, 30.0, 0.0);
    let l = 125.0_f64.sqrt();
    for sigma in [0.5, 2.0, 3.0] {
        let edge = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), sigma);
        let made = held_surface(&[y_line(10.0, 5.0), edge]);
        for k in 0..=10 {
            let u = f64::from(k) / 10.0;
            let d = sv(&made, u, 1.0);
            assert!(
                (d - v(sigma * l, 0.0, 0.0)).length() < 1e-9 * l,
                "{sigma}, u = {u}: {d:?}"
            );
        }
    }
}

/// The pin's `crossing_curves_carry_the_section_past_the_operator`: a Coons patch whose cross
/// lines run along the step, in the plane, the edge at 3. Every section is the cross lines'
/// placement, the Hermite map of end slopes 3 and 1, slope `10 (3 - 8v + 6v^2)`, least 10/3:
/// it builds. Both edges at 3 make each placement stand still at the middle: refused naming
/// the first edge, the largest that fits just below 3.
#[test]
fn crossing_curves_carry_the_section_past_the_operator() {
    let (a, b) = (flat(0.0, 10.0, 0.0), flat(20.0, 30.0, 0.0));
    let sides = || {
        [
            pts(&[(10.0, 0.0, 0.0), (20.0, 0.0, 0.0)]),
            pts(&[(10.0, 6.0, 0.0), (20.0, 6.0, 0.0)]),
        ]
    };
    let m = boundary_surface(
        &[plane_edge(&a, 3.0), y_line(20.0, 0.0)],
        &sides(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let made = Made {
        body: m.body,
        faces: m.faces.face,
    };
    let least = least_along_x(&made);
    assert!((least - 10.0 / 3.0).abs() < 1e-3, "{least}");
    let far = strong(held(&b, p(20.0, 3.0, 0.0), EndOrder::G1), 3.0);
    let r = surface(&[plane_edge(&a, 3.0), far], &sides());
    let (strength, largest) = folds(r, 0);
    assert!(
        strength == 3.0 && largest < 3.0 && largest > 3.0 - 3e-3,
        "{largest}"
    );
}
