// Written for solidcorex. Apache-2.0.
//! Rounds that close to a point at one end or both: a net face whose row of points there is
//! one point in space and a whole line in its `uv`. A triangle from that point to two samples
//! of one straight rail has an area in `uv` and none in space.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{CollapseCause, Net, NurbsSurface, NurbsSurfaceError};
use scx_record::{Limits, read_text};
use scx_surface::{Plane, Surface};
use scx_tess::{Mesh, PlanStats, TessSpec, plan, tessellate};
use scx_testkit::mesh as oracle;

/// Chords as shares of the body's diagonal, near together: at which of them a triangle along a
/// rail is laid and passes by its rounding is chance.
fn shares() -> impl Iterator<Item = f64> {
    core::iter::successors(Some(0.02), |s| Some(s * 0.965)).take(150)
}

fn read(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// `body` meshes at every chord of [`shares`] with no violation (closed, manifold, no triangle
/// without area, no fold), and its volume is the body's within the chord.
fn meshes(name: &str, body: &Brep, exact: f64) {
    let b = body.bounding_box().unwrap();
    let size = (b.max() - b.min()).length();
    for share in shares() {
        let chord = share * size;
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{name} at {share}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{name} at {share}: {gap:?}");
    }
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Two rounds of a block that close at their first row, at one corner of it: a law's radius
/// from 0 to 2 (scx-blend's `rounds_that_all_run_to_zero_at_a_vertex_meet_there`).
#[test]
fn rounds_closed_at_their_first_row_have_no_triangle_along_a_rail() {
    let body = read(include_str!("data/rounds_close_to_a_corner.txt"));
    meshes("first row", &body, volume_of(&body));
}

#[test]
fn a_round_closed_at_its_last_row_has_no_triangle_along_a_rail() {
    let body = read(include_str!("data/round_closed_at_its_last_row.txt"));
    meshes("last row", &body, volume_of(&body));
}

/// Its rails are curved, so no three of their points are on one line.
#[test]
fn a_round_closed_at_both_ends_has_no_triangle_without_area() {
    let body = read(include_str!("data/round_closed_at_both_ends.txt"));
    meshes("both ends", &body, volume_of(&body));
}

/// The bodies' scale (mm), the pin's `L`.
const L: f64 = 10.0;

/// The solid `0 <= z <= L`, `z^n / L^(n-1) <= x <= L`, `0 <= y <= x` (`n` the degree, 3 or 4):
/// four planes and the patch `S(u, v) = L (u^n, u^n v, u)`, a Bezier patch of degree `n` in
/// `u` and 1 in `v` whose row `u = 0` is the origin (the pin's `pole_faces` `collapsed` and
/// `quartic`). There `S_u x S_v = L^2 (-u^n, 0, n u^(2n-1))`: the first term of its expansion
/// that does not vanish is of order `n`, so the limit normal is `-e_x` from every point of the
/// row along every way in, a pole of order three for `n = 3` and of order four for `n = 4`.
/// Its volume is `L^3 (1/2 - 1/(2 (2n + 1)))`. The patch is face 0.
fn patch_solid(n: usize) -> (Brep, f64) {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let r = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(r)).unwrap();
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let [o, a, b, c, dd] = [
        p(0.0, 0.0, 0.0),
        p(L, 0.0, L),
        p(L, L, L),
        p(L, 0.0, 0.0),
        p(L, L, 0.0),
    ]
    .map(|q| d.add_vertex(VertexRecord::new(q)).unwrap());
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    // The patch's net: row `i` along u, at `z = i L / n`, the last at `x = L`.
    let knots = || {
        let mut k = vec![0.0; n + 1];
        k.extend(vec![1.0; n + 1]);
        KnotVector::new(n, k).unwrap()
    };
    let row = |i: usize, y: f64| {
        let x = if i == n { L } else { 0.0 };
        [x, if i == n { y } else { 0.0 }, L * i as f64 / n as f64]
    };
    let mut pts = Vec::new();
    for i in 0..=n {
        pts.extend([row(i, 0.0), row(i, L)]);
    }
    let net = Net::new(n + 1, 2, pts).unwrap();
    let v1 = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(knots(), v1, net, None).unwrap()));
    // Its sides v = 0 and v = 1: from the origin to `x = L`.
    let rim = |y: f64| {
        let pts = (0..=n).map(|i| row(i, y)).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), pts, None).unwrap()))
    };
    let mut edge = |shape: EdgeShape, ends| d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let curve = |curve: Curve| EdgeShape::Curve {
        curve,
        interval: unit,
    };
    let line = |from: Point3, to: Point3| curve(Curve::Line(Line::new(from, to - from).unwrap()));
    let at = |x, y, z| p(x, y, z);
    let e0 = edge(curve(rim(0.0)), [o, a]);
    let e1 = edge(line(at(L, 0.0, L), at(L, L, L)), [a, b]);
    let e2 = edge(curve(rim(L)), [o, b]);
    let e3 = edge(EdgeShape::Collapsed, [o, o]);
    let e4 = edge(line(at(L, 0.0, L), at(L, 0.0, 0.0)), [a, c]);
    let e5 = edge(line(at(L, 0.0, 0.0), at(0.0, 0.0, 0.0)), [c, o]);
    let e6 = edge(line(at(L, L, L), at(L, L, 0.0)), [b, dd]);
    let e7 = edge(line(at(L, L, 0.0), at(0.0, 0.0, 0.0)), [dd, o]);
    let e8 = edge(line(at(L, 0.0, 0.0), at(L, L, 0.0)), [c, dd]);
    // The patch's loop in its uv, counter-clockwise: v = 0, u = 1, v = 1 back, the pole.
    let seg = |from: [f64; 2], to: [f64; 2]| UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(
                Point2::new(from[0], from[1]),
                Vec2::new(to[0] - from[0], to[1] - from[1]),
            )
            .unwrap(),
        ),
        interval: unit,
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        EdgeUse::new(e0, fw, seg([0.0, 0.0], [1.0, 0.0])),
        EdgeUse::new(e1, fw, seg([1.0, 0.0], [1.0, 1.0])),
        EdgeUse::new(e2, rv, seg([0.0, 1.0], [1.0, 1.0])),
        EdgeUse::new(e3, fw, seg([0.0, 1.0], [0.0, 0.0])),
    ];
    d.add_face(FaceRecord::new(
        patch,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    // The planes, each counter-clockwise from outside.
    let plane = |origin: Point3, normal: Vec3, x: Vec3| {
        Surface::Plane(Plane::new(Frame::new(origin, normal, x).unwrap()))
    };
    let flats = [
        (
            plane(
                at(0.0, 0.0, 0.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            vec![(e0, rv), (e5, rv), (e4, rv)],
        ),
        (
            plane(
                at(0.0, 0.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
            ),
            vec![(e2, fw), (e6, fw), (e7, fw)],
        ),
        (
            plane(
                at(L, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            ),
            vec![(e1, rv), (e4, fw), (e8, fw), (e6, rv)],
        ),
        (
            plane(
                at(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, -1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            vec![(e5, fw), (e7, rv), (e8, rv)],
        ),
    ];
    for (surface, lp) in flats {
        let loops = d.exact_loops(&surface, &[lp], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [outside, inside], loops))
            .unwrap();
    }
    let k = 2.0 * n as f64 + 1.0;
    let exact = L * L * L * (0.5 - 0.5 / k);
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, exact)
}

/// The mesh and stats of `body` at a display chord for its size, checked by the oracle and
/// against its volume.
fn display(body: &Brep, exact: f64) -> (Mesh, PlanStats) {
    let chord = 0.002 * L * 3f64.sqrt();
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let (m, stats) = plan(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let o = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&o, oracle::Limits::default());
    assert!(bad.is_empty(), "{bad:?}");
    let gap = oracle::volume_gap(&o, exact, oracle::chord_bound(chord, o.area()));
    assert!(gap.holds(), "{gap:?}");
    (m, stats)
}

/// Each corner at the origin of a triangle of face 0: its triangle and normal.
fn pole_corners(m: &Mesh) -> Vec<(usize, Vec3)> {
    let mut out = Vec::new();
    for (k, t) in m.triangles.iter().enumerate() {
        if m.face_of[k].index() != 0 {
            continue;
        }
        for (i, &c) in t.iter().enumerate() {
            if m.positions[c as usize] == Point3::new(0.0, 0.0, 0.0) {
                out.push((k, m.normals[k][i]));
            }
        }
    }
    out
}

/// The angle between `a` and `b` (rad), exact to rounding at any angle.
fn angle(a: Vec3, b: Vec3) -> f64 {
    scx_num::fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The pin's `a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_triangle`, its
/// order-three patch: nothing is averaged, and every triangle's corner at the pole has the
/// closed-form limit normal, `-e_x`, to rounding (before, the normal at its middle).
#[test]
fn a_pole_of_order_three_has_the_exact_limit_normal_per_triangle() {
    let (body, exact) = patch_solid(3);
    let (m, stats) = display(&body, exact);
    assert!(
        stats.averaged_poles.is_empty(),
        "{:?}",
        stats.averaged_poles
    );
    let corners = pole_corners(&m);
    assert!(!corners.is_empty());
    let worst = corners
        .iter()
        .map(|(_, n)| angle(*n, Vec3::new(-1.0, 0.0, 0.0)))
        .fold(0.0, f64::max);
    assert!(worst < 1e-12, "{worst:e} rad off the limit");
}

/// The pin's `a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named`: the
/// net refuses the limit of a pole of order four, so every corner there has the area-weighted
/// mean of the normals of the face's triangles at the pole point, near the surface's own limit
/// (`-e_x`), and the stats name the pole with the net's reason.
#[test]
fn a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named() {
    let (body, exact) = patch_solid(4);
    let (m, stats) = display(&body, exact);
    let [a] = stats.averaged_poles.as_slice() else {
        panic!("{:?}", stats.averaged_poles);
    };
    assert_eq!(a.face.index(), 0);
    assert_eq!(a.point, Point3::new(0.0, 0.0, 0.0));
    assert!(!a.uv.is_empty() && a.uv.iter().all(|q| q.x == 0.0), "{a:?}");
    assert!(
        matches!(
            a.reason,
            NurbsSurfaceError::Collapse(CollapseCause::HighOrderPole { .. })
        ),
        "{a:?}"
    );
    let corners = pole_corners(&m);
    assert!(!corners.is_empty());
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for (k, t) in m.triangles.iter().enumerate() {
        let q = t.map(|i| m.positions[i as usize]);
        if m.face_of[k].index() == 0 && q.contains(&Point3::new(0.0, 0.0, 0.0)) {
            sum += (q[1] - q[0]).cross(q[2] - q[0]);
        }
    }
    for (k, n) in corners {
        assert!(angle(n, sum) < 1e-12, "triangle {k}: {n:?}");
        assert!(
            angle(n, Vec3::new(-1.0, 0.0, 0.0)) < 10f64.to_radians(),
            "{n:?}"
        );
    }
}
