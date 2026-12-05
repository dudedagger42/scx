// Written for solidcorex. Apache-2.0.
//! Shaping to a smallest angle ([`TessSpec::with_min_angle`], the pin's `MeshSpec` and
//! `MESH_MIN_ANGLE`), held to truth: on a planar body, a cylinder and a NURBS face every
//! triangle's smallest angle in space is at least the angle asked (but at a boundary corner
//! sharper than it), the mesh stays closed and every triangle's points stay within the
//! face's stated bound of the surface (in closed form) and that bound within the chord; a
//! sliver of a face ends with its sharpest triangles named. Unshaped, nothing changes.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, tan};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{
    MAX_MESH_MIN_ANGLE, MESH_MIN_ANGLE, Mesh, PlanStats, TessError, TessRefusal, TessSpec, plan,
    tessellate,
};
use scx_testkit::bodies::made::{Span, cylinder, extrude, sphere};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn shaped(chord: f64, angle: f64) -> TessSpec {
    spec(chord).with_min_angle(angle).unwrap()
}

fn planned(body: &Brep, s: &TessSpec) -> (Mesh, PlanStats) {
    let (mesh, stats) = plan(body, s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let whole = tessellate(body, s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(
        mesh, whole,
        "a plan with nothing left out is tessellate's mesh"
    );
    assert!(stats.unmeshed.is_empty(), "{stats:?}");
    (mesh, stats)
}

/// A prism over the polygon `pts`, 0 to `h` high.
fn prism(pts: &[Point2], h: f64) -> Brep {
    let d = Document::default();
    let ring = (0..pts.len())
        .map(|k| Segment::line(pts[k], pts[(k + 1) % pts.len()]))
        .collect();
    let r = Region::new(ring, vec![], d.resolution()).unwrap();
    extrude(&r, &at(), Span::new(mm(0.0), mm(h)), &d)
        .unwrap()
        .body
}

/// The angle in space at corner `k` of the triangle `p`.
fn corner(p: [Point3; 3], k: usize) -> f64 {
    let (o, u, v) = (p[k], p[(k + 1) % 3], p[(k + 2) % 3]);
    let (x, y) = (u - o, v - o);
    atan2(x.cross(y).length(), x.dot(y))
}

/// The smallest angle of each face's triangles, but a triangle sharpest at a corner between
/// two edge segments (the boundary's own corner, which shaping keeps).
fn sharpest(mesh: &Mesh) -> HashMap<FaceId, f64> {
    let mut boundary = HashSet::new();
    for line in &mesh.edges {
        for w in line.points.windows(2) {
            boundary.insert((w[0].min(w[1]), w[0].max(w[1])));
        }
    }
    let on = |a: u32, b: u32| boundary.contains(&(a.min(b), a.max(b)));
    let mut out: HashMap<FaceId, f64> = HashMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let p = t.map(|i| mesh.positions[i as usize]);
        let (angle, k) = (0..3)
            .map(|k| (corner(p, k), k))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        if on(t[k], t[(k + 1) % 3]) && on(t[k], t[(k + 2) % 3]) {
            continue;
        }
        let e = out.entry(*f).or_insert(f64::INFINITY);
        *e = e.min(angle);
    }
    out
}

/// The distance from `q` to a plane, cylinder or sphere, in closed form.
fn distance(surface: &Surface, q: Point3) -> f64 {
    let local = |f: &Frame| {
        let d = q - f.origin();
        (
            d.dot(f.x().as_vec()),
            d.dot(f.y().as_vec()),
            d.dot(f.z().as_vec()),
        )
    };
    match surface {
        Surface::Plane(s) => local(s.frame()).2.abs(),
        Surface::Cylinder(s) => {
            let (x, y, _) = local(s.frame());
            (sqrt(x * x + y * y) - s.radius().mm()).abs()
        }
        Surface::Sphere(s) => {
            let (x, y, z) = local(s.frame());
            (sqrt(x * x + y * y + z * z) - s.radius().mm()).abs()
        }
        _ => panic!("no closed form"),
    }
}

/// Points of triangle `abc` at fixed barycentric weights.
fn samples(a: Point3, b: Point3, c: Point3) -> Vec<Point3> {
    let w = [
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0],
        [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0],
        [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0],
    ];
    w.iter()
        .map(|[x, y, z]| {
            Point3::new(
                x * a.x + y * b.x + z * c.x,
                x * a.y + y * b.y + z * c.y,
                x * a.z + y * b.z + z * c.z,
            )
        })
        .collect()
}

/// Closed and outward (the T13 oracle, folds below `fold_cos`), every stated bound within
/// the chord, and every segment of every polyline a side of each face of its edge once.
fn closed_within(body: &Brep, mesh: &Mesh, chord: f64, fold_cos: f64) {
    let m = oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    };
    let limits = oracle::Limits {
        fold_cos,
        ..oracle::Limits::default()
    };
    let v = oracle::violations(&m, limits);
    assert!(v.is_empty(), "{v:?}");
    for (f, b) in &mesh.chord_bound {
        assert!(b.mm() <= chord * (1.0 + 1e-9), "{f} bound {b:?}");
    }
    let mut sides: HashMap<(u32, u32), Vec<FaceId>> = HashMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        for k in 0..3 {
            let (x, y) = (t[k], t[(k + 1) % 3]);
            sides.entry((x.min(y), x.max(y))).or_default().push(*f);
        }
    }
    for line in &mesh.edges {
        let mut faces: Vec<FaceId> = body
            .edge(line.edge)
            .unwrap()
            .uses()
            .map(|u| u.face().id())
            .collect();
        faces.sort_unstable();
        // A pole's edge is one point, on no triangle's side.
        for w in line.points.windows(2).filter(|w| w[0] != w[1]) {
            let mut on = sides[&(w[0].min(w[1]), w[0].max(w[1]))].clone();
            on.sort_unstable();
            assert_eq!(on, faces, "segment {w:?} of {}", line.edge);
        }
    }
}

/// Every triangle's points within its face's stated bound of the surface, in closed form.
fn on_surfaces(body: &Brep, mesh: &Mesh) {
    let bound: HashMap<FaceId, f64> = mesh.chord_bound.iter().map(|&(f, b)| (f, b.mm())).collect();
    let scale = 1e-9 * 100.0;
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let surface = body.face(*f).unwrap().surface();
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        for q in [a, b, c] {
            assert!(
                distance(surface, q) <= scale,
                "{f}: a vertex off its surface"
            );
        }
        for q in samples(a, b, c) {
            let d = distance(surface, q);
            assert!(d <= bound[f] + scale, "{f}: {d} past {}", bound[f]);
        }
    }
}

#[test]
fn a_smallest_angle_out_of_range_is_refused() {
    for a in [
        0.0,
        -0.1,
        f64::NAN,
        MAX_MESH_MIN_ANGLE * 1.001,
        f64::INFINITY,
    ] {
        assert!(
            matches!(
                spec(0.01).with_min_angle(a),
                Err(TessError::Refused(TessRefusal::MinAngle { .. }))
            ),
            "{a}"
        );
    }
    let s = spec(0.01).with_min_angle(MAX_MESH_MIN_ANGLE).unwrap();
    assert_eq!(s.min_angle(), Some(MAX_MESH_MIN_ANGLE));
    assert!((MESH_MIN_ANGLE.to_degrees() - 25.0).abs() < 1e-12);
}

/// A long thin box: unshaped, each face is two slivers of its four corners; shaped, every
/// triangle holds the angle, its long edges cut where the slivers' circumcentres crowd them.
#[test]
fn a_planar_body_holds_the_smallest_angle() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let body = prism(&[q(0.0, 0.0), q(20.0, 0.0), q(20.0, 1.0), q(0.0, 1.0)], 1.5);
    let flat = tessellate(&body, &spec(0.01), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let before = sharpest(&flat)
        .values()
        .copied()
        .fold(f64::INFINITY, f64::min);
    assert!(before < 0.1, "the unshaped box has slivers: {before}");
    for angle in [MESH_MIN_ANGLE, MAX_MESH_MIN_ANGLE] {
        let (mesh, stats) = planned(&body, &shaped(0.01, angle));
        assert!(stats.unshaped.is_empty(), "{stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(a >= angle * (1.0 - 1e-9), "{f}: {} degrees", a.to_degrees());
        }
        closed_within(&body, &mesh, 0.01, -0.99);
        on_surfaces(&body, &mesh);
        assert!(
            mesh.edges.iter().any(|l| l.points.len() > 2),
            "an edge was cut"
        );
    }
}

/// A tall cylinder: its wall, strips between the rims' samples, is shaped on the surface;
/// its seam is cut; its caps take inner points. The chord still holds on every triangle.
#[test]
fn a_cylinder_holds_the_smallest_angle_and_the_chord() {
    let d = Document::default();
    let body = cylinder(&at(), mm(5.0), mm(20.0), &d).unwrap().body;
    for chord in [0.05, 0.005] {
        let (mesh, stats) = planned(&body, &shaped(chord, MESH_MIN_ANGLE));
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        on_surfaces(&body, &mesh);
    }
}

/// A sphere of radius 10, its poles included, at the pin's settings (chord 0.01, sides at most
/// 2, 25 degrees): each pole is its cap's fan and the rest is shaped in space, so nothing is
/// left sharper than asked, where the pin holds 20 degrees anywhere (the pin's
/// `a_sphere_on_the_mesh_path_keeps_its_angle_at_its_poles`).
#[test]
fn a_sphere_keeps_its_angle_at_its_poles() {
    let d = Document::default();
    let body = sphere(&at(), mm(10.0), &d).unwrap().body;
    for chord in [0.05, 0.01] {
        let s = shaped(chord, MESH_MIN_ANGLE)
            .with_edge_length(mm(2.0))
            .unwrap();
        let (mesh, stats) = planned(&body, &s);
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        on_surfaces(&body, &mesh);
    }
}

const H: f64 = 0.4;
const U: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
const CU: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
const V: [f64; 7] = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
const CV: [f64; 4] = [0.0, 1.0, 0.8, 0.0];

fn greville(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let s = |t: f64| lo + t * (hi - lo);
    (0..knots.len() - 3)
        .map(|i| s(0.5 * (knots[i + 1] + knots[i + 2])))
        .collect()
}

/// The seed-0 block with its top a C1 degree-2 NURBS bump (as `tests/nurbs.rs`), and the
/// top's id.
fn bumped() -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let flat = rec.surface.clone();
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let xu = greville(&U, uv.x_min(), uv.x_max());
    let xv = greville(&V, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * CU[i] * CV[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&U, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&V, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

/// The NURBS top is shaped in its scaled `uv` and judged in space; the volume stays within
/// the chord times the area of the exact one.
#[test]
fn a_nurbs_face_holds_the_smallest_angle_and_the_chord() {
    let (body, top) = bumped();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let ar = scx_mass::area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    for chord in [0.05, 0.005] {
        let (mesh, stats) = planned(&body, &shaped(chord, MESH_MIN_ANGLE));
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        let least = sharpest(&mesh);
        assert!(least.contains_key(&top));
        for (f, a) in least {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "{chord}: {gap:?}");
    }
}

/// A prism over a 2° wedge: its tip cannot be shaped (every point it adds makes another
/// sliver nearer the corner), so shaping ends at its bounds with the faces short of the
/// angle named, the mesh closed and within the chord, the same twice.
#[test]
fn shaping_a_sliver_ends() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let tip = 2f64.to_radians();
    let body = prism(&[q(0.0, 0.0), q(10.0, 0.0), q(10.0, 10.0 * tan(tip))], 1.0);
    let s = shaped(0.01, MESH_MIN_ANGLE);
    let (mesh, stats) = planned(&body, &s);
    // The body's own edge at the tip turns 178 degrees: no fold is asked of the oracle there.
    closed_within(&body, &mesh, 0.01, -1.0);
    on_surfaces(&body, &mesh);
    for u in &stats.unshaped {
        assert!(u.angle > 0.0 && u.angle < MESH_MIN_ANGLE, "{u:?}");
    }
    let least = sharpest(&mesh);
    for u in &stats.unshaped {
        assert!((least[&u.face] - u.angle).abs() < 1e-9, "{u:?} {least:?}");
    }
    for (f, a) in &least {
        let named = stats.unshaped.iter().any(|u| u.face == *f);
        assert!(named || *a >= MESH_MIN_ANGLE * (1.0 - 1e-9), "{f}: {a}");
    }
    assert_eq!(planned(&body, &s).0, mesh);
}

/// With no smallest angle a mesh is the unshaped one: shaping adds no work to it.
#[test]
fn unshaped_specs_mesh_as_before() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let body = prism(&[q(0.0, 0.0), q(20.0, 0.0), q(20.0, 1.0), q(0.0, 1.0)], 1.5);
    let (mesh, stats) = planned(&body, &spec(0.01));
    assert!(stats.unshaped.is_empty());
    // Each planar face is its boundary's triangulation: no inner point, no edge cut.
    let edge_points: usize = mesh.edges.iter().map(|l| l.points.len() - 2).sum();
    assert_eq!(mesh.positions.len(), 8 + edge_points);
    assert_eq!(mesh.triangles.len(), 12);
}
