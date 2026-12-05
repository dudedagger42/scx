// Written for solidcorex. Apache-2.0.
//! The display isoparm lines (the pin's `iso`): lines of constant parameter inside each face,
//! cut by the display triangles and lying on them. Bodies are built here with their places in
//! closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{IsoLine, MAX_ISOPARMS, TessError, TessRefusal, TessSpec, isoparms, plan};
use scx_testkit::bodies::made::{Hole, block, cylinder, plate, sphere, torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn lines(b: &Brep, chord: f64, u: usize, v: usize) -> Vec<IsoLine> {
    let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
    isoparms(b, &spec, u, v, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn on_face(all: &[IsoLine], face: FaceId) -> Vec<&IsoLine> {
    all.iter().filter(|l| l.face == face).collect()
}

/// A box's lines lie on its faces at their parameters, and end on its edges: a line of
/// constant `u` on a planar face is straight from edge to edge, one run each.
#[test]
fn a_boxs_lines_are_at_their_parameters_and_end_on_its_edges() {
    let doc = Document::default();
    let made = block(&frame(), [mm(10.0), mm(20.0), mm(30.0)], &doc).unwrap();
    let b = made.body;
    let all = lines(&b, 0.5, 2, 3);
    let size = [10.0, 20.0, 30.0];
    let on_edge = |p: &Point3| {
        let at = [p.x, p.y, p.z];
        let bound = |k: usize| at[k].abs() < 1e-9 || (at[k] - size[k]).abs() < 1e-9;
        (0..3).filter(|&k| bound(k)).count() >= 2
    };
    assert_eq!(all.len(), 6 * (2 + 3));
    for line in &all {
        // Two points, or three where the line crosses the diagonal the face's two triangles
        // meet along.
        assert!((2..=3).contains(&line.points.len()), "{:?}", line.face);
        let ends = [line.points[0], *line.points.last().unwrap()];
        assert!(ends.iter().all(on_edge), "{line:?}");
    }
    // The bottom face z = 0: its u lines are at x = 10/3 and 20/3 (or y, whichever its
    // parameters run along), its v lines at a quarter, a half and three quarters.
    for face in b.faces() {
        let mine = on_face(&all, face.id());
        assert_eq!(mine.len(), 5);
        // Each line is in the face's plane, at a constant coordinate along itself.
        for l in mine {
            let [p, q] = [l.points[0], *l.points.last().unwrap()];
            let same = [
                (p.x - q.x).abs() < 1e-9,
                (p.y - q.y).abs() < 1e-9,
                (p.z - q.z).abs() < 1e-9,
            ];
            assert!(same.iter().filter(|s| **s).count() >= 2, "{l:?}");
        }
    }
}

/// A plate's top face has a round hole: a line that runs through the hole is two lines, one
/// each side, and none of their points is inside the hole.
#[test]
fn lines_stop_at_a_hole() {
    let doc = Document::default();
    let hole = Hole {
        centre: [10.0, 10.0],
        radius: 3.0,
    };
    let made = plate(&frame(), [20.0, 20.0], mm(2.0), &[hole], &doc).unwrap();
    let b = made.body;
    // One line each way, at the middle of the face's box: through the hole's centre.
    let all = lines(&b, 0.05, 1, 1);
    let top: Vec<_> = all
        .iter()
        .filter(|l| l.points.iter().all(|p| (p.z - 2.0).abs() < 1e-9))
        .collect();
    // Two lines through the hole, each broken in two.
    assert_eq!(top.len(), 4, "{top:?}");
    for l in &top {
        for p in &l.points {
            let r = ((p.x - 10.0) * (p.x - 10.0) + (p.y - 10.0) * (p.y - 10.0)).sqrt();
            // The hole's chord sags inside the hole by at most the chord (0.05).
            assert!(r >= 3.0 - 0.05 - 1e-9, "a point inside the hole: {p:?}");
        }
    }
}

/// A cylinder's wall lines lie on it within the chord: its meridians (constant angle) are
/// straight, its rings (constant height) are polylines inscribed in its circles.
#[test]
fn a_cylinders_lines_sag_within_the_tolerance() {
    let doc = Document::default();
    let made = cylinder(&frame(), mm(10.0), mm(20.0), &doc).unwrap();
    let (b, wall) = (made.body, made.faces.wall);
    let chord = 0.05;
    let all = lines(&b, chord, 3, 2);
    let mine = on_face(&all, wall);
    // Three meridians and two rings (each a run of the wall's one period, ends on the seam).
    assert_eq!(mine.len(), 5);
    let radial = |p: &Point3| (p.x * p.x + p.y * p.y).sqrt();
    for l in &mine {
        assert!(l.points.len() >= 2);
        for p in &l.points {
            assert!(
                radial(p) <= 10.0 + 1e-9 && radial(p) >= 10.0 - chord - 1e-9,
                "{p:?} is {} from the axis",
                radial(p)
            );
            assert!((-1e-9..=20.0 + 1e-9).contains(&p.z));
        }
    }
    let rings = mine
        .iter()
        .filter(|l| l.points.iter().all(|p| (p.z - l.points[0].z).abs() < 1e-9))
        .count();
    assert_eq!(rings, 2);
}

/// A whole sphere's lines are one run each: a meridian runs from pole to pole, a parallel
/// round the sphere from the seam to the seam.
#[test]
fn a_whole_spheres_lines_are_one_run_each() {
    let doc = Document::default();
    let made = sphere(&frame(), mm(10.0), &doc).unwrap();
    let b = made.body;
    let all = lines(&b, 0.05, 4, 2);
    assert_eq!(all.len(), 6);
    let on_sphere = |p: &Point3| {
        let r = (p.x * p.x + p.y * p.y + p.z * p.z).sqrt();
        (10.0 - 0.05 - 1e-9..=10.0 + 1e-9).contains(&r)
    };
    assert!(all.iter().all(|l| l.points.iter().all(on_sphere)));
    // The meridians end in the poles.
    let reach = |l: &IsoLine| {
        let ends = [l.points[0], *l.points.last().unwrap()];
        ends.iter()
            .all(|p| (p.z.abs() - 10.0).abs() < 1e-9 && p.x.abs() + p.y.abs() < 1e-9)
    };
    assert_eq!(all.iter().filter(|l| reach(l)).count(), 4);
    // The parallels close on themselves.
    let round = |l: &IsoLine| l.points[0] == *l.points.last().unwrap();
    assert_eq!(all.iter().filter(|l| round(l)).count(), 2);
}

/// More lines than a direction takes are refused, none asked is nothing.
#[test]
fn too_many_lines_are_refused() {
    let doc = Document::default();
    let b = block(&frame(), [mm(1.0), mm(1.0), mm(1.0)], &doc)
        .unwrap()
        .body;
    let spec = TessSpec::new(mm(0.1), b.resolution()).unwrap();
    let ask = |u, v| isoparms(&b, &spec, u, v, &mut Budget::unlimited(), &Stop::new());
    assert!(matches!(
        ask(MAX_ISOPARMS + 1, 0),
        Err(TessError::Refused(TessRefusal::Isoparms { .. }))
    ));
    assert!(ask(0, 0).unwrap().is_empty());
    assert!(ask(MAX_ISOPARMS, 0).is_ok());
}

/// A torus's inner neck is concave: its lines lie on the display triangles, not behind them
/// where the surface curves away from the chords (the pin's `a_concave_necks_lines_lie_on_its_triangles`,
/// ported from bodyq's version).
#[test]
fn a_concave_necks_lines_lie_on_its_triangles() {
    let doc = Document::default();
    let b = torus(&Frame::WORLD, mm(22.0), mm(4.0), &doc).unwrap().body;
    let all = lines(&b, 0.05, 6, 6);
    assert!(all.len() >= 12, "{}", all.len());
    let spec = TessSpec::new(mm(0.05), b.resolution()).unwrap();
    let (mesh, _) = plan(&b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let on_mesh = |p: Point3| {
        mesh.triangles.iter().any(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            let (ab, ac, ap) = (b - a, c - a, p - a);
            let n = ab.cross(ac);
            let area = n.length();
            if area == 0.0 || ap.dot(n).abs() > 1e-9 * area {
                return false;
            }
            let (d00, d01, d11) = (ab.dot(ab), ab.dot(ac), ac.dot(ac));
            let (d20, d21) = (ap.dot(ab), ap.dot(ac));
            let den = d00 * d11 - d01 * d01;
            let v = (d11 * d20 - d01 * d21) / den;
            let w = (d00 * d21 - d01 * d20) / den;
            let slack = 1e-9 * d00.max(d11).sqrt() / area;
            v >= -slack && w >= -slack && v + w <= 1.0 + slack
        })
    };
    for l in &all {
        for p in &l.points {
            assert!(on_mesh(*p), "{p:?} off the mesh");
        }
    }
}

/// A meridian through a column of the sphere's nodes (an odd count puts the middle one at the
/// chart's middle, where the meshing places a node on every parallel) still reaches both poles:
/// it ends on a ring node next to the pole and is carried along the fan side into it.
#[test]
fn a_meridian_through_a_node_column_reaches_both_poles() {
    let doc = Document::default();
    let b = sphere(&frame(), mm(10.0), &doc).unwrap().body;
    for (u, chord) in [(1, 0.05), (3, 0.05), (5, 0.02), (7, 0.1)] {
        let all = lines(&b, chord, u, 0);
        assert_eq!(all.len(), u, "{u} meridians at {chord}");
        for l in &all {
            let ends = [l.points[0], *l.points.last().unwrap()];
            let mut z: Vec<f64> = ends
                .iter()
                .map(|p| {
                    assert!(
                        p.x.abs() + p.y.abs() < 1e-9,
                        "{u} at {chord}: end {p:?} off the axis"
                    );
                    p.z
                })
                .collect();
            z.sort_by(f64::total_cmp);
            assert!(
                (z[0] + 10.0).abs() < 1e-9 && (z[1] - 10.0).abs() < 1e-9,
                "{u} at {chord}: {z:?}"
            );
        }
    }
}
