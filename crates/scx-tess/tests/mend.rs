// Written for solidcorex. Apache-2.0.
//! Boundaries whose edges bound a region and whose polylines do not, mended on the polylines:
//! curves that run closer than their chords sag, and a straight edge that runs back along
//! another. Edges that cross stay refused. Bodies from `tests/data` are blends' results; the
//! others are built here, with their areas and volumes in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, Fin, RegionId,
    ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{Limits, read_text, write_text};
use scx_surface::{Plane, Surface};
use scx_tess::{Mesh, TessDefect, TessError, TessSpec, plan, tessellate, tessellate_faces};
use scx_testkit::bodies::made::{Span, extrude};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn read(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// A chord of 0.5% of the size of `b`.
fn spec(b: &Brep) -> TessSpec {
    let bx = b.bounding_box().unwrap();
    TessSpec::new(mm(0.005 * (bx.max() - bx.min()).length()), b.resolution()).unwrap()
}

fn mesh(b: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(b, spec, &mut Budget::unlimited(), &Stop::new())
}

fn plain(m: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    }
}

/// `m` is closed, with no fold and no degenerate triangle, and holds `area` and `volume`
/// within its chord.
fn sound(m: &Mesh, chord: f64, area: f64, volume: f64) {
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    let o = plain(m);
    assert_eq!(
        oracle::body_violations(&o, &on, oracle::Limits::default()),
        vec![]
    );
    let gap = oracle::volume_gap(&o, volume, oracle::chord_bound(chord, area));
    assert!(gap.holds(), "{gap:?}");
    assert!((o.area() / area - 1.0).abs() < 0.02, "{} {area}", o.area());
}

/// `b`'s area and volume from its surfaces.
fn measure(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-9).unwrap();
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    (
        area(b, acc, &mut s, &mut budget, &stop).unwrap().value,
        volume(b, acc, &mut s, &mut budget, &stop).unwrap().value,
    )
}

/// Blends whose boundaries were refused for their polylines alone: a block's outline round of
/// the notch's own depth, whose rails run along each other on two faces; a full round whose
/// rails share a run; and a round past an inside round, 0.1 mm from it where their chords sag
/// 0.2 and 0.3 mm.
#[test]
fn sound_bodies_with_tangled_polylines_mesh_closed() {
    for text in [
        include_str!("data/rails_run_along_each_other.txt"),
        include_str!("data/full_round_rails_share_a_run.txt"),
        include_str!("data/rounds_nearer_than_their_chords.txt"),
    ] {
        let b = read(text);
        let (area, volume) = measure(&b);
        let flat = spec(&b);
        for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
            let m = mesh(&b, &s).unwrap();
            sound(&m, s.chord().mm(), area, volume);
            let (p, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(stats.unmeshed.is_empty(), "{stats:?}");
            assert_eq!(p, m);
        }
    }
}

/// Wrong bodies a blend built: a chamfer's edge crosses the plane's inner loop, a chamfer face
/// is a bow-tie, and a round's rail crosses the upright edge it should end on. Their edges cross, and no chord makes a region of them.
#[test]
fn edges_that_cross_stay_refused() {
    for text in [
        include_str!("data/wrong_loops_cross.txt"),
        include_str!("data/wrong_loop_crosses_itself.txt"),
        include_str!("data/wrong_rail_crosses_an_upright.txt"),
    ] {
        let b = read(text);
        for scale in [1.0, 0.1] {
            let chord = mm(scale * spec(&b).chord().mm());
            let flat = TessSpec::new(chord, b.resolution()).unwrap();
            for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
                let TessError::Defect(TessDefect::Crossing { face }) = mesh(&b, &s).unwrap_err()
                else {
                    panic!("another refusal");
                };
                let (_, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
                let left: Vec<_> = stats.unmeshed.iter().map(|r| r.face).collect();
                assert_eq!(left, [face]);
            }
        }
    }
}

/// A face of [`solid`]: its ring of points, counter-clockwise from its front, and the cells in
/// front and behind, 0 for outside.
type Ring = (Vec<usize>, [usize; 2]);

/// Planar faces on `pts`, about as many solids as their rings name. The vertices are made in
/// the order `made`, and the faces from the last with `back`.
fn solid(pts: &[Point3], rings: &[Ring], made: impl Iterator<Item = usize>, back: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let cells = rings.iter().flat_map(|r| r.1).max().unwrap();
    let mut shells = vec![d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap()];
    for _ in 0..cells {
        let r = d.add_region(true).unwrap();
        shells.push(d.add_shell(ShellRecord::new(r)).unwrap());
    }
    let mut at = vec![None; pts.len()];
    for k in made {
        at[k] = Some(d.add_vertex(VertexRecord::new(pts[k])).unwrap());
    }
    let at: Vec<VertexId> = at.into_iter().map(Option::unwrap).collect();
    let mut lines: BTreeMap<(VertexId, VertexId), EdgeId> = BTreeMap::new();
    // The edge from one vertex to another, made once, from the lower id to the higher.
    let mut line = |d: &mut Draft, a: VertexId, b: VertexId| {
        let (lo, hi) = (a.min(b), a.max(b));
        let e = *lines.entry((lo, hi)).or_insert_with(|| {
            let [p, q] = [lo, hi].map(|v| d.vertex(v).unwrap().point());
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                [lo, hi],
            ))
            .unwrap()
        });
        let sense = if a < b {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        (e, sense)
    };
    let mut order: Vec<&Ring> = rings.iter().collect();
    if back {
        order.reverse();
    }
    for (ring, sides) in order {
        let o = pts[ring[0]];
        let next = |i: usize| ring[(i + 1) % ring.len()];
        let normal = (0..ring.len())
            .map(|i| (pts[ring[i]] - o).cross(pts[next(i)] - o))
            .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b);
        let frame = Frame::new(o, normal, pts[ring[1]] - o).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let lp: Vec<_> = (0..ring.len())
            .map(|i| line(&mut d, at[ring[i]], at[next(i)]))
            .collect();
        let loops = d.exact_loops(&surface, &[lp], &doc).unwrap();
        let sides = sides.map(|c| shells[c]);
        d.add_face(FaceRecord::new(surface, sides, loops)).unwrap();
    }
    // Three faces on an edge are listed counter-clockwise about it.
    for (&(a, b), &e) in &lines {
        let [p, q] = [a, b].map(|v| d.vertex(v).unwrap().point());
        let mut fins = d.adjacency_mut(e).unwrap().fins.clone();
        if fins.len() < 3 {
            continue;
        }
        let away = |f: &Fin| {
            let Surface::Plane(plane) = d.face(f.face).unwrap().surface() else {
                panic!("a plane")
            };
            let out = plane.frame().z().cross(q - p);
            match f.sense {
                Sense::Forward => out,
                Sense::Reversed => -out,
            }
        };
        let x = away(&fins[0]);
        let turn = |f: &Fin| {
            let w = away(f);
            let a = x.cross(w).dot(q - p).signum() * x.cross(w).length();
            fmath::atan2(a, x.dot(w)).rem_euclid(core::f64::consts::TAU)
        };
        fins.sort_by(|f, g| turn(f).total_cmp(&turn(g)));
        d.adjacency_mut(e).unwrap().fins = fins;
    }
    d.finish(&doc).unwrap().0
}

/// A block 5 by 8 by 4 with a wedge along `x` from 5 to 10, whose edge is in the block's top: the
/// top's outline goes on along `y = 0` to `x = 10` and comes back to `(5, -off)`. With two
/// `cells`, one more stands on the first upside down, the top between them.
fn spiked(off: f64, cells: usize, made: &[usize], back: bool) -> Brep {
    let mut pts = [(0.0, 0.0), (10.0, 0.0), (5.0, -off), (5.0, 8.0), (0.0, 8.0)]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
    let above = if cells == 1 { 0 } else { 2 };
    let mut rings = vec![(vec![0, 1, 2, 3, 4], [above, 1])];
    for cell in 1..=cells {
        let (z, first) = (if cell == 1 { -4.0 } else { 4.0 }, pts.len());
        let foot = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (5.0, 4.0 - off),
            (5.0, 8.0),
            (0.0, 8.0),
        ];
        pts.extend(foot.map(|(x, y)| Point3::new(x, y, z)));
        let f = |k: usize| first + k;
        for mut ring in [
            vec![f(5), f(4), f(3), f(2), f(1), f(0)],
            vec![f(0), f(1), 1, 0],
            vec![f(1), f(2), 1],
            vec![f(2), f(3), 2, 1],
            vec![f(3), f(4), 3, 2],
            vec![f(4), f(5), 4, 3],
            vec![f(5), f(0), 0, 4],
        ] {
            if cell == 2 {
                ring.reverse();
            }
            rings.push((ring, [0, cell]));
        }
    }
    let made: Vec<usize> = if made.is_empty() {
        (0..pts.len()).collect()
    } else {
        let rest = (made.len()..pts.len()).rev();
        made.iter().copied().chain(rest).collect()
    };
    solid(&pts, &rings, made.into_iter(), back)
}

fn zone() -> f64 {
    Resolution::DEFAULT.zone().mm()
}

/// The polylines of `m` as points, whichever way each runs.
fn polylines(m: &Mesh) -> Vec<Vec<[u64; 3]>> {
    let mut out: Vec<Vec<[u64; 3]>> = m
        .edges
        .iter()
        .map(|l| {
            let at = |i: &u32| {
                let p = m.positions[*i as usize];
                [p.x, p.y, p.z].map(f64::to_bits)
            };
            let mut ps: Vec<_> = l.points.iter().map(at).collect();
            if ps.last() < ps.first() {
                ps.reverse();
            }
            ps
        })
        .collect();
    out.sort();
    out
}

/// The spike's end vertex on the long edge, or past it by less than the resolution, or past it
/// by more but within the chord, where the two edges' chords cross (the pin's `snap_touches`):
/// the vertex goes into that edge for every face on it (its wall, its cap, and with two cells
/// the wall and the cap of the other), and its distance into the edge's chord. Past the chord
/// the edges cross, and are refused.
#[test]
fn a_vertex_within_the_resolution_of_an_edge_it_runs_back_along_is_put_in() {
    let walls = 60.0 + 40.0 + 8.0 + 20.0 * 2.0_f64.sqrt() + 24.0 + 20.0 + 32.0;
    for cells in [1, 2] {
        for part in [0.0, 0.5, 0.95, 1.05, 10.0] {
            let off = part * zone();
            let b = spiked(off, cells, &[], false);
            let flat = spec(&b);
            for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
                let m = mesh(&b, &s).unwrap_or_else(|e| panic!("{cells} {part} {s:?}: {e}"));
                let area = 40.0 + walls * cells as f64;
                if cells == 1 {
                    sound(&m, 1e-5, area, 200.0);
                }
                assert!((plain(&m).area() - area).abs() < 1e-3);
                let mut held = 0;
                for l in &m.edges {
                    let [first, inner @ .., last] = l.points.as_slice() else {
                        panic!("{}: no polyline", l.edge);
                    };
                    let [p, q] = [first, last].map(|i| m.positions[*i as usize]);
                    if !(p.z == 0.0 && q.z == 0.0 && (p - q).length() > 9.0) {
                        assert_eq!(l.chord.mm(), 0.0);
                        continue;
                    }
                    // The long edge has the vertex, `off` away and no more than rounding over.
                    let on = inner.iter().filter(|i| (**i as usize) < b.vertices().len());
                    assert_eq!(on.count(), 1, "{cells} {part}");
                    let chord = l.chord.mm();
                    assert!((off..off + 1e-14).contains(&chord), "{chord}");
                    held += 1;
                }
                assert_eq!(held, 1);
            }
        }
        for over in [1.5, 4.0] {
            let b = spiked(0.0, cells, &[], false);
            let chord = spec(&b).chord().mm();
            let b = spiked(over * chord, cells, &[], false);
            let e = mesh(&b, &spec(&b)).unwrap_err();
            assert!(
                matches!(e, TessError::Defect(TessDefect::Crossing { .. })),
                "{over}: {e}"
            );
        }
    }
}

/// One spiked body with its vertices and its faces made in other orders, and its faces listed
/// in another order: the edges' polylines are the same points.
#[test]
fn the_points_put_in_do_not_depend_on_order() {
    let off = 0.5 * zone();
    let first = spiked(off, 2, &[], false);
    let flat = spec(&first);
    for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
        let want = polylines(&mesh(&first, &s).unwrap());
        for (vertices, back) in [
            ([4, 3, 2, 1, 0], false),
            ([2, 0, 4, 1, 3], true),
            ([0, 1, 2, 3, 4], true),
        ] {
            let b = spiked(off, 2, &vertices, back);
            assert_eq!(polylines(&mesh(&b, &s).unwrap()), want);
            let mut ids: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
            let listed = |ids: &[FaceId]| {
                tessellate_faces(&b, &s, ids, &mut Budget::unlimited(), &Stop::new()).unwrap()
            };
            let there = listed(&ids);
            ids.reverse();
            assert_eq!(listed(&ids), there);
        }
    }
}

/// An edge's end vertex on another edge that neither edge goes on along from there: a touch,
/// refused as it was.
#[test]
fn a_vertex_on_an_edge_it_does_not_run_along_is_refused() {
    let outline = [(0.0, 0.0), (10.0, 0.0), (10.0, 8.0), (5.0, 0.0), (0.0, 8.0)];
    let top = outline.map(|(x, y)| Point3::new(x, y, 0.0));
    let foot = outline.map(|(x, y)| Point3::new(x, y, -4.0));
    let mut pts = [top, foot].concat();
    // The notch's walls lean: only the vertex is on the edge.
    for k in [7, 8, 9] {
        pts[k].y += 2.0;
    }
    let mut rings = vec![(vec![0, 1, 2, 3, 4], [0, 1]), (vec![9, 8, 7, 6, 5], [0, 1])];
    for k in 0..5 {
        let n = (k + 1) % 5;
        rings.push((vec![5 + k, 5 + n, n, k], [0, 1]));
    }
    let b = solid(&pts, &rings, 0..10, false);
    let e = mesh(&b, &spec(&b)).unwrap_err();
    assert!(
        matches!(
            e,
            TessError::Defect(
                TessDefect::Crack { .. }
                    | TessDefect::Crossing { .. }
                    | TessDefect::Duplicate { .. }
            )
        ),
        "{e}"
    );
}

/// A disc of radius 10 in two arcs with a round hole of radius 6, `gap` from it at `(10, 0)`,
/// where the disc's chord passes over the hole.
fn crescent(gap: f64) -> Brep {
    let doc = Document::default();
    let (c, s) = (0.995_004_165_278_025_8, 0.099_833_416_646_828_15);
    let (p, q) = (
        Point2::new(10.0 * c, -10.0 * s),
        Point2::new(10.0 * c, 10.0 * s),
    );
    let o = Point2::new(0.0, 0.0);
    let ring = vec![
        Segment::arc(o, p, q, Sense::Forward),
        Segment::arc(o, q, p, Sense::Forward),
    ];
    let hole = vec![Segment::circle(
        Point2::new(4.0 - gap, 0.0),
        6.0,
        Sense::Forward,
    )];
    let r = Region::new(ring, vec![hole], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    extrude(&r, &frame.unwrap(), Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// Circles down to five times the resolution apart are cut until their chords part.
#[test]
fn near_misses_are_cut_until_the_chords_part() {
    let pi = core::f64::consts::PI;
    for gap in [0.02, 1e-3, 5.0 * zone()] {
        let b = crescent(gap);
        let s = TessSpec::new(mm(0.5), b.resolution()).unwrap();
        let (area, volume) = (128.0 * pi + 128.0 * pi, 256.0 * pi);
        let m = mesh(&b, &s).unwrap();
        let gap_of = oracle::volume_gap(&plain(&m), volume, oracle::chord_bound(0.5, area));
        assert!(gap_of.holds(), "{gap_of:?}");
        let on = oracle::violations(&plain(&m), oracle::Limits::default());
        assert_eq!(on, vec![], "{gap}");
    }
}

/// A quarter disc of radius 10 with a notch cut from below, whose corner stands `gap` inside the
/// arc near the arc's start, where the arc's chord passes over it; its outline begun at side
/// `first`.
fn notched(gap: f64, first: usize) -> Brep {
    let doc = Document::default();
    let at = Point2::new;
    let t = 0.025;
    let r = (10.0 - gap) / (1.0 + t * t);
    let corner = at(r * (1.0 - t * t), r * 2.0 * t);
    let ends = [
        at(10.0, 0.0),
        at(0.0, 10.0),
        at(0.0, 0.0),
        at(4.0, 0.0),
        at(4.0, corner.y),
        corner,
        at(corner.x, 0.0),
    ];
    let mut ring = vec![Segment::arc(ends[2], ends[0], ends[1], Sense::Forward)];
    ring.extend((1..7).map(|k| Segment::line(ends[k], ends[(k + 1) % 7])));
    ring.rotate_left(first);
    let r = Region::new(ring, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    extrude(&r, &frame.unwrap(), Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// Edges farther apart than the resolution are cut until their chords part, wherever the
/// outline begins, so whichever was made first. Nearer, they meet: the corner goes into the
/// arc's chord where the two cross (the pin's `snap_touches`), and the cap is pinched there; but
/// the round wall then runs along the notch's upright edge at the corner, a side of three faces'
/// triangles, and the body is refused at that edge (the pin meshes it, a side of four
/// triangles).
#[test]
fn the_resolution_parts_edges_mended_from_edges_refused() {
    let gap = 4.0 * zone();
    for first in 0..7 {
        let made = write_text(&notched(gap, first)).unwrap();
        // The same body in a document whose resolution the gap is `out` times.
        let at = |out: f64| {
            let doc = Document::with_resolution(Resolution::new(mm(gap / out)).unwrap());
            let b = read_text(&made, &doc, Limits::default()).unwrap();
            let s = TessSpec::new(mm(0.5), b.resolution()).unwrap();
            let m = mesh(&b, &s);
            (b, m)
        };
        for out in [1.1, 2.0] {
            let (b, m) = at(out);
            let (m, (area, volume)) = (m.unwrap(), measure(&b));
            let gap_of = oracle::volume_gap(&plain(&m), volume, oracle::chord_bound(0.5, area));
            assert!(gap_of.holds(), "{gap_of:?}");
            let on = oracle::violations(&plain(&m), oracle::Limits::default());
            assert_eq!(on, vec![], "{first} {out}");
        }
        for out in [0.99, 0.5] {
            let (b, m) = at(out);
            let e = m.unwrap_err();
            let TessError::Defect(TessDefect::Crack { edge }) = e else {
                panic!("{first} {out}: {e}")
            };
            // The upright edge at the corner: a line between two planes, the notch's walls.
            let edge = b.edge(edge).unwrap();
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                panic!("{first} {out}: no curve")
            };
            assert!(matches!(curve, Curve::Line(_)), "{first} {out}");
            let walls = edge.uses().map(|u| u.face().surface());
            assert!(walls.into_iter().all(|s| matches!(s, Surface::Plane(_))));
        }
    }
}
