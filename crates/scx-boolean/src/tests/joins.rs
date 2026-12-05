// Written for solidcorex. Apache-2.0.
//! Edges that run on along one line or circle are joined whichever way each is stored (PF904).
//!
//! The pin decides the same way: `is_topological_vertex` takes both tangents in the direction
//! of travel through the vertex, so a vertex in the middle of a line goes however its two
//! edges run, and one where the path turns back stays.

use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;

use super::face_face::{Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, near, volume};
use super::{cuboid, pt};
use crate::build::{backwards, lines_run_on};

/// The body with `picked` edges stored the other way: the same solid.
fn stored_backwards(body: &Brep, doc: Document, picked: fn(&Edge<'_>) -> bool) -> Brep {
    let along: Vec<EdgeId> = body.edges().filter(picked).map(Edge::id).collect();
    assert!(!along.is_empty());
    let mut d = body.edit();
    for &e in &along {
        let g = d.edge_mut(e).unwrap();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            panic!("no curve");
        };
        let (curve, interval) = backwards(curve, *interval).unwrap();
        g.shape = EdgeShape::Curve { curve, interval };
        g.ends.swap(0, 1);
    }
    for f in body.faces() {
        let loops: Vec<Vec<_>> = f
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| match (along.contains(&u.edge), u.sense) {
                        (false, s) => (u.edge, s),
                        (true, Sense::Forward) => (u.edge, Sense::Reversed),
                        (true, Sense::Reversed) => (u.edge, Sense::Forward),
                    })
                    .collect()
            })
            .collect();
        let new = d.exact_loops(f.surface(), &loops, &doc).unwrap();
        d.edit_face(f.id(), |r| r.loops = new).unwrap();
    }
    d.finish(&doc).unwrap().0
}

/// The body with its edges along x stored the other way.
fn turned(body: &Brep, doc: Document) -> Brep {
    stored_backwards(body, doc, |e| {
        let d = e.end().point() - e.start().point();
        d.x.abs() > d.y.abs() + d.z.abs()
    })
}

#[test]
fn pieces_of_a_line_join_however_each_is_stored() {
    // Each result is a block: a vertex left on one of its edges would show in the counts. The
    // pieces' ids go the other way round with the operands swapped.
    let doc = Document::default();
    let (lo, hi) = (
        cuboid([0.0; 3], [10.0; 3], doc),
        cuboid([10.0, 0.0, 0.0], [15.0, 10.0, 10.0], doc),
    );
    let over = cuboid([5.0, 0.0, 0.0], [15.0, 10.0, 10.0], doc);
    let each = |b: &Brep| [b.clone(), turned(b, doc)];
    for (b, what) in [(&hi, "flush"), (&over, "overlapping")] {
        for (i, a) in each(&lo).iter().enumerate() {
            for (j, b) in each(b).iter().enumerate() {
                for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                    let d = checked(a, b, UNION, doc);
                    let got = [
                        d.body.faces().count(),
                        d.body.edges().count(),
                        d.body.vertices().count(),
                    ];
                    assert_eq!(got, [6, 12, 8], "{what} {i} {j} order {order}");
                    near(volume(&d.body), 1500.0, 1e-12);
                }
            }
        }
    }
    // The same operands where nothing runs on: a corner stays a corner.
    for a in &each(&lo) {
        for b in &each(&over) {
            for (op, v) in [(INTERSECT, 500.0), (SUBTRACT, 500.0)] {
                let d = checked(a, b, op, doc);
                assert_eq!((d.body.edges().count(), d.body.vertices().count()), (12, 8));
                near(volume(&d.body), v, 1e-12);
            }
        }
    }
}

#[test]
fn pieces_that_fold_back_on_each_other_stay_apart() {
    // Two pieces of the x axis that meet at x = 5, as the first running into the vertex and
    // the second out of it. Read along the path, `back` returns over the first piece.
    let span = |a, b| Extent1d::new(a, b).unwrap();
    let x = Line::new(pt([0.0; 3]), pt([1.0, 0.0, 0.0]) - pt([0.0; 3])).unwrap();
    let first = (&x, span(0.0, 5.0));
    let turn = |i| {
        let (Curve::Line(l), i) = backwards(&Curve::Line(x), i).unwrap() else {
            panic!("a line turned is a line");
        };
        (l, i)
    };
    let (back, i) = turn(span(2.0, 5.0));
    assert_eq!(
        (back.point(i.min()), back.point(i.max())),
        (x.point(5.0), x.point(2.0))
    );
    for keep_first in [true, false] {
        assert!(lines_run_on(first, (&back, i), keep_first, 1e-5).is_none());
        assert!(
            lines_run_on(
                (&back, span(-9.0, -5.0)),
                (&x, span(5.0, 8.0)),
                keep_first,
                1e-5
            )
            .is_none()
        );
        // One running on, stored from its far end to the vertex, does join once turned.
        let far = Line::new(pt([8.0, 0.0, 0.0]), pt([0.0; 3]) - pt([1.0, 0.0, 0.0])).unwrap();
        let (Curve::Line(on), j) = backwards(&Curve::Line(far), span(0.0, 3.0)).unwrap() else {
            panic!("a line turned is a line");
        };
        let (line, k) = lines_run_on(first, (&on, j), keep_first, 1e-5).unwrap();
        assert_eq!(
            (line.point(k.min()), line.point(k.max())),
            (x.point(0.0), x.point(8.0))
        );
    }
}

#[test]
fn arcs_of_a_circle_join_however_each_is_stored() {
    // Two quarters of a disc, flush along x = 0, are half a disc: 4 faces, 6 edges, 4
    // vertices, its two arcs whole.
    let doc = Document::default();
    let disc = cyl([0.0; 3], Z, [0.0, -1.0, 0.0], 5.0, 2.0, doc);
    let quarter = |x0: f64| {
        let part = cuboid([x0, 0.0, -1.0], [x0 + 10.0, 10.0, 5.0], doc);
        checked(&disc, &part, INTERSECT, doc).body
    };
    let each = |b: Brep| {
        let back = stored_backwards(&b, doc, |e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        });
        [b, back]
    };
    let (left, right) = (each(quarter(-10.0)), each(quarter(0.0)));
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            for (order, [a, b]) in [[a, b], [b, a]].into_iter().enumerate() {
                let d = checked(a, b, UNION, doc);
                let got = [
                    d.body.faces().count(),
                    d.body.edges().count(),
                    d.body.vertices().count(),
                ];
                assert_eq!(got, [4, 6, 4], "{i} {j} order {order}");
                near(volume(&d.body), 25.0 * std::f64::consts::PI, 1e-10);
            }
        }
    }
}
