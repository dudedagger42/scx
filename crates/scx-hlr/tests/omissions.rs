// Written for solidcorex. Apache-2.0.
//! What a drawing leaves out (`scx_hlr::Omissions`; the pin's `Prepared::omit_edges`,
//! `restrict_line_edge` and `clip_silhouettes`, #23856): a whole edge, the part of a straight
//! edge outside given fractions, the part of a straight silhouette inside a strip. Each left-out
//! part is absent from the drawing and the rest is as it was drawn.
#![allow(clippy::unwrap_used, clippy::float_cmp)]

mod common;

use common::{mm, p, v, view};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_hlr::{
    BadRanges, Drawing, DrawnLine, HlrError, Omissions, SilhouetteClip, SilhouetteCurve, Source,
    prepare,
};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_testkit::bodies::made;

fn draw(body: &Brep, o: &Omissions) -> Result<Drawing, HlrError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bodies = [(body, Frame::WORLD)];
    let scene = prepare(&bodies, &mut cx)?;
    scene.hidden_lines_without(&view(v(0.3, 1.0, -0.4)), o, &mut cx)
}

fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [mm(4.0), mm(3.0), mm(2.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn edge_lines(d: &Drawing, e: EdgeId) -> Vec<&DrawnLine> {
    d.lines
        .iter()
        .filter(|l| l.source == Source::Edge(e))
        .collect()
}

fn covered(l: &DrawnLine) -> f64 {
    l.spans.iter().map(|s| s.t.max() - s.t.min()).sum()
}

#[test]
fn an_omitted_edge_is_not_drawn_and_the_rest_is_as_it_was() {
    let body = block();
    let whole = draw(&body, &Omissions::default()).unwrap();
    let gone = body
        .edges()
        .find(|e| !edge_lines(&whole, e.id()).is_empty())
        .unwrap()
        .id();
    let mut o = Omissions::default();
    o.omit_edges(0, [gone]);
    let less = draw(&body, &o).unwrap();
    assert!(edge_lines(&less, gone).is_empty());
    assert_eq!(less.lines.len() + 1, whole.lines.len());
    // the faces still occlude: every other line is drawn as before
    for l in whole
        .lines
        .iter()
        .filter(|l| l.source != Source::Edge(gone))
    {
        assert!(less.lines.contains(l), "{l:?}");
    }
}

#[test]
fn a_restricted_line_edge_is_drawn_only_where_asked() {
    let body = block();
    let whole = draw(&body, &Omissions::default()).unwrap();
    let e = body
        .edges()
        .find(|e| !edge_lines(&whole, e.id()).is_empty())
        .unwrap();
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        panic!("a curve edge")
    };
    let span = interval.max() - interval.min();
    let mut o = Omissions::default();
    o.restrict_line_edge(0, e.id(), &[[0.25, 0.5], [0.75, 1.0]])
        .unwrap();
    let less = draw(&body, &o).unwrap();
    let lines = edge_lines(&less, e.id());
    assert!(!lines.is_empty());
    let total: f64 = lines.iter().map(|l| covered(l)).sum();
    assert!((total - 0.5 * span).abs() < 1e-9, "{total} of {span}");
    // inside the asked fractions only
    for l in &lines {
        for s in &l.spans {
            let (a, b) = (
                (s.t.min() - interval.min()) / span,
                (s.t.max() - interval.min()) / span,
            );
            let inside = |lo: f64, hi: f64| a >= lo - 1e-9 && b <= hi + 1e-9;
            assert!(inside(0.25, 0.5) || inside(0.75, 1.0), "{a} {b}");
        }
    }
}

#[test]
fn ranges_are_refused_unsorted_and_on_an_edge_that_is_no_line() {
    let body = block();
    let e = body.edges().next().unwrap().id();
    let mut o = Omissions::default();
    for bad in [
        vec![[0.5, 0.25]],
        vec![[0.0, 0.5], [0.4, 1.0]],
        vec![[-0.1, 0.5]],
        vec![[0.5, 1.5]],
    ] {
        assert_eq!(o.restrict_line_edge(0, e, &bad), Err(BadRanges::NotSorted));
    }
    // a circle edge of a cylinder
    let cylinder = made::cylinder(&Frame::WORLD, mm(2.0), mm(5.0), &Document::default())
        .unwrap()
        .body;
    let circle = cylinder
        .edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { curve, .. } if matches!(curve, scx_curve::Curve::Circle(_))))
        .unwrap()
        .id();
    o.restrict_line_edge(0, circle, &[[0.0, 0.5]]).unwrap();
    let bodies = [(&cylinder, Frame::WORLD)];
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let scene = prepare(&bodies, &mut cx).unwrap();
    let r = scene.hidden_lines_without(&view(v(0.3, 1.0, -0.4)), &o, &mut cx);
    assert_eq!(
        r.unwrap_err(),
        HlrError::NotALineEdge {
            body: 0,
            edge: circle
        }
    );
}

#[test]
fn a_clipped_strip_of_a_straight_silhouette_is_not_drawn() {
    // A cylinder of radius 2 and height 5 seen along y: its generators at x = +-2. The strip
    // stands in the plane of the one at x = 2 and covers heights 1..2 there.
    let cylinder = made::cylinder(&Frame::WORLD, mm(2.0), mm(5.0), &Document::default())
        .unwrap()
        .body;
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bodies = [(&cylinder, Frame::WORLD)];
    let scene = prepare(&bodies, &mut cx).unwrap();
    let side = view(v(0.0, 1.0, 0.0));
    let whole = scene
        .hidden_lines_without(&side, &Omissions::default(), &mut cx)
        .unwrap();
    let mut o = Omissions::default();
    let clip = SilhouetteClip::new(
        p(2.0, -1.0, 0.0),
        p(2.0, 1.0, 0.0),
        v(0.0, 0.0, 1.0),
        vec![[1.0, 2.0]],
        1e-6,
    )
    .unwrap();
    o.clip_silhouettes(0, [clip]);
    let less = scene.hidden_lines_without(&side, &o, &mut cx).unwrap();
    let at_two = |d: &Drawing| -> Vec<(f64, f64)> {
        d.lines
            .iter()
            .filter(|l| {
                matches!(&l.source, Source::Silhouette {
                    curve: SilhouetteCurve::Line(g),
                    ..
                } if (g.point(0.0).x - 2.0).abs() < 1e-9)
            })
            .flat_map(|l| {
                let Source::Silhouette { curve, .. } = &l.source else {
                    unreachable!()
                };
                l.spans
                    .iter()
                    .map(|s| (curve.point(s.t.min()).z, curve.point(s.t.max()).z))
                    .collect::<Vec<_>>()
            })
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect()
    };
    let (before, after) = (at_two(&whole), at_two(&less));
    let length = |v: &[(f64, f64)]| v.iter().map(|(a, b)| b - a).sum::<f64>();
    assert!((length(&before) - 5.0).abs() < 1e-9, "{before:?}");
    assert!((length(&after) - 4.0).abs() < 1e-9, "{after:?}");
    assert!(
        after
            .iter()
            .all(|&(a, b)| b <= 1.0 + 1e-9 || a >= 2.0 - 1e-9),
        "{after:?}"
    );
}
