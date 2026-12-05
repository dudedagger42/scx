// Written for solidcorex. Apache-2.0.
//! Clearance of balls and tubes past the ratio limit (PT30; the pin's wide-vertex and
//! `TubeNotClear` checks, research 88), on testkit bodies only. The truths are
//! constructions: the unit block of seed 0 has its faces a side apart, so a vertex ball of
//! radius `r` reaches no face it does not bound while `r` is well under a side, and every
//! such face once `r` is past the farthest one.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, Entity};
use scx_check::{CheckError, Finding, Findings, Scope, Undecided, Why};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_testkit::bodies::{Kind, generate};

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(b: &Brep, settings: &Settings, stop: &Stop, scope: Scope) -> Result<Findings, CheckError> {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    scx_check::check(b, &mut cx, scope)
}

fn found(b: &Brep, scope: Scope) -> Findings {
    run(b, &Settings::new(), &Stop::new(), scope).unwrap()
}

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// `kind`'s body of seed 0 and size 1 with its first vertex's accuracy set to `mm`; the
/// vertex.
fn wide_vertex(k: Kind, mm: f64) -> (Brep, Entity) {
    wide_vertex_of(k, 1, mm)
}

/// As [`wide_vertex`], of `size`.
fn wide_vertex_of(k: Kind, size: usize, mm: f64) -> (Brep, Entity) {
    let b = finish(generate(k, 0, size).unwrap().draft);
    let v = b.vertices().next().unwrap().id();
    let mut d = generate(k, 0, size).unwrap().draft;
    d.vertex_mut(v).unwrap().accuracy = recorded(mm);
    (finish(d), Entity::Vertex(v))
}

/// As [`wide_vertex`], the longest edge, its accuracy `ratio` of its length.
fn wide_edge(k: Kind, ratio: f64) -> (Brep, Entity) {
    let b = finish(generate(k, 0, 1).unwrap().draft);
    let length = |e: &scx_brep::Edge<'_>| e.bounding_box().unwrap().size().length();
    let e = b
        .edges()
        .max_by(|x, y| length(x).total_cmp(&length(y)))
        .unwrap();
    let mm = ratio * length(&e);
    let e = e.id();
    let mut d = generate(k, 0, 1).unwrap().draft;
    d.edge_mut(e).unwrap().accuracy = recorded(mm);
    (finish(d), Entity::Edge(e))
}

fn tubes(f: &Findings) -> Vec<(Entity, Entity)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::TubeNotClear {
                entity, reaches, ..
            } => Some((*entity, *reaches)),
            _ => None,
        })
        .collect()
}

fn zone(b: &Brep) -> f64 {
    b.resolution().zone().mm()
}

/// The pin's Test #82: under the limit nothing is asked; from the limit (the limit itself
/// is outside) to twice it the vertex is held by its ball's clearance, here clear; past
/// twice it the vertex is wide whatever its clearance. (The pin's
/// `the_limit_itself_is_outside` and the ratio half of
/// `a_vertex_past_the_ratio_limit_is_accepted_only_where_its_ball_clears_other_topology`.)
#[test]
fn a_vertex_from_the_limit_to_twice_it_is_held_by_its_clearance() {
    let z = zone(&finish(generate(Kind::Block, 0, 1).unwrap().draft));
    for (ratio, wide) in [
        (999.0, false),
        (1000.0, false),
        (2000.0, false),
        (2050.0, true),
    ] {
        let (b, v) = wide_vertex(Kind::Block, ratio * z);
        let f = found(&b, Scope::Full);
        assert!(f.undecided.is_empty(), "{ratio}: {:?}", f.undecided);
        if wide {
            let [Finding::WideVertex { vertex, limit, .. }] = f.list[..] else {
                panic!("{ratio}: {:?}", f.list);
            };
            assert_eq!(Entity::Vertex(vertex), v);
            assert_eq!(limit.mm(), 2000.0 * z);
        } else {
            assert!(f.list.is_empty(), "{ratio}: {:?}", f.list);
        }
    }
}

/// A ball wider than the block reaches the three faces and the edges its vertex does not
/// bound; widening the vertex does not widen its neighbourhood with it (the pin's
/// `widening_a_vertex_does_not_expand_its_neighbourhood_to_the_opposite_face`). Each
/// vertex is reported once. Under Import there is no upper limit, so only clearance holds
/// it; a ball under half a side reaches nothing.
#[test]
fn a_ball_reaching_a_face_it_does_not_bound_is_not_clear() {
    let (b, _) = wide_vertex(Kind::Block, 0.3);
    for scope in [Scope::Import, Scope::Stitched] {
        let f = found(&b, scope);
        assert!(tubes(&f).is_empty() && f.undecided.is_empty(), "{f:?}");
    }
    let (b, v2) = wide_vertex(Kind::Block, 2.0);
    let Entity::Vertex(id) = v2 else {
        unreachable!()
    };
    let own: Vec<_> = b.vertex(id).unwrap().edges().map(|e| e.id()).collect();
    for scope in [Scope::Import, Scope::Stitched] {
        let f = found(&b, scope);
        let t = tubes(&f);
        assert_eq!(t.len(), 1, "{scope:?}: {t:?}");
        let (entity, reaches) = t[0];
        assert_eq!(entity, v2);
        match reaches {
            Entity::Face(face) => {
                let face = b.face(face).unwrap();
                assert!(
                    !face.uses().any(|u| own.contains(&u.edge().id())),
                    "{face:?}"
                );
            }
            Entity::Edge(e) => assert!(!own.contains(&e)),
            other => panic!("{other:?}"),
        }
        let Some(Finding::TubeNotClear {
            distance, allowed, ..
        }) = f
            .list
            .iter()
            .find(|x| matches!(x, Finding::TubeNotClear { .. }))
        else {
            unreachable!()
        };
        assert!(distance.upper() <= allowed.mm(), "{distance:?} {allowed:?}");
    }
}

/// Round walls: the torus of seed 0 and size 4 has major radius 2, minor 1 and its first
/// vertex at (3, 0, 0) on the outer equator. Faces and edges across the tube are within the
/// ball's box at radius 1.3 but on the surface at least `sqrt 2` away, so the search must
/// prove the round geometry clear (the pin's round-wall and rim tests, on the curved faces
/// scx has); at radius 1.5 the vertex `sqrt 2` away on the tube's top is reached.
#[test]
fn a_ball_is_proved_clear_of_round_walls_and_reaches_past_them() {
    let (b, _) = wide_vertex_of(Kind::Torus, 4, 1.3);
    let first = b.vertices().next().unwrap().point();
    assert!((first.x - 3.0).abs() < 1e-9 && first.y.abs() < 1e-9 && first.z.abs() < 1e-9);
    let f = found(&b, Scope::Import);
    assert!(tubes(&f).is_empty(), "{:?}", f.list);
    assert!(
        !f.undecided
            .iter()
            .any(|u| matches!(u, Undecided::TubeNotClear { .. })),
        "{:?}",
        f.undecided
    );
    let (b, v) = wide_vertex_of(Kind::Torus, 4, 1.5);
    let f = found(&b, Scope::Import);
    let t = tubes(&f);
    assert_eq!(t.len(), 1, "{t:?}");
    assert_eq!(t[0].0, v);
    for x in &f.list {
        if let Finding::TubeNotClear { distance, .. } = x {
            assert!(distance.upper() <= 1.5 + 1e-4, "{x:?}");
        }
    }
}

/// An edge tube is asked under Import and Stitched (09 §6.3), never under Full, where an
/// edge past the limit is wide. The prism of seed 0 is a square of side `sqrt 2` and height
/// 1: a top edge's tube a fifth of its length wide is clear, one nine tenths of it (1.27)
/// reaches the base a height away.
#[test]
fn an_edge_tube_is_asked_outside_full_only() {
    let (b, _) = wide_edge(Kind::Prism, 0.2);
    assert!(tubes(&found(&b, Scope::Import)).is_empty());
    let (b, e) = wide_edge(Kind::Prism, 0.9);
    for scope in [Scope::Import, Scope::Stitched] {
        let t = tubes(&found(&b, scope));
        assert!(!t.is_empty() && t.iter().all(|(x, _)| *x == e), "{t:?}");
    }
    let f = found(&b, Scope::Full);
    assert!(tubes(&f).is_empty());
    assert!(f.list.iter().any(|x| matches!(x, Finding::WideEdge { .. })));
    // Faces that far off are undecided at once, not cut until the pieces run out (PF87).
    let cut = |u: &Undecided| {
        matches!(
            u,
            Undecided::FacesCross {
                why: Why::Exhausted,
                ..
            }
        )
    };
    assert!(!f.undecided.iter().any(cut), "{:?}", f.undecided);
}

/// A search whose share of the budget runs out is undecided with why, never passed or
/// failed (the pin's inconclusive queries, typed); a set stop is `Cancelled`.
#[test]
fn a_short_budget_leaves_the_ball_undecided_and_a_stop_cancels() {
    let (b, _) = wide_vertex_of(Kind::Torus, 4, 1.3);
    let spent = found(&b, Scope::Import).spent.work;
    let mut seen = false;
    for limit in (1..40).map(|k| spent * k / 40) {
        if let Ok(f) = run(
            &b,
            &Settings::new().with_budget(limit),
            &Stop::new(),
            Scope::Import,
        ) {
            assert!(tubes(&f).is_empty(), "{limit}: {:?}", f.list);
            seen |= f.undecided.iter().any(|u| {
                matches!(
                    u,
                    Undecided::TubeNotClear {
                        why: Why::Exhausted,
                        ..
                    }
                )
            });
        }
    }
    assert!(seen);
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&b, &Settings::new(), &stop, Scope::Import).unwrap_err(),
        CheckError::Cancelled
    );
}

/// `tube_clearance` asks one ball or tube at its reach whatever its width (the pin's
/// `vertex_ball_reaches`, as `heal::bad_gaps` probes each growth): a ball at the zone or
/// under half a side is clear, one wider than the block reaches what the check finds it
/// reaching; a face is not asked.
#[test]
fn one_ball_is_asked_at_any_width() {
    let ask = |b: &Brep, e: Entity| {
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new();
        let mut scratch = Scratch::default();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::tube_clearance(b, e, &mut cx).unwrap()
    };
    let plain = finish(generate(Kind::Block, 0, 1).unwrap().draft);
    for v in plain.vertices() {
        assert!(ask(&plain, Entity::Vertex(v.id())).is_clean());
    }
    for e in plain.edges() {
        assert!(ask(&plain, Entity::Edge(e.id())).is_clean());
    }
    let f = plain.faces().next().unwrap().id();
    assert!(ask(&plain, Entity::Face(f)).is_clean());
    let (b, v) = wide_vertex(Kind::Block, 0.3);
    assert!(ask(&b, v).is_clean());
    let (b, v) = wide_vertex(Kind::Block, 2.0);
    let one = ask(&b, v);
    assert!(one.undecided.is_empty(), "{one:?}");
    assert_eq!(tubes(&one), tubes(&found(&b, Scope::Import)));
}
