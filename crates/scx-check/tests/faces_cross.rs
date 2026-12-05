// Written for solidcorex. Apache-2.0.
//! Faces that cross (research 74 §3.3, CF3), on testkit bodies only. The recipe is a
//! cavity whose void is turned 45 degrees about z and pushed along x until its vertical
//! edge pokes `delta` through the outer +x wall. The wall crosses the void's four faces at
//! that edge: each side face (at 45 degrees to the wall) runs `delta sqrt 2` past the
//! crossing to the poking edge, and each of the top and bottom faces pokes a triangle tip
//! through, the middle of the crossing `delta / sqrt 2` from the tip's sides. At `10 acc`
//! all four are found, at `acc` the allowance, at `acc / 10` clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_4, SQRT_2};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{CheckError, Finding, Findings, Scope, Undecided};
use scx_curve::ParamShift;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::UvMap;
use scx_testkit::bodies::{Kind, generate};

const ACC: f64 = 1e-5;

fn finish(d: scx_brep::Draft) -> Brep {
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

fn crosses(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::FacesCross { .. }))
        .collect()
}

/// The poking cavity: the body, the outer +x face, and the void's four faces at the poking
/// edge with their depths' truths (in id order).
fn poking(delta: f64) -> (Brep, FaceId, Vec<(FaceId, f64)>) {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let points: Vec<(VertexId, Point3)> = d.vertices().map(|v| (v.id(), v.point())).collect();
    let lo = points.iter().fold([f64::INFINITY; 3], |m, (_, p)| {
        [m[0].min(p.x), m[1].min(p.y), m[2].min(p.z)]
    });
    let hi = points.iter().fold([f64::NEG_INFINITY; 3], |m, (_, p)| {
        [m[0].max(p.x), m[1].max(p.y), m[2].max(p.z)]
    });
    // Seed 0: the outer box [0, 3]^3, the void [1, 2]^3, unturned.
    assert_eq!((lo, hi), ([0.0; 3], [3.0; 3]));
    let inside = |p: Point3| {
        let c = [p.x, p.y, p.z];
        (0..3).all(|i| c[i] > lo[i] + 0.25 && c[i] < hi[i] - 0.25)
    };
    let inner_v: BTreeSet<VertexId> = points
        .iter()
        .filter(|(_, p)| inside(*p))
        .map(|(v, _)| *v)
        .collect();
    assert_eq!(inner_v.len(), 8);
    let inner_e: BTreeSet<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| inner_v.contains(v)))
        .map(|e| e.id())
        .collect();
    let inner_f: BTreeSet<FaceId> = d
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .all(|lp| lp.uses.iter().all(|u| inner_e.contains(&u.edge)))
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(inner_f.len(), 6);

    let centre = Point3::new(1.5, 1.5, 1.5);
    let turn = Affine::rotation(centre, Vec3::new(0.0, 0.0, 1.0), FRAC_PI_4).unwrap();
    let reach = inner_v
        .iter()
        .map(|v| turn.apply(points.iter().find(|(w, _)| w == v).unwrap().1).x)
        .fold(f64::NEG_INFINITY, f64::max);
    let map = Affine::translation(Vec3::new(hi[0] + delta - reach, 0.0, 0.0)) * turn;

    for (v, p) in &points {
        if inner_v.contains(v) {
            d.vertex_mut(*v).unwrap().point = map.apply(*p);
        }
    }
    for e in &inner_e {
        let g = d.edge_mut(*e).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a cavity's edge is a curve");
        };
        let (moved, shift) = curve.transformed(&map).unwrap();
        assert_eq!(shift, ParamShift::NONE);
        *curve = moved;
        g.accuracy = recorded(ACC);
    }
    for f in &inner_f {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = moved;
    }
    let b = finish(d);

    // The outer +x face is the one whose box lies at x = 3; the void's faces at the
    // poking edge are the four whose boxes reach past it, the side faces those of height.
    let wall = b
        .faces()
        .find(|f| {
            !inner_f.contains(&f.id()) && {
                let bx = f.bounding_box().unwrap();
                bx.min().x > hi[0] - 0.1
            }
        })
        .unwrap()
        .id();
    let near: Vec<(FaceId, f64)> = b
        .faces()
        .filter(|f| inner_f.contains(&f.id()) && f.bounding_box().unwrap().max().x > hi[0])
        .map(|f| {
            let bx = f.bounding_box().unwrap();
            let side = bx.max().z - bx.min().z > 0.5;
            (f.id(), if side { delta * SQRT_2 } else { delta / SQRT_2 })
        })
        .collect();
    assert_eq!(near.len(), 4);
    (b, wall, near)
}

/// The pair, lower id first.
fn pair(x: FaceId, y: FaceId) -> (FaceId, FaceId) {
    (x.min(y), x.max(y))
}

#[test]
fn a_void_poking_through_its_wall_is_found_past_its_reach_only() {
    // 10 acc: the wall crosses each near face.
    let (b, wall, near) = poking(10.0 * ACC);
    let f = found(&b, Scope::Full);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let mut got = BTreeSet::new();
    for x in crosses(&f) {
        let Finding::FacesCross {
            a,
            b: c,
            witness,
            depth,
            allowed,
        } = x
        else {
            unreachable!()
        };
        assert_eq!(allowed.mm(), ACC, "{x:?}");
        let truth = near.iter().find(|n| pair(wall, n.0) == (*a, *c)).unwrap().1;
        assert!(
            depth.lower() <= truth * (1.0 + 1e-9) && truth * (1.0 - 1e-9) <= depth.upper(),
            "{x:?}"
        );
        assert!((witness.x - 3.0).abs() <= 2.0 * ACC, "{x:?}");
        got.insert((*a, *c));
    }
    assert_eq!(got, want, "{:?} {:?}", f.list, f.undecided);
    assert_eq!(f.list.len(), 4, "{:?}", f.list);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);

    // acc: the side faces' depth sqrt 2 acc, just past the allowance. Whatever is said is
    // about the pairs.
    let (b, wall, near) = poking(ACC);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let f = found(&b, Scope::Full);
    for x in &f.list {
        assert!(
            matches!(x, Finding::FacesCross { a, b, depth, .. }
                if want.contains(&(*a, *b)) && depth.lower() > ACC),
            "{x:?}"
        );
    }
    for x in &f.undecided {
        assert!(
            matches!(x, Undecided::FacesCross { a, b, .. } if want.contains(&(*a, *b))),
            "{x:?}"
        );
    }
    assert!(!f.is_clean());

    // acc / 10: depth within the allowance, clean.
    let (b, _, _) = poking(ACC / 10.0);
    let f = found(&b, Scope::Full);
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
}

#[test]
fn import_and_stitched_do_not_look_for_crossings() {
    let (b, _, _) = poking(10.0 * ACC);
    let full = found(&b, Scope::Full);
    for scope in [Scope::Import, Scope::Stitched] {
        let f = found(&b, scope);
        assert!(crosses(&f).is_empty(), "{scope:?}: {:?}", f.list);
        assert!(f.spent.work < full.spent.work);
    }
}

#[test]
fn valid_bodies_have_no_crossings() {
    for kind in [
        Kind::Block,
        Kind::Prism,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
    ] {
        for (seed, size) in [(0, 1), (1, 1), (2, 1), (0, 2), (1, 3)] {
            let b = finish(generate(kind, seed, size).unwrap().draft);
            let f = found(&b, Scope::Full);
            assert!(
                f.is_clean(),
                "{kind:?} seed {seed} size {size}: {:?} {:?}",
                f.list,
                f.undecided
            );
        }
    }
}

/// Pairs of faces on one surface, and planes that meet, are settled by the short-cut in uv
/// (CF3b): on these valid bodies the search costs less than twice the Import scope (the
/// search in space alone cost up to a thousand times as much).
#[test]
fn one_surface_pairs_are_settled_in_uv() {
    for kind in [
        Kind::Block,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Cavity,
    ] {
        let b = finish(generate(kind, 1, 3).unwrap().draft);
        let import = found(&b, Scope::Import).spent.work;
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cross = scx_check::faces_cross(&b, &mut cx).unwrap();
        assert!(cross.is_clean(), "{kind:?}");
        assert!(
            cross.spent.work < 2 * import,
            "{kind:?}: {import}, {}",
            cross.spent.work
        );
    }
}

#[test]
fn the_same_body_gives_the_same_findings() {
    let (b, _, _) = poking(10.0 * ACC);
    assert_eq!(found(&b, Scope::Full), found(&b, Scope::Full));
    let (b, _, _) = poking(ACC);
    assert_eq!(found(&b, Scope::Full), found(&b, Scope::Full));
}

/// A budget too small for the crossings leaves them undecided or ends `Exhausted`, and
/// never finds what is not there.
#[test]
fn a_small_budget_never_finds_a_false_crossing() {
    let (b, wall, near) = poking(10.0 * ACC);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let full = found(&b, Scope::Full).spent.work;
    let import = found(&b, Scope::Stitched).spent.work;
    for limit in [import, import + 1, import + (full - import) / 4, full - 1] {
        match run(
            &b,
            &Settings::new().with_budget(limit),
            &Stop::new(),
            Scope::Full,
        ) {
            Err(CheckError::Exhausted { limit: l }) => assert_eq!(l, limit),
            Err(e) => panic!("{limit}: {e:?}"),
            Ok(f) => {
                for x in crosses(&f) {
                    let Finding::FacesCross { a, b, .. } = x else {
                        unreachable!()
                    };
                    assert!(want.contains(&(*a, *b)), "{limit}: {x:?}");
                }
                assert!(f.list.len() <= 4, "{limit}: {:?}", f.list);
                assert!(!f.is_clean(), "{limit}");
            }
        }
    }
}

#[test]
fn a_stop_ends_it_cancelled() {
    let (b, _, _) = poking(10.0 * ACC);
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&b, &Settings::new(), &stop, Scope::Full),
        Err(CheckError::Cancelled)
    );
}
