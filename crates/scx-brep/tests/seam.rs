// Written for solidcorex. Apache-2.0.
//! `seam::{seam_room, turn_seam, turn_back}` on the generated closed bodies (research 80
//! SE1a): per kind, a turn finishes as a checked body, its seam lands where the room put
//! it, and its turn back is the identity in every record and every name; the footprint
//! refusals at a pole and an apex; a face with no seam; a seam that would cross a hole.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::seam::{
    Kept, Region, SeamError, SeamRoom, seam_frame, seam_room, turn_back, turn_seam,
};
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::{Kind, generate};

const KINDS: [Kind; 4] = [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus];

fn doc() -> Document {
    Document::default()
}

fn body(kind: Kind, seed: u64, size: usize) -> Brep {
    generate(kind, seed, size)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

/// The closed faces a turn about the axis applies to.
fn closed(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| seam_frame(f.surface(), f.id()).is_ok())
        .map(scx_brep::Face::id)
        .collect()
}

/// Every record of `a` equals `b`'s, id for id.
fn same_records(a: &Brep, b: &Brep, what: &str) {
    assert_eq!(a.faces().len(), b.faces().len(), "{what}");
    assert_eq!(a.edges().len(), b.edges().len(), "{what}");
    assert_eq!(a.vertices().len(), b.vertices().len(), "{what}");
    for f in a.faces() {
        assert_eq!(
            Some(f.record()),
            b.face(f.id()).map(scx_brep::Face::record),
            "{what}: {:?}",
            f.id()
        );
    }
    for e in a.edges() {
        assert_eq!(
            Some(e.geometry()),
            b.edge(e.id()).map(scx_brep::Edge::geometry),
            "{what}: {:?}",
            e.id()
        );
    }
    for v in a.vertices() {
        assert_eq!(
            Some(v.record()),
            b.vertex(v.id()).map(scx_brep::Vertex::record),
            "{what}: {:?}",
            v.id()
        );
    }
}

/// Per kind and size, the loops' room on every closed face, its turn, and its turn back:
/// the turned body passes every check, the turned face's seam sits at the room's angle,
/// and turning back gives every record bit for bit with no change reported.
#[test]
fn turn_then_turn_back_is_the_identity_per_kind() {
    let mut turned_any = [0_usize; 4];
    for (k, kind) in KINDS.into_iter().enumerate() {
        for size in 1..=3 {
            for seed in 0..3 {
                let b = body(kind, seed, size);
                for f in closed(&b) {
                    let what = format!("{} n{size} s{seed} {f:?}", kind.name());
                    let room = match seam_room(&b, f, &Region::Loops) {
                        Ok(r) => r,
                        Err(SeamError::NoGap { .. } | SeamError::SeamShape { .. }) => continue,
                        Err(e) => panic!("{what}: {e}"),
                    };
                    let SeamRoom::Turn { by, gap } = room else {
                        continue;
                    };
                    assert!(gap.middle_third_holds(by), "{what}");
                    // The turned body, finished with every check.
                    let mut d = b.edit();
                    let t = match turn_seam(&mut d, f, &room, &doc()) {
                        Ok(t) => t,
                        Err(SeamError::SeamShape { .. } | SeamError::Crossing { .. }) => {
                            continue;
                        }
                        Err(e) => panic!("{what}: {e}"),
                    };
                    assert_eq!(t.by(), by);
                    let (turned, changes) = d
                        .finish_checking_all(&doc())
                        .unwrap_or_else(|u| panic!("{what}: turned: {}", u.cause));
                    assert!(changes.faces.touch(f).is_some(), "{what}");
                    // The turned face's room now is clear: the seam sits in the gap.
                    let again = seam_room(&turned, f, &Region::Loops).unwrap();
                    assert!(matches!(again, SeamRoom::Clear { .. }), "{what}: {again:?}");
                    // Turned and turned back in one draft: no change, every record equal.
                    let mut d = b.edit();
                    let t = turn_seam(&mut d, f, &room, &doc()).unwrap();
                    let back = turn_back(&mut d, &[t], &doc()).unwrap().back;
                    assert_eq!(back, vec![f], "{what}");
                    let (round, changes) = d.finish_checking_all(&doc()).unwrap();
                    assert!(changes.is_empty(), "{what}: {changes:?}");
                    same_records(&b, &round, &what);
                    turned_any[k] += 1;
                }
            }
        }
    }
    assert!(turned_any.iter().all(|&n| n > 0), "{turned_any:?}");
}

/// The axis bound (`SE1b`): a cone or sphere face whose loops meet the apex or pole is
/// placed at the default tolerance, the exact curves through the axis meeting the seam
/// there only within the vertex's tolerance. A record inside the resolution never tightens
/// that (01 §2.1): with the vertex's set to nought, the face is placed as it was. The refusal
/// past the tolerance is `seam.rs`'s own test.
#[test]
fn a_small_record_at_a_pole_does_not_tighten_its_tolerance() {
    let mut tightened = 0;
    for kind in [Kind::Cone, Kind::Sphere] {
        for (size, seed) in (1..=3).flat_map(|n| (0..3).map(move |s| (n, s))) {
            let b = body(kind, seed, size);
            for f in closed(&b) {
                let what = format!("{} n{size} s{seed} {f:?}", kind.name());
                let frame = seam_frame(b.face(f).unwrap().surface(), f).unwrap();
                let (o, z) = (frame.origin(), frame.z().as_vec());
                let mut on_axis = Vec::new();
                for u in b
                    .face(f)
                    .unwrap()
                    .record()
                    .loops
                    .iter()
                    .flat_map(|l| &l.uses)
                {
                    for v in b.edge(u.edge).unwrap().ends() {
                        let w = b.vertex(v).unwrap().point() - o;
                        if (w - z * w.dot(z)).length() <= 1e-6 && !on_axis.contains(&v) {
                            on_axis.push(v);
                        }
                    }
                }
                if on_axis.is_empty() {
                    continue;
                }
                let room = match seam_room(&b, f, &Region::Loops) {
                    Ok(room @ SeamRoom::Turn { .. }) => room,
                    Ok(SeamRoom::Clear { .. })
                    | Err(SeamError::NoGap { .. } | SeamError::SeamShape { .. }) => continue,
                    Err(e) => panic!("{what}: {e}"),
                };
                let mut d = b.edit();
                for &v in &on_axis {
                    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(0.0)).unwrap(),
                        basis: Basis::Measured,
                    }));
                }
                let (tight, _) = d.finish(&doc()).unwrap();
                assert_eq!(
                    seam_room(&tight, f, &Region::Loops).unwrap(),
                    room,
                    "{what}"
                );
                tightened += 1;
            }
        }
    }
    assert!(tightened > 0);
}

/// A clear room turns nothing and turns nothing back; a face whose surface the operation
/// changed after the turn (here, a second turn) keeps its seam.
#[test]
fn turn_back_skips_clear_rooms_and_replaced_faces() {
    let b = body(Kind::Cylinder, 0, 2);
    let f = closed(&b)[0];
    let room = seam_room(&b, f, &Region::Loops).unwrap();
    let SeamRoom::Turn { by, .. } = room else {
        panic!("{room:?}");
    };
    let mut d = b.edit();
    let clear = SeamRoom::Clear {
        gap: scx_brep::seam::Gap::WHOLE,
    };
    let none = turn_seam(&mut d, f, &clear, &doc()).unwrap();
    assert_eq!(none.by(), 0.0);
    let first = turn_seam(&mut d, f, &room, &doc()).unwrap();
    assert_eq!(first.by(), by);
    let second = turn_seam(&mut d, f, &room, &doc()).unwrap();
    let back = turn_back(&mut d, &[none, first], &doc()).unwrap();
    assert!(back.back.is_empty());
    // the clear room is in neither list; the first turn's face holds the second's surface
    assert_eq!(back.kept, vec![(f, Kept::Replaced)]);
    let back = turn_back(&mut d, &[second], &doc()).unwrap();
    assert_eq!(back.back, vec![f]);
    assert!(back.kept.is_empty());
    d.finish_checking_all(&doc()).unwrap();
}

/// A footprint about a sphere's pole, and one about a cone's apex, are refused by name.
#[test]
fn footprints_at_a_pole_or_an_apex_are_refused() {
    for (kind, want) in [(Kind::Sphere, "pole"), (Kind::Cone, "apex")] {
        let b = body(kind, 0, 1);
        let f = closed(&b)[0];
        let frame = seam_frame(b.face(f).unwrap().surface(), f).unwrap();
        let z = frame.z().as_vec();
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        // A small square about the axis, from below the body to above it.
        let mut pts = Vec::new();
        for h in [-5.0, 5.0] {
            for (a, c) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
                pts.push(frame.origin() + x * (0.1 * a) + y * (0.1 * c) + z * h);
            }
        }
        let e = seam_room(&b, f, &Region::Footprint(pts)).unwrap_err();
        match (want, e) {
            ("pole", SeamError::PoleInBand { face })
            | ("apex", SeamError::ApexInRegion { face }) => {
                assert_eq!(face, f);
            }
            (_, e) => panic!("{want}: {e}"),
        }
    }
}

/// A footprint to one side of the axis, about the seam, puts the seam opposite it (a half
/// turn). On the wrapping faces (size 1) this turns the seam edges, their vertices and the
/// circles about the axis they end on; the turned body passes every check, and the turn
/// back is the identity in every record and every name.
#[test]
fn a_footprint_beside_the_axis_turns_a_wrapping_face_and_back() {
    for kind in KINDS {
        let b = body(kind, 0, 1);
        let f = closed(&b)[0];
        let what = kind.name();
        let frame = seam_frame(b.face(f).unwrap().surface(), f).unwrap();
        let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
        // A box about the frame's x axis, off the axis, low on it.
        let pts: Vec<Point3> = [(0.5, -0.2), (2.0, -0.2), (0.5, 0.2), (2.0, 0.2)]
            .into_iter()
            .flat_map(|(a, c)| [0.0, 0.1].map(|h| frame.origin() + x * a + y * c + z * h))
            .collect();
        let room = seam_room(&b, f, &Region::Footprint(pts)).unwrap();
        let SeamRoom::Turn { by, gap } = room else {
            panic!("{what}: {room:?}");
        };
        assert_eq!(by, 0.5, "{what}");
        assert!(gap.width() > 0.5 && gap.middle_third_holds(0.5), "{what}");
        let mut d = b.edit();
        let t = turn_seam(&mut d, f, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(
            !t.edges().is_empty(),
            "{what}: a wrapping face moves its seam edges"
        );
        let (turned, changes) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: turned: {}", u.cause));
        for (e, _, _) in t.edges() {
            assert!(changes.edges.touch(*e).is_some(), "{what}: {e:?}");
        }
        // The seam edges now lie on the turned seam's side: half a turn from where they were.
        for (e, before, _) in t.edges() {
            let now = turned.edge(*e).unwrap();
            assert_ne!(now.shape(), before, "{what}: {e:?}");
        }
        let mut d = b.edit();
        let t = turn_seam(&mut d, f, &room, &doc()).unwrap();
        assert_eq!(
            turn_back(&mut d, &[t], &doc()).unwrap().back,
            vec![f],
            "{what}"
        );
        let (round, changes) = d.finish_checking_all(&doc()).unwrap();
        assert!(changes.is_empty(), "{what}: {changes:?}");
        same_records(&b, &round, what);
    }
}

/// A plane has no seam; a face id the body does not hold is absent.
#[test]
fn faces_without_a_seam_are_refused() {
    let b = body(Kind::Cylinder, 0, 1);
    let plane = b
        .faces()
        .find(|f| seam_frame(f.surface(), f.id()).is_err())
        .unwrap()
        .id();
    assert!(matches!(
        seam_room(&b, plane, &Region::Loops),
        Err(SeamError::NotClosed { face }) if face == plane
    ));
    let block = body(Kind::Block, 0, 1);
    assert!(
        block
            .faces()
            .all(|f| seam_frame(f.surface(), f.id()).is_err())
    );
}

/// A region covering the whole turn leaves no gap.
#[test]
fn a_band_round_the_axis_leaves_no_gap() {
    let b = body(Kind::Cylinder, 0, 1);
    let f = closed(&b)[0];
    // The rims: closed circles about the axis.
    let rims: Vec<_> = b.face(f).unwrap().uses().map(|u| u.edge().id()).collect();
    let e = seam_room(
        &b,
        f,
        &Region::Band {
            edges: rims,
            margin: Length::from_mm(0.0),
        },
    )
    .unwrap_err();
    assert!(matches!(e, SeamError::NoGap { .. }), "{e}");
}
