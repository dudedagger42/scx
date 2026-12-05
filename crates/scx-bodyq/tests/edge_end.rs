// Written for solidcorex. Apache-2.0.
//! `edge_end` (the pin's ops `pick::edge_end` tests, `solidcore-ops/src/pick.rs`): a pick on
//! an edge for the end of an extrusion takes the one face there the extrusion does not run
//! along; faces that each could end it at a crease are `Both`; a pick near no edge, or near two
//! between different faces, is no edge.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqRefusal, EdgeEnd, edge_end};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn end(body: &Brep, p: [f64; 3], d: [f64; 3], tol: f64) -> Result<EdgeEnd, BodyqError> {
    edge_end(
        body,
        Point3::new(p[0], p[1], p[2]),
        Vec3::new(d[0], d[1], d[2]),
        Length::from_mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The face whose box is flat at `z`.
fn face_at_z(body: &Brep, z: f64) -> FaceId {
    body.faces()
        .find(|f| {
            let b = f.bounding_box().unwrap();
            (b.z_min() - z).abs() < 1e-3 && (b.z_max() - z).abs() < 1e-3
        })
        .unwrap()
        .id()
}

/// The 10 x 20 x 30 box at the origin.
fn block() -> Brep {
    let (x, y, z) = (10.0, 20.0, 30.0);
    common::polyhedron(
        &[
            [0.0, 0.0, 0.0],
            [x, 0.0, 0.0],
            [x, y, 0.0],
            [0.0, y, 0.0],
            [0.0, 0.0, z],
            [x, 0.0, z],
            [x, y, z],
            [0.0, y, z],
        ],
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    )
}

/// The pin's `an_edge_pick_for_an_extrusion_takes_the_face_that_ends_it`. Swept along z, a pick
/// on a top edge (between the top and a side the sweep runs along) and one on a top corner take
/// the top face, the one face there that ends the sweep. Along x both faces at the edge are run
/// along, so it is no edge pick. Slanted, neither is, and the two square planes meet at an
/// angle. A pick on the top's middle is farther than the tolerance from every edge, and one
/// half way between two edges is none of them.
#[test]
fn an_edge_pick_for_an_extrusion_takes_the_face_that_ends_it() {
    let body = block();
    let top = face_at_z(&body, 30.0);
    let z = [0.0, 0.0, 1.0];
    assert_eq!(end(&body, [5.0, 0.0, 30.0], z, 1.0), Ok(EdgeEnd::Face(top)));
    assert_eq!(
        end(&body, [5.0, 0.01, 29.99], z, 1.0),
        Ok(EdgeEnd::Face(top))
    );
    assert_eq!(end(&body, [0.0, 0.0, 30.0], z, 1.0), Ok(EdgeEnd::Face(top)));
    assert_eq!(
        end(&body, [5.0, 0.0, 30.0], [1.0, 0.0, 0.0], 1.0),
        Ok(EdgeEnd::NotEdge)
    );
    assert_eq!(
        end(&body, [5.0, 0.0, 30.0], [0.0, 1.0, 1.0], 1.0),
        Ok(EdgeEnd::Both)
    );
    let middle = [5.0, 10.0, 30.0];
    assert_eq!(end(&body, middle, z, 1.0), Ok(EdgeEnd::NotEdge));
    // 5 from the edges at x 0 and 10, 10 from those at y 0 and 20: not clearly nearer.
    assert_eq!(end(&body, middle, z, 6.0), Ok(EdgeEnd::NotEdge));
    let refused = |r| Err(BodyqError::Refused(r));
    assert_eq!(
        end(&body, [5.0, 0.0, 30.0], [0.0; 3], 1.0),
        refused(BodyqRefusal::NoDirection)
    );
    assert_eq!(
        end(&body, [5.0, f64::NAN, 30.0], z, 1.0),
        refused(BodyqRefusal::NotFinite)
    );
    for t in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e6] {
        assert_eq!(
            end(&body, [5.0, 0.0, 30.0], z, t),
            refused(BodyqRefusal::Tolerance),
            "{t}"
        );
    }
}

/// The pin's `an_edge_pick_between_a_plane_and_a_curved_face_at_an_angle_is_both`, on the world
/// cylinder of radius 1.2 and height 2.5 about z. Swept along z the side is run along, so the
/// top ends the sweep; slanted along `[0, 1, 1]` neither is, and a plane and a cylinder meeting
/// square at the rim leave no face to choose. The side's seam is no edge between faces: a pick
/// on it halfway up is near no edge.
#[test]
fn an_edge_pick_between_a_plane_and_a_curved_face_at_an_angle_is_both() {
    let (_, body, _) = common::primitives()
        .into_iter()
        .find(|(n, ..)| n == "cylinder world")
        .unwrap();
    let top = face_at_z(&body, 2.5);
    let rim = [0.0, 1.2, 2.5];
    assert_eq!(
        end(&body, rim, [0.0, 0.0, 1.0], 0.1),
        Ok(EdgeEnd::Face(top))
    );
    assert_eq!(end(&body, rim, [0.0, 1.0, 1.0], 0.1), Ok(EdgeEnd::Both));
    let seams: Vec<[f64; 3]> = body
        .edges()
        .filter(|e| {
            let faces: std::collections::BTreeSet<_> = e.fins().map(|f| f.face).collect();
            e.fins().len() >= 2 && faces.len() == 1
        })
        .map(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            [0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z)]
        })
        .collect();
    assert!(!seams.is_empty());
    for p in seams {
        assert_eq!(
            end(&body, p, [0.0, 0.0, 1.0], 0.1),
            Ok(EdgeEnd::NotEdge),
            "{p:?}"
        );
    }
}
