// Written for solidcorex. Apache-2.0.
//! A body's lumps (`scx_brep::Brep::{lumps, region_contacts, part}` and `scx_brep::compound`,
//! ported from the pin's `solidcore-record` `brep/part.rs`), on bodies the Boolean builds:
//! nested islands and cavities, blocks that share an edge or a corner, and bodies apart joined
//! into one. Volumes are closed forms; every part passes the contract check.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Contact, Document, PartError, RegionContact, RegionId, compound};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn cube(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    let at = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&at, size, &doc).unwrap().body
}

fn cube_about(half: f64) -> Brep {
    cube([-half; 3], [half; 3])
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The part of `regions`, checked against the contract.
fn part(b: &Brep, regions: &[RegionId]) -> Brep {
    let doc = Document::default();
    let (p, _) = b.part(regions, &doc).unwrap();
    scx_check::contract(&p, &mut PlainCx::new().cx(&doc), Contacts::Radial)
        .unwrap_or_else(|e| panic!("{e:?}"));
    p
}

/// Each lump's volume, least first: its shells' midpoint enclosures.
fn volumes(b: &Brep) -> Vec<f64> {
    let mut v: Vec<f64> = b
        .lumps()
        .map(|r| {
            b.region(r)
                .unwrap()
                .shells()
                .map(|s| {
                    let e = scx_mass::enclose_shell(
                        b,
                        s.id(),
                        1e-4,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    0.5 * (e.lo + e.hi)
                })
                .sum()
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

fn near(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= 1e-6 * w.abs(), "{got:?} vs {want:?}");
    }
}

fn is_material(b: &Brep, p: [f64; 3]) -> bool {
    let at = Point3::new(p[0], p[1], p[2]);
    match classify_point(b, at, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.region(r).unwrap().is_solid(),
        other => panic!("{p:?} is not in a region: {other:?}"),
    }
}

/// A shell of side 100 with a cavity of side 80, a block of side 40 in the cavity's middle,
/// and a cavity of side 20 in the block's middle: the shell (488000) and the island (56000).
fn nested_island() -> Brep {
    let hollow = op(&cube_about(50.0), &cube_about(40.0), BooleanOp::Subtract);
    let joined = op(&cube_about(20.0), &hollow, BooleanOp::Union);
    op(&joined, &cube_about(10.0), BooleanOp::Subtract)
}

/// The lump whose volume is `v`.
fn lump_of(b: &Brep, v: f64) -> RegionId {
    b.lumps()
        .find(|&r| {
            let one = part(b, &[r]);
            (volumes(&one)[0] - v).abs() <= 1e-6 * v
        })
        .unwrap()
}

#[test]
fn a_nested_island_and_its_shell_are_parts_each_with_its_own_cavity() {
    let body = nested_island();
    near(&volumes(&body), &[56000.0, 488000.0]);
    assert!(body.region_contacts().is_empty());
    let (island, shell) = (lump_of(&body, 56000.0), lump_of(&body, 488000.0));
    // The island keeps its cavity and stands in the open.
    let p = part(&body, &[island]);
    near(&volumes(&p), &[56000.0]);
    assert_eq!(
        p.regions().count(),
        3,
        "the outside, the island, its cavity"
    );
    let probes = [(0.0, false), (15.0, true), (30.0, false), (45.0, false)];
    for (x, material) in probes {
        assert_eq!(is_material(&p, [x, 0.0, 0.0]), material, "island at {x}");
    }
    // The shell keeps its cavity, now empty.
    let p = part(&body, &[shell]);
    near(&volumes(&p), &[488000.0]);
    assert_eq!(p.regions().count(), 3, "the outside, the shell, its cavity");
    let probes = [(0.0, false), (15.0, false), (30.0, false), (45.0, true)];
    for (x, material) in probes {
        assert_eq!(is_material(&p, [x, 0.0, 0.0]), material, "shell at {x}");
    }
    // Both are the body again, ids and all.
    let p = part(&body, &[island, shell]);
    assert_eq!(p.faces().count(), body.faces().count());
    near(&volumes(&p), &[56000.0, 488000.0]);
}

#[test]
fn blocks_sharing_an_edge_meet_at_it_and_part_into_blocks() {
    let body = op(
        &cube([0.0; 3], [1.0; 3]),
        &cube([1.0, 1.0, 0.0], [2.0, 2.0, 1.0]),
        BooleanOp::Union,
    );
    let lumps: Vec<RegionId> = body.lumps().collect();
    assert_eq!(lumps.len(), 2);
    assert_eq!(
        body.region_contacts(),
        vec![RegionContact {
            regions: [lumps[0], lumps[1]],
            contact: Contact::Edge,
        }]
    );
    for r in lumps {
        let p = part(&body, &[r]);
        near(&volumes(&p), &[1.0]);
        assert_eq!(p.faces().count(), 6);
        assert_eq!(p.edges().count(), 12);
        assert!(p.edges().all(|e| e.fins().len() == 2));
        assert_eq!(p.shells().count(), 2, "the outside's and the block's");
    }
}

#[test]
fn blocks_sharing_a_corner_meet_at_a_vertex_and_part_into_blocks() {
    let body = op(
        &cube([0.0; 3], [1.0; 3]),
        &cube([1.0; 3], [2.0; 3]),
        BooleanOp::Union,
    );
    let lumps: Vec<RegionId> = body.lumps().collect();
    assert_eq!(
        body.region_contacts(),
        vec![RegionContact {
            regions: [lumps[0], lumps[1]],
            contact: Contact::Vertex,
        }]
    );
    for r in lumps {
        let p = part(&body, &[r]);
        near(&volumes(&p), &[1.0]);
        assert_eq!(p.vertices().count(), 8);
    }
}

#[test]
fn bodies_apart_join_into_one_and_part_back() {
    let doc = Document::default();
    // A hollow block (56) and a block (24) well apart.
    let b = op(&cube_about(2.0), &cube_about(1.0), BooleanOp::Subtract);
    let far = cube([10.0; 3], [12.0, 13.0, 14.0]);
    let (joined, maps) = compound(&[&b, &far], &doc).unwrap();
    scx_check::contract(&joined, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    near(&volumes(&joined), &[24.0, 56.0]);
    assert!(joined.region_contacts().is_empty());
    assert_eq!(maps.len(), 2);
    // Every face of each body is in the joined body, at the id its map gives.
    for (body, map) in [(&b, &maps[0]), (&far, &maps[1])] {
        for f in body.faces() {
            let g = joined.face(map.face(f.id()).unwrap()).unwrap();
            assert_eq!(g.record().surface, f.record().surface);
        }
    }
    let far_lump = joined
        .lumps()
        .find(|&r| volumes(&part(&joined, &[r])) == volumes(&far))
        .unwrap();
    let p = part(&joined, &[far_lump]);
    assert_eq!(p.faces().count(), 6);
}

#[test]
fn blocks_built_apart_that_touch_at_a_corner_meet_at_their_copies_of_it() {
    let doc = Document::default();
    let (a, b) = (cube([0.0; 3], [1.0; 3]), cube([1.0; 3], [2.0; 3]));
    let (joined, _) = compound(&[&a, &b], &doc).unwrap();
    let lumps: Vec<RegionId> = joined.lumps().collect();
    assert_eq!(
        joined.vertices().count(),
        16,
        "each block keeps its own corner"
    );
    assert_eq!(
        joined.region_contacts(),
        vec![RegionContact {
            regions: [lumps[0], lumps[1]],
            contact: Contact::Vertex,
        }]
    );
}

#[test]
fn a_part_is_of_lumps_only() {
    let doc = Document::default();
    let body = nested_island();
    let void = body
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside())
        .unwrap()
        .id();
    for r in [RegionId::OUTSIDE, void, RegionId::from_raw(999)] {
        match body.part(&[r], &doc) {
            Err(PartError::NotLump { region }) => assert_eq!(region, r),
            other => panic!("{r}: {other:?}"),
        }
    }
}

/// A hollow block (half sides 50 and 40), a hollow block in its cavity (15 and 10), and a
/// block in that one's cavity (5): taking the outer and the inner block leaves the inner one
/// in the outer one's cavity, not in the outside.
#[test]
fn a_lump_under_a_removed_one_stays_in_the_cavity_around_it() {
    let outer = op(&cube_about(50.0), &cube_about(40.0), BooleanOp::Subtract);
    let middle = op(&cube_about(15.0), &cube_about(10.0), BooleanOp::Subtract);
    let body = op(
        &op(&outer, &middle, BooleanOp::Union),
        &cube_about(5.0),
        BooleanOp::Union,
    );
    near(&volumes(&body), &[1000.0, 19000.0, 488000.0]);
    let (inner, outer) = (lump_of(&body, 1000.0), lump_of(&body, 488000.0));
    let p = part(&body, &[outer, inner]);
    near(&volumes(&p), &[1000.0, 488000.0]);
    let cavity = p
        .regions()
        .filter(|r| !r.is_solid() && !r.is_outside())
        .map(scx_brep::Region::id)
        .collect::<Vec<_>>();
    assert_eq!(cavity.len(), 1, "the outer block's cavity alone");
    let probes = [(0.0, true), (12.0, false), (30.0, false), (45.0, true)];
    for (x, material) in probes {
        assert_eq!(is_material(&p, [x, 0.0, 0.0]), material, "at {x}");
    }
    // The inner block's outer shell bounds the cavity, not the outside.
    let around = |r: RegionId| p.region(r).unwrap().shells().count();
    assert_eq!(
        around(cavity[0]),
        2,
        "the cavity's wall and the inner block's skin"
    );
    assert_eq!(around(RegionId::OUTSIDE), 1);
}
