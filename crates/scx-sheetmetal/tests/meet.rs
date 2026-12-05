// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09 (`feature-sheet-metal` `flat/tests.rs`, the meet
// cases).
//! How a flange laid out in a hole meets the pieces round it: a zone's middle, whether two
//! bends' lines cross, how far a piece runs into another across its bend (read off a curve, not
//! its control points), and which way the edges two pieces share run.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::vector2d::Point2;
use scx_sheetmetal::{
    JointId, MeetRefusal, Outline, Overrun, PanelId, Seg, SharedEdges, Zone, overlap_across,
    shared_edge_ways, zone_middle, zones_cross,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Seg::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::new(segs, Vec::new()).unwrap()
}

/// A bend's zone `w` wide along x from 0 to `len`, its near edge on y = 0.
fn zone_along_x(len: f64, w: f64) -> Zone {
    Zone {
        joint: JointId::new(0),
        region: rect(0.0, 0.0, len, w),
        near: [p(0.0, 0.0), p(len, 0.0)],
        far: [p(0.0, w), p(len, w)],
        panels: [PanelId::new(0), PanelId::new(1)],
    }
}

/// A zone whose near edge has no length.
fn zone_of_no_length() -> Zone {
    Zone {
        near: [p(3.0, 3.0); 2],
        ..zone_along_x(10.0, 2.0)
    }
}

#[test]
fn a_zones_middle_and_whether_two_bends_lines_cross() {
    let z = zone_along_x(10.0, 2.0);
    assert!(zone_middle(&z).distance(p(5.0, 1.0)) < 1e-9);
    // A bend across it crosses it; one along it, either way, does not, nor one of no length.
    let across = Zone {
        near: [p(0.0, 0.0), p(0.0, 10.0)],
        far: [p(-2.0, 0.0), p(-2.0, 10.0)],
        ..z.clone()
    };
    let back = Zone {
        near: [p(10.0, 5.0), p(0.0, 5.0)],
        far: [p(10.0, 7.0), p(0.0, 7.0)],
        ..z.clone()
    };
    assert!(zones_cross(&z, &across) && zones_cross(&across, &z));
    assert!(!zones_cross(&z, &back) && !zones_cross(&z, &z));
    let none = zone_of_no_length();
    assert!(!zones_cross(&z, &none) && !zones_cross(&none, &across));
}

#[test]
fn a_piece_running_into_another_across_its_bend_reads_its_overrun_and_their_overlap() {
    // A flange 10 long hanging from the zone, from y 2 to 12, meets the far side of a hole that
    // holds y 9 to 11 of it: its far end lies 3 past where they first meet, and they overlap by 2.
    let z = zone_along_x(10.0, 2.0);
    let flange = rect(1.0, 2.0, 9.0, 12.0);
    assert_eq!(
        overlap_across(&flange, &[rect(1.0, 9.0, 9.0, 11.0)], &z),
        Ok(Overrun {
            past: 3.0,
            overlap: 2.0
        })
    );
    // A flange hanging the other way is read away from the bend on its own side.
    let below = rect(1.0, -10.0, 9.0, 0.0);
    assert_eq!(
        overlap_across(&below, &[rect(1.0, -10.0, 9.0, -7.0)], &z),
        Ok(Overrun {
            past: 3.0,
            overlap: 3.0
        })
    );
    assert_eq!(
        overlap_across(&flange, &[rect(1.0, 9.0, 9.0, 11.0)], &zone_of_no_length()),
        Err(MeetRefusal::ZoneLength)
    );
}

#[test]
fn a_curved_pieces_overrun_across_its_bend_is_read_off_the_curve_not_its_control_points() {
    // A piece from y 2 to the top of a cubic whose control points reach y 22: the curve itself
    // reaches only 17 (2 + 3/4 x 20, at its middle), so where it meets a part held from y 3 to 4
    // its far end lies 14 past where they first meet, not 19.
    let z = zone_along_x(10.0, 2.0);
    let piece = Outline::new(
        vec![
            Seg::Line {
                start: p(1.0, 2.0),
                end: p(9.0, 2.0),
            },
            Seg::Cubic {
                points: [p(9.0, 2.0), p(9.0, 22.0), p(1.0, 22.0), p(1.0, 2.0)],
            },
        ],
        Vec::new(),
    )
    .unwrap();
    let read = overlap_across(&piece, &[rect(4.0, 3.0, 6.0, 4.0)], &z).unwrap();
    assert!(
        (read.past - 14.0).abs() < 1e-6 && (read.overlap - 1.0).abs() < 1e-12,
        "{read:?}"
    );
}

#[test]
fn the_edges_two_pieces_share_are_read_along_and_across_the_bend() {
    let z = zone_along_x(10.0, 2.0);
    let flange = rect(1.0, 2.0, 9.0, 12.0);
    let ways = |along, across| Ok(SharedEdges { along, across });
    // Its tip on an edge along the bend: 8 along.
    assert_eq!(
        shared_edge_ways(&flange, &rect(0.0, 12.0, 10.0, 20.0), &z),
        ways(8.0, 0.0)
    );
    // Its side on an edge across the bend: 10 across; the corner they also touch at is no edge.
    assert_eq!(
        shared_edge_ways(&flange, &rect(9.0, 0.0, 15.0, 12.0), &z),
        ways(0.0, 10.0)
    );
    // Apart, they share nothing.
    assert_eq!(
        shared_edge_ways(&flange, &rect(20.0, 0.0, 30.0, 12.0), &z),
        ways(0.0, 0.0)
    );
    assert_eq!(
        shared_edge_ways(&flange, &rect(0.0, 12.0, 10.0, 20.0), &zone_of_no_length()),
        Err(MeetRefusal::ZoneLength)
    );
}
