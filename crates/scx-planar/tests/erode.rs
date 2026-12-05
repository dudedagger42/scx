// Written for solidcorex. Apache-2.0.
//! [`scx_planar::eroded`] and [`scx_planar::eroding_copies`]: the pin's kernel
//! `eroding_copies_are_the_region_moved_eight_ways_and_refuse_a_bad_width` and ops
//! `a_strip_wears_away_and_a_square_beside_or_joined_to_it_does_not`,
//! `a_thin_ring_whose_copies_all_cover_its_hole_leaves_nothing` (`mid_sheet`), on the same
//! regions and widths.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{ErodeError, Region, RegionOp, Segment, boolean, eroded, eroding_copies};

/// The pin's tolerance in these tests.
fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn poly(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let p = Point2::new;
    Region::new(
        poly(&[p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)]),
        vec![],
        res(),
    )
    .unwrap()
}

fn erode(regions: &[Region], width: f64) -> Result<Vec<Region>, ErodeError> {
    eroded(
        regions,
        width,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.regions)
}

/// The box of the regions' line segments' starts: `[min x, min y, max x, max y]`.
fn extent(regions: &[Region]) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for r in regions {
        for s in r
            .outer()
            .segments()
            .iter()
            .chain(r.holes().iter().flat_map(scx_planar::Loop::segments))
        {
            let a = s.start();
            b = [b[0].min(a.x), b[1].min(a.y), b[2].max(a.x), b[3].max(a.y)];
        }
    }
    b
}

#[test]
fn eroding_copies_are_the_region_moved_eight_ways_and_refuse_a_bad_width() {
    let square = rect(0.0, 0.0, 1.0, 1.0);
    let copies = eroding_copies(std::slice::from_ref(&square), 0.2, res()).unwrap();
    assert_eq!(copies.len(), 9);
    // The square itself, then each copy moved 0.1 one way, the first along x.
    assert_eq!(copies[0], vec![square.clone()]);
    let step = 0.1;
    let first = copies[1][0].outer().segments()[0].start();
    assert!(
        (first.x - step).abs() < 1e-12 && first.y.abs() < 1e-12,
        "{first:?}"
    );
    for c in copies.iter().skip(1) {
        let p = c[0].outer().segments()[0].start();
        assert!(
            ((p.x * p.x + p.y * p.y).sqrt() - step).abs() < 1e-12,
            "{p:?}"
        );
    }
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            eroding_copies(std::slice::from_ref(&square), bad, res()),
            Err(ErodeError::Width),
            "{bad}"
        );
    }
}

#[test]
fn a_strip_wears_away_and_a_square_beside_or_joined_to_it_does_not() {
    let w = 0.087;
    // Each moved copy moves half the width, 0.0435.
    let step = 0.0435;
    let near = |b: [f64; 4], want: [f64; 4]| b.iter().zip(want).all(|(x, y)| (x - y).abs() < 1e-5);
    // A strip 100 x 0.01: narrower than 0.087 everywhere, nothing is left.
    let strip = rect(50.0, 9.99, 150.0, 10.0);
    assert!(erode(std::slice::from_ref(&strip), w).unwrap().is_empty());
    // A strip 0.08 wide, under 0.92 x 0.087 = 0.0804: nothing either.
    assert!(erode(&[rect(0.0, 0.0, 100.0, 0.08)], w).unwrap().is_empty());
    // A square only a little wider than the width, 1.04 x 0.087: some of it is left.
    let side = 1.04 * w;
    assert!(!erode(&[rect(0.0, 0.0, side, side)], w).unwrap().is_empty());
    // A 1 x 1 square: the square less the move all round.
    let square = rect(0.0, 0.0, 1.0, 1.0);
    let inner = [step, step, 1.0 - step, 1.0 - step];
    let left = erode(std::slice::from_ref(&square), w).unwrap();
    assert!(left.len() == 1 && near(extent(&left), inner), "{left:?}");
    // The square apart from the strip, and joined to it (one region): the square still
    // shows, and the strip adds nothing.
    let apart = erode(&[square.clone(), strip.clone()], w).unwrap();
    assert!(apart.len() == 1 && near(extent(&apart), inner), "{apart:?}");
    let tail = rect(1.0, 0.5, 100.0, 0.51);
    let one: Vec<Region> = boolean(
        &[&square],
        &[&tail],
        RegionOp::Union,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .into_iter()
    .map(|p| p.region)
    .collect();
    assert_eq!(one.len(), 1, "{one:?}");
    let kept = erode(&one, w).unwrap();
    // Where the strip meets it, a stub as long as the moves leave (under 0.02) stays on.
    let b = extent(&kept);
    assert!(
        kept.len() == 1 && near([b[0], b[1], inner[2], b[3]], inner) && b[2] < inner[2] + 0.02,
        "{kept:?}"
    );
    // No regions: nothing; a bad width is refused.
    assert!(erode(&[], w).unwrap().is_empty());
    assert_eq!(
        erode(std::slice::from_ref(&strip), f64::NAN),
        Err(ErodeError::Width)
    );
    assert_eq!(
        erode(std::slice::from_ref(&strip), 0.0),
        Err(ErodeError::Width)
    );
}

#[test]
fn a_thin_ring_whose_copies_all_cover_its_hole_leaves_nothing() {
    // A ring 0.02 wide between two regular octagons, corners at radius 0.49 and 0.51 in the
    // eight directions the copies move in, worn by a width of 1: each copy moves 0.5, so every
    // moved copy covers the ring's centre, which is no part of the ring. Nothing is left.
    let c = FRAC_1_SQRT_2;
    let octagon = |r: f64, clockwise: bool| {
        let p = |x: f64, y: f64| Point2::new(x * r, y * r);
        let mut pts = vec![
            p(1.0, 0.0),
            p(c, c),
            p(0.0, 1.0),
            p(-c, c),
            p(-1.0, 0.0),
            p(-c, -c),
            p(0.0, -1.0),
            p(c, -c),
        ];
        if clockwise {
            pts.reverse();
        }
        poly(&pts)
    };
    let ring = Region::new(octagon(0.51, false), vec![octagon(0.49, true)], res()).unwrap();
    assert!(erode(&[ring], 1.0).unwrap().is_empty());
}
