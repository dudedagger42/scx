// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09 (`feature-sheet-metal` `flat/corner_tail.rs`, its
// tests).
//! Where each segment of a corner-tail edit came from (#23414): a setback keeps the segments
//! it does not touch whole, cuts the side and the line past it, and makes a bridge of no parent;
//! taking a step back merges the three segments it consumes into the restored side, either way
//! round the loop.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unnecessary_wraps
)]

use scx_num::vector2d::{Point2, Vec2};
use scx_sheetmetal::{
    CornerTailParent, Outline, ParentPart, Parents, Seg, retarget_corner_tail,
    retarget_corner_tail_with_history, set_back_past, set_back_past_with_history,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(points: &[[f64; 2]]) -> Outline {
    let segs = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&[ax, ay], &[bx, by])| Seg::Line {
            start: p(ax, ay),
            end: p(bx, by),
        })
        .collect();
    Outline::new(segs, Vec::new()).unwrap()
}

fn from(segment: usize, part: ParentPart) -> CornerTailParent {
    CornerTailParent { segment, part }
}

fn whole(segment: usize) -> Parents {
    Some(vec![from(segment, ParentPart::Whole)])
}

fn child(segment: usize) -> Parents {
    Some(vec![from(segment, ParentPart::Part)])
}

fn square() -> Outline {
    region(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]])
}

/// The square's left side set back by 1 from 4 up.
fn stepped() -> Outline {
    set_back_past(
        &square(),
        p(0.0, 0.0),
        Vec2::new(0.0, 1.0),
        10.0,
        4.0,
        Vec2::new(1.0, 0.0),
        1.0,
    )
    .unwrap()
}

#[test]
fn a_corner_setback_reports_retained_trimmed_and_new_boundary_runs() {
    let input = square();
    let out = set_back_past_with_history(
        &input,
        p(0.0, 0.0),
        Vec2::new(0.0, 1.0),
        10.0,
        4.0,
        Vec2::new(1.0, 0.0),
        1.0,
    )
    .unwrap();
    assert_eq!(
        out.parents,
        vec![whole(0), whole(1), child(2), child(3), None, child(3)]
    );
    assert_eq!(out.outline.outer().len(), 6);
    assert_eq!(out.outline, stepped());
}

#[test]
fn restoring_a_corner_step_records_every_consumed_original_boundary() {
    let out = retarget_corner_tail_with_history(
        &stepped(),
        [p(0.0, 0.0), p(0.0, 4.0)],
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        10.0,
        1.0,
        0.0,
    )
    .unwrap();
    assert_eq!(
        out.parents[0],
        Some(vec![
            from(3, ParentPart::Part),
            from(4, ParentPart::Part),
            from(5, ParentPart::Whole),
        ])
    );
    assert_eq!(out.parents[1], whole(0));
    assert_eq!(out.parents[2], whole(1));
    assert_eq!(out.parents[3], child(2));
    assert_eq!(out.outline.outer().len(), 4);
}

/// An outline runs counter-clockwise, so the pin's two directions round one loop are here a
/// side run down (the triangle on the right of its side) and one run up (its mirror).
#[test]
fn a_three_point_setback_reverses_the_new_bridge_parent_slot_with_its_contour() {
    let edit = |points: &[[f64; 2]], into: Vec2| {
        set_back_past_with_history(
            &region(points),
            p(0.0, 0.0),
            Vec2::new(0.0, 1.0),
            10.0,
            4.0,
            into,
            8.0,
        )
        .unwrap()
        .parents
    };
    let up = edit(
        &[[0.0, 0.0], [0.0, 10.0], [-10.0, 0.0]],
        Vec2::new(-1.0, 0.0),
    );
    assert_eq!(up, vec![child(0), None, child(1), whole(2)]);
    let down = edit(&[[0.0, 0.0], [0.0, 10.0], [10.0, 0.0]], Vec2::new(1.0, 0.0));
    assert_eq!(down, vec![whole(0), child(1), None, child(2)]);
}

/// Taking a step back, the run of the side already on the restored line is kept whole and the
/// step and its bridge are part, whichever way the side runs: down beside the square, up beside
/// its mirror.
#[test]
fn restored_parent_extent_flags_follow_both_contour_directions() {
    for sign in [1.0, -1.0] {
        let square = region(&[
            [0.0, 0.0],
            [10.0 * sign, 0.0],
            [10.0 * sign, 10.0],
            [0.0, 10.0],
        ]);
        let into = Vec2::new(sign, 0.0);
        let source = set_back_past(
            &square,
            p(0.0, 0.0),
            Vec2::new(0.0, 1.0),
            10.0,
            4.0,
            into,
            1.0,
        )
        .unwrap();
        let edge = [p(0.0, 0.0), p(0.0, 4.0)];
        let out =
            retarget_corner_tail_with_history(&source, edge, p(0.0, 0.0), into, 10.0, 1.0, 0.0)
                .unwrap();
        let ordinary =
            retarget_corner_tail(&source, edge, p(0.0, 0.0), into, 10.0, 1.0, 0.0).unwrap();
        assert_eq!(out.outline, ordinary);
        assert_eq!(out.outline.outer().len(), 4);
        let merged = out
            .parents
            .iter()
            .flatten()
            .find(|ps| ps.len() == 3)
            .unwrap();
        let on_line = |k: usize| {
            let s = &source.outer()[k];
            [s.start(), s.end()]
                .iter()
                .all(|q| q.x == 0.0 && q.y <= 4.0)
        };
        for parent in merged {
            let want = if on_line(parent.segment) {
                ParentPart::Whole
            } else {
                ParentPart::Part
            };
            assert_eq!(parent.part, want, "sign {sign}: {merged:?}");
        }
        assert_eq!(
            merged
                .iter()
                .filter(|q| q.part == ParentPart::Whole)
                .count(),
            1,
            "sign {sign}: {merged:?}"
        );
        if sign > 0.0 {
            // The pin's case: its indices as it numbers them.
            let want: Vec<CornerTailParent> = [3, 4, 5]
                .into_iter()
                .zip([ParentPart::Part, ParentPart::Part, ParentPart::Whole])
                .map(|(k, part)| from(k, part))
                .collect();
            assert_eq!(*merged, want);
        }
    }
}
