// Written for solidcorex. Apache-2.0.
//! The channel fill (`scx_planar::fill`, research 88 PT34), judged against closed forms:
//! rectangles, circular segments, a half disc cut at a depth, a blended face integrated
//! independently, the arc clearance of a line, and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_num::cert::Owed;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Seg2;
use scx_planar::fill::{
    Channel, Contour, FillError, FillFailure, FillInvalid, FillNote, FillOptions, FillSide,
    arc_clearance, close, cut_chain, fill, margin,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Seg2 {
    Seg2::Line { a, b }
}

/// A rectangular channel: toes (0, 0) and (10, 0), walls straight down `depth`.
fn rect(depth: f64) -> Channel {
    Channel {
        left: vec![line(p(0.0, 0.0), p(0.0, -depth))],
        right: vec![line(p(10.0, 0.0), p(10.0, -depth))],
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    }
}

fn opts(face: Contour, second: Option<Contour>, depth: Option<f64>) -> FillOptions {
    FillOptions {
        face,
        second_face: second,
        depth,
    }
}

fn res() -> Resolution {
    Resolution::DEFAULT
}

/// The area of the circular segment of chord `2a` and height `h` (`h <= a`).
fn segment(a: f64, h: f64) -> f64 {
    let r = (a * a + h * h) / (2.0 * h);
    r * r * ((r - h) / r).acos() - (r - h) * (2.0 * r * h - h * h).sqrt()
}

fn near(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y}");
}

#[test]
fn a_rectangle_open_at_the_far_side_fills_to_its_area() {
    let f = fill(&rect(20.0), &opts(Contour::Flat, None, None), res()).unwrap();
    near(f.region.area(), 200.0, 1e-9);
    near(f.channel_depth, 20.0, 1e-12);
    near(f.filled_depth, 20.0, 1e-12);
    assert!(f.through && f.notes.is_empty() && f.basis.is_none());
}

#[test]
fn a_depth_cuts_the_walls_and_closes_with_a_bottom() {
    let f = fill(&rect(20.0), &opts(Contour::Flat, None, Some(8.0)), res()).unwrap();
    near(f.region.area(), 80.0, 1e-9);
    near(f.filled_depth, 8.0, 1e-12);
    // deeper than the opening: the whole channel, with its note
    let f = fill(&rect(20.0), &opts(Contour::Flat, None, Some(30.0)), res()).unwrap();
    near(f.region.area(), 200.0, 1e-9);
    assert_eq!(
        f.notes,
        vec![FillNote::DeeperThanOpening {
            asked: 30.0,
            opening: 20.0
        }]
    );
}

#[test]
fn a_closed_v_channel_is_a_triangle() {
    let v = Channel {
        left: vec![line(p(0.0, 0.0), p(5.0, -10.0))],
        right: vec![line(p(10.0, 0.0), p(5.0, -10.0))],
        depth_normal: None,
    };
    let f = fill(&v, &opts(Contour::Flat, None, None), res()).unwrap();
    near(f.region.area(), 50.0, 1e-9);
    assert!(!f.through);
    near(f.channel_depth, 10.0, 1e-12);
    // cut at 4 deep: a trapezoid of widths 10 and 10 * 6 / 10
    let f = fill(&v, &opts(Contour::Flat, None, Some(4.0)), res()).unwrap();
    near(f.region.area(), 0.5 * (10.0 + 6.0) * 4.0, 1e-9);
    // deeper than the channel: whole, noted
    let f = fill(&v, &opts(Contour::Flat, None, Some(40.0)), res()).unwrap();
    near(f.region.area(), 50.0, 1e-9);
    assert_eq!(
        f.notes,
        vec![FillNote::DeeperThanChannel {
            asked: 40.0,
            channel: 10.0
        }]
    );
}

#[test]
fn a_convex_face_adds_the_circular_segment() {
    for h in [0.5, 2.0, 4.0, 5.0] {
        let f = fill(
            &rect(20.0),
            &opts(Contour::Convex { height: h }, None, None),
            res(),
        )
        .unwrap();
        near(f.region.area(), 200.0 + segment(5.0, h), 1e-8);
    }
}

#[test]
fn a_convex_face_past_half_a_circle_is_refused_with_the_half_circle_as_its_fit() {
    let e = fill(
        &rect(20.0),
        &opts(Contour::Convex { height: 6.0 }, None, None),
        res(),
    )
    .unwrap_err();
    match e {
        FillError::Refused {
            why: FillFailure::ConvexFaceTooHigh { side, height },
            fit,
        } => {
            assert_eq!(side, FillSide::Face);
            assert_eq!(height, 6.0);
            near(fit.unwrap(), 5.0, 1e-12);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_concave_face_removes_the_circular_segment_and_reports_its_dip() {
    for d in [0.5, 2.0, 3.0] {
        let f = fill(
            &rect(20.0),
            &opts(Contour::Concave { depth: d }, None, None),
            res(),
        )
        .unwrap();
        near(f.region.area(), 200.0 - segment(5.0, d), 1e-8);
        assert_eq!(f.basis.and_then(|b| b.owed()), Some(Owed::ChannelFill));
        let [
            FillNote::BelowToes {
                depth,
                below,
                ratio,
                ..
            },
        ] = f.notes[..]
        else {
            panic!("{:?}", f.notes)
        };
        near(depth, d, 0.0);
        near(below[0], d, 1e-9);
        near(below[1], d, 1e-9);
        near(ratio, d / 20.0, 1e-12);
    }
}

#[test]
fn a_concave_face_past_the_half_circle_is_refused_near_it() {
    // a far side open, the walls straight: the arc is tangent to both walls at half a circle
    let e = fill(
        &rect(20.0),
        &opts(Contour::Concave { depth: 6.0 }, None, None),
        res(),
    )
    .unwrap_err();
    let FillError::Refused { why, fit } = e else {
        panic!("{e:?}")
    };
    assert!(matches!(
        why,
        FillFailure::ConcaveFaceTooDeep { .. } | FillFailure::ConcaveFaceCrossesWall { .. }
    ));
    let fit = fit.unwrap();
    assert!((4.99..=5.0 + 1e-9).contains(&fit), "{fit}");
    // and the fit builds
    let f = fill(
        &rect(20.0),
        &opts(Contour::Concave { depth: fit }, None, None),
        res(),
    )
    .unwrap();
    near(f.region.area(), 200.0 - segment(5.0, fit), 1e-6);
}

#[test]
fn the_clearance_of_a_bottom_line_is_its_depth() {
    // toes (0, 0), (10, 0); the arc dips on the right of the run p -> q, so run p -> q with
    // the outside on the left: the walls are below. A bottom at depth 3 is first touched by
    // the arc of dip 3 (its lowest point), a bit short of it by the near-miss growth.
    let bottom = [line(p(10.0, -3.0), p(0.0, -3.0))];
    let (s, contact) = arc_clearance(p(0.0, 0.0), p(10.0, 0.0), &bottom, 1e-9 * 20.0);
    assert!(contact);
    assert!((2.999..=3.0).contains(&s), "{s}");
    // nothing in the way: the half circle, not in contact
    let (s, contact) = arc_clearance(p(0.0, 0.0), p(10.0, 0.0), &[], 1e-8);
    assert!(!contact);
    near(s, 5.0, 1e-12);
    // a vertex just under the chord between the toes leaves no arc clear
    let near_vertex = [line(p(5.0, -1e-6), p(5.0, -10.0))];
    let (s, contact) = arc_clearance(p(0.0, 0.0), p(10.0, 0.0), &near_vertex, 1e-8);
    assert!(contact);
    near(s, 0.0, 1e-12);
}

#[test]
fn a_concave_face_stops_short_of_the_bottom_the_depth_cut_makes() {
    // cut at 3: a concave face 2 deep builds, one 3.5 deep touches the bottom
    let ok = fill(
        &rect(20.0),
        &opts(Contour::Concave { depth: 2.0 }, None, Some(3.0)),
        res(),
    )
    .unwrap();
    near(ok.region.area(), 30.0 - segment(5.0, 2.0), 1e-8);
    let e = fill(
        &rect(20.0),
        &opts(Contour::Concave { depth: 3.5 }, None, Some(3.0)),
        res(),
    )
    .unwrap_err();
    let FillError::Refused { why, fit } = e else {
        panic!("{e:?}")
    };
    assert!(matches!(
        why,
        FillFailure::ConcaveFaceCrossesWall {
            side: FillSide::Face,
            ..
        }
    ));
    let fit = fit.unwrap();
    assert!((2.99..3.0).contains(&fit), "{fit}");
    fill(
        &rect(20.0),
        &opts(Contour::Concave { depth: fit }, None, Some(3.0)),
        res(),
    )
    .unwrap();
}

#[test]
fn a_second_face_closes_the_far_side() {
    let f = fill(
        &rect(20.0),
        &opts(Contour::Flat, Some(Contour::Convex { height: 2.0 }), None),
        res(),
    )
    .unwrap();
    near(f.region.area(), 200.0 + segment(5.0, 2.0), 1e-8);
    let f = fill(
        &rect(20.0),
        &opts(Contour::Flat, Some(Contour::Concave { depth: 2.0 }), None),
        res(),
    )
    .unwrap();
    near(f.region.area(), 200.0 - segment(5.0, 2.0), 1e-8);
    let [FillNote::BelowToes { side, below, .. }] = f.notes[..] else {
        panic!("{:?}", f.notes)
    };
    assert_eq!(side, FillSide::Second);
    near(below[0], 2.0, 1e-9);
    // a depth cut leaves the second face unused
    let f = fill(
        &rect(20.0),
        &opts(
            Contour::Flat,
            Some(Contour::Concave { depth: 2.0 }),
            Some(8.0),
        ),
        res(),
    )
    .unwrap();
    near(f.region.area(), 80.0, 1e-9);
    assert!(f.notes.is_empty());
}

/// The area between the chord and the blended face, integrated across the chord from its
/// own closed-form profile (independent of the construction's arcs).
fn blended_area(a: f64, h: f64, o: f64) -> f64 {
    let x = a + o;
    let sum = (x * x + h * h) / (2.0 * h);
    let big = a * sum / x;
    let small = sum - big;
    let inflect = x * big / sum;
    let y = |u: f64| {
        let u = u.abs();
        if u <= inflect {
            (h - big) + (big * big - u * u).sqrt()
        } else {
            small - (small * small - (x - u) * (x - u)).max(0.0).sqrt()
        }
    };
    let n = 400_000;
    let step = 2.0 * x / f64::from(n);
    (0..n)
        .map(|i| y(-x + (f64::from(i) + 0.5) * step))
        .sum::<f64>()
        * step
}

#[test]
fn a_blended_face_has_the_integrated_area() {
    // the region reaches past the toes by the overlap, so it is the rectangle plus the whole
    // area under the blended curve above the chord line
    for (h, o) in [(2.0, 2.0), (1.0, 0.5), (3.0, 4.0)] {
        let f = fill(
            &rect(20.0),
            &opts(
                Contour::ConvexBlended {
                    height: h,
                    overlap: o,
                },
                None,
                None,
            ),
            res(),
        )
        .unwrap();
        near(f.region.area(), 200.0 + blended_area(5.0, h, o), 2e-4);
    }
}

#[test]
fn blended_toes_need_sides_along_the_chord() {
    let mut off = rect(20.0);
    off.depth_normal = None;
    let e = fill(
        &off,
        &opts(
            Contour::ConvexBlended {
                height: 2.0,
                overlap: 2.0,
            },
            None,
            None,
        ),
        res(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        FillError::Refused {
            why: FillFailure::BlendedToesOffChord {
                side: FillSide::Face
            },
            fit: None
        }
    );
    // an overlap within the zone is built with sharp toes, noted
    let f = fill(
        &off,
        &opts(
            Contour::ConvexBlended {
                height: 2.0,
                overlap: 1e-9,
            },
            None,
            None,
        ),
        res(),
    )
    .unwrap();
    near(f.region.area(), 200.0 + segment(5.0, 2.0), 1e-8);
    assert!(matches!(
        f.notes[..],
        [FillNote::SharpToes { side: FillSide::Face, height, .. }] if height == 2.0
    ));
}

#[test]
fn a_face_within_the_zone_is_built_flat_and_noted() {
    let f = fill(
        &rect(20.0),
        &opts(Contour::Convex { height: 1e-9 }, None, None),
        res(),
    )
    .unwrap();
    near(f.region.area(), 200.0, 1e-9);
    assert_eq!(
        f.notes,
        vec![FillNote::BuiltFlat {
            side: FillSide::Face,
            asked: 1e-9
        }]
    );
}

#[test]
fn a_half_disc_channel_cut_at_a_depth() {
    // toes (0, 0) and (10, 0); walls quarter circles about (5, 0) meeting at (5, -5)
    let half = Channel {
        left: vec![Seg2::Arc {
            centre: p(5.0, 0.0),
            radius: 5.0,
            start: PI,
            sweep: PI / 2.0,
        }],
        right: vec![Seg2::Arc {
            centre: p(5.0, 0.0),
            radius: 5.0,
            start: 0.0,
            sweep: -PI / 2.0,
        }],
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    };
    let f = fill(&half, &opts(Contour::Flat, None, None), res()).unwrap();
    near(f.region.area(), 12.5 * PI, 1e-8);
    assert!(!f.through);
    near(f.channel_depth, 5.0, 1e-9);
    // down to 2.5: the half disc less the cap below, R^2 acos(d / R) - d sqrt(R^2 - d^2)
    let f = fill(&half, &opts(Contour::Flat, None, Some(2.5)), res()).unwrap();
    let cap = 25.0 * 0.5_f64.acos() - 2.5 * (25.0_f64 - 6.25).sqrt();
    near(f.region.area(), 12.5 * PI - cap, 1e-8);
    // a concave face inside a half disc is clear short of the half circle, and refused past it
    let f = fill(
        &half,
        &opts(Contour::Concave { depth: 3.0 }, None, None),
        res(),
    )
    .unwrap();
    near(f.region.area(), 12.5 * PI - segment(5.0, 3.0), 1e-7);
    assert!(matches!(
        fill(
            &half,
            &opts(Contour::Concave { depth: 5.5 }, None, None),
            res()
        ),
        Err(FillError::Refused { .. })
    ));
}

#[test]
fn cut_chain_ends_at_the_depth_on_a_line_and_an_arc() {
    let chain = [line(p(0.0, 0.0), p(0.0, -20.0))];
    let cut = cut_chain(&chain, 8.0, p(0.0, 0.0), Vec2::new(0.0, 1.0), 1e-9).unwrap();
    assert_eq!(cut.len(), 1);
    let Seg2::Line { b, .. } = cut[0] else {
        panic!()
    };
    near(b.y, -8.0, 1e-12);
    // never reaches 30
    assert!(cut_chain(&chain, 30.0, p(0.0, 0.0), Vec2::new(0.0, 1.0), 1e-9).is_none());
    // a quarter circle about (5, 0) from (0, 0): at depth 3 it stands at x = 5 - 4
    let arc = [Seg2::Arc {
        centre: p(5.0, 0.0),
        radius: 5.0,
        start: PI,
        sweep: PI / 2.0,
    }];
    let cut = cut_chain(&arc, 3.0, p(0.0, 0.0), Vec2::new(0.0, 1.0), 1e-9).unwrap();
    let Seg2::Arc { sweep, .. } = cut[0] else {
        panic!()
    };
    near(sweep, (3.0_f64 / 5.0).asin(), 1e-12);
}

#[test]
fn close_builds_each_contour_between_the_toes() {
    let (a, b) = (p(0.0, 0.0), p(10.0, 0.0));
    assert_eq!(close(a, b, Contour::Flat).unwrap().len(), 1);
    assert_eq!(
        close(a, b, Contour::Convex { height: 2.0 }).unwrap().len(),
        1
    );
    assert_eq!(
        close(a, b, Contour::Concave { depth: 2.0 }).unwrap().len(),
        1
    );
    assert_eq!(
        close(
            a,
            b,
            Contour::ConvexBlended {
                height: 2.0,
                overlap: 1.0
            }
        )
        .unwrap()
        .len(),
        5
    );
    assert!(close(a, b, Contour::Convex { height: 6.0 }).is_none());
    assert!(close(a, a, Contour::Flat).is_none());
}

#[test]
fn bad_input_is_refused_by_cause() {
    let bad = |c: Channel, o: FillOptions| fill(&c, &o, res()).unwrap_err();
    let flat = opts(Contour::Flat, None, None);
    // left and right swapped
    let swapped = Channel {
        left: vec![line(p(10.0, 0.0), p(10.0, -20.0))],
        right: vec![line(p(0.0, 0.0), p(0.0, -20.0))],
        depth_normal: None,
    };
    assert_eq!(
        bad(swapped, flat),
        FillError::Invalid(FillInvalid::WallTowardFace)
    );
    let mut empty = rect(20.0);
    empty.left.clear();
    assert_eq!(bad(empty, flat), FillError::Invalid(FillInvalid::EmptyWall));
    assert_eq!(
        bad(
            rect(20.0),
            opts(Contour::Convex { height: -1.0 }, None, None)
        ),
        FillError::Invalid(FillInvalid::BadContour)
    );
    assert_eq!(
        bad(rect(20.0), opts(Contour::Flat, None, Some(0.0))),
        FillError::Invalid(FillInvalid::BadDepth)
    );
    let mut into = rect(20.0);
    into.depth_normal = Some(Vec2::new(0.0, -1.0));
    assert_eq!(
        bad(into, flat),
        FillError::Invalid(FillInvalid::NormalIntoChannel)
    );
    let mut gap = rect(20.0);
    gap.left.push(line(p(3.0, -20.0), p(3.0, -30.0)));
    assert_eq!(
        bad(gap, flat),
        FillError::Invalid(FillInvalid::WallNotJoined)
    );
    let mut cubic = rect(20.0);
    cubic.left = vec![Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(0.0, -5.0),
        p2: p(0.0, -10.0),
        p3: p(0.0, -20.0),
    }];
    assert_eq!(
        bad(cubic, flat),
        FillError::Invalid(FillInvalid::NotLineOrArc)
    );
}

#[test]
fn walls_that_cross_are_not_a_region() {
    let crossing = Channel {
        left: vec![line(p(0.0, 0.0), p(8.0, -20.0))],
        right: vec![line(p(10.0, 0.0), p(2.0, -20.0))],
        depth_normal: None,
    };
    let e = fill(&crossing, &opts(Contour::Flat, None, None), res()).unwrap_err();
    assert!(matches!(e, FillError::Section(_)), "{e:?}");
}

/// The depth margin a concave face keeps from what it touches is the one [`margin`] gives (one
/// implementation, which a caller comparing walls reads too; the pin's #22504). A concave face
/// too deep for a channel cut at 3, whose touch is F = 3 in closed form, is refused with the fit
/// `F - margin` less the sides' growth, and the fit builds. Here the zone is above the section's allowance (1e-9 of its
/// size), so the margin is the zone.
#[test]
fn a_concave_faces_fit_keeps_the_margin_the_fill_gives() {
    let section = rect(20.0);
    let delta = margin(&section, res());
    assert_eq!(delta, res().zone().mm().max(1e-9 * 20.0));
    assert!(delta > 1e-9 * 20.0, "the zone decides here: {delta}");
    // A coarser resolution gives a larger margin: it follows the zone, not a constant.
    let coarse = Resolution::new(scx_num::units::Length::from_mm(1e-3)).unwrap();
    assert!(margin(&section, coarse) > delta);
    for resolution in [res(), coarse] {
        let delta = margin(&section, resolution);
        let e = fill(
            &section,
            &opts(Contour::Concave { depth: 3.5 }, None, Some(3.0)),
            resolution,
        )
        .unwrap_err();
        let fit = e.fit().expect("the refusal says the depth that builds");
        // Short of the touch by the margin, and by no more than the sides' growth (the walls'
        // near-miss, below the margin again).
        let short = 3.0 - fit - delta;
        assert!((0.0..=delta).contains(&short), "{short} (margin {delta})");
        fill(
            &section,
            &opts(Contour::Concave { depth: fit }, None, Some(3.0)),
            resolution,
        )
        .unwrap();
    }
}

// --- blended toes on sides at two levels (#23749, T142; the pin's `close_beside`, `two_level_*`) ---

fn deg_tan(deg: f64) -> f64 {
    deg.to_radians().tan()
}

fn loop_segs(f: &scx_planar::fill::Filled) -> &[scx_planar::Segment] {
    f.region.outer().segments()
}

fn has_corner(f: &scx_planar::fill::Filled, at: Point2) -> bool {
    loop_segs(f).iter().any(|s| s.start().distance(at) < 1e-9)
}

fn arc_radii(f: &scx_planar::fill::Filled) -> Vec<f64> {
    loop_segs(f)
        .iter()
        .filter_map(|s| match s {
            scx_planar::Segment::Arc { centre, start, .. } => Some(centre.distance(*start)),
            _ => None,
        })
        .collect()
}

/// Arcs that meet each other share their tangent there: the face is smooth.
fn smooth_arcs(f: &scx_planar::fill::Filled) {
    let segs = loop_segs(f);
    for (s, t) in segs.iter().zip(segs.iter().cycle().skip(1)) {
        if let (scx_planar::Segment::Arc { .. }, scx_planar::Segment::Arc { .. }) = (s, t) {
            let (d1, d2) = (s.derivative_at(1.0), t.derivative_at(0.0));
            let (d1, d2) = (d1 * (1.0 / d1.length()), d2 * (1.0 / d2.length()));
            assert!(s.end().distance(t.start()) < 1e-9);
            assert!(
                (d1.x * d2.y - d1.y * d2.x).abs() < 1e-9 && d1.x * d2.x + d1.y * d2.y > 0.0,
                "a kink where arcs meet"
            );
        }
    }
}

/// T142 (brett19's point 3 on #18947): blended toes on plates not level, the right one 2 lower,
/// and on the root side of plates of unequal thickness (10 and 8, faces flush). Each blend runs
/// out the overlap along its own plate's surface and meets the crest's arc smoothly.
#[test]
fn blended_toes_on_sides_at_two_levels_are_tangent_to_each_side() {
    let g = 1.0;
    let (h, o) = (1.5, 2.0);
    let (l0, lb) = (p(-(g / 2.0 + 8.0 * deg_tan(30.0)), 0.0), p(-g / 2.0, -8.0));
    let (r0, rb) = (p(g / 2.0 + 8.0 * deg_tan(30.0), -2.0), p(g / 2.0, -10.0));
    let ch = Channel {
        left: vec![line(l0, lb)],
        right: vec![line(r0, rb)],
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    };
    let f = fill(
        &ch,
        &opts(
            Contour::ConvexBlended {
                height: h,
                overlap: o,
            },
            None,
            None,
        ),
        res(),
    )
    .unwrap();
    // the run-outs end on each plate's surface, o past its toe
    assert!(has_corner(&f, p(l0.x - o, 0.0)) || has_corner(&f, p(r0.x + o, -2.0)));
    let pts: Vec<Point2> = loop_segs(&f)
        .iter()
        .flat_map(|s| (0..=4096).map(move |i| s.point_at(f64::from(i) / 4096.0)))
        .collect();
    let (lo_x, hi_x) = pts
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), q| (a.min(q.x), b.max(q.x)));
    near(lo_x, l0.x - o, 1e-9);
    near(hi_x, r0.x + o, 1e-9);
    // nothing of the face dips below either plate's surface beside the groove
    assert!(pts.iter().filter(|q| q.x < l0.x).all(|q| q.y >= -1e-9));
    assert!(
        pts.iter()
            .filter(|q| q.x > r0.x)
            .all(|q| q.y >= -2.0 - 1e-9)
    );
    // the crest: h off the chord
    let chord = r0 - l0;
    let up = Vec2::new(-chord.y, chord.x) * (1.0 / chord.length());
    let top = pts
        .iter()
        .map(|q| (*q - l0).dot(up))
        .fold(f64::MIN, f64::max);
    assert!(top <= h + 1e-9 && top > h - 1e-6, "crest {top}");
    smooth_arcs(&f);
    assert_eq!(arc_radii(&f).len(), 3);

    // the root side of plates of unequal thickness: the second face blended, 1 high, 1 past each
    // root toe along that plate's underside
    let (l0, lb) = (
        p(-(g / 2.0 + 10.0 * deg_tan(30.0)), 0.0),
        p(-g / 2.0, -10.0),
    );
    let (r0, rb) = (p(g / 2.0 + 8.0 * deg_tan(30.0), 0.0), p(g / 2.0, -8.0));
    let ch = Channel {
        left: vec![line(l0, lb)],
        right: vec![line(r0, rb)],
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    };
    let f = fill(
        &ch,
        &opts(
            Contour::Flat,
            Some(Contour::ConvexBlended {
                height: 1.0,
                overlap: 1.0,
            }),
            None,
        ),
        res(),
    )
    .unwrap();
    assert!(has_corner(&f, p(rb.x + 1.0, -8.0)) || has_corner(&f, p(lb.x - 1.0, -10.0)));
    smooth_arcs(&f);
}

/// Review on #23749: toes 2000 apart, the right one 2 lower, a crest asked 1e-4 high with blends
/// 1 out. Too shallow for an arc, but the fit that would be offered (about 5e-4) gives one blend
/// no circle: refused as blended toes the sides cannot take, with no fit, rather than with a fit
/// that does not build.
#[test]
fn a_two_level_fit_the_blends_cannot_take_is_not_offered() {
    let ch = Channel {
        left: vec![line(p(-1000.0, 0.0), p(-999.0, -6.0))],
        right: vec![line(p(1000.0, -2.0), p(999.0, -8.0))],
        depth_normal: Some(Vec2::new(0.0, 1.0)),
    };
    let e = fill(
        &ch,
        &opts(
            Contour::ConvexBlended {
                height: 1e-4,
                overlap: 1.0,
            },
            None,
            None,
        ),
        res(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        FillError::Refused {
            why: FillFailure::BlendedToesOffChord {
                side: FillSide::Face
            },
            fit: None
        }
    );
}
