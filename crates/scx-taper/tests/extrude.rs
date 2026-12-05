// Written for solidcorex. Apache-2.0.
//! `scx_taper::extrude` (research 78 TA2) against closed-form truth: frusta of square and
//! circular profiles both ways, a square with a round hole, the triangle's apex, the
//! strip's ridge, the corner rules on a half disc (the pin's 6555.9139, derived here), a
//! quarter disc's apex, a line-arc corner's seam on both walls, and walls that meet below
//! the end refused at the exact height. Every body is checked as a closed solid.
//!
//! The pin's taper tests (`issue_1449_taper_corner_rules.rs`) as outcomes here:
//! - `the_corner_rules_differ_on_a_half_disc`: [`half_disc_extend_has_four_faces`] and
//!   [`half_disc_tangent_matches_its_integral`] (its volume 6555.9139 from the integral,
//!   not copied).
//! - `a_ridge_on_the_far_end_is_still_refused`: changed on purpose. The section closing
//!   to a segment exactly at the span's end is the same solid as one closing at its
//!   height, and is built ([`a_strip_closes_to_its_ridge`]); research 78 §5.6.
//! - The degree-limit cases (`PI/2 - 1e-6`, 90° to 180° read as a tangent) are one rule
//!   here: [`angles_at_or_past_ninety_degrees_are_refused`].

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_taper::{
    Corner, Span, Taper, TaperError, TaperFaces, TaperRefusal, TaperUnsupported, extrude,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

fn taper(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    deg: f64,
    corner: Corner,
) -> Result<(Brep, TaperFaces), TaperError> {
    let doc = Document::default();
    extrude(
        r,
        frame,
        Span::new(mm(span[0]), mm(span[1])),
        Taper::new(deg.to_radians(), corner),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| (m.body, m.faces))
}

fn built(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    deg: f64,
    corner: Corner,
) -> (Brep, TaperFaces) {
    let (b, f) = taper(r, frame, span, deg, corner).unwrap();
    assert_solid(&b);
    (b, f)
}

fn assert_solid(b: &Brep) {
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            // A cone's apex: one use, by the face round it.
            assert_eq!(f.len(), 1, "{:?}", e.id());
            continue;
        }
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

/// A rectangle `a × b` whose sides move in by `z t`: `∫ (a - 2zt)(b - 2zt) dz`.
fn rectangle_volume(a: f64, b: f64, h: f64, t: f64) -> f64 {
    let o = h * t;
    h * (a * b - o * (a + b) + 4.0 * o * o / 3.0)
}

fn square(a: f64) -> Vec<Segment> {
    polygon(&[p(0.0, 0.0), p(a, 0.0), p(a, a), p(0.0, a)])
}

#[test]
fn a_square_frustum_narrows_for_a_positive_angle_and_widens_for_a_negative() {
    let r = region(square(10.0), vec![]);
    for deg in [10.0, -10.0, 30.0] {
        let (b, f) = built(&r, &plain(), [0.0, 4.0], deg, Corner::Extend);
        assert_eq!(counts(&b), (6, 12, 8), "{deg}");
        assert!(!f.ends.is_empty());
        assert_eq!(f.walls[0].len(), 4);
        let t = fmath::tan(deg.to_radians());
        close(
            volume(&b, Point3::new(5.0, 5.0, 2.0)),
            rectangle_volume(10.0, 10.0, 4.0, t),
            1e-9,
        );
    }
    // Positive narrows: less than the prism; negative widens: more.
    let (bn, _) = built(&r, &plain(), [0.0, 4.0], 10.0, Corner::Extend);
    let (bw, _) = built(&r, &plain(), [0.0, 4.0], -10.0, Corner::Extend);
    assert!(volume(&bn, Point3::ORIGIN) < 400.0);
    assert!(volume(&bw, Point3::ORIGIN) > 400.0);
}

#[test]
fn a_rectangle_at_ten_degrees_either_way_has_six_faces() {
    let r = region(
        polygon(&[p(0.0, 0.0), p(6.0, 0.0), p(6.0, 3.0), p(0.0, 3.0)]),
        vec![],
    );
    for deg in [10.0, -10.0] {
        for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
            let (b, _) = built(&r, &plain(), [0.0, 2.0], deg, corner);
            if deg > 0.0 || corner != Corner::Round {
                assert_eq!(b.faces().len(), 6, "{deg} {corner:?}");
            } else {
                // Rounded outward: a cone at each of the four corners.
                assert_eq!(b.faces().len(), 10, "{deg} {corner:?}");
            }
        }
    }
}

#[test]
fn a_descending_span_and_a_tilted_frame_give_the_same_volume() {
    let r = region(square(10.0), vec![]);
    let want = rectangle_volume(10.0, 10.0, 4.0, fmath::tan(10.0_f64.to_radians()));
    let (b, _) = built(&r, &plain(), [3.0, -1.0], 10.0, Corner::Extend);
    close(volume(&b, Point3::new(5.0, 5.0, 1.0)), want, 1e-9);
    let (b, _) = built(&r, &tilted(), [0.0, 4.0], 10.0, Corner::Extend);
    close(volume(&b, tilted().origin()), want, 1e-8);
    let (b, _) = built(&r, &tilted(), [4.0, 0.0], 10.0, Corner::Extend);
    close(volume(&b, tilted().origin()), want, 1e-8);
}

#[test]
fn a_circular_frustum_matches_its_closed_form() {
    let r = region(
        vec![Segment::circle(p(1.0, -2.0), 5.0, Sense::Forward)],
        vec![],
    );
    for deg in [15.0, -15.0, 0.0] {
        let (b, f) = built(&r, &plain(), [0.0, 3.0], deg, Corner::Extend);
        assert_eq!(b.faces().len(), 3);
        assert!(!f.ends.is_empty());
        let top = 5.0 - 3.0 * fmath::tan(f64::to_radians(deg));
        let want = PI * 3.0 / 3.0 * (25.0 + 5.0 * top + top * top);
        close(volume(&b, Point3::new(1.0, -2.0, 1.5)), want, 1e-9);
    }
}

#[test]
fn a_circle_closes_to_its_apex() {
    let r = region(
        vec![Segment::circle(p(0.0, 0.0), 2.0, Sense::Forward)],
        vec![],
    );
    let (b, f) = built(&r, &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!(b.faces().len(), 2);
    close(
        volume(&b, Point3::new(0.0, 0.0, 0.5)),
        PI * 4.0 * 2.0 / 3.0,
        1e-9,
    );
}

#[test]
fn a_square_with_a_round_hole_matches_its_integral() {
    let hole = vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)];
    let r = region(square(10.0), vec![hole]);
    let (h, t) = (2.0, fmath::tan(10.0_f64.to_radians()));
    let (b, f) = built(&r, &plain(), [0.0, h], 10.0, Corner::Extend);
    assert_eq!(b.faces().len(), 7);
    assert_eq!(f.walls.len(), 2);
    // (10 - 2d)^2 - pi (2 + d)^2, d = z t.
    let hole_v = PI * (4.0 * h + 2.0 * t * h * h + t * t * h * h * h / 3.0);
    close(
        volume(&b, Point3::new(5.0, 5.0, 1.0)),
        rectangle_volume(10.0, 10.0, h, t) - hole_v,
        1e-9,
    );
}

#[test]
fn a_triangle_closes_to_its_apex_with_volume_two() {
    let r = region(polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(0.0, 3.0)]), vec![]);
    let (b, f) = built(&r, &plain(), [0.0, 5.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!((b.faces().len(), b.vertices().len()), (4, 4));
    let apex = b
        .vertices()
        .map(scx_brep::Vertex::point)
        .find(|q| q.z > 0.5)
        .unwrap();
    assert!(
        (apex - Point3::new(1.0, 1.0, 1.0)).length() < 1e-9,
        "{apex:?}"
    );
    close(volume(&b, Point3::new(1.0, 1.0, 0.25)), 2.0, 1e-9);
}

#[test]
fn a_strip_closes_to_its_ridge() {
    // A 2 × (2 + d) rectangle at 45 degrees closes at height 1 to a ridge of length d.
    let strip = |d: f64| {
        region(
            polygon(&[p(0.0, 0.0), p(2.0 + d, 0.0), p(2.0 + d, 2.0), p(0.0, 2.0)]),
            vec![],
        )
    };
    let (b, f) = built(&strip(1e-3), &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    assert_eq!((b.faces().len(), b.vertices().len()), (5, 6));
    // V = b^2 (3a - b) / (12 t), a = 2 + d, b = 2, t = 1.
    close(
        volume(&b, Point3::new(1.0, 1.0, 0.25)),
        4.0 * (3.0 * 2.001 - 2.0) / 12.0,
        1e-9,
    );
    // The ridge exactly at the span's end is built, not refused.
    let (b, _) = built(&strip(1e-3), &plain(), [0.0, 1.0], 45.0, Corner::Extend);
    assert_eq!(b.faces().len(), 5);
    // A ridge shorter than the resolution is an apex.
    let (b, _) = built(&strip(1e-12), &plain(), [0.0, 10.0], 45.0, Corner::Extend);
    assert_eq!((b.faces().len(), b.vertices().len()), (5, 5));
}

/// The pin's half disc: radius 20, centre at the origin, the line along its diameter.
fn half_disc() -> Region {
    region(
        vec![
            Segment::line(p(-20.0, 0.0), p(20.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(20.0, 0.0), p(-20.0, 0.0), Sense::Forward),
        ],
        vec![],
    )
}

/// `∫_0^h f(z) dz` by Gauss-Legendre on 64 panels of 5 points: exact to rounding for
/// these smooth integrands.
fn integral(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664_0];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let n = 64;
    let dz = h / f64::from(n);
    let mut s = 0.0;
    for i in 0..n {
        let m = (f64::from(i) + 0.5) * dz;
        s += w[0] * f(m);
        for k in 1..3 {
            s += w[k] * (f(m - 0.5 * dz * x[k]) + f(m + 0.5 * dz * x[k]));
        }
    }
    s * 0.5 * dz
}

#[test]
fn half_disc_extend_has_four_faces() {
    let k = fmath::tan(3.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Extend);
    assert_eq!(b.faces().len(), 4);
    // The line moves out to y = -d, the arc to radius 20 + d; d = k z.
    let want = integral(10.0, |z| {
        let (r, d) = (20.0 + k * z, k * z);
        PI * r * r / 2.0
            + d * (r * r - d * d).sqrt()
            + r * r * fmath::atan2(d, (r * r - d * d).sqrt())
    });
    close(volume(&b, Point3::new(0.0, 5.0, 5.0)), want, 1e-9);
}

#[test]
fn half_disc_tangent_matches_its_integral() {
    let k = fmath::tan(3.0_f64.to_radians());
    let (b, f) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Tangent);
    assert_eq!(b.faces().len(), 6);
    assert_eq!(f.corners.len(), 2);
    // A half disc of radius 20 + kz on a 2 (20 + kz) × kz strip.
    let want = integral(10.0, |z| {
        let r = 20.0 + k * z;
        PI * r * r / 2.0 + 2.0 * r * k * z
    });
    close(want, 6555.9139, 1e-8);
    close(volume(&b, Point3::new(0.0, 5.0, 5.0)), want, 1e-9);
}

#[test]
fn half_disc_round_has_corner_cones() {
    let (b, f) = built(&half_disc(), &plain(), [0.0, 10.0], -3.0, Corner::Round);
    assert_eq!(b.faces().len(), 6);
    assert_eq!(f.corners.len(), 2);
}

#[test]
fn a_quarter_disc_closes_to_its_apex() {
    let r = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let (b, f) = built(&r, &plain(), [0.0, 20.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    // The incircle touches both lines and the arc: centre (s, s), radius s, with
    // s sqrt2 + s = 10.
    let s = 10.0 / (1.0 + 2.0_f64.sqrt());
    let apex = b
        .vertices()
        .map(scx_brep::Vertex::point)
        .max_by(|a, b| a.z.total_cmp(&b.z))
        .unwrap();
    assert!((apex - Point3::new(s, s, s)).length() < 1e-9, "{apex:?}");
}

#[test]
fn a_line_arc_seam_lies_on_both_walls() {
    // The half disc drafted inward: the seam where y = d (the line's plane) meets the
    // cone r = 20 - d, d = z tan 5°.
    let t = fmath::tan(5.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 6.0], 5.0, Corner::Extend);
    let mut seams = 0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
            continue;
        }
        seams += 1;
        for i in 0..=16 {
            let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
            let q = curve.point(s);
            let d = q.z * t;
            assert!((q.y - d).abs() < 1e-9, "{q:?} off the plane");
            assert!(
                (fmath::hypot(q.x, q.y) - (20.0 - d)).abs() < 1e-9,
                "{q:?} off the cone"
            );
        }
    }
    assert_eq!(seams, 2);
}

/// Two 4 × 4 squares joined by a neck 1 wide: at 45 degrees the neck closes at 0.5.
fn dumbbell() -> Region {
    region(
        polygon(&[
            p(0.0, 0.0),
            p(4.0, 0.0),
            p(4.0, 1.5),
            p(6.0, 1.5),
            p(6.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 4.0),
            p(6.0, 4.0),
            p(6.0, 2.5),
            p(4.0, 2.5),
            p(4.0, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    )
}

/// The dumbbell's volume to height `h` at 45 degrees: below the neck's closing at 0.5,
/// `A0 h - P h^2 / 2 + 4 h^3 / 3` for this rectilinear polygon's eight convex and four
/// concave corners (net four convex), `A0 = 34`, `P = 34`; above it, two squares of side
/// `s = 3 - 2 (h - 0.5)` shrinking to apexes at 2, each `(27 - s^3) / 6`.
fn dumbbell_volume(h: f64) -> f64 {
    let below = |h: f64| 34.0 * h - 34.0 * h * h / 2.0 + 4.0 * h * h * h / 3.0;
    if h <= 0.5 {
        return below(h);
    }
    let s = 3.0 - 2.0 * (h - 0.5);
    below(0.5) + 2.0 * (27.0 - s * s * s) / 6.0
}

/// Where walls meet and the section goes on, the build goes on in stages (research 88,
/// make-primitives slice 3): the dumbbell's neck closes at 0.5, and each square goes on to
/// its apex at 2. The bulbs' sides by the neck, two profile segments below the event and one
/// wall above it, are one face on the first segment's plane.
#[test]
fn walls_that_meet_go_on_in_stages() {
    for (hh, ends) in [(0.4, 1), (0.5, 2), (1.2, 2), (2.0, 0), (3.0, 0)] {
        let (b, f) = built(&dumbbell(), &plain(), [0.0, hh], 45.0, Corner::Extend);
        close(
            volume(&b, Point3::new(5.0, 2.0, 0.2)),
            dumbbell_volume(hh.min(2.0)),
            1e-9,
        );
        assert_eq!(f.ends.len(), ends, "{hh}");
        if hh > 0.5 {
            // Segments 1 and 9 (x = 4, below and above the neck) and 3 and 7 (x = 6).
            assert_eq!(f.walls[0][1], f.walls[0][9], "{hh}");
            assert_eq!(f.walls[0][3], f.walls[0][7], "{hh}");
            assert_ne!(f.walls[0][1], f.walls[0][3], "{hh}");
            // The joined face is on the exact plane the build below the event gives that
            // wall.
            let (b0, f0) = built(&dumbbell(), &plain(), [0.0, 0.4], 45.0, Corner::Extend);
            for k in [1, 3] {
                let s = b.face(f.walls[0][k]).unwrap().surface().clone();
                let s0 = b0.face(f0.walls[0][k]).unwrap().surface().clone();
                assert_eq!(s, s0, "{hh} {k}");
            }
            // 12 walls less the 2 joined, the start cap and the end caps.
            assert_eq!(b.faces().count(), 10 + 1 + ends, "{hh}");
        }
    }
    // The record reads back to the same bytes.
    let (b, _) = built(&dumbbell(), &plain(), [0.0, 1.2], 45.0, Corner::Extend);
    let bytes = scx_record::encode(&b).unwrap();
    let back =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    assert!(back.same_content(&b));
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    // Tilted, the same solid.
    let (bt, _) = built(&dumbbell(), &tilted(), [0.0, 1.2], 45.0, Corner::Extend);
    close(
        volume(&bt, Point3::new(1250.0, -2125.0, 600.0)),
        dumbbell_volume(1.2),
        1e-8,
    );
}

/// A wall whose length reaches 0 (a 10 × 4 rectangle's chamfered corner), a vertex reaching
/// the far side (a V notch's tip), an arc's radius reaching 0, and two events in one span.
#[test]
fn the_shape_changes_on_the_way_up() {
    // The chamfer 0.5 at (10, 4) closes at d0 = (0.5 √2) / (2 tan 22.5°); above it the
    // rectangle's hip roof closes along its ridge at 2. The section at d is the rectangle
    // (10 - 2d) × (4 - 2d) less the cut corner, whose legs shrink linearly to 0 at d0:
    // c(d) = 0.5 (1 - d / d0). Its integral is a cubic on each side of d0 (Simpson exact).
    let chamfer = region(
        polygon(&[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 3.5),
            p(9.5, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    );
    let d0 = 0.5 * 2f64.sqrt() / (2.0 * fmath::tan(22.5_f64.to_radians()));
    let area = |d: f64| {
        let c = if d < d0 { 0.5 * (1.0 - d / d0) } else { 0.0 };
        (10.0 - 2.0 * d) * (4.0 - 2.0 * d) - c * c / 2.0
    };
    let simpson = |a: f64, b: f64| {
        let n = 2;
        let hstep = (b - a) / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * area(a + hstep * f64::from(i))
            })
            .sum::<f64>()
            * hstep
            / 3.0
    };
    let (b, f) = built(&chamfer, &plain(), [0.0, 2.0], 45.0, Corner::Extend);
    close(
        volume(&b, Point3::new(5.0, 2.0, 0.5)),
        simpson(0.0, d0) + simpson(d0, 2.0),
        1e-9,
    );
    assert!(f.ends.is_empty());
    // A V notch from the top whose tip, 1 above the base, meets it at d = 1 / (1 + √10):
    // two parts go on, each closing on its own ridge.
    let notch = region(
        polygon(&[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 4.0),
            p(6.0, 4.0),
            p(5.0, 1.0),
            p(4.0, 4.0),
            p(0.0, 4.0),
        ]),
        vec![],
    );
    let (b, f) = built(&notch, &plain(), [0.0, 1.0], 45.0, Corner::Extend);
    assert_eq!(f.ends.len(), 2);
    // The base is one face, below the split and on both sides above it.
    let base = b.face(f.walls[0][0]).unwrap();
    assert_eq!(base.loops().count(), 1);
    // A rounded corner whose arc reaches 0 at 1, then a ridge at 2 (two events).
    let rounded = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 3.0)),
            Segment::arc(p(9.0, 3.0), p(10.0, 3.0), p(9.0, 4.0), Sense::Forward),
            Segment::line(p(9.0, 4.0), p(0.0, 4.0)),
            Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let (b, f) = built(&rounded, &plain(), [0.0, 2.0], 45.0, Corner::Extend);
    assert!(f.ends.is_empty());
    // The rectangle's roof less the rounded corner's missing area (1 - π/4)(1 - d)^2 below 1.
    let rect_roof = |h: f64| 40.0 * h - 14.0 * h * h + 4.0 * h * h * h / 3.0;
    let corner = (1.0 - PI / 4.0) / 3.0;
    close(
        volume(&b, Point3::new(5.0, 2.0, 0.5)),
        rect_roof(2.0) - corner,
        1e-9,
    );
}

#[test]
fn angles_at_or_past_ninety_degrees_are_refused() {
    let r = region(square(1.0), vec![]);
    for a in [FRAC_PI_2, -FRAC_PI_2, 2.0, f64::NAN] {
        let e = extrude(
            &r,
            &plain(),
            Span::new(mm(0.0), mm(1.0)),
            Taper::new(a, Corner::Extend),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_err();
        assert!(
            matches!(e, TaperError::Refused(TaperRefusal::AngleOutOfRange { .. })),
            "{e:?}"
        );
    }
    let ok = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(0.1)),
        Taper::new(-FRAC_PI_4, Corner::Extend),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(ok.is_ok());
}

/// The pin's #23074 (exact pcurves kept on drafted walls): the half disc drafted 10 degrees
/// in over a height of 10. Every edge of the cone wall lies on the cone `rho = 20 - z tan 10`
/// to rounding, and each of the wall's pcurves lifts onto its edge to rounding.
#[test]
fn a_drafted_half_discs_cone_wall_keeps_exact_edges_and_pcurves() {
    use scx_brep::UseGeom;
    use scx_surface::Surface;
    let t = fmath::tan(10.0_f64.to_radians());
    let (b, _) = built(&half_disc(), &plain(), [0.0, 10.0], 10.0, Corner::Extend);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .expect("a cone wall");
    let (mut worst_on, mut worst_lift, mut uses) = (0.0_f64, 0.0_f64, 0);
    for u in wall.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let UseGeom::Pcurve {
            curve: pc,
            interval: pi,
        } = u.geom()
        else {
            panic!("{:?}", u.geom());
        };
        assert_eq!(pi, interval);
        uses += 1;
        for i in 0..=32 {
            let s = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 32.0;
            let q = curve.point(s);
            worst_on = worst_on.max((fmath::hypot(q.x, q.y) - (20.0 - q.z * t)).abs());
            worst_lift = worst_lift.max(wall.surface().point(pc.point(s)).distance(q));
        }
    }
    assert_eq!(uses, 4);
    assert!(worst_on < 1e-13 * 20.0, "off the cone by {worst_on}");
    assert!(
        worst_lift < 1e-12 * 20.0,
        "pcurve off its edge by {worst_lift}"
    );
}

/// A horn: the arc of the circle about the origin (radius 10) from its tip (10, 0) up to
/// (0, 10), a line to (5, 5) and the arc of the circle about (5, 0) (radius 5) back down to the
/// tip. The two circles touch at the tip, so the horn narrows to a cusp there.
fn horn() -> Region {
    region(
        vec![
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(5.0, 5.0)),
            Segment::arc(p(5.0, 0.0), p(5.0, 5.0), p(10.0, 0.0), Sense::Reversed),
        ],
        vec![],
    )
}

/// PF1059 (#24053): the horn drafted outward from its touching tip. The two circles touch at
/// the tip, and outward the first grows while the second shrinks, so the continued carriers part
/// at once: `Extend` and `Tangent` refuse at the tip (height 0), where the cusp used to be a
/// `Defect(SeamMissing)`; `Round` closes it with a half turn about the tip, and the solid is the
/// horn's area `A0 = 18.75 pi - 37.5`, its length `L0 = 7.5 pi + 5 sqrt 2` and the offset's
/// `A(z) = A0 + L0 t z + pi t^2 z^2` (the total turning of the outline is a whole turn).
#[test]
fn a_horn_drafted_outward_is_rounded_at_its_tip_or_refused_there() {
    let (a0, l0) = (18.75 * PI - 37.5, 7.5 * PI + 5.0 * 2f64.sqrt());
    for deg in [-1.0_f64, -15.0] {
        for corner in [Corner::Extend, Corner::Tangent] {
            match taper(&horn(), &plain(), [0.0, 4.0], deg, corner) {
                Err(TaperError::Unsupported(TaperUnsupported::CornerParts {
                    at,
                    point,
                    between,
                })) => {
                    assert_eq!(at.mm(), 0.0, "{deg} {corner:?}");
                    assert!(
                        (point.x - 10.0).abs() < 1e-9 && point.y.abs() < 1e-9,
                        "{point:?}"
                    );
                    assert_eq!(between[0].segment, 2);
                    assert_eq!(between[1].segment, 0);
                }
                other => panic!("{deg} {corner:?}: {:?}", other.map(|_| ())),
            }
        }
        let (b, _) = built(&horn(), &plain(), [0.0, 4.0], deg, Corner::Round);
        let (t, h) = (fmath::tan(deg.abs().to_radians()), 4.0);
        let want = a0 * h + l0 * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
        close(volume(&b, Point3::ORIGIN), want, 1e-8);
    }
}

/// Inward the horn's tip is eaten as the draft grows: built as before.
#[test]
fn a_horn_drafted_inward_still_builds() {
    for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
        built(&horn(), &plain(), [0.0, 0.5], 3.0, corner);
    }
}
