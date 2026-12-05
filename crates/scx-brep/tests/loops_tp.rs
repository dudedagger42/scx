// Written for solidcorex. Apache-2.0.
//! Loops that wind or touch a pole, against truth (research 81 §29, TP-eval-blend).
//!
//! The exact writer ([`Draft::exact_loops`]) gives a loop's uses their pcurves, moving each
//! by whole periods to meet the one before. These tests build the loops the pin's `eval`
//! module tests by name, on the analytic kinds, and check what has to hold by construction
//! and not what the pin wrote:
//!
//! - every use's pcurve lifts onto its edge's curve;
//! - each use starts where the one before ended (no gap, no whole period);
//! - the loop runs with the face on its left: its signed area in uv is positive, and its
//!   size is what the geometry says (a whole turn of a cylinder is one period wide, a torus
//!   bounded by its seams is one period by one, a lune between two meridians is the angle
//!   between them);
//! - a seam used twice has its two pcurves one period apart and no more.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::{Document, Draft, EdgeGeom, EdgeId, EdgeShape, LoopRecord, UseGeom, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Sphere, Surface, Torus};

const FWD: Sense = Sense::Forward;
const REV: Sense = Sense::Reversed;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn span(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

fn frames() -> Vec<Frame> {
    vec![
        Frame::WORLD,
        Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap(),
        Frame::new(
            Point3::new(-3.0, 4.0, 2.0),
            Vec3::new(-1.0, 0.2, 0.1),
            Vec3::new(0.0, 1.0, 0.3),
        )
        .unwrap(),
    ]
}

struct Edges(Draft);

impl Edges {
    fn new() -> Self {
        Self(Draft::new())
    }

    fn vertex(&mut self, p: Point3) -> scx_brep::VertexId {
        self.0.add_vertex(VertexRecord::new(p)).unwrap()
    }

    /// An edge along `c` over `iv`, between vertices at its ends.
    fn edge(&mut self, c: Curve, iv: Extent1d) -> EdgeId {
        let (a, b) = (
            self.vertex(c.point(iv.min())),
            self.vertex(c.point(iv.max())),
        );
        self.0
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: c,
                    interval: iv,
                },
                [a, b],
            ))
            .unwrap()
    }

    /// A collapsed edge at the point `p`.
    fn collapsed(&mut self, p: Point3) -> EdgeId {
        let v = self.vertex(p);
        self.0
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap()
    }

    fn written(&self, s: &Surface, loops: &[Vec<(EdgeId, Sense)>]) -> Vec<LoopRecord> {
        self.0
            .exact_loops(s, loops, &Document::default())
            .unwrap_or_else(|e| panic!("{e}"))
    }
}

/// The points of one use in the order the loop runs them.
fn walk(u: &scx_brep::EdgeUse, n: usize) -> Vec<Point2> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        let UseGeom::Point(p) = &u.geom else {
            panic!("a use is a pcurve or a point");
        };
        return vec![*p; 2];
    };
    let mut out: Vec<Point2> = (0..=n)
        .map(|k| {
            curve.point(interval.min() + (interval.max() - interval.min()) * (k as f64 / n as f64))
        })
        .collect();
    if u.sense == REV {
        out.reverse();
    }
    out
}

/// A loop's closed polyline, and its signed area (shoelace; positive is counter-clockwise).
/// Each use must start where the one before ended, to `1e-9`.
fn polygon(l: &LoopRecord) -> (Vec<Point2>, f64) {
    let uses: Vec<Vec<Point2>> = l.uses.iter().map(|u| walk(u, 64)).collect();
    let mut poly = Vec::new();
    for (k, w) in uses.iter().enumerate() {
        let next = &uses[(k + 1) % uses.len()];
        let (end, start) = (w[w.len() - 1], next[0]);
        assert!(
            (end - start).length() < 1e-9,
            "use {k} ends at {end:?} and the next starts at {start:?}"
        );
        poly.extend_from_slice(&w[..w.len() - 1]);
    }
    let area = 0.5
        * (0..poly.len())
            .map(|i| {
                let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
                p.x * q.y - q.x * p.y
            })
            .sum::<f64>();
    (poly, area)
}

fn width(poly: &[Point2], axis: usize) -> f64 {
    let c = |p: &Point2| if axis == 0 { p.x } else { p.y };
    let hi = poly.iter().map(c).fold(f64::NEG_INFINITY, f64::max);
    let lo = poly.iter().map(c).fold(f64::INFINITY, f64::min);
    hi - lo
}

/// A line edge from `a` to `b` over `[0, 1]`.
fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// A circle about `z` of `frame` through `frame`'s x axis at radius `r`, height `h` up.
fn ring(f: Frame, r: f64, h: f64) -> Curve {
    let o = f.origin() + *f.z() * h;
    Curve::Circle(Circle::new(Frame::new(o, *f.z(), *f.x()).unwrap(), mm(r), FWD).unwrap())
}

/// The loop that goes once round a cylinder and uses its seam twice (`low`, seam, `high`
/// reversed, seam reversed) has its two seam pcurves one period apart, closes, and runs with
/// the face on its left: the loop is a rectangle one period wide and as high as the wall.
#[test]
fn a_seam_used_twice_has_its_two_pcurves_one_period_apart() {
    for f in frames() {
        for (r, h) in [(3.0, 4.0), (0.5, 1.5)] {
            let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
            let period = cyl.domain().u.period().unwrap();
            let (lo, hi) = (
                f.origin() + *f.x() * r,
                f.origin() + *f.x() * r + *f.z() * h,
            );
            let mut e = Edges::new();
            let low = e.edge(ring(f, r, 0.0), span(0.0, TAU));
            let high = e.edge(ring(f, r, h), span(0.0, TAU));
            let seam = e.edge(line(lo, hi), span(0.0, 1.0));
            let l = e.written(
                &cyl,
                &[vec![(low, FWD), (seam, FWD), (high, REV), (seam, REV)]],
            );
            let (poly, area) = polygon(&l[0]);
            assert!(area > 0.0, "the face is on the left: {area}");
            assert!((width(&poly, 0) - period).abs() < 1e-9 * period);
            assert!((width(&poly, 1) - h).abs() < 1e-9 * h);
            assert!((area - period * h).abs() < 1e-6 * period * h, "{area}");
            // The seam's two uses, each as the loop runs it: up at the start, down a period on.
            let up = walk(&l[0].uses[1], 4);
            let down = walk(&l[0].uses[3], 4);
            let du = up[0].x - down[down.len() - 1].x;
            assert!(
                (du.abs() - period).abs() < 1e-9 * period,
                "{du} against {period}"
            );
            assert!((up[0].y - down[down.len() - 1].y).abs() < 1e-9);
        }
    }
}

/// A sphere cut along one meridian: the seam up to the north pole, the pole, the seam back
/// down and the south pole. The two seam pcurves are one period apart, each pole is a segment
/// of one whole turn, and the loop is the whole domain, one period by the whole latitude.
#[test]
fn a_seam_from_pole_to_pole_encloses_the_whole_sphere() {
    for f in frames() {
        let r = 2.0;
        let sphere = Surface::Sphere(Sphere::new(f, mm(r), FWD).unwrap());
        let period = sphere.domain().u.period().unwrap();
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        // The meridian through x, from the south pole to the north: x radial, up along z.
        let meridian =
            Curve::Circle(Circle::new(Frame::new(o, x.cross(z), x).unwrap(), mm(r), FWD).unwrap());
        let mut e = Edges::new();
        let seam = e.edge(meridian, span(-FRAC_PI_2, FRAC_PI_2));
        let north = e.collapsed(o + z * r);
        let south = e.collapsed(o - z * r);
        let l = e.written(
            &sphere,
            &[vec![(seam, FWD), (north, FWD), (seam, REV), (south, FWD)]],
        );
        let (poly, area) = polygon(&l[0]);
        assert!(area > 0.0, "{area}");
        let (up, down) = (walk(&l[0].uses[0], 8), walk(&l[0].uses[2], 8));
        let gap = (up[0].x - down[down.len() - 1].x).abs();
        assert!(
            (gap - period).abs() < 1e-9 * period,
            "{gap} against {period}"
        );
        for p in [1, 3] {
            let s = walk(&l[0].uses[p], 8);
            let turn = (s[s.len() - 1].x - s[0].x).abs();
            assert!((turn - period).abs() < 1e-9 * period, "pole {p}: {turn}");
            assert!((s[s.len() - 1].y - s[0].y).abs() < 1e-12);
        }
        let high = width(&poly, 1);
        assert!(
            (area - period * high).abs() < 1e-6 * period * high,
            "the whole domain: {area} against {}",
            period * high
        );
    }
}

/// A torus cut along both seams, a parallel and a meridian from their one common point, is
/// the whole domain: the loop is one period by one period.
#[test]
fn a_torus_bounded_by_its_seams_spans_both_periods() {
    for f in frames() {
        let (big, small) = (3.0, 0.75);
        let torus = Surface::Torus(Torus::new(f, mm(big), mm(small), FWD).unwrap());
        let (pu, pv) = (
            torus.domain().u.period().unwrap(),
            torus.domain().v.period().unwrap(),
        );
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        // The outer equator, and the tube's circle through the same point.
        let parallel = ring(f, big + small, 0.0);
        let tube = Curve::Circle(
            Circle::new(
                Frame::new(o + x * big, x.cross(z), x).unwrap(),
                mm(small),
                FWD,
            )
            .unwrap(),
        );
        let mut e = Edges::new();
        let a = e.edge(parallel, span(0.0, TAU));
        let b = e.edge(tube, span(0.0, TAU));
        let l = e.written(&torus, &[vec![(a, FWD), (b, FWD), (a, REV), (b, REV)]]);
        let (poly, area) = polygon(&l[0]);
        assert!((width(&poly, 0) - pu).abs() < 1e-9 * pu);
        assert!((width(&poly, 1) - pv).abs() < 1e-9 * pv);
        assert!((area.abs() - pu * pv).abs() < 1e-6 * pu * pv, "{area}");
    }
}

/// A lune between two meridians takes the side the loop's left names: up the meridian at
/// angle `a`, the face lies toward lower angles, and down the one at `b` toward higher. So
/// the lune from `a = 0` up to `b = 3 pi / 2` is the quarter turn `[-pi/2, 0]`, and the same
/// two meridians run the other way round are the three quarters between them.
#[test]
fn a_lune_between_two_poles_takes_the_side_on_the_loops_left() {
    for f in frames() {
        let r = 1.0;
        let sphere = Surface::Sphere(Sphere::new(f, mm(r), FWD).unwrap());
        let period = sphere.domain().u.period().unwrap();
        let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
        let at = |a: f64| x * fmath::cos(a) + y * fmath::sin(a);
        let circle = |a: f64| {
            let rad = at(a);
            Curve::Circle(
                Circle::new(Frame::new(o, rad.cross(z), rad).unwrap(), mm(r), FWD).unwrap(),
            )
        };
        for (up_at, down_at, want) in [
            (0.0, 1.5 * PI, 0.25),
            (1.5 * PI, 0.0, 0.75),
            (0.3, 0.3 + PI, 0.5),
        ] {
            let mut e = Edges::new();
            let up = e.edge(circle(up_at), span(-FRAC_PI_2, FRAC_PI_2));
            let down = e.edge(circle(down_at), span(-FRAC_PI_2, FRAC_PI_2));
            let north = e.collapsed(o + z * r);
            let south = e.collapsed(o - z * r);
            let l = e.written(
                &sphere,
                &[vec![(up, FWD), (north, FWD), (down, REV), (south, FWD)]],
            );
            let (poly, area) = polygon(&l[0]);
            assert!(area > 0.0, "{area}");
            let w = width(&poly, 0) / period;
            assert!(
                (w - want).abs() < 1e-9,
                "from {up_at} up to {down_at}: {w}, wanted {want}"
            );
        }
    }
}

/// The cylinder wall under a tilted section: the loop is the bottom circle, the seam, the
/// section's ellipse `z = h + k x` and the seam back. The face reaches the section's
/// extremes: in `v` the highest point of the ellipse is `h + |k| r`, the lowest `h - |k| r`,
/// and the face's box is the bottom to the highest, the whole turn wide.
#[test]
fn a_face_box_reaches_its_boundary_extremes() {
    use scx_curve::Ellipse;
    for f in frames() {
        for (r, h, k) in [(2.0, 30.0, 1.0), (1.5, 8.0, -0.5), (0.5, 3.0, 2.0)] {
            let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
            let period = cyl.domain().u.period().unwrap();
            let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
            // The ellipse through (r cos t, r sin t, h + k r cos t): semi-major along
            // x + k z, centred at height h.
            let m = (x + z * k).normalized().unwrap();
            let sec = Curve::Ellipse(
                Ellipse::new(
                    Frame::new(o + z * h, m.cross(y), *m).unwrap(),
                    mm(r * (1.0 + k * k).sqrt()),
                    mm(r),
                    FWD,
                )
                .unwrap(),
            );
            let (bottom_at, top_at) = (o + x * r, o + x * r + z * (h + k * r));
            let mut e = Edges::new();
            let low = e.edge(ring(f, r, 0.0), span(0.0, TAU));
            let top = e.edge(sec, span(0.0, TAU));
            let seam = e.edge(line(bottom_at, top_at), span(0.0, 1.0));
            // The wall lies below the section: the section runs against the wall's turn.
            let l = e.written(
                &cyl,
                &[vec![(low, FWD), (seam, FWD), (top, REV), (seam, REV)]],
            );
            let (poly, area) = polygon(&l[0]);
            assert!(area > 0.0, "{area}");
            let hi = poly.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max);
            let lo = poly.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
            let top_hi = h + k.abs() * r;
            assert!((hi - top_hi).abs() < 1e-6 * top_hi, "{hi} against {top_hi}");
            assert!(lo.abs() < 1e-9, "{lo}");
            assert!((width(&poly, 0) - period).abs() < 1e-9 * period);
            // The section's own pcurve runs over the heights the ellipse reaches.
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = &l[0].uses[2].geom
            else {
                panic!("the section's pcurve")
            };
            let vs: Vec<f64> = (0..=720)
                .map(|i| {
                    pc.point(
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 720.0,
                    )
                    .y
                })
                .collect();
            let (vmin, vmax) = (
                vs.iter().copied().fold(f64::INFINITY, f64::min),
                vs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            );
            assert!((vmax - top_hi).abs() < 1e-6 * top_hi, "{vmax}");
            assert!((vmin - (h - k.abs() * r)).abs() < 1e-6 * h, "{vmin}");
        }
    }
}

/// A loop that goes once round a cylinder and a little more, comes back by the top and
/// closes down a ruling, comes back a whole period from where it started: it winds. The
/// writer says so by name (it needs its seam as an edge) and writes nothing.
#[test]
fn a_loop_that_winds_round_a_cylinder_without_its_seam_is_refused_by_name() {
    let f = Frame::WORLD;
    let (r, h) = (3.0, 4.0);
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
    let at = |turns: f64| {
        let a = turns * TAU;
        Point3::new(r * fmath::cos(a), r * fmath::sin(a), 0.0)
    };
    for back in [0.01, 0.1, 0.5] {
        let mut e = Edges::new();
        let bottom = e.edge(ring(f, r, 0.0), span(0.0, (1.0 + back) * TAU));
        let top = e.edge(ring(f, r, h), span(0.0, back * TAU));
        let up = e.edge(
            line(at(back), at(back) + Vec3::new(0.0, 0.0, h)),
            span(0.0, 1.0),
        );
        let down = e.edge(
            line(at(0.0), at(0.0) + Vec3::new(0.0, 0.0, h)),
            span(0.0, 1.0),
        );
        let got = e.0.exact_loops(
            &cyl,
            &[vec![(bottom, FWD), (up, FWD), (top, REV), (down, REV)]],
            &Document::default(),
        );
        assert!(
            matches!(got, Err(scx_brep::PcurveWriteError::Winds { .. })),
            "backed up {back}: {got:?}"
        );
    }
}

/// An edge round a cylinder many times has a pcurve that runs all of them (thirty-three turns
/// are not read as sixteen); a million turns is refused, by name, not read as one.
#[test]
fn an_edge_of_many_turns_has_a_pcurve_of_all_of_them() {
    use scx_num::units::Resolution;
    let f = Frame::WORLD;
    let r = 2.0;
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
    let period = cyl.domain().u.period().unwrap();
    let res = Resolution::new(mm(1e-9)).unwrap();
    let c = ring(f, r, 5.0);
    // The lifting check fails far out, where the circle's own parameter has rounded.
    let far = scx_surface::pcurve_of(&c, &cyl, span(0.0, 1.0e6 * TAU), res);
    assert!(
        matches!(far, Err(scx_surface::PcurveError::Inexact { .. })),
        "{far:?}"
    );
    for turns in [1.0, 16.0, 33.0] {
        let pc = scx_surface::pcurve_of(&c, &cyl, span(0.0, turns * TAU), res)
            .unwrap_or_else(|e| panic!("{turns}: {e:?}"));
        let (a, b) = (pc.point(0.0), pc.point(turns * TAU));
        let run = (b.x - a.x).abs();
        assert!(
            (run - turns * period).abs() < 1e-9 * turns * period,
            "{turns}: {run}"
        );
        assert!((b.y - 5.0).abs() < 1e-12 && (a.y - 5.0).abs() < 1e-12);
    }
}

/// A join asks first whether its curve turns further round the surface than a body's check
/// follows (PF605j): a ring of seven turns on a cylinder does not, one of eight does (its
/// eight samples are a whole period apart), and no curve on a plane does.
#[test]
fn a_curve_of_eight_turns_is_past_what_the_check_follows() {
    use scx_num::units::Resolution;
    let f = Frame::WORLD;
    let r = 2.0;
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
    let res = Resolution::new(mm(1e-5)).unwrap();
    let c = ring(f, r, 5.0);
    for (turns, past) in [(1.0, false), (7.0, false), (8.0, true), (20.0, true)] {
        let got = scx_brep::turns_past_check(&cyl, &c, span(0.0, turns * TAU), res);
        assert_eq!(got, past, "{turns} turns");
    }
    let plane = Surface::Plane(scx_surface::Plane::new(f));
    let flat = ring(f, r, 0.0);
    assert!(!scx_brep::turns_past_check(
        &plane,
        &flat,
        span(0.0, 8.0 * TAU),
        res
    ));
}

/// A hole beside the seam of a cylinder wall lies in the wall's own turn: the inner loop is
/// moved by whole periods to be nearest the outer loop, so every point of it is inside the
/// outer loop's window in `u`, for a seam on either side of the hole and a turn of the whole
/// frame, and it runs clockwise (the face is outside it).
#[test]
fn a_hole_beside_the_seam_lies_in_its_face_turn() {
    for f in frames() {
        let (r, h) = (20.0_f64, 60.0);
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), FWD).unwrap());
        let at = |a: f64, v: f64| {
            f.origin() + (*f.x() * fmath::cos(a) + *f.y() * fmath::sin(a)) * r + *f.z() * v
        };
        for seam_deg in [-10.0_f64, 10.0, 170.0, -170.0] {
            let s = seam_deg.to_radians();
            let (a0, a1) = (15.0_f64.to_radians(), 25.0_f64.to_radians());
            let mut e = Edges::new();
            let bottom = e.edge(ring(f, r, 0.0), span(s, s + TAU));
            let top = e.edge(ring(f, r, h), span(s, s + TAU));
            let seam = e.edge(line(at(s, 0.0), at(s, h)), span(0.0, 1.0));
            let low = e.edge(ring(f, r, 25.0), span(a0, a1));
            let high = e.edge(ring(f, r, 35.0), span(a0, a1));
            let left = e.edge(line(at(a0, 25.0), at(a0, 35.0)), span(0.0, 1.0));
            let right = e.edge(line(at(a1, 25.0), at(a1, 35.0)), span(0.0, 1.0));
            let ls = e.written(
                &cyl,
                &[
                    vec![(bottom, FWD), (seam, FWD), (top, REV), (seam, REV)],
                    vec![(left, FWD), (high, FWD), (right, REV), (low, REV)],
                ],
            );
            let (outer, _) = polygon(&ls[0]);
            let (hole, area) = polygon(&ls[1]);
            assert!(area < 0.0, "the face is outside the hole: {area}");
            let (lo, hi) = (
                outer.iter().map(|p| p.x).fold(f64::INFINITY, f64::min),
                outer.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max),
            );
            for p in &hole {
                assert!(
                    lo - 1e-9 <= p.x && p.x <= hi + 1e-9,
                    "seam {seam_deg}: the hole at u {} outside the face's turn [{lo}, {hi}]",
                    p.x
                );
            }
            // Ten degrees of a turn: in the layout's own (not exactly linear) angle parameter
            // about a thirty-sixth of the period, and as high as the hole is.
            let period = cyl.domain().u.period().unwrap();
            let w = width(&hole, 0) / period;
            assert!(w > 0.02 && w < 0.04, "{w}");
            assert!((width(&hole, 1) - 10.0).abs() < 1e-9);
        }
    }
}
