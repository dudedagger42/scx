// Written for solidcorex. Apache-2.0.
//! `sweep_point_path` (`PT41c`) judged against closed forms: a tube's volume is its section's
//! area times the path's length (Pappus, the centroid on the path), a frustum's, a translated
//! prism's (area times the rise along the plane's normal), and where a planar path's
//! rotation-minimising frame carries the profile (a quarter circle turns it a quarter turn).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, PathFrame, Rail, RailFit, Rails, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    Caused, PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, sweep_point_path,
};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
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

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn square(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect()
}

/// The plane at `at` square to `t`.
fn plane(at: Point3, t: Vec3) -> Frame {
    let hint = if t.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, t, hint).unwrap()
}

fn segs(spans: Vec<SpaceBezier>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(
            spans.into_iter().map(PathSeg::Bezier).collect(),
        )],
    }
}

fn sweep(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    shape: Shape,
) -> Result<(Brep, Option<Basis>, usize), PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Shaped(shape),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces.basis, m.faces.stations))
    })
}

const SAMPLED: Option<Basis> = Some(Basis::Sampled {
    owed: Owed::PathSkin,
});

/// A path's length by a fine polyline through its own points (not its quadrature).
fn polyline_length(path: &PointPath) -> f64 {
    path.segs()
        .unwrap()
        .iter()
        .map(|s| match s {
            PathSeg::Bezier(b) => {
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let a = b.point(f64::from(i) / f64::from(n)).unwrap();
                        let c = b.point(f64::from(i + 1) / f64::from(n)).unwrap();
                        a.distance(c)
                    })
                    .sum::<f64>()
            }
            other => other.length().unwrap(),
        })
        .sum()
}

#[test]
fn a_straight_span_is_a_cylinder() {
    // Collinear controls spaced unevenly: the span is the segment of length 10.
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 7.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let (b, basis, stations) = sweep(
        &circle(2.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    assert_eq!(stations, 17, "the least count, 16 spans");
    near(volume(&b), PI * 4.0 * 10.0, 1e-9, "cylinder");
}

#[test]
fn a_quarter_circle_span_carries_the_profile_a_quarter_turn() {
    // The rational quadratic quarter circle of radius 20 about (20, 0, 0) in the xz plane,
    // from the origin along +z to (20, 0, 20) along +x.
    let r = 20.0;
    let path = segs(vec![
        SpaceBezier::weighted(&[
            (p3(0.0, 0.0, 0.0), 1.0),
            (p3(0.0, 0.0, r), FRAC_1_SQRT_2),
            (p3(r, 0.0, r), 1.0),
        ])
        .unwrap(),
    ]);
    let region = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, stations) = sweep(&region, &Frame::WORLD, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    assert_eq!(stations, 91, "a station a degree");
    // Pappus: the square's centroid runs the quarter circle.
    near(
        volume(&b),
        4.0 * r * PI / 2.0,
        1e-4,
        "quarter torus of a square",
    );
    // The plane's x axis (world X) is turned onto -Z, y stays Y: the end square's corners.
    for (dy, dz) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
        let want = p3(r, dy, r + dz);
        let got = b
            .vertices()
            .map(scx_brep::Vertex::point)
            .map(|p| p.distance(want))
            .fold(f64::INFINITY, f64::min);
        assert!(got < 1e-6, "end corner {want:?} off by {got}");
    }
}

#[test]
fn a_drawn_spline_is_swept_with_its_length() {
    // A 3-D Catmull-Rom spline through five points, a circle of radius 1 on it: a tube, its
    // volume the area times the length.
    let fit = vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 2.0, 3.0),
        p3(20.0, -1.0, 8.0),
        p3(30.0, 4.0, 10.0),
        p3(40.0, 0.0, 15.0),
    ];
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    };
    let first = path.segs().unwrap()[0];
    let (_, t0) = first.along(0.0).unwrap();
    let (b, basis, _) = sweep(
        &circle(1.0),
        &plane(Point3::ORIGIN, t0),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), PI * polyline_length(&path), 1e-3, "tube");
}

#[test]
fn a_hollow_profile_and_an_end_scale() {
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 3.0),
            p3(0.0, 0.0, 6.0),
            p3(0.0, 0.0, 9.0),
        ])
        .unwrap(),
    ]);
    let o = Point2::new(0.0, 0.0);
    let ring = Region::new(
        vec![Segment::circle(o, 3.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 1.0, Sense::Reversed)]],
        doc().resolution(),
    )
    .unwrap();
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    let (b, _, _) = sweep(&ring, &flat, &path, Shape::PLAIN).unwrap();
    near(volume(&b), PI * (9.0 - 1.0) * 9.0, 1e-9, "tube with a bore");
    // End scale 2 on a circle of 1: the frustum of radii 1 and 2, height 9.
    let shape = Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    };
    let (b, _, _) = sweep(&circle(1.0), &flat, &path, shape).unwrap();
    near(
        volume(&b),
        PI * 9.0 * (1.0 + 2.0 + 4.0) / 3.0,
        1e-6,
        "frustum",
    );
}

#[test]
fn a_parallel_profile_is_translated() {
    // A square kept flat while its corner follows a rising span: the sheared prism's volume is
    // its area times the rise.
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(3.0, 0.0, 4.0),
            p3(6.0, 5.0, 6.0),
            p3(2.0, 9.0, 12.0),
        ])
        .unwrap(),
    ]);
    let region = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let shape = Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    };
    let (b, basis, _) = sweep(&region, &Frame::WORLD, &path, shape).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), 4.0 * 12.0, 1e-6, "translated square");
}

#[test]
fn lines_and_arcs_are_the_exact_sweep() {
    let path = PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 5.0)]);
    let (b, basis, stations) = sweep(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!((basis, stations), (None, 0));
    near(volume(&b), PI * 5.0, 1e-9, "cylinder");
}

#[test]
fn what_a_free_form_path_refuses_is_named() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 3.0),
        p3(2.0, 0.0, 6.0),
        p3(4.0, 0.0, 9.0),
    ])
    .unwrap();
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    // A run between two corners shorter than the mitres at its ends take: up, a short span
    // across, down again.
    let across = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.1, 0.0, 10.0),
        p3(0.2, 0.0, 10.0),
        p3(0.3, 0.0, 10.0),
    ])
    .unwrap();
    let hairpin = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 10.0)]),
            PathPiece::Segs(vec![PathSeg::Bezier(across)]),
            PathPiece::Polyline(vec![p3(0.3, 0.0, 10.0), p3(0.3, 0.0, 0.0)]),
        ],
    };
    let e = sweep(&circle(0.5), &flat, &hairpin, Shape::PLAIN).unwrap_err();
    assert_eq!(e.name(), "mitres_meet", "{e:?}");
    // The plane not square to the start.
    let e = sweep(
        &circle(0.5),
        &plane(Point3::ORIGIN, Vec3::X),
        &segs(vec![span]),
        Shape::PLAIN,
    )
    .unwrap_err();
    assert_eq!(e.name(), "placement", "{e:?}");
    // Rails along a path with a corner.
    let corner = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(4.0, 0.0, 9.0), p3(4.0, 5.0, 9.0)]),
        ],
    };
    let rail = Rail::Line {
        from: p3(1.0, 0.0, 0.0),
        to: p3(1.0, 0.0, 9.0),
    };
    let e = railed(
        &circle(0.5),
        &flat,
        &corner,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap_err();
    assert_eq!(e.name(), "rails_at_corner", "{e:?}");
}

fn railed(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    rails: &Rails,
    fit: RailFit,
) -> Result<(Brep, Option<Basis>, usize), PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Railed {
                rails: rails.clone(),
                fit,
            },
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces.basis, m.faces.stations))
    })
}

/// The pin's `sweep_controlled` with guide rails (`controlled_stations`): along a straight
/// path, a rail from the profile's rim at radius 1 out to radius 2 sizes each section by its
/// distance from the path. Sized evenly it is the frustum `pi h (r^2 + r R + R^2) / 3`;
/// stretched only across, each section an ellipse of area `pi r^2 k`, `k` running from 1 to
/// 2, so `pi r^2 h 3 / 2`. Two rails, the first along the rim and the second out to the
/// far side's 1.5 times the diameter, give the frustum to radius 1.5 (equal sections in
/// parallel planes, Cavalieri). The same along a free-form span lying on the line.
#[test]
fn rails_size_the_profile_along_a_straight_path() {
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    let line = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0),
        ])],
    };
    let span = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 3.0),
            p3(0.0, 0.0, 6.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let out = Rail::Line {
        from: p3(1.0, 0.0, 0.0),
        to: p3(2.0, 0.0, 10.0),
    };
    for path in [&line, &span] {
        let (b, basis, _) = railed(
            &circle(1.0),
            &flat,
            path,
            &Rails::One(out.clone()),
            RailFit::Scale,
        )
        .unwrap();
        assert_eq!(basis, SAMPLED);
        solid(&b);
        near(volume(&b), PI * 10.0 * 7.0 / 3.0, 1e-6, "frustum");
        let (b, ..) = railed(
            &circle(1.0),
            &flat,
            path,
            &Rails::One(out.clone()),
            RailFit::Stretch,
        )
        .unwrap();
        solid(&b);
        near(volume(&b), PI * 15.0, 1e-6, "stretched");
    }
    // A ring stretched: the hole's ellipse cap in two halves.
    let ring = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward)],
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            1.0,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let wide = Rail::Line {
        from: p3(2.0, 0.0, 0.0),
        to: p3(4.0, 0.0, 10.0),
    };
    let (b, ..) = railed(&ring, &flat, &line, &Rails::One(wide), RailFit::Stretch).unwrap();
    solid(&b);
    near(volume(&b), PI * 3.0 * 15.0, 1e-6, "stretched ring");
    let two = Rails::Two(
        Rail::Line {
            from: p3(-1.0, 0.0, 0.0),
            to: p3(-1.0, 0.0, 10.0),
        },
        Rail::Line {
            from: p3(1.0, 0.0, 0.0),
            to: p3(2.0, 0.0, 10.0),
        },
    );
    let (b, ..) = railed(&circle(1.0), &flat, &span, &two, RailFit::Scale).unwrap();
    solid(&b);
    near(
        volume(&b),
        PI * 10.0 * (1.0 + 1.5 + 2.25) / 3.0,
        1e-6,
        "two rails",
    );
}

/// A rail concentric with an arc path, through the profile's rim: the profile is carried
/// round unsized and turned with the path, a quarter torus of volume `pi r^2 R pi / 2`
/// (Pappus).
#[test]
fn a_concentric_rail_carries_the_profile_round_an_arc() {
    let s = FRAC_1_SQRT_2;
    let arc = arc_through(
        p3(0.0, 0.0, 0.0),
        p3(10.0 - 10.0 * s, 0.0, 10.0 * s),
        p3(10.0, 0.0, 10.0),
    );
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![arc])],
    };
    let rail = Rail::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: scx_num::vector3d::UnitVec3::Y,
        start: p3(-1.0, 0.0, 0.0),
        angle: PI / 2.0,
    };
    let (b, basis, _) = railed(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&b);
    near(volume(&b), PI * 10.0 * PI / 2.0, 1e-6, "quarter torus");
    // Round a whole circle, closed, the rail a whole circle too: it meets the start's plane at
    // both its ends, which the crossing reads as twice (the pin's walks each rail on from its
    // last crossing and builds it; a gap left open).
    let ring = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            arc_through(p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 10.0), p3(20.0, 0.0, 0.0)),
            arc_through(p3(20.0, 0.0, 0.0), p3(10.0, 0.0, -10.0), p3(0.0, 0.0, 0.0)),
        ])],
    };
    let whole = Rail::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: scx_num::vector3d::UnitVec3::Y,
        start: p3(-1.0, 0.0, 0.0),
        angle: 2.0 * PI,
    };
    let e = railed(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &ring,
        &Rails::One(whole),
        RailFit::Scale,
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(scx_make::MakeError::Refused(scx_make::Refusal::Law(
                scx_make::LawFault::Rail {
                    fault: scx_make::RailFault::Twice,
                    ..
                }
            )))
        ),
        "{e:?}"
    );
}

/// A closed drawn spline (its last fit point its first) and the profile square to it there.
fn ring(fit: Vec<Point3>) -> (PointPath, Frame) {
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    };
    let (_, t0) = path.segs().unwrap()[0].along(0.0).unwrap();
    (path, plane(Point3::ORIGIN, t0))
}

/// The pin's `curve_swept` round a closed path (#2192's stitch): the walls close on each other
/// and there are no caps. A planar loop carries any profile back onto itself, so a circle's and
/// a square's tubes are their areas times the loop's length (Pappus).
#[test]
fn a_closed_planar_spline_closes_on_itself() {
    let (path, start) = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let length = polyline_length(&path);
    let (b, basis, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), PI * 0.25 * length, 1e-3, "round tube");
    let square = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (b, _, _) = sweep(&square, &start, &path, Shape::PLAIN).unwrap();
    near(volume(&b), length, 1e-3, "square tube");
    assert_eq!(b.faces().count(), 4, "four walls, no caps");
}

/// Round a loop that does not lie in a plane, and has no mirror, the frame comes back turned
/// about the path (here a 1 mm square 0.39 mm off itself). The pin spreads that turn evenly
/// over the loop (#18117), so every profile closes: the tubes are still their areas times the
/// loop's length. A twist law that leaves the profile turned is refused.
#[test]
fn a_closed_space_spline_spreads_its_turn() {
    let (path, start) = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 8.0),
        p3(12.0, 10.0, 0.0),
        p3(0.0, 12.0, 8.0),
        p3(-4.0, 5.0, 3.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let length = polyline_length(&path);
    let square = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, _) = sweep(&square, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), length, 1e-3, "square tube");
    let (b, _, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    near(volume(&b), PI * 0.25 * length, 1e-3, "round tube");
    // A ring: the bore's tube taken from the outer one's.
    let ring = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 0.5, Sense::Forward)],
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            0.25,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let (b, _, _) = sweep(&ring, &start, &path, Shape::PLAIN).unwrap();
    near(
        volume(&b),
        PI * (0.25 - 0.0625) * length,
        1e-3,
        "bored tube",
    );
    let twisted = Shape {
        twist: 0.3,
        ..Shape::PLAIN
    };
    let e = sweep(&square, &start, &path, twisted).unwrap_err();
    assert_eq!(e.name(), "closed_turned", "{e:?}");
}

/// The circle arc from `a` through `m` to `b`.
fn arc_through(a: Point3, m: Point3, b: Point3) -> PathSeg {
    let (u, v) = (a - m, b - m);
    let n = u.cross(v);
    // the circumcentre of the triangle a, m, b
    let c = m + (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) * (0.5 / n.dot(n));
    let (ra, rm, rb) = (a - c, m - c, b - c);
    let axis = ra.cross(rm);
    let unit = axis * (1.0 / axis.dot(axis).sqrt());
    let mut angle = fmath::atan2(ra.cross(rb).dot(unit), ra.dot(rb));
    if angle <= 0.0 {
        angle += 2.0 * PI;
    }
    PathSeg::Arc {
        a,
        centre: c,
        axis,
        angle,
    }
}

/// The pin's #23576 `a_circle_along_tangent_3d_arcs_with_tiny_rounded_bridge_does_not_double_back`
/// (`general_path_sweep.rs`): a pipe of radius 3 along tangent 3D arcs of bend radius 50 in
/// tilted planes, with a straight bridge 0.0009 long whose endpoints, rounded to 6 decimals,
/// tilt its chord by about 7e-4 radians off its neighbours' tangents. The pin's answer is a
/// valid closed solid of volume `pi r^2 L` (to 1e-3; here to 1e-6). scx sweeps the bridge
/// along the arriving arc's tangent and reads the rounded joints smooth for the profile
/// (`scx_make::sweep_path`), so the walls are exact: a clean solid.
#[test]
fn a_circle_along_tangent_3d_arcs_with_a_tiny_rounded_bridge_is_a_tube() {
    let round6 = |v: Point3| {
        p3(
            (v.x * 1e6).round() / 1e6,
            (v.y * 1e6).round() / 1e6,
            (v.z * 1e6).round() / 1e6,
        )
    };
    let (bend_r, pipe_r) = (50.0_f64, 3.0_f64);
    let (ang1, ang2, ang3) = (53f64.to_radians(), 60f64.to_radians(), 45f64.to_radians());
    let (lead, bridge_len) = (20.0_f64, 0.0009_f64);
    let p0 = Point3::ORIGIN;
    let p1_start = p3(lead, 0.0, 0.0);
    let c1 = p3(lead, bend_r, 0.0);
    let on1 = |a: f64| c1 + Vec3::new(bend_r * fmath::sin(a), -bend_r * fmath::cos(a), 0.0);
    let (p1_mid, p1_end) = (on1(ang1 * 0.5), on1(ang1));
    let t1 = Vec3::new(fmath::cos(ang1), fmath::sin(ang1), 0.0);
    let p2_start = p1_end + t1 * bridge_len;
    let n2 = Vec3::Z;
    let on2 =
        |a: f64| p2_start + t1 * (bend_r * fmath::sin(a)) + n2 * (bend_r * (1.0 - fmath::cos(a)));
    let (p2_mid, p2_end) = (on2(ang2 * 0.5), on2(ang2));
    let t2 = t1 * fmath::cos(ang2) + n2 * fmath::sin(ang2);
    let n3 = Vec3::new(-fmath::sin(ang1), fmath::cos(ang1), 0.0);
    let on3 =
        |a: f64| p2_end + t2 * (bend_r * fmath::sin(a)) + n3 * (bend_r * (1.0 - fmath::cos(a)));
    let (p3_mid, p3_end) = (on3(ang3 * 0.5), on3(ang3));
    let t3 = t2 * fmath::cos(ang3) + n3 * fmath::sin(ang3);
    let p_out = p3_end + t3 * lead;
    let (a1, m1, b1) = (round6(p1_start), round6(p1_mid), round6(p1_end));
    let (a2, m2, b2) = (round6(p2_start), round6(p2_mid), round6(p2_end));
    let (m3, b3) = (round6(p3_mid), round6(p3_end));
    let line = |a: Point3, b: Point3| PathSeg::Line { a, b };
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            line(p0, a1),
            arc_through(a1, m1, b1),
            line(b1, a2),
            arc_through(a2, m2, b2),
            arc_through(b2, m3, b3),
            line(b3, round6(p_out)),
        ])],
    };
    let length = 2.0 * lead + bridge_len + bend_r * (ang1 + ang2 + ang3);
    let got = sweep(&circle(pipe_r), &plane(p0, Vec3::X), &path, Shape::PLAIN);
    let (body, basis, _) = got.unwrap();
    assert_eq!(basis, None, "lines and arcs: the exact sweep");
    near(volume(&body), PI * pipe_r * pipe_r * length, 1e-6, "volume");
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(&body, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The body is one valid solid.
fn solid(body: &Brep) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(body, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// A free-form span, then a line at a right angle to it: two runs meeting on a mitre. A
/// profile whose centroid is on the path sweeps `area * length` through a mitre (what the
/// outer side gains the inner side loses), so the volumes are those of the straightened path.
#[test]
fn a_corner_between_free_form_runs_is_mitred() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 3.0),
        p3(2.0, 0.0, 6.0),
        p3(4.0, 0.0, 9.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(4.0, 0.0, 9.0), p3(4.0, 5.0, 9.0)]),
        ],
    };
    let l = polyline_length(&path);
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let (body, basis, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), PI * 0.25 * l, 1e-6, "circle");
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), l, 1e-6, "square");
    // A hollow profile: the hole's tube stitched to the caps as the outer one's.
    let hollow = Region::new(
        square(0.5),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            0.25,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let (body, _, _) = sweep(&hollow, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), (1.0 - PI * 0.0625) * l, 1e-3, "hollow");
}

/// A closed loop in a plane with a free-form side and corners: a 10 by 10 square started
/// halfway along a side, its last side a straight span. Each corner is a mitre; the loop
/// closes on its smooth start.
#[test]
fn a_closed_path_with_corners_mitres_each() {
    let side = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(3.0, 0.0, 0.0),
        p3(5.0, 0.0, 0.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![
                p3(5.0, 0.0, 0.0),
                p3(10.0, 0.0, 0.0),
                p3(10.0, 0.0, 10.0),
                p3(0.0, 0.0, 10.0),
                p3(0.0, 0.0, 0.0),
            ]),
            PathPiece::Segs(vec![PathSeg::Bezier(side)]),
        ],
    };
    let start = plane(p3(5.0, 0.0, 0.0), Vec3::X);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), 40.0, 1e-6, "square");
    let (body, _, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), PI * 0.25 * 40.0, 1e-3, "circle");
}

/// An end scale through a corner: the open ends capped at their own scales.
#[test]
fn a_corner_with_an_end_scale_caps_each_end_at_its_scale() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 2.0),
        p3(0.0, 0.0, 3.0),
        p3(0.0, 0.0, 5.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(0.0, 0.0, 5.0), p3(5.0, 0.0, 5.0)]),
        ],
    };
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let grown = Shape {
        end_scale: 1.5,
        ..Shape::PLAIN
    };
    let (body, _, _) = sweep(&sq, &start, &path, grown).unwrap();
    solid(&body);
    // the area grows as (1 + u / 2)^2 over the length 10
    let want = 10.0 * (1.5 * 1.5 * 1.5 - 1.0) / (3.0 * 0.5);
    near(volume(&body), want, 1e-2, "scaled");
}

/// A closed path that closes on a corner: up a line, then a span over and back to its start,
/// arriving square to the line. The closing mitre is the first run's start and the last's
/// end.
#[test]
fn a_closed_path_closing_on_a_corner_mitres_there() {
    let back = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.0, 0.0, 20.0),
        p3(12.0, 0.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ])
    .unwrap();
    let looped = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 10.0)]),
            PathPiece::Segs(vec![PathSeg::Bezier(back)]),
        ],
    };
    let l = polyline_length(&looped);
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let (body, basis, _) = sweep(&circle(0.5), &start, &looped, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), PI * 0.25 * l, 1e-6, "circle");
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &looped, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), l, 1e-6, "square");
    // A twist law does not come back onto the start across the closing mitre.
    let twisted = Shape {
        twist: 0.3,
        ..Shape::PLAIN
    };
    let e = sweep(&sq, &start, &looped, twisted).unwrap_err();
    assert_eq!(e.name(), "closed_turned", "{e:?}");
    // A square loop started at a corner, its last side a straight span.
    let side = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.0, 0.0, 7.0),
        p3(0.0, 0.0, 3.0),
        p3(0.0, 0.0, 0.0),
    ])
    .unwrap();
    let square_loop = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![
                p3(0.0, 0.0, 0.0),
                p3(10.0, 0.0, 0.0),
                p3(10.0, 0.0, 10.0),
                p3(0.0, 0.0, 10.0),
            ]),
            PathPiece::Segs(vec![PathSeg::Bezier(side)]),
        ],
    };
    let at_corner = plane(Point3::ORIGIN, Vec3::X);
    let (body, _, _) = sweep(&sq, &at_corner, &square_loop, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), 40.0, 1e-6, "square loop");
}

/// The issue's path (#1450): 10 along x, then a quarter circle of radius 10 about
/// (10, 10, 0) turning to +y, ending at (20, 10, 0); its length is 10 + 5 pi.
fn line_then_quarter() -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(vec![
            PathSeg::Line {
                a: Point3::ORIGIN,
                b: p3(10.0, 0.0, 0.0),
            },
            PathSeg::Arc {
                a: p3(10.0, 0.0, 0.0),
                centre: p3(10.0, 10.0, 0.0),
                axis: Vec3::Z,
                angle: PI / 2.0,
            },
        ])],
    }
}

/// A disc of radius 1 centred on the path's start (the origin), drawn in a plane square to
/// +x whose own origin is `origin`, off the path: the sketch profile of #1450.
fn disc_off_origin(origin: Point3) -> (Region, Frame) {
    let plane = Frame::new(origin, Vec3::X, Vec3::Y).unwrap();
    let d = Point3::ORIGIN - plane.origin();
    let centre = Point2::new(d.dot(plane.x().as_vec()), d.dot(plane.y().as_vec()));
    let region = Region::new(
        vec![Segment::circle(centre, 1.0, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    (region, plane)
}

fn swept(region: &Region, plane: &Frame, path: &PointPath) -> (Brep, PathSwept) {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces))
        .unwrap()
    })
}

fn close_to(got: Point3, want: Point3, tol: f64, what: &str) {
    assert!(
        got.distance(want) <= tol,
        "{what}: got {got:?}, want {want:?}"
    );
}

/// A profile whose plane holds the path's start but whose plane origin lies elsewhere keeps
/// its place (the pin's `profile_at_path_start`, #1450): the tube is centred on the path,
/// pi (10 + 5 pi) by Pappus, exact along lines and arcs. The placements carry the profile
/// as given: none at the start, a quarter turn about the arc's axis onto (20, 10, 0) at
/// the end, half way along the path's length on the arc.
#[test]
fn a_profile_off_its_plane_origin_keeps_its_place() {
    let (region, plane) = disc_off_origin(p3(0.0, 3.0, 0.0));
    let (b, s) = swept(&region, &plane, &line_then_quarter());
    assert_eq!((s.basis, s.stations), (None, 0));
    let tube = PI * (10.0 + 5.0 * PI);
    near(volume(&b), tube, 1e-9, "tube round the path");
    let [first, middle, last] = s.placed;
    for q in [Point3::ORIGIN, p3(0.0, 1.0, 0.0), p3(0.0, 3.0, 2.0)] {
        close_to(first.place(q), q, 1e-12, "start");
    }
    close_to(last.place(Point3::ORIGIN), p3(20.0, 10.0, 0.0), 1e-9, "end");
    close_to(
        last.place(p3(0.0, 1.0, 0.0)),
        p3(19.0, 10.0, 0.0),
        1e-9,
        "end rim",
    );
    close_to(
        last.place(p3(0.0, 0.0, 1.0)),
        p3(20.0, 10.0, 1.0),
        1e-9,
        "end up",
    );
    assert!((s.middle - 0.5).abs() < 1e-15);
    // half of 10 + 5 pi is 5 + 2.5 pi: 2.5 pi - 5 along the arc of radius 10
    let (sin, cos) = fmath::sin_cos((2.5 * PI - 5.0) / 10.0);
    let mid = p3(10.0 + 10.0 * sin, 10.0 - 10.0 * cos, 0.0);
    close_to(middle.place(Point3::ORIGIN), mid, 1e-9, "middle");
}

/// The same along a free-form span: a straight cubic of length 10 along x, the disc off its
/// plane's origin swept centred on it (pi 10, the loft's fit), its last placement the path's
/// end.
#[test]
fn a_free_form_sweep_reports_its_placements() {
    let (region, plane) = disc_off_origin(p3(0.0, -2.0, 1.0));
    let span = SpaceBezier::cubic([
        Point3::ORIGIN,
        p3(10.0 / 3.0, 0.0, 0.0),
        p3(20.0 / 3.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
    ])
    .unwrap();
    let (b, s) = swept(&region, &plane, &segs(vec![span]));
    assert_eq!(s.basis, SAMPLED);
    near(volume(&b), PI * 10.0, 1e-6, "cylinder");
    let [first, middle, last] = s.placed;
    close_to(
        first.place(p3(0.0, 1.0, 0.0)),
        p3(0.0, 1.0, 0.0),
        1e-12,
        "start",
    );
    close_to(
        last.place(p3(0.0, 1.0, 0.0)),
        p3(10.0, 1.0, 0.0),
        1e-9,
        "end",
    );
    close_to(
        middle.place(Point3::ORIGIN),
        p3(10.0 * s.middle, 0.0, 0.0),
        1e-9,
        "middle",
    );
    assert!((s.middle - 0.5).abs() <= 0.5 / 16.0, "middle {}", s.middle);
}

/// A path that starts off the profile's plane is still refused: the pin would carry the
/// profile rigidly from where it lies; here it must lie on the path's start.
#[test]
fn a_path_starting_off_the_profile_plane_is_refused() {
    let (region, plane) = disc_off_origin(p3(1.0, 3.0, 0.0));
    let e = run(|cx| {
        sweep_point_path(
            &region,
            &plane,
            &line_then_quarter(),
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .unwrap_err()
    });
    assert_eq!(e.name(), "placement", "{e:?}");
}
