// Written for solidcorex. Apache-2.0.
//! Two of the pin's sweep paths (area port local-make, slice 1), judged against closed forms:
//!
//! - **Collinear lines joined** (the pin's `join_collinear_path_lines`, #24492, #24563): a run
//!   of line pieces on one line is swept as that one line, so each profile segment has one
//!   wall along the run and a short piece inside the run is no edge of its own; each piece
//!   given still names its walls (the run's).
//! - **Kept upright along a square path** (the pin's `segments_square_to`, solidcraft#23824):
//!   a profile kept upright about a direction ([`Orientation::Direction`]) along a path of
//!   lines across it and arcs about it is the perpendicular sweep, built exactly; off that
//!   plane it is not, and the laws still refuse a path running along the direction.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{
    LawFault, MakeError, Orientation, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, sweep,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn polyline(points: &[Point3]) -> Vec<Piece> {
    points.windows(2).map(|w| line(w[0], w[1])).collect()
}

/// The square of side `a` about the origin.
fn square(a: f64) -> Region {
    let h = 0.5 * a;
    let p = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let segs = (0..4)
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
        .collect();
    Region::new(segs, vec![], doc().resolution()).unwrap()
}

/// The profile plane at `o` square to `t`, its x axis `x`.
fn plane(o: Point3, t: Vec3, x: Vec3) -> Frame {
    Frame::new(o, t, x).unwrap()
}

fn swept(
    profile: &Region,
    at: &Frame,
    pieces: &[Piece],
    frame: &PathFrame,
) -> Result<(Brep, SweepFaces), MakeError> {
    let path = Path::new(pieces, doc().resolution()).unwrap();
    sweep(profile, at, &path, frame, &mut PlainCx::new().cx(&doc())).map(|m| (m.body, m.faces))
}

/// Volume and area.
fn measure(b: &Brep) -> [f64; 2] {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    [m.volume, m.area]
}

fn assert_near(got: [f64; 2], want: [f64; 2], what: &str) {
    for (g, w) in got.into_iter().zip(want) {
        assert!(
            (g - w).abs() <= 1e-9 * w.abs(),
            "{what}: {got:?} vs {want:?}"
        );
    }
}

/// A tube of the square of side 2 (area 4, perimeter 8) along `length`, open: its walls and
/// two caps.
fn square_tube(length: f64) -> [f64; 2] {
    [4.0 * length, 8.0 * length + 8.0]
}

/// #24492: three lines in a row along z (3, 2 and 5 long) sweep the walls of one 10 long:
/// one face per profile segment and two caps, and each piece names the same walls.
#[test]
fn collinear_lines_sweep_one_wall_each() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 3.0),
        p3(0.0, 0.0, 5.0),
        p3(0.0, 0.0, 10.0),
    ]);
    let at = plane(Point3::ORIGIN, Vec3::Z, Vec3::X);
    let (b, f) = swept(&square(2.0), &at, &pieces, &PLAIN).unwrap();
    assert_eq!(b.faces().len(), 6);
    assert_eq!(b.edges().len(), 12);
    assert_eq!(f.walls.len(), 3);
    assert_eq!(f.walls[0], f.walls[1]);
    assert_eq!(f.walls[1], f.walls[2]);
    assert_near(measure(&b), square_tube(10.0), "three in a row");
}

/// A piece of a run about the resolution long is no edge of its own: the sweep that refused
/// it (`ShortPiece`: its edges along the path not provably longer than the resolution) builds
/// the one straight tube, as the pin does.
#[test]
fn a_short_piece_inside_a_run_of_lines_builds() {
    let z = zone();
    for e in [z * (1.0 + 1e-9), z * (1.0 + 1e-7), 2.0 * z] {
        let pieces = polyline(&[
            Point3::ORIGIN,
            p3(0.0, 0.0, 5.0),
            p3(0.0, 0.0, 5.0 + e),
            p3(0.0, 0.0, 10.0),
        ]);
        let at = plane(Point3::ORIGIN, Vec3::Z, Vec3::X);
        let (b, f) = swept(&square(2.0), &at, &pieces, &PLAIN).unwrap();
        assert_eq!(b.faces().len(), 6, "{e:e}");
        assert_eq!(f.walls.len(), 3, "{e:e}");
        assert_near(measure(&b), square_tube(10.0), &format!("{e:e}"));
    }
}

/// A run of lines before a corner is joined, the corner kept: an L of 4 + 6 up z, then 8
/// along x, is the mitred tube of 10 and 8 (ten faces), the first two pieces naming one set
/// of walls and the third its own.
#[test]
fn a_run_before_a_corner_is_joined_and_the_corner_kept() {
    let pieces = polyline(&[
        Point3::ORIGIN,
        p3(0.0, 0.0, 4.0),
        p3(0.0, 0.0, 10.0),
        p3(8.0, 0.0, 10.0),
    ]);
    let at = plane(Point3::ORIGIN, Vec3::Z, Vec3::X);
    let (b, f) = swept(&square(2.0), &at, &pieces, &PLAIN).unwrap();
    assert_eq!(b.faces().len(), 10);
    assert_eq!(f.walls.len(), 3);
    assert_eq!(f.walls[0], f.walls[1]);
    assert_ne!(f.walls[1], f.walls[2]);
    assert_near(measure(&b), square_tube(18.0), "L");
}

/// The pin's `a_path_s_collinear_lines_join_into_one_line` (#24492): lines 1 and 3 long in a
/// row along z join into the one line 4 long, and the piece after them (here a quarter turn
/// of radius 5, tangent to the line) keeps its own walls: the bent tube of 4 + 2.5π.
#[test]
fn two_lines_in_a_row_join_and_the_arc_after_them_is_kept() {
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 1.0)),
        line(p3(0.0, 0.0, 1.0), p3(0.0, 0.0, 4.0)),
        Piece::Arc {
            centre: p3(5.0, 0.0, 4.0),
            axis: UnitVec3::Y,
            start: p3(0.0, 0.0, 4.0),
            angle: FRAC_PI_2,
        },
    ];
    let at = plane(Point3::ORIGIN, Vec3::Z, Vec3::X);
    let (b, f) = swept(&square(2.0), &at, &pieces, &PLAIN).unwrap();
    assert_eq!(f.walls.len(), 3);
    assert_eq!(f.walls[0], f.walls[1]);
    assert_ne!(f.walls[1], f.walls[2]);
    assert_eq!(b.faces().len(), 10);
    assert_near(measure(&b), square_tube(4.0 + 2.5 * PI), "line then arc");
}

/// Where the pin joins and scx does not (the pin's `a_path_s_lines_that_are_not_one_line_stay_apart`,
/// its last case): a joint 2e-6 off the line through the run's ends is within the pin's
/// tolerance, so the pin joins the two lines, but their directions differ by more than scx's
/// corner rule allows, so scx keeps the corner and mitres it. The tube still builds, its
/// walls each the pieces' own, its volume the square's area times the path's length within
/// the mitre's (the corner turns 2e-6).
#[test]
fn a_joint_off_the_line_is_a_corner_kept_and_mitred() {
    let k = 2e-6;
    let pieces = polyline(&[Point3::ORIGIN, p3(k, 0.0, 1.0), p3(0.0, 0.0, 3.0)]);
    let at = plane(Point3::ORIGIN, Vec3::new(k, 0.0, 1.0), Vec3::X);
    let (b, f) = swept(&square(2.0), &at, &pieces, &PLAIN).unwrap();
    assert_ne!(f.walls[0], f.walls[1]);
    let [v, _] = measure(&b);
    let length = fmath::hypot(k, 1.0) + fmath::hypot(k, 2.0);
    assert!(
        (v - 4.0 * length).abs() <= 1e-9 * v,
        "{v} vs {}",
        4.0 * length
    );
}

/// A line along x 10 long, a quarter turn of radius 5 about +z to head +y, then 6 along y,
/// all in the plane z = 0.
fn flat_bend() -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(10.0, 0.0, 0.0)),
        Piece::Arc {
            centre: p3(10.0, 5.0, 0.0),
            axis: UnitVec3::Z,
            start: p3(10.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
        line(p3(15.0, 5.0, 0.0), p3(15.0, 11.0, 0.0)),
    ]
}

fn upright(along: UnitVec3) -> PathFrame {
    PathFrame::Shaped(Shape {
        orientation: Orientation::Direction {
            along,
            least_sine: 1e-3,
        },
        ..Shape::PLAIN
    })
}

/// solidcraft#23824: kept upright about z along a flat path of lines and an arc about z, a
/// square centred on the path sweeps the perpendicular tube: the same faces, and the area times
/// the path's length (its centroid on the path, Pappus on the arc). Upright about -z alike.
#[test]
fn kept_upright_along_a_flat_path_is_the_perpendicular_sweep() {
    let length = 16.0 + 2.5 * PI;
    let at = plane(Point3::ORIGIN, Vec3::X, Vec3::Y);
    let (plain, _) = swept(&square(2.0), &at, &flat_bend(), &PLAIN).unwrap();
    for up in [UnitVec3::Z, -UnitVec3::Z] {
        let (b, f) = swept(&square(2.0), &at, &flat_bend(), &upright(up)).unwrap();
        assert_eq!(b.faces().len(), plain.faces().len());
        assert_eq!(f.walls.len(), 3);
        assert_near(measure(&b), square_tube(length), "upright");
    }
}

/// Off the plane square to the direction the upright frame is not the perpendicular one: an
/// arc standing in the plane y = 0, from its top (heading -x) an eighth of a turn down, kept
/// upright about z still answers that its walls need the procedural kind; a quarter turn
/// down, where it runs along z, the laws refuse it by name.
#[test]
fn kept_upright_off_a_square_path_is_not_the_perpendicular_sweep() {
    let arch = |angle: f64| {
        [Piece::Arc {
            centre: Point3::ORIGIN,
            axis: -UnitVec3::Y,
            start: p3(0.0, 0.0, 5.0),
            angle,
        }]
    };
    let at = plane(p3(0.0, 0.0, 5.0), -Vec3::X, Vec3::Y);
    let e = swept(
        &square(1.0),
        &at,
        &arch(0.25 * FRAC_PI_2),
        &upright(UnitVec3::Z),
    )
    .unwrap_err();
    assert_eq!(e.name(), "needs_kind", "{e:?}");
    let e = swept(&square(1.0), &at, &arch(FRAC_PI_2), &upright(UnitVec3::Z)).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::AlongDirection { .. }))
        ),
        "{e:?}"
    );
}

/// A least sine out of range is refused whatever the path, square to the direction or not.
#[test]
fn an_upright_least_sine_out_of_range_is_refused_on_a_square_path() {
    let at = plane(Point3::ORIGIN, Vec3::X, Vec3::Y);
    for least_sine in [-0.1, 1.0, f64::NAN] {
        let frame = PathFrame::Shaped(Shape {
            orientation: Orientation::Direction {
                along: UnitVec3::Z,
                least_sine,
            },
            ..Shape::PLAIN
        });
        let e = swept(&square(2.0), &at, &flat_bend(), &frame).unwrap_err();
        assert!(
            matches!(e, MakeError::Refused(Refusal::Law(LawFault::LeastSine(_)))),
            "{least_sine}: {e:?}"
        );
    }
}
