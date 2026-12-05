// Written for solidcorex. Apache-2.0.
//! The pin's horn-bend sweep (`srf_adv::p6` `only_a_fixed_profile_end_skins_at_the_path_parameter`,
//! area port nurbs): a circle of the bend's radius swept round a quarter arc touches the arc's
//! axis, and the pin skins that piece at the path's parameters so its end stays on the axis.
//! scx's exact sweep builds it as a horn torus, and the circle that keeps clear of the axis as
//! a ring torus; each holds Pappus' volume.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Made, Path, PathFrame, Piece, Shape, SweepFaces, Wall, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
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

/// The quarter bend of radius 10 about z, starting at `(10, 0, 0)` along y.
fn bend() -> (Path, Point3) {
    let start = Point3::new(BEND, 0.0, 0.0);
    let pieces = [Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::checked(Vec3::Z).unwrap(),
        start,
        angle: FRAC_PI_2,
    }];
    (Path::new(&pieces, doc().resolution()).unwrap(), start)
}

const BEND: f64 = 10.0;

fn swept(profile: &Region, at: &Frame) -> Made<SweepFaces> {
    let (path, _) = bend();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    sweep(profile, at, &path, &plain, &mut PlainCx::new().cx(&doc())).unwrap()
}

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(b, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The pin's case: circles of radius 0.75 and 10 (the latter through the bend's centre) round
/// the quarter bend, with the circle's own seam away from the touch (profile x along +x) and
/// at it (along -x, the pin's seam case). Each is a clean solid of volume `pi r^2 R pi / 2`
/// (Pappus); the circle of the bend's radius is split at the touch into two horn-torus walls.
#[test]
fn a_circle_of_the_bend_radius_sweeps_a_horn_torus() {
    let (_, start) = bend();
    for ex in [Vec3::X, Vec3::new(-1.0, 0.0, 0.0)] {
        let at = Frame::new(start, Vec3::Y, ex).unwrap();
        for r in [0.75, BEND] {
            let made = swept(&circle(r), &at);
            let want = PI * r * r * BEND * FRAC_PI_2;
            let got = volume(&made.body);
            assert!((got - want).abs() <= 1e-9 * want, "r {r}: {got} vs {want}");
            checked(&made.body);
            let wall = &made.faces.walls[0][0][0];
            if r == BEND {
                assert!(matches!(wall, Wall::Split { .. }), "{wall:?}");
            } else {
                assert!(matches!(wall, Wall::Face(_)), "{wall:?}");
            }
        }
    }
}

/// The arc-segment variant: a half disc of radius 10 whose arc bulges towards the bend's
/// centre and touches the axis inside itself, closed by its diameter. The arc is split at
/// the touch; the solid's volume is the half disc's area times its centroid's path (Pappus).
#[test]
fn an_arc_touching_the_axis_inside_itself_is_split_there() {
    let (_, start) = bend();
    // profile x along -x: the axis is the line x = 10 of the profile
    let at = Frame::new(start, Vec3::Y, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
    let r = BEND;
    let top = Point2::new(0.0, r);
    let bottom = Point2::new(0.0, -r);
    let half = Region::new(
        vec![
            Segment::Arc {
                centre: Point2::new(0.0, 0.0),
                start: bottom,
                end: top,
                sense: Sense::Forward,
            },
            Segment::line(top, bottom),
        ],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let made = swept(&half, &at);
    let area = 0.5 * PI * r * r;
    let centroid = 4.0 * r / (3.0 * PI);
    let want = area * (BEND - centroid) * FRAC_PI_2;
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    checked(&made.body);
    assert!(
        made.faces.walls[0][0]
            .iter()
            .any(|w| matches!(w, Wall::Split { .. })),
        "{:?}",
        made.faces.walls
    );
}
