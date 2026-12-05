// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-ops/tests/sweep.rs`
// (`a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`) and the refusals of
// `solidcore-ops/src/sweep.rs` (`leave_refused`).
// Upstream record: none (not in SMLib).
// Changes: the mild loft is held to the structure check, not the full one, which finds the
// crease the pin's turned field leaves at a circle's knots (`bug:loft-leave-creases-circles`,
// PF980). The volumes and areas against the pin, the default leave against the free loft, both
// sides of every refusal and the plain-only refusals are new.
//! End angles and strengths of lofts (`PF123`, [`LoftEnd::Leave`]): a default leave is the free
//! loft, the others match the pin's bodies, and every refusal has both sides.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Line};
use scx_make::loft::{
    Guides, LEAVE_MOST_ANGLE, LEAVE_STRENGTH_BELOW, Leave, Loft, LoftEnd, LoftError, LoftFaces,
    LoftRefusal, LoftSheet, RailNode, Section, Spiral, Wire, WireAt, loft, loft_guided, loft_rails,
    loft_sheet, loft_spirals, loft_to_point,
};
use scx_make::{Made, MakeError, PatchSide, RailFit};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn circle(z: f64, r: f64) -> Section {
    let c = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
    Section::new(level(z), vec![c])
}

/// The rectangle of half-sides `a` and `b` about `(d, 0)` in z = `z`, counter-clockwise from
/// its corner `(d - a, -b)`.
fn rect(z: f64, a: f64, b: f64, d: f64) -> Section {
    let p = [(d - a, -b), (d + a, -b), (d + a, b), (d - a, b)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    Section::new(level(z), sides)
}

/// A loft against the pin's: what, the sections, the leaves, the volume and the area.
type Case = (&'static str, Vec<Section>, [Leave; 2], f64, f64);

fn leave(degrees: f64, strength: f64) -> Leave {
    Leave {
        angle: degrees.to_radians(),
        strength,
    }
}

fn leaving(sections: &[Section], ends: [Leave; 2]) -> Result<Made<LoftFaces>, MakeError> {
    let how = Loft::new().with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
    loft(sections, &how, &mut PlainCx::new().cx(&Document::default()))
}

fn free(sections: &[Section]) -> Brep {
    loft(
        sections,
        &Loft::new(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn refusal<T: core::fmt::Debug>(r: Result<T, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(why))) => why,
        other => panic!("not a refusal: {other:?}"),
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn ar(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    area(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn assert_near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// A leave of angle 0 and strength 1 at both ends is the free loft, bit for bit: through two
/// circles (the frustum of radii 5 and 3 over 10, `π h (R² + R r + r²) / 3`), two squares and
/// three squares.
#[test]
fn a_default_leave_is_the_free_loft() {
    let frustum = [circle(0.0, 5.0), circle(10.0, 3.0)];
    let squares = [rect(0.0, 5.0, 5.0, 0.0), rect(10.0, 3.0, 3.0, 0.0)];
    let three = [
        rect(0.0, 5.0, 5.0, 0.0),
        rect(2.0, 4.0, 4.0, 0.0),
        rect(10.0, 5.0, 5.0, 0.0),
    ];
    for sections in [&frustum[..], &squares[..], &three[..]] {
        let left = leaving(sections, [Leave::default(); 2]).unwrap().body;
        let was = free(sections);
        assert_eq!(vol(&left), vol(&was));
        assert_eq!(ar(&left), ar(&was));
    }
    let left = leaving(&frustum, [Leave::default(); 2]).unwrap().body;
    assert_near(vol(&left), PI * 10.0 * 49.0 / 3.0, "frustum");
}

/// The pin's volumes and areas on the same sections and leaves (its sections matched, then
/// `loft_leaving`), circles among them: a square to a circle, angles both ways at both ends, an angle on squares, strength alone on three
/// squares. A strength alone on the frustum's circles leaves it as it is, its walls being
/// straight lines, as in the pin.
#[test]
fn leaves_give_the_pins_bodies() {
    let frustum = [circle(0.0, 5.0), circle(10.0, 3.0)];
    let cases: [Case; 5] = [
        (
            "square of side 100 to the circle of radius 30 80 above, 30 degrees at the square",
            vec![rect(0.0, 50.0, 50.0, 0.0), circle(80.0, 30.0)],
            [leave(30.0, 1.0), Leave::default()],
            577_891.478_766_449_6,
            39_897.284_523_741_23,
        ),
        (
            "circles at 20 and -10 degrees",
            frustum.to_vec(),
            [leave(20.0, 1.0), leave(-10.0, 1.3)],
            538.514_649_160_739_6,
            369.694_771_963_904_7,
        ),
        (
            "circles at strengths 1.5 and 0.7",
            frustum.to_vec(),
            [leave(0.0, 1.5), leave(0.0, 0.7)],
            513.126_800_086_332_9,
            363.118_826_132_678_5,
        ),
        (
            "squares at 30 degrees",
            vec![rect(0.0, 5.0, 5.0, 0.0), rect(10.0, 3.0, 3.0, 0.0)],
            [leave(30.0, 1.0), Leave::default()],
            809.368_889_828_815_9,
            503.141_029_198_736_4,
        ),
        (
            "three squares at strength 2",
            vec![
                rect(0.0, 5.0, 5.0, 0.0),
                rect(2.0, 4.0, 4.0, 0.0),
                rect(10.0, 5.0, 5.0, 0.0),
            ],
            [leave(0.0, 2.0); 2],
            692.645_385_248_707_6,
            550.788_088_050_483_5,
        ),
    ];
    for (what, sections, ends, v, a) in cases {
        let b = leaving(&sections, ends).unwrap().body;
        assert_valid(&b);
        assert_near(vol(&b), v, what);
        assert_near(ar(&b), a, what);
    }
}

/// Two circles of radius 0.8, 2 apart, both ends turned 80 degrees inward at strength 2.9: the
/// walls bulge past the axis and turn over, and the loft is refused naming both ends; at 20
/// degrees and strength 1.2 it builds, with the pin's volume and area (the pin's
/// `a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`). Held to the structure
/// check: the full check finds the crease the turned field leaves at the circle's knots, which
/// the pin's body has too (PF980).
#[test]
fn a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused() {
    let rings = [circle(0.0, 0.8), circle(2.0, 0.8)];
    assert_eq!(
        refusal(leaving(&rings, [leave(-80.0, 2.9); 2])),
        LoftRefusal::LeaveFolds {
            first: true,
            last: true
        }
    );
    let mild = leaving(&rings, [leave(-20.0, 1.2); 2]).unwrap().body;
    assert_valid(&mild);
    assert_near(vol(&mild), 2.930_674_014_710_536_6, "mild rings");
    assert_near(ar(&mild), 12.778_637_139_177_597, "mild rings");
}

/// A sheet through three open polylines, quadratic across, turned 20 degrees and stretched 1.5
/// at its first section and eased to 0.8 at its last: the pin's area (its
/// `loft_sheet_leaving`).
#[test]
fn a_sheets_leaves_give_the_pins_sheet() {
    let b = sheet_loft(&pins_sheet(), 2, [leave(20.0, 1.5), leave(0.0, 0.8)])
        .unwrap()
        .body;
    assert_near(ar(&b), 113.190_519_059_891_2, "sheet");
}

fn sheet_loft(
    sections: &[Vec<PatchSide>],
    degree: usize,
    leaves: [Leave; 2],
) -> Result<Made<LoftSheet>, MakeError> {
    loft_sheet(
        sections,
        degree,
        leaves,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn line(a: [f64; 3], b: [f64; 3]) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    PatchSide::new(
        Curve::Line(Line::new(a, b - a).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn open(at: &[[f64; 3]]) -> Vec<PatchSide> {
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

/// The pin's sheet: three open polylines of two lines each, 5 apart.
fn pins_sheet() -> Vec<Vec<PatchSide>> {
    [1.0, 3.0, 1.0]
        .iter()
        .zip([0.0, 5.0, 10.0])
        .map(|(&y, z)| open(&[[0.0, 0.0, z], [5.0, y, z], [10.0, 0.0, z]]))
        .collect()
}

/// The three sections of the sheet, the first's last point lifted by `lift` out of its plane.
fn sheet(lift: f64) -> Vec<Vec<PatchSide>> {
    vec![
        open(&[
            [0.0, 0.0, 0.0],
            [5.0, 1.0, 0.0],
            [10.0, 0.0, 0.0],
            [12.0, 2.0, lift],
        ]),
        open(&[
            [0.0, 0.0, 5.0],
            [5.0, 3.0, 5.0],
            [10.0, 0.0, 5.0],
            [12.0, 2.0, 5.0],
        ]),
        open(&[
            [0.0, 0.0, 10.0],
            [5.0, 1.0, 10.0],
            [10.0, 0.0, 10.0],
            [12.0, 2.0, 10.0],
        ]),
    ]
}

/// Strengths and angles out of range are refused by end, the edges of the range built; an
/// angle or strength beside a square end is refused, a free end beside a square is not.
#[test]
fn leaves_out_of_range_are_refused_by_end() {
    let rings = [circle(0.0, 5.0), circle(10.0, 5.0)];
    for bad in [0.0, -1.0, LEAVE_STRENGTH_BELOW, f64::NAN] {
        let why = refusal(leaving(&rings, [Leave::default(), leave(0.0, bad)]));
        assert!(matches!(why, LoftRefusal::LeaveStrength { .. }), "{why:?}");
    }
    leaving(&rings, [leave(0.0, 2.99), leave(0.0, 0.01)]).unwrap();
    let most = LEAVE_MOST_ANGLE.to_degrees();
    for bad in [most + 0.1, -most - 0.1, f64::NAN, f64::INFINITY] {
        let why = refusal(leaving(&rings, [leave(bad, 1.0), Leave::default()]));
        assert!(matches!(why, LoftRefusal::LeaveAngle { .. }), "{why:?}");
    }
    leaving(&rings, [leave(10.0, 1.0), Leave::default()]).unwrap();
    let doc = Document::default();
    let squared = Loft::new().with_ends(
        LoftEnd::Square { weight: 1.0 },
        LoftEnd::Leave(leave(10.0, 1.0)),
    );
    assert_eq!(
        refusal(loft(&rings, &squared, &mut PlainCx::new().cx(&doc))),
        LoftRefusal::LeaveBesideSquare
    );
    let beside = Loft::new().with_ends(LoftEnd::Square { weight: 1.0 }, LoftEnd::Free);
    loft(&rings, &beside, &mut PlainCx::new().cx(&doc)).unwrap();
}

/// An angle that turns a wall into its section's plane is refused by end: the waist of three
/// circles (radii 20, 10, 20) turned 15 degrees in at the first, and three squares shifted
/// sideways turned at both ends. The same sections with no angle build. (Shifted 7 and 8,
/// the squares' chord-length skin comes back through the first, and the loft is refused,
/// `LoftRefusal::BackThroughEnd`.)
#[test]
fn an_angle_into_the_sections_plane_is_refused() {
    let waist = [circle(0.0, 20.0), circle(5.0, 10.0), circle(40.0, 20.0)];
    assert!(matches!(
        refusal(leaving(&waist, [leave(-15.0, 1.2), leave(15.0, 0.8)])),
        LoftRefusal::LeaveTurnedFlat { .. }
    ));
    leaving(&waist, [leave(0.0, 1.2), Leave::default()]).unwrap();
    let shifted = [
        rect(0.0, 5.0, 5.0, 0.0),
        rect(2.0, 4.0, 4.0, 6.0),
        rect(10.0, 5.0, 5.0, 9.0),
    ];
    leaving(&shifted, [Leave::default(); 2]).unwrap();
    assert!(matches!(
        refusal(leaving(&shifted, [leave(10.0, 1.0), leave(-25.0, 1.6)])),
        LoftRefusal::LeaveTurnedFlat { .. }
    ));
}

/// A sheet: an angle at a section out of its plane is refused, the same section in its plane
/// builds; a leave on a sheet lofted below the cubic its sections allow is refused, at the
/// degree they allow it builds.
#[test]
fn a_sheets_leaves_need_a_flat_end_and_the_full_degree() {
    let turned = [leave(20.0, 1.0), Leave::default()];
    assert!(matches!(
        refusal(sheet_loft(&sheet(3.0), 2, turned)),
        LoftRefusal::LeaveOffPlane { .. }
    ));
    sheet_loft(&sheet(0.0), 2, turned).unwrap();
    assert_eq!(
        refusal(sheet_loft(&sheet(0.0), 1, turned)),
        LoftRefusal::LeaveDegree {
            degree: 1,
            sections: 3
        }
    );
    sheet_loft(&sheet(0.0), 1, [Leave::default(); 2]).unwrap();
}

struct Corner(Vec<NurbsCurve<3>>);

impl Guides for Corner {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.0
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let t = match wire.at {
            WireAt::Section(k) => k as f64,
            WireAt::Station { span, f } => span as f64 + f,
        };
        Ok(vec![RailNode { t, u: 0.0 }])
    }

    fn station(
        &self,
        _span: usize,
        _f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// Rails, guides, spirals and a loft to a point take no angle or strength, by name; with the
/// default leave they are not refused for it.
#[test]
fn only_a_plain_loft_takes_a_leave() {
    let sections = [rect(0.0, 1.0, 1.0, 0.0), rect(5.0, 1.0, 1.0, 0.0)];
    let rail = {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, vec![[-1.0, -1.0, 0.0], [-1.0, -1.0, 5.0]], None).unwrap()
    };
    let spirals: Vec<Spiral> = [-0.75, -0.25, 0.25, 0.75]
        .iter()
        .map(|q: &f64| Spiral {
            axis: level(0.0),
            radius: [2f64.sqrt(); 2],
            angle: [q * PI, q * PI + 1e-3],
            height: [0.0, 5.0],
        })
        .collect();
    let tol = Accuracy::new(Length::from_mm(1e-3)).unwrap();
    let doc = Document::default();
    for ends in [[leave(10.0, 1.0), Leave::default()], [Leave::default(); 2]] {
        let how = Loft::new().with_ends(LoftEnd::Leave(ends[0]), LoftEnd::Leave(ends[1]));
        let plain = ends == [Leave::default(); 2];
        let results = [
            loft_rails(
                &sections,
                &how,
                core::slice::from_ref(&rail),
                RailFit::Scale,
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_guided(
                &sections,
                &how,
                &Corner(vec![rail.clone()]),
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_spirals(
                &sections,
                &how,
                &spirals,
                RailFit::Scale,
                tol,
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
            loft_to_point(
                &sections[..1],
                Point3::new(0.0, 0.0, 5.0),
                LoftEnd::Leave(ends[0]),
                &mut PlainCx::new().cx(&doc),
            )
            .map(drop),
        ];
        for (k, r) in results.into_iter().enumerate() {
            let not_plain = matches!(
                r,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::LeaveNotPlain
                )))
            );
            assert_eq!(not_plain, !plain, "loft {k} with {ends:?}: {r:?}");
        }
    }
}
