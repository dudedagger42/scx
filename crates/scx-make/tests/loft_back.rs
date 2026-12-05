// Written for solidcorex. Apache-2.0.
//! Lofts whose sections go back on themselves: at the first step, so that the loft runs the other
//! way over most of its length, or later. The sections of the second kind are those of eight
//! lofts in solidcore's conformance suite, which solidcore builds too (PF964).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, check};
use scx_make::MakeError;
use scx_make::loft::{
    Guides, Loft, LoftEnd, LoftError, LoftRefusal, RailNode, Section, Wire, loft, loft_guided,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;

fn made(sections: &[Section], how: &Loft) -> Brep {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    loft(sections, how, &mut plain.cx(&doc)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want.abs(), "{got} vs {want}");
}

/// What the full check finds: none of it undecided.
fn found(b: &Brep) -> Vec<Finding> {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let f = check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
}

fn crosses(b: &Brep) -> bool {
    found(b)
        .iter()
        .any(|f| matches!(f, Finding::FacesCross { .. }))
}

/// A dish: circles whose radius and sideways shift grow evenly while the height falls from 0 to
/// -1 and rises to 1, as (height, shift, radius). The second step is twice the first for every
/// control point, so the sections are at v = 0, 1/3 and 1 whatever the chords are. Through them
/// r = 1 + 6v, the shift is 0.9v and z = 6v² - 5v, and every plane z = const meets the wall in
/// circles inside each other: the shift grows slower than the radius.
const DISH: [(f64, f64, f64); 3] = [(0.0, 0.0, 1.0), (-1.0, 0.3, 3.0), (1.0, 0.9, 7.0)];

/// π ∫ r² z' dv = π ∫ (1 + 6v)² (12v - 5) dv over [0, 1]. The shift moves each circle in its plane.
const DISH_VOLUME: f64 = 67.0 * PI;

fn flat(z: f64, up: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The dish's sections as whole circles, on planes facing `up`.
fn dish(up: f64) -> Vec<Section> {
    let one = |&(z, x, r): &(f64, f64, f64)| {
        let c = Segment::circle(Point2::new(x, 0.0), r, Sense::Forward);
        Section::new(flat(z, up), vec![c])
    };
    DISH.iter().map(one).collect()
}

/// The dish's sections in four quarters, with or without saying that they are one curve.
fn quartered(one_curve: bool) -> Vec<Section> {
    let one = |&(z, x, r): &(f64, f64, f64)| {
        let p = |k: i32| {
            let (sin, cos) = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)][k as usize % 4];
            Point2::new(x + r * cos, r * sin)
        };
        let quarter = |k| Segment::arc(Point2::new(x, 0.0), p(k), p(k + 1), Sense::Forward);
        let s = Section::new(flat(z, 1.0), (0..4).map(quarter).collect::<Vec<_>>());
        if one_curve {
            s.with_joins(vec![false, true, true, true])
        } else {
            s
        }
    };
    DISH.iter().map(one).collect()
}

/// The first step goes down and the loft goes up, so it is made the other way round, and encloses
/// what the integral says. Drawn from its other end its first step goes the loft's way.
#[test]
fn a_dish_is_made_from_the_bottom_of_its_hollow() {
    let mut other_end = dish(1.0);
    other_end.reverse();
    for sections in [dish(1.0), dish(-1.0), other_end] {
        let b = made(&sections, &Loft::new());
        assert_eq!(b.faces().count(), 3);
        near(vol(&b), DISH_VOLUME);
        assert!(found(&b).is_empty());
    }
}

#[test]
fn a_dish_of_runs_is_made_the_same_way() {
    let b = made(&quartered(true), &Loft::new());
    assert_eq!(b.faces().count(), 3);
    near(vol(&b), DISH_VOLUME);
    assert!(found(&b).is_empty());
    let b = made(&quartered(false), &Loft::new());
    assert_eq!(b.faces().count(), 6);
    near(vol(&b), DISH_VOLUME);
}

/// A square end is turned toward its neighbour, whichever way round the loft is made.
#[test]
fn a_dish_with_square_ends_is_the_same_from_either_end() {
    let square = LoftEnd::Square { weight: 1.0 };
    let how = Loft::new().with_ends(square, square);
    let mut other_end = dish(1.0);
    other_end.reverse();
    near(vol(&made(&dish(1.0), &how)), vol(&made(&other_end, &how)));
}

/// No rail at all: the guided loft is the plain one.
struct NoRails;

impl Guides for NoRails {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &[]
    }

    fn nodes(&self, _: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        Ok(Vec::new())
    }

    fn station(&self, _: usize, _: f64, skin: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// A guided loft is made one way round only, and one that is inside out is refused by name.
#[test]
fn a_guided_dish_is_refused_by_name() {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let e = loft_guided(
        &dish(1.0),
        &Loft::new(),
        &NoRails,
        Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        &mut plain.cx(&doc),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::InsideOut))
    );
}

/// One loft of the conformance suite: its frame's origin, x and z, and its circles as (height, x,
/// y, radius).
struct Drawn {
    origin: [f64; 3],
    x: [f64; 3],
    z: [f64; 3],
    circles: &'static [[f64; 4]],
}

impl Drawn {
    fn body(&self) -> Brep {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let one = |&[h, x, y, r]: &[f64; 4]| {
            let o = v(self.origin) + v(self.z) * h;
            let frame = Frame::new(Point3::new(o.x, o.y, o.z), v(self.z), v(self.x)).unwrap();
            let c = Segment::circle(Point2::new(x, y), r, Sense::Forward);
            Section::new(frame, vec![c])
        };
        made(
            &self.circles.iter().map(one).collect::<Vec<_>>(),
            &Loft::new(),
        )
    }
}

/// `be02ce1d3175b30b`.
const FIRST_BACK: Drawn = Drawn {
    origin: [2.978959527739452, -8.412622610977031, 5.944368003616908],
    x: [0.8342784107449475, -0.12889404637924182, 0.5360651622451048],
    z: [-0.5513433896990919, -0.19503910299250757, 0.811159796180132],
    circles: &[
        [
            0.0,
            0.11597514821732113,
            -0.2951104213687551,
            2.9500992200584113,
        ],
        [
            -0.8330588166182827,
            0.11035269754661814,
            0.35597585428601786,
            2.769679103796202,
        ],
        [
            9.145737574497021,
            0.2793831159703326,
            -0.4129190661275268,
            2.7551637064287724,
        ],
        [
            12.956070062930895,
            0.008691184005073849,
            -0.20353397737481904,
            3.0688144493474288,
        ],
    ],
};

/// `02d7c7e79581069e`.
const HOLLOW_A: Drawn = Drawn {
    origin: [8.98913715609132, -8.559243908847112, -1.3300014228492714],
    x: [0.6707689992976917, 0.5146459380275542, 0.53404916258048],
    z: [-0.7416663330509031, 0.4654499273592774, 0.4829983597695444],
    circles: &[
        [
            0.0,
            -0.25697441977250335,
            0.19631752367348032,
            2.173564119408054,
        ],
        [
            4.698569728931837,
            -0.1618748916082352,
            -0.09000070600901466,
            2.3221478763056647,
        ],
        [
            6.894451473014017,
            -0.46107609160869467,
            -0.1672365347822774,
            3.5113149664903003,
        ],
        [
            10.181455054386078,
            -0.4435284924578915,
            0.31508012470078095,
            3.7310184833241644,
        ],
        [
            9.274457030506618,
            0.13273777679330334,
            0.3245684737288549,
            2.1144125673036065,
        ],
    ],
};

/// `a3310817e2a505b9`.
const HOLLOW_B: Drawn = Drawn {
    origin: [-5.265803613165778, 8.83294406913187, -4.87023629395501],
    x: [0.564752745663022, 0.21677639570041432, 0.7962803090201436],
    z: [-0.8252601627766106, 0.14834723665182167, 0.5449208760101696],
    circles: &[
        [
            0.0,
            -0.11109992996803852,
            0.16446398495141423,
            1.438363765112633,
        ],
        [
            2.4299910702034513,
            -0.3933838293109275,
            0.175136907386526,
            2.2102097704593486,
        ],
        [
            6.189145899105651,
            -0.09062579199247478,
            0.3739845340512098,
            3.198143127721734,
        ],
        [
            5.951566540803059,
            -0.4910290260325483,
            0.3636545002861469,
            1.5437037658947057,
        ],
        [
            13.213948857715115,
            -0.2979953832477247,
            -0.4542091148494922,
            2.886646777251373,
        ],
    ],
};

/// `6ef578551aac7049`.
const INSIDE_OUT: Drawn = Drawn {
    origin: [-9.812739062068076, -6.12848727847886, -4.8531217251436365],
    x: [
        0.9678881804413646,
        -0.24307648396107265,
        0.06408036444205695,
    ],
    z: [0.2513811253095674, 0.9359129707110627, -0.24672746319145178],
    circles: &[
        [
            0.0,
            -0.3253718455604864,
            0.07483618685490412,
            2.065344994122941,
        ],
        [
            3.9266441050707237,
            0.3378372038783185,
            -0.25842433640234397,
            1.2535101182568953,
        ],
        [
            3.8264388934894287,
            -0.22607533112741596,
            0.05279942466565002,
            3.2065451445946325,
        ],
    ],
};

/// Its radius shrinks over the first step, down, so the wall comes back up through the first
/// section. It is built with solidcore's volume and the check finds the crossing.
#[test]
fn a_first_step_back_with_a_shrinking_circle_crosses_its_own_end() {
    let b = FIRST_BACK.body();
    near(vol(&b), 284.10269382403214);
    assert!(crosses(&b));
}

/// The last step goes back inside the wall: a hollow in the end, and a good solid.
#[test]
fn lofts_that_go_back_inside_themselves_are_sound() {
    for (case, want) in [
        (&HOLLOW_A, 245.0679259090791),
        (&HOLLOW_B, 174.43143140125875),
    ] {
        let b = case.body();
        near(vol(&b), want);
        assert!(found(&b).is_empty());
    }
}

/// solidcore returns this one inside out, with the volume -16.710409351422445.
#[test]
fn a_loft_solidcore_returns_inside_out_encloses_its_volume() {
    let b = INSIDE_OUT.body();
    near(vol(&b), 16.710409351422445);
    assert!(crosses(&b));
}

/// Squares as (x, y, half side, height) of their centres, that go up and come down past the
/// first: the support plane of the last square's cap says the shell is inside out, its volume says
/// it is not, and made the other way round the same. A shell that does not cross itself cannot be
/// both, so the loft crosses itself either way, and it is refused by name, never as a defect.
#[test]
fn a_loft_that_folds_back_past_its_start_is_refused_both_ways() {
    let squares = [
        (
            0.06284037713390234,
            -3.56220127827201,
            2.3156406853481677,
            0.0,
        ),
        (
            3.312093552038828,
            -0.5796213320200536,
            5.638949969922152,
            4.154026461347843,
        ),
        (
            -0.03849670862964416,
            2.0568568717583338,
            5.239658065106839,
            5.423568384695384,
        ),
        (
            1.1715678669976581,
            1.649630277191724,
            2.156945040184178,
            1.2687049972259867,
        ),
        (
            3.451748052752289,
            1.6753272562382282,
            5.109060680664982,
            -2.017410659310366,
        ),
    ];
    let sections: Vec<Section> = squares
        .iter()
        .map(|&(x, y, q, z)| {
            let p = [(-q, -q), (q, -q), (q, q), (-q, q)].map(|(a, b)| Point2::new(x + a, y + b));
            let sides = (0..4)
                .map(|j| Segment::line(p[j], p[(j + 1) % 4]))
                .collect();
            Section::new(flat(z, 1.0), sides)
        })
        .collect();
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let e = loft(&sections, &Loft::new(), &mut plain.cx(&doc)).unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::InsideOut))
    );
}
