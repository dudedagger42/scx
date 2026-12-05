// Written for solidcorex. Apache-2.0.
//! The swept turn (row `PT8b`, the pin's BL15 turn option): a 10 x 10 x 5 boss on a
//! 40 x 30 x 10 plate, its base loop rounded at `r = 1`, each of the four turns swept round
//! the boss's convex upright edge by a horn torus (`R = r`). With the round's section area
//! `A = r^2 (1 - pi / 4)` and the mitre's corner `M = r^3 (5 / 6 - pi / 4)`, the body is
//! `12500 + 40 A + 2 pi M` (each torus a quarter turn of the section about the edge, against
//! the mitre's `8 M` for four), the pin's closed form. The pocket floor's concave rounds meet
//! concave upright edges, where no ball passes: the swept turn is refused, naming the radius
//! the edge must first be rounded at, and the mitre builds `11000 + 60 A - 8 M`; `Auto`
//! sweeps the boss and mitres the pocket.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, InsertError, Size, SweptRefusal, TurnChoice, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let [x, y, z] = lo;
    let [a, b, c] = size;
    let pts = [[x, y], [x + a, y], [x + a, y + b], [x, y + b]];
    let segs = (0..4)
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z), mm(z + c)), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

fn boss() -> Brep {
    op(
        &bx([0.0; 3], [40.0, 30.0, 10.0]),
        &bx([15.0, 10.0, 10.0], [10.0, 10.0, 5.0]),
        BooleanOp::Union,
    )
}

fn pocket() -> Brep {
    op(
        &bx([0.0; 3], [40.0, 30.0, 10.0]),
        &bx([10.0, 10.0, 5.0], [20.0, 10.0, 6.0]),
        BooleanOp::Subtract,
    )
}

/// The edges of `body` whose middles are at the points `at`.
fn edges_at(body: &Brep, at: &[[f64; 3]]) -> Vec<EdgeId> {
    at.iter()
        .map(|p| {
            let p = Point3::new(p[0], p[1], p[2]);
            body.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - p).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .unwrap()
        })
        .collect()
}

const BASE: [[f64; 3]; 4] = [
    [20.0, 10.0, 10.0],
    [25.0, 15.0, 10.0],
    [20.0, 20.0, 10.0],
    [15.0, 15.0, 10.0],
];
const FLOOR: [[f64; 3]; 4] = [
    [20.0, 10.0, 5.0],
    [30.0, 15.0, 5.0],
    [20.0, 20.0, 5.0],
    [10.0, 15.0, 5.0],
];

fn round(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn run(body: &Brep, at: &[[f64; 3]], turn: TurnChoice) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    blend_with(body, &round(edges_at(body, at), 1.0), &opts, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

const A: f64 = 1.0 - PI / 4.0;
const M: f64 = 5.0 / 6.0 - PI / 4.0;

/// The horn tori of `b`, as `(R, r)`.
fn tori(b: &Brep) -> Vec<(f64, f64)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.major().mm(), t.minor().mm())),
            _ => None,
        })
        .collect()
}

#[test]
fn a_boss_base_swept_is_four_horn_tori_and_the_closed_form() {
    for turn in [TurnChoice::Swept, TurnChoice::Auto] {
        let b = run(&boss(), &BASE, turn).unwrap().done.body;
        sound(&b);
        assert_eq!(b.faces().count(), 19, "{turn:?}");
        assert_eq!(tori(&b), vec![(1.0, 1.0); 4], "{turn:?}");
        let v = vol(&b);
        assert!(
            rel(v, 12500.0 + 40.0 * A + 2.0 * PI * M) < 1e-9,
            "{turn:?}: {v}"
        );
    }
    // the mitre, asked (the default is Auto, row PF505)
    let b = run(&boss(), &BASE, TurnChoice::Mitre).unwrap().done.body;
    assert_eq!(b.faces().count(), 15);
    assert!(rel(vol(&b), 12500.0 + 40.0 * A + 8.0 * M) < 1e-9);
}

#[test]
fn a_pocket_floor_swept_is_refused_naming_the_edge_radius() {
    let p = pocket();
    let e = run(&p, &FLOOR, TurnChoice::Swept).unwrap_err();
    let InsertError::TurnRefused {
        why: why @ SweptRefusal::NoRoom { concave: true, .. },
        ..
    } = &e
    else {
        panic!("{e:?}");
    };
    assert!(
        why.to_string()
            .contains("round that edge at a radius of at least 1 first"),
        "{why}"
    );
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
    // Auto mitres where the swept turn is refused
    let b = run(&p, &FLOOR, TurnChoice::Auto).unwrap().done.body;
    sound(&b);
    assert!(tori(&b).is_empty());
    assert!(rel(vol(&b), 11000.0 + 60.0 * A - 8.0 * M) < 1e-9);
}

#[test]
fn unequal_rounds_swept_are_not_built_yet() {
    let b = boss();
    let es = edges_at(&b, &BASE);
    let asks: Vec<BlendAsk> = es
        .iter()
        .zip([1.0, 1.5, 1.0, 1.5])
        .map(|(&e, r)| round(vec![e], r).into_iter().next().unwrap())
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn: TurnChoice::Swept,
        ..BlendOptions::default()
    };
    let e = blend_with(&b, &asks, &opts, &mut cx).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::TurnRefused {
                why: SweptRefusal::NotEqualConstant,
                ..
            }
        ),
        "{e:?}"
    );
    assert_eq!(e.row(), Some("PT8b"));
}

/// A D boss on a 40 x 40 x 10 plate: the cylinder of radius 10 about (20, 20), 5 high, cut
/// flat at x = 25, so its base is an arc of 240 degrees and a line `2 sqrt 75` long meeting at
/// two convex upright edges, each turning 60 degrees.
fn d_boss() -> Brep {
    let doc = Document::default();
    let h = 75.0_f64.sqrt();
    let q = Point2::new;
    let segs = vec![
        Segment::line(q(25.0, 20.0 - h), q(25.0, 20.0 + h)),
        Segment::arc(
            q(20.0, 20.0),
            q(25.0, 20.0 + h),
            q(25.0, 20.0 - h),
            scx_num::frame::Sense::Forward,
        ),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let d = made::extrude(&region, &Frame::WORLD, Span::new(mm(10.0), mm(15.0)), &doc)
        .unwrap()
        .body;
    op(&bx([0.0; 3], [40.0, 40.0, 10.0]), &d, BooleanOp::Union)
}

/// The pin's swept turn where one round is a torus (row `PT8b`'s Open; the pin's
/// `classify_swept` asks only that the side edge be a line square to both rounded edges on a
/// plane shared face): the D boss's base rounded `r = 1`, the arc's round a torus about the
/// boss's axis and the line's a cylinder, each upright edge swept by a horn torus (`R = r`)
/// over its 60 degree turn. Truth by Pappus: the plate and the D, the line's round `A`
/// over `2 sqrt 75`, the arc's round `A` over 240 degrees about the axis at its centroid
/// (`(10 + x) A` with `x A = M`), and the two corners `M` over 60 degrees each: in all
/// `16000 + 5 (200 pi / 3 + 5 sqrt 75) + 2 sqrt 75 A + 40 pi / 3 A + 2 pi M`.
#[test]
fn a_d_boss_base_swept_turns_a_torus_round_into_a_cylinder_round() {
    let h = 75.0_f64.sqrt();
    let at = [[10.0, 20.0, 10.0], [25.0, 20.0, 10.0]];
    let want = 16000.0
        + 5.0 * (200.0 * PI / 3.0 + 5.0 * h)
        + 2.0 * h * A
        + 40.0 * PI / 3.0 * A
        + 2.0 * PI * M;
    for turn in [TurnChoice::Swept, TurnChoice::Auto] {
        let b = run(&d_boss(), &at, turn).unwrap().done.body;
        sound(&b);
        let horns = tori(&b).iter().filter(|t| **t == (1.0, 1.0)).count();
        assert_eq!(horns, 2, "{turn:?}: {:?}", tori(&b));
        let v = vol(&b);
        assert!(rel(v, want) < 1e-9, "{turn:?}: {v}, want {want}");
    }
}

/// The stress corpus's notched loop (`s3267-round-notched-top-loop-auto-turn`): a 60 x 40
/// x 25 block, a 4.8 x 4.8 notch 12.5 deep centred on its top's +y edge, the top's outer loop
/// rounded `r = 2.8`. The notch's side edges are 2.4 long, shorter than the radius, so a
/// swept turn at the notch's inner upright edges leaves their rounds no room beside the
/// mitre at the rim. Auto refuses that turn up front (`SweptRefusal::ShortRound`) and takes
/// the mitre at every corner, the pin's answer and the case's closed form
/// `59856 - 204.8 r^2 (1 - pi/4) + 8 r^3 (5/6 - pi/4)`. Without that refusal the swept
/// build fails at the notch (`blend_corner_solve`); no blend is tried twice.
#[test]
fn a_turn_beside_a_round_shorter_than_its_radius_is_mitred_by_auto() {
    let b = op(
        &bx([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
        &bx([-2.4, 17.6, 12.5], [4.8, 4.8, 13.0]),
        BooleanOp::Subtract,
    );
    let at = [
        [0.0, -20.0, 25.0],
        [30.0, 0.0, 25.0],
        [-30.0, 0.0, 25.0],
        [-16.2, 20.0, 25.0],
        [16.2, 20.0, 25.0],
        [0.0, 17.6, 25.0],
        [-2.4, 18.8, 25.0],
        [2.4, 18.8, 25.0],
    ];
    let r = 2.8;
    let blend = |turn| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            turn,
            ..BlendOptions::default()
        };
        blend_with(&b, &round(edges_at(&b, &at), r), &opts, &mut cx)
    };
    // swept asked: the block's own corners, convex rounds at convex upright edges, have no
    // room for a ball
    let e = blend(TurnChoice::Swept).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::TurnRefused {
                why: SweptRefusal::NoRoom { concave: false, .. },
                ..
            }
        ),
        "{e:?}"
    );
    let done = blend(TurnChoice::Auto).unwrap().done.body;
    sound(&done);
    assert!(tori(&done).is_empty());
    assert_eq!(done.faces().count(), 18);
    let want = 59856.0 - 204.8 * r * r * A + 8.0 * r * r * r * M;
    assert!(rel(vol(&done), want) < 1e-9, "{}", vol(&done));
    assert!(rel(want, 59519.84660669563) < 1e-12);
}
