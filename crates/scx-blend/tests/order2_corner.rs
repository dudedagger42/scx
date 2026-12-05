// Written for solidcorex. Apache-2.0.
//! Row `PF911`: a corner of three or more curvature-continuous rounds between planes, every
//! round's section on one side of its faces, is the pin's order-2 least-energy fill
//! (`fill_hole_with`), its degree picked by the convexity certificate (`certified_convex`,
//! #13775): the first degree from 5 that certifies, else the first that built, owed
//! [`Owed::ConvexFill`].
//!
//! Truth is the pin's run of the same calls (`blend_ordered`, `Blend::Curvature`,
//! `Corners::Filled`, 2026-12-04): its volumes, printed to nine places, below. At the
//! default setbacks no degree certifies, in the pin as here (the pin's own
//! `box_corner_g2_rounds_refused_at_the_default_setbacks`), so each fill is the least degree
//! that built and is owed its certificate; a certified pick is the unit tests'
//! (`planar_fill::tests`, `planar_fill::certify::tests`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, FillError, InsertError, PlanarFillRefusal, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;
use scx_testkit::bodies::{Kind, generate};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The block `[0, 10]^3`.
fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [Length::from_mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The block `[0, 3]^3` with the void `[1, 2]^3`: the void's corners are concave.
fn cavity() -> Brep {
    let doc = Document::default();
    generate(Kind::Cavity, 0, 1)
        .unwrap()
        .draft
        .finish(&doc)
        .unwrap()
        .0
}

fn moved(body: &Brep, a: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut d = body.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

/// Rounds of `r` on the edges through `mids`, in that order.
fn run(body: &Brep, mids: [Point3; 3], r: [f64; 3]) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = mids
        .iter()
        .zip(r)
        .map(|(q, r)| BlendAsk {
            edges: vec![edge_at(body, *q)],
            size: Size::Radius(Length::from_mm(r)),
            section: G2,
        })
        .collect();
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A sound solid of one fill, at the pin's volume to its nine places, whose every Sampled
/// record is the fill's owed certificate.
fn the_pins(got: &Blended, pin: f64) {
    let b = &got.done.body;
    let d = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.fills.len(), 1);
    let v = vol(b);
    assert!(
        (v - pin).abs() <= 1e-9 * pin,
        "{v:.9} against the pin's {pin:.9}"
    );
    let kinds: Vec<_> = sampled_warnings(b).into_iter().map(|w| w.kind).collect();
    assert!(!kinds.is_empty());
    for k in kinds {
        assert_eq!(
            k,
            WarningKind::Sampled {
                owed: Owed::ConvexFill
            }
        );
    }
}

/// The block's corners `(10, 10, 10)` and its mirror image `(0, 0, 0)`.
fn block_corners() -> [[Point3; 3]; 2] {
    [
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)],
        [p(5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(0.0, 0.0, 5.0)],
    ]
}

/// The pin's volumes of the block's corner: equal radii 1 and 2, and 1, 2, 3 either way
/// round (the same body turned).
const BLOCK: [([f64; 3], f64); 4] = [
    ([1.0; 3], 993.918_373_949),
    ([2.0; 3], 977.099_211_982),
    ([1.0, 2.0, 3.0], 973.120_296_956),
    ([3.0, 2.0, 1.0], 973.120_296_956),
];

#[test]
fn a_convex_g2_corner_is_the_pins_order_2_fill_at_either_corner() {
    let body = block();
    for (r, pin) in BLOCK {
        for mids in block_corners() {
            the_pins(&run(&body, mids, r).unwrap(), pin);
        }
    }
}

/// Turned anyhow and mirrored, the corner keeps the pin's volume.
#[test]
fn a_convex_g2_corner_placed_and_mirrored_keeps_the_pins_volume() {
    let body = block();
    let maps = [
        Affine::rotation(p(3.0, -2.0, 1.5), Vec3::new(1.0, 2.0, -0.7), 0.83).unwrap(),
        Affine::reflection(p(1.0, 2.0, 3.0), Vec3::new(1.0, -1.0, 0.5)).unwrap(),
    ];
    for a in maps {
        let placed = moved(&body, &a);
        for (r, pin) in [BLOCK[0], BLOCK[2]] {
            let mids = block_corners()[0].map(|q| a.apply(q));
            the_pins(&run(&placed, mids, r).unwrap(), pin);
        }
    }
}

/// The void's corners `(1, 1, 1)` and `(2, 2, 2)`: three concave rounds, the fill's axis out
/// of the material.
#[test]
fn a_concave_g2_corner_is_the_pins_order_2_fill() {
    let body = cavity();
    let corners = [
        [p(1.5, 1.0, 1.0), p(1.0, 1.5, 1.0), p(1.0, 1.0, 1.5)],
        [p(1.5, 2.0, 2.0), p(2.0, 1.5, 2.0), p(2.0, 2.0, 1.5)],
    ];
    let pins = [
        ([0.2; 3], 26.022_900_788),
        ([0.1; 3], 26.006_081_626),
        ([0.1, 0.2, 0.3], 26.026_879_703),
    ];
    for (r, pin) in pins {
        for mids in corners {
            the_pins(&run(&body, mids, r).unwrap(), pin);
        }
    }
}

/// Radii 0.5, 0.5 and 2: no degree's net stays clear of turning back, which the pin refuses
/// too ("the setback corner's hole cannot be filled").
#[test]
fn a_corner_whose_every_net_turns_back_is_refused_as_the_pin_refuses() {
    let body = block();
    for mids in block_corners() {
        let got = run(&body, mids, [0.5, 0.5, 2.0]);
        assert!(
            matches!(
                got,
                Err(InsertError::Fill {
                    cause: FillError::Planar(PlanarFillRefusal::NetTurnsBack),
                    ..
                })
            ),
            "{got:?}"
        );
    }
}
