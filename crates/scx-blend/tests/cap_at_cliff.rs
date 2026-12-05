// Written for solidcorex. Apache-2.0.
//! A round that ends where its flat top runs on into a round end, against the closed form
//! (row `PF923`; the shape of the pin's `3369-fillet-edge-ends-on-tangent-seam`). A stadium
//! 25 x 19 with two half discs of `R = 9.5`, 14 thick along `x`; a slot `3.5 <= x <= 9.5`
//! takes one half disc's `y < 0` half away down to the plane `y = 0`, and the edge between
//! the flat top `z = 9.5` and that plane is 6 long. At each of its ends the top goes on
//! tangentially into the cylinder while the slot's floor stops at a wall: the pin closes the
//! round on the wall's plane, square to the edge, so it takes `r² (1 - pi/4)` off along the
//! edge's 6 and nothing beyond.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 9.5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The stadium with its slot, the thickness along `x`.
fn body() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    // local x is the world's y, local y its z
    let region = Region::new(
        vec![
            Segment::line(p(0.0, -R), p(25.0, -R)),
            Segment::arc(p(25.0, 0.0), p(25.0, -R), p(25.0, R), Sense::Forward),
            Segment::line(p(25.0, R), p(0.0, R)),
            Segment::arc(p(0.0, 0.0), p(0.0, R), p(0.0, -R), Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let along_x =
        |o: Point3| Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let stadium = made::extrude(
        &region,
        &along_x(Point3::new(0.0, 0.0, 0.0)),
        Span::new(mm(0.0), mm(14.0)),
        &doc,
    )
    .unwrap()
    .body;
    let slot = made::block(
        &along_x(Point3::new(3.5, -12.0, -12.0)),
        [mm(12.0), mm(24.0), mm(6.0)],
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&stadium, &slot, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The edge whose middle is at `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-9,
        EdgeShape::Collapsed => false,
    });
    let e = found.next().expect("an edge there");
    assert!(found.next().is_none());
    e.id()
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

#[test]
fn a_round_beside_a_top_that_runs_on_is_capped_at_the_wall() {
    let body = body();
    let r = 2.0;
    let plain = 14.0 * (25.0 * 2.0 * R + PI * R * R) - 6.0 * PI * R * R / 2.0;
    assert!((vol(&body) - plain).abs() < 1e-9 * plain);

    let ask = BlendAsk {
        edges: vec![edge_at(&body, Point3::new(6.5, 0.0, R))],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &[ask], &mut cx).unwrap().done.body;

    let want = plain - 6.0 * r * r * (1.0 - FRAC_PI_4);
    let got = vol(&out);
    assert!((got - want).abs() < 1e-9 * want, "{got} for {want}");
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    // ten faces and the round: each cap on its wall's plane is part of the wall, as the pin's
    // is (row PF934)
    assert_eq!(
        [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ],
        [11, 25, 16]
    );
}
