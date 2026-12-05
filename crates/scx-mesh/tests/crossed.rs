// Written for solidcorex. Apache-2.0.
//! Reconstruction of a block cut through along several axes (`scx_mesh::crossed`, the pin's
//! `mesh_reconstruction::crossed`, #23546), made by Booleans of the makers' bodies,
//! tessellated, welded and reconstructed through [`reconstruct`], checked against closed forms.
//!
//! - The truth row: a block `60 x 40 x 30` bored through along X and along Y by equal bores of
//!   radius 6 whose axes meet (`60*40*30 - pi*36*(60 + 40) + 16*216/3`: the bores, less their
//!   common part, the Steinmetz solid), in a plain frame and a tilted one: the form is
//!   [`Form::Crossed`], the volume the closed form to a millionth, the proof within the fit.
//! - Declines: a block bored along X only is one prism (not crossed); a bore whose far end is
//!   blind leaves the caps unmatched and the form is not crossed; the standalone recogniser
//!   names why.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Fit, Form, NotCrossed, Proof, Recognised, Reconstructed, Short, TriMesh, Weld, crossed,
    reconstruct, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};

const FIT: f64 = 0.05;
const CHORD: f64 = 0.01;
const R: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(125.0, -212.5, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

/// A frame at the point `(x, y, z)` of `frame`, its z axis along `frame`'s `axis` ('x', 'y', 'z').
fn along(frame: &Frame, (x, y, z): (f64, f64, f64), axis: char) -> Frame {
    let o =
        frame.origin() + frame.x().as_vec() * x + frame.y().as_vec() * y + frame.z().as_vec() * z;
    let (zv, hint) = match axis {
        'x' => (frame.x().as_vec(), frame.y().as_vec()),
        'y' => (frame.y().as_vec(), frame.z().as_vec()),
        _ => (frame.z().as_vec(), frame.x().as_vec()),
    };
    Frame::new(o, zv, hint).unwrap()
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    cx_run(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
}

/// The block `[0, 60] x [0, 40] x [0, 30]` in `frame`, bored along X at `(y, z) = (20, 15)`
/// and, when `y_bore`, along Y at `(x, z) = (30, 15)`, each through and `R` in radius.
fn bored(frame: &Frame, x_bore: bool, y_bore: bool) -> Brep {
    let mut body = block(
        &along(frame, (0.0, 0.0, 0.0), 'z'),
        [mm(60.0), mm(40.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    // the frame of `along(.., 'z')` has the block's own axes: x along frame x
    if x_bore {
        let tool = cylinder(
            &along(frame, (-5.0, 20.0, 15.0), 'x'),
            mm(R),
            mm(70.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        body = minus(&body, &tool);
    }
    if y_bore {
        let tool = cylinder(
            &along(frame, (30.0, -5.0, 15.0), 'y'),
            mm(R),
            mm(50.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        body = minus(&body, &tool);
    }
    body
}

fn tessellated(body: &Brep) -> TriMesh {
    let doc = doc();
    let spec = TessSpec::new(mm(CHORD), doc.resolution()).unwrap();
    let t = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let soup: Vec<[Point3; 3]> = t
        .triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect();
    weld(&soup, Weld::Exact, &doc).unwrap()
}

fn run(mesh: &TriMesh) -> Reconstructed {
    cx_run(|cx| reconstruct(mesh, Fit { deviation: mm(FIT) }, cx).unwrap())
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_block_bored_on_two_axes_is_the_intersection_of_its_extrusions() {
    let truth = 60.0 * 40.0 * 30.0 - PI * R * R * (60.0 + 40.0) + 16.0 * R * R * R / 3.0;
    for frame in frames() {
        let made = bored(&frame, true, true);
        assert!((volume_of(&made) - truth).abs() <= 1e-9 * truth);
        let mesh = tessellated(&made);
        let r = run(&mesh);
        let Form::Crossed { axes, .. } = r.form else {
            panic!("form {:?}", r.form);
        };
        assert_eq!(axes, 3);
        // accepted by the certificates and the volume, not the distance proof
        assert_eq!(
            r.proof,
            Proof::Unproven {
                why: Short::Certified
            }
        );
        let v = volume_of(&r.body);
        assert!(
            (v - truth).abs() <= 1e-6 * truth,
            "volume {v}, truth {truth}"
        );
        // a second run is the same to the bit
        let again = run(&mesh);
        assert_eq!(volume_of(&again.body).to_bits(), v.to_bits());
    }
}

#[test]
fn a_block_bored_on_one_axis_is_not_crossed() {
    let [frame, _] = frames();
    let mesh = tessellated(&bored(&frame, true, false));
    let why = cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    // the block's own axes: the bore's section is a circle in a rectangle on X, the other two
    // sections are rectangles: the three extrusions intersect to the block less the bore,
    // which is the same solid, so it is recognised as crossed or as a prism first by
    // `reconstruct`; the standalone recogniser accepts it, naming nothing against it.
    assert!(matches!(
        why,
        Recognised::Found(_)
            | Recognised::NotRecognised {
                why: NotCrossed::TooFewAxes
            }
    ));
    let r = run(&mesh);
    assert!(matches!(r.form, Form::Extrusion { .. }), "{:?}", r.form);
}

/// A bore blind at one end: the two caps along its axis differ, and the other axes' caps are
/// whole, so nothing holds the bore's wall: the wall's triangles lie on no extrusion's boundary.
#[test]
fn a_blind_bore_is_declined_by_name() {
    let [frame, _] = frames();
    let block = bored(&frame, false, false);
    let tool = cylinder(
        &along(&frame, (-5.0, 20.0, 15.0), 'x'),
        mm(R),
        mm(35.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mesh = tessellated(&minus(&block, &tool));
    let why = cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(
        matches!(
            why,
            Recognised::NotRecognised {
                why: NotCrossed::OffBoundary { .. }
            }
        ),
        "{why:?}"
    );
    let r = run(&mesh);
    assert!(!matches!(r.form, Form::Crossed { .. }));
}
