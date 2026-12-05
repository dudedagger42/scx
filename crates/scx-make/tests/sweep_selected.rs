// Written for solidcorex. Apache-2.0.
//! `sweep_selected` truth: a body's own faces, edges and vertices swept one dimension higher
//! and kept in the body (the pin's `non_manifold_sweep` and
//! `non_manifold_rotational_sweep`). Counts are the pin's `issue_1462_sweep_attributes.rs`
//! (11 faces and 20 edges for a box with one face swept out of it, either way). Each size is
//! the closed form:
//!
//! - a face of area `A` slid by `v` across its plane fills `A |v . n|`;
//! - a `w x l` face turned a quarter turn about a line in its plane, at distances `r0..r1`,
//!   fills `pi / 4 (r1^2 - r0^2) l`;
//! - an edge of length `L` slid by `v` sweeps the parallelogram `|L x v|`;
//! - a vertex slid by `v` sweeps `|v|`, and one at distance `r` turned by `a` sweeps `r a`.
//!
//! The pin's refusals (not upstream) are typed: a face slid into its body, one kept in its
//! plane, an edge slid onto the body; and so are what this build does not sweep.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI, SQRT_2, TAU};

use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_make::{
    Motion, Selection, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, block, cylinder,
    sweep_selected,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn cube(side: f64) -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let s = Length::from_mm(side);
    block(&frame, [s, s, s], &mut cx).unwrap().body
}

fn run(body: &Brep, sel: &Selection<'_>, motion: &Motion) -> Result<Brep, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = sweep_selected(body, sel, motion, &mut cx)?;
    // The body's own faces and edges keep their identity (live, not removed nor split).
    let changes = done.changes();
    for f in body.faces() {
        let id = f.id();
        assert!(done.body.face(id).is_some(), "face {id:?} lost");
        assert!(!changes.faces.removed.contains(&id) && changes.faces.split_of(id).is_none());
    }
    for e in body.edges() {
        let id = e.id();
        assert!(done.body.edge(id).is_some(), "edge {id:?} lost");
        assert!(!changes.edges.removed.contains(&id) && changes.edges.split_of(id).is_none());
    }
    Ok(done.into_body())
}

fn accuracy() -> scx_mass::RelAccuracy {
    scx_mass::RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        accuracy(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn face_areas(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                accuracy(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn wire_lengths(b: &Brep) -> Vec<f64> {
    b.edges()
        .filter(|e| e.is_wire())
        .map(|e| {
            scx_mass::edge_length(e, accuracy(), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .collect()
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs().max(1.0),
        "got {got}, closed form {want}"
    );
}

/// The face whose plane has normal `±n` and holds the point at `d` along `n`.
fn face_on(b: &Brep, n: Vec3, d: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let o = p.frame().origin();
                z.cross(n).length() < 1e-12 && (Vec3::new(o.x, o.y, o.z).dot(n) - d).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The edge whose midpoint is `m`.
fn edge_at(b: &Brep, m: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            curve
                .point(0.5 * (interval.min() + interval.max()))
                .distance(m)
                < 1e-9
        })
        .unwrap()
        .id()
}

fn vertex_at(b: &Brep, p: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(p) < 1e-9)
        .unwrap()
        .id()
}

fn faces(f: &[FaceId]) -> Selection<'_> {
    Selection {
        faces: f,
        ..Selection::default()
    }
}

fn refusal(r: Result<Brep, SweepSolidError>) -> SweepSolidRefusal {
    match r {
        Err(SweepSolidError::Refused(why)) => why,
        other => panic!("not refused: {other:?}"),
    }
}

fn unsupported(r: Result<Brep, SweepSolidError>) -> SweepSolidUnsupported {
    match r {
        Err(SweepSolidError::Unsupported(why)) => why,
        other => panic!("not unsupported: {other:?}"),
    }
}

/// The pin's `linear_sweep_of_a_tagged_face_carries_its_origins`: a box's bottom face slid
/// out of it along its outward normal, 5 down: the box and the block as two solids sharing
/// the face, 11 faces and 20 edges.
#[test]
fn a_face_slid_out_of_its_box_is_a_block_beside_it() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let out = run(
        &b,
        &faces(&bottom),
        &Motion::Translate(Vec3::new(0.0, 0.0, -5.0)),
    )
    .unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(out.vertices().len(), 12);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + 500.0);
}

/// An oblique slide fills the oblique prism: area times the slide's part across the face.
#[test]
fn a_face_slid_obliquely_fills_its_oblique_prism() {
    let b = cube(10.0);
    let top = [face_on(&b, Vec3::Z, 10.0)];
    let out = run(
        &b,
        &faces(&top),
        &Motion::Translate(Vec3::new(3.0, -2.0, 4.0)),
    )
    .unwrap();
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + 100.0 * 4.0);
}

/// The pin's `revolve_of_a_tagged_face_carries_its_origins`: a 5-box's bottom face turned a
/// quarter turn out of the box about the line `y = -1, z = 0` (in the face's plane): the
/// quarter annulus `r` in `[1, 6]` over the face's 5 along the axis.
#[test]
fn a_face_turned_about_a_line_in_its_plane_is_a_quarter_ring() {
    let b = cube(5.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -1.0, 0.0),
        axis: Vec3::X,
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &faces(&bottom), &turn).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 125.0 + PI / 4.0 * (36.0 - 1.0) * 5.0);
}

/// An edge slid out of the box sweeps a parallelogram sheet hung on the box.
#[test]
fn an_edge_slid_out_of_its_box_hangs_a_face_on_it() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, -3.0, 4.0))).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 15);
    assert_eq!(solid_regions(&out), 1);
    close(volume(&out), 1000.0);
    close(face_areas(&out), 600.0 + 10.0 * 5.0);
}

/// A vertex slid sweeps a wire segment as long as the slide.
#[test]
fn a_vertex_slid_is_a_wire_of_the_slide() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(10.0, 10.0, 10.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(2.0, 3.0, 6.0))).unwrap();
    assert_eq!(out.faces().len(), 6);
    assert_eq!(out.vertices().len(), 9);
    let wires = wire_lengths(&out);
    assert_eq!(wires.len(), 1);
    close(wires[0], 7.0);
}

/// A vertex turned sweeps a wire arc: its distance from the axis times the angle.
#[test]
fn a_vertex_turned_is_a_wire_arc() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(10.0, 10.0, 10.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_3,
    };
    let out = run(&b, &sel, &turn).unwrap();
    let wires = wire_lengths(&out);
    assert_eq!(wires.len(), 1);
    close(wires[0], 200.0_f64.sqrt() * FRAC_PI_3);
}

#[test]
fn nothing_selected_is_refused_by_name() {
    let b = cube(10.0);
    let r = run(&b, &Selection::default(), &Motion::Translate(Vec3::Z));
    assert_eq!(refusal(r), SweepSolidRefusal::NothingSelected);
}

#[test]
fn a_face_not_in_the_body_is_refused_by_name() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let grown = run(
        &b,
        &faces(&bottom),
        &Motion::Translate(Vec3::new(0.0, 0.0, -5.0)),
    )
    .unwrap();
    let foreign: Vec<FaceId> = grown
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| b.face(f).is_none())
        .collect();
    let r = run(&b, &faces(&foreign[..1]), &Motion::Translate(Vec3::Z));
    assert!(matches!(refusal(r), SweepSolidRefusal::NotInBody { .. }));
}

/// The pin's `FaceSweptIntoBody`: the top face slid down into its box.
#[test]
fn a_face_slid_into_its_body_is_refused() {
    let b = cube(10.0);
    let top = face_on(&b, Vec3::Z, 10.0);
    let r = run(
        &b,
        &faces(&[top]),
        &Motion::Translate(Vec3::new(0.0, 0.0, -1.0)),
    );
    match refusal(r) {
        SweepSolidRefusal::IntoBody { face, depth } => {
            assert_eq!(face, top);
            close(depth, 1.0);
        }
        other => panic!("{other:?}"),
    }
}

/// A face slid along its plane, and the pin's `FaceTurnedInItsPlane`: a face turned about
/// its normal.
#[test]
fn a_face_kept_in_its_plane_is_refused() {
    let b = cube(10.0);
    let top = [face_on(&b, Vec3::Z, 10.0)];
    let slid = run(
        &b,
        &faces(&top),
        &Motion::Translate(Vec3::new(1.0, 2.0, 0.0)),
    );
    assert!(matches!(
        refusal(slid),
        SweepSolidRefusal::InItsPlane { .. }
    ));
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 0.5,
    };
    assert!(matches!(
        refusal(run(&b, &faces(&top), &turn)),
        SweepSolidRefusal::InItsPlane { .. }
    ));
}

/// The pin's `EdgeSweptOntoBody`: an edge slid into the box.
#[test]
fn an_edge_slid_onto_its_body_is_refused() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        ..Selection::default()
    };
    let r = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, 1.0, -1.0)));
    assert!(matches!(refusal(r), SweepSolidRefusal::OntoBody { .. }));
}

#[test]
fn a_vertex_on_the_axis_is_refused() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(0.0, 0.0, 0.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, -3.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &sel, &turn)),
        SweepSolidRefusal::OnAxis { .. }
    ));
}

/// Not built yet, by name: a face turned about an axis off its plane, a turned edge, and a
/// screw.
#[test]
fn what_is_not_swept_yet_is_named() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let off = Motion::Turn {
        origin: Point3::new(0.0, -1.0, -3.0),
        axis: Vec3::X,
        angle: -1.0,
    };
    assert!(matches!(
        unsupported(run(&b, &faces(&bottom), &off)),
        SweepSolidUnsupported::OffMeridian { .. }
    ));
    // The edge along y is skew to the axis along x: no plane through the axis holds it.
    let e = [edge_at(&b, Point3::new(10.0, 5.0, 10.0))];
    let sel = Selection {
        edges: &e,
        ..Selection::default()
    };
    assert!(matches!(
        unsupported(run(&b, &sel, &off)),
        SweepSolidUnsupported::TurnedEdge { .. }
    ));
    let screw = Motion::Screw {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
        pitch: 2.0,
    };
    assert_eq!(
        unsupported(run(&b, &faces(&bottom), &screw)),
        SweepSolidUnsupported::SelectionMotion
    );
}

fn edges(e: &[EdgeId]) -> Selection<'_> {
    Selection {
        edges: e,
        ..Selection::default()
    }
}

/// The faces' surfaces by kind, sorted, for the sheets' kinds.
fn kinds(b: &Brep) -> Vec<&'static str> {
    let mut k: Vec<_> = b
        .faces()
        .map(|f| match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere(_) => "sphere",
            Surface::Torus(_) => "torus",
            _ => "other",
        })
        .collect();
    k.sort_unstable();
    k
}

/// Two edges of the top face meeting at a corner, slid out together: one segment from the
/// corner bounds both sheets, and the corner selected too adds no wire (the pin sweeps each
/// vertex once).
#[test]
fn edges_slid_together_share_their_corners_path() {
    let b = cube(10.0);
    let e = [
        edge_at(&b, Point3::new(5.0, 0.0, 10.0)),
        edge_at(&b, Point3::new(0.0, 5.0, 10.0)),
    ];
    let v = [vertex_at(&b, Point3::new(0.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        vertices: &v,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(-3.0, -3.0, 4.0))).unwrap();
    assert_eq!(out.faces().len(), 8);
    assert_eq!(out.edges().len(), 12 + 3 + 2);
    assert_eq!(out.vertices().len(), 8 + 3);
    assert!(wire_lengths(&out).is_empty());
    close(volume(&out), 1000.0);
    // `|L x v|` each: `10 |(0, -4, -3)|` and `10 |(4, 0, 3)|`.
    close(face_areas(&out), 600.0 + 50.0 + 50.0);
}

/// A face and one of its edges slid together: the edge sweeps with the face, once.
#[test]
fn a_faces_own_edge_sweeps_with_it_once() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 0.0))];
    let sel = Selection {
        faces: &bottom,
        edges: &e,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, 0.0, -5.0))).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    close(volume(&out), 1500.0);
}

/// An edge turned about a parallel axis sweeps a strip of a cylinder: its length times the
/// arc, `10 * 5 * pi / 2`.
#[test]
fn an_edge_turned_about_a_parallel_axis_hangs_a_cylinder_strip() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 10.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 3);
    assert_eq!(out.vertices().len(), 8 + 2);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "cylinder").count(), 1);
    close(volume(&out), 1000.0);
    close(face_areas(&out), 600.0 + 25.0 * PI);
}

/// A whole turn sweeps the whole tube, its seam the edge itself: `2 pi r L` with
/// `r = 5 sqrt 2`, clear of the box.
#[test]
fn an_edge_turned_whole_is_a_tube_seamed_on_it() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 15.0),
        axis: Vec3::X,
        angle: TAU,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 2);
    assert_eq!(out.vertices().len(), 8);
    close(face_areas(&out), 600.0 + TAU * 5.0 * SQRT_2 * 10.0);
}

/// An edge from a point of the axis, square to it, sweeps a sector of a plane through its
/// pole: a quarter disc of radius 10 beside the top face.
#[test]
fn an_edge_square_to_the_axis_sweeps_a_sector() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 2);
    assert_eq!(out.vertices().len(), 8 + 1);
    close(face_areas(&out), 600.0 + 25.0 * PI);
}

/// An edge from a point of the axis, at 45 degrees to it, sweeps a sector of a cone from its
/// apex: a quarter of `pi r s` with `r = 5 sqrt 2`, `s = 10`.
#[test]
fn an_edge_leaning_from_the_axis_sweeps_a_cone_sector() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::new(1.0, 0.0, 1.0),
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "cone").count(), 1);
    close(face_areas(&out), 600.0 + PI * 5.0 * SQRT_2 * 10.0 / 4.0);
}

/// A cylinder's rim turned about a line in its plane, 6 from its centre, sweeps a quarter
/// of a ring torus: `2 pi r` carried `R pi / 2` (Pappus), `12 pi^2`.
#[test]
fn a_rim_turned_about_a_line_in_its_plane_sweeps_a_torus_patch() {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Along y from y = 0, the rim at y = 0 in the xz plane.
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let b = cylinder(&frame, Length::from_mm(2.0), Length::from_mm(8.0), &mut cx)
        .unwrap()
        .body;
    let rim = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.frame().origin().distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(6.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&[rim]), &turn).unwrap();
    assert_eq!(out.faces().len(), 4);
    assert_eq!(out.edges().len(), 3 + 2);
    assert_eq!(out.vertices().len(), 2 + 1);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "torus").count(), 1);
    close(face_areas(&out), before + 12.0 * PI * PI);
}

/// The pin's `RotOnCurve`: an edge along the axis, and a rim the axis crosses.
#[test]
fn an_edge_the_axis_meets_is_refused() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let along = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::X,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &along)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
    let across = Motion::Turn {
        origin: Point3::new(5.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &across)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
}

/// A whole turn of an edge square to the axis from a point on it sweeps the whole disc, the
/// edge a slit in it: `pi 10^2`. The disc's plane leans out of the box at the edge.
#[test]
fn an_edge_square_to_the_axis_turned_whole_is_a_disc() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::new(0.0, 1.0, -1.0),
        angle: TAU,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    close(face_areas(&out), 600.0 + 100.0 * PI);
}

/// The pin's `precise_area_holds_its_accuracy` turns box 5's bottom edges a quarter about z:
/// the edge along x from the axis sweeps the quarter disc that lies over the bottom face, in
/// its plane. The pin writes the two faces overlapping (`bug:edge-sweep-overlaps-its-own-face`);
/// here the sector cannot be ordered against the face it lies on, by name.
#[test]
fn an_edge_turned_over_its_own_face_is_refused() {
    let b = cube(5.0);
    let e = [edge_at(&b, Point3::new(2.5, 0.0, 0.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_2,
    };
    let r = run(&b, &edges(&e), &turn);
    assert!(
        matches!(
            r,
            Err(SweepSolidError::Boolean(
                scx_boolean::BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::NonManifold { .. }
                )
            ))
        ),
        "{r:?}"
    );
}
