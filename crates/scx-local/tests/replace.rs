// Written for solidcorex. Apache-2.0.
//! `replace_faces` (research 78 LO3): closed-form volumes after a replacement, the result
//! held to the check by the test, and each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported, Replaced,
    replace_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Surface};

use core::f64::consts::PI;
use std::sync::Arc;

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame_at(z: f64, up: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn replace(b: &Brep, with: &[(FaceId, Surface)]) -> Result<Done<Replaced>, LocalError> {
    with_cx(|cx| replace_faces(b, with, cx))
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

/// The check's class, applied by the test (the operation does not run it).
fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A 10 x 10 x 10 block.
fn block() -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &frame_at(0.0, 1.0),
        [mm(10.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// A cylinder of radius 5 and height 10.
fn cylinder() -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(
        &frame_at(0.0, 1.0),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn plane(z: f64, up: f64) -> Surface {
    Surface::Plane(Plane::new(frame_at(z, up)))
}

#[test]
fn box_top_to_a_parallel_plane() {
    for d in [3.0, -4.0, 0.5] {
        let m = block();
        let done = replace(&m.body, &[(m.faces.top, plane(10.0 + d, 1.0))]).unwrap();
        close(vol(&done.body), 100.0 * (10.0 + d));
        assert_eq!(class(&done.body), Class::Solid);
        // The SSI calls: one per edge of the top; the vertex hits: one per corner.
        assert_eq!(done.report.work, 4 + 4, "work for d = {d}");
        assert_eq!(done.body.faces().len(), 6);
        assert_eq!(done.body.edges().len(), 12);
    }
}

#[test]
fn box_top_with_its_normal_turned_is_oriented_by_the_old_face() {
    let m = block();
    let done = replace(&m.body, &[(m.faces.top, plane(12.0, -1.0))]).unwrap();
    close(vol(&done.body), 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn box_top_and_a_side_together() {
    let m = block();
    let side = m.faces.sides[0];
    let s = m.body.face(side).unwrap().surface().clone();
    // The side moved out by 2 along its own normal.
    let Surface::Plane(p) = &s else { panic!() };
    let f = p.frame();
    let n = f.z().as_vec();
    let moved = Frame::new(f.origin() + n * 2.0, n, f.x().as_vec()).unwrap();
    let done = replace(
        &m.body,
        &[
            (m.faces.top, plane(13.0, 1.0)),
            (side, Surface::Plane(Plane::new(moved))),
        ],
    )
    .unwrap();
    close(vol(&done.body), 10.0 * 12.0 * 13.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_to_a_larger_radius() {
    for r in [7.5, 3.0] {
        let m = cylinder();
        let wall =
            Surface::Cylinder(Cylinder::new(frame_at(0.0, 1.0), mm(r), Sense::Forward).unwrap());
        let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
        close(vol(&done.body), PI * r * r * 10.0);
        assert_eq!(class(&done.body), Class::Solid);
        // Two rim sections; two vertex hits (the seam ruling on each cap).
        assert_eq!(done.report.work, 2 + 2, "work for r = {r}");
    }
}

#[test]
fn cylinder_cap_moved() {
    let m = cylinder();
    let done = replace(&m.body, &[(m.faces.top, plane(14.0, 1.0))]).unwrap();
    close(vol(&done.body), PI * 25.0 * 14.0);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn cylinder_wall_to_a_frustum() {
    // Radius 5 at z = 0 narrowing to 3 at z = 10.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.2);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let done = replace(&m.body, &[(m.faces.wall, wall)]).unwrap();
    let want = PI * 10.0 / 3.0 * (25.0 + 15.0 + 9.0);
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn own_surface_is_no_change() {
    let m = block();
    let own = m.body.face(m.faces.top).unwrap().surface().clone();
    let done = replace(&m.body, &[(m.faces.top, own)]).unwrap();
    assert_eq!(done.report.work, 0);
    close(vol(&done.body), 1000.0);
}

#[test]
fn top_below_the_bottom_does_not_close() {
    let m = block();
    let e = replace(&m.body, &[(m.faces.top, plane(-5.0, 1.0))]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::GapDoesNotClose { .. }
            ))
        ),
        "{e:?}"
    );
}

#[test]
fn cone_past_its_apex() {
    // Apex at z = 5, between the caps.
    let m = cylinder();
    let a = scx_num::fmath::atan(-1.0);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ConePastApex {
            face: m.faces.wall
        }))
    );
}

#[test]
fn cone_closing_the_top_rim() {
    // Apex exactly on the top cap: the top rim would shrink to a point.
    let m = cylinder();
    let a = scx_num::fmath::atan(-0.5);
    let wall = Surface::Cone(Cone::new(frame_at(0.0, 1.0), mm(5.0), a, Sense::Forward).unwrap());
    let e = replace(&m.body, &[(m.faces.wall, wall)]).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::ClosesBand { .. }))
        ),
        "{e:?}"
    );
}

#[test]
fn seam_on_a_plane_opens() {
    let m = cylinder();
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
    ));
    let e = replace(&m.body, &[(m.faces.wall, flat)]).unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::SeamOpens {
            face: m.faces.wall
        }))
    );
}

#[test]
fn a_nurbs_top_raised_is_the_taller_block() {
    // The top given the NURBS image of the plane z = 12 over [-20, 20]^2: its edges are
    // traced (the general method) and its pcurves fitted (LO3n).
    let m = block();
    let Surface::Plane(p) = plane(12.0, 1.0) else {
        panic!()
    };
    let over = Extent2d::from_intervals(
        Extent1d::new(-20.0, 20.0).unwrap(),
        Extent1d::new(-20.0, 20.0).unwrap(),
    );
    let n = Surface::Nurbs(Arc::new(p.to_nurbs(&over).unwrap()));
    let done = replace(&m.body, &[(m.faces.top, n)]).unwrap();
    close(vol(&done.body), 1200.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert!(done.report.work > 0);
}

/// A biquadratic Bezier patch over the square `[0, 10]^2` at height `h`: `x` and `y`
/// linear in `u` and `v`, and `z = h + c B1(u) B1(v)` with `B1(t) = 2t(1 - t)`, its middle
/// control point raised by `c`. It lies on the square's sides at `z = h`.
fn bump(h: f64, c: f64) -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { h + c } else { h };
            pts.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    let net = Net::new(3, 3, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

#[test]
fn a_bezier_top_adds_its_closed_form_volume() {
    // Over the unit square the bump's height above h integrates to c (1/3)^2: the block
    // gains 100 c / 9.
    let m = block();
    let c = 3.0;
    let done = replace(&m.body, &[(m.faces.top, bump(10.0, c))]).unwrap();
    close(vol(&done.body), 100.0 * (10.0 + c / 9.0));
    assert_eq!(class(&done.body), Class::Solid);
}

#[test]
fn a_bspline_face_replaced_by_its_parallel_copy_moves_the_volume_by_its_area() {
    // The bump top made first, then given its copy moved by d along z: the sides' edges
    // with it are met again, and the volume changes by the square's area times d.
    let m = block();
    let c = 3.0;
    let first = replace(&m.body, &[(m.faces.top, bump(10.0, c))]).unwrap();
    let before = vol(&first.body);
    for d in [2.0, -1.5] {
        let done = replace(&first.body, &[(m.faces.top, bump(10.0 + d, c))]).unwrap();
        close(vol(&done.body) - before, 100.0 * d);
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// The block with its x = 10 side on that plane's NURBS image over exactly the face's own
/// uv box: a surface that ends at the face's edges, fitted pcurves on it.
fn block_with_a_nurbs_side() -> (scx_make::Made<scx_make::BlockFaces>, Brep) {
    let m = block();
    let side = m.faces.sides[1];
    let face = m.body.face(side).unwrap();
    let s = face.surface().clone();
    let Surface::Plane(p) = &s else { panic!() };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let uvs: Vec<_> = face
        .uses()
        .map(|u| {
            s.invert(u.start().point(), None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .at
        })
        .collect();
    let over = Extent2d::from_intervals(
        Extent1d::hull(uvs.iter().map(|q| q.x)).unwrap(),
        Extent1d::hull(uvs.iter().map(|q| q.y)).unwrap(),
    );
    let n = Surface::Nurbs(Arc::new(p.to_nurbs(&over).unwrap()));
    let doc = Document::default();
    let mut d = m.body.edit();
    d.face_mut(side).unwrap().surface = n;
    d.write_pcurves_fitting(side, &doc, &mut budget, &stop)
        .unwrap();
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (m, b)
}

#[test]
fn a_nurbs_side_is_extended_to_meet_a_raised_top() {
    // The top raised to z = 13 leaves the side's NURBS domain (z up to 10): the side is
    // continued past it (LO1) and keeps the continued surface, its new edge on it.
    let (m, b) = block_with_a_nurbs_side();
    assert_eq!(class(&b), Class::Solid);
    let done = replace(&b, &[(m.faces.top, plane(13.0, 1.0))]).unwrap();
    close(vol(&done.body), 1300.0);
    assert_eq!(class(&done.body), Class::Solid);
    // Lowered to z = 7 the side's new edges stay on its own domain: it keeps its surface.
    let side = m.faces.sides[1];
    let lowered = replace(&b, &[(m.faces.top, plane(7.0, 1.0))]).unwrap();
    close(vol(&lowered.body), 700.0);
    assert_eq!(class(&lowered.body), Class::Solid);
    assert_eq!(
        lowered.body.face(side).unwrap().surface(),
        b.face(side).unwrap().surface()
    );
}

#[test]
fn a_kept_nurbs_side_is_continued_by_its_reach_and_the_move() {
    // Row PT80c, the pin's local_extension_reach: the top raised by h = 3 meets the side's
    // plane h past the old edge (reach h) and stands h off it (shift h), so the side is
    // continued 2h = 6 past its face's box on every side, at the plane net's constant
    // chord speed: over y and z from -6 to 16 (before: one domain width, -10 to 20).
    let (m, b) = block_with_a_nurbs_side();
    let side = m.faces.sides[1];
    let done = replace(&b, &[(m.faces.top, plane(13.0, 1.0))]).unwrap();
    let s = done.body.face(side).unwrap().surface().clone();
    let Surface::Nurbs(_) = &s else {
        panic!("{s:?}")
    };
    let d = s.domain();
    let (scx_num::domain::ParamDomain::Bounded(u), scx_num::domain::ParamDomain::Bounded(v)) =
        (d.u, d.v)
    else {
        panic!()
    };
    let corners = [
        s.point(scx_num::vector2d::Point2::new(u.min(), v.min())),
        s.point(scx_num::vector2d::Point2::new(u.max(), v.max())),
    ];
    let (lo, hi) = (
        corners[0]
            .y
            .min(corners[1].y)
            .min(corners[0].z.min(corners[1].z)),
        corners[0]
            .y
            .max(corners[1].y)
            .max(corners[0].z.max(corners[1].z)),
    );
    assert!(
        (lo + 6.0).abs() < 1e-9 && (hi - 16.0).abs() < 1e-9,
        "{corners:?}"
    );
}

#[test]
fn a_tangent_meet_at_a_half_cylinder_end_has_its_closed_form_volume() {
    // The +x side replaced by a cylinder about a y-parallel axis at x = z = 5 of radius 5:
    // tangent to the top and the bottom along x = 5. The tangent edges are the closed-form
    // lines; their vertices are placed where they cross the y sides. The block keeps
    // x < 5 and gains the half disc: 10 (50 + 25 pi / 2).
    let m = block();
    let side = m.faces.sides[1];
    let axis = Frame::new(
        Point3::new(5.0, 0.0, 5.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis, mm(5.0), Sense::Forward).unwrap());
    let done = replace(&m.body, &[(side, cyl)]).unwrap();
    close(vol(&done.body), 500.0 + 125.0 * PI);
    assert_eq!(class(&done.body), Class::Solid);
    for p in [Point3::new(5.0, 0.0, 10.0), Point3::new(5.0, 10.0, 0.0)] {
        assert!(done.body.vertices().any(|v| v.point().distance(p) <= 1e-9));
    }
}

#[test]
fn a_face_named_twice_is_refused() {
    let m = block();
    let e = replace(
        &m.body,
        &[
            (m.faces.top, plane(11.0, 1.0)),
            (m.faces.top, plane(12.0, 1.0)),
        ],
    )
    .unwrap_err();
    assert_eq!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::Repeated {
            face: m.faces.top
        }))
    );
}

#[test]
fn errors_are_the_crates_one_type_with_computed_kinds() {
    // A face the body does not hold is the crate's shared refusal, not a replace cause.
    let m = block();
    let nine = FaceId::from_raw(99);
    let e = replace(&m.body, &[(nine, plane(11.0, 1.0))]).unwrap_err();
    assert_eq!(e, LocalError::Refused(LocalRefusal::NoFace(nine)));
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A procedural top (a NURBS one is answered since LO3n).
    let e = replace(&m.body, &[(m.faces.top, extruded_plane(12.0))]).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(LocalError::Stopped.kind(), ErrorKind::Cancelled);
}

/// The plane `z = h` over `[-20, 20]^2` as a procedural surface: a line extruded.
fn extruded_plane(h: f64) -> Surface {
    let line =
        scx_curve::Line::new(Point3::new(-20.0, -20.0, h), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let e = scx_surface::Extrusion::new(
        &scx_curve::Curve::Line(line),
        Extent1d::new(0.0, 40.0).unwrap(),
        Vec3::new(0.0, 40.0, 0.0),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(scx_surface::Procedural::new(e).unwrap()))
}

#[test]
fn a_procedural_top_is_unsupported_by_name() {
    // The general method refuses procedural surfaces, so the replacement names the face
    // rather than guessing.
    let m = block();
    let s = extruded_plane(12.0);
    let top = m.faces.top;
    assert!(matches!(
        replace(&m.body, &[(top, s)]).unwrap_err(),
        LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Procedural { face }))
            if face == top
    ));
}

/// A lone 4 x 3 sheet in the plane z = 0, its corner at the origin.
fn lone_sheet() -> (Brep, FaceId) {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let pts = [
        Point2::new(0.0, 0.0),
        Point2::new(4.0, 0.0),
        Point2::new(4.0, 3.0),
        Point2::new(0.0, 3.0),
    ];
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let made =
        scx_make::sheet(&[region], &frame_at(0.0, 1.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let face = *made.faces.faces.first().unwrap();
    (made.body, face)
}

/// A lone sheet face given a plane parallel to its own, the same way round, moves onto it
/// whole (the pin's `a_lone_lamina_face` and `moved_surface_on_own_frame`): each corner
/// moved along the normal by the planes' distance, the area kept, nothing met again.
#[test]
fn a_lone_sheet_face_moves_onto_a_parallel_plane() {
    for d in [2.5, -1.0] {
        let (b, g) = lone_sheet();
        let done = replace(&b, &[(g, plane(d, 1.0))]).unwrap();
        assert_eq!(done.report.work, 0);
        assert_eq!(done.body.faces().len(), 1);
        assert_eq!(done.body.edges().len(), 4);
        let mut corners: Vec<[f64; 3]> = done
            .body
            .vertices()
            .map(|v| {
                let p = v.point();
                [p.x, p.y, p.z]
            })
            .collect();
        corners.sort_by(|p, q| p.partial_cmp(q).unwrap());
        assert_eq!(
            corners,
            vec![[0.0, 0.0, d], [0.0, 3.0, d], [4.0, 0.0, d], [4.0, 3.0, d]]
        );
        let a = scx_mass::area(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        close(a, 12.0);
    }
}

/// A lone sheet face given a plane turned the other way, or tilted, is not a move along its
/// normal: its open edges have no second face to meet the new plane with.
#[test]
fn a_lone_sheet_face_given_another_plane_is_refused() {
    let (b, g) = lone_sheet();
    let tilted = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    for s in [plane(1.0, -1.0), tilted] {
        assert!(matches!(
            replace(&b, &[(g, s)]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// A lone 4 x 3 sheet on a bilinear net in the plane z = 0, raised at its middle by `c`
/// (flat when `c` is zero): its corner at the origin.
fn lone_net_sheet(c: f64) -> (Brep, FaceId) {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { c } else { 0.0 };
            pts.push([2.0 * f64::from(i), 1.5 * f64::from(j), z]);
        }
    }
    let net = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    let made = with_cx(|cx| scx_make::nurbs_sheet(net, None, cx)).unwrap();
    (made.body, made.faces)
}

/// A lone sheet face on a flat net given a plane parallel to the net's, the same way round,
/// moves onto it whole (the pin's `net_moved_translation`): its corners moved along the
/// normal onto the plane, which the face now lies on, and its area kept.
#[test]
fn a_lone_sheet_face_on_a_flat_net_moves_onto_a_parallel_plane() {
    for d in [2.5, -1.0] {
        let (b, g) = lone_net_sheet(0.0);
        let done = replace(&b, &[(g, plane(d, 1.0))]).unwrap();
        assert_eq!(done.report.work, 0);
        assert_eq!(done.body.faces().len(), 1);
        let face = done.body.faces().next().unwrap();
        assert!(matches!(face.surface(), Surface::Plane(_)));
        let mut corners: Vec<[f64; 3]> = done
            .body
            .vertices()
            .map(|v| {
                let p = v.point();
                [p.x, p.y, p.z]
            })
            .collect();
        corners.sort_by(|p, q| p.partial_cmp(q).unwrap());
        assert_eq!(
            corners,
            vec![[0.0, 0.0, d], [0.0, 3.0, d], [4.0, 0.0, d], [4.0, 3.0, d]]
        );
        let a = scx_mass::area(
            &done.body,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        close(a, 12.0);
    }
}

/// A lone sheet face on a net that is not flat, or on a flat net given a plane turned the
/// other way, is not a move along a normal: still refused at its open edges.
#[test]
fn a_lone_sheet_face_on_a_curved_or_turned_net_is_refused() {
    for (c, up) in [(0.5, 1.0), (0.0, -1.0)] {
        let (b, g) = lone_net_sheet(c);
        assert!(matches!(
            replace(&b, &[(g, plane(1.0, up))]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// The plane through (0, 0, `d`) whose normal leans from z toward y by `tilt` radians.
fn leaning(d: f64, tilt: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, d),
            Vec3::new(0.0, scx_num::fmath::sin(tilt), scx_num::fmath::cos(tilt)),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ))
}

/// A lone sheet face, on a plane or a flat net, given a plane parallel to its own within the
/// resolution over the face (its normal off by rounding) is carried onto it: each corner
/// lies on the given plane within the resolution. Leaning by a thousandth over the 4 x 3
/// face, the plane is not parallel and is refused at the open edges.
#[test]
fn a_lone_sheet_face_given_a_plane_parallel_within_rounding_moves_onto_it() {
    let zone = Document::default().resolution().zone().mm();
    for (b, g) in [lone_sheet(), lone_net_sheet(0.0)] {
        let s = leaning(2.0, 1e-13);
        let Surface::Plane(p) = &s else {
            unreachable!()
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let done = replace(&b, &[(g, s.clone())]).unwrap();
        assert_eq!(done.body.faces().len(), 1);
        assert_eq!(done.body.vertices().count(), 4);
        for v in done.body.vertices() {
            assert!((v.point() - o).dot(n).abs() <= zone, "{:?}", v.point());
        }
        assert!(matches!(
            replace(&b, &[(g, leaning(2.0, 1e-3))]).unwrap_err(),
            LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::NonManifold { .. }))
        ));
    }
}

/// The square pyramid over `[-5, 5]^2` with its apex at `(0, 0, 10)`, its faces planes, or
/// with `nets` each side a bilinear net with its far side collapsed onto the apex (a pole),
/// as the pin's `bicubic_pyramid` makes its sides.
fn pyramid(nets: bool) -> Brep {
    use scx_make::loft::{Section, loft_hull_to_point};
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    let p = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
    let sq: Vec<Segment> = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let apex = Point3::new(0.0, 0.0, 10.0);
    let m = loft_hull_to_point(
        &Section::new(frame_at(0.0, 1.0), sq),
        apex,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    if !nets {
        return m.body;
    }
    let doc = Document::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let walls: Vec<FaceId> = m
        .body
        .faces()
        .filter(|f| f.uses().any(|u| u.start().point() == apex))
        .map(scx_brep::Face::id)
        .collect();
    let mut d = m.body.edit();
    for &w in &walls {
        let face = m.body.face(w).unwrap();
        // the base edge, in the face's loop order
        let base = face
            .uses()
            .find(|u| u.start().point() != apex && u.end().point() != apex)
            .unwrap();
        let (a, b) = (base.start().point(), base.end().point());
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = [a, apex, b, apex].map(|q| [q.x, q.y, q.z]).to_vec();
        let net = Net::new(2, 2, pts).unwrap();
        d.face_mut(w).unwrap().surface =
            Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        d.write_pcurves_fitting(w, &doc, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Row `LO15` (the pin's gen0091, `local_operation`'s
/// `a_pyramid_side_moved_past_its_apex_splits_it_on_the_planes_beside`): a pyramid's side
/// `2x + z = 10` moved `d` along its normal, to `2x + z = c` with `c = 10 + d sqrt(5)`.
/// The four sides no longer meet in one point: the apex splits into two vertices and a new
/// edge, on the two sides beside the moved one (`y = 0, z = 10`) moved out, on the moved
/// side and the one across from it moved in. The body is the convex solid of the five
/// planes, five faces, nine edges and six vertices, for the flat apex and for the net one,
/// whose kept sides beside the split continue as their planes (`continued_planes`): its
/// volume in closed form, the slice at
/// height `z` is `((c + 10 - 2z) / 2) (10 - z)`, up to `z = 10` moved out and to
/// `z = (c + 10) / 2` moved in, so with `a = c + 10` the volume is `25 a - 500 / 3` out and
/// `5 a^2 / 4 - a^3 / 48` in. Its corners are the planes' meets.
#[test]
fn a_pyramid_side_moved_past_its_apex_splits_the_apex_with_a_ridge() {
    for nets in [false, true] {
        pyramid_side_moved(&pyramid(nets), nets);
    }
}

fn pyramid_side_moved(b: &Brep, nets: bool) {
    let n = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let side = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                (u.start().point() - Point3::new(5.0, 0.0, 0.0))
                    .dot(n)
                    .abs()
                    <= 1e-12
            })
        })
        .unwrap()
        .id();
    for d in [1.0, -1.0] {
        let c = 10.0 + d * 5.0_f64.sqrt();
        let frame = Frame::new(
            Point3::new(5.0, 0.0, 0.0) + n * d,
            n,
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let done = replace(b, &[(side, Surface::Plane(Plane::new(frame)))]).unwrap();
        let out = &done.body;
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (5, 9, 6),
            "{nets} {d}"
        );
        assert_eq!(class(out), Class::Solid, "{nets} {d}");
        let a = c + 10.0;
        let want = if d > 0.0 {
            25.0 * a - 500.0 / 3.0
        } else {
            1.25 * a * a - a * a * a / 48.0
        };
        close(vol(out), want);
        // The top two corners: on the ridge `y = 0, z = 10` out, on `x = (c - 10) / 4,
        // z = (c + 10) / 2` in.
        let top: Vec<Point3> = if d > 0.0 {
            vec![
                Point3::new(0.0, 0.0, 10.0),
                Point3::new((c - 10.0) / 2.0, 0.0, 10.0),
            ]
        } else {
            let (x, z) = ((c - 10.0) / 4.0, a / 2.0);
            vec![
                Point3::new(x, -(10.0 - z) / 2.0, z),
                Point3::new(x, (10.0 - z) / 2.0, z),
            ]
        };
        for p in top {
            assert!(
                out.vertices().any(|v| v.point().distance(p) <= 1e-12),
                "{nets} {d}: no corner at {p:?}"
            );
        }
    }
}

/// The pin's gen0044 (`local_operation`'s
/// `a_pyramid_side_given_the_plane_through_its_edges_stays_sound`): a net pyramid's side
/// given the plane through its old edges moves nothing; its neighbours, nets with their
/// pole at the apex, continue as their planes, and the body keeps its five faces, eight
/// edges and five vertices and its volume, `1000 / 3`.
#[test]
fn a_net_pyramid_side_given_the_plane_through_its_edges_stays() {
    let b = pyramid(true);
    let n = Vec3::new(2.0, 0.0, 1.0) * (1.0 / 5.0_f64.sqrt());
    let side = b
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                (u.start().point() - Point3::new(5.0, 0.0, 0.0))
                    .dot(n)
                    .abs()
                    <= 1e-12
            })
        })
        .unwrap()
        .id();
    let frame = Frame::new(Point3::new(5.0, 0.0, 0.0), n, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let done = replace(&b, &[(side, Surface::Plane(Plane::new(frame)))]).unwrap();
    let out = &done.body;
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (5, 8, 5)
    );
    assert_eq!(class(out), Class::Solid);
    close(vol(out), 1000.0 / 3.0);
}
