// Written for solidcorex. Apache-2.0.
//! `tangent_all_along` against closed forms (research 74 §25, BW4): the pin's tangent-edge
//! cases, each judged against the dihedral angle the body's construction gives (not the
//! pin's output), and the refusals, budget and determinism.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common::nurbs_twin;

use std::f64::consts::{FRAC_PI_2, PI};

use along_common::{
    between, deg, doc, extrude_polygon, seams, span_of, stadium, tangency, tilted_sheet,
};
use scx_bodyq::{
    BodyqError, BodyqRefusal, Tangency, TubeRegularity, tangent_all_along, tube_regularity,
};
use scx_brep::{EdgeId, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

/// The pin's "smooth" angle: half a degree.
const SMOOTH: f64 = 0.5 * PI / 180.0;

/// Asserts the edge's angle is `want` to within `tol`: not tangent at `want - tol`, tangent
/// at `want + tol` (with a bound in between).
fn parts_by(body: &scx_brep::Brep, e: EdgeId, want: f64, tol: f64) {
    match tangency(body, e, want - tol) {
        Tangency::NotTangent { angle, .. } => {
            assert!(
                angle.lo <= want + tol && angle.hi >= want - tol,
                "{angle:?} vs {want}"
            );
        }
        other => panic!("{e}: at {} expected NotTangent, got {other:?}", want - tol),
    }
    match tangency(body, e, (want + tol).min(PI - 1e-15)) {
        Tangency::Tangent { bound } => {
            assert!(
                bound >= want - tol && bound <= want + tol,
                "{bound} vs {want}"
            );
        }
        other => panic!("{e}: at {} expected Tangent, got {other:?}", want + tol),
    }
}

#[test]
fn box_edges_are_square() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    assert_eq!(m.body.edges().len(), 12);
    for e in m.body.edges() {
        parts_by(&m.body, e.id(), FRAC_PI_2, 1e-12);
        assert!(matches!(
            tangency(&m.body, e.id(), SMOOTH),
            Tangency::NotTangent { .. }
        ));
    }
}

#[test]
fn wedge_prism_edges_turn_by_their_angles() {
    // an equilateral prism: walls 120 degrees apart, caps square to them
    let h = 3.0_f64.sqrt() * 5.0;
    let (body, f) = extrude_polygon(&[[0.0, 0.0], [10.0, 0.0], [5.0, h]], 6.0);
    for (i, &w) in f.walls[0].iter().enumerate() {
        let next = f.walls[0][(i + 1) % 3];
        for e in between(&body, w, next) {
            parts_by(&body, e, deg(120.0), 1e-12);
        }
        for cap in [f.start, f.end] {
            for e in between(&body, w, cap) {
                parts_by(&body, e, FRAC_PI_2, 1e-12);
            }
        }
    }
}

#[test]
fn thin_wedge_ridge_and_base() {
    // apex half-angle 2.5 degrees: the ridge turns by 175, each base edge by 92.5
    let half = deg(2.5);
    let tip = [0.0, 20.0];
    let x = 20.0 * fmath::tan(half);
    let (body, f) = extrude_polygon(&[[-x, 0.0], [x, 0.0], tip], 3.0);
    let [base, right, left] = [f.walls[0][0], f.walls[0][1], f.walls[0][2]];
    for e in between(&body, right, left) {
        parts_by(&body, e, deg(175.0), 1e-9);
    }
    for e in between(&body, base, right)
        .into_iter()
        .chain(between(&body, left, base))
    {
        parts_by(&body, e, deg(92.5), 1e-9);
    }
}

#[test]
fn cylinder_caps_are_square_and_the_seam_tangent() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    for cap in [f.bottom, f.top] {
        let es = between(&m.body, f.wall, cap);
        assert!(!es.is_empty());
        for e in es {
            parts_by(&m.body, e, FRAC_PI_2, 1e-9);
            assert!(matches!(
                tangency(&m.body, e, SMOOTH),
                Tangency::NotTangent { .. }
            ));
        }
    }
    let s = seams(&m.body);
    assert!(!s.is_empty());
    for e in s {
        assert_eq!(tangency(&m.body, e, 0.0), Tangency::Tangent { bound: 0.0 });
    }
}

#[test]
fn frustum_rims_turn_by_the_slant() {
    // radii 5 and 2 over height 4: the slant's normal is (4, 3) / 5
    let m = cone(
        &Frame::WORLD,
        [Length::from_mm(5.0), Length::from_mm(2.0)],
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    for e in between(&m.body, f.wall, f.bottom.unwrap()) {
        parts_by(&m.body, e, fmath::acos(-0.6), 1e-9);
    }
    for e in between(&m.body, f.wall, f.top.unwrap()) {
        parts_by(&m.body, e, fmath::acos(0.6), 1e-9);
    }
}

#[test]
fn shallow_frustum_by_its_slope() {
    // a frustum whose top rim turns by `a` from the top: tangent at any angle above `a`
    for a in [deg(1.0), deg(10.0), deg(45.0), deg(80.0)] {
        let h = 3.0 * fmath::tan(a);
        let m = cone(
            &Frame::WORLD,
            [Length::from_mm(5.0), Length::from_mm(2.0)],
            Length::from_mm(h),
            &doc(),
        )
        .unwrap();
        let f = m.faces;
        // top normal z, the wall's (h, 3) / |(h, 3)| in (radial, z): the angle is atan(h / 3)
        let want = fmath::atan2(h, 3.0);
        for e in between(&m.body, f.wall, f.top.unwrap()) {
            parts_by(&m.body, e, want, 1e-9);
            let verdict = tangency(&m.body, e, SMOOTH);
            assert!(
                matches!(verdict, Tangency::NotTangent { .. }),
                "{a}: {verdict:?}"
            );
        }
    }
}

#[test]
fn oblique_wall_angle_varies_along() {
    // a cylinder tilted 30 degrees, cut by z = 0: along the ellipse the wall meets the plane
    // between 60 and 120 degrees
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    parts_by(&body, rim, deg(120.0), 1e-6);
    for (theta, want) in [
        (125.0, true),
        (119.0, false),
        (90.0, false),
        (60.0, false),
        (59.0, false),
    ] {
        let got = tangency(&body, rim, deg(theta));
        assert_eq!(
            matches!(got, Tangency::Tangent { .. }),
            want,
            "{theta}: {got:?}"
        );
    }
}

#[test]
fn stadium_line_arc_edges_are_tangent() {
    let (body, f) = stadium();
    let walls = &f.walls[0];
    for (i, &w) in walls.iter().enumerate() {
        let next = walls[(i + 1) % walls.len()];
        for e in between(&body, w, next) {
            match tangency(&body, e, SMOOTH) {
                Tangency::Tangent { bound } => assert!(bound < 1e-9, "{bound}"),
                other => panic!("{e}: {other:?}"),
            }
        }
        for cap in [f.start, f.end] {
            for e in between(&body, w, cap) {
                parts_by(&body, e, FRAC_PI_2, 1e-9);
            }
        }
    }
}

#[test]
fn kinked_walls_by_their_kink() {
    // two walls 0.3 degrees apart
    let k = deg(0.3);
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0 * fmath::tan(k)],
            [20.0, 10.0],
            [0.0, 10.0],
        ],
        2.0,
    );
    let es = between(&body, f.walls[0][0], f.walls[0][1]);
    assert_eq!(es.len(), 1);
    let e = es[0];
    assert!(matches!(
        tangency(&body, e, SMOOTH),
        Tangency::Tangent { .. }
    ));
    assert!(matches!(
        tangency(&body, e, deg(0.2)),
        Tangency::NotTangent { .. }
    ));
    let (lo, hi) = span_of(&body, e);
    match tangency(&body, e, k) {
        Tangency::Undecided { at, angle } => {
            assert!(at > lo && at < hi);
            assert!(angle.lo <= k && angle.hi >= k, "{angle:?}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn closed_surface_seams_are_tangent() {
    let s = sphere(&Frame::WORLD, Length::from_mm(2.0), &doc()).unwrap();
    let t = torus(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(1.5),
        &doc(),
    )
    .unwrap();
    let c = cone(
        &Frame::WORLD,
        [Length::from_mm(3.0), Length::from_mm(0.0)],
        Length::from_mm(4.0),
        &doc(),
    )
    .unwrap();
    for body in [&s.body, &t.body, &c.body] {
        let es = seams(body);
        assert!(!es.is_empty());
        for e in es {
            assert_eq!(tangency(body, e, 0.0), Tangency::Tangent { bound: 0.0 });
        }
    }
}

#[test]
fn refusals() {
    let m = block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc()).unwrap();
    let e = m.body.edges().next().unwrap().id();
    let run = |b: &scx_brep::Brep, e, a| {
        tangent_all_along(b, e, a, &mut Budget::unlimited(), &Stop::new())
    };
    for bad in [-1.0, f64::NAN, f64::INFINITY, PI, 4.0] {
        assert_eq!(
            run(&m.body, e, bad),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance)),
            "{bad}"
        );
    }
    let gone = EdgeId::from_raw(999);
    assert_eq!(
        run(&m.body, gone, SMOOTH),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(gone)
        }))
    );
    let (sheet, rim) = tilted_sheet(deg(30.0), 2.0);
    let open = sheet
        .edges()
        .find(|x| x.fins().len() == 1)
        .map(scx_brep::Edge::id)
        .unwrap();
    assert_eq!(
        run(&sheet, open, SMOOTH),
        Err(BodyqError::Refused(BodyqRefusal::OneSided { edge: open }))
    );
    assert!(run(&sheet, rim, SMOOTH).is_ok());
}

#[test]
fn a_nurbs_face_meets_its_plane_at_its_slope() {
    // the patch rises at 45 degrees from the floor's edge, its natural normal
    // (0, -1, -1) / sqrt 2; the finished sheet runs it coherently with the floor, its normal
    // turned to (0, 1, 1) / sqrt 2, 45 degrees from the floor's +z (the analytic faces' rule)
    let (body, e, _) = along_common::nurbs_meets_plane();
    parts_by(&body, e, 0.25 * PI, 1e-9);
}

#[test]
fn a_nurbs_twin_box_is_square() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    let twin = nurbs_twin(&m.body);
    for e in twin.edges() {
        parts_by(&twin, e.id(), FRAC_PI_2, 1e-9);
    }
}

#[test]
fn a_nurbs_twin_cylinder_has_square_caps_and_a_tangent_seam() {
    // the twin's wall is a rational net: its normal along the caps' circles and the seam
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let twin = nurbs_twin(&m.body);
    let f = m.faces;
    for cap in [f.bottom, f.top] {
        let es = between(&twin, f.wall, cap);
        assert!(!es.is_empty());
        for e in es {
            parts_by(&twin, e, FRAC_PI_2, 1e-9);
        }
    }
    let s = seams(&twin);
    assert!(!s.is_empty());
    for e in s {
        match tangency(&twin, e, 1e-6) {
            Tangency::Tangent { bound } => assert!(bound < 1e-9, "{bound}"),
            other => panic!("{e}: {other:?}"),
        }
    }
}

#[test]
fn a_nurbs_twin_stadium_is_tangent_where_its_lines_meet_its_arcs() {
    // tangent to a micro-radian on a modest budget: the normals are Taylor models along the
    // pcurves, so the bound falls with the piece faster than its width
    let (body, f) = stadium();
    let twin = nurbs_twin(&body);
    let walls = &f.walls[0];
    for (i, &w) in walls.iter().enumerate() {
        let next = walls[(i + 1) % walls.len()];
        for e in between(&twin, w, next) {
            let mut budget = Budget::new(10_000);
            match tangent_all_along(&twin, e, 1e-6, &mut budget, &Stop::new()) {
                Ok(Tangency::Tangent { bound }) => assert!(bound < 1e-9, "{bound}"),
                other => panic!("{e}: {other:?}"),
            }
        }
        for cap in [f.start, f.end] {
            for e in between(&twin, w, cap) {
                parts_by(&twin, e, FRAC_PI_2, 1e-9);
            }
        }
    }
}

#[test]
fn nurbs_edge_curve_between_planes() {
    // a NURBS curve with interior knots, along the crease of two planes 90 degrees apart
    let (body, e) = along_common::nurbs_crease();
    parts_by(&body, e, FRAC_PI_2, 1e-9);
}

#[test]
fn budget_and_stop() {
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    let mut tiny = Budget::new(3);
    assert!(matches!(
        tangent_all_along(&body, rim, deg(121.0), &mut tiny, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        tangent_all_along(&body, rim, deg(121.0), &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
}

#[test]
fn deterministic() {
    let (body, rim) = tilted_sheet(deg(30.0), 2.0);
    let go = || {
        let mut b = Budget::unlimited();
        let t = tangent_all_along(&body, rim, deg(121.0), &mut b, &Stop::new()).unwrap();
        (t, b.used())
    };
    let first = go();
    assert!(matches!(first.0, Tangency::Tangent { .. }));
    for _ in 0..3 {
        assert_eq!(go(), first);
    }
}

/// [`tube_regularity`] of `e` at radius `d`.
fn tube(body: &scx_brep::Brep, e: EdgeId, d: f64, outward: bool) -> TubeRegularity {
    tube_regularity(body, e, d, outward, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_rims_tube_folds_past_its_radius_on_the_axis_side_only() {
    // The pin's #13685 truths on a cylinder r 3: a rim's curvature vector points at the axis
    // with length 1/3. Into the body (the arc from the wall's inward normal to the cap's),
    // max u . k is 1/3, so the tube is regular below d = 3 and folds past it; out of it the
    // arc faces away from the axis, max u . k is 0, and it never folds. The seam is
    // straight: k = 0. The same on the NURBS twin, its normals read through the uses.
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let f = m.faces;
    let twin = nurbs_twin(&m.body);
    for body in [&m.body, &twin] {
        for cap in [f.bottom, f.top] {
            for e in between(body, f.wall, cap) {
                assert_eq!(tube(body, e, 2.9, false), TubeRegularity::Regular);
                assert_eq!(tube(body, e, 3.5, true), TubeRegularity::Regular);
                assert_eq!(tube(body, e, 100.0, true), TubeRegularity::Regular);
                match tube(body, e, 3.5, false) {
                    TubeRegularity::Folds { largest } => {
                        // The sizing names a radius proved regular, short of 3.
                        let r = largest.expect("a regular radius named");
                        assert!(r < 3.0 && r > 1.5, "{r}");
                        assert_eq!(tube(body, e, r, false), TubeRegularity::Regular);
                    }
                    v => panic!("rim at 3.5 inward: {v:?}"),
                }
            }
        }
        for e in seams(body) {
            assert_eq!(tube(body, e, 50.0, false), TubeRegularity::Regular);
        }
    }
    let e = between(&m.body, f.wall, f.top)[0];
    for d in [0.0, -1.0, f64::NAN] {
        assert_eq!(
            tube_regularity(&m.body, e, d, true, &mut Budget::unlimited(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::BadOption { name: "d" }))
        );
    }
    let ghost = EdgeId::from_raw(999);
    assert_eq!(
        tube_regularity(
            &m.body,
            ghost,
            1.0,
            true,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(ghost)
        }))
    );
}
