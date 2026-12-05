// Written for solidcorex. Apache-2.0.
//! The roll-on past a smooth seam (row `BL47b`) on a part made here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendFace, Chamfer, FaceEnd, InsertError, Overflow, Plan, Rib, Size, blend, faces,
    plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .filter_map(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                Some(((curve.point(interval.mid()) - at).length(), e.id()))
            } else {
                None
            }
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).unwrap().done.body
}

fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A rib's two end points.
fn rib_ends(rib: &Rib) -> [Point3; 2] {
    let over = rib.over();
    [rib.curve().point(over.min()), rib.curve().point(over.max())]
}

/// Whether two ribs end at the same two points, in either order.
fn same_ends(a: &Rib, b: &Rib) -> bool {
    let ([a0, a1], [b0, b1]) = (rib_ends(a), rib_ends(b));
    let near = |p: Point3, q: Point3| (p - q).length() <= 1e-6;
    (near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0))
}

/// The faces on `e`.
fn faces_on(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edges()
        .find(|x| x.id() == e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .collect()
}

/// A prism whose oblique wall's top edge is rounded r 3, the round then given as NURBS, and
/// the front face's top edge, the front round's edge and the front wall edge asked r 1. The
/// round's axis runs oblique to the front plane, so the top edge's ball leaves the top across
/// the smooth seam before the join. Nothing stands between the two links past the crossing:
/// B7 ends at the crossing and B8 runs back to the section there, one face on the front plane
/// and the round, as the pin's Join puts them (rows `BL47b`, `PF1017`; the pin builds the
/// part with the round a cylinder in ten faces, as here).
#[test]
fn a_front_edge_meets_the_round_at_the_seam_crossing() {
    let body = prism(&[[0.0, 0.0], [20.0, 0.0], [16.0, 10.0], [0.0, 10.0]], 10.0);
    let body = rounded(&body, vec![edge_at(&body, [18.0, 5.0, 10.0])], 3.0);
    let round = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, round);
    let e7 = edge_at(&body, [5.0, 0.0, 10.0]);
    let e9 = edge_at(&body, [20.0, 0.0, 3.0]);
    let (f7, f9) = (faces_on(&body, e7), faces_on(&body, e9));
    let front = *f7.iter().find(|f| f9.contains(f)).unwrap();
    let top = *f7.iter().find(|f| **f != front).unwrap();
    let on = |e: &scx_brep::Edge<'_, _>, a: FaceId, b: FaceId| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.contains(&a) && fs.contains(&b)
    };
    let e8 = body.edges().find(|e| on(e, round, front)).unwrap().id();
    // the smooth seam between the top and the round: a line at z = 10
    let seam = body.edges().find(|e| on(e, round, top)).unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("the seam is a curve")
    };
    let (s0, s1) = (curve.point(interval.min()), curve.point(interval.max()));

    let ask = BlendAsk {
        edges: vec![e7, e8, e9],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let mut budget = Budget::new(10_000_000);
    let plan = plan(
        &body,
        core::slice::from_ref(&ask),
        mm(1e-4),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let made: Vec<BlendFace> = faces(
        &body,
        &plan,
        0,
        mm(1e-4),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let rides = |f: &BlendFace, s: FaceId| f.rails().iter().any(|r| r.face() == s);
    // no piece of B7 rides the round
    assert!(!made.iter().any(|f| f.edge() == e7 && rides(f, round)));
    let b7 = made.iter().find(|f| f.edge() == e7).unwrap();
    assert!(rides(b7, top));
    let b8 = made.iter().find(|f| f.edge() == e8).unwrap();
    let join_rib = |f: &BlendFace| -> Vec<Rib> {
        f.ends()
            .iter()
            .filter_map(|x| match x {
                FaceEnd::Join { rib, .. } => Some(rib.clone()),
                _ => None,
            })
            .collect()
    };
    // B7 ends at the crossing on B8's section there
    let (b7_join, b8_join) = (join_rib(b7), join_rib(b8));
    let end = b7_join
        .iter()
        .find(|x| b8_join.iter().any(|y| same_ends(x, y)))
        .unwrap();
    // closed form: that section's ball touches the front plane (y = 0) and touches the top
    // on the seam line, where the top and the round share their tangent plane
    let [a, b] = rib_ends(end);
    let (on_front, on_top) = if a.y.abs() < b.y.abs() {
        (a, b)
    } else {
        (b, a)
    };
    assert!(on_front.y.abs() <= 1e-6, "{on_front:?}");
    assert!((on_top.z - 10.0).abs() <= 1e-6, "{on_top:?}");
    let along = (s1 - s0) * (1.0 / (s1 - s0).length());
    let off = (on_top - s0) - along * (on_top - s0).dot(along);
    assert!(off.length() <= 1e-4, "{off:?}");
    // the ball's centre is 1 from the front and 1 below the top: the rib is a quarter
    // circle of radius 1, so its ends are sqrt 2 apart
    assert!(((on_top - on_front).length() - 2f64.sqrt()).abs() <= 1e-6);
    let out = inserted(&body, &ask).unwrap();
    let counts = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    assert_eq!(counts, [10, 22, 14]);
}

/// The block whose side wall is off square by `lean` mm over its width of 10, the edge between
/// that wall and the top rounded r 3: the round's two smooth edges run square to the front
/// plane at no lean, and cross it at a slant at any other.
fn leaning(lean: f64) -> Brep {
    let body = prism(
        &[[0.0, 0.0], [20.0, 0.0], [20.0 - lean, 10.0], [0.0, 10.0]],
        10.0,
    );
    let top = edge_at(&body, [20.0 - 0.5 * lean, 5.0, 10.0]);
    rounded(&body, vec![top], 3.0)
}

/// Chamfers of 1 along the front's edge at the top, at the round and at the wall, those of the
/// three that `which` names.
fn front(body: &Brep, which: &[usize]) -> BlendAsk {
    let s = 3.0 * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let at = [
        [8.5, 0.0, 10.0],
        [20.0 - s, 0.0, 10.0 - s],
        [20.0, 0.0, 3.5],
    ];
    BlendAsk {
        edges: which.iter().map(|&i| edge_at(body, at[i])).collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    }
}

/// The runs of `plan` whose crossings did not settle.
fn unsettled(plan: &Plan) -> Vec<usize> {
    let run = |o: &Overflow| match o {
        Overflow::Unsettled { run, .. } => Some(*run),
        _ => None,
    };
    plan.overflows().iter().filter_map(run).collect()
}

fn planned(body: &Brep, ask: &BlendAsk) -> Plan {
    planned_at(body, ask, mm(1e-4))
}

/// The plan at `tolerance`; [`blend`] plans at the body's approximation tolerance.
fn planned_at(body: &Brep, ask: &BlendAsk, tolerance: Length) -> Plan {
    let mut budget = Budget::new(10_000_000);
    plan(
        body,
        core::slice::from_ref(ask),
        tolerance,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

fn inserted(body: &Brep, ask: &BlendAsk) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, core::slice::from_ref(ask), &mut cx)?.done.body;
    let class = scx_check::check(&out, &mut cx, scx_check::Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, scx_check::Class::Solid);
    scx_check::contract(&out, &mut cx, scx_check::Contacts::Refused).unwrap();
    Ok(out)
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Two of the three edges alone end at a smooth vertex, the third edge running on from them.
/// The cap square to the edge there is built where each of its new edges is on its support
/// (row `PF939`): with the top's edge and the round's, the cap cuts the round's cylinder along
/// its ruling. The top's rail crosses onto the round before the join, and the links meet at
/// that crossing's section (row `PF1017`): the faces, edges and vertices are the pin's
/// (10/22/14).
#[test]
fn two_edges_end_on_a_cap_that_cuts_the_round_along_its_ruling() {
    for (lean, off) in [(4.0, 11.729_084_213), (0.1, 10.617_862_869)] {
        for which in [[0, 1], [1, 0]] {
            let body = leaning(lean);
            let out = inserted(&body, &front(&body, &which)).unwrap();
            let got = vol(&body) - vol(&out);
            assert!((got - off).abs() < 5e-9, "{lean} {which:?}: {got}");
            assert!(scx_brep::op::sampled_warnings(&out).is_empty(), "{lean}");
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (10, 22, 14), "{lean} {which:?}");
        }
    }
}

/// With the top's edge and the round's at a lean outward, the round's rail on its cylinder
/// crosses the smooth edge onto the top just past the join, and the wall's smooth edge at the
/// cap: the chain ends there, and the links meet at the join's crossing all the same (rows
/// `PF973`, `PF1017`): the plan reads no crossing at the join, and the faces, edges and
/// vertices are the pin's (10/22/14), the top's chamfer and its run past the join one face.
#[test]
fn a_join_meets_at_its_crossing_where_the_run_ends_on_a_cap() {
    for (lean, off) in [(-4.0, 9.862_417_547), (-0.1, 10.571_196_203)] {
        for which in [[0, 1], [1, 0]] {
            let body = leaning(lean);
            let ask = front(&body, &which);
            let plan = planned(&body, &ask);
            assert_eq!(unsettled(&plan), [1], "{lean} {which:?}");
            let read = plan.chains()[0].leaves()[1]
                .iter()
                .filter(|l| l.smooth() && l.end() == 0)
                .count();
            assert_eq!(read, 0, "{lean} {which:?}");
            let out = inserted(&body, &ask).unwrap();
            let got = vol(&body) - vol(&out);
            assert!((got - off).abs() < 5e-9, "{lean} {which:?}: {got}");
            assert!(scx_brep::op::sampled_warnings(&out).is_empty(), "{lean}");
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (10, 22, 14), "{lean} {which:?}");
        }
    }
}

/// The area of `out`'s faces on surfaces none of `body`'s faces has: the faces a blend made.
pub(crate) fn new_area(body: &Brep, out: &Brep) -> f64 {
    let old: Vec<&Surface> = body.faces().map(scx_brep::Face::surface).collect();
    (out.faces())
        .filter(|f| !old.contains(&f.surface()))
        .map(|f| {
            scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// `body` moved by `place`, rigidly: turned, or mirrored.
fn placed(body: &Brep, place: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(place, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// With the round's edge and the wall's at a lean, the cap square to the round's edge at the
/// top cuts the cylinder at a slant (row `PF973`): each rail stops where it crosses that plane
/// (as row `PF922`'s end plane), the round cut by it is the rib, and the spoke on the cylinder
/// is the ellipse the plane cuts. The pin takes off the same in the same faces (10/22/14),
/// in either order, the block turned or mirrored.
#[test]
fn a_cap_cuts_the_round_at_a_slant_on_the_plane_square_to_its_edge() {
    let places = [
        Affine::IDENTITY,
        Affine::rotation(Point3::new(3.0, -2.0, 1.5), Vec3::new(1.0, 2.0, -0.7), 0.7).unwrap(),
        Affine::reflection(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.2, 0.0)).unwrap(),
    ];
    for (lean, off) in [(4.0, 4.865_190_498), (0.1, 5.578_444_050)] {
        for place in &places {
            for which in [[1, 2], [2, 1]] {
                let flat = leaning(lean);
                let ask = front(&flat, &which);
                let at: Vec<Point3> = (ask.edges.iter())
                    .map(|&e| {
                        let g = flat.edge(e).unwrap();
                        place.apply(g.start().point().midpoint(g.end().point()))
                    })
                    .collect();
                let body = placed(&flat, place);
                let mid = |e: EdgeId| {
                    let g = body.edge(e).unwrap();
                    g.start().point().midpoint(g.end().point())
                };
                let edges = (at.iter())
                    .map(|&p| {
                        body.edges()
                            .map(scx_brep::Edge::id)
                            .find(|&e| mid(e).distance(p) < 1e-6)
                            .unwrap()
                    })
                    .collect();
                let ask = BlendAsk { edges, ..ask };
                let out = inserted(&body, &ask).unwrap();
                let got = vol(&body) - vol(&out);
                // The pin's volume, within what the faces claim: every face of the result is
                // within the body's resolution of its surface, so the volume taken off is
                // within the resolution times the area of the faces the blend made. The
                // marched curves' longer proved spans (row `PF968`) spread the placements by
                // up to about 2.3e-7 against the pin's 5e-9; row `PF1009` restores the tight
                // bound.
                let bound = out.resolution().zone().mm() * new_area(&body, &out);
                assert!(
                    (got - off).abs() <= bound,
                    "{lean} {which:?}: {got} {bound}"
                );
                assert!(scx_brep::op::sampled_warnings(&out).is_empty(), "{lean}");
                let counts = (
                    out.faces().count(),
                    out.edges().count(),
                    out.vertices().count(),
                );
                assert_eq!(counts, (10, 22, 14), "{lean} {which:?}");
            }
        }
    }
}
/// With the round's edge and the wall's at a lean outward, the round's rail on its cylinder
/// crosses the smooth edge onto the top before the cap's plane, square to the edge at the
/// vertex: the ball rolls on over it, and the chamfer runs on over the top to that plane (row
/// `PF1002`, the pin's rollover before an End at a smooth vertex). The pin takes off the same,
/// in the same faces (11/25/16): the run on the round to the crossing and its piece on the top
/// past it.
#[test]
fn a_cap_past_the_rails_smooth_crossing_rolls_on_over_the_top() {
    for (lean, off) in [(-4.0, 6.437_879_876), (-0.1, 5.610_321_814)] {
        for which in [[1, 2], [2, 1]] {
            let body = leaning(lean);
            let ask = front(&body, &which);
            assert!(
                planned(&body, &ask).overflows().is_empty(),
                "{lean} {which:?}"
            );
            let out = inserted(&body, &ask).unwrap();
            let got = vol(&body) - vol(&out);
            assert!((got - off).abs() < 5e-9, "{lean} {which:?}: {got}");
            assert!(scx_brep::op::sampled_warnings(&out).is_empty(), "{lean}");
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (11, 25, 16), "{lean} {which:?}");
        }
    }
}

/// At a lean of 1e-5 the top's edge and the round's turn by 1e-5 rad at their joint, under
/// the pin's 10 degrees (`sm_TestG1Continuity`), so the three edges are one chain (row
/// `PF979`; before it they were two, whose runs did not settle at the turn, refused). Built,
/// with no unsettled crossing, taking off what the lean says (as
/// [`a_smooth_crossing_onto_the_next_links_face_is_read_on_either_side_of_the_join`]) to the
/// body's approximation tolerance over the chamfer's faces, each `sqrt 2` wide along the top
/// (20), the round (`3 pi / 2`) and the wall (10). It is 1.7e-5 off here; a lean of 1e-3 is
/// 2.6e-8 off.
#[test]
fn a_turn_under_the_pins_tolerance_runs_on_as_one_chain() {
    let taken = |lean: f64| {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        assert!(unsettled(&planned(&body, &ask)).is_empty(), "{lean}");
        vol(&body) - vol(&inserted(&body, &ask).unwrap())
    };
    let square = taken(0.0);
    for lean in [1e-5, -1e-5] {
        let approx = leaning(lean).resolution().approx().mm();
        let bound = approx * core::f64::consts::SQRT_2 * (30.0 + 1.5 * core::f64::consts::PI);
        let off = taken(lean) - (square - lean / 60.0);
        assert!(off.abs() <= bound, "{lean}: {off} over {bound}");
    }
}

/// A rail that crosses the smooth edge onto the next link's face before the links meet: the
/// top's link at a lean inward, the round's at one outward. At no lean the rails cross at the
/// join. A lean `l` shortens the chamfer on the top by `l / 10` of the depth, whose mean over
/// the section is a third, so the volume taken off falls by `l / 60` and a term in `l`
/// squared. Nothing stands between the two links past the crossing: the links meet at the
/// crossing's section, as the pin's Join puts them, however far from the join it is, and no
/// roll-on piece is built (rows `PF528`, `PF1006`, `PF1017`). The faces, edges and vertices
/// are the pin's (10/22/14) at every lean, rounds of 1 as chamfers, and the plan reads no
/// crossing at the join. At a lean of 3e-5 outward the crossing is 3e-6 from the join, inside
/// the tolerance, and no crossing is read: the front plane cuts the round at the
/// approximation tolerance, under the bound [`a_turn_under_the_pins_tolerance_runs_on_as_one_chain`]
/// holds (3.5e-6 off here; the pin is 7.5e-6 off).
#[test]
fn a_smooth_crossing_onto_the_next_links_face_meets_at_its_section() {
    let counted = |body: &Brep, ask: &BlendAsk| {
        let out = inserted(body, ask).unwrap();
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        (counts, vol(body) - vol(&out))
    };
    let taken = |lean: f64| {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        let plan = planned_at(&body, &ask, body.resolution().approx());
        assert!(
            plan.overflows().is_empty(),
            "{lean}: {:?}",
            plan.overflows()
        );
        let read: Vec<usize> = (plan.chains()[0].leaves().iter())
            .map(|l| l.iter().filter(|x| x.smooth()).count())
            .collect();
        assert_eq!(read, [0; 3], "{lean}");
        let (counts, taken) = counted(&body, &ask);
        assert_eq!(counts, [10, 22, 14], "{lean}");
        taken
    };
    let square = taken(0.0);
    for l in [4.0, 1e-1, 1e-2, 1e-3, 3e-4, 1e-4] {
        for lean in [l, -l] {
            let off = taken(lean) - (square - lean / 60.0);
            assert!(off.abs() <= 0.03 * lean * lean + 1e-9, "{lean}: {off}");
        }
    }
    let approx = leaning(3e-5).resolution().approx().mm();
    let bound = approx * core::f64::consts::SQRT_2 * (30.0 + 1.5 * core::f64::consts::PI);
    for lean in [3e-5, -3e-5] {
        let off = taken(lean) - (square - lean / 60.0);
        assert!(off.abs() <= bound, "{lean}: {off} over {bound}");
    }
    // rounds of 1: the same faces at a lean either way
    for lean in [4.0, -4.0, 1e-1, 1e-3] {
        let body = leaning(lean);
        let mut ask = front(&body, &[0, 1, 2]);
        ask.size = Size::Radius(mm(1.0));
        ask.section = Section::Circle;
        assert_eq!(counted(&body, &ask).0, [10, 22, 14], "{lean}");
    }
}
