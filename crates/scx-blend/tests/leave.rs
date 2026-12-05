// Written for solidcorex. Apache-2.0.
//! Where a rail leaves its face, against closed forms (row `BL7a`'s truth). The round of the
//! top edge along `y = 0` of a body with a flat top `z = h` and a flat wall `y = 0` has its
//! cap rail on the line `y = r, z = h` and its wall rail on `y = 0, z = h - r`; each rail
//! leaves where its line meets the surface across the boundary, so the crossing is a root
//! of one quadratic: a plane (a block's end and a slanted prism's), a cylinder (an arc in an
//! extruded profile, and a block cut by a round bar), a cone, a sphere and a torus (a block
//! cut by each). A cylinder support (the rim of a round bar through a block) leaves on its
//! planes. A NURBS face across (row `BL7n`: a block's end, a round bar's wall, each as its
//! NURBS image) is left at the same closed forms; a closed rim leaves nowhere.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{Chain, Leave, Run, Size, TraceEnd, TraceError, leaves, trace};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?} (nearest {})", best.0);
    best.1.unwrap()
}

fn run_of(body: &Brep, e: EdgeId, r: f64) -> Run {
    let chain = Chain::new(body, &[e]).unwrap();
    let mut budget = Budget::new(1_000_000);
    let t = trace(
        body,
        &chain,
        &Size::Radius(mm(r)),
        Section::Circle,
        mm(TOL),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(t.runs().len(), 1);
    t.runs()[0].clone()
}

fn leaves_of(body: &Brep, run: &Run) -> Result<Vec<Leave>, TraceError> {
    let mut budget = Budget::new(1_000_000);
    leaves(body, run, &mut budget, &Stop::new())
}

fn surface_of(body: &Brep, f: FaceId) -> &Surface {
    body.faces()
        .find(|x| x.id() == f)
        .expect("the face")
        .surface()
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(&frame(lo), size, &Document::default())
        .unwrap()
        .body
}

fn common(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Intersect, &mut cx).unwrap().body
}

/// Checks the leaves of the round of radius `r` on the edge through `mid` against
/// `truth(cap)`, the two points where the cap's rail (or the wall's) meets the surface
/// across, and returns them with the run. The cap's rail is the one whose foot is at
/// `y = r`.
fn check(
    body: &Brep,
    mid: Point3,
    r: f64,
    truth: impl Fn(bool) -> [Point3; 2],
) -> (Run, Vec<Leave>) {
    let run = run_of(body, edge_at(body, mid), r);
    let got = leaves_of(body, &run).unwrap();
    assert_eq!(got.len(), 4, "{:?}", run.ends());
    for lv in &got {
        let j = lv.rail();
        let s = &run.blend().supports()[j];
        let foot = s.surface().point(s.rail().point(run.rails()[j][0]));
        let cap = (foot.z - mid.z).abs() < 1e-3 && foot.y > 0.5 * r;
        let want = truth(cap);
        let d = want.map(|w| (lv.point() - w).length());
        let k = usize::from(d[1] < d[0]);
        let bound = lv.bound();
        assert!(
            bound.is_finite() && bound <= TOL,
            "rail {j} end {}: bound {bound}",
            lv.end()
        );
        assert!(
            d[k] <= bound + 1e-9,
            "rail {j} end {} (cap {cap}): {:?} is {} from {:?}, bound {bound}",
            lv.end(),
            lv.point(),
            d[k],
            want[k]
        );
        // on the boundary edge too, within the bound and the edge's accuracy
        assert!(lv.gap() <= bound + 1e-6, "gap {} bound {bound}", lv.gap());
        assert!((lv.on_edge() - want[k]).length() <= bound + 1e-6);
        let [lo, hi] = lv.t();
        assert!(lo <= hi && hi - lo <= 1e-6, "window {:?}", lv.t());
    }
    // each rail leaves at both its truths, the start one at its start
    for j in 0..2 {
        let mine: Vec<&Leave> = got.iter().filter(|l| l.rail() == j).collect();
        assert_eq!(mine.len(), 2);
        assert!((mine[0].point() - mine[1].point()).length() > 1.0);
        assert_eq!([mine[0].end(), mine[1].end()], [0, 1]);
    }
    (run, got)
}

/// The points at `x = mid.x +- dx` on a line along x.
fn pair(c: f64, dx: f64, y: f64, z: f64) -> [Point3; 2] {
    [Point3::new(c - dx, y, z), Point3::new(c + dx, y, z)]
}

fn block() -> Brep {
    cuboid([0.0; 3], [10.0; 3])
}

#[test]
fn a_block_edge_leaves_onto_its_end_faces() {
    let body = block();
    let (_, got) = check(&body, Point3::new(5.0, 0.0, 10.0), 1.0, |cap| {
        if cap {
            pair(5.0, 5.0, 1.0, 10.0)
        } else {
            pair(5.0, 5.0, 0.0, 9.0)
        }
    });
    for lv in &got {
        assert!(matches!(surface_of(&body, lv.onto()), Surface::Plane(_)));
        // the cap's rail crosses the end face's top edge at one radius from the vertex, the
        // wall's its side edge; neither is at a vertex
        assert!(lv.vertex().is_none(), "{lv:?}");
    }
}

#[test]
fn a_slanted_end_face_is_left_at_the_lean() {
    // end walls leaning in by a half: the cap's rail at y = 1 meets them half in
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [8.0, 4.0], [2.0, 4.0]], 4.0);
    check(&body, Point3::new(5.0, 0.0, 4.0), 1.0, |cap| {
        if cap {
            pair(5.0, 4.5, 1.0, 4.0)
        } else {
            pair(5.0, 5.0, 0.0, 3.0)
        }
    });
}

#[test]
fn an_arc_in_the_profile_is_a_cylinder_left_on_its_circle() {
    // the wall along y = 0 runs into an arc about (8, 2) through (10, 0) and (10, 4); the
    // cap's rail at y = 1 meets it at x = 8 + sqrt(7), the wall's at its edge x = 10
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(8.0, 2.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 4.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(10.0, 4.0), Point2::new(0.0, 4.0)),
        Segment::line(Point2::new(0.0, 4.0), Point2::new(0.0, 0.0)),
    ];
    let body = extrude(segs, 4.0);
    let (_, got) = check(&body, Point3::new(5.0, 0.0, 4.0), 1.0, |cap| {
        if cap {
            [
                Point3::new(0.0, 1.0, 4.0),
                Point3::new(8.0 + 7f64.sqrt(), 1.0, 4.0),
            ]
        } else {
            [Point3::new(0.0, 0.0, 3.0), Point3::new(10.0, 0.0, 3.0)]
        }
    });
    let onto: Vec<bool> = got
        .iter()
        .map(|l| matches!(surface_of(&body, l.onto()), Surface::Cylinder(_)))
        .collect();
    assert_eq!(onto.iter().filter(|c| **c).count(), 2, "{onto:?}");
}

/// A block from `x = -5` to `15`, `y, z` from 0 to 10, cut by `tool`; the round of radius 1
/// on its top edge along `y = 0`. A tool about the vertical axis through `(5, 5)` whose
/// section radius at height `z` is `rho(z)` (or, for the sphere and the torus, whose
/// boundary is `rho(z)` too) meets the cap's rail where `(x - 5)^2 + 16 = rho(10)^2` and
/// the wall's where `(x - 5)^2 + 25 = rho(9)^2`.
fn cut(tool: &Brep, rho: impl Fn(f64) -> f64) -> (Brep, Vec<Leave>) {
    let body = common(&cuboid([-5.0, 0.0, 0.0], [15.0, 10.0, 10.0]), tool);
    let (_, got) = check(&body, Point3::new(5.0, 0.0, 10.0), 1.0, |cap| {
        if cap {
            pair(5.0, (sq(rho(10.0)) - 16.0).sqrt(), 1.0, 10.0)
        } else {
            pair(5.0, (sq(rho(9.0)) - 25.0).sqrt(), 0.0, 9.0)
        }
    });
    (body, got)
}

fn onto_all(body: &Brep, got: &[Leave], pick: impl Fn(&Surface) -> bool) {
    for lv in got {
        assert!(
            pick(surface_of(body, lv.onto())),
            "{:?}",
            surface_of(body, lv.onto())
        );
    }
}

#[test]
fn a_round_bar_is_left_on_its_cylinder() {
    let bar = made::cylinder(
        &frame([5.0, 5.0, -1.0]),
        mm(6.0),
        mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let (body, got) = cut(&bar, |_| 6.0);
    onto_all(&body, &got, |s| matches!(s, Surface::Cylinder(_)));
}

#[test]
fn a_cone_is_left_where_its_radius_meets_the_rail() {
    // radius 8 at z = -1 narrowing to 5 at z = 11
    let cone = made::cone(
        &frame([5.0, 5.0, -1.0]),
        [mm(8.0), mm(5.0)],
        mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let (body, got) = cut(&cone, |z| 8.0 - (z + 1.0) / 4.0);
    onto_all(&body, &got, |s| matches!(s, Surface::Cone(_)));
}

#[test]
fn a_sphere_is_left_on_the_nearer_root_at_each_end() {
    // the ball of radius 8 about (5, 5, 5): each rail's line crosses it twice, and each end
    // leaves on its own root, not the other (the pin's landing on another root refused)
    let ball = made::sphere(&frame([5.0, 5.0, 5.0]), mm(8.0), &Document::default())
        .unwrap()
        .body;
    let (body, got) = cut(&ball, |z| (64.0 - sq(z - 5.0)).sqrt());
    onto_all(&body, &got, |s| matches!(s, Surface::Sphere(_)));
}

#[test]
fn a_torus_is_left_on_its_outer_tube() {
    // major 4, minor 2.5 about the axis through (5, 5) at z = 10.5: the outer boundary at
    // height z is rho = 4 + sqrt(6.25 - (z - 10.5)^2)
    let ring = made::torus(
        &frame([5.0, 5.0, 10.5]),
        mm(4.0),
        mm(2.5),
        &Document::default(),
    )
    .unwrap()
    .body;
    let (body, got) = cut(&ring, |z| 4.0 + (6.25 - sq(z - 10.5)).sqrt());
    onto_all(&body, &got, |s| matches!(s, Surface::Torus(_)));
}

#[test]
fn a_cylinder_support_leaves_on_its_planes() {
    // a round bar of radius 7 about (5, 5) through the block: the rim's arc in the corner
    // near (10, 0) runs from the wall y = 0 to the wall x = 10. Its round of radius 1 has
    // its cap rail on the circle of radius 6 at z = 10 and its bar rail on the circle of
    // radius 7 at z = 9; each meets y = 0 and x = 10.
    let bar = made::cylinder(
        &frame([5.0, 5.0, -1.0]),
        mm(7.0),
        mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let body = common(&block(), &bar);
    // the arc's middle, at -45 degrees by symmetry
    let c = 7.0 * fmath::cos(0.25 * std::f64::consts::PI);
    let mid = Point3::new(5.0 + c, 5.0 - c, 10.0);
    let run = run_of(&body, edge_at(&body, mid), 1.0);
    let got = leaves_of(&body, &run).unwrap();
    assert_eq!(got.len(), 4, "{:?}", run.ends());
    let (s11, s24) = (11f64.sqrt(), 24f64.sqrt());
    let truths = [
        Point3::new(5.0 + s11, 0.0, 10.0),
        Point3::new(10.0, 5.0 - s11, 10.0),
        Point3::new(5.0 + s24, 0.0, 9.0),
        Point3::new(10.0, 5.0 - s24, 9.0),
    ];
    for lv in &got {
        let d = truths
            .iter()
            .map(|w| (lv.point() - *w).length())
            .fold(f64::INFINITY, f64::min);
        assert!(lv.bound() <= TOL, "bound {}", lv.bound());
        assert!(
            d <= lv.bound() + 1e-9,
            "{:?} is {d} from the truths, bound {}",
            lv.point(),
            lv.bound()
        );
        assert!(matches!(surface_of(&body, lv.onto()), Surface::Plane(_)));
    }
}

#[test]
fn a_closed_rim_leaves_nowhere() {
    // the pin's next point needs a crossing: a rail that joins itself crosses no boundary
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let run = run_of(&body, edge_at(&body, Point3::new(-5.0, 0.0, 4.0)), 1.0);
    assert!(
        run.ends()
            .iter()
            .flatten()
            .all(|e| matches!(e, TraceEnd::Join { .. }))
    );
    assert!(leaves_of(&body, &run).unwrap().is_empty());
}

/// `body` with the face `f` rewritten as the NURBS image of its surface over its uv box.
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

/// The block's leaves, its faces across picked by `pick` (from the analytic block's
/// leaves) rewritten as NURBS: the same truths as the analytic block's.
fn nurbs_block(pick: impl Fn(usize) -> bool) -> (Brep, Vec<FaceId>, Vec<Leave>) {
    let body = block();
    let e = edge_at(&body, Point3::new(5.0, 0.0, 10.0));
    let run = run_of(&body, e, 1.0);
    let mut ends: Vec<FaceId> = Vec::new();
    for lv in leaves_of(&body, &run).unwrap() {
        if !ends.contains(&lv.onto()) {
            ends.push(lv.onto());
        }
    }
    assert_eq!(ends.len(), 2, "{ends:?}");
    let mut body = body;
    let mut nurbs = Vec::new();
    for (i, f) in ends.iter().enumerate() {
        if pick(i) {
            body = as_nurbs(&body, *f);
            nurbs.push(*f);
        }
    }
    let (_, got) = check(&body, Point3::new(5.0, 0.0, 10.0), 1.0, |cap| {
        if cap {
            pair(5.0, 5.0, 1.0, 10.0)
        } else {
            pair(5.0, 5.0, 0.0, 9.0)
        }
    });
    (body, nurbs, got)
}

#[test]
fn a_nurbs_end_face_is_left_where_its_plane_is() {
    let (body, nurbs, got) = nurbs_block(|i| i == 0);
    let on_nurbs = got.iter().filter(|l| nurbs.contains(&l.onto())).count();
    assert_eq!(on_nurbs, 2, "{got:?}");
    for lv in &got {
        let s = surface_of(&body, lv.onto());
        assert_eq!(nurbs.contains(&lv.onto()), matches!(s, Surface::Nurbs(_)));
        assert!(lv.vertex().is_none(), "{lv:?}");
    }
}

#[test]
fn both_nurbs_end_faces_are_left() {
    let (body, _, got) = nurbs_block(|_| true);
    onto_all(&body, &got, |s| matches!(s, Surface::Nurbs(_)));
}

#[test]
fn a_nurbs_round_bar_is_left_on_its_circle() {
    // the bar's cylinder as its rational image: the same quadratics' roots
    let bar = made::cylinder(
        &frame([5.0, 5.0, -1.0]),
        mm(6.0),
        mm(12.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let body = common(&cuboid([-5.0, 0.0, 0.0], [15.0, 10.0, 10.0]), &bar);
    let walls: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert!(!walls.is_empty());
    let body = walls.iter().fold(body, |b, f| as_nurbs(&b, *f));
    let (_, got) = check(&body, Point3::new(5.0, 0.0, 10.0), 1.0, |cap| {
        if cap {
            pair(5.0, 20f64.sqrt(), 1.0, 10.0)
        } else {
            pair(5.0, 11f64.sqrt(), 0.0, 9.0)
        }
    });
    onto_all(&body, &got, |s| matches!(s, Surface::Nurbs(_)));
}

fn sq(x: f64) -> f64 {
    x * x
}

/// A wall along `y = 0` running on tangent into a quarter cylinder about `(10, 5)` (radius
/// 5), 4 high, the cylinder rewritten as its NURBS image: the round of radius 1 on the top
/// edge along the wall has its wall rail on `y = 0, z = 3`, which meets the smooth seam
/// `x = 10, y = 0` at `(10, 0, 3)` (row `BL47`). The NURBS system cannot prove that double
/// root; the seam's fence (the plane `x = 10`) does, and the leave says it is smooth.
#[test]
fn a_smooth_seam_onto_a_nurbs_round_is_left_across_its_fence() {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let body = extrude(segs, 4.0);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, wall);
    let e = edge_at(&body, Point3::new(5.0, 0.0, 4.0));
    let run = run_of(&body, e, 1.0);
    let got = leaves_of(&body, &run).unwrap();
    let seam: Vec<&Leave> = got.iter().filter(|l| l.smooth()).collect();
    assert_eq!(seam.len(), 1, "{got:?}");
    let l = seam[0];
    assert_eq!(l.onto(), wall);
    let truth = Point3::new(10.0, 0.0, 3.0);
    assert!((l.point() - truth).length() <= l.bound() + TOL, "{l:?}");
    // every other leave crosses a transversal edge
    assert!(got.iter().filter(|l| !l.smooth()).all(|l| l.onto() != wall));
}

/// `body` with its planar face `f` rewritten as a line's extrusion, which has no implicit form.
fn as_extrusion(body: &Brep, f: FaceId) -> Brep {
    use scx_surface::{Extrusion, Procedural};
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let at = |u: f64, v: f64| face.surface().point(Point2::new(u, v));
    let o = at(0.0, 0.0);
    let line = scx_curve::Curve::Line(scx_curve::Line::new(o, at(1.0, 0.0) - o).unwrap());
    let ex = Extrusion::new(&line, b.x_interval(), at(0.0, 1.0) - o, b.y_interval()).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface =
        Surface::Procedural(Arc::new(Procedural::new(ex).unwrap()));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A slab whose back edge is `off` past the cap's rail, its back face an extrusion: the leaves
/// of its front top edge's round (row PF901).
fn before_a_procedural_face(off: f64) -> Result<Vec<Leave>, TraceError> {
    let back = 1.0 + off;
    let body = cuboid([0.0; 3], [10.0, back, 10.0]);
    let f = body
        .faces()
        .find(|f| {
            let b = f.uv_box().unwrap();
            let p = f.surface().point(b.min().midpoint(b.max()));
            (p.y - back).abs() < 1e-9
        })
        .unwrap()
        .id();
    let body = as_extrusion(&body, f);
    let run = run_of(&body, edge_at(&body, Point3::new(5.0, 0.0, 10.0)), 1.0);
    leaves_of(&body, &run)
}

#[test]
fn a_rail_passes_a_procedural_face_it_is_clear_of_by_the_tolerance() {
    for off in [5.0, 1.5 * TOL] {
        let got = before_a_procedural_face(off).unwrap();
        assert_eq!(got.len(), 4);
        for lv in got {
            let x = lv.point().x;
            assert!(x.abs() < 1e-6 || (x - 10.0).abs() < 1e-6, "{lv:?}");
        }
    }
    let near = before_a_procedural_face(0.99 * TOL);
    assert!(
        matches!(near, Err(TraceError::Procedural { .. })),
        "{near:?}"
    );
}
