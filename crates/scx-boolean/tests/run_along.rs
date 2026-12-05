// Written for solidcorex. Apache-2.0.
//! The pin's run-along certificates (its `curve_class::p3` `classify_edge_interval`, WR-305,
//! #18065): a section piece that runs along a face's boundary edge, within the coincidence
//! of it over its whole length, is on that edge, not inside the face.
//!
//! - tangency-labs/solidcore#1057: the square column `[0, 1.5]^2`, z from -3.9 to 3.2, less
//!   a cylinder of radius 1.5 about `x = 0.0003, y = 0`. The cylinder touches the face
//!   `y = 1.5` along `x = 0.0003` and passes 3e-8 inside the column's edge at `x = 0`,
//!   `y = 1.5`, so on each cap its arc runs within 3e-8 of the edge `y = 1.5` between the
//!   tangent point and the edge's vertex. That arc is on the edge: the difference is one
//!   solid, with no sliver 3e-8 thick, of the closed-form volume. The arc's run along the
//!   edge is proved (`scx_curve::Curve::proved_along`), so nothing owes
//!   `Owed::RunAlongSampled`.
//! - A cylinder of radius 5 lying along a block's top, sunk `1e-5` (the coincidence) into
//!   it: its cap circles cross the block's top edges at the coincidence, where the
//!   certificate cannot close. The pieces are read along those edges by their samples, as
//!   the pin reads them by their midpoint, and the union owes `Owed::RunAlongSampled`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?} refused: {e:?}"))
        .body;
    match scx_check::contract(&body, &mut cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => body,
        Err(e) => panic!("{op:?}: {e:?}"),
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

/// The integral of `sqrt(r^2 - u^2)` over `u` from `a` to `b`.
fn half_disc(r: f64, a: f64, b: f64) -> f64 {
    let f = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    f(b) - f(a)
}

#[test]
fn a_cylinder_grazing_a_column_edge_cuts_one_solid() {
    let doc = Document::default();
    let (r, x0) = (1.5, 0.0003);
    let column = block(
        &frame([0.0, 0.0, -3.9], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [1.5, 1.5, 7.1].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &frame([x0, 0.0, -4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(7.5),
        &doc,
    )
    .unwrap()
    .body;
    let cut = run(&column, &tool, BooleanOp::Subtract);
    let want = 7.1 * (2.25 - half_disc(r, -x0, 1.5 - x0));
    let v = volume(&cut);
    assert_eq!(solids(&cut), 1, "no sliver solid along the grazed edge");
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    assert!(!owes_run_along(&cut), "{:?}", sampled_warnings(&cut));
}

/// Whether `body` records a piece read along an edge by its samples alone.
fn owes_run_along(body: &Brep) -> bool {
    sampled_warnings(body).iter().any(|w| {
        w.kind
            == WarningKind::Sampled {
                owed: Owed::RunAlongSampled,
            }
    })
}

#[test]
fn a_cylinder_sunk_the_coincidence_into_a_block_owes_its_run_along() {
    let doc = Document::default();
    let (r, d) = (5.0, 1e-5);
    let bk = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let c = cylinder(
        &frame(
            [-5.0, 15.0, 10.0 + r - d],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, -1.0],
        ),
        Length::from_mm(r),
        Length::from_mm(50.0),
        &doc,
    )
    .unwrap()
    .body;
    let u = run(&c, &bk, BooleanOp::Union);
    // the block, the cylinder, less their overlap: a segment of depth `d` along the block
    let segment = r * r * fmath::acos((r - d) / r) - (r - d) * (r * r - (r - d) * (r - d)).sqrt();
    let want = 12000.0 + 1250.0 * core::f64::consts::PI - 40.0 * segment;
    let v = volume(&u);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
    assert!(owes_run_along(&u), "{:?}", sampled_warnings(&u));
}

/// One tube of WR-580: radius 16, `length` along its axis from `base`, the axis Z turned
/// `y_deg` about Y, the seam at X turned `z_deg` about Z and then `y_deg` about Y.
struct Tube {
    base: [f64; 3],
    length: f64,
    z_deg: f64,
    y_deg: f64,
}

impl Tube {
    fn axis(&self) -> [f64; 3] {
        let y = self.y_deg.to_radians();
        [fmath::sin(y), 0.0, fmath::cos(y)]
    }

    fn build(&self, doc: Document) -> Brep {
        let (y, z) = (self.y_deg.to_radians(), self.z_deg.to_radians());
        let x = [
            fmath::cos(z) * fmath::cos(y),
            fmath::sin(z),
            -fmath::cos(z) * fmath::sin(y),
        ];
        cylinder(
            &frame(self.base, self.axis(), x),
            Length::from_mm(TUBE_R),
            Length::from_mm(self.length),
            &doc,
        )
        .unwrap()
        .body
    }

    /// The `rho` interval in `[0, R]` over which `p + rho u` is inside this tube.
    fn ray_inside(&self, p: Vec3, u: Vec3) -> Option<(f64, f64)> {
        let [ax, ay, az] = self.axis();
        let a = Vec3::new(ax, ay, az);
        let d = p - Vec3::new(self.base[0], self.base[1], self.base[2]);
        let (h0, h1) = (d.dot(a), u.dot(a));
        let (mut lo, mut hi) = (0.0_f64, TUBE_R);
        let (t0, t1) = (-h0 / h1, (self.length - h0) / h1);
        lo = lo.max(t0.min(t1));
        hi = hi.min(t0.max(t1));
        let (w0, w1) = (d - a * h0, u - a * h1);
        let (qa, qb, qc) = (w1.dot(w1), 2.0 * w0.dot(w1), w0.dot(w0) - TUBE_R * TUBE_R);
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            return None;
        }
        let s = disc.sqrt();
        lo = lo.max((-qb - s) / (2.0 * qa));
        hi = hi.min((-qb + s) / (2.0 * qa));
        (hi > lo).then_some((lo, hi))
    }
}

const TUBE_R: f64 = 16.0;

/// The top tube, from (-150, 0, 820) towards (600, 0, 860).
const TOP: Tube = Tube {
    base: [-150.0, 0.0, 820.0],
    length: 751.066,
    z_deg: 125.128_042_419_470_79,
    y_deg: 86.947_097_650_863_74,
};

/// The seat tube, from (0, 0, 300) towards (-150, 0, 820).
const SEAT: Tube = Tube {
    base: [0.0, 0.0, 300.0],
    length: 541.202,
    z_deg: 35.128_042_419_470_77,
    y_deg: -16.090_829_052_954_405,
};

/// The volume the tubes share, by the midpoint rule over stations along the top tube's
/// axis (to 140, past every seat point) and angles about it; each ray from the axis meets
/// the seat in one interval, whose integral of `rho` is exact.
fn tube_overlap(n: u32) -> f64 {
    let [ax, ay, az] = TOP.axis();
    let a = Vec3::new(ax, ay, az);
    let e1 = a.cross(Vec3::new(0.0, 1.0, 0.0));
    let e1 = e1 * (1.0 / e1.dot(e1).sqrt());
    let e2 = a.cross(e1);
    let base = Vec3::new(TOP.base[0], TOP.base[1], TOP.base[2]);
    let (dt, dphi) = (140.0 / f64::from(n), core::f64::consts::TAU / f64::from(n));
    let mut sum = 0.0;
    for i in 0..n {
        let p = base + a * ((f64::from(i) + 0.5) * dt);
        for j in 0..n {
            let phi = (f64::from(j) + 0.5) * dphi;
            let u = e1 * fmath::cos(phi) + e2 * fmath::sin(phi);
            if let Some((lo, hi)) = SEAT.ray_inside(p, u) {
                sum += 0.5 * (hi * hi - lo * lo);
            }
        }
    }
    sum * dt * dphi
}

/// WR-580 (tangency-labs/solidcore#1519; the pin's `wr580_tube_joint_no_coincident_edges`):
/// a bicycle frame's seat and top tubes joined. The top tube's wall, cut by the seat's end
/// plane, runs within the tolerance of the seat's end circle between two of the joint's
/// vertices; that run is the circle's edge, not a second edge beside it. The union is one
/// solid of the two tubes less their overlap, one face per bounding surface.
#[test]
#[ignore = "WR-580: the union is refused LooseSection (a section along the seat's end circle)"]
fn a_tube_wall_cut_beside_the_other_tubes_end_circle_joins_without_a_second_edge() {
    let doc = Document::default();
    let u = run(&TOP.build(doc), &SEAT.build(doc), BooleanOp::Union);
    let overlap = tube_overlap(2000);
    assert!((overlap - tube_overlap(1000)).abs() < 0.01);
    let tube = |t: &Tube| core::f64::consts::PI * TUBE_R * TUBE_R * t.length;
    let want = tube(&TOP) + tube(&SEAT) - overlap;
    let v = volume(&u);
    let counts = [u.faces().len(), u.edges().len(), u.vertices().count()];
    assert_eq!(solids(&u), 1);
    assert!((v - want).abs() < 0.1, "volume {v}, want {want}");
    assert_eq!(u.faces().len(), 6, "faces, edges, vertices {counts:?}");
}

/// The pin's closed-form volume of the cut tube (#24933).
const CUT_TUBE: f64 = 2_932.707_732_997;

/// The tube r 6 to 12 about the x axis from x = -4 to 5, its seam on +y.
fn seam_tube(doc: Document) -> Brep {
    let o = Point2::new(0.0, 0.0);
    let region = Region::new(
        vec![Segment::circle(o, 12.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 6.0, Sense::Reversed)]],
        doc.resolution(),
    )
    .unwrap();
    extrude(
        &region,
        &frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Span::new(Length::from_mm(0.0), Length::from_mm(9.0)),
        &doc,
    )
    .unwrap()
    .body
}

/// The tilted r 2.5 cutter, 8 long, `offset` along z.
fn seam_cutter(offset: f64, doc: Document) -> Brep {
    let length = (0.984_808_f64 * 0.984_808 + 0.173_648_f64 * 0.173_648).sqrt();
    let (s, c) = (0.173_648 / length, 0.984_808 / length);
    let centre = [0.910_402 - 1.939_873 * c, 5.163_145 + 1.939_873 * s, offset];
    cylinder(
        &frame(centre, [s, c, 0.0], [c, -s, 0.0]),
        Length::from_mm(2.5),
        Length::from_mm(8.0),
        &doc,
    )
    .unwrap()
    .body
}

/// #24933 (the pin's `a_tilted_extrusion_cuts_the_tube_just_off_its_seam`; area classify's
/// case, `PF1109`): a tube less a tilted cut ending beside the tube's inner seam. At an offset
/// of exactly the coincidence, a piece of the inner wall 1e-5 long from the cut's seam to a
/// point past the coincidence of the tube's seam edge does not run along that edge, though
/// its first end is on the cut's seam: one solid of the pin's closed-form volume throughout.
#[test]
fn a_tilted_cut_ending_the_coincidence_off_a_tubes_seam_gives_the_closed_form_solid() {
    let mut failures = Vec::new();
    for offset in [0.0, 5e-6, 10e-6, -10e-6, 12e-6, 20e-6] {
        let doc = Document::default();
        let cut = run(
            &seam_tube(doc),
            &seam_cutter(offset, doc),
            BooleanOp::Subtract,
        );
        let v = volume(&cut);
        if solids(&cut) != 1 || (v - CUT_TUBE).abs() > 1e-6 {
            failures.push(format!(
                "offset {offset}: {} solids, volume {v}",
                solids(&cut)
            ));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
