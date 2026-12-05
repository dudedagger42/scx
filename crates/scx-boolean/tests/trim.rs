// Written for solidcorex. Apache-2.0.
//! [`trim`] (BO16) judged against closed forms: the kept regions' areas, a pick on a cut
//! refused, and a tool that only touches refused. No answer is read from the pin. Ported as
//! truths: the pin's `tests/trim.rs:371` (a slot cut out of a half cylinder; here the window
//! a wedge-shaped tool sheet cuts, whose straight sides are the same rulings, since the
//! slot's dropped round ends belong to `BO16b`), `:627` (a cut that ends on another cut's line; here
//! the tool is a T of three faces), and `trim_sheet`'s own `:147` (a bent cutter, 35 to 65)
//! and `:250` (refusals). [`split_sheet`] the same way: its `:256` (every region of a
//! sheet), `:322` (a closed body's open halves) and `:348` (refusals; the same sheet twice
//! is one value here, not two operands).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanError, BooleanRefusal, NoItems, TrimRefusal, split_sheet, trim};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceRecord, Operand, Origin,
    RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::block;

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn trimmed(target: &Brep, tool: &Brep, keep: &[[f64; 3]]) -> Result<Done<NoItems>, BooleanError> {
    let keep: Vec<Point3> = keep.iter().copied().map(pt).collect();
    run(|cx| trim(target, tool, &keep, cx))
}

fn refusal(r: Result<Done<NoItems>, BooleanError>) -> TrimRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Trim(t))) => t,
        other => panic!("not a trim refusal: {other:?}"),
    }
}

fn area(b: &Brep) -> f64 {
    b.faces()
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

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// The area kept and the faces, for each set of picks.
fn kept(target: &Brep, tool: &Brep, keep: &[[f64; 3]]) -> (f64, usize) {
    let done = trimmed(target, tool, keep).unwrap();
    (area(&done.body), done.body.faces().len())
}

/// A sheet written by hand: faces with both sides in one shell of the outside, edges shared
/// where two faces name the same ends.
struct SheetDraft {
    draft: Draft,
    outside: ShellId,
    vertices: BTreeMap<[u64; 3], VertexId>,
    lines: BTreeMap<([u64; 3], [u64; 3]), EdgeId>,
    doc: Document,
}

impl SheetDraft {
    fn new() -> Self {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        Self {
            draft,
            outside,
            vertices: BTreeMap::new(),
            lines: BTreeMap::new(),
            doc: Document::default(),
        }
    }

    fn key(p: [f64; 3]) -> [u64; 3] {
        // Rounded so that ends computed two ways meet.
        p.map(|x| ((x * 1e9).round() / 1e9 + 0.0).to_bits())
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        let k = Self::key(p);
        if let Some(&v) = self.vertices.get(&k) {
            return v;
        }
        let v = self.draft.add_vertex(VertexRecord::new(pt(p))).unwrap();
        self.vertices.insert(k, v);
        v
    }

    /// The straight edge from `p` to `q`, made the first time, in the sense of a use from `p`.
    fn line(&mut self, p: [f64; 3], q: [f64; 3]) -> (EdgeId, Sense) {
        let (kp, kq) = (Self::key(p), Self::key(q));
        if let Some(&e) = self.lines.get(&(kq, kp)) {
            return (e, Sense::Reversed);
        }
        if let Some(&e) = self.lines.get(&(kp, kq)) {
            return (e, Sense::Forward);
        }
        let (a, b) = (self.vertex(p), self.vertex(q));
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(pt(p), pt(q) - pt(p)).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e = self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap();
        self.lines.insert((kp, kq), e);
        (e, Sense::Forward)
    }

    /// The arc of radius `r` about the z axis at height `z` from angle `t0` to `t1`
    /// (counter-clockwise seen from +z); a whole turn when `t1 - t0` is `2 pi`.
    fn arc(&mut self, r: f64, z: f64, t0: f64, t1: f64) -> EdgeId {
        let at = |t: f64| [r * cos(t), r * sin(t), z];
        let a = self.vertex(at(t0));
        let b = if (t1 - t0 - 2.0 * PI).abs() < 1e-12 {
            a
        } else {
            self.vertex(at(t1))
        };
        let c = Circle::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(t0, t1).unwrap(),
        };
        self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
    }

    fn face(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense)>) {
        let loops = self
            .draft
            .exact_loops(&surface, &[uses], &self.doc)
            .unwrap();
        self.draft
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
            .unwrap();
    }

    /// A planar polygon face, `n` its normal.
    fn polygon(&mut self, corners: &[[f64; 3]], n: [f64; 3]) {
        let uses = (0..corners.len())
            .map(|i| self.line(corners[i], corners[(i + 1) % corners.len()]))
            .collect();
        self.face(plane(corners[0], n), uses);
    }

    fn finish(self) -> Brep {
        self.draft.finish(&self.doc).unwrap().0
    }

    /// The faces from here on in a shell of their own.
    fn new_shell(&mut self) {
        self.outside = self
            .draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
    }
}

fn polygons(polys: &[(&[[f64; 3]], [f64; 3])]) -> Brep {
    let mut s = SheetDraft::new();
    for &(c, n) in polys {
        s.polygon(c, n);
    }
    s.finish()
}

/// The square [lo, hi]^2 at height z.
fn square(lo: f64, hi: f64, z: f64) -> Brep {
    polygons(&[(
        &[[lo, lo, z], [hi, lo, z], [hi, hi, z], [lo, hi, z]],
        [0.0, 0.0, 1.0],
    )])
}

/// The rectangle in the plane y = `y` over x in [x0, x1], z in [z0, z1].
fn wall_y(y: f64, x: [f64; 2], z: [f64; 2]) -> Brep {
    polygons(&[(
        &[
            [x[0], y, z[0]],
            [x[1], y, z[0]],
            [x[1], y, z[1]],
            [x[0], y, z[1]],
        ],
        [0.0, -1.0, 0.0],
    )])
}

/// The cylinder sheet of radius `r` about the z axis from z0 to z1: one face, its loop round
/// the seam at angle 0.
fn tube(r: f64, z0: f64, z1: f64) -> Brep {
    let mut s = SheetDraft::new();
    let low = s.arc(r, z0, 0.0, 2.0 * PI);
    let high = s.arc(r, z1, 0.0, 2.0 * PI);
    let (seam, up) = s.line([r, 0.0, z0], [r, 0.0, z1]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, z0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    s.face(
        Surface::Cylinder(cyl),
        vec![
            (low, Sense::Forward),
            (seam, up),
            (high, Sense::Reversed),
            (seam, up.reversed()),
        ],
    );
    s.finish()
}

/// The half cylinder of radius 10 about z over y >= 0, from z = 0 to 40: area 400 pi.
fn half_cylinder() -> Brep {
    let r = 10.0;
    let mut s = SheetDraft::new();
    let low = s.arc(r, 0.0, 0.0, PI);
    let (left, l) = s.line([-r, 0.0, 0.0], [-r, 0.0, 40.0]);
    let high = s.arc(r, 40.0, 0.0, PI);
    let (right, rs) = s.line([r, 0.0, 40.0], [r, 0.0, 0.0]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    s.face(
        Surface::Cylinder(cyl),
        vec![
            (low, Sense::Forward),
            (left, l),
            (high, Sense::Reversed),
            (right, rs),
        ],
    );
    s.finish()
}

/// The wedge between the half-planes through the z axis at angles `t0 < t1`, from radius 5
/// to 15 and height 12 to 28, as a sheet of its four sides (open at the radial ends): two
/// rectangles on the half-planes and two annular sectors on z = 12 and z = 28.
fn wedge(t0: f64, t1: f64) -> Brep {
    let p = |t: f64, rho: f64, z: f64| [rho * cos(t), rho * sin(t), z];
    let mut s = SheetDraft::new();
    for t in [t0, t1] {
        let n = [sin(t), -cos(t), 0.0];
        s.polygon(
            &[
                p(t, 5.0, 12.0),
                p(t, 15.0, 12.0),
                p(t, 15.0, 28.0),
                p(t, 5.0, 28.0),
            ],
            n,
        );
    }
    for z in [12.0, 28.0] {
        let out = s.line(p(t0, 5.0, z), p(t0, 15.0, z));
        let far = s.arc(15.0, z, t0, t1);
        let back = s.line(p(t1, 15.0, z), p(t1, 5.0, z));
        let near = s.arc(5.0, z, t0, t1);
        s.face(
            plane([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            vec![out, (far, Sense::Forward), back, (near, Sense::Reversed)],
        );
    }
    s.finish()
}

/// `tests/trim.rs:371`'s truth with a wedge for the slot: the half-planes at pi/2 -+ atan(a/d)
/// (a = 3, d = 20) are the rulings the slot's straight sides drop onto, and the planes z = 12
/// and 28 close the window, so the piece inside is r * 2 atan(a / d) * 16 and the rest is
/// 400 pi less it. Both picked keep the whole wall in two faces.
#[test]
fn a_wedge_cuts_its_closed_form_window_out_of_a_half_cylinder() {
    let (r, a, d) = (10.0_f64, 3.0_f64, 20.0_f64);
    let alpha = atan(a / d);
    let target = half_cylinder();
    let tool = wedge(PI / 2.0 - alpha, PI / 2.0 + alpha);
    let inside = 32.0 * r * alpha;
    let all = 400.0 * PI;
    let (middle, beside) = ([0.0, r, 20.0], [r, 0.0, 20.0]);
    let (got, n) = kept(&target, &tool, &[middle]);
    close(got, inside, "inside");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[beside]);
    close(got, all - inside, "outside");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[middle, beside]);
    close(got, all, "both");
    assert_eq!(n, 2);
    assert_eq!(target.faces().len(), 1, "the target stays as it was");
}

/// `tests/trim.rs:627`'s truth: on the square [0, 20]^2 the line y = 10 and the line x = 10
/// from y = 10 up past the edge (a tool of three faces meeting along x = y = 10) leave the
/// lower half, 200, and two upper quarters, 100 each.
#[test]
fn a_cut_that_ends_on_another_cut_leaves_a_half_and_two_quarters() {
    let target = square(0.0, 20.0, 0.0);
    let n = [0.0, -1.0, 0.0];
    let tool = polygons(&[
        (
            &[
                [-5.0, 10.0, -5.0],
                [10.0, 10.0, -5.0],
                [10.0, 10.0, 5.0],
                [-5.0, 10.0, 5.0],
            ],
            n,
        ),
        (
            &[
                [10.0, 10.0, -5.0],
                [25.0, 10.0, -5.0],
                [25.0, 10.0, 5.0],
                [10.0, 10.0, 5.0],
            ],
            n,
        ),
        (
            &[
                [10.0, 10.0, -5.0],
                [10.0, 25.0, -5.0],
                [10.0, 25.0, 5.0],
                [10.0, 10.0, 5.0],
            ],
            [1.0, 0.0, 0.0],
        ),
    ]);
    for (p, want) in [
        ([5.0, 5.0, 0.0], 200.0),
        ([5.0, 15.0, 0.0], 100.0),
        ([15.0, 15.0, 0.0], 100.0),
    ] {
        let (got, faces) = kept(&target, &tool, &[p]);
        close(got, want, &format!("{p:?}"));
        assert_eq!(faces, 1, "{p:?}");
    }
    let (got, faces) = kept(&target, &tool, &[[5.0, 15.0, 0.0], [15.0, 15.0, 0.0]]);
    close(got, 200.0, "the two quarters");
    assert_eq!(faces, 2);
}

/// `trim_sheet`'s `:147`: the cutter follows y = 3 to x = 5, then y = 3 + 0.4 (x - 5); it
/// cuts the square [0, 10]^2 into 35 below and 65 above, not along either face extended.
#[test]
fn a_bent_cutter_keeps_35_below_and_65_above() {
    let target = square(0.0, 10.0, 0.0);
    let tool = polygons(&[
        (
            &[
                [-5.0, 3.0, -5.0],
                [5.0, 3.0, -5.0],
                [5.0, 3.0, 5.0],
                [-5.0, 3.0, 5.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            &[
                [5.0, 3.0, -5.0],
                [15.0, 7.0, -5.0],
                [15.0, 7.0, 5.0],
                [5.0, 3.0, 5.0],
            ],
            [4.0, -10.0, 0.0],
        ),
    ]);
    for (picks, want) in [
        (vec![[2.0, 1.0, 0.0]], 35.0),
        (vec![[2.0, 9.0, 0.0]], 65.0),
        (vec![[2.0, 1.0, 0.0], [2.0, 9.0, 0.0]], 100.0),
    ] {
        close(kept(&target, &tool, &picks).0, want, &format!("{picks:?}"));
    }
}

/// A plane sheet trimmed by a cylinder sheet: the tube of radius 4 through the square
/// [-10, 10]^2 leaves the disk, 16 pi, or the square round it, 400 - 16 pi.
#[test]
fn a_tube_cuts_a_disk_out_of_a_square() {
    let target = square(-10.0, 10.0, 0.0);
    let tool = tube(4.0, -5.0, 5.0);
    let disk = 16.0 * PI;
    let (got, n) = kept(&target, &tool, &[[0.0, 0.0, 0.0]]);
    close(got, disk, "disk");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[[8.0, 8.0, 0.0]]);
    close(got, 400.0 - disk, "round it");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[[1.0, 1.0, 3.0], [-9.0, 9.0, -1.0]]);
    close(got, 400.0, "both");
    assert_eq!(n, 2);
}

/// A point on the cut, or level with it (as near one region as the other), picks nothing
/// for sure; a point off the sheet but nearer one side picks that side.
#[test]
fn a_pick_on_or_level_with_the_cut_is_ambiguous() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    for (picks, at) in [
        (vec![[2.0, 3.0, 0.0]], 0),
        (vec![[2.0, 3.0, 5.0]], 0),
        (vec![[2.0, 1.0, 0.0], [7.0, 3.0, -2.0]], 1),
        (vec![[2.0, 3.0 + 1e-9, 0.0]], 0),
    ] {
        assert_eq!(
            refusal(trimmed(&target, &tool, &picks)),
            TrimRefusal::AmbiguousPick(at),
            "{picks:?}"
        );
    }
    // Off the sheet, but nearer the lower part: 30.
    close(kept(&target, &tool, &[[2.0, 2.0, 7.0]]).0, 30.0, "lower");
    // Two points of one region keep it once.
    let (got, n) = kept(&target, &tool, &[[2.0, 8.0, 0.0], [9.0, 9.0, 1.0]]);
    close(got, 70.0, "upper");
    assert_eq!(n, 1);
}

/// Sheets that only touch do not cut: a wall standing on the square along y = 3, a square
/// tilted to touch it at one corner, the tube's rim resting on it, a sheet far off, and a wall
/// that ends inside the square (a slit).
#[test]
fn sheets_that_only_touch_or_miss_do_not_cut() {
    let target = square(0.0, 10.0, 0.0);
    let standing = wall_y(3.0, [-5.0, 15.0], [0.0, 5.0]);
    let corner = polygons(&[(
        &[
            [5.0, 5.0, 0.0],
            [8.0, 5.0, 3.0],
            [8.0, 8.0, 3.0],
            [5.0, 8.0, 0.0 + 0.0],
        ],
        [-1.0, 0.0, 1.0],
    )]);
    let point = polygons(&[(
        &[
            [5.0, 5.0, 0.0],
            [8.0, 5.0, 2.0],
            [8.0, 8.0, 4.0],
            [5.0, 8.0, 2.0],
        ],
        [-2.0, -2.0, 3.0],
    )]);
    let rim = tube(2.0, 0.0, 4.0);
    let far = square(0.0, 10.0, 20.0);
    let slit = wall_y(3.0, [-5.0, 5.0], [-5.0, 5.0]);
    for (name, tool) in [
        ("standing", &standing),
        ("corner edge", &corner),
        ("point", &point),
        ("rim", &rim),
        ("far", &far),
        ("slit", &slit),
    ] {
        assert_eq!(
            refusal(trimmed(&target, tool, &[[2.0, 1.0, 0.0]])),
            TrimRefusal::DoesNotCut,
            "{name}"
        );
    }
}

/// The asks refused: no point, a point not finite, a solid for either operand.
#[test]
fn bad_asks_are_refused() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    assert_eq!(refusal(trimmed(&target, &tool, &[])), TrimRefusal::NoPicks);
    assert_eq!(
        refusal(trimmed(
            &target,
            &tool,
            &[[1.0, 1.0, 0.0], [f64::NAN, 0.0, 0.0]]
        )),
        TrimRefusal::NotFinite(1)
    );
    let doc = Document::default();
    let size = [1.0, 1.0, 1.0].map(Length::from_mm);
    let solid = block(&frame([0.0; 3], [0.0, 0.0, 1.0]), size, &doc)
        .unwrap()
        .body;
    assert_eq!(
        refusal(trimmed(&target, &solid, &[[2.0, 1.0, 0.0]])),
        TrimRefusal::NotSheet(Operand::from_raw(1))
    );
    assert_eq!(
        refusal(trimmed(&solid, &tool, &[[2.0, 1.0, 0.0]])),
        TrimRefusal::NotSheet(Operand::from_raw(0))
    );
}

/// The cut lines name the tool's face (operand 1), the kept face is a piece of the target's,
/// and the same ask gives the same body and work.
#[test]
fn lineage_names_the_tool_and_answers_repeat() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    let tool_face = tool.faces().next().unwrap().id();
    let target_face = target.faces().next().unwrap().id();
    let a = trimmed(&target, &tool, &[[2.0, 1.0, 0.0]]).unwrap();
    let b = trimmed(&target, &tool, &[[2.0, 1.0, 0.0]]).unwrap();
    assert_eq!(a.report.work, b.report.work);
    assert!(a.report.work > 0);
    let named = a.body.edges().any(|e| {
        a.changes.edges.origins(e.id()).is_some_and(|os| {
            os.iter()
                .any(|o| *o == Origin::Operand(Operand::from_raw(1), Entity::Face(tool_face)))
        })
    });
    assert!(named, "a cut line names the tool's face");
    let face = a.body.faces().next().unwrap().id();
    let from_target = a.changes.faces.origins(face).is_some_and(|os| {
        os.iter()
            .any(|o| matches!(*o, Origin::Face(f) if f == target_face))
            || os
                .iter()
                .any(|o| *o == Origin::Operand(Operand::from_raw(0), Entity::Face(target_face)))
    }) || a.body.face(target_face).is_some();
    assert!(from_target, "the kept face comes from the target's");
    assert_eq!(a.body.faces().len(), b.body.faces().len());
    close(area(&a.body), 30.0, "kept");
}

fn split(target: &Brep, tool: &Brep) -> Result<Vec<Done<NoItems>>, BooleanError> {
    run(|cx| split_sheet(target, tool, cx))
}

/// The pieces' areas, smallest first, and their face counts in the same order.
fn pieces(target: &Brep, tool: &Brep) -> Vec<(f64, usize)> {
    let mut got: Vec<(f64, usize)> = split(target, tool)
        .unwrap()
        .iter()
        .map(|d| (area(&d.body), d.body.faces().len()))
        .collect();
    got.sort_by(|a, b| a.0.total_cmp(&b.0));
    got
}

fn box10() -> Brep {
    let doc = Document::default();
    let size = [10.0, 10.0, 10.0].map(Length::from_mm);
    block(&frame([0.0; 3], [0.0, 0.0, 1.0]), size, &doc)
        .unwrap()
        .body
}

/// A split keeps every region, each its own body: the bent cutter cuts the square [0, 10]^2
/// into 35 below and 65 above, one face each; two separate walls cut by z = 4 make four
/// rectangles, 40 and 60 of each.
#[test]
fn a_sheet_splits_into_every_region() {
    let target = square(0.0, 10.0, 0.0);
    let bent = polygons(&[
        (
            &[
                [-5.0, 3.0, -5.0],
                [5.0, 3.0, -5.0],
                [5.0, 3.0, 5.0],
                [-5.0, 3.0, 5.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            &[
                [5.0, 3.0, -5.0],
                [15.0, 7.0, -5.0],
                [15.0, 7.0, 5.0],
                [5.0, 3.0, 5.0],
            ],
            [4.0, -10.0, 0.0],
        ),
    ]);
    let got = pieces(&target, &bent);
    assert_eq!(got.len(), 2, "{got:?}");
    for ((a, n), want) in got.iter().zip([35.0, 65.0]) {
        close(*a, want, "bent");
        assert_eq!(*n, 1);
    }
    let mut apart = SheetDraft::new();
    apart.polygon(
        &[
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 0.0, 10.0],
        ],
        [0.0, -1.0, 0.0],
    );
    apart.new_shell();
    apart.polygon(
        &[
            [0.0, 5.0, 0.0],
            [10.0, 5.0, 0.0],
            [10.0, 5.0, 10.0],
            [0.0, 5.0, 10.0],
        ],
        [0.0, -1.0, 0.0],
    );
    let walls = apart.finish();
    let level = polygons(&[(
        &[
            [-5.0, -5.0, 4.0],
            [15.0, -5.0, 4.0],
            [15.0, 10.0, 4.0],
            [-5.0, 10.0, 4.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let got = pieces(&walls, &level);
    assert_eq!(got.len(), 4, "{got:?}");
    for ((a, n), want) in got.iter().zip([40.0, 40.0, 60.0, 60.0]) {
        close(*a, want, "walls");
        assert_eq!(*n, 1);
    }
}

/// A closed body splits into open regions: the box [0, 10]^3 cut by z = 4 gives the bottom
/// and the walls' lower 40 each, 260, and the top and the walls' upper 60 each, 340, each
/// five faces and a sheet. The pieces come in the order of their lowest face, carry the
/// tool's face on their cut lines, and together are the box.
#[test]
fn a_closed_body_splits_into_open_sheets() {
    let closed = box10();
    let level = polygons(&[(
        &[
            [-5.0, -5.0, 4.0],
            [15.0, -5.0, 4.0],
            [15.0, 15.0, 4.0],
            [-5.0, 15.0, 4.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let got = pieces(&closed, &level);
    assert_eq!(got.len(), 2, "{got:?}");
    for ((a, n), want) in got.iter().zip([260.0, 340.0]) {
        close(*a, want, "halves");
        assert_eq!(*n, 5);
    }
    let tool_face = level.faces().next().unwrap().id();
    let done = split(&closed, &level).unwrap();
    for d in &done {
        assert!(!d.body.regions().any(scx_brep::Region::is_solid), "a sheet");
        let cut = d.body.edges().filter(|e| {
            d.changes.edges.origins(e.id()).is_some_and(|os| {
                os.contains(Origin::Operand(
                    Operand::from_raw(1),
                    Entity::Face(tool_face),
                ))
            })
        });
        assert_eq!(cut.count(), 4, "the rim is the cut");
    }
}

/// A split refuses what a trim does: a tool that misses a sheet or a box, a solid tool, and
/// the sheet itself.
#[test]
fn a_split_refuses_non_cuts_and_solid_tools() {
    let target = square(0.0, 10.0, 0.0);
    let far = square(0.0, 10.0, 20.0);
    for (name, a) in [("sheet", &target), ("box", &box10())] {
        match split(a, &far) {
            Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::DoesNotCut))) => {}
            other => panic!("{name}: {other:?}"),
        }
    }
    match split(&target, &box10()) {
        Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::NotSheet(o)))) => {
            assert_eq!(o, Operand::from_raw(1));
        }
        other => panic!("{other:?}"),
    }
    // The same sheet twice lies along itself: no cut line separates two regions.
    match split(&target, &target) {
        Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::DoesNotCut))) => {}
        other => panic!("itself: {other:?}"),
    }
}
