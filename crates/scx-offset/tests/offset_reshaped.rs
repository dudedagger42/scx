// Written for solidcorex. Apache-2.0.
//! Offsets whose topology changes (research 80 `OF9`): a boss on a block the wall reaches
//! through, a holed plate offset whole whose hole opens into a notch, held to closed forms,
//! the check and equal record bytes on a second run; a slotted frustum whose step face
//! vanishes (`OF15`); the curved case that stays refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_sheet, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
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
fn bx(lo: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &at(lo),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &at(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn cone(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    scx_make::cone(
        &at(o),
        [mm(r0), mm(r1)],
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}
fn plane(b: &Brep, n: [f64; 3], d: f64) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (z.cross(n)).length() < 1e-9
                    && ((p.frame().origin() - Point3::ORIGIN).dot(n) - d).abs() < 1e-7
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn held(run: impl Fn() -> Brep, want: f64) {
    let a = run();
    let v = vol(&a);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&a, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

fn block_with_boss(w: f64) -> Brep {
    let block = bx([0.0; 3], [30.0, 20.0, 10.0]);
    op(
        &block,
        &bx([14.0, 9.0, 10.0], [w, w, 3.0]),
        BooleanOp::Union,
    )
}

#[test]
fn a_boss_the_wall_reaches_through_stays_solid() {
    // The 2 x 2 boss is within 1.2 of its sides everywhere: the cavity is the block's.
    let b = block_with_boss(2.0);
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-1.2), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, 6000.0 + 12.0 - 27.6 * 17.6 * 7.6);
}

#[test]
fn a_boss_wider_than_the_wall_keeps_its_cavity() {
    // The 3 x 3 boss holds a 0.6 x 0.6 x 3 cavity over the block's: no boss is taken off.
    let b = block_with_boss(3.0);
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-1.2), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, 6000.0 + 27.0 - 27.6 * 17.6 * 7.6 - 0.36 * 3.0);
}

fn holed_plate() -> Brep {
    op(
        &bx([0.0; 3], [30.0, 20.0, 6.0]),
        &cyl([15.0, 2.5, -1.0], 1.5, 8.0),
        BooleanOp::Subtract,
    )
}

/// The 27 x 17 x 3 plate less the hole's offset disc r 3, its centre 1 behind the moved front.
fn notched() -> f64 {
    let (r, d) = (3.0_f64, 1.0_f64);
    let segment = r * r * scx_num::fmath::acos(d / r) - d * (r * r - d * d).sqrt();
    (27.0 * 17.0 - (std::f64::consts::PI * r * r - segment)) * 3.0
}

#[test]
fn a_hole_offset_through_the_plates_front_opens_a_notch() {
    let p = holed_plate();
    let run = || {
        with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, notched());
    // Every face of the result is the offset of a face of the plate.
    let done = with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx)).unwrap();
    for f in done.body.faces() {
        assert!(
            done.changes
                .faces
                .origins(f.id())
                .is_some_and(|o| !o.as_slice().is_empty()),
            "{:?}",
            f.id()
        );
    }
}

#[test]
fn a_second_hole_offset_whole_stays_a_hole() {
    let p = op(
        &holed_plate(),
        &cyl([15.0, 12.0, -1.0], 1.0, 8.0),
        BooleanOp::Subtract,
    );
    let run = || {
        with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, notched() - std::f64::consts::PI * 2.5 * 2.5 * 3.0);
}

/// `f` integrated over `[a, b]` by 64-point composite Gauss-Legendre (5 points per panel).
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664];
    let w = [
        0.568_888_888_888_889,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let n = 64;
    let h = (b - a) / f64::from(n);
    let mut sum = 0.0;
    for k in 0..n {
        let c = a + h * (f64::from(k) + 0.5);
        sum += w[0] * f(c);
        for j in 1..3 {
            sum += w[j] * (f(c - 0.5 * h * x[j]) + f(c + 0.5 * h * x[j]));
        }
    }
    0.5 * h * sum
}

/// The slotted frustum: r 10 to r 4 over 20, the half-space y > 6.8 cut away up to z = 10.
fn slotted() -> Brep {
    op(
        &cone([0.0; 3], 10.0, 4.0, 20.0),
        &bx([-20.0, 6.8, -1.0], [40.0, 20.0, 11.0]),
        BooleanOp::Subtract,
    )
}

/// The slotted frustum's sharp core moved in by `t`: the frustum moved in (its radius less
/// `t sqrt(1.09)`, its caps by `t`) less the slot moved out (`y > 6.8 - t`, `z < 10 + t`).
/// The slot's part of each disc is a circular segment; with `u^2 = r(z) - wall` the integrand
/// is smooth up to where the moved wall leaves the cone.
fn slotted_core(t: f64) -> f64 {
    let radius = |z: f64| 10.0 - 0.3 * z - t * 1.09_f64.sqrt();
    let (bottom, top) = (radius(t), radius(20.0 - t));
    let frustum = core::f64::consts::PI / 3.0
        * (20.0 - 2.0 * t)
        * (bottom * bottom + bottom * top + top * top);
    let wall = 6.8 - t;
    let segment =
        |r: f64| r * r * scx_num::fmath::acos(wall / r) - wall * (r * r - wall * wall).sqrt();
    // z = z0 - u^2 / 0.3, dz = 2u / 0.3 du, from u = 0 (the wall leaves) to the slot's top.
    let z0 = (10.0 - t * 1.09_f64.sqrt() - wall) / 0.3;
    let z1 = z0.min(10.0 + t);
    let u_of = |z: f64| (0.3 * (z0 - z)).sqrt();
    let slot = integral(u_of(z1), u_of(t), |u| {
        segment(radius(z0 - u * u / 0.3)) * 2.0 * u / 0.3
    });
    frustum - slot
}

fn area_of(b: &Brep) -> f64 {
    scx_mass::area(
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
fn a_slotted_frustum_whose_step_face_vanishes_shells() {
    // At t = 1 the moved slot wall (y = 5.8) leaves the moved cone below the moved step
    // (z = 11), so the step face vanishes and the wall meets the cone (research 80 `OF15`).
    let b = slotted();
    let core0 = slotted_core(0.0);
    assert!((vol(&b) - core0).abs() <= 1e-9 * core0);
    for t in [1.0, 0.1] {
        let run = || {
            with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
                .unwrap()
                .body
        };
        held(run, core0 - slotted_core(t));
        // An independent construction: the body less the moved frustum less the moved slot.
        let s = 1.09_f64.sqrt();
        let moved = cone(
            [0.0, 0.0, t],
            10.0 - 0.3 * t - t * s,
            10.0 - 0.3 * (20.0 - t) - t * s,
            20.0 - 2.0 * t,
        );
        let cavity = op(
            &moved,
            &bx([-20.0, 6.8 - t, -1.0], [40.0, 20.0, 11.0 + t]),
            BooleanOp::Subtract,
        );
        let want = op(&b, &cavity, BooleanOp::Subtract);
        let got = run();
        let (a, w) = (area_of(&got), area_of(&want));
        assert!((a - w).abs() <= 1e-9 * w, "area {a} != {w}");
        assert!((vol(&got) - vol(&want)).abs() <= 1e-9 * vol(&want));
    }
}

#[test]
fn a_ledge_frustum_tangent_to_its_walls_shells_with_a_vertex_cap() {
    // The box's side planes are tangent to the cylinder along a ruling and to the cone's foot
    // at a point: at the foot's vertex the four faces' offsets have no common point, and the
    // replace caps it with a small plane face as the pin's `step_gaps::cap_vertex_gaps` does
    // (row `PT16c`, Sampled `VertexGapCap`; research 80 `OF15` refused it before). Closed
    // form: the body less its cavity, the cone's part by its slices' radius cubed.
    use std::f64::consts::PI;
    let (tan, cos) = (0.017_455_064_928_217_585_f64, 0.999_847_695_156_391_3_f64);
    let (r0, h, len) = (27.5, 30.0, 69.94);
    let ledge = op(
        &op(
            &cone([0.0; 3], r0, r0 + h * tan, h),
            &cyl([0.0, 0.0, -h], r0, h),
            BooleanOp::Union,
        ),
        &bx([-r0, 0.0, -h], [2.0 * r0, len, h]),
        BooleanOp::Union,
    );
    let open = [
        plane(&ledge, [0.0, 1.0, 0.0], len),
        plane(&ledge, [0.0, 0.0, 1.0], h),
    ];
    let top = r0 + h * tan;
    let whole =
        PI / 3.0 * h * (r0 * r0 + r0 * top + top * top) + (PI * r0 * r0 / 2.0 + 2.0 * r0 * len) * h;
    for t in [0.5, 1.0, 2.0] {
        let wall = r0 - t;
        let cube = |z: f64| {
            let r = r0 + z * tan - t / cos;
            r * r * r
        };
        let squared = |z0: f64, z1: f64| (cube(z1) - cube(z0)) / (3.0 * tan);
        let z1 = t * (1.0 / cos - 1.0) / tan;
        let cavity = (PI * wall * wall / 2.0 + 2.0 * wall * len) * (h - 2.0 * t)
            + PI * wall * wall / 2.0 * (z1 + t)
            + PI / 2.0 * squared(-t, z1)
            + PI * squared(z1, h);
        let got = with_cx(|cx| shell(&ledge, &open, mm(-t), Join::Extend, cx))
            .unwrap()
            .body;
        let (v, want) = (vol(&got), whole - cavity);
        assert!((v - want).abs() <= 1e-6 * want, "{t}: {v} != {want}");
        let owed = scx_brep::op::sampled_warnings(&got)
            .into_iter()
            .filter_map(|w| match w.kind {
                scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert!(
            owed.contains(&scx_num::cert::Owed::VertexGapCap),
            "{t}: {owed:?}"
        );
    }
}

#[test]
fn a_mirrored_slotted_frustum_with_a_reversed_cone_shells_as_its_mirror() {
    // PF1061: the slotted frustum mirrored through z = 10 (r 4 at the bottom, r 10 at the
    // top). Its cone runs `v` down its frame's z (sense reversed); read as the cone of the
    // frame's z it would be the frustum's mirror, the frustum itself. Truth: the mirror of
    // the slotted frustum's shell, so the same volume, and the mirror of its independent
    // construction.
    let flip =
        scx_num::math::Affine::reflection(Point3::new(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0))
            .unwrap();
    let mirrored = |b: &Brep| {
        let doc = Document::default();
        let mut d = b.edit();
        d.transform(&flip, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    let b = mirrored(&slotted());
    let reversed = b.faces().any(
        |f| matches!(f.surface(), Surface::Cone(c) if c.sense() == scx_num::frame::Sense::Reversed),
    );
    assert!(
        reversed,
        "the mirrored cone keeps its frame's z and reverses its sense"
    );
    let core0 = slotted_core(0.0);
    assert!((vol(&b) - core0).abs() <= 1e-9 * core0);
    for t in [1.0, 0.1] {
        let run = || {
            with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
                .unwrap()
                .body
        };
        held(run, core0 - slotted_core(t));
        let s = 1.09_f64.sqrt();
        let moved = cone(
            [0.0, 0.0, t],
            10.0 - 0.3 * t - t * s,
            10.0 - 0.3 * (20.0 - t) - t * s,
            20.0 - 2.0 * t,
        );
        let cavity = op(
            &moved,
            &bx([-20.0, 6.8 - t, -1.0], [40.0, 20.0, 11.0 + t]),
            BooleanOp::Subtract,
        );
        let want = mirrored(&op(&slotted(), &cavity, BooleanOp::Subtract));
        let got = run();
        let (a, w) = (area_of(&got), area_of(&want));
        assert!((a - w).abs() <= 1e-9 * w, "area {a} != {w}");
        assert!((vol(&got) - vol(&want)).abs() <= 1e-9 * vol(&want));
    }
}
