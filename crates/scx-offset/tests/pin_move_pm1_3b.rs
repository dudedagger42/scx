// Written for solidcorex. Apache-2.0.
//! The deferred shell and offset scenarios of the pin moves of research 80 `PM1-3b` tables b
//! and c (`PM1-3b-bce as built`), each against its closed form:
//!
//! - #23121 (solidcraft#22865): a boss of radius 2.4 on a 60 x 40 x 25 block, tangent to the
//!   block's side or a hair inside it, shelled closed by a wall reaching the boss's radius:
//!   the boss stays solid and the cavity is the block's alone.
//! - #23003: a closed smooth outline extruded 10, shelled closed by 1, then its outer top
//!   face offset out and in: the body grows by the offset times the outline's area and the
//!   cavity stays.
//! - #16395 (solidcraft#2350): a chamfered rib on a 20 x 20 x 14 base, shelled open at the
//!   bottom or at a side, against the pin's analytic cavities.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, Settle, VolumeEnclosure, enclose_volume, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// `body` shelled closed (no face open) or open at `open`, by `t` (negative: inwards).
fn shelled(body: &Brep, open: &[FaceId], t: f64) -> Result<Brep, String> {
    with_cx(|cx| shell(body, open, mm(t), Join::Extend, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The plane face through `p` square to `n`.
fn plane_face(b: &Brep, p: [f64; 3], n: [f64; 3]) -> FaceId {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], Document::default().resolution()).unwrap()
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// Every failure of `cases`, each `Err` naming its case.
fn failures(cases: impl IntoIterator<Item = Result<(), String>>) -> Vec<String> {
    cases.into_iter().filter_map(Result::err).collect()
}

fn near(case: &str, got: f64, want: f64, rel: f64) -> Result<(), String> {
    if (got - want).abs() <= rel * want.abs() {
        Ok(())
    } else {
        Err(format!("{case}: {got} vs {want}"))
    }
}

// ------------------------------------------------------------------- #23121

/// #23121: the block `[-30, 30] x [-20, 20] x [0, 25]` with a boss of radius 2.4 and height
/// 4.8 on its top, its side tangent to the block's `+x` side (`inside` 0) or that far inside
/// it, shelled closed with a wall of 2.4 or 3: the boss's inset collapses, so it stays solid
/// and the cavity is the block's alone.
#[test]
fn a_boss_tangent_to_the_rim_stays_solid_when_shelled_closed() {
    let (r, h) = (2.4, 4.8);
    let mut cases = Vec::new();
    for inside in [0.0, 1e-5, 2e-5, 1e-4] {
        for t in [2.4, 3.0] {
            let case = format!("inside {inside}, wall {t}");
            let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
            let boss = scx_make::cylinder(
                &up([30.0 - r - inside, 0.0, 25.0]),
                mm(r),
                mm(h),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            let body = op(&base, &boss, BooleanOp::Union);
            let void = (60.0 - 2.0 * t) * (40.0 - 2.0 * t) * (25.0 - 2.0 * t);
            cases.push(match shelled(&body, &[], -t) {
                Err(e) => Err(format!("{case}: {e}")),
                Ok(got) if class(&got) != Class::Solid => Err(format!("{case}: not solid")),
                Ok(got) => near(&case, vol(&got), 60_000.0 + PI * r * r * h - void, 1e-9),
            });
        }
    }
    let failed = failures(cases);
    assert!(failed.is_empty(), "{failed:#?}");
}

// ------------------------------------------------------------------- #23003

/// The periodic cubic spline through `pts`, uniform in its parameter, as one Bézier cubic a
/// span: the derivatives from the cyclic system `D[i-1] + 4 D[i] + D[i+1] = 3 (P[i+1] -
/// P[i-1])`, solved by Gauss-Seidel to rounding (the system is strictly diagonally dominant).
fn periodic_spline(pts: &[[f64; 2]]) -> Vec<[[f64; 2]; 4]> {
    let n = pts.len();
    let mut d = vec![[0.0; 2]; n];
    for _ in 0..200 {
        for i in 0..n {
            let (a, b) = ((i + n - 1) % n, (i + 1) % n);
            for k in 0..2 {
                d[i][k] = (3.0 * (pts[b][k] - pts[a][k]) - d[a][k] - d[b][k]) / 4.0;
            }
        }
    }
    (0..n)
        .map(|i| {
            let j = (i + 1) % n;
            let (p, q) = (pts[i], pts[j]);
            [
                p,
                [p[0] + d[i][0] / 3.0, p[1] + d[i][1] / 3.0],
                [q[0] - d[j][0] / 3.0, q[1] - d[j][1] / 3.0],
                q,
            ]
        })
        .collect()
}

/// The area inside the closed chain of cubics, `1/2 ∮ (x dy - y dx)`: a quintic in the
/// parameter on each span, exact by three-point Gauss-Legendre.
fn bezier_area(spans: &[[[f64; 2]; 4]]) -> f64 {
    let g = (0.6_f64).sqrt();
    let nodes = [
        (0.5 * (1.0 - g), 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 * (1.0 + g), 5.0 / 18.0),
    ];
    let mut sum = 0.0;
    for s in spans {
        for &(t, w) in &nodes {
            let u = 1.0 - t;
            let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
            let db = [
                -3.0 * u * u,
                3.0 * u * u - 6.0 * u * t,
                6.0 * u * t - 3.0 * t * t,
                3.0 * t * t,
            ];
            let (mut p, mut dp) = ([0.0; 2], [0.0; 2]);
            for k in 0..4 {
                for c in 0..2 {
                    p[c] += b[k] * s[k][c];
                    dp[c] += db[k] * s[k][c];
                }
            }
            sum += w * 0.5 * (p[0] * dp[1] - p[1] * dp[0]);
        }
    }
    sum.abs()
}

/// #23003: the closed smooth outline through the pin's eight points extruded 10 and shelled
/// closed by 1, then its outer top face offset by +2 and by -0.5: the body gains the offset
/// times the outline's area, and stays solid with its cavity.
#[test]
fn a_shelled_spline_prisms_top_offset_by_2_moves_by_its_area() {
    shelled_prism_top_offset_moves_by_its_area(2.0);
}

#[test]
fn a_shelled_spline_prisms_top_offset_by_minus_half_moves_by_its_area() {
    shelled_prism_top_offset_moves_by_its_area(-0.5);
}

/// The test above for the offset `d` (a test each since TB7, one test for both before); the
/// prism, its shell and the enclosure before are built again for each.
fn shelled_prism_top_offset_moves_by_its_area(d: f64) {
    let pts = [
        [50.0, 0.0],
        [37.9, 7.57],
        [0.0, 9.0],
        [-37.9, 7.57],
        [-50.0, 0.0],
        [-32.9, -6.57],
        [0.0, -11.0],
        [32.9, -6.57],
    ];
    let spans = periodic_spline(&pts);
    let area = bezier_area(&spans);
    let pt = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let outline: Vec<Segment> = spans
        .iter()
        .map(|s| Segment::cubic(pt(s[0]), pt(s[1]), pt(s[2]), pt(s[3])))
        .collect();
    let prism = scx_make::extrude(
        &region(outline),
        &up([0.0; 3]),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    close_to("prism", vol(&prism), 10.0 * area);
    let hollow = shelled(&prism, &[], -1.0).unwrap();
    // Outside, the solid wall and the closed void.
    assert_eq!(hollow.regions().len(), 3);
    // The estimate's own error on this body is about 1e-4 (it moves by that much when the
    // body is only translated), so the move is judged against certified enclosures.
    let width = 2e-2;
    let before = enclosed(&hollow, width);
    let mut cases = Vec::new();
    {
        let case = format!("offset {d}");
        let top = plane_face(&hollow, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
        let got = with_cx(|cx| offset_faces(&hollow, &[(top, mm(d))], Join::Extend, cx));
        cases.push(match got {
            Err(e) => Err(format!("{case}: {e:?}")),
            Ok(done) if class(&done.body) != Class::Solid => Err(format!("{case}: not solid")),
            // The pin's test (#23003): the outer shell and the closed void, each face kept,
            // the void still empty and the moved top wall solid.
            Ok(done)
                if done.body.shells().len() != hollow.shells().len()
                    || done.body.regions().len() != hollow.regions().len() =>
            {
                Err(format!("{case}: shells"))
            }
            Ok(done) if done.body.faces().count() != hollow.faces().count() => {
                Err(format!("{case}: faces"))
            }
            Ok(done) if solid_at(&done.body, [0.0, 0.0, 5.0]) => {
                Err(format!("{case}: the void is filled"))
            }
            Ok(done) if !solid_at(&done.body, [0.0, 0.0, 10.0 + d - 0.25]) => {
                Err(format!("{case}: the top wall is not solid"))
            }
            Ok(done) => {
                let after = enclosed(&done.body, width);
                let (lo, hi) = (after.lo - before.hi, after.hi - before.lo);
                if lo <= d * area && d * area <= hi {
                    Ok(())
                } else {
                    Err(format!("{case}: moved by [{lo}, {hi}], want {}", d * area))
                }
            }
        });
    }
    let failed = failures(cases);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Whether `p` lies in a solid region of `b`, away from its boundary.
fn solid_at(b: &Brep, p: [f64; 3]) -> bool {
    let q = Point3::new(p[0], p[1], p[2]);
    match classify_point(b, q, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.region(r).is_some_and(scx_brep::Region::is_solid),
        PointClass::On(e) => panic!("{p:?} on {e:?}"),
        _ => panic!("{p:?}: unknown class"),
    }
}

/// The certified enclosure of `b`'s volume, narrowed to `width`.
fn enclosed(b: &Brep, width: f64) -> VolumeEnclosure {
    let e = enclose_volume(b, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(e.settle, Settle::Reached, "{e:?}");
    e
}

fn close_to(what: &str, got: f64, want: f64) {
    near(what, got, want, 1e-9).unwrap();
}

// ------------------------------------------------------------------- #16395

/// The pin's chamfered rib: the xz outline (0,0), (20,0), (20,14), (1,14), (1,20), (0,19)
/// swept 20 along y, volume 5710.
fn chamfered_rib() -> (Brep, Vec<FaceId>) {
    let outline = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 14.0],
        [1.0, 14.0],
        [1.0, 20.0],
        [0.0, 19.0],
    ]);
    // Local y is world z, the sweep runs along world +y.
    let f = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let made = scx_make::extrude(
        &region(outline),
        &f,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (made.body, made.faces.walls[0].clone())
}

/// #16395: the chamfered rib shelled open at its bottom: by 0.5, 1 and 2 the rib is too thin
/// to hollow and the cavity is the base's alone; by 0.4 the rib hollows too, its cavity a
/// sheet of the rib's inset section.
#[test]
fn a_chamfered_rib_shelled_open_at_the_bottom_is_its_closed_form() {
    let (body, walls) = chamfered_rib();
    close_to("rib", vol(&body), 5710.0);
    let bottom = walls[0];
    let mut cases = Vec::new();
    for t in [0.4, 0.5, 1.0, 2.0] {
        let case = format!("wall {t}");
        let w = 20.0 - 2.0 * t;
        let want = if t < 0.5 {
            let rib = (1.0 - 2.0 * t) * (5.5 + (1.0 - SQRT_2) * t);
            5710.0 - w * (w * (14.0 - t) + rib)
        } else {
            5710.0 - w * w * (14.0 - t)
        };
        cases.push(match shelled(&body, &[bottom], -t) {
            Err(e) => Err(format!("{case}: {e}")),
            Ok(got) => near(&case, vol(&got), want, 1e-9),
        });
    }
    let failed = failures(cases);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// #16395: the chamfered rib shelled open at the side face `x = 0` or at the rib's side face
/// `x = 1`, against the pin's cavity, up to and past the rib's width: from a wall of 1 the rib
/// holds none (`rib_right - left` clamped at 0), and at 1 open at `x = 1` the rib's walls meet
/// and shut the base's cavity off, an enclosed void. The pin builds each but those at a wall
/// of 1 exactly, where its Boolean fails (solidcore bug `shell-rib-at-its-width-relate-conflict`).
#[test]
fn a_chamfered_rib_shelled_open_at_a_side_is_its_closed_form() {
    let (body, walls) = chamfered_rib();
    let mut cases = Vec::new();
    // Wall 3 runs along x = 1 (the rib's side), wall 5 along x = 0.
    for (open_x, face) in [(0.0, walls[5]), (1.0, walls[3])] {
        for t in [0.4, 0.5, 0.9, 1.0, 2.0] {
            let case = format!("open at x = {open_x}, wall {t}");
            let left = if open_x == 0.0 { 0.0 } else { t };
            let rib_right = if open_x == 1.0 { 1.0 } else { 1.0 - t };
            let base_area = (20.0 - t - left) * (14.0 - 2.0 * t);
            let rib_height = 19.0 + (left + rib_right) / 2.0 - SQRT_2 * t - (14.0 - t);
            let rib = f64::max(rib_right - left, 0.0) * rib_height;
            let cavity = (20.0 - 2.0 * t) * (base_area + rib);
            cases.push(match shelled(&body, &[face], -t) {
                Err(e) => Err(format!("{case}: {e}")),
                Ok(got) => near(&case, vol(&got), 5710.0 - cavity, 1e-9),
            });
        }
    }
    let failed = failures(cases);
    assert!(failed.is_empty(), "{failed:#?}");
}
