// Written for solidcorex. Apache-2.0.
//! BB1 (75 §8.3, Q4, Q5): the step-7 work tables against the pin, from the outside.
//!
//! `cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example step7_work`. Nothing here is a counter in a
//! library: scx's own `Report::work` and `Budget::used` are public values, the pin is timed
//! (its work has no counter and the pin is read-only), and the pin's retries are read from
//! outside: `union_copies` retried exactly when one plain `boolean` of the same operands
//! fails. Three tables:
//!
//! 1. **R2**: each union's scx work and time against the pin's `union_copies` time, and
//!    whether the pin had to retry (the #20408 records and coaxial collars in both operand
//!    orders among them).
//! 2. **Q4**: `boolean_all` (the fold) against `merge` + `select` and the pin's `union_all`.
//! 3. **Q5**: loft pairing of two n-gons: scx's cells charged and time, against the pin's
//!    time and the grid's cell count (its exact search visits the whole grid per start).

// A timing harness over fixed inputs: wall clocks, libm for the generated n-gons, and indexing
// of known-sized lists are the point, not a hazard.
#![allow(
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::or_fun_call
)]

use scx_brep::op::PlainCx;
use std::time::Instant;

use scx_boolean::{BooleanOp, Faces, Rule, boolean, boolean_all, merge};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{MAX_CELLS, pair};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::analytic::Frame as TFrame;
use scx_testkit::recipe::{self, Op, Part, Shape};
use solidcore_ops as ops;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// The median wall time in milliseconds of `reps` runs.
fn median_ms(reps: usize, mut f: impl FnMut()) -> f64 {
    let mut t: Vec<f64> = (0..reps)
        .map(|_| {
            let s = Instant::now();
            f();
            s.elapsed().as_secs_f64() * 1e3
        })
        .collect();
    t.sort_by(f64::total_cmp);
    t[t.len() / 2]
}

fn reps_for(first_ms: f64) -> usize {
    if first_ms > 2000.0 {
        1
    } else if first_ms > 200.0 {
        3
    } else {
        9
    }
}

fn scx_part(p: &Part) -> Option<Brep> {
    let doc = Document::default();
    let f = &p.frame;
    let fr = Frame::new(
        Point3::new(f.origin[0], f.origin[1], f.origin[2]),
        Vec3::new(f.z[0], f.z[1], f.z[2]),
        Vec3::new(f.x[0], f.x[1], f.x[2]),
    )?;
    match &p.shape {
        Shape::Block { size } => scx_make::block(&fr, size.map(mm), &mut PlainCx::new().cx(&doc))
            .ok()
            .map(|m| m.body),
        Shape::Cylinder { radius, height } => {
            scx_make::cylinder(&fr, mm(*radius), mm(*height), &mut PlainCx::new().cx(&doc))
                .ok()
                .map(|m| m.body)
        }
        Shape::Cone { radii, height } => scx_make::cone(
            &fr,
            radii.map(mm),
            mm(*height),
            &mut PlainCx::new().cx(&doc),
        )
        .ok()
        .map(|m| m.body),
        Shape::Sphere { radius } => {
            scx_make::sphere(&fr, mm(*radius), &mut PlainCx::new().cx(&doc))
                .ok()
                .map(|m| m.body)
        }
        Shape::Torus { major, minor } => {
            scx_make::torus(&fr, mm(*major), mm(*minor), &mut PlainCx::new().cx(&doc))
                .ok()
                .map(|m| m.body)
        }
        Shape::Extrusion { .. } => None,
    }
}

/// The pin's body of a part: its primitive at the origin along z, moved by the frame (the
/// kernel's matrices are row vectors: the axes, then the origin).
fn pin_part(p: &Part) -> Option<ops::Body> {
    let b = match &p.shape {
        Shape::Block { size } => ops::make_box([0.0; 3], *size),
        Shape::Cylinder { radius, height } => ops::make_cylinder([0.0; 3], *radius, *height),
        Shape::Cone { radii, height } => ops::make_cone([0.0; 3], radii[0], radii[1], *height),
        Shape::Sphere { radius } => ops::make_sphere([0.0; 3], *radius),
        Shape::Torus { major, minor } => ops::make_torus([0.0; 3], *major, *minor),
        Shape::Extrusion { .. } => return None,
    }
    .ok()?;
    let f = &p.frame;
    let y = [
        f.z[1] * f.x[2] - f.z[2] * f.x[1],
        f.z[2] * f.x[0] - f.z[0] * f.x[2],
        f.z[0] * f.x[1] - f.z[1] * f.x[0],
    ];
    let m = [
        [f.x[0], f.x[1], f.x[2], 0.0],
        [y[0], y[1], y[2], 0.0],
        [f.z[0], f.z[1], f.z[2], 0.0],
        [f.origin[0], f.origin[1], f.origin[2], 1.0],
    ];
    b.transform(&m).ok()?;
    Some(b)
}

fn world(origin: [f64; 3]) -> TFrame {
    TFrame {
        origin,
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    }
}

fn block(o: [f64; 3], size: [f64; 3]) -> Part {
    Part {
        frame: world(o),
        shape: Shape::Block { size },
    }
}

/// A cylinder on the x axis from `x0` to `x1` (`algebra.rs`'s collar).
fn collar(x0: f64, x1: f64, radius: f64) -> Part {
    Part {
        frame: TFrame {
            origin: [x0, 0.0, 0.0],
            x: [0.0, 1.0, 0.0],
            y: [0.0, 0.0, 1.0],
            z: [1.0, 0.0, 0.0],
        },
        shape: Shape::Cylinder {
            radius,
            height: x1 - x0,
        },
    }
}

fn scx_union(a: &Brep, b: &Brep) -> Result<u64, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .map(|d| d.report.work)
        .map_err(|e| format!("{e:?}"))
}

/// An operand: its parts united (not timed), in scx and in the pin.
fn scx_operand(parts: &[Part]) -> Option<Brep> {
    let mut it = parts.iter();
    let mut acc = scx_part(it.next()?)?;
    for p in it {
        let tool = scx_part(p)?;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        acc = boolean(&acc, &tool, BooleanOp::Union, &mut cx).ok()?.body;
    }
    Some(acc)
}

fn pin_operand(parts: &[Part]) -> Option<ops::Body> {
    ops_fixes();
    let mut it = parts.iter();
    let mut acc = pin_part(it.next()?)?;
    for p in it {
        acc = ops::boolean::boolean(acc, pin_part(p)?, ops::BooleanOp::Union).ok()??;
    }
    Some(acc)
}

/// One R2 row: the operands as scx and as the pin build them.
fn r2_row(name: &str, a: &[Part], b: &[Part]) {
    let (Some(sa), Some(sb), Some(pa), Some(pb)) = (
        scx_operand(a),
        scx_operand(b),
        pin_operand(a),
        pin_operand(b),
    ) else {
        println!("{name:<34} skipped (a part neither side builds here)");
        return;
    };
    ops_fixes();
    let work = scx_union(&sa, &sb);
    let t0 = Instant::now();
    let _ = scx_union(&sa, &sb);
    let reps = reps_for(t0.elapsed().as_secs_f64() * 1e3);
    let scx_ms = median_ms(reps, || {
        let _ = scx_union(&sa, &sb);
    });
    // the pin: one plain attempt, then the whole `union_copies`
    let single = || {
        ops::boolean::boolean(
            pa.copy().unwrap(),
            pb.copy().unwrap(),
            ops::BooleanOp::Union,
        )
    };
    let single_ok = matches!(single(), Ok(Some(_)));
    let t0 = Instant::now();
    let both = ops::boolean::union_copies(&pa, &pb);
    let reps = reps_for(t0.elapsed().as_secs_f64() * 1e3);
    let pin_ms = median_ms(reps, || {
        let _ = ops::boolean::union_copies(&pa, &pb);
    });
    let single_ms = median_ms(reps, || {
        let _ = single();
    });
    println!(
        "{name:<34} scx work {:>7} {:>9.3} ms | pin union_copies {:>9.3} ms ({}), one try {:>9.3} ms ({}) | retried {} | ratio pin/scx {:.1}",
        work.as_ref()
            .map_or_else(|e| e.chars().take(24).collect(), u64::to_string),
        scx_ms,
        pin_ms,
        if matches!(both, Ok(Some(_))) {
            "ok"
        } else {
            "fails"
        },
        single_ms,
        if single_ok { "ok" } else { "fails" },
        if single_ok { "no" } else { "yes" },
        pin_ms / scx_ms
    );
}

fn ops_fixes() {
    ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
        .unwrap();
}

fn table_r2() {
    println!("== R2: union, scx once against the pin's union_copies ==");
    for r in recipe::all(1e-5) {
        let [s] = r.steps.as_slice() else { continue };
        if s.op != Op::Union {
            continue;
        }
        r2_row(
            r.name,
            std::slice::from_ref(&r.base),
            std::slice::from_ref(&s.tool),
        );
    }
    // coaxial collars, both orders, bare and on blocks; overlap 2 and a shared ring
    for (label, a1, b0, blocks) in [
        ("collars bare overlap 2", 5.0, 3.0, false),
        ("collars bare ring", 4.0, 4.0, false),
        ("collars blocks overlap 2", 5.0, 3.0, true),
        ("collars blocks ring", 4.0, 4.0, true),
    ] {
        let (ba, bb) = (
            block([-6.0, -3.0, -3.0], [6.0, 9.0, 9.0]),
            block([8.0, -3.0, -3.0], [6.0, 9.0, 9.0]),
        );
        let (ca, cb) = (collar(0.0, a1, 1.3), collar(b0, 8.0, 1.3));
        let (oa, ob) = if blocks {
            (vec![ba, ca], vec![bb, cb])
        } else {
            (vec![ca], vec![cb])
        };
        r2_row(&format!("{label} A+B"), &oa, &ob);
        r2_row(&format!("{label} B+A"), &ob, &oa);
    }
    // the #20408 records, on the pin alone (scx cannot read an SMLib record)
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../sc-wt/scx-pin-08ddd4cd09/solidcore/crates/solidcore-ops/tests/data/"
    );
    let rd = |n: &str| {
        std::fs::read(format!("{dir}{n}"))
            .ok()
            .and_then(|b| ops::Body::from_smb(b, false).ok())
    };
    if let (Some(a), Some(b)) = (rd("issue_20408_hoop.smb"), rd("issue_20408_back.smb")) {
        ops_fixes();
        let single =
            || ops::boolean::boolean(a.copy().unwrap(), b.copy().unwrap(), ops::BooleanOp::Union);
        let single_ok = matches!(single(), Ok(Some(_)));
        let pin_ms = median_ms(3, || {
            let _ = ops::boolean::union_copies(&a, &b);
        });
        let single_ms = median_ms(3, || {
            let _ = single();
        });
        println!(
            "{:<34} scx unreadable            | pin union_copies {pin_ms:>9.3} ms, one try {single_ms:>9.3} ms ({}) | retried {}",
            "issue-20408 records",
            if single_ok { "ok" } else { "fails" },
            if single_ok { "no" } else { "yes" }
        );
    } else {
        println!("issue-20408 records: the .smb files are not readable here");
    }
}

fn chain(n: usize) -> Vec<Part> {
    (0..n)
        .map(|i| block([i as f64, 0.0, 0.0], [1.5, 1.0, 1.0]))
        .collect()
}

fn table_q4() {
    println!("== Q4: n-ary union, the fold against the merge and the pin's union_all ==");
    for n in [3usize, 5, 8, 16] {
        let parts = chain(n);
        let bodies: Vec<Brep> = parts.iter().filter_map(scx_part).collect();
        let rest: Vec<&Brep> = bodies[1..].iter().collect();
        let all: Vec<&Brep> = bodies.iter().collect();
        let doc = Document::default();
        let run_fold = || {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean_all(&bodies[0], &rest, BooleanOp::Union, &mut cx).map(|d| d.report.work)
        };
        let run_merge = || {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let m = merge(&all, &mut cx)?;
            let rule = Rule {
                solid: &|m| m.bits() != 0,
                faces: Faces::Boundary,
            };
            m.select(&rule, &mut cx).map(|d| d.report.work)
        };
        ops_fixes();
        let pin = || ops::boolean::union_all(parts.iter().filter_map(pin_part).collect());
        let fold = run_fold();
        let merged = run_merge();
        let fold_ms = median_ms(5, || {
            let _ = run_fold();
        });
        let merge_ms = median_ms(3, || {
            let _ = run_merge();
        });
        let pin_ms = median_ms(5, || {
            let _ = pin();
        });
        println!(
            "chain of {n:>2} blocks: fold work {:>8} {fold_ms:>9.3} ms | merge+select work {:>8} {merge_ms:>9.3} ms | pin union_all {pin_ms:>9.3} ms",
            fold.map_or("fail".into(), |w| w.to_string()),
            merged.map_or_else(|e| format!("{e:?}"), |w| w.to_string()),
        );
    }
}

/// A regular n-gon of radius `r`, turned by `turn` radians, as a counter-clockwise loop.
fn ngon(n: usize, r: f64, turn: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let a = turn + std::f64::consts::TAU * i as f64 / n as f64;
            [r * a.cos(), r * a.sin()]
        })
        .collect()
}

fn table_q5() {
    println!("== Q5: loft pairing of two n-gons (MAX_CELLS = {MAX_CELLS}) ==");
    for n in [10usize, 100, 1000, 2000] {
        let (pa, pb) = (ngon(n, 10.0, 0.0), ngon(n, 12.0, 0.3 / n as f64 * 10.0));
        let segs = |p: &[[f64; 2]]| -> Vec<Segment> {
            (0..p.len())
                .map(|i| {
                    let (a, b) = (p[i], p[(i + 1) % p.len()]);
                    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
                })
                .collect()
        };
        let (sa, sb) = (segs(&pa), segs(&pb));
        let run = || {
            let mut budget = Budget::unlimited();
            let r = pair(&[&sa, &sb], &mut budget, &Stop::new());
            (r.map(|p| p.is_optimal()), budget.used())
        };
        let (ans, cells) = run();
        let t0 = Instant::now();
        let _ = run();
        let reps = reps_for(t0.elapsed().as_secs_f64() * 1e3);
        let scx_ms = median_ms(reps, || {
            let _ = run();
        });
        // the pin
        let seg2 = |p: &[[f64; 2]]| -> Vec<cad_values::Seg2> {
            (0..p.len())
                .map(|i| {
                    let (a, b) = (p[i], p[(i + 1) % p.len()]);
                    cad_values::Seg2::Line {
                        a: cad_values::Vec2::new(a[0], a[1]),
                        b: cad_values::Vec2::new(b[0], b[1]),
                    }
                })
                .collect()
        };
        let sections = |z: f64, p: &[[f64; 2]]| ops::sweep::LoftSection {
            plane: cad_values::Plane {
                origin: cad_values::Vec3::new(0.0, 0.0, z),
                ..cad_values::Plane::XY
            },
            segs: seg2(p),
        };
        let given = [sections(0.0, &pa), sections(5.0, &pb)];
        let pin = || ops::sweep::match_loft_sections(&given, 100_000);
        let t0 = Instant::now();
        let pin_ok = pin().map(|o| o.is_some());
        let reps = reps_for(t0.elapsed().as_secs_f64() * 1e3);
        let pin_ms = median_ms(reps, || {
            let _ = pin();
        });
        let grid = (n as u64 + 1) * (n as u64 + 1);
        println!(
            "n = {n:>4}: grid {grid:>8} cells ({}) | scx cells charged {cells:>10} {scx_ms:>10.3} ms, {} | pin {pin_ms:>10.3} ms ({:?})",
            if grid as usize <= MAX_CELLS {
                "exact"
            } else {
                "banded"
            },
            match ans {
                Ok(true) => "optimal",
                Ok(false) => "unproven",
                Err(_) => "error",
            },
            pin_ok.map_err(|e| format!("{e:?}"))
        );
    }
}

fn main() {
    let which = std::env::args().nth(1).unwrap_or_default();
    if which.is_empty() || which == "r2" {
        table_r2();
    }
    if which.is_empty() || which == "q4" {
        table_q4();
    }
    if which.is_empty() || which == "q5" {
        table_q5();
    }
}
