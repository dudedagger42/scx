// Written for solidcorex. Apache-2.0.
//! The rig's Boolean corpus (the pin's `kernel_cases/booleans`) through `scx_boolean` beside
//! the pin's `solidcore_ops::boolean` (research 81 row `PR1`), shaped as `t_fillets`.
//!
//! **What runs.** Every `boolean` and `union_all` step of every case, on the recorded bodies
//! it starts from (through the case's `copy` and `tagged` steps). scx reads a record with
//! `scx_import_sc` (the record, then `build` and `finish`); the pin reads it with
//! `Body::from_record`, under every upstream fix, as the rig does. A step whose operand an
//! earlier step made has no recorded body. An earlier Boolean's result is threaded through as
//! scx's own (never the pin's); an extrusion of lines and a straight-path sweep of a line or
//! circle profile are built with `scx_make`; any other constructor lands `unsupported` and
//! names it. A call whose earlier step is not built lands `unsupported earlier <how> <name>`
//! (never `differs`). The pin side runs only on recorded operands.
//!
//! **How a call lands** (one line per call in `booleans_count.txt`: `key outcome detail`):
//! - `built truth+pin` / `built truth`: scx built a result whose volume is the case's
//!   closed-form `expected.volume_mm3` within its tolerance (the rig's rule); `+pin` where the
//!   pin's volume and area also agree with scx's at 1e-6;
//! - `built pin`: no closed form for the call, and scx's volume and area equal the pin's at 1e-6;
//! - `built unchecked`: scx built, and nothing to judge it by (no closed form and the pin
//!   refused or was not measurable);
//! - `built sampled owed=<Kind>`: built by a ported method scx has not certified
//!   (`Basis::Sampled`, 04 §1 12-01) and meeting the closed form, or with none the pin's
//!   volume and area at 1e-6; otherwise `differs sampled owed=<Kind>`, which fails the run;
//! - `differs truth <rel>` / `differs pin <rel>`: scx built and the volume is off the closed
//!   form, or (no closed form) off the pin's volume or area, by a relative error at most the
//!   power of ten shown;
//! - `refused <name>` / `unsupported <name>` / `failed <name>`: scx's stable error name
//!   (`refused truth <name>` where the case expects a refusal);
//! - `input <why>`: the record does not open, or the step does not map.
//!
//! Every count line ends with `pin=<category>`: what the pin landed (`built`, `refused`,
//! `unsupported`, `failed` or `input`), so a call scx does not build reads as a gap (the pin
//! builds it) or parity (it also fails).
//!
//! The truth is `expected.volume_mm3` of a case whose one result body is the call's output
//! (the rig's rule; a case with several results or none gets none). Where the pin disagrees
//! with a met truth the line says `built truth` alone and the write-up (81 §59) lists it.
//!
//! **The gate.** This is a progress count, not the step-9 gate: the test fails when a call
//! lands worse than `booleans_count.txt` records, or builds a volume that misses its closed
//! form and is not listed in `KNOWN`; a listed call that stops missing fails too, so the
//! list stays current. `SCX_BLESS_BOOLEANS=1` rewrites the file. The whole table, scx and
//! pin side by side, goes to `booleans_outcomes.txt` in the test's temporary directory.

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Read as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::{boundaries, sampled};
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};

const BLESS: &str = "SCX_BLESS_BOOLEANS";
const COUNT: &str = include_str!("booleans_count.txt");
const COUNT_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/booleans_count.txt");
/// Case files whose recorded `volume_mm3` is off: case, recorded, true. The files are copies
/// of the pin's (`cargo xtask sync-pin-cases --check`), so they are corrected here.
///
/// `3850-hole-through-wall-after-cross-cut` is the cross-cut body less the hole, with no
/// volume code of either kernel (tanh-sinh at 50 digits, the same at two steps):
/// - the cross-cut body: `V0 = Int_{-25}^{25} w(y) (50 - h(y)) dy`, with
///   `w = 2 sqrt(625 - y^2) - 25 [|y| < 12.5]` and `h = 2 sqrt(400 - y^2)` for `|y| < 20`, else
///   0, split at 12.5 and 20: 32897.506004279837.
/// - the hole: `H = Int over x^2 + w^2 <= 25 of sqrt(625 - x^2) - sqrt(400 - w^2)`
///   = 395.201538294041. `sqrt(400 - w^2)` is at least 19.36 there, so the 12.5 of the file's
///   `max` is never taken.
/// - `V0 - H = 32502.304465985796`.
///
/// The file's 32502.3067 is its `method`'s `32897.506 - 395.1993`: the same integrals and the
/// right `V0`, but a hole of "395.199 (python quadrature)", 2.2e-3 too small. That figure could
/// not be reproduced: the rule used is not recorded, and midpoint grids of 200 to 2000 cells a
/// side over the same integral do not give it.
///
/// `018-external-m10-both-hands` is a d10 x 30 cylinder less a right-hand and a left-hand
/// groove. The file's 1804.920030661 is right for grooves on true helices. The file's tool is not
/// that body: its walls are rational quadratics of 16 arcs a turn, whose points at an angle `x`
/// from an arc's middle stand at `z = P a sin(x) / (2 pi sin(a))` from it, `a = pi / 16`, where
/// a helix has `P x / (2 pi)`: up to 1.16e-4 off along the axis. (All its walls, sampled, are
/// this to 1.5e-14, its roots cylinders of radius `r1 = 5 - 5 H / 8`.) At a fixed angle the
/// grooves repeat every `P` along the axis and the cylinder is 20 `P` long, so each groove alone
/// still takes the fraction `g(r)` of the ideal one, and only what the two share moves, with the
/// distance `D` between them along the axis:
/// - ideal: `2 pi L Int_0^5 r (1 - g)^2 dr = 1804.920030660687`, the file's figure.
/// - the shared part less the ideal one:
///   `L Int_{r1}^5 r Int_0^{2 pi} O(D(t), g) / P - g^2 dt dr = 0.004731880225`, `O` the overlap
///   per pitch of two grooves `g P` wide and `D` apart, linear between its kinks, which the
///   rule is split at. Gauss with 8 points on 50 to 1600 pieces in `r`: the same to 1e-14.
/// - together 1804.924762540911, good to about 1e-11 (the rounding of doubles at this size).
const CORRECTED: [(&str, f64, f64); 2] = [
    (
        "3850-hole-through-wall-after-cross-cut",
        32_502.306_7,
        32_502.304_465_985_796,
    ),
    (
        "018-external-m10-both-hands",
        1_804.920_030_661,
        1_804.924_762_540_911,
    ),
];

/// The true volume of case `name`, whose file records `recorded` ([`CORRECTED`]).
fn true_volume(name: &str, recorded: f64) -> f64 {
    let Some((_, was, v)) = CORRECTED.iter().find(|c| c.0 == name) else {
        return recorded;
    };
    assert_eq!(
        recorded, *was,
        "{name}: the file changed, check its correction"
    );
    *v
}

/// The rig's relative volume tolerance where a case names none.
const DEFAULT_REL: f64 = 1e-3;
/// The relative accuracy both sides' volumes and areas are asked for.
const ACCURACY: f64 = 1e-8;
/// The relative difference of scx's volume and area from the pin's that still counts as the
/// same result.
const SAME: f64 = 1e-6;
/// The work one scx Boolean may spend: deterministic, and far above what the built calls
/// spend.
const BUDGET: u64 = 5_000_000;
/// The areas of the corpus replayed (every area holds `boolean` steps; the rig's `booleans`
/// area is the operation's own).
const AREAS: [&str; 19] = [
    "assemblies",
    "booleans",
    "construction",
    "continuity",
    "crashes",
    "fillets",
    "frames",
    "history",
    "import",
    "inspect",
    "ladder",
    "plastic",
    "sheet-metal",
    "shell",
    "solids",
    "surfaces",
    "sweeps",
    "tessellation",
    "threads",
];
/// Calls scx does not finish in reasonable time: the work they spend is not charged to the
/// budget, so the run lands them as `failed` with this reason instead of running them. Each is a
/// defect to fix, then to take off this list.
const HANGS: [(&str, &str); 0] = [];
/// Calls that build a volume missing the closed form today, each with its cause. They are
/// listed in the outcome table and do not fail the gate; a listed call that stops missing does.
const KNOWN: [(&str, &str); 0] = [];

fn corpus() -> PathBuf {
    crate::pin_cases::kernel_cases()
}

/// Where an operand comes from: a recorded body, or a step scx builds itself.
#[derive(Clone)]
enum Src {
    /// A recorded body and its trust.
    Rec(Json, bool),
    /// An `extrude` step's params.
    Extrude(Json),
    /// A `sweep` step's params.
    Sweep(Json),
    /// An earlier Boolean: the call's key (for the hang list), its op, kind and operands.
    Op(String, String, BooleanOp, Vec<Src>),
}

/// One Boolean step of a case.
struct Call {
    key: String,
    /// `boolean` or `union_all`.
    op: String,
    /// The Boolean's kind; `Union` for `union_all`.
    kind: BooleanOp,
    /// The operands' records and trust, or the constructor that made the first one that has none.
    operands: Result<Vec<Src>, String>,
    /// The hand-derived volume and its tolerance, where the call makes the case's one result.
    truth: Option<(f64, Json)>,
    /// The case expects a refusal (or one or a solid).
    refusal_expected: bool,
}

/// What one side measured of a result.
#[derive(Clone, Debug, PartialEq)]
struct Shape {
    empty: bool,
    volume: Result<f64, String>,
    area: Result<f64, String>,
    /// scx's work units (none for the pin): the outcome table only, never the count.
    work: u64,
    /// The least proof scx's body owes, where it is Sampled (04 §1, 12-01); `None` for the pin.
    owed: Option<Owed>,
}

/// How one side lands.
#[derive(Clone, Debug, PartialEq)]
enum Land {
    Built(Shape),
    Unsupported(String),
    Refused(String),
    Failed(String),
    Input(String),
}

impl Land {
    fn category(&self) -> &'static str {
        match self {
            Self::Built(_) => "built",
            Self::Unsupported(_) => "unsupported",
            Self::Refused(_) => "refused",
            Self::Failed(_) => "failed",
            Self::Input(_) => "input",
        }
    }

    fn why(&self) -> String {
        match self {
            Self::Built(s) => {
                let one = |r: &Result<f64, String>| match r {
                    Ok(v) => format!("{v:.9}"),
                    Err(e) => format!("? {e}"),
                };
                if s.empty {
                    "empty".to_owned()
                } else {
                    format!("w={} V={} A={}", s.work, one(&s.volume), one(&s.area))
                }
            }
            Self::Unsupported(w) | Self::Refused(w) | Self::Failed(w) | Self::Input(w) => w.clone(),
        }
    }
}

fn within(got: f64, want: f64, tol: &Json) -> bool {
    let d = (got - want).abs();
    if let Some(a) = tol["abs_mm"].as_f64() {
        return d <= a;
    }
    d <= tol["rel"].as_f64().unwrap_or(DEFAULT_REL) * want.abs()
}

/// `a` and `b` agree to [`SAME`], relative to the larger (equal when both are tiny).
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= SAME * a.abs().max(b.abs()).max(1e-12)
}

/// A relative difference as the power of ten above it: `1e-5` for anything from `1e-6` to
/// `1e-5`, up to `>1` (stable across last-bit changes), and `1e-6` for anything below.
pub(super) fn bucket(rel: f64) -> String {
    const STEPS: [(f64, &str); 6] = [
        (1e-6, "1e-6"),
        (1e-5, "1e-5"),
        (1e-4, "1e-4"),
        (1e-3, "1e-3"),
        (1e-2, "1e-2"),
        (1e-1, "1e-1"),
    ];
    if !rel.is_finite() || rel > 1.0 {
        return ">1".to_owned();
    }
    STEPS
        .iter()
        .find(|(t, _)| rel <= *t)
        .map_or("1e0", |(_, n)| n)
        .to_owned()
}

pub(super) fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1e-12)
}

/// The landing as a count line's outcome and detail, and its rank (higher is further on).
struct Line {
    text: String,
    rank: u8,
    /// Built and missing a closed form.
    missed: bool,
}

fn line(c: &Call, scx: &Land, pin: &Land) -> Line {
    let mk = |text: String, rank: u8, missed: bool| Line { text, rank, missed };
    match scx {
        Land::Built(s) => {
            let pin_same = match pin {
                Land::Built(p) => match (&s.volume, &s.area, &p.volume, &p.area) {
                    _ if s.empty || p.empty => Some(s.empty && p.empty),
                    (Ok(sv), Ok(sa), Ok(pv), Ok(pa)) => Some(same(*sv, *pv) && same(*sa, *pa)),
                    _ => None,
                },
                _ => None,
            };
            if c.refusal_expected && c.truth.is_none() {
                return mk("differs truth built-not-refused".into(), 2, true);
            }
            if let Some(o) = s.owed {
                // A Sampled build passes on its truth, or with none on the pin's mass.
                let met = c
                    .truth
                    .as_ref()
                    .map(|(want, tol)| s.volume.as_ref().is_ok_and(|v| within(*v, *want, tol)));
                let pin_ok = c.truth.is_none() && pin_same == Some(true);
                return if met == Some(true) || pin_ok {
                    mk(format!("built {}", sampled::words(o)), 4, false)
                } else {
                    mk(format!("differs sampled owed={o}"), 2, true)
                };
            }
            match (&c.truth, &s.volume) {
                (Some((want, tol)), Ok(v)) if within(*v, *want, tol) => {
                    if pin_same == Some(true) {
                        mk("built truth+pin".into(), 8, false)
                    } else {
                        mk("built truth".into(), 7, false)
                    }
                }
                (Some((want, _)), Ok(v)) => {
                    mk(format!("differs truth {}", bucket(rel(*v, *want))), 2, true)
                }
                (Some(_), Err(_)) => mk("differs truth unmeasured".into(), 2, true),
                (None, _) => match pin {
                    Land::Built(p) if pin_same == Some(true) => {
                        let _ = p;
                        mk("built pin".into(), 6, false)
                    }
                    Land::Built(p) if !s.empty && !p.empty => {
                        let (Ok(sv), Ok(pv)) = (&s.volume, &p.volume) else {
                            return mk("built unchecked".into(), 5, false);
                        };
                        let r = match (&s.area, &p.area) {
                            (Ok(sa), Ok(pa)) => rel(*sv, *pv).max(rel(*sa, *pa)),
                            _ => rel(*sv, *pv),
                        };
                        mk(format!("differs pin {}", bucket(r)), 2, false)
                    }
                    Land::Built(_) => mk("differs pin empty".into(), 2, false),
                    _ => mk("built unchecked".into(), 5, false),
                },
            }
        }
        Land::Refused(w) if c.refusal_expected => mk(format!("refused truth {w}"), 7, false),
        Land::Refused(w) => mk(format!("refused {w}"), 3, false),
        Land::Unsupported(w) => mk(format!("unsupported {w}"), 3, false),
        Land::Failed(w) => mk(format!("failed {w}"), 1, false),
        Land::Input(w) => mk(format!("input {w}"), 0, false),
    }
}

// ---------------------------------------------------------------------------------------
// The corpus

/// The case files under `dir`, descending into subfolders (the ladder's steps).
fn walk(dir: &Path, paths: &mut Vec<PathBuf>) {
    // An area with no Boolean call has no directory in the copy (`pin_cases`).
    if !dir.is_dir() {
        return;
    }
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().into_owned();
        if p.is_dir() {
            walk(&p, paths);
        } else if name.ends_with(".json") && !name.ends_with(".bodies.json") {
            paths.push(p);
        }
    }
}

fn case_files() -> Vec<PathBuf> {
    let mut paths = Vec::new();
    for a in AREAS {
        walk(&corpus().join(a), &mut paths);
    }
    paths.sort();
    paths
}

fn records(dir: &Path, case: &Json) -> serde_json::Map<String, Json> {
    let Some(name) = case["records"].as_str() else {
        return serde_json::Map::new();
    };
    let gz = std::fs::File::open(dir.join(name)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    serde_json::from_str(&text).unwrap()
}

/// The calls of the cases whose names hold `SCX_BOOLEANS_ONLY`, where it is set.
fn chosen(name: &str) -> bool {
    std::env::var("SCX_BOOLEANS_ONLY")
        .ok()
        .is_none_or(|f| name.contains(f.as_str()))
}

fn calls() -> Vec<Call> {
    calls_of(chosen)
}

/// The Boolean calls of the cases whose names pass `wanted`.
fn calls_of(wanted: impl Fn(&str) -> bool) -> Vec<Call> {
    let mut out = Vec::new();
    for p in case_files() {
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let name = case["case"].as_str().unwrap().to_owned();
        if !wanted(&name) {
            continue;
        }
        let area = case["area"].as_str().unwrap_or("").to_owned();
        let recs = records(p.parent().unwrap(), &case);
        // each body slot's record, and the op that made a slot that has none
        let mut source: BTreeMap<String, Src> = recs
            .iter()
            .map(|(k, r)| {
                let trusted = case["bodies"][k]["trusted"].as_bool().unwrap_or(true);
                (k.clone(), Src::Rec(r.clone(), trusted))
            })
            .collect();
        let mut made: BTreeMap<String, String> = BTreeMap::new();
        let steps = case["calls"].as_array().cloned().unwrap_or_default();
        let e = &case["expected"];
        let refusal_expected =
            matches!(e["outcome"].as_str(), Some("refused" | "solid_or_refused"));
        let results = case["result"].as_array().cloned().unwrap_or_default();
        let one_result = match results.as_slice() {
            [r] => r["made"].as_str().map(str::to_owned),
            _ => None,
        };
        // The refusal is the Boolean's only where nothing but bookkeeping follows it: a later
        // fillet or shell is what a case of another area expects refused.
        let last_boolean = (0..steps.len())
            .rev()
            .find(|&i| !matches!(steps[i]["op"].as_str(), Some("copy" | "tagged")))
            .filter(|&i| matches!(steps[i]["op"].as_str(), Some("boolean" | "union_all")));
        for (i, s) in steps.iter().enumerate() {
            let op = s["op"].as_str().unwrap_or("").to_owned();
            let ins: Vec<String> = s["inputs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
            let outs: Vec<String> = s["outputs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
            if op == "copy" || op == "tagged" {
                if let Some(r) = ins.first().and_then(|i| source.get(i)).cloned() {
                    for o in &outs {
                        source.insert(o.clone(), r.clone());
                    }
                } else if let Some(m) = ins.first().and_then(|i| made.get(i)).cloned() {
                    for o in &outs {
                        made.insert(o.clone(), m.clone());
                    }
                }
                continue;
            }
            if op != "boolean" && op != "union_all" {
                for o in &outs {
                    let src = match op.as_str() {
                        "extrude" => Some(Src::Extrude(s["params"].clone())),
                        "sweep" => Some(Src::Sweep(s["params"].clone())),
                        _ => None,
                    };
                    if let Some(src) = src {
                        source.insert(o.clone(), src);
                    } else {
                        made.insert(o.clone(), op.clone());
                    }
                }
                continue;
            }
            let kind = match (op.as_str(), s["params"]["op"].as_str()) {
                ("union_all", _) | (_, Some("union")) => BooleanOp::Union,
                (_, Some("subtract")) => BooleanOp::Subtract,
                _ => BooleanOp::Intersect,
            };
            let operands = ins
                .iter()
                .map(|i| match source.get(i) {
                    Some(src) => Ok(src.clone()),
                    None => Err(made.get(i).map_or_else(
                        || format!("operand {i} unknown"),
                        |m| format!("operand made by {m}"),
                    )),
                })
                .collect::<Result<Vec<_>, String>>();
            let key = format!("{area}/{name}#{i}");
            for o in &outs {
                match &operands {
                    Ok(ops) => {
                        let src = Src::Op(key.clone(), op.clone(), kind, ops.clone());
                        source.insert(o.clone(), src);
                    }
                    Err(_) => {
                        made.insert(o.clone(), op.clone());
                    }
                }
            }
            let truth = match (one_result.as_deref(), e["volume_mm3"].as_f64()) {
                (Some(r), Some(v)) if outs.iter().any(|o| o == r) => {
                    Some((true_volume(&name, v), e["tolerance"].clone()))
                }
                _ => None,
            };
            out.push(Call {
                key,
                op,
                kind,
                operands,
                truth,
                refusal_expected: refusal_expected && last_boolean == Some(i),
            });
        }
    }
    out
}

// ---------------------------------------------------------------------------------------
// scx

fn open(record: &Json, doc: &Document) -> Result<Brep, String> {
    let r = scx_import_sc::record::Brep::from_value(&tree(record)?)
        .map_err(|e| format!("record: {e}"))?;
    let built = scx_import_sc::build::build(&r, doc, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| format!("build: {e}"))?;
    built
        .draft
        .finish(doc)
        .map(|b| b.0)
        .map_err(|e| format!("finish: {e:?}"))
}

fn scx_volume(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    match scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(e) => Ok(e.value),
        Err(_) => {
            let enc = scx_mass::enclose_net_volume(b, 1e-3, &mut Budget::unlimited(), &Stop::new())
                .map_err(|e| e.to_string())?;
            Ok(0.5 * (enc.lo + enc.hi))
        }
    }
}

fn scx_area(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| e.to_string())
}

fn landed(e: &BooleanError) -> Land {
    let w = e.name().to_owned();
    match e.kind() {
        ErrorKind::Unsupported => Land::Unsupported(w),
        ErrorKind::Refused => Land::Refused(w),
        _ => Land::Failed(w),
    }
}

fn point(j: &Json) -> Option<Point3> {
    let a = j.as_array()?;
    Some(Point3::new(
        a.first()?.as_f64()?,
        a.get(1)?.as_f64()?,
        a.get(2)?.as_f64()?,
    ))
}

fn vector(j: &Json) -> Option<Vec3> {
    point(j).map(|p| Vec3::new(p.x, p.y, p.z))
}

/// The profile's pieces in `frame`'s plane: lines, and a whole circle about the plane's normal.
fn profile(params: &Json, frame: &Frame) -> Result<Vec<Segment>, String> {
    let y = frame.z().as_vec().cross(frame.x().as_vec());
    let flat = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(frame.x().as_vec()), d.dot(y))
    };
    let unsup = |w: &str| Err(format!("unsupported {w}"));
    let mut out = Vec::new();
    for piece in params["profile"].as_array().into_iter().flatten() {
        if let Some(l) = piece.get("line") {
            let (Some(a), Some(b)) = (point(&l["start"]), point(&l["end"])) else {
                return Err("input profile".into());
            };
            out.push(Segment::line(flat(a), flat(b)));
        } else if let Some(a) = piece.get("arc") {
            let whole = (a["end"].as_f64().unwrap_or(0.0)
                - a["start"].as_f64().unwrap_or(0.0)
                - std::f64::consts::TAU)
                .abs()
                < 1e-9;
            let (Some(c), Some(n), Some(r)) = (
                point(&a["center"]),
                vector(&a["axis"]),
                a["radius"].as_f64(),
            ) else {
                return Err("input profile".into());
            };
            let along = n.dot(frame.z().as_vec());
            if !whole
                || along.abs() < 1.0 - 1e-9
                || (c - frame.origin()).dot(frame.z().as_vec()).abs() > 1e-9
            {
                return unsup("profile arc");
            }
            let sense = if along > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            out.push(Segment::circle(flat(c), r, sense));
        } else {
            return unsup("profile piece");
        }
    }
    Ok(out)
}

fn region(segs: Vec<Segment>, doc: &Document) -> Result<Region, String> {
    Region::new(segs, vec![], doc.resolution()).map_err(|e| format!("refused region {e:?}"))
}

fn made<X>(r: Result<scx_make::Made<X>, scx_make::MakeError>) -> Result<Brep, String> {
    r.map(|m| m.body).map_err(|e| match e {
        scx_make::MakeError::Unsupported(_) => format!("unsupported make {}", e.name()),
        _ => format!("refused make {}", e.name()),
    })
}

/// An `extrude` step: the profile's lines, or one whole circle, along `direction` by
/// `distance`, no draft. A line profile is framed on its first line; a circle on its centre
/// and its own reference direction.
fn extrude_step(params: &Json, doc: &Document) -> Result<Brep, String> {
    let first_piece = &params["profile"][0];
    let (Some(d), Some(len)) = (vector(&params["direction"]), params["distance"].as_f64()) else {
        return Err("unsupported extrude params".into());
    };
    let (origin, x) = if let Some(arc) = first_piece.get("arc") {
        let (Some(c), Some(x)) = (point(&arc["center"]), vector(&arc["reference"])) else {
            return Err("unsupported extrude params".into());
        };
        (c, x)
    } else {
        let line = &first_piece["line"];
        let (Some(first), Some(end)) = (point(&line["start"]), point(&line["end"])) else {
            return Err("unsupported extrude params".into());
        };
        (first, end - first)
    };
    if params["draft"].as_f64().unwrap_or(0.0) != 0.0 || params["cap"].as_bool() == Some(false) {
        return Err("unsupported extrude draft or open".into());
    }
    let frame = Frame::new(origin, d, x).ok_or("input extrude frame")?;
    let segs = profile(params, &frame)?;
    made(scx_make::extrude(
        &region(segs, doc)?,
        &frame,
        scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(len)),
        &mut PlainCx::new().cx(doc),
    ))
}

/// A `sweep` step along a path of lines, perpendicular frame (`follow`).
fn sweep_step(params: &Json, doc: &Document) -> Result<Brep, String> {
    if params["frame"].as_str() != Some("follow") || params["cap"].as_bool() == Some(false) {
        return Err("unsupported sweep frame or open".into());
    }
    let mut pieces = Vec::new();
    for p in params["path"].as_array().into_iter().flatten() {
        let Some(l) = p.get("line") else {
            return Err("unsupported sweep path".into());
        };
        let (Some(from), Some(to)) = (point(&l["start"]), point(&l["end"])) else {
            return Err("input path".into());
        };
        pieces.push(scx_make::Piece::Line { from, to });
    }
    let Some(&scx_make::Piece::Line { from, to }) = pieces.first() else {
        return Err("input path".into());
    };
    let t = to - from;
    let hint = if t.z.abs() < 0.9 * t.length() {
        Vec3::Z
    } else {
        Vec3::X
    };
    let frame = Frame::new(from, t, hint).ok_or("input sweep frame")?;
    let path = scx_make::Path::new(&pieces, doc.resolution())
        .map_err(|e| format!("refused path {e:?}"))?;
    let segs = profile(params, &frame)?;
    made(scx_make::sweep(
        &region(segs, doc)?,
        &frame,
        &path,
        &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
        &mut PlainCx::new().cx(doc),
    ))
}

fn run_op(op: &str, kind: BooleanOp, bodies: &[Brep], cx: &mut Cx<'_>) -> Result<Brep, Land> {
    let r = match (op, bodies) {
        ("boolean", [a, b]) => scx_boolean::boolean(a, b, kind, cx),
        ("union_all", [first, rest @ ..]) => {
            let rest: Vec<&Brep> = rest.iter().collect();
            scx_boolean::boolean_all(first, &rest, kind, cx)
        }
        _ => return Err(Land::Input("operand count".into())),
    };
    r.map(|d| d.body).map_err(|e| landed(&e))
}

/// One operand as a body. A step that did not build leaves `Err(why)` for the call to name.
fn scx_build(src: &Src, doc: &Document) -> Result<Brep, Land> {
    let earlier = |l: Land| match l {
        Land::Input(w) => Land::Input(w),
        Land::Unsupported(w) if w.starts_with("earlier ") => Land::Unsupported(w),
        l => Land::Unsupported(format!("earlier {} {}", l.category(), l.why())),
    };
    let step = |r: Result<Brep, String>| {
        r.map_err(|w| match w.split_once(' ') {
            Some(("unsupported", rest)) => Land::Unsupported(rest.to_owned()),
            Some(("refused", rest)) => Land::Refused(rest.to_owned()),
            Some(("input", rest)) => Land::Input(rest.to_owned()),
            _ => Land::Input(w),
        })
    };
    match src {
        Src::Rec(r, _) => open(r, doc).map_err(Land::Input),
        Src::Extrude(p) => step(extrude_step(p, doc)),
        Src::Sweep(p) => step(sweep_step(p, doc)),
        Src::Op(key, op, kind, ins) => {
            if let Some((_, why)) = HANGS.iter().find(|(k, _)| k == key) {
                return Err(Land::Unsupported(format!("earlier failed {why}")));
            }
            let bodies = ins
                .iter()
                .map(|i| scx_build(i, doc))
                .collect::<Result<Vec<_>, _>>()?;
            let settings = Settings::new().with_budget(BUDGET);
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
            run_op(op, *kind, &bodies, &mut cx).map_err(earlier)
        }
    }
}

fn scx_run(c: &Call) -> Land {
    let srcs = match &c.operands {
        Ok(r) => r,
        Err(w) => return Land::Unsupported(w.clone()),
    };
    let doc = Document::default();
    let mut bodies = Vec::new();
    for src in srcs {
        match scx_build(src, &doc) {
            Ok(b) => bodies.push(b),
            Err(l) => return l,
        }
    }
    let settings = Settings::new().with_budget(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = match (c.op.as_str(), bodies.as_slice()) {
        ("boolean", [a, b]) => scx_boolean::boolean(a, b, c.kind, &mut cx),
        ("union_all", [first, rest @ ..]) => {
            let rest: Vec<&Brep> = rest.iter().collect();
            scx_boolean::boolean_all(first, &rest, c.kind, &mut cx)
        }
        _ => return Land::Input("operand count".into()),
    };
    match r {
        Ok(d) => {
            boundaries::look(&d.body);
            let empty = d.body.faces().next().is_none();
            Land::Built(Shape {
                empty,
                volume: if empty { Ok(0.0) } else { scx_volume(&d.body) },
                area: if empty { Ok(0.0) } else { scx_area(&d.body) },
                work: d.report.work,
                owed: sampled::owed(&d.body),
            })
        }
        Err(e) => landed(&e),
    }
}

// ---------------------------------------------------------------------------------------
// The pin (87 QK5, 80 QK10): the pin's landings are recorded in `booleans_pin.txt` by the
// recorder package (`scx-pin-record`), which builds this file with `cfg(scx_pin_recorder)`;
// the test reads them back and never calls the pin.

// pin driver: begin

#[cfg(scx_pin_recorder)]
fn pin_run(c: &Call) -> Land {
    let recs = match &c.operands {
        Ok(r) => r,
        Err(w) => return Land::Unsupported(w.clone()),
    };
    let mut bodies = Vec::new();
    for src in recs {
        let Src::Rec(r, trusted) = src else {
            return Land::Unsupported("operand is a built step".into());
        };
        let record: solidcore_record::brep::Brep = match serde_json::from_value(r.clone()) {
            Ok(r) => r,
            Err(e) => return Land::Input(format!("record: {e}")),
        };
        match ops::Body::from_record(&record, *trusted) {
            Ok((b, _)) => bodies.push(b),
            Err(e) => return Land::Input(format!("from_record: {e}")),
        }
    }
    let op = match c.kind {
        BooleanOp::Union => ops::BooleanOp::Union,
        BooleanOp::Subtract => ops::BooleanOp::Subtract,
        BooleanOp::Intersect => ops::BooleanOp::Intersect,
    };
    let r: Result<Option<ops::Body>, ops::Error> = match c.op.as_str() {
        "boolean" => {
            let mut it = bodies.into_iter();
            match (it.next(), it.next()) {
                (Some(a), Some(b)) => ops::boolean::boolean(a, b, op),
                _ => return Land::Input("operand count".into()),
            }
        }
        _ => ops::boolean::union_all(bodies).map(Some),
    };
    match r {
        Ok(Some(b)) => Land::Built(Shape {
            empty: false,
            volume: b.volume(ACCURACY).map_err(|e| e.to_string()),
            area: b.area(ACCURACY).map_err(|e| e.to_string()),
            work: 0,
            owed: None,
        }),
        Ok(None) => Land::Built(Shape {
            empty: true,
            volume: Ok(0.0),
            area: Ok(0.0),
            work: 0,
            owed: None,
        }),
        Err(e) => {
            let t = e.to_string();
            if t.contains("nsupported") || t.contains("not ported") {
                Land::Unsupported(t)
            } else {
                Land::Refused(t)
            }
        }
    }
}

/// The record of the pin's landings, and the sources of its driver.
const PIN_RECORD: &str = "booleans_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_booleans.rs"];

/// What the pin is given for a call: its op, kind and operands (records and trust, in full).
fn pin_inputs(c: &Call) -> u64 {
    fn src(s: &Src, out: &mut String) {
        match s {
            Src::Rec(j, t) => {
                let _ = write!(out, "rec {t} {j};");
            }
            Src::Extrude(j) => {
                let _ = write!(out, "extrude {j};");
            }
            Src::Sweep(j) => {
                let _ = write!(out, "sweep {j};");
            }
            Src::Op(k, op, kind, v) => {
                let _ = write!(out, "op {k} {op} {kind:?} [");
                for x in v {
                    src(x, out);
                }
                out.push_str("];");
            }
        }
    }
    let mut out = format!("{} {} {:?} ", c.key, c.op, c.kind);
    match &c.operands {
        Ok(v) => v.iter().for_each(|x| src(x, &mut out)),
        Err(w) => out.push_str(w),
    }
    pin_cache::hash(&out)
}

#[cfg(scx_pin_recorder)]
fn enc_res(e: &mut Enc, r: &Result<f64, String>) {
    match r {
        Ok(v) => {
            e.w("ok");
            e.f(*v);
        }
        Err(w) => {
            e.w("err");
            e.s(w);
        }
    }
}

fn dec_res(d: &mut Dec<'_>) -> Result<Result<f64, String>, String> {
    Ok(match d.w()?.as_str() {
        "ok" => Ok(d.f()?),
        "err" => Err(d.s()?),
        w => return Err(format!("`{w}` is not a result")),
    })
}

#[cfg(scx_pin_recorder)]
/// The pin's landing as tokens (its work is always 0 and it owes nothing).
fn enc_land(l: &Land) -> String {
    let mut e = Enc::default();
    match l {
        Land::Built(s) => {
            e.w("built");
            e.u(u64::from(s.empty));
            enc_res(&mut e, &s.volume);
            enc_res(&mut e, &s.area);
        }
        Land::Unsupported(w) => {
            e.w("unsupported");
            e.s(w);
        }
        Land::Refused(w) => {
            e.w("refused");
            e.s(w);
        }
        Land::Failed(w) => {
            e.w("failed");
            e.s(w);
        }
        Land::Input(w) => {
            e.w("input");
            e.s(w);
        }
    }
    e.0
}

fn dec_land(d: &mut Dec<'_>) -> Result<Land, String> {
    Ok(match d.w()?.as_str() {
        "built" => Land::Built(Shape {
            empty: d.u()? != 0,
            volume: dec_res(d)?,
            area: dec_res(d)?,
            work: 0,
            owed: None,
        }),
        "unsupported" => Land::Unsupported(d.s()?),
        "refused" => Land::Refused(d.s()?),
        "failed" => Land::Failed(d.s()?),
        "input" => Land::Input(d.s()?),
        w => return Err(format!("`{w}` is not a landing")),
    })
}

/// Records the pin's landing on every call (the recorder's `booleans`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let cs = calls();
    let pins = Pins::open("booleans", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| pins.record(&c.key, pin_inputs(c), || guarded(|| pin_run(c)), enc_land),
    );
    pins.finish();
}
// pin driver: end

// ---------------------------------------------------------------------------------------
// The run

struct Row {
    key: String,
    scx: Land,
    pin: Land,
    line: Line,
    /// The pin's volume against the closed form: ` truth`, ` MISSED`, or nothing (the table only).
    pin_truth: &'static str,
}

fn guarded(f: impl FnOnce() -> Land) -> Land {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(l) => l,
        Err(p) => Land::Failed(format!(
            "panicked: {}",
            p.downcast_ref::<String>()
                .cloned()
                .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
                .unwrap_or_default()
        )),
    }
}

fn run_all(cs: &[Call]) -> Vec<Row> {
    let pins = Pins::open("booleans", PIN_RECORD, &PIN_DRIVERS);
    let next = AtomicUsize::new(0);
    let rows: Mutex<Vec<Option<Row>>> = Mutex::new((0..cs.len()).map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(c) = cs.get(i) else { break };
                        boundaries::enter("booleans", &c.key);
                        let scx = match HANGS.iter().find(|(k, _)| *k == c.key) {
                            Some((_, why)) => Land::Failed((*why).to_owned()),
                            None => guarded(|| scx_run(c)),
                        };
                        let pin = pins.answer(&c.key, pin_inputs(c), dec_land);
                        let line = line(c, &scx, &pin);
                        let pin_truth = match (&c.truth, &pin) {
                            (Some((want, tol)), Land::Built(Shape { volume: Ok(v), .. })) => {
                                if within(*v, *want, tol) {
                                    " truth"
                                } else {
                                    " MISSED"
                                }
                            }
                            _ => "",
                        };
                        rows.lock().unwrap()[i] = Some(Row {
                            pin_truth,
                            key: c.key.clone(),
                            scx,
                            pin,
                            line,
                        });
                    }
                })
                .unwrap();
        }
    });
    rows.into_inner()
        .unwrap()
        .into_iter()
        .map(Option::unwrap)
        .collect()
}

/// The first two words of a line (`built truth+pin`, `differs truth`, `refused`), for the
/// totals.
fn outcome(text: &str) -> String {
    text.split(' ').take(2).collect::<Vec<_>>().join(" ")
}

#[test]
fn booleans_corpus_progress() {
    let cs = calls();
    let rows = run_all(&cs);
    let mut table = String::new();
    let mut count = String::new();
    let mut by: BTreeMap<String, usize> = BTreeMap::new();
    let mut fails = Vec::new();
    for r in &rows {
        let _ = writeln!(
            table,
            "{}\t{}\tscx {} {}\tpin {} {}{}",
            r.key,
            r.line.text,
            r.scx.category(),
            r.scx.why(),
            r.pin.category(),
            r.pin.why(),
            r.pin_truth
        );
        let _ = writeln!(count, "{} {} pin={}", r.key, r.line.text, r.pin.category());
        *by.entry(outcome(&r.line.text)).or_default() += 1;
        let known = KNOWN.iter().any(|(k, _)| *k == r.key);
        if r.line.missed && !known {
            fails.push(format!(
                "{}: built, misses its closed form: {}",
                r.key,
                r.scx.why()
            ));
        }
        if known && !r.line.missed {
            fails.push(format!(
                "{}: listed in KNOWN but lands `{}`: take it off the list",
                r.key, r.line.text
            ));
        }
    }
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("booleans_outcomes.txt");
    std::fs::write(&out, &table).unwrap();
    eprintln!("booleans: {} calls; scx {by:?}", rows.len());
    fails.extend(boundaries::settle("booleans"));
    if std::env::var_os(BLESS).is_some() {
        std::fs::write(COUNT_FILE, &count).unwrap();
        assert!(fails.is_empty(), "{}", fails.join("\n"));
        return;
    }
    let blessed: BTreeMap<&str, &str> = COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    for r in &rows {
        let Some(was) = blessed.get(r.key.as_str()) else {
            fails.push(format!("{}: not in {COUNT_FILE:?}: bless the file", r.key));
            continue;
        };
        let was = rank_of(was);
        if r.line.rank < was {
            fails.push(format!(
                "{}: lands worse than {COUNT_FILE:?} records: {}",
                r.key, r.line.text
            ));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The rank a recorded line holds ([`line`]'s ranks, read back from its words).
fn rank_of(text: &str) -> u8 {
    let mut w = text.split(' ');
    match (w.next(), w.next()) {
        (Some("built"), Some("truth+pin")) => 8,
        (Some("built"), Some("truth")) | (Some("refused"), Some("truth")) => 7,
        (Some("built"), Some("pin")) => 6,
        (Some("built"), Some("sampled")) => 4,
        (Some("built"), _) => 5,
        (Some("refused" | "unsupported"), _) => 3,
        (Some("differs"), _) => 2,
        (Some("failed"), _) => 1,
        _ => 0,
    }
}

/// A flange flush on the end of a bent, tapered loft (research 88 `N1a`): a flange plane
/// touches the side of a flat loft wall beside it. The pin's volume, area and counts, two flat
/// loft walls being one face with the flange planes beside them (PF687), in both orders.
#[test]
fn a_flange_flush_on_a_loft_end_is_one_face_with_its_walls() {
    let case = "1391-flange-flush-on-the-end-of-a-bent-tapered-loft-20deg";
    let key = format!("sweeps/{case}#6");
    for swapped in [false, true] {
        let c = calls_of(|n| n == case)
            .into_iter()
            .find(|c| c.key == key)
            .unwrap();
        let mut operands = c.operands.unwrap();
        assert_eq!(operands.len(), 2);
        if swapped {
            operands.reverse();
        }
        let src = Src::Op(c.key, c.op, c.kind, operands);
        let Ok(b) = scx_build(&src, &Document::default()) else {
            panic!("{key}: refused, swapped {swapped}");
        };
        let (v, a) = (scx_volume(&b).unwrap(), scx_area(&b).unwrap());
        let same = |got: f64, want: f64| (got - want).abs() <= SAME * want;
        assert!(same(v, 203_903.448_103_765), "volume {v}");
        assert!(same(a, 70_547.933_870_633), "area {a}");
        let counts = [b.faces().count(), b.edges().count(), b.vertices().count()];
        assert_eq!(counts, [10, 24, 16], "swapped {swapped}");
    }
}

/// The traced operands of pin #22878 (`issue_17118`): a grooved target with rounds and ten
/// wedges cut over it, as the pin recorded them, opened with the heal (the target's recorded
/// pcurves sit up to 2.6e-5 off their edges, over the build's 1e-5).
fn wedge_operands() -> (Brep, Vec<Brep>) {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::ops_data()
            .join("issue_17118_wedge_cut_over_groove_rounds.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let healed = |key: &str| -> Brep {
        let r = scx_import_sc::record::Brep::from_value(&tree(&all[key]).unwrap()).unwrap();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
            .unwrap()
            .body
    };
    let target = healed("target");
    let wedges = (0..10).map(|i| healed(&format!("wedge{i}"))).collect();
    (target, wedges)
}

fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(a, b, op, &mut cx)
        .map(|r| r.body)
        .map_err(|e| format!("{op:?}: {e:?}"))
}

/// Pin #22878 (`kept_patch_region`): each wedge less the grooved target is valid, and its
/// volume is the wedge's less the part the target shares with it, `V(w) - V(t & w)`, within
/// 1e-9 relative; the two intersections `w & t` and `t & w` are one volume. A wedge whose
/// cut scx refuses is listed with the failures.
#[test]
#[ignore = "Open: the target's groove cylinder against each wedge's cylinder: wedges 1, 2, 3, 6, 7, 8 SsiPair Cylinder-Cylinder Unresolved; wedges 0, 4, 5, 9 a traced section starts at no merged point (spread_end finds no touch: LooseSection, refused as Nurbs at the wedge's foot edge)"]
fn a_wedge_less_a_grooved_target_keeps_its_volume() {
    let (target, wedges) = wedge_operands();
    let zone = scx_testkit::bodies::check::Tolerance {
        space: 1e-5,
        uv: 1e-9,
    };
    let mut fails = Vec::new();
    for (i, w) in wedges.iter().enumerate() {
        let run = || -> Result<(), String> {
            let cut = boolean_of(w, &target, BooleanOp::Subtract)?;
            let shared = boolean_of(&target, w, BooleanOp::Intersect)?;
            let other = boolean_of(w, &target, BooleanOp::Intersect)?;
            let bad = scx_testkit::bodies::check::violations(&cut.edit(), zone);
            if !bad.is_empty() {
                return Err(format!("cut invalid: {bad:?}"));
            }
            let (vw, vc) = (scx_volume(w)?, scx_volume(&cut)?);
            let (vs, vo) = (scx_volume(&shared)?, scx_volume(&other)?);
            if (vc - (vw - vs)).abs() > 1e-9 * vw {
                return Err(format!("cut {vc} against {vw} - {vs}"));
            }
            if (vs - vo).abs() > 1e-9 * vw {
                return Err(format!("t & w {vs} against w & t {vo}"));
            }
            Ok(())
        };
        if let Err(e) = run() {
            fails.push(format!("wedge{i}: {e}"));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}
