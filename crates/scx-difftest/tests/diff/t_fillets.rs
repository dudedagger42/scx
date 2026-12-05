// Written for solidcorex. Apache-2.0.
//! The rig's fillets corpus (326 cases, the pin's `kernel_cases/fillets`) through
//! `scx_blend::blend_with` beside the pin's `blend_ordered` (research 80 row `BL18`).
//!
//! **What runs.** Every blend call of every case (`blend_dropping`, `chamfer_sides`,
//! `blend_setback`, `blend_setback_open`, `fillet_variable`), each on the recorded body it
//! starts from (through the case's `copy` and `tagged` steps). scx reads the record with
//! `scx_import_sc` (the record, then `build` and `finish`) and the picks through the build's
//! index; the pin reads it with `Body::from_record` under every upstream fix, as the rig does.
//!
//! **How a call lands.** scx's outcome is one of: `built` (with the contract and the volume),
//! `setback` (routed through the Setback, row `BL14d`), `unsupported` (with its row or
//! name), `refused` (with its name), `failed` (a defect, the budget, or a panic), or `input`
//! (the record does not open, or the call does not map). The truth is the case's hand-derived
//! `expected.volume_mm3` within its `tolerance` (the rig's rule), judged on the case's last step
//! where that is its one blend or makes its one result; a case whose expected outcome is a refusal takes a
//! refusal as correct. [`TRUTHS`] has the volumes worked out here where a case names none.
//!
//! **The gate.** This is the progress count, not the step-9 gate: the test fails when a call
//! lands worse than `fillets_count.txt` records (a built call no longer built, a truth met
//! no longer met), when a built body breaks the contract, or when a built body misses its
//! truth. A built body with a round closed at a tangent vertex (its accuracy a backward bound)
//! breaks the contract unless it passes [`forward::check`] (research 80 `BL52e`).
//! A count line is `key outcome verdict pin=<pin's category> <cause>`, the cause being
//! scx's name for a call it does not build (`-` for a build). A build by a ported method scx
//! has not certified (`Basis::Sampled`, 04 §1 12-01) lands `built sampled pin=<..> owed=<Kind>`
//! when it meets its truth or, with none, the pin's volume, and fails the gate otherwise;
//! it ranks below a certified build, so a certified call turning Sampled fails too. `SCX_BLESS_FILLETS=1` rewrites the file. The whole table, scx and pin side by side,
//! goes to `fillets_outcomes.txt` in the test's temporary directory.
//!
//! **Differences from the pin** (row `PF924`). Where both sides build and their volumes differ
//! by more than `1e-7` of the pin's and `1e-3` mm³, the line ends in `differs=<bucket>`,
//! whatever the verdict: a truth's own tolerance may be far wider. It changes no rank. A call
//! that differs where the count records no difference fails, and so does one, blessed or not,
//! with no reason in [`DIFFERS`] or [`KNOWN`]. A recorded difference that goes away does not.
//!
//! **Meshes** ([`deviation`]): nine of the bodies it builds, each meshed within its chord.
//!
//! **Transformed variants** (research 74 MR1, ignored: the slow tier). Every call scx builds,
//! again on its body moved, mirrored, scaled and taken far out, its lengths scaled with the
//! map and its picks read on the untransformed body (a transform keeps every id): the result
//! must be the moved result within the bodies' recorded accuracy
//! ([`scx_testkit::relations::equivariant`]). scx alone: the pin is not asked.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Read as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use serde_json::Value as Json;

use super::pin_record::tree;
use super::t_booleans::{bucket, rel};
use super::{boundaries, sampled};
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, InsertError, SetBack, Size, SizeError, TurnChoice,
    edge_faces_along,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};
use scx_testkit::relations;

#[cfg(scx_pin_recorder)]
use solidcore_ops as ops;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Dec, Pins};

mod deviation;
mod forward;
mod notch_seam;
mod read_back;
mod wing;

const BLESS: &str = "SCX_BLESS_FILLETS";
const COUNT: &str = include_str!("fillets_count.txt");
const COUNT_FILE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/fillets_count.txt");
/// The rig's relative volume tolerance where a case names none.
const DEFAULT_REL: f64 = 1e-3;
/// The relative accuracy both sides' volumes are asked for.
const ACCURACY: f64 = 1e-8;
/// The work one scx blend may spend: deterministic, and far above what the built calls
/// spend.
const BUDGET: u64 = 1_000_000_000;
/// Calls scx does not finish: they spin in work the budget does not reach, so the run
/// lands them as `failed` with this reason instead of running them (research 80, BL18
/// as built, bugs 5 and 6). Each is a defect to fix, then to take off this list; BL18b
/// took off the two it found (both now end as `trace_stalled`).
const HANGS: [(&str, &str); 0] = [];
/// Built calls that break the contract or miss their truth today, each a named defect
/// (research 80, BL18 as built, bugs 1 to 4). They are listed in the outcome table and
/// do not fail the gate; a listed call that stops failing does, so the list stays current.
///
/// PF911 took `cov-fillet-g2-oblique-three-edge-corner#3` off this list and [`DIFFERS`]: its G2 corner is the pin's
/// order-2 fill now, at the pin's volume, its runs' sections exact for their own angles
/// (`oblique-g2-corner-weight` in docs/12; the corner patch's truth is PF1011).
const KNOWN: [(&str, &str); 0] = [];

/// Built calls whose volume is not the pin's today ([`differs`]), each with the row that
/// will settle it or the slug of the pin's defect (`docs/12-solidcore-bugs.md`). Run the pin
/// and judge its answer against the truth before adding one.
const DIFFERS: [(&str, &str); 4] = [
    ("1207-fillet-bar-top-edge-and-boss-arc-together#3", "PF1119"),
    (
        "every-pocket-floor-and-rim-edges-r2#3",
        "bug:mitred-round-turn",
    ),
    ("every-pocket-rim-edges-r2#3", "bug:mitred-round-turn"),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues#5",
        "bug:closing-round-to-tolerance",
    ),
];

/// Volumes worked out here, with their relative tolerance, for calls whose case names none
/// or a wrong one: they come before the case's.
///
/// `4143-fillet-notch-rim-on-bspline-ramp#3` (row `PF891`): the plate less its slot and notch,
/// 27603.900382286 by quadrature, less what the ball leaves uncovered at the rim, 86.843367787:
/// the column between the ramp and the ball's canal over each point of the canal, its centre on
/// the two offsets (9 from the notch's axis, 4 under the ramp), cut at the wall. 12 by 16, 20
/// by 30 and 30 by 50 Gauss points agree to 1e-9.
///
/// `22151-fillet-wing-cusps-tangent-chain-r2#5` (row `PF901`): the body with the convex rounds
/// alone by its level slices' areas, 121943.728741256, and what the concave ball leaves of the
/// groove it rolls in, 37.094246809, over its centre's path: on the circle over the top, then on
/// the curve both 2 off the cone and 4 from the line's round's axis, the rays from the centre cut
/// at the cone, the round and the top. The rule on one, two and four pieces agrees to 6e-6.
///
/// `report-fillet-concave-arc-and-front-top-edge-together-solver-residues#5` and its r 5 and r 7 (row
/// `PF901`): the bar and the cylinder in closed form, less the front round's strip, plus the
/// concave round along the back half of the arc and the ball's fill in front by its centre's
/// path. Two splits of the rule agree to 1e-6.
///
/// `every-pocket-rim-edges-r2#3` and `every-pocket-floor-and-rim-edges-r2#3`
/// (`bug:mitred-round-turn`): the cases mitre the two rim rounds at each corner of the pocket,
/// which takes `r³ (5/3 - π/2)` there. The ball turning about the corner's edge takes the
/// spandrel turned a quarter about it, `(π/2) r³ (5/6 - π/4)`. With the spandrel
/// `A = (1 - π/4) r²` along 100 mm of edges, the rim alone leaves
/// `21000 - 100 A - 4 (π/2) r³ (5/6 - π/4)`, and the floor's rounds, mitred at the sharp
/// vertical corners, add `100 A - 4 r³ (5/3 - π/2)`.
///
/// `4365-fillet-top-outline-chain-ending-at-boss#3` (row `PF901` group 14): the plate and boss,
/// `(2400 - (4 - π) 100) 10 + 1000 π`, less 140.676931234: the round's depth over its strip
/// outside the boss's circle, integrated by Gauss and Legendre (10, 20 and 40 nodes agree to
/// 1e-9). `scx-blend`'s `chain_end_at_boss.rs` says it in full.
///
/// `851-fillet-arc-top-edge-9-5#3` and `851-fillet-arc-top-edge-full-wall-height#3` (row
/// `PF895`): the cases' own formula, the plate's `9591.394099417253` less
/// `int_21^(21+s) ρ asin(21/ρ) (s - sqrt(s² - (ρ - 21 - s)²)) dρ` for the round of radius `s`
/// over the R21 arc, down to the back plane the arc runs into. The cases give
/// 9065.809611486 and 9011.120424705, which is 256 equal panels of 20 Gauss points in `ρ`: `asin`
/// has a square root's end at `ρ = 21`, and that rule leaves `1.76e-5` and `1.96e-5` on the
/// body. With `ρ = 21 + s (1 - cos t)` the integrand is smooth, and Simpson's rule at 2,000 and
/// 20,000 steps agrees to `2e-11`, as slices in `z` by tanh-sinh do to `1e-9`.
///
/// `851-fillet-top-front-then-upright#3` and `851-fillet-arc-then-top-front#3` (row `PF896`):
/// the plate with the corner's three edges rounded at `r = 2`, in closed form but for one
/// smooth integral. In plan the rounds leave flat what is `r` inside the front and the wall,
/// and at a distance `d` from that region they take `r - sqrt(r² - d²)` of the height. With the
/// wall's axis at `X = 62 1/6` and the ball's centre at `x = X - sqrt(23² - r²)`,
/// `a = asin(r/23)`, they take of the plate's `9591.394099417` (its 10 mm of height):
/// the front's strip `x r² (1 - π/4) = 33.695740158`; the wall's,
/// `int_21^23 (r - sqrt(r² - (23 - ρ)²)) ρ (asin(21/ρ) - a) dρ = 23.903652827`; the ball's
/// sector, turned `π/2 - a`, `(π/2 - a) r³/6 = 1.978306459`; and the whole height over the
/// `0.747259428 mm²` between that sector and the sharp corner, `7.472594283`.
const TRUTHS: [(&str, usize, f64, f64); 12] = [
    (
        "4365-fillet-top-outline-chain-ending-at-boss",
        3,
        26142.508375946,
        ACCURACY,
    ),
    ("851-fillet-arc-top-edge-9-5", 3, 9065.809593920, ACCURACY),
    (
        "851-fillet-arc-top-edge-full-wall-height",
        3,
        9011.120405090,
        ACCURACY,
    ),
    (
        "4143-fillet-notch-rim-on-bspline-ramp",
        3,
        27517.057014499,
        ACCURACY,
    ),
    (
        "22151-fillet-wing-cusps-tangent-chain-r2",
        5,
        121980.822988,
        ACCURACY,
    ),
    ("every-pocket-rim-edges-r2", 3, 20911.749780915474, ACCURACY),
    (
        "every-pocket-floor-and-rim-edges-r2",
        3,
        20994.522664680597,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-solver-residues",
        5,
        9584.0539953,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r5-solver-residues",
        5,
        9484.8707744,
        ACCURACY,
    ),
    (
        "report-fillet-concave-arc-and-front-top-edge-together-r7-solver-residues",
        5,
        9368.9535799,
        ACCURACY,
    ),
    (
        "851-fillet-top-front-then-upright",
        3,
        9524.343805690,
        ACCURACY,
    ),
    ("851-fillet-arc-then-top-front", 3, 9524.343805690, ACCURACY),
];
const OPS: [&str; 5] = [
    "blend_dropping",
    "chamfer_sides",
    "blend_setback",
    "blend_setback_open",
    "fillet_variable",
];

fn corpus() -> PathBuf {
    crate::pin_cases::kernel_cases().join("fillets")
}

/// One blend call of a case.
struct Call {
    case: String,
    index: usize,
    op: String,
    params: Json,
    /// The record the call's body starts from.
    record: Json,
    trusted: bool,
    /// The hand-derived volume and its tolerance, where the call is the case's last step and
    /// its one blend or makes its one result.
    truth: Option<(f64, Json)>,
    /// The case expects a refusal.
    refusal_expected: bool,
}

/// How one side lands.
#[derive(Clone, Debug, PartialEq)]
enum Land {
    Built {
        volume: Result<f64, String>,
        contract: Result<(), String>,
        /// scx's work units (none for the pin).
        work: u64,
        /// The least proof the body owes, where it is Sampled (04 §1, 12-01).
        owed: Option<Owed>,
    },
    Setback(String),
    Unsupported(String),
    Refused(String),
    Failed(String),
    Input(String),
}

impl Land {
    fn category(&self) -> &'static str {
        match self {
            Self::Built { .. } => "built",
            Self::Setback(_) => "setback",
            Self::Unsupported(_) => "unsupported",
            Self::Refused(_) => "refused",
            Self::Failed(_) => "failed",
            Self::Input(_) => "input",
        }
    }

    fn why(&self) -> String {
        match self {
            Self::Built {
                volume,
                contract,
                work,
                owed,
            } => format!(
                "w={work}{} {}{}",
                owed.map_or_else(String::new, |o| format!(" owed={o}")),
                match volume {
                    Ok(v) => format!("V={v:.6}"),
                    Err(e) => format!("V? {e}"),
                },
                match contract {
                    Ok(()) => String::new(),
                    Err(e) => format!(" contract: {e}"),
                }
            ),
            Self::Setback(w)
            | Self::Unsupported(w)
            | Self::Refused(w)
            | Self::Failed(w)
            | Self::Input(w) => w.clone(),
        }
    }
}

/// The truth's verdict on a landing.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Verdict {
    Missed,
    None,
    /// A Sampled build that meets its truth or the pin's mass (`built sampled`).
    Sampled,
    Met,
}

fn within(got: f64, want: f64, tol: &Json) -> bool {
    let d = (got - want).abs();
    if let Some(a) = tol["abs_mm"].as_f64() {
        return d <= a;
    }
    d <= tol["rel"].as_f64().unwrap_or(DEFAULT_REL) * want.abs()
}

fn verdict(c: &Call, l: &Land) -> Verdict {
    match l {
        Land::Built { volume, .. } => match (&c.truth, volume) {
            _ if c.refusal_expected => Verdict::Missed,
            (Some((want, tol)), Ok(v)) if within(*v, *want, tol) => Verdict::Met,
            (Some(_), _) => Verdict::Missed,
            (None, _) => Verdict::None,
        },
        Land::Refused(_) if c.refusal_expected => Verdict::Met,
        _ => Verdict::None,
    }
}

/// The verdict on scx's landing beside the pin's: a Sampled build lands `sampled` where it
/// meets its truth or, with no truth, the pin's volume ([`sampled::passes`]), and `MISSED`
/// otherwise, so the gate fails it as a built body missing its truth.
fn judged(c: &Call, scx: &Land, pin: &Land) -> Verdict {
    let v = verdict(c, scx);
    let Land::Built {
        volume,
        owed: Some(_),
        ..
    } = scx
    else {
        return v;
    };
    if c.refusal_expected {
        return Verdict::Missed;
    }
    let pin_volume = match pin {
        Land::Built { volume: Ok(p), .. } => Some(*p),
        _ => None,
    };
    let met = c.truth.as_ref().map(|_| v == Verdict::Met);
    if sampled::passes(met, volume.as_ref().ok().copied(), pin_volume) {
        Verdict::Sampled
    } else {
        Verdict::Missed
    }
}

/// The volumes of a call both sides build, scx's first, where they differ by more than
/// `1e-7` of the pin's and `1e-3` mm³.
fn differs(scx: &Land, pin: &Land) -> Option<[f64; 2]> {
    match (scx, pin) {
        (Land::Built { volume: Ok(s), .. }, Land::Built { volume: Ok(p), .. })
            if (s - p).abs() > (1e-7 * p.abs()).max(1e-3) =>
        {
            Some([*s, *p])
        }
        _ => None,
    }
}

/// The rank a landing holds in the count (higher is further on).
fn rank(cat: &str, v: Verdict) -> u8 {
    match (cat, v) {
        (_, Verdict::Met) => 6,
        ("built", Verdict::None) => 5,
        ("built", Verdict::Sampled) => 4,
        ("setback", _) => 4,
        ("unsupported", _) => 3,
        ("built", Verdict::Missed) => 2,
        ("refused", _) => 2,
        ("failed", _) => 1,
        _ => 0,
    }
}

// ---------------------------------------------------------------------------------------
// The corpus

fn records(case: &Json) -> serde_json::Map<String, Json> {
    let Some(name) = case["records"].as_str() else {
        return serde_json::Map::new();
    };
    let gz = std::fs::File::open(corpus().join(name)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    serde_json::from_str(&text).unwrap()
}

/// The calls of the cases whose names hold `SCX_FILLETS_ONLY`, where it is set.
fn chosen(name: &str) -> bool {
    std::env::var("SCX_FILLETS_ONLY")
        .ok()
        .is_none_or(|f| name.contains(f.as_str()))
}

fn calls() -> Vec<Call> {
    calls_of(chosen)
}

/// The calls of the cases whose names (their files' too) `want` takes.
fn calls_of(want: impl Fn(&str) -> bool) -> Vec<Call> {
    let mut paths: Vec<PathBuf> = std::fs::read_dir(corpus())
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .filter(|p| p.file_stem().is_some_and(|x| want(&x.to_string_lossy())))
        .collect();
    paths.sort();
    let mut out = Vec::new();
    for p in paths {
        let case: Json = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let name = case["case"].as_str().unwrap().to_owned();
        let recs = records(&case);
        let mut source: BTreeMap<String, String> =
            recs.keys().map(|k| (k.clone(), k.clone())).collect();
        let steps = case["calls"].as_array().cloned().unwrap_or_default();
        let blends: Vec<usize> = (0..steps.len())
            .filter(|&i| OPS.contains(&steps[i]["op"].as_str().unwrap_or("")))
            .collect();
        let e = &case["expected"];
        let refusal_expected = e["outcome"].as_str() == Some("refused");
        for (i, s) in steps.iter().enumerate() {
            let op = s["op"].as_str().unwrap_or("").to_owned();
            let input = s["inputs"][0].as_str().unwrap_or("").to_owned();
            if op == "copy" || op == "tagged" {
                if let Some(r) = source.get(&input).cloned() {
                    for o in s["outputs"].as_array().into_iter().flatten() {
                        source.insert(o.as_str().unwrap().to_owned(), r.clone());
                    }
                }
                continue;
            }
            if !OPS.contains(&op.as_str()) {
                continue;
            }
            let Some(rec) = source.get(&input) else {
                continue;
            };
            let truth = TRUTHS
                .iter()
                .find(|(c, k, ..)| *c == name && *k == i)
                .map(|&(.., v, rel)| (v, serde_json::json!({ "rel": rel })))
                .or_else(|| {
                    let result = || match (case["result"].as_array()?.as_slice(), &s["outputs"]) {
                        ([r], Json::Array(o)) => Some(o.as_slice() == [r["made"].clone()]),
                        _ => None,
                    };
                    let own = i + 1 == steps.len()
                        && (blends.as_slice() == [i] || result().unwrap_or(false));
                    let v = e["volume_mm3"].as_f64().filter(|_| own)?;
                    Some((v, e["tolerance"].clone()))
                });
            out.push(Call {
                case: name.clone(),
                index: i,
                op,
                params: s["params"].clone(),
                record: recs[rec].clone(),
                trusted: case["bodies"][rec]["trusted"].as_bool().unwrap_or(true),
                truth,
                refusal_expected,
            });
        }
    }
    out
}

/// The picks' record indices, or why not: a traced miss has none.
fn picks(sel: &Json) -> Result<Vec<usize>, String> {
    sel["picked"]
        .as_array()
        .ok_or("no picks")?
        .iter()
        .map(|p| {
            p["index"]
                .as_u64()
                .map(|i| i as usize)
                .ok_or_else(|| "a traced miss".to_owned())
        })
        .collect()
}

fn numbers(v: &Json) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(Json::as_f64).collect()
}

fn point(v: &Json) -> Option<[f64; 3]> {
    let n = numbers(v)?;
    match n.as_slice() {
        [x, y, z] => Some([*x, *y, *z]),
        _ => None,
    }
}

// ---------------------------------------------------------------------------------------
// scx

struct Opened {
    body: Brep,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
}

fn open(record: &Json) -> Result<Opened, String> {
    let r = scx_import_sc::record::Brep::from_value(&tree(record)?)
        .map_err(|e| format!("record: {e}"))?;
    let doc = Document::default();
    let built = scx_import_sc::build::build(&r, &doc, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| format!("build: {e}"))?;
    let (edges, vertices) = (built.index.edges.clone(), built.index.vertices.clone());
    let body = built
        .draft
        .finish(&doc)
        .map_err(|e| format!("finish: {e:?}"))?
        .0;
    Ok(Opened {
        body,
        edges,
        vertices,
    })
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The asks and options of `c` on `o`, or how the call does not map.
fn asks(c: &Call, o: &Opened) -> Result<(Vec<BlendAsk>, BlendOptions), Land> {
    let p = &c.params;
    let input = |w: &str| Land::Input(format!("{}: {w}", c.op));
    let edge = |i: usize| {
        o.edges
            .get(i)
            .copied()
            .ok_or_else(|| input("edge out of range"))
    };
    let sel = if c.op == "fillet_variable" {
        &p["edge"]
    } else {
        &p["edges"]
    };
    let picked = picks(sel).map_err(|w| input(&w))?;
    let mut edges = Vec::new();
    for i in &picked {
        edges.push(edge(*i)?);
    }
    let section = |kind: &str| match kind {
        "round" | "chord" => Ok(Section::Circle),
        "chamfer" => Ok(Section::Chord),
        "curvature" => Ok(Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        }),
        k => Err(input(&format!("kind {k}"))),
    };
    let size = |kind: &str, x: f64| match kind {
        "chord" => Size::ChordWidth(mm(x)),
        "chamfer" => Size::Chamfer(Chamfer::Equal(mm(x))),
        _ => Size::Radius(mm(x)),
    };
    // edges grouped by size, first appearance first; a repeated edge keeps its first size
    let grouped = |kind: &str, sizes: &[f64]| -> Result<Vec<BlendAsk>, Land> {
        let sec = section(kind)?;
        let one = sizes.len() == 1;
        if !(one || sizes.len() == edges.len()) {
            return Err(input("sizes"));
        }
        let mut seen = Vec::new();
        let mut out: Vec<(f64, Vec<EdgeId>)> = Vec::new();
        for (k, e) in edges.iter().enumerate() {
            if seen.contains(e) {
                continue;
            }
            seen.push(*e);
            let x = sizes[if one { 0 } else { k }];
            match out.iter_mut().find(|g| g.0 == x) {
                Some(g) => g.1.push(*e),
                None => out.push((x, vec![*e])),
            }
        }
        Ok(out
            .into_iter()
            .map(|(x, edges)| BlendAsk {
                edges,
                size: size(kind, x),
                section: sec,
            })
            .collect())
    };
    let kind = p["kind"].as_str().unwrap_or("");
    match c.op.as_str() {
        "blend_dropping" => {
            let turn = match p["turn"].as_str() {
                // unnamed: scx's default, the rolling ball's turn where it passes (row PF505)
                None => TurnChoice::default(),
                Some("mitre") => TurnChoice::Mitre,
                Some("swept") => TurnChoice::Swept,
                Some("auto") => TurnChoice::Auto,
                Some(t) => return Err(input(&format!("turn {t}"))),
            };
            let sizes = numbers(&p["sizes"]).ok_or_else(|| input("sizes"))?;
            Ok((
                grouped(kind, &sizes)?,
                BlendOptions {
                    turn,
                    ..BlendOptions::default()
                },
            ))
        }
        "blend_setback" | "blend_setback_open" => {
            let sizes = numbers(&p["sizes"]).ok_or_else(|| input("sizes"))?;
            let distances = numbers(&p["setbacks"]).ok_or_else(|| input("setbacks"))?;
            let corners = picks(&p["corners"]).map_err(|w| input(&w))?;
            if corners.len() != distances.len() {
                return Err(input("setbacks"));
            }
            let mut setbacks = Vec::new();
            for (vi, d) in corners.iter().zip(&distances) {
                let v = *o
                    .vertices
                    .get(*vi)
                    .ok_or_else(|| input("vertex out of range"))?;
                for e in &edges {
                    let at = o.body.edge(*e).is_some_and(|x| x.ends().contains(&v));
                    if at
                        && !setbacks
                            .iter()
                            .any(|s: &SetBack| s.edge == *e && s.vertex == Some(v))
                    {
                        setbacks.push(SetBack {
                            edge: *e,
                            vertex: Some(v),
                            distance: mm(*d),
                        });
                    }
                }
            }
            Ok((
                grouped(kind, &sizes)?,
                BlendOptions {
                    setbacks,
                    ..BlendOptions::default()
                },
            ))
        }
        "chamfer_sides" => {
            let d = p["distance"].as_f64().ok_or_else(|| input("distance"))?;
            let dir = point(&p["first"]).ok_or_else(|| input("first"))?;
            let mut out = Vec::new();
            for e in &edges {
                let pair = edge_faces_along(
                    &o.body,
                    *e,
                    Vec3::new(dir[0], dir[1], dir[2]),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .map_err(|w| Land::Failed(format!("edge_faces_along: {}", w.name())))?;
                let along = if pair[0].1 >= pair[1].1 {
                    pair[0].0
                } else {
                    pair[1].0
                };
                let chamfer = match (
                    p["second"]["distance"].as_f64(),
                    p["second"]["angle"].as_f64(),
                ) {
                    (Some(s), None) => Chamfer::Distances {
                        first: mm(d),
                        second: mm(s),
                        along,
                    },
                    (None, Some(a)) => Chamfer::DistanceAngle {
                        distance: mm(d),
                        angle: a,
                        along,
                    },
                    _ => return Err(input("second")),
                };
                out.push(BlendAsk {
                    edges: vec![*e],
                    size: Size::Chamfer(chamfer),
                    section: Section::Chord,
                });
            }
            Ok((out, BlendOptions::default()))
        }
        "fillet_variable" => {
            let [e] = edges.as_slice() else {
                return Err(input("one edge"));
            };
            let degree = p["degree"].as_u64().ok_or_else(|| input("degree"))? as usize;
            let knots = numbers(&p["knots"]).ok_or_else(|| input("knots"))?;
            let radii = numbers(&p["radii"]).ok_or_else(|| input("radii"))?;
            let start = point(&p["start"]).ok_or_else(|| input("start"))?;
            let s = Point3::new(start[0], start[1], start[2]);
            let ends = o.body.edge(*e).ok_or_else(|| input("edge"))?.ends();
            let dist = |v: VertexId| {
                o.body
                    .vertex(v)
                    .map_or(f64::INFINITY, |x| (x.point() - s).length())
            };
            let from = if dist(ends[0]) <= dist(ends[1]) {
                ends[0]
            } else {
                ends[1]
            };
            // The pin's variable round is the envelope of the balls: the case's method names
            // the characteristic circle (research 80 "BL56 as built").
            let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
            // a knotted law is a B-spline of several pieces (row PT200)
            let law = EdgeLaw::bspline(
                Measure::Radius,
                LawRound::RollingBall,
                degree,
                &knots,
                &values,
                from,
            )
            .map_err(|w| match w {
                SizeError::LawKnots { .. } => Land::Unsupported(format!("law: {w}")),
                w => Land::Refused(format!("law: {w}")),
            })?;
            Ok((
                vec![BlendAsk {
                    edges: vec![*e],
                    size: Size::law(law),
                    section: Section::Circle,
                }],
                BlendOptions::default(),
            ))
        }
        op => Err(input(&format!("op {op}"))),
    }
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

fn landed(e: &InsertError) -> Land {
    use scx_blend::PlanError;
    // a two-end-face pass's refusal (row BL14h) lands as its own cause
    if let InsertError::EndFaces { cause, .. } = e {
        return landed(cause);
    }
    let detail = match e {
        InsertError::Plan(PlanError::Trace { cause, .. } | PlanError::Read { cause, .. }) => {
            format!(" {} ({cause})", cause.name())
        }
        InsertError::Plan(PlanError::IntoThePart { fits, .. }) => format!(" fits {fits:.7}"),
        InsertError::Geom {
            cause:
                scx_blend::GeomError::PastSideEdge { fits, .. }
                | scx_blend::GeomError::OverflowsSideEdge { fits, .. }
                | scx_blend::GeomError::PassesOverEndFace { fits, .. },
            ..
        } => format!(" fits {fits:.7}"),
        InsertError::Corner { kind, .. } => format!(" {kind:?}"),
        InsertError::Unrolled { why, .. } => {
            format!(
                " {}",
                format!("{why:?}")
                    .split([' ', '{', '('])
                    .next()
                    .unwrap_or("")
            )
        }
        _ => String::new(),
    };
    let named = |e: &InsertError| match e.row() {
        Some(r) => format!("{r}: {}{detail}", e.name()),
        None => format!("{}{detail}", e.name()),
    };
    match e {
        InsertError::ViaSetback { why, .. } => Land::Setback(format!("{why:?}")),
        InsertError::Crowded { .. } => Land::Setback(named(e)),
        _ => match e.kind() {
            ErrorKind::Unsupported => Land::Unsupported(named(e)),
            ErrorKind::Refused => Land::Refused(named(e)),
            _ => Land::Failed(named(e)),
        },
    }
}

fn scx_run(c: &Call) -> Land {
    let land = scx_built(c, |body, work, asks, cx| {
        boundaries::look(&body);
        let contract = scx_check::contract(&body, cx, scx_check::Contacts::Refused)
            .map(|_| ())
            .map_err(|e| format!("{e:?}"))
            .and_then(|()| forward::check(&body, one_size(asks), ZONE_DEFAULT));
        Land::Built {
            volume: scx_volume(&body),
            contract,
            work,
            owed: sampled::owed(&body),
        }
    });
    land.unwrap_or_else(|l| l)
}

/// What `read` makes of the body scx builds of `c`, the work it took and the call's asks, or how
/// the call lands without a body.
fn scx_built<T>(
    c: &Call,
    read: impl FnOnce(Brep, u64, &[BlendAsk], &mut Cx) -> T,
) -> Result<T, Land> {
    let o = open(&c.record).map_err(Land::Input)?;
    let (asks, opts) = asks(c, &o)?;
    let doc = Document::default();
    let settings = Settings::new().with_budget(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match scx_blend::blend_with(&o.body, &asks, &opts, &mut cx) {
        Ok(b) => Ok(read(b.done.body, b.done.report.work, &asks, &mut cx)),
        Err(e) => Err(landed(&e)),
    }
}

/// The one ball radius every ask shares, for [`forward::check`].
fn one_size(asks: &[BlendAsk]) -> Option<f64> {
    let r = asks.first()?.size.scale().mm();
    asks.iter().all(|a| a.size.scale().mm() == r).then_some(r)
}

// ---------------------------------------------------------------------------------------
// The pin (87 QK5, 80 QK10): the pin's landings are recorded in `fillets_pin.txt` by the
// recorder package (`scx-pin-record`), which builds this file with `cfg(scx_pin_recorder)`;
// the test reads them back and never calls the pin.

// pin driver: begin

#[cfg(scx_pin_recorder)]
fn pin_run(c: &Call) -> Land {
    use ops::blend::{
        Blend, BlendOptions as PinOptions, ChamferSecond, Corners, SetBack as PinSetBack, Turn,
    };
    let record: solidcore_record::brep::Brep = match serde_json::from_value(c.record.clone()) {
        Ok(r) => r,
        Err(e) => return Land::Input(format!("record: {e}")),
    };
    let (body, order) = match ops::Body::from_record(&record, c.trusted) {
        Ok(x) => x,
        Err(e) => return Land::Input(format!("from_record: {e}")),
    };
    let p = &c.params;
    let sel = if c.op == "fillet_variable" {
        &p["edge"]
    } else {
        &p["edges"]
    };
    let edges = match picks(sel) {
        Ok(e) => e,
        Err(w) => return Land::Input(w),
    };
    let kind = match p["kind"].as_str() {
        Some("round") => Blend::Round,
        Some("curvature") => Blend::Curvature,
        Some("chord") => Blend::Chord,
        _ => Blend::Chamfer,
    };
    let dedup = |sizes: &[f64]| {
        let one = sizes.len() == 1;
        let (mut u, mut each) = (Vec::new(), Vec::new());
        for (i, e) in edges.iter().enumerate() {
            if !u.contains(e) {
                u.push(*e);
                each.push(sizes[if one { 0 } else { i.min(sizes.len() - 1) }]);
            }
        }
        (u, each)
    };
    let r: Result<(), String> = match c.op.as_str() {
        "blend_dropping" => {
            let turn = match p["turn"].as_str() {
                Some("swept") => Turn::Swept,
                Some("auto") => Turn::Auto,
                _ => Turn::Mitre,
            };
            let sizes = numbers(&p["sizes"]).unwrap_or_default();
            if sizes.is_empty()
                || sizes
                    .iter()
                    .any(|&x| !x.is_finite() || x <= 0.0 || x > ops::blend::MAX_SIZE)
            {
                Err(ops::Error::Argument.to_string())
            } else {
                let (u, each) = dedup(&sizes);
                ops::blend::blend_ordered(
                    &body,
                    &order,
                    kind,
                    &u,
                    &each,
                    &[],
                    Corners::Filled,
                    PinOptions {
                        turn,
                        ..PinOptions::default()
                    },
                )
                .map(|_| ())
                .map_err(|e| e.to_string())
            }
        }
        "blend_setback" | "blend_setback_open" => {
            let sizes = numbers(&p["sizes"]).unwrap_or_default();
            let distances = numbers(&p["setbacks"]).unwrap_or_default();
            let corners = picks(&p["corners"]).unwrap_or_default();
            let (u, each) = dedup(&sizes);
            let mut setbacks: Vec<PinSetBack> = Vec::new();
            for (vertex, distance) in corners.into_iter().zip(distances) {
                if !setbacks.iter().any(|s| s.vertex == vertex) {
                    setbacks.push(PinSetBack { vertex, distance });
                }
            }
            ops::blend::blend_ordered(
                &body,
                &order,
                kind,
                &u,
                &each,
                &setbacks,
                Corners::Filled,
                PinOptions {
                    turn: Turn::Mitre,
                    ..PinOptions::default()
                },
            )
            .map(|_| ())
            .map_err(|e| e.to_string())
        }
        "chamfer_sides" => {
            let d = p["distance"].as_f64().unwrap_or(f64::NAN);
            let dir = point(&p["first"]).unwrap_or([0.0; 3]);
            let second = match p["second"]["distance"].as_f64() {
                Some(s) => ChamferSecond::Distance(s),
                None => ChamferSecond::Angle(p["second"]["angle"].as_f64().unwrap_or(f64::NAN)),
            };
            let mut along = Vec::new();
            let mut bad = None;
            for &e in &edges {
                match ops::blend::edge_faces_along_ordered(&body, &order, e, dir) {
                    Ok([(a, da), (b, db)]) => along.push(if da >= db { a } else { b }),
                    Err(x) => bad = Some(format!("chamfer face query: {x}")),
                }
            }
            match bad {
                Some(b) => Err(b),
                None => ops::blend::chamfer_sides_ordered(&body, &order, &edges, &along, d, second)
                    .map_err(|e| e.to_string()),
            }
        }
        "fillet_variable" => {
            let start = point(&p["start"]).unwrap_or([0.0; 3]);
            let degree = p["degree"].as_u64().unwrap_or(1) as usize;
            let knots = numbers(&p["knots"]).unwrap_or_default();
            let radii = numbers(&p["radii"]).unwrap_or_default();
            ops::blend::fillet_variable_ordered(
                &body, &order, edges[0], start, degree, &knots, &radii,
            )
            .map_err(|e| e.to_string())
        }
        op => return Land::Input(format!("op {op}")),
    };
    match r {
        Ok(()) => Land::Built {
            volume: body.volume(ACCURACY).map_err(|e| e.to_string()),
            contract: Ok(()),
            work: 0,
            owed: None,
        },
        Err(e) if e.contains("nsupported") || e.contains("not ported") => Land::Unsupported(e),
        Err(e) => Land::Refused(e),
    }
}

/// The record of the pin's landings, and the sources of its driver.
const PIN_RECORD: &str = "fillets_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_fillets.rs"];

fn pin_key(c: &Call) -> String {
    format!("{}#{}", c.case, c.index)
}

/// What the pin is given for a call: its op, params and record, and the record's trust.
fn pin_inputs(c: &Call) -> u64 {
    pin_cache::hash(&format!("{} {} {} {}", c.op, c.params, c.trusted, c.record))
}

#[cfg(scx_pin_recorder)]
fn enc_land(l: &Land) -> String {
    fn word(e: &mut Enc, w: &str, t: &str) {
        e.w(w);
        e.s(t);
    }
    let mut e = Enc::default();
    match l {
        Land::Built {
            volume, contract, ..
        } => {
            e.w("built");
            match volume {
                Ok(v) => {
                    e.w("ok");
                    e.f(*v);
                }
                Err(w) => {
                    e.w("err");
                    e.s(w);
                }
            }
            match contract {
                Ok(()) => e.w("ok"),
                Err(w) => {
                    e.w("err");
                    e.s(w);
                }
            }
        }
        Land::Setback(w) => word(&mut e, "setback", w),
        Land::Unsupported(w) => word(&mut e, "unsupported", w),
        Land::Refused(w) => word(&mut e, "refused", w),
        Land::Failed(w) => word(&mut e, "failed", w),
        Land::Input(w) => word(&mut e, "input", w),
    }
    e.0
}

/// The pin's landing read back (its work is always 0 and it owes nothing).
fn dec_land(d: &mut Dec<'_>) -> Result<Land, String> {
    Ok(match d.w()?.as_str() {
        "built" => {
            let volume = match d.w()?.as_str() {
                "ok" => Ok(d.f()?),
                _ => Err(d.s()?),
            };
            let contract = match d.w()?.as_str() {
                "ok" => Ok(()),
                _ => Err(d.s()?),
            };
            Land::Built {
                volume,
                contract,
                work: 0,
                owed: None,
            }
        }
        "setback" => Land::Setback(d.s()?),
        "unsupported" => Land::Unsupported(d.s()?),
        "refused" => Land::Refused(d.s()?),
        "failed" => Land::Failed(d.s()?),
        "input" => Land::Input(d.s()?),
        w => return Err(format!("`{w}` is not a landing")),
    })
}

/// Records the pin's landing on every call (the recorder's `fillets`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let cs = calls();
    let pins = Pins::open("fillets", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cs,
        || {
            ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
                .unwrap();
        },
        |c| {
            pins.record(
                &pin_key(c),
                pin_inputs(c),
                || guarded(|| pin_run(c)),
                enc_land,
            )
        },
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
    verdict: Verdict,
    pin_verdict: Verdict,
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

/// A line of the run's progress, written as it happens, so a run stopped short still shows
/// how far it got.
fn live(line: &str) {
    use std::io::Write as _;
    static FILE: Mutex<Option<std::fs::File>> = Mutex::new(None);
    let mut f = FILE.lock().unwrap();
    if f.is_none() {
        *f = std::fs::File::create(
            Path::new(option_env!("CARGO_TARGET_TMPDIR").unwrap_or(env!("OUT_DIR")))
                .join("fillets_live.txt"),
        )
        .ok();
    }
    if let Some(f) = f.as_mut() {
        let _ = writeln!(f, "{line}");
    }
}

fn run_all(cs: &[Call]) -> Vec<Row> {
    let pins = Pins::open("fillets", PIN_RECORD, &PIN_DRIVERS);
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
                        let key = format!("{}#{}", c.case, c.index);
                        live(&format!("start {key}"));
                        boundaries::enter("fillets", &key);
                        let scx = match HANGS.iter().find(|(k, _)| *k == key) {
                            Some((_, why)) => Land::Failed((*why).to_owned()),
                            None => guarded(|| scx_run(c)),
                        };
                        live(&format!("scx {key} {}", scx.category()));
                        let pin = pins.answer(&pin_key(c), pin_inputs(c), dec_land);
                        let row = Row {
                            key,
                            verdict: judged(c, &scx, &pin),
                            pin_verdict: verdict(c, &pin),
                            scx,
                            pin,
                        };
                        live(&row_line(&row));
                        rows.lock().unwrap()[i] = Some(row);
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

fn row_line(r: &Row) -> String {
    format!(
        "{}\tscx {} [{}] {}\tpin {} [{}] {}",
        r.key,
        r.scx.category(),
        verdict_name(r.verdict),
        r.scx.why(),
        r.pin.category(),
        verdict_name(r.pin_verdict),
        r.pin.why()
    )
}

/// The cause a count line carries: scx's name for a call it does not build, `-` for a build.
fn cause(l: &Land) -> String {
    match l {
        Land::Built { owed: Some(o), .. } => format!("owed={o}"),
        Land::Built { .. } => "-".into(),
        l => l.why(),
    }
}

fn verdict_name(v: Verdict) -> &'static str {
    match v {
        Verdict::Met => "truth",
        Verdict::Missed => "MISSED",
        Verdict::None => "-",
        Verdict::Sampled => "sampled",
    }
}

/// The call with every length in its parameters times `s` (directions, angles, knots and
/// picks unchanged).
fn scaled(c: &Call, s: f64) -> Call {
    let mut params = c.params.clone();
    let times = |v: &mut Json| {
        if let Some(x) = v.as_f64() {
            *v = Json::from(x * s);
        } else if let Some(a) = v.as_array_mut() {
            for x in a {
                if let Some(y) = x.as_f64() {
                    *x = Json::from(y * s);
                }
            }
        }
    };
    for key in ["sizes", "setbacks", "distance", "radii"] {
        if let Some(v) = params.get_mut(key) {
            times(v);
        }
    }
    if let Some(v) = params.get_mut("second").and_then(|x| x.get_mut("distance")) {
        times(v);
    }
    Call {
        case: c.case.clone(),
        index: c.index,
        op: c.op.clone(),
        params,
        record: c.record.clone(),
        trusted: c.trusted,
        truth: None,
        refusal_expected: c.refusal_expected,
    }
}

/// Transformed variants that fail today, each with its cause and proposed row (research 74
/// MR1).
const VARIANTS_KNOWN: &[relations::Known] = &[
    relations::Known {
        case: "1080-fillet-sloped-basin-1-mm-rim-r4-2-edges#3 far",
        cause: "the far copy is refused `NotPlanar` by the setback route at its turn, as main refused it in place; where the crease trim takes such a corner far out, the Boolean of a round's region does not certify its cylinder against a wall it is all but tangent to and answers its own error (88 PF837 and PF985 as built)",
        row: "PF839",
    },
    relations::Known {
        case: "1080-fillet-sloped-basin-1-mm-rim-r4-4-edges#3 far",
        cause: "the far copy is refused `NotPlanar` by the setback route at its turn, as main refused it in place; where the crease trim takes such a corner far out, the Boolean of a round's region does not certify its cylinder against a wall it is all but tangent to and answers its own error (88 PF837 and PF985 as built)",
        row: "PF839",
    },
    relations::Known {
        case: "report-fillet-edge-tangent-at-one-end-into-cylinder#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "report-peg-front-round-r1-5-then-concave-round-r3#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "report-peg-front-round-then-concave-round-r2#3 far",
        cause: "the rib from the tangent end is not found on the far copy (`blend_rib`) where the result in place builds: a case first built by PF840, whose first round ends in a fitted arc",
        row: "PF843",
    },
    relations::Known {
        case: "cov-fillet-exact-oblique-plane-cone-rim-r1-5#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cone face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "cov-fillet-section-curvature-pipe-on-plate-r2#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "every-hole-top-rim-r1-curvature#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by an `OnChart` pcurve: its 3-D curve is evaluated in the world, so the pcurve's derivative rounds at the distance, which the integrator's rounding model does not count (74 MR1t as built)",
        row: "MR1t",
    },
    relations::Known {
        case: "cov-junction-tee-oblique-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
    relations::Known {
        case: "1667-fillet-rim-line-beside-quarter-turns#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "1667-fillet-rim-line-beside-quarter-turns#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "2719-chamfer-as-wide-as-corner-round#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "2893-chamfer-two-distances-across-the-whole-top-is-a-cone#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "5236-fillet-cylinder-end-with-its-own-radius#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "5236-fillet-cylinder-end-with-its-own-radius#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "851-fillet-top-front-then-front-left-upright#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "851-fillet-top-front-then-front-left-upright#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-front-then-vertical-r2#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-front-then-vertical-r2#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-vertical-then-front-r2#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "every-fillet-after-fillet-vertical-then-front-r2#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder-solver-residues#3 far",
        cause: "the blend's trace plan refuses the far copy (`trace_station`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "report-fillet-corner-after-round-running-into-cylinder-solver-residues#3 mirrored",
        cause: "the blend refuses the mirrored copy (`geom_orient`) where the result in place builds: a case first built by BL31b",
        row: "MR1u",
    },
    relations::Known {
        case: "cov-junction-tee-oblique-unequal-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 mirrored",
        cause: "the mirrored copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 scaled x0.3",
        cause: "the scaled x0.3 copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 scaled x3",
        cause: "the scaled x3 copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 turned",
        cause: "the turned copy's cylinder face, trimmed by rational NURBS pcurves seen through its chart, exhausts the volume rule's pieces near u = pi (mass `StepControl`) where the result in place builds: the `OnChart` trim cause of MR1t, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-equal-round#3 far",
        cause: "the far copy's trace plan stalls along an edge (`trace_stalled`, step at 1.8e-19) where the result in place builds, on main too",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-offset-round#3 far",
        cause: "the far result's volume estimate gives up (`StepControl`) on a cylinder face trimmed by rational `OnChart` NURBS pcurves, the MR1t cause; on main the far copy refuses `blend_unbounded` before it (74 MR2a as built)",
        row: "MR2a",
    },
    relations::Known {
        case: "cov-junction-tee-unequal-round#3 far",
        cause: "the far copy's trace is smooth since MR1s, but a rail of its blend net has no certified span bound (`blend_unbounded`) where the result in place builds and is proved valid",
        row: "MR1s",
    },
];

/// One call on the transformed copies of its body.
fn variants(c: &Call, maps: &[relations::Map]) -> Vec<(String, relations::Outcome)> {
    let key = format!("{}#{}", c.case, c.index);
    let Ok(o) = open(&c.record) else {
        return Vec::new();
    };
    let blend = |body: &Brep, m: &relations::Map| -> Result<Brep, String> {
        let (asks, opts) = asks(&scaled(c, m.scale), &o).map_err(|l| l.why())?;
        let doc = Document::default();
        let settings = Settings::new().with_budget(BUDGET);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_blend::blend_with(body, &asks, &opts, &mut cx)
            .map(|b| b.done.body)
            .map_err(|e| landed(&e).why())
    };
    maps.iter()
        .map(|m| {
            let out = catch_unwind(AssertUnwindSafe(|| {
                relations::equivariant(&o.body, m, blend)
            }))
            .unwrap_or_else(|_| relations::Outcome::Broken("panicked".into()));
            (format!("{key} {}", m.name), out)
        })
        .collect()
}

#[test]
#[ignore = "wide sweep (research 74 MR1): CI's slow tier"]
fn wide_fillets_corpus_transformed() {
    let base = calls();
    let maps = relations::wide_maps();
    let next = AtomicUsize::new(0);
    let built = AtomicUsize::new(0);
    let found: Mutex<Vec<(String, relations::Outcome)>> = Mutex::new(Vec::new());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(s, || {
                    while let Some(c) = base.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let key = format!("{}#{}", c.case, c.index);
                        if HANGS.iter().any(|(k, _)| *k == key)
                            || guarded(|| scx_run(c)).category() != "built"
                        {
                            continue;
                        }
                        built.fetch_add(1, Ordering::Relaxed);
                        let v = variants(c, &maps);
                        found.lock().unwrap().extend(v);
                    }
                })
                .unwrap();
        }
    });
    let mut found = found.into_inner().unwrap();
    found.sort_by(|a, b| a.0.cmp(&b.0));
    let mut sweep = relations::Sweep::default();
    for (label, out) in found {
        sweep.case(VARIANTS_KNOWN, &label, || out);
    }
    let report = sweep.report(&format!(
        "fillets corpus, {} built calls transformed",
        built.into_inner()
    ));
    eprintln!("{report}");
    assert!(sweep.clean(), "{report}");
}

/// The peg's front top edge and its concave arc rounded one after the other, either first,
/// on the recorded bodies, whose first round ends in an arc fitted 2e-4 rad off at the joint
/// (row PF840). The volumes are an independent quadrature's: the peg with its first round,
/// and the second round's fill or cut integrated in columns, outside scx. Rounded concave
/// arc first, the front's net is the pin's sampled fit next to its vanishing end.
#[test]
fn the_peg_s_rounds_in_turn_run_on_over_a_fitted_end_arc() {
    let cs = calls();
    for (case, truth) in [
        (
            "report-peg-front-round-then-concave-round-r2",
            9_399.383_265_9,
        ),
        (
            "report-fillet-edge-tangent-at-one-end-into-cylinder",
            9_399.383_265_9,
        ),
        (
            "report-peg-front-round-r1-5-then-concave-round-r3",
            9_432.862_229_5,
        ),
        (
            "report-peg-concave-round-then-front-round-r2",
            9_404.789_811_5,
        ),
        (
            "report-peg-concave-round-r3-then-front-round-r1-5",
            9_440.033_708_5,
        ),
    ] {
        let c = cs.iter().find(|c| c.case == case && c.index == 3).unwrap();
        let o = open(&c.record).unwrap();
        let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
        let doc = Document::default();
        let settings = Settings::new().with_budget(BUDGET);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
            .unwrap()
            .done
            .body;
        let v = scx_volume(&b).unwrap();
        assert!((v - truth).abs() < 1.0e-5, "{case}: {v}");
        assert_eq!(
            (b.faces().len(), b.edges().len(), b.vertices().count()),
            (11, 26, 16),
            "{case}"
        );
    }
}

#[test]
fn fillets_corpus_progress() {
    let cs = calls();
    let rows = run_all(&cs);
    let mut table = String::new();
    let mut count = String::new();
    let mut by: BTreeMap<String, usize> = BTreeMap::new();
    let mut pin_by: BTreeMap<String, usize> = BTreeMap::new();
    let mut fails = Vec::new();
    for r in &rows {
        let _ = writeln!(table, "{}", row_line(r));
        let off = differs(&r.scx, &r.pin);
        let _ = writeln!(
            count,
            "{} {} {} pin={} {}{}",
            r.key,
            r.scx.category(),
            verdict_name(r.verdict),
            r.pin.category(),
            cause(&r.scx),
            off.map_or_else(String::new, |[s, p]| format!(
                " differs={}",
                bucket(rel(s, p))
            ))
        );
        if let Some([s, p]) = off
            && !DIFFERS.iter().chain(&KNOWN).any(|(k, _)| *k == r.key)
        {
            fails.push(format!(
                "{}: scx's volume {s:.9} is not the pin's {p:.9}, and DIFFERS has no reason: \
                 judge both against the truth first",
                r.key
            ));
        }
        *by.entry(format!("{} {}", r.scx.category(), verdict_name(r.verdict)))
            .or_default() += 1;
        *pin_by
            .entry(format!(
                "{} {}",
                r.pin.category(),
                verdict_name(r.pin_verdict)
            ))
            .or_default() += 1;
        let broken = matches!(
            &r.scx,
            Land::Built {
                contract: Err(_),
                ..
            }
        ) || (r.verdict == Verdict::Missed && r.scx.category() == "built");
        let known = KNOWN.iter().any(|(k, _)| *k == r.key);
        if broken && !known {
            fails.push(format!(
                "{}: built, breaks the contract or misses its truth: {}",
                r.key,
                r.scx.why()
            ));
        }
        if known && !broken {
            fails.push(format!(
                "{}: listed in KNOWN but lands {} {}: take it off the list",
                r.key,
                r.scx.category(),
                verdict_name(r.verdict)
            ));
        }
    }
    let out = Path::new(option_env!("CARGO_TARGET_TMPDIR").unwrap_or(env!("OUT_DIR")))
        .join("fillets_outcomes.txt");
    std::fs::write(&out, &table).unwrap();
    eprintln!("fillets: {} calls; scx {by:?}; pin {pin_by:?}", rows.len());
    fails.extend(boundaries::settle("fillets"));
    if std::env::var_os(BLESS).is_some() {
        std::fs::write(COUNT_FILE, &count).unwrap();
        assert!(fails.is_empty(), "{}", fails.join("\n"));
        return;
    }
    let blessed: BTreeMap<&str, (&str, &str, bool)> = COUNT
        .lines()
        .filter_map(|l| {
            let mut w = l.split(' ');
            let key = w.next()?;
            let (cat, verdict) = (w.next()?, w.next()?);
            let off = w.next_back().is_some_and(|w| w.starts_with("differs="));
            Some((key, (cat, verdict, off)))
        })
        .collect();
    for r in &rows {
        let now = rank(r.scx.category(), r.verdict);
        let was = blessed.get(r.key.as_str()).map(|(c, v, _)| {
            let v = match *v {
                "truth" => Verdict::Met,
                "MISSED" => Verdict::Missed,
                "sampled" => Verdict::Sampled,
                _ => Verdict::None,
            };
            rank(c, v)
        });
        if let Some(was) = was
            && now < was
        {
            fails.push(format!(
                "{}: lands worse than {COUNT_FILE:?} records: {} {}",
                r.key,
                r.scx.category(),
                r.scx.why()
            ));
        }
        if let Some([s, p]) = differs(&r.scx, &r.pin)
            && blessed.get(r.key.as_str()).is_some_and(|(.., off)| !off)
        {
            fails.push(format!(
                "{}: scx's volume {s:.9} is not the pin's {p:.9}, and {COUNT_FILE:?} records no \
                 difference: run the pin and judge it before blessing",
                r.key
            ));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The pin's `issue_2953_drafted_peg` (#2953; #23441, row PF1014): the drafted peg's front top
/// edge and concave arc rounded 2 together. The top's cone is in two faces, split along the
/// generator through the cusp V; the Roll-over takes that split out (PF999), and the one-face
/// cone's seam then runs on from the arc's other end V3 = (40, 8 + R0, 10), R0 = 8 - 10 tan 5
/// degrees, where the second pass's round runs out over the cone. That end is the end face's
/// cut with the seam in it (the pin's seam side, #2843): the cone's rail ends on the seam,
/// which re-ends there.
///
/// The pin compares the volume removed with the same peg built with the top's cone in one
/// face (its rig's `measured.volume_mm3`, 8291.612193903850 - 8277.104337962608), a pin
/// figure, not an independent truth, so it is held to the corpus's bar against the pin
/// ([`differs`]): the two pin builds agree to 1.53e-5. On the straight peg, where research 88
/// "PF840 as built" has an independent quadrature, scx is on it and the pin 8.5e-5 low.
#[test]
fn the_drafted_peg_s_rounds_together_build_through_the_cusp() {
    const ONE_FACE_REMOVES: f64 = 14.507_855_941_242;
    let cs = calls();
    let c = cs
        .iter()
        .find(|c| {
            c.case == "report-drafted-peg-front-and-concave-rounds-together-r2" && c.index == 5
        })
        .unwrap();
    let o = open(&c.record).unwrap();
    let (asks, opts) = asks(c, &o).map_err(|l| l.why()).unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_budget(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_blend::blend_with(&o.body, &asks, &opts, &mut cx)
        .unwrap()
        .done
        .body;
    scx_check::contract(&b, &mut cx, scx_check::Contacts::Refused).unwrap();
    let before = scx_volume(&o.body).unwrap();
    let after = scx_volume(&b).unwrap();
    let want = before - ONE_FACE_REMOVES;
    assert!(
        (after - want).abs() <= (1e-7 * want).max(1e-3),
        "removed {}, the one-face cone's {ONE_FACE_REMOVES}",
        before - after
    );
    // the cone's seam ends on the second round's rail, over the top on the generator
    // through V3: no vertex is left at V3 with the seam
    let r0 = 8.0 - 10.0 * scx_num::fmath::tan(5.0_f64.to_radians());
    let res = b.resolution().approx().mm();
    let seam_ends: Vec<Point3> = b
        .edges()
        .filter(|e| {
            let mut fins = e.fins();
            matches!((fins.next(), fins.next()), (Some(p), Some(q)) if p.face == q.face)
        })
        .flat_map(|e| e.ends().map(|v| b.vertex(v).unwrap().point()))
        .collect();
    assert!(
        seam_ends
            .iter()
            .any(|p| (p.x - 40.0).abs() <= res && p.y < 8.0 + r0 && p.z > 10.0 && p.z < 20.0),
        "{seam_ends:?}"
    );
}
