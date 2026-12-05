// Written for solidcorex. Apache-2.0.
//! `cargo xtask sync-pin-cases [--check]`: copies the input files the difftest and the
//! recorder read from the pinned solidcore into `crates/scx-difftest/tests/data/pin-cases/`
//! (the one directory both read, through `tests/diff/pin_cases.rs`), so a clone of this
//! repository needs no solidcore checkout to run its tests.
//!
//! What is copied is exactly what the tests read, at the paths they mirror:
//! - `kernel_cases/`: the pin's `crates/solidcore/tests/kernel_cases`, only the case files
//!   (`<area>/**/<case>.json`) that hold a `boolean`, `union_all` (`t_booleans`) or, directly
//!   in `fillets/`, a blend call (`t_fillets`), and the `.bodies.json.gz` each names. No
//!   renders, no manifest, no READMEs.
//! - `step-fixtures/`: the pin's STEP fixtures `t_p21` reads (the Discord-origin ones left out).
//! - `ops-data/`: the two `.smb` bodies of the pin's `solidcore-ops/tests/data` the recorder's
//!   `t_slice7` call reads.
//!
//! The copy replaces those three directories and leaves `NOTICE` alone. On a pin move, check
//! the new pin out at `../sc-wt/scx-pin`, run this, update `PIN` here, in `scx-difftest`'s
//! `build.rs` and in `NOTICE`, and re-record. `--check` compares without writing.

use std::fs;
use std::path::{Path, PathBuf};

use crate::json;

/// The data directory, below the workspace root.
const TARGET: &str = "crates/scx-difftest/tests/data/pin-cases";
/// The pin's kernel cases, below the pin checkout.
const CASES: &str = "solidcore/crates/solidcore/tests/kernel_cases";
const STEP_FIXTURES: &str = "solidcore/crates/solidcore-step/tests/fixtures";
const STEP_EXTRA: [&str; 2] = [
    "solidcore/crates/solidcore-step-export/src/tetra_disk.stp",
    "solidcore/crates/solidcore-ops/tests/data/assembly_extract.stp",
];
const OPS_DATA: &str = "solidcore/crates/solidcore-ops/tests/data";
const OPS_FILES: [&str; 4] = [
    "issue_20408_hoop.smb",
    "issue_20408_back.smb",
    "issue_17118_wedge_cut_over_groove_rounds.bodies.json.gz",
    "atomic_seed2_b27.bodies.json.gz",
];
/// The calls `t_booleans` replays.
const BOOLEAN_OPS: [&str; 2] = ["boolean", "union_all"];
/// The calls `t_fillets` replays.
const BLEND_OPS: [&str; 5] = [
    "blend_dropping",
    "chamfer_sides",
    "blend_setback",
    "blend_setback_open",
    "fillet_variable",
];

/// One file to copy: where it is at the pin, and its path below the target.
struct Item {
    from: PathBuf,
    to: PathBuf,
}

fn walk(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let rd = fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for e in rd {
        let p = e.map_err(|e| e.to_string())?.path();
        if p.is_dir() {
            walk(&p, out)?;
        } else {
            out.push(p);
        }
    }
    Ok(())
}

fn plan(pin: &Path) -> Result<Vec<Item>, String> {
    let cases = pin.join(CASES);
    let mut files = Vec::new();
    walk(&cases, &mut files)?;
    files.sort();
    let mut items = Vec::new();
    for f in files {
        let rel = f
            .strip_prefix(&cases)
            .map_err(|e| e.to_string())?
            .to_path_buf();
        let name = f.file_name().and_then(|n| n.to_str()).unwrap_or("");
        let in_area = rel.components().count() > 1;
        if !in_area
            || Path::new(name).extension().is_none_or(|e| e != "json")
            || name.ends_with(".bodies.json")
        {
            continue;
        }
        let text = fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        let case = json::parse(&text).map_err(|e| format!("{}: {e}", f.display()))?;
        let ops: Vec<&str> = match case.get("calls") {
            Some(json::Value::Arr(steps)) => steps
                .iter()
                .filter_map(|s| match s.get("op") {
                    Some(json::Value::Str(o)) => Some(o.as_str()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        };
        let fillets_top = rel.components().count() == 2 && rel.starts_with("fillets");
        let used = ops.iter().any(|o| BOOLEAN_OPS.contains(o))
            || (fillets_top && ops.iter().any(|o| BLEND_OPS.contains(o)));
        if !used {
            continue;
        }
        let to = Path::new("kernel_cases");
        items.push(Item {
            from: f.clone(),
            to: to.join(&rel),
        });
        if let Some(json::Value::Str(r)) = case.get("records") {
            let g = f.with_file_name(r);
            let grel = rel.with_file_name(r);
            if !items.iter().any(|i| i.from == g) {
                items.push(Item {
                    from: g,
                    to: to.join(grel),
                });
            }
        }
    }
    let fx = pin.join(STEP_FIXTURES);
    let mut names: Vec<PathBuf> = fs::read_dir(&fx)
        .map_err(|e| format!("{}: {e}", fx.display()))?
        .map(|e| e.map(|e| e.path()).map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    names.sort();
    for p in names {
        let n = p
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("")
            .to_string();
        let step = p
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| matches!(e, "stp" | "step" | "STP" | "STEP"));
        if step && !n.starts_with("discord-") {
            items.push(Item {
                from: p,
                to: Path::new("step-fixtures").join(n),
            });
        }
    }
    for x in STEP_EXTRA {
        let from = pin.join(x);
        let n = from.file_name().map_or_else(PathBuf::new, PathBuf::from);
        items.push(Item {
            from,
            to: Path::new("step-fixtures").join(n),
        });
    }
    for n in OPS_FILES {
        items.push(Item {
            from: pin.join(OPS_DATA).join(n),
            to: Path::new("ops-data").join(n),
        });
    }
    Ok(items)
}

pub fn run(root: &Path, pin: &Path, args: &[String]) -> Result<String, String> {
    let check = match args {
        [] => false,
        [a] if a == "--check" => true,
        _ => return Err("usage: cargo xtask sync-pin-cases [--check]".to_string()),
    };
    let items = plan(pin)?;
    let target = root.join(TARGET);
    let mut bytes = 0u64;
    if check {
        let mut want: Vec<PathBuf> = Vec::new();
        for i in &items {
            let have =
                fs::read(target.join(&i.to)).map_err(|_| format!("missing {}", i.to.display()))?;
            if have != fs::read(&i.from).map_err(|e| e.to_string())? {
                return Err(format!("{} differs from the pin", i.to.display()));
            }
            want.push(target.join(&i.to));
        }
        for d in ["kernel_cases", "step-fixtures", "ops-data"] {
            let mut have = Vec::new();
            if target.join(d).is_dir() {
                walk(&target.join(d), &mut have)?;
            }
            if let Some(x) = have.iter().find(|h| !want.contains(h)) {
                return Err(format!("{} is not in the pin's used set", x.display()));
            }
        }
        return Ok(format!(
            "sync-pin-cases: {} files match the pin",
            items.len()
        ));
    }
    for d in ["kernel_cases", "step-fixtures", "ops-data"] {
        let p = target.join(d);
        if p.is_dir() {
            fs::remove_dir_all(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        }
    }
    for i in &items {
        let to = target.join(&i.to);
        if let Some(dir) = to.parent() {
            fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        }
        bytes += fs::copy(&i.from, &to).map_err(|e| format!("{}: {e}", i.from.display()))?;
    }
    Ok(format!(
        "sync-pin-cases: {} files, {bytes} bytes, into {TARGET}",
        items.len()
    ))
}
