// Written for solidcorex. Apache-2.0.
//! IS3: every body record of the rig corpus (`solidcore/tests/kernel_cases`) opened by
//! `scx-import-sc`, beside the pin's `to_kernel` on the same record (86 §7, IS3).
//!
//! Each distinct record is read from the corpus's JSON into the value tree a body file holds,
//! mapped ([`record::Brep::from_value`]) and opened exactly; one that is refused is opened
//! again with a heal. Outcomes are counted by cause; the time of each side is summed over the
//! records both open exactly (the pin's `to_kernel` trusted, which runs no healer).
//!
//! Run: `cargo run --release --manifest-path crates/scx-pin-record/Cargo.toml --example open_count [name part] [--records]`.
//! Deterministic counts. `--records` also prints one line per record: its name, outcome, open
//! time, work charged and the opened body's content hash, for comparing two builds.

// A timing example: the clock is what it reads.
#![allow(clippy::disallowed_types, clippy::disallowed_methods)]

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_import_sc::build::BuildCause;
use scx_import_sc::{OpenCause, OpenError, Opened, Trust, open, record};
use scx_num::budget::Stop;
use solidcore::kernel::{Kernel, KernelOptions, UpstreamFixes};
use solidcore_convert::brep::to_kernel;
use solidcore_record::brep::Brep as Record;

fn pin() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../sc-wt/scx-pin-08ddd4cd09/solidcore")
}

fn kernel() -> Kernel {
    let mut k = Kernel::new(&KernelOptions::default());
    k.fixes = UpstreamFixes::all();
    k
}

#[path = "../../scx-difftest/tests/diff/pin_record.rs"]
mod pin_record;
use pin_record::tree;

fn corpus() -> Vec<(String, serde_json::Value)> {
    let dir = pin().join("crates/solidcore/tests/kernel_cases");
    let mut files = Vec::new();
    walk(&dir, &mut files);
    files.sort();
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for f in files {
        let Ok(file) = std::fs::File::open(&f) else {
            continue;
        };
        let mut gz = String::new();
        if flate2::read::GzDecoder::new(file)
            .read_to_string(&mut gz)
            .is_err()
        {
            continue;
        }
        let Ok(serde_json::Value::Object(records)) = serde_json::from_str(&gz) else {
            continue;
        };
        for (id, r) in records {
            if seen.insert(r.to_string()) {
                let rel = f.strip_prefix(&dir).unwrap_or(&f).display().to_string();
                out.push((format!("{rel}:{id}"), r));
            }
        }
    }
    out
}

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out);
        } else if p.to_string_lossy().ends_with(".bodies.json.gz") {
            out.push(p);
        }
    }
}

/// The outcome's key: opened, or the refusal's name and a short detail.
fn key(r: &Result<Opened, OpenError>) -> String {
    match r {
        Ok(o) if o.stitched.is_some() => "opened, stitched".to_owned(),
        Ok(o) if !o.report.raised.is_empty() => "opened, raised".to_owned(),
        Ok(_) => "opened".to_owned(),
        Err(e) => {
            let detail = match &e.cause {
                OpenCause::Build(BuildCause::Pcurve(p)) => format!("{p:?}"),
                OpenCause::Finish(c) => format!("{c:?}"),
                OpenCause::Stitch(c) => format!("{c:?}"),
                _ => String::new(),
            };
            let short: String = detail
                .split([' ', '{', '('])
                .next()
                .unwrap_or_default()
                .to_owned();
            format!("{}: {short}", e.name())
        }
    }
}

fn main() {
    // An argument keeps only the records whose name holds it; `--records` prints each record.
    let args: Vec<String> = std::env::args().skip(1).collect();
    let lines = args.iter().any(|a| a == "--records");
    let only = args.into_iter().find(|a| a != "--records");
    let mut records = corpus();
    if let Some(only) = &only {
        records.retain(|(name, _)| name.contains(only.as_str()));
    }
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut outcomes: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let (mut t_scx, mut t_pin, mut both) = (Duration::ZERO, Duration::ZERO, 0usize);
    let (mut work, mut raised) = (0u64, 0usize);
    for (name, j) in &records {
        let v = match tree(j) {
            Ok(v) => v,
            Err(e) => {
                outcomes.entry(e).or_default().push(name.clone());
                continue;
            }
        };
        let rec = match record::Brep::from_value(&v) {
            Ok(r) => r,
            Err(e) => {
                outcomes
                    .entry(format!("record: {e}"))
                    .or_default()
                    .push(name.clone());
                continue;
            }
        };
        let t0 = Instant::now();
        let exact = {
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            open(&rec, Trust::Exact, &mut cx)
        };
        let dt = t0.elapsed();
        if dt > Duration::from_secs(2) {
            eprintln!("slow {dt:?} {name}");
        }
        if lines {
            let (w, h) = exact
                .as_ref()
                .map_or((0, 0), |o| (o.report.work, o.body.content_hash()));
            println!(
                "record {name} {} {:.3}ms work {w} hash {h:016x}",
                key(&exact).replace(' ', "_"),
                dt.as_secs_f64() * 1e3
            );
        }
        let k = if let Ok(o) = &exact {
            work += o.report.work;
            let pin_rec: Option<Record> = serde_json::from_value(j.clone()).ok();
            if let Some(pr) = pin_rec {
                let mut k = kernel();
                let t1 = Instant::now();
                if to_kernel(&mut k, &pr, true).is_ok() {
                    t_pin += t1.elapsed();
                    t_scx += dt;
                    both += 1;
                }
            }
            format!("exact {}", key(&exact))
        } else {
            let healed = {
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                open(&rec, Trust::Heal, &mut cx)
            };
            if let Ok(o) = &healed {
                raised += o.report.raised.len();
            }
            if lines {
                let h = healed.as_ref().map_or(0, |o| o.body.content_hash());
                println!(
                    "record {name} heal {} hash {h:016x}",
                    key(&healed).replace(' ', "_")
                );
            }
            format!("exact {} | heal {}", key(&exact), key(&healed))
        };
        outcomes.entry(k).or_default().push(name.clone());
    }
    println!("== {} distinct records ==", records.len());
    for (k, v) in &outcomes {
        println!(
            "{:5}  {k}   e.g. {}",
            v.len(),
            v.iter().take(2).cloned().collect::<Vec<_>>().join(", ")
        );
    }
    println!(
        "opened exactly by both: {both}; scx open {t_scx:?}, pin to_kernel {t_pin:?}; scx work {work}; heal raises {raised}"
    );
}
