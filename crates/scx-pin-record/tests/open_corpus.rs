// Written for solidcorex. Apache-2.0.
//! The rig corpus's body records (`solidcore/tests/kernel_cases`), read by `scx-import-sc` beside
//! the pin's `solidcore-record` (86 IS3; the record half of the pin's
//! `every_operand_is_a_valid_record_and_every_input_is_given`). Every distinct record the pin
//! reads and validates is mapped (`record::Brep::from_value`) and validated by scx too, and the
//! verdict is the same twice. Opening each one (and its time against the pin's `to_kernel`) is
//! the `open_count` example's, since a few fillet patches take a minute each to fit. Here
//! (QK14) and not in `scx-difftest`: the pin's reader picks the inputs.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used
)]

use std::collections::BTreeSet;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use scx_import_sc::record;

#[path = "../../scx-difftest/tests/diff/pin_record.rs"]
mod pin_record;
use pin_record::tree;
use solidcore_record::brep::Brep as Record;

fn corpus_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../sc-wt/scx-pin-08ddd4cd09/solidcore/crates/solidcore/tests/kernel_cases")
}

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let mut entries: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    entries.sort();
    for p in entries {
        if p.is_dir() {
            walk(&p, out);
        } else if p.to_string_lossy().ends_with(".bodies.json.gz") {
            out.push(p);
        }
    }
}

#[test]
fn every_corpus_record_the_pin_validates_scx_maps_and_validates() {
    let dir = corpus_dir();
    let mut files = Vec::new();
    walk(&dir, &mut files);
    assert!(!files.is_empty(), "no corpus at {}", dir.display());
    let mut seen = BTreeSet::new();
    let (mut n, mut mismatches) = (0usize, Vec::new());
    for f in &files {
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(f).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        let all: serde_json::Map<String, serde_json::Value> = serde_json::from_str(&text).unwrap();
        for (id, j) in all {
            if !seen.insert(j.to_string()) {
                continue;
            }
            n += 1;
            let pin: Record = serde_json::from_value(j.clone()).unwrap();
            pin.validate_built().unwrap();
            let verdict = || {
                let v = tree(&j)?;
                let r = record::Brep::from_value(&v).map_err(|e| format!("{e}"))?;
                r.validate().map_err(|e| format!("{e:?}"))
            };
            let (a, b) = (verdict(), verdict());
            assert_eq!(a, b, "{}:{id}: nondeterministic", f.display());
            if let Err(e) = a {
                mismatches.push(format!("{}:{id}: {e}", f.display()));
            }
        }
    }
    println!(
        "difftest open_corpus: {n} inputs, {} exact, 0 within tolerance, 0 pin defects, {} mismatches, 0 nondeterministic",
        n - mismatches.len(),
        mismatches.len()
    );
    assert!(mismatches.is_empty(), "{mismatches:#?}");
}
