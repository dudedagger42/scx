// Written for solidcorex. Apache-2.0.
//! The oracle of the difftest's record tree (80 QK13): `scx-difftest`'s `pin_record::tree`
//! maps a body record's JSON to `scx_import_sc`'s value tree without the pin; the pin's own
//! writer (`solidcore_record::native::write_value`, then scx's decoder) must give the same
//! tree, or the same refusal, on every distinct record of the rig corpus
//! (`solidcore/tests/kernel_cases`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used
)]

use std::collections::BTreeSet;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use scx_import_sc::{Limits, MAGIC, Value, decode_value};

#[path = "../../scx-difftest/tests/diff/pin_record.rs"]
mod pin_record;

/// The tree the pin's writer and scx's decoder make of `j`.
fn via_pin(j: &serde_json::Value) -> Result<Value, String> {
    let mut bytes = MAGIC.to_vec();
    solidcore_record::native::write_value(j, &mut bytes)
        .map_err(|e| format!("pin write: {e:?}"))?;
    decode_value(&bytes, &Limits::FORMAT).map_err(|e| format!("decode: {e}"))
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
fn the_direct_tree_is_the_pins_on_every_corpus_record() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../sc-wt/scx-pin-08ddd4cd09/solidcore/crates/solidcore/tests/kernel_cases");
    let mut files = Vec::new();
    walk(&dir, &mut files);
    assert!(!files.is_empty(), "no corpus at {}", dir.display());
    let mut seen = BTreeSet::new();
    let (mut n, mut bad) = (0usize, Vec::new());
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
            let (ours, pins) = (pin_record::tree(&j), via_pin(&j));
            // a refusal is compared as a refusal: the two name it differently
            if ours.is_ok() != pins.is_ok() || ours.as_ref().ok() != pins.as_ref().ok() {
                bad.push(format!("{}:{id}", f.display()));
            }
        }
    }
    println!("tree: {n} distinct records, {} differ", bad.len());
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Numbers and structures the corpus does not hold, by hand: both sides agree on them.
#[test]
fn the_direct_tree_is_the_pins_on_the_edges() {
    use serde_json::json;
    let mut deep = json!(1);
    for _ in 0..60 {
        deep = json!([deep]);
    }
    for j in [
        json!(null),
        json!([
            true,
            false,
            0,
            1,
            -1,
            u64::MAX,
            i64::MIN,
            0.5,
            -0.0,
            1e12,
            2e12,
            -2e12
        ]),
        json!({"b": 1, "a": [1.5, "x", {"z": null}]}),
        json!({"": ""}),
        deep,
    ] {
        let (ours, pins) = (pin_record::tree(&j), via_pin(&j));
        assert_eq!(ours.is_ok(), pins.is_ok(), "{j}: {ours:?} / {pins:?}");
        assert_eq!(ours.as_ref().ok(), pins.as_ref().ok(), "{j}");
    }
}
