// Written for solidcorex. Apache-2.0.
//! One-off converter (record-small slice 4, PT302): the SMLib `.smb` bodies the replays need,
//! read by the pinned solidcore and written once as the pin's B-rep record, which
//! `scx-import-sc` opens. The format is not kernel work in scx (Brett 12-04); this runs only at
//! the pin, to make `crates/scx-difftest/tests/data/defeature-inputs/*.json.gz` (the defeature
//! replay's four) and `crates/scx-difftest/tests/data/boolean-inputs/*.json.gz` (the binary
//! bodies of the pin's own Boolean tests, read from its `crates/solidcore/tests/data`).
//!
//! Run: `cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example smb_to_record -- <TestFiles/pt_TestFiles dir>`,
//! or `-- --boolean` for the Boolean test bodies.
//! Each output is gzip of `{"b0": <record>, "faces": [..]}`: `faces[i]` is the record face of the
//! pin's `i`th face (`topology::brep::p1::faces` order, which the pin's tests index by).

// A one-off converter run by hand at the pin: a missing input or a failed read ends it.
#![allow(clippy::expect_used)]

use std::io::Write as _;
use std::path::{Path, PathBuf};

use solidcore::Brep;
use solidcore::geom::attribute::AttributeStore;
use solidcore::kernel::Kernel;
use solidcore::topology::api_files::read_brep_from_file;
use solidcore::topology::brep::p1 as bp1;
use solidcore::topology::brep::p7::read_from_file;
use solidcore::topology::brep::p10::TopologyEnv;
use solidcore::topology::database_io::FileType;
use solidcore::topology::topology::NotifyRecords;

/// The files the pin's `issue_3218_defeature_limits.rs` and `issue_3093_extrusion_defeature.rs`
/// read, and the name each is written under.
const FILES: [(&str, &str); 4] = [
    ("box_with_large_fillet", "box_with_large_fillet.smb"),
    ("fillet1019", "Fillet/fillet1019.smb"),
    ("cyl_on_box_w_fillet", "Fillet/cyl_on_box_w_fillet.smb"),
    ("defeature_extrusion", "Defeature/extrusion.smb"),
];

/// The binary bodies the pin's Boolean tests read (under its `solidcore/crates`), and the name
/// each is written under: #18166's G2 round and the body it was carried on
/// (`issue_18166_g2_round_cut_by_carried_body.rs`), and #18166's curved strip join
/// (`wr_614_coincident_strip_crossing.rs` `curved_strip_join_union_is_one_valid_solid`).
const BOOLEAN_FILES: [(&str, &str); 4] = [
    (
        "g2_round_rounded",
        "solidcore/tests/data/issue_18166_g2_round_rounded.smb",
    ),
    (
        "g2_round_carried",
        "solidcore/tests/data/issue_18166_g2_round_carried.smb",
    ),
    (
        "curved_strip_join_body",
        "solidcore-kernel/tests/data/curved_strip_join_body.smb",
    ),
    (
        "curved_strip_join_kept",
        "solidcore-kernel/tests/data/curved_strip_join_kept.smb",
    ),
];

/// Writes `b`'s record and its face order to `<out>/<name>.json.gz`.
#[expect(
    clippy::expect_used,
    reason = "a one-off converter: any failure stops it"
)]
fn write(k: &mut Kernel, b: &mut Brep, out: &Path, name: &str) {
    b.use_arena_naming().expect("arena naming");
    let kernel_faces = bp1::faces(b, None).expect("faces");
    let (record, order) = solidcore_convert::brep::to_record(k, b).expect("record");
    let faces: Vec<usize> = kernel_faces
        .iter()
        .map(|f| {
            order
                .faces
                .iter()
                .position(|g| g == f)
                .expect("face in record")
        })
        .collect();
    let json = serde_json::json!({ "b0": record, "faces": faces });
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
    gz.write_all(json.to_string().as_bytes()).expect("gzip");
    let path = out.join(format!("{name}.json.gz"));
    std::fs::write(&path, gz.finish().expect("gzip")).expect("write");
    println!("{name}: {} faces -> {}", faces.len(), path.display());
}

/// The pin's Boolean test bodies, read as its tests read them (`read_brep_from_file`, binary).
#[expect(
    clippy::expect_used,
    reason = "a one-off converter: any failure stops it"
)]
fn boolean_inputs() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir = root.join("../../../sc-wt/scx-pin-08ddd4cd09/solidcore/crates");
    let out = root.join("../scx-difftest/tests/data/boolean-inputs");
    std::fs::create_dir_all(&out).expect("output directory");
    for (name, file) in BOOLEAN_FILES {
        let bytes = std::fs::read(dir.join(file)).expect("the .smb file");
        let mut k = Kernel::default();
        let mut records = NotifyRecords::new();
        let mut attributes = AttributeStore::default();
        let key = solidcore::topology::loopuse::notify_ref;
        let mut env = TopologyEnv {
            all_attributes: &[],
            attributes: &mut attributes,
            key_of: &key,
            records: &mut records,
            next_key: 1 << 50,
        };
        let mut b = read_brep_from_file(&mut k, Some(bytes), false, false, &mut env).expect("read");
        b.refresh_cached_topology();
        write(&mut k, &mut b, &out, name);
    }
}

#[expect(
    clippy::expect_used,
    reason = "a one-off converter: any failure stops it"
)]
fn main() {
    let arg = std::env::args()
        .nth(1)
        .expect("the pt_TestFiles directory, or --boolean");
    if arg == "--boolean" {
        boolean_inputs();
        return;
    }
    let dir = PathBuf::from(arg);
    let out =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../scx-difftest/tests/data/defeature-inputs");
    std::fs::create_dir_all(&out).expect("output directory");
    for (name, file) in FILES {
        let bytes = std::fs::read(dir.join(file)).expect("the .smb file");
        let mut k = Kernel::default();
        let mut b = Brep::new_with_infinite_region().expect("brep");
        let mut records = NotifyRecords::new();
        let mut attributes = AttributeStore::default();
        let key = solidcore::topology::loopuse::notify_ref;
        let mut env = TopologyEnv {
            all_attributes: &[],
            attributes: &mut attributes,
            key_of: &key,
            records: &mut records,
            next_key: 1 << 50,
        };
        read_from_file(&mut k, &mut b, bytes, FileType::Ascii, false, &mut env).expect("read");
        write(&mut k, &mut b, &out, name);
    }
}
