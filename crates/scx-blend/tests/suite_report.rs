// Written for solidcorex. Apache-2.0.
//! The blend suite's hand-over report (plan 5.2): one ignored test that runs every family's
//! table, as the family's own tests judge it against its `KNOWN`, and prints one row per
//! family in scx's README vocabulary, the invariants held, the axes grid's table and every
//! known entry grouped by the error's name and plan row, so the list reads as a work list.
//! A guard test, in tier 1, fails when a family file is not in [`FAMILIES`].
//!
//! Run it with `cargo test -p scx-blend --test all suite_report -- --ignored --nocapture`.
//! It runs the wide rows too, so it takes a while; the families run on up to six threads.
//!
//! The SHELL family (`crates/scx-offset/tests/reported_shell_after_blend.rs`) is in another
//! crate's test program, so its row is a placeholder for the assembly to fill in.
//!
//! Synthetic: this file holds no case of its own, only the families' tables, read through
//! each family file's `tallies()` and `cases()`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::suite::judge::{Case, CaseN, Class, Invariant, Tally};

/// The scx commit every family's `KNOWN` was measured at (`suite`'s module doc).
const SCX_AT: &str = "2b14edd0aa518ce52554b3fdd6845d3310245911";

/// A family file: its row in the report, its stem, its rows' ids and its tallies.
struct Family {
    /// The report's row label, its first word the family's letter.
    label: &'static str,
    /// The file's stem, which is its module in `all.rs`.
    stem: &'static str,
    /// The ids of the file's `cases()`.
    ids: fn() -> Vec<&'static str>,
    /// The file's tallies, as its tests judge them.
    tallies: fn() -> Vec<(&'static str, Tally)>,
}

/// A row of either form, by its id.
trait Row {
    fn id(&self) -> &'static str;
}

impl Row for Case {
    fn id(&self) -> &'static str {
        self.id
    }
}

impl Row for CaseN {
    fn id(&self) -> &'static str {
        self.id
    }
}

impl<T: Row> Row for &T {
    fn id(&self) -> &'static str {
        (*self).id()
    }
}

fn ids<T: Row>(rows: impl IntoIterator<Item = T>) -> Vec<&'static str> {
    rows.into_iter().map(|r| r.id()).collect()
}

/// A family whose rows are its `cases()`; the stem is the module's own name.
macro_rules! family {
    ($label:literal, $m:ident) => {
        Family {
            label: $label,
            stem: stringify!($m),
            ids: || ids(crate::$m::cases()),
            tallies: crate::$m::tallies,
        }
    };
}

/// Every family of the blend suite in this crate, in the plan's order.
const FAMILIES: &[Family] = &[
    family!("S split rows", split_rows),
    family!("E edges, seams, builds", split_edges_and_seams),
    family!("A axes grid", split_axes),
    family!("Z named sizes", named_size),
    family!("C corners: rounds", corner_rounds),
    family!("C corners: chamfers, apexes", corner_chamfers_and_apexes),
    family!("C corners: setback, mixed", corner_setbacks_and_mixed),
    family!("R roll-over", roll_over_splits),
    Family {
        label: "W wrong body",
        stem: "wrong_body",
        ids: || {
            let mut v = ids(crate::wrong_body::cases());
            v.extend(ids(crate::wrong_body::joined_cases()));
            v
        },
        tallies: crate::wrong_body::tallies,
    },
    family!("I F3 fit size", reported_fit_size),
    family!("I F2 earlier round", reported_earlier_round),
    family!("I F1 corners", reported_corners),
    family!("I F4 F5 rail, seam", reported_rail_and_seam),
    family!("I F6 creases", reported_creases),
    family!("I F14 invalid results", reported_invalid_results),
    family!("I F13 speed", reported_speed),
    family!("I F11 F12 chamfers", reported_chamfers),
    family!("I F7 free-form", reported_freeform),
    family!("I F8 F9 curved, law", reported_curved_and_law),
    family!("I F10 G2", reported_g2),
    family!("P pocket corners", pocket_corners),
];

/// Family files of the plan not on this branch yet: (row label, stem). The guard fails once
/// the file lands, until it moves into [`FAMILIES`].
const NOT_LANDED: &[(&str, &str)] = &[];

/// The family files in `tests/`: every file that uses the suite's helpers, but the helpers'
/// own tests and this report.
fn family_files() -> BTreeSet<String> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let mut out = BTreeSet::new();
    for e in std::fs::read_dir(&dir).unwrap() {
        let p = e.unwrap().path();
        let Some(stem) = p.file_stem().and_then(|s| s.to_str()) else {
            continue;
        };
        if p.extension().is_none_or(|x| x != "rs")
            || ["all", "suite_selftest", "suite_report"].contains(&stem)
        {
            continue;
        }
        let text = std::fs::read_to_string(&p).unwrap();
        if text.contains("use crate::suite") {
            out.insert(stem.to_string());
        }
    }
    out
}

/// What one family came to: its tallies, or the panic that stopped them, and its time.
struct Ran {
    tallies: Result<Vec<(&'static str, Tally)>, String>,
    secs: f64,
}

/// Runs every family on up to six threads, each family's tallies under `catch_unwind` (a
/// family whose own runner asserts it clean stops there, and the others still run).
#[allow(clippy::disallowed_types)] // a wall-clock time, printed and never asserted
fn run_all() -> Vec<Ran> {
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Option<Ran>>> = Mutex::new(FAMILIES.iter().map(|_| None).collect());
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(6));
    std::thread::scope(|s| {
        for _ in 0..workers {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::SeqCst);
                        let Some(f) = FAMILIES.get(i) else { break };
                        let t0 = std::time::Instant::now();
                        let tallies = catch_unwind(AssertUnwindSafe(f.tallies)).map_err(|e| {
                            e.downcast_ref::<String>()
                                .cloned()
                                .or_else(|| e.downcast_ref::<&str>().map(|s| (*s).to_string()))
                                .unwrap_or_else(|| "a panic with no message".to_string())
                        });
                        let secs = t0.elapsed().as_secs_f64();
                        eprintln!("suite report: {} done in {secs:.0} s", f.label);
                        out.lock().unwrap()[i] = Some(Ran { tallies, secs });
                    }
                })
                .unwrap();
        }
    });
    out.into_inner()
        .unwrap()
        .into_iter()
        .map(|r| r.unwrap())
        .collect()
}

/// The report's columns after the label: the classes, in plan 5.2's words.
const COLUMNS: [(&str, Class); 11] = [
    ("right", Class::Right),
    ("refused-right", Class::RefusedRight),
    ("refused(no size)", Class::RefusedNoSize),
    ("refused(wrong size)", Class::RefusedWrongSize),
    ("unsupported", Class::Unsupported),
    ("refused-buildable", Class::RefusedBuildable),
    ("differs", Class::Differs),
    ("WRONG", Class::Wrong),
    ("defect", Class::Defect),
    ("exhausted", Class::Exhausted),
    ("not-judged", Class::NotJudged),
];

/// One row of the table: the label, the cases judged, each class's count and a status.
fn table_row(label: &str, by_class: &BTreeMap<Class, usize>, status: &str) -> String {
    let mut s = format!("{label:<29} {:>5}", by_class.values().sum::<usize>());
    for (head, c) in COLUMNS {
        let n = by_class.get(&c).copied().unwrap_or(0);
        let _ = write!(s, "  {n:>w$}", w = head.len());
    }
    let _ = write!(s, "  {status}");
    s
}

/// The error's name and plan row a `KNOWN` cause gives after its class tag:
/// `"unsupported: blend_unrolled (BL16): ..."` is `blend_unrolled (BL16)`. A cause that names
/// no error (`"defect: built, but ..."`) is grouped by its class.
fn error_of(cause: &str) -> String {
    let (tag, rest) = cause.split_once(": ").unwrap_or((cause, ""));
    let name: String = rest
        .chars()
        .take_while(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || *c == '_')
        .collect();
    if !name.contains('_') {
        return format!("({tag}, no error named)");
    }
    let row = rest[name.len()..]
        .strip_prefix(" (")
        .and_then(|r| r.split_once(')'))
        .map(|(r, _)| r)
        .filter(|r| r.len() <= 24 && !r.contains(':'));
    match row {
        Some(r) => format!("{name} ({r})"),
        None => name,
    }
}

#[test]
#[ignore = "the whole suite, wide rows included: run by hand for the hand-over report"]
#[allow(clippy::disallowed_types)] // a wall-clock time, printed and never asserted
fn suite_report() {
    let t0 = std::time::Instant::now();
    let ran = run_all();
    let mut out = String::new();

    // each family's own reports first, as its tests print them
    for (f, r) in FAMILIES.iter().zip(&ran) {
        match &r.tallies {
            Ok(ts) => {
                for (name, t) in ts {
                    let _ = writeln!(out, "{}", t.report(name));
                }
            }
            Err(e) => {
                let _ = writeln!(out, "{}: PANICKED: {e}", f.label);
            }
        }
    }

    let _ = writeln!(out, "\nblend suite at scx {SCX_AT}");
    let mut head = format!("{:<29} {:>5}", "family", "cases");
    for (h, _) in COLUMNS {
        let _ = write!(head, "  {h}");
    }
    let _ = writeln!(out, "{head}  status");
    let mut total: BTreeMap<Class, usize> = BTreeMap::new();
    let mut inv: BTreeMap<Invariant, (usize, usize)> = BTreeMap::new();
    let mut groups: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut red = Vec::new();
    for (f, r) in FAMILIES.iter().zip(&ran) {
        let Ok(ts) = &r.tallies else {
            red.push(f.label);
            let _ = writeln!(out, "{:<29} panicked (its own test fails)", f.label);
            continue;
        };
        let mut by_class: BTreeMap<Class, usize> = BTreeMap::new();
        let letter = f.label.split(' ').next().unwrap_or("?");
        for (_, t) in ts {
            for (c, n) in &t.by_class {
                *by_class.entry(*c).or_default() += n;
            }
            for (i, (h, c)) in &t.invariants {
                let e = inv.entry(*i).or_default();
                e.0 += h;
                e.1 += c;
            }
            for (label, _) in &t.sweep.known {
                let cause = t
                    .known
                    .iter()
                    .find(|k| k.covers(label))
                    .map_or("", |k| k.cause);
                groups
                    .entry(error_of(cause))
                    .or_default()
                    .push(format!("{letter}/{label}"));
            }
        }
        for (c, n) in &by_class {
            *total.entry(*c).or_default() += n;
        }
        let clean = ts.iter().all(|(_, t)| t.clean());
        if !clean {
            red.push(f.label);
        }
        let status = format!("{} ({:.0} s)", if clean { "ok" } else { "RED" }, r.secs);
        let _ = writeln!(out, "{}", table_row(f.label, &by_class, &status));
    }
    for (label, stem) in NOT_LANDED {
        let _ = writeln!(out, "{label:<29}   (tests/{stem}.rs: not on this branch)");
    }
    let _ = writeln!(
        out,
        "{:<29}   (crates/scx-offset/tests/reported_shell_after_blend.rs: run in scx-offset, pasted in at assembly)",
        "I SHELL"
    );
    let _ = writeln!(
        out,
        "{}",
        table_row(
            "total",
            &total,
            &format!("({:.0} s)", t0.elapsed().as_secs_f64())
        )
    );
    let pass =
        total.get(&Class::Right).unwrap_or(&0) + total.get(&Class::RefusedRight).unwrap_or(&0);
    let known: usize = groups.values().map(Vec::len).sum();
    let _ = writeln!(
        out,
        "pass {pass}, known-failing {known}, families red {}",
        red.len()
    );
    let mut line = String::from("invariants (held / checked):");
    for i in Invariant::ALL {
        let (h, c) = inv.get(&i).copied().unwrap_or((0, 0));
        let _ = write!(line, "  {} {h}/{c}", i.name());
    }
    let _ = writeln!(out, "{line}");

    // the axes grid's table, over family A's tally
    let axes = FAMILIES
        .iter()
        .zip(&ran)
        .find(|(f, _)| f.stem == "split_axes");
    if let Some((
        f,
        Ran {
            tallies: Ok(ts), ..
        },
    )) = axes
    {
        let cells = (f.ids)();
        for (_, t) in ts {
            let _ = writeln!(out, "axes:\n{}", crate::split_axes::axes_table(t, &cells));
        }
    }

    // the known entries as a work list, the largest group first
    let mut by_size: Vec<(&String, &Vec<String>)> = groups.iter().collect();
    by_size.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then(a.0.cmp(b.0)));
    let _ = writeln!(out, "\nknown entries by error and plan row ({known}):");
    for (g, cases) in by_size {
        let _ = writeln!(out, "{g}: {} cases: {}", cases.len(), cases.join(", "));
    }
    println!("{out}");
    assert!(red.is_empty(), "families not clean: {red:?}");
}

/// Every family file of `tests/` is in [`FAMILIES`] (or [`NOT_LANDED`] while it is not on the
/// branch), each listed file is there and gives `cases()`, and each family's rows are many
/// and their ids distinct.
#[test]
fn every_family_file_s_cases_are_in_the_report() {
    let on_disk = family_files();
    let listed: BTreeSet<String> = FAMILIES.iter().map(|f| f.stem.to_string()).collect();
    let missing: Vec<&String> = on_disk.difference(&listed).collect();
    assert!(
        missing.is_empty(),
        "family files the report does not run: {missing:?}"
    );
    let gone: Vec<&String> = listed.difference(&on_disk).collect();
    assert!(gone.is_empty(), "families with no file: {gone:?}");
    assert_eq!(listed.len(), FAMILIES.len(), "a family is listed twice");
    for (_, stem) in NOT_LANDED {
        assert!(
            !on_disk.contains(*stem),
            "{stem}.rs has landed: move it into FAMILIES"
        );
    }
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    for f in FAMILIES {
        let text = std::fs::read_to_string(dir.join(format!("{}.rs", f.stem))).unwrap();
        assert!(
            text.contains("pub(crate) fn cases()") && text.contains("pub(crate) fn tallies()"),
            "{}: no cases() or tallies()",
            f.stem
        );
        let rows = (f.ids)();
        assert!(!rows.is_empty(), "{}: cases() is empty", f.stem);
        let mut seen = BTreeSet::new();
        for id in &rows {
            assert!(seen.insert(*id), "{}: {id} is in cases() twice", f.stem);
        }
    }
}

#[test]
fn a_cause_is_grouped_by_its_error_and_plan_row() {
    assert_eq!(
        error_of("unsupported: blend_unrolled (BL16): the overflow is not built"),
        "blend_unrolled (BL16)"
    );
    assert_eq!(
        error_of("refused, no size: blend_overflow"),
        "blend_overflow"
    );
    assert_eq!(
        error_of("unsupported: plan_trace: along the edge"),
        "plan_trace"
    );
    assert_eq!(
        error_of("defect: built, but the volume does not measure"),
        "(defect, no error named)"
    );
    assert_eq!(
        error_of("unsupported: blend_rails_cross (research 80, BL35j): the run"),
        "blend_rails_cross (research 80, BL35j)"
    );
}
