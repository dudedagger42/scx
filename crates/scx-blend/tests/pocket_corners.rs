// Written for solidcorex. Apache-2.0.
//! Family P of the blend suite: the inside corners of a chamfered pocket. A rectangular pocket
//! `20 × 8 × 10` is cut in the top face of the block `40 × 30 × 15`, its four upright inside
//! corners rounded and its rim chamfered, in one call. The pocket is symmetric about the planes
//! `x = 20` and `y = 15`, so the four corners are mirror images of each other: whatever the
//! blend gives, it must give the same at each, and a body whose corners differ is wrong even if
//! it is closed. Two checks hold every row, whatever scx builds:
//!
//! - the body passes the checker, and its volume lies on a closed form or between two
//!   ([`Expect`], the suite's own judging);
//! - the four quadrants of the body about the pocket's centre have one volume
//!   ([`quadrants_are_equal`]): equal removed or added volume at each corner, and so equal
//!   fillet faces, with no number taken from a kernel's output.
//!
//! - Rounds alone (r 0.5, 1.5, 3.5): the pocket's corners gain `4 (1 − π/4) r² · 10`.
//! - Chamfers alone (c 1, 2): the rim ring of mitred corners, `∫₀ᶜ (56 t + 4 t²) dt =
//!   28 c² + 4 c³ / 3`.
//! - Both in one call: the corners round (adding the same `4 (1 − π/4) r² · 10`) and the rim
//!   chamfers. Bounds: the body is no smaller than the pocket chamfered alone (rounds only add
//!   material) and no larger than the pocket with rounded corners whose rim is then chamfered,
//!   whose closed form is the rounded outline's ring `P c² / 2 + π c³ / 3`, `P = 56 − 8 r + 2 π r`.
//!   Round-then-chamfer and chamfer-then-round give different bodies at a corner (the second
//!   keeps the chamfer's mitre across the round), so only the bounds are the truth of both.
//!
//! **Origin.** Synthetic, from a SolidCraft report (a chamfered pocket whose symmetric corner
//! fillets came out different); written fresh for scx from the geometry alone: no reporter
//! file, name or measurement is in any case, and no expectation comes from a kernel's output.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::BlendOptions;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_testkit::relations::Known;

use crate::suite::bodies::{block_at, combine};
use crate::suite::judge::{CaseN, Class, Expect, Tally, table_n};
use crate::suite::run::{Kind, Outcome, asks, run, vol};

// ------------------------------------------------------------------------- closed forms

/// The block less the pocket.
fn pocket_volume() -> f64 {
    40.0 * 30.0 * 15.0 - 20.0 * 8.0 * 10.0
}

/// The four corner rounds at `r` over the pocket's 10 depth: `4 (1 − π/4) r² · 10`.
fn rounds(r: f64) -> f64 {
    4.0 * (1.0 - PI / 4.0) * r * r * 10.0
}

/// The rim chamfered at `c` with mitred corners: `28 c² + 4 c³ / 3`.
fn chamfer(c: f64) -> f64 {
    28.0 * c * c + 4.0 * c * c * c / 3.0
}

/// The rim of the rounded outline chamfered at `c`: `P c² / 2 + π c³ / 3`.
fn ring(c: f64, r: f64) -> f64 {
    (56.0 - 8.0 * r + 2.0 * PI * r) * c * c / 2.0 + PI * c * c * c / 3.0
}

macro_rules! forms {
    ($round:ident, $lo:ident, $hi:ident, $c:expr, $r:expr) => {
        #[allow(dead_code)]
        fn $round() -> f64 {
            pocket_volume() + rounds($r)
        }
        fn $lo() -> f64 {
            pocket_volume() - chamfer($c)
        }
        fn $hi() -> f64 {
            pocket_volume() + rounds($r) - ring($c, $r)
        }
    };
}

forms!(round_05, lo_1_05, hi_1_05, 1.0, 0.5);
forms!(round_15, lo_1_15, hi_1_15, 1.0, 1.5);
forms!(round_35, lo_1_35, hi_1_35, 1.0, 3.5);
forms!(round_15b, lo_2_15, hi_2_15, 2.0, 1.5);

/// The pocket's rim chamfered at 1 alone.
fn chamfer_1() -> f64 {
    pocket_volume() - chamfer(1.0)
}

/// The pocket's rim chamfered at 2 alone.
fn chamfer_2() -> f64 {
    pocket_volume() - chamfer(2.0)
}

// ------------------------------------------------------------------------------ the body

/// The block `[0, 40] × [0, 30] × [0, 15]` with the pocket `[10, 30] × [11, 19] × [5, 15]` cut
/// from its top.
fn pocket() -> Result<Brep, String> {
    let block = block_at([0.0, 0.0, 0.0], [40.0, 30.0, 15.0])?;
    let tool = block_at([10.0, 11.0, 5.0], [20.0, 8.0, 12.0])?;
    combine(&block, &tool, BooleanOp::Subtract)
}

/// The four upright inside corners of the pocket.
const CORNERS: &[[f64; 3]] = &[
    [10.0, 11.0, 10.0],
    [30.0, 11.0, 10.0],
    [10.0, 19.0, 10.0],
    [30.0, 19.0, 10.0],
];
/// The four top edges of the pocket's rim.
const RIM: &[[f64; 3]] = &[
    [20.0, 11.0, 15.0],
    [20.0, 19.0, 15.0],
    [10.0, 15.0, 15.0],
    [30.0, 15.0, 15.0],
];

const fn row(
    id: &'static str,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    expect: Expect,
) -> CaseN {
    CaseN {
        id,
        body: pocket,
        alters: &[],
        asks,
        opts: BlendOptions::default,
        expect,
        full: true,
    }
}

const fn volume(mm3: fn() -> f64) -> Expect {
    Expect::Volume { mm3, faces: 15 }
}

const fn between(lo: fn() -> f64, hi: fn() -> f64) -> Expect {
    Expect::Bounds { lo, hi }
}

/// The rows: rounds alone, chamfers alone, and both in one call.
const CASES: &[CaseN] = &[
    row(
        "pocket-round-r0.5",
        &[(CORNERS, Kind::Round, 0.5)],
        volume(round_05),
    ),
    row(
        "pocket-round-r1.5",
        &[(CORNERS, Kind::Round, 1.5)],
        volume(round_15),
    ),
    row(
        "pocket-round-r3.5",
        &[(CORNERS, Kind::Round, 3.5)],
        volume(round_35),
    ),
    row(
        "pocket-chamfer-c1",
        &[(RIM, Kind::Chamfer, 1.0)],
        volume(chamfer_1),
    ),
    row(
        "pocket-chamfer-c2",
        &[(RIM, Kind::Chamfer, 2.0)],
        volume(chamfer_2),
    ),
    row(
        "pocket-chamfer1-round0.5",
        &[(RIM, Kind::Chamfer, 1.0), (CORNERS, Kind::Round, 0.5)],
        between(lo_1_05, hi_1_05),
    ),
    row(
        "pocket-chamfer1-round1.5",
        &[(RIM, Kind::Chamfer, 1.0), (CORNERS, Kind::Round, 1.5)],
        between(lo_1_15, hi_1_15),
    ),
    row(
        "pocket-chamfer1-round3.5",
        &[(RIM, Kind::Chamfer, 1.0), (CORNERS, Kind::Round, 3.5)],
        between(lo_1_35, hi_1_35),
    ),
    row(
        "pocket-chamfer2-round1.5",
        &[(RIM, Kind::Chamfer, 2.0), (CORNERS, Kind::Round, 1.5)],
        between(lo_2_15, hi_2_15),
    ),
];

/// Cases that do not meet their expectation at the scx commit in `suite`'s module doc.
const KNOWN: &[Known] = &[];

// ------------------------------------------------------------------------------ the checks

fn rows_tally(name: &str) -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(CASES, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert!(
        !tally.by_class.contains_key(&Class::Wrong),
        "a wrong body in {name}: {report}"
    );
    tally
}

/// The family's rows, for the suite's report.
pub(crate) fn cases() -> Vec<CaseN> {
    CASES.to_vec()
}

/// The family's tally, as its test runs it.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    vec![("pocket corners", rows_tally("pocket corners"))]
}

#[test]
fn the_rows_of_a_chamfered_pocket_meet_their_closed_forms() {
    rows_tally("pocket corners");
}

/// The volume of `body` in the quadrant `[x0, x1] × [y0, y1]` (full height).
fn quadrant(body: &Brep, x: [f64; 2], y: [f64; 2]) -> Result<f64, String> {
    let q = block_at([x[0], y[0], -1.0], [x[1] - x[0], y[1] - y[0], 17.0])?;
    vol(&combine(body, &q, BooleanOp::Intersect)?)
}

/// The four quadrants about the pocket's centre (20, 15) have one volume, to `1e-9` relative,
/// and sum to the body's: the four corners are blended alike.
fn quadrants_are_equal(body: &Brep, total: f64) -> Result<(), String> {
    let q = [
        quadrant(body, [0.0, 20.0], [0.0, 15.0])?,
        quadrant(body, [20.0, 40.0], [0.0, 15.0])?,
        quadrant(body, [0.0, 20.0], [15.0, 30.0])?,
        quadrant(body, [20.0, 40.0], [15.0, 30.0])?,
    ];
    let sum: f64 = q.iter().sum();
    if (sum - total).abs() > 1e-9 * total {
        return Err(format!("quadrants {q:?} sum to {sum}, the body is {total}"));
    }
    if q.iter().any(|v| (v - q[0]).abs() > 1e-9 * q[0]) {
        return Err(format!("the four quadrants differ: {q:?}"));
    }
    Ok(())
}

/// Every row that builds a body the checker takes has four equal quadrants: a pocket symmetric
/// about its centre must come out symmetric, whatever the closed forms allow.
#[test]
fn the_four_corners_of_a_symmetric_pocket_are_blended_alike() {
    let mut bad = Vec::new();
    for c in CASES {
        let body = pocket().unwrap();
        let mut all = Vec::new();
        for &(picks, kind, size) in c.asks {
            match asks(&body, picks, kind, size) {
                Ok(a) => all.extend(a),
                Err(e) => bad.push(format!("{}: set-up: {e}", c.id)),
            }
        }
        let Outcome::Built {
            body,
            volume,
            sound: Ok(()),
            ..
        } = run(&body, &all, &BlendOptions::default())
        else {
            continue;
        };
        if let Err(e) = quadrants_are_equal(&body, volume) {
            bad.push(format!("{}: {e}", c.id));
        }
    }
    assert!(bad.is_empty(), "corners that differ: {bad:#?}");
}
