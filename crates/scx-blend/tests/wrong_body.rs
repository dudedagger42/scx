// Written for solidcorex. Apache-2.0.
//! Family W of the blend suite: the wrong-body cases. A face beside a blended edge is cut into
//! strips inside the blend's band, or slanted across a two-edge corner's bands, and the blend
//! must give the body it gives with no cut, or say why it cannot. What it may never give is a
//! valid body of another volume: a refusal or an unsupported case may be `KNOWN`, a `wrong:`
//! entry may not (`no_wrong_body_is_known_and_every_entry_covers_a_row`), and every row that
//! builds a body the checker takes is held to its truth outside the tally too
//! ([`valid_wrong_bodies`]), so a built body that differs from its unsplit reference is caught
//! even where the reference has only bounds.
//!
//! - The L-block's concave edge rounded and chamfered at 4, its floor cut in one, two and three
//!   strips inside the band, its wall in two, and the same two floor strips on the L-block built
//!   by a union (`Build::Joined`). Every row's truth is the unsplit closed form,
//!   `20000 + 40 A(4)` or `20000 + 40 · 4²/2`, with 9 faces once healed.
//! - The box's two top edges at the corner (40, 0, 20), as a G2 round and an equal chamfer at
//!   4, with the top cut by the slanted plane of the axes grid (`split_axes`), against the uncut
//!   run: the chamfer's reference has the closed form `24000 − 4²/2 (40 + 30) + 4³/3`, the G2
//!   round's the bounds of the square prisms.
//!
//! **Origin.** Synthetic; from the blend track's split suite (`EXPERIMENT.md`, the L-block
//! two-strip case) and its corner session case, written fresh for scx. History: on solidcore,
//! the SolidCraft app built `lblock-2strips-floor-round` as a valid body of 20087.470119 mm³
//! (truth 20137.345175426) and its chamfer as 20140.0 (truth 20320); the kernel session built
//! the slanted box corner as a body of volume 0, or one off by 0.046. Those figures are the
//! sentinels this file exists for, not truths: every expectation here is a closed form.
//!
//! **`KNOWN`** was measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the commit in
//! `suite`'s module doc), through the `blend-suite` integration branch: of the 16 rows, the two
//! uncut box references are right; the 12 L-block rows are unsupported by name
//! (`blend_unrolled`, BL16: a split line inside the concave band), where the uncut L-block
//! builds its closed form; the two slanted box corners differ from their references only by
//! being unsupported (`blend_unrolled`, BL16) where the reference builds. No row builds a
//! wrong body.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::BlendOptions;
use scx_brep::Brep;
use scx_testkit::relations::Known;

use crate::suite::alter::{Alter, apply};
use crate::suite::bodies::{Base, Build, base};
use crate::suite::judge::{Case, CaseN, Class, Expect, Tally, table, table_n};
use crate::suite::run::{Kind, Outcome, asks, run};
use crate::suite::truth::{convex_volume, straight_chamfer, straight_round};

// ------------------------------------------------------------------------- closed forms

/// `20000 + 40 A(4)`: the L-block's concave edge rounded (a fillet adds material).
fn l_round() -> f64 {
    20000.0 + straight_round(4.0, 40.0)
}

/// `20000 + 40 · 4²/2`.
fn l_chamfer() -> f64 {
    20000.0 + straight_chamfer(4.0, 4.0, 40.0)
}

/// `24000 − 4²/2 · (40 + 30) + 4³/3`: the box's top front and top right edges chamfered at 4,
/// mitred where they meet. The two removed prisms share, at the corner (40, 0, 20), the
/// solid `u + w < 4, v + w < 4` (u, v, w the depths from the front, the right side and the
/// top), of volume `∫₀⁴ (4 − w)² dw = 4³/3`.
fn corner_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 70.0) + 64.0 / 3.0
}

/// The least volume of the box with its two top edges at (40, 0, 20) blended at 4: the box
/// less the `4 × 4` square prisms along both edges, which share a `4³` cube at the corner.
fn corner_lo() -> f64 {
    24000.0 - 16.0 * 70.0 + 64.0
}

/// The box.
fn box_volume() -> f64 {
    24000.0
}

const L_ROUND: Expect = Expect::Volume {
    mm3: l_round,
    faces: 9,
};
const L_CHAMFER: Expect = Expect::Volume {
    mm3: l_chamfer,
    faces: 9,
};

// ------------------------------------------------------------------ faces, axes, picks

const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The L-block's floor (z = 10).
const FLOOR: [f64; 3] = [20.0, 10.0, 10.0];
/// The L-block's wall (y = 20).
const WALL: [f64; 3] = [20.0, 20.0, 20.0];
/// The L-block's concave edge.
const L_E: &[[f64; 3]] = &[[20.0, 20.0, 10.0]];
/// The box's top front and top right edges, meeting at (40, 0, 20).
const BOX_CORNER: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [40.0, 15.0, 20.0]];

/// The face through `face_at` split by the plane through `origin` with `normal`.
const fn split(face_at: [f64; 3], origin: [f64; 3], normal: [f64; 3]) -> Alter {
    Alter::Plane {
        face_at,
        origin,
        normal,
    }
}

/// The floor cut at y 19 and 17.5: two strips inside the band `16 < y < 20`.
const FLOOR_2: &[Alter] = &[
    split(FLOOR, [0.0, 19.0, 0.0], Y),
    split(FLOOR, [0.0, 17.5, 0.0], Y),
];
/// The box's top cut by `y = 2 + 0.1 x` (the axes grid's slant): it crosses the front band's
/// rail y = 4 at x = 20 and runs through the right band `36 < x < 40` at y 5.6 to 6.
const TOP_SLANT: &[Alter] = &[split([20.0, 15.0, 20.0], [0.0, 2.0, 0.0], [-0.1, 1.0, 0.0])];

// -------------------------------------------------------------------------- the rows

const fn l_row(id: &'static str, alters: &'static [Alter], kind: Kind, expect: Expect) -> Case {
    Case::new(id, Base::LBlock, alters, L_E, kind, 4.0, expect)
}

/// The L-block rows: strips in the floor and the wall of the concave band, each as a round and
/// an equal chamfer at 4.
#[rustfmt::skip]
const L_CASES: &[Case] = {
    use Kind::{Chamfer as C, Round as R};
    &[
    l_row("lblock-2strips-floor-round", FLOOR_2, R, L_ROUND),
    l_row("lblock-2strips-floor-chamfer", FLOOR_2, C, L_CHAMFER),
    l_row("lblock-1strip-y19-round", &[split(FLOOR, [0.0, 19.0, 0.0], Y)], R, L_ROUND),
    l_row("lblock-1strip-y19-chamfer", &[split(FLOOR, [0.0, 19.0, 0.0], Y)], C, L_CHAMFER),
    l_row("lblock-1strip-y17.5-round", &[split(FLOOR, [0.0, 17.5, 0.0], Y)], R, L_ROUND),
    l_row("lblock-1strip-y17.5-chamfer", &[split(FLOOR, [0.0, 17.5, 0.0], Y)], C, L_CHAMFER),
    l_row("lblock-3strips-floor-round", &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], R, L_ROUND),
    l_row("lblock-3strips-floor-chamfer", &[split(FLOOR, [0.0, 19.0, 0.0], Y), split(FLOOR, [0.0, 18.0, 0.0], Y), split(FLOOR, [0.0, 17.0, 0.0], Y)], C, L_CHAMFER),
    l_row("lblock-2strips-wall-round", &[split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], R, L_ROUND),
    l_row("lblock-2strips-wall-chamfer", &[split(WALL, [0.0, 0.0, 11.0], Z), split(WALL, [0.0, 0.0, 12.5], Z)], C, L_CHAMFER),
    ]
};

/// The L-block built as the union of its floor block and its wall block.
fn joined_l_block() -> Result<Brep, String> {
    base(Base::LBlock, Build::Joined)
}

/// The two floor strips on the L-block built by a union.
const L_JOINED: &[CaseN] = &[
    CaseN {
        id: "lblock-joined-2strips-round",
        body: joined_l_block,
        alters: FLOOR_2,
        asks: &[(L_E, Kind::Round, 4.0)],
        opts: BlendOptions::default,
        expect: L_ROUND,
        full: true,
    },
    CaseN {
        id: "lblock-joined-2strips-chamfer",
        body: joined_l_block,
        alters: FLOOR_2,
        asks: &[(L_E, Kind::Chamfer, 4.0)],
        opts: BlendOptions::default,
        expect: L_CHAMFER,
        full: true,
    },
];

/// The box corner rows: the uncut references and the slanted cut, which must give what its
/// reference gives.
const BOX_CASES: &[Case] = &[
    Case::new(
        "box-corner-g2",
        Base::Box,
        &[],
        BOX_CORNER,
        Kind::G2,
        4.0,
        Expect::Bounds {
            lo: corner_lo,
            hi: box_volume,
        },
    ),
    Case::new(
        "box-corner-chamfer",
        Base::Box,
        &[],
        BOX_CORNER,
        Kind::Chamfer,
        4.0,
        Expect::Volume {
            mm3: corner_chamfer,
            faces: 8,
        },
    ),
    Case::new(
        "box-slant-corner-g2",
        Base::Box,
        TOP_SLANT,
        BOX_CORNER,
        Kind::G2,
        4.0,
        Expect::Same {
            of: "box-corner-g2",
        },
    ),
    Case::new(
        "box-slant-corner-chamfer",
        Base::Box,
        TOP_SLANT,
        BOX_CORNER,
        Kind::Chamfer,
        4.0,
        Expect::Same {
            of: "box-corner-chamfer",
        },
    ),
];

/// Cases that do not meet their expectation at the scx commit in the module doc. None may be
/// `wrong:`: a refusal or an unsupported case is an honest answer, a wrong body is not.
/// The cause of every L-block row: scx does not build a round over a split line inside a
/// concave band.
const L_CAUSE: &str = "unsupported: blend_unrolled (BL16): the overflow is not built: the chain is concave (a split line inside the concave band); the unsplit run builds the closed form";

const KNOWN: &[Known] = &[
    Known {
        case: "lblock-2strips-floor-*",
        cause: L_CAUSE,
        row: "W/lblock-2strips-floor",
    },
    Known {
        case: "lblock-1strip-y19-*",
        cause: L_CAUSE,
        row: "W/lblock-1strip-y19",
    },
    Known {
        case: "lblock-1strip-y17.5-*",
        cause: L_CAUSE,
        row: "W/lblock-1strip-y17.5",
    },
    Known {
        case: "lblock-3strips-floor-*",
        cause: L_CAUSE,
        row: "W/lblock-3strips-floor",
    },
    Known {
        case: "lblock-2strips-wall-*",
        cause: L_CAUSE,
        row: "W/lblock-2strips-wall",
    },
    Known {
        case: "lblock-joined-2strips-*",
        cause: L_CAUSE,
        row: "W/lblock-joined-2strips",
    },
    Known {
        case: "box-slant-corner-*",
        cause: "differs from unsplit: blend_unrolled (BL16) on the cut: the overflow is not built, the ask is not a circular round of a radius (the slanted cut runs inside both bands); the reference builds its truth",
        row: "W/box-slant-corner",
    },
];

// ------------------------------------------------------------------- the strict check

/// Whether `v` is `want` to `1e-9` relative.
fn near(v: f64, want: f64) -> bool {
    (v - want).abs() <= 1e-9 * want.abs().max(1.0)
}

/// Why the volume `v` is off `expect`, if it is: a closed form to `1e-9` relative, or the
/// bounds.
fn off(v: f64, expect: &Expect) -> Option<String> {
    match *expect {
        Expect::Volume { mm3, .. } => {
            (!near(v, mm3())).then(|| format!("volume {v}, truth {}", mm3()))
        }
        Expect::Bounds { lo, hi } => (v < lo() - 1e-9 * lo() || v > hi() + 1e-9 * hi())
            .then(|| format!("volume {v} outside [{}, {}]", lo(), hi())),
        Expect::Refused { .. } => Some(format!("built (volume {v}) where the truth is a refusal")),
        Expect::Same { .. } => None,
    }
}

/// One row's run: `body` after `alters`, blended by `picks`, `kind` and `size`.
fn ran(
    body: Result<Brep, String>,
    alters: &[Alter],
    picks: &[[f64; 3]],
    kind: Kind,
    size: f64,
) -> Outcome {
    let body = match body.and_then(|b| apply(&b, alters)) {
        Ok(b) => b,
        Err(e) => return Outcome::SetUp(e),
    };
    match asks(&body, picks, kind, size) {
        Ok(a) => run(&body, &a, &BlendOptions::default()),
        Err(e) => Outcome::SetUp(e),
    }
}

/// The volume of `out` when it built a body the checker takes.
fn valid_volume(out: &Outcome) -> Option<f64> {
    match out {
        Outcome::Built {
            volume,
            sound: Ok(()),
            ..
        } => Some(*volume),
        _ => None,
    }
}

/// The rows of `cases` (and `joined`) that build a body the checker takes whose volume is off
/// the row's truth: a closed form or bounds, and for an `Expect::Same` row its reference's
/// truth and, where the reference builds, the reference's own volume. Independent of `KNOWN`:
/// such a row fails the family whatever its tally says. It runs each row once more (and each
/// reference once per `Expect::Same` row) beside the tally's runs: some 12 s for the family.
fn valid_wrong_bodies(cases: &[Case], joined: &[CaseN]) -> Vec<String> {
    let mut bad = Vec::new();
    for c in cases {
        let out = ran(
            base(c.base, Build::Direct),
            c.alters,
            c.picks,
            c.kind,
            c.size,
        );
        let Some(v) = valid_volume(&out) else {
            continue;
        };
        let why = match c.expect {
            Expect::Same { of } => {
                let r = cases.iter().find(|r| r.id == of).expect("a reference row");
                let rv = valid_volume(&ran(
                    base(r.base, Build::Direct),
                    r.alters,
                    r.picks,
                    r.kind,
                    r.size,
                ));
                off(v, &r.expect).or_else(|| {
                    rv.filter(|&rv| !near(v, rv))
                        .map(|rv| format!("volume {v}, the uncut reference {rv}"))
                })
            }
            expect => off(v, &expect),
        };
        if let Some(w) = why {
            bad.push(format!("{}: a valid body, {w}", c.id));
        }
    }
    for c in joined {
        let &[(picks, kind, size)] = c.asks else {
            panic!("{}: one ask", c.id);
        };
        let out = ran((c.body)(), c.alters, picks, kind, size);
        if let Some(w) = valid_volume(&out).and_then(|v| off(v, &c.expect)) {
            bad.push(format!("{}: a valid body, {w}", c.id));
        }
    }
    bad
}

/// The family's rows in `cases` and `joined`, judged into one tally, then held to the strict
/// check; the test fails on a new break, a stale `KNOWN` entry or a valid wrong body.
fn rows(cases: &[Case], joined: &[CaseN], name: &str) -> Tally {
    let mut tally = Tally::new(KNOWN);
    table(cases, |_| true, &mut tally);
    table_n(joined, |_| true, &mut tally);
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert!(
        !tally.by_class.contains_key(&Class::Wrong),
        "a wrong body in {name}: {report}"
    );
    let bad = valid_wrong_bodies(cases, joined);
    assert!(bad.is_empty(), "valid wrong bodies in {name}: {bad:#?}");
    tally
}

/// The family's rows of [`Case`]: what the suite's report (`suite_report`) and the
/// sized-refusal sweep read, with [`joined_cases`].
pub(crate) fn cases() -> Vec<Case> {
    L_CASES.iter().chain(BOX_CASES).copied().collect()
}

/// The family's rows of [`CaseN`] (the L-block built as a union).
pub(crate) fn joined_cases() -> Vec<CaseN> {
    L_JOINED.to_vec()
}

/// Both tests' tallies, as they run them (each prints its report and asserts it clean and
/// free of valid wrong bodies): what the suite's report reads.
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    vec![
        (
            "wrong body, l-block strips",
            rows(L_CASES, L_JOINED, "wrong body, l-block strips"),
        ),
        (
            "wrong body, slanted box corner",
            rows(BOX_CASES, &[], "wrong body, slanted box corner"),
        ),
    ]
}

#[test]
fn two_strips_in_an_l_block_floor_never_build_a_valid_wrong_body() {
    rows(L_CASES, L_JOINED, "wrong body, l-block strips");
}

#[test]
fn a_slanted_cut_across_a_two_edge_box_corner_never_builds_a_valid_wrong_body() {
    rows(BOX_CASES, &[], "wrong body, slanted box corner");
}

/// No `KNOWN` entry is `wrong:`, each covers a row and no row is covered twice.
#[test]
fn no_wrong_body_is_known_and_every_entry_covers_a_row() {
    for k in KNOWN {
        assert!(
            !k.cause.starts_with(&format!("{}:", Class::Wrong.tag())),
            "{}: a wrong body may not be known",
            k.case
        );
    }
    let ids: Vec<&str> = L_CASES
        .iter()
        .chain(BOX_CASES)
        .map(|c| c.id)
        .chain(L_JOINED.iter().map(|c| c.id))
        .collect();
    assert_eq!(ids.len(), 16);
    for k in KNOWN {
        assert!(
            ids.iter().any(|id| k.covers(id)),
            "{}: covers no row",
            k.case
        );
    }
    for id in &ids {
        let n = KNOWN.iter().filter(|k| k.covers(id)).count();
        assert!(n <= 1, "{id} is covered by {n} KNOWN entries");
    }
}

/// The corner chamfer's closed form, by a second derivation: the box clipped by the planes
/// through the two chamfers' rails.
#[test]
fn the_corner_chamfer_closed_form_is_the_box_clipped_by_its_two_chamfer_planes() {
    // z − y <= 16 and x + z <= 56: the planes through the chamfers' rails
    let clipped = convex_volume(
        &[([0.0, -1.0, 1.0], 16.0), ([1.0, 0.0, 1.0], 56.0)],
        [[0.0, 0.0, 0.0], [40.0, 30.0, 20.0]],
    );
    assert!(
        near(clipped, corner_chamfer()),
        "{clipped} against {}",
        corner_chamfer()
    );
}
