// Written for solidcorex. Apache-2.0.
//! The blend suite's family Z (plan 3.5): invariant I4, a refusal that names a size names one
//! that builds, and the next size up does not. Synthetic; the recipes come from the
//! blend-track split suite's named-size rows and scx's own `too_large.rs` cases, rebuilt
//! here with the suite's helpers. Every bound is a closed form; no number is a kernel's
//! output.
//!
//! - **The wall**: a 30 × 2 × 10 wall, both long top edges rounded or chamfered 1.5. The two
//!   bands meet on the 2-wide top at 1 each, so the fit is 1 (scx stops within `1e-3` below
//!   it), and at the fit each edge loses `30 A(s)` (round) or `30 s²/2` (chamfer).
//! - **The box**: the two long top edges of the 40 × 30 × 20 block. At 14.9 the bands keep
//!   apart on the 30-wide top: `24000 − 80 A(14.9)` and `24000 − 80 · 14.9²/2`, 8 faces. At
//!   15.01 they cross: refused naming a fit in `[14.985, 15]`.
//! - **The crease**: a prism on (0,0) (10,0) (20,0.875) (20,10) (0,10), 5 high, its upright
//!   crease at (10, 0) turning `θ = atan(0.875/10)` (5°). Rounded `1e-4`, inside the edge's
//!   tolerance: refused `blend_too_small` naming a fit in `(1e-4, 0.5)`. Rounded 0.5, it
//!   builds: a round of radius `r` on a convex corner turning `θ` takes
//!   `r² (tan(θ/2) − θ/2)` of the section (the kite of the two tangent lengths less the
//!   sector), along the crease's 5.
//! - **The foot**: `PlateAndBoss`, the boss's foot rounded or chamfered 3, 4.5, 6 and 9. The
//!   foot is 4 from where the plate's R 8 round starts. At 3 the band keeps on the flat
//!   top: `ring_round` / `ring_chamfer` (concave, a whole turn). Past 4 either the blend
//!   builds onto the round, then the volume lies between the size-3 body (a larger concave
//!   blend holds a smaller one) and the plate and boss plus `π((10+s)² − 100) s` and the
//!   round's own `40 A(8)` (the fill lies within radius `10 + s` of the axis, at most `s` above the
//!   plate, and below the top only where the round took material away), and it
//!   builds at every smaller listed size too; or it is refused with one fit for all three,
//!   at least 3.99, that meets I4. Never larger built while smaller refused.
//! - **The corner**: three chamfers 1, 1, 3 and 1, 2, 3 at one corner of the block, mitred
//!   and faceted: refused naming the third edge, fit in `(2 − 1e-3, 2)` and `(3 − 1e-3, 3)`.
//!   scx finds this fit with the other two asks held (row BL43); the suite's I4 scales every
//!   ask, so the table rows are known `refused, wrong size:` and a second check holds the
//!   other asks as scx means, the control that our I4 agrees with scx's own test.
//! - **Every sized refusal** ([`SWEEP`]): every case of the family tables listed there
//!   whose outcome is a sized refusal is put through I4.
//!
//! **Measured at** scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (main, 2026-12-05).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::borrow::Borrow;
use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, ChamferCorner};
use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_testkit::relations::Known;

use crate::suite::alter::apply;
use crate::suite::bodies::{Base, Build, base, block_at, prism_in};
use crate::suite::judge::{
    Case, CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, any_order, named_size,
    table_n, twice,
};
use crate::suite::run::{Kind, Outcome, asks, doc, run, scaled};
use crate::suite::truth::{ring_chamfer, ring_round, straight_chamfer, straight_round};

fn opts() -> BlendOptions {
    BlendOptions::default()
}

fn mitre() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Mitre,
        ..BlendOptions::default()
    }
}

fn facet() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    }
}

// ---- bodies ----------------------------------------------------------------------------

fn wall() -> Result<Brep, String> {
    block_at([0.0; 3], [30.0, 2.0, 10.0])
}

fn block() -> Result<Brep, String> {
    base(Base::Box, Build::Direct)
}

/// The crease prism's outline, counter-clockwise in the world x, y plane.
const CREASE: [[f64; 2]; 5] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [20.0, 0.875],
    [20.0, 10.0],
    [0.0, 10.0],
];

fn crease() -> Result<Brep, String> {
    prism_in(&Frame::WORLD, &CREASE, 5.0)
}

fn plate_and_boss() -> Result<Brep, String> {
    base(Base::PlateAndBoss, Build::Direct)
}

// ---- truths ------------------------------------------------------------------------------

fn one() -> f64 {
    1.0
}

fn just_under_one() -> f64 {
    1.0 - 1e-3
}

/// The box's two bands meet on its 30-wide top at 15 each.
fn fifteen() -> f64 {
    15.0
}

fn just_under_fifteen() -> f64 {
    15.0 - 1e-3 * 15.0
}

fn box_two_rounds_14_9() -> f64 {
    24000.0 - 2.0 * straight_round(14.9, 40.0)
}

fn box_two_chamfers_14_9() -> f64 {
    24000.0 - 2.0 * straight_chamfer(14.9, 14.9, 40.0)
}

fn above_1e_4() -> f64 {
    1e-4
}

fn half() -> f64 {
    0.5
}

/// The crease's turn, `atan(0.875 / 10)`.
fn crease_turn() -> f64 {
    fmath::atan2(0.875, 10.0)
}

/// The crease prism less a round of 0.5 along its 5-high crease: the outline's area by the
/// shoelace (the 20 × 10 rectangle less the triangle `10 × 0.875 / 2`, 195.625) less
/// `r² (tan(θ/2) − θ/2)`, times 5.
fn crease_round_half() -> f64 {
    let t = crease_turn();
    let r = 0.5;
    5.0 * (20.0 * 10.0 - 10.0 * 0.875 / 2.0 - r * r * (fmath::tan(t / 2.0) - t / 2.0))
}

fn plate_and_boss_volume() -> f64 {
    Base::PlateAndBoss.volume()
}

/// What a concave blend of `kind` and size `s` adds at the boss's foot (radius 10) while it
/// stays on the flat top: a whole turn of the spandrel or the triangle.
fn foot_ring(kind: Kind, s: f64) -> f64 {
    match kind {
        Kind::Chamfer => ring_chamfer(10.0, s, false, 2.0 * PI),
        _ => ring_round(10.0, s, false, 2.0 * PI),
    }
}

fn foot_round_3() -> f64 {
    plate_and_boss_volume() + foot_ring(Kind::Round, 3.0)
}

fn foot_chamfer_3() -> f64 {
    plate_and_boss_volume() + foot_ring(Kind::Chamfer, 3.0)
}

/// The bounds of a foot blend of size `s` that builds onto the plate's round (module doc).
fn foot_bounds(kind: Kind, s: f64) -> (f64, f64) {
    let v = plate_and_boss_volume();
    (
        v + foot_ring(kind, 3.0),
        v + PI * ((10.0 + s) * (10.0 + s) - 100.0) * s + straight_round(8.0, 40.0),
    )
}

fn two() -> f64 {
    2.0
}

fn just_under_two() -> f64 {
    2.0 - 1e-3
}

fn three() -> f64 {
    3.0
}

fn just_under_three() -> f64 {
    3.0 - 1e-3
}

// ---- the table ---------------------------------------------------------------------------

const WALL_TOP: &[[f64; 3]] = &[[15.0, 0.0, 10.0], [15.0, 2.0, 10.0]];
const BOX_TOP: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [20.0, 30.0, 20.0]];
const CREASE_EDGE: &[[f64; 3]] = &[[10.0, 0.0, 2.5]];
/// A point on the boss's foot circle: its +y point, a quarter turn from the plate's round.
const FOOT: &[[f64; 3]] = &[[38.0, 30.0, 10.0]];
/// The three edges at the block's corner (40, 30, 20).
const CORNER: [[f64; 3]; 3] = [[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];

const fn row(
    id: &'static str,
    body: fn() -> Result<Brep, String>,
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    opts: fn() -> BlendOptions,
    expect: Expect,
) -> CaseN {
    CaseN {
        id,
        body,
        alters: &[],
        asks,
        opts,
        expect,
        full: true,
    }
}

const fn refused(at_least: fn() -> f64, at_most: fn() -> f64) -> Expect {
    Expect::Refused { at_least, at_most }
}

/// The wall, box and crease rows.
const SIZES: &[CaseN] = &[
    row(
        "wall-two-bands-round",
        wall,
        &[(WALL_TOP, Kind::Round, 1.5)],
        opts,
        refused(just_under_one, one),
    ),
    row(
        "wall-two-bands-chamfer",
        wall,
        &[(WALL_TOP, Kind::Chamfer, 1.5)],
        opts,
        refused(just_under_one, one),
    ),
    row(
        "box-two-bands-round-14.9",
        block,
        &[(BOX_TOP, Kind::Round, 14.9)],
        opts,
        Expect::Volume {
            mm3: box_two_rounds_14_9,
            faces: 8,
        },
    ),
    row(
        "box-two-bands-chamfer-14.9",
        block,
        &[(BOX_TOP, Kind::Chamfer, 14.9)],
        opts,
        Expect::Volume {
            mm3: box_two_chamfers_14_9,
            faces: 8,
        },
    ),
    row(
        "box-two-bands-round-15.01",
        block,
        &[(BOX_TOP, Kind::Round, 15.01)],
        opts,
        refused(just_under_fifteen, fifteen),
    ),
    row(
        "box-two-bands-chamfer-15.01",
        block,
        &[(BOX_TOP, Kind::Chamfer, 15.01)],
        opts,
        refused(just_under_fifteen, fifteen),
    ),
    row(
        "crease-5deg-round-1e-4",
        crease,
        &[(CREASE_EDGE, Kind::Round, 1e-4)],
        opts,
        refused(above_1e_4, half),
    ),
    row(
        "crease-5deg-round-0.5",
        crease,
        &[(CREASE_EDGE, Kind::Round, 0.5)],
        opts,
        Expect::Volume {
            mm3: crease_round_half,
            faces: 8,
        },
    ),
];

/// The foot at 3, on the flat top. The larger sizes have a truth with two branches and run
/// through [`feet`].
const FEET_FLAT: &[CaseN] = &[
    row(
        "foot-round-3",
        plate_and_boss,
        &[(FOOT, Kind::Round, 3.0)],
        opts,
        Expect::Volume {
            mm3: foot_round_3,
            faces: 10,
        },
    ),
    row(
        "foot-chamfer-3",
        plate_and_boss,
        &[(FOOT, Kind::Chamfer, 3.0)],
        opts,
        Expect::Volume {
            mm3: foot_chamfer_3,
            faces: 10,
        },
    ),
];

const C113: &[(&[[f64; 3]], Kind, f64)] = &[
    (&[CORNER[0]], Kind::Chamfer, 1.0),
    (&[CORNER[1]], Kind::Chamfer, 1.0),
    (&[CORNER[2]], Kind::Chamfer, 3.0),
];

const C123: &[(&[[f64; 3]], Kind, f64)] = &[
    (&[CORNER[0]], Kind::Chamfer, 1.0),
    (&[CORNER[1]], Kind::Chamfer, 2.0),
    (&[CORNER[2]], Kind::Chamfer, 3.0),
];

/// The corner rows: the third chamfer fits only while it is under the other two together;
/// asked 3 it is too wide.
const CORNERS: &[CaseN] = &[
    row(
        "corner-chamfers-1-1-3-mitre",
        block,
        C113,
        mitre,
        refused(just_under_two, two),
    ),
    row(
        "corner-chamfers-1-1-3-facet",
        block,
        C113,
        facet,
        refused(just_under_two, two),
    ),
    row(
        "corner-chamfers-1-2-3-mitre",
        block,
        C123,
        mitre,
        refused(just_under_three, three),
    ),
    row(
        "corner-chamfers-1-2-3-facet",
        block,
        C123,
        facet,
        refused(just_under_three, three),
    ),
];

/// The rows of this family as a table, for the every-sized-refusal sweep and the report's
/// guard that every family is listed. The report itself reads [`tallies`] for family Z: it
/// runs these rows with their `KNOWN` lists and the checks that are not rows of a table (the
/// foot past 3, the corners held, the wall at its fit).
pub(crate) fn cases() -> Vec<&'static CaseN> {
    SIZES.iter().chain(FEET_FLAT).chain(CORNERS).collect()
}

// ---- known -------------------------------------------------------------------------------

/// The wall, box and crease rows that do not meet their truth at the commit in the doc.
const KNOWN_SIZES: &[Known] = &[];

/// The foot rows.
const KNOWN_FEET: &[Known] = &[
    Known {
        case: "foot-round-4.5",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-round",
    },
    Known {
        case: "foot-round-6",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-round",
    },
    Known {
        case: "foot-round-9",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-round",
    },
    Known {
        case: "foot-chamfer-4.5",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-chamfer",
    },
    Known {
        case: "foot-chamfer-6",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-chamfer",
    },
    Known {
        case: "foot-chamfer-9",
        cause: "unsupported: geom_rail_at_seam (Geom AtSeam on the plate top): past 4 the plate-top rail of the foot's closed edge reaches the top's edge where the R 8 round starts, with no leave onto the round, and scx reads it as the face's seam (3 builds right)",
        row: "Z/foot-chamfer",
    },
];

/// The corner rows. scx's fit holds the other two asks (BL43), the table's I4 scales all
/// three, so at the fit the third chamfer is again wider than the two scaled others allow;
/// the `-held` rows check the fit as scx means it, and they pass.
const KNOWN_CORNERS: &[Known] = &[
    Known {
        case: "corner-chamfers-1-1-3-mitre",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, and at 0.67, 0.67, 2 the third is again wider than the two others together, so it is refused at the named size",
        row: "Z/corner-chamfers-1-1-3",
    },
    Known {
        case: "corner-chamfers-1-1-3-facet",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, and at 0.67, 0.67, 2 the third is again wider than the two others together, so it is refused at the named size",
        row: "Z/corner-chamfers-1-1-3",
    },
    Known {
        case: "corner-chamfers-1-2-3-mitre",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, which keeps the third on the open bound of the two others together, so it is refused again at the named size",
        row: "Z/corner-chamfers-1-2-3",
    },
    Known {
        case: "corner-chamfers-1-2-3-facet",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, which keeps the third on the open bound of the two others together, so it is refused again at the named size",
        row: "Z/corner-chamfers-1-2-3",
    },
];

/// The sweep, by `<family>/<case id>`.
const KNOWN_SWEEP: &[Known] = &[
    Known {
        case: "Z/corner-chamfers-1-1-3-*",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, and at 0.67, 0.67, 2 the third is again wider than the two others together, so it is refused at the named size",
        row: "Z/corner-chamfers-1-1-3",
    },
    Known {
        case: "Z/corner-chamfers-1-2-3-*",
        cause: "refused, wrong size: blend_too_large (BL42, BL43) names the third edge's fit with the other asks held; the suite's I4 scales all three by fit/3, which keeps the third on the open bound of the two others together, so it is refused again at the named size",
        row: "Z/corner-chamfers-1-2-3",
    },
];

fn finish(tally: &Tally, name: &str) {
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert!(
        tally.unused().is_empty(),
        "known entries that cover no case: {:?}\n{report}",
        tally.unused()
    );
}

// ---- the wall, the box, the crease -------------------------------------------------------

/// The wall's two blends at the size its refusal names: `60 A(s)` or `30 s²` removed, the
/// two bands still apart.
fn wall_at_fit(kind: Kind, tally: &mut Tally) {
    let id = match kind {
        Kind::Chamfer => "wall-two-bands-chamfer-at-fit",
        _ => "wall-two-bands-round-at-fit",
    };
    let b = wall().unwrap();
    let a = asks(&b, WALL_TOP, kind, 1.5).unwrap();
    let mut built = false;
    let v = match run(&b, &a, &opts()) {
        Outcome::Refused { fits: Some(s), .. } => {
            let at = run(&b, &asks(&b, WALL_TOP, kind, s).unwrap(), &opts());
            built = at.body().is_some();
            let want = 600.0
                - match kind {
                    Kind::Chamfer => 2.0 * straight_chamfer(s, s, 30.0),
                    _ => 2.0 * straight_round(s, 30.0),
                };
            if let Outcome::Built { sound, .. } = &at {
                tally.count(Invariant::Contract, sound.is_ok());
            }
            match at {
                Outcome::Built { sound: Err(e), .. } => {
                    Verdict::new(Class::Defect, format!("built at {s}, but {e}"))
                }
                Outcome::Built { volume, .. } if !volume.is_finite() => Verdict::new(
                    Class::Defect,
                    format!("built at {s}, but the volume does not measure"),
                ),
                Outcome::Built { volume, .. } if (volume - want).abs() <= 1e-9 * want => {
                    Verdict::new(Class::Right, format!("at {s}: volume {volume}"))
                }
                Outcome::Built { volume, .. } => Verdict::new(
                    Class::Wrong,
                    format!(
                        "at {s}: volume {volume}, truth {want}: volume off by {:.3e} relative",
                        (volume - want) / want
                    ),
                ),
                other => {
                    let mut v = other_class(&other);
                    if v.class == Class::RefusedNoSize {
                        v.class = Class::RefusedBuildable;
                    }
                    v.why = format!("at the named {s}: {}", v.why);
                    v
                }
            }
        }
        other => Verdict::new(
            Class::NotJudged,
            format!("no sized refusal to build at: {}", other.line()),
        ),
    };
    if built {
        tally.count(Invariant::Truth, v.class.passes());
    }
    tally.judge(id, v);
}

/// The wall, box and crease rows, and the wall at its fit.
fn sizes() -> Tally {
    let mut tally = Tally::new(KNOWN_SIZES);
    table_n(SIZES, |_| true, &mut tally);
    wall_at_fit(Kind::Round, &mut tally);
    wall_at_fit(Kind::Chamfer, &mut tally);
    tally
}

#[test]
fn a_named_size_builds_and_the_next_size_up_does_not() {
    finish(&sizes(), "named size: wall, box, crease");
}

// ---- the foot ----------------------------------------------------------------------------

/// The class of an outcome that is neither a body nor a sized refusal, where the truth is
/// one of those.
fn other_class(out: &Outcome) -> Verdict {
    let class = match out {
        Outcome::SetUp(_) => Class::NotJudged,
        Outcome::Refused { kind, .. } => match kind {
            ErrorKind::Refused => Class::RefusedNoSize,
            ErrorKind::Unsupported => Class::Unsupported,
            ErrorKind::Exhausted => Class::Exhausted,
            _ => Class::Defect,
        },
        Outcome::Built { .. } => Class::Right,
    };
    Verdict::new(class, out.line())
}

/// Whether the foot of `kind` at `size` built a sound body that meets its truth: the closed
/// form at 3, the bounds past 4.
fn builds_right(kind: Kind, size: f64, out: &Outcome) -> bool {
    let Outcome::Built {
        sound: Ok(()),
        volume,
        ..
    } = out
    else {
        return false;
    };
    if size < 4.0 {
        let id = format!("foot-{}-3", kind.name());
        return FEET_FLAT
            .iter()
            .find(|r| r.id == id)
            .is_some_and(|r| against_truth(out, &r.expect).class.passes());
    }
    let (lo, hi) = foot_bounds(kind, size);
    volume.is_finite() && *volume >= lo - 1e-9 * hi && *volume <= hi + 1e-9 * hi
}

/// The order of the foot's runs, smallest size first: no size builds a sound body while a
/// smaller one gives none.
fn order(ran: &[(String, Option<Vec<BlendAsk>>, Outcome)]) -> Verdict {
    if let Some(r) = ran.iter().find(|r| matches!(r.2, Outcome::SetUp(_))) {
        return Verdict::new(Class::NotJudged, format!("{}: {}", r.0, r.2.line()));
    }
    let sound = |o: &Outcome| matches!(o, Outcome::Built { sound: Ok(()), volume, .. } if volume.is_finite());
    let smaller = ran.iter().position(|r| r.2.body().is_none());
    let larger = smaller.and_then(|i| ran.iter().skip(i + 1).find(|r| sound(&r.2)));
    match (smaller.and_then(|i| ran.get(i)), larger) {
        (Some(a), Some(b)) => Verdict::new(
            Class::RefusedBuildable,
            format!("{} builds while {} gives no body: {}", b.0, a.0, a.2.line()),
        ),
        _ => Verdict::new(Class::Right, "no size builds past one that gives no body"),
    }
}

/// The foot of `kind` at 3 (its [`FEET_FLAT`] row's closed form) and at 4.5, 6 and 9
/// (module doc): each of those builds within its bounds, or is refused naming one fit for
/// all, at least 3.99 and not under a size that builds right, that meets I4. Each row keeps
/// the class of what scx gave it. The order is a row of its own, `foot-<kind>-order`, so no
/// row's `KNOWN` entry can hide it: no size builds a sound body (I4 (b)'s "builds") while a
/// smaller listed size gives no body; a break is `refused, buildable` for the smaller size.
fn feet(kind: Kind, tally: &mut Tally) {
    const FOOT_SIZES: [(f64, &str); 4] = [(3.0, "3"), (4.5, "4.5"), (6.0, "6"), (9.0, "9")];
    let body = plate_and_boss().unwrap();
    let ran: Vec<(String, Option<Vec<BlendAsk>>, Outcome)> = FOOT_SIZES
        .iter()
        .map(|&(s, label)| {
            let id = format!("foot-{}-{label}", kind.name());
            match asks(&body, FOOT, kind, s) {
                Ok(a) => {
                    let out = run(&body, &a, &opts());
                    (id, Some(a), out)
                }
                Err(e) => (id, None, Outcome::SetUp(format!("asks: {e}"))),
            }
        })
        .collect();
    // the largest size that builds right: a fit under it is too small
    let built_max = FOOT_SIZES
        .iter()
        .zip(&ran)
        .filter(|(s, r)| builds_right(kind, s.0, &r.2))
        .map(|(s, _)| s.0)
        .fold(0.0, f64::max);
    let first_fit = ran.iter().find_map(|r| match r.2 {
        Outcome::Refused { fits: Some(s), .. } => Some(s),
        _ => None,
    });
    for (&(size, _), (id, a, out)) in FOOT_SIZES.iter().zip(&ran) {
        let mut v = match out {
            // the flat foot: its row in FEET_FLAT holds the closed form
            _ if size < 4.0 => {
                let row = FEET_FLAT
                    .iter()
                    .find(|r| r.id == id)
                    .expect("a FEET_FLAT row for size 3");
                let v = against_truth(out, &row.expect);
                if out.body().is_some() {
                    tally.count(Invariant::Truth, v.class.passes());
                }
                v
            }
            Outcome::Built { sound: Err(e), .. } => {
                tally.count(Invariant::Truth, false);
                Verdict::new(Class::Defect, format!("built, but {e}"))
            }
            Outcome::Built { volume, .. } if !volume.is_finite() => {
                tally.count(Invariant::Truth, false);
                Verdict::new(Class::Defect, "built, but the volume does not measure")
            }
            Outcome::Built { volume, .. } => {
                let (lo, hi) = foot_bounds(kind, size);
                let tol = 1e-9 * hi;
                let v = if *volume < lo - tol || *volume > hi + tol {
                    Verdict::new(
                        Class::Wrong,
                        format!(
                            "volume {volume} outside [{lo}, {hi}]: volume off by {:.3e} relative",
                            if *volume < lo {
                                (volume - lo) / lo
                            } else {
                                (volume - hi) / hi
                            }
                        ),
                    )
                } else {
                    Verdict::new(Class::Right, format!("volume {volume} in [{lo}, {hi}]"))
                };
                tally.count(Invariant::Truth, v.class.passes());
                v
            }
            Outcome::Refused {
                kind: ErrorKind::Refused,
                fits: Some(s),
                ..
            } => {
                let n = named_size(&body, a.as_deref().unwrap_or_default(), &opts(), out);
                tally.count(Invariant::NamedSize, n.is_ok());
                if let Err(e) = n {
                    Verdict::new(Class::RefusedWrongSize, e)
                } else if *s < 3.99 {
                    Verdict::new(Class::RefusedWrongSize, format!("names {s}, under 3.99"))
                } else if *s < built_max * (1.0 - 1e-3) {
                    Verdict::new(
                        Class::RefusedWrongSize,
                        format!("names {s}, under the {built_max} that builds"),
                    )
                } else if let Some(f) = first_fit.filter(|f| (f - s).abs() > 2e-3 * s) {
                    // scx finds a fit by bisection over a bracket that depends on the size
                    // asked, to about 1e-3 below the bound: the same fit within I4's step
                    Verdict::new(
                        Class::RefusedWrongSize,
                        format!("names {s}, a smaller size named {f}"),
                    )
                } else {
                    Verdict::new(Class::RefusedRight, format!("names {s}"))
                }
            }
            other => other_class(other),
        };
        if let Outcome::Built { sound, .. } = out {
            tally.count(Invariant::Contract, sound.is_ok());
        }
        if let Some(a) = a {
            let d = twice(&body, a, &opts());
            tally.count(Invariant::Determinism, d.is_ok());
            let o = any_order(&body, a, &opts());
            if !matches!(o, scx_testkit::relations::Outcome::NotJudged(_)) {
                tally.count(Invariant::Order, !o.is_broken());
            }
            for e in [d.err(), o.is_broken().then(|| o.to_string())]
                .into_iter()
                .flatten()
            {
                if v.class.passes() {
                    v = Verdict::new(Class::Defect, e);
                } else {
                    v.why = format!("{}; {e}", v.why);
                }
            }
        }
        tally.judge(id, v);
    }
    tally.judge(&format!("foot-{}-order", kind.name()), order(&ran));
}

/// The foot rows, round and chamfer.
fn foot() -> Tally {
    let mut tally = Tally::new(KNOWN_FEET);
    feet(Kind::Round, &mut tally);
    feet(Kind::Chamfer, &mut tally);
    tally
}

#[test]
fn a_foot_blend_meets_the_round_beside_it_by_one_named_size() {
    finish(&foot(), "named size: the foot beside a round");
}

// ---- the corner --------------------------------------------------------------------------

/// I4 with the other asks held, as scx's corner fit (BL43) means: the ask of the named edge
/// alone at the named size builds, and one step past it is refused by the same name.
fn named_size_held(
    body: &Brep,
    a: &[BlendAsk],
    opts: &BlendOptions,
    out: &Outcome,
) -> Result<f64, String> {
    let Outcome::Refused {
        fits: Some(s),
        edge: Some(edge),
        name,
        ..
    } = out
    else {
        return Err(format!("not a sized refusal: {}", out.line()));
    };
    let i = a
        .iter()
        .position(|x| x.edges.contains(edge))
        .ok_or("the named edge is in no ask")?;
    let asked = a[i].size.scale().mm();
    if !(*s > 0.0 && *s < asked) {
        return Err(format!("names {s} against the asked {asked}"));
    }
    let at = |size: f64| -> Result<Outcome, String> {
        let mut b = a.to_vec();
        b[i] = BlendAsk {
            size: scaled(&a[i].size, size / asked).ok_or("a law")?,
            ..a[i].clone()
        };
        Ok(run(body, &b, opts))
    };
    match at(*s)? {
        Outcome::Built { sound, .. } => {
            sound.map_err(|e| format!("built at the named {s}, but {e}"))?;
        }
        other => return Err(format!("at the named {s}: {}", other.line())),
    }
    let next = s + (2e-3 * s).max(1e3 * doc().resolution().zone().mm());
    match at(next)? {
        Outcome::Refused {
            kind: ErrorKind::Refused,
            name: n,
            ..
        } if n == *name => Ok(*s),
        other => Err(format!(
            "past the named {s}, at {next}, not refused as {name}: {}",
            other.line()
        )),
    }
}

/// Each corner row with the other asks held: the third edge is the one named, its fit lies
/// in the row's bounds, and the fit meets [`named_size_held`].
fn corner_held(c: &CaseN, tally: &mut Tally) {
    let id = format!("{}-held", c.id);
    let body = (c.body)().unwrap();
    let mut a = Vec::new();
    for &(picks, kind, size) in c.asks {
        a.extend(asks(&body, picks, kind, size).unwrap());
    }
    let third = a[2].edges[0];
    let opts = (c.opts)();
    let out = run(&body, &a, &opts);
    let Expect::Refused { at_least, at_most } = c.expect else {
        panic!("{}: a corner row is a refusal", c.id);
    };
    let v = match &out {
        Outcome::Refused {
            kind: ErrorKind::Refused,
            fits: Some(s),
            edge,
            ..
        } => {
            // a control of the helper against scx's meaning, not counted as I4
            let n = named_size_held(&body, &a, &opts, &out);
            if *edge != Some(third) {
                Verdict::new(Class::RefusedWrongSize, "names another edge than the third")
            } else if *s <= at_least() || *s >= at_most() {
                // open at both ends, as scx's own test asks
                Verdict::new(
                    Class::RefusedWrongSize,
                    format!("names {s}, outside ({}, {})", at_least(), at_most()),
                )
            } else if let Err(e) = n {
                Verdict::new(Class::RefusedWrongSize, e)
            } else {
                Verdict::new(Class::RefusedRight, format!("names {s}, the others held"))
            }
        }
        Outcome::Built { sound: Err(e), .. } => {
            Verdict::new(Class::Defect, format!("built, but {e}"))
        }
        Outcome::Built { volume, .. } => Verdict::new(
            Class::Wrong,
            format!("built (volume {volume}) past the corner's fit: volume off by 1 (no body)"),
        ),
        other => other_class(other),
    };
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
    }
    tally.judge(&id, v);
}

/// The corner rows and their checks with the other asks held.
fn corners() -> Tally {
    let mut tally = Tally::new(KNOWN_CORNERS);
    table_n(CORNERS, |_| true, &mut tally);
    for c in CORNERS {
        corner_held(c, &mut tally);
    }
    tally
}

#[test]
fn three_chamfers_at_a_corner_name_the_third_edge_and_the_size_that_closes_it() {
    finish(&corners(), "named size: three chamfers at a corner");
}

/// Every check of this family but the sweep, each with its own `KNOWN`, as its tests run
/// them: what the hand-over report reads for family Z, in place of running [`cases`] (which
/// would count these rows twice and without their `KNOWN`).
#[allow(dead_code, reason = "read by the suite's report (SX-27)")]
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    vec![
        ("named size: wall, box, crease", sizes()),
        ("named size: the foot beside a round", foot()),
        ("named size: three chamfers at a corner", corners()),
    ]
}

// ---- every sized refusal -----------------------------------------------------------------

/// The family tables the sweep reads, by family letter. A family file lands with
/// `pub(crate) fn cases()`, of `Case` or `CaseN` rows, as a slice or a `Vec`; wire it here
/// through [`ones`] or [`many`] as it does, for example
/// `("S", || ones(crate::split_rows::cases()))` (SX-27 checks the list is whole). It runs
/// every case of the wide tables (S, A) again, so its test is in CI's slow tier. Family C's
/// rounds are in; its chamfer corners (`corner_chamfers_and_apexes.rs`) give no `cases()`
/// yet and are not.
const SWEEP: &[(&str, Table)] = &[
    ("S", || ones(crate::split_rows::cases())),
    ("A", || many(crate::split_axes::cases())),
    ("C", || many(crate::corner_rounds::cases())),
    ("Z", || many(cases())),
];

/// A family's table, as the sweep reads it.
type Table = fn() -> Vec<Row>;

/// A row of either form.
enum Row {
    One(Case),
    Many(CaseN),
}

/// The rows of a table of [`Case`].
fn ones<T: Borrow<Case>>(t: impl IntoIterator<Item = T>) -> Vec<Row> {
    t.into_iter().map(|c| Row::One(*c.borrow())).collect()
}

/// The rows of a table of [`CaseN`].
fn many<T: Borrow<CaseN>>(t: impl IntoIterator<Item = T>) -> Vec<Row> {
    t.into_iter().map(|c| Row::Many(*c.borrow())).collect()
}

/// A row ready to judge: its body after the alterations, its asks, options and outcome.
type Ran = (Brep, Vec<BlendAsk>, BlendOptions, Outcome);

impl Row {
    fn id(&self) -> &'static str {
        match self {
            Self::One(c) => c.id,
            Self::Many(c) => c.id,
        }
    }

    /// The row's outcome, with its body and asks.
    fn run(&self) -> Result<Ran, String> {
        let (body, alters, rows, opts): (Brep, _, Vec<_>, _) = match self {
            Self::One(c) => (
                base(c.base, Build::Direct)?,
                c.alters,
                vec![(c.picks, c.kind, c.size)],
                BlendOptions::default(),
            ),
            Self::Many(c) => ((c.body)()?, c.alters, c.asks.to_vec(), (c.opts)()),
        };
        let body = apply(&body, alters)?;
        let mut a = Vec::new();
        for (picks, kind, size) in rows {
            a.extend(asks(&body, picks, kind, size)?);
        }
        let out = run(&body, &a, &opts);
        Ok((body, a, opts, out))
    }
}

#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn every_sized_refusal_of_the_family_tables_names_a_size_that_builds() {
    let mut tally = Tally::new(KNOWN_SWEEP);
    let mut plain = 0;
    for &(family, table) in SWEEP {
        for c in table() {
            let id = format!("{family}/{}", c.id());
            let (body, a, opts, out) = match c.run() {
                Ok(r) => r,
                Err(e) => {
                    tally.judge(&id, Verdict::new(Class::NotJudged, e));
                    continue;
                }
            };
            if !matches!(out, Outcome::Refused { fits: Some(_), .. }) {
                plain += 1;
                continue;
            }
            if a.iter().any(|x| matches!(x.size, scx_blend::Size::Law(_))) {
                tally.judge(
                    &id,
                    Verdict::new(
                        Class::NotJudged,
                        "a law's size is not scaled (judge::named_size)",
                    ),
                );
                continue;
            }
            let n = named_size(&body, &a, &opts, &out);
            tally.count(Invariant::NamedSize, n.is_ok());
            let v = match n {
                Ok(s) => Verdict::new(Class::RefusedRight, format!("names {s}")),
                Err(e) => Verdict::new(Class::RefusedWrongSize, e),
            };
            tally.judge(&id, v);
        }
    }
    println!("every sized refusal: {plain} cases gave no sized refusal");
    finish(&tally, "named size: every sized refusal");
}
