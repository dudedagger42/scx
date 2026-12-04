// Written for solidcorex. Apache-2.0.
//! Family R (plan 3.7): roll-over. scx's own `tangent_rollover.rs` has the whole-length
//! tangent roll-over with its closed form and 64 seam placements; this family does not repeat
//! it. It adds what that file does not sweep: the same roll with its supports split (the rim's
//! cylinder cut through its axis inside the arc the roll consumes, the flat strip cut along
//! the edge, the kept face cut in the ball's foot, the picked edge cut in two), each again
//! under 8 seam placements with the split in place; a round wider than its floor beside a
//! sharp rim (a step's riser, a counterbore's floor over a through hole), which must either
//! build resting on the rim or be refused naming the size that fits; and a round chained over
//! an earlier round's arc, plain, with the straight piece alone, and with the front face split
//! so the first piece gets short.
//!
//! The roll's truth is [`roll_section`] in `suite::truth` (Green's theorem on the section's
//! lines and arcs), checked here against a second derivation by quadrature. Every split row
//! must give what its unsplit row gives (`Expect::Same`). The sharp-rim rows have a body's
//! bounds or a refusal's bounds: which one a row is judged by is settled by running it
//! ([`settled`]), and either way the whole truth applies (I1 and the bounds, or the named
//! size's bounds and I4). The straight piece alone does not go through `suite::run::asks`
//! (which adds the smooth run), so it is judged on its own ([`unchained`]).
//!
//! Not ported: the corner roll-over of `pin_move_pm1_8c.rs`'s "ledge twin" body, which scx
//! keeps `#[ignore]`d there as an open case of its own.
//!
//! Recipes: synthetic, written for scx from the blend-track roll-over rows (plan 3.7) and
//! scx's step prism; the truths are closed forms, never a kernel's output.
//!
//! `KNOWN` measured at scx `59563c0e47a609df98ed7aafd9ad393138411985` (the suite's base on
//! the fork's `blend-suite` branch).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::fmt::Write as _;

use scx_blend::BlendOptions;
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::relations::{self, Known};

use crate::suite::alter::{Alter, apply};
use crate::suite::bodies::{Base, Build, base, block_at, combine, cylinder_at, prism_in};
use crate::suite::judge::{
    CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, any_order, table_n, twice,
};
use crate::suite::run::{Kind, Outcome, ask_of, asks, run, try_edge_at, vol};
use crate::suite::truth::{integral, ring_round, roll_section, straight_round};

// ---- the step and its roll ---------------------------------------------------------------

/// The step prism's length along z.
const L: f64 = 10.0;
/// The strip's width before the rim is rounded.
const W: f64 = 3.0;
/// The rim's round.
const R1: f64 = 2.0;
/// The foot's round: wider than the strip `W − R1` the rim round leaves.
const R: f64 = 1.5;

/// scx's step: a wall at `x = 0` standing on a strip `W` wide, in the x, y plane.
const STEP: [[f64; 2]; 6] = [
    [-10.0, -5.0],
    [W, -5.0],
    [W, 0.0],
    [0.0, 0.0],
    [0.0, 10.0],
    [-10.0, 10.0],
];

/// `body` if its volume is `want` to `1e-10` relative.
fn checked(body: Brep, want: f64, name: &str) -> Result<Brep, String> {
    let v = vol(&body)?;
    // the measure's own accuracy is 1e-12, so leave it room on the curved bodies
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{name} measures {v}, not {want}"));
    }
    Ok(body)
}

fn opts() -> BlendOptions {
    BlendOptions::default()
}

/// `body` blended by `kind` at `size` on the edge through `pick` and its smooth run.
fn blended(body: &Brep, pick: [f64; 3], kind: Kind, size: f64) -> Result<Brep, String> {
    let a = asks(body, &[pick], kind, size)?;
    match run(body, &a, &opts()) {
        Outcome::Built { body, .. } => Ok(body),
        other => Err(other.line()),
    }
}

/// The step: `L` times its profile's area, `(10 + W) · 5 + 10 · 10`.
fn step_volume() -> f64 {
    L * ((10.0 + W) * 5.0 + 100.0)
}

/// The step with its rim rounded `R1`: the spandrel all along the rim.
fn rim_volume() -> f64 {
    step_volume() - straight_round(R1, L)
}

/// The wall's foot rounded `R` after the rim: the ball rolls onto the rim's cylinder and
/// fills the section [`roll_section`] gives (a concave corner, so it is added).
fn roll_volume() -> f64 {
    rim_volume() + L * roll_section(W - R1, R1, R, true)
}

/// The step with its rim rounded `R1`, each stage checked against its closed form.
fn step_rim() -> Result<Brep, String> {
    let step = checked(
        prism_in(&Frame::WORLD, &STEP, L)?,
        step_volume(),
        "the step",
    )?;
    let rim = blended(&step, [W, 0.0, L / 2.0], Kind::Round, R1)
        .map_err(|e| format!("the rim round: {e}"))?;
    checked(rim, rim_volume(), "the rounded rim")
}

/// The point of the rim's cylinder at mid-length at the angle (about the rim's axis,
/// from x) whose cosine and sine are `m / h` and `s / h`, with the Pythagorean triple
/// `(m, s, h) = (m, (m² − 1)/2, (m² + 1)/2)` for an odd `m`: a point on the face at
/// an exactly chosen angle (the point itself is rounded, well inside a pick's reach).
const fn on_rim(m: f64) -> [f64; 3] {
    let h = (m * m + 1.0) / 2.0;
    let s = (m * m - 1.0) / 2.0;
    [W - R1 + R1 * m / h, -R1 + R1 * s / h, L / 2.0]
}

/// The plane through the rim's axis along the direction `(1, k)` (at `atan k` from x),
/// splitting the piece of the rim through `on_rim(m)`. The arc the roll consumes runs from
/// the contact, at `atan2(c_y + R1, R − (W − R1)) ≈ 81.8°`, to the strip at 90°
/// ([`roll_section`]); `k` from 8 to 30 puts the cut between 82.9° and 88.1°, inside it.
const fn through_axis(m: f64, k: f64) -> Alter {
    Alter::Plane {
        face_at: on_rim(m),
        origin: [W - R1, -R1, 0.0],
        normal: [k, -1.0, 0.0],
    }
}

/// A point of the rim at 53.1°, off every cut.
const RIM_AT: [f64; 3] = on_rim(3.0);

/// The wall's foot, at mid-length; low, under the cut of `roll-edge-cut`.
const FOOT: &[[f64; 3]] = &[[0.0, 0.0, L / 2.0]];
const FOOT_LOW: &[[f64; 3]] = &[[0.0, 0.0, 2.0]];
const ROUND_FOOT: &[(&[[f64; 3]], Kind, f64)] = &[(FOOT, Kind::Round, R)];
const ROUND_FOOT_LOW: &[(&[[f64; 3]], Kind, f64)] = &[(FOOT_LOW, Kind::Round, R)];

/// The unsplit roll, the reference of every split row.
const ROLL_REF: &str = "roll-step";

const fn roll(
    id: &'static str,
    alters: &'static [Alter],
    asks: &'static [(&'static [[f64; 3]], Kind, f64)],
) -> CaseN {
    CaseN {
        id,
        body: step_rim,
        alters,
        asks,
        opts,
        expect: Expect::Same { of: ROLL_REF },
        full: true,
    }
}

/// The roll and its splits. The step has 8 faces, 9 with the rim round; the roll consumes
/// the strip and adds its round, so 9 again.
const ROLL: &[CaseN] = &[
    CaseN {
        expect: Expect::Volume {
            mm3: roll_volume,
            faces: 9,
        },
        ..roll(ROLL_REF, &[], ROUND_FOOT)
    },
    roll("roll-rim-strips-1", &[through_axis(3.0, 12.0)], ROUND_FOOT),
    roll(
        "roll-rim-strips-2",
        &[through_axis(3.0, 8.0), through_axis(21.0, 20.0)],
        ROUND_FOOT,
    ),
    roll(
        "roll-rim-strips-3",
        &[
            through_axis(3.0, 8.0),
            through_axis(21.0, 14.0),
            through_axis(31.0, 30.0),
        ],
        ROUND_FOOT,
    ),
    // the flat strip, 0 <= x <= W − R1 = 1, cut along the edge at x = 0.5
    roll(
        "roll-strip-cut",
        &[Alter::Plane {
            face_at: [0.25, 0.0, L / 2.0],
            origin: [0.5, 0.0, 0.0],
            normal: [1.0, 0.0, 0.0],
        }],
        ROUND_FOOT,
    ),
    // the wall cut at y 0.7 and 1.2, below the ball's foot at y = c_y ≈ 1.46
    roll(
        "roll-kept-face-strips",
        &[
            Alter::Plane {
                face_at: [0.0, 5.0, L / 2.0],
                origin: [0.0, 0.7, 0.0],
                normal: [0.0, 1.0, 0.0],
            },
            Alter::Plane {
                face_at: [0.0, 5.0, L / 2.0],
                origin: [0.0, 1.2, 0.0],
                normal: [0.0, 1.0, 0.0],
            },
        ],
        ROUND_FOOT,
    ),
    roll(
        "roll-edge-cut",
        &[Alter::Edge {
            edge_at: [0.0, 0.0, L / 2.0],
            at: [0.0, 0.0, 4.0],
        }],
        ROUND_FOOT_LOW,
    ),
];

/// The seam placements: the rim's seam turned by `(2k + 1)/16` of a turn, `k` in `0..8`.
const SEAMS: u32 = 8;

/// Each split row of [`ROLL`] again with the rim's seam turned first, [`SEAMS`] placements
/// (scx's seam sweep has no split). Built at run time, so their ids and alterations are
/// leaked to be `'static` as a row's are.
fn seam_rows() -> Vec<CaseN> {
    ROLL.iter()
        .filter(|c| !c.alters.is_empty())
        .flat_map(|c| {
            (0..SEAMS).map(move |k| {
                let n = 2 * k + 1;
                let mut alters = vec![Alter::Seam {
                    face_at: RIM_AT,
                    by: f64::from(n) / 16.0,
                }];
                alters.extend_from_slice(c.alters);
                CaseN {
                    id: Box::leak(format!("{}-seam-{n}of16", c.id).into_boxed_str()),
                    alters: Box::leak(alters.into_boxed_slice()),
                    ..*c
                }
            })
        })
        .collect()
}

// ---- a sharp rim beside the floor --------------------------------------------------------

/// The step with a sharp rim: the block `[0, 30] × [0, 20] × [0, 10]` with the block
/// `[0, 30] × [8, 20] × [10, 14]` on it, flush at the back; in the (y, z) section
/// (0,0) (20,0) (20,14) (8,14) (8,10) (0,10), 30 long in x.
fn sharp_step() -> Result<Brep, String> {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("frame")?;
    let body = prism_in(
        &f,
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 14.0],
            [8.0, 14.0],
            [8.0, 10.0],
            [0.0, 10.0],
        ],
        30.0,
    )?;
    checked(body, sharp_step_volume(), "the sharp step")
}

fn sharp_step_volume() -> f64 {
    30.0 * (20.0 * 10.0 + 12.0 * 4.0)
}

/// A round of the step's inside edge fills more as it grows: the region a round of radius
/// `ρ` fills is what no ball of radius `ρ` in the free space reaches, and every ball of a
/// larger radius there is a union of balls of radius `ρ` there. The plain round of 4 (its
/// ball touches the riser at its top) is under the round of 5 however it rests: so the
/// least is the body and `30 A(4)`.
fn sharp_step_lo() -> f64 {
    sharp_step_volume() + straight_round(4.0, 30.0)
}

/// The round of 5 fills nothing outside its ball's square `5 × 5` in the corner.
fn sharp_step_hi() -> f64 {
    sharp_step_volume() + 30.0 * 25.0
}

/// The plate `40 × 40 × 12` with a counterbore of radius 8, 4 deep, over a through hole of
/// radius 5, both about (20, 20): the counterbore's floor is 3 wide.
fn counterbore() -> Result<Brep, String> {
    let plate = block_at([0.0; 3], [40.0, 40.0, 12.0])?;
    let bored = combine(
        &plate,
        &cylinder_at([20.0, 20.0, 8.0], 8.0, 5.0)?,
        BooleanOp::Subtract,
    )?;
    let body = combine(
        &bored,
        &cylinder_at([20.0, 20.0, -1.0], 5.0, 14.0)?,
        BooleanOp::Subtract,
    )?;
    checked(body, counterbore_volume(), "the counterbore")
}

fn counterbore_volume() -> f64 {
    40.0 * 40.0 * 12.0 - PI * 64.0 * 4.0 - PI * 25.0 * 8.0
}

/// As [`sharp_step_lo`]: the plain round of 3 (its ball touches the floor on the hole's
/// rim) is under the round of 3.5. Its spandrel lies inside the counterbore's radius, its
/// centroid `c(3)` from the wall toward the axis: Pappus, `2π (8 − c(3)) A(3)`.
fn counterbore_lo() -> f64 {
    // `convex` picks the spandrel's side of the wall (toward the axis), as on a convex rim
    counterbore_volume() + ring_round(8.0, 3.0, true, 2.0 * PI)
}

/// The round of 3.5 fills nothing outside the ring between the hole's radius and the
/// counterbore's, 3.5 high above the floor.
fn counterbore_hi() -> f64 {
    counterbore_volume() + PI * (64.0 - 25.0) * 3.5
}

/// Every plain round up to the riser's height builds (its ball touches the riser below its
/// top), so a named size is at least one step of I4 (`1e-2`) under the 4 high riser.
fn under_riser() -> f64 {
    4.0 - 1e-2
}

fn riser() -> f64 {
    4.0
}

/// As [`under_riser`], for the counterbore's floor 3 wide.
fn under_floor() -> f64 {
    3.0 - 1e-2
}

fn floor() -> f64 {
    3.0
}

/// The step's inside edge, at mid-length; the counterbore's foot, at its +y point (off the
/// seam of the cylinder, which lies at +x).
const STEP_EDGE: &[[f64; 3]] = &[[15.0, 8.0, 10.0]];
const BORE_FOOT: &[[f64; 3]] = &[[20.0, 28.0, 8.0]];

/// A sharp-rim row: its form as a body's bounds, and the refusal it is judged by instead
/// when scx refuses it ([`settled`]).
const SHARP: &[(CaseN, Expect)] = &[
    (
        CaseN {
            id: "roll-sharp-rim-step",
            body: sharp_step,
            alters: &[],
            asks: &[(STEP_EDGE, Kind::Round, 5.0)],
            opts,
            expect: Expect::Bounds {
                lo: sharp_step_lo,
                hi: sharp_step_hi,
            },
            full: true,
        },
        Expect::Refused {
            at_least: under_riser,
            at_most: riser,
        },
    ),
    (
        CaseN {
            id: "roll-sharp-rim-counterbore",
            body: counterbore,
            alters: &[],
            asks: &[(BORE_FOOT, Kind::Round, 3.5)],
            opts,
            expect: Expect::Bounds {
                lo: counterbore_lo,
                hi: counterbore_hi,
            },
            full: true,
        },
        Expect::Refused {
            at_least: under_floor,
            at_most: floor,
        },
    ),
];

/// `row` judged by `refused` when it is refused, else by its own expectation: a row whose
/// truth is "builds within these bounds, or is refused naming a size within those".
fn settled(row: &CaseN, refused: Expect) -> CaseN {
    let refuses = (row.body)()
        .and_then(|b| apply(&b, row.alters))
        .and_then(|b| {
            let mut a = Vec::new();
            for &(picks, kind, size) in row.asks {
                a.extend(asks(&b, picks, kind, size)?);
            }
            Ok(matches!(
                run(&b, &a, &(row.opts)()),
                Outcome::Refused { .. }
            ))
        });
    if refuses == Ok(true) {
        CaseN {
            expect: refused,
            ..*row
        }
    } else {
        *row
    }
}

// ---- over an earlier round ---------------------------------------------------------------

/// [`Base::Chain`]: the box with its upright edge through (0, 0, 10) rounded r 5.
fn chain_body() -> Result<Brep, String> {
    base(Base::Chain, Build::Direct)
}

/// The top front edge rounded 3 with its run: the front edge (x 5 to 40, 35 long), the
/// earlier round's top arc (a quarter circle of radius 5) and the left edge (y 5 to 30,
/// 25 long). The straight parts take `60 A(3)`; on the arc the round is between the top
/// plane and the convex cylinder of radius 5, its spandrel's centroid `c(3)` inside it, so
/// a quarter turn of Pappus, `(π/2)(5 − c(3)) A(3)`. Both straight ends meet square faces.
fn chain_round_volume() -> f64 {
    Base::Chain.volume() - straight_round(3.0, 60.0) - ring_round(5.0, 3.0, true, PI / 2.0)
}

/// The straight front piece alone: `35 A(3)`, ended by a plane cap at x = 5 where the arc
/// runs on.
fn unchained_volume() -> f64 {
    Base::Chain.volume() - straight_round(3.0, 35.0)
}

const FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const ROUND_FRONT: &[(&[[f64; 3]], Kind, f64)] = &[(FRONT, Kind::Round, 3.0)];
const CHAIN_REF: &str = "chain-over-earlier-round";

/// The front face split square to x at `x`: the front edge's first piece, from the arc's
/// end at x = 5, gets short.
const fn front_cut(x: f64) -> Alter {
    Alter::Plane {
        face_at: [20.0, 0.0, 10.0],
        origin: [x, 0.0, 0.0],
        normal: [1.0, 0.0, 0.0],
    }
}

const fn chained(id: &'static str, alters: &'static [Alter]) -> CaseN {
    CaseN {
        id,
        body: chain_body,
        alters,
        asks: ROUND_FRONT,
        opts,
        expect: Expect::Same { of: CHAIN_REF },
        full: true,
    }
}

/// The chained round and its short first pieces. The box's 6 faces and the earlier round,
/// with the three pieces of the new round (two cylinders and a torus): 10.
const CHAIN: &[CaseN] = &[
    CaseN {
        expect: Expect::Volume {
            mm3: chain_round_volume,
            faces: 10,
        },
        ..chained(CHAIN_REF, &[])
    },
    chained("chain-short-piece-25", &[front_cut(25.0)]),
    chained("chain-short-piece-6", &[front_cut(6.0)]),
    chained("chain-short-piece-5.1", &[front_cut(5.1)]),
    chained("chain-short-piece-5.01", &[front_cut(5.01)]),
];

const UNCHAINED: &str = "chain-over-earlier-round-unchained";

/// The front edge alone (not its run), judged with the suite's judges: I1, I2 against
/// [`unchained_volume`] and 9 faces (the box's 6, the earlier round, the new round and its
/// cap), I6 and I7.
fn unchained() -> Tally {
    let mut tally = Tally::new(KNOWN);
    let prepared = chain_body().and_then(|b| {
        let a = ask_of(&b, vec![try_edge_at(&b, FRONT[0])?], Kind::Round, 3.0)?;
        Ok((b, vec![a]))
    });
    let (b, a) = match prepared {
        Ok(x) => x,
        Err(e) => {
            tally.judge(UNCHAINED, Verdict::new(Class::NotJudged, e));
            return tally;
        }
    };
    let out = run(&b, &a, &opts());
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
    }
    let mut v = against_truth(
        &out,
        &Expect::Volume {
            mm3: unchained_volume,
            faces: 9,
        },
    );
    if out.body().is_some() {
        tally.count(Invariant::Truth, v.class.passes());
    }
    let d = twice(&b, &a, &opts());
    tally.count(Invariant::Determinism, d.is_ok());
    let o = any_order(&b, &a, &opts());
    if !matches!(o, relations::Outcome::NotJudged(_)) {
        tally.count(Invariant::Order, !o.is_broken());
    }
    for e in [d.err(), o.is_broken().then(|| o.to_string())]
        .into_iter()
        .flatten()
    {
        if v.class.passes() {
            v = Verdict::new(Class::Defect, e);
        } else {
            let _ = write!(v.why, "; {e}");
        }
    }
    tally.judge(UNCHAINED, v);
    tally
}

// ---- the table -----------------------------------------------------------------------------

/// The family's table rows, for the sized-refusal sweep (SX-05's `SWEEP` lists family R
/// when it is wired in) and the report (SX-27). The sharp-rim rows come in their bounds form: the tests judge them by
/// [`settled`], so a report reads [`tallies`] for the verdicts. The straight piece alone is
/// not a table row (`suite::run::asks` would add its run).
pub(crate) fn cases() -> Vec<CaseN> {
    ROLL.iter()
        .copied()
        .chain(seam_rows())
        .chain(SHARP.iter().map(|s| s.0))
        .chain(CHAIN.iter().copied())
        .collect()
}

/// Cases scx does not meet at the commit in the module doc.
const KNOWN: &[Known] = &[
    Known {
        case: "roll-rim-strips-*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the overflow is not built, the chain is concave (`RollWhy::Concave`): with a support split in the band, the roll the unsplit body builds is refused by the crease trim, which does not take a concave chain yet; the reference builds",
        row: "R/roll-rim-strips",
    },
    Known {
        case: "roll-strip-cut*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the overflow is not built, the chain is concave (`RollWhy::Concave`): with a support split in the band, the roll the unsplit body builds is refused by the crease trim, which does not take a concave chain yet; the reference builds",
        row: "R/roll-strip-cut",
    },
    Known {
        case: "roll-kept-face-strips*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the overflow is not built, the chain is concave (`RollWhy::Concave`): with a support split in the band, the roll the unsplit body builds is refused by the crease trim, which does not take a concave chain yet; the reference builds",
        row: "R/roll-kept-face-strips",
    },
    Known {
        case: "roll-edge-cut*",
        cause: "differs from unsplit: unsupported blend_unrolled (BL16): the overflow is not built, the chain is concave (`RollWhy::Concave`): with a support split in the band, the roll the unsplit body builds is refused by the crease trim, which does not take a concave chain yet; the reference builds",
        row: "R/roll-edge-cut",
    },
    Known {
        case: "chain-short-piece-6",
        cause: "differs from unsplit: 11 faces once healed against 10, the volume the same: the front round comes in two cylinder faces, one per piece of the cut edge, whose frames differ in the last bits of their origin, so the heal does not merge them",
        row: "R/chain-short-piece",
    },
    Known {
        case: "chain-short-piece-5.01",
        cause: "differs from unsplit: 11 faces once healed against 10, the volume the same: the front round comes in two cylinder faces, one per piece of the cut edge, whose frames differ in the last bits of their origin, so the heal does not merge them",
        row: "R/chain-short-piece",
    },
    Known {
        case: "chain-over-earlier-round-unchained",
        cause: "wrong: volume off by -1.802e-4 relative (23820.806 against 23825.100): the round on the front edge alone is not capped at x = 5, where the earlier round's arc runs on (scx's own BL10 rule, `tests/end.rs` and `corner::Cap`, caps at the plane through the vertex); its cylinder runs on past the vertex to x = 0.42 and cuts into the earlier round, 8 faces and no cap",
        row: "R/chain-over-earlier-round-unchained",
    },
];

// ---- the tests ---------------------------------------------------------------------------

fn roll_splits() -> Tally {
    let mut tally = Tally::new(KNOWN);
    table_n(ROLL, |_| true, &mut tally);
    tally
}

fn roll_seams() -> Tally {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = ROLL.iter().copied().chain(seam_rows()).collect();
    table_n(&rows, |c| c.id.contains("-seam-"), &mut tally);
    tally
}

fn sharp_rims() -> Tally {
    let mut tally = Tally::new(KNOWN);
    let rows: Vec<CaseN> = SHARP.iter().map(|(c, r)| settled(c, *r)).collect();
    table_n(&rows, |_| true, &mut tally);
    tally
}

/// The chain rows, each its own test: a chained round over the torus is a few seconds of
/// blends, and each row runs five (I6 and I7).
const CHAIN_TESTS: [&str; 5] = [
    CHAIN_REF,
    "chain-short-piece-25",
    "chain-short-piece-6",
    "chain-short-piece-5.1",
    "chain-short-piece-5.01",
];

fn chains(id: &str) -> Tally {
    assert!(CHAIN.iter().any(|c| c.id == id), "no chain row {id}");
    let mut tally = Tally::new(KNOWN);
    table_n(CHAIN, |c| c.id == id, &mut tally);
    tally
}

/// Every test's tally, as its test runs it: what the hand-over report reads for family R.
#[allow(dead_code, reason = "read by the suite's report (SX-27)")]
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    vec![
        ("roll-over: split supports", roll_splits()),
        ("roll-over: seams with a split", roll_seams()),
        ("roll-over: sharp rims", sharp_rims()),
    ]
    .into_iter()
    .chain(CHAIN_TESTS.map(|id| (id, chains(id))))
    .chain([("roll-over: the straight piece alone", unchained())])
    .collect()
}

fn finish(tally: &Tally, name: &str) {
    let report = tally.report(name);
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

#[test]
fn a_round_rolls_onto_a_rounded_rim_however_the_rim_the_strip_and_the_wall_are_split() {
    finish(&roll_splits(), "roll-over: split supports");
}

#[test]
fn a_round_rolls_onto_a_rounded_rim_wherever_the_rim_s_seam_lies_with_a_split_in_place() {
    finish(&roll_seams(), "roll-over: seams with a split");
}

#[test]
fn a_round_wider_than_its_floor_rests_on_the_sharp_rim_or_names_the_size_that_fits() {
    finish(&sharp_rims(), "roll-over: sharp rims");
}

#[test]
fn a_round_runs_on_over_an_earlier_round_s_arc() {
    let id = CHAIN_TESTS[0];
    finish(&chains(id), id);
}

#[test]
fn a_round_runs_on_over_an_earlier_round_from_a_first_piece_cut_at_25() {
    let id = CHAIN_TESTS[1];
    finish(&chains(id), id);
}

#[test]
fn a_round_runs_on_over_an_earlier_round_from_a_first_piece_cut_at_6() {
    let id = CHAIN_TESTS[2];
    finish(&chains(id), id);
}

#[test]
fn a_round_runs_on_over_an_earlier_round_from_a_first_piece_cut_at_5_1() {
    let id = CHAIN_TESTS[3];
    finish(&chains(id), id);
}

#[test]
fn a_round_runs_on_over_an_earlier_round_from_a_first_piece_cut_at_5_01() {
    let id = CHAIN_TESTS[4];
    finish(&chains(id), id);
}

#[test]
fn a_round_on_the_straight_piece_alone_ends_on_a_cap_at_the_earlier_round() {
    finish(&unchained(), "roll-over: the straight piece alone");
}

#[test]
fn the_roll_over_closed_form_agrees_with_a_second_derivation() {
    let close = |a: f64, b: f64, what: &str| {
        assert!(
            (a - b).abs() <= 1e-12 * b.abs().max(1.0),
            "{what}: {a} != {b}"
        );
    };
    // the changed section as the area between the rim's side and the ball's side, by
    // quadrature over x from the wall to the contact T: on the rim's side the strip (y = 0)
    // to x = a, then the rim's arc; on the ball's side its arc, with x = r + r cos θ so the
    // integrand stays smooth where the arc meets the wall
    for (a, r1, r, outside) in [
        (1.0, 2.0, 1.5, true),
        (1.0, 2.0, 1.1, true),
        (1.0, 2.0, 3.0, true),
        (1.0, 1.0, 2.0, true),
        (1.0, 2.0, 1.4, false),
        (1.0, 3.0, 1.8, false),
    ] {
        let reach: f64 = if outside { r1 + r } else { r1 - r };
        let cy = -r1 + (reach * reach - (r - a) * (r - a)).sqrt();
        let t = fmath::atan2(cy + r1, r - a);
        let xt = a + r1 * fmath::cos(t);
        // the contact is one point of both circles: outside it lies back toward the rim's
        // axis from the ball's centre, inside away from it
        let toward = if outside { -1.0 } else { 1.0 };
        close(xt, r + toward * r * fmath::cos(t), "the contact");
        let rim_side = integral(|x| -r1 + (r1 * r1 - (x - a) * (x - a)).sqrt(), a, xt);
        let (from, to) = if outside { (-PI, t - PI) } else { (PI, t) };
        let ball_side = integral(
            |th| (cy + r * fmath::sin(th)) * (-r * fmath::sin(th)),
            from,
            to,
        );
        close(
            (ball_side - rim_side).abs(),
            roll_section(a, r1, r, outside),
            &format!("{a} {r1} {r} {outside}"),
        );
    }
    // the bounds of the sharp-rim rows are ordered
    assert!(sharp_step_lo() < sharp_step_hi());
    assert!(counterbore_lo() < counterbore_hi());
}

#[test]
fn every_row_is_in_a_test_and_every_known_entry_covers_a_case() {
    let ids: Vec<&str> = cases().iter().map(|c| c.id).chain([UNCHAINED]).collect();
    let mut seen = std::collections::BTreeSet::new();
    for id in &ids {
        assert!(seen.insert(*id), "{id} is in the table twice");
    }
    for c in CHAIN {
        assert!(CHAIN_TESTS.contains(&c.id), "{} is in no test", c.id);
    }
    // every known entry covers a row: by id rather than by each tally's `used`, which comes to
    // the same here (every id runs in exactly one test, and no two entries cover one id) and
    // runs no blend; each test fails on an entry its rows leave stale
    let unused: Vec<&str> = KNOWN
        .iter()
        .filter(|k| !ids.iter().any(|id| k.covers(id)))
        .map(|k| k.case)
        .collect();
    assert!(
        unused.is_empty(),
        "known entries that cover no case: {unused:?}"
    );
}
