// Written for solidcorex. Apache-2.0.
//! Family A of the blend suite: the axes grid. One slanted face split, run against its own
//! unsplit run over every combination of five kinds (round, G2 round, equal chamfer,
//! two-distance chamfer, linear radius law), three ends (open, a Join with one more edge, a
//! corner of three edges), two supports (plane, cylinder) and two sizes: 60 cells, each run
//! unsplit and split, 120 rows. Synthetic; from the blend-track experiment's item 2 grid, with
//! its recipe fixes applied: picks off seam vertices, and the cylinder's split kept 20 from
//! either end face, so it puts no split vertex at the round's End.
//!
//! - **Plane:** [`Base::Box`], its top split by the plane through (0, 2, 0) with normal
//!   (−0.1, 1, 0), which crosses the front top edge's rail (y = size) partway: at x = 20 for
//!   size 4, x = 5 for 2.5. A law's rail runs from 0.75 to 1.25 of the size, which the line
//!   through (0, 2, 0) misses at 2.5, so the law cells take the plane through (0, 1.5, 0)
//!   (crossings at x = 30 and x = 5.45). As in the experiment, the split line ends on the left
//!   top edge at y = 2 (1.5 for a law), inside the band, so each plane split also puts a split
//!   vertex at the open End and cuts the left top edge there (and, at a corner, the right top
//!   edge at y = 6, 5.5 for a law, the third picked edge). Open picks the front top edge
//!   (20, 0, 20); Join adds the upright edge (40, 0, 10); corner adds the top edge
//!   (40, 15, 20) as well. Sizes 4 and 2.5.
//! - **Cylinder:** [`Base::FlatCyl`], its curved face split by the plane through (0, 0, 20)
//!   with normal (0.02, 0, 1). The wall is open, so the cut is an ellipse arc from upright edge
//!   to upright edge, at z 19.84 on both: it crosses the picked edge's rail once and cuts the
//!   picked edge itself in two there, so the split asks the blend on two edge pieces. Open
//!   picks the upright edge between the flat and the wall (8, √161, 20); Join adds the flat's
//!   top edge (8, 0, 40); corner adds the top rim (0, 15, 40) as well. Sizes 3 and 2.
//! - **Kinds:** a two-distance chamfer takes 0.625 of the size as its second distance, its
//!   first on the face each edge has in the direction (−0.1, 1, 0) (plane) or (−0.6, 0.4, −1)
//!   (cylinder); `run::asks` asks the edges one ask per such face, so the pieces of a split
//!   face are separate asks. A law runs linearly from 0.75 to 1.25 of the size along each
//!   picked run from its least end; it takes one run per ask, so a Join or corner law is one
//!   ask per edge.
//!
//! **Truths.** Unsplit: on the plane's open end the closed forms (`24000 − 40 A(s)`,
//! `24000 − 20 s²`, `24000 − 40 · s · 0.625 s / 2`, and for the law
//! `24000 − (1 − π/4) ∫₀⁴⁰ r(x)² dx`); on the cylinder's open end, a round's section is the
//! fillet of the line and the circle in the plane z = const ([`flat_wall_round`]), so the round
//! is that area times 40, and the law its integral along the edge. Every other unsplit cell
//! is bounded: the body less the square prisms of the largest size along each picked edge,
//! and the body. Split: the same as the unsplit cell (I3). No number here comes from a
//! kernel's output.
//!
//! The report adds the experiment's table: split cells that differ from a passing unsplit
//! cell, by the number of axes away from (round, open, plane). On solidcore at ops level the
//! rates were 0 %, 43 %, 73 % and 100 %.
//!
//! `KNOWN` was measured at scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (main, 2026-12-05).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;
use std::fmt::Write as _;

use scx_blend::BlendOptions;
use scx_brep::Brep;
use scx_num::fmath;
use scx_testkit::relations::Known;

use crate::suite::alter::Alter;
use crate::suite::bodies::{Base, Build, base};
use crate::suite::judge::{CaseN, Expect, Tally, table_n};
use crate::suite::run::Kind;
use crate::suite::truth::{integral, straight_chamfer, straight_round};

// ---------------------------------------------------------------------------------------
// Closed forms

/// A size given in micrometres (const generics take no `f64`), in mm.
fn um(x: u32) -> f64 {
    f64::from(x) / 1000.0
}

/// The flat's offset from the axis and the cylinder's radius.
const FLAT: f64 = 8.0;
const RADIUS: f64 = 15.0;

/// The area a round of radius `s` takes off the corner between the line `x = 8` and the circle
/// of radius 15 about the origin, the material inside both (the section of
/// [`Base::FlatCyl`]'s upright edge, an interior angle of `π − acos(8/15)`).
///
/// The round's centre `C = (8 − s, y_c)` lies `s` inside both: `|C| = 15 − s`. It touches the
/// line at `T₁ = (8, y_c)` and the circle at `T₂ = 15 C / |C|`. The region bounded by `C`,
/// `T₁`, the corner `P = (8, √161)`, the circle from `P` to `T₂`, and back to `C` is the
/// quadrilateral `C T₁ P T₂` (shoelace) plus the circle's segment over the chord `P T₂`,
/// `R²/2 (φ − sin φ)` with `φ` the angle from `P` to `T₂` about the axis. The round's sector
/// at `C`, from `T₁` (direction 0) to `T₂` (direction `θ_C`, `C`'s own angle), is
/// `s² θ_C / 2`; what is taken is the region less the sector.
fn flat_wall_round(s: f64) -> f64 {
    let h = (RADIUS * RADIUS - FLAT * FLAT).sqrt();
    let (xc, inner) = (FLAT - s, RADIUS - s);
    let yc = (inner * inner - xc * xc).sqrt();
    let theta_c = fmath::atan2(yc, xc);
    let phi = theta_c - fmath::atan2(h, FLAT);
    let k = RADIUS / inner;
    let quad = [[xc, yc], [FLAT, yc], [FLAT, h], [xc * k, yc * k]];
    let twice: f64 = (0..4)
        .map(|i| {
            let (a, b) = (quad[i], quad[(i + 1) % 4]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum();
    let segment = RADIUS * RADIUS / 2.0 * (phi - fmath::sin(phi));
    twice.abs() / 2.0 + segment - s * s * theta_c / 2.0
}

/// The law's radius at `t` of the way along its run: `s (0.75 + 0.5 t)`.
fn law_at(s: f64, t: f64) -> f64 {
    s * (0.75 + 0.5 * t)
}

fn box_volume() -> f64 {
    Base::Box.volume()
}

fn flatcyl_volume() -> f64 {
    Base::FlatCyl.volume()
}

fn box_round<const S: u32>() -> f64 {
    box_volume() - straight_round(um(S), 40.0)
}

fn box_chamfer<const S: u32>() -> f64 {
    box_volume() - straight_chamfer(um(S), um(S), 40.0)
}

fn box_chamfer2<const S: u32>() -> f64 {
    box_volume() - straight_chamfer(um(S), 0.625 * um(S), 40.0)
}

/// A radius law between square planes whose section is the round of its local radius:
/// `(1 − π/4) ∫₀⁴⁰ r(x)² dx`.
fn box_law<const S: u32>() -> f64 {
    let r = |x: f64| law_at(um(S), x / 40.0);
    box_volume() - (1.0 - PI / 4.0) * integral(|x| r(x) * r(x), 0.0, 40.0)
}

/// The flat and the wall are both straight along z and the end faces square to it, so the
/// round's section is [`flat_wall_round`] all along the 40 of the edge.
fn cyl_round<const S: u32>() -> f64 {
    flatcyl_volume() - 40.0 * flat_wall_round(um(S))
}

/// As [`cyl_round`] with the local radius of the law in each section.
fn cyl_law<const S: u32>() -> f64 {
    flatcyl_volume() - integral(|z| flat_wall_round(law_at(um(S), z / 40.0)), 0.0, 40.0)
}

/// The length of the edges an end picks on [`Base::Box`]: the front top edge 40, the upright
/// edge 20, the right top edge 30.
fn box_picked(end: u8) -> f64 {
    [40.0, 60.0, 90.0][usize::from(end)]
}

/// The same on [`Base::FlatCyl`]: the upright edge 40, the flat's top edge `2 √161`, the top
/// rim `15 (2π − 2 acos(8/15))`.
fn cyl_picked(end: u8) -> f64 {
    let top = 2.0 * 161f64.sqrt();
    let rim = RADIUS * (2.0 * PI - 2.0 * fmath::acos(FLAT / RADIUS));
    [40.0, 40.0 + top, 40.0 + top + rim][usize::from(end)]
}

/// The body less the square prisms of side `S · K / 100` along each edge `END` picks: no
/// blend of that largest size reaches further from its edge on either face.
fn box_lo<const S: u32, const K: u32, const END: u8>() -> f64 {
    let w = um(S) * f64::from(K) / 100.0;
    box_volume() - w * w * box_picked(END)
}

fn cyl_lo<const S: u32, const K: u32, const END: u8>() -> f64 {
    let w = um(S) * f64::from(K) / 100.0;
    flatcyl_volume() - w * w * cyl_picked(END)
}

// ---------------------------------------------------------------------------------------
// The grid

fn box_body() -> Result<Brep, String> {
    base(Base::Box, Build::Direct)
}

fn flatcyl_body() -> Result<Brep, String> {
    base(Base::FlatCyl, Build::Direct)
}

/// √161: where the flat meets the wall.
const EDGE_Y: f64 = 12.688_577_540_449_52;

const BOX_FRONT: &[[f64; 3]] = &[[20.0, 0.0, 20.0]];
const BOX_UPRIGHT: &[[f64; 3]] = &[[40.0, 0.0, 10.0]];
const BOX_RIGHT: &[[f64; 3]] = &[[40.0, 15.0, 20.0]];
const BOX_JOIN: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [40.0, 0.0, 10.0]];
const BOX_CORNER: &[[f64; 3]] = &[[20.0, 0.0, 20.0], [40.0, 0.0, 10.0], [40.0, 15.0, 20.0]];

const CYL_UPRIGHT: &[[f64; 3]] = &[[FLAT, EDGE_Y, 20.0]];
const CYL_TOP: &[[f64; 3]] = &[[FLAT, 0.0, 40.0]];
const CYL_RIM: &[[f64; 3]] = &[[0.0, 15.0, 40.0]];
const CYL_JOIN: &[[f64; 3]] = &[[FLAT, EDGE_Y, 20.0], [FLAT, 0.0, 40.0]];
const CYL_CORNER: &[[f64; 3]] = &[[FLAT, EDGE_Y, 20.0], [FLAT, 0.0, 40.0], [0.0, 15.0, 40.0]];

const ROUND: Kind = Kind::Round;
const G2: Kind = Kind::G2;
const CHAMFER: Kind = Kind::Chamfer;
const LAW: Kind = Kind::Law {
    from: 0.75,
    to: 1.25,
};
/// The first distance on the top for a top edge, on the right face for the upright edge.
const BOX_CHAMFER2: Kind = Kind::Chamfer2 {
    second: 0.625,
    along: [-0.1, 1.0, 0.0],
};
/// The first distance on the wall for the upright edge (the direction runs nearly along the
/// wall there) and the rim, on the flat for its top edge.
const CYL_CHAMFER2: Kind = Kind::Chamfer2 {
    second: 0.625,
    along: [-0.6, 0.4, -1.0],
};

/// The split of the plane cells: across the top, `y = 2 + 0.1 x`, crossing the rail y = s at
/// x = 10 (s − 2).
const PLANE_SLANT: &[Alter] = &[Alter::Plane {
    face_at: [20.0, 15.0, 20.0],
    origin: [0.0, 2.0, 0.0],
    normal: [-0.1, 1.0, 0.0],
}];

/// The split of the plane law cells, `y = 1.5 + 0.1 x`: it crosses the law's rail
/// `y = s (0.75 + 0.5 x / 40)` inside the edge at both sizes.
const PLANE_LAW_SLANT: &[Alter] = &[Alter::Plane {
    face_at: [20.0, 15.0, 20.0],
    origin: [0.0, 1.5, 0.0],
    normal: [-0.1, 1.0, 0.0],
}];

/// The split of every cylinder cell: round the wall at z = 20 − 0.02 x, from the upright edge
/// at z 19.84 to the other at the same height, 20 from either end face.
const CYL_SLANT: &[Alter] = &[Alter::Plane {
    face_at: [-15.0, 0.0, 20.0],
    origin: [0.0, 0.0, 20.0],
    normal: [0.02, 0.0, 1.0],
}];

/// The cells: each line is one cell, its unsplit row (`id`) and its split row (`id-slant`,
/// the same as `id`).
macro_rules! cells {
    ($($id:literal: $body:ident, $alters:ident, $asks:expr, $expect:expr;)*) => {
        const CELLS: &[CaseN] = &[$(
            CaseN {
                id: $id,
                body: $body,
                alters: &[],
                asks: $asks,
                opts: BlendOptions::default,
                expect: $expect,
                full: true,
            },
            CaseN {
                id: concat!($id, "-slant"),
                body: $body,
                alters: $alters,
                asks: $asks,
                opts: BlendOptions::default,
                expect: Expect::Same { of: $id },
                full: true,
            },
        )*];
    };
}

cells! {
    "box-open-round-4": box_body, PLANE_SLANT, &[(BOX_FRONT, ROUND, 4.0)],
        Expect::Volume { mm3: box_round::<4000>, faces: 7 };
    "box-open-round-2.5": box_body, PLANE_SLANT, &[(BOX_FRONT, ROUND, 2.5)],
        Expect::Volume { mm3: box_round::<2500>, faces: 7 };
    "box-open-g2-4": box_body, PLANE_SLANT, &[(BOX_FRONT, G2, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 0>, hi: box_volume };
    "box-open-g2-2.5": box_body, PLANE_SLANT, &[(BOX_FRONT, G2, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 0>, hi: box_volume };
    "box-open-chamfer-4": box_body, PLANE_SLANT, &[(BOX_FRONT, CHAMFER, 4.0)],
        Expect::Volume { mm3: box_chamfer::<4000>, faces: 7 };
    "box-open-chamfer-2.5": box_body, PLANE_SLANT, &[(BOX_FRONT, CHAMFER, 2.5)],
        Expect::Volume { mm3: box_chamfer::<2500>, faces: 7 };
    "box-open-chamfer2-4": box_body, PLANE_SLANT, &[(BOX_FRONT, BOX_CHAMFER2, 4.0)],
        Expect::Volume { mm3: box_chamfer2::<4000>, faces: 7 };
    "box-open-chamfer2-2.5": box_body, PLANE_SLANT, &[(BOX_FRONT, BOX_CHAMFER2, 2.5)],
        Expect::Volume { mm3: box_chamfer2::<2500>, faces: 7 };
    "box-open-law-4": box_body, PLANE_LAW_SLANT, &[(BOX_FRONT, LAW, 4.0)],
        Expect::Volume { mm3: box_law::<4000>, faces: 7 };
    "box-open-law-2.5": box_body, PLANE_LAW_SLANT, &[(BOX_FRONT, LAW, 2.5)],
        Expect::Volume { mm3: box_law::<2500>, faces: 7 };

    "box-join-round-4": box_body, PLANE_SLANT, &[(BOX_JOIN, ROUND, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 1>, hi: box_volume };
    "box-join-round-2.5": box_body, PLANE_SLANT, &[(BOX_JOIN, ROUND, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 1>, hi: box_volume };
    "box-join-g2-4": box_body, PLANE_SLANT, &[(BOX_JOIN, G2, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 1>, hi: box_volume };
    "box-join-g2-2.5": box_body, PLANE_SLANT, &[(BOX_JOIN, G2, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 1>, hi: box_volume };
    "box-join-chamfer-4": box_body, PLANE_SLANT, &[(BOX_JOIN, CHAMFER, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 1>, hi: box_volume };
    "box-join-chamfer-2.5": box_body, PLANE_SLANT, &[(BOX_JOIN, CHAMFER, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 1>, hi: box_volume };
    "box-join-chamfer2-4": box_body, PLANE_SLANT, &[(BOX_JOIN, BOX_CHAMFER2, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 1>, hi: box_volume };
    "box-join-chamfer2-2.5": box_body, PLANE_SLANT, &[(BOX_JOIN, BOX_CHAMFER2, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 1>, hi: box_volume };
    "box-join-law-4": box_body, PLANE_LAW_SLANT,
        &[(BOX_FRONT, LAW, 4.0), (BOX_UPRIGHT, LAW, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 125, 1>, hi: box_volume };
    "box-join-law-2.5": box_body, PLANE_LAW_SLANT,
        &[(BOX_FRONT, LAW, 2.5), (BOX_UPRIGHT, LAW, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 125, 1>, hi: box_volume };

    "box-corner-round-4": box_body, PLANE_SLANT, &[(BOX_CORNER, ROUND, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 2>, hi: box_volume };
    "box-corner-round-2.5": box_body, PLANE_SLANT, &[(BOX_CORNER, ROUND, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 2>, hi: box_volume };
    "box-corner-g2-4": box_body, PLANE_SLANT, &[(BOX_CORNER, G2, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 2>, hi: box_volume };
    "box-corner-g2-2.5": box_body, PLANE_SLANT, &[(BOX_CORNER, G2, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 2>, hi: box_volume };
    "box-corner-chamfer-4": box_body, PLANE_SLANT, &[(BOX_CORNER, CHAMFER, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 2>, hi: box_volume };
    "box-corner-chamfer-2.5": box_body, PLANE_SLANT, &[(BOX_CORNER, CHAMFER, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 2>, hi: box_volume };
    "box-corner-chamfer2-4": box_body, PLANE_SLANT, &[(BOX_CORNER, BOX_CHAMFER2, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 100, 2>, hi: box_volume };
    "box-corner-chamfer2-2.5": box_body, PLANE_SLANT, &[(BOX_CORNER, BOX_CHAMFER2, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 100, 2>, hi: box_volume };
    "box-corner-law-4": box_body, PLANE_LAW_SLANT,
        &[(BOX_FRONT, LAW, 4.0), (BOX_UPRIGHT, LAW, 4.0), (BOX_RIGHT, LAW, 4.0)],
        Expect::Bounds { lo: box_lo::<4000, 125, 2>, hi: box_volume };
    "box-corner-law-2.5": box_body, PLANE_LAW_SLANT,
        &[(BOX_FRONT, LAW, 2.5), (BOX_UPRIGHT, LAW, 2.5), (BOX_RIGHT, LAW, 2.5)],
        Expect::Bounds { lo: box_lo::<2500, 125, 2>, hi: box_volume };

    "flatcyl-open-round-3": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, ROUND, 3.0)],
        Expect::Volume { mm3: cyl_round::<3000>, faces: 5 };
    "flatcyl-open-round-2": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, ROUND, 2.0)],
        Expect::Volume { mm3: cyl_round::<2000>, faces: 5 };
    "flatcyl-open-g2-3": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, G2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-g2-2": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, G2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-chamfer-3": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, CHAMFER, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-chamfer-2": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, CHAMFER, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-chamfer2-3": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, CYL_CHAMFER2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-chamfer2-2": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, CYL_CHAMFER2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 0>, hi: flatcyl_volume };
    "flatcyl-open-law-3": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, LAW, 3.0)],
        Expect::Volume { mm3: cyl_law::<3000>, faces: 5 };
    "flatcyl-open-law-2": flatcyl_body, CYL_SLANT, &[(CYL_UPRIGHT, LAW, 2.0)],
        Expect::Volume { mm3: cyl_law::<2000>, faces: 5 };

    "flatcyl-join-round-3": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, ROUND, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-round-2": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, ROUND, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-g2-3": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, G2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-g2-2": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, G2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-chamfer-3": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, CHAMFER, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-chamfer-2": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, CHAMFER, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-chamfer2-3": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, CYL_CHAMFER2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-chamfer2-2": flatcyl_body, CYL_SLANT, &[(CYL_JOIN, CYL_CHAMFER2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 1>, hi: flatcyl_volume };
    "flatcyl-join-law-3": flatcyl_body, CYL_SLANT,
        &[(CYL_UPRIGHT, LAW, 3.0), (CYL_TOP, LAW, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 125, 1>, hi: flatcyl_volume };
    "flatcyl-join-law-2": flatcyl_body, CYL_SLANT,
        &[(CYL_UPRIGHT, LAW, 2.0), (CYL_TOP, LAW, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 125, 1>, hi: flatcyl_volume };

    "flatcyl-corner-round-3": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, ROUND, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-round-2": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, ROUND, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-g2-3": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, G2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-g2-2": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, G2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-chamfer-3": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, CHAMFER, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-chamfer-2": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, CHAMFER, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-chamfer2-3": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, CYL_CHAMFER2, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-chamfer2-2": flatcyl_body, CYL_SLANT, &[(CYL_CORNER, CYL_CHAMFER2, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 100, 2>, hi: flatcyl_volume };
    "flatcyl-corner-law-3": flatcyl_body, CYL_SLANT,
        &[(CYL_UPRIGHT, LAW, 3.0), (CYL_TOP, LAW, 3.0), (CYL_RIM, LAW, 3.0)],
        Expect::Bounds { lo: cyl_lo::<3000, 125, 2>, hi: flatcyl_volume };
    "flatcyl-corner-law-2": flatcyl_body, CYL_SLANT,
        &[(CYL_UPRIGHT, LAW, 2.0), (CYL_TOP, LAW, 2.0), (CYL_RIM, LAW, 2.0)],
        Expect::Bounds { lo: cyl_lo::<2000, 125, 2>, hi: flatcyl_volume };
}

/// The family's rows, for the suite's report.
pub(crate) fn cases() -> &'static [CaseN] {
    CELLS
}

/// Cases that do not meet their expectation at the scx commit in the module doc. An exact
/// entry stands before the wildcard that would also cover it: the first match counts. A
/// `row` is `A/` and the unsplit cell of the first row the entry covers.
pub(crate) const KNOWN: &[Known] = &[
    Known {
        case: "box-corner-round-4-slant",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "A/box-open-round-4",
    },
    Known {
        case: "box-join-round-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the overflow is not built, the face the round is off runs on smoothly across the edge (the top's split line); the reference builds",
        row: "A/box-open-round-4",
    },
    Known {
        case: "box-open-round-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the overflow is not built, the face the round is off runs on smoothly across the edge (the top's split line); the reference builds",
        row: "A/box-open-round-4",
    },
    Known {
        case: "box-corner-round-2.5-slant",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "A/box-open-round-2.5",
    },
    Known {
        case: "box-join-round-2.5-slant",
        cause: "differs from unsplit: geom_crossing on the split: chain 0's faces, the end faces' shared edge does not cross the round along the edge at one point (the left top edge is cut at y 2, inside the band); the reference builds",
        row: "A/box-open-round-2.5",
    },
    Known {
        case: "box-open-round-2.5-slant",
        cause: "differs from unsplit: geom_crossing on the split: chain 0's faces, the end faces' shared edge does not cross the round along the edge at one point (the left top edge is cut at y 2, inside the band); the reference builds",
        row: "A/box-open-round-2.5",
    },
    Known {
        case: "box-*-chamfer-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the overflow is not built (open, Join: the face runs on smoothly across the edge; corner: not a circular round); the reference builds",
        row: "A/box-open-chamfer-4",
    },
    Known {
        case: "box-*-chamfer-2.5-slant",
        cause: "differs from unsplit: geom_crossing on the split: the end faces' shared edge does not cross the round at one point; the reference builds",
        row: "A/box-open-chamfer-2.5",
    },
    Known {
        case: "box-corner-chamfer2-4-slant",
        cause: "differs from unsplit: blend_via_setback (BL14g) on the split: a join of two rounds of unequal sizes at the vertex (the split top's pieces are two asks, one `along` face each); the reference builds",
        row: "A/box-corner-chamfer2-4",
    },
    Known {
        case: "box-*-chamfer2-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the face the round is off runs on smoothly across the edge; the reference builds",
        row: "A/box-open-chamfer2-4",
    },
    Known {
        case: "box-corner-chamfer2-2.5-slant",
        cause: "differs from unsplit: blend_via_setback (BL14g) on the split: a join of two rounds of unequal sizes at the vertex (the split top's pieces are two asks); the reference builds",
        row: "A/box-corner-chamfer2-2.5",
    },
    Known {
        case: "box-*-chamfer2-2.5-slant",
        cause: "differs from unsplit: geom_crossing on the split: the end faces' shared edge does not cross the round at one point; the reference builds",
        row: "A/box-open-chamfer2-2.5",
    },
    Known {
        case: "box-join-g2-4-slant",
        cause: "differs from unsplit: blend_setback_fill on the split: the setback corner is not filled, the rails on the face cross at a rail end; the reference builds",
        row: "A/box-join-g2-4",
    },
    Known {
        case: "box-corner-g2-4-slant",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "A/box-open-g2-4",
    },
    Known {
        case: "box-open-g2-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the overflow is not built, the ask is not a circular round; the reference builds",
        row: "A/box-open-g2-4",
    },
    Known {
        case: "box-corner-g2-2.5-slant",
        cause: "defect: Defect blend_trim (-): the edge at the vertex cannot be trimmed back to a rail's end",
        row: "A/box-open-g2-2.5",
    },
    Known {
        case: "box-join-g2-2.5-slant",
        cause: "differs from unsplit: geom_rib_trace (BL7n) on the split: the round has no traced cut by the end face; the reference builds",
        row: "A/box-open-g2-2.5",
    },
    Known {
        case: "box-open-g2-2.5-slant",
        cause: "differs from unsplit: geom_rib_trace (BL7n) on the split: the round has no traced cut by the end face; the reference builds",
        row: "A/box-open-g2-2.5",
    },
    Known {
        case: "box-open-law-4-slant",
        cause: "differs from unsplit: blend_unrolled (BL16) on the split: the overflow is not built, the ask is not a circular round; the reference builds",
        row: "A/box-open-law-4",
    },
    Known {
        case: "box-open-law-2.5-slant",
        cause: "differs from unsplit: geom_crossing on the split: the end faces' shared edge does not cross the round at one point (the left top edge is cut at y 1.5, inside the band); the reference builds",
        row: "A/box-open-law-2.5",
    },
    Known {
        case: "box-join-law-*",
        cause: "unsupported: blend_via_setback (BL14g): a mitre turn of two laws, a round's size is not one radius (the split rows are then not judged)",
        row: "A/box-join-law-4",
    },
    Known {
        case: "box-corner-law-*",
        cause: "unsupported: blend_via_setback (BL14g): a ball corner of three laws, a round's size is not one radius (the split rows are then not judged)",
        row: "A/box-corner-law-4",
    },
    Known {
        case: "flatcyl-open-chamfer2-3-slant",
        cause: "differs from unsplit: blend_via_setback (BL14g) on the split: a join of two rounds of unequal sizes at the split vertex (the split wall's pieces are two asks, one `along` face each); the reference builds",
        row: "A/flatcyl-open-chamfer2-3",
    },
    Known {
        case: "flatcyl-open-law-3-slant",
        cause: "defect: blend_finish on the split: the blended draft is not a body, an edge ends 0.035 mm from its vertex",
        row: "A/flatcyl-open-law-3",
    },
    Known {
        case: "flatcyl-open-chamfer-2-slant",
        cause: "differs from unsplit: the same volume, but the blend is built per piece of the cut edge and keeps the cut: 6 faces once healed, unsplit 5",
        row: "A/flatcyl-open-round-3",
    },
    Known {
        case: "flatcyl-open-chamfer-3-slant",
        cause: "differs from unsplit: the same volume, but the blend is built per piece of the cut edge and keeps the cut: 6 faces once healed, unsplit 5",
        row: "A/flatcyl-open-round-3",
    },
    Known {
        case: "flatcyl-open-law-2-slant",
        cause: "differs from unsplit: the same volume, but the blend is built per piece of the cut edge and keeps the cut: 6 faces once healed, unsplit 5",
        row: "A/flatcyl-open-round-3",
    },
    Known {
        case: "flatcyl-join-chamfer*",
        cause: "unsupported: blend_corner (BL9): a turn of two chamfers on the flat and the wall (the split rows are then not judged)",
        row: "A/flatcyl-join-chamfer-3",
    },
    Known {
        case: "flatcyl-join-g2-*",
        cause: "unsupported: blend_via_setback (BL14g): a mitre turn, a round's section is not a circle (the split rows are then not judged)",
        row: "A/flatcyl-join-g2-3",
    },
    Known {
        case: "flatcyl-join-law-*",
        cause: "unsupported: blend_via_setback (BL14g): a mitre turn, a round's size is not one radius (the split rows are then not judged)",
        row: "A/flatcyl-join-law-3",
    },
    Known {
        case: "flatcyl-corner-chamfer-2",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-chamfer-3",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-chamfer2-2",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-chamfer2-3",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-g2-2",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-g2-3",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-law-2",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
    Known {
        case: "flatcyl-corner-law-3",
        cause: "unsupported: blend_corner (BL9) for the chamfers, a meeting of three; blend_via_setback (BL14g) for the rounds, G2 and laws, the vertex blend's fill (the split rows are then not judged)",
        row: "A/flatcyl-corner-round-3",
    },
];

// ---------------------------------------------------------------------------------------
// The axes table

/// A cell's place on the three axes: its kind, end and support, read from its id
/// (`<base>-<end>-<kind>-<size>`).
fn axes(id: &str) -> usize {
    let mut parts = id.split('-');
    let support = usize::from(parts.next() == Some("flatcyl"));
    let end = usize::from(parts.next() != Some("open"));
    let kind = usize::from(parts.next() != Some("round"));
    support + end + kind
}

/// The experiment's table over the unsplit rows of `tally` that `ran` holds: for 0 to 3 axes
/// away from (round, open, plane), the split cells that fail where their unsplit cell passes,
/// out of the cells whose unsplit cell passes and whose split was judged.
pub(crate) fn axes_table(tally: &Tally, ran: &[&str]) -> String {
    let s = &tally.sweep;
    let failed: BTreeSet<&str> = s
        .broken
        .iter()
        .map(|b| b.0.as_str())
        .chain(s.known.iter().map(|k| k.0.as_str()))
        .collect();
    let unjudged: BTreeSet<&str> = s.not_judged.iter().map(|n| n.0.as_str()).collect();
    let mut rows = [(0usize, 0usize, 0usize); 4];
    for &id in ran.iter().filter(|id| !id.ends_with("-slant")) {
        let row = &mut rows[axes(id)];
        let split = format!("{id}-slant");
        let passes = |x: &str| !failed.contains(x) && !unjudged.contains(x);
        if !passes(id) || unjudged.contains(split.as_str()) {
            row.2 += 1;
        } else {
            row.1 += 1;
            if failed.contains(split.as_str()) {
                row.0 += 1;
            }
        }
    }
    let mut out = String::from("  split cells differing, by axes from (round, open, plane):");
    for (n, (hits, judged, excluded)) in rows.iter().enumerate() {
        if judged + excluded == 0 {
            continue;
        }
        let rate = if *judged == 0 {
            "-".to_string()
        } else {
            format!("{:.0} %", 100.0 * *hits as f64 / *judged as f64)
        };
        let _ = write!(
            out,
            "\n    {n}: {hits} / {judged} ({rate}), {excluded} excluded"
        );
    }
    out
}

/// The whole grid judged into one tally, as the six slices' tests judge it: what the suite's
/// report reads (with [`axes_table`] over [`cases`]).
pub(crate) fn tallies() -> Vec<(&'static str, Tally)> {
    let mut tally = Tally::new(KNOWN);
    table_n(CELLS, |_| true, &mut tally);
    vec![("axes grid", tally)]
}

/// Runs the rows whose id starts with `prefix`, prints the tally and its axes table, and
/// fails on anything new.
fn slice(prefix: &str, name: &str) {
    let mut tally = Tally::new(KNOWN);
    table_n(CELLS, |c| c.id.starts_with(prefix), &mut tally);
    let ran: Vec<&str> = CELLS
        .iter()
        .map(|c| c.id)
        .filter(|id| id.starts_with(prefix))
        .collect();
    let report = format!("{}\n{}", tally.report(name), axes_table(&tally, &ran));
    println!("{report}");
    assert!(tally.clean(), "{report}");
}

/// The six slices the tests run, by id prefix.
const SLICES: [&str; 6] = [
    "box-open-",
    "box-join-",
    "box-corner-",
    "flatcyl-open-",
    "flatcyl-join-",
    "flatcyl-corner-",
];

#[test]
fn a_slanted_split_changes_no_open_ended_blend_on_a_plane() {
    slice(SLICES[0], "axes, plane, open end");
}

#[test]
fn a_slanted_split_changes_no_blend_joining_another_on_a_plane() {
    slice(SLICES[1], "axes, plane, Join");
}

#[test]
fn a_slanted_split_changes_no_blend_at_a_corner_on_a_plane() {
    slice(SLICES[2], "axes, plane, corner");
}

#[test]
fn a_slanted_split_changes_no_open_ended_blend_on_a_cylinder() {
    slice(SLICES[3], "axes, cylinder, open end");
}

#[test]
fn a_slanted_split_changes_no_blend_joining_another_on_a_cylinder() {
    slice(SLICES[4], "axes, cylinder, Join");
}

#[test]
fn a_slanted_split_changes_no_blend_at_a_corner_on_a_cylinder() {
    slice(SLICES[5], "axes, cylinder, corner");
}

/// Every row is in exactly one test's slice, the grid is the 60 cells of the plan, and every
/// `KNOWN` entry is the first to cover some row, as the tally matches (a stale one fails its
/// slice's test).
#[test]
fn every_axes_cell_is_in_one_test_and_every_known_entry_covers_a_cell() {
    let cells = cases();
    assert_eq!(cells.len(), 120);
    for c in cells {
        let n = SLICES.iter().filter(|p| c.id.starts_with(*p)).count();
        assert_eq!(n, 1, "{} is in {n} slices", c.id);
    }
    let unsplit = cells.iter().filter(|c| !c.id.ends_with("-slant")).count();
    assert_eq!(unsplit, 60);
    let first: BTreeSet<usize> = cells
        .iter()
        .filter_map(|c| KNOWN.iter().position(|k| k.covers(c.id)))
        .collect();
    for (i, k) in KNOWN.iter().enumerate() {
        assert!(
            first.contains(&i),
            "known entry {} is the first match of no cell",
            k.case
        );
    }
    let per_axes = (0..4)
        .map(|n| {
            cells
                .iter()
                .filter(|c| !c.id.ends_with("-slant") && axes(c.id) == n)
                .count()
        })
        .collect::<Vec<_>>();
    // kinds 1 + 4, ends 1 + 2, supports 1 + 1, two sizes each
    assert_eq!(per_axes, [2, 2 * (4 + 2 + 1), 2 * (8 + 4 + 2), 2 * 8]);
}

/// Every plane split crosses its cell's rail on the top between the edge's ends, so no split
/// row passes by missing the blend. The rail of the front top edge lies at y = s for a round
/// and the chamfers (the two-distance chamfer's first distance is on the top) and at
/// y = s (0.75 + 0.5 x / 40) for the law; a G2 round's rail has no closed form here.
#[test]
fn every_plane_split_crosses_its_rail_inside_the_edge() {
    for c in cases()
        .iter()
        .filter(|c| c.id.starts_with("box-") && !c.alters.is_empty() && !c.id.contains("-g2-"))
    {
        let size: f64 = c.id.split('-').nth(3).unwrap().parse().unwrap();
        let Alter::Plane { origin, normal, .. } = c.alters[0] else {
            panic!("{}: not a plane split", c.id);
        };
        let split = |x: f64| origin[1] - normal[0] / normal[1] * (x - origin[0]);
        let rail = |x: f64| {
            if c.id.contains("-law-") {
                law_at(size, x / 40.0)
            } else {
                size
            }
        };
        let (a, b) = (split(0.0) - rail(0.0), split(40.0) - rail(40.0));
        assert!(a * b < 0.0, "{}: the split misses the rail", c.id);
    }
}

/// The cylinder's corner round against a second derivation: the area by integrating, about
/// the round's centre, from the round out to the boundary, the line up to the direction of the
/// corner and the circle after it.
#[test]
fn the_flat_and_wall_round_area_agrees_with_a_polar_integral() {
    let h = (RADIUS * RADIUS - FLAT * FLAT).sqrt();
    for s in [2.0, 2.5, 3.0, 3.75] {
        let xc = FLAT - s;
        let yc = ((RADIUS - s) * (RADIUS - s) - xc * xc).sqrt();
        let to_line = |a: f64| (FLAT - xc) / fmath::cos(a);
        let to_circle = |a: f64| {
            let b = xc * fmath::cos(a) + yc * fmath::sin(a);
            -b + (b * b - (xc * xc + yc * yc - RADIUS * RADIUS)).sqrt()
        };
        let wedge = |t: f64| (t * t - s * s) / 2.0;
        let corner = fmath::atan2(h - yc, FLAT - xc);
        let swept = integral(|a| wedge(to_line(a)), 0.0, corner)
            + integral(|a| wedge(to_circle(a)), corner, fmath::atan2(yc, xc));
        let want = flat_wall_round(s);
        assert!(
            (swept - want).abs() <= 1e-12 * want,
            "{s}: {swept} != {want}"
        );
    }
}

/// The whole grid in one tally and the experiment's table over all 60 cells.
#[test]
#[ignore = "wide sweep: CI's slow tier"]
fn wide_axes_table_over_the_whole_grid() {
    let mut tally = Tally::new(KNOWN);
    table_n(CELLS, |_| true, &mut tally);
    let ran: Vec<&str> = CELLS.iter().map(|c| c.id).collect();
    let report = format!(
        "{}\n{}",
        tally.report("axes, whole grid"),
        axes_table(&tally, &ran)
    );
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert!(tally.unused().is_empty(), "{report}");
}
