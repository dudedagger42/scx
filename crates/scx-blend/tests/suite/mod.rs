// Written for solidcorex. Apache-2.0.
//! The blend suite's shared helpers: a fillet and chamfer test suite built on invariants and
//! closed forms, whose family files (`split_rows.rs`, `corner_rounds.rs`, `reported_*.rs`,
//! ...) each hold a table of synthetic cases and a `KNOWN` list beside it. Its recipes are
//! synthetic, written for scx from the blend-track split suite and from the public text of
//! SolidCraft issues; no reporter file, name or measurement is in any case, and no number in
//! an expectation comes from a kernel's output (docs/02 §8.5).
//!
//! - [`run`]: the context, picking by points, the smooth run of a pick ([`run::chain`]: scx
//!   does not propagate an ask along tangent edges), the asks of each kind, and the
//!   [`run::Outcome`] of a call.
//! - [`bodies`]: the base solids, some built two ways.
//! - [`alter`]: face splits, edge cuts and seam turns that keep the point set.
//! - [`truth`]: the closed forms.
//! - [`judge`]: the invariants, the verdict classes and the [`judge::Tally`].
//!
//! **Measured at** scx `2b14edd0aa518ce52554b3fdd6845d3310245911` (main, 2026-12-05). The
//! helpers were written against `59563c0e47a609df98ed7aafd9ad393138411985` (main, 2026-12-04),
//! where each family first measured its `KNOWN`; SX-28 re-measured every `KNOWN` on the later
//! commit. Counts written in a family's module doc are from its first measurement; its
//! `KNOWN` list and the report (`suite_report`) are the current ones.
//!
//! **Known failures.** Each family keeps `const KNOWN: &[Known]`
//! (`scx_testkit::relations::Known`, unchanged). A `cause` starts with the verdict class's
//! tag and a colon (`unsupported:`, `refused, no size:`, `refused, wrong size:`,
//! `refused, buildable:`, `differs from unsplit:`, `wrong:`, `defect:`, `exhausted:`), then
//! the error's `name()`, its scx plan row where `err.row()` gives one, and what `{err}`
//! adds; a `wrong:` cause gives the measured volume error (`volume off by ...`). A `row` is
//! `<family>/<recipe id>` (`S/box-2strips`): the suite's own family and recipe, not a scx
//! plan row. [`judge::Tally::new`] fails a malformed entry; a pass on a known case is stale;
//! a known case that changes class is a new break. An entry that covers no case is not a
//! failure of one test (a family's tests each run a slice of its table): each family asserts
//! [`judge::Tally::unused`] over all its tallies, in a guard test of its own.
//!
//! **Settled by `suite_selftest` at the commit above** (plan 2.2 and 3.1):
//!
//! - `Draft::heal` merges the coplanar pieces of a face split by `split_faces`, and the two
//!   pieces of a cylinder split by a plane, back into one face: they keep one surface by
//!   `==`. So the healed face count is the canonical one ([`run::healed`]) and
//!   `scx_stitch::merge_faces` is not needed. Two coplanar faces of different Boolean
//!   operands are not one surface by `==`; the Boolean merges those itself.
//! - `face_at` and `edge_at` use `scx_bodyq::pick_at` (aperture `1e-6` mm): a point inside a
//!   face or on an edge off its ends names exactly one.
//! - `split_faces` cuts a cylinder's wall with any plane tried: square to its axis (a
//!   circle), slanted gently or steeply (an ellipse), slanted out through a rim, through the
//!   axis and along the wall off it (two lines), and two crossing planes in one call; each
//!   keeps the volume and heals back to the three faces. See `alter`'s module doc.
//!
//! **Work.** Every call runs under [`run::BUDGET`] units of scx's deterministic budget
//! (`Settings::with_budget`); a result's spend is `Report::work`, in
//! [`run::Outcome::Built`]'s `work`. A speed case states its allowance in the same units.

#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

pub mod alter;
pub mod bodies;
pub mod judge;
pub mod run;
pub mod truth;
