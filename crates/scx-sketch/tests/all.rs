// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod circles;
mod construct;
mod grad;
mod memory;
mod motion;
mod parts;
mod pierce;
mod pin_arc_kinds;
mod pin_kinds;
mod pin_pattern_smooth;
mod rank;
mod residual;
mod solve;
