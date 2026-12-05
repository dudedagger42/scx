// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod clearance;
mod contract;
mod faces_cross;
mod faces_cross_nurbs;
mod faces_cross_shared;
mod gaps;
mod horn;
mod loops_cross;
mod nest;
mod nest_loops;
mod never_writes;
mod pin_validation;
mod radial_order;
mod since;
mod structure;
mod surface_health;
mod tp_kernel_placement;
mod trim_shape;
mod tube;
