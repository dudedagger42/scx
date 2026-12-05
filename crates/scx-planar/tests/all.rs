// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod arc_conversion;
mod boolean_chorded;
mod bounds;
mod bridge;
mod cell_grid;
mod circles;
mod control_spline;
mod crossings;
mod ellipse_arc;
mod erode;
mod fill;
mod find_profiles;
mod fit;
mod fixtures;
mod general_segments;
mod inward_overlap;
mod join;
mod offset;
mod pin_chord_touch;
mod pin_ports;
mod placement;
mod point_identity;
mod polyline;
mod profile_extent;
mod profiles;
mod recognition;
mod region_boolean;
mod sketch_projection;
mod spline;
mod tangent_touch;
mod tp_src_e;
mod wire3d;
