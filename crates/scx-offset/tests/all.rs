// Written for solidcorex. Apache-2.0.
//! All of this crate's integration tests as one test program: each file of `tests/` is a module
//! here. `cargo xtask test-list` rewrites this list; `cargo xtask lint` fails on a file missing.

mod draft_rounded_rim;
mod draft_standing;
mod ec1_probe;
mod ec3_matrix;
mod offset_apex;
mod offset_blends;
mod offset_closes;
mod offset_executive;
mod offset_faces;
mod offset_half_cone;
mod offset_nurbs;
mod offset_reshaped;
mod offset_revolved;
mod offset_round;
mod offset_round_curved;
mod offset_section;
mod offset_sheets;
mod offset_shell;
mod offset_smooth;
mod offset_split_corner;
mod offset_thicken;
mod offset_thin;
mod offset_topology;
mod pf87_shells;
mod pin_fix_pf44;
mod pin_fix_pf756;
mod pin_move_pm1_2c;
mod pin_move_pm1_3a;
mod pin_move_pm1_3b;
mod pin_move_pm1_4c;
mod pin_move_pm1_5c;
mod pin_move_pm1_8c;
mod pin_move_pm1_8c_d;
mod relations;
mod reported_shell_after_blend;
mod shell_cut_ball;
mod shell_open_smooth;
mod shell_seam;
mod shell_smooth_vertex;
mod slant_cut_round;
mod thicken_past_bend;
mod thicken_spline;
