// Written for solidcorex. Apache-2.0.
//! Lofts through planar sections (research 75 §4): the pairing of their vertices ([`pair`],
//! task MK9), the loft itself ([`loft`]) and the loft held to rails by stations certified on
//! every span ([`loft_guided`], task MK10), with its rails' maps ([`loft_rails`] for one rail
//! or more, [`sweep_two_rails`] for a profile along two; task `MK10b`). Segments that are one drawn
//! curve make one wall ([`Section::with_joins`], [`section_runs`]; task `PF123`), and connectors
//! say which points of the sections the walls join ([`Loft::with_connectors`],
//! [`loft_connectors`]).

mod build;
mod centerline;
mod connect;
mod dome;
mod error;
mod flat;
mod frames;
mod free;
mod grid;
mod guide;
mod handles;
mod hull;
mod leave;
mod nurbs;
mod pair;
mod points;
mod rails;
mod runs;
mod section;
mod sheet;
mod slab;
mod space;
mod spiral;
mod tangent;
mod two_rails;
mod warp;

pub use build::{Loft, LoftCertificate, LoftEnd, LoftFaces, RailSpan, loft, loft_to_point};
pub use centerline::{
    CenterlinePlane, centerline_crossings, loft_centerline, loft_centerline_sheet, straightened,
};
pub use connect::{Connector, SectionPoint, loft_connectors};
pub use dome::{dome_wall_net, loft_to_point_tangent};
pub use error::{End, LoftDefect, LoftError, LoftRefusal};
pub use frames::{EndFrame, ON_END, loft_end_frames, loft_sheet_end_frames};
pub use guide::{Guides, MAX_WIRES, RailNode, Wire, WireAt, loft_guided};
pub use handles::{
    EndArrows, EndArrowsGiven, arrow_angle, end_arrows, outline_lengths, outline_place,
};
pub use hull::{ApexFaces, HullFaces, loft_hull, loft_hull_to_point};
pub use leave::{LEAVE_MOST_ANGLE, LEAVE_STRENGTH_BELOW, Leave};
pub use pair::{
    Alignment, Event, MAX_CELLS, Optimality, PairError, PairRefusal, Pairing, align, align_banded,
    pair,
};
pub use points::{loft_paired_points, loft_section_point, profile_fraction, profile_point};
pub use rails::{MAX_RAILS, loft_rails, loft_rails_to_point};
pub use runs::{RunSection, SectionRun, joined_pieces, section_runs, unify_columns};
pub use section::Section;
pub use sheet::{
    LoftCapped, LoftSheet, MAX_SECTION_CURVES, SectionCurve, SheetFace, loft_capped,
    loft_capped_loops, loft_open, loft_sheet, open_connectors,
};
pub use space::{CurveSection, loft_rails_space};
pub use spiral::{Spiral, loft_spirals};
pub use two_rails::{RailSheet, sweep_two_rails};
