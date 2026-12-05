// Written for solidcorex. Apache-2.0.
//! solidcorex layer 4: flat pattern and fold of sheet metal parts, from a stated [`Sheet`]
//! (research 78 §4, tasks SH1-SH7).
//!
//! SH1 is the sheet itself and its checks:
//!
//! - [`Sheet::new`] is the one gate. A [`Sheet`] that exists has a thickness above 0, a
//!   K-factor ([`BendRule`]) and a roll K ([`RollNeutral`]) from 0 to 1, no more than
//!   [`MAX_PANELS`] panels and [`MAX_JOINTS`] joints, and every id, anchor, bend, rip and
//!   surface checked. Each failure is one typed [`Refusal`] naming the panel or joint; the first
//!   in the documented order is the one returned.
//! - [`PanelId`] and [`JointId`] replace bare indices; [`Material`] and [`BendSide`] replace
//!   the pin's `material_inward` and `toward_material` flags.
//! - [`RollNeutral`] states what the pin hid in the constant `ROLL_K = 0.5`: rolls and cones
//!   flatten at their own K, not the sheet's (research 78 Q9).
//!
//! SH2 adds the 2-D segments and charts (research 78 Q10):
//!
//! - [`Seg`] is a line, an arc, a conic, a cubic or a Bézier, its ends data; [`Seg::area_term`]
//!   and [`Seg::length`] give [`Measure`]s with proved bounds. An [`Outline`] is checked loops of
//!   them: a panel's material ([`Panel::region`]), a cut, and a flat pattern's piece.
//! - [`Chart`] flattens a panel's parameters: a plane's and a roll's keep every segment's kind,
//!   a cone's follows every curve but its rulings and its circles by cubic pieces proved within
//!   an [`Aim`] ([`hermite`]). No chords.
//!
//! SH3 lays a sheet out flat ([`develop`]):
//!
//! - every panel on its neutral surface by its [`Chart`], the joints' anchors with it;
//! - each piece the bends and seams hold together laid out by a breadth-first walk from its
//!   anchored panel, or its panel with the most material (each area worked out once), each panel
//!   placed by a [`Rigid2`] so that a bend's zone ([`BendRule::allowance`], [`Bend::setback`])
//!   fits between its panels; the free pieces laid beside the anchored ones;
//! - each bend's zone, and what it takes from its panels ([`Trim`]); a joint that closes a loop
//!   reported as a [`Mismatch`]; all of it a [`Development`] returned by value.
//!
//! [`JointFrame`] and [`BendMap`] are a joint's frame in the flat and where a bend at its sharp
//! carries its panels' material into the zone.
//!
//! SH4 lays out rips, reliefs, torn ends and corners: each rip cuts its panels back and joins
//! its new edge to theirs by what the two do where they meet ([`EdgeFrom::Rip`]); a torn end
//! breaks at its closed-form corner, proved by Krawczyk's test, and is followed by cubic pieces
//! proved by the Hermite remainder; an end that follows the outlines, and a rip's edge that is
//! not a closed form, records its bound ([`Fit`]); slots, obrounds and corner reliefs are cut,
//! and one that cannot be is refused. Curves are crossed by pairs from a box tree, under a work
//! limit ([`CROSSING_WORK`]).
//!
//! SH6 adds a contour flange's surfaces, beads, tear slits and holes:
//!
//! - [`offset_contour`] moves a profile of lines and arcs a depth through the sheet, every joint
//!   a closed form, the material's side a [`ContourSide`]; a free-form piece is refused.
//! - [`BeadShape`] checks a [`Bead`] and gives its footprint, its crown and its 26 faces in its
//!   panel's frame; each crease is followed by cubic pieces from its closed form, proved within
//!   [`CREASE_TOL`] by the Hermite remainder, or the bead is refused.
//! - [`tear_slit`] is the cut a tear relief makes along a zone's end; [`same_circle`] whether two
//!   circles are one hole.
//! - [`hole_masses`] and [`flat_hole_masses`] are what a perforation field's holes take out of
//!   the part, bent with its bends; [`cut_holes`] which holes go through the solid.
//! - [`overlap_across`], [`shared_edge_ways`], [`zones_cross`] and [`zone_middle`] are how a
//!   flange laid out in a hole meets the pieces round it.
//!
//! [`fold`] places a development's panels and bends in space from one root per piece: each
//! panel's frame and the map between its flat and its surface ([`FoldedPanel`]), each bend's
//! wrap round its axis and its inverse ([`Bent`]), and how far each loop's closing bend misses
//! in space. Building the folded solid from them is a composition for a later layer.

mod bead;
mod bend;
mod chart;
mod contour;
mod corner_tail;
mod cross;
mod develop;
mod fold;
pub mod hermite;
mod holes;
mod joint;
mod meet;
mod outline;
mod perforation;
mod refusal;
mod relief;
mod rigid;
mod rip;
mod rule;
mod seg;
mod sheet;
mod slit;
mod surface;

pub use bead::{
    ANGLE_MARGIN, Bead, BeadEnd, BeadFrom, BeadPart, BeadPiece, BeadRefusal, BeadSection,
    BeadShape, CREASE_TOL, CentreSide, CreaseWork, Crown, FormEdge, FormFace, FormSurface,
    HEIGHT_TOL, MAX_CREASE_PIECES, MIN_BEAD_RADIUS, MIN_BEND_RISE, MIN_CROWN, MIN_LENGTH,
    MIN_SLOPE, Skin, bead_flank_angle, bead_footprint,
};
pub use bend::{BendMap, JointFrame, Side};
pub use chart::{Aim, Chart, Flat, Followed};
pub use contour::{CONTOUR_TOL, ContourRefusal, ContourSide, PARALLEL_TOL, offset_contour};
pub use corner_tail::{
    CornerTailEdit, CornerTailParent, CornerTailRefusal, MAX_PARENTS, ParentPart, Parents,
    SetBackRefusal, TAIL_PARALLEL, TAIL_TOL, retarget_corner_tail,
    retarget_corner_tail_with_history, set_back_past, set_back_past_with_history,
};
pub use develop::{
    CROSSING_WORK, Development, EDGE_TOL, EdgeFrom, Fit, FitBound, Fitted, FlatPanel, Mismatch,
    PIECE_GAP, REACH_TOL, Trim, Zone, develop,
};
pub use fold::{ACROSS_TOL, Bent, Fold, FoldedPanel, Unwrapped, fold};
pub use holes::{Circle, same_circle};
pub use joint::{
    Anchor, Bend, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointKind, LAP_ALONG_TOL, Lap,
    Relief, Rip, Tail, ZoneEnds,
};
pub use meet::{
    MeetRefusal, Overrun, SharedEdges, overlap_across, shared_edge_ways, zone_middle, zones_cross,
};
pub use outline::{Outline, OutlineError, OutlineFault};
pub use perforation::{
    CutHole, FieldCut, FieldHole, HOLE_WORK, HoleBend, HoleMass, HoleRefusal, TOUCH, Tensor3,
    cut_holes, flat_hole_masses, hole_masses,
};
pub use refusal::{
    JointRefusal, PanelRefusal, Refusal, RuleRefusal, SheetCause, SheetDefect, SheetError,
};
pub use rigid::{FRAME_TOL, Rigid2, Rigid3};
pub use rule::{BendRule, RollNeutral};
pub use seg::{ARC_RADIUS_TOL, MAX_BEZIER_DEGREE, Measure, Seg, SegFault};
pub use sheet::{JointId, MAX_JOINTS, MAX_PANELS, PanelId, Sheet, SheetParts};
pub use slit::{MIN_REACH, ON_END, tear_slit};
pub use surface::{Material, Panel, Surface};
