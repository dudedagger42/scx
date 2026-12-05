# 91. Results accepted on samples that do not say so

Date 12-03. Row PF845, part 2. Read at main `d2df3da37`. Trust: code reading, except row 1, which a
throwaway test confirmed. What is fixed or tagged since is marked below.

Part 1 (88, "PF845 as built") lists the results that do say `Basis::Sampled`. This is the other half:
library code that accepts a result from points, with no `Owed` kind, no `Unproven`, and no bound.
Samples that only choose a start for a proof, or size something, are not findings.

**18 places, 15 left** (a row leaves this table in the branch that proves or tags it: 14 by `PF854`;
5 and 13 by `PF853`, which tags them `RailMeetings` and `RailEnd` where no proof decides). Ordered by
how much a wrong answer would matter; the first ten matter most. "Kind" is whether an existing `Owed`
kind fits. "What happens to it" is the row or tag that takes it. Pin paths are under
`solidcore/crates` unless they start with `crates/`; "none found" means a search by name found no
counterpart, not that there is none.

| # | Where | Accepted on samples | A wrong answer looks like | Pin method | Kind | What happens to it |
|---|---|---|---|---|---|---|
| 1 | `scx-surface/src/pcurve.rs` `pcurve_of` (355; `SAMPLES` = 9, line 78) | A NURBS curve lies on a plane, cylinder, cone, sphere or torus, and its pcurve is "exact", when 9 evenly spaced points are within the tolerance. `chart_check::certify` proves only that the curve clears the axis and which period copy to take, not its distance. `fit_pcurve` then returns `Exact`, and `scx-blend` `on_support_exact` (geom.rs:1748) states a bound of 0 | An edge that leaves its face between the 9 points is recorded as exactly on it: a leak in the mesh, a wrong area or volume | `solidcore-kernel/src/eval/pcurve.rs` `On::exact` (1465) with `On::lifts` (1726): 17 even points and every span's middle, so the pin also samples, but more closely | `CurveOnSurface` (99) | proved where a bound decides it, else tagged: see "Row 1 as built" below |
| 2 | `scx-check/src/cross.rs` `unshared` (719), `followed` (762) | A branch of two faces' intersection follows their shared edge when 9 points do; that stretch is then left out of the crossing search. The doc says so, the verdict does not | The contract check calls a body sound although two neighbouring faces cross between two points | None found; scx's own | None fits: a verdict, not a result's accuracy | a verdict: `PF847` |
| 3 | `scx-import-sc/src/build/geom.rs` `sampled_off` (185), `sampled_on` (508) | The file's label (circle, cylinder and so on) replaces its NURBS form when samples of the form lie on it (surfaces: 16 a span, at most 4096). The form is dropped. `turn` (247) and `form_normal_opposes` (482, one middle point) read the interval and the sense the same way. The module doc says a certificate is open | An imported face or edge has another shape than the file's, with no accuracy recorded | None found | None fits | curve half proved in `PF848`; the surface half looks for a bound from the net first |
| 4 | `scx-import-sc/src/open.rs` `off` (429), `measured` | Under `Trust::Heal`, a pcurve found off its edge raises that use's bound to the reported gap, `Basis::Measured`. The gap is the largest of finish's 9 points. A file's pcurve (`build.rs:911`) and a spline body's (`scx-make/src/spline_body.rs:331`) go in as `Given` with `bound: None`, so finish's 9 points are all that is checked when the body is built | A recorded accuracy smaller than the real gap; later operations trust it | None found | None fits; `Measured` is not a bound, but a reader takes the number as the accuracy | proved in `PF848` |
| 6 | `scx-offset/src/round.rs` `fold` (152; 64 x 5 points) | A blend face of a rounded offset does not fold, when no normal on the grid reverses | A narrow fold goes into the body: its area counted twice, its volume cancelled | None found for this check. `solidcore-blend/src/blend/fillet_executive/session/tangent_rollover.rs` `nurb_offset_unfolded` (1413) **proves** a NURBS support's offset unfolded, box by box: a model for the proof | None fits; `SurfaceHealth` is a verdict on a net, not this | proved in `PF849` |
| 7 | `scx-iges/src/to_step.rs` `Sewer::edge_between` (1154), and the pole test near 1047 | Two faces' boundary pieces become one edge when their ends match and their middle points are within `10 tol + 1e-9`. The first face's curve is kept. A boundary whose ends and middle coincide is dropped as a pole | Two different curves sewn as one, so one face's boundary is off its surface | `crates/kernel/src/iges_in.rs` `Sewer::edge_between`, the same test | None fits | proved in `PF848` |
| 8 | `scx-offset/src/smooth.rs` `tangent_edges` (220; 9 points) | A tangent edge of the offset is the moved line or circle when the two faces' moves agree, and the curve is on both new surfaces, at 9 points. Faces may be nets | An edge off a net's offset between the points | Different: `topology/edgeuse/p2.rs` `is_tangent_sector` (230) finds such an edge, also from samples, and the pin extends it | None fits | proved in `PF849` |
| 9 | `scx-blend/src/geom.rs` `analytic_rail` (3311; `CHECKS` = 9) | A closed-form rail replaces the traced one when they agree at 9 points to the traced rail's bound plus the tolerance. Four callers | A rail off its support between the points, with an exact pcurve beside it (row 1) | None found | None fits | `PF846`, parked until parity |
| 10 | `scx-plastic/src/emboss.rs` `axial_bounds` (311; 5 points an edge), `outline` (239), `centroid` (251) | Whether a profile fits a cylinder's wall: the wall's height from 5 points an edge, the profile from 64 points a segment. Both ranges come out too small or exact | A profile that fits is refused, or one slightly past the wall is accepted | `crates/feature-plastic/src/emboss.rs` `face_axial_bounds` (2084) uses the edges' **exact** bounds, so scx is weaker than the pin here | None; port the pin's bounds instead | exact form ported in `PF849` |
| 11 | `scx-offset/src/smooth.rs` `carry` (69), `scx-offset/src/revolved.rs` (322); 9 points | A whole-body offset's edges are on both new surfaces. `carry` takes only lines and circles on analytic faces, so 9 points leave little room; the revolved one was not narrowed the same way | As row 8 | None found | None fits | proved in `PF849` |
| 12 | `scx-offset/src/thicken.rs` (757), `scx-offset/src/spline_rim.rs` `plane` (213) | A thickened sheet's side wall is a plane when the sheet's normal has one direction at 4 parameters along the rim (3 places on a closed rim). The rim curve itself is checked by its control points | A flat wall where the sheet's normal turns and comes back: the wall is off the offset sheet's rim | Not looked up | None fits | proved in `PF849` |
| 15 | `scx-weld/src/foot.rs` side stations (from 816) | Each toe heads onto its face at stations. The inside corner, also read at stations (730), is proved later by `prove_rise` | A bead's toe off its face between stations | The pin's proof `prove_chain` is not ported, as `foot/proof.rs` says | `FootNet` or `FacesJoint`, if their text names it | no row yet |
| 16 | `scx-bodyq/src/comb.rs` `comb_edge_near` (241) | Only the 8 edges nearest by 32 samples are measured exactly; one whose exact foot is refused keeps its sampled distance, as a plain number | The comb goes on a neighbouring edge | `crates/kernel/src/curvature_comb.rs` `comb_edge_near`: the same 8, but it drops an edge it cannot measure | None: a pick, not a result | no row yet |
| 17 | `scx-surface/src/ruled_strip.rs` `strip_folds` (101), `strays` (120) | A strip neither folds nor strays, from 64 parameters; a plain `bool`. The docs say so. No library caller | None today; a caller would take it as decided | `solidcore-kernel/src/surface/ruled_strip.rs` (69, 98) | None fits | no row yet |
| 18 | `scx-make/src/sheet_blend/edges.rs` `angle_at_stations` (209) | The largest angle between faces is the largest at the stations. The name and the doc say so; the value has no basis | A reported angle a little too small | Not looked up | `BoundaryContinuity` is near in meaning | no tag (the name and doc say so) |

**Row 1, confirmed.** A degree-1 NURBS curve of 16 spans whose odd control points stand 1 mm off a plane,
and the same on a cylinder of radius 10, at a tolerance of 5e-6: `pcurve_of` answers `Ok` for both, and
the pcurve's image is 1 mm from the curve at parameter 1/16. The test was not kept. No real body with
this fault was looked for at first; the next paragraph is that search.

**Row 1, the search for a real body (12-04).** `PF846`'s probe logged every spline written on an analytic surface
by the fillets, `blend_replay` and Booleans corpora and by the tests of `scx-make`, `scx-offset` and
`scx-blend`. It ran on `PF800`'s unfinished branch, not on main, and some calls could not be decided, so
it shows that nothing was found, not that nothing is there.

- The largest distance proved is 8.2e-6 mm, inside that edge's stated 4e-5.
- `ladder/10-patterns-and-mirrors/008-part-vents#6` and `ladder/11-cumulative-parts/004-housing#6` have
  an edge 5.054e-6 mm off, against a tolerance of 5e-6, with no record on main.
- A tag on every such use on a curved surface would reach up to 129 corpus cases, up to 79 of them built
  rows that say `truth` or `truth+pin`. Both are upper limits, as an edge need not reach the finished
  body. A distance check would prove many of them, so the tag would make the record less true.
- `Owed` 99 came after `PF800`, only for what its record and the cheap proofs leave unproved: the next
  paragraph. The rest of `PF846` waits for parity.

**Row 1 as built (12-04).** `pcurve_of` still looks at 9 points. The two places that write a body from its
answer now bound the gap between them: the pcurve writer (`scx-brep` pcurve.rs, for the uses it makes and
the ones it is given) and the blends (`scx-blend` insert.rs `owe_between`, over the new edges). Research
88, "Owed 99 as built", has the bounds and what they answered. Other callers of `pcurve_of` that write
uses themselves (`PF818`'s list, below) are as they were.

## Notes on several places

- **Finish checks the same 9 points.** `scx-brep/src/check/geometry.rs` compares a pcurve with its edge
  at 9 even parameters, the same spacing as rows 1, 8, 9 and 11, so passing finish adds little to them.
  `scx-check`'s gap test does bracket each gap, where a caller runs it.
- **An invalid deviation becomes 0.** `Accuracy::new(..).unwrap_or(Accuracy::ZERO)` at `scx-blend`
  geom.rs:2708, turn.rs:721 and 1573, corner.rs:3368 and `scx-boolean` faceface.rs:121. The basis is
  Sampled, but the number would be wrong. Whether it can happen was not checked.
- **PF818's group** (a missing bound, not a new finding): `use_bound` in `scx-blend` insert.rs and
  `certified` in `scx-mesh` faceted.rs prove a bound and drop it inside the tolerance; the thread walls in
  `scx-make` have no record; and the `EdgeUse::new` callers in `scx-blend` insert.rs, `scx-make`,
  `scx-offset`, `scx-local`, `scx-taper` and `scx-mesh`.

## Looked at and cleared

- Says so already, by an `Owed` kind: the rib marches, crease trim, mixed corners, the sampled gap and
  bound in `scx-blend`; `scx-boolean`'s sampled records; `cover.rs`, `health/procedural.rs`,
  `profiles.rs`, `patch/across.rs`.
- Says so already, another way: `backward_bound` in insert.rs, `rip.rs` in `scx-sheetmetal` and
  `patch/tangency.rs` in `scx-repair` (`Unproven`); `matching.rs` in `scx-nurbs-surface` (`Measured`).
- Proved after the samples: `fold.rs` in `scx-nurbs-surface`, loft span bounds, `replace.rs` in
  `scx-local`, `fit_pcurve.rs`'s fits (not its `Exact` answer, row 1), `pcurve_of`'s NURBS iso lines,
  `prove_rise` in `scx-weld`.
- Only chooses or sizes: margins in `extend.rs` and `replace/reach.rs`, loft searches, `scx-paths`
  station counts, `scx-tess` field samples, `scx-hlr` probes.

## What this cannot find

- **Not read, so not cleared:** `scx-boolean` imprint.rs (about 1790) and imprint_curves/uv.rs:243;
  `scx-repair` centre.rs `plan` and patch.rs:1038; `scx-deform` morph.rs's edge shared with an unchosen
  face; `scx-nurbs-surface` closure.rs:454; `scx-make` sweep/along.rs:121; in `scx-surface`, gap/seam.rs,
  approximate.rs `approximate_sampled`, blend/net.rs, blend/rail.rs, certificate/kind.rs and
  fit_pcurve.rs:746; `scx-mass` enclose.rs; `scx-surfacing` bridge.rs:730; `scx-step` assemble/seam.rs;
  `scx-check` trims.rs:119; `scx-bodyq` contact.rs; `scx-blend` trace.rs:1649. Whether `mixed/round.rs`
  `span` and `scx-ssi` general/sampled.rs always reach a tag was not confirmed.
- The search was by words ("sampled", "stations", "as the pin"), constants, `bound: None`, `Measured`,
  `Accuracy`, and loops of a fixed count. It misses a single check at a middle point, parameters listed
  elsewhere, loops of 4 steps or fewer, and sampling inside a helper whose caller looks exact.
- Not searched: `scx-num`, `scx-algo`'s loops, tests and the test, record and bench crates.

## Follow-ups proposed

| Row | What |
|---|---|
| PF846 | `pcurve_of`: prove a NURBS curve's distance from a plane (control points) and from the other analytic surfaces (`curve_surface_gap`), or return it as not exact so callers record a bound (row 1; helps row 9) |
| PF847 | `scx-check` `followed`: bound the branch against the edge between points, or answer undecided (row 2) |
| PF848 | Imports: a certified gap for `open.rs`'s raises, for a file's pcurves and for a label that replaces a form; the IGES sewer's shared edges (rows 3, 4, 7) |
| PF849 | Offsets and emboss: prove the moved edges and the fold check, and port the pin's exact `face_axial_bounds` (rows 6, 8, 10, 11, 12) |
