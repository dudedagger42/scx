# Solidcore bugs

This is the only catalogue of the bugs we have found in solidcore ("the pin"), and of the places where scx answers differently on purpose.

- A test, count file or research section may name a bug, and says what its own check needs. The description lives here.
- Slower-than-solidcore finds are in [13-slower-than-solidcore.md](13-slower-than-solidcore.md). Bugs in other software are in [10-bugs-in-other-software.md](10-bugs-in-other-software.md).
- "Current pin" is solidcore at commit `08ddd4cd09`. "Earlier pin" means the fault was seen at an older commit and has not been run again at the current one. Where the current source was read and still has the faulty code, the entry says so.

## How to use it

- Each entry has a slug, which never changes. Refer to one from code or a document as `bug:` followed by the slug.
- To add an entry, give it a new slug under the area it belongs to, and add its line to the index. Fill in every field. An entry needs a truth that does not come from solidcore or scx: a closed form, an independent calculation, or exact arithmetic. Without one it goes under [Suspected](#suspected).
- If the fault is fixed at a later pin, move the entry to [Fixed in solidcore](#fixed-in-solidcore) and drop its references.
- `cargo xtask solidcore-bugs` lists slugs used without an entry, and entries nothing refers to. It is run by hand and is not part of any gate.
- A refusal by solidcore is not a bug unless the input is one it claims to take.

## Index

**Wrong solids**

- [`drafted-cylinder-loses-radial-hole`](#drafted-cylinder-loses-radial-hole): drafting a drilled, rounded cylinder silently removes the hole.
- [`drafted-notch-split-low-volume`](#drafted-notch-split-low-volume): a drafted extrusion whose notch splits the section in two is too small.
- [`capsule-shell-bridges-split-dome`](#capsule-shell-bridges-split-dome): shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.
- [`chord-round-low-volume`](#chord-round-low-volume): a chord-width round between two pipes is a little too small.
- [`equal-radius-round-end-groin`](#equal-radius-round-end-groin): a round run on into a round of its own radius meets it in a sharp groin, not the corner ball.
- [`thin-step-shell-cavity-too-big`](#thin-step-shell-cavity-too-big): a shell over a step thinner than about 2e-5 gets a cavity that is too big.
- [`shell-rib-at-its-width-relate-conflict`](#shell-rib-at-its-width-relate-conflict): a chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.
- [`distance-angle-chamfer-foot-on-tangent-plane`](#distance-angle-chamfer-foot-on-tangent-plane): a distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.
- [`turned-over-chamfers-at-a-seam-built-together`](#turned-over-chamfers-at-a-seam-built-together): a slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.
- [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex): where a blend ends at two walls, the answer depends on the order of the edges round the vertex, so a body and its mirror image differ.
- [`blend-end-through-a-hollow-crosses-itself`](#blend-end-through-a-hollow-crosses-itself): a chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.
- [`blend-split-spoke-caps-by-body-history`](#blend-split-spoke-caps-by-body-history): two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.
- [`blend-separate-ends-turned-fit-short`](#blend-separate-ends-turned-fit-short): two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.
- [`part-island-under-removed-lump-placed-outside`](#part-island-under-removed-lump-placed-outside): the part of a body that leaves out a lump puts a lump nested inside it in the outside.
- [`near-tangent-boolean-wrong-solid`](#near-tangent-boolean-wrong-solid): booleans of bodies that almost touch give a wrong volume or area.
- [`near-parallel-boxes-union-and-intersection-swapped`](#near-parallel-boxes-union-and-intersection-swapped): two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.
- [`crossed-cylinders-near-miss-seam-check-fails`](#crossed-cylinders-near-miss-seam-check-fails): two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.
- [`boxes-a-hair-apart-difference-empty`](#boxes-a-hair-apart-difference-empty): the difference of two boxes whose faces lie up to 1e-5 apart comes back empty, losing a slab as thick as the resolution.
- [`thin-lens-intersection-empty`](#thin-lens-intersection-empty): the intersection of two balls that barely overlap comes back empty.
- [`shelf-gap-merged-past-tolerance`](#shelf-gap-merged-past-tolerance): a union closes a gap up to 2e-5, twice the coincidence tolerance.
- [`round-just-past-a-split-leaves-gaps`](#round-just-past-a-split-leaves-gaps): a round whose contact is just past a split of its cylinder gives a body that fails solidcore's own check.
- [`grazing-drill-first-invalid`](#grazing-drill-first-invalid): a drill that grazes a rim gives an invalid body when it is the first operand.
- [`turned-step-union-invalid`](#turned-step-union-invalid): a union with a step of 2e-5 in a turned frame gives an invalid body.
- [`wall-chamfer-hair-gap-invalid`](#wall-chamfer-hair-gap-invalid): a chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.
- [`as-wide-rim-chamfer-just-past-edge-invalid`](#as-wide-rim-chamfer-just-past-edge-invalid): a chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.
- [`round-over-a-crease-gets-a-sliver-face`](#round-over-a-crease-gets-a-sliver-face): a round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.
- [`boss-on-chamfered-corner-dropped`](#boss-on-chamfered-corner-dropped): chamfering a corner that a boss stands on removes the boss without a word.
- [`pocket-corner-on-chamfer-line-non-manifold`](#pocket-corner-on-chamfer-line-non-manifold): a chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.
- [`body-minus-itself-is-invalid-empty`](#body-minus-itself-is-invalid-empty): subtracting a body from itself gives a body solidcore's own check rejects.
- [`point-in-solid-wrong-near-boundary`](#point-in-solid-wrong-near-boundary): points clearly outside a solid, but close to it, are called inside.
- [`loft-sheet-crosses-itself`](#loft-sheet-crosses-itself): a lofted sheet whose sections run against each other is built as a face that crosses itself.
- [`loft-crosses-its-own-end`](#loft-crosses-its-own-end): a loft whose second section is far to the side and close above the first comes out with its walls through its own end face.
- [`loft-shape-depends-on-place`](#loft-shape-depends-on-place): a loft through a circle and squares has another shape when it is moved.
- [`crease-read-at-three-parameters`](#crease-read-at-three-parameters): a lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.
- [`loft-connector-no-edge-on-soft-column`](#loft-connector-no-edge-on-soft-column): a loft connector between two points of smooth sections gives no edge if the loft already pairs them.
- [`loft-leave-creases-circles`](#loft-leave-creases-circles): an end angle or strength on a loft through circles creases its walls inside one face.
- [`edge-sweep-overlaps-its-own-face`](#edge-sweep-overlaps-its-own-face): an edge turned in place over its own face gives a body with two faces lying on each other.
- [`kept-hole-in-rim-band-loses-void`](#kept-hole-in-rim-band-loses-void): a hole kept in a rim round's band is built with the volume of the round without the hole.
- [`concave-band-boss-lost`](#concave-band-boss-lost): a boss standing in a concave round's band, taller than the round's fill, is lost.

**Wrong intersections, projections and sections**

- [`curve-on-surface-false-overlap`](#curve-on-surface-false-overlap): a line that crosses or just misses a curved surface is reported as lying on it.
- [`spindle-torus-closest-point-local-minimum`](#spindle-torus-closest-point-local-minimum): the closest point on a self-crossing torus can be on the wrong part of it.
- [`near-tangent-line-cone-crossing-error`](#near-tangent-line-cone-crossing-error): a line that crosses a cone twice, very close together, is reported as an error.
- [`oblique-section-drops-to-constant-height`](#oblique-section-drops-to-constant-height): an oblique section of a cylinder can be projected onto it as a flat circle.
- [`plane-cone-touch-off-the-cone`](#plane-cone-touch-off-the-cone): a plane section near a cone's apex reports a touch point that is not on the cone.
- [`coaxial-surfaces-misclassified`](#coaxial-surfaces-misclassified): coaxial surfaces that touch are called crossing, or coincident where they only overlap.
- [`boundary-range-ratio-drops-shared-edge`](#boundary-range-ratio-drops-shared-edge): a side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.
- [`flat-contact-misread`](#flat-contact-misread): a NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.
- [`antiparallel-planes-called-coincident`](#antiparallel-planes-called-coincident): two parallel planes facing opposite ways are called the same plane, however far apart.
- [`best-fit-plane-ignores-points-below`](#best-fit-plane-ignores-points-below): a set of points bent below its plane passes as planar.
- [`profile-crossing-missed-when-nearly-parallel`](#profile-crossing-missed-when-nearly-parallel): two profile lines crossing at a very small angle are treated as parallel.
- [`self-crossing-loop-given-a-turn`](#self-crossing-loop-given-a-turn): a loop that crosses itself is read as a simple counter-clockwise one.
- [`flush-contact-without-overlap`](#flush-contact-without-overlap): two faces in one plane count as in contact even where they do not overlap.
- [`ray-along-box-never-leaves`](#ray-along-box-never-leaves): a line running along a box but outside it is said never to leave it.
- [`crossing-of-a-large-box-lost`](#crossing-of-a-large-box-lost): a line through a single point of a large box is said to miss it.

**Hidden lines**

- [`hidden-line-sliver-missed`](#hidden-line-sliver-missed): a short visible or hidden stretch of a curved edge is missed.

**Files in and out**

- [`step-units-guessed`](#step-units-guessed): a STEP file with missing, conflicting or odd units is read at the wrong size without a word.
- [`part21-grammar-accepted-or-garbled`](#part21-grammar-accepted-or-garbled): the STEP text reader accepts text the grammar forbids, and garbles some it allows.
- [`iges-surface-altered-on-read`](#iges-surface-altered-on-read): reading an IGES spline surface can change its shape.
- [`faceted-import-short-vectors`](#faceted-import-short-vectors): small parts in a faceted import get wrong sweeps, arcs and half spaces.
- [`record-round-trip-drifts`](#record-round-trip-drifts): saving and reading a body again and again keeps changing the record.

**Meshes**

- [`display-mesh-folds`](#display-mesh-folds): the display mesh of a rounded tube under a flange folds back on itself 2835 times.

**Curves and surfaces**

- [`spline-tangent-backwards-at-cusp`](#spline-tangent-backwards-at-cusp): a spline's tangent at a cusp points backwards or is zero.
- [`spline-degree-raise-unstable`](#spline-degree-raise-unstable): raising the degree of a spline with clustered knots gives a very different curve.
- [`spline-split-across-a-break`](#spline-split-across-a-break): a knot inserted into, or a split of, a spline with a break runs across the break.
- [`spline-span-off-by-a-piece`](#spline-span-off-by-a-piece): a parameter within 1e-12 of a knot can be given the wrong piece of a spline.
- [`spline-surface-accepts-nonsense`](#spline-surface-accepts-nonsense): a spline surface can be built from NaN weights, NaN knots or infinite points.
- [`curve-built-from-no-direction`](#curve-built-from-no-direction): lines, circles and ellipses are built from sizes and directions that define none.
- [`perspective-derivatives-wrong`](#perspective-derivatives-wrong): derivatives of a curve under a perspective map are wrong.
- [`surface-jet-one-sided-at-seam`](#surface-jet-one-sided-at-seam): a surface's derivatives on its seam are those of the wrong side.
- [`degenerate-row-test-depends-on-position`](#degenerate-row-test-depends-on-position): whether a spline surface has a collapsed edge depends on where it is.
- [`planar-region-accepts-crossing-loops`](#planar-region-accepts-crossing-loops): a planar region can be built from loops that bound no region.
- [`loft-pairing-band-misses-walk-end`](#loft-pairing-band-misses-walk-end): a loft finds no way to pair two outlines that can be paired.
- [`thicken-refuses-far-side-of-creased-cut`](#thicken-refuses-far-side-of-creased-cut): a sheet ending at one side of a creased seam is refused, though its mirror image is thickened.
- [`rim-refused-where-seam-is-at-its-cusp`](#rim-refused-where-seam-is-at-its-cusp): a slot's rim is refused where the post's seam is at its end, though its mirror image is blended.
- [`round-refused-just-past-a-crease`](#round-refused-just-past-a-crease): a round is refused at radii from 0.41745 to 0.4175, and built just below and just above.
- [`surface-join-ignores-second-knots-across`](#surface-join-ignores-second-knots-across): joining two surfaces whose knots across the joint differ moves the second one off itself.
- [`deform-kept-tangent-turns-end-over`](#deform-kept-tangent-turns-end-over): moving a spline's end while asking for the tangent it already has turns the end over.
- [`deform-rational-end-tangent-weighted`](#deform-rational-end-tangent-weighted): moving a rational spline's end with a tangent asked gives another tangent.

**Solver, boxes and queries**

- [`global-solver-reads-wrong-objects`](#global-solver-reads-wrong-objects): the global solver's maximum, ray and parameter answers are wrong for some set-ups.
- [`point-before-voxel-grid-goes-to-last-cell`](#point-before-voxel-grid-goes-to-last-cell): a point just before a voxel grid is put in its last cell, not its first.
- [`distance-to-skew-box-assumes-square`](#distance-to-skew-box-assumes-square): the distance from a point to a skewed box is wrong.
- [`axis-of-two-close-boxes-lost`](#axis-of-two-close-boxes-lost): the axis between two nearby boxes is always +z when they are close.
- [`perspective-box-called-disjoint`](#perspective-box-called-disjoint): a box seen in perspective is said to be off-screen when it is not.
- [`point-outside-box-called-inside`](#point-outside-box-called-inside): a point outside a 2-D box on one axis is accepted if it is on the edge of the other.
- [`box-sentinels-lose-far-coordinates`](#box-sentinels-lose-far-coordinates): boxes and domains beyond a built-in "large number" are wrong.

**Low-level numbers**

- [`unit-of-extreme-vector`](#unit-of-extreme-vector): the unit vector of a very long or non-finite vector is zero or NaN, with no error.
- [`utilities-overflow-silently`](#utilities-overflow-silently): distances, feet and intersections of points, lines and planes overflow silently.
- [`non-finite-input-answered`](#non-finite-input-answered): NaN and infinite inputs get an ordinary-looking answer.
- [`nan-depends-on-argument-order`](#nan-depends-on-argument-order): whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.
- [`interval-overflow-passes-exclusion`](#interval-overflow-passes-exclusion): an interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.
- [`small-arcs-lose-accuracy`](#small-arcs-lose-accuracy): arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.
- [`conic-evaluation-through-degrees`](#conic-evaluation-through-degrees): points on circles and ellipses lose digits as the angle grows.
- [`bernstein-roots-inexact-and-repeated`](#bernstein-roots-inexact-and-repeated): roots of a Bernstein polynomial lose digits, repeat or come out of order.
- [`polynomial-roots-miscounted`](#polynomial-roots-miscounted): quadratic, cubic and quartic equations get the wrong number of roots near double roots.

**Differences by choice**

- [`no-round-join`](#no-round-join): offset walls come back sharp.
- [`mitred-round-turn`](#mitred-round-turn): a round turning a sharp corner is mitred by default.
- [`closing-round-to-tolerance`](#closing-round-to-tolerance): a round that closes to a point at its end is good to the tolerance, not to rounding.
- [`crossing-rounds-mitred`](#crossing-rounds-mitred): rounds too big for the space between them are mitred.
- [`coil-overlapping-itself`](#coil-overlapping-itself): a coil whose turns overlap.
- [`bevelled-chamfer-corner`](#bevelled-chamfer-corner): a chamfer's corner is bevelled, not mitred.
- [`blend-end-on-squarer-wall`](#blend-end-on-squarer-wall): a round under an overhanging block ends on one plane at each end, but not on the same one.
- [`variable-round-law`](#variable-round-law): a variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.
- [`zero-offset-refused`](#zero-offset-refused): an offset of zero is an error in solidcore and does nothing in scx.
- [`resolution-sized-features`](#resolution-sized-features): what happens below the resolution `c`.
- [`touch-measured-by-gap-or-radius`](#touch-measured-by-gap-or-radius): when two spheres touch.
- [`section-answered-in-another-form`](#section-answered-in-another-form): sections and coaxial pairs given as general curves.
- [`spline-limits-narrower`](#spline-limits-narrower): what a spline may be.
- [`rounding-of-spline-derivatives`](#rounding-of-spline-derivatives): the last digits of spline derivatives and enclosures.
- [`reversed-surface-domain`](#reversed-surface-domain): the domain of a reversed spline surface.
- [`ellipse-parameter-at-seam`](#ellipse-parameter-at-seam): the parameter of a point on an ellipse's seam.
- [`empty-polygon-area`](#empty-polygon-area): the area of a polygon with no points.
- [`part21-hex-case`](#part21-hex-case): the case of binary values in a STEP file.
- [`unbounded-cylinder-height-precision`](#unbounded-cylinder-height-precision): heights on an unbounded cylinder or cone.
- [`polygon-cell-pitch`](#polygon-cell-pitch): the pitch of a grid of odd-sided polygon cells.
- [`edge-tolerance-depends-on-routine`](#edge-tolerance-depends-on-routine): an edge's tolerance depends on which routine made its trim.
- [`cliff-overflow-round-into-wall-refused`](#cliff-overflow-round-into-wall-refused): a convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.
- [`fin-top-round-refused-at-seam-section`](#fin-top-round-refused-at-seam-section): a fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.

**Suspected**

- [`oblique-g2-corner-weight`](#oblique-g2-corner-weight): a curvature-continuous corner where the edges meet at different angles may be slightly off.
- [`tray-fillet-volume-low`](#tray-fillet-volume-low): a filleted tray may lose 1.4e-4 of its volume.
- [`rotating-sweep-silhouette`](#rotating-sweep-silhouette): the outline of a body sweeping along a turning path may be wrong.
- [`seam-angle-peak-missed`](#seam-angle-peak-missed): the largest angle across a seam may be too small.
- [`spline-foot-lost-on-stacked-runs`](#spline-foot-lost-on-stacked-runs): a closest point on a spline surface with stacked parallel runs may be lost.
- [`spline-fit-short-chord`](#spline-fit-short-chord): a spline fitted to points very close together may get all its inner parameters at zero.
- [`extend-sliver-names-parameter`](#extend-sliver-names-parameter): a mirror extension refused for a sliver span names an extension parameter as the distance that works.
- [`tee-union-volume-high`](#tee-union-volume-high): the union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.
- [`bands-meet-between-stations`](#bands-meet-between-stations): the size named for rounds whose bands meet may be too large to build.
- [`signed-pivot-mirror-pairs`](#signed-pivot-mirror-pairs): the least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.
- [`signed-angle-candidates-only`](#signed-angle-candidates-only): the least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.

## Wrong solids

### `edge-sweep-overlaps-its-own-face`

**An edge turned in place over its own face gives a body with two faces lying on each other.**

- Input: a box of side 5 at the origin. The four edges of its bottom face are turned 90° about the z axis through the origin by `non_manifold_rotational_sweep`, with the region B-rep given and no merge.
- Truth: the edge along x from the origin sweeps the quarter disc of radius 5 about the origin in the plane z = 0. That disc lies inside the bottom face, the square [0, 5]², over its whole area of 25π/4. A valid body cannot hold two faces that cover the same area.
- solidcore: writes the four swept faces beside the box without cutting them. Each has the area 25π/4, and the pin's test reads them back as faces of a body. Two of them lie over the bottom face.
- scx: `sweep_selected` refuses with `Boolean(Unsupported(NonManifold))`, because the sector's fin cannot be ordered against the bottom face's at the edge (the two leave in one direction and bend alike). The edges that are not in a plane through the axis are `SweepSolidUnsupported::TurnedEdge`.
- Evidence: the pin's `solidcore/tests/precise_area_holds_its_accuracy.rs`, `quarter_annuli_hold_every_requested_accuracy`; `crates/scx-make/tests/sweep_selected.rs`, `an_edge_turned_over_its_own_face_is_refused`; research 88, "local-make port slice 22 as built".
- Seen: current pin.

### `part-island-under-removed-lump-placed-outside`

**The part of a body that leaves out a lump puts a lump nested inside it in the outside.**

- Input: four nested tetrahedra make five shells. Lump A has a cavity. Lump B sits in A's cavity and has a cavity of its own. Lump C sits in B's cavity. The part asked for is A and C, without B.
- Truth: C lies inside A's cavity by construction, because every point of C is inside A's inner shell (the tetrahedra are scaled copies about nested points). So C's outer shell belongs in A's cavity, and the outside holds A's outer shell alone.
- solidcore: `Brep::part(&[A, C])` in `solidcore-record` `brep/part.rs` gives four regions:
  - the infinite region with shells `[0, 1]`, which are A's outer shell and C's outer shell;
  - A with `[0, 2]`;
  - C with `[1]`;
  - A's cavity, a void, with `[2]` alone.
  The record passes its own `validate`. The cause: the pin looks only at the void directly around a kept lump (B's cavity, which is not in the part) and otherwise falls back to the outside.
- scx: `Brep::part` follows the containers up to the nearest kept space, so C sits in A's cavity.
- Evidence: the pin run on that record (a scratch test in a copy of the pin, not kept), research 88 "io port slice 5 as built" and "io port slice 6 as built"; `crates/scx-boolean/tests/lumps.rs`, `a_lump_under_a_removed_one_stays_in_the_cavity_around_it`.
- Seen: current pin.

### `drafted-cylinder-loses-radial-hole`

**Drafting a drilled, rounded cylinder silently removes the hole.**

- Input: a cylinder with a rounded rim and a radial hole of radius 0.5 at z 59, through the round. The side is drafted by 0.5°.
- Truth: volume 73,333.642, from drafting the plain cylinder and drilling it afterwards.
- solidcore: a closed, valid-looking solid of volume 73,340.867 with no hole in it, and no error. Drafted by 3° it gives 64,086.644 where the truth is 64,081.411.
- scx: refuses (`AtSeam`, when the round is made again).
- Evidence: `crates/scx-offset/tests/draft_rounded_rim.rs`, `a_radial_hole_in_the_round_is_never_lost`; research 88, "PF678 as built".
- Seen: current pin.

### `drafted-notch-split-low-volume`

**A drafted extrusion whose notch splits the section in two is too small.**

- Input: the 10 x 4 rectangle with a V notch from the top, (6, 4) to (5, 1) to (4, 4), extruded 1 with the walls drafted 45° inward (`DraftCorner::Curvature`). The notch's tip meets the base at height 1 / (1 + √10), and two parts go on.
- Truth: volume 22.495725, in closed form: the section's area is quadratic in the height below the split and, for each part, above it (`notched_volume` in the test).
- solidcore: a solid of volume 21.651562 with 9 faces, and no error.
- scx: 22.495725, 10 faces (seven walls, the base and an end cap per part).
- Evidence: `crates/scx-difftest/tests/diff/t_taper.rs`, case `v-notch-splits`; research 88, "make-primitives port slice 3 as built".
- Seen: current pin.

### `capsule-shell-bridges-split-dome`

**Shelling a capsule whose dome is two faces fills the dome's wall with a flat bridge.**

- Input: a cylinder of radius 5 and height 10 under a half ball, the dome split into a band and a cap at z = 12. It is shelled 1 inward and opened at both dome faces.
- Truth: 124π (the solid's 250π + 250π/3, less its cavity). It is also the answer when the dome is one face.
- solidcore: 106π, about 15% too little. Its own test `a_capsule_whose_open_dome_is_two_faces_still_shells_with_its_rim_bridged` asserts this number. #25032 fixed only the one-face dome.
- scx: 124π for one face, for two, and for a dome split down to its base or through its top.
- Evidence: `crates/scx-offset/tests/shell_open_smooth.rs`, `a_dome_in_two_faces_opens_as_one_does` and `a_dome_split_down_to_its_base_opens_as_one_does`; research 74 §90.
- Seen: current pin.

### `chord-round-low-volume`

**A chord-width round between two pipes is a little too small.**

- Input: a pipe of radius 20 and length 240 with a branch of radius 8 up from its axis to 75, and a round 3 wide between its rails where they meet (#25171).
- Truth: volume 312773.063434. The round's part, 39.642704, is integrated over the exact round and the strips of cylinder under it, from no body.
- solidcore: 312773.035762, short by 0.0277, or 7.0e-4 of what the round adds. The body passes its own check.
- scx: 312773.063434, within 2e-8 of the truth.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_pipe_with_a_chord_rounded_branch_shells_inward`; research 88, "PF742 as built".
- Seen: current pin.

### `equal-radius-round-end-groin`

**A round run on into a round of its own radius meets it in a sharp groin, not the corner ball.**

- Input: a block 36 by 16 by 20 with a notch along y through its bottom (x 0 to 16, 6 high, top corners rounded 2.5); the notch's outline rounded 1 on the front and back faces, then its two straight bottom edges rounded 1 (#22150's `bottom_notch_edges_fillet_at_matching_radius_between_outline_fillets`).
- Truth: over each outline round's end arc on the bottom face the ball's centre is fixed on that round's axis (its offset collapses there), so the round is that ball, tangent to the straight round and to the outline round. In each of the four unit corner cubes it leaves an eighth of the ball, `pi/6`. Taken by the second rounds: `28 (1 - pi/4) + pi/3` = 7.056048, a closed form.
- solidcore: 6.483777411997 taken, the closed form of the straight rounds' cylinders run on to the front and back faces and crossing the outline rounds' cylinders, `24 (1 - pi/4) + 4/3`: each corner keeps the two cylinders' common part, `2/3`, with a sharp groin. The body passes its own check; the pin's test asks only that material is taken.
- scx: the same as solidcore, 6.483777411795 (parity, row PF1094 for the ball).
- Evidence: `crates/scx-blend/tests/notch_equal_rounds.rs`; research 88, "blend-feet port slice 26 as built".
- Seen: current pin.

### `thin-step-shell-cavity-too-big`

**A shell over a step thinner than about 2e-5 gets a cavity that is too big.**

- Input: the closed shell of a stepped boss (the body of #25159), with a step `s` between its two tops.
- Truth: the closed-form volume.
- solidcore: for `s` up to 2e-5 the cavity is too big by 0.5 `s` at wall 0.5 and by 0.18 `s` at wall 0.9. It is exact at walls 1.0 and 1.2, and from 2.1e-5 up.
- scx: right for every `s` over its coincidence distance of 1e-5 (PF744). Up to that it may read the two tops as one, and is then out by at most `s` times the area that moves.
- Evidence: `crates/scx-offset/tests/pin_move_pm1_8c.rs`, `a_stepped_boss_shells_to_its_step_at_every_wall`; research 88, "PF744 as built".
- Seen: current pin.

### `shell-rib-at-its-width-relate-conflict`

**A chamfered rib shelled open at a side by exactly its width fails in the Boolean, though thinner and thicker walls build.**

- Input: a 20 x 20 x 14 base with a rib 1 wide along its x = 0 side up to z = 20, chamfered from (0, 19) to (1, 20) in x, z, 20 long in y (#16395, 5710). Shelled inward by a wall `t`, open at the outer side x = 0 or at the rib's inner side x = 1.
- Truth: the closed form. The cavity is the base's with the rib's below the chamfer's inset while `t < 1`; from `t = 1` the rib holds none. At `t = 1` it is 5710 - 18 x 19 x 12 = 1606 open at x = 0, and 5710 - 18 x 18 x 12 = 1822 open at x = 1, where the rib's walls meet and shut the base's cavity off as an enclosed void.
- solidcore: builds 0.4, 0.5, 0.9 and 2 at the truth. At exactly 1, open at either side, it fails in `boolean::topology_intersector::p1::relate` with `RelateConflict` on an edge where the rib's offset walls meet in one plane. Why was not traced. No pin test shells this rib at 1.
- scx: builds every wall, 1 included, at the truth (relative 1e-9).
- Evidence: `crates/scx-offset/tests/pin_move_pm1_3b.rs`, `a_chamfered_rib_shelled_open_at_a_side_is_its_closed_form`; research 88, "offset-loops port slice 2 as built".
- Seen: current pin.

### `distance-angle-chamfer-foot-on-tangent-plane`

**A distance-and-angle chamfer beside a curved face ends on the face's tangent plane, not on the face.**

- Input: a 45° chamfer where a ball meets a plate, on a hemisphere's rim, or on a capped frustum.
- Truth: closed-form volumes. Ball on plate, by the second distance: 1552.99397. Hemisphere: 248.05368 by the first distance, 213.87539 by the second.
- solidcore: the second foot is off the surface. Relative volume errors run from 2e-3 to 5e-1 over the 13 benchmark cases.
- scx: right, or refuses (`AngleNotHeld`, `AlongCurved`) where the angle cannot be held along the edge.
- Evidence: `crates/scx-blend/tests/chamfer_angle.rs`; research 74 §79; research 80, "BL30 as built".
- Seen: earlier pin. The current source still measures the wedge at the edge's middle (`wedge_at_middle`); not run again.

### `turned-over-chamfers-at-a-seam-built-together`

**A slot's rim and a post's foot chamfered together come out too big where the post's seam meets them.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10). The rims meet the foot at two cusps, (25, ±10, 10). All four top edges are chamfered in one call. Two bodies are wrong: the post's wall in two faces, with an edge between them down each cusp, and the wall in one face with its seam down the cusp at y = -10.
- Truth: the volume with the seam elsewhere, a closed form but for one numerical integral: 16230.653924441 for equal chamfers of 1. A seam does not change the solid.
- solidcore, equal chamfers of 1 on all four: 16234.139541423 on both of those bodies, 2.1e-4 too big, and its own check passes them. On the wall in two faces by two distances: 16258.663748 for 1/0.5 and 16258.430745 for 0.5/1, where its body with the seam on the far side gives 16256.919616 and 16257.218277. With the wall in one face and the seam on the far side, or down the cusp at y = +10, it gives the truth.
- solidcore, the two rims and the end's arc alone: the truth, 16220.360346449, on the wall in two faces, but refused (`NoRoom`) on the wall in one face with its seam down y = -10. With the seam down y = +10 it builds the same blend. Where a turn is refused, its source builds the convex and the concave chamfer together instead. On the one-face wall the refusal of the first turn is measured. On the two-face wall that the second turn is refused is inferred from the result, not traced.
- scx: the truth on every one of these bodies. Where the seam is the wall's own it is turned away from the cusp. Where a notch leaves it nowhere to go, the blend is refused, and the edges are never built together.
- Evidence: `crates/scx-blend/tests/turned_over_sides.rs`, `a_wall_in_two_faces_is_chamfered_as_one`, `a_seam_down_a_cusp_is_turned_out_of_the_way` and `a_refused_turn_is_refused`; research 88, "PF915 as built".
- Seen: current pin.

### `blend-end-wall-by-order-round-the-vertex`

**Where a blend ends at two walls, the wall it ends on depends on the order of the edges round the vertex, so a body and its mirror image differ.**

- Input: the body of `report-chamfer-slanted-side-front-upright-corner`, a slab whose leaning front (5 back over 20 up) and 4 x 4 top chamfer meet in an edge that ends at the corner (10, -7.9, 29) of an upright, where the upright's walls x = 10 and y = -7.9 meet. The edge is chamfered by 1 or rounded by 1, as the body is, turned by 90° about z, tilted, and mirrored in x or in y.
- Truth: mirroring a body mirrors its blend, so the volume cannot change. With the blend ended on x = 10, the wall nearer square to the edge, it is 32611.2 less the section's area times the edge's length `L = 4 √(2 + 1/16)`, and with `cos θ = (5/√425)/√2`, θ the angle between the two faces' normals, the section is `sin θ / 2` for the chamfer and `tan(θ/2) - θ/2` for the round: 32608.37027334515 and 32610.385777676845.
- solidcore, chamfer: 32608.370273345146 as it is, turned and tilted; refused (status 1001) mirrored in x or in y.
- solidcore, round: 32610.385777676842 as it is, 32610.485429176617 mirrored in y, 1.0e-1 mm³ more. It ends that one on the wall y = -7.9. With neither side edge lying along the other's wall, its rule (`finish_nx1_end`) takes the first of the two in the order round the vertex, and its test for the squarer wall (`squarest_end_face`) is not asked.
- A second body, the side leaning the other way: a slab whose back side leans in by 1 in 4 under its top edge, the same 4 x 4 top chamfer and an upright flush with the top edge, volume 35400.533333333. Its edge at the corner (10, 17.9, 29) is chamfered by `d`. Ended on x = 10, the volume is 35399.825902 at 0.5, 35397.703607 at 1 and 35389.214427 at 2. solidcore gives exactly these for the body mirrored in x or in y. As it is, and turned by 180° about z, it gives 35399.904567 at 0.5, 0.079 mm³ more (it ends on y = 17.9), and refuses 1 and 2 (status 1001).
- scx: the truth for both bodies in every position. It ends on the squarer wall. That rule is scx's own, not solidcore's. Two walls equally square both cut the blend.
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`, `crates/scx-blend/tests/short_end.rs` (`either_side_of_an_upright_side`); research 88, "PF922 as built".
- Seen: current pin.

### `blend-end-through-a-hollow-crosses-itself`

**A chamfer that ends across a closed hollow leaves the hollow whole, so the body crosses itself.**

- Input: the body of `blend-end-wall-by-order-round-the-vertex` with a closed hollow, the box from (9.9, -7.8, 28.5) to (10.1, -7.6, 28.7), inside the corner the chamfer cuts. The wall the chamfer ends on, x = 10, runs through the middle of the hollow. The edge is chamfered by 1.5.
- Truth: the chamfer opens the hollow's half beyond x = 10. It takes 6.366884973415 (a prism between two planes) less that half's 0.004 off 32611.192: 32604.829115026585.
- solidcore: 32604.825115026582. The hollow's own faces are unchanged and stand partly outside the solid. The same at 3.
- scx: refuses (`geom_end_plane`).
- Evidence: `crates/scx-blend/tests/cap_on_end_face.rs`; research 88, "PF922 as built".
- Seen: current pin.

### `blend-split-spoke-caps-by-body-history`

**Two rounds ending apart at an opening's corner get other faces, or a refusal, when the same body was read back from its record.**

- Input: the pin's post-foot plate (`post_foot_blends_stop_at_a_through_cut_corner`, `post_foot_blends_at_a_triangular_opening`): a post on a plate, a square or right-triangular opening through the plate at the post's corner, the two foot edges that end at the opening rounded or chamfered together by a size short of 5, so that each floor spoke ends inside the opening's rim edge. Each body once as the pin's Booleans leave it and once written to its record and read back.
- Truth: the two bodies are the same shape (same faces, same volume), so their blends are one shape: the plate and post less the opening, with the section along both 10-long foot edges (for the triangle at 4.2: 13126.4 chamfered, 13025.711527953381 rounded). Each cap is flush with the opening's wall across it, so the cap and the wall are one plane.
- solidcore, read back: the closed-form volume, both caps in their walls, the vertex between the walls gone: square 15/39/25 (faces/edges/vertices) at 2, 3, 4.2 and 4.99; triangle 14/36/23 at the same sizes.
- solidcore, as its Booleans leave it: square 16/41/26 at 2 and 4.2, the first cap a face of its own beside its wall, the same volume; triangle refused (`CornerUnsupported`) at 4.2.
- scx: both caps in their walls (the read-back answer) and the closed-form volume for both orders of the edges; one body, so one answer.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`caps_on_split_spokes_are_both_built_into_their_walls`); research 88, "PF1018 as built".
- Seen: current pin.

### `blend-separate-ends-turned-fit-short`

**Two foot blends ending apart at an opening's corner fit a little short of the rim once the body is turned off the world axes.**

- Input: the pin's post-foot plate with its square opening (a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through the plate at the post's corner), turned 30 degrees about z. The two foot edges are rounded or chamfered together.
- Truth: turning changes nothing. The largest size is the rim's length, 5. A chamfer of 5 is 13150 and a round of 2 is 12917.168146928.
- solidcore, square: round 2 at 12917.168146928205, chamfer 5 at 13150, and asked 6, `TooLarge` naming 5.
- solidcore, turned: round 2 at 12917.168146928208. Chamfer 5 is refused, and asked 6, round or chamfer, `TooLarge` names 4.99994 (`RailLeavesFace`). Its exact read of the corner's vertices (`resolved_vertex`, #21240) takes only planes square to a world axis. The turned body goes to the placed-polygon path, which loses 6e-5.
- scx: reads every face in the sweep's own frame with the body's tolerances. Turned, it builds as square: chamfer 5 and round 2 at the closed form, and asked 6, it names 5 to 1e-9.
- Evidence: `crates/scx-blend/tests/separate_ends.rs` (`a_turned_post_foot_blends_as_the_square_one`); research 88, "blend-corners3 port slice 2 as built".
- Seen: current pin.

### `near-tangent-boolean-wrong-solid`

**Booleans of bodies that almost touch give a wrong volume or area.**

- Input: 12 near-tangent families, among them small cubes, a cylinder raised or slid by about 1.5e-5, two boxes a hair apart, and grazing cylinders; also the union of two micron-sized balls.
- Truth: closed-form volumes and areas.
- solidcore: the small-cube family is off by 1e-2 to 1 in volume. The raised and slid cylinders are off by 4e-3 to 2e-2 in area, the grazing cylinders by 1e-5, and the micron balls by 5e-6.
- scx: right on these. The thin lens, the one exception, has [its own entry](#thin-lens-intersection-empty).
- Evidence: research 74 §75.2 and §75.3 (case by case).
- Seen: earlier pin.

### `near-parallel-boxes-union-and-intersection-swapped`

**Two boxes a few microradians apart get a union smaller than either and an intersection bigger than either.**

- Input: two boxes of 4.565119349038742 x 9.907169657794112 x 2.600177689307876. One stands in the world frame. The other's corner is at (3.836136085189068e-5, -2.4741115411508474e-5, 2.6918562464617324e-5), its x axis is (0.9999999999717433, 7.083279657678758e-6, 2.51805193544373e-6), its y axis (-7.083263052395317e-6, 0.9999999999531703, -6.594443218241515e-6), and its z axis their cross product.
- Truth: exact rational arithmetic on the twelve planes. Each box holds 117.599307364931, the intersection 117.598002851733 and the union 117.600611878130.
- solidcore: the union comes back as 117.598002851733 with 12 faces and the intersection as 117.600611878148 with 28, in both orders, and its own check passes both. One difference holds 0.001304513217, which is right, and the other is refused (status 1001).
- scx: refuses all of them (`LooseSection`).
- Evidence: research 88, "PF940 as built".
- Seen: current pin.

### `crossed-cylinders-near-miss-seam-check-fails`

**Two equal cylinders whose axes cross 1.2e-5 apart give an intersection and differences that fail solidcore's own check.**

- Input: two capped cylinders of radius 3.663962852026617 and length four times that, one along x centred at the origin, the other along y centred at (0, 0, 1.243810145078653e-5). This is `near-steinmetz-e1b24bcd75f17656` in the brep-conformance suite.
- Truth: the intersection's volume, 262.332388443124, by integrating its square sections, and its area, 214.793980491802, by integrating each wall's width inside the other cylinder. Both are independent of either kernel.
- solidcore: all seven results have the right volume to 2.5e-10, and the areas are within 4e-6. The union is valid both ways. The intersection both ways, the moved intersection and both differences fail its check: `SmFace::Test` #36, "Face Near missing Seam".
- scx: builds all seven with the right volume to 1.7e-10, and the areas are within 6.1e-6. Its check finds nothing wrong. Two radial-order pieces at the near-tangent places are left undecided because the piece limit runs out.
- Evidence: `crates/scx-boolean/tests/crossed_cylinders.rs`, `equal_cylinders_whose_axes_just_miss`; research 88, "PF943 as built".
- Seen: current pin.

### `boxes-a-hair-apart-difference-empty`

**The difference of two boxes whose faces lie up to 1e-5 apart comes back empty, losing a slab as thick as the resolution.**

- Input: two axis-aligned boxes. In `near-coincident-boxes-c9bc03df1c67d591` (brep-conformance), a is at the origin with size (2.0683647993048684, 6.27166055122219, 5.314753654122437), and b is at (1e-7, 1e-7, 2e-7) with size (2.0683746993048686, 6.27166040122219, 5.314753454222437). In `-dbdf7af7224bb68e`, a has size (1.9031915264055976, 9.951704303429239, 3.3088075536634225), and b is at (-1e-10, 2e-7, -1e-9) with size (1.9031815265055976, 9.951704053429237, 3.3088073546634225).
- Truth: the boxes' overlap, from their intervals. For c9bc, a - b is 7.6e-6 mm³ and b - a is 3.333e-4 mm³, a slab 1e-5 thick on b's far x face. For dbdf, a - b is 3.346e-4 mm³, a slab 1e-5 thick, and b - a is 2.2e-8 mm³.
- solidcore: both differences, in both cases, come back empty with no error, so the slab is lost. Its union and its common each return the first operand, the same body for both operations (c9bc: 68.943419771742 with a first, 68.943745519751 with b first). These are within the resolution times the area (1.1e-3), so they are right to the stated accuracy.
- scx: the union and the common in either order build one box within 7.6e-6 of the truth, with a clean check. The differences are refused, `ThinnerThanResolution`: a solid thinner than the resolution would be lost (research 74 §106 `MR1q`, research 88 `BB1`).
- Also: `-b2a6bedeadac7d2e` (b at (1e-6, 5e-8, -1e-7); a - b is 1.647e-4 mm³, b - a is 2.0e-6 mm³) and `-fc7ea200423beafb` (b at (-1e-8, -1e-8, 0); a - b is 2.274e-4 mm³, b - a is 5.1e-7 mm³). solidcore returns empty differences there too, and the first operand for the union and the common. scx refuses all six results of each (`Trace`, a known refusal; research 88, "PF941 slice 2").
- Evidence: `crates/scx-boolean/tests/boxes_a_hair_apart.rs`, `blocks_a_hair_apart_unite_and_meet_within_the_resolution` and `blocks_apart_by_the_resolution_itself_are_known_refusals`; research 88, "PF941 slice 1 as built" and "PF941 slice 2".
- Seen: current pin.

### `thin-lens-intersection-empty`

**The intersection of two balls that barely overlap comes back empty.**

- Input: two balls of radius 5 overlapping by 1e-6.
- Truth: a lens of volume 7.853981e-12 and area 3.141593e-5 (closed form).
- solidcore: an empty result, reported as success.
- scx: refuses (`ThinnerThanResolution`).
- Evidence: `crates/scx-boolean/tests/thin_lens.rs`; research 74 §75.3 and §77.
- Seen: earlier pin.

### `shelf-gap-merged-past-tolerance`

**A union closes a gap up to 2e-5, twice the coincidence tolerance.**

- Input: a shelf shifted by `d` from a pocket wall, `d` from 1.01e-5 to 2e-5.
- Truth: volume `3968 − 36d`, with the gap left open.
- solidcore: volume 3968 at every probed `d` up to 2e-5, and the right volume at 2.01e-5. At exactly 2e-5 it refuses (status 1001) with the operands swapped, and in both orders when turned in space.
- scx: keeps the gap: 15 faces, 36 edges, 24 vertices.
- Evidence: research 88, "PF48/PF49 as built".
- Seen: current pin.

### `round-just-past-a-split-leaves-gaps`

**A round whose contact lies just past a straight split of its cylinder gives an invalid body.**

- Input: the plate and cylinder of #15934 (a plate 20 x 6 x 11 at y from 4 to 10, a cylinder of radius 5 about the origin), the corner at (3, 4) rounded 2.5, with the cylinder's split 2.5e-5 or 5e-5 from the ball's contact line.
- Truth: volume 2174.948769105242 (closed form), in a valid body, wherever the split is.
- solidcore: that volume, in a body with 5 and 7 failures in its own check: gaps of 2.49e-5 and 4.99e-5 between edges and vertices, where the tolerance is 2e-5. The check also finds 1 failure with the split 1.5e-5 from the contact, and 2 with it 1e-5 short of it. It passes with the split on the contact, 1e-5 past it, and from 1e-4 on.
- scx: the volume, in a valid body, for a split more than the tolerance past. A split nearer than that is refused.
- Evidence: `crates/scx-blend/tests/past_split.rs`, `a_split_at_the_contact_is_refused`; research 88, "PF899a as built".
- Seen: current pin.

### `grazing-drill-first-invalid`

**A drill that grazes a rim gives an invalid body when it is the first operand.**

- Input: a ball of radius 2 cut flat at z = 1.2, and a drill of radius 0.19 whose wall passes the seam vertex of the cut's rim by 0.5e-5 to 1.5e-5. The drill is the first operand of the union, the common part or the cut.
- Truth: the closed-form volume, in a valid body. The ball-first union and common part are the same solids.
- solidcore: the right volume, in a body with 3 failures in its own check, upright and turned. With the ball first the same solid passes.
- scx: exact and valid, but for the refusals at one resolution (PF605).
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `turned-step-union-invalid`

**A union with a step of 2e-5 in a turned frame gives an invalid body.**

- Input: a 20 x 20 x 10 block with two 2 x 2 bosses side by side, 2 and 2.00002 tall, all turned about a skew axis before the unions, the block first.
- Truth: volume 4016.00008, 13 faces, 30 edges, 20 vertices.
- solidcore: the right volume with 13 faces, 28 edges and 18 vertices, and 3 failures in its own check. Every shell of it is refused (`Argument`). Upright, or with the operands swapped, it is valid.
- scx: the exact solid in both frames and both orders.
- Evidence: research 88, "PF605, the design to start from".
- Seen: current pin.

### `wall-chamfer-hair-gap-invalid`

**A chamfer that leaves a 3e-5 gap to the next wall gives an invalid body.**

- Input: a wall chamfer ending 3e-5 short of its neighbour.
- Truth: the closed-form solid with the thin strip left.
- solidcore: a body its own check rejects.
- scx: the exact solid.
- Evidence: research 80, "BL59 as built".
- Seen: earlier pin.

### `as-wide-rim-chamfer-just-past-edge-invalid`

**A chamfer on a sloped basin's rim, 5e-5 wider than the rim, gives an invalid body.**

- Input: the case `1080-chamfer-sloped-basin-1-mm-rim-as-wide-as-the-rim` (a slab less a degree-1 loft, rim from (20, 1) to (80, 50) at z = 30), with the chamfer's leg 1 + 5e-5 in place of 1.
- Truth: the exact chamfer runs 5e-5 past the rim's front edge, so the old front edge is cut and a short notch, about 2.4e-5 long, is left at each end (x = 20 and x = 80, y = 0): 12 faces, 30 edges and 20 vertices, volume 144511.66879247606. The volume falls smoothly with the leg, about 4.324e-4 for each 1e-5 (scx's figures at 3e-5, 4e-5, 5e-5 and 1e-4), and solidcore's own volumes at 3e-5 and 4e-5 agree with scx's to 3e-8. At 1e-3 scx and solidcore give the same body to every printed digit.
- solidcore: 16 faces, 37 edges and 23 vertices, volume 144511.66879247103, and its own check fails. At legs 1 + 4.9e-5 and below it keeps the old front edge within its body tolerance of 2e-5 and gives 12, 28, 18, valid; at 1 + 1e-4 it refuses (NoRoom); at 1 + 1e-3 it gives the truth.
- Cause: not traced. At 5e-5 the front edge lies 1.97e-5 from the chamfer's plane, just inside the 2e-5 tolerance, so it is likely the switch between keeping the edge and cutting it.
- scx: the truth.
- Evidence: research 88, "PF838b as built".
- Seen: current pin.

### `round-over-a-crease-gets-a-sliver-face`

**A round that ends across the crease of two others gets an extra two-edged face, and the body is invalid.**

- Input: a box 60 x 40 x 20, its top edge at y = 40 rounded by 5, then its top edge at x = 60 by 3, then the upright edge at (60, 40) by r, with r from 0.4257 to 0.427.
- Truth: 9 faces, 21 edges and 14 vertices. The round ends across the two top rounds, and the crease between them meets it once on its way. What comes off is 0.618223212 at r = 0.426 and 0.621168661 at 0.427, by two independent integrals (one over the plan, one over the height) that agree to 1e-9.
- solidcore: 10 faces, 23 edges and 15 vertices. The tenth face has two edges, both between the point where the crease crosses the round, (59.99998, 39.57797, 17.01053) at r = 0.426, and the point where it passes y = 40 - r, 0.0098 further on. Its own check fails with one fault, `Loop Orientation: Face Loop has bad orientation`. The volume is right to 1e-9. At r = 0.4256 and below (down to 0.41752) the body is 9, 23, 16 and valid, and from 0.4271 up it is 9, 21, 14 and valid.
- Cause: not traced. Its end is cut by the global merge, which intersects the round's sheet with the whole body.
- scx: the truth.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `boss-on-chamfered-corner-dropped`

**Chamfering a corner that a boss stands on removes the boss without a word.**

- Input: a block 20 × 20 × 10 with a boss 1 × 1 × 5 on its top, from (0.5, 0.5) to (1.5, 1.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer takes the prism under the line x + y = 5, volume 125, and nothing above the top. The boss, volume 5, then stands on nothing: the answer is two solids of 3880 in all, or a refusal.
- solidcore: the chamfered block alone (7 faces, 15 edges, 10 vertices), with no boss and no error.
- scx: refuses (`RollWhy::Loose`).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_boss_only_on_the_corner_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `pocket-corner-on-chamfer-line-non-manifold`

**A chamfer whose face reaches a pocket's corner gives a body that touches itself along an edge.**

- Input: a block 20 × 20 × 10 with a pocket 4 × 4 in its top, 5 deep, from (2.5, 2.5). The upright edge at (0, 0) is chamfered by 5.
- Truth: the chamfer's plane x + y = 5 holds the pocket's upright edge at (2.5, 2.5), z from 5 to 10. The material beside that edge has no thickness there, so four faces meet along it and no manifold solid exists.
- solidcore: a body of 12 faces, 28 edges and 18 vertices, with the pocket's edge lying loose in the chamfer's face, and no error. A pocket that crosses the line is refused as too large.
- scx: refuses (the trim's Boolean cannot place the pocket's upright edge; a pocket of another depth is refused as `RollWhy::Blocked`).
- Evidence: `crates/scx-blend/tests/end_section.rs`, `a_chamfer_that_opens_a_pocket_is_refused`; research 88, "PF819 as built".
- Seen: current pin.

### `body-minus-itself-is-invalid-empty`

**Subtracting a body from itself gives a body solidcore's own check rejects.**

- Input: a block minus the same block, and a cylinder minus the same cylinder.
- Truth: the empty set.
- solidcore: an empty body for which its `is_manifold_solid` is false.
- scx: a valid empty result.
- Evidence: `pin_defects::slice`, recipes `block-minus-itself` and `cylinder-minus-itself`; research 72 §14.13.
- Seen: current pin.

### `point-in-solid-wrong-near-boundary`

**Points clearly outside a solid, but close to it, are called inside.**

- Input: 37 of the 68 T12 recipes, each asked about some 1,300 points. `c` is the resolution.
- Truth: the recipe's exact point test. Only points certain to be on one side count.
- solidcore: 4 to 52 points per recipe on the wrong side, all within 1.5·√3·`c` of the boundary. Most lie 2`c` outside a face and are called in.
- scx: right on all of them.
- Evidence: `pin_defects::slice` (its `Classification` findings); research 72 §14.13.
- Seen: current pin.

### `loft-sheet-crosses-itself`

**A lofted sheet whose sections run against each other is built as a face that crosses itself.**

- Input: `loft_sheet` at degree 1 through the line from (0, 0, 0) to (10, 0, 0) and the line from (10, 0, 5) to (0, 0, 5).
- Truth: the sheet is flat and shaped like a bow tie. Its rulings all pass through (5, 0, 2.5), so it is no face, and its signed area is 0.
- solidcore: returns a body of one face with an area of 7e-15. Its own check finds two faults in it.
- scx: refuses it (`LoftRefusal::Folded`).
- Evidence: `scx-make/tests/loft_sheet.rs::bad_sections_are_refused`; research 88, "PF123 slice 1 as built".
- Seen: current pin.

### `loft-crosses-its-own-end`

**A loft whose second section is far to the side and close above the first comes out with its walls through its own end face.**

- Input: `loft` through squares, each (x, y, side, z) by its low corner. Three: (0,0,10,0), (8,1,8,2), (8,0,10,10), degree 2. Four: the same and (20,0,10,11), degree 3.
- solidcore: volumes 754.2556 and −864.1528. Its full check reports no failure on either.
- Truth, three squares: the walls dip to z = −0.0304, below the first square's plane, and come back up through that square. Every slice of the body is one or two squares, whose corners are polynomials. In all 39 slices taken between z = −0.030 and 0 the two outlines cross. scx's full check of the same body proves three walls through the end face, at least 0.374, 0.374 and 2.396 deep.
- Truth, four squares: scx's full check of the same body proves three walls through the first end face, at least 0.924, 0.924 and 3.827 deep, and two opposite walls through each other, at least 1.478 deep; four pairs of walls next to each other it leaves undecided. The slices agree, as samples: outlines cross in 39 of 39 below the first plane (down to z = −0.4605) and in 31 of 39 above the last (up to z = 13.884, the last square being at 11).
- Cause: `SectionPlanes::reach` keeps the chord-length skin when the skin at the planes' heights has control points farther out sideways, whether or not the first crosses itself.
- scx: refuses both (`LoftRefusal::BackThroughEnd`). At the planes' heights every slice is one square (635.4167 and 848.1536), but that skin swings past the sections' box, which the pin's #24030 says no loft may do. Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `lofts_that_would_cross_their_own_ends_are_refused`. Current pin. The same proof refuses the #15863 ovals at 4 off centre, which the pin builds through their first end face.

**Lofts whose sections go back down** (row PF964) cross their own ends the same way, and two come out inside out.

- Input: `loft` through circles on parallel planes, at least one plane at or below the one before: the eight such cases of the conformance suite's `invalid-calls`, 17eb9ab401c50c5b, be02ce1d3175b30b, 02d7c7e79581069e, a3310817e2a505b9, 6fefa8cf170fae92, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3. Also five squares, each (x, y, half side, height) of its centre: (0.0628, −3.5622, 2.3156, 0), (3.3121, −0.5796, 5.6389, 4.1540), (−0.0385, 2.0569, 5.2397, 5.4236), (1.1716, 1.6496, 2.1569, 1.2687), (3.4517, 1.6753, 5.1091, −2.0174), full digits in the test.
- solidcore: builds all nine, and its own check at `CheckLevel::All` reports no failure on any. Two are inside out: 6ef578551aac7049 has the volume −16.710409351422445 and d25e408b3a5dad3a −82.77350082159795. The squares have 234.6552.
- Truth: scx's full check proves faces crossing in 17eb9ab401c50c5b, be02ce1d3175b30b, 6ef578551aac7049, d25e408b3a5dad3a and 2247d636ea61bbf3, and folds in 17eb9ab401c50c5b, 6fefa8cf170fae92 and d25e408b3a5dad3a. 02d7c7e79581069e and a3310817e2a505b9 are good solids (their last step goes back inside the wall). The squares' shell is proved inside out by the plane of its lowest cap, which has the whole shell on one side, and its volume is +234.655 to within 0.002 by the quadrature: a shell that does not cross itself cannot be both.
- Cause: the loft turns no section round. Its walls follow the sections wherever they go, and the volume's sign is not looked at.
- scx: builds the circles with the same walls, right side out (6ef578551aac7049 encloses +16.710409351422445; the crossings stay, and the full check finds them), and refuses the squares by name (`loft_inside_out`) whichever way round it makes them. Evidence: `crates/scx-make/tests/loft_back.rs`. Current pin.

### `loft-shape-depends-on-place`

**A loft through a circle and squares has another shape when it is moved.**

- Input: `loft`, degree 2, through a square of half side 2, a circle of radius 2 in four quarter arcs 10 above it and a square of half side 6 another 6 above, with the first at z = 60, 0, −8, −16 and 1000.
- Truth: moving the sections moves the body, so its volume is one number.
- solidcore: 395.4360, 395.4360, 386.6919, 394.7064 and 378.0388.
- Cause: the chord lengths between sections are measured between control points in homogeneous coordinates (`dist_cpt_cpt_homo`). Where two sections' weights differ, that length changes with the distance from the origin.
- scx: measures between the points themselves, and has 391.0115763086 at all five. Evidence: `crates/scx-make/tests/loft_slab_tp.rs`, `a_loft_is_the_same_wherever_it_stands`; `loft_runs.rs`, `runs_of_other_weights_are_the_same_wherever_they_stand`. Current pin.

### `crease-read-at-three-parameters`

**A lofted sheet with a 20 degree crease is made one face, because the crease is looked for at three points.**

- Input: `loft_sheet` at degree 1 through four cubics with control points (0, 0), (3, a), (7, -a), (10, 0), a = 1, 4, 2 and 0, at heights 0, 3, 10 and 12.
- Truth: the sections lie at y = 3at(1 - t)(1 - 2t). At t = 1/4 the sheet rises by 0.28125 for each mm of height below the second section and falls by 0.0804 above it, so it turns by 20.3 degrees there. It turns by 11.1 degrees at the third.
- solidcore: one face over all four sections. `find_knots_by_max_continuity` compares the two sides at t = 0, 1/2 and 1, where every section has y = 0. The area is right (128.7141716583673).
- scx: three faces that meet at the creases, with the same area. `NurbsSurface::cuts` proves that the directions agree for every t, or cuts.
- Evidence: `scx-make/tests/loft_sheet.rs::free_form_sections_hold_the_pin_s_areas`.
- Seen: current pin.

### `loft-connector-no-edge-on-soft-column`

**A loft connector between two points of smooth sections gives no edge if the loft already pairs them.**

- Input: `match_loft_section_runs` and `loft_runs` of the closed Catmull-Rom spline through (20, 0), (12, 14), (-6, 16), (-18, 3), (-10, -13), (9, -12) and its copy at half size 10 above, each one drawn curve. Two connectors: the start of span 0 to the start of span 0, and the start of span 2 to the start of span 2.
- Truth: a connector is a point on every section the walls must join, and a vertex of its section that ends a run (the pin's own description). Two connectors on a smooth section make two walls.
- solidcore: one wall, whose one edge is at span 0. It still shows both connectors as edges. With the second connector's upper point moved by 0.0001 of its span there are two walls, with an edge along each connector.
- Cause: `match_runs` first matches without the connectors, and keeps that match if every connector runs through a column of its vertices (`matched_columns`). That counts columns inside a run, which are no edges.
- scx: two walls either way. Only an edge the loft already has makes a connector change nothing.
- Evidence: `scx-make/tests/loft_connectors.rs::a_connector_on_a_smooth_runs_vertex_is_an_edge`; research 88, "PF123 slice 3 as built".
- Seen: current pin.

### `loft-leave-creases-circles`

**An end angle or strength on a loft through circles creases its walls inside one face.**

- Input: `loft_leaving` of two circles of radius 0.8 at z = 0 and z = 2, both ends at -20 degrees and strength 1.2 (the mild loft of the pin's `a_loft_whose_end_angle_and_strength_fold_its_walls_is_refused`).
- Truth: the loft is turned about the axis into itself, so its wall is a surface of revolution, smooth everywhere.
- solidcore: one wall face whose normals either side of each of the circle's double knots (u = 0.25, 0.5, 0.75) differ: by 0 on the sections, 0.055 rad at a tenth of the height and 0.18 rad (about 10 degrees) half way. Its check passes; it does not look for a crease inside a face.
- Cause: `turned_field` turns each control point's homogeneous field about the section's tangent at that point's own place. A quarter's middle point, its end and the next quarter's middle lie on one line in the circle, but their turned fields do not, so the derivative across the sections jumps at the knot.
- scx: the same surface (volume 2.9306740147105375 against the pin's 2.9306740147105366), kept for parity; `scx_check` reports the crease (`Crease`, Sampled). PF980 mends the field.
- Evidence: `scx-make/src/loft/leave.rs::a_leave_creases_a_circle_at_its_knots_as_the_pin_does`; research 88, "PF123 slice 4 as built".
- Seen: current pin.

### `kept-hole-in-rim-band-loses-void`

**A hole kept in a rim round's band is built with the volume of the round without the hole.**

- Input: a cylinder of radius 20 and height 10 with a hole of radius 0.5 about (18.5, 0) from z = 8 up through its top, the top rim rounded 3 (the ring 17..20 of the top is the round's band, the hole's footprint 18..19 lies inside it).
- Truth: the cylinder less its rim round (the spandrel revolved about its centroid, Pappus) less the hole's part below the round's surface z = 7 + sqrt(9 - (rho - 17)^2), integrated over the hole's disc: 12330.552071411532.
- solidcore: builds a solid of 6 faces that its check passes, of volume 12331.793665161726, which is the rounded cylinder without the hole (12331.793665161722) to 4e-12, though the hole's wall and floor are among its faces.
- scx: keeps the hole (`R0` ∩ `B`), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_hole_in_a_rim_round_s_band_is_kept`).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

### `concave-band-boss-lost`

**A boss standing in a concave round's band, taller than the round's fill, is lost.**

- Input: the 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half; a boss of radius 0.5 and height 2 about (20, 12) on the top; the step's foot (y = 10, z = 20) rounded 3. The fill's surface over the boss is z = 23 - sqrt(9 - (13 - y)^2), at most 20.17, so the boss stands 1.8 through it.
- Truth: a concave round only adds material: the step, its fill (40 x the spandrel) and the boss's part above the fill, 28078.682879143245 (closed form, the fill over the boss's disc by Simpson's rule).
- solidcore: 28077.256661176911 with 9 faces, the step and its fill alone: the boss is gone. A hole of the same footprint under the fill is filled in, with the same volume.
- scx: keeps the boss (`R0` ∪ (`B` ∩ `C`)), at the closed form to 1e-9 (`crates/scx-blend/tests/keep_features.rs`, `a_boss_in_a_concave_round_s_band_stands_through_it`). The hole under the fill keeps scx's refusal (`Consumed`): it has no one answer (a closed cavity, or filled).
- Evidence: a run of the pin (`fillet_edges`, r 3) and research 88, "blend-session3 port slice 1 as built".
- Seen: current pin.

## Wrong intersections, projections and sections

### `curve-on-surface-false-overlap`

**A line that crosses or just misses a curved surface is reported as lying on it.**

- Input: three kinds. A line across a cylinder of radius 0.302; a line almost tangent to a sphere of radius 1.0217; a segment cutting a sphere of radius 1.65 along a chord of about 0.25.
- Truth: two crossings, no points, and two crossings (independent interval solver).
- solidcore: one overlap each time, off the surface by 2.57e-4, 6.62e-4 and 4.6e-3. The likely cause is a fixed on-surface tolerance of 0.001 (judged, not proved).
- scx: right.
- Evidence: research 64 §5.3, which has the first two inputs in full; research 63 §4.13.
- Seen: earlier pin.

### `spindle-torus-closest-point-local-minimum`

**The closest point on a self-crossing torus can be on the wrong part of it.**

- Input: a random point and a torus whose tube is wider than its ring: R 1.3558, r 2.4325, and R 1.1456, r 2.0119.
- Truth: distances 0.81314 and 0.45222 (closed form).
- solidcore: distances 1.40730 and 1.47287, each a local minimum.
- scx: right.
- Evidence: `KNOWN_TORUS` in `crates/scx-pin-record/tests/pin_project.rs`.
- Seen: current pin.

### `near-tangent-line-cone-crossing-error`

**A line that crosses a cone twice, very close together, is reported as an error.**

- Input: a nearly tangent line and a cone whose crossings are 1.1e-8 apart.
- Truth: two crossings (independent solver).
- solidcore: the error `no intersection was found`.
- scx: both crossings.
- Evidence: `KNOWN_TANGENT_LINES` in `crates/scx-pin-record/tests/pin_geom_truths.rs`; research 64 §5.3 has the input.
- Seen: current pin.

### `oblique-section-drops-to-constant-height`

**An oblique section of a cylinder can be projected onto it as a flat circle.**

- Input: a gently tilted ellipse on a cylinder, 28 of 240 random arcs.
- Truth: the exact curve in the cylinder's parameters.
- solidcore: a straight parameter curve at the start point's height. The projection runs at a 3-D tolerance of 10, and takes a gentle tilt for none.
- scx: the exact curve.
- Evidence: `t_pcurve::oblique_cylinder_pcurve`; research 63 §4.14.
- Seen: earlier pin.

### `plane-cone-touch-off-the-cone`

**A plane section near a cone's apex reports a touch point that is not on the cone.**

- Input: a plane touching the cone at its apex, where the apex is outside the cone's extent (15 inputs).
- Truth: no intersection.
- solidcore: a tangent point off the bounded cone.
- scx: no intersection.
- Evidence: `pin_defects::ssi_section_by_plane`; research 63 §5.6.
- Seen: current pin (counts from an earlier one).

### `coaxial-surfaces-misclassified`

**Coaxial surfaces that touch are called crossing, or coincident where they only overlap.**

- Input: a sphere touching a cylinder along its equator (27 inputs); two equal cylinders on one axis (46 inputs).
- Truth: a tangent circle; a coincident region over the shared height.
- solidcore: a transversal circle; tangent arcs along the overlap, or the whole surface.
- scx: right.
- Evidence: `pin_defects::ssi_coaxial`; research 63 §5.7.
- Seen: current pin (counts from an earlier one).

### `boundary-range-ratio-drops-shared-edge`

**A side two NURBS patches share exactly is dropped from their intersection, leaving one touch point.**

- Input: the two toe faces of the PF1035 tee beads at leg 22 (`crates/scx-weld/tests/beads.rs`, `pf1035_branch_beads_leg_22_unite`). The first face's min-u side is the second's max-u side: the straight toe edge from (39.32, 10, 0) to (14.98, 13.25, 0).
- Truth: the edge lies on both patches, within 4e-11 at every station sampled (v = 0 to 1), by an independent evaluation of the two nets. It is a tangent curve of the intersection.
- solidcore: `find_boundary_start_points_under` (`surface_intersector/p3.rs`) solves the second face's max-u side against the first face and gets the whole side as one range, with deviations 1.692e-10 and 8.769e-14 at its ends. Each is clamped to at least `EFF_ZERO` (1e-12), so the ratio is 169. That is over the rule's 100 ("deviation changes too much"), and the side is skipped. Only the touch at (14.98, 13.25) is left, and the trace of a crossing curve runs along the edge within about 1e-4 from 38.84 to 35.51, where it ends at the boundary.
- scx: the edge is a `Tangent` stretch, with each pcurve's distance computed. Crossing curves that run into it end at a node there, and the stretch is split. Both end deviations are at rounding, and the rule reads them as even. The pair as a whole is still refused (row PF1053): the crossing curve's span at (38.845, 10.035), where the normals are 0.025° apart, does not certify.
- Evidence: research 88, "PF1053 step 2 as built"; the pin's solve of that side, run directly from a dump of the two faces.
- Seen: current pin.

### `flat-contact-misread`

**A NURBS patch touching a plane to fourth order is answered with nothing, or a line of such contact with two touch points.**

- Input: the plane z = 0 as a bilinear patch over [-0.5, 1.5] x [-0.5, 1.5], against (1) the biquartic Bezier patch z = (x - 1/2)^4 + (y - 1/2)^4 over the unit square, and (2) the quartic-by-linear strip z = (x - 1/2)^4, 0 <= y <= 1. Each net's control heights are +-1/16 (the Bernstein coefficients of (x - 1/2)^4).
- Truth: closed form. (1) touches the plane at (1/2, 1/2, 0) alone; (2) along the segment x = 1/2, z = 0, 0 <= y <= 1. At both the relative curvature form is zero, so neither surface's curvatures tell a touch from a curve of contact.
- solidcore: `global_surface_intersect_with_partial` at tolerance 5e-6, in either order: (1) no curve and no point; (2) two `Touching` points, at (0.49998, 0, 0) and (0.49998, 1, 0), the line's ends on the strip's sides. Where the pin's trace meets such a point, `adv_compute_singularity_point` (`intersect/adv_surface_intersector.rs`) calls it a tangent point or a coincidence, a curve of one point, whatever the contact beyond it.
- scx: (1) right: one touch at (1/2, 1/2, 0), certified, in either order (the flat valley's box holds every critical point and is shallow; row PF1072; `crates/scx-ssi/tests/survey.rs`, `an_isolated_contact_of_order_four_is_a_touch`). (2) right, sampled: `intersect_sampled` answers the segment as one tangent curve from side to side, owing `TangentTrace`, the same bits in either order; `intersect` refuses it, `ssi_singular` (`DegenerateForm`), as it has no proof of a curve of contacts (`a_contact_of_order_four_along_a_line_is_refused_certified_and_traced_sampled`). The pin's tangent pass cannot trace it for two reasons. Its probe circle (radius 2e-3 model sizes) lies inside the band where the surfaces are within the tolerance (about the fourth root of the tolerance wide), so it sees a coincident patch. And its corrector's damping floor of 1e-12 stalls each solve about 1e-3 off the line, so the march stops halfway along.
- Evidence: research 88, "ssi port slice 5 as built", "ssi port slice 7 as built" and "ssi port slice 8 as built"; the pin run directly on the two pairs.
- Seen: current pin.

### `antiparallel-planes-called-coincident`

**Two parallel planes facing opposite ways are called the same plane, however far apart.**

- Input: any two planes with opposite normals.
- Truth: no intersection unless the distance is zero.
- solidcore: coincident.
- scx: right.
- Evidence: `pin_defects::gu_intersect_two_planes`.
- Seen: current pin.

### `best-fit-plane-ignores-points-below`

**A set of points bent below its plane passes as planar.**

- Input: points whose largest distances from the best-fit plane are on the negative side.
- Truth: the largest absolute distance.
- solidcore: the gap is the largest signed distance, so points below the plane count for nothing. The same fit drives the pseudo-box built from points, whose box can then be far from tight.
- scx: right.
- Evidence: `pin_defects::gu_best_fit_plane`, `ps_set`, `ps_tight_about`, `ps_with_normal`.
- Seen: current pin.

### `profile-crossing-missed-when-nearly-parallel`

**Two profile lines crossing at a very small angle are treated as parallel.**

- Input: two lines whose cross product is within 1e-14 of the product of their lengths.
- Truth: one crossing.
- solidcore: none, or the ends of an overlap that is not there.
- scx: the crossing, seen on lines as little as 1e-9 apart.
- Evidence: research 74 (profile crossings); solidcore `prism/profile/crossing.rs`, `line_line`.
- Seen: current pin by reading the source.

### `self-crossing-loop-given-a-turn`

**A loop that crosses itself is read as a simple counter-clockwise one.**

- Input: A(0, 0), B(1e-3, 0), C(0.3, 0.9), D(−0.1995, −7e-7), E(0.2005, 7e-7), F(0.25, −0.8).
- Truth: edge DE crosses AB (exact signs), so the loop has no turn.
- solidcore: a counter-clockwise turn. A crossing is ignored if its signed areas are within 1e-9 of the size squared, which is large against a short edge.
- scx: none.
- Evidence: scx test `a_short_edge_crossed_nearly_along_it_is_seen`; research 88, "PF25 as built"; solidcore `geom/curve_sweep.rs`.
- Seen: current pin (the band is still in the source).

### `flush-contact-without-overlap`

**Two faces in one plane count as in contact even where they do not overlap.**

- Input: two coplanar, opposed faces side by side.
- Truth: no contact.
- solidcore: tests one face's centroid against the other's plane, and never asks whether the faces overlap.
- scx: asks.
- Evidence: `crates/scx-bodyq/tests/flush_contact.rs`.
- Seen: earlier pin.

### `ray-along-box-never-leaves`

**A line running along a box but outside it is said never to leave it.**

- Input: a line parallel to both pairs of sides, starting outside the box.
- Truth: the line is never in the box.
- solidcore: the same answer as for a line inside, `None`.
- scx: tells the two apart.
- Evidence: `crates/scx-frames/tests/corners.rs`, `a_line_along_a_slab_never_leaves_it_and_along_both_never_leaves`; solidcore `query/section_corners.rs`.
- Seen: current pin by reading the source.

### `crossing-of-a-large-box-lost`

**A line through a single point of a large box is said to miss it.**

- Input: an infinite line touching a 2-D box at one point, with large coordinates.
- Truth: one point (exact arithmetic).
- solidcore: no intersection; rounding loses it.
- scx: the point.
- Evidence: `pin_truths::e2_intersect_with_infinite_line`.
- Seen: current pin.

## Hidden lines

### `hidden-line-sliver-missed`

**A short visible or hidden stretch of a curved edge is missed.**

- Input: a face that turns towards the viewer within a 32nd of an edge.
- Truth: the exact turning points on the edge.
- solidcore: samples each curved edge at 32 points, and loses a sliver of 1.4% of a rim.
- scx: exact.
- Evidence: research 74 §43; `crates/scx-hlr/src/outline.rs`; solidcore `hlr.rs`.
- Seen: earlier pin. The 32 samples are still in the current source.

## Files in and out

### `step-units-guessed`

**A STEP file with missing, conflicting or odd units is read at the wrong size without a word.**

- Input: a file with no length unit, two length units, several uncertainties, or an SI base unit that is neither metre nor radian.
- Truth: ISO 10303: the units are the file's, and a file without them has no size.
- solidcore: takes millimetres and radians, the last unit, the last uncertainty, and a factor of 1.
- scx: refuses or reports it, and takes the largest uncertainty.
- Evidence: `t_p21.rs` (`PinUnits`); research 74 §23; solidcore `solidcore-step/src/units.rs`.
- Seen: current pin.

### `part21-grammar-accepted-or-garbled`

**The STEP text reader accepts text the grammar forbids, and garbles some it allows.**

- Input: `#n=();`, `B(1,2)` and `B()` as typed values, `.A-B.` as an enumeration, `\PA\\S\a` in a string.
- Truth: the ISO 10303-21 grammar. The first four are errors and the string is `á`.
- solidcore: accepts the first four, and leaves the string as written.
- scx: refuses them, and decodes the string.
- Evidence: `pin_defects::p21_empty_complex`, `p21_typed_many`, `p21_typed_none`, `p21_enum_dash`, `p21_page_latin`.
- Seen: current pin.

### `iges-surface-altered-on-read`

**Reading an IGES spline surface can change its shape.**

- Input: an IGES 128 surface with a break or with surplus end knots.
- Truth: the surface the file defines.
- solidcore: "repairs" it by averaging control points, and reads only a prefix of arrays that are too long.
- scx: keeps the surface, or refuses.
- Evidence: `pin_defects::iges_128_surface`; research 63 §2.7 (NS5).
- Seen: current pin.

### `faceted-import-short-vectors`

**Small parts in a faceted import get wrong sweeps, arcs and half spaces.**

- Input: a sweep direction shorter than 1e-12; an arc through three points whose cross product is under 1e-12; a half space with a normal that is not of unit length.
- Truth: the direction, the arc and the plane do not depend on scale.
- solidcore: a sweep up to 1e12 times too long or with no volume; a chord in place of the arc; a wrong answer to whether the half space is square to its prism.
- scx: right at any scale.
- Evidence: research 88, "LP2-B1"; solidcore `faceted_exchange/decode_geometry.rs`.
- Seen: current pin by reading the source.

### `record-round-trip-drifts`

**Saving and reading a body again and again keeps changing the record.**

- Input: 474 exported bodies.
- Truth: the second trip should write what the first did.
- solidcore: 86 are equal on the second trip, 226 settle later, and 154 still change after six. Plane origins move by up to 105 mm within their plane. Mass stays within 1.1e-14, so the solid is right and the record is not stable.
- scx: the fault was measured on solidcore only.
- Evidence: [issues-as-filed/j-record-round-trip-not-stable.md](research/issues-as-filed/j-record-round-trip-not-stable.md) (#21927, open when last looked at).
- Seen: earlier pin.

## Meshes

### `display-mesh-folds`

**The display mesh of a rounded tube under a flange folds back on itself 2835 times.**

- Input: the body of `report-round-branch-tube-under-flange-ledge` after its four rounds of 1, with a diagonal of 163.2. It is meshed at `MeshTolerance::display`, a chord with a turning angle of 20°, for chords from 0.02 to 0.002 of the diagonal.
- Truth: no two triangles side by side are over 171.9° apart. The body's faces are smooth, and its sharpest edge is a knife edge of 16°, where the normals are 164° apart.
- solidcore: 2835 pairs over 171.9° apart, in 16,888 triangles at 0.02 to 0.005 and 16,960 at 0.002, with no error and no face named as over its tolerance. With the chord alone it has none.
- scx: none, at the display setting or with the chord alone.
- Evidence: the mesh oracle of `scx-testkit` (`mesh::violations`) on both meshes; research 88, "PF905 as built".
- Seen: current pin.

## Curves and surfaces

### `deform-kept-tangent-turns-end-over`

**Moving a spline's end while asking for the tangent it already has turns the end over.**

- Input: `BSplineCurve::deform_to_end_point_targets` with a specified tangent parallel to the curve's own at that end, in the same sense.
- Truth: the end region needs no turn; the least rotation taking a direction to itself is the identity, so the region is only translated.
- solidcore: builds the "from" and "to" frames with the same arbitrary second axis and negates the "to" one, a half-turn about the tangent. The end region is turned over: its curvature points the other way, though the tangent is the one asked.
- scx: the least rotation, none here (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs` (`make_unit_ortho_into`, `start_to_y = -start_to_y`); `crates/scx-curve/tests/blend_deform.rs`, `the_tangent_it_has_keeps_the_end_region`.
- Seen: current pin, by reading.

### `deform-rational-end-tangent-weighted`

**Moving a rational spline's end with a tangent asked gives another tangent.**

- Input: `BSplineCurve::deform_to_end_point_targets` on a rational curve whose first two (or last two) weights differ, with a specified tangent.
- Truth: the end tangent of a rational curve is along `P1 - P0` of the points themselves (its derivative is `w1/w0 p (P1 - P0)`).
- solidcore: reads the current tangent from the homogeneous points (`drop_w`, `w1 P1 - w0 P0`), so the rotation it makes starts from the wrong direction and the end's new tangent is not the one asked.
- scx: reads it from the points (`crates/scx-curve/src/deform.rs`).
- Evidence: by reading `nurbs/b_spline_curve_n_lib.rs`; `crates/scx-curve/tests/blend_deform.rs`, `a_rational_curve_gets_the_tangent_asked`.
- Seen: current pin, by reading.

### `spline-tangent-backwards-at-cusp`

**A spline's tangent at a cusp points backwards or is zero.**

- Input: a spline with a zero first derivative at the parameter asked (17 inputs).
- Truth: the direction from the first non-zero exact derivative.
- solidcore: a fallback whose sign depends on which half of the domain the parameter is in.
- scx: right.
- Evidence: `pin_defects::curve_nurbs_tangent`; research 63 §3.11.
- Seen: current pin.

### `spline-degree-raise-unstable`

**Raising the degree of a spline with clustered knots gives a very different curve.**

- Input: clustered knots, for curves and surfaces.
- Truth: the same curve, evaluated in exact rationals.
- solidcore: off by 2 to 1e32, with zero or negative weights.
- scx: exact to rounding.
- Evidence: `pin_defects::nurbs_elevate_exact`, `nurbs_surface_elevate`; research 87, QK12b.
- Seen: current pin.

### `spline-split-across-a-break`

**A knot inserted into, or a split of, a spline with a break runs across the break.**

- Input: a spline with an interior knot of multiplicity degree + 1.
- Truth: the two pieces either side, which do not join.
- solidcore: builds a curve across the gap.
- scx: refuses, or keeps the pieces.
- Evidence: `pin_defects::nurbs_insert_knot`, `nurbs_split`.
- Seen: current pin.

### `spline-span-off-by-a-piece`

**A parameter within 1e-12 of a knot can be given the wrong piece of a spline.**

- Input: a spline with knots closer together than 1e-12.
- Truth: the piece the parameter is in.
- solidcore: an absolute 1e-12 moves the ends past such knots.
- scx: compares the knots themselves.
- Evidence: `crates/scx-nurbs/src/knots.rs`.
- Seen: earlier pin.

### `spline-surface-accepts-nonsense`

**A spline surface can be built from NaN weights, NaN knots or infinite points.**

- Input: any of these.
- Truth: there is no such surface.
- solidcore: builds it, and later answers are NaN.
- scx: refuses.
- Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_from_homogeneous`; research 63 §2.7.
- Seen: current pin.

### `curve-built-from-no-direction`

**Lines, circles and ellipses are built from sizes and directions that define none.**

- Input: a line with a zero or non-finite direction, a segment between two equal points, a circle of infinite radius, any ellipse or other conic radii.
- Truth: there is no such curve.
- solidcore: a NaN line; the X axis over [0, 0] for the segment; a conic of any size.
- scx: refuses.
- Evidence: `pin_defects::curve_line_new`, `curve_line2_new`, `curve_line_through`, `curve_circle_new`, `curve_circle2_new`, `curve_ellipse_new`, `curve_ellipse2_new`; the table in `crates/scx-curve/src/error.rs`.
- Seen: current pin.

### `perspective-derivatives-wrong`

**Derivatives of a curve under a perspective map are wrong.**

- Input: a curve mapped by a projective matrix, and its first and higher derivatives.
- Truth: the quotient rule.
- solidcore: projects each derivative as if it were a vector at the point already projected. A spline surface mapped by such a matrix has each point divided by its own row.
- scx: the quotient rule.
- Evidence: `crates/scx-curve/src/projected.rs`, `crates/scx-nurbs-surface/src/edit.rs`; research 86, IN3.
- Seen: earlier pin.

### `surface-jet-one-sided-at-seam`

**A surface's derivatives on its seam are those of the wrong side.**

- Input: a periodic surface evaluated exactly on its seam.
- Truth: the closed-form derivatives.
- solidcore: its spline clamps to the last piece and gives that side's value.
- scx: right.
- Evidence: research 63 §4.6.
- Seen: earlier pin.

### `degenerate-row-test-depends-on-position`

**Whether a spline surface has a collapsed edge depends on where it is.**

- Input: a small row of control points near the origin, or a collapsed row away from it.
- Truth: the row's own extent.
- solidcore: compares the largest absolute coordinate, so it flags the first and misses the second.
- scx: uses the extent.
- Evidence: `crates/scx-surface/src/health.rs`; research 88, "PT44".
- Seen: earlier pin.

### `planar-region-accepts-crossing-loops`

**A planar region can be built from loops that bound no region.**

- Input: loops that cross or touch, a hole outside the outer loop or inside another hole, arcs whose ends are on different circles.
- Truth: not a region.
- solidcore: builds it.
- scx: refuses.
- Evidence: `crates/scx-planar/src/error.rs`.
- Seen: earlier pin.

### `loft-pairing-band-misses-walk-end`

**A loft finds no way to pair two outlines that can be paired.**

- Input: outlines where the matching run ends away from its middle.
- Truth: a pairing that exists, by construction.
- solidcore: the search band is centred on the run's middle and leaves the end outside, so no pairing is found.
- scx: finds it.
- Evidence: `settle` in `crates/scx-make/src/loft/pair.rs`; research 75, MK9.
- Seen: earlier pin.

### `thicken-refuses-far-side-of-creased-cut`

**A sheet that ends at the far side of a creased seam is not thickened, though its mirror image is.**

- Input: half of a drop-shaped wall. The wall's section is the cubic with control points (0, 0), (20, 30), (-20, 30), (0, 0), closed with a corner at its cut, and it is 10 high. The half is u in [0.5, 1], thickened by 0.5 to either side.
- Truth: 10(L/2 ± θ/8), with L = 26.8519943 the half section's length and θ = 2.1587989 the angle it turns through: 136.9584703 on the outside of the bend and 131.5614730 on the inside. The other half, u in [0, 0.5], is its mirror image and has the same two volumes.
- solidcore: builds u in [0, 0.5] (136.9584307 and 131.5614411) and refuses u in [0.5, 1] both ways with `LoopGapUncertified`. Called on the shell executive (`shell_brep`), not through the ops `thicken`.
- scx: the same fault. It builds u in [0, 0.5] (136.9584607 and 131.5614668) and refuses u in [0.5, 1] both ways, as a `LoopOpen` defect, or as `Sheet(Wall)` where the net carries a period.
- Evidence: research 88, PF812 and PF814 under "PF717 as built", from probes that were not kept as tests.
- Seen: current pin.

### `rim-refused-where-seam-is-at-its-cusp`

**A slot's rim is refused where the post's seam is at its end, though its mirror image is blended.**

- Input: the slot and post of #24691 (a bar 20 wide and 10 high with a half round end, its other end running tangentially into a post of radius 10), the post's wall one face with its seam down the cusp (25, -10). The rim at y = -10 is blended alone by 1.
- Truth: the seam does not change the solid, and the body is its own mirror image in y = 0. What comes off is the section over 50: 25 for the chamfer and 50(1 - π/4) = 10.730091830 for the round, so 16258.185307180 and 16272.455215350 are left.
- solidcore: both are refused, `NoRoom(RailLeavesFace)`, at (25, -10, 10). With the seam down (25, 10) instead, the mirror image of this rim (the one at y = 10) is built at the truth, and so is either rim with the seam away from its cusp.
- Cause: `tangent_end_rib` reads the rib's two ends on the post's cylinder one at a time. The end on the seam is read as u = 0 and the other, just short of the seam, as u = 58.18 of 62.83. The first guesses along the rib are then spread over the whole way round, and no station solves (`RibStationNotSolved`). In the mirror image the other end is at u = 4.65, so u = 0 is the right side. The correction was tried in a copy of the code only: with the seam's end read as 62.83 there, both blends build at the truth.
- scx: the truth for both.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `a_slots_rim_runs_out_wherever_the_posts_seam_is`; research 88, "PF936 as built".
- Seen: current pin.

### `round-refused-just-past-a-crease`

**A round is refused at radii from 0.41745 to 0.4175, and built just below and just above.**

- Input: the box of `bug:round-over-a-crease-gets-a-sliver-face`, its upright edge rounded by r from 0.41745 to 0.4175. The round's edge on the wall x = 60 reaches the second top round at r = 5 - sqrt(21) = 0.4174243.
- Truth: the same solid as just above the band. 0.593474906 comes off at r = 0.4175, by the same two integrals.
- solidcore: refused at 0.41745, 0.41747 and 0.4175, "Fillet Solver Error: Unable to Process Rollover". 0.41744 (9 faces, 20 edges, 13 vertices) and 0.41751 (9, 22, 15) are built, and are valid.
- Cause: `find_rollover_side_edge` finds no side edge at the start of the interval in which the rail rolls over (`RolloverIntervalNotAtEdge`, index 0). Here the rail's end is 2.6e-5 to 7.6e-5 past the vertex. Why that is too near was not traced.
- scx: builds 0.41746 to 0.4175 at the truth, to 2.7e-7. It refuses 0.41743, which solidcore builds, to 0.41745.
- Evidence: `crates/scx-blend/tests/bend_ends.rs`, `an_upright_round_runs_on_into_the_top_round`; research 88, "PF947 as built".
- Seen: current pin.

### `surface-join-ignores-second-knots-across`

**Joining two surfaces whose knots across the joint differ moves the second one off itself.**

- Input: two biquadratic 4 x 3 nets, `P[i][j] = (i, y0 + j, 0.3 i^2 + 0.1 i (y0 + j))` with `y0` 0 and 2, so they meet along `y = 2`. Their knots along the joint are `[0, 0, 0, 0.5, 1, 1, 1]` and `[0, 0, 0, 0.2, 1, 1, 1]`. They are joined along v with tolerance 1e-6.
- Truth: the joined surface's second half is the second surface. The distance was found by solving for the second surface's parameters in double precision, independently of both kernels.
- solidcore: the second half is up to 0.0486 off the second surface. `nurbs::srf_tool::p3::join` checks only the net sizes and degrees across the joint, then puts the second surface's rows on the first surface's knots.
- scx: `NurbsSurface::joined` refuses the pair (`LinesUnpaired`). A caller makes the knots compatible first.
- Evidence: a probe of the pin's `join` on these nets; research 88, "surface port slice 3 as built".
- Seen: current pin.

## Solver, boxes and queries

### `global-solver-reads-wrong-objects`

**The global solver's maximum, ray and parameter answers are wrong for some set-ups.**

- Input: a projected maximum; a ray fired at a tree; a solution with objects of different kinds.
- Truth: direct evaluation.
- solidcore: the maximum starts from 1e20 and finds no solution. The ray takes its order from the wrong tree's children and fails. The parameter count uses the first object's kind for all of them, and answers object 0, axis 0 past the end.
- scx: right.
- Evidence: `pin_defects::gsolve_projected_maximize`, `gsolve_rayfire`; `t_gsolve::sol_object_for_parameter`.
- Seen: current pin for the first two, earlier pin for the third.

### `point-before-voxel-grid-goes-to-last-cell`

**A point just before a voxel grid is put in its last cell, not its first.**

- Input: `(-5, 2, 0.5)` in a unit grid with 4 cells a side.
- Truth: cell `(0, 3, 2)`, with the point clamped to the grid.
- solidcore: `(3, 3, 2)`, from a negative number cast to an unsigned one. Grids near the limit of `f64` also get infinite cell ends.
- scx: right.
- Evidence: `pin_defects::ht_voxels`; `truth_tv14.rs` in `scx-algo`, `a_point_before_the_box_is_in_the_first_voxel`; research 83 §9.
- Seen: current pin.

### `distance-to-skew-box-assumes-square`

**The distance from a point to a skewed box is wrong.**

- Input: a pseudo-box whose axes are not square.
- Truth: the distance to the parallelepiped.
- solidcore: treats its faces as square.
- scx: right.
- Evidence: `pin_defects::pb_point_queries`.
- Seen: current pin.

### `axis-of-two-close-boxes-lost`

**The axis between two nearby boxes is always +z when they are close.**

- Input: two boxes 1e-8 apart along x.
- Truth: +x.
- solidcore: +z. It compares a squared length with a length, so offsets below 1e-6·√scale count as none.
- scx: +x. Found from the EC1/EC2 research by @N3MI.
- Evidence: `pin_defects::e3_pair`; scx test `cone_axis_of_a_small_offset`; research 80, EC2b.
- Seen: current pin.

### `perspective-box-called-disjoint`

**A box seen in perspective is said to be off-screen when it is not.**

- Input: a box reaching the viewer's plane, so its image is unbounded.
- Truth: the image is unbounded and meets the view.
- solidcore: a bounded or NaN box, hence "disjoint".
- scx: unbounded.
- Evidence: `pin_defects::pb_project`, `pb_project_disjoint`.
- Seen: current pin.

### `point-outside-box-called-inside`

**A point outside a 2-D box on one axis is accepted if it is on the edge of the other.**

- Input: a point beyond the box in x, with y on the box's boundary.
- Truth: outside.
- solidcore: inside to tolerance, and mapped into the domain.
- scx: outside.
- Evidence: `pin_defects::e2_point_tol`, `e2_point_map_to_domain`; research 83 §10.
- Seen: current pin.

### `box-sentinels-lose-far-coordinates`

**Boxes and domains beyond a built-in "large number" are wrong.**

- Input: coordinates past 1e20, or domains past 1234567.
- Truth: exact arithmetic.
- solidcore: boxes started at ±1e20 lose coordinates beyond it; a domain past ±1234567 has its ends swapped. The middle of the box [1e20, 1e20] is given as 2e20.
- scx: no such numbers.
- Evidence: `pin_defects::pb_bounding`, `domain_working`, `e2_mid`; `pin_truths::e1_hull` and the other `hull` entries.
- Seen: current pin.

## Low-level numbers

### `unit-of-extreme-vector`

**The unit vector of a very long or non-finite vector is zero or NaN, with no error.**

- Input: a vector whose squared length overflows (components past about 1e154), or one that is not finite.
- Truth: the direction without overflow; none for a non-finite vector.
- solidcore: zero or NaN, answered as success. A mirror becomes the identity, a rotation becomes a scaling, and a frame keeps a non-finite origin.
- scx: scales first, and refuses non-finite input.
- Evidence: `pin_defects::v3_normalized`, `v2_normalized`, `v3_make_unit_ortho_vectors`, `tr_reflection`, `tr_rotation`, `tr_into_plane_frame`, `tr_orthonormal_frame`, `tr_axis_squared_frame`, `axis_along_own_axes`, `box_extent_along`, `plane_offset_square_to`, `offset_quad`, `tf_mirror_simple`, `frame_new`.
- Seen: current pin.

### `utilities-overflow-silently`

**Distances, feet and intersections of points, lines and planes overflow silently.**

- Input: coordinates near the ends of the `f64` range. Projecting `[2e-308, 1e300, 0]` to the plane y = 1 leaves y at 1e-5.
- Truth: exact arithmetic.
- solidcore: 0, NaN or infinity as an answer.
- scx: right, or refuses.
- Evidence: `pin_defects::gu_line_closest_point`, `gu_line_point_distance`, `gu_point_project_to_plane`, `gu_line_line_closest_point`, `gu_line_plane_intersect`, `gu_line_plane_intersect_uv`, `gu_intersect_three_planes`, `gu_segment_point`, `gu_triangle_decomposition`, `gu_parallelogram_cross_vectors`.
- Seen: current pin.

### `non-finite-input-answered`

**NaN and infinite inputs get an ordinary-looking answer.**

- Input: an infinite line against a box, an infinite or NaN period, a non-finite matrix, basis or offset, a list with a NaN in it, a scale that underflows to zero.
- Truth: there is no answer, or the one exact arithmetic gives.
- solidcore: a clipped line, an empty list or a whole interval, NaN eigenvalues, a NaN basis kept, a list left unsorted, and "undecided" for the zero scale.
- scx: refuses, or gives the exact answer.
- Evidence: `pin_defects::e3_intersect_line`, `e3_line_hit_count`, `pb_intersect_line`, `e1_intersect_periodic`, `mx_eigen`, `pb_basis`, `pb_expand_union`, `e1_point_inversion`, `tr_concat`, `gu_sort`, `tr_is_regular`.
- Seen: current pin.

### `nan-depends-on-argument-order`

**Whether a NaN survives a maximum, a minimum or a box depends on the order of the arguments.**

- Input: a NaN among the values. Related: a negative scale leaves an interval upside down.
- Truth: the same answer in either order.
- solidcore: a comparison that is false for NaN keeps whichever came first.
- scx: one rule for every order.
- Evidence: `pin_truths.rs`: `max2`, `min2`, `max3`, `min3`, `max4`, `min4`, `scaled_zero_of_each`, `scaled_zero_n`, `e1_hull`, `e1_expanded`, `e1_hull_value`, `e2_hull`, `e2_hull_point`, `e2_expand_scale`, `e2_expanded_vec`, `e3_hull`, `e3_hull_point`, `e3_expand`, `pe_values`, `pe_set_min_max`, `pe_pair`; `crates/scx-num/tests/truth_oracles.rs`.
- Seen: current pin.

### `interval-overflow-passes-exclusion`

**An interval that overflows becomes NaN, so a test meant to rule something out passes wrongly.**

- Input: wide intervals whose product or sum overflows.
- Truth: an interval that contains every result.
- solidcore: NaN ends.
- scx: infinite ends.
- Evidence: `pin_defects::r_wide`; research 79, TE0.
- Seen: current pin.

### `small-arcs-lose-accuracy`

**Arcs, fillet centres and unit directions in 2-D are refused or wrong for small or thin input.**

- Input: short chords, small triangles, nearly parallel sides. One is (1, 0), (1e-13, 1), (1e-6, 1e-6), whose arc sweeps 3.1415886535859934.
- Truth: exact integers and rationals.
- solidcore: fixed floors of 1e-9 and 1e-12 and plain `f64` conditioning. The example is off by 1.7e-10 relative, and others are wrong in the first digit. 49 arcs take the long way round for the short, or the reverse. Inputs where the exact decision is right and solidcore is wrong: 181 for `three_point_circle_2d` (105 by the area floor, 27 by the chord floor, 49 long or short), 791 for `arc_third_point_2d`, 115 for `tangent_arc_centre_2d`, 113 for `circumcentre_2d`, 103 for `unit_between_2d`, 78 for `left_normal_between_2d`, 71 for `bisector_centre_2d`, 16 for `unit_2d` and 5 for `is_square_to_radius_2d`.
- scx: right to rounding.
- Evidence: `pin_defects::three_point_circle_2d`; `pin_arc.rs` (`unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d`, `bisector_centre_2d`, `is_square_to_radius_2d`, `circumcentre_2d`, `arc_third_point_2d`). Every input is listed in `docs/research/79-data/sk2-better.tsv`.
- Seen: current pin.

### `conic-evaluation-through-degrees`

**Points on circles and ellipses lose digits as the angle grows.**

- Input: a circle or ellipse at a large parameter.
- Truth: the radian angle in double-double.
- solidcore: turns the angle into degrees, folds it and turns it back. At t = 1e5 the point is off by about 1e-11 of the radius, and derivatives carry a rounded π/180 for every order.
- scx: within six roundings.
- Evidence: `conic_defects!` in `pin_defects.rs` (`curve_circle_point`, `curve_circle_jet`, `curve_ellipse_point`, `curve_ellipse_jet` and the 2-D ones).
- Seen: current pin.

### `bernstein-roots-inexact-and-repeated`

**Roots of a Bernstein polynomial lose digits, repeat or come out of order.**

- Input: coefficients `[1e-12, -0.2545316193327256]`; or a root exactly at a split point.
- Truth: `1e-12 / 0.2545316193337256` = 3.928784968318077e-12 for the first; one root, in order, for the second.
- solidcore: 3.9287849503636535e-12, wrong by 1.4e-8 relative, because 64 halvings stop too soon. The second gives `[0.5, 0.5, 1.0]`.
- scx: right.
- Evidence: `pin_defects::bern_roots`, `bern_roots_shapes`, `bern_roots_known`.
- Seen: current pin.

### `polynomial-roots-miscounted`

**Quadratic, cubic and quartic equations get the wrong number of roots near double roots.**

- Input: clustered and nearly double roots.
- Truth: exact root counts and enclosures.
- solidcore: roots missed or invented, digits lost, order not ascending. 2,750 differences were checked against exact roots.
- scx: right; all 34 recorded failures pass.
- Evidence: research 71 (summary and §5); research 87, QK11.
- Seen: earlier pin. One case, #22595, has since been fixed in solidcore.

## Differences by choice

Neither answer is wrong, or the two were not asked the same thing.

### `no-round-join`

**Offset walls come back sharp.** solidcore's offset has no option for a rounded join, so a rounded shell or thicken cannot be asked for, and it gives the sharp one. Against rounded truths that reads as a relative volume error of 1.0e-2 on `thicken/angle-bracket-rounded`, 4.3e-2 on `shell/box-open-top-outward` and 2.5e-3 on `shell/l-block-open-top`. scx builds round joins for shells and refuses them for thicken (`JoinWhy::Round`). Evidence: research 74 §90 and §95. Current pin.

### `mitred-round-turn`

**A round turning a sharp corner is mitred by default.** solidcore's default mitres the turn, which cuts `(1 − π/4)(5/3 − π/2)r³` deeper per corner than a rolling ball. scx's default follows the ball where it can. On the L prism the ball gives V 177.42388661871328 and A 198.60735976900786, and the mitre gives V 177.3827387166889 and A 198.66813185602746. solidcore can be asked for the ball as well. The cases `every-pocket-rim-edges-r2` and `every-pocket-floor-and-rim-edges-r2` give the mitred volume as their truth; `t_fillets` holds scx to the ball's (20911.749780915474 and 20994.522664680597). Evidence: `crates/scx-blend/tests/l_prism_turn.rs`; research 88, "PF505 as built". Current pin.

### `closing-round-to-tolerance`

**A round that closes to a point at its end is good to the tolerance, not to rounding.** In the cases `report-fillet-concave-arc-and-front-top-edge-together-solver-residues`, at radius 2, 5 and 7, a concave round ends in a point where it rolls over a convex one. solidcore's volumes are 8.5e-5, 4.9e-4 and 1.3e-3 mm³ under an independent integral (9584.0539953, 9484.8707744 and 9368.9535799), which is 1.4e-7 of the body at most. scx's are within 2e-6. The step that loses it was not traced. Evidence: `fillets_count.txt`; research 88, "PF901 group 8 as built". Current pin.

### `crossing-rounds-mitred`

**Rounds too big for the space between them are mitred.** solidcore mitres two rounds that cross (#23105: volume 59677.6979 at radius 2). scx refuses them as too large. Evidence: `crates/scx-blend/tests/pin_move_pm1_3cbd.rs`. Current pin.

### `coil-overlapping-itself`

**A coil whose turns overlap.** A rectangle from radius 5.438810721799221 to 6.438810721799221, 1.662592294022045 high, screwed two turns at pitch 0.5489166581800072 covers some places twice. The sweep covers itself, and the conformance suite it comes from expects a refusal. solidcore builds the union of the turns on purpose (#24205; 30 faces, volume 82.521678695893, which is the closed form `pi (R^2 - r^2)(height + pitch)`) and does not say that they overlap. scx also builds the union of most such coils, and refuses this one because its copies' crossings are not decided (`Screw(Meeting(Planar(Undecided)))`), which is a gap of ours (PF969). Evidence: research 88, "PF656 as built" and "PF940 as built". Current pin.

### `bevelled-chamfer-corner`

**A chamfer's corner is bevelled, not mitred.** Eight `wr657` rows of `offset_replay_count.txt` read `differs` because solidcore's chamfer bevels the corner and the test's mitres it. The two bodies offset are different. Evidence: research 81. Current pin.

### `blend-end-on-squarer-wall`

**A round under an overhanging block ends on one plane at each end, but not on the same one.** The box `[-50, 50] x [-25, 25] x [0, 10]` stands under a block that flares out from its top outline by 52° (#23767). One edge between the two is rounded by 2. Its ends are between the box's end, square to the edge, and the block's slanted end. solidcore takes the first of the two in the order round the vertex: the box's end at one end of the edge and the slanted one, extended, at the other. scx takes the squarer, the box's end, at both, so its solid does not depend on that order. Both are one plane at each end. A long edge gives 121397.037385 in scx and 121397.023878 in solidcore, a short one 121390.247989 and 121390.234482. Each is the closed form for its own ends. Where the order makes a body and its mirror image differ, it is a bug: [`blend-end-wall-by-order-round-the-vertex`](#blend-end-wall-by-order-round-the-vertex). Evidence: `crates/scx-blend/tests/pf21_e3_overhang.rs`; research 88, "PF922 as built". Current pin.

### `variable-round-law`

**A variable-radius round differs from the benchmark's closed form by 1.7e-5 to 9.3e-5.** The closed form defines the round by its cross-section, and solidcore rolls a ball. scx builds the cross-section round and refuses the ball (docs/04, BL56). Evidence: research 80, BL56; research 74 §79. Earlier pin.

### `zero-offset-refused`

**An offset of zero is an error in solidcore and does nothing in scx.** Offsets of 2 km go past solidcore's cap and are built by scx. Evidence: `offset_replay_count.txt`. Current pin.

### `resolution-sized-features`

**What happens below the resolution `c`.** solidcore builds a block thinner than `c`; scx refuses it (`Size`). Faces 0.1`c` and 0.5`c` apart stay separate in solidcore (7 and 8 patches) and become one in scx (6). Evidence: `pin_defects::slice`; research 72 §14.13. Current pin.

### `touch-measured-by-gap-or-radius`

**When two spheres touch.** solidcore compares the gap `r²/2` with the tolerance and scx compares the radius of the circle, so a circle of radius 1e-3 at tolerance 1e-6 is a touch in one and a crossing in the other. Evidence: research 83 §9. Earlier pin.

### `section-answered-in-another-form`

**Sections and coaxial pairs given as general curves.** solidcore answers coincident planes, cones cut through the apex and coaxial cones with a general result. It also splits at seams and leaves out pieces outside the extent in other ways. scx names the exact case. Evidence: `pin_defects::ssi_section_by_plane`, `ssi_coaxial`; research 63 §5.6 and §5.7, with counts. Current pin (counts from an earlier one).

### `spline-limits-narrower`

**What a spline may be.** solidcore refuses unclamped ends, degrees above 17 or 18, weights outside [1e-3, 100], evaluation at a domain's ends or corners, splits outside [0, 1], and Bernstein indices or parameters out of range. scx takes them. Evidence: `pin_defects::nurbs_surface_new`, `nurbs_surface_point`, `nurbs_surface_jet`, `nurbs_surface_jet4`, `nurbs_surface_eval_many`, `nurbs_surface_eval_grid`, `nurbs_point`, `nurbs_binomial`, `nurbs_bernstein`, `nurbs_bezier_split`; research 63 §2.7. Current pin.

### `rounding-of-spline-derivatives`

**The last digits of spline derivatives and enclosures.** The two sum in different orders, and solidcore's sums about the origin carry more rounding. scx's enclosures are tighter; both contain the truth. Evidence: `pin_defects::nurbs_derivs`, `curve_nurbs_jet`, `nurbs_surface_enclose_over`, `nurbs_surface_enclose_over4`, `nurbs_surface_enclose_point`, `nurbs_surface_enclose_piece`. Current pin.

### `reversed-surface-domain`

**The domain of a reversed spline surface.** solidcore reflects about the sum of the domain's ends and scx negates the parameter. The surface is the same. Evidence: `pin_defects::nurbs_surface_reversed`; research 63 §3.9. Current pin.

### `ellipse-parameter-at-seam`

**The parameter of a point on an ellipse's seam.** It may be 0 in one and a full turn in the other, or differ in the last digit (57 inputs). Evidence: `pin_defects::curve_ellipse_invert_on`. Current pin.

### `empty-polygon-area`

**The area of a polygon with no points.** solidcore fails and scx answers 0. Evidence: `pin_defects::gu_polygon_area`. Current pin.

### `part21-hex-case`

**The case of binary values in a STEP file.** solidcore keeps lower-case digits and scx writes them in upper case. Evidence: `pin_defects::p21_lower_hex`. Current pin.

### `unbounded-cylinder-height-precision`

**Heights on an unbounded cylinder or cone.** solidcore's surface runs over [−1234567, 1234567], and loses about 1e-10 in height. That is a limit of its precision, not a wrong answer. Evidence: research 63 §4.6. Earlier pin.

### `polygon-cell-pitch`

**The pitch of a grid of odd-sided polygon cells.** solidcore spaces them by width plus web, wider than one web between neighbours needs, so fewer cells fit (22 of 240 inputs). scx uses the exact pitch. Evidence: `t_cell_grid.rs`; research 86, IN9 and IN11. Earlier pin; solidcore has since moved this code out of the kernel.

### `edge-tolerance-depends-on-routine`

**An edge's tolerance depends on which routine made its trim.** The same edge gets 3.8597e-5 or 4.1805e-5. Both cover the gap. Evidence: [issues-as-filed/g-trim-raise-depends-on-caller.md](research/issues-as-filed/g-trim-raise-depends-on-caller.md). Earlier pin.

### `cliff-overflow-round-into-wall-refused`

**A convex round over a cliff whose rail runs on into a wall is refused, though its own rule builds it.** The stepped bar of WR-631 is the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20. Its convex edge at (10, 5) rounded by 4 runs past the 3 wide step, and its rail there would run on under the wall at x = 7. solidcore refuses it (`RoundIntoMaterial`). Its cliff overflow builds the same kind of round where the rail stays clear (radius 6 at (10, 0), radius 2 here): the body less the corner region outside the ball's circle, clipped to the faces. scx applies that rule here too and builds the body less the region `{0 <= u <= 3, 0 <= v <= 4}` outside the circle, trimmed at the wall: volume `1700 - 20 * 3.3915630998811643 = 1632.1687380023768`, the closed form of the pin's own `removed_area`. The concave round of 8 at the step's foot (7, 5) is refused by both: the ball rolled on the step's rim has its foot above the wall's top (scx `RollWhy::OffFace`). Evidence: `crates/scx-blend/tests/rails_off_faces.rs` (`the_stepped_bar_overflows_as_the_pin_builds`, `a_concave_round_past_both_rims_is_refused`); research 88, "blend-solver port slice 1 as built" and "slice 2". Current pin.

### `fin-top-round-refused-at-seam-section`

**A fin top's round of 0.93 on a tube whose seam lies in the fin's side is refused, though it has a closed form.** The part is #19476's tube of radius 10 with a fin 0.62 thick at y = -0.62 to 0, rooted by rounds of 1. Its fin top's edge against the tube is rounded. solidcore builds radii 0.5, 0.85 and 1, but refuses 0.93 (`TooLarge`, `RailLeavesFace`). Its own test says why: the rail leaves the fin's top at the section through the vertex where the tube's seam splits the edge, and solidcore's closed-rail check then reads the off-face run as wrapping past both ends. The seam is a choice of representation, not of shape. scx's tube has no seam edge there, so scx builds the round. Its volume meets the test's closed form (`fin_top_round_volume`, the ball's section integrated over the fin's top between the root rounds) to 1e-6 relative. A refusal by solidcore is not a bug where it does not claim the input. This one is listed because scx answers differently on purpose. Evidence: `crates/scx-difftest/tests/diff/t_blend_replay.rs` (`tangent_rollover.rs::a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93`, judged against the closed form); pin `solidcore-ops/tests/tangent_rollover.rs`; row PF1054, closed as not needed. Current pin.

## Suspected

solidcore looks wrong here, but there is no independent truth yet, or the claim comes from reading code.

### `oblique-g2-corner-weight`

**A curvature-continuous corner where the edges meet at different angles may be slightly off.** In `cov-fillet-g2-oblique-three-edge-corner#3` the edges meet at 105° and 93.8°. The shared weight (every edge given the first one's) was seen only in the recorder's `blend_setback_open` op, whose engine error the case file records. The `blend_ordered` path the difftest runs builds the exact sections, as scx does: since PF911 scx's three runs take off r²(cot(φ/2) − (π−φ)/2) for their own angles (to 5e-9), and its volume, 4731.954354, agrees with solidcore's to 5e-7. That the `blend_ordered` path is sound is inference from that agreement, not a truth of the corner patch, which is open (PF1011). Evidence: `fillets_count.txt`; research 88, "PF911 as built". Current pin.

### `tray-fillet-volume-low`

**A filleted tray may lose 1.4e-4 of its volume.** In `1008-fillet-tray-floor-and-three-of-four-corners#3` solidcore gives 145524.7077 and the case states 145545.2817, which scx meets. The stated value is only good to 2e-4. Needed: a closer truth. Evidence: the case's own file. Current pin.

### `rotating-sweep-silhouette`

**The outline of a body sweeping along a turning path may be wrong.** solidcore takes the silhouette along the path of the box's centre, which is not the direction other points move in. A cube turning about x has its true rim along y = 0 of its top face, which is not an edge. Needed: a run showing the wrong sweep. scx sweeps along translations only. Evidence: research 74 (swept solids), by reading. Earlier pin.

### `seam-angle-peak-missed`

**The largest angle across a seam may be too small.** solidcore looks at a fixed number of stations and a narrow peak can fall between them. Needed: an input where it does. Evidence: research 88, "PT67 seam bound". Earlier pin.

### `spline-foot-lost-on-stacked-runs`

**A closest point on a spline surface with stacked parallel runs may be lost.** One was, at u 0.8395. Needed: a run at the current pin. Evidence: `crates/scx-surface/tests/nurbs_feet.rs`. Earlier pin.

### `spline-fit-short-chord`

**A spline fitted to points very close together may get all its inner parameters at zero.** That happens if the whole chord is no longer than the parameter tolerance. Needed: a run showing the bad fit. Evidence: `crates/scx-nurbs/src/fit/error.rs`, by reading. Earlier pin.

### `extend-sliver-names-parameter`

**A Tangent or Curvature extension refused for a sliver span names a parameter where it should name a distance.** `surface/extend.rs` `Local::mirrored_by` refuses with `not_exact(Some(e - left + step))`, which is the extension parameter reached. The solve passes the error on unchanged, so `ExtendRefused::distance` holds a parameter, not the length across the side that a caller may ask for. Needed: a run where the sliver refusal is reached, for a surface whose parameter speed is not 1. scx's `ExtendCause::Sliver` names the parameter as a parameter. Evidence: research 88, "surface port slice 6 as built", by reading. Current pin.

### `tee-union-volume-high`

**The union of two crossing cylinders of radius 2 and 1.5 is 3.3e-5 too big in volume.** solidcore gives 308.956697417. The size is close to its own tolerances, so it may be a limit and not a fault. Evidence: `crates/scx-testkit/tests/ssi_truth.rs`; research 73. Earlier pin.

### `bands-meet-between-stations`

**The size named for rounds whose bands meet may be too large to build.** `bands_meet_at` (`fit_size.rs`) asks, at 32 stations of one round's edge, for the other round's ball through its foot, searching only up to the trial radius, and a station with no such ball reads clear. Where the bands meet only between stations, every station reads clear, the golden-section step that would find the meeting is never run, and the bisection settles above the true radius. Two hole rims of radius 3 whose axes are 9.5 apart, each rounded 2 on a block's top: the bands touch at 9.5 / 2 - 3 = 1.75 (closed form), and the same search ported to scx names 1.7730. scx reads, at each station, how far the other face lies beyond the other's ball of the trial radius (a value at every station, of the same sign as the pin's), and names the largest radius it found clear: 1.75 to 1e-12, which builds (`crates/scx-blend/tests/bands_cross.rs`, `rounds_whose_bands_meet_name_the_radius_where_they_touch`). Needed: a run of the pin on that body. Evidence: by reading, and research 88, "blend-exec port slice 2 as built". Current pin.

### `signed-pivot-mirror-pairs`

**The least angle to turn one curve about a pivot until it touches another may be taken at a pair that does not touch.** `FindCcNormalEnfo::evaluate_equations` (`curve/curve/p5.rs`) solves `SignedPivotMinimize` with two equations: the points equally far from the axis, and `r_f cos α_f − sign · r_g cos α_g = 0`, `α` each tangent's angle to its radius and `sign` chosen from the tangents' sides, so the second holds wherever `|cos α_f| = |cos α_g|`. Turning one curve onto the other keeps the angle between tangent and radius, so a touching pair (a stationary pair of the angle turned, on the pairs equally far from the axis) needs `α_f = α_g` modulo a half turn; the pin's equation also holds at mirrored angles, `α_f = −α_g`, where the curves cross when turned together. Two segments mirrored in `y = x` about a pivot at the origin (one from (1, 0) at 30° to its radius, the other from (0, 1) at −30°): the pin's equations hold all along the pairs equally far from the axis, where the angle turned, 90° − 2φ, is stationary nowhere (closed form). scx solves `σ_f κ_g − σ_g κ_f = 0` (`σ`, `κ` the sine and cosine parts of the tangent against the radius), which has no answer there (`crates/scx-curve/tests/pair_zeros_truth.rs`, `mirrored_tangents_are_not_turned_onto_each_other`). Needed: a run of the pin's `global_curve_solve` with `SignedPivotMinimize` on that pair, to see whether its minimum takes such a pair. Evidence: by reading, and research 88, "curve port slice 16 as built". Current pin.

### `signed-angle-candidates-only`

**The least bearing from one curve to another is taken over the tangencies and break ends only, so it is too large where the curves cross in view.** `solve_min_signed_angle` (`curve/curve/p9.rs`, `global_curve_solve` with `SignedAngleMinimize`) takes the least signed angle from a direction to the line from a point of one curve to a point of the other, seen along a view, over two kinds of candidate: the projected tangencies, and at each break of either curve the least directed angle to the other. Those are the stationary pairs and the edges of the pairs, so the least is among them only where the angle is smooth over all the pairs. Where the curves cross in view the line from one to the other near the crossing takes every direction, and where it passes `±π` the angle jumps; there the least is near `−π` and the pin gives a larger stationary value. Two segments crossing in view (the x axis from 0 to 4, and a segment over x = 1 from y = −1 to 1): past the crossing the line back to the other runs just under −x, so the least is within the tolerance of −π (closed form); scx finds it (`crates/scx-curve/tests/pair_least_truth.rs`, `a_crossing_in_view_turns_the_bearing_almost_half_round`), and the pin's candidates are only the break ends and the tangencies, none near −π. No caller passes `SignedAngleMinimize`. Needed: a run of the pin on that pair. Evidence: by reading, and research 88, "curve port slice 18 as built". Current pin.

## Fixed in solidcore

Found by us or held by our tests, and fixed at or before the current pin. Kept so that nobody files them again.

| What went wrong | Fixed by | Evidence |
|---|---|---|
| The validity check and the inner-shell test of one body gave different answers on repeated calls | #20942 | [a1-random-draws](research/issues-as-filed/a1-random-draws.md) |
| Cached edge and vertex gaps were stale after a scale or a change of interval | #20945 | [a2-gap-memos](research/issues-as-filed/a2-gap-memos-v2.md) |
| Scaling one body changed another's size estimate | #20944 | [a3-model-size](research/issues-as-filed/a3-model-size.md) |
| A validity check changed the body it checked | #21494 | [c3-check-writes](research/issues-as-filed/c3-check-writes-v2.md) |
| A cylinder sunk 1e-6 into a box's face made an invalid union | #21193 | [d-near-tangent-union](research/issues-as-filed/d-near-tangent-union.md) |
| The tight box of a body with offset faces was 10 to 13 mm too tall | #22076 | [h-tight-box-offset-face](research/issues-as-filed/h-tight-box-offset-face.md) |
| A spline exported for an offset face was up to 21 times its tolerance away | #22180 | [i-offset-export](research/issues-as-filed/i-offset-export-out-of-tolerance.md) |
| A vertex on a tangent-field edge got a tolerance of twice its distance from the origin | #22387 | [l-tangent-field-gap](research/issues-as-filed/l-tangent-field-gap.md) |
| A cubic with a discriminant near zero lost crossings | #22595 | research 71 |
| A capsule opened at its dome, when the dome is one face, shelled wrong | #25032 | research 74 §90 |

The fixes were checked only as being in the pin's history. Our own reproductions of the `issues-as-filed` ones have not been run again.

## Looked at and not bugs

- `12342-round-wall-and-ledge-edges-r5-refused`: solidcore's 9242.426134804868 is right. The case's closed form and a separate integration both agree. scx builds it since PF899b, at the same volume (research 88, "PF899b as built").
- `3850-hole-through-wall-after-cross-cut`: solidcore's 32502.304465986 is right. The truth recorded with the case, 32502.3067, was 2.2e-3 too high.
- `cone-side-broken-by-a-hole-shell-in-2-open-bottom`: the replay's truth was wrong and has been corrected (research 75).
- `23831-chamfer-chain-folds-onto-a-step-over-a-cove`: solidcore's 33218.773340 is right by its stated definition, offsets held along the edge, which gives 33218.7733397 by a separate integration. The figure recorded with the case, 33218.622695, uses another definition (research 88, "The 23831 chamfer over the cove").
- `21687-insert-intersect-chamfered-block-corner`: solidcore meets the closed form.
