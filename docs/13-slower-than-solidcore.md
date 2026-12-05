# 13. Slower than solidcore, accepted on purpose

Cases that scx answers correctly but at more than about 1.5 times the cost of the pinned
solidcore, and that were merged anyway because the answer was worth more than the wait. Each is
here so that it can be made faster later. An entry is removed when its cases are back under 1.5
times.

This is not a list of every slow case. Older cases found by a survey are at the end, under "Known,
not accepted". Any other case over the limit was not accepted, and is a fault to report.

Each entry gives:

- the cases, with solidcore's cost, scx's cost and the ratio, in instructions executed, the
  commits compared and how to measure them again;
- where the time goes, by stage;
- what has been tried and why it did not work;
- the ideas left, marked as estimates;
- the follow-up row.

## Entries

### The drafted peg's front and concave rounds together (PF1014, fillets, 2026-12-04)

scx `pf1014` against solidcore 08ddd4cd09, measured with `coord/pin-cost.sh fillets <case> pf1014`: user-mode instructions on one core.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| fillets/report-drafted-peg-front-and-concave-rounds-together-r2#5 | 5.70G | 13.86G | 2.43 |

**Where the time goes.** Not split by stage. On main the case was refused after 4.43G (case-cost, main 889451f82); the rest is the build it now finishes: two passes of the roll-over, the rib marched on the continued end face past the seam, and the contract check and volume, which the scx figure includes. The run-out end PF1014 adds is one inversion of the rail point on the seam and one on the end face's surface; it adds no search.

**Ideas left** (estimates): a profile of the build, compared with the straight peg's (`report-peg-front-and-concave-rounds-together-r2#5`), to find which pass costs more on the cone (not measured).

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A hollow lofted tube cut in half and joined (PF693, booleans/1140, 2026-12-04)

scx `pf1140` against solidcore 08ddd4cd09, measured with `coord/pin-cost.sh booleans <case> pf1140`: user-mode instructions on one core.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| booleans/1140-hollow-lofted-tube-cut-in-half-and-joined#6 | 41.0G | 97.6G | 2.38 |
| sweeps/1140-loft-hollow-tube-bands-halved-and-joined#6 (under the limit, for comparison) | 30.0G | 34.1G | 1.14 |

**Where the time goes.** A flat profile of the case: most of it is interval enclosures of NURBS patches (`scx-nurbs-surface` `enclose`, `taylor` and `homogeneous`, and interval products). They are reached from the edge/face search (`scx-surface` `nurbs_hits`) and from the face/face survey (`scx-ssi` `general`). The scx figure includes the contract check and the volume. No split by stage was taken. On main the case was refused, after 135.6G (case-cost, main 6ee724238). The two rulings of pf1140 (merging a sliver into its neighbour, and reading a crossing at a corner) do not add searches. They let the case finish.

**Ideas left** (estimates): the pin answers these pairs by tolerance with no proof. A cheaper exclusion before the certified edge/face search, with a box test on the patch hulls against the curve's pieces, might save part of it (not measured).

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A chamfer that ends where its support is split (PF937, 2026-12-04)

scx `pf937` against solidcore 08ddd4cd09. 23831's edges 22 and 31 chamfered alone. User-mode instructions of the one
blend call, on one core of one machine: for scx, the process with two calls less the one with none, halved; for
solidcore, the recorder stopped just after the call less just before it.

| Size | solidcore | scx | Ratio |
|---|---|---|---|
| 0.1 | 441M | 648M | 1.47 |
| 0.5 | 394M | 666M | 1.69 |
| 0.8 | 427M | 783M | 1.83 |

**Where the time goes.** The blend is made twice: once on the body as given, which is refused (273M to 309M), and once
on a copy with the split faces merged. The merge and the put-back weren't counted apart. The same edges as a round cost
1225M to 1396M against solidcore's 6213M to 6377M.

**To fix.** Find the split before the first trace, or keep the links of the first trace that the split doesn't touch.

**Fixed by PF953 B (2026-12-04).** The split is read in the plan and the round rolls on over it, one blend: chamfer 0.5 443M, round 0.5 545M against solidcore's 427M and 5534M on its own run (88, "PF953 B as built").

### A chain of chamfers beside a window's chamfer, and one on a slot's wall (PF106, 2026-12-03)

scx dcab22c85 (main 8ec5c962a merged) against solidcore 08ddd4cd09. Instructions of the one blend call, user mode, one
run on one core. To measure again: run the fillets difftest
(`t_fillets::fillets_corpus_progress`) with `SCX_FILLETS_ONLY=18823` on one core and count the
instructions round the call of `scx_blend::blend_with`. For solidcore, do the same round the call
in `pin_run`, through the recorder (`record --all fillets`).

| Case (call 3) | solidcore | scx | Ratio |
|---|---|---|---|
| `18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart` | 1.070G | 5.032G | 4.70 |
| `18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart` | 1.053G | 5.037G | 4.78 |
| `18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart` | 1.076G | 4.803G | 4.46 |
| `18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart` | 1.065G | 5.036G | 4.73 |
| `18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart` | 1.048G | 4.406G | 4.20 |
| `18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart` | 1.081G | 4.674G | 4.32 |
| `18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart` | 1.061G | 5.038G | 4.75 |
| `18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart` | 1.052G | 5.040G | 4.79 |
| `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart` | 1.042G | 4.722G | 4.53 |
| `18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart` | 1.024G | 5.044G | 4.93 |

On main these ten were refused, at 0.074G.

Since PF830 (2026-12-04) the edges are built in any order. Walked from the groove's end the chain
was refused, at 0.043G a call; it now builds at 4.225G, as the other walk does (4.224G), with one
more trace of the chain the other way before the trim. Measured on `s1p65-top5p1-d0p4`, the operation
alone, five calls on one body.

`18823-chamfer-slot-wall-edge-running-on-into-a-round` takes the same path and **was already over
the limit on main**: 4.573G against solidcore's 0.554G, 8.3 times. It is now 4.194G, 7.6 times. It
is listed here because it is slow for the same reasons, not because it slowed down.

**When it runs.** Only after the ordinary blend has refused with `RollWhy::NotLine`, for one convex chain
that runs off a face every one of its links borders. Other blends do not pay for it. The work is capped:
16 rounds of refinement, 1200 stations, 9 readings an interval (and 16 more about the largest), and the
call's shared `Budget`. The ratio to solidcore has no cap of its own, and a case that ends in a refusal
can cost as much as one that builds.

**Where the time goes**, in millions of instructions, on `s1p65-top5p1-d0p4` (5031):

| Stage | Instructions | Share |
|---|---|---|
| the Boolean that takes the solid under the sheet off the body | 2213 | 44% |
| the sheet: 14 lofts (179), its sections (314), the distances from it (785), the closer readings (114) | 1393 | 28% |
| the room check of the result | 526 | 10% |
| the chain's trace past its face | 478 | 10% |
| the cut of the loft by its end planes | 162 | 3% |
| the other chain's chamfer | 149 | 3% |
| the first sections, and the early check | 33 | 1% |

Of the trace past the face, 382 is one link (edge 29, on the cylinder and the wall), which takes 102
certified spans. Its neighbours take 10 and 12. The cause is not known.

**Tried, and why it did not work:**
- Splitting the body by the sheet alone in place of the Boolean, after solidcore's trim. A single
  ruled sheet does not divide these bodies: at the chain's inner end the corner is concave and
  material goes on behind it, so the piece taken off needs an end face where the body has none.
  The split refused all ten (`DoesNotDivide`), and the refusal alone cost 1.64 to 1.87G. About half
  of that was the crossings; nearly all the rest was the volume signs that order nested shells.
- Two things that did help and are in: sections that are only read against are solved without their
  proof, and each distance starts from the last one's foot.

**Ideas left.** None has been tried. The figures are the most each could save, from the table above, and
are estimates:
- Find why the one link takes 102 spans: about 0.33G, if it cost what its neighbours do (40 to 50M).
- Skip the room check for pairs the Boolean has already met completely: under 0.5G. It has to be shown
  that the Boolean covers such a pair, and the sheet against itself stays checked.
- Open the solid under the sheet to its chord wall and end caps, and split the body by that in place of
  the Boolean. Its cost is not known; the sheet alone, which refuses, cost 1.64 to 1.87G against the
  Boolean's 2.2G.

The first two leave the ten at about 4x. Reaching 1.5x needs the Boolean and the sheet replaced by
something much cheaper, as in solidcore, which trims at the creases without a Boolean.

**Follow-up:** PF851, for the ten rows and the slot.

### The first read of two blend bodies (PF729, 2026-12-03)

Reading a record proves each certified span of a blend face's net again. Instructions of the read, best
of three, against solidcore 08ddd4cd09's first read of the same body:

| Body | Ratio | Note |
|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 7.7 | 26.1G; 35.6G before PF729 |
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 1.9 | writing plus reading is no dearer than before PF729 |

Over the 29 bodies where solidcore has a surface to prove, the first reads together cost 0.32 times
its own. Solidcore also remembers its proofs within a session, so its repeat reads cost 2M to 42M;
scx proves them again each time. How to measure again is in research 88, "PF729 as built".

**Where the time goes.** In proving the spans. It has not been split by stage.

**Ideas left** (estimates, not measured): remember a proof by the record's bytes; the cheaper enclosure
planned as PF755 step 2.

**Follow-up:** PF890.

### The meshes of seven blend bodies (PF725 part 2, PF728 step B, 2026-12-03)

The meshes of fourteen blend bodies cost 5.8 to 1,134 times solidcore's. Seven are now within 1.5
times. These seven are not. One mesh at a chord of 0.005 of the box diagonal, instructions in user
code, best of 3, one thread, branch `pf728b` (main 365ed9321 merged) against solidcore 08ddd4cd09 at
the same chord. "Before" is main 7456151aa.

| Body | solidcore | Before | Now | Over solidcore, before / now | Triangles, before / now / solidcore |
|---|---|---|---|---|---|
| `cov-fillet-g2-oblique-three-edge-corner#3` | 62.5M | 3,042M | 255.2M | 48.7 / 4.1 | 10,734 / 3,194 / 370 |
| `14755-round-between-cone-and-plane-chamfers#0` | 12.9M | 14,743M | 41.5M | 1,134 / 3.2 | 6,182 / 326 / 162 |
| `3779-fillet-all-spline-spans#3` | 53.0M | 6,822M | 150.7M | 128.6 / 2.8 | 37,506 / 2,628 / 518 |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 18.6M | 15,538M | 43.0M | 842 / 2.3 | 28,250 / 462 / 266 |
| `every-fillet-after-fillet-front-r3-then-vertical-r2#3` | 12.0M | 10,169M | 22.7M | 846 / 1.9 | 35,518 / 166 / 150 |
| `3779-chamfer-all-spline-spans#3` | 31.1M | 1,001M | 58.5M | 32.2 / 1.9 | 10,868 / 876 / 240 |
| `report-drafted-peg-front-round-r2#3` | 13.5M | 635M | 25.4M | 47 / 1.9 | 3,452 / 572 / 210 |

**Where the time goes.** On the long thin strips (`cov-fillet`, both `3779`, the peg), in triangles:
the lattice has one side length in both directions, set by the worse one. On the other three,
merging the spans (the search and the proof together) is 43% of `14755-...#0` and 54% each of
`every-fillet-after-...` and `...-top-edge-after-arc-round-r1` (about 110 to 210 samples each).

**Ideas left** (estimates, not measured): a lattice with a side for each direction (PF728 step C, on
hold); meshing only the triangles round a fold again (PF852), which would help mostly `14755-...#0` and
the peg.

**Follow-up:** PF728 step C, PF852. The measurements are in research 88, "PF728 as built, step B".

### A chamfer on a hole through a pin (PF791, 2026-12-04)

Instructions of the operation alone, main 6c01f1025 against branch `pf791`. No corpus row; the body is that of
`scx-blend` `tests/seam_band.rs`, a hole of radius 1 drilled 1 off the axis of a pin of radius 3, its opening
chamfered 0.3.

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `chamfer_beside_the_seam_equals_twin` | 6.45G | 82.1G | 117.3G | 12.7 / 18.2 |

The two rounds in that file cost 1.44 times solidcore's, where they cost 1.01 and 0.88.

**Where the time goes.** The edge is a fitted intersection curve with thousands of knots. A rail span used to
step over about ten of them, with a bound that was not proved there. It now ends at each: 9795 steps where there
were 662. The rest is the surface's certificate, span by span, which was already so on main.

**Ideas left.** Prove one rail span across several knots of a spine that is smooth enough there. A cheaper
certificate for the surface (PF755 step 2).

**Follow-up:** PF792, PF755. The measurements are in research 88, "PF791 as built".

### A round whose net is run on past both ends (PF891, 2026-12-04)

Instructions of the operation alone, branch `pf892`. Before, scx refused the case.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `4143-fillet-notch-rim-on-bspline-ramp#3` | 14.3G | 27.2G, refused | 142.5G, built | 10.0 |

**Where the time goes.** Three nets are certified in turn: over the rails, with the trace run on past one end, and
with it run on past both. The first two are refused when an end face's cut does not fit, and the next starts
from nothing. In a profile of the case, taken when the third net was longer than it is now, 46% is the series
arithmetic of the nets' certificates (`scx_surface::blend::net::ser`) alone. How the rest divides was not measured.

**Ideas left.** Keep the spans proved for one net in the next, which is the same net and more. Run on past both ends
at once, as solidcore does, which saves the second net. Find that the cut does not fit before the net is
certified. None has been tried.

**Follow-up:** PF755 for a cheaper certificate. The measurements are in research 88, "PF892 as built".

**PF1008 (2026-12-04).** One net now, run on past both ends before it is built, as solidcore does: 100.7G against main's 157.5G and solidcore's 17.6G (5.7 times; `pin-cost.sh` on the pin 08ddd4cd09). The ideas below for the second net are spent; the certificate's cost remains.

### A round on the larger end of a circle loft (PF717, 2026-12-04)

Instructions of the operation alone, user mode, release, one pinned core, main 365ed9321 against branch `pf717`.
solidcore is 08ddd4cd09. To measure again: the fillets difftest (`t_fillets::fillets_corpus_progress`) with
`SCX_FILLETS_ONLY=15858`, counting round the call of `scx_blend::blend_with`; for solidcore, the same round the
call in the recorder's `pin_run` (`record --all fillets`).

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `15858-round-circle-loft-larger-end-rim#3` | 659M | 980M | 997M | 1.49 / 1.51 |

It was just under the limit, and is now just over it.

**Where the time goes.** The rim laps the cut of the loft's closed net, so the round is solidcore's sampled trace
(`Owed::TraceAtSeam`). The time was not split by stage. The change is that the net now has its period, and the
round runs on the net itself, where it ran on an unrolled copy.

**What was tried.** The certified trace and net, which the period makes possible. They hold, but cost 41.2G, 63
times solidcore.

**Ideas left.** None for the sampled trace: a profile of it comes first.

**Follow-up:** PF813, the certified trace there once the net's fit is cheap. The measurements are in research 88,
"PF717 as built".

### The cusp Roll-over on a cone (PF901 group 8, 2026-12-04)

scx `pf901g8` (main 9ebfdcf32 merged). Solidcore's figure is "PF22 as built"'s in research 88. Instructions of
the one blend call, user mode, one thread: the fillets difftest (`t_fillets::fillets_corpus_progress`) with
`SCX_FILLETS_ONLY=22151`, less the same run without the call.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| `22151-fillet-wing-cusps-tangent-chain-r2#5` | 10.106G | 21.168G | 2.09 |

On main it was refused, at 1.733G.

**Where the time goes.** Not split by stage. In a profile of the whole test run on the case, the largest single
item (about a quarter of the samples) is the series arithmetic that certifies a span of the round
(`scx-surface/src/blend/net/ser.rs`), and most of the rest is interval products. The body has two second-pass
chains, one at each cusp, and each is marched along the first pass's round and a cone toward a tangent end,
where the certified steps shorten.

**Ideas left** (estimates, not tried). Fewer spans near the tangent end: the closing piece is tried each time
the distance halves (research 88, "PF22-e as built"). Cheaper series for a cylinder and a cone, whose offsets
are closed forms.

**Follow-up:** none filed; the speed work comes after parity.

### A round down the end of a smaller round (PF840, 2026-12-04)

Instructions of the operation alone, user mode, release, one pinned core, main 145098129 against branch `pf840`.
solidcore is 08ddd4cd09. The case was refused before. Measured as in the entry above, with
`SCX_FILLETS_ONLY=report-peg-front-round-r1-5-then-concave-round-r3`.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-peg-front-round-r1-5-then-concave-round-r3#3` | 7.107G | refused | 13.778G | 1.94 |

The same shape with both rounds at r 2 is at 1.14 times solidcore.

**Where the time goes.** 95% is the march of the round's rails, and 91% the certificate of each span at a knot
(`knot_at_once`), in a profile taken before the saving below.

**What was tried.** Each link was traced twice, once for the first plan and once for the plan across seams. The
second now keeps every run that starts where it did. That took 2.9G off.

**Ideas left.** None tried on the march itself. Fewer spans for the same proven bound come first.

**Follow-up:** PF840d, post-parity. The measurements are in research 88, "PF840 as built".

### The concave round first, then the front (PF840b, 2026-12-04)

The op alone (recorder and difftest runs, one pinned core, instructions:u), main b35134fef against branch `pf840b`, solidcore 08ddd4cd09. Both cases were refused before, at 0.17G and 0.16G.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-peg-concave-round-then-front-round-r2#3` | 2.510G | refused | 34.532G | 13.8 |
| `report-peg-concave-round-r3-then-front-round-r1-5#3` | 4.272G | refused | 28.588G | 6.7 |

**Where the time goes.** A profile of the r 2 case puts about 60% in the blend net's series arithmetic under the certified rail march (`Tracer::march`, `knot_at_once`, `rail_span`, the station system's `system_series`), as in PF840 above, and about 10% in the volume (`scx_mass`), which the method counts with the op. The net's own fit is the pin's sampled one here (`Owed::VanishingNet`), so the certified net no longer costs anything.

**What was tried.** Nothing on the march: the same idea as PF840d (fewer spans for the same proven bound) applies.

**Follow-up:** PF840d, post-parity. The measurements are in research 88, "PF840b as built".

### The mass properties of threads, coils and lofts (PF765, 2026-12-04)

Instructions of the volume and area calls alone on one body, solidcore 08ddd4cd09 against scx 86c40c9af (the same
`scx-mass` as main since PF765). Each figure is the case's run with the calls less its run without them, in user
instructions, one process on one core. 535 corpus cases have more than 2M of it; 96 are over 1.5 times solidcore's.
Five of those have a solidcore figure near zero, so the difference did not measure it:
`5323-sweep-circle-along-polyline-turning-in-two-planes`, `5324-sweep-square-round-closed-path-from-mid-edge`,
`96-sweep-rectangle-round-a-mitred-corner` and the two `17422-tab-slot-laser` cases, 4M to 124M in scx. The other
91 are:

| Cases | Number | solidcore | scx | Over solidcore |
|---|---|---|---|---|
| threads and coils | 40 | 347G | 2168G | 6.2 |
| `2992-join-disk-and-36-twisted-loft-blades` | 1 | 24.9G | 2358G (about 262G after PF958) | 95 (about 10.5) |
| other booleans: lofts, spline revolves, tangent cuts | 17 | 29.5G | 170G | 5.8 |
| fillets | 33 | 8.3G | 95G | 11 |

The largest, and the highest ratios:

| Case | solidcore | scx | Over solidcore |
|---|---|---|---|
| `4726-fine-pitch-m48x0.75-thread-25-mm` | 30.1G | 254G | 8.4 |
| `4505-join-coil-through-cylinder-wall` | 5.4G | 216G | 40 |
| `016-external-m10-left-hand` | 22.8G | 148G | 6.5 |
| `001-external-m10-full` | 15.3G | 73.4G | 4.8 |
| `4879-cut-through-thickened-spline-revolve` | 1.27G | 34.0G | 27 |
| `4683-cut-mirrored-loft-with-tilted-last-section` | 0.45G | 13.4G | 30 |
| the eleven `18823` chamfers (each) | 0.24G | 6.6G to 7.3G | 27 to 31 |

All of them were slower before PF765 too, which took 17% off the booleans' total. The median of the 535 is
0.09 times solidcore's.

**Where the time goes.** From a profile of four whole runs. In the two threads and the blades nearly all of it is
the surface integral: the inner integral's samples (`Inner::at`, the Kronrod rule and the rounding terms) and, under
it, the net's value and first derivatives at each sample, one point at a time. The blades' nets spend about 45% in
the derivatives and 28% in the samples' own sums. In the `18823` chamfer about a third is the volume's enclosure
(`patch`, `tseries`, interval products) and the rest the same integral.

**What was tried.** PF765: one base line for each face and a short rule for the spans a few ulps wide. Building
`scx-mass` as one codegen unit took 1% to 6% off nine cases and was not adopted.

**Ideas left** (estimates, none measured). Evaluate a row of samples of one net together, since a row shares its
knot span and one parameter's basis. Stop the blades' nets being cut at every knot line where they are smooth enough for a longer span.

**PF958 (2026-12-04).** A face long in `v` is now taken in bands between its `v` breaks, as the pin does, and short
trim spans and ruled faces try a 5-point rule first. The volume and area calls of 2992 went from about 2,330G to
about 262G, both less the 69G of reading the case. That is still about 10.5 times solidcore's 24.9G, because the
blades' section edges carry 626,786 spans, so a blade face has about 16,600 trim pieces against about 190 in
solidcore. Each piece meets the accuracy at its first try, so the cost is the number of pieces. PF968 is about why the
sections are written with so many spans. The others in the table, the same calls: `4726` 279G to 200G, `4505` 271G
to 196G, `016` 157G to 112G, `001` 78.8G to 56.4G, `4879` 34.5G to 5.85G and `4683` 14.5G to 10.3G. These figures
include reading the case, so they are not comparable with the table's.

**Follow-up:** PF795, which is the enclosure's cells on blend nets whose `u` range passes a break line by a few
ulps. It covers part of the fillets here. PF930 covers the integral on threads, coils and lofts. The
measurements are in research 88, "PF765 as built".

### A chamfer round an arc hardly wider than its ball (PF901 group 11, 2026-12-04)

User instructions of the whole run of the case without its volume and area calls, one process on one core, branch
`pf901g11` (554560f02) against main 29c74e6cc. The figures include reading the case and the contract's check.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `chamfer-slot-back-wall-across-a-rounded-groove-0-4` | 1.126G | 0.067G, refused | 21.05G, built | 18.7 |

Its sister `...-0-2-fits`, which traces on its edges, is 2.763G against 1.133G (2.4 times), the same as before.

**Where the time goes.** The net on the tight arc has 1843 spans; the other two links have 3 and 34. In a profile
about 27% is the contract's orientation test (`scx_check::outward`), 25% the net's certified fit and 21% the march's
stations and spans. Nothing stands out apart from the number of spans.

**Ideas left** (none tried). The exact rational surface solidcore writes for a round between a plane and a cylinder,
which has no net to fit. Fewer spans where the centre's ellipse turns sharply.

**Follow-up:** PF929, the exact rational surface (after parity). The measurements are in research 88, "PF901 group 11
as built".

### A round whose ball touches beyond a narrow arc (PF900, 2026-12-04)

User instructions of the one call, without reading the case and the checks after it, on branch `pf900`. Solidcore
builds the call; scx refused it before.

| Call | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `round-slot-back-wall-across-a-rounded-groove-r0-9#25` | 1.835G | 0.001G, refused | 7.31G, built | 4.0 |

It is the slot and the path of the chamfer above, and the same ideas apply.

**Follow-up:** PF929, as above. The measurements are in research 88, "PF900 as built".

### A chamfer on a hole's rim that runs over a rounded edge (PF770, 2026-12-04)

A block with a rounded edge, a hole from above, and the hole's rim chamfered where it runs over the round
(solidcore's #24797). The hole stands 40 or 45 from the side. Instructions of the one blend call, user mode, one
core. To measure again: `a_holes_rim_40_from_a_rounded_edges_side_is_chamfered` and its neighbour for 45, in
`scx-offset`'s tests (`--ignored`), less the same test without the chamfer.

| Case | solidcore | scx | Ratio | Before |
|---|---|---|---|---|
| the hole 40 from the side | 8.18G | 318.1G | 38.9 | the same on main |
| the hole 45 from the side | 6.64G | 218.1G | 32.8 | refused (`Trace Folds`) |

**Where the time goes.** Measured with the hole at 45 only (3,073 samples of the test with their call stacks), as
parts of the blend call:

| Stage | Share |
|---|---|
| the two rails' pcurves on their cylinders, proved to lie on the rails (`geom::within`, `fitted_pcurve_gap`) | 50% |
| the net, built | 12% |
| the net's certificate | 11% |
| the march | 22% |
| the rest | 5% |

Each rail is proved once, against 5e-6. The test's full check then proves the same gaps again, which the table
leaves out.

**Ideas left.** On a NURBS support the proof bounds a fit's gap in closed form first (`compose`). On a cylinder it
goes straight to the search over interval jets. A closed form there, for a cubic pcurve on a cylinder, cone or
sphere, would close on the fit's own error as it does on a net (an estimate: not tried). PF755 is a cheaper
certificate for the net, which is a ninth of the call here.

**Follow-up:** PF927 for the pcurves' proof. The measurements are in research 88, "PF770 as built".

### Hollow elbows lofted through five and ten sections (PF524, 2026-12-04)

Instructions of the operation alone, user mode, one pinned core. solidcore is 08ddd4cd09. "Before" is the
figure of research 88, "N1e as built", against solidcore's 1.621G and 1.970G there; "now" is branch `pf524` at
9eb661127, against the figures in the table. To measure again: the booleans difftest
(`t_booleans::booleans_corpus_progress`) with `SCX_BOOLEANS_ONLY` set to the case, less a run that matches no case;
for solidcore, the recorder with and without the row.

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `968-loft-hollow-elbow-60deg-5sections#6` | 1.584G | 24.45G | 11.46G | 15.1 / 7.2 |
| `968-loft-hollow-elbow-90deg-10sections#6` | 1.928G | 23.47G | 11.62G | 11.9 / 6.03 |

**Where the time goes.** At 60 degrees, by self time at an earlier tip of the branch: interval arithmetic 26%,
evaluating and enclosing NURBS surfaces about 28%, `scx-mass` about 16%.

**What was tried.** The bound of a pcurve is now composed once per piece instead of searched for, which is what
halved these.

**Ideas left.** None has been tried: they start from a new profile.

**Follow-up:** PF700. The measurements are in research 88, "PF524 as built".

### A round on a tube joint with its cylinders' own splits (PF898, 2026-12-04)

User instructions of one blend, one thread, release, as the difference of 21 blends and 1 in one process.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `16654-fillet-tube-joint-through-its-cylinders-own-splits-r4#20` | 0.64G | 1.43G, refused | 12.40G, built | 19.3 |

**Where the time goes.** A profile of the whole call, with its checks and volume, is mostly interval arithmetic and the
series of the round's net (`scx_surface::blend::net`): the net's interval proof is the cause.
Taking the splits out is not seen in the profile. It has not been split by stage.

**Ideas left:** none tried.

**Follow-up:** PF955. The measurements are in research 88, "PF898 step 1 as built".

### A bar's rim chamfered alone, out at its round end (PF936, 2026-12-04)

Instructions of the operation alone, main 77e55c3ac against branch `pf936` merged with it. scx refused both before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| chamfer of 1 on a rim 50 long | 34.8M | 48.3M, refused | 98.7M, built | 2.8 |
| the same, 4.5 long | 36.9M | 47.0M, refused | 96.1M, built | 2.6 |

The rounds of the same rims cost 0.16 and 0.17 of solidcore.

**Where the time goes.** By samples of the 50 long chamfer, 38% is the search for where a rail leaves its face
(`Tracer::first_exit`) and 25% the reading of the leaves at the ends (`leaves_in`), both mostly interval arithmetic.
Finishing the body is under 2%. About half of the cost was already spent on the refusal.

**Ideas left.** None has been tried. The rail of a chamfer between a plane and a plane or cylinder has a closed
form, which would need no search (an estimate, not measured).

**Follow-up:** PF755, a cheaper certificate for the rails. The measurements are in research 88, "PF936 as built".

### A blend capped at a smooth vertex (PF939, 2026-12-04)

Instructions of the operation alone, main 4828884d6 against branch `pf939`. scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| a bar's arc rim alone, chamfer of 1 | 199.5M | 742.5M, refused | 746.1M, built | 3.7 |
| the same, round of 1 | 232.6M | 741.2M, refused | 745.1M, built | 3.2 |
| a 10-cube edge's split part, chamfer of 1 | 27.1M | 57.5M, refused | 58.5M, built | 2.2 |
| a line rim widening past the vertex, chamfer of 1 | 28.9M | 47.0M, refused | 48.6M, built | 1.7 |

**Where the time goes.** The cap adds under 2%. The rest was spent before the refusal: a chamfer of a whole cube
edge, with no cap, costs 41.9M and its round 1.5M. The chamfer's rail certificate is the cost, as in PF936. No
profile was taken of the arc rim.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF939 as built".

### A root round ending flush with an overhanging cap (PF897, 2026-12-04)

scx `pf897` (53c4286f0) against solidcore 08ddd4cd09: fillets `cov-junction-boss-tilt-40-root-round#3`, a tilted boss's
root rounded 1.5. User-mode instructions of the one blend call, on one core of one machine, best of 3: on both sides,
eleven calls less one, less eleven loads less one, over ten (the difftest's and the recorder's `OPS` hooks, research
88 "PF897 as built").

| Call | solidcore | scx | Ratio |
|---|---|---|---|
| round 1.5 | 2.903e9 | 8.283e9 | 2.85 |

- Main refused this call (`PastFace`) after 7.154e9, already 2.5 times solidcore's whole call. The seam turn PF897
  added is a small part of the rest.
- Where the time goes, from a profile of the call: about 70% in the round's net, enclosing its spans
  (`scx_surface::blend::net::ser` products 23%, `scx_num::interval` products and `point_times` 24%, `patch::Jet2` 13%,
  `scx_curve::hull::blossoms` 10%). The round between a tilted cylinder and a plane is a net, not an exact torus.
- Tried: nothing.
- Ideas left (estimates): a cheaper enclosure of the net's series. The same hot spots lead the pocket rounds'
  profile in research 88 (PF511's measurement), so it would serve both.
- Follow-up: none yet.

### A cap at a slant and a join past a smooth crossing (PF973, 2026-12-04)

Instructions of the operation alone, main c870b6d1f against branch `pf973`, on the leaning block (chamfer 1). scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| lean 4, the round's edge and the wall's | 330.0M | 444.3M, refused | 1388.5M, built | 4.2 |
| lean 0.1, the same | 308.6M | 544.0M, refused | 2189.2M, built | 7.1 |
| lean −4, the top's edge and the round's | 386.5M | 655.9M, refused | 2005.1M, built | 5.2 |
| lean −0.1, the same | 370.8M | 583.9M, refused | 2211.0M, built | 6.0 |

**Where the time goes.** A flat profile of lean 0.1 puts about 60% in interval series products (`blend::net::ser`
and `patch::Jet2` multiplication, `interval::point_times`), the blend net's certificate, as in PF936 and PF939. No call
graph was taken, so the split between the cap's cut and the rails is not known.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF973 as built".

### A chamfer rolled on over the top to the End's plane (PF1002, 2026-12-04)

Instructions of the operation alone, main 8daa684aa against branch `pf1002`, on the leaning block (chamfer 1, the
top's edge and the round's). scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| lean −4 | 2050.8M | 900.0M, refused | 3291.9M, built | 1.61 |
| lean −0.1 | 2166.9M | 554.7M, refused | 2176.2M, built | 1.00 |

**Where the time goes.** The run is traced as before, then the piece past the crossing is marched on the top, and
the End's cap cuts both. No profile was taken; the blend net's certificate leads PF973's cases on the same block.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF1002 as built".

### A NURBS side lying in a plane (PF907 group 2, 2026-12-04)

Instructions of the operation alone (`coord/pin-cost.sh booleans <case>`), branch `pf907g2` ff86ce5cb. scx refused it before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback#6` | 3.814G | 11.88G (whole case), refused | 17.394G, built | 4.56 |

**Where the time goes.** Most of the cost comes before this row's step: main already spends 11.88G on the whole case to
refuse it (3.33 times the pin, in the PF800 table below). The rim step on the plane's image adds about 5.6G. A flat profile
puts most of it in interval enclosures of the rational 3 x 7 patch (`Ivl` products, `piece_in`, `ders_basis`). No call graph
was taken, so the split between the survey that refuses first, the stretches' `pcurve_edge_gap` and the search of the rest
is not known.

**Ideas left (estimates):** skip the survey of a pair whose NURBS side the rim step takes whole; a cheaper enclosure of
high-degree rational pieces (shared with PF755).

**Follow-up:** none yet. The measurements are in research 88, "PF907 group 2 as built".

### Nets run on past every cut end (PF1008, 2026-12-04)

scx `pf1008` against solidcore 08ddd4cd09 and main 9f0b69e2, user-mode instructions on one core: solidcore's op with `coord/pin-cost.sh fillets <case>`, main and scx with `coord/case-cost.sh`.

| Case | solidcore | main | scx | Ratio |
|---|---|---|---|---|
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 7.82G | 20.97G | 131.2G | 16.8 |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5#3` | 5.98G | 7.27G | 29.35G | 4.9 |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 7.35G | 62.31G | 185.8G | 25.3 |

**Why.** As solidcore does, the trace is run on past every end cut by one end face before the net is built, by half the trace's span, so that the end face's cut can run past where the rails leave (research 88 "PF1008 as built"). On these three the cut lies within the rails' span, so main's narrower net held it, and the net over the run-on part is built and certified for nothing. On the 1207 bar the run-on is 426 march spans and about 1600 more net spans than main's 2137; on the crease block, 1886 of its 5673 net spans stop at the bisection floor, all in the run-on part.

**Where the time goes.** In a profile of the 1207 r0-5 case, the net certificates' series arithmetic (`scx_surface::blend::net::ser` mul, add, sub) takes about 45%, the patch enclosures (`scx_nurbs_surface::enclose`) about 10%, as in PF891's entry.

**Tried.** Bounding the net only over the spans the face keeps (built: it keeps the crease block building) leaves the cost, since every span is still certified when the net is made. Nothing else was tried in the time.

**Ideas left** (estimates). Run on only as far as the end face's cut can reach: a span past the end whose sections all lie clear of the end face (for a plane, every section's hull on the far side) ends the run-on, since the cut is one curve from rail to rail and cannot pass it; on square ends that is one or two spans, and these three would cost about main's. Or certify the run-on spans only where a cut lies on them. A cheaper certificate (PF755) helps both.

**Follow-up:** PF1026.

### Shells across a smooth pole (PF1116, 2026-12-05)

scx `area-offset-gaps-6` against solidcore 08ddd4cd09, user-mode instructions on one pinned core, the whole test on each side (both parts built, four shells, their checks): solidcore's `tight_corner_filleted_parts_shell_in_both_directions` (release), scx's `tight_corner_parts_shell_in_both_directions` (test profile, opt 2). These shells were refused (`NoNormal`) before, so main has no figure.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| tight-corner box and #17346 pocket, shelled 1 in and 1 out | 310.6G | 1061.5G | 3.4 |

scx's shells alone: concave in 167.9G, out 181.3G; convex in 361.5G, out 336.0G.

**Where the time goes.** About 48% is the certified fit of the corner patches' offsets (`scx_surface::approximate::decide` over `procedural::offset::Source`); the pole factor's `m~` in box jets is about 10% of the whole. About 20% is reading the rounds (`scx_surface::gap::seam_angle`'s cones, offset-gaps slice 5), and `Offset::new` about 9%.

**Tried.** Nothing beyond the measurement (research 88, "offset-gaps port slice 6 as built").

**Ideas left** (estimates). A coarser first grid for the fit on the pole's band, where the factored surface is smooth; the seam cones' proof once per edge rather than once per reading.

**Follow-up:** PF1116, deferred until after parity.

## Refused cases that cost more than before

scx refuses these before and after the change named, and the refusal now takes longer. They are here
whatever their ratio to solidcore, because a refusal should not get dearer. Each change was accepted for
what it corrects elsewhere.

### Marched ribs whose pcurves follow them (PF841, 2026-12-04)

Instructions of the whole case, main 365ed9321 against branch `pf841` (fb5e323a7).

| Case | Before | Now | Change |
|---|---|---|---|
| `round_runs_out_past_its_side_edge.rs::the_upright_round_runs_on_until_it_leaves_the_material#r0.5` | 1.010G | 1.052G | +4.2% |

**Where the time goes.** The ribs are marched, each step now with its pcurves read against the curve, before
the blend is refused.

**Ideas left.** Refuse before the march.

**Follow-up:** PF840. The measurements are in research 88, "PF841 as built". Three more cases rose by 1.3% to
2.0% with it, `report-fillet-concave-arc-and-front-top-edge-together` r5, r7 and base. PF791 refuses them sooner,
and they now cost less than half of what they did before.
They build since PF901 group 8, at 0.60 to 0.76 of solidcore's cost.

### A rim asked alone, run on and then refused (PF936, 2026-12-04)

Instructions of the operation alone, main 77e55c3ac against branch `pf936` merged with it.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| a bar's rim shorter than its run-on (4.35 long), chamfer of 1 | 47.0M | 70.7M | +50% | 358M, refused | 0.19 |
| the same, round of 1 | 47.1M | 70.9M | +51% | 1474M, refused | 0.05 |

**Where the time goes.** The plan used to refuse these at the vertex. It is now complete, and the blend goes on to
its ends, where the bar's is refused as its end is cut (`RunOut`). No profile was taken.

**Ideas left.** Compare the estimated run-on with the limit before tracing. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF936 as built". The upright round of 0.42 was in
this table, and is built since PF947.

### Proofs of field runs that refuse partway (PF968, 2026-12-04)

Case-cost of the whole case, main 2c2e66a6 against branch `pf968` 5208a23a, and `coord/pin-cost.sh` (scx at main) for solidcore's op.

| Case | Branch / main | solidcore op | scx run at main (op + contract check + volume) | Ratio at main (upper bound) |
|---|---|---|---|---|
| fillets `1207-fillet-straight-edge-ending-on-boss#3` | 1.55 | 0.416G | 0.520G | 1.25 |
| fillets `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart#3` | 1.57 | 1.186G | 17.086G | 14.41 |
| booleans `2552-thread-groove-cut-by-a-square-coil-in-a-bore#6` | 2.20 | not measured | | |
| booleans `396-loft-join-standing-on-a-box-face#6` | 1.76 | not measured | | |
| booleans `3936-loft-join-circle-to-rectangle-on-a-cylinder#6` | 1.68 | not measured | | |
| fillets `every-block-cylinder-crease-block-top-edge-r2-no-tangent-chain#3` | 1.61 | not measured | | |

Over the corpora the branch costs 0.755 of main. The scx column is the whole run (the op, the contract check and the volume), so the ratios are upper bounds, not op against op. For 18823 the op alone is the 4.72G in the PF830 table above; the 14.4 here is not a growth of the op on main.

**Where the time goes.** A field run's proof (`march::through`) is tried before the cubic is written. Where it refuses partway (`Uncertified`, about a third of the way along each run in 2552), the work is spent and the cubic is written as before. No profile by stage was taken.

**Ideas left** (estimates): make those runs prove (row PF968b), or stop at the first refused span sooner.

**Follow-up:** PF968b. The measurements are in research 88, "PF968 as built".

### A join read before a refusal (PF973, 2026-12-04)

Instructions of the whole case, main 0083992c2 against branch `pf973`.

| Case | Before | Now | Change |
|---|---|---|---|
| `18823-chain-and-wall-window-…-bands-overlap-refused`, four sizes (s1p75, s1p8, s1p9, s1p95) | 0.605G to 0.606G | 0.618G to 0.619G | +2.1% to +2.3% |

**Where the time goes.** The run ends on a cap at one end and a link at the other, so the planner now reads the
linked end's crossing with seams. Nothing it reads is kept, and the case is refused later as before. The read was
over both ends at first (+4.4%). It now covers only the linked end.

**Ideas left.** Ask `roll_on_next` before the read, which needs the crossing it reads. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF973 as built".

### A round that ends a few microns past a crease (PF947, 2026-12-04)

Instructions of the operation alone, main 46eaee8ed against branch `pf947` merged with it.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| the upright round of `bend_ends.rs` at r = 0.41743 | 166.6M | 170.8M | +2.5% | 1659M, built | 0.10 |

**Where the time goes.** By the code, the crease's contact with the round is asked again at 1e-9, and the stretch between
is certified, before the rib is refused as too short. No profile was taken.

**Ideas left.** Refuse a rib too short to make before its end is looked for again. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF947 as built".

### Rails that end at a spine's knots (PF791, 2026-12-04)

Instructions of the operation alone, main 6c01f1025 against branch `pf791`.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| `cov-fillet-exact-cylinders-touching-at-a-point-r1#3` | 1.665G | 1.892G | +13.6% | 16.019G | 0.12 |
| `report-peg-front-chamfer-d1-then-concave-chamfer-d2#3` | 0.708G | 0.715G | +0.9% | 0.806G | 0.89 |
| `cov-junction-boss-tilt-20-root-round#3` | 1.321G | 1.330G | +0.7% | 0.239G | 5.6 |

**Where the time goes.** A rail's certified span no longer runs across a knot of the spine, where its bound
did not hold. The march stops at each knot, and the span after it starts from a series of its own side. The
first case makes 349 steps where it made 326; the others make 1 to 6 more.

**Ideas left.** Prove one span across several knots of a spine that is smooth enough there.

**Follow-up:** PF792 for that, PF755 for a cheaper certificate. The measurements are in research 88, "PF791 as
built". Two more cases rose by 0.5%, `report-peg-front-round-then-concave-round-r2#3` and
`report-fillet-edge-tangent-at-one-end-into-cylinder#3`. PF840 builds both.

### A refused closed saddle, marched knot by knot (PF791, 2026-12-04)

Instructions of the whole case, main 1a6b1c8b4 against ae2b07e8a (PF791 merged).

| Case | Before | Now | Change |
|---|---|---|---|
| `wr697_end_and_join.rs::a_tee_s_closed_saddle_is_a_closed_join` | 2.02G | 57.4G | 28 times |

**Where the time goes.** The march of the rails. The edge is a fitted intersection curve with 6990 knots inside
the run, and each one now ends a step: 9409 steps where there were 252. The refusal
(`blend_corner_End(AtSmooth)`) is the same, and comes after the march.

**Ideas left.** Prove one span across several knots of a spine that is smooth enough there. Asking for the corner
first doesn't work as it is: whether a run vanishes at an end is read from its rails, and some ends of this kind
are turned into more edges to round, so the refusal isn't settled before the march.

**Follow-up:** PF792. The measurements are in research 88, "PF912 as built".

### A chord round on a pipe's branch, shelled (PF742, 2026-12-04)

User instructions, release build, branch `pf742` against solidcore 08ddd4cd09. Before, scx refused the shell. To
measure again: `pin_move_pm1_8c.rs` `a_pipe_with_a_chord_rounded_branch_shells_inward` in scx-offset, its blend and
its shell of -2 alone.

| Stage | solidcore | scx | Ratio |
|---|---|---|---|
| the round, 3 wide, on the pipe of radius 20 and the branch of radius 8 | 7.3G | 326.3G | 44.6 |
| the shell, 2 inward | 160.6G | 81.1G | 0.51 |
| both | 167.9G | 407.6G | 2.43 |

**Where the time goes.** All of the excess is in the blend, which the branch doesn't change. The junction is traced
as 11396 cubic spans over 50.8 mm. The march ends a step at each knot (PF791), and the net and the rails' checks
read every span. Before PF791 the blend was 159.4G.

**What has been tried.** Merging runs of the traced spans (branch `pf743`, parked): it makes the corpus 0.4% cheaper,
but a looser merge puts a test's areas 6.3e-9 off where 1e-9 is allowed.

**Follow-up:** PF743, PF792. The measurements are in research 88, "PF742 as built".

### Faces whose edges cross (PF560, 2026-12-04)

Instructions of one flat mesh of the recorded body at a chord of 0.5% of its box diagonal, main f91acf12a
against branch `pf560`.

| Case | Before | Now | Change |
|---|---|---|---|
| `cov-chamfer-outer-corner-edge-of-a-shelled-box-with-a-lip#3` | 0.419M | 0.438M | +4.5% |
| `report-chamfer-slanted-side-into-upright-corner#17` | 0.529M | 0.550M | +3.9% |

Their plans cost 4.8% and 5.0% more. Both bodies are wrong, and rightly refused. Four right bodies that were
refused as these are now mesh.

**Where the time goes.** Before a face whose chords cross is refused, a common point of the two edges is
looked for, to tell edges that cross from edges whose chords do. The share falls as the outline grows: on made
prisms with a crossing face it is at most 21% at 8 sides, and 4% to 7% at 2048.

**Ideas left.** None that keep the repair: the wireframe is already reused, and one refused face is looked at.

**Follow-up:** PF819 and PF820, which build the two bodies right, so that they mesh and these refusals are not
reached. The measurements are in research 88, "PF560 as built".

### Holes in a rim round whose top moves (PF677, 2026-12-04)

Instructions, best of 3, one core, main against branch `pf677` before its last merges. The first two are the
one op on a cylinder with a rounded rim, its top moved; the third is the whole test.

| Case | Before | Now | Change |
|---|---|---|---|
| a hole down the round, clear of the top's rail | 71.2M | 86.5M | +21% |
| the same with a radial hole in the round | 71.2M | 393M | 5.5 times |
| `draft_rounded_rim.rs::a_radial_hole_in_the_round_is_never_lost` | 418M | 1,749M | 4.2 times |

solidcore builds the first two, the first at 14,100M. In the third it loses the hole
(`bug:drafted-cylinder-loses-radial-hole`).

**Where the time goes.** Taking the round off used to be refused at once. It now succeeds, and making the round
again is what is refused: it swallows the mouth of the hole down the round (`Consumed`), or meets the side's
seam (`AtSeam`).

**Ideas left.** None known that tells these from the radial holes that now build, before the round is made again.

**Follow-up:** PF809, which would build the first two. The measurements are in research 88, "PF677 as built".

### Shells that try a bridge (PF87, 2026-12-04)

Instructions of the whole case, part 1 of PF87 against part 2. Two readings of one case differ by up to 1.5M
at start-up, so the change is given as the shell's own.

| Case | Before | Now | The shell's own rise |
|---|---|---|---|
| a box with a rounded top edge r 3, open at its top, 5.5 mm thick | 3.6M | 4.9M | 1.3M |
| the same with a hole down through the round, 5.5 mm thick | 9.7M | 10.5M | about 1M |
| the same with the hole, 3.5 mm thick | 9.7M | 10.6M | about 1M |

**Where the time goes.** The open face is bridged by shelling the body with that face closed, then cutting the
opening through (research 88, "PF87 as built, part 2"). Here the closed shell is refused as well. It runs only
after the shell as asked was refused, and only beside a round whose crest is on the open face.

**Ideas left.** An exact early test that the closed shell can't build. None is known that is cheaper than trying.

### The end section asked of its end face (PF819, 2026-12-04)

Instructions of the one blend call on one core, main 365ed9321 against branch `pf819c`.

| Case | Before | Now | Change |
|---|---|---|---|
| `blend_hollow.rs::a_round_past_an_inside_round_is_refused_as_breaking_through#r30` | 9.741M | 10.063M | +3.3% |
| `blend.rs::a_round_larger_than_its_faces_is_refused_with_the_size_that_fits` | 31.417M | 31.664M | +0.8% |

Five refusals of about 20k instructions also take 150 to 350 more.

**Where the time goes.** Before an end face is trimmed on the blend's end section, the section is asked to lie on
the face. Without that, a chamfer beside a shelled box's lip was built wrong. The second case asks it in each of
the 19 sizes tried for the one that fits.

**Bounded.** Once for each end of a blend, by the edges of the one end face. Only edges whose box is near the
section cost more than a box test.

**Ideas left.** Ask only at the size that is kept: a wrong trial size could then be reported as one that fits.

**Follow-up:** none. The measurements are in research 88, "PF819 as built".

### Bodies whose pcurves come with no bound (PF800, 2026-12-04)

Instructions of the whole case, main 1a6b1c8b4 against branch `pf800` (cc52f47dc).

| Case | Before | Now | Change |
|---|---|---|---|
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | 3.661G | 12.182G | 3.33 times |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | 0.158G | 0.428G | 2.72 times |
| `1140-loft-hollow-tube-bands-halved-and-joined` | 0.219G | 0.526G | 2.40 times |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | 0.449G | 0.991G | 2.20 times |
| `1140-hollow-lofted-tube-cut-in-half-and-joined` | 2.798G | 5.658G | 2.02 times |
| `1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain` | 0.132G | 0.150G | +13% |
| `3604-cut-with-g2-swept-tool-along-projected-edge` | 18.442G | 19.733G | +7.0% |
| `report-peg-concave-round-r3-then-front-round-r1-5` | 0.535G | 0.564G | +5.5% |
| `report-peg-concave-round-then-front-round-r2` | 0.617G | 0.646G | +4.7% |

solidcore's cost was not measured for these.

**Where the time goes.** In opening the body, not in the operation. A file's pcurves come with no bound, and
each spline one is now measured against its edge and the distance recorded. Before, it was taken for exact,
and volumes were wrong by up to 2.5e-5 mm³. It is paid once for each body opened.

**What was tried.** Closed bounds for an edge's own curve on a cone, sphere or torus, and for pieces that
overhang a knot line. The points searched over the corpora fell from 1,992,195 to 195,285.

**Ideas left.** Keep the bounds in the file, so that a body scx wrote is not measured again.

**Follow-up:** PF804. The measurements, and the built cases that cost more, are in research 88, "PF800 as built".

### A cap or dome on a net with a pole, shelled (PF773, 2026-12-04)

A ball's octant with its round face as a NURBS patch, open at its three flats, and a cylinder with a half ball on it,
the half ball in two NURBS halves that meet at its pole, open at the bottom (solidcore's #24407). Both were refused
before. Instructions of the one shell call, user mode, one core. To measure again:
`a_nurbs_cap_with_a_pole_offsets_and_shells` and `a_cylinder_with_a_nurbs_dome_shells_inward` and `_outward` in
`scx-offset`'s tests, less the same tests without the shell. solidcore's dome is one face.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| the octant, 1 inward | 11.81G | 28.68G | 2.4 |
| the octant, 1 outward | 29.43G | 27.20G | 0.9 |
| the dome, 1 inward | 10.49G | 429.9G | 41 |
| the dome, 1 outward | 11.67G | 447.1G | 38 |

**Where the time goes.** In the octant 60% is the fit of the offset meridian and 25% the Boolean's survey of two
nets. In the dome 87% is the last check for faces that cross: four pairs of the new halves, which touch along their
shared edge and at the pole, are searched until the search gives up, and are left undecided.

**What was tried.** Leaving such a pair out of the search by the edge and the pole it shares. It was not done: the
pair could still cross somewhere else, and only the search would find it.

**Ideas left.** Divide the pole out of the search for two nets, as is now done for a net and a closed form. Both
halves are revolutions about one axis, so their meridians, which are curves in one half plane, decide the whole pair.

**Follow-up:** PF773. The measurements are in research 88, "PF773 as built".

### A loft from a circle to a rectangle, shelled open at both ends (PF772, 2026-12-04)

solidcore's #24967: six NURBS walls, 2 mm inward. It was refused before. Instructions of the one shell call, user mode,
one core. To measure again: `a_circle_to_rectangle_loft_shells_open_at_both_ends` in `scx-offset`'s tests, less the
same test without the shell.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| the loft, 2 inward | 100.3G | 422.3G | 4.2 |

**Where the time goes.** About 80% is the two checks for faces that cross, most of it in the last one, on the whole
shell. Two thirds of that one is four pairs of a wall and its own offset, two nets that lie 2 mm apart along their
whole length and are told apart by boxes. The fits of the offsets take 8% to 18%, and the sections under 2%.

**Ideas left.** Pairs of two inner walls were answered by the first check and are asked again by the last. A wall and
its own offset could be told apart by the offset's own proof, if the wall's curvature and extent show that no other
part of it comes within the distance.

**Follow-up:** none. The measurements are in research 88, "PF772 as built".

### A point in space placed on a loft section (PF123 slice 5, 2026-12-04)

`loft_section_point`, the reader a loft handle uses to put a dragged point back on its section. Instructions in user
space per pair of calls (a point beside the 100 mm square's first side and one outside a circle of radius 30), the
difference of 25 and 5 runs over 20, one core, branch pf123e against the pin's `loft_section_point`.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| a point by the square, a point by the circle | 1.7K | 4.0K | 2.3 |

**Where the time goes.** scx reads the section as the loft does (`pieces_in`, the segments put in the section's axes,
arcs and circles as angles) and asks the loft's own nearest point (`section::nearest`) for each piece. The pin reads
its segments as they are. Both are a few microseconds a call; a handle asks once a pointer move.

**Ideas left.** Keep the pieces of a section between calls, or read lines and arcs straight from the segments.

**Follow-up:** none. The measurements are in research 88, "PF123 slice 5 as built".

### The lens past a concave chain's end (PF997b, 2026-12-04)

Instructions of the operation alone (user instructions, one core), branch `pf997b` 4f9757a7a; before
from case-cost against main 889451f82.

| Case | Before | Now | solidcore | Ratio |
|---|---|---|---|---|
| `cov-fillet-exact-cylinders-touching-at-a-point-r1#3` | 3.786G, refused | 19.0G, built | 17.17G | 1.11 |

**Where the time goes.** Before, the run before the join and the end link were traced and then refused (`geom_past_end`).
Now the nets, the end cuts, the lens and the contract check follow. No profile was taken.

**Ideas left.** Profile the built case. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF997b as built".

### Each weld piece's foot chained to the root (blend-feet slice 7, 2026-12-04)

scx before and after the chain (slice 6's tip 170fe0cf6, against slice 7), measured with `perf stat -e instructions:u` on one core, on the scx-weld `bead` test binary with `--exact <test>`. The pin's same cases are not in a corpus, so they have not been measured against solidcore. The pin runs the same chain, so this may not be slower than solidcore. It is here because the cost rose by more than half.

| Case | before | after | Ratio |
|---|---|---|---|
| rod_bead_is_the_section_turned_about_the_axis | 2.875G | 4.810G | 1.67 |
| rod_shaped_spans_take_less_than_square | 798M | 1178M | 1.48 |
| tapered_ends_take_a_third_of_their_zone | 693M | 794M | 1.15 |

**Where the time goes.** In the chain: for each proved piece, about 11 steps, each with one foot solve at the piece's middle and two Krawczyk tests (the held point, and the step's box over the piece), all over interval jets of the support. A profile is mostly interval products and jets. The edge's enclosures, once per box, were hoisted out (2.4% of the rod case).

**Ideas left** (estimates): share the held points and the lower steps between a piece and its halves, since they sit at different middles but the lower steps change little; prove adjacent pieces' lower boxes once over both; stop the per-component widening sooner where the first step already fails by far. Not measured.

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A faces joint's strips proved again for each leg the room search tries (blend-feet slice 8, 2026-12-04)

These counts compare scx's slice 8 (98b5423cd, the scx-weld `beads` test binary) with the pin's same tests in `foot_blend_two_bodies` (the `blend` test binary, built with the goldens profile). Each is `perf stat -e instructions:u` on one core, run with `--exact <test>`. "Strips" is scx's test less the same test run with the strip proof switched off locally.

| Case | scx | scx strips | pin | Ratio |
|---|---|---|---|---|
| a hole under the strip between the stations | 2.05G | 1.69G | 209M | 9.8 (whole test) |
| a toe in a notch of the other part's face | 370M | not split | 140M | 2.6 (whole test) |
| a pocket in a curved face on the strip | 48.6G | | 138.6G | 0.35 |
| a pocket at the first leg tried | 24.4G | | 115.3G | 0.21 |
| an edge of a curved face beyond the root | 1.16G | | 3.29G | 0.35 |

The scx tests also build the bead that fits; the pin's refuse it. So the hole and notch ratios are the bound on how much slower scx is.

`small_legs_on_the_tee_are_proved_on_the_faces` is left out of the table. The pin's test runs `toes_on_bodies` alone (191M for three legs). scx's runs the whole build for each leg (19.8G), of which the strips are about 8M. The build's cost at legs of 0.5 to 0.1 is the proof route of slices 6 and 7: interval products, and `scx_surface::enclose` allocating its parts on plane supports. That is not this entry. A like-for-like split is still owed.

**Where the time goes.** The hole's supports are planes, so no cover is made. `Joint::room` halves the leg down to the strip's margin, and every leg it tries proves both strips again from the start. Each proof pairs every boundary edge of the face with every piece of the joint, then clears or halves each pair.

**Ideas** (estimates, not measured):

- Keep each pair's verdict across the legs. A pair cleared by distance or by the station plane at a leg stays cleared at every smaller leg, because the band only shrinks.
- On a curved support, make the cover once for the largest leg and narrow it, instead of making it again for each leg.
- Start the halving at the leg the stations' toes allow.

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

## Known, not accepted

Found by a survey of 40 costly cases on 2026-12-02, which found seven over the limit. Two were
fixed the same day (`4505-join-coil-through-cylinder-wall#6` and
`17167-cylinder-touching-a-torus-seam-r2-5#8`). These five were improved or looked at, and are still over it. The
ratios are the last ones recorded, for the operation alone. They have not been measured again since,
so later work may have changed them. The benchmarks will show where they stand.

| Case | Ratio in the survey | Last recorded | Research 88 |
|---|---|---|---|
| `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` | 66 | 42 | SD1b |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 220 | 29 | SD1b |
| `cov-fillet-exact-oblique-plane-cone-rim-r1-5#3` | 24 | 19 | SD1b |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5#3` | 25 | 9.6 | SD1b |
| `cone-side-broken-by-a-hole-shell-in-2-open-bottom` (offset) | 3.4 | 2.9 | SD3 |

For `every-block-cylinder-crease-top-edge-after-arc-round-r1#3`, about half the time left was in proving the blend's surface to
its tolerance, where solidcore samples it. PF755 step 2 is a cheaper proof.

Found on 2026-12-04 while measuring PF820. Instructions of the one blend call on one core. It was 163.8M (3.04) on
main 365ed9321, before the cheaper bracket of a rail's exit (research 88, PF819). The rest has not been profiled.

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `report-chamfer-slanted-side-into-upright-corner#5` | 53.86M | 112.5M | 2.09 | PF903 |

Found on 2026-12-04 (PF123, slice 1). **The full check of twisted walls** does not finish. The body is a lofted ring
whose neighbouring walls are bent or twisted. It is not new: the solid loft of a square of side 10 to the same square
10 higher, turned by 0.35 rad, passes `Scope::Import` in 2.7 ms and had not finished `Scope::Full` after 40 s on main's
loft. The case below is the sheet from a square to its diamond. Times are of the check alone, in release.

| Case | solidcore | scx, `Import` | scx, `Full` | Follow-up |
|---|---|---|---|---|
| `a_sheet_to_a_turned_square_is_a_band` | 6.3 ms the first time, 0.5 ms after | 2 ms | over 40 s | PF945 |

- Where the time goes: `scx-check/src/cross.rs` asks for the whole intersection of two walls that share an edge. The
  general surface intersection (`NurbsSurface::taylor`, interval arithmetic, `scx_algo::krawczyk::contraction`) then
  subdivides along that edge, where the two touch everywhere.
- Ideas left: take the shared edge out first, by proving that the walls part from it at an angle and searching only
  what is left.
- The solid lofts of research 88, "PF123 slice 2 as built", are the same: two rounded rectangles of other radii had not
  finished `Scope::Full` after 60 s.
- The tests of such sheets use `Scope::Import` (`BENT` in `scx-make/tests/loft_sheet.rs`) until then.

Found on 2026-12-04 (PF694, first part). **Two refused calls that now go further before they are refused.** Whole case,
user instructions, 536c5fb64 against 3c21b7cd3. Both are refused before and after. An edge that lies on a NURBS patch is
now answered, and the time goes to the certified searches after the old refusal. PF693 builds these calls and decides the
final figure.

| Case | Before | After | Alone in the difftest |
|---|---|---|---|
| `1140-loft-hollow-tube-bands-halved-and-joined` | 0.54G | 66.05G | 0.3 s to 10.3 s |
| `1140-hollow-lofted-tube-cut-in-half-and-joined` | 5.68G | 136.04G | 1.2 s to 23.4 s |

Found on 2026-12-04 while building PF907. Main refused this case. Instructions of the one call with the volume and area
of its result, on one core, on the branch from main 9eefedd00 (`scx-pin-record` with and without the recorded answer for
solidcore, the case's difftest run less an empty one for scx).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `5037-sweep-wall-round-rounded-rectangle-rim#6` | 4.026G | 11.358G | 2.82 | PF958 |

- Where the time went: 84% was in `scx-mass`, integrating the result's volume and area over its NURBS faces at 1e-8
  (`face.rs`, `kronrod.rs`). The rest, about 1.8G, is the Boolean and its checks. Solidcore's figure was not split.
- PF958 (2026-12-04): the volume and area calls on the result went from 10.49G to 1.14G, so the case is now about
  2.7G against solidcore's 4.0G. Most of it came from the bands of a face long in `v` (research 88, "PF958 as built").

Found on 2026-12-04 while building PF962. Main refused this call. Instructions of the four-edge chamfer up the front
of the stepped cove model, the cove one face (`scx-blend/tests/stepped_chamfers.rs`, `merged()`), the call alone, on
one core; solidcore's on its body of the same shape (research 88, "PF962 as built").

| Call | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| chamfer 1.0 | 306.5M | 609.6M | 1.99 | none yet |
| chamfer 0.5 | 336.9M | 467.3M | 1.39 | none needed |

- Where the time goes: not profiled. Main refused the call after 330.3M at 1.0.
- Tried: nothing.

Found on 2026-12-04 (PF693, the step). **A refused call that now goes further before it is refused.** Whole case,
user instructions (case-cost), 2c0cccc8a against main 569a02bad. Refused before and after. Two face pairs that meet
only at a corner are now answered as a touch (`Owed::BoundaryCurve`), so the Boolean goes on to pairs main never
reached. Follow-up: PF986.

| Case | Before | After | Ratio |
|---|---|---|---|
| `3604-cut-with-g2-swept-tool-along-projected-edge` | 19.0G | 180.0G | 9.47 |

- Where the time goes, timed per face pair with the step's two answers in: main refuses at the 11th pair. On the
  branch the step answers it and the 14th (64 ms each); the 15th pair, which main never reaches, takes 12.8 s in the
  certified search (`loops::Survey::plans`, its critical-point roots, `gap::pcurve_edge_gap`) and is answered; the
  17th is refused, then the step spends 0.98 s finding no answer for it.
- Ideas left: find why the 15th pair's critical-point survey costs 12.8 s; and make the step give up at once on a
  pair where no side of one patch runs along the other, before its search of the rest.

Found on 2026-12-04 while building Owed 99. Each spline edge on a NURBS or procedural face is now checked between its
samples (research 88, "Owed 99 as built"). In the Booleans corpus most of the new work is on given trim curves on
NURBS faces, which nothing bounded before. The corpus total went from 3254.1G to 3361.9G (1.033) and no row moved.
Each Booleans case was run before and after, one core, the process cost taken off; solidcore's is the call alone.

| Case | solidcore | scx before | scx after | Ratio after | Follow-up |
|---|---|---|---|---|---|
| `crashes/2992-join-disk-and-36-twisted-loft-blades#111` | 144.3G | 412.6G | 421.5G | 2.92 | PF988 |
| `sweeps/2005-closed-sweep-twisted-cut-inside-a-torus#6` | 11.8G | 5.0G | 13.1G | 1.11 | PF988 |
| `sweeps/3832-coil-cut-with-negative-pitch-inside-a-cylinder#6` | 12.3G | 0.66G | 1.23G | 0.10 | none needed |

- Where the time goes: in 2005, 16 given NURBS pcurves on NURBS faces are searched with `pcurve_edge_gap`. The
  extra work is spread out: the 15 largest increases make up half of the 108G, on lofts, sweeps and modelled threads.
  2992 was already 2.86 times solidcore before this change.
- Tried: nothing. A search can't be skipped up front: these are real spline edges with no other bound.

Found on 2026-12-04 (boolean port slice 1). **A refused case that now builds, far slower than solidcore.** The call
alone, user instructions, one core (pin-cost), solidcore at the current pin. The rim step now marches the curves from
the patch sides' starts (research 88, "boolean port slice 1 as built"), so the pair that refused is answered and the
cut builds. Follow-up: PF986.

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `3604-cut-with-g2-swept-tool-along-projected-edge#6` | 6.8G | 238.2G | 35.2 | PF986 |

- Where the time goes: most of it was spent before this change too, when the call refused at 186.5G (whole case):
  the certified survey of the pairs the rim step is asked about (see the PF693 entry above, 12.8 s on one pair in
  `loops::Survey::plans`). The march from the starts and its certification add about 52G.
- Tried: nothing beyond the measurement; PF986 holds the survey's cost.

Found on 2026-12-05 (nurbs port slice 25), **deferred, not measured.** The skin's columns are each fitted on their own.
The pin's skin with end derivatives (`srf_adv::p5` `calc_matrix`, `skin_column`) factors the collocation matrix across
the sections once and solves every control column against it. scx's `scx_nurbs_surface::fit::interpolate_rows_on`
calls `scx_nurbs::fit::interpolate_on` for each column, which forms and solves the same matrix again. A loft has few
sections, so the matrix is small, and no case is known to be slow for this reason. The cheap fix is to factor once
per skin and reuse the factor, as the pin does. Post-parity; no row yet.
