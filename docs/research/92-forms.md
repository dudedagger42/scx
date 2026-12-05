# 92. Forms (`scx-forms`): the parity port, and what is deferred

Status: decided 12-04. The pin's Forms geometry is ported now, as part of parity, so that scx can stand in
for solidcore's Forms. What is deferred is application-level Forms code (a subdivision body, an editor)
that scx's policy would place in a feature-family crate: that is recorded here to pick up later. The pin
row is PF858.

## 1. What it is

solidcore's Forms code is subdivision-modelling geometry:
- control cages with creases, and their subdivision limits;
- pipes and junctions;
- guide curves;
- fills (rechart, quad caps, linkage, basis, regularity);
- matching and surface replacement;
- the view queries over them.

At the pin (08ddd4cd09) it is plain geometry. It uses numbers, NURBS and surfaces, with no Brep, Boolean
or tessellation code. The pin has no Forms body: an application builds that from ordinary kernel
operations, and the pin's record stores nothing for Forms. The pin covers it with inline unit tests only.

Size, from the ledger (`88-data/pin_fn_ledger.tsv`, all not-ported on 12-04):

| Part | Keys | Pin lines |
|---|---|---|
| Kernel | 250 | about 6,000 |
| Ops | 121 | about 1,000 |
| Tessellation | 4 | about 400 |

## 2. Decisions (12-04)

- **Scope: everything the pin has, now.** All of the pin's Forms code needed for parity is ported, so scx can
  replace solidcore's Forms.
- **Deferred:** application-level Forms code that is not in the pin (a subdivision body built from kernel
  operations, an editor). Under scx's policy it would be a feature-family crate on top of `scx-forms`. It
  is left for later and is the open part of this document.
- **Name: `scx-forms`,** a new **core** crate in `layers.txt` after `scx-surface` and before `scx-ssi`. It
  is not listed under `[family]`. It is the lowest legal slot, because surface replacement matches on
  surface kinds. The precedent is `scx-teeth`, a core crate beside the `scx-gears` family.
- **Truth:** the pin's unit tests are ported. Results are reported Sampled where they are not certified,
  as with any other pin port.

## 3. Where each part goes

| Part | Pin source | Goes to |
|---|---|---|
| Number helpers | geom/affine_fit, mesh_edit, regularized_fit, ordered_solve | `scx-num`: done (num slices 3-4, 12-04) |
| Tensor helpers | geom/parameter_line, rim_coincidence; the Coons net blend | `scx-nurbs-surface` |
| Forms geometry | geom/form_cage, form_subdivision, form_pipe, form_fill/*, form_match, form_curves, form_surface_replace; eval/form_guide_curves, form_transform, forms_view_queries | `scx-forms` |
| Guided display mesh | solidcore-tess mesher/guided.rs (works on any Brep, no Forms types) | a module of `scx-tess` |
| Ops side | solidcore-ops form_* | mostly not needed: each function converts record coordinates and calls one kernel function. The few real wrappers become `scx-forms`'s public API. |

Not to be confused: the pin's `eval/form.rs` is the exact NURBS form of an analytic surface. It is
already ported in `scx-curve`/`scx-surface` and is not Forms.

## 4. Order of the port

1. Move `scx-make`'s private `patch::coons::net` down into `scx-nurbs-surface`, so that Forms' fill and
   `patch` share one Coons net (one implementation per behaviour). `scx-blend`'s bicubic `coons` is a
   different blend and stays where it is.
2. Port parameter_line and rim_coincidence into `scx-nurbs-surface`.
3. Create `scx-forms` at the slot above. Start with form_curves and form_subdivision, then cage, pipe and
   fill.
4. Port guided.rs into `scx-tess`.

## 5. Why not elsewhere

- **Inside `scx-surfacing`, or as a family crate.** Feature crates compose core operations and compute no
  geometry (07 §10.5, R18). Families may not depend on one another (89, R2), so another family could not
  reuse the fill. Code outside Forms (a general loop fill, T-splines, surface replacement) calls this
  geometry too.
- **Folded into `scx-surface`.** That crate is already large. Cages, subdivision limits and pipe networks
  are not surface kinds, and every surface user would carry them.
