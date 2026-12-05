// Written for solidcorex. Apache-2.0.
//! Test 6, **nested** (PT304): each shell of a region lies on that region's side of every
//! other shell of the region.
//!
//! The pin proves the same two ways (`AssertValid` tests 8 and 12): the infinite region is
//! the one `find_infinite_region` finds, and each inner shell of a bounded region
//! `is_inner_shell_of` that region's outer shell. One rule here covers both, and a region of
//! two skins besides:
//!
//! - in a bounded region, the inner shells (negative, test 5) lie inside the outer shell (the
//!   positive one) and outside each other: a cavity outside its solid's skin, or a cavity
//!   inside another cavity of the same region, is refused;
//! - in the outside region, every shell lies outside every other: a lump's skin recorded in
//!   the outside but lying inside another lump (or inside its cavity's lining) is refused;
//! - a bounded region of two positive shells has each inside the other, which no pair of
//!   closed shells that do not cross can be, so it is refused.
//!
//! **How.** A shell `x` lies wholly on one side of another `y` of its region (shells do not
//! cross: `check`'s faces-cross test owns that), so one point of `x` off `y` tells.
//! `scx_bodyq::shell_side` answers for a point of `x` against `y`'s faces alone, certified
//! by its rays (analytic and NURBS faces alike); a point it cannot decide (within
//! coincidence of `y`, where two shells touch at a vertex) is passed over for the next.
//! The points are `x`'s vertices by id, then its edges' middles, then a point inside each
//! of its faces, at most [`SAMPLES`] of each. `y`'s side `Unbounded` is its
//! region's side when `y` is negative (test 5's certified sign: its region surrounds it)
//! and not when `y` is positive.
//!
//! **Cost.** Only a region of two or more shells is read, so a body of one solid and no
//! cavity reads nothing. Two shells whose boxes do not meet are apart without a ray.
//! [`contract_since`](crate::contract_since) tests only the pairs with a shell an edit
//! touched, unless the shells or regions changed.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ShellSide, shell_box, shell_side};
use scx_brep::{Brep, EdgeId, EdgeShape, ShellId, VertexId};
use scx_mass::{Sign, SignedVolume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::error::{Breach, ContractError};

/// The most points of each kind (vertices, edge middles, face points) of a shell tried
/// against another before the side is undecided.
pub(crate) const SAMPLES: usize = 8;

/// Test 6 on `body`, `signs` test 5's certified volumes (every shell's); with `touched`,
/// only the pairs with a shell in it.
pub(crate) fn nested(
    body: &Brep,
    signs: &BTreeMap<ShellId, SignedVolume>,
    touched: Option<&BTreeSet<ShellId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), ContractError> {
    for region in body.regions() {
        let shells: Vec<ShellId> = region.shells().map(scx_brep::Shell::id).collect();
        if shells.len() < 2 {
            continue;
        }
        let r = region.id();
        let mut boxes: BTreeMap<ShellId, Option<Extent3d>> = BTreeMap::new();
        for &s in &shells {
            boxes.insert(s, shell_box(body, s).map_err(ContractError::Nest)?);
        }
        for &y in &shells {
            let positive = signs.get(&y).is_some_and(|v| v.sign == Sign::Positive);
            for &x in &shells {
                if x == y || touched.is_some_and(|t| !t.contains(&x) && !t.contains(&y)) {
                    continue;
                }
                let apart = match (
                    boxes.get(&x).copied().flatten(),
                    boxes.get(&y).copied().flatten(),
                ) {
                    (Some(bx), Some(by)) => bx.intersect(by).is_none(),
                    _ => true,
                };
                let side = if apart {
                    ShellSide::Unbounded
                } else {
                    side_of(body, x, y, budget, stop)?
                };
                let on_its_side = match side {
                    ShellSide::Of(s) => s == r,
                    ShellSide::Unbounded => !positive,
                };
                if !on_its_side {
                    return Err(ContractError::Broken(Breach::NotNested {
                        shell: x,
                        other: y,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// The side of `y` that shell `x` lies on, from the first of `x`'s points that decides.
fn side_of(
    body: &Brep,
    x: ShellId,
    y: ShellId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ShellSide, ContractError> {
    for p in samples(body, x) {
        if let Some(side) = shell_side(body, y, p, budget, stop).map_err(ContractError::Nest)? {
            return Ok(side);
        }
    }
    Err(ContractError::NestUndecided { shell: x, other: y })
}

/// Points on shell `x`, at most [`SAMPLES`] of each kind in turn: its vertices by id, the
/// middles of its edges by id, then a point of each face by id ([`scx_brep::Face::inner_point`];
/// any uv of a face with no loop). A shell touching another at a
/// vertex (a sphere cavity at a box's face, `seam-box-minus-sphere`) has its other points.
fn samples(body: &Brep, x: ShellId) -> Vec<Point3> {
    let Some(shell) = body.shell(x) else {
        return Vec::new();
    };
    let mut vertices: BTreeSet<VertexId> = BTreeSet::new();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (f, _) in shell.faces() {
        for u in f.uses() {
            let e = u.edge();
            edges.insert(e.id());
            vertices.extend(e.ends());
        }
    }
    let mut out: Vec<Point3> = vertices
        .iter()
        .filter_map(|&v| body.vertex(v).map(scx_brep::Vertex::point))
        .take(SAMPLES)
        .collect();
    out.extend(
        edges
            .iter()
            .filter_map(|&e| match body.edge(e)?.shape() {
                EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                EdgeShape::Collapsed => None,
            })
            .take(SAMPLES),
    );
    out.extend(
        shell
            .faces()
            .filter_map(|(f, _)| {
                if f.loops().len() == 0 {
                    Some(f.surface().point(f.uv_box()?.mid()))
                } else {
                    f.inner_point()
                }
            })
            .take(SAMPLES),
    );
    out
}
