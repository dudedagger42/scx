// Written for solidcorex. Apache-2.0.
//! Loop-free pairs, critical points and seeds (research 73 §4.4, §4.6, row SM5).
//!
//! For each pair of pieces that [`Candidates`] could not prove apart, [`Survey::examine`]
//! gives a [`Plan`]: a proof that the pair holds no closed loop of the intersection, or the
//! classified points that any loop in it must surround, and in either case the **seeds**,
//! the proved points where the intersection crosses the pieces' edges. Every curve of the
//! intersection in the pair then has a seed: an arc ends on an edge, and a loop crosses the
//! ray from a point it surrounds. Row SM7 marches from them.
//!
//! # The proofs
//!
//! With `N_A = S_u x S_v` over a piece of the first surface and `N_B` over one of the second,
//! each enclosed over its uv box ([`Patch`]: interval arithmetic on the piece's own formula):
//!
//! 1. **Sederberg-Meyers** ([`Loops::Monotone`]). With `P` the cross product of the normal
//!    boxes' middle directions, when `P . (N_A x N_B)` excludes 0 over the boxes, the tangent
//!    of every intersection curve (`N_A x N_B`) has a component along `P` of one sign, so
//!    `P . x` is strictly monotone along each curve: no closed loop, and no point where the
//!    normals are collinear (so no touch, node or tangent curve).
//! 2. **Graphs with no critical point** ([`Loops::NoCritical`]). Let `e` be the bisector of
//!    the two normal cones' axes and `π` a projection along `e`. When the 2 x 2 interval
//!    matrix `π [S_u S_v]` is regular over each piece (each a graph over the plane, `π . S`
//!    injective: the segment between two uv points maps by a matrix in that box), a closed
//!    loop in the pair projects to a Jordan curve whose inside both graphs cover. The height
//!    difference `h = k . (S_A - S_B)` along `k = e1 x e2` is 0 on it, so it has an interior
//!    extremum, where the tangent planes are parallel. Those points are the roots of
//!
//!    ```text
//!    e1 . (S_A(u, v) - S_B(s, t)) = 0,   e2 . (S_A - S_B) = 0,
//!    N_A . S_B,s = 0,                    N_A . S_B,t = 0,
//!    ```
//!
//!    solved over the two pieces by [`solve::roots`] (each root proved unique by Krawczyk). The
//!    normal cones (axis and a lower bound of the half-angle's cosine, by outward rounding,
//!    no `acos`) prove there are none when they are disjoint, without the solve.
//! 3. **Classified critical points** ([`Loops::Critical`]). Each root is classified by the
//!    gap `|S_A - S_B|` and the relative form `Q = II_A - C^T II_B C` (both along `N_A`, in
//!    the first surface's uv; `C` the map from it to the second's), whose definiteness is the
//!    Hessian's of `h`: [`CriticalKind`]. A loop surrounds a maximum of `h` above 0 or a
//!    minimum below it, so only those ([`CriticalKind::Extremum`] with `crossing`, and
//!    [`CriticalKind::Degenerate`]) are given a ray: the line of constant `v` from the point to
//!    the piece's edge, which every loop around the point crosses. Its roots are seeds.
//!    A contact with a definite form is a [`CriticalKind::Touch`] however wide a loop
//!    around it (04 11-30, SS4 thin lens): a loop that stays in the pair bounds a lens no
//!    deeper than the gap, the extreme of the offset along `e1 x e2` over it. A loop that
//!    leaves the pair is traced from the edges' seeds, and then answered instead of the
//!    touch it surrounds ([`Critical::lens`]): the pair's proof does not bound its depth.
//!
//! A pair none of these settle (a normal box spread past 90 degrees, a graph test that
//! fails) is split: the piece whose proof failed (the larger in 3D when both or neither
//! did) is halved across its longer side in 3D, and the halves [`Candidates`] proves apart
//! from the other piece are dropped. A pair whose pieces are both at the resolution is
//! [`SsiError::Unresolved`] there. A pair whose solve reaches the resolution (a critical
//! set that is not a point, such as a line along which the tangent planes are parallel:
//! no smaller pair isolates it) is refused where the solve stopped, unless halving it to the
//! resolution proves every part apart; the first part that is not ends it.
//!
//! # Valleys
//!
//! Along a curve where the surfaces touch (a cylinder lying on a plane, two curves of
//! intersection meeting tangentially) the critical system's roots are not isolated, and
//! near a contact of order above 2 (`h ~ w^4`) its equations stay within rounding of 0 over
//! a region much wider than the resolution: the solve sweeps either box by box to the
//! resolution, and is refused there after spending most of the budget. Before the solve,
//! [`Survey`] looks for such a contact (research 73, §22):
//!
//! 1. **A search**, unless an equation excludes 0 over the whole pair: Gauss-Newton on the
//!    critical system from the middle of the pieces, with a Levenberg term (the Jacobian is
//!    singular along a valley), until the point stays put, the residual fails to halve on a
//!    few steps in a row, or a fixed number of steps. It proves nothing; a search that finds
//!    nothing leaves the solve to run.
//! 2. **A contact**: the gap at the point found, by interval arithmetic, is within the
//!    coincidence.
//! 3. **No isolating box**: over the box at the resolution around it (each side the floor over
//!    the partial's length), no equation excludes 0, so the solve cannot drop the box, and
//!    the relative form's determinant does not either, so Krawczyk cannot prove a unique root
//!    in it. A touch or a node, whose form is regular, is left to the solve.
//!
//! Such a point is a [`CriticalKind::Valley`]: `flat` when no entry of the form excludes 0
//! there (a contact of order above 2), refused as [`SingularKind::DegenerateForm`];
//! otherwise of order 2, refused as untraced (row SM7 marches a curve of contacts). The
//! pieces take their roles by their boxes ([`before`]), not by the operands', so the point is
//! the same bits under a swap. [`Survey::valleys`] runs the test on every candidate pair
//! first: a valley refuses the intersection, so its caller need not solve the pairs around
//! it.
//!
//! # Flat contacts
//!
//! A flat valley (no entry of the form excludes 0) may still be an isolated touch of order
//! above 2 (`h ~ w^4`, row PF1072). It is answered as a [`CriticalKind::Touch`] when three
//! things are proved ([`Survey::confined`]):
//!
//! 1. **A shallow box.** The box around the point whose sides reach at most `sqrt(tol size)`
//!    in space (a touch's reach, `size` the larger piece's) is clipped to the pair, and the
//!    height `k . (S_A - S_B)` over it is bounded by the mean value form from the point. At
//!    a contact of order 4 the partials along `k` are of order 3 in the distance, so the
//!    bound stays near the point's gap. It must be within the coincidence.
//! 2. **No critical point outside it.** The critical system is solved over the pair outside
//!    the box (eight slabs at most) within [`CONFINE`] boxes, and finds no root and no
//!    undecided box: away from the point the equations leave rounding behind.
//! 3. **No edge meets the other piece.** The pair's edges hold no seed.
//!
//! Both pieces are graphs across `k`. A loop of the pair then surrounds an extremum of the
//! height, a critical point, so one in the box, and bounds a lens no deeper than the box's
//! bound: the touch of a thin lens, as a definite form's is. An arc of the pair would end on
//! an edge, and there is none. A contact the box does not isolate (a line or ring of it, a
//! flat saddle whose curves leave the pair) keeps the refusal.
//!
//! # Apart before the solve
//!
//! Two offset nets a constant distance apart, or two faces leaving a smooth edge together,
//! have nearly parallel tangent planes over whole pieces: their slabs across the normals
//! overlap, and the critical system has no isolated roots there, so the solve sweeps the
//! pair box by box to the resolution (row `PF81`).
//!
//! Two NURBS faces that leave a straight edge together smoothly are apart, a strip's width from
//! the edge, by little more than the coincidence, and only along the one direction square to the
//! edge within the common tangent plane there. [`Candidates::apart_square`] tries the directions
//! square to the pieces' sides first, with the ranges of the pieces' own control points (row
//! `PF965`). Faces that leave a bent edge have no one such direction and go on (row `PF945`).
//!
//! So the solve of a pair no valley was
//! found in first runs on its own budget of [`TRIAL`] boxes; a pair with isolated critical
//! points (every crossing pair) finishes inside it and is answered as before. One that does
//! not is halved at most [`APART_NODES`] times, each part dropped once [`Candidates::apart`]
//! proves it or the pieces' ranges along the direction between them within their common
//! tangent plane are further apart than the tolerance; the piece halved is the one whose
//! range along that direction its uv halves narrow most. A pair every part of which is
//! dropped has no intersection and gets no plan; one that is not is solved again on the
//! caller's budget, so the halving only ever removes work the solve would have proved
//! empty. The trial is a choice of method, not a cap: what is answered never depends on it.
//!
//! # Seeds
//!
//! Each piece's four edges (u low, u high, v low, v high: [`Side`]) are intersected with the
//! other piece by the same solver: three equations `S_A(tau) = S_B(s, t)` in three unknowns,
//! each root proved by Krawczyk, never a thresholded sample. Seeds are in a fixed order: by
//! pair, then surface (first, second), then side, then parameter. A seed whose enclosure
//! meets an earlier one's on both surfaces, or whose point is within the coincidence of an
//! earlier one's, is that seed (a corner, an edge two pairs share, or one point at both
//! ends of a seam), kept once, by the lower pair.

use scx_algo::krawczyk::{Invert, ProvedRoot};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::patch::{Jet, Jet1, Near, Patch, dot, lift, mid};
use super::pieces::{Candidates, PiecePair};
use super::solve::{self, Enclosed, System, meets};
use crate::error::{SingularKind, SsiError};

/// The pairs of two surfaces' pieces with what is needed to prove them loop-free and seed
/// them: [`Candidates`] and the two surfaces.
#[derive(Debug)]
pub struct Survey<'s> {
    found: Candidates<'s>,
    surfaces: [&'s Surface; 2],
}

/// One pair of pieces, settled: why it holds no loop (or which points a loop must surround)
/// and the seeds on its edges.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// The pair (a descendant, by halving, of one of [`Candidates::pairs`]).
    pub pair: PiecePair,
    /// The proof.
    pub loops: Loops,
    /// The points where the intersection crosses the pieces' edges, in order (module docs).
    pub seeds: Vec<Seed>,
}

/// Why a pair holds no closed loop, or where its loops can be.
#[derive(Clone, Debug, PartialEq)]
pub enum Loops {
    /// Sederberg-Meyers: every curve in the pair is strictly monotone along `along`, so
    /// none is closed and none has a singular point.
    Monotone {
        /// The direction (unnormalised).
        along: Vec3,
    },
    /// Both pieces are graphs across `across` and have no point with collinear normals:
    /// no closed loop and no singular point.
    NoCritical {
        /// The direction both pieces are graphs across (unnormalised: `e1 x e2`).
        across: Vec3,
    },
    /// Both pieces are graphs across `across`; these are all their points with collinear
    /// normals, and every closed loop in the pair surrounds one with a ray.
    Critical {
        /// As in [`Loops::NoCritical`].
        across: Vec3,
        /// The points, in the order of their first uv coordinate.
        points: Vec<Critical>,
    },
}

impl Loops {
    /// Whether the pair is proved to hold no closed loop.
    #[must_use]
    pub fn loop_free(&self) -> bool {
        match self {
            Self::Monotone { .. } | Self::NoCritical { .. } => true,
            Self::Critical { points, .. } => points.iter().all(|p| p.ray.is_empty()),
        }
    }
}

/// A point where the two pieces' normals are collinear, proved the only one in a box.
#[derive(Clone, Debug, PartialEq)]
pub struct Critical {
    /// The middle of the two surfaces' points.
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// The distance between the two surfaces' points (its upper bound).
    pub gap: Length,
    /// What it is.
    pub kind: CriticalKind,
    /// The seeds on the ray from it (only for the kinds a loop can surround).
    pub ray: Vec<Seed>,
    /// The root's enclosure, `[u, v, s, t]`.
    enclosure: [Ivl; 4],
    /// A touch that a loop of the pair proved to surround it would be (a maximum proved
    /// above 0, a minimum proved below): its lens's depth is bounded by the gap only while
    /// the loop stays in the pair ([`Critical::lens`]).
    lens: bool,
}

/// The kind of a collinear-normal point (73 §4.6): by whether the gap is within the
/// coincidence (a contact) and the relative form's definiteness.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CriticalKind {
    /// A contact with a definite form: an isolated touch, or a loop around it whose lens is
    /// no deeper than the coincidence (04 11-30, SS4 thin lens; [`Critical::lens`]).
    Touch,
    /// A contact with an indefinite form: two branches cross.
    Node,
    /// A contact whose form is singular within its bound: not built (73 §4.6).
    Singular(SingularKind),
    /// No contact, an indefinite form: a saddle of the height, which no loop surrounds alone.
    Saddle,
    /// A definite form and no touch: a maximum or minimum of the height. `crossing` when it
    /// lies on the far side of 0 (a maximum above, a minimum below), where a loop can surround
    /// it.
    Extremum {
        /// Whether a loop can surround it.
        crossing: bool,
    },
    /// No contact, a form singular within its bound: treated as a point a loop can surround.
    Degenerate,
    /// A contact the critical solve cannot isolate (module docs, "Valleys"): a point of the
    /// pair within the coincidence of the other piece, with a box around it at the
    /// resolution that no equation of the solve excludes and over which the relative form is
    /// singular within its bound. A tangent curve runs through it, or a contact of higher
    /// order sits there; neither is answered. Found before the solve, which would sweep along
    /// such a curve box by box to the resolution.
    Valley {
        /// Whether the relative form is zero within its bound there (no entry excludes 0):
        /// a contact of order above 2. Otherwise of order 2 (one direction curved apart).
        flat: bool,
    },
}

/// A proved point of the intersection on an edge of a piece (or on a ray).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seed {
    /// The point (on the surface whose edge it is).
    pub point: Point3,
    /// Its uv on the first surface, then on the second.
    pub uv: [Point2; 2],
    /// Where it was found.
    pub site: Site,
    /// The root's uv enclosure on each surface.
    enclosure: [[Ivl; 2]; 2],
}

impl Seed {
    /// Whether two seeds are one point: their enclosures meet on both surfaces, or their
    /// points are within `tol` (the coincidence: one point across a seam, or two within the
    /// depth rule's reach, 04 R73).
    #[must_use]
    pub fn same_as(&self, o: &Self, tol: f64) -> bool {
        (meets(&self.enclosure[0], &o.enclosure[0]) && meets(&self.enclosure[1], &o.enclosure[1]))
            || within_tol(self.point, o.point, tol)
    }

    /// A point found on the side of a patch by other means than the survey's solve (row
    /// PF693, the pin's boundary start points), as a seed: its enclosures are the point's
    /// parameters alone.
    pub(super) fn found(point: Point3, uv: [Point2; 2], site: Site) -> Self {
        let at = |p: Point2| [Ivl::from(p.x), Ivl::from(p.y)];
        Self {
            point,
            uv,
            site,
            enclosure: uv.map(at),
        }
    }
}

/// Where a seed was found.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Site {
    /// On an edge of the first surface's piece (0) or the second's (1).
    Edge {
        /// 0 or 1.
        surface: usize,
        /// Which edge.
        side: Side,
    },
    /// On the ray from a critical point, along the first surface's `u`.
    Ray,
    /// Inside both pieces of a pair the survey left undecided, by the pin's local solve from
    /// their middles ([`interior::start`](super::interior::start)).
    Interior,
}

/// An edge of a piece, in seed order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Side {
    /// `u` at its low end.
    ULow,
    /// `u` at its high end.
    UHigh,
    /// `v` at its low end.
    VLow,
    /// `v` at its high end.
    VHigh,
}

impl<'s> Survey<'s> {
    /// The survey of `a` over `ae` and `b` over `be`: [`Candidates::new`] with the same
    /// arguments, and the two surfaces.
    ///
    /// # Errors
    ///
    /// As [`Candidates::new`].
    pub fn new(
        a: &'s Surface,
        ae: &Extent2d,
        b: &'s Surface,
        be: &Extent2d,
        acc: [Accuracy; 2],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        Ok(Self {
            found: Candidates::new(a, ae, b, be, acc, res, budget, stop)?,
            surfaces: [a, b],
        })
    }

    /// The pairs the proofs of apartness left.
    #[must_use]
    pub const fn candidates(&self) -> &Candidates<'s> {
        &self.found
    }

    /// The same, to drop pairs from ([`Candidates::leave_found`]).
    pub(super) const fn candidates_mut(&mut self) -> &mut Candidates<'s> {
        &mut self.found
    }

    /// Every candidate pair examined, in order, with seeds and critical points that an
    /// earlier plan already holds removed (module docs).
    ///
    /// # Errors
    ///
    /// As [`Survey::examine`].
    pub fn plans(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Plan>, SsiError> {
        self.planned(None, budget, stop)
    }

    /// [`Survey::plans`], with each pair whose examination refuses [`SsiError::Unresolved`]
    /// set aside whole, in order, instead of refusing the survey (row PF1053 step 2: the pin
    /// searches such pairs from their middles, [`interior`](super::interior)).
    ///
    /// # Errors
    ///
    /// Those of [`Survey::plans`] but [`SsiError::Unresolved`] from a pair.
    pub fn plans_beside(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Plan>, Vec<PiecePair>), SsiError> {
        let mut aside = Vec::new();
        let plans = self.planned(Some(&mut aside), budget, stop)?;
        Ok((plans, aside))
    }

    /// The plans, with the undecided pairs in `aside` when it is given.
    fn planned(
        &self,
        mut aside: Option<&mut Vec<PiecePair>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Plan>, SsiError> {
        let tol = self.found.tolerance();
        let mut out: Vec<Plan> = Vec::new();
        for &pair in self.found.pairs() {
            let plans = match (self.examine(pair, budget, stop), aside.as_deref_mut()) {
                (Err(SsiError::Unresolved { .. }), Some(a)) => {
                    a.push(pair);
                    continue;
                }
                (r, _) => r?,
            };
            for mut plan in plans {
                plan.seeds.retain(|s| {
                    !out.iter()
                        .any(|p| p.seeds.iter().any(|o| o.same_as(s, tol)))
                });
                if let Loops::Critical { points, .. } = &mut plan.loops {
                    points.retain(|c| {
                        !out.iter().any(|p| match &p.loops {
                            Loops::Critical { points, .. } => points.iter().any(|o| {
                                meets(&o.enclosure, &c.enclosure)
                                    || within_tol(o.point, c.point, tol)
                            }),
                            _ => false,
                        })
                    });
                }
                out.push(plan);
            }
        }
        Ok(out)
    }

    /// The valleys of the candidate pairs (module docs, "Valleys"), whose cones are not apart,
    /// in the pairs' order. A pair whose patch or normal cone is not bounded is passed over:
    /// [`Survey::plans`] halves it and seeks the valley in its halves.
    ///
    /// A valley refuses the intersection whatever the other pairs hold, so a caller that
    /// refuses on one need not survey the rest (whose critical solves sweep the near-zero
    /// region around the valley box by box): the refusal is then the least of these points,
    /// which is the same under a swap of the operands.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per pair for the box test and
    /// one per step of the search.
    pub fn valleys(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Critical>, SsiError> {
        let [sa, sb] = self.surfaces;
        let mut out = Vec::new();
        for p in self.found.pairs() {
            let Some((pa, pb, [ca, cb], false)) = cones([sa, sb], p) else {
                continue;
            };
            if let Some(c) = self.valley(p, &pa, &pb, [&ca, &cb], budget, stop)?
                && matches!(c.kind, CriticalKind::Valley { .. })
            {
                out.push(c);
            }
        }
        Ok(out)
    }

    /// The candidate pairs where the two normals may be parallel: those whose normal cones
    /// are not apart, or are not bounded. The tangent curve pass seeds from their middles
    /// (the pin's node pairs passed over for parallel normals).
    pub(super) fn parallel_pairs(&self) -> impl Iterator<Item = &PiecePair> {
        let [sa, sb] = self.surfaces;
        self.found
            .pairs()
            .iter()
            .filter(move |p| cones([sa, sb], p).is_none_or(|(.., apart)| !apart))
    }

    /// The plans of `pair`: one, or one per descendant where the pair must be halved (a
    /// normal box too wide for a proof), depth first, lower half first.
    ///
    /// Charges one unit per pair tried and one per box of the solver, polling `stop` after
    /// each charge.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where a pair or a solver box at the resolution is undecided
    /// (a tangency on an edge, a curve of critical points, a coincident patch);
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub fn examine(
        &self,
        pair: PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Plan>, SsiError> {
        let mut out = Vec::new();
        let mut stack = vec![pair];
        while let Some(p) = stack.pop() {
            budget.charge(1)?;
            stop.check()?;
            let split = match self.plan(&p, budget, stop) {
                Ok(Ok(Some(plan))) => {
                    out.push(plan);
                    continue;
                }
                // Proved apart by halving before the critical solve: no plan.
                Ok(Ok(None)) => continue,
                Ok(Err(which)) => self.split(&p, which, budget, stop)?,
                // A solve that reached the resolution (a critical set that is not isolated,
                // such as a line where the tangent planes are parallel): no smaller pair
                // isolates it, so the pair is refused unless halving proves it apart.
                Err(e @ SsiError::Unresolved { .. }) => {
                    self.apart_or(&p, e, budget, stop)?;
                    continue;
                }
                Err(e) => return Err(e),
            };
            stack.extend(split.into_iter().rev());
        }
        Ok(out)
    }

    /// The plan of one pair (`None` when halving proves it apart before the critical
    /// solve), or the piece (0 or 1) to split when it has none.
    fn plan(
        &self,
        p: &PiecePair,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Option<Plan>, usize>, SsiError> {
        let [sa, sb] = self.surfaces;
        let Some(pa) = Patch::new(sa, &p.a.uv) else {
            return Ok(Err(0));
        };
        let Some(pb) = Patch::new(sb, &p.b.uv) else {
            return Ok(Err(1));
        };
        let mut loops = match self.loops(p, &pa, &pb, budget, stop)? {
            Ok(Some(l)) => l,
            Ok(None) => return Ok(Ok(None)),
            Err(which) => return Ok(Err(which)),
        };
        if let Loops::Critical { points, .. } = &mut loops {
            // A valley's pair is refused whatever its edges hold, and an edge the valley
            // crosses is tangent to the other piece there (a double root its solve sweeps
            // along): no seeds are sought.
            if points
                .iter()
                .any(|c| matches!(c.kind, CriticalKind::Valley { .. }))
            {
                return Ok(Ok(Some(Plan {
                    pair: *p,
                    loops,
                    seeds: Vec::new(),
                })));
            }
            for c in points.iter_mut() {
                if c.may_surround() {
                    c.ray = self.ray(p, &pa, &pb, c, budget, stop)?;
                }
            }
        }
        let seeds = self.edges(p, &pa, &pb, budget, stop)?;
        Ok(Ok(Some(Plan {
            pair: *p,
            loops,
            seeds,
        })))
    }

    /// `Ok` when every part of `pair` is proved apart by halving it (the larger piece first)
    /// down to the resolution, else `refusal`: the first part, depth first, that reaches the
    /// resolution unproved ends it, so a pair holding a contact costs one descent.
    fn apart_or(
        &self,
        pair: &PiecePair,
        refusal: SsiError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SsiError> {
        let mut stack = vec![*pair];
        while let Some(p) = stack.pop() {
            match self.split(&p, larger(&p), budget, stop) {
                Ok(children) => stack.extend(children.into_iter().rev()),
                Err(SsiError::Unresolved { .. }) => return Err(refusal),
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }

    /// The children of `pair` that are not proved apart: piece `which` halved (the other
    /// when it is at the resolution) across the uv direction it is longer in, in 3D.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] where `pair` lies when neither piece can be halved;
    /// [`SsiError::Budget`] and [`SsiError::Stopped`] (one unit per child).
    fn split(
        &self,
        p: &PiecePair,
        which: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<PiecePair>, SsiError> {
        for w in [which, 1 - which] {
            let piece = if w == 0 { p.a } else { p.b };
            if piece.bbox.max_length() <= self.found.floor() {
                continue;
            }
            let Some(halves) = self.surfaces.get(w).and_then(|s| halves(s, &piece.uv)) else {
                continue;
            };
            let mut out = Vec::with_capacity(2);
            for uv in halves {
                budget.charge(1)?;
                stop.check()?;
                let made = if w == 0 {
                    self.found.piece_of_a(uv)
                } else {
                    self.found.piece_of_b(uv)
                };
                let Some(h) = made else {
                    return Err(p.unresolved());
                };
                let child = if w == 0 {
                    PiecePair::new(h, p.b)
                } else {
                    PiecePair::new(p.a, h)
                };
                if !self.found.apart(&child) {
                    out.push(child);
                }
            }
            return Ok(out);
        }
        Err(p.unresolved())
    }

    /// Whether `pair`, which reached the critical solve, is proved apart by halving it, trying
    /// at most `nodes` parts (module docs, "Apart before the solve"): every part is apart by
    /// [`Candidates::apart`] or across the pieces' common tangent plane. `false` is "not
    /// proved" and leaves the pair to the solve as before.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per part tried and per child.
    fn apart_by_halving(
        &self,
        pair: &PiecePair,
        bisector: Vec3,
        nodes: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let across = across_plane(pair, bisector);
        let mut stack = vec![*pair];
        let mut tried = 0;
        while let Some(p) = stack.pop() {
            tried += 1;
            if tried > nodes {
                return Ok(false);
            }
            budget.charge(1)?;
            stop.check()?;
            if self.found.apart(&p) {
                continue;
            }
            if across.is_some_and(|t| self.found.apart_along(&p, t)) {
                continue;
            }
            // The parts left and this one's two halves would take more tries than are left,
            // so the pair is left to the solve unsplit (the solve answers it either way).
            if tried + stack.len() + 2 > nodes {
                return Ok(false);
            }
            let children = match across.and_then(|t| self.halves_across(&p, t)) {
                Some(c) => c,
                None => match self.split(&p, larger(&p), budget, stop) {
                    Ok(c) => c,
                    Err(SsiError::Unresolved { .. }) => return Ok(false),
                    Err(e) => return Err(e),
                },
            };
            stack.extend(children.into_iter().rev());
        }
        Ok(true)
    }

    /// The children of `pair` with one piece halved in the uv direction whose partial along
    /// `t` spreads its range along `t` most (the mean-value form's width), each child kept
    /// unless [`Candidates::apart`] drops it; `None` when no piece can be halved there.
    fn halves_across(&self, p: &PiecePair, t: Vec3) -> Option<Vec<PiecePair>> {
        let lt = lift(t);
        let mut best: Option<(f64, usize, bool)> = None;
        for (k, piece) in [p.a, p.b].iter().enumerate() {
            let s = self.surfaces.get(k)?;
            if piece.bbox.max_length() <= self.found.floor() {
                continue;
            }
            let Some(j) =
                Patch::new(s, &piece.uv).and_then(|pa| pa.jet(ivl_u(&piece.uv), ivl_v(&piece.uv)))
            else {
                continue;
            };
            let (du, dv) = (
                piece.uv.x_interval().length(),
                piece.uv.y_interval().length(),
            );
            for (spread, along_u) in [
                (dot(j.su, lt).mag() * du, true),
                (dot(j.sv, lt).mag() * dv, false),
            ] {
                if spread.is_finite() && best.is_none_or(|(b, _, _)| spread > b) {
                    best = Some((spread, k, along_u));
                }
            }
        }
        let (_, k, along_u) = best?;
        let piece = if k == 0 { p.a } else { p.b };
        let (lo, hi, m) = (piece.uv.min(), piece.uv.max(), piece.uv.mid());
        let halves = if along_u {
            if !(lo.x < m.x && m.x < hi.x) {
                return None;
            }
            [
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
            ]
        } else {
            if !(lo.y < m.y && m.y < hi.y) {
                return None;
            }
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
            ]
        };
        let mut out = Vec::with_capacity(2);
        for uv in halves {
            let child = if k == 0 {
                PiecePair::new(self.found.piece_of_a(uv)?, p.b)
            } else {
                PiecePair::new(p.a, self.found.piece_of_b(uv)?)
            };
            if !self.found.apart(&child) {
                out.push(child);
            }
        }
        Some(out)
    }

    /// The proof for one pair, or the piece (0 or 1) to split when there is none.
    fn loops(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Option<Loops>, usize>, SsiError> {
        let (ja, jb) = match (
            pa.jet(ivl_u(&p.a.uv), ivl_v(&p.a.uv)),
            pb.jet(ivl_u(&p.b.uv), ivl_v(&p.b.uv)),
        ) {
            (Some(ja), Some(jb)) => (ja, jb),
            (None, Some(_)) => return Ok(Err(0)),
            (Some(_), None) => return Ok(Err(1)),
            (None, None) => return Ok(Err(larger(p))),
        };
        let (na, nb) = (ja.normal(), jb.normal());
        let (ca, cb) = match (Cone::of(na), Cone::of(nb)) {
            (Some(ca), Some(cb)) => (ca, cb),
            (None, Some(_)) => return Ok(Err(0)),
            (Some(_), None) => return Ok(Err(1)),
            (None, None) => return Ok(Err(larger(p))),
        };
        // Sederberg-Meyers along the axes' cross product.
        let along = ca.axis.cross(cb.axis);
        if along.length_squared() > 0.0 {
            let d = dot(lift(along), na.cross(nb));
            if excludes_zero(d) {
                return Ok(Ok(Some(Loops::Monotone { along })));
            }
        }
        // Graphs across the axes' bisector.
        let sign = if ca.axis.dot(cb.axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let Some(e) = (ca.axis + cb.axis * sign).normalized() else {
            return Ok(Err(larger(p)));
        };
        let (e1, e2) = across(e.as_vec());
        match (graph(&ja, e1, e2), graph(&jb, e1, e2)) {
            (true, true) => {}
            (false, true) => return Ok(Err(0)),
            (true, false) => return Ok(Err(1)),
            (false, false) => return Ok(Err(larger(p))),
        }
        let across = e1.cross(e2);
        if ca.apart_from(&cb) {
            return Ok(Ok(Some(Loops::NoCritical { across })));
        }
        // Pieces either side of a straight shared side (module docs, "Apart before the solve").
        budget.charge(1)?;
        if self.found.apart_square(p) {
            return Ok(Ok(None));
        }
        if let Some(c) = self.valley(p, pa, pb, [&ca, &cb], budget, stop)? {
            return Ok(Ok(Some(Loops::Critical {
                across,
                points: vec![c],
            })));
        }
        let sys = Crit {
            a: *pa,
            b: *pb,
            e1,
            e2,
        };
        let start = [
            ivl_u(&p.a.uv),
            ivl_v(&p.a.uv),
            ivl_u(&p.b.uv),
            ivl_v(&p.b.uv),
        ];
        let floor = self.found.floor();
        // The trial solve (module docs, "Apart before the solve"); a caller's budget below the
        // trial's is the trial's limit, so running out there is the caller's.
        let mut trial = Budget::new(TRIAL.min(budget.remaining()));
        let tried = solve::roots(&sys, start, floor, &mut trial, stop);
        let past = matches!(tried, Err(SsiError::Budget(_))) && trial.limit() == TRIAL;
        budget.charge(if past { TRIAL } else { trial.used() })?;
        let roots = match tried {
            Err(SsiError::Budget(_)) if past => {
                if self.apart_by_halving(p, e.as_vec(), APART_NODES, budget, stop)? {
                    return Ok(Ok(None));
                }
                solve::roots(&sys, start, floor, budget, stop)?
            }
            r => r?,
        };
        if roots.is_empty() {
            return Ok(Ok(Some(Loops::NoCritical { across })));
        }
        let tol = self.found.tolerance();
        let mut points = Vec::with_capacity(roots.len());
        for r in roots {
            let Some(c) = classify(&sys, &r, tol) else {
                return Ok(Err(larger(p)));
            };
            points.push(c);
        }
        Ok(Ok(Some(Loops::Critical { across, points })))
    }

    /// The valley of a pair (module docs, "Valleys"), or `None` when none is proved: the
    /// critical solve then runs.
    fn valley(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        cones: [&Cone; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Critical>, SsiError> {
        // The pieces in an order fixed by their boxes, not by the operands': the search, the
        // proof and the point are then the same bits under a swap.
        let swap = before(&p.b.bbox, &p.a.bbox);
        let [ca, cb] = cones;
        let (pf, ps, uf, us, cf, cs) = if swap {
            (pb, pa, &p.b.uv, &p.a.uv, cb, ca)
        } else {
            (pa, pb, &p.a.uv, &p.b.uv, ca, cb)
        };
        let sign = if cf.axis.dot(cs.axis) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let Some(e) = (cf.axis + cs.axis * sign).normalized() else {
            return Ok(None);
        };
        let (e1, e2) = across(e.as_vec());
        let sys = Crit {
            a: *pf,
            b: *ps,
            e1,
            e2,
        };
        let start = [ivl_u(uf), ivl_v(uf), ivl_u(us), ivl_v(us)];
        // No valley where an equation excludes 0 over the whole pair: the solve drops it in
        // its first box. One unit, as the solve's box.
        budget.charge(1)?;
        if sys
            .over(&start)
            .is_none_or(|en| en.f.iter().any(|f| excludes_zero(*f)))
        {
            return Ok(None);
        }
        let Some(x) = descend(&sys, &start, budget, stop)? else {
            return Ok(None);
        };
        // A contact: the two points within the coincidence.
        let Some((a, b)) = sys.jets(&x.map(Ivl::from)) else {
            return Ok(None);
        };
        let gap = (a.p - b.p).norm();
        if gap.hi.partial_cmp(&self.found.tolerance()) == Some(core::cmp::Ordering::Greater)
            || !gap.hi.is_finite()
        {
            return Ok(None);
        }
        // The box around it at the resolution: each side the floor over its partial's length.
        let floor = self.found.floor();
        let reach = |len: Ivl| 0.5 * floor / len.hi;
        let [x0, x1, x2, x3] = x;
        let [s0, s1, s2, s3] = start;
        let side = |m: f64, r: f64, within: Ivl| -> Option<Ivl> {
            (r.is_finite() && r > 0.0)
                .then(|| Ivl::new((m - r).max(within.lo), (m + r).min(within.hi)))
        };
        let (Some(b0), Some(b1), Some(b2), Some(b3)) = (
            side(x0, reach(a.su.norm()), s0),
            side(x1, reach(a.sv.norm()), s1),
            side(x2, reach(b.su.norm()), s2),
            side(x3, reach(b.sv.norm()), s3),
        ) else {
            return Ok(None);
        };
        let around = [b0, b1, b2, b3];
        // The solve could neither drop that box nor prove a root in it: no equation excludes
        // 0, and the relative form (whose determinant is the Jacobian's, up to factors that
        // the graph test keeps from 0) is singular within its bound.
        let Some(en) = sys.over(&around) else {
            return Ok(None);
        };
        if en.f.iter().any(|f| excludes_zero(*f)) {
            return Ok(None);
        }
        let Some((ja, jb)) = sys.jets(&around) else {
            return Ok(None);
        };
        let [q11, q12, q22] = relative_form(&ja, &jb, lift(e1), lift(e2));
        if excludes_zero(q11 * q22 - q12 * q12) {
            return Ok(None);
        }
        let flat = ![q11, q12, q22].into_iter().any(excludes_zero);
        // A flat valley whose critical points lie in a box within a touch's reach is a touch
        // (module docs, "Flat contacts", row PF1072).
        let confined = if flat {
            let size = p.a.bbox.max_length().max(p.b.bbox.max_length());
            let lens = Lens {
                sys: &sys,
                start,
                x,
                at: (a, b),
                reach: (self.found.tolerance() * size).sqrt(),
            };
            self.confined(p, pa, pb, &lens, budget, stop)?
        } else {
            None
        };
        let (pf_at, ps_at) = (a.mid(), b.mid());
        let (uv_f, uv_s) = (Point2::new(x0, x1), Point2::new(x2, x3));
        let (kind, depth, box4, lens) = match confined {
            Some((u, depth)) => (CriticalKind::Touch, depth, u, true),
            None => (CriticalKind::Valley { flat }, gap.hi, around, false),
        };
        let [b0, b1, b2, b3] = box4;
        let (uv, enclosure) = if swap {
            ([uv_s, uv_f], [b2, b3, b0, b1])
        } else {
            ([uv_f, uv_s], box4)
        };
        Ok(Some(Critical {
            point: pf_at + (ps_at - pf_at) * 0.5,
            uv,
            gap: Length::from_mm(round_up(depth)),
            kind,
            ray: Vec::new(),
            enclosure,
            lens,
        }))
    }

    /// The box around a flat valley that holds every critical point of the pair, with the
    /// lens depth it bounds (module docs, "Flat contacts"); `None` where the box's depth
    /// exceeds the coincidence, a critical point lies outside it or is undecided there, or an
    /// edge of the pair meets the other piece.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`]: the shell's solves (at most
    /// [`CONFINE`] boxes) and the edges' are charged.
    fn confined(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        lens: &Lens<'_, '_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<([Ivl; 4], f64)>, SsiError> {
        let Some((u, depth)) = lens.depth() else {
            return Ok(None);
        };
        if depth > self.found.tolerance() {
            return Ok(None);
        }
        // The edges first: a curve of contacts that leaves the pair meets them, and their
        // solves are one dimension fewer than the shell's.
        match self.edges(p, pa, pb, budget, stop) {
            Ok(seeds) if seeds.is_empty() => {}
            Ok(_) | Err(SsiError::Unresolved { .. }) => return Ok(None),
            Err(e) => return Err(e),
        }
        let floor = self.found.floor();
        // One budget of CONFINE boxes for the whole shell; a caller's below it is the limit,
        // so running out there is the caller's.
        let mut shell_budget = Budget::new(CONFINE.min(budget.remaining()));
        let capped = shell_budget.limit() == CONFINE;
        let mut decided = true;
        for slab in shell(&lens.start, &u) {
            match solve::roots(lens.sys, slab, floor, &mut shell_budget, stop) {
                Ok(r) if r.is_empty() => {}
                Ok(_) | Err(SsiError::Unresolved { .. }) => {
                    decided = false;
                    break;
                }
                Err(SsiError::Budget(_)) if capped => {
                    decided = false;
                    break;
                }
                Err(e) => {
                    budget.charge(shell_budget.used())?;
                    return Err(e);
                }
            }
        }
        budget.charge(shell_budget.used())?;
        if !decided {
            return Ok(None);
        }
        Ok(Some((u, depth)))
    }

    /// The seeds on the pieces' edges, in order (module docs).
    fn edges(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let mut out: Vec<Seed> = Vec::new();
        for (surface, (own, other), (ou, ov)) in [
            (0, (pa, pb), (&p.a.uv, &p.b.uv)),
            (1, (pb, pa), (&p.b.uv, &p.a.uv)),
        ] {
            for side in [Side::ULow, Side::UHigh, Side::VLow, Side::VHigh] {
                let (along_u, fixed, range) = match side {
                    Side::ULow => (false, ou.min().x, ivl_v(ou)),
                    Side::UHigh => (false, ou.max().x, ivl_v(ou)),
                    Side::VLow => (true, ou.min().y, ivl_u(ou)),
                    Side::VHigh => (true, ou.max().y, ivl_u(ou)),
                };
                let sys = Iso {
                    curve: *own,
                    along_u,
                    fixed,
                    other: *other,
                };
                let start = [range, ivl_u(ov), ivl_v(ov)];
                for r in solve::roots(&sys, start, self.found.floor(), budget, stop)? {
                    let s = sys.seed(&r, surface, Site::Edge { surface, side });
                    let tol = self.found.tolerance();
                    if let Some(s) = s.filter(|s| !out.iter().any(|o| o.same_as(s, tol))) {
                        out.push(s);
                    }
                }
            }
        }
        Ok(out)
    }

    /// The seeds on the ray from `c` along the first surface's `u` to its piece's edge.
    fn ray(
        &self,
        p: &PiecePair,
        pa: &Patch<'_>,
        pb: &Patch<'_>,
        c: &Critical,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Seed>, SsiError> {
        let [u, v] = [c.uv[0].x, c.uv[0].y];
        let end = p.a.uv.max().x;
        if u.partial_cmp(&end) != Some(core::cmp::Ordering::Less) {
            return Ok(Vec::new());
        }
        let sys = Iso {
            curve: *pa,
            along_u: true,
            fixed: v,
            other: *pb,
        };
        let start = [Ivl::new(u, end), ivl_u(&p.b.uv), ivl_v(&p.b.uv)];
        let mut out = Vec::new();
        for r in solve::roots(&sys, start, self.found.floor(), budget, stop)? {
            out.extend(sys.seed(&r, 0, Site::Ray));
        }
        Ok(out)
    }
}

impl Critical {
    /// Whether it is a touch at the deepest point of a thin lens: a loop of the pair
    /// surrounds it, no deeper than its gap (module docs, "Classified critical points").
    /// When a traced loop surrounds it all the same, that loop leaves the pair, and the
    /// loop is answered instead.
    #[must_use]
    pub const fn lens(&self) -> bool {
        self.lens
    }

    /// Whether a loop can surround it (it is given a ray).
    #[must_use]
    pub fn may_surround(&self) -> bool {
        matches!(
            self.kind,
            CriticalKind::Extremum { crossing: true } | CriticalKind::Degenerate
        )
    }
}

/// A normal cone: an axis and a lower bound of the cosine of its half-angle (positive: the
/// half-angle is under 90 degrees).
struct Cone {
    axis: Vec3,
    cos: f64,
}

impl Cone {
    /// The cone of the normal box `n`: its middle direction, and `(axis . n)_lo / (|axis| |n|)_hi`
    /// rounded down. `None` when that is not positive.
    fn of(n: Vec3<Ivl>) -> Option<Self> {
        let axis = mid(n).normalized()?.as_vec();
        let a = lift(axis);
        let num = dot(a, n);
        let den = Ivl::from(a.norm().hi) * Ivl::from(n.norm().hi);
        if num.lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !den.is_finite() {
            return None;
        }
        let cos = (Ivl::from(num.lo) / Ivl::from(den.hi)).lo;
        (cos > 0.0).then_some(Self { axis, cos })
    }

    /// Whether no direction of this cone is parallel to one of `o` or its opposite: the
    /// angle between the axes (folded to at most 90 degrees) exceeds the sum of the
    /// half-angles, `|cos theta|_hi < (c_a c_b - s_a s_b)_lo` with `s = sqrt(1 - c^2)`
    /// rounded up.
    fn apart_from(&self, o: &Self) -> bool {
        let (a, b) = (lift(self.axis), lift(o.axis));
        let cos_theta = (dot(a, b) / (a.norm() * b.norm())).mag();
        let one = Ivl::from(1.0);
        let (ca, cb) = (Ivl::from(self.cos), Ivl::from(o.cos));
        let sa = (one - ca * ca).sqrt();
        let sb = (one - cb * cb).sqrt();
        let bound = (ca * cb - sa * sb).lo;
        cos_theta.is_finite() && cos_theta < bound
    }
}

/// The pair's piece with the larger box (0 or 1).
fn larger(p: &PiecePair) -> usize {
    usize::from(p.a.bbox.max_length() < p.b.bbox.max_length())
}

/// The two halves of a piece across the uv direction it is longer in, in 3D (by the first
/// partials' magnitudes at its middle; by uv width where they cannot be enclosed). `None`
/// when the middle does not split the side in `f64`.
fn halves(s: &Surface, uv: &Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi, m) = (uv.min(), uv.max(), uv.mid());
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    let speed = Patch::new(s, uv)
        .and_then(|p| p.jet(Ivl::from(m.x), Ivl::from(m.y)))
        .map(|j| (j.su.norm().hi, j.sv.norm().hi))
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .unwrap_or((1.0, 1.0));
    if speed.0 * du >= speed.1 * dv {
        (lo.x < m.x && m.x < hi.x).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y),
                Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y),
            ]
        })
    } else {
        (lo.y < m.y && m.y < hi.y).then(|| {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y),
                Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y),
            ]
        })
    }
    .and_then(|[a, b]| Some([a?, b?]))
}

/// Two directions spanning the plane across `e` (any two, as long as they are independent;
/// the proofs use them as given).
fn across(e: Vec3) -> (Vec3, Vec3) {
    let (x, y, z) = (e.x.abs(), e.y.abs(), e.z.abs());
    let pick = if x <= y && x <= z {
        Vec3::X
    } else if y <= z {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let e1 = e
        .cross(pick)
        .normalized()
        .map_or(pick, scx_num::math::UnitVec3::as_vec);
    (e1, e.cross(e1))
}

/// Whether `π [S_u S_v]` is a regular interval matrix over the jet's box: the projection of
/// the piece onto the plane of `e1`, `e2` is injective (module docs).
fn graph(j: &Jet, e1: Vec3, e2: Vec3) -> bool {
    let (a, b) = (lift(e1), lift(e2));
    let det = dot(a, j.su) * dot(b, j.sv) - dot(a, j.sv) * dot(b, j.su);
    excludes_zero(det)
}

/// The most steps of the valley search ([`descend`]). A bound on a search, not on a proof:
/// a search that stops short proves nothing and the critical solve runs as before.
const DESCENT: usize = 64;

/// The direction from the second piece's box to the first's within the pieces' common
/// tangent plane (`bisector`, the bisector of the axes of their normal cones, taken out),
/// unit; `None` when the boxes lie mostly along it (one piece above the other: the slabs
/// across the normals are the proof there).
fn across_plane(p: &PiecePair, bisector: Vec3) -> Option<Vec3> {
    let d = p.a.bbox.mid() - p.b.bbox.mid();
    let t = d - bisector * d.dot(bisector);
    if t.length_squared() < 0.25 * d.length_squared() {
        return None;
    }
    Some(t.normalized()?.as_vec())
}

/// The most parts [`Survey::apart_by_halving`] tries before leaving a pair to the critical
/// solve.
const APART_NODES: usize = 64;

/// The boxes the critical solve may take on a pair before [`Survey::apart_by_halving`] is
/// tried (module docs, "Apart before the solve"): above all but a few solves of a pair that
/// crosses (5 of about 1,300 in the survey tests take more), far below a sweep to the
/// resolution (thousands to hundreds of thousands).
const TRIAL: u64 = 256;

/// The most boxes the critical solve outside a flat valley's box may take (module docs, "Flat
/// contacts"): past it the valley's refusal stands. An isolated contact of order 4 in a pair of
/// Bézier pieces takes about 6000; a line of such contacts sweeps along the line to the
/// resolution, which no box isolates, and would take the caller's whole budget.
const CONFINE: u64 = 1 << 14;

/// Steps in a row that may fail to halve the residual before [`descend`] stops.
const PATIENCE: usize = 3;

/// Gauss-Newton on the critical system from the middle of `start`, with a Levenberg term
/// of `1e-12` of the normal matrix's largest diagonal entry (the Jacobian is singular along a
/// valley), each step clamped into `start`, until a step leaves the point where it is (to
/// a few ulps), after [`PATIENCE`] steps in a row that fail to halve the residual, or after
/// [`DESCENT`] steps. One unit of the budget per step.
fn descend(
    sys: &Crit<'_>,
    start: &[Ivl; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 4]>, SsiError> {
    let dot4 = |a: [f64; 4], b: [f64; 4]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut x = start.map(Ivl::mid);
    let mut last = f64::INFINITY;
    let mut slow = 0_usize;
    for _ in 0..DESCENT {
        budget.charge(1)?;
        stop.check()?;
        let Some(e) = sys.over(&x.map(Ivl::from)) else {
            return Ok(None);
        };
        let f = e.f.map(Ivl::mid);
        // Near a zero of the system the residual falls by at least half a step (a root of
        // any order up to 4). The first steps from the mid may not, so the search ends only
        // after `PATIENCE` steps in a row that fail to halve it: then it has met the box or a
        // minimum that is not a zero, and the proof judges the point it has.
        let residual = dot4(f, f);
        if residual > 0.5 * last {
            slow += 1;
            if slow >= PATIENCE {
                break;
            }
        } else {
            slow = 0;
        }
        last = last.min(residual);
        let columns = e.columns.map(|c| c.map(Ivl::mid));
        let mut m = columns.map(|ci| columns.map(|cj| dot4(ci, cj)));
        let g = columns.map(|ci| dot4(ci, f));
        let scale = m
            .iter()
            .enumerate()
            .filter_map(|(k, row)| row.get(k).copied())
            .fold(0.0_f64, f64::max);
        if !(scale.is_finite() && scale > 0.0) {
            return Ok(None);
        }
        for (k, row) in m.iter_mut().enumerate() {
            if let Some(d) = row.get_mut(k) {
                *d += 1e-12 * scale;
            }
        }
        let Some(inv) = m.inverse_of_columns() else {
            return Ok(None);
        };
        let mut next = x;
        let mut moved = false;
        for ((n, row), s) in next.iter_mut().zip(inv).zip(start) {
            let old = *n;
            *n = (old - dot4(row, g)).clamp(s.lo, s.hi);
            if !n.is_finite() {
                return Ok(None);
            }
            moved |= (*n - old).abs() > 4.0 * f64::EPSILON * old.abs().max(1.0);
        }
        x = next;
        if !moved {
            break;
        }
    }
    Ok(Some(x))
}

/// Whether box `a` is before box `b`: by their least corners (x, then y, then z), then their
/// greatest.
fn before(a: &Extent3d, b: &Extent3d) -> bool {
    let key = |e: &Extent3d| {
        let (lo, hi) = (e.min(), e.max());
        [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
    };
    key(a)
        .iter()
        .zip(key(b))
        .map(|(x, y)| x.total_cmp(&y))
        .find(|o| o.is_ne())
        .is_some_and(core::cmp::Ordering::is_lt)
}

/// Whether two points are within `tol` of each other (the distance rounded up).
fn within_tol(a: Point3, b: Point3, tol: f64) -> bool {
    let d = lift(a - b);
    d.norm().hi <= tol
}

/// A flat valley's critical system and point, for the box around it ([`Survey::confined`]).
struct Lens<'a, 's> {
    sys: &'a Crit<'s>,
    /// The pair's box in `[u, v, s, t]`.
    start: [Ivl; 4],
    /// The valley's point.
    x: [f64; 4],
    /// The two surfaces' jets there.
    at: (Jet, Jet),
    /// A touch's reach: the square root of the coincidence times the pieces' size.
    reach: f64,
}

impl Lens<'_, '_> {
    /// The box around the point, each side at most the reach in space, clipped to the pair,
    /// and the bound on the height `k . (S_A - S_B)` over it (`k = e1 x e2`) by the mean value
    /// form from the point: at a critical point in it the surfaces differ along `k` alone, so
    /// this bounds the gap there, the depth of any lens in the pair.
    fn depth(&self) -> Option<([Ivl; 4], f64)> {
        let (a, b) = &self.at;
        let lens = [a.su.norm(), a.sv.norm(), b.su.norm(), b.sv.norm()];
        let mut u = self.start;
        for ((ui, &xi), len) in u.iter_mut().zip(&self.x).zip(lens) {
            let r = 0.5 * self.reach / len.hi;
            if !(r.is_finite() && r > 0.0) {
                return None;
            }
            *ui = Ivl::new((xi - r).max(ui.lo), (xi + r).min(ui.hi));
        }
        let k = lift(self.sys.e1).cross(lift(self.sys.e2));
        let (ja, jb) = self.sys.jets(&u)?;
        let (ca, cb) = self.sys.jets(&self.x.map(Ivl::from))?;
        let mut h = dot(k, ca.p - cb.p).mag();
        for ((d, ui), &xi) in [ja.su, ja.sv, jb.su, jb.sv]
            .into_iter()
            .zip(&u)
            .zip(&self.x)
        {
            let r = Ivl::new(ui.lo - xi, ui.hi - xi).mag();
            h = round_up(h + round_up(dot(k, d).mag() * r));
        }
        h.is_finite().then_some((u, h))
    }
}

/// The boxes of `start` outside `u` (`u` within it): for each coordinate in turn, the parts
/// below and above `u`'s range, over `u`'s ranges in the coordinates before it and `start`'s in
/// those after.
fn shell(start: &[Ivl; 4], u: &[Ivl; 4]) -> Vec<[Ivl; 4]> {
    let mut out = Vec::new();
    for d in 0..4 {
        let (Some(s), Some(w)) = (start.get(d), u.get(d)) else {
            continue;
        };
        for part in [Ivl::new(s.lo, w.lo), Ivl::new(w.hi, s.hi)] {
            if part.hi <= part.lo {
                continue;
            }
            let mut b = *start;
            for (i, bi) in b.iter_mut().enumerate() {
                if i < d {
                    if let Some(&ui) = u.get(i) {
                        *bi = ui;
                    }
                } else if i == d {
                    *bi = part;
                }
            }
            out.push(b);
        }
    }
    out
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// The patches of `p`, their normal cones, and whether the cones are apart (the normals are
/// nowhere parallel): `None` where a patch, its jet or a cone is not bounded.
fn cones<'s>(
    [sa, sb]: [&'s Surface; 2],
    p: &PiecePair,
) -> Option<(Patch<'s>, Patch<'s>, [Cone; 2], bool)> {
    let (pa, pb) = (Patch::new(sa, &p.a.uv)?, Patch::new(sb, &p.b.uv)?);
    let ja = pa.jet(ivl_u(&p.a.uv), ivl_v(&p.a.uv))?;
    let jb = pb.jet(ivl_u(&p.b.uv), ivl_v(&p.b.uv))?;
    let (ca, cb) = (Cone::of(ja.normal())?, Cone::of(jb.normal())?);
    let apart = ca.apart_from(&cb);
    Some((pa, pb, [ca, cb], apart))
}

fn ivl_u(e: &Extent2d) -> Ivl {
    Ivl::new(e.min().x, e.max().x)
}

fn ivl_v(e: &Extent2d) -> Ivl {
    Ivl::new(e.min().y, e.max().y)
}

/// The critical-point system (module docs) over `[u, v, s, t]`.
struct Crit<'s> {
    a: Patch<'s>,
    b: Patch<'s>,
    e1: Vec3,
    e2: Vec3,
}

impl Crit<'_> {
    fn jets(&self, x: &[Ivl; 4]) -> Option<(Jet, Jet)> {
        Some((self.a.jet(x[0], x[1])?, self.b.jet(x[2], x[3])?))
    }
}

impl<'s> System<4> for Crit<'s> {
    type Near<'a>
        = CritNear<'s>
    where
        Self: 'a;

    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let (a, b) = self.jets(x)?;
        Some(crit(&a, &b, self.e1, self.e2))
    }

    fn near(&self, x: &[Ivl; 4]) -> Option<CritNear<'s>> {
        Some(CritNear {
            a: self.a.near(x[0], x[1])?,
            b: self.b.near(x[2], x[3])?,
            e1: self.e1,
            e2: self.e2,
        })
    }
}

/// [`Crit`] expanded at a box's middle.
struct CritNear<'s> {
    a: Near<'s, 2>,
    b: Near<'s, 2>,
    e1: Vec3,
    e2: Vec3,
}

impl solve::Near<4> for CritNear<'_> {
    fn over(&self, x: &[Ivl; 4]) -> Option<Enclosed<4>> {
        let a = self.a.jet(x[0], x[1])?;
        let b = self.b.jet(x[2], x[3])?;
        Some(crit(&a, &b, self.e1, self.e2))
    }
}

/// The critical-point system from the jets of its two surfaces.
fn crit(a: &Jet, b: &Jet, e1: Vec3, e2: Vec3) -> Enclosed<4> {
    let (e1, e2) = (lift(e1), lift(e2));
    let n = a.normal();
    let nu = a.suu.cross(a.sv) + a.su.cross(a.suv);
    let nv = a.suv.cross(a.sv) + a.su.cross(a.svv);
    let d = a.p - b.p;
    let zero = Ivl::from(0.0);
    let f = [dot(e1, d), dot(e2, d), dot(n, b.su), dot(n, b.sv)];
    let columns = [
        [dot(e1, a.su), dot(e2, a.su), dot(nu, b.su), dot(nu, b.sv)],
        [dot(e1, a.sv), dot(e2, a.sv), dot(nv, b.su), dot(nv, b.sv)],
        [
            zero - dot(e1, b.su),
            zero - dot(e2, b.su),
            dot(n, b.suu),
            dot(n, b.suv),
        ],
        [
            zero - dot(e1, b.sv),
            zero - dot(e2, b.sv),
            dot(n, b.suv),
            dot(n, b.svv),
        ],
    ];
    Enclosed {
        f,
        columns,
        size: a.size().max(b.size()),
        at: a.mid(),
    }
}

/// The relative form `Q = L_A - C^T L_B C` (`[q11, q12, q22]`) over the jets' boxes, in the
/// first surface's uv: both second forms along `N_A`, with `C = (π J_B)^-1 (π J_A)` the map
/// from the first surface's uv to the second's through the projection along `e1 x e2`.
fn relative_form(a: &Jet, b: &Jet, e1: Vec3<Ivl>, e2: Vec3<Ivl>) -> [Ivl; 3] {
    let n = a.normal();
    let la = [dot(n, a.suu), dot(n, a.suv), dot(n, a.svv)];
    let lb = [dot(n, b.suu), dot(n, b.suv), dot(n, b.svv)];
    let pa = [
        [dot(e1, a.su), dot(e1, a.sv)],
        [dot(e2, a.su), dot(e2, a.sv)],
    ];
    let pb = [
        [dot(e1, b.su), dot(e1, b.sv)],
        [dot(e2, b.su), dot(e2, b.sv)],
    ];
    let det_b = pb[0][0] * pb[1][1] - pb[0][1] * pb[1][0];
    let inv_b = [
        [pb[1][1] / det_b, Ivl::from(0.0) - pb[0][1] / det_b],
        [Ivl::from(0.0) - pb[1][0] / det_b, pb[0][0] / det_b],
    ];
    // C = inv_b pa, then Q = L_A - C^T L_B C, entry by entry.
    let [[i00, i01], [i10, i11]] = inv_b;
    let [[a00, a01], [a10, a11]] = pa;
    let [c00, c01] = [i00 * a00 + i01 * a10, i00 * a01 + i01 * a11];
    let [c10, c11] = [i10 * a00 + i11 * a10, i10 * a01 + i11 * a11];
    let [l0, l1, l2] = lb;
    let [lc00, lc01] = [l0 * c00 + l1 * c10, l0 * c01 + l1 * c11];
    let [lc10, lc11] = [l1 * c00 + l2 * c10, l1 * c01 + l2 * c11];
    let [la0, la1, la2] = la;
    [
        la0 - (c00 * lc00 + c10 * lc10),
        la1 - (c00 * lc01 + c10 * lc11),
        la2 - (c01 * lc01 + c11 * lc11),
    ]
}

/// The kind of a proved root of the critical system, from the jets over its tight box;
/// `None` when they cannot be enclosed there.
fn classify(sys: &Crit<'_>, r: &ProvedRoot<4>, tol: f64) -> Option<Critical> {
    let (a, b) = sys.jets(&r.root)?;
    let (e1, e2) = (lift(sys.e1), lift(sys.e2));
    let n = a.normal();
    let k = e1.cross(e2);
    let kn = dot(k, n);
    let d = a.p - b.p;
    let gap = d.norm();
    let height = dot(k, d);
    let [q11, q12, q22] = relative_form(&a, &b, e1, e2);
    let det = q11 * q22 - q12 * q12;
    // The height's Hessian is Q / (k . N_A): its first entry's sign is q11's times kn's.
    let h11 = q11 * kn;
    let contact = gap.lo <= tol;
    let mut lens = false;
    let kind = if det.lo > 0.0 {
        let max = h11.hi < 0.0;
        let min = h11.lo > 0.0;
        let above = height.lo > 0.0;
        let below = height.hi < 0.0;
        let crossing = !((max && below) || (min && above));
        // A contact is a touch however wide a loop around it is (04 11-30, SS4 thin lens):
        // a loop of the pair surrounding it (a maximum proved above 0, a minimum proved
        // below) bounds a lens no deeper than the gap, the height's extreme over the lens.
        // Both pieces are graphs across `k`, so the offset along `k` between them is
        // `height / |k|`, extreme inside the loop at a point of collinear normals; the pair
        // has only this one, and there the points differ along `k` alone, so the extreme
        // offset is the gap. No point of the lens is farther from the other surface than
        // its offset. A gap within `tol` on the other side, or of a sign not proved, is a
        // touch (§4.6).
        lens = contact && ((max && above) || (min && below));
        if contact {
            CriticalKind::Touch
        } else {
            CriticalKind::Extremum { crossing }
        }
    } else if det.hi < 0.0 {
        if contact {
            CriticalKind::Node
        } else {
            CriticalKind::Saddle
        }
    } else if contact {
        CriticalKind::Singular(SingularKind::DegenerateForm)
    } else {
        CriticalKind::Degenerate
    };
    let m = r.root.map(Ivl::mid);
    let (pa_at, pb_at) = (a.mid(), b.mid());
    Some(Critical {
        point: pa_at + (pb_at - pa_at) * 0.5,
        uv: [Point2::new(m[0], m[1]), Point2::new(m[2], m[3])],
        gap: Length::from_mm(round_up(gap.hi)),
        kind,
        ray: Vec::new(),
        enclosure: r.root,
        lens,
    })
}

/// A line of constant `v` (`along_u`) or `u` on one patch, against another: three equations
/// `S(tau) - S_o(s, t) = 0` over `[tau, s, t]`.
struct Iso<'s> {
    curve: Patch<'s>,
    along_u: bool,
    fixed: f64,
    other: Patch<'s>,
}

impl Iso<'_> {
    fn curve_jet(&self, tau: Ivl) -> Option<Jet1> {
        let f = Ivl::from(self.fixed);
        if self.along_u {
            self.curve.jet1(tau, f)
        } else {
            self.curve.jet1(f, tau)
        }
    }

    /// The seed of a root; `surface` is the curve's (0 or 1). `None` when the jets cannot
    /// be enclosed at it.
    fn seed(&self, r: &ProvedRoot<3>, surface: usize, site: Site) -> Option<Seed> {
        let m = r.root.map(Ivl::mid);
        let point = self.curve_jet(Ivl::from(m[0]))?.mid();
        let f = Ivl::from(self.fixed);
        let own = if self.along_u {
            [r.root[0], f]
        } else {
            [f, r.root[0]]
        };
        let theirs = [r.root[1], r.root[2]];
        let pt = |x: [Ivl; 2]| Point2::new(x[0].mid(), x[1].mid());
        let (uv, enclosure) = if surface == 0 {
            ([pt(own), pt(theirs)], [own, theirs])
        } else {
            ([pt(theirs), pt(own)], [theirs, own])
        };
        Some(Seed {
            point,
            uv,
            site,
            enclosure,
        })
    }
}

impl<'s> System<3> for Iso<'s> {
    type Near<'a>
        = IsoNear<'s>
    where
        Self: 'a;

    fn over(&self, x: &[Ivl; 3]) -> Option<Enclosed<3>> {
        let c = self.curve_jet(x[0])?;
        let o = self.other.jet1(x[1], x[2])?;
        Some(iso(&c, &o, self.along_u))
    }

    fn near(&self, x: &[Ivl; 3]) -> Option<IsoNear<'s>> {
        let f = Ivl::from(self.fixed);
        let (u, v) = if self.along_u { (x[0], f) } else { (f, x[0]) };
        Some(IsoNear {
            curve: self.curve.near(u, v)?,
            along_u: self.along_u,
            fixed: f,
            other: self.other.near(x[1], x[2])?,
        })
    }
}

/// [`Iso`] expanded at a box's middle (the line's fixed parameter stays one point).
struct IsoNear<'s> {
    curve: Near<'s, 1>,
    along_u: bool,
    fixed: Ivl,
    other: Near<'s, 1>,
}

impl solve::Near<3> for IsoNear<'_> {
    fn over(&self, x: &[Ivl; 3]) -> Option<Enclosed<3>> {
        let c = if self.along_u {
            self.curve.jet1(x[0], self.fixed)?
        } else {
            self.curve.jet1(self.fixed, x[0])?
        };
        let o = self.other.jet1(x[1], x[2])?;
        Some(iso(&c, &o, self.along_u))
    }
}

/// The line-against-patch system from the line's and the patch's first partials.
fn iso(c: &Jet1, o: &Jet1, along_u: bool) -> Enclosed<3> {
    let ct = if along_u { c.su } else { c.sv };
    let d = c.p - o.p;
    let zero = Ivl::from(0.0);
    let neg = |v: Vec3<Ivl>| [zero - v.x, zero - v.y, zero - v.z];
    Enclosed {
        f: [d.x, d.y, d.z],
        columns: [[ct.x, ct.y, ct.z], neg(o.su), neg(o.sv)],
        size: c.size().max(o.size()),
        at: c.mid(),
    }
}
