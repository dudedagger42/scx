// Written for solidcorex. Apache-2.0.
//! Faces crossing (research 74 §3.3, tasks `CF3` and `CF4`): under
//! [`Scope::Full`](crate::Scope), two faces of one body whose intersection runs into both
//! further than coincidence.
//!
//! **Which pairs.** Each face's box ([`Face::bounding_box`], grown by its accuracy and the
//! resolution) against the box tree ([`Brep::faces_meeting`]); every pair whose boxes meet
//! is asked once, the lower id first.
//!
//! **The contact classifier first** (74 F8). Each edge the pair shares, with one fin on
//! each, is read by CK3's leaving test ([`fold`]): faces that leave it in directions apart
//! (a crease or a smooth joint) meet along it; a fold whose bends part separates at second
//! order; a fold whose bends tie is [`Undecided::FacesTangent`], and the pair is not
//! searched. A tangent joint (a blend on its support) is so decided from the edge alone.
//!
//! **The intersection** is `scx_ssi::analytic::intersect` over the faces' uv boxes at the
//! pair's coincidence `allowed = coincident(res, acc_a, acc_b)`, the tolerance every
//! operation intersects these faces to. A pair with a NURBS or procedural face, or one the
//! closed forms answer [`Closed::General`] for, goes to `scx_ssi::general::intersect` over
//! the same boxes at the same tolerance (task `CF4`), asking each branch's certificate for
//! [`WITHIN`]` allowed`. Its refusals are [`Undecided::SsiRefused`] with the cause, its
//! budget [`Why::Exhausted`]; an empty answer is its proof that the faces do not meet.
//! Tangent curves and points (the SSI's strip rule: surfaces that part by no more than the
//! tolerance between two crossings are one tangent piece), transversal points (a crossing
//! no longer than the tolerance) and the general method's touches are contacts, not
//! crossings.
//!
//! **Rim strips.** The general method resolves crossings inside its boxes, not ones along
//! their rims, and two adjacent faces meet exactly along a rim. So each face's box is first
//! cut by a strip at each side (a certified bound on the speed over the box, from
//! [`Surface::along`], turns an image width into a uv one). A point of the face in a strip
//! reaches the region's boundary within the strip's image along the iso-line to the side.
//! Where that boundary is a curve edge, it lies within the strip's width plus the face's
//! accuracy (the edge's distance from its pcurve) of an edge. So on a pair that shares an
//! edge the faces part from at second order (a smooth joint, [`Fold::Apart`], or a fold
//! whose bends part) the strip is cut **wide**,
//! `allowed - acc`: every point in it has `sd` at most `allowed`, and nothing there
//! crosses (row `PF81`: such faces are otherwise searched along their whole common rim,
//! where they part more slowly than the tolerance resolves). Other pairs cut every strip
//! narrow, since a wider cut only moves the search's cell edges there. A side
//! a collapsed edge's point or a seam comes within the wide strip of is cut **narrow**,
//! [`RIM`]` allowed / 3`, and kept whole where one comes within that. The exception is a
//! seam running from side to side no wider across than the other direction's narrow strip
//! (a cylinder's or cone's): a point of a narrow strip reaching it first is within
//! `2 RIM allowed / 3` along it of its end, a vertex of curve edges, so its `sd` is at most
//! `RIM allowed`, inside the band the verdict leaves to [`Why::AtAllowance`]. A side is also
//! kept whole on a face with no loop and across a closed direction the box spans a whole
//! period of, where the box is cut to one period (it is an outward enclosure, longer by its
//! rounding). A face wholly in its strips has nothing deeper to cross with.
//!
//! **A traced branch is a fitted curve**, within its certificate's `c` of the true
//! intersection at every parameter (parametric Krawczyk, rounding included). Its points are
//! scored as the closed forms' are, and each piece's bracket is widened by its claim `3 c`
//! both ways: the true point `q` near a fitted point `p` lies within `c` of it, `p` lies
//! within `c` of each surface (`q` is on both), so `p`'s foot is within `2 c` of `q` and
//! `min(sd_a, sd_b)` differs between them by at most `3 c`. The search settles a bracket at
//! the allowance once it is within [`NEAR`]` allowed` plus twice the largest claim, the
//! width the certificate leaves.
//!
//! **Depth.** The intersection's points are scored by `f(p) = min(sd_a(p), sd_b(p))`, `sd`
//! the signed distance in space from `p` to the face's boundary edges (positive inside the
//! face, by [`Face::contains_uv`] at `p`'s foot): a curve that runs into both faces past
//! `allowed` is a crossing; one that leaves either face is not. The depth is the largest
//! `f` over the transversal curves, bracketed by a best-first search over pieces of each
//! curve: a piece's lower bound is `f` at its middle, its upper bound that plus the
//! farthest the piece's certified box reaches from the middle (`f` is 1-Lipschitz, up to
//! the curve's distance from the surfaces at the point, added). A piece that bound would
//! cut is also bounded by its one-sided Hausdorff distance to the boundary edge found
//! nearest its middle on either face (`scx_surface::curve_curve_gap`): no point lies
//! further from a face's boundary than from one of its edges, so a crossing that runs
//! beside an edge at the allowance is decided whole, not cut to the allowance's length. A
//! middle farther from every edge of a face than the width left to [`Why::AtAllowance`]
//! reaches past the allowance asks none of them, where its side of that face is decided and
//! its foot lies within half the allowance: the distance would settle nothing, and cutting
//! the piece does. Where cutting would not either, the distance still orders the search.
//! Each edge distance is `scx_surface::point_curve_gap`'s bracket, edges taken nearest box
//! first and skipped once their box is past the nearest distance found. The spans of a curve that follow an edge
//! the pair shares are not scored: there the faces meet along their common boundary, and
//! whether that edge lies on both faces is the gap check's question (`CF2a`). A traced branch
//! that stops short of the edge's end is cut over the part both cover, and scored past it.
//! A closed edge and a closed branch each start where they were cut, and are followed over
//! each other's starts.
//!
//! **Coincident surfaces** (two planes, two equal spheres, one cylinder): the faces cross
//! where one face's boundary runs inside the other, so each face's edges that the pair does
//! not share are scored against the other face's `sd`. Two faces of one surface whose
//! boundaries are all shared are one region or its complement (two lunes of a sphere): the
//! complement when the classifier found them leaving a shared edge apart, and then clean;
//! else undecided ([`Why::Enclosure`]).
//!
//! **The short-cut in uv** (task `CF3b`) comes before the search and settles a pair only
//! when it proves every item scores within the allowance; otherwise the search runs on
//! every item as if it had not been tried, so a pair it does not settle gets the same
//! verdict and bracket. An item is scored against the faces whose `sd` bounds it (both for
//! an intersection curve, the other face for a boundary edge). Each end of the item that
//! lies within the allowance of a boundary end of such a face is cut off as far as every
//! point of the piece cut stays within the allowance of that boundary point: `sd` is no
//! more than the distance to any boundary point. The rest is cut into cells (at most
//! [`UV_CELLS`] an item) and each cell read in the face's uv by
//! [`Face::side_of_cell`]; a cell outside one such face scores at most zero there. A
//! plane's cell is the item's box projected on the plane's frame: the feet themselves,
//! so a cell outside the face is `sd` below zero by its definition. On one surface in one
//! parameterization (the two faces' surfaces equal) a boundary edge's cell is its
//! pcurve's: each pcurve point lies outside the other face, and the edge lies within its
//! use's bound of it (at most the face's accuracy, so within the allowance), which `sd`
//! being 1-Lipschitz carries. A traced branch's cell on face `k` is its own pcurve's
//! there, when the pcurve's residual `r_k` plus the branch's claim is within the
//! allowance: each pcurve point outside the face lies within `r_k` of the branch and so
//! within `r_k + 3 c` of the true crossing. An item's end cut and plane cells take its
//! claim off the allowance too. A cell inside, or one still near the boundary at the cap,
//! sends the pair to the search.
//!
//! **Verdict** (74 R2): a lower bound past `allowed` is [`Finding::FacesCross`] with its
//! witness; an upper bound within it is clean; a bracket that closes to within
//! [`NEAR`]` allowed` still holding it is [`Why::AtAllowance`]; a piece that cannot be cut
//! finer is [`Why::Precision`]; a share of the budget spent, or [`PIECES`] pieces held, is
//! [`Why::Exhausted`].
//!
//! **Budget** (74 R6): each pair in order gets an equal share of what is left; each piece
//! scored costs one unit and the foot and edge searches inside it charge their own.

use core::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap};

use scx_bodyq::{BodyqError, face_uv};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, UseGeom, UvSide};
use scx_curve::{Curve, Curve2, CurveError, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_ssi::general::{self, Branch, CurveBound, OnSurface, Traced};
use scx_surface::{
    Aim, Bracket, Closed, GapError, Short, Surface, curve_curve_gap, point_curve_gap,
};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR};
use crate::{Fold, fold};

/// The most pieces one pair's search holds: past it the pair is undecided
/// ([`Why::Exhausted`]), as if its share had run out. A curve that runs along another
/// face's boundary without sharing its edge keeps `f` near zero over its whole length and
/// would otherwise be cut to the allowance (lengths over `2^16` allowances).
pub(crate) const PIECES: usize = 1 << 16;

/// The samples of a shared edge that must lie on an intersection curve for the curve to be
/// taken to follow the edge there.
const FOLLOW_SAMPLES: usize = 9;

/// The most uv cells one item is cut into by the short-cut in uv before the pair goes to
/// the search in space.
const UV_CELLS: usize = 64;

/// The share of the allowance a traced branch's certificate is asked for
/// (`general::intersect`'s `within`). A branch's claim is three times what its certificate
/// states, so at this share an exact certificate leaves the bracket `3/8` of the
/// allowance wide either way: a crossing at a tenth of the allowance is still proved
/// clean and one at twice it still found.
pub(crate) const WITHIN: f64 = 1.0 / 16.0;

/// Three times the width of the narrow rim strips (beside a seam or a collapsed point) the
/// general intersector is not asked about, as a share of the allowance (module doc):
/// [`NEAR`], the width the verdict already leaves to [`Why::AtAllowance`].
pub(crate) const RIM: f64 = NEAR;

/// Every crossing of two faces of `body` (see the module doc). Never a false finding, and
/// never an error but the stop.
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    run_pairs(body, &pairs(body), budget, stop)
}

/// The crossings of the given pairs of faces of `body`, each asked as [`run`] asks it (the
/// lower id first), in the order given; a pair naming a face the body lacks is skipped.
pub(crate) fn run_pairs(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found {
        list: Vec::new(),
        undecided: Vec::new(),
    };
    let n = pairs.len();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (a, b) = (a.min(b), a.max(b));
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        pair(body, fa, fb, &mut sub, stop, &mut out)?;
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// The pairs whose boxes meet, and every pair with a face that has no box, each once, the
/// lower id first, in order.
fn pairs(body: &Brep) -> Vec<(FaceId, FaceId)> {
    let mut set = BTreeSet::new();
    let mut unboxed = Vec::new();
    for a in body.faces() {
        let Some(bx) = a.bounding_box() else {
            unboxed.push(a.id());
            continue;
        };
        for b in body.faces_meeting(bx) {
            let (x, y) = (a.id(), b.id());
            if x != y {
                set.insert((x.min(y), x.max(y)));
            }
        }
    }
    for (i, &x) in unboxed.iter().enumerate() {
        for &y in unboxed.iter().skip(i + 1) {
            set.insert((x.min(y), x.max(y)));
        }
    }
    set.into_iter().collect()
}

/// A boundary edge of a face: its curve, interval and certified box, and its pcurve on the
/// face (over the same interval).
struct Bound<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    bx: [Ivl; 3],
    uv: Option<&'a Curve2>,
}

/// Whether `e` is a seam of `face`: used more than once, by this face alone. A sheet's free edge,
/// used once, bounds it.
fn seam(e: Edge<'_>, face: Face<'_>) -> bool {
    e.fins().len() > 1 && e.uses().all(|w| w.face().id() == face.id())
}

/// The face's boundary edges: every edge with a curve that is not a [`seam`], each once.
/// `None` when one cannot be enclosed.
fn bounds(face: Face<'_>) -> Option<Vec<Bound<'_>>> {
    let mut out: Vec<Bound<'_>> = Vec::new();
    for l in face.loops() {
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if out.iter().any(|b| b.edge == e.id()) || seam(e, face) {
                continue;
            }
            let p = curve.enclose_over(interval.min(), interval.max());
            let bx = [p.x, p.y, p.z];
            if !bx.iter().all(|c| c.is_finite()) {
                return None;
            }
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            };
            out.push(Bound {
                edge: e.id(),
                curve,
                over: *interval,
                bx,
                uv,
            });
        }
    }
    Some(out)
}

/// Whether a face is one `scx_ssi::analytic` takes.
const fn analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// The pair `(a, b)`, `a` the lower id.
fn pair(
    body: &Brep,
    a: Face<'_>,
    b: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let (ia, ib) = (a.id(), b.id());
    let accs = [a, b].map(|f| f.accuracy().unwrap_or(Accuracy::ZERO));
    let res = body.resolution();
    let allowed = coincident(res, accs[0], accs[1]).mm();
    let open = |why| Undecided::FacesCross {
        a: ia,
        b: ib,
        depth: whole(),
        allowed: Length::from_mm(allowed),
        why,
    };
    let (Some(ea), Some(eb), Some(ba), Some(bb)) = (a.uv_box(), b.uv_box(), bounds(a), bounds(b))
    else {
        out.undecided.push(open(Why::Enclosure));
        return Ok(());
    };
    // The contact classifier on each edge the pair shares.
    let zone = res.zone().mm();
    let shared: Vec<EdgeId> = ba
        .iter()
        .filter(|x| bb.iter().any(|y| y.edge == x.edge))
        .map(|x| x.edge)
        .collect();
    let mut apart = false;
    // A shared edge the faces part from slowly (module doc, rim strips).
    let mut slow = false;
    for &e in &shared {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        if edge.fins().len() != 2 {
            continue;
        }
        match fold(edge, zone) {
            Some(Fold::Apart { smooth }) => {
                apart = true;
                slow |= smooth;
            }
            Some(Fold::Parted) => slow = true,
            Some(Fold::Tied) | None => {
                out.undecided.push(Undecided::FacesTangent {
                    a: ia,
                    b: ib,
                    edge: e,
                });
                return Ok(());
            }
        }
    }
    // The closed-form intersection: one unit.
    if budget.charge(1).is_err() {
        out.undecided.push(open(Why::Exhausted));
        return Ok(());
    }
    let closed = if analytic(a.surface()) && analytic(b.surface()) {
        match analytic::intersect(a.surface(), &ea, b.surface(), &eb, accs, res) {
            // Partly one surface (an extrusion partly in a plane): the traced answer reads
            // its crossings and its coincidence together.
            Closed::Solved(Intersection::Mixed { .. }) => None,
            Closed::Solved(x) => Some(x),
            _ => None,
        }
    } else {
        None
    };
    let traced = if closed.is_some() {
        None
    } else {
        let within = Length::from_mm(allowed * WITHIN);
        // The rim strips (module doc): two units, one a face.
        if budget.charge(2).is_err() {
            out.undecided.push(open(Why::Exhausted));
            return Ok(());
        }
        let narrow = allowed * RIM / 3.0;
        // Wide strips only beside a slow parting, where the faces part too slowly for the
        // search to separate them at the narrow strip's rim (module doc).
        let wide = accs.map(|acc| {
            if slow {
                allowed - acc.length().mm()
            } else {
                narrow
            }
        });
        let (Some(ea), Some(eb)) = (inner(a, ea, narrow, wide[0]), inner(b, eb, narrow, wide[1]))
        else {
            // A face wholly within its strips scores within them everywhere.
            return Ok(());
        };
        let t = general::intersect(
            a.surface(),
            &ea,
            b.surface(),
            &eb,
            accs,
            res,
            within,
            budget,
            stop,
        );
        match t {
            Ok(t) => Some(t),
            Err(SsiError::Stopped) => return Err(CheckError::Cancelled),
            Err(SsiError::Budget(_)) => {
                out.undecided.push(open(Why::Exhausted));
                return Ok(());
            }
            Err(cause) => {
                out.undecided.push(Undecided::SsiRefused {
                    a: ia,
                    b: ib,
                    cause,
                });
                return Ok(());
            }
        }
    };
    // A crossing branch's 3D curve, as the curve kind the scores read, with its distance from
    // the intersection. A contact's bound is of the surfaces alone, and cannot widen a score.
    let fitted: Vec<(Curve, &Branch, Length)> =
        traced.as_ref().map_or_else(Vec::new, |t: &Traced| {
            t.branches
                .iter()
                .filter_map(|b| match b.certificate.curve {
                    CurveBound::ToIntersection(d) => Some((Curve::Nurbs(b.curve.clone()), b, d)),
                    CurveBound::ToSurfaces(_) => None,
                })
                .collect()
        });
    // A closed form's curve stands off only where it answers a near pair.
    let off = match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            curves.iter().map(|c| claim_of(c.near)).fold(0.0, f64::max)
        }
        _ => 0.0,
    };
    let claims = fitted.iter().map(|(_, _, c)| claim_of(*c));
    let pair = Pair {
        body,
        faces: [a, b],
        bounds: [ba, bb],
        caps: [a, b].map(span_of),
        width: (NEAR * allowed * 0.25).max(f64::MIN_POSITIVE),
        allowed,
        settles: settles(allowed, claims.fold(off, f64::max)),
    };
    let shared_bounds: Vec<&Bound<'_>> = pair.bounds[0]
        .iter()
        .filter(|x| shared.contains(&x.edge))
        .collect();
    let mut items: Vec<Item<'_>> = Vec::new();
    let mut coincident = false;
    match &closed {
        Some(Intersection::Pieces { curves, .. }) => {
            for c in curves.iter().filter(|c| c.contact == Contact::Transversal) {
                let claim = claim_of(c.near);
                let spans = unshared(
                    &c.curve,
                    c.span,
                    &shared_bounds,
                    2.0 * allowed + claim,
                    None,
                    budget,
                    stop,
                );
                for (s0, s1) in match spans {
                    Ok(s) => s,
                    Err(h) => return halt(h, open, out),
                } {
                    items.push(Item {
                        claim,
                        ..Item::on(&c.curve, s0, s1)
                    });
                }
            }
        }
        Some(Intersection::Coincident(_)) => coincident = true,
        _ => {}
    }
    for (curve, br, c) in &fitted {
        let claim = claim_of(*c);
        let tol = 2.0 * allowed + claim;
        let spans = unshared(
            curve,
            br.curve.domain(),
            &shared_bounds,
            tol,
            Some(allowed - claim),
            budget,
            stop,
        );
        let residual = br.certificate.on_surface.map(|o| match o {
            OnSurface::Exact => 0.0,
            OnSurface::Within(r) => r.mm(),
        });
        for (s0, s1) in match spans {
            Ok(s) => s,
            Err(h) => return halt(h, open, out),
        } {
            items.push(Item {
                claim,
                branch: Some((&br.pcurves, residual)),
                ..Item::on(curve, s0, s1)
            });
        }
    }
    if let Some(t) = &traced {
        coincident |= !t.coincident.is_empty();
    }
    if coincident {
        let before = items.len();
        for (k, other) in [(0, 1), (1, 0)] {
            let mine = pair.bounds.get(k).map_or(&[][..], |v| &v[..]);
            for bd in mine.iter().filter(|x| !shared.contains(&x.edge)) {
                items.push(Item {
                    target: Target::Against(other),
                    uv: bd.uv,
                    ..Item::on(bd.curve, bd.over.min(), bd.over.max())
                });
            }
        }
        if items.len() == before && !apart {
            // One surface, the same edges bounding both: the faces are one region or
            // its complement, and faces that leave a shared edge apart are not one.
            out.undecided.push(open(Why::Enclosure));
            return Ok(());
        }
    }
    if items.is_empty() {
        return Ok(());
    }
    // The short-cut in uv first; the search in space where it does not settle every item.
    stop.check().map_err(|_| CheckError::Cancelled)?;
    match pair.outside(&items, budget) {
        Ok(true) => return Ok(()),
        Ok(false) => {}
        Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
        Err(Halt::Exhausted) => {
            out.undecided.push(open(Why::Exhausted));
            return Ok(());
        }
        Err(Halt::Enclosure) => {
            out.undecided.push(open(Why::Enclosure));
            return Ok(());
        }
    }
    match pair.search(&items, allowed, budget, stop)? {
        Outcome::Clean => {}
        Outcome::Over { witness, depth } => out.list.push(Finding::FacesCross {
            a: ia,
            b: ib,
            witness,
            depth,
            allowed: Length::from_mm(allowed),
        }),
        Outcome::Open { depth, why } => out.undecided.push(Undecided::FacesCross {
            a: ia,
            b: ib,
            depth,
            allowed: Length::from_mm(allowed),
            why,
        }),
    }
    Ok(())
}

/// What the points of a branch within `c` of the intersection may be off by in their scores:
/// three times that (module doc), rounded up.
fn claim_of(c: Length) -> f64 {
    3.0 * c.mm() * (1.0 + 4.0 * f64::EPSILON)
}

/// The farthest an edge may lie from a piece and its distance still settle the piece, as
/// clean or as [`Why::AtAllowance`]: the width [`Pair::search`] leaves to that verdict past
/// the allowance, rounded up.
fn settles(allowed: f64, claims: f64) -> f64 {
    (allowed + NEAR * allowed + 2.0 * claims) * (1.0 + 8.0 * f64::EPSILON)
}

/// How a side of a face's box is cut (module doc, rim strips).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Cut {
    /// By the wide strip: no seam or collapsed point comes within it.
    Wide,
    /// By the narrow strip only: a seam runs through it from side to side.
    Narrow,
    /// Not at all.
    Whole,
}

/// `uv` less a strip at each side the face's region may be cut at (module doc): `None`
/// when nothing is left (every point of the face lies in a strip). A side is cut by a strip
/// whose image is at most `wide` wide when no seam's pcurve or collapsed edge's point comes
/// within it, by one at most `narrow` wide when a seam runs through that one from side to
/// side no wider across than the other direction's narrow strip, and else kept whole, as
/// it is on a face with no loop and across a closed direction the box spans a whole period
/// of. A strip's width in uv is its image's over a certified bound on the speed `|S_u|` (or
/// `|S_v|`) over `uv` ([`Surface::along`] on the three axes); `uv` whole when that bound is
/// not finite. A sheet's free edge counts as a seam here, which cuts less.
fn inner(face: Face<'_>, uv: Extent2d, narrow: f64, wide: f64) -> Option<Extent2d> {
    let s = face.surface();
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let mut speed = [0.0f64; 2];
    for d in axes {
        let Some(a) = s.along(d, uv) else {
            return Some(uv);
        };
        speed[0] += a.du.mag() * a.du.mag();
        speed[1] += a.dv.mag() * a.dv.mag();
    }
    // Rounded down: a strip's image is never wider than asked.
    let down = 1.0 - 8.0 * f64::EPSILON;
    let width = |w: f64| {
        speed.map(|q| {
            let h = w / q.sqrt() * down;
            if h.is_finite() { h } else { 0.0 }
        })
    };
    let (hn, hw) = (width(narrow), width(wide.max(narrow)));
    let spans = [uv.x_interval(), uv.y_interval()];
    let domain = s.domain();
    // Per direction, how its low and high sides may be cut: never on a face with no loop,
    // nor across a closed direction the box spans a whole period of.
    let start = if face.loops().len() > 0 {
        Cut::Wide
    } else {
        Cut::Whole
    };
    let mut sides = [[start; 2]; 2];
    for (dom, (side, x)) in [domain.u, domain.v]
        .iter()
        .zip(sides.iter_mut().zip(&spans))
    {
        if dom
            .period()
            .is_some_and(|p| x.max() - x.min() >= p * (1.0 - 1e-9))
        {
            *side = [Cut::Whole; 2];
        }
    }
    // The seams' pcurves and the collapsed edges' points narrow the sides whose wide strip
    // they come within, and keep whole those whose narrow strip they come within, but for a
    // seam running from one side to the other of a direction no wider across it than the
    // other direction's narrow strip: a point of a narrow strip of that direction reaching
    // the seam first is within `narrow` of it, the seam point within `2 narrow` of the
    // seam's end in that strip, and that end is a vertex of curve edges (module doc).
    for l in face.loops() {
        for u in l.uses() {
            let (bx, by, ends) = match u.geom() {
                UseGeom::Point(p) => (Ivl::new(p.x, p.x), Ivl::new(p.y, p.y), None),
                UseGeom::Pcurve { curve, interval } => {
                    if !u.edge().uses().all(|w| w.face().id() == face.id()) {
                        continue;
                    }
                    let e = curve.enclose_over(interval.min(), interval.max());
                    let at = |t: f64| curve.point_over(Ivl::new(t, t));
                    (e.x, e.y, Some([at(interval.min()), at(interval.max())]))
                }
            };
            if !(bx.is_finite() && by.is_finite()) {
                return Some(uv);
            }
            let ends = ends.map(|[p, q]| [(p.x, q.x), (p.y, q.y)]);
            let [hn_u, hn_v] = hn;
            let [hw_u, hw_v] = hw;
            let dirs = [(bx, by, hw_u, hn_u, hn_v), (by, bx, hw_v, hn_v, hn_u)];
            for (d, ((side, x), (along, across, w, h, h_across))) in
                sides.iter_mut().zip(&spans).zip(dirs).enumerate()
            {
                let near = |h: f64| [along.lo <= x.min() + h, along.hi >= x.max() - h];
                for (cut, wide_near) in side.iter_mut().zip(near(w)) {
                    if wide_near && *cut == Cut::Wide {
                        *cut = Cut::Narrow;
                    }
                }
                let at_low = |i: Ivl| i.hi <= x.min() + h;
                let at_high = |i: Ivl| i.lo >= x.max() - h;
                let through = ends
                    .and_then(|e| e.get(d).copied())
                    .is_some_and(|(p, q)| (at_low(p) && at_high(q)) || (at_low(q) && at_high(p)));
                if through && across.hi - across.lo <= h_across {
                    continue;
                }
                for (cut, narrow_near) in side.iter_mut().zip(near(h)) {
                    if narrow_near {
                        *cut = Cut::Whole;
                    }
                }
            }
        }
    }
    let mut out = [(0.0, 0.0); 2];
    for (o, ((x, [low, high]), (w, h))) in out
        .iter_mut()
        .zip(spans.iter().zip(sides).zip(hw.into_iter().zip(hn)))
    {
        let by = |c: Cut| match c {
            Cut::Wide => w,
            Cut::Narrow => h,
            Cut::Whole => 0.0,
        };
        let (a, b) = (x.min() + by(low), x.max() - by(high));
        if a > b {
            return None;
        }
        *o = (a, b);
    }
    // The box encloses the loops outward, so a face of a whole turn has one longer than the
    // period by its rounding, past what the surface's NURBS form takes: one period of it has
    // every point of the surface.
    for (o, dom) in out.iter_mut().zip([domain.u, domain.v]) {
        if let Some(p) = dom.period() {
            o.1 = o.1.min(o.0 + p);
        }
    }
    let [(u0, u1), (v0, v1)] = out;
    Extent2d::from_bounds(u0, v0, u1, v1).or(Some(uv))
}

/// Ends the pair on a halt outside the search: the stop is the check's, anything else
/// leaves the pair undecided.
fn halt(h: Halt, open: impl Fn(Why) -> Undecided, out: &mut Found) -> Result<(), CheckError> {
    match h {
        Halt::Cancelled => Err(CheckError::Cancelled),
        Halt::Exhausted => {
            out.undecided.push(open(Why::Exhausted));
            Ok(())
        }
        Halt::Enclosure => {
            out.undecided.push(open(Why::Enclosure));
            Ok(())
        }
    }
}

/// `[0, inf)`: nothing known.
fn whole() -> Bracket {
    Bracket::new(0.0, f64::INFINITY).unwrap_or_else(|| unreachable!())
}

/// The largest side of a face's box: the depth credited to a point of a face with no
/// boundary edge (a whole sphere or torus), from which every point is that deep at least.
fn span_of(f: Face<'_>) -> f64 {
    f.bounding_box()
        .map_or(f64::INFINITY, |b| b.max_dimension())
}

/// The parts of `span` of the intersection curve `c` that follow none of the `shared` edges:
/// an edge is followed where all of its samples lie within `tol` of `c`, over the span of
/// `c`'s parameter their feet run through ([`followed`]).
///
/// A traced branch may stop short of the edge it follows: a rim strip cuts it, far back along
/// it where the strip's side is tangent to the edge (a round's end on the face it leaves). So
/// on one (`reach`, the allowance less the branch's claim) an edge not followed whole is asked
/// again over the part both cover ([`covered`]), and only the branch's span beside that part is
/// cut away. That span's own samples must also lie within `reach` of the edge: a branch that
/// starts and ends at one point of it is not beside it between.
///
/// Both tests sample, at [`FOLLOW_SAMPLES`] evenly spaced parameters: an eighth of the part
/// apart, 5 mm on a 40 mm one, and nothing between them is bounded. A branch that leaves the
/// edge by more than the allowance and is back on it between two neighbours is taken to follow
/// it. Both faces hold the edge, so this takes an edge that is itself off their intersection
/// there: off a surface (the gap check's question), or, on two faces that meet at a small
/// angle, within its accuracy of both and that accuracy over the angle to one side.
fn unshared(
    c: &Curve,
    span: Extent1d,
    shared: &[&Bound<'_>],
    tol: f64,
    reach: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, Halt> {
    let mut left = vec![(span.min(), span.max())];
    let turn = turn(c, tol);
    for bd in shared {
        let whole = (bd.over.min(), bd.over.max());
        let mut on = followed(bd.curve, whole, c, None, tol, budget, stop)?;
        if on.is_none()
            && let Some(reach) = reach
            && let Some(part) = covered(c, span, bd, tol, reach, budget, stop)?
            && let Some(beside) = followed(bd.curve, part, c, None, tol, budget, stop)?
            && followed(c, beside, bd.curve, Some(&bd.over), reach, budget, stop)?.is_some()
        {
            on = Some(beside);
        }
        let Some((lo, hi)) = on else {
            continue;
        };
        if let Some(turn) = turn {
            let k0 = ((span.min() - hi) / turn).floor() as i64;
            let k1 = ((span.max() - lo) / turn).ceil() as i64;
            for k in k0..=k1 {
                let shift = k as f64 * turn;
                left = cut(&left, lo + shift, hi + shift);
            }
        } else {
            left = cut(&left, lo, hi);
        }
    }
    Ok(left)
}

/// The parameter a closed curve comes round in: a circle's or an ellipse's turn, and the domain
/// of a NURBS curve whose ends lie within `tol` of each other. A closed edge and the branch
/// along it start where each was cut, so one's feet on the other pass its ends.
fn turn(c: &Curve, tol: f64) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        Curve::Nurbs(n) => {
            let d = n.domain();
            let gap = (c.point(d.max()) - c.point(d.min())).length();
            (gap <= tol).then_some(d.max() - d.min())
        }
        _ => None,
    }
}

/// The parameter the edge `bd` comes round in, where it is closed: the whole of a closed curve
/// ([`turn`]), its ends within `tol` of each other.
fn round(bd: &Bound<'_>, tol: f64) -> Option<f64> {
    let (a, b) = (bd.over.min(), bd.over.max());
    let met = (bd.curve.point(b) - bd.curve.point(a)).length() <= tol;
    turn(bd.curve, tol).filter(|t| met && 2.0 * (b - a) >= *t)
}

/// The span of `on`'s parameter the feet of `c`'s samples over `[t0, t1]` run through
/// (unwrapped by whole turns on a closed curve, [`turn`]); `None` when one lies further than
/// `tol` from `on` (over `within`).
fn followed(
    c: &Curve,
    (t0, t1): (f64, f64),
    on: &Curve,
    within: Option<&Extent1d>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    let turn = turn(on, tol);
    let mut prev: Option<f64> = None;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..FOLLOW_SAMPLES {
        let mut t = t0 + (t1 - t0) * i as f64 / (FOLLOW_SAMPLES - 1) as f64;
        // Past the end of a closed curve's domain ([`covered`]) it runs on from its start.
        if let Curve::Nurbs(n) = c
            && t > n.domain().max()
        {
            t = (t - n.domain().max() + n.domain().min()).min(n.domain().max());
        }
        let Some(foot) = foot_near(on, within, c.point(t), tol, budget, stop)? else {
            return Ok(None);
        };
        let at = match (prev, turn) {
            (Some(prev), Some(turn)) => {
                prev + (foot - prev + 0.5 * turn).rem_euclid(turn) - 0.5 * turn
            }
            _ => foot,
        };
        prev = Some(at);
        (lo, hi) = (lo.min(at), hi.max(at));
    }
    Ok(Some((lo, hi)))
}

/// The part of the edge `bd` that the traced branch `c` over `span` reaches along: between the
/// edge's ends that lie within `tol` of the branch and the feet of the branch's ends that lie
/// within `reach` of the edge. A closed edge has no ends to stop at: the part is the way round
/// it the branch runs, and may run past its parameter's end. `None` where these are fewer than
/// two points of the edge.
fn covered(
    c: &Curve,
    span: Extent1d,
    bd: &Bound<'_>,
    tol: f64,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, Halt> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut on = 0;
    for s in [span.min(), span.max()] {
        if let Some(t) = foot_near(bd.curve, Some(&bd.over), c.point(s), reach, budget, stop)? {
            (lo, hi) = (lo.min(t), hi.max(t));
            on += 1;
        }
    }
    // Both ends on a closed edge: the branch runs one way round it or the other, as its
    // middle says, and past the edge's own end where that lies between.
    if on == 2
        && let Some(turn) = round(bd, tol)
    {
        let middle = c.point(span.min().midpoint(span.max()));
        let m = foot_near(bd.curve, Some(&bd.over), middle, reach, budget, stop)?;
        return Ok(m.map(|m| {
            if lo <= m && m <= hi {
                (lo, hi)
            } else {
                (hi, lo + turn)
            }
        }));
    }
    // No end of the branch on the edge: it does not stop short along it.
    if lo > hi {
        return Ok(None);
    }
    for t in [bd.over.min(), bd.over.max()] {
        if foot_near(c, Some(&span), bd.curve.point(t), tol, budget, stop)?.is_some() {
            (lo, hi) = (lo.min(t), hi.max(t));
        }
    }
    Ok((lo < hi).then_some((lo, hi)))
}

/// The parameter of `p`'s foot on `on` when it lies within `tol` of `p`. With `within`, the
/// foot is on that part of `on` alone: where the whole curve's lies past it (an analytic edge's
/// curve runs on), the nearer end of the part, which is no closer than the part is. A NURBS
/// curve's foot is its certified search's ([`Curve::invert_within`]), charged to `budget`; an
/// analytic curve's is a closed form and charges nothing.
fn foot_near(
    on: &Curve,
    within: Option<&Extent1d>,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    match on.invert_within(p, within, budget, stop) {
        Ok(inv) => {
            let foot = inv.foot();
            let (at, distance) = match (inv, within) {
                (Inversion::Outside(_), Some(part)) => {
                    let [lo, hi] =
                        [part.min(), part.max()].map(|t| (t, (on.point(t) - p).length()));
                    if hi.1 < lo.1 { hi } else { lo }
                }
                _ => (foot.at, foot.distance),
            };
            Ok((distance <= tol).then_some(at))
        }
        Err(CurveError::Exhausted(_)) => Err(Halt::Exhausted),
        Err(CurveError::Stopped) => Err(Halt::Cancelled),
        Err(_) => Ok(None),
    }
}

/// `parts` less `[lo, hi]`.
fn cut(parts: &[(f64, f64)], lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(parts.len() + 1);
    for &(a, b) in parts {
        if hi <= a || b <= lo {
            out.push((a, b));
            continue;
        }
        if a < lo {
            out.push((a, lo));
        }
        if hi < b {
            out.push((hi, b));
        }
    }
    out
}

/// What a piece's points are scored against.
#[derive(Clone, Copy)]
enum Target {
    /// `min(sd_a, sd_b)`: a point of the intersection.
    Both,
    /// The `sd` of face `k` (0 for `a`, 1 for `b`): a point of the other face's boundary.
    Against(usize),
}

/// A span of a curve to score, and its pcurve where it is a face's boundary edge.
struct Item<'a> {
    curve: &'a Curve,
    s0: f64,
    s1: f64,
    target: Target,
    uv: Option<&'a Curve2>,
    /// How far the true crossing's score may lie from the curve's: zero for an exact
    /// curve, three times its certificate for a traced branch (module doc).
    claim: f64,
    /// A traced branch's pcurves on the two faces and each one's residual against it.
    branch: Option<(&'a [Curve2; 2], [f64; 2])>,
}

impl<'a> Item<'a> {
    /// A span of an exact intersection curve, scored against both faces.
    const fn on(curve: &'a Curve, s0: f64, s1: f64) -> Self {
        Self {
            curve,
            s0,
            s1,
            target: Target::Both,
            uv: None,
            claim: 0.0,
            branch: None,
        }
    }
}

/// Where the short-cut in uv reads a piece of an item in a face's uv.
#[derive(Clone, Copy)]
enum Chart<'a> {
    /// The face is a plane: the feet of the piece's points, its box projected on the
    /// plane's frame.
    Plane(&'a Frame),
    /// Both faces lie on one surface in one parameterization: the piece's pcurve.
    Pcurve(&'a Curve2),
}

impl Chart<'_> {
    /// The uv cell holding the piece `[t0, t1]` of `curve` (of its pcurve on the one
    /// surface); `None` when it cannot be enclosed.
    fn cell(self, curve: &Curve, t0: f64, t1: f64) -> Option<Extent2d> {
        match self {
            Self::Plane(f) => {
                let [x, y, z] = boxed(curve.enclose_over(t0, t1));
                let o = f.origin();
                let d = [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)];
                let dot = |a: Vec3| {
                    let [dx, dy, dz] = d;
                    dx * Ivl::from(a.x) + dy * Ivl::from(a.y) + dz * Ivl::from(a.z)
                };
                let (u, v) = (dot(f.x().as_vec()), dot(f.y().as_vec()));
                // The inverter's own rounding: a few ulps of the coordinates.
                let grow = 16.0
                    * f64::EPSILON
                    * [u.lo, u.hi, v.lo, v.hi, o.x, o.y, o.z]
                        .iter()
                        .fold(1.0, |m: f64, c| m.max(c.abs()));
                Extent2d::from_bounds(u.lo - grow, v.lo - grow, u.hi + grow, v.hi + grow)
            }
            Self::Pcurve(pc) => {
                let c = pc.enclose_over(t0, t1);
                Extent2d::from_bounds(c.x.lo, c.y.lo, c.x.hi, c.y.hi)
            }
        }
    }
}

/// A scored piece, in the search's heap by its upper bound.
struct Piece {
    upper: f64,
    item: usize,
    s0: f64,
    s1: f64,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    // The largest upper bound first; ties by item and start, the lowest first, so the
    // order is the same on every run.
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper
            .total_cmp(&other.upper)
            .then_with(|| other.item.cmp(&self.item))
            .then_with(|| other.s0.total_cmp(&self.s0))
    }
}

/// How a search ended.
enum Outcome {
    Clean,
    Over { witness: Point3, depth: Bracket },
    Open { depth: Bracket, why: Why },
}

/// Why a score could not be had.
#[derive(Clone, Copy)]
enum Halt {
    Exhausted,
    Cancelled,
    Enclosure,
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Exhausted { .. } => Self::Exhausted,
            BodyqError::Cancelled => Self::Cancelled,
            _ => Self::Enclosure,
        }
    }
}

/// The pair's faces, their boundaries and the inner searches' width.
struct Pair<'a> {
    body: &'a Brep,
    faces: [Face<'a>; 2],
    bounds: [Vec<Bound<'a>>; 2],
    caps: [f64; 2],
    width: f64,
    allowed: f64,
    /// [`settles`] at the pair's largest claim.
    settles: f64,
}

impl Pair<'_> {
    /// Whether every item is proved to score no more than the allowance in uv (see the
    /// module doc): its ends within the allowance of a boundary end of a face it is scored
    /// against cut off, and the rest in cells that lie outside such a face. `false` sends
    /// the pair to the search in space. One unit per end cut and per cell asked;
    /// [`Halt::Exhausted`] when the budget runs out.
    fn outside(&self, items: &[Item<'_>], budget: &mut Budget) -> Result<bool, Halt> {
        // Each face's boundary ends: points of its boundary, from which no point lies
        // further inside it than from them.
        let ends: [Vec<[Ivl; 3]>; 2] = self.bounds.each_ref().map(|bs| {
            bs.iter()
                .flat_map(|b| [(b.curve, b.over.min()), (b.curve, b.over.max())])
                .map(|(c, t)| boxed(c.point_over(Ivl::new(t, t))))
                .collect()
        });
        for it in items {
            // The faces whose `sd` bounds the item's score, and their charts.
            let scored: &[usize] = match it.target {
                Target::Both => &[0, 1],
                Target::Against(0) => &[0],
                Target::Against(_) => &[1],
            };
            // The allowance left once the item's claim is taken off it.
            let allowed = self.allowed - it.claim;
            if allowed < 0.0 {
                return Ok(false);
            }
            let mut charts: Vec<(Face<'_>, Chart<'_>)> = Vec::with_capacity(2);
            for &k in scored {
                let Some(&face) = self.faces.get(k) else {
                    return Ok(false);
                };
                let own = it
                    .branch
                    .and_then(|(pcs, r)| Some((pcs.get(k)?, *r.get(k)?)))
                    .filter(|&(_, r)| r <= allowed)
                    .map(|(pc, _)| pc);
                let chart = match (face.surface(), it.uv, own) {
                    (Surface::Plane(p), _, _) => Chart::Plane(p.frame()),
                    (s, Some(pc), _) if self.faces.iter().all(|f| f.surface() == s) => {
                        Chart::Pcurve(pc)
                    }
                    (_, _, Some(pc)) => Chart::Pcurve(pc),
                    _ => continue,
                };
                charts.push((face, chart));
            }
            if charts.is_empty() {
                return Ok(false);
            }
            let near: Vec<[Ivl; 3]> = scored
                .iter()
                .filter_map(|&k| ends.get(k))
                .flatten()
                .copied()
                .collect();
            let s0 = match Self::trim(it.curve, (it.s0, it.s1), true, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s0,
            };
            let s1 = match Self::trim(it.curve, (s0, it.s1), false, &near, allowed, budget)? {
                Some(t) => t,
                None => it.s1,
            };
            if s0 >= s1 {
                continue;
            }
            let mut cells = vec![(s0, s1)];
            let mut asked = 0;
            while let Some((t0, t1)) = cells.pop() {
                if asked == UV_CELLS {
                    return Ok(false);
                }
                asked += 1;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let mut inside = true;
                let mut out = false;
                for (face, chart) in &charts {
                    let side = chart
                        .cell(it.curve, t0, t1)
                        .and_then(|cell| face.side_of_cell(cell));
                    match side {
                        Some(UvSide::Outside) => out = true,
                        Some(UvSide::Inside) => {}
                        Some(UvSide::Near) | None => inside = false,
                    }
                }
                if out {
                    continue;
                }
                let m = 0.5 * (t0 + t1);
                if inside || !(t0 < m && m < t1) {
                    return Ok(false);
                }
                cells.push((m, t1));
                cells.push((t0, m));
            }
        }
        Ok(true)
    }

    /// The end of `span` of `curve` at its start (`from_start`) or its end, when that end
    /// lies within the allowance of one of `ends`: the parameter that cuts off the longest
    /// end piece (halving from the whole span) every point of which lies within the
    /// allowance of that end, and so reaches no further into the face it bounds. One unit
    /// when an end is near. `allowed` is the allowance less the item's claim.
    fn trim(
        curve: &Curve,
        (s0, s1): (f64, f64),
        from_start: bool,
        ends: &[[Ivl; 3]],
        allowed: f64,
        budget: &mut Budget,
    ) -> Result<Option<f64>, Halt> {
        let t = if from_start { s0 } else { s1 };
        let p = boxed(curve.point_over(Ivl::new(t, t)));
        let Some(x) = ends
            .iter()
            .map(|x| (boxes_far(&p, x), x))
            .filter(|(d, _)| *d <= allowed)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| x)
        else {
            return Ok(None);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let mut h = s1 - s0;
        while h > 0.0 {
            let (a, b) = if from_start {
                (s0, s0 + h)
            } else {
                (s1 - h, s1)
            };
            if a.partial_cmp(&b) != Some(Ordering::Less) {
                break;
            }
            if boxes_far(&boxed(curve.enclose_over(a, b)), x) <= allowed {
                return Ok(Some(if from_start { b } else { a }));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The signed distance from `p` to face `k`'s boundary, `p`'s distance from the face's
    /// surface, and the boundary edge found nearest where it may lie near enough to settle
    /// `p`'s piece ([`settles`]).
    fn sd(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        let (Some(face), Some(bounds), Some(&cap)) =
            (self.faces.get(k), self.bounds.get(k), self.caps.get(k))
        else {
            return Err(Halt::Enclosure);
        };
        let foot = face_uv(self.body, face.id(), p, budget, stop)?;
        let mut order: Vec<(f64, usize)> = bounds
            .iter()
            .enumerate()
            .map(|(i, b)| (box_lower(p, &b.bx), i))
            .collect();
        order.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut nearest = None;
        let (mut lo, mut hi) = if bounds.is_empty() {
            (cap, f64::INFINITY)
        } else {
            (f64::INFINITY, f64::INFINITY)
        };
        for (lb, i) in order {
            if lb >= hi {
                // Every edge left is at least `lb` away.
                lo = lo.min(lb);
                break;
            }
            let Some(b) = bounds.get(i) else {
                continue;
            };
            let r = match point_curve_gap(p, b.curve, &b.over, Aim::Width(self.width), budget, stop)
            {
                Ok(r) => r,
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => reached,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => return Err(Halt::Enclosure),
            };
            lo = lo.min(r.lower().max(lb));
            if r.upper() < hi {
                hi = r.upper();
                nearest = Some(i);
            }
        }
        let signed = match foot.side {
            Some(UvSide::Inside) => Ivl::new(lo, hi),
            Some(UvSide::Outside) => Ivl::new(-hi, -lo),
            Some(UvSide::Near) | None => Ivl::new(-hi, hi),
        };
        // `p` lies `lo` or more from every edge, so no edge that far settles its piece; with
        // its side decided and its foot this near, cutting does. Otherwise the edge is asked.
        let cut = matches!(foot.side, Some(UvSide::Inside | UvSide::Outside))
            && 2.0 * foot.gap.mm() <= self.allowed;
        let beside = nearest.filter(|_| !cut || lo <= self.settles);
        Ok((signed, foot.gap.mm(), beside))
    }

    /// The score of `p` for `target`, the slack its Lipschitz bound needs, and each
    /// scored face's boundary edge found nearest, as [`Self::sd`] gives it.
    fn score(
        &self,
        p: Point3,
        target: Target,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, [Option<usize>; 2]), Halt> {
        match target {
            Target::Both => {
                let (sa, ga, na) = self.sd(0, p, budget, stop)?;
                let (sb, gb, nb) = self.sd(1, p, budget, stop)?;
                Ok((
                    Ivl::new(sa.lo.min(sb.lo), sa.hi.min(sb.hi)),
                    2.0 * ga.max(gb),
                    [na, nb],
                ))
            }
            Target::Against(k) => {
                let (s, g, n) = self.sd(k, p, budget, stop)?;
                let mut near = [None; 2];
                if let Some(x) = near.get_mut(k) {
                    *x = n;
                }
                Ok((s, 2.0 * g, near))
            }
        }
    }

    /// An upper bound on the score over the piece `[s0, s1]` of `curve`: no point of it
    /// lies further from face `k`'s boundary than from its edge `near[k]`, so the one-sided
    /// Hausdorff distance from the piece to that edge bounds `sd_k` over the piece. Where the
    /// piece runs beside an edge (a crossing at the allowance) this is the distance to the
    /// edge, not the piece's length; `INFINITY` where it cannot be had. The distance is asked
    /// against the allowance less the item's `claim`, which the caller adds to it, and once
    /// where both faces' nearest is one edge.
    fn beside(
        &self,
        curve: &Curve,
        (s0, s1): (f64, f64),
        near: [Option<usize>; 2],
        claim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Halt> {
        let Some(over) = Extent1d::new(s0, s1) else {
            return Ok(f64::INFINITY);
        };
        // Rounded down, so that the claim added back stays within the allowance. A claim past
        // the allowance settles nothing at any distance.
        let left = (self.allowed - claim) * (1.0 - 4.0 * f64::EPSILON);
        let aim = Aim::Decide {
            allowance: if claim > 0.0 && left > 0.0 {
                left
            } else {
                self.allowed
            },
            width: self.width,
        };
        let mut best = f64::INFINITY;
        let mut asked = None;
        for (k, n) in near.iter().enumerate() {
            let Some(b) = n.and_then(|i| self.bounds.get(k)?.get(i)) else {
                continue;
            };
            if asked.replace(b.edge) == Some(b.edge) {
                continue;
            }
            match curve_curve_gap(curve, &over, b.curve, &b.over, aim, budget, stop) {
                Ok(r)
                | Err(GapError::Undecided {
                    reached: r,
                    why: Short::Precision,
                }) => best = best.min(r.upper()),
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => {}
            }
        }
        Ok(best)
    }

    /// The piece `[s0, s1]` of item `i`: its lower bound and witness, and its upper bound.
    fn piece(
        &self,
        items: &[Item<'_>],
        i: usize,
        s0: f64,
        s1: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Point3, Piece), Halt> {
        let Some(it) = items.get(i) else {
            return Err(Halt::Enclosure);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let m = 0.5 * (s0 + s1);
        let p = it.curve.point(m);
        let (v, slack, near) = self.score(p, it.target, budget, stop)?;
        let q = it.curve.enclose_over(s0, s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return Err(Halt::Enclosure);
        }
        // A traced branch's claim widens both bounds (module doc); zero on exact curves.
        let lower = v.lo - it.claim;
        let mut upper = v.hi + box_far(p, &bx) + slack + it.claim;
        // Only a piece that would be cut asks the finer bound, and only below a finding.
        if upper > self.allowed && lower <= self.allowed {
            let beside = self.beside(it.curve, (s0, s1), near, it.claim, budget, stop)?;
            upper = upper.min(beside + it.claim);
        }
        Ok((
            lower,
            p,
            Piece {
                upper,
                item: i,
                s0,
                s1,
            },
        ))
    }

    /// The largest score over `items`, against `allowed` (see the module doc).
    fn search(
        &self,
        items: &[Item<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let mut heap = BinaryHeap::new();
        // The highest lower bound found, and its point.
        let mut best: Option<(f64, Point3)> = None;
        let floor = |b: Option<(f64, Point3)>| b.map_or(f64::NEG_INFINITY, |x| x.0);
        // The width the certificates leave: twice the largest claim.
        let claims = items.iter().map(|i| i.claim).fold(0.0, f64::max);
        let near = NEAR * allowed + 2.0 * claims;
        let bracket = |lo: f64, hi: f64| {
            let lo = lo.max(0.0);
            Bracket::new(lo, hi.max(lo)).unwrap_or_else(whole)
        };
        let halted = |h: Halt, lo: f64, hi: f64| match h {
            Halt::Cancelled => Err(CheckError::Cancelled),
            Halt::Exhausted => Ok(Outcome::Open {
                depth: bracket(lo, hi),
                why: Why::Exhausted,
            }),
            Halt::Enclosure => Ok(Outcome::Open {
                depth: bracket(lo, f64::INFINITY),
                why: Why::Enclosure,
            }),
        };
        for (i, it) in items.iter().enumerate() {
            match self.piece(items, i, it.s0, it.s1, budget, stop) {
                Ok((lo, p, pc)) => {
                    if lo > floor(best) {
                        best = Some((lo, p));
                    }
                    heap.push(pc);
                }
                Err(h) => return halted(h, floor(best), f64::INFINITY),
            }
        }
        loop {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            let top = heap.peek().map_or(f64::NEG_INFINITY, |p| p.upper);
            if let Some((lo, witness)) = best
                && lo > allowed
            {
                return Ok(Outcome::Over {
                    witness,
                    depth: bracket(lo, top),
                });
            }
            let lo = floor(best);
            if top <= allowed {
                return Ok(Outcome::Clean);
            }
            if top - lo.max(0.0) <= near {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::AtAllowance,
                });
            }
            if heap.len() >= PIECES {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Exhausted,
                });
            }
            let Some(pc) = heap.pop() else {
                return Ok(Outcome::Clean);
            };
            let m = 0.5 * (pc.s0 + pc.s1);
            if !(pc.s0 < m && m < pc.s1) {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Precision,
                });
            }
            for (s0, s1) in [(pc.s0, m), (m, pc.s1)] {
                match self.piece(items, pc.item, s0, s1, budget, stop) {
                    Ok((v, p, next)) => {
                        if v > floor(best) {
                            best = Some((v, p));
                        }
                        heap.push(next);
                    }
                    Err(h) => return halted(h, floor(best), top),
                }
            }
        }
    }
}

/// A point box as three intervals.
fn boxed(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

/// An upper bound on the distance between any point of `a` and any point of `b`.
fn boxes_far(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let far = |x: Ivl, y: Ivl| (x.hi - y.lo).abs().max((y.hi - x.lo).abs());
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [fx, fy, fz] = [far(*ax, *bx), far(*ay, *by), far(*az, *bz)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

/// A lower bound on the distance from `p` to the box `bx`.
fn box_lower(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let gap = |c: f64, i: Ivl| (i.lo - c).max(c - i.hi).max(0.0);
    let [x, y, z] = bx;
    let [gx, gy, gz] = [gap(p.x, *x), gap(p.y, *y), gap(p.z, *z)];
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// An upper bound on the distance from `p` to any point of the box `bx`.
fn box_far(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let far = |c: f64, i: Ivl| (c - i.lo).abs().max((i.hi - c).abs());
    let [x, y, z] = bx;
    let [fx, fy, fz] = [far(p.x, *x), far(p.y, *y), far(p.z, *z)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_num::math::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    /// A full cylinder's box encloses its loops outward, past the period by the rounding: the
    /// box the intersector is asked over is one its NURBS form takes (#24728's shells).
    #[test]
    fn a_whole_turn_is_asked_over_one_period() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let Some(face) = side else {
            panic!("a cylinder has a side")
        };
        let (Some(p), Some(uv)) = (face.surface().domain().u.period(), face.uv_box()) else {
            panic!("a side of a whole turn")
        };
        let long = Extent2d::from_bounds(-1e-14 * p, uv.y_min(), p * (1.0 + 1e-14), uv.y_max());
        let Some(long) = long else {
            panic!("an extent")
        };
        assert!(face.surface().to_nurbs(&long).is_err());
        let cut = inner(face, long, 1e-9, 1e-9);
        assert!(cut.is_some_and(|e| face.surface().to_nurbs(&e).is_ok()));
        assert!(cut.is_some_and(|e| e.x_max() - e.x_min() >= p * (1.0 - 4.0 * f64::EPSILON)));
    }

    /// A point too far from a face's edges for them to settle its piece names none to
    /// measure it against, and a point beside a rim names the rim (#24728's shells, halved
    /// by it).
    #[test]
    fn only_a_point_near_an_edge_names_it() {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)));
        let (Some(side), Some(cap)) = (side, cap) else {
            panic!("a cylinder has a side and a cap")
        };
        let (Some(ba), Some(bb), Some(uv)) = (bounds(side), bounds(cap), side.uv_box()) else {
            panic!("both faces have edges")
        };
        let allowed = 1e-5;
        let pair = Pair {
            body: &body,
            faces: [side, cap],
            bounds: [ba, bb],
            caps: [side, cap].map(span_of),
            width: NEAR * allowed * 0.25,
            allowed,
            settles: settles(allowed, 0.0),
        };
        let near = |v: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let p = side.surface().point(Point2::new(1.0, v));
            pair.sd(0, p, &mut budget, &stop).ok().map(|(_, _, n)| n)
        };
        let (lo, hi) = (uv.y_min(), uv.y_max());
        assert_eq!(near(0.5 * (lo + hi)), Some(None));
        assert_eq!(near(lo + 2.0 * allowed), Some(None));
        assert!(near(lo + 0.5 * allowed).is_some_and(|n| n.is_some()));
        // Just past the allowance an edge still settles its piece, as at the allowance.
        let past = lo + (1.0 + 0.5 * NEAR) * allowed;
        assert!(near(past).is_some_and(|n| n.is_some()));
    }

    /// The first rim of a cylinder and its circle's points by the share of a turn from the
    /// rim's start.
    fn with_rim(check: impl Fn(&mut Bound<'_>, &dyn Fn(f64) -> Point3)) {
        let draft = generate(Kind::Cylinder, 0, 1).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a cylinder is made")
        };
        let rims = body.faces().find_map(bounds);
        let Some(mut rim) = rims.and_then(|r| r.into_iter().next()) else {
            panic!("a cylinder has a rim")
        };
        let (curve, over) = (rim.curve, rim.over);
        check(&mut rim, &|x| {
            curve.point(over.min() + x * (over.max() - over.min()))
        });
    }

    /// `n` quarter turns of the rim `at` gives the points of, from the share `from` of a turn on,
    /// as a rational quadratic: exact, and cut where a traced branch would be.
    fn quarters(at: &dyn Fn(f64) -> Point3, from: f64, n: usize) -> Curve {
        let centre = at(0.0).midpoint(at(0.5));
        let mut points = vec![at(from)];
        let mut knots = vec![0.0; 3];
        for i in 0..n {
            let (p, q) = (at(from + 0.25 * i as f64), at(from + 0.25 * (i + 1) as f64));
            points.extend([p + (q - centre), q]);
            knots.extend([(i + 1) as f64; 2]);
        }
        knots.push(n as f64);
        let weights = (0..points.len()).map(|i| if i % 2 == 0 { 1.0 } else { 0.5_f64.sqrt() });
        let made = KnotVector::new(2, knots).and_then(|k| {
            let points = points.iter().map(|p| [p.x, p.y, p.z]).collect();
            NurbsCurve::new(k, points, Some(weights.collect()))
        });
        let Ok(made) = made else { panic!("an arc") };
        Curve::Nurbs(made.into())
    }

    /// What of `c` follows none of `rim`.
    fn beside(c: &Curve, rim: &Bound<'_>) -> Vec<(f64, f64)> {
        let Curve::Nurbs(n) = c else {
            panic!("a traced curve")
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        unshared(c, n.domain(), &[rim], 1e-7, Some(1e-7), &mut budget, &stop).unwrap_or_default()
    }

    /// The length in the parameter of what is left.
    fn length(left: &[(f64, f64)]) -> f64 {
        left.iter().map(|(a, b)| b - a).sum()
    }

    /// A traced curve cut at a seam is shorter than the edge it follows: none of it is left
    /// to score, and where the edge ends first, the part past the edge's end is (#24728).
    #[test]
    fn a_curve_inside_a_shared_edge_follows_it() {
        with_rim(|rim, at| {
            let c = quarters(at, 0.25, 1);
            assert!(length(&beside(&c, rim)) < 1e-9);
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.375 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let past = beside(&c, rim);
            assert_eq!(past.len(), 1);
            assert!(past.iter().all(|&(a, b)| a > 0.0 && b == 1.0));
        });
    }

    /// A closed edge and the curve along it start at different points: an arc over the edge's
    /// start follows it whole, and so does a closed curve begun anywhere, both where the edge
    /// is a closed NURBS curve too. An edge that runs over a closed curve's start leaves the
    /// rest of that curve to score.
    #[test]
    fn a_curve_over_a_closed_edges_start_follows_it() {
        with_rim(|rim, at| {
            let ring = quarters(at, 0.0, 4);
            let Curve::Nurbs(n) = &ring else {
                panic!("a ring")
            };
            for nurbs in [false, true] {
                let (curve, over) = if nurbs {
                    (&ring, n.domain())
                } else {
                    (rim.curve, rim.over)
                };
                let edge = Bound {
                    curve,
                    over,
                    ..*rim
                };
                for (from, n) in [(-0.1, 1), (0.8, 3), (0.3, 4), (0.0, 4)] {
                    let left = beside(&quarters(at, from, n), &edge);
                    assert!(length(&left) < 1e-6, "{nurbs} {from} {n}: {left:?}");
                }
            }
            let (t0, len) = (rim.over.min(), rim.over.max() - rim.over.min());
            let Some(part) = Extent1d::new(t0 + 0.25 * len, t0 + 0.5 * len) else {
                panic!("a part")
            };
            rim.over = part;
            let left = beside(&quarters(at, 0.375, 4), rim);
            assert!((length(&left) - 3.0).abs() < 1e-6, "{left:?}");
        });
    }
}
