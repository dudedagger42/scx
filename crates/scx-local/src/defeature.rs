// Written for solidcorex. Apache-2.0.
//! Features taken off a body in turn, each by [`delete_faces`](crate::delete_faces)' closure,
//! and those that do not come off kept: the pin's feature executive
//! (`blend/feature_executive.rs`, `FeatureExecutive::do_defeature`, `take_off`).
//!
//! Each [`Feature`] is a set of faces and how its gap closes ([`Rebuild`]). The features come
//! off in the order given, each from the body the ones before it left, and the changes compose
//! ([`Changes::then`](scx_brep::Changes::then)). A feature whose deletion is refused stays in
//! the body and is reported as a [`Skipped`] item, its refusal the cause: the pin's kept
//! feature and its limit. A feature named by a face an earlier feature's heal took away is
//! refused as [`LocalRefusal::NoFace`]. When none comes off, the call is refused with the
//! first kept feature's refusal, as the pin refuses with its limit. An unsupported closure, a
//! defect and the stop flag end the call: the input is read only, so the base is as it was
//! (the pin puts its snapshot back).
//!
//! A feature may be named by its faces, or by a seed face and the loop edges that cut it from
//! the body ([`Feature::bounded_by`], the pin's `add_feature_with_edges`).
//!
//! A feature's reach bounds how far its neighbours grow (the pin's base extension distance,
//! `base_ext_dist`): each neighbour takes it in [`crate::delete_faces_within`], so a reach that
//! does not close the gap is refused there. A feature with no reach takes the pin's automatic
//! distance, twice the largest side of its loop edges' box, which every closure measures its
//! growth against. The pin's
//! `ExtensionWithinTolerance` (an extension inside the loop vertices' identity radius) is
//! SMLib's vertex tolerance and has no counterpart.
//!
//! [`separate`] takes one feature off and gives its own body as well, the pin's feature B-rep
//! (`partition_feature`, `into_feature_breps`): the material the closure filled where the
//! feature was cut in (the body after less the body before) and the material it stood out with
//! (the body before less the body after), each by [`scx_boolean::boolean`].
//!
//! Not ported: the feature body's own rebuild (`feature_rb_type`: the pin closes the feature
//! B-rep by its own patch; scx's is the difference of the two bodies, closed by the Boolean);
//! crossing patches joined (`trimmed_crossing_base_patches`, `join_patches`).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;

use scx_boolean::{BooleanError, BooleanOp};

use crate::delete::{DeleteRefusal, Deleted, Rebuild, delete_by};
use crate::error::{LocalError, LocalRefusal};
use crate::replace::absent;

/// A feature to take off: its faces and how the gap they leave closes.
#[derive(Clone, Debug, PartialEq)]
pub struct Feature {
    /// The faces, each once.
    pub faces: Vec<FaceId>,
    /// How the gap closes.
    pub rebuild: Rebuild,
    /// How far each neighbour of the faces may grow to close the gap (the pin's base extension
    /// distance, `base_ext_dist`), or without bound: each neighbour's reach in
    /// [`crate::delete_faces_within`].
    pub reach: Option<Length>,
}

impl Feature {
    /// `faces`, the gap closed by the neighbours running on ([`Rebuild::Extend`]).
    #[must_use]
    pub const fn extended(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::Extend,
            reach: None,
        }
    }

    /// `faces`, each gap cycle capped by its plane ([`Rebuild::PlanarCap`]).
    #[must_use]
    pub const fn capped(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::PlanarCap,
            reach: None,
        }
    }

    /// This feature with its neighbours grown at most `reach`.
    #[must_use]
    pub const fn within(mut self, reach: Length) -> Self {
        self.reach = Some(reach);
        self
    }
}

impl Feature {
    /// The feature `loop_edges` cut from `body` on `seed`'s side, its gap closed as `rebuild`
    /// says (the pin's `add_feature_with_edges` and `collect_faces`): the faces reached from
    /// `seed` across edges not in `loop_edges`. Each loop edge must have two fins, one on a
    /// face reached and one on a face not, so the loops split the body in two. The pin's
    /// sorting of the edges into chains (`fix_edge_chain_list`) is for its per-loop patches;
    /// the deletion finds the gap's cycles itself.
    ///
    /// # Errors
    ///
    /// [`LocalRefusal::NoFace`] and [`LocalRefusal::NoEdge`] for ids not in `body`;
    /// [`DeleteRefusal::LoopDoesNotSplit`] for a loop edge that does not part the faces
    /// reached from the rest (the pin's `LoopDoesNotSplitBody`, where its `add_feature`
    /// makes no feature).
    pub fn bounded_by(
        body: &Brep,
        seed: FaceId,
        loop_edges: &[EdgeId],
        rebuild: Rebuild,
    ) -> Result<Self, LocalError> {
        if body.face(seed).is_none() {
            return Err(LocalRefusal::NoFace(seed).into());
        }
        let cut: BTreeSet<EdgeId> = loop_edges.iter().copied().collect();
        for &e in &cut {
            if body.edge(e).is_none() {
                return Err(LocalRefusal::NoEdge(e).into());
            }
        }
        let mut reached = BTreeSet::from([seed]);
        let mut todo = vec![seed];
        while let Some(f) = todo.pop() {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for u in face.uses() {
                let e = u.record().edge;
                if cut.contains(&e) {
                    continue;
                }
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                for fin in edge.fins() {
                    if reached.insert(fin.face) {
                        todo.push(fin.face);
                    }
                }
            }
        }
        for &e in &cut {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let split = matches!(fins.as_slice(), [a, b]
                if reached.contains(a) != reached.contains(b));
            if !split {
                return Err(DeleteRefusal::LoopDoesNotSplit { edge: e }.into());
            }
        }
        Ok(Self {
            faces: reached.into_iter().collect(),
            rebuild,
            reach: None,
        })
    }
}

/// `body` with `features` taken off in turn (module docs). The report's skipped items are the
/// kept features, by index into `features`, each with its refusal (round 0); its work is the
/// deletions'.
///
/// # Errors
///
/// - [`LocalRefusal::NoFaces`] for no features; when no feature comes off, the first kept
///   feature's refusal.
/// - A deletion's [`LocalError::Unsupported`], [`LocalError::Defect`] and
///   [`LocalError::Stopped`], as [`crate::delete_faces`].
pub fn defeature(
    body: &Brep,
    features: &[Feature],
    cx: &mut Cx<'_>,
) -> Result<Done<LocalRefusal>, LocalError> {
    if features.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut made: Option<Done<LocalRefusal>> = None;
    let mut kept: Vec<Skipped<LocalRefusal>> = Vec::new();
    let mut work = 0_u64;
    for (item, feature) in features.iter().enumerate() {
        let now = made.as_ref().map_or(body, |d| &d.body);
        let (reach, strict) = reach_of(now, feature);
        match delete_by(now, &feature.faces, &reach, strict, feature.rebuild, cx) {
            Ok(next) => {
                work = work.saturating_add(next.report.work);
                let mut raised = next.report.raised;
                let changes = match made {
                    None => next.changes,
                    Some(was) => {
                        raised.extend(was.report.raised);
                        was.changes.then(next.changes, &next.body, |o| o)
                    }
                };
                made = Some(Done::new(
                    next.body,
                    changes,
                    Report::new(Vec::new(), Vec::new(), raised, work),
                ));
            }
            Err(LocalError::Refused(cause)) => kept.push(Skipped {
                item,
                round: 0,
                cause,
            }),
            Err(e) => return Err(e),
        }
    }
    let Some(done) = made else {
        let first = kept.into_iter().next().map(|k| k.cause);
        return Err(first.unwrap_or(LocalRefusal::NoFaces).into());
    };
    Ok(Done::new(
        done.body,
        done.changes,
        Report::new(done.report.warnings, kept, done.report.raised, work),
    ))
}

/// A feature taken off and the body it was ([`separate`]).
#[derive(Debug)]
pub struct Separated {
    /// The body with the feature off.
    pub base: Done<Deleted>,
    /// The material the closure filled, where the feature was cut in (a hole's, a pocket's):
    /// the base less the body. Empty where the feature only stood out.
    pub filled: Brep,
    /// The material the feature stood out with (a boss's): the body less the base. Empty where
    /// the feature was only cut in.
    pub stood: Brep,
}

/// `feature` taken off `body`, and its own body (module docs): the pin's partitioned feature
/// B-rep, which its caller takes with `into_feature_breps`.
///
/// # Errors
///
/// The deletion's, as [`crate::delete_faces`]; [`LocalError::Boolean`] for a Boolean that
/// does not finish, its cause as it is.
pub fn separate(body: &Brep, feature: &Feature, cx: &mut Cx<'_>) -> Result<Separated, LocalError> {
    let (reach, strict) = reach_of(body, feature);
    let base = delete_by(body, &feature.faces, &reach, strict, feature.rebuild, cx)?;
    let filled = less(&base.body, body, cx)?;
    let stood = less(body, &base.body, cx)?;
    Ok(Separated {
        base,
        filled,
        stood,
    })
}

/// `a` less `b`.
fn less(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    match scx_boolean::boolean(a, b, BooleanOp::Subtract, cx) {
        Ok(done) => Ok(done.body),
        Err(BooleanError::Cancelled) => Err(LocalError::Stopped),
        Err(e) => Err(LocalError::Boolean(e)),
    }
}

/// The reach each neighbour of `feature` takes, and whether it binds every closure. A feature
/// with no reach takes the pin's automatic distance, twice the largest side of its loop
/// edges' box (`extension_distance`), for the closures that measure their growth; the others
/// do not yet, and grow without bound there.
fn reach_of(body: &Brep, feature: &Feature) -> (BTreeMap<FaceId, Length>, bool) {
    if let Some(r) = feature.reach {
        return (neighbours(body, &feature.faces, r), true);
    }
    let mut loop_box: Option<Extent3d> = None;
    for &f in &feature.faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            if edge.fins().all(|fin| feature.faces.contains(&fin.face)) {
                continue;
            }
            if let Some(b) = edge.bounding_box() {
                loop_box = Some(loop_box.map_or(b, |x| x.union(b)));
            }
        }
    }
    let reach = loop_box.map_or_else(BTreeMap::new, |b| {
        neighbours(body, &feature.faces, Length::from_mm(2.0 * b.max_length()))
    });
    (reach, false)
}

/// Each face sharing an edge with `faces` and not among them, with `reach`.
fn neighbours(body: &Brep, faces: &[FaceId], reach: Length) -> BTreeMap<FaceId, Length> {
    let mut out = BTreeMap::new();
    for &f in faces {
        let Some(face) = body.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = body.edge(u.record().edge) else {
                continue;
            };
            for fin in edge.fins() {
                if !faces.contains(&fin.face) {
                    out.insert(fin.face, reach);
                }
            }
        }
    }
    out
}
