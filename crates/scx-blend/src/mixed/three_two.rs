// Written for solidcorex. Apache-2.0.
//! The 3x2 mixed-convexity corner (row `PT11e`): two rounds of opposite convexity and one
//! unblended edge `Eu` at a vertex `V` ([`CornerRoute::ThreeTwo`](crate::corner::CornerRoute::ThreeTwo)),
//! the pin's `blend::fillet_corner::topology::mixed_3x2::make_3x2_mixed_corner_topology`.
//!
//! **The roles.** The two rounds share a face `T` (the common face) and each has a side
//! face: the faces `Eu` lies between. One round, the *cross* round, has its side rail meet
//! `Eu` itself (at `fv0`); the other, the *extended* round, has its side rail meet `Eu`'s
//! line past `V` (at `fv2`), on `Eu`'s extension. The pin picks the cross round by `Eu`'s
//! convexity (`cross_uses_convex_fillet`, WR-524: the round of the other convexity, so the
//! concave round in an L-shaped box, where `Eu` is convex); here the roles are read from where the rails meet `Eu`'s line, and where
//! `Eu` is sharp the pin's rule must agree or the corner is refused
//! ([`ThreeTwoStep::Roles`]). Where `Eu`'s faces are tangent at `V` the pin breaks the tie
//! by the convex round's face turn (`check_face_complimentary_corner_concavity`, WR-597);
//! here the rails' meeting with the line decides it, the same question asked of the
//! geometry the face turn stands for.
//!
//! **The boundary.** The rounds' rails on `T` cross at `fv1`. The corner's sides are the
//! cross round's rib from `fv1` to `fv0` (rib slot 0), the extended round's from `fv1` to
//! `fv2` (rib slot 1), and the line `fv2`-`fv0` along `Eu`'s line on the extended round's
//! side face (a contact). The cross round's rails are trimmed to `fv0` (side) and `fv1`
//! (`T`), the extended round's to `fv2` and `fv1`; `Eu` re-ends at `fv0`, and `V` goes. The
//! pin also extends the face between `Eu` and the cross round past `Eu`
//! (`find_surface_extension_dist_at_corner`) to intersect its patch; these sides need no
//! extension, since the line lies on `Eu`'s.
//!
//! **The ribs.** The pin's (`make_3x2_mixed_corner_topology`'s cross-section ribs): on a
//! cylinder or torus round, the image of the straight line between the rib's two ends on
//! the round's rational Bezier patch ([`super::round`]'s `round_patch`). On a cylinder that
//! is the pin's rational quadratic, the section arc's control points each carried along
//! the axis to its share of the line, the middle one to the ends' mean (the pin's stations
//! on the stair, exactly); on a torus the line's exact image. These meet at `fv1` and
//! `fv2` at an angle. A round on any other surface keeps its section by the plane `P`
//! through `Eu`'s line and `fv1`, closed form where the analytic section has one, else
//! marched between its two end feet ([`Owed::ThreeTwoRib`]); its pieces are their exact
//! rational Bezier forms.
//!
//! **The face (`PF1104`).** The pin's three-sided patch (`create_corner_patch_3x2`, then
//! `create_corner_patch_default` with a degenerate vertex: `corner_blend_4`'s Coons patch of
//! the pin's tangent fields), chosen for every 3x2 corner: the extended round's rib
//! (`v = 0`), the point `fv0` (`v = 1`, the pin's degenerate curve there), the cross round's
//! rib (`u = 0`) and the line (`u = 1`), each real side's cross tangent the field of
//! [`super::concave_nxn`]'s `pin_fill` on its round or on the side face, the point side's
//! the cubic between its neighbours' end tangents; the point side is a collapsed edge at
//! `fv0`. The patch meets the rounds tangent only to the fields' fit and their corners'
//! twists, so the ribs are Sampled ([`Owed::MixedCorner`]; a marched rib keeps
//! [`Owed::ThreeTwoRib`]): on the stair its seams turn by up to 15 degrees against the
//! convex round, 11 against the concave one and 35 against the wall, where the plane `P`
//! creased by 90 to 135. The pin reaches 0.03 and 0.05 degrees only after WR-547
//! (`make_coons_patch_tangent_to_sides`) refines its patch and projects the side rows
//! (`PF1119`). No exact fill is possible here yet: scx-make's `n_sided_tangent` is not
//! tangent at the corners (180 and 89 degrees on the stair, unproven), and the exact Coons
//! of [`super::concave_nxn`] has no twists that agree at the point side
//! (`TwistsIncompatible`, with the pin's ribs too) (`PF1111`).
//!
//! **Exactness.** The vertices are closed-form crossings of lines and circles (`fv0`, `fv2`
//! with `Eu`'s line, `fv1` in `T`). A shape outside the above (a curved `T`, a curved
//! `Eu`, rails that are not lines or circles, a section with no exact Bezier form) is
//! refused by name.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Plane, Surface, pcurve_of};

use super::algebra::{self, Crv, MixedStep};
use super::concave_nxn::pin_fill;
use super::round::{round_patch, to_curve, u_of};
use super::{Flat, MixedError, Solved, crossings, flat, inside, lift, run_faces, surface, trim_to};
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, ends_at, face_at};
use crate::plan::{Bend, Character};
use crate::rib_march::Miss;
use crate::{FaceEnd, Plan, Rib};

/// One of the 3x2 corner's vertices, as the module docs name them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ThreeTwoPoint {
    /// A round's side rail across `Eu`'s line.
    OnLine,
    /// The rounds' rails crossing on `T` (`fv1`).
    Crossing,
}

/// The step of the 3x2 corner that refuses ([`MixedError::ThreeTwo`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ThreeTwoStep {
    /// The plan has no corner of two blended edges and one other at the vertex.
    NotThreeTwo {
        /// The vertex.
        vertex: VertexId,
    },
    /// The unblended edge is not a line through the vertex.
    UnblendedNotLine {
        /// The unblended edge.
        edge: EdgeId,
    },
    /// The rounds share no plane face, or their side faces are not the unblended edge's.
    Faces,
    /// A rail is not a line or a circle, or a crossing is missing or not unique.
    Crossing {
        /// Which.
        point: ThreeTwoPoint,
        /// How many were found.
        found: usize,
    },
    /// The side rails do not meet `Eu`'s line one on the edge and one past the vertex.
    Sides,
    /// The pin's role rule (`cross_uses_convex_fillet`) names the other round than the
    /// rails' meeting with `Eu`'s line.
    Roles,
    /// The corner's points coincide, so the plane or a rib has no room.
    NoRoom,
    /// A round's section by the corner's plane has no piece through both its ends, or the
    /// march between them declines, or the section has no exact Bezier form.
    Section {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The corner's patch is not made ([`MixedStep`]).
    Fill {
        /// The algebra's step.
        step: MixedStep,
    },
}

impl ThreeTwoStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThreeTwo { .. } => "mixed_3x2_not_three_two",
            Self::UnblendedNotLine { .. } => "mixed_3x2_unblended_not_line",
            Self::Faces => "mixed_3x2_faces",
            Self::Crossing { .. } => "mixed_3x2_crossing",
            Self::Sides => "mixed_3x2_sides",
            Self::Roles => "mixed_3x2_roles",
            Self::NoRoom => "mixed_3x2_no_room",
            Self::Section { .. } => "mixed_3x2_section",
            Self::Fill { .. } => "mixed_3x2_fill",
        }
    }
}

const fn refuse(step: ThreeTwoStep) -> CornerError {
    CornerError::Mixed(MixedError::ThreeTwo { step })
}

/// One round at the corner, read off its blend face.
struct Round {
    edge: EdgeId,
    at: At,
    side: FaceId,
    surface: Surface,
    /// The rail on the side face, then on `T`.
    rails: [(Curve, Extent1d, Curve2); 2],
}

/// A rib's section: its curve, run and record.
struct Made {
    curve: Curve,
    over: Extent1d,
    sampled: Option<Arc<Recorded>>,
}

/// Solves the 3x2 corner at `v` of the rounds on `edges` (module docs).
///
/// Work: per round its two rails read; three closed-form crossings; per round one rib (a
/// rational Bezier patch of the round and one composition, or a section by the plane or a
/// march between its ends); four rail trims and their closed-form pcurves; three tangent
/// fields fitted in four Hermite pieces each and one Coons patch; the ribs' pcurves on their
/// rounds and the contact's on its face.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ThreeTwo`] naming the step (the patch's
/// [`MixedStep`] in [`ThreeTwoStep::Fill`]), or a round's patch refused;
/// [`CornerError::Faces`] where the rounds' face ends are not the corner's two;
/// [`CornerError::Trim`] where a rail does not reach its new end;
/// [`CornerError::Pcurve`] for a pcurve on an analytic face;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    edges: [EdgeId; 2],
    tolerance: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?;
    let &[eu] = c.others() else {
        return Err(refuse(ThreeTwoStep::NotThreeTwo { vertex: v }));
    };
    let vp = body
        .vertex(v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?
        .point();
    let (d, length, eu_faces) = unblended(body, eu, vp, tol)?;

    // the common plane face and each round's side face
    let faces = [
        run_faces(plan, edges[0]).map_err(CornerError::Mixed)?,
        run_faces(plan, edges[1]).map_err(CornerError::Mixed)?,
    ];
    let top = faces[0]
        .iter()
        .copied()
        .find(|f| faces[1].contains(f))
        .ok_or_else(|| refuse(ThreeTwoStep::Faces))?;
    let Some(Surface::Plane(top_plane)) = surface(body, top) else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    let frame = *top_plane.frame();
    let sides = faces.map(|f| f.into_iter().find(|&x| x != top));
    let [Some(s0), Some(s1)] = sides else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    if !(eu_faces.contains(&s0) && eu_faces.contains(&s1) && s0 != s1) {
        return Err(refuse(ThreeTwoStep::Faces));
    }

    // each round's face end at the corner and its rails there
    let at = ends_at(all, v);
    let mut found = [None, None];
    for &x in &at {
        let edge = face_at(all, x)?.edge;
        if let Some(k) = edges.iter().position(|&e| e == edge)
            && let Some(slot) = found.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x0), Some(x1)], 2) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let mut read = |x: At, edge: EdgeId, side: FaceId| -> Result<Round, CornerError> {
        let f = face_at(all, x)?;
        let rail = |face: FaceId| {
            f.rails
                .iter()
                .find(|r| r.face == face)
                .map(|r| (r.curve.clone(), r.over, r.on_blend.clone()))
                .ok_or(CornerError::Faces)
        };
        Ok(Round {
            edge,
            at: x,
            side,
            surface: f.surface.clone(),
            rails: [rail(side)?, rail(top)?],
        })
    };
    let rounds = [read(x0, edges[0], s0)?, read(x1, edges[1], s1)?];

    // each side rail across Eu's line: one on the edge (the cross round), one past V
    let hit = |r: &Round| -> Result<(Point3, f64), CornerError> {
        let hits = on_line(&r.rails[0].0, vp, d, tol);
        let best = hits
            .into_iter()
            .map(|p| (p, (p - vp).dot(d)))
            .min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
        best.ok_or_else(|| {
            refuse(ThreeTwoStep::Crossing {
                point: ThreeTwoPoint::OnLine,
                found: 0,
            })
        })
    };
    let (h0, h1) = (hit(&rounds[0])?, hit(&rounds[1])?);
    let on_edge = |s: f64| s > tol && s < length - tol;
    let cross = match (on_edge(h0.1), on_edge(h1.1)) {
        (true, false) if h1.1 < -tol => 0,
        (false, true) if h0.1 < -tol => 1,
        _ => return Err(refuse(ThreeTwoStep::Sides)),
    };
    let [rc, re] = if cross == 0 {
        let [a, b] = rounds;
        [a, b]
    } else {
        let [a, b] = rounds;
        [b, a]
    };
    let (fv0, fv2) = if cross == 0 {
        (h0.0, h1.0)
    } else {
        (h1.0, h0.0)
    };
    roles(body, plan, eu, rc.edge, (fv0 - vp).length(), budget, stop)?;

    // the rails' crossing on T nearest V, inside both runs
    let flat_of = |r: &Round| {
        flat(&r.rails[1].0, &frame, tol).ok_or_else(|| {
            refuse(ThreeTwoStep::Crossing {
                point: ThreeTwoPoint::Crossing,
                found: 0,
            })
        })
    };
    let (fc, fe) = (flat_of(&rc)?, flat_of(&re)?);
    let mut fv1s: Vec<Point3> = crossings(fc, fe)
        .into_iter()
        .filter_map(|p| lift(&rc.rails[1].0, fc, &frame, p))
        .filter(|&p| {
            inside(&(rc.rails[1].0.clone(), rc.rails[1].1), p, tol)
                && inside(&(re.rails[1].0.clone(), re.rails[1].1), p, tol)
        })
        .collect();
    fv1s.sort_by(|a, b| (*a - vp).length().total_cmp(&(*b - vp).length()));
    let fv1 = *fv1s.first().ok_or_else(|| {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::Crossing,
            found: 0,
        })
    })?;

    // the plane through Eu's line and fv1
    let off = fv1 - vp;
    let away = off - d * off.dot(d);
    if away.length() <= tol || (fv0 - vp).length() <= tol || (fv2 - vp).length() <= tol {
        return Err(refuse(ThreeTwoStep::NoRoom));
    }
    let normal = d.cross(away);
    let plane = Plane::new(Frame::new(vp, normal, d).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?);
    let ps = Surface::Plane(plane);

    // the ribs, each from fv1: the cross round's to fv0, the extended one's to fv2; the pin's
    // on a cylinder or torus round, else the section by the plane (module docs)
    let section = |edge: EdgeId| refuse(ThreeTwoStep::Section { edge });
    let side = |r: &Round, end: Point3, budget: &mut Budget| {
        let (c, rec) = if let Some(c) = pin_rib(plan, r, [end, fv1])? {
            (Some(c), None)
        } else {
            let m = rib(r, &plane, &ps, [end, fv1], tol, res, budget, stop)?;
            (exact_crv(&m.curve, m.over), m.sampled)
        };
        let c = oriented(c, fv1).ok_or_else(|| section(r.edge))?;
        Ok::<_, CornerError>((c, rec))
    };
    let (side_c, rec_c) = side(&rc, fv0, budget)?;
    let (side_e, rec_e) = side(&re, fv2, budget)?;

    // the face: the pin's three-sided patch with its point side at fv0 (module docs), its
    // sides rib e fv1 to fv2 (v = 0), the point fv0 (v = 1), rib c fv1 to fv0 (u = 0) and
    // Eu's line fv2 to fv0 (u = 1)
    let side_l = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(fv2, 1.0), algebra::point(fv0, 1.0)]],
    };
    let side_p = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![algebra::point(fv0, 1.0), algebra::point(fv0, 1.0)]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let as_curve = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(CornerError::Mixed)?,
        )))
    };
    let (curve_e, curve_c) = (as_curve(&side_e)?, as_curve(&side_c)?);
    let line = Line::new(fv2, fv0 - fv2).map_err(|_| refuse(ThreeTwoStep::NoRoom))?;
    let curve_l = Curve::Line(line);
    let support = body
        .face(re.side)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let on_round = |c: &Curve, r: &Round| pcurve_of(c, &r.surface, unit, res);
    let on = [
        Some((
            Arc::new(re.surface.clone()),
            on_round(&curve_e, &re).map_err(CornerError::Pcurve)?,
        )),
        None,
        Some((
            Arc::new(rc.surface.clone()),
            on_round(&curve_c, &rc).map_err(CornerError::Pcurve)?,
        )),
        Some((
            Arc::new(support.clone()),
            pcurve_of(&curve_l, &support, unit, res).map_err(CornerError::Pcurve)?,
        )),
    ];
    let srf = pin_fill([&side_e, &side_p, &side_c, &side_l], on).map_err(fill)?;
    let face = Surface::Nurbs(Arc::new(algebra::srf_to_bspline(&srf).map_err(fill)?));
    // tangent to the rounds only to the fields' fit: the ribs are Sampled
    // ([`Owed::MixedCorner`]); a marched rib keeps its own record ([`Owed::ThreeTwoRib`])
    let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
    let fitted = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let iso = |a: [f64; 2], b: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ThreeTwoStep::NoRoom))
    };

    // the rails trimmed: on T to fv1, on the side faces to fv0 and fv2
    for (r, to) in [(&rc, fv0), (&re, fv2)] {
        let f = face_at(all, r.at)?;
        let (s, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = if rail.face == top {
                fv1
            } else if rail.face == r.side {
                to
            } else {
                return Err(CornerError::Faces);
            };
            trim_to(body, &s, rail, r.at.2, p, res, tol, edge)?;
        }
    }
    let mut on_corner = Vec::with_capacity(2);
    for (slot, (r, rec, curve, uv)) in [
        (&rc, rec_c, curve_c, iso([0.0, 0.0], [0.0, 1.0])?),
        (&re, rec_e, curve_e, iso([0.0, 0.0], [1.0, 0.0])?),
    ]
    .into_iter()
    .enumerate()
    {
        let f = face_at(all, r.at)?;
        let on_blend = pcurve_of(&curve, &f.surface, unit, res).map_err(CornerError::Pcurve)?;
        if let Some(end) = f.ends.get_mut(r.at.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend,
                    on_face: None,
                    sampled: Some(rec.unwrap_or_else(|| fitted.clone())),
                    grown: None,
                },
            };
        }
        on_corner.push((slot, uv));
    }
    // the contact fv2 to fv0 on the extended round's side face, along Eu's line
    let contact = Contact {
        face: re.side,
        on_corner: iso([1.0, 0.0], [1.0, 1.0])?,
        on_face: pcurve_of(&curve_l, &support, unit, res).map_err(CornerError::Pcurve)?,
        curve: curve_l,
        over: unit,
    };
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs: on_corner,
            like: rc.at,
            sides: SidesFrom::Rib,
            contacts: vec![contact],
            seams: Vec::new(),
            pole: true,
        }],
        points: vec![
            (fv0, vec![rc.side, re.side]),
            (fv2, vec![re.side]),
            (fv1, vec![top]),
        ],
    })
}

/// The arc of `c` over `over` as exact rational Bezier pieces on `[0, 1]`, end weights 1: a
/// line's segment; a conic's arcs of at most a quarter turn each, each the rational quadratic
/// through its ends whose middle point is where its end tangents meet, its weight read off
/// the arc's middle point (`w^2 = beta^2 / (4 alpha gamma)` in that point's barycentric
/// coordinates in the control triangle); a NURBS curve's own pieces. `None` where a piece
/// has no such form (tangents that do not meet in front of both ends).
fn exact_crv(c: &Curve, over: Extent1d) -> Option<Crv> {
    let (a, b) = (over.min(), over.max());
    match c {
        Curve::Line(_) => Some(Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                algebra::point(c.point(a), 1.0),
                algebra::point(c.point(b), 1.0),
            ]],
        }),
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let turn = match c {
                Curve::Circle(_) | Curve::Ellipse(_) => (b - a) / core::f64::consts::FRAC_PI_2,
                _ => 1.0,
            };
            let n = (turn.ceil().max(1.0) as usize).min(8);
            let mut out = Crv::default();
            for i in 0..n {
                let (t0, t1) = (
                    a + (b - a) * i as f64 / n as f64,
                    a + (b - a) * (i + 1) as f64 / n as f64,
                );
                out.brk.push(i as f64 / n as f64);
                out.seg.push(conic_piece(c, t0, t1)?);
            }
            out.brk.push(1.0);
            Some(out)
        }
        Curve::Nurbs(n) => nurbs_pieces(n, over),
        _ => None,
    }
}

/// The rational quadratic Bezier of the conic `c` from `t0` to `t1` ([`exact_crv`]).
fn conic_piece(c: &Curve, t0: f64, t1: f64) -> Option<Vec<algebra::V4>> {
    let ja = c.jet::<1>(t0, scx_nurbs::Approach::Above);
    let jb = c.jet::<1>(t1, scx_nurbs::Approach::Below);
    let (pa, [da]) = (ja.point, ja.d);
    let (pb, [db]) = (jb.point, jb.d);
    // where the end tangents meet: pa + s da = pb - u db, s and u positive
    let n = da.cross(db);
    let nn = n.dot(n);
    if nn.is_nan() || nn <= 1e-24 * da.dot(da) * db.dot(db) {
        return None;
    }
    let w = pb - pa;
    let s = w.cross(db).dot(n) / nn;
    let u = -w.cross(da).dot(n) / nn;
    if s.is_nan() || u.is_nan() || s <= 0.0 || u <= 0.0 {
        return None;
    }
    let m = pa + da * s;
    // the middle point's barycentric coordinates in (pa, m, pb)
    let q = c.point(0.5 * (t0 + t1));
    let (e, f, g) = (pa - m, pb - m, q - m);
    let (ee, ef, ff) = (e.dot(e), e.dot(f), f.dot(f));
    let det = ee * ff - ef * ef;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (ge, gf) = (g.dot(e), g.dot(f));
    let alpha = (ge * ff - gf * ef) / det;
    let gamma = (gf * ee - ge * ef) / det;
    let beta = 1.0 - alpha - gamma;
    if !(alpha > 0.0 && gamma > 0.0 && beta > 0.0) {
        return None;
    }
    let weight = beta / (2.0 * (alpha * gamma).sqrt());
    Some(vec![
        algebra::point(pa, 1.0),
        algebra::point(m, weight),
        algebra::point(pb, 1.0),
    ])
}

/// A NURBS curve over `over` as its Bezier pieces on `[0, 1]`, end weights 1 ([`exact_crv`]).
fn nurbs_pieces(c: &scx_nurbs::NurbsCurve<3>, over: Extent1d) -> Option<Crv> {
    let (a, b) = (over.min(), over.max());
    let dom = c.domain();
    let mut part = c.clone();
    if a > dom.min() {
        part = part.split(a).ok()?.1;
    }
    if b < part.domain().max() {
        part = part.split(b).ok()?.0;
    }
    let p = part.degree();
    let knots = part.knots().to_vec();
    let inner: Vec<f64> = {
        let mut v: Vec<f64> = knots.iter().copied().filter(|&k| k > a && k < b).collect();
        v.dedup();
        v
    };
    for &k in &inner {
        let have = part.knots().iter().filter(|&&x| x == k).count();
        if have < p {
            part = part.insert_knot(k, p - have).ok()?;
        }
    }
    let pts = part.points();
    let ws = part.weights();
    let homo = |i: usize| -> Option<algebra::V4> {
        let q = pts.get(i)?;
        let w = ws.map_or(Some(1.0), |w| w.get(i).copied())?;
        Some([q[0] * w, q[1] * w, q[2] * w, w])
    };
    let len = b - a;
    let mut out = Crv::default();
    out.brk.push(0.0);
    for s in 0..=inner.len() {
        let seg: Option<Vec<algebra::V4>> = (s * p..=s * p + p).map(homo).collect();
        out.seg.push(seg?);
        out.brk.push(inner.get(s).map_or(1.0, |&k| (k - a) / len));
    }
    // end weights 1: the curve's rational linear reparametrization is left to the
    // algebra's callers; here the ends' weights are divided out where they are not 1
    let (w0, w1) = (out.seg.first()?.first()?[3], out.seg.last()?.last()?[3]);
    if w0 != 1.0 || w1 != 1.0 {
        return None;
    }
    Some(out)
}

/// `c` running from `from` (within rounding of one of its ends): reversed where it ends
/// there.
fn oriented(c: Option<Crv>, from: Point3) -> Option<Crv> {
    let c = c?;
    let first = algebra::project(*c.seg.first()?.first()?);
    let last = algebra::project(*c.seg.last()?.last()?);
    if first.distance(from) <= last.distance(from) {
        return Some(c);
    }
    Some(Crv {
        brk: c.brk.iter().rev().map(|&t| 1.0 - t).collect(),
        seg: c
            .seg
            .iter()
            .rev()
            .map(|s| s.iter().rev().copied().collect())
            .collect(),
    })
}

/// `Eu`'s unit direction from `V` into it, its length and its two faces: a line through `V`.
fn unblended(
    body: &Brep,
    eu: EdgeId,
    vp: Point3,
    tol: f64,
) -> Result<(Vec3, f64, [FaceId; 2]), CornerError> {
    let bad = refuse(ThreeTwoStep::UnblendedNotLine { edge: eu });
    let e = body.edge(eu).ok_or(bad)?;
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = e.shape()
    else {
        return Err(bad);
    };
    let (p0, p1) = (line.point(interval.min()), line.point(interval.max()));
    let (near, far) = if (p0 - vp).length() <= (p1 - vp).length() {
        (p0, p1)
    } else {
        (p1, p0)
    };
    let along = far - near;
    let len = along.length();
    if (near - vp).length() > tol || len.is_nan() || len <= tol {
        return Err(bad);
    }
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let [a, b] = fins[..] else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    Ok((along * (1.0 / len), len, [a, b]))
}

/// The pin's role rule (`cross_uses_convex_fillet`) against the rails: where `Eu` is sharp,
/// the cross round is the one of the other convexity (the convex round where `Eu` is
/// concave; the pin's `IsConvexRadialSector` holds for a concave edge, as its swap of the
/// rounds reads it). `size` is the ball's scale the edge's convexity is read at.
fn roles(
    body: &Brep,
    plan: &Plan,
    eu: EdgeId,
    cross: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let bend = plan
        .chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == cross))
        .map(crate::plan::Planned::bend)
        .ok_or_else(|| refuse(ThreeTwoStep::Roles))?;
    match crate::plan::character(body, eu, size, budget, stop) {
        Ok(Character::Sharp(b)) if b != bend => Ok(()),
        // tangent faces at V (WR-597): the rails decide (module docs)
        Ok(Character::Smooth) => Ok(()),
        Err(crate::PlanError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(CornerError::Stopped),
        Ok(Character::Sharp(Bend::Convex | Bend::Concave)) | Err(_) => {
            Err(refuse(ThreeTwoStep::Roles))
        }
    }
}

/// The points of a line or circle `c` on the line through `o` along unit `d`, within `tol`.
pub(super) fn on_line(c: &Curve, o: Point3, d: Vec3, tol: f64) -> Vec<Point3> {
    match c {
        Curve::Line(l) => {
            let (q, w) = (l.origin(), l.direction());
            let n = d.cross(w);
            let nn = n.dot(n);
            if nn <= 1e-24 * w.dot(w) {
                return vec![];
            }
            // the closest points: o + s d and q + t w
            let r = q - o;
            let s = r.cross(w).dot(n) / nn;
            let t = r.cross(d).dot(n) / nn;
            let (a, b) = (o + d * s, q + w * t);
            if (a - b).length() <= tol {
                vec![a]
            } else {
                vec![]
            }
        }
        Curve::Circle(k) => {
            let (centre, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
            let dz = d.dot(z);
            if dz.abs() > 1e-9 {
                let p = o + d * ((centre - o).dot(z) / dz);
                if ((p - centre).length() - r).abs() <= tol {
                    vec![p]
                } else {
                    vec![]
                }
            } else if (o - centre).dot(z).abs() <= tol {
                // the line in the circle's plane: a line-circle crossing there
                let x = k.frame().x().as_vec();
                let y = k.frame().y().as_vec();
                let to2 = |p: Point3| {
                    let q = p - centre;
                    Point2::new(q.dot(x), q.dot(y))
                };
                let line = Flat::Line {
                    o: to2(o),
                    d: Vec2::new(d.dot(x), d.dot(y)),
                };
                let circle = Flat::Circle {
                    c: Point2::new(0.0, 0.0),
                    r,
                };
                crossings(line, circle)
                    .into_iter()
                    .map(|p| centre + x * p.x + y * p.y)
                    .collect()
            } else {
                vec![]
            }
        }
        _ => vec![],
    }
}

/// The pin's rib on the round `r` from `ends[0]` (on its side rail) to `ends[1]` (on `T`),
/// the image of the straight line between their parameters on the round's rational Bezier
/// patch ([`round_patch`]): on a cylinder the pin's rational quadratic, the section arc's
/// control points each carried along the axis to its share of the line (the middle one to
/// the ends' mean); on a torus the line's exact image. `None` for a round that is neither.
fn pin_rib(plan: &Plan, r: &Round, ends: [Point3; 2]) -> Result<Option<Crv>, CornerError> {
    if !matches!(r.surface, Surface::Cylinder(_) | Surface::Torus(_)) {
        return Ok(None);
    }
    let bad = || refuse(ThreeTwoStep::Section { edge: r.edge });
    let [from, to] = ends;
    let srf = round_patch(plan, r.edge, from, to).map_err(CornerError::Mixed)?;
    let u0 = u_of(plan, r.edge, &srf, from).map_err(CornerError::Mixed)?;
    let u1 = u_of(plan, r.edge, &srf, to).map_err(CornerError::Mixed)?;
    let (Some(&h0), Some(&h1), Some(pts)) = (srf.ub.first(), srf.ub.last(), srf.p.first()) else {
        return Err(bad());
    };
    if srf.du == 1 && h1 > h0 {
        let n = srf.dv + 1;
        let mut seg = Vec::with_capacity(n);
        for j in 0..n {
            let s = (u0 + (u1 - u0) * j as f64 / srf.dv as f64 - h0) / (h1 - h0);
            let (Some(a), Some(b)) = (pts.get(j), pts.get(n + j)) else {
                return Err(bad());
            };
            seg.push(core::array::from_fn(|k| {
                a.get(k).copied().unwrap_or(0.0) * (1.0 - s) + b.get(k).copied().unwrap_or(0.0) * s
            }));
        }
        return Ok(Some(Crv {
            brk: vec![0.0, 1.0],
            seg: vec![seg],
        }));
    }
    let line = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![[u0, 0.0, 0.0, 1.0], [u1, 1.0, 0.0, 1.0]]],
    };
    let fill = |step: MixedStep| refuse(ThreeTwoStep::Fill { step });
    let c = algebra::compose(&srf, &line).map_err(fill)?;
    Ok(Some(algebra::unit_weights(&c).map_err(fill)?))
}

/// The round `r`'s section by `plane` between `ends` (on its side rail, then on `T`): the
/// closed form where the analytic section has one, else the march between the ends,
/// Sampled ([`Owed::ThreeTwoRib`]).
#[allow(clippy::too_many_arguments)]
fn rib(
    r: &Round,
    plane: &Plane,
    ps: &Surface,
    ends: [Point3; 2],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made, CornerError> {
    let bad = refuse(ThreeTwoStep::Section { edge: r.edge });
    // each end on the round, by its rail's pcurve at the rail's parameter there
    let mut uv_b = [Point2::new(0.0, 0.0); 2];
    for ((slot, (curve, over, pc)), p) in uv_b.iter_mut().zip(&r.rails).zip(ends) {
        let foot = *curve.invert(p, None).map_err(|_| bad)?.foot();
        if foot.distance.is_nan() || foot.distance > tol {
            return Err(bad);
        }
        let mut t = foot.at;
        if let Some(period) = curve.domain().period() {
            let mid = 0.5 * (over.min() + over.max());
            t += period * ((mid - t) / period).round();
        }
        *slot = pc.point(t);
    }
    let mut uv_p = [Point2::new(0.0, 0.0); 2];
    for (slot, p) in uv_p.iter_mut().zip(ends) {
        let foot = ps
            .invert(p, None, None, budget, stop)
            .map_err(|_| bad)?
            .into_foot();
        *slot = foot.at;
    }
    let boxed = |[a, b]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        );
        let pad = Vec2::new(grow * (hi.x - lo.x) + 1e-9, grow * (hi.y - lo.y) + 1e-9);
        Extent2d::from_corners(lo - pad, hi + pad)
    };
    let be = boxed(uv_b, 0.25).ok_or(bad)?;
    let pe = boxed(uv_p, 1.0).ok_or(bad)?;
    let reach = 4.0 * tol;
    match analytic::section_by_plane(&r.surface, &be, plane, &pe, res) {
        Closed::Solved(Intersection::Pieces { curves, .. }) => {
            for piece in curves {
                // A near pair's curve is no section to the zone.
                if piece.near > Length::ZERO {
                    continue;
                }
                let curve = piece.curve;
                let mut feet = [0.0; 2];
                let mut near = true;
                for (slot, p) in feet.iter_mut().zip(ends) {
                    match curve.invert(p, None) {
                        Ok(i) if i.foot().distance <= reach => *slot = i.foot().at,
                        _ => near = false,
                    }
                }
                if !near {
                    continue;
                }
                let [ta, mut tb] = feet;
                if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                    let tau = core::f64::consts::TAU;
                    while tb - ta > 0.5 * tau {
                        tb -= tau;
                    }
                    while ta - tb > 0.5 * tau {
                        tb += tau;
                    }
                }
                let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
                else {
                    continue;
                };
                return Ok(Made {
                    curve,
                    over,
                    sampled: None,
                });
            }
            Err(bad)
        }
        Closed::Solved(_) => Err(bad),
        _ => {
            let march = crate::rib_march::between(
                &r.surface,
                ps,
                [None, None],
                [(ends[0], [uv_b[0], uv_p[0]]), (ends[1], [uv_b[1], uv_p[1]])],
                res.approx().mm(),
                reach,
                budget,
                stop,
            );
            let m = match march {
                Ok(m) => m,
                Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(Miss::Stopped) => return Err(CornerError::Stopped),
                Err(Miss::Declined) => return Err(bad),
            };
            let acc = Accuracy::new(Length::from_mm(m.gap.max(f64::EPSILON))).ok_or(bad)?;
            Ok(Made {
                curve: m.curve,
                over: m.over,
                sampled: Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: Owed::ThreeTwoRib,
                    },
                })),
            })
        }
    }
}
