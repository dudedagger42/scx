// Written for solidcorex. Apache-2.0.
//! The plane or cylinder a NURBS face is, where a certificate proves it (`PF907`), and the
//! closed forms' answer to a pair read so.
//!
//! A sweep or a loft writes a flat or round wall as a net. The general intersector has no
//! tangency to solve two such walls by: two equal tubes crossing, or a wall flush with a
//! plane, stop it. The pin reads a net as the plane or the surface of revolution it is when
//! the net is made, and its closed forms then answer; here the face keeps its net (its trims
//! are in the net's uv) and stage 4 alone reads it.
//!
//! **What is proved.** [`scx_bodyq::FaceSurface::recognized`] bounds the distance from every
//! point of the net, over the face's uv box, to the surface read, and it is taken only within
//! [`Resolution::approx`]: a looser net goes to the general intersector as before. The pair's
//! accuracy then holds the bound, as a procedural face's net's does, and so does what is
//! recorded of each curve: the curve lies on both surfaces read, so within the larger bound
//! of both faces ([`CurveBound::ToSurfaces`]). The nearest-point map from the net to the
//! surface read moves no point by more than the bound, so it covers all of that surface but a
//! strip that wide along the net's rim, and each point it covers has the net within the
//! bound.

use core::f64::consts::TAU;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_bodyq::{BodyqError, face_surface};
use scx_brep::{Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{self, Intersection, Overlap};
use scx_ssi::general::CurveBound;
use scx_surface::{Closed, Plane, Surface, SurfaceKind};

use crate::error::BooleanError;
use crate::faceface::widened;
use crate::geom::{Operands, Side, surface_foot};

/// The plane or cylinder a NURBS face is.
#[derive(Debug, Clone)]
pub(crate) struct Reading {
    /// The surface, its normal the net's.
    surface: Surface,
    /// A box in its uv holding the face's image on it.
    over: Extent2d,
    /// Whether the image is less than half a turn (always of a plane): one polygon on the
    /// surface read is then one in the net's uv.
    open: bool,
    /// The proved bound of the net's distance from it over the face's uv box, in mm.
    pub(crate) gap: f64,
}

/// A side of a pair as the closed forms are asked of it.
struct Sided<'r> {
    surface: &'r Surface,
    over: &'r Extent2d,
    /// Whether a polygon on it is one in the face's own uv ([`Reading::open`]).
    open: bool,
    /// Whether it is a reading: its uv is then not the face's.
    read: bool,
}

/// The readings of an operation's faces: each NURBS face is read once.
#[derive(Debug, Default)]
pub(crate) struct Readings(BTreeMap<(Side, FaceId), Option<Reading>>);

/// The closed forms' answer to a pair of faces, at least one of them read.
pub(crate) struct Answer {
    /// The answer, its overlaps in the faces' own uv.
    pub(crate) met: Intersection,
    /// Each side's bound, in mm: 0 for a face that is its own surface.
    pub(crate) gaps: [f64; 2],
}

impl Answer {
    /// What is proved of its curves; `None` where the surfaces read are the faces' own.
    pub(crate) fn bound(&self) -> Option<CurveBound> {
        let [a, b] = self.gaps;
        let d = a.max(b);
        (d > 0.0).then(|| CurveBound::ToSurfaces(Length::from_mm(d)))
    }
}

impl Readings {
    /// Reads each NURBS face of the pair not read yet, the second only where the first
    /// leaves a closed form to ask.
    fn fill(
        &mut self,
        ops: Operands<'_>,
        faces: [Face<'_>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        for (side, face) in [Side::A, Side::B].into_iter().zip(faces) {
            match face.surface() {
                Surface::Nurbs(_) => {}
                Surface::Procedural(_) => return Ok(()),
                _ => continue,
            }
            let key = (side, face.id());
            let r = match self.0.entry(key) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => e.insert(read(ops, side, face, budget, stop)?),
            };
            if r.is_none() {
                return Ok(());
            }
        }
        Ok(())
    }

    /// `face` as the closed forms are asked of it: the surface read where it is a NURBS
    /// face, its own (over `uv`) otherwise. `None` for a face with neither.
    fn sided<'r>(
        &'r self,
        side: Side,
        face: Face<'r>,
        uv: &'r Extent2d,
    ) -> Option<(Sided<'r>, f64)> {
        match face.surface() {
            Surface::Nurbs(_) => self.0.get(&(side, face.id()))?.as_ref().map(|r| {
                (
                    Sided {
                        surface: &r.surface,
                        over: &r.over,
                        open: r.open,
                        read: true,
                    },
                    r.gap,
                )
            }),
            Surface::Procedural(_) => None,
            s => Some((
                Sided {
                    surface: s,
                    over: uv,
                    open: true,
                    read: false,
                },
                0.0,
            )),
        }
    }

    /// Where the faces meet, in closed form, a NURBS face read as the plane or cylinder it
    /// is. `None` where neither is a NURBS face, one is neither, the pair has no closed form,
    /// or the overlap of the surfaces read has no polygon in a net's uv (see [`own_uv`]): the
    /// general intersector is then asked.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    pub(crate) fn intersect(
        &mut self,
        ops: Operands<'_>,
        faces: [Face<'_>; 2],
        [ua, ub]: [&Extent2d; 2],
        acc: [Option<Accuracy>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Answer>, BooleanError> {
        let [fa, fb] = faces;
        if !faces
            .iter()
            .any(|f| SurfaceKind::of(f.surface()) == SurfaceKind::Nurbs)
        {
            return Ok(None);
        }
        self.fill(ops, faces, budget, stop)?;
        let (Some((a, ga)), Some((b, gb))) =
            (self.sided(Side::A, fa, ua), self.sided(Side::B, fb, ub))
        else {
            return Ok(None);
        };
        let gaps = [ga, gb];
        let [acc_a, acc_b] = acc;
        let wide = [(acc_a, ga), (acc_b, gb)]
            .map(|(acc, gap)| widened(acc, gap).unwrap_or(Accuracy::ZERO));
        let Closed::Solved(met) = analytic::intersect(
            a.surface,
            a.over,
            b.surface,
            b.over,
            wide,
            ops.a.resolution(),
        ) else {
            return Ok(None);
        };
        let met = match met {
            // A nodal pair's lobes are fitted curves, a little off both surfaces.
            Intersection::Pieces { ref curves, .. }
                if curves.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) =>
            {
                return Ok(None);
            }
            Intersection::Coincident(pieces) => {
                let reach = ops.coincidence(Some(wide[0]), Some(wide[1]));
                let Some(pieces) = own_uv(faces, [&a, &b], &pieces, reach, budget, stop)? else {
                    return Ok(None);
                };
                Intersection::Coincident(pieces)
            }
            // The coincident pieces of a partly coincident pair, as above; its curves are
            // the generator's crossings swept, read as the closed forms give them.
            Intersection::Mixed { ref curves, .. }
                if curves.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) =>
            {
                return Ok(None);
            }
            Intersection::Mixed {
                overlaps,
                curves,
                points,
            } => {
                let reach = ops.coincidence(Some(wide[0]), Some(wide[1]));
                let Some(overlaps) = own_uv(faces, [&a, &b], &overlaps, reach, budget, stop)?
                else {
                    return Ok(None);
                };
                Intersection::Mixed {
                    overlaps,
                    curves,
                    points,
                }
            }
            other => other,
        };
        Ok(Some(Answer { met, gaps }))
    }
}

/// The overlap of two surfaces that are one in the faces' own uv, vertex for vertex. A
/// corner of a flat net's box that the net does not reach (its image need not fill the box)
/// moves to the net's nearest point, so every vertex lies on both faces' surfaces, over their
/// uv boxes. `None` where a net goes half way round a cylinder or more (a polygon across its
/// seam is not one in its uv), or where a vertex is not on both.
fn own_uv(
    faces: [Face<'_>; 2],
    [a, b]: [&Sided<'_>; 2],
    pieces: &[Overlap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Overlap>>, BooleanError> {
    if !(a.open && b.open) {
        return Ok(None);
    }
    let flat = matches!(
        (a.surface, b.surface),
        (Surface::Plane(_), Surface::Plane(_))
    );
    let moves = if flat { 2 } else { 0 };
    let mut out = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let mut own = Overlap {
            on_a: Vec::with_capacity(piece.on_a.len()),
            on_b: Vec::with_capacity(piece.on_b.len()),
        };
        for (&qa, &qb) in piece.on_a.iter().zip(&piece.on_b) {
            let p = a.surface.point(qa);
            let Some([ua, ub]) = on_both(faces, p, moves, reach, budget, stop)? else {
                return Ok(None);
            };
            // A face that is its own surface keeps the uv it was given: across a seam the
            // foot's may be a period away.
            own.on_a.push(if a.read || flat { ua } else { qa });
            own.on_b.push(if b.read || flat { ub } else { qb });
        }
        out.push(own);
    }
    Ok(Some(out))
}

/// The uv on each face's surface, over its uv box, of a point within `reach` of both: `p`, or
/// where it comes to, moved up to `moves` times to the nearest point of the face it is
/// farther from.
fn on_both(
    [fa, fb]: [Face<'_>; 2],
    mut p: Point3,
    moves: usize,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, BooleanError> {
    for _ in 0..=moves {
        let (ua, pa, da) = surface_foot(fa, Side::A, p, budget, stop)?;
        let (ub, pb, db) = surface_foot(fb, Side::B, p, budget, stop)?;
        if da.max(db) <= reach {
            return Ok(Some([ua, ub]));
        }
        p = if da > db { pa } else { pb };
    }
    Ok(None)
}

/// The plane or cylinder `face`, a NURBS face, is within [`Resolution::approx`] over its uv
/// box; `None` where none is proved.
fn read(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, BooleanError> {
    let body = ops.of(side);
    let res: Resolution = ops.a.resolution();
    let (Some(acc), Ok(view)) = (Accuracy::new(res.approx()), face_surface(body, face.id())) else {
        return Ok(None);
    };
    let found = match view.recognized(acc, budget, stop) {
        Ok(Some(r)) if r.deviation <= acc.length() => r,
        Err(BodyqError::Exhausted { limit }) => return Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
        Ok(_) | Err(_) => return Ok(None),
    };
    let gap = found.deviation.mm();
    Ok(
        placed(face.surface(), view.domain(), &found.surface).map(|(surface, over, open)| {
            Reading {
                surface,
                over,
                open,
                gap,
            }
        }),
    )
}

/// The plane or cylinder `on`, a box in its uv holding the image of the net `s` over `uv`,
/// and whether that is less than half a turn of it: the box of the net's points, which holds
/// the image as their weights are positive. A plane is turned in itself so that its x runs
/// along the net's first side, and the box of a flat rectangular wall is then the wall. A
/// cylinder's box goes from the first of the points' angles to the last where they stand on
/// one side of a plane through the axis, and all the way round where they don't.
fn placed(s: &Surface, uv: Extent2d, on: &Surface) -> Option<(Surface, Extent2d, bool)> {
    let Surface::Nurbs(net) = s.restrict(scx_surface::one_period(s, uv)).ok()? else {
        return None;
    };
    let point = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
    let points = || net.points().points().iter().map(point);
    match on {
        Surface::Plane(p) => {
            let f = p.frame();
            let mut rim = net.points().column(0)?.map(point);
            let first = rim.next()?;
            let hint = rim
                .map(|q| q - first)
                .find(|d| d.length() > 0.0)
                .unwrap_or_else(|| f.x().as_vec());
            let p = Plane::new(Frame::new(f.origin(), f.z().as_vec(), hint)?);
            let over = Extent2d::hull(points().map(|q| {
                let d = q - p.frame().origin();
                Point2::new(d.dot(p.frame().x().as_vec()), d.dot(p.frame().y().as_vec()))
            }))?;
            Some((Surface::Plane(p), over, true))
        }
        Surface::Cylinder(c) => {
            let f = c.frame();
            let (x, y) = (f.x().as_vec(), f.y().as_vec());
            let z = f.z().as_vec() * c.sense().sign();
            let local = || {
                points().map(|q| {
                    let d = q - f.origin();
                    (d.dot(x), d.dot(y), d.dot(z))
                })
            };
            // The angles are taken from the points' mean direction, so a net across the
            // frame's x has one range of them.
            let (mx, my) = local().fold((0.0, 0.0), |(a, b), (x, y, _)| (a + x, b + y));
            let open = local().all(|(x, y, _)| x * mx + y * my > 0.0);
            let mid = fmath::atan2(my, mx);
            let over = Extent2d::hull(local().flat_map(|(x, y, v)| {
                let u = if open {
                    let a = mid + fmath::atan2(mx * y - my * x, mx * x + my * y);
                    [a, a]
                } else {
                    [0.0, TAU]
                };
                u.map(|u| c.from_step(Point2::new(u, v)))
            }))?;
            Some((on.clone(), over, open))
        }
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::frame::Sense;
    use scx_num::vector3d::Vec3;
    use scx_surface::Cylinder;

    use super::*;

    /// The box of a cylinder read holds the net on it, whichever way its axis runs and
    /// however the net stands along it.
    #[test]
    fn a_cylinders_box_holds_its_net() {
        let frame = Frame::new(
            Point3::new(3.0, -2.0, 7.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(0.0, 1.0, -1.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let on = Cylinder::new(frame, Length::from_mm(10.0), sense).unwrap();
            let end = on.from_step(Point2::new(TAU, 0.0)).x;
            let uv = Extent2d::from_bounds(0.0, -20.0, end, 50.0).unwrap();
            let net = Surface::Nurbs(std::sync::Arc::new(on.to_nurbs(&uv).unwrap()));
            let (surface, over, open) = placed(&net, uv, &Surface::Cylinder(on)).unwrap();
            assert!(!open);
            for i in 0..=8 {
                for j in 0..=4 {
                    let q = Point2::new(end * f64::from(i) / 8.0, -20.0 + 17.5 * f64::from(j));
                    assert!(surface.point(q).distance(net.point(q)) < 1e-12);
                    assert!(over.contains_point(q, 1e-12), "{sense:?} {q:?} {over:?}");
                }
            }
        }
    }

    /// A net over a quarter of a cylinder is given that quarter, wherever it starts.
    #[test]
    fn a_quarter_of_a_cylinder_is_given_its_quarter() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let on = Cylinder::new(frame, Length::from_mm(5.0), sense).unwrap();
            let turn = on.from_step(Point2::new(TAU, 0.0)).x;
            for from in [0.0, 0.1, 0.45, 0.7] {
                let uv =
                    Extent2d::from_bounds(from * turn, 1.0, (from + 0.25) * turn, 4.0).unwrap();
                let net = Surface::Nurbs(std::sync::Arc::new(on.to_nurbs(&uv).unwrap()));
                let (_, over, open) = placed(&net, uv, &Surface::Cylinder(on)).unwrap();
                assert!(open);
                // Whole turns apart at most.
                let off = (over.x_interval().min() - uv.x_interval().min()) / turn;
                assert!(
                    (off - off.round()).abs() < 1e-12,
                    "{sense:?} {from}: {over:?}"
                );
                assert!((over.x_interval().length() - 0.25 * turn).abs() < 1e-12);
                assert!((over.y_interval().min() - 1.0).abs() < 1e-12);
                assert!((over.y_interval().max() - 4.0).abs() < 1e-12);
            }
        }
    }
}
