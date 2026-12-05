// Written for solidcorex. Apache-2.0.

//! The ball's centre conic as a run's spine (row `PF901` group 11).
//!
//! Where a plane and a cylinder meet in an ellipse, the centre of a ball held at constant
//! offsets off both runs along an ellipse too: the offset plane's section of the offset
//! cylinder, the edge's own ellipse drawn in by the ratio of the two radii about where the
//! axis meets the offset plane. A round nearly as tight as its ball has a centre ellipse so
//! small that a plane square to the edge need not meet it at all: no ball's centre lies on that
//! station, and the trace on the edge's own spine is refused. The planes square to the centre's
//! ellipse each hold their centre, so the run is traced on it instead.
//!
//! Both ellipses are read at one parameter, the angle about the axis: the ball whose centre is
//! at `t` touches the cylinder on the ruling through the edge's point at `t`. So a run's ends
//! stay at its edge's, and where two cylinders run on into each other along a ruling, the two
//! runs' balls at the join are the one ball that touches that ruling.
//!
//! The pin builds such rounds along this conic always
//! (`fillet_exact::rational::plane_section`). Here it is the second trace of a chain whose
//! first one failed, so a chain that traces on its edges keeps its net.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{Size, Support};

use super::{ABOVE, Run, TraceEnd};
use crate::TraceError;
use crate::chain::{Chain, curve_of};

/// Whether `e` is an ellipse between a plane and a cylinder.
pub(super) fn may_hold(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let (mut planes, mut cylinders) = (0, 0);
    for s in edge.fins().filter_map(|f| body.face(f.face)) {
        match s.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(_) => cylinders += 1,
            _ => {}
        }
    }
    (planes, cylinders) == (1, 1)
        && matches!(curve_of(body, e), Ok((c, _)) if matches!(c, Curve::Ellipse(_)))
}

/// The centre's ellipse (the module docs) of the ball of `size` at `offsets` off `supports`,
/// which meet in `edge`. `None` where the supports are not a plane and a cylinder meeting in an
/// ellipse, the offsets do not hold along the edge, or the offset cylinder has no radius left.
pub(super) fn conic(
    edge: &Curve,
    supports: &[Support; 2],
    size: Size,
    offsets: [f64; 2],
) -> Option<Curve> {
    let (Curve::Ellipse(edge), Size::Constant(_) | Size::Offsets(_)) = (edge, size) else {
        return None;
    };
    let [s0, s1] = supports;
    let [o0, o1] = [(s0, offsets[0]), (s1, offsets[1])].map(|(s, o)| o * s.side().sign());
    let (plane, off, cylinder, out) = match (s0.surface(), s1.surface()) {
        (p @ Surface::Plane(_), Surface::Cylinder(c)) => (p, o0, c, o1),
        (Surface::Cylinder(c), p @ Surface::Plane(_)) => (p, o1, c, o0),
        _ => return None,
    };
    let n = plane.normal(Point2::ORIGIN, ABOVE)?.as_vec();
    let q = plane.point(Point2::ORIGIN) + n * off;
    let (at, axis) = (cylinder.frame().origin(), cylinder.frame().z().as_vec());
    let facing = cylinder.normal(Point2::ORIGIN).as_vec();
    let outward = facing.dot(cylinder.point(Point2::ORIGIN) - at).signum();
    let drawn = 1.0 + out * outward / cylinder.radius().mm();
    let centre = at + axis * ((q - at).dot(n) / axis.dot(n));
    if !(drawn > 0.0 && centre.is_finite()) {
        return None;
    }
    let f = edge.frame();
    let frame = Frame::new(centre, f.z().as_vec(), f.x().as_vec())?;
    let semi = [edge.semi_x(), edge.semi_y()].map(|s| Length::from_mm(s.mm() * drawn));
    Ellipse::new(frame, semi[0], semi[1], edge.sense())
        .ok()
        .map(Curve::Ellipse)
}

/// The ball of `run` at its edge's end `i` (0 its start), with the station's bound, where
/// both its rails reach the join there; `None` where either does not.
pub(super) fn end_ball(
    body: &Brep,
    run: &Run,
    i: usize,
    budget: &mut Budget,
) -> Result<Option<(Point3, f64)>, TraceError> {
    let [a, b] = run.ends().map(|e| e.get(i).copied());
    if !(matches!(a, Some(TraceEnd::Join { .. })) && matches!(b, Some(TraceEnd::Join { .. }))) {
        return Ok(None);
    }
    let (_, ts) = curve_of(body, run.edge())?;
    let t = if i == 0 { ts[0] } else { ts[1] };
    let blend = run.blend();
    budget.charge(1)?;
    blend
        .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
        .map(|s| Some((s.centre(), s.bound())))
        .map_err(|cause| TraceError::Station {
            edge: run.edge(),
            cause,
        })
}

/// Where `run`'s rail leaves its face across the smooth seam onto the face of `next`, the
/// link it joins at its edge's end `i` (`j` that end of `next`'s edge): the crossing's
/// certified spine parameter ([`crate::leave::leave`]) and the ball there (rows `PF1006`,
/// `PF1017`). The pin's Join (`join::rolled_sides`, solidcore-blend
/// `fillet_corner/topology/join.rs`; `fillet_geom/p2.rs` at a Join whose mate lies on the face
/// a rail rolled onto) takes the seam at the joint out of the edges between the two blends
/// where one blend's rail rolls over it onto the face the other blend runs on: nothing stands
/// between them there, so they meet in one section, the rolled rail's ball, however far from
/// the vertex the crossing is. The links meet at the crossing's section, and no roll-on piece
/// (row `BL47b`) is built between them. `None` where one rail does not end at the join and the
/// other cross there, the rails' faces are not one shared and one across the seam, no edge at
/// the joint's vertex lies between the crossed face and `next`'s, `next` does not reach its
/// join in both rails, or the rail's crossing is not read or is not that seam's.
pub(super) fn crossing_ball(
    body: &Brep,
    run: &Run,
    i: usize,
    next: &Run,
    j: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3)>, TraceError> {
    let joined = |e: Option<&TraceEnd>| matches!(e, Some(TraceEnd::Join { .. }));
    let ends = run.ends().map(|e| e.get(i).copied());
    let (k, bracket) = match ends {
        [Some(TraceEnd::Boundary { bracket }), b] if joined(b.as_ref()) => (0, bracket),
        [a, Some(TraceEnd::Boundary { bracket })] if joined(a.as_ref()) => (1, bracket),
        _ => return Ok(None),
    };
    if !next.ends().iter().all(|e| joined(e.get(j))) {
        return Ok(None);
    }
    let (faces, theirs) = (run.faces(), next.faces());
    let (Some(&off), Some(&kept)) = (faces.get(k), faces.get(1 - k)) else {
        return Ok(None);
    };
    if theirs.contains(&off) || !theirs.contains(&kept) {
        return Ok(None);
    }
    let Some(across) = (0..2).find(|&m| theirs.get(m).is_some_and(|f| !faces.contains(f))) else {
        return Ok(None);
    };
    let Some(&onto) = theirs.get(across) else {
        return Ok(None);
    };
    // the seam the rail rolls over is an edge at the joint between the crossed face and
    // `next`'s face across (the pin's `rolled_sides`), read before the certified crossing is
    // (its cost)
    let edge = body
        .edge(run.edge())
        .ok_or_else(|| TraceError::NoEdge { edge: run.edge() })?;
    let vertex = if i == 0 { edge.start() } else { edge.end() };
    let seam =
        |faces: Vec<FaceId>| faces.len() == 2 && faces.contains(&off) && faces.contains(&onto);
    if !vertex
        .edges()
        .any(|e| seam(e.fins().map(|f| f.face).collect()))
    {
        return Ok(None);
    }
    let l = match crate::leave::leave(body, run, k, i, bracket, true, budget, stop) {
        Ok(l) => l,
        // no crossing read there: the leaves read it as their own ([`crate::leave::leaves_read`])
        Err(TraceError::NoCrossing { .. } | TraceError::Grazing { .. }) => return Ok(None),
        Err(cause) => return Err(cause),
    };
    if !l.smooth() || l.onto() != onto {
        return Ok(None);
    }
    let [a, b] = l.t();
    let t = 0.5 * (a + b);
    let blend = run.blend();
    blend
        .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
        .map(|st| Some((t, st.centre())))
        .map_err(|cause| TraceError::Station {
            edge: run.edge(),
            cause,
        })
}

/// Whether the runs of `chain` meet at each join both of whose runs reach it in one ball, its
/// centres within `tol` and the stations' bounds: runs on their own spines need not.
pub(super) fn joined(
    body: &Brep,
    chain: &Chain,
    runs: &[Run],
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    let ahead = |k: usize| {
        chain
            .links()
            .get(k)
            .map_or(1, |l| usize::from(l.is_forward()))
    };
    let pairs = runs.len() - usize::from(!chain.is_closed());
    for k in 0..pairs {
        let next = (k + 1) % runs.len();
        let (Some(a), Some(b)) = (runs.get(k), runs.get(next)) else {
            continue;
        };
        let (Some((p, ep)), Some((q, eq))) = (
            end_ball(body, a, ahead(k), budget)?,
            end_ball(body, b, 1 - ahead(next), budget)?,
        ) else {
            continue;
        };
        if !((p - q).length() <= tol + ep + eq) {
            return Ok(false);
        }
    }
    Ok(true)
}
