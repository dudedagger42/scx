// Written for solidcorex. Apache-2.0.
//! Changes of representation that leave a solid's point set as it was: a face split by a
//! plane (`scx_boolean::split_faces`), an edge cut in two (`Draft::split_edge`) and a closed
//! face's seam turned (`scx_brep::seam::turn_seam`). [`apply`] checks that the change kept
//! the volume (`1e-12` relative) and that the body still passes the checker, so a split that
//! moved the solid is a set-up failure, never a blend verdict.
//!
//! What `split_faces` takes (its docs; the plane cuts confirmed by `suite_selftest` at scx
//! `59563c0e`): planes, cylinders, cones and spheres as tools, a torus or NURBS tool
//! `Unsupported`. A plane through a cylinder's wall square to its axis (a circle), slanted
//! (an ellipse, gentle or steep, or leaving the wall through a rim) and along it (two lines,
//! through the axis or off it) splits it, and two planes crossing on the wall in one call
//! split it too (a plane's crossings are closed forms on any face). Two non-plane tools
//! that may cross on a curved face are `Unsupported`. An [`Alter::Plane`] splits only the
//! face it names.

use scx_boolean::{Tool, split_faces};
use scx_brep::Brep;
use scx_brep::seam::{Gap, SeamRoom, turn_seam};
use scx_curve::Curve;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

use super::judge::sound;
use super::run::{doc, p3, try_edge_at, try_face_at, vol, with_cx};

/// A change of representation that leaves the solid's point set as it was.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Alter {
    /// Split the face through `face_at` by the plane through `origin` with `normal`.
    Plane {
        /// A point inside the face, off its edges.
        face_at: [f64; 3],
        /// A point of the plane.
        origin: [f64; 3],
        /// The plane's normal (need not be a unit vector).
        normal: [f64; 3],
    },
    /// Cut the edge through `edge_at` in two at the point of it nearest `at`.
    Edge {
        /// A point on the edge, off its ends.
        edge_at: [f64; 3],
        /// Where to cut.
        at: [f64; 3],
    },
    /// Turn the seam of the closed face through `face_at` by `by` turns.
    Seam {
        /// A point inside the face.
        face_at: [f64; 3],
        /// The turn, in whole turns.
        by: f64,
    },
}

/// A frame with origin `o` and z axis `n`.
fn frame(o: [f64; 3], n: [f64; 3]) -> Result<Frame, String> {
    let z = Vec3::new(n[0], n[1], n[2]);
    let hint = if n[0].abs() < 0.9 * z.length() {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(p3(o), z, hint).ok_or_else(|| format!("no frame at {o:?} along {n:?}"))
}

/// The face through `face_at` split by the plane through `origin` with `normal`.
///
/// # Errors
///
/// The pick's or `split_faces`'s refusal, or a plane that misses the face (nothing split).
pub fn split_by_plane(
    body: &Brep,
    face_at: [f64; 3],
    origin: [f64; 3],
    normal: [f64; 3],
) -> Result<Brep, String> {
    let face = try_face_at(body, face_at)?;
    let tool = Surface::Plane(Plane::new(frame(origin, normal)?));
    let done = with_cx(|cx| split_faces(body, &[face], &[Tool::Surface(&tool)], cx))
        .map_err(|e| format!("split_faces: {e:?}"))?;
    if done.body.faces().len() <= body.faces().len() {
        return Err(format!("the plane at {origin:?} splits nothing"));
    }
    Ok(done.body)
}

/// The parameter of `curve` nearest `q`, for the curves an edge cut needs.
fn param_near(curve: &Curve, q: [f64; 3]) -> Result<f64, String> {
    let q = p3(q);
    match curve {
        Curve::Line(l) => Ok(l.closest(q).at),
        Curve::Circle(c) => match c.closest(q) {
            scx_curve::Closest::One(f) => Ok(f.at),
            other => Err(format!("no one nearest point on the circle: {other:?}")),
        },
        Curve::Ellipse(c) => match c.closest(q) {
            scx_curve::Closest::One(f) => Ok(f.at),
            other => Err(format!("no one nearest point on the ellipse: {other:?}")),
        },
        other => Err(format!("an edge cut on a {other:?} is not written")),
    }
}

/// The edge through `edge_at` cut in two at its point nearest `at`.
///
/// # Errors
///
/// The pick's, `split_edge`'s or the finish's refusal.
pub fn cut_edge(body: &Brep, edge_at: [f64; 3], at: [f64; 3]) -> Result<Brep, String> {
    let doc = doc();
    let edge = try_edge_at(body, edge_at)?;
    let scx_brep::EdgeShape::Curve { curve, interval } =
        body.edge(edge).ok_or("edge gone")?.shape()
    else {
        return Err("a collapsed edge".into());
    };
    let mut t = param_near(curve, at)?;
    // a closed curve's parameter may come a period off the edge's interval
    if let Some(p) = curve.domain().period() {
        while t < interval.min() {
            t += p;
        }
        while t > interval.max() {
            t -= p;
        }
    }
    let mut d = body.edit();
    d.split_edge(edge, t)
        .map_err(|e| format!("split_edge: {e}"))?;
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish after split_edge: {:?}", u.cause))
}

/// The closed face through `face_at` with its seam turned by `by` turns.
///
/// # Errors
///
/// The pick's, `turn_seam`'s or the finish's refusal.
pub fn turn(body: &Brep, face_at: [f64; 3], by: f64) -> Result<Brep, String> {
    let doc = doc();
    let face = try_face_at(body, face_at)?;
    let mut d = body.edit();
    let room = SeamRoom::Turn {
        by,
        gap: Gap::WHOLE,
    };
    turn_seam(&mut d, face, &room, &doc).map_err(|e| format!("turn_seam: {e:?}"))?;
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish after turn_seam: {:?}", u.cause))
}

/// `body` changed by `alter`, unchecked.
///
/// # Errors
///
/// As the change's own function.
pub fn apply_one(body: &Brep, alter: &Alter) -> Result<Brep, String> {
    match *alter {
        Alter::Plane {
            face_at,
            origin,
            normal,
        } => split_by_plane(body, face_at, origin, normal),
        Alter::Edge { edge_at, at } => cut_edge(body, edge_at, at),
        Alter::Seam { face_at, by } => turn(body, face_at, by),
    }
}

/// `body` changed by each of `alters` in turn; the result keeps `body`'s volume to `1e-12`
/// relative and passes the checker.
///
/// # Errors
///
/// A change's refusal, a moved volume or a body the checker refuses, with the change named.
pub fn apply(body: &Brep, alters: &[Alter]) -> Result<Brep, String> {
    if alters.is_empty() {
        return Ok(body.clone());
    }
    let v0 = vol(body)?;
    let mut b = body.clone();
    for a in alters {
        b = apply_one(&b, a).map_err(|e| format!("{a:?}: {e}"))?;
    }
    let v = vol(&b)?;
    if (v - v0).abs() > 1e-12 * v0.abs() {
        return Err(format!("the changes moved the volume: {v0} to {v}"));
    }
    sound(&b).map_err(|e| format!("the changed body: {e}"))?;
    Ok(b)
}
