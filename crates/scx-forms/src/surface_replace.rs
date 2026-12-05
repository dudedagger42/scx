// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_surface_replace.rs`
// (pin 08ddd4cd09), which has no upstream.
// Changes: the support is an `scx_surface::Surface`. The pin's `EvalSurface::Nurbs` is
// `Surface::Nurbs`: its controls are read as Cartesian points and weights (the pin divided
// homogeneous points), in the net's order (`u` outer, the pin's was `v` outer), and its
// `closed` flags are worked out here as the pin's `eval::uv::closed` worked them out (clamped
// knots and first and last rows the same within `1e-9` of the net's extent), since scx keeps
// no such flag. The pin's `EvalSurface::Revolved` is a `Surface::Procedural` revolution or a
// cylinder, cone, sphere or torus (which the pin's `eval_surface` made revolutions): its
// profile's controls are the first row of the exact net (the profile turned by no angle), its
// frame the world's (scx procedurals carry no separate transform), and `maximum_height` takes
// the face's uv box for the analytic kinds' nets. The pin's `EvalSurface::Plane` is
// `Surface::Plane`. Every other kind is unqualified, as the pin left them.
//! Positive-weight support qualification for replacing a planar face by a skin: conservative
//! control-hull bounds of each support against half-spaces. A support whose hull is not known
//! stays unqualified.

use std::collections::BTreeMap;

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Surface};

/// An oriented plane, with its supplied normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HalfSpace {
    /// A point of the plane.
    pub origin: Point3,
    /// The outward normal, unit as supplied.
    pub normal: Vec3,
}

impl HalfSpace {
    /// The plane of the oriented axes `x` and `y` through `origin`, its normal `x × y`.
    #[must_use]
    pub fn from_axes(origin: Point3, x: Vec3, y: Vec3) -> Self {
        Self {
            origin,
            normal: x.cross(y),
        }
    }

    /// The signed support height of `point`.
    #[must_use]
    pub fn height(self, point: Point3) -> f64 {
        (point - self.origin).dot(self.normal)
    }
}

/// The most controls a hull may have (the pin's).
pub const MAX_HULL: usize = 262_144;
/// The smallest weight a hull control may have (the pin's).
const MIN_WEIGHT: f64 = 1e-12;
/// How near two rows' controls are to be the same row of a closed net, relative to the net's
/// extent and the weights' size (the pin's `eval::uv::CLOSED`).
const CLOSED: f64 = 1e-9;
/// The most span, plane and coefficient tests [`strictly_inside`] makes (the pin's).
const MAX_WORK: usize = 5_000_000;

/// The finite Cartesian controls of a bounded, positive-weight rational hull given by its
/// homogeneous controls `[w x, w y, w z, w]`; `None` for none, more than [`MAX_HULL`], or one
/// not finite or of weight at most `1e-12`.
#[must_use]
pub fn points(homogeneous: &[[f64; 4]]) -> Option<Vec<Point3>> {
    if homogeneous.is_empty() || homogeneous.len() > MAX_HULL {
        return None;
    }
    homogeneous
        .iter()
        .map(|&[x, y, z, w]| {
            if ![x, y, z, w].into_iter().all(f64::is_finite) || w <= MIN_WEIGHT {
                return None;
            }
            let point = Point3::new(x / w, y / w, z / w);
            point.is_finite().then_some(point)
        })
        .collect()
}

/// [`points`] of a NURBS surface's net, in its order.
fn net_points(surface: &NurbsSurface<3>) -> Option<Vec<Point3>> {
    let net = surface.points().points();
    if net.is_empty() || net.len() > MAX_HULL {
        return None;
    }
    let weight = |k: usize| {
        surface
            .weights()
            .map_or(Some(1.0), |w| w.points().get(k).copied())
    };
    net.iter()
        .enumerate()
        .map(|(k, &p)| {
            let w = weight(k)?;
            let point = Point3::from(p);
            (w.is_finite() && w > MIN_WEIGHT && point.is_finite()).then_some(point)
        })
        .collect()
}

/// Whether the knots of degree `p` over `n` controls are clamped at both ends, their outermost
/// knots free (the pin's `eval::uv::clamped`).
fn clamped(p: usize, n: usize, k: &[f64]) -> bool {
    let Some(last) = n.checked_add(p) else {
        return false;
    };
    let ends = |r: core::ops::RangeInclusive<usize>| {
        k.get(r)
            .is_some_and(|s| s.windows(2).all(|w| matches!(w, [a, b] if a == b)))
    };
    p >= 1 && last.checked_add(1) == Some(k.len()) && ends(1..=p) && ends(n..=last - 1)
}

/// Whether a NURBS surface closes on itself along either direction: its knots clamped there
/// and its first and last rows the same points with the same weights (the pin's
/// `eval::uv::closed`, which its `EvalSurface::Nurbs` carried as `closed`).
fn closed(surface: &NurbsSurface<3>) -> bool {
    let net = surface.points();
    let (nu, nv) = (net.nrows(), net.ncols());
    if nu < 2 || nv < 2 {
        return false;
    }
    let Some(extent) =
        scx_num::extent3d::Extent3d::hull(net.points().iter().map(|&p| Point3::from(p)))
            .map(|e| e.max().distance(e.min()))
            .filter(|e| e.is_finite() && *e > 0.0)
    else {
        return false;
    };
    let weight = |i: usize, j: usize| {
        surface
            .weights()
            .map_or(Some(1.0), |w| w.get(i, j).copied())
    };
    let same = |a: (usize, usize), b: (usize, usize)| {
        let (Some(p), Some(q), Some(wp), Some(wq)) = (
            net.get(a.0, a.1),
            net.get(b.0, b.1),
            weight(a.0, a.1),
            weight(b.0, b.1),
        ) else {
            return false;
        };
        Point3::from(*p).distance(Point3::from(*q)) <= CLOSED * extent
            && (wp - wq).abs() <= CLOSED * wp.abs().max(wq.abs())
    };
    let along = |axis: ParamAxis, n: usize| {
        let kv = surface.knot_vector(axis);
        clamped(kv.degree(), n, kv.knots())
    };
    let u = along(ParamAxis::U, nu) && (0..nv).all(|j| same((0, j), (nu - 1, j)));
    let v = along(ParamAxis::V, nv) && (0..nu).all(|i| same((i, 0), (i, nv - 1)));
    u || v
}

/// A surface's complete positive support hull, or the hull of a planar face's boundary
/// controls `planar_boundary` (homogeneous); `None` for a closed NURBS surface and for every
/// kind but a plane and a NURBS surface.
#[must_use]
pub fn hull(surface: &Surface, planar_boundary: &[[f64; 4]]) -> Option<Vec<Point3>> {
    match surface {
        Surface::Nurbs(n) if !closed(n) => net_points(n),
        Surface::Plane(_) => points(planar_boundary),
        _ => None,
    }
}

/// The largest signed height above `plane` of an untrimmed support: an upper bound for its
/// face. A plane's from its face's boundary controls, a NURBS surface's from its controls, a
/// surface of revolution's from its profile's controls turned about the axis; `None` for
/// every other kind and for controls [`points`] refuses.
///
/// The pin took cylinders, cones, spheres and tori as revolutions (`eval_surface`): a
/// cylinder's or cone's generator over the face's heights, a sphere's whole meridian and a
/// torus's whole tube circle. They are read here the same way, the profile being the first
/// row of the kind's exact net over `face` (the face's uv box), with the whole of `v` for a
/// sphere or torus.
#[must_use]
pub fn maximum_height(
    surface: &Surface,
    planar_boundary: &[[f64; 4]],
    face: &Extent2d,
    plane: HalfSpace,
) -> Option<f64> {
    let values: Vec<f64> = match surface {
        Surface::Plane(_) => points(planar_boundary)?
            .into_iter()
            .map(|p| plane.height(p))
            .collect(),
        Surface::Nurbs(n) => net_points(n)?
            .into_iter()
            .map(|p| plane.height(p))
            .collect(),
        Surface::Procedural(p) => {
            let Definition::Revolution(r) = p.definition() else {
                return None;
            };
            revolution_heights(p.net(), r.origin(), r.axis().as_vec(), plane)?
        }
        Surface::Cylinder(c) => {
            let net = c.to_nurbs(face).ok()?;
            revolution_heights(&net, c.frame().origin(), c.frame().z().as_vec(), plane)?
        }
        Surface::Cone(c) => {
            let net = c.to_nurbs(face).ok()?;
            revolution_heights(&net, c.frame().origin(), c.frame().z().as_vec(), plane)?
        }
        Surface::Sphere(s) => {
            let net = s
                .to_nurbs(&face.with_y_interval(Extent1d::new(0.0, 1.0)?))
                .ok()?;
            revolution_heights(&net, s.frame().origin(), s.frame().z().as_vec(), plane)?
        }
        Surface::Torus(t) => {
            let net = t
                .to_nurbs(&face.with_y_interval(Extent1d::new(0.0, 1.0)?))
                .ok()?;
            revolution_heights(&net, t.frame().origin(), t.frame().z().as_vec(), plane)?
        }
        _ => return None,
    };
    if values.iter().any(|height| !height.is_finite()) {
        None
    } else {
        values.into_iter().reduce(f64::max)
    }
}

/// The heights of a revolution's profile controls (the first row of its exact net, the
/// profile turned by no angle) turned about `axis` through `origin`: the pin's
/// `EvalSurface::Revolved` arm of `maximum_height`.
fn revolution_heights(
    net: &NurbsSurface<3>,
    origin: Point3,
    axis: Vec3,
    plane: HalfSpace,
) -> Option<Vec<f64>> {
    let n = plane.normal;
    let parallel = n.dot(axis);
    let radial = (n - axis * parallel).length();
    let offset = (origin - plane.origin).dot(n);
    let profile = net.points().row(0)?;
    let weights = net.weights().map(|w| w.row(0));
    let profile: Vec<_> = profile
        .iter()
        .enumerate()
        .map(|(j, &q)| {
            let w = weights.map_or(Some(1.0), |w| w.and_then(|w| w.get(j)).copied())?;
            Some([q[0] * w, q[1] * w, q[2] * w, w])
        })
        .collect::<Option<_>>()?;
    Some(
        points(&profile)?
            .into_iter()
            .map(|q| {
                let d = q - origin;
                let axial = d.dot(axis);
                offset + axial * parallel + (d - axis * axial).length() * radial
            })
            .collect(),
    )
}

/// Whether a bounded hull stays in every half-space, within `tolerance`.
#[must_use]
pub fn inside(hull: &[Point3], planes: &[HalfSpace], tolerance: f64) -> bool {
    tolerance.is_finite()
        && !hull.is_empty()
        && hull.iter().all(|&point| {
            planes.iter().all(|plane| {
                let height = plane.height(point);
                height.is_finite() && height <= tolerance
            })
        })
}

/// Whether every control lies on `plane` within `tolerance`.
#[must_use]
pub fn coplanar(hull: &[Point3], plane: HalfSpace, tolerance: f64) -> bool {
    tolerance.is_finite()
        && !hull.is_empty()
        && hull
            .iter()
            .all(|&point| plane.height(point).abs() <= tolerance)
}

/// The spans `degree..count` of nonzero length.
fn spans(degree: usize, count: usize, knots: &[f64]) -> Vec<usize> {
    (degree..count)
        .filter(|&i| {
            knots
                .get(i)
                .zip(knots.get(i + 1))
                .is_some_and(|(a, b)| b > a)
        })
        .collect()
}

/// Whether every nonempty tensor span has a control strictly inside each plane (below it by
/// more than `epsilon`): positive basis weights then keep the patch from lying wholly in a
/// contact plane. For a surface other than a NURBS surface, whether each plane has a control
/// of `hull` strictly inside it. `hull` is the surface's [`hull`], in its net's order.
#[must_use]
pub fn strictly_inside(
    surface: &Surface,
    hull: &[Point3],
    planes: &[HalfSpace],
    epsilon: f64,
) -> bool {
    if !epsilon.is_finite() || epsilon < 0.0 {
        return false;
    }
    let Surface::Nurbs(n) = surface else {
        return planes
            .iter()
            .all(|plane| hull.iter().any(|&p| plane.height(p) < -epsilon));
    };
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let (pu, pv) = (ku.degree(), kv.degree());
    let (nu, nv) = (ku.point_count(), kv.point_count());
    if nu.checked_mul(nv) != Some(hull.len()) || pu >= nu || pv >= nv {
        return false;
    }
    let u = spans(pu, nu, ku.knots());
    let v = spans(pv, nv, kv.knots());
    let work = u
        .len()
        .saturating_mul(v.len())
        .saturating_mul(planes.len())
        .saturating_mul(pu + 1)
        .saturating_mul(pv + 1);
    if work > MAX_WORK || u.is_empty() || v.is_empty() {
        return false;
    }
    v.iter().all(|&v| {
        u.iter().all(|&u| {
            planes.iter().all(|plane| {
                (v - pv..=v).any(|j| {
                    (u - pu..=u).any(|i| {
                        hull.get(i * nv + j)
                            .is_some_and(|&p| plane.height(p) < -epsilon)
                    })
                })
            })
        })
    })
}

/// The scale-aware separation epsilon of the qualified replacement: `relative` of `size`,
/// and at least `relative`.
#[must_use]
pub fn epsilon(size: f64, relative: f64) -> f64 {
    (size * relative).max(relative)
}

/// The reversed support axis.
#[must_use]
pub fn reverse_axis(axis: Vec3) -> Vec3 {
    -axis
}

/// The finest and coarsest replacement tolerance qualified (the pin's ops
/// `replacement_contacts`, `1e-9..=0.1`).
const TOLERANCE_RANGE: core::ops::RangeInclusive<f64> = 1e-9..=0.1;
/// The relative separation of a contact and of a skin face strictly inside the walls (the
/// pin's `1e-9` and `1e-10`).
const CONTACT_RELATIVE: f64 = 1e-9;
/// See [`CONTACT_RELATIVE`].
const INSIDE_RELATIVE: f64 = 1e-10;
/// The most base wall corners read (the pin's `8192`).
const MAX_CORNERS: usize = 8192;
/// The most skin edge uses read (the pin's `16_384`).
const MAX_RIM_EDGES: usize = 16_384;

/// Exact support and trim data for one face, in canonical body order.
#[derive(Debug, Clone)]
pub struct SupportFace {
    /// The face's surface.
    pub surface: Surface,
    /// The face's uv box (an analytic support's bound reads its net over it).
    pub domain: Extent2d,
    /// Homogeneous trim controls, if every edge gives a control hull.
    pub boundary: Option<Vec<[f64; 4]>>,
    /// Whether the trim is one loop of straight edges with known controls.
    pub linear_loop: bool,
    /// Edge uses over all of the face's trim loops.
    pub edge_count: usize,
}

impl SupportFace {
    fn height(&self, support: HalfSpace) -> Option<f64> {
        maximum_height(
            &self.surface,
            self.boundary.as_deref().unwrap_or_default(),
            &self.domain,
            support,
        )
    }
}

/// Base wall indices, each with the skin faces lying on that wall.
pub type WallContacts = BTreeMap<usize, Vec<usize>>;

/// Qualify a matched skin for sewing in place of the planar face `opening` (the pin's ops
/// `replacement_contacts`). For a subtraction, `cut_planes` holds every base wall plane in
/// face order; the contacts returned name the coincident skin faces to difference in each
/// wall's plane before sewing. An empty map sews the skin unchanged to the opening; `None`
/// leaves it unqualified. Faces are read lazily, so geometry that does not qualify stops the
/// reading early, and a face that fails to read ends it with its error.
///
/// # Errors
///
/// The first error a face iterator yields.
pub fn replacement_contacts<E>(
    opening: usize,
    selected: HalfSpace,
    cut_planes: Option<&[HalfSpace]>,
    size: f64,
    tolerance: f64,
    base_faces: impl Iterator<Item = Result<SupportFace, E>>,
    skin_faces: impl Iterator<Item = Result<SupportFace, E>>,
) -> Result<Option<WallContacts>, E> {
    if !tolerance.is_finite() || !TOLERANCE_RANGE.contains(&tolerance) {
        return Ok(None);
    }
    let opposite = HalfSpace {
        normal: reverse_axis(selected.normal),
        ..selected
    };
    let epsilon = epsilon(size, CONTACT_RELATIVE);
    let mut corners = Vec::new();
    for face in base_faces {
        let face = face?;
        if cut_planes.is_some() {
            if !face.linear_loop {
                return Ok(None);
            }
            let Some(boundary) = face.boundary.as_deref() else {
                return Ok(None);
            };
            if boundary.len() > MAX_CORNERS.saturating_sub(corners.len()) {
                return Ok(None);
            }
            let Some(points) = points(boundary) else {
                return Ok(None);
            };
            corners.extend(points);
        } else if face
            .height(selected)
            .is_none_or(|height| height > epsilon.min(tolerance))
        {
            return Ok(None);
        }
    }
    if cut_planes.is_some_and(|walls| !inside(&corners, walls, tolerance)) {
        return Ok(None);
    }

    let mut contacts = WallContacts::new();
    let mut rim_count = 0usize;
    for (index, face) in skin_faces.enumerate() {
        let face = face?;
        rim_count = rim_count.saturating_add(face.edge_count);
        if rim_count > MAX_RIM_EDGES {
            return Ok(None);
        }
        if let Some(walls) = cut_planes {
            let Some(hull) = hull(&face.surface, face.boundary.as_deref().unwrap_or_default())
            else {
                return Ok(None);
            };
            if !inside(&hull, walls, tolerance) {
                return Ok(None);
            }
            let mut on_wall = walls
                .iter()
                .enumerate()
                .filter(|(_, wall)| coplanar(&hull, **wall, epsilon));
            if let Some((wall, _)) = on_wall.next() {
                if wall == opening || on_wall.next().is_some() {
                    return Ok(None);
                }
                contacts.entry(wall).or_default().push(index);
            } else if !strictly_inside(
                &face.surface,
                &hull,
                walls,
                self::epsilon(size, INSIDE_RELATIVE),
            ) {
                return Ok(None);
            }
        } else {
            if face
                .height(opposite)
                .is_none_or(|height| height > epsilon.min(tolerance))
            {
                return Ok(None);
            }
            let departs = match &face.surface {
                Surface::Nurbs(n) => net_points(n).is_some_and(|hull| {
                    strictly_inside(&face.surface, &hull, &[opposite], epsilon)
                }),
                _ => face.height(selected).is_some_and(|height| height > epsilon),
            };
            if !departs {
                return Ok(None);
            }
        }
    }
    Ok(Some(contacts))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    fn bilinear(rows: [[[f64; 3]; 2]; 2]) -> Surface {
        let kv = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = rows.into_iter().flatten().collect();
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
    }

    #[test]
    fn support_hulls_preserve_half_space_and_contact_qualification() {
        let plane = HalfSpace::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y);
        let controls = [
            [0., 0., -1., 1.],
            [1., 0., -1., 1.],
            [0., 1., 0., 1.],
            [1., 1., 0., 1.],
        ];
        let points = points(&controls).unwrap();
        // The same four controls, row `i` the `u` index.
        let surface = bilinear([[[0., 0., -1.], [0., 1., 0.]], [[1., 0., -1.], [1., 1., 0.]]]);
        assert_eq!(maximum_height(&surface, &[], &unit_box(), plane), Some(0.));
        assert!(inside(&points, &[plane], 0.));
        assert!(strictly_inside(&surface, &points, &[plane], 1e-9));
        assert!(!coplanar(&points, plane, 1e-9));
        assert!(!inside(
            &points,
            &[HalfSpace {
                normal: -plane.normal,
                ..plane
            }],
            1e-9
        ));
        let flat = [
            Point3::ORIGIN,
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(1., 1., 0.),
        ];
        assert!(coplanar(&flat, plane, 1e-9));
        assert!(!strictly_inside(&surface, &flat, &[plane], 1e-9));
    }

    #[test]
    fn support_hulls_refuse_invalid_controls_and_truncated_tensor() {
        assert!(points(&[]).is_none());
        assert!(points(&[[0., 0., 0., 0.]]).is_none());
        assert!(points(&[[f64::NAN, 0., 0., 1.]]).is_none());
        let surface = bilinear([[[0., 0., 0.], [0., 1., 0.]], [[1., 0., 0.], [1., 1., 0.]]]);
        assert!(!strictly_inside(&surface, &[Point3::ORIGIN], &[], 0.));
    }

    #[test]
    fn a_closed_net_has_no_hull_and_an_open_one_has_its_controls() {
        let open = bilinear([[[0., 0., 0.], [0., 1., 0.]], [[1., 0., 0.], [1., 1., 0.]]]);
        assert_eq!(hull(&open, &[]).map(|h| h.len()), Some(4));
        // Its first and last `u` rows the same: closed along `u`.
        let shut = bilinear([[[0., 0., 0.], [0., 1., 0.]], [[0., 0., 0.], [0., 1., 0.]]]);
        assert_eq!(hull(&shut, &[]), None);
        assert_eq!(
            maximum_height(
                &shut,
                &[],
                &unit_box(),
                HalfSpace::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y)
            ),
            Some(0.)
        );
    }

    fn unit_box() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    #[test]
    fn analytic_kinds_are_bounded_as_the_pins_revolutions() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_surface::{Cylinder, Sphere};
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let up = HalfSpace::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y);
        let side = HalfSpace::from_axes(Point3::ORIGIN, Vec3::Y, Vec3::Z);
        // A cylinder of radius 2 over the face's heights 0 to 3: its generator turned.
        let cylinder =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
        let face = Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap();
        let height = |s: &Surface, f: &Extent2d, p| maximum_height(s, &[], f, p).unwrap();
        assert!((height(&cylinder, &face, up) - 3.0).abs() < 1e-12);
        assert!((height(&cylinder, &face, side) - 2.0).abs() < 1e-12);
        // A sphere of radius 2 on a small cap near its north pole: still its whole meridian.
        let sphere =
            Surface::Sphere(Sphere::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
        let cap = Extent2d::from_bounds(0.0, 0.9, 0.25, 1.0).unwrap();
        assert!((height(&sphere, &cap, up) - 2.0).abs() < 1e-12);
        assert!((height(&sphere, &cap, side) - 2.0).abs() < 1e-12);
        assert_eq!(hull(&cylinder, &[]), None);
    }

    #[test]
    fn a_revolution_is_bounded_by_its_profile_turned_about_the_axis() {
        use scx_curve::{Curve, Line};
        use scx_num::extent1d::Extent1d;
        use scx_surface::{Procedural, Revolution};
        // A cone's band: radius 2 at height 0 to radius 2.5 at height 1, about z.
        let line =
            Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.5, 0.0, 1.0)).unwrap());
        let range = Extent1d::new(0.0, 1.0).unwrap();
        let rev = Revolution::new(&line, range, Point3::ORIGIN, Vec3::Z).unwrap();
        let cone = Surface::Procedural(Arc::new(Procedural::new(rev).unwrap()));
        let up = HalfSpace::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y);
        assert_eq!(maximum_height(&cone, &[], &unit_box(), up), Some(1.0));
        let side = HalfSpace::from_axes(Point3::ORIGIN, Vec3::Y, Vec3::Z);
        assert_eq!(maximum_height(&cone, &[], &unit_box(), side), Some(2.5));
        assert_eq!(hull(&cone, &[]), None);
    }

    #[test]
    fn a_skin_over_an_opening_qualifies_and_one_under_it_does_not() {
        let face = |surface: Surface| SupportFace {
            surface,
            domain: unit_box(),
            boundary: None,
            linear_loop: false,
            edge_count: 4,
        };
        let below = face(bilinear([
            [[0., 0., -1.], [0., 1., -1.]],
            [[1., 0., 0.], [1., 1., 0.]],
        ]));
        let above = face(bilinear([
            [[0., 0., 0.], [0., 1., 0.]],
            [[1., 0., 1.], [1., 1., 1.]],
        ]));
        let selected = HalfSpace::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y);
        let run = |tolerance, skin: &SupportFace| {
            replacement_contacts::<()>(
                0,
                selected,
                None,
                1.0,
                tolerance,
                [Ok(below.clone())].into_iter(),
                [Ok(skin.clone())].into_iter(),
            )
        };
        assert_eq!(run(1e-6, &above), Ok(Some(WallContacts::new())));
        // A skin back under the opening, a tolerance out of range: not qualified.
        assert_eq!(run(1e-6, &below), Ok(None));
        assert_eq!(run(1.0, &above), Ok(None));
        // A face that fails to read ends the reading with its error.
        let failed = replacement_contacts(
            0,
            selected,
            None,
            1.0,
            1e-6,
            [Ok(below.clone())].into_iter(),
            [Err("unread")].into_iter(),
        );
        assert_eq!(failed, Err("unread"));
    }
}
