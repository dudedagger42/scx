// Written for solidcorex. Apache-2.0.
//! Curved faces (research 72 TS3): a cylinder, cone, sphere or torus face triangulated in
//! its own `uv`, every triangle then checked against its proved chord bound.
//!
//! **Boundary.** Each use's points come from the wireframe's polyline of its edge: the mesh
//! indices are the polyline's, and the `uv` is the use's pcurve at the edge's own sample
//! parameters, never a projection (a seam's two uses are its two pcurves, a period apart).
//! A ring position, not a mesh index, is a triangulation point, so a seam vertex is two
//! points. A pole's (or an apex's) collapsed edge is its pcurve, the segment along `u` at the
//! pole's `v`, cut into steps of the face's pole step, every point the pole's vertex; a
//! triangle with two corners on one pole is the pole itself and is dropped, which leaves the
//! fan of triangles round the pole closed.
//!
//! **Interior points.** A cylinder needs none for the chord: a triangle's sag is bounded by
//! its angle span alone, `2 rho sin²(span/4)`, so the edge samples hold it already. A cone
//! face whose rims' radii differ by more than [`RATIO`] gets rows at radii in even ratio
//! between them, each spaced at the step of the next wider row; a cone to an apex is the
//! fan of its rulings and gets none. Either gets rows for an edge-length bound. A sphere or torus
//! face gets rows of points in latitude (or tube angle), each row's points evenly spaced in
//! longitude at its own circumference, about equilateral in space at a side of `0.8 sqrt(3)`
//! times the enclosing radius the chord allows, and clear of the boundary by `0.4` of a
//! step. A row's step is also at most [`WIDE`] row spacings in the scaled `uv` the face is
//! triangulated in, so near a pole (or a torus's inner equator), where the circumference is
//! small against the scale's, the Delaunay triangles still join adjacent rows rather than
//! spanning several and failing.
//!
//! **The check.** Every triangle is tested on its corners: its normal within 90° of the
//! surface normal at its centroid, its area not only rounding where it has a corner on a pole
//! ([`along_ruling`]), its sides within the edge-length bound, and its sag within the chord:
//! for a cylinder or cone the largest `2 rho_i sin²((phi_i - mid)/2)` over its corners,
//! `mid` the middle of its angle span (the radial deficit `sum w_i rho_i -
//! |sum w_i b_i|` of a point at weights `w` is at most `max_i (rho_i - d . b_i)` for any unit
//! `d`, here the one at `mid`), for a sphere or torus `rho - sqrt(rho² - R²)` with `R` its
//! smallest enclosing circle and `rho` the least radius of curvature (exact for a sphere: the
//! triangle lies in the convex hull of the cap the circle cuts). A triangle that fails gets
//! its centroid as a new point and the face is triangulated again, at most [`ROUNDS`] times.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_brep::{EdgeShape, Face, FaceId, UseGeom};
use scx_curve::arcs::Arcs;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, ln, powf, sin, tan};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::Surface;

use crate::cdt::{CdtError, triangulate};
use crate::error::{TessDefect, TessError, TessRefusal};
use crate::mesh::Mesh;
use crate::spec::{Ask, TessSpec};

/// How many points of a lattice row the size field is read at ([`Rules::narrowed`]).
const FIELD_SAMPLES: u32 = 8;

/// How many times a face is triangulated again with the centroids of its failing triangles
/// before the failure is a defect.
const ROUNDS: usize = 32;

/// The relative room a triangle's bound has over the chord: the rounding of the bound's own
/// arithmetic, so a triangle on an edge sampled exactly at the chord passes.
pub(crate) const SLACK: f64 = 1e-12;

/// A lattice side as a share of the largest the chord allows for an equilateral triangle.
pub(crate) const SIDE: f64 = 0.8;

/// A lattice point's least distance from the boundary, as a share of its row's step.
pub(crate) const CLEAR: f64 = 0.4;

/// The largest ratio of radii between a cone face's rows (or its rims) with none between.
const RATIO: f64 = 1.25;

/// The widest a row's step may be in the triangulation's scaled `uv`, per row spacing:
/// under 2, the Delaunay triangles of staggered rows join adjacent rows.
const WIDE: f64 = 1.5;

/// `sqrt(3) / 2`: an equilateral lattice's row spacing per side.
pub(crate) const ROW: f64 = 0.866_025_403_784_438_6;

/// How a face's sag is bounded and its rows laid.
#[derive(Clone, Copy, Debug)]
enum Kind {
    /// A cylinder (`slope` 0) or cone: radius `r0 + slope v`, `slant` the length per unit
    /// of `v`.
    Ruled { r0: f64, slope: f64, slant: f64 },
    /// A sphere (`centre` 0) or torus: circumference radius `centre + tube cos(psi)` at the
    /// `v` angle `psi`, `rho` the least radius of curvature, `v` the arcs of `v`. A horn
    /// torus (`pinch`) has no least radius: its parallels' radius of curvature, `(centre +
    /// tube cos psi) / -cos psi` inside the tube, falls to 0 at the pole, so `rho` is the
    /// tube's and a triangle's own bound reads its corners' `psi` (see `Rules::bound`).
    Round {
        rho: f64,
        centre: f64,
        tube: f64,
        v: Arcs,
        pinch: bool,
    },
}

/// One curved face's rules: its kind, `u`'s arcs, and the spec's bounds.
#[derive(Clone, Debug)]
pub(crate) struct Rules {
    kind: Kind,
    u: Arcs,
    chord: f64,
    /// The resolution's zone: points closer are one.
    pub(crate) zone: f64,
    angle: Option<f64>,
    /// The sag below which `angle` does not bind ([`TessSpec::angle_floor`]); `0.0` for none.
    floor: f64,
    edge: Option<f64>,
    /// The spec's size field ([`TessSpec::size_field`]).
    ask: Ask,
}

impl Rules {
    /// The rules of `surface` under `spec`, or `None` for a kind that is not curved here.
    pub(crate) fn of(surface: &Surface, spec: &TessSpec) -> Option<Self> {
        let (kind, u) = match surface {
            Surface::Cylinder(c) => {
                let r = c.radius().mm();
                (
                    Kind::Ruled {
                        r0: r,
                        slope: 0.0,
                        slant: 1.0,
                    },
                    Arcs::turn(2.0 * PI * r),
                )
            }
            Surface::Cone(c) => {
                let slope = tan(c.half_angle());
                (
                    Kind::Ruled {
                        r0: c.radius().mm(),
                        slope,
                        slant: sqrt(1.0 + slope * slope),
                    },
                    Arcs::turn(1.0),
                )
            }
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                (
                    Kind::Round {
                        rho: r,
                        centre: 0.0,
                        tube: r,
                        v: Arcs::half(),
                        pinch: false,
                    },
                    Arcs::turn(1.0),
                )
            }
            Surface::Torus(t) => {
                let (big, r) = (t.major().mm(), t.minor().mm());
                (
                    Kind::Round {
                        rho: if t.pole().is_some() {
                            r
                        } else {
                            r.min(big - r)
                        },
                        centre: big,
                        tube: r,
                        v: Arcs::turn(1.0),
                        pinch: t.pole().is_some(),
                    },
                    Arcs::turn(1.0),
                )
            }
            _ => return None,
        };
        Some(Self {
            kind,
            u,
            chord: spec.chord().mm(),
            zone: spec.resolution().zone().mm(),
            angle: spec.angle(),
            floor: spec.angle_floor().map_or(0.0, Length::mm),
            edge: spec.edge_length().map(Length::mm),
            ask: spec.ask(),
        })
    }

    /// The angle step `dphi` of the row at `y` over `phi0..phi1` (called with a size field
    /// set), cut to where the field asks for less: the row's points, spaced `dphi` apart,
    /// are [`SIDE`] of the side asked at its sampled points. The row's spatial speed per
    /// radian is read from those samples (a row is a circle).
    fn narrowed(&self, surface: &Surface, y: f64, phi0: f64, phi1: f64, dphi: f64) -> f64 {
        let step = (phi1 - phi0) / f64::from(FIELD_SAMPLES);
        let at =
            |k: u32| surface.point(Point2::new(self.u.parameter(phi0 + f64::from(k) * step), y));
        let mut out = dphi;
        let mut prev = at(0);
        for k in 1..=FIELD_SAMPLES {
            let next = at(k);
            let speed = (next - prev).length() / step.abs();
            let mid = prev + (next - prev) * 0.5;
            if let Some(a) = self.ask.at(mid).or_else(|| self.ask.at(prev))
                && speed > 0.0
                && speed.is_finite()
            {
                out = out.min(SIDE * a / speed);
            }
            prev = next;
        }
        out
    }

    /// The largest angle step a ruled surface's sag allows at radius `rho`: a quarter turn
    /// at most, as an edge's.
    fn ruled_step(&self, rho: f64) -> f64 {
        let c = self.chord / rho;
        let step = if c < 1.0 {
            2.0 * acos(1.0 - c)
        } else {
            FRAC_PI_2
        };
        let step = step.min(FRAC_PI_2);
        self.angle_at(rho).map_or(step, |a| step.min(a))
    }

    /// The turning bound at radius `rho`: none where a turn sags no more than the floor.
    fn angle_at(&self, rho: f64) -> Option<f64> {
        crate::spec::turn_at(self.angle, self.floor, rho)
    }

    /// A round surface's lattice side: [`SIDE`] of the equilateral side whose enclosing
    /// radius the chord allows, within the angle and edge-length bounds.
    fn round_side(&self, rho: f64) -> f64 {
        let c = self.chord.min(rho);
        let enclosing = sqrt(c * (2.0 * rho - c));
        let mut s = SIDE * 3f64.sqrt() * enclosing;
        s = s.min(rho * FRAC_PI_4);
        if let Some(a) = self.angle_at(rho) {
            s = s.min(SIDE * a * rho);
        }
        if let Some(e) = self.edge {
            s = s.min(SIDE * e);
        }
        s
    }

    /// The angle step along a pole's line: a row's step at the face's widest circumference.
    fn pole_step(&self, rho_max: f64) -> f64 {
        match self.kind {
            Kind::Ruled { .. } => self.ruled_step(rho_max),
            Kind::Round { rho, .. } => (self.round_side(rho) / rho_max).min(FRAC_PI_4),
        }
    }

    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a
    /// test and needs a point inside.
    fn bound(&self, surface: &Surface, t: &Corners) -> Option<Held> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        let ns = surface.normal(g, [Approach::Above; 2])?.as_vec();
        let up = n.dot(ns);
        if up <= 0.0 {
            return None;
        }
        let held = |sag| Held {
            sag,
            leans: leans(up, n),
        };
        let sides = [
            (b - a).length_squared(),
            (c - b).length_squared(),
            (a - c).length_squared(),
        ];
        let longest = sides.iter().copied().fold(0.0, f64::max);
        if let Some(e) = self.edge
            && longest > e * e * (1.0 + SLACK)
        {
            return None;
        }
        let sag = match self.kind {
            Kind::Ruled { r0, slope, .. } => {
                // Each corner off the apex: its angle and radius. An apex has no angle,
                // and its radius is 0, so it adds nothing to the bound below.
                let mut at = [(0.0, 0.0); 3];
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for ((uv, pole), slot) in t.uv.iter().zip(t.pole).zip(at.iter_mut()) {
                    if pole {
                        continue;
                    }
                    let phi = self.u.angle(uv.x);
                    lo = lo.min(phi);
                    hi = hi.max(phi);
                    *slot = (phi, (r0 + slope * uv.y).abs());
                }
                let span = hi - lo;
                if span.is_nan() || span >= PI {
                    return None;
                }
                // The widest corner's radius sags the most over the span (no floor: unread).
                let widest = if self.floor > 0.0 {
                    at.iter().map(|&(_, rho)| rho).fold(0.0, f64::max)
                } else {
                    0.0
                };
                if let Some(a) = self.angle_at(widest)
                    && span > a * (1.0 + SLACK)
                {
                    return None;
                }
                // A point of the triangle at weights `w` lies `sum w_i rho_i - |sum w_i b_i|`
                // inside the surface along its radius (`b_i` a corner's offset from the
                // axis): concave in `w`, and at most `max_i (rho_i - d . b_i)` for every unit
                // `d`. With `d` at the middle of the span that is the largest
                // `2 rho_i sin²((phi_i - mid) / 2)`.
                let mid = 0.5 * (lo + hi);
                at.iter()
                    .map(|&(phi, rho)| {
                        let s = sin(0.5 * (phi - mid));
                        2.0 * rho * s * s
                    })
                    .fold(0.0, f64::max)
            }
            Kind::Round {
                rho,
                centre,
                tube,
                v,
                pinch,
            } => {
                if let Some(a) = self.angle_at(rho)
                    && longest > (a * rho) * (a * rho) * (1.0 + SLACK)
                {
                    return None;
                }
                if pinch {
                    // A horn torus: no one radius of curvature bounds it.
                    let r2 = enclosing_squared(sides, n.length_squared());
                    let sag = pinched_sag(self, t, [centre, tube, rho], v, r2)?;
                    return (sag <= self.chord * (1.0 + SLACK)).then(|| held(sag));
                }
                let r2 = enclosing_squared(sides, n.length_squared());
                if r2.is_nan() || r2 >= rho * rho {
                    return None;
                }
                r2 / (rho + sqrt(rho * rho - r2))
            }
        };
        (sag <= self.chord * (1.0 + SLACK)).then(|| held(sag))
    }
}

/// A triangle within its bounds.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Held {
    /// Its bound on the distance from the surface.
    pub(crate) sag: f64,
    /// It [`leans`] off the surface.
    pub(crate) leans: bool,
}

impl Held {
    /// A plane's triangle.
    pub(crate) const FLAT: Self = Self {
        sag: 0.0,
        leans: false,
    };
}

/// Whether the triangle of normal `n` (any length), `up` along the surface's, leans more than
/// 30 degrees off the surface: its corners run along a strip far thinner than its bend between
/// them. Only there can two neighbours fold back on each other ([`folds`]) where their surfaces
/// do not: two of one face's both lean over 81 degrees, and across an edge where neither leans
/// the two faces themselves meet at a knife edge. Across an edge it is asked at every corner, not
/// only at the middle: a surface that bends away from a knife edge can be near the triangle at
/// its middle and far off it at a corner.
#[inline]
pub(crate) fn leans(up: f64, n: Vec3) -> bool {
    up * up <= 0.75 * n.length_squared()
}

/// Whether a triangle of normal `n` (of any length) [`leans`] at one of its corners, where its
/// surface's unit normals are `normals`.
fn leans_at_a_corner(n: Vec3, normals: &[Vec3; 3]) -> bool {
    normals.iter().any(|m| leans(n.dot(*m), n))
}

/// Whether two neighbours of these normals (any length) fold back on each other: over 171.9
/// degrees apart.
pub(crate) fn folds(n: Vec3, m: Vec3) -> bool {
    const LEAST: f64 = -0.99;
    n.dot(m) < LEAST * n.length() * m.length()
}

/// The most that twice a triangle's area can be where its corners are evaluated points of one
/// straight line, per its longest side `L` and the largest coordinate `M` of its face's points.
///
/// A point of a rational bicubic net is six rounds of `a (1 - t) + b t`, three each way, each
/// within `1.5 eps` of its terms' sizes, on the coordinates and on the weight, then a division:
/// with the net's own rounding within `19 eps M` a coordinate (the weights are positive, so the
/// sizes sum to `M` times the weight) and `33 eps M` in length. Three corners within `e` of a
/// line make a triangle no higher than `2 e` over its longest side: `66 eps M L`. The cross
/// product of two sides is rounded by under `3.5 eps L^2`, with `L <= 2 sqrt(3) M` under
/// `13 eps M L`.
const ON_LINE: f64 = 80.0 * f64::EPSILON;

/// The most times [`refine`] mends a face's folds before it gives up.
const UNFOLDS: usize = 16;

/// A horn torus triangle's bound on its distance from the surface, or `None` when it has none.
///
/// A horn torus has no least radius of curvature: its parallels' radius, `(centre + tube cos
/// psi) / -cos psi` inside the tube, falls to 0 at the pole, and a triangle along the
/// meridian near it is no less flat for that. The two directions are bounded apart and
/// added: the sphere bound at the tube's own radius over the triangle's enclosing circle
/// (the meridian's bend), and across the angle the corners span the radial deficit of a
/// chord inside the largest circumference radius `d` among them, `2 d sin²(span / 4)` (the
/// cone's bound, by the same argument). A corner on the pole has circumference radius 0
/// and no angle.
fn pinched_sag(
    rules: &Rules,
    t: &Corners,
    [centre, tube, rho]: [f64; 3],
    v: Arcs,
    r2: f64,
) -> Option<f64> {
    let mut ring = 0.0_f64;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (uv, on) in t.uv.iter().zip(t.pole) {
        if on {
            continue;
        }
        ring = ring.max((centre + tube * cos(v.angle(uv.y))).abs());
        let phi = rules.u.angle(uv.x);
        lo = lo.min(phi);
        hi = hi.max(phi);
    }
    let span = if lo <= hi { hi - lo } else { 0.0 };
    if span.is_nan() || span >= PI || r2.is_nan() || r2 >= rho * rho {
        return None;
    }
    let s = sin(0.25 * span);
    Some(r2 / (rho + sqrt(rho * rho - r2)) + 2.0 * ring * s * s)
}

/// The squared radius of the smallest circle enclosing a triangle of squared sides `sides`
/// and squared doubled area `area2`: half the longest side for a right or obtuse triangle,
/// the circumradius `abc / (2 |n|)` otherwise.
pub(crate) fn enclosing_squared(sides: [f64; 3], area2: f64) -> f64 {
    let [a, b, c] = sides;
    let longest = a.max(b).max(c);
    if 2.0 * longest >= a + b + c || area2 <= 0.0 {
        return longest / 4.0;
    }
    a * b * c / (4.0 * area2)
}

/// Where a triangle's surface normal is read: its centroid, but in `u` the mean of its
/// corners off a pole, since a pole corner's `u` says nothing of where it is.
#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
pub(crate) fn middle(uv: [Point2; 3], pole: [bool; 3]) -> Point2 {
    let (mut u, mut n) = (0.0, 0.0);
    for (p, on) in uv.iter().zip(pole) {
        if !on {
            u += p.x;
            n += 1.0;
        }
    }
    let g = centroid(uv);
    if n > 0.0 { Point2::new(u / n, g.y) } else { g }
}

/// The mean of a triangle's corners off a pole, `None` when all are on one.
#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
fn off_pole(uv: [Point2; 3], pole: [bool; 3]) -> Option<Point2> {
    let (mut x, mut y, mut n) = (0.0, 0.0, 0.0);
    for (p, on) in uv.iter().zip(pole) {
        if !on {
            x += p.x;
            y += p.y;
            n += 1.0;
        }
    }
    (n > 0.0).then(|| Point2::new(x / n, y / n))
}

/// The normal a triangle's corner on a pole gets ([`pole_normal`]).
enum AtPole {
    /// The surface's limit normal along the triangle's way in.
    Limit(Vec3),
    /// The net's limit was refused (a pole of order above three, or one its enclosure cannot
    /// read): the corner takes the mean of the face's triangles' normals there
    /// ([`average_poles`]), and the face is named in [`crate::PlanStats::averaged_poles`].
    Refused(NurbsSurfaceError),
    /// An analytic surface's first-order limit does not point: the normal at the middle.
    None,
}

/// The net whose points are `surface`'s exactly: a NURBS surface's own, a blend's placed net.
fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => p.exact_net(),
        // The analytic kinds (and any later one) have no net of their own here.
        _ => None,
    }
}

/// The surface's limit normal at the pole corner `uv`, along the way a triangle whose corners
/// off the pole average `off` comes in (the pin's `PoleRule::Limit`), `reach` how near a pole
/// a side is taken as one (the face's zone).
///
/// On a net it is the pin's `limit_normal`: the triangle's own point of the pole (its foot:
/// `uv` with the collapsed parameter moved to `off`'s) and the first term of `S_u × S_v`'s
/// expansion from there toward `off` that is certified not to vanish, to order three
/// ([`NurbsSurface::pole_normal`]). The net's refusal is [`AtPole::Refused`].
///
/// On an analytic surface the pole is of first order (a sphere's, an apex's). Along the
/// pole's line one first partial is zero, say `s_u` at `v = v0`, so
/// `s_u × s_v = (v - v0) (s_uv × s_v + ...)`: the limit is `s_uv × s_v` at the foot, the
/// pole's point at the triangle's `u`, its sign that of the normal at the middle `g`.
fn pole_normal(surface: &Surface, uv: Point2, off: Point2, g: Point2, reach: f64) -> AtPole {
    if let Some(net) = net_of(surface) {
        return match net_limit(net, uv, off, reach) {
            Ok(n) => AtPole::Limit(n),
            Err(e) => AtPole::Refused(e),
        };
    }
    let side = |from: f64, to: f64| {
        if to >= from {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let here = surface.jet::<1>(uv, [side(uv.x, off.x), side(uv.y, off.y)]);
    let (Some(su), Some(sv)) = (here.get(1, 0), here.get(0, 1)) else {
        return AtPole::None;
    };
    // The pole's line runs along the parameter whose partial vanishes on it.
    let along_u = su.length_squared() <= sv.length_squared();
    let foot = if along_u {
        Point2::new(off.x, uv.y)
    } else {
        Point2::new(uv.x, off.y)
    };
    let j = surface.jet::<2>(foot, [side(foot.x, off.x), side(foot.y, off.y)]);
    let limit = || {
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let d = if along_u {
            suv.cross(sv) + su.cross(svv)
        } else {
            suu.cross(sv) + su.cross(suv)
        };
        let n = d.normalized()?.as_vec();
        let mid = surface.normal(g, [Approach::Above; 2])?.as_vec();
        Some(if n.dot(mid) < 0.0 { -n } else { n })
    };
    limit().map_or(AtPole::None, AtPole::Limit)
}

/// [`pole_normal`] on a net: the foot is `uv` with the parameter the net is collapsed along
/// there (u first, as the pin's `pole_dir`) moved to `off`'s, and the way in runs from it to
/// `off`. Oriented along `S_u × S_v`, as [`Surface::normal`].
fn net_limit(
    net: &NurbsSurface<3>,
    uv: Point2,
    off: Point2,
    reach: f64,
) -> Result<Vec3, NurbsSurfaceError> {
    let collapse = net.collapse([uv.x, uv.y], reach)?;
    let foot = if collapse.along(ParamAxis::U) {
        Point2::new(off.x, uv.y)
    } else if collapse.along(ParamAxis::V) {
        Point2::new(uv.x, off.y)
    } else {
        uv
    };
    let n = net.pole_normal([foot.x, foot.y], [off.x - foot.x, off.y - foot.y], reach)?;
    let [x, y, z] = n.normal;
    Ok(Vec3::new(x, y, z))
}

/// Gives each corner of `averaged` (a triangle's index in `mesh`, the mesh index of its pole
/// corner) the area-weighted mean of the normals of the face's triangles (those from
/// `from` on, as the mesh holds them) with a corner at that pole's point: the pin's
/// `averaged_normal`. `None` where they have no area to average a normal from.
fn average_poles(mesh: &mut Mesh, from: usize, averaged: &[(usize, u32)]) -> Option<()> {
    for &(t, at) in averaged {
        let p = *mesh.positions.get(at as usize)?;
        let mut sum = Vec3::ZERO;
        for tri in mesh.triangles.get(from..)? {
            let q = tri.map(|i| mesh.positions.get(i as usize).copied());
            let [Some(a), Some(b), Some(c)] = q else {
                return None;
            };
            if [a, b, c].contains(&p) {
                sum += (b - a).cross(c - a);
            }
        }
        let n = sum.normalized()?.as_vec();
        let corners = *mesh.triangles.get(t)?;
        let normals = mesh.normals.get_mut(t)?;
        for (m, i) in normals.iter_mut().zip(corners) {
            if i == at {
                *m = n;
            }
        }
    }
    Some(())
}

fn centroid(uv: [Point2; 3]) -> Point2 {
    let [a, b, c] = uv;
    Point2::new((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0)
}

/// A pole point of a face whose net refused its limit normal ([`Points::averaged`]).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct AveragedPoint {
    pub(crate) point: Point3,
    pub(crate) uv: Vec<Point2>,
    pub(crate) reason: NurbsSurfaceError,
}

/// One triangle's corners.
pub(crate) struct Corners {
    pub(crate) uv: [Point2; 3],
    pub(crate) at: [Point3; 3],
    pub(crate) pole: [bool; 3],
}

/// A side, its lower mesh index first, of a triangle that [`leans`] at its middle or at a corner,
/// with the triangle's normal (of any length) in the mesh.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Beside {
    pub(crate) side: [u32; 2],
    pub(crate) normal: Vec3,
    pub(crate) face: FaceId,
}

/// A boundary segment asked to be cut: its edge's points as mesh indices `from, to`, cut at the
/// fraction `at` of its parameters from `from`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Split {
    pub(crate) ends: [u32; 2],
    pub(crate) at: f64,
}

/// One face's points, kept from face to face.
#[derive(Default)]
pub(crate) struct Points {
    /// Each point's `uv`.
    pub(crate) uv: Vec<Point2>,
    /// Its place in space: the mesh's own for a boundary point.
    pub(crate) at: Vec<Point3>,
    /// Its mesh index: a boundary point's from the start, an inner one's once a triangle
    /// uses it.
    pub(crate) mesh: Vec<Option<u32>>,
    /// On a pole's line.
    pub(crate) pole: Vec<bool>,
    pub(crate) segments: Vec<[u32; 2]>,
    /// The face has crease lines among its segments: a corner's normal is the surface's
    /// limit from the triangle's side ([`crate::grid`]).
    pub(crate) sided: bool,
    /// The points in the scaled `uv` the triangulation runs in.
    pub(crate) xy: Vec<Point2>,
    /// Each loop's points in loop order, `[from, to)` of [`Points::order`] per loop.
    rings: Vec<(usize, usize)>,
    /// The loops' points in loop order: a point two loops touch at, or one a loop passes twice
    /// (a slit's), is one point named in each place ([`Points::weld`]).
    order: Vec<u32>,
    /// Scratch for [`Points::weld`]: each boundary point's mesh index and `uv` bits.
    keys: Vec<(u32, [u64; 2], u32)>,
    /// One row's crossings.
    pub(crate) cross: [Vec<f64>; 3],
    /// The smallest angle to shape the face to ([`crate::shape`]), none to leave it.
    pub(crate) shape: Option<f64>,
    /// The boundary segments shaping and the pole caps asked to cut, kept across faces until
    /// the edges are cut.
    pub(crate) splits: Vec<Split>,
    /// The triangles of the face's pole caps ([`crate::cap`]), kept as they are: each round's
    /// triangulation leaves them out (they lie beyond the caps' rings) and takes them in.
    pub(crate) fans: Vec<[u32; 3]>,
    /// The sides of the pole caps' rings, each with how often it was halved from a side of the
    /// ring as made ([`crate::shape`] halves one at most [`crate::shape::MOST_RING_SPLITS`]
    /// times).
    pub(crate) ring: Vec<([u32; 2], u8)>,
    /// Chords to split at their middle, as mesh index pairs, the lower first: sides of this
    /// face's triangles that another face's are too. Set for one face meshed again.
    pub(crate) apart: Vec<[u32; 2]>,
    /// The body's count of vertices, the mesh's first points.
    pub(crate) vertices: usize,
    /// The planar faces with a flat triangle in the last round of the faces, shaped: a later
    /// round may be rid of it.
    pub(crate) flat: Vec<FaceId>,
    /// The leaning triangles' sides on an edge, of every face meshed.
    pub(crate) beside: Vec<Beside>,
    /// Sides of this face's triangles, each with the normal across it of the neighbour one
    /// folds back on, seen the way round the face is. Set for one face meshed again.
    pub(crate) across: Vec<([u32; 2], Vec3)>,
    /// The face's sharpest triangle where it is left sharper than [`Points::shape`].
    pub(crate) unshaped: Option<f64>,
    /// The pole points of the face [`refine`] last meshed whose net refused its limit normal,
    /// each with the `uv` of its corners there and the net's reason (the pin's
    /// `averaged_poles`).
    pub(crate) averaged: Vec<AveragedPoint>,
    /// The face's display guides as chains of point indices ([`crate::guided`]), each two in
    /// a row a segment: renumbered when points are taken out ([`Points::drop`]) and given the
    /// middle where a side on one is cut ([`split`]), so they stay the triangles' sides.
    pub(crate) guides: Vec<Vec<u32>>,
    /// The sides of the crease lines laid in the face ([`crate::grid`]), each as its segments
    /// name it: no edge's, so a point that would cut one has it halved in the face ([`split`]),
    /// not asked of the edges.
    pub(crate) creases: Vec<[u32; 2]>,
    /// Each triangle the faces' meshing wrote, with its corners' `uv`, when asked for
    /// (the display isoparm lines, [`crate::isoparms`]).
    pub(crate) written: Option<Vec<Written>>,
}

/// A triangle written to the mesh for `face`, as the mesh has it (in its order of corners): its
/// corners' places, `uv` and whether each is a pole, so a line of constant parameter can be cut
/// by it. Found again in the finished mesh by its face and places, which no renumbering of the
/// points changes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Written {
    pub(crate) face: FaceId,
    pub(crate) at: [Point3; 3],
    pub(crate) uv: [Point2; 3],
    pub(crate) pole: [bool; 3],
}

impl Written {
    pub(crate) const fn new(
        face: FaceId,
        at: [Point3; 3],
        uv: [Point2; 3],
        pole: [bool; 3],
    ) -> Self {
        Self { face, at, uv, pole }
    }
}

impl Points {
    /// The sample the side `[p, q]`, the lower mesh index first, is kept by if it may be a
    /// segment of an edge's polyline: one end is a vertex, or the other is the next sample of
    /// the same edge (the mesh has the vertices, then each edge's samples in order).
    pub(crate) fn sample(&self, [p, q]: [u32; 2]) -> Option<usize> {
        if (p as usize) < self.vertices {
            Some(q as usize)
        } else {
            (q == p + 1).then_some(p as usize)
        }
    }

    /// Each loop's points, in loop order.
    pub(crate) fn loops(&self) -> impl Iterator<Item = &[u32]> {
        self.rings
            .iter()
            .map(|&(from, to)| self.order.get(from..to).unwrap_or_default())
    }

    /// Sets the loops to the runs `[from, to)` of the points.
    #[cfg(test)]
    pub(crate) fn set_rings(&mut self, rings: &[(usize, usize)]) {
        self.rings = rings.to_vec();
        self.order = (0..).take(self.uv.len()).collect();
    }

    /// Makes each boundary point repeated at another place of the loops (the same mesh index at
    /// the same `uv`: two loops touching at a vertex they share, or a slit a loop runs out along
    /// and back) one point, which the segments and loops name in each place: the triangulation
    /// takes two points at one place as one (the pin's `closed_boundary` welding, which joins
    /// nodes at one `(u, v)`). A seam's two uses, a period apart in `uv`, and a pole's copies
    /// along its line stay apart. Only points of one mesh index are compared, so a repeat
    /// costs one sort of the boundary.
    fn weld(&mut self) -> Option<()> {
        let key = |q: &Point2| [(q.x + 0.0).to_bits(), (q.y + 0.0).to_bits()];
        self.keys.clear();
        for ((k, m), q) in (0u32..).zip(&self.mesh).zip(&self.uv) {
            if let Some(m) = m {
                self.keys.push((*m, key(q), k));
            }
        }
        self.keys.sort_unstable();
        let mut alias: Option<Vec<u32>> = None;
        for w in self.keys.windows(2) {
            if let [(ma, qa, ka), (mb, qb, kb)] = *w
                && ma == mb
                && qa == qb
            {
                let a = alias.get_or_insert_with(|| (0..).take(self.uv.len()).collect());
                // The first of a run of repeats is kept, every later one named by it.
                let first = *a.get(ka as usize)?;
                *a.get_mut(kb as usize)? = first;
            }
        }
        let Some(alias) = alias else {
            return Some(());
        };
        for i in self
            .segments
            .iter_mut()
            .flatten()
            .chain(self.order.iter_mut())
        {
            *i = *alias.get(*i as usize)?;
        }
        let gone: Vec<bool> = (0u32..).zip(&alias).map(|(k, &a)| a != k).collect();
        self.drop(&gone)
    }

    fn clear(&mut self) {
        self.uv.clear();
        self.at.clear();
        self.mesh.clear();
        self.pole.clear();
        self.segments.clear();
        self.rings.clear();
        self.order.clear();
        self.fans.clear();
        self.ring.clear();
        self.guides.clear();
        self.creases.clear();
        self.sided = false;
        self.unshaped = None;
        self.averaged.clear();
    }

    /// Names the pole point `at` (a corner at `uv`) as one whose net refused its limit normal.
    fn refuse_pole(&mut self, at: Point3, uv: Point2, reason: NurbsSurfaceError) {
        match self.averaged.iter_mut().find(|a| a.point == at) {
            Some(a) => {
                if !a.uv.contains(&uv) {
                    a.uv.push(uv);
                }
            }
            None => self.averaged.push(AveragedPoint {
                point: at,
                uv: vec![uv],
                reason,
            }),
        }
    }

    /// Loads a planar face's points (`uv`, places and mesh indices) and boundary segments,
    /// for [`refine`] when the face is shaped.
    pub(crate) fn load(
        &mut self,
        uv: &[Point2],
        at: &[Point3],
        mesh: &[u32],
        segments: &[[u32; 2]],
    ) {
        self.clear();
        for ((p, a), m) in uv.iter().zip(at).zip(mesh) {
            self.push(*p, *a, Some(*m), false);
        }
        self.segments.extend_from_slice(segments);
    }

    pub(crate) fn push(&mut self, uv: Point2, at: Point3, mesh: Option<u32>, pole: bool) {
        self.uv.push(uv);
        self.at.push(at);
        self.mesh.push(mesh);
        self.pole.push(pole);
    }

    fn pop(&mut self) {
        self.uv.pop();
        self.at.pop();
        self.mesh.pop();
        self.pole.pop();
    }

    /// Takes out the points marked in `gone`, none of them a segment's or a fan's corner.
    pub(crate) fn drop(&mut self, gone: &[bool]) -> Option<()> {
        fn keep<T>(v: &mut Vec<T>, gone: &[bool]) {
            let mut g = gone.iter();
            v.retain(|_| !g.next().copied().unwrap_or(false));
        }
        let mut at = Vec::with_capacity(gone.len());
        let mut kept = 0u32;
        for &g in gone {
            at.push(kept);
            kept += u32::from(!g);
        }
        for i in self.segments.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.guides.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.creases.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.fans.iter_mut().flatten() {
            *i = *at.get(*i as usize)?;
        }
        for i in self.ring.iter_mut().flat_map(|r| r.0.iter_mut()) {
            *i = *at.get(*i as usize)?;
        }
        for i in &mut self.order {
            *i = *at.get(*i as usize)?;
        }
        keep(&mut self.uv, gone);
        keep(&mut self.at, gone);
        keep(&mut self.mesh, gone);
        keep(&mut self.pole, gone);
        Some(())
    }

    /// Whether point `i` repeats point `j`: the same mesh index at the same `uv`.
    fn same(&self, i: usize, j: usize) -> bool {
        let m = (self.mesh.get(i), self.mesh.get(j));
        let p = (self.uv.get(i), self.uv.get(j));
        matches!((m, p), ((Some(a), Some(b)), (Some(p), Some(q))) if a == b && p == q)
    }
}

/// The edge polylines and their parameters, as the wireframe made them.
pub(crate) struct Lines<'m> {
    /// `line_of[edge index]` is the edge's place in `mesh.edges`.
    pub(crate) line_of: &'m [usize],
    pub(crate) params: &'m [Vec<f64>],
}

/// Triangulates the curved `face` onto `mesh` under `rules`.
pub(crate) fn curved_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    rules: &Rules,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let lost = || TessError::Defect(TessDefect::Triangulation { face: id });
    let surface = face.surface();

    // The face's widest circumference radius, from its pcurves' `v` range, for the pole
    // step: read from the loops' sample points before the poles are cut.
    let mut v_range = (f64::INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        if let UseGeom::Pcurve { curve, interval } = u.geom() {
            for t in [interval.min(), interval.max()] {
                let y = curve.point(t).y;
                v_range = (v_range.0.min(y), v_range.1.max(y));
            }
        }
    }
    let rho_max = widest(rules, v_range);
    let pole_step = rules.pole_step(rho_max);
    let pole_steps =
        |a: Point2, b: Point2| (rules.u.angle(b.x) - rules.u.angle(a.x)).abs() / pole_step;
    let chord = gather(mesh, lines, face, s, &pole_steps)?;

    // The box, and the scale that makes `uv` about isometric at its centre.
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in &s.uv {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let scale = scale(rules, lo, hi).ok_or_else(lost)?;

    lattice(rules, surface, lo, hi, scale, s);
    // A cylinder needs no inner points where its boundary bounds its triangles' angle spans
    // (a strip between two rims): elsewhere (a slanted rim, a cut) its rows, if the first
    // triangulation fails.
    let rows = |s: &mut Points| cylinder_rows(rules, surface, lo, hi, scale, s);
    let fallback: Option<&dyn Fn(&mut Points)> = match rules.kind {
        Kind::Ruled { slope, .. } if slope == 0.0 && rules.edge.is_none() => Some(&rows),
        _ => None,
    };
    let plain = |c: &Corners| rules.bound(surface, c);
    let sized = |c: &Corners| {
        if rules.ask.long_corners(c.at, SLACK) {
            None
        } else {
            rules.bound(surface, c)
        }
    };
    let bound: &dyn Fn(&Corners) -> Option<Held> = if rules.ask.is_set() { &sized } else { &plain };
    refine(
        mesh, face, s, scale, chord, bound, rules.zone, fallback, budget, stop,
    )
}

/// Gathers `face`'s boundary into `s`: each loop's ring of points (a pole's line cut into
/// `pole_steps(from, to)` steps, rounded up), its segments, and the poles marked. Returns the
/// largest chord of the edges' polylines.
pub(crate) fn gather(
    mesh: &Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    s: &mut Points,
    pole_steps: &dyn Fn(Point2, Point2) -> f64,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let lost = || defect(TessDefect::Triangulation { face: id });
    s.clear();
    let mut chord = Length::ZERO;

    for lp in face.loops() {
        let from = s.uv.len();
        for u in lp.uses() {
            let edge = u.edge();
            let eid = edge.id();
            let li = lines
                .line_of
                .get(eid.index())
                .copied()
                .ok_or_else(|| defect(TessDefect::Unindexed { edge: eid }))?;
            let (line, inner) = mesh
                .edges
                .get(li)
                .zip(lines.params.get(li))
                .ok_or_else(|| defect(TessDefect::Unindexed { edge: eid }))?;
            chord = chord.max(line.chord);
            let first = *line.points.first().ok_or_else(lost)?;
            let at_of = |i: u32| mesh.positions.get(i as usize).copied();
            match u.geom() {
                UseGeom::Point(p) => {
                    s.push(*p, at_of(first).ok_or_else(lost)?, Some(first), false);
                }
                UseGeom::Pcurve { curve, interval } => {
                    let (lo, hi) = (interval.min(), interval.max());
                    if matches!(edge.shape(), EdgeShape::Collapsed) {
                        // A pole's line: every point the pole's vertex.
                        let n = steps(pole_steps(curve.point(lo), curve.point(hi)), id)?;
                        let at = at_of(first).ok_or_else(lost)?;
                        for k in 0..n {
                            let f = f64::from(k) / f64::from(n);
                            let t = match u.sense() {
                                Sense::Forward => lo + (hi - lo) * f,
                                Sense::Reversed => hi - (hi - lo) * f,
                            };
                            s.push(curve.point(t), at, Some(first), true);
                        }
                    } else {
                        if line.points.len() != inner.len() + 2 {
                            return Err(lost());
                        }
                        let ts = core::iter::once(lo)
                            .chain(inner.iter().copied())
                            .chain(core::iter::once(hi));
                        let pts = ts.zip(line.points.iter().copied());
                        // Each use's points but its last, which is the next use's first.
                        let n = line.points.len() - 1;
                        let mut push = |(t, i): (f64, u32)| -> Result<(), TessError> {
                            s.push(curve.point(t), at_of(i).ok_or_else(lost)?, Some(i), false);
                            Ok(())
                        };
                        match u.sense() {
                            Sense::Forward => pts.take(n).try_for_each(&mut push)?,
                            Sense::Reversed => {
                                let all: Vec<(f64, u32)> = pts.collect();
                                all.into_iter().rev().take(n).try_for_each(&mut push)?;
                            }
                        }
                    }
                }
            }
        }
        // A point repeated in place (a collapsed use beside its neighbour) is one point.
        let mut k = from + 1;
        while k < s.uv.len() {
            if s.same(k, k - 1) {
                s.uv.remove(k);
                s.at.remove(k);
                s.mesh.remove(k);
                s.pole.remove(k);
            } else {
                k += 1;
            }
        }
        if s.uv.len() > from + 1 && s.same(s.uv.len() - 1, from) {
            s.pop();
        }
        let to = s.uv.len();
        match to - from {
            0 | 1 => {}
            2 => return Err(lost()),
            _ => {
                for k in from..to {
                    let next = if k + 1 == to { from } else { k + 1 };
                    s.segments.push([k as u32, next as u32]);
                }
                let at = s.order.len();
                s.order.extend((from as u32)..(to as u32));
                s.rings.push((at, s.order.len()));
            }
        }
    }

    // A pole's vertex is a pole wherever it is: the end of a seam at it too.
    let poles: Vec<u32> = s
        .mesh
        .iter()
        .zip(&s.pole)
        .filter_map(|(m, &p)| m.filter(|_| p))
        .collect();
    for (m, p) in s.mesh.iter().zip(s.pole.iter_mut()) {
        if m.is_some_and(|m| poles.contains(&m)) {
            *p = true;
        }
    }
    s.weld().ok_or_else(lost)?;

    Ok(chord)
}

/// Triangulates the gathered points `s` in the `uv` scaled by `scale`, adding the centroid
/// of every triangle `bound` fails until all pass, then, when `s` is shaped, the points of
/// [`crate::shape`] until every triangle holds the angle or its rounds end, and writes the
/// triangles onto `mesh`.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn refine(
    mesh: &mut Mesh,
    face: Face<'_>,
    s: &mut Points,
    scale: (f64, f64),
    chord: Length,
    bound: &dyn Fn(&Corners) -> Option<Held>,
    zone: f64,
    fallback: Option<&dyn Fn(&mut Points)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let mut fallback = fallback;
    let defect = |d: TessDefect| TessError::Defect(d);
    let lost = || defect(TessDefect::Triangulation { face: id });
    let failed = |f: CdtError| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate { face: id }),
        CdtError::Crossing => defect(TessDefect::Crossing { face: id }),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any of these is the triangulation's fault.
        CdtError::Lost
        | CdtError::Parity
        | CdtError::NotFinite { .. }
        | CdtError::TooLarge { .. }
        | CdtError::NoSuchPoint { .. } => lost(),
        CdtError::Exhausted(e) => e.into(),
    };
    let surface = face.surface();
    let mut tris;
    let mut worst: f64;
    let mut round = 0;
    let mut shaped = 0;
    let mut unfolds = 0;
    let mut leaning: Vec<[u32; 3]> = Vec::new();
    // Read only of a face with a pole ([`along_ruling`]).
    let size = if s.pole.contains(&true) {
        s.at.iter().fold(0.0, |m: f64, p| {
            m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
        })
    } else {
        0.0
    };
    // A shaped face's poles are capped by fans its rounds keep ([`crate::cap`]): a triangle
    // of one passes as every other must. A face with a cap not made yet is not shaped this time:
    // it is meshed again once its edges are cut, and shaping toward an uncapped pole, where
    // `uv` crowds, only adds points.
    let mut shaping = s.shape;
    if let Some(min) = s.shape
        && s.fans.is_empty()
        && s.pole.contains(&true)
    {
        let holds = |c: &Corners| {
            let [a, b, cc] = c.at;
            let longest = (b - a)
                .length()
                .max((cc - b).length())
                .max((a - cc).length());
            longest <= zone || (bound(c).is_some() && !along_ruling(c, longest, size, surface))
        };
        if !crate::cap::fan_poles(s, surface, min, chord.mm(), &holds).ok_or_else(lost)? {
            shaping = None;
        }
    }
    // Every triangle held to the chord, then, when shaped, a round of shaping points and the
    // chord again, until a round adds none. Then the folds, and all of it again for the points
    // mending them moved.
    loop {
        loop {
            stop.check()?;
            s.xy.clear();
            s.xy.extend(
                s.uv.iter()
                    .map(|p| Point2::new(p.x * scale.0, p.y * scale.1)),
            );
            if u32::try_from(s.xy.len()).is_err() {
                return Err(TessError::Refused(TessRefusal::FaceTooFine {
                    face: id,
                    needed: s.xy.len() as f64,
                }));
            }
            tris = triangulate(&s.xy, &s.segments, budget).map_err(failed)?;
            let mut added = Vec::new();
            worst = 0.0;
            leaning.clear();
            tris.retain(|t| !pole_pair(s, *t));
            if shaping.is_some() {
                crate::shape::flip_in_space(s, &mut tris).ok_or_else(lost)?;
            }
            tris.extend_from_slice(&s.fans);
            for t in &tris {
                let c = corners(s, *t).ok_or_else(lost)?;
                // A triangle whose sides are all within the resolution is a point to the body:
                // it lies within its longest side of its corners, which are on the surface, and
                // its normal says nothing (slivers where edges meet closer than the zone).
                let [a, b, cc] = c.at;
                let longest = (b - a)
                    .length()
                    .max((cc - b).length())
                    .max((a - cc).length());
                if longest <= zone {
                    worst = worst.max(longest);
                    continue;
                }
                match bound(&c) {
                    Some(h) if !along_ruling(&c, longest, size, surface) => {
                        worst = worst.max(h.sag);
                        if h.leans {
                            leaning.push(*t);
                        }
                    }
                    _ => added.push(centroid(c.uv)),
                }
            }
            if added.is_empty() {
                if s.apart.is_empty() || !split_apart(s, &tris, surface).ok_or_else(lost)? {
                    break;
                }
                round += 1;
                if round > ROUNDS {
                    return Err(defect(TessDefect::Refinement { face: id }));
                }
                continue;
            }
            // The first triangulation failing where a lattice was left out: lay it, once,
            // in place of the centroids.
            if let Some(lay) = fallback.take() {
                lay(s);
                round += 1;
                continue;
            }
            round += 1;
            if round > ROUNDS {
                return Err(defect(TessDefect::Refinement { face: id }));
            }
            for g in added {
                s.push(g, surface.point(g), None, false);
            }
        }
        if let Some(min) = shaping
            && shaped < crate::shape::ROUNDS
            && shape_round(s, &tris, min, scale, zone, surface, budget).map_err(failed)?
        {
            shaped += 1;
            continue;
        }
        // A triangle that folds back on another face's may lean at a corner alone.
        if !s.across.is_empty() {
            across(s, &tris, &mut leaning).ok_or_else(lost)?;
        }
        // Only a mesh done but for its folds is mended: one without any is as it was.
        if leaning.is_empty() {
            break;
        }
        match unfold(s, &leaning, unfolds == 0, surface).ok_or_else(lost)? {
            Unfold::None => break,
            Unfold::Moved if unfolds < UNFOLDS => unfolds += 1,
            Unfold::Moved | Unfold::Stuck => {
                return Err(defect(TessDefect::Folded { face: id }));
            }
        }
    }

    if let Some(min) = s.shape {
        unshaped(s, &tris, min, zone).ok_or_else(lost)?;
    }
    let flip = crate::face::flipped(face);
    // The points before are the boundary's, those from here on the face's own.
    let inner = mesh.positions.len();
    let from = mesh.triangles.len();
    // Pole corners whose limit the net refused: (triangle, mesh index), averaged at the end.
    let mut averaged: Vec<(usize, u32)> = Vec::new();
    s.averaged.clear();
    let mut leaning = leaning.into_iter().peekable();
    mesh.triangles.reserve(tris.len());
    for t in tris {
        let mut ids = [0u32; 3];
        let mut normals = [Vec3::ZERO; 3];
        let c = corners(s, t).ok_or_else(lost)?;
        let g = middle(c.uv, c.pole);
        let off = off_pole(c.uv, c.pole);
        for ((m, n), l) in ids.iter_mut().zip(normals.iter_mut()).zip(t) {
            let l = l as usize;
            let slot = s.mesh.get_mut(l).ok_or_else(lost)?;
            *m = if let Some(i) = *slot {
                i
            } else {
                let i = u32::try_from(mesh.positions.len()).map_err(|_| {
                    TessError::Refused(TessRefusal::FaceTooFine {
                        face: id,
                        needed: mesh.positions.len() as f64,
                    })
                })?;
                mesh.positions.push(*s.at.get(l).ok_or_else(lost)?);
                *slot = Some(i);
                i
            };
            let uv = *s.uv.get(l).ok_or_else(lost)?;
            // A pole's normal depends on the way it is approached (an apex has none, and a
            // `v` a rounding past it is the other nappe's): there it is the surface's limit
            // along the triangle's way in, else the surface's at the triangle's middle.
            let on_pole = s.pole.get(l).copied().unwrap_or(false);
            let normal = if on_pole {
                match off.map(|o| pole_normal(surface, uv, o, g, zone)) {
                    Some(AtPole::Limit(n)) => Some(n),
                    Some(AtPole::Refused(reason)) => {
                        // Its place in the mesh: the triangles pushed so far.
                        averaged.push((mesh.triangles.len(), *m));
                        let at = *s.at.get(l).ok_or_else(lost)?;
                        s.refuse_pole(at, uv, reason);
                        // Any normal: the mean replaces it.
                        Some(Vec3::ZERO)
                    }
                    Some(AtPole::None) | None => None,
                }
            } else {
                // On a crease the normal is the side's the triangle is on.
                let side = |p: f64, q: f64| {
                    if s.sided && q < p {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                surface
                    .normal(uv, [side(uv.x, g.x), side(uv.y, g.y)])
                    .map(scx_num::vector3d::UnitVec3::as_vec)
            }
            .or_else(|| {
                surface
                    .normal(g, [Approach::Above; 2])
                    .map(scx_num::vector3d::UnitVec3::as_vec)
            })
            .ok_or_else(lost)?;
            *n = if flip { -normal } else { normal };
        }
        let leant = leaning.next_if_eq(&t).is_some();
        if ids.iter().filter(|i| (**i as usize) < inner).count() > 1 {
            let [a, b, c] = c.at;
            let n = (b - a).cross(c - a);
            let normal = if flip { -n } else { n };
            if leant || leans_at_a_corner(normal, &normals) {
                for [p, q] in sides(ids) {
                    let side = [p.min(q), p.max(q)];
                    if (side[1] as usize) < inner && s.sample(side).is_some() {
                        s.beside.push(Beside {
                            side,
                            normal,
                            face: id,
                        });
                    }
                }
            }
        }
        if let Some(w) = s.written.as_mut() {
            let ([p, q, r], [x, y, z], [i, j, k]) = (c.at, c.uv, c.pole);
            w.push(if flip {
                Written::new(id, [p, r, q], [x, z, y], [i, k, j])
            } else {
                Written::new(id, [p, q, r], [x, y, z], [i, j, k])
            });
        }
        let [a, b, c] = ids;
        let [na, nb, nc] = normals;
        if flip {
            mesh.triangles.push([a, c, b]);
            mesh.normals.push([na, nc, nb]);
        } else {
            mesh.triangles.push([a, b, c]);
            mesh.normals.push([na, nb, nc]);
        }
        mesh.face_of.push(id);
    }
    average_poles(mesh, from, &averaged).ok_or_else(lost)?;
    mesh.chord_bound
        .push((id, chord.max(Length::from_mm(worst))));
    Ok(())
}

/// Whether the triangle `c`, its longest side `longest`, joins a pole to two points of one
/// straight line of `surface` through it (a cone's ruling, the rail of a round that closes to a
/// point), `size` the largest coordinate of the face's points. It has area in `uv`, where the
/// pole is a line, and none in space: its normal, and so its bound, is rounding ([`ON_LINE`]).
/// False where its centroid's point is on that line too, as no point added would part it.
fn along_ruling(c: &Corners, longest: f64, size: f64, surface: &Surface) -> bool {
    c.pole.contains(&true) && {
        let [p, q, r] = c.at;
        let off = |a: Point3, b: Point3, c: Point3| (b - a).cross(c - a).length();
        let most = ON_LINE * size * longest;
        off(p, q, r) <= most && {
            let g = surface.point(centroid(c.uv));
            off(p, q, g).max(off(q, r, g)).max(off(r, p, g)) > most
        }
    }
}

/// The normal of `t`'s triangle, the way round it is, of any length.
fn normal_of(s: &Points, t: [u32; 3]) -> Option<Vec3> {
    let at = |i: u32| s.at.get(i as usize).copied();
    let [a, b, c] = t;
    let (a, b, c) = (at(a)?, at(b)?, at(c)?);
    Some((b - a).cross(c - a))
}

/// The sides of `t`.
fn sides([a, b, c]: [u32; 3]) -> [[u32; 2]; 3] {
    [[a, b], [b, c], [c, a]]
}

/// What [`unfold`] did.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Unfold {
    /// No triangle folds back on another.
    None,
    /// Some did, and the face's points are others now: to triangulate and bound again.
    Moved,
    /// Some do, with every side the boundary's and no point to take out.
    Stuck,
}

/// Mends the folds among a face's `leaning` triangles and over `s.across`. Two of one face
/// fold where a strip of it is thin against its bend between their corners (a cell between two
/// close creases, a sliver between two edges) and a point inside is out of step with the
/// points beside it. The first time, the folded triangles' inner points are taken out; what is
/// folded with none gets a point of the surface at the middle of its longest side that is no
/// boundary's. `None` for an index out of range.
#[inline(never)]
fn unfold(s: &mut Points, leaning: &[[u32; 3]], first: bool, surface: &Surface) -> Option<Unfold> {
    // A seam's or a pole's points are two in `uv` and one in the mesh.
    let key = |i: u32| {
        let m = s.mesh.get(i as usize).copied().flatten();
        m.map_or((1, i), |m| (0, m))
    };
    let normals = leaning.iter().map(|t| normal_of(s, *t));
    let normals = normals.collect::<Option<Vec<_>>>()?;
    if s.across.is_empty() && !opposed(&normals) {
        return Some(Unfold::None);
    }
    let mut beside = Vec::with_capacity(3 * leaning.len());
    let mut folded = Vec::new();
    for (k, (t, n)) in leaning.iter().zip(&normals).enumerate() {
        for [p, q] in sides(*t) {
            let (p, q) = (key(p), key(q));
            beside.push(((p.min(q), p.max(q)), k));
            if let ((0, p), (0, q)) = (p, q) {
                let side = [p.min(q), p.max(q)];
                for (_, m) in s.across.iter().filter(|a| a.0 == side) {
                    if folds(*n, *m) {
                        folded.push(k);
                    }
                }
            }
        }
    }
    beside.sort_unstable();
    for w in beside.windows(2) {
        if let [(p, i), (q, j)] = *w
            && p == q
            && folds(*normals.get(i)?, *normals.get(j)?)
        {
            folded.extend([i, j]);
        }
    }
    if folded.is_empty() {
        return Some(Unfold::None);
    }
    folded.sort_unstable();
    folded.dedup();
    if first && drop_inner(s, leaning, &folded)? {
        return Some(Unfold::Moved);
    }
    // A boundary segment is given once, a crease's twice.
    let mut segments: Vec<[u32; 2]> = s
        .segments
        .iter()
        .map(|&[a, b]| [a.min(b), a.max(b)])
        .collect();
    segments.sort_unstable();
    let mut cut = Vec::with_capacity(folded.len());
    for k in folded {
        let mut longest = (0.0, None);
        for [p, q] in sides(*leaning.get(k)?) {
            let side = [p.min(q), p.max(q)];
            let from = segments.partition_point(|g| *g < side);
            if segments
                .iter()
                .skip(from)
                .take_while(|g| **g == side)
                .count()
                == 1
            {
                continue;
            }
            let long = (*s.at.get(p as usize)? - *s.at.get(q as usize)?).length_squared();
            if long > longest.0 {
                longest = (long, Some(side));
            }
        }
        cut.extend(longest.1);
    }
    cut.sort_unstable();
    cut.dedup();
    if cut.is_empty() {
        return Some(Unfold::Stuck);
    }
    split(s, &cut, surface)?;
    Some(Unfold::Moved)
}

/// Whether two of `normals` (any length) may fold back on each other ([`folds`]), the sides they
/// share not looked at. Of two that do, one has a component of at least `1/sqrt(3)` of its
/// length, and they differ from opposite by at most `2 sin(4.06 deg)`, so the other's is under
/// `-0.43` of its own.
fn opposed(normals: &[Vec3]) -> bool {
    const ONE: f64 = 0.57;
    const OTHER: f64 = 0.43;
    let (mut lo, mut hi) = ([0.0f64; 3], [0.0f64; 3]);
    for n in normals {
        let l = n.length();
        for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip([n.x, n.y, n.z]) {
            *lo = lo.min(x / l);
            *hi = hi.max(x / l);
        }
    }
    let mut ends = lo.iter().zip(&hi);
    ends.any(|(lo, hi)| (*hi >= ONE && *lo <= -OTHER) || (*lo <= -ONE && *hi >= OTHER))
}

/// Takes the corners of the `folded` of `leaning` that are on no segment out of `s`. Returns
/// whether there were any; `None` for an index out of range.
fn drop_inner(s: &mut Points, leaning: &[[u32; 3]], folded: &[usize]) -> Option<bool> {
    let mut gone = vec![false; s.uv.len()];
    for &k in folded {
        for i in *leaning.get(k)? {
            *gone.get_mut(i as usize)? = true;
        }
    }
    for &i in s.segments.iter().flatten().chain(s.fans.iter().flatten()) {
        *gone.get_mut(i as usize)? = false;
    }
    if !gone.contains(&true) {
        return Some(false);
    }
    s.drop(&gone)?;
    Some(true)
}

/// Adds to `leaning` the rest of `tris` with a side of `s.across`, in `tris`'s order. `None` for
/// an index out of range.
#[cold]
#[inline(never)]
fn across(s: &Points, tris: &[[u32; 3]], leaning: &mut Vec<[u32; 3]>) -> Option<()> {
    let mut had = core::mem::take(leaning).into_iter().peekable();
    for &t in tris {
        let mut kept = had.next_if_eq(&t).is_some();
        for [p, q] in sides(t) {
            if let (Some(p), Some(q)) = (*s.mesh.get(p as usize)?, *s.mesh.get(q as usize)?) {
                let side = [p.min(q), p.max(q)];
                kept |= s.across.iter().any(|a| a.0 == side);
            }
        }
        if kept {
            leaning.push(t);
        }
    }
    Some(())
}

/// Adds to `s` the surface's point at the `uv` middle of every side of `tris` that is one of
/// `s.apart`'s chords, cutting a crease's segment on it there. Returns whether it added any;
/// `None` for an index out of range.
#[cold]
#[inline(never)]
fn split_apart(s: &mut Points, tris: &[[u32; 3]], surface: &Surface) -> Option<bool> {
    let mut sides: Vec<[u32; 2]> = Vec::new();
    for &[a, b, c] in tris {
        for [p, q] in [[a, b], [b, c], [c, a]] {
            if let (Some(m), Some(n)) = (*s.mesh.get(p as usize)?, *s.mesh.get(q as usize)?)
                && s.apart.contains(&[m.min(n), m.max(n)])
            {
                sides.push([p.min(q), p.max(q)]);
            }
        }
    }
    sides.sort_unstable();
    sides.dedup();
    split(s, &sides, surface)?;
    Some(!sides.is_empty())
}

/// Adds to `s` the surface's point at the `uv` middle of each of `sides`, cutting a crease's
/// segment on it there. `None` for an index out of range.
pub(crate) fn split(s: &mut Points, sides: &[[u32; 2]], surface: &Surface) -> Option<()> {
    for &[p, q] in sides {
        let (a, b) = (*s.uv.get(p as usize)?, *s.uv.get(q as usize)?);
        let uv = Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
        let m = u32::try_from(s.uv.len()).ok()?;
        s.push(uv, surface.point(uv), None, false);
        for k in 0..s.segments.len() {
            if let Some(seg) = s.segments.get_mut(k)
                && (*seg == [p, q] || *seg == [q, p])
            {
                let end = seg[1];
                seg[1] = m;
                s.segments.push([m, end]);
            }
        }
        split_chains(&mut s.guides, [p, q], m);
        if let Some(k) = s.creases.iter().position(|c| *c == [p, q] || *c == [q, p]) {
            let [a, b] = s.creases.swap_remove(k);
            s.creases.extend([[a, m], [m, b]]);
        }
        split_fans(&mut s.fans, [p, q], m);
        if let Some(k) = s.ring.iter().position(|r| r.0 == [p, q] || r.0 == [q, p]) {
            let ([a, b], depth) = s.ring.swap_remove(k);
            let depth = depth.saturating_add(1);
            s.ring.push(([a, m], depth));
            s.ring.push(([m, b], depth));
        }
    }
    Some(())
}

/// Splits each of `fans` with the side `[x, y]` (either way round) in two at `m`, keeping its
/// turn.
pub(crate) fn split_fans(fans: &mut Vec<[u32; 3]>, [x, y]: [u32; 2], m: u32) {
    let mut k = 0;
    while k < fans.len() {
        let Some(&[p, q, r]) = fans.get(k) else { break };
        let turned = [[p, q, r], [q, r, p], [r, p, q]]
            .into_iter()
            .find(|&[a, b, _]| (a, b) == (x, y) || (a, b) == (y, x));
        if let Some([a, b, c]) = turned {
            if let Some(f) = fans.get_mut(k) {
                *f = [a, m, c];
            }
            fans.push([m, b, c]);
        }
        k += 1;
    }
}

/// Puts point `m` between `x` and `y` wherever they are next to each other in one of `chains`
/// (either way round): the side between them cut at `m`.
pub(crate) fn split_chains(chains: &mut [Vec<u32>], [x, y]: [u32; 2], m: u32) {
    for chain in chains {
        let mut k = 1;
        while k < chain.len() {
            let pair = (chain.get(k - 1).copied(), chain.get(k).copied());
            if pair == (Some(x), Some(y)) || pair == (Some(y), Some(x)) {
                chain.insert(k, m);
                k += 1;
            }
            k += 1;
        }
    }
}

/// One shaping round of [`refine`]: adds to `s` the points [`crate::shape::points`] takes,
/// on `surface`. Returns whether it added any, or the error of [`crate::shape::points`]. Kept out
/// of line, so unshaped meshing's loop is compiled as before.
#[cold]
#[inline(never)]
fn shape_round(
    s: &mut Points,
    tris: &[[u32; 3]],
    min: f64,
    scale: (f64, f64),
    zone: f64,
    surface: &Surface,
    budget: &mut Budget,
) -> Result<bool, CdtError> {
    let mut added = Vec::new();
    let mut halve = Vec::new();
    crate::shape::points(
        s, tris, min, scale, zone, surface, &mut added, &mut halve, budget,
    )?;
    for &(g, at) in &added {
        s.push(g, at, None, false);
    }
    split(s, &halve, surface).ok_or(CdtError::Lost)?;
    Ok(!(added.is_empty() && halve.is_empty()))
}

/// Names in `s.unshaped` the sharpest triangle of `tris` where it is sharper than `min`.
#[cold]
#[inline(never)]
fn unshaped(s: &mut Points, tris: &[[u32; 3]], min: f64, zone: f64) -> Option<()> {
    let sharpest = crate::shape::sharpest(s, tris, zone)?;
    s.unshaped = (sharpest < min).then_some(sharpest);
    Some(())
}

/// Whether two of `t`'s corners are on one pole's line: the pole itself, no triangle.
fn pole_pair(s: &Points, t: [u32; 3]) -> bool {
    let at = |k: u32| {
        let k = k as usize;
        match (s.pole.get(k), s.mesh.get(k)) {
            (Some(true), Some(Some(m))) => Some(*m),
            _ => None,
        }
    };
    let [a, b, c] = t.map(at);
    let same = |x: Option<u32>, y: Option<u32>| x.is_some() && x == y;
    same(a, b) || same(b, c) || same(c, a)
}

#[allow(
    clippy::inline_always,
    reason = "measured: a mesh's triangles lose up to 2% out of line"
)]
#[inline(always)]
pub(crate) fn corners(s: &Points, t: [u32; 3]) -> Option<Corners> {
    let [a, b, c] = t.map(|k| k as usize);
    Some(Corners {
        uv: [*s.uv.get(a)?, *s.uv.get(b)?, *s.uv.get(c)?],
        at: [*s.at.get(a)?, *s.at.get(b)?, *s.at.get(c)?],
        pole: [*s.pole.get(a)?, *s.pole.get(b)?, *s.pole.get(c)?],
    })
}

/// `x` steps rounded up, at least one, refused past what a mesh indexes.
fn steps(x: f64, face: FaceId) -> Result<u32, TessError> {
    if x.is_finite() && x < f64::from(u32::MAX / 4) {
        Ok(x.ceil().max(1.0) as u32)
    } else {
        Err(TessError::Refused(TessRefusal::FaceTooFine {
            face,
            needed: x,
        }))
    }
}

/// The largest circumference radius over the `v` range.
fn widest(rules: &Rules, (v0, v1): (f64, f64)) -> f64 {
    match rules.kind {
        Kind::Ruled { r0, slope, .. } => (r0 + slope * v0).abs().max((r0 + slope * v1).abs()),
        Kind::Round {
            centre, tube, v, ..
        } => {
            let (a, b) = (v.angle(v0), v.angle(v1));
            // `cos` is largest at the angle nearest a whole turn.
            let near = (a / TAU).ceil() * TAU;
            let c = if near <= b { 1.0 } else { cos(a).max(cos(b)) };
            centre + tube * c
        }
    }
}

/// The per-axis scale of `uv` that makes it about isometric at the box's centre.
fn scale(rules: &Rules, lo: Point2, hi: Point2) -> Option<(f64, f64)> {
    let du = hi.x - lo.x;
    let dv = hi.y - lo.y;
    let dphi = rules.u.angle(hi.x) - rules.u.angle(lo.x);
    let mid = 0.5 * (lo.y + hi.y);
    let (rho, sv) = match rules.kind {
        Kind::Ruled { r0, slope, slant } => {
            let r = (r0 + slope * mid)
                .abs()
                .max((r0 + slope * lo.y).abs())
                .max((r0 + slope * hi.y).abs());
            (r, slant)
        }
        Kind::Round {
            centre, tube, v, ..
        } => {
            let dpsi = v.angle(hi.y) - v.angle(lo.y);
            (centre + tube * cos(v.angle(mid)), tube * dpsi / dv)
        }
    };
    let su = rho * dphi / du;
    (su.is_finite() && sv.is_finite() && su > 0.0 && sv > 0.0).then_some((su, sv))
}

/// The face's inner points: rows over the box, each kept clear of the boundary.
fn lattice(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
) {
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return;
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    // A step in `u` at most `WIDE` row spacings, both in the triangulation's `uv`.
    let wide = |dphi: f64, dy: f64| dphi.min(WIDE * dy.abs() * scale.1 / (du_per_rad * scale.0));
    // Each row's `v`, its parameter step to the next, and its angle step in `u`.
    let mut rows: Vec<(f64, f64, f64)> = Vec::new();
    match rules.kind {
        Kind::Ruled { r0, slope, slant } => {
            let Some(e) = rules.edge else {
                cone_rows(rules, r0, slope, lo.y, hi.y, &mut rows);
                for row in &mut rows {
                    row.2 = wide(row.2, row.1);
                }
                return place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
            };
            let dv = SIDE * ROW * e / slant;
            let n = ((hi.y - lo.y) / dv).ceil();
            if !(n.is_finite() && n >= 2.0) {
                return;
            }
            let step = (hi.y - lo.y) / n;
            let rho_max = (r0 + slope * lo.y).abs().max((r0 + slope * hi.y).abs());
            let mut k = 1.0;
            while k < n {
                let v = lo.y + k * step;
                let rho = (r0 + slope * v).abs();
                let dphi = rules
                    .ruled_step(rho_max)
                    .min(SIDE * e / rho.max(f64::MIN_POSITIVE));
                rows.push((v, step, wide(dphi, step)));
                k += 1.0;
            }
        }
        Kind::Round {
            rho,
            centre,
            tube,
            v,
            ..
        } => {
            let side = rules.round_side(rho);
            let (psi0, psi1) = (v.angle(lo.y), v.angle(hi.y));
            let n = ((psi1 - psi0) * tube / (ROW * side)).ceil();
            if !(n.is_finite() && n >= 2.0) {
                return;
            }
            let step = (psi1 - psi0) / n;
            let mut k = 1.0;
            while k < n {
                let psi = psi0 + k * step;
                let y = v.parameter(psi);
                let dy = v.parameter(psi + step) - y;
                let circ = centre + tube * cos(psi);
                let dphi = if circ > 0.0 {
                    (side / circ).min(FRAC_PI_4)
                } else {
                    FRAC_PI_4
                };
                rows.push((y, dy, wide(dphi, dy)));
                k += 1.0;
            }
        }
    }
    place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
}

/// A cylinder face's rows: about isometric, each row's step the angle the chord allows (a
/// triangle between staggered rows spans at most that), one row spacing the same length.
fn cylinder_rows(
    rules: &Rules,
    surface: &Surface,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    s: &mut Points,
) {
    let Kind::Ruled { r0, slant, .. } = rules.kind else {
        return;
    };
    let (phi0, phi1) = (rules.u.angle(lo.x), rules.u.angle(hi.x));
    let span_u = phi1 - phi0;
    if span_u.is_nan() || span_u <= 0.0 {
        return;
    }
    let du_per_rad = (hi.x - lo.x) / span_u;
    let rho = r0.abs();
    let dphi = SIDE * rules.ruled_step(rho);
    let dv = ROW * dphi * rho / slant;
    let n = ((hi.y - lo.y) / dv).ceil();
    if !(n.is_finite() && n >= 2.0 && n < f64::from(u32::MAX / 4)) {
        return;
    }
    let step = (hi.y - lo.y) / n;
    let wide = dphi.min(WIDE * step * scale.1 / (du_per_rad * scale.0));
    let mut rows = Vec::new();
    let mut k = 1.0;
    while k < n {
        rows.push((lo.y + k * step, step, wide));
        k += 1.0;
    }
    place(rules, surface, &rows, phi0, phi1, du_per_rad, s);
}

/// A cone face's rows when no edge length is asked: between rims whose radii differ by more
/// than [`RATIO`], rows at radii in even ratio between them, each spaced at the step its
/// next wider row allows, so a triangle between two rows passes at its larger radius. A
/// cylinder, or a cone to an apex (whose fan of rulings is within the chord already), has
/// none.
fn cone_rows(
    rules: &Rules,
    r0: f64,
    slope: f64,
    y0: f64,
    y1: f64,
    rows: &mut Vec<(f64, f64, f64)>,
) {
    let (a, b) = ((r0 + slope * y0).abs(), (r0 + slope * y1).abs());
    let (small, wide) = (a.min(b), a.max(b));
    if !(small > rules.chord && wide / small > RATIO) {
        return;
    }
    let n = (ln(wide / small) / ln(RATIO)).ceil();
    if !(n.is_finite() && n >= 2.0) {
        return;
    }
    let q = powf(wide / small, 1.0 / n);
    let mut k = 1.0;
    let mut rho = small;
    while k < n {
        rho *= q;
        let next = rho * q;
        // `v` where the radius is `rho`, linear between the rims.
        let at = |r: f64| y0 + (r - a) / (b - a) * (y1 - y0);
        let y = at(rho);
        rows.push((y, (at(next) - y).abs(), SIDE * rules.ruled_step(next)));
        k += 1.0;
    }
}

/// The rows' points, each row's spaced evenly over the face's angle span (every other row
/// half a step on), kept where they are clear of the boundary.
fn place(
    rules: &Rules,
    surface: &Surface,
    rows: &[(f64, f64, f64)],
    phi0: f64,
    phi1: f64,
    du_per_rad: f64,
    s: &mut Points,
) {
    let span_u = phi1 - phi0;
    for (r, &(y, dy, dphi)) in rows.iter().enumerate() {
        let dphi = if rules.ask.is_set() {
            rules.narrowed(surface, y, phi0, phi1, dphi)
        } else {
            dphi
        };
        let n = (span_u / dphi).ceil();
        if !n.is_finite() || n < 1.0 {
            continue;
        }
        let dphi = span_u / n;
        let cu = CLEAR * dphi * du_per_rad;
        let cv = CLEAR * dy.abs();
        for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
            if let Some(buf) = s.cross.get_mut(c) {
                buf.clear();
            }
            crossings(s, yy, c);
        }
        let shift = if r % 2 == 0 { 0.5 } else { 0.0 };
        let mut j = 0.0;
        while j <= n {
            let phi = phi0 + (j + shift) * dphi;
            j += 1.0;
            if phi >= phi1 {
                break;
            }
            let x = rules.u.parameter(phi);
            if s.cross.iter().all(|xs| inside(xs, x, cu)) {
                let uv = Point2::new(x, y);
                s.push(uv, surface.point(uv), None, false);
            }
        }
    }
}

/// The `x` where the rings cross the line at `y`, ascending, into `s.cross[c]`.
pub(crate) fn crossings(s: &mut Points, y: f64, c: usize) {
    let Some(buf) = s.cross.get_mut(c) else {
        return;
    };
    for &[a, b] in &s.segments {
        let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
            continue;
        };
        if (p.y > y) != (q.y > y) {
            buf.push(p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y));
        }
    }
    buf.sort_unstable_by(f64::total_cmp);
}

/// Whether `x` lies inside the crossings' intervals by at least `clear`.
pub(crate) fn inside(xs: &[f64], x: f64, clear: f64) -> bool {
    xs.as_chunks::<2>()
        .0
        .iter()
        .any(|&[a, b]| a + clear <= x && x <= b - clear)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cylinder;

    use super::*;

    /// A sliver of a cylinder, on three points or four, whose neighbour across side 0-1 lies
    /// back on it.
    fn sliver(inner: bool) -> (Points, Surface) {
        let surface: Surface = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        let mut s = Points::default();
        let mut uv = vec![[0.0, 0.0], [0.4, 0.0], [0.2, 1e-4]];
        uv.extend(inner.then_some([0.2, 5e-5]));
        for (i, [u, v]) in (0u32..).zip(uv) {
            let uv = Point2::new(u, v);
            s.push(uv, surface.point(uv), (i < 3).then_some(i), false);
        }
        s.segments = vec![[0, 1], [1, 2], [2, 0]];
        (s, surface)
    }

    /// A triangle from a cone's apex, a pole, to a point 4 down one ruling and one 2 down it,
    /// `off` from it in space, its `uv` centroid at longitude `turn` from the ruling.
    fn from_apex(off: f64, turn: f64) -> (Corners, Surface) {
        let surface: Surface = scx_surface::Cone::new(
            Frame::WORLD,
            Length::from_mm(0.0),
            FRAC_PI_4,
            Sense::Forward,
        )
        .unwrap()
        .into();
        let c = Corners {
            uv: [[3.0 * turn, 0.0], [0.0, 4.0], [0.0, 2.0]].map(|[u, v]| Point2::new(u, v)),
            at: [[0.0; 3], [4.0, 0.0, 4.0], [2.0, off, 2.0]].map(|[x, y, z]| Point3::new(x, y, z)),
            pole: [true, false, false],
        };
        (c, surface)
    }

    #[test]
    fn a_pole_triangle_is_along_a_ruling_up_to_its_points_rounding() {
        // `off` is the triangle's height over its longest side, the apex to the far point.
        let longest = 32.0_f64.sqrt();
        for size in [4.0, 1e3] {
            let most = ON_LINE * size;
            let along = |off, turn| {
                let (c, surface) = from_apex(off, turn);
                along_ruling(&c, longest, size, &surface)
            };
            for off in [0.0, 0.5 * most, 0.999 * most] {
                assert!(along(off, 0.1) && along(-off, 0.1), "{size}: {off}");
                // No point off the ruling to part it with.
                assert!(!along(off, 0.0), "{size}: {off}");
            }
            for off in [1.001 * most, 2.0 * most, 1e-3] {
                assert!(!along(off, 0.1) && !along(-off, 0.1), "{size}: {off}");
            }
            let (mut c, surface) = from_apex(0.0, 0.1);
            c.pole = [false; 3];
            assert!(!along_ruling(&c, longest, size, &surface));
        }
    }

    #[test]
    fn three_points_evaluated_on_a_straight_line_are_within_the_rounding() {
        // Rational cubics along lines through points near and far from the origin.
        let knots =
            || scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let mut worst = 0.0_f64;
        for k in 0..200_u32 {
            let f = |m: u32| f64::from(k * m % 101) / 101.0 - 0.5;
            let far = if k % 2 == 0 { 1.0 } else { 1e3 };
            let (o, d) = (
                [f(7) * far, f(11) * far, f(13) * far],
                [f(17), f(19), f(23)],
            );
            let at = |i: f64| [0, 1, 2].map(|j: usize| o[j] + d[j] * i / 3.0);
            let w = vec![1.0, 0.6 + f(29), 0.6 + f(31), 1.0];
            let curve =
                scx_nurbs::NurbsCurve::new(knots(), [0.0, 1.0, 2.0, 3.0].map(at).to_vec(), Some(w))
                    .unwrap();
            let point = |t| {
                let [x, y, z] = curve.point(t, Approach::Above).unwrap();
                Point3::new(x, y, z)
            };
            let size = [0.0, 3.0]
                .map(at)
                .iter()
                .flatten()
                .fold(0.0, |m: f64, x| m.max(x.abs()));
            for i in 1..40 {
                let t = f64::from(i) / 80.0;
                let [p, q, r] = [point(0.0), point(t), point(2.0 * t)];
                let off = (q - p).cross(r - p).length();
                let longest = (r - p).length().max((q - p).length()).max((r - q).length());
                worst = worst.max(off / (longest * size));
            }
        }
        assert!(worst <= ON_LINE, "{:.1} eps", worst / f64::EPSILON);
        // Not so wide as to say nothing: rounding is there to bound.
        assert!(
            worst > 0.25 * f64::EPSILON,
            "{:.1} eps",
            worst / f64::EPSILON
        );
    }

    /// 30 degrees off at any one corner is enough, whatever the length of the triangle's normal.
    #[test]
    fn a_triangle_leans_at_a_corner_from_thirty_degrees_off() {
        let off = |degrees: f64| {
            let a = degrees.to_radians();
            Vec3::new(sin(a), 0.0, cos(a))
        };
        for length in [1e-9, 1.0, 1e9] {
            let n = Vec3::new(0.0, 0.0, length);
            for k in 0..3 {
                let mut normals = [off(5.0), off(-5.0), off(0.0)];
                assert!(!leans_at_a_corner(n, &normals));
                normals[k] = off(29.999);
                assert!(!leans_at_a_corner(n, &normals));
                normals[k] = off(30.001);
                assert!(leans_at_a_corner(n, &normals));
                normals[k] = off(-30.001);
                assert!(leans_at_a_corner(n, &normals));
            }
        }
    }

    #[test]
    fn a_fold_is_mended_by_its_inner_point_and_is_stuck_without_one() {
        let (mut s, surface) = sliver(true);
        let tris = [[0, 1, 3], [1, 2, 3], [2, 0, 3]];
        assert_eq!(unfold(&mut s, &tris, true, &surface), Some(Unfold::None));
        let back = |s: &Points, t| -normal_of(s, t).unwrap();
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        let (points, _) = sliver(true);
        assert_eq!(unfold(&mut s, &tris, true, &surface), Some(Unfold::Moved));
        assert_eq!(s.uv, points.uv.get(..3).unwrap());
        assert_eq!(s.segments, points.segments);

        // Its inner point kept, its longest side inside is split on the surface.
        let (mut s, _) = sliver(true);
        s.across = vec![([0, 1], back(&s, [0, 1, 3]))];
        assert_eq!(unfold(&mut s, &tris, false, &surface), Some(Unfold::Moved));
        assert_eq!(s.uv.len(), 5);

        // Three boundary sides and no inner point: nothing to mend it with.
        let (mut s, _) = sliver(false);
        s.across = vec![([0, 1], back(&s, [0, 1, 2]))];
        assert_eq!(
            unfold(&mut s, &[[0, 1, 2]], true, &surface),
            Some(Unfold::Stuck)
        );
        assert_eq!(s.uv.len(), 3);
    }

    /// A display guide's chain follows its points through mending: a point taken out before
    /// it renumbers it, and its piece cut at a middle takes the middle. Before, the chains
    /// were held apart from the points, so either left the guide on points it does not run
    /// through, and reading it back off the triangles failed as `GuideLost`.
    #[test]
    fn guides_follow_points_taken_out_and_sides_cut() {
        let (mut s, surface) = sliver(true);
        // a guide from the inner point (3) to a fifth point (4), given twice as a slit
        let uv = Point2::new(0.3, 5e-5);
        s.push(uv, surface.point(uv), None, false);
        s.segments.extend([[3, 4], [3, 4]]);
        s.guides = vec![vec![3, 4]];
        // a sixth point, before none of the guide's, taken out
        let uv = Point2::new(0.1, 2e-5);
        s.push(uv, surface.point(uv), None, false);
        s.drop(&[false, false, false, false, false, true]).unwrap();
        assert_eq!(s.guides, vec![vec![3, 4]]);
        // the guide's side cut at its middle, point 5
        split(&mut s, &[[3, 4]], &surface).unwrap();
        assert_eq!(s.guides, vec![vec![3, 5, 4]]);
        assert_eq!(s.uv[5], Point2::new(0.25, 5e-5));
        // a point before the guide's taken out renumbers it
        let mut gone = vec![false; s.uv.len()];
        gone[0] = true;
        s.segments.retain(|seg| !seg.contains(&0));
        s.drop(&gone).unwrap();
        assert_eq!(s.guides, vec![vec![2, 4, 3]]);
    }

    /// The loops `loops` of points in `uv` gathered as [`gather`] leaves them: one mesh index
    /// for each distinct place, each loop its run of points and segments.
    fn gathered(loops: &[Vec<[f64; 2]>]) -> Points {
        let mut s = Points::default();
        let mut index: Vec<[f64; 2]> = Vec::new();
        for lp in loops {
            let from = s.uv.len();
            for &q in lp {
                let m = index.iter().position(|x| *x == q).unwrap_or_else(|| {
                    index.push(q);
                    index.len() - 1
                });
                s.push(
                    Point2::new(q[0], q[1]),
                    Point3::new(q[0], q[1], 0.0),
                    Some(m as u32),
                    false,
                );
            }
            let to = s.uv.len();
            for k in from..to {
                let next = if k + 1 == to { from } else { k + 1 };
                s.segments.push([k as u32, next as u32]);
            }
            let at = s.order.len();
            s.order.extend((from as u32)..(to as u32));
            s.rings.push((at, s.order.len()));
        }
        s
    }

    /// The pin's `closed_boundary`: every boundary segment the side of one triangle for each
    /// time the loops run along it, and the triangles' area in `uv`.
    fn closed(s: &Points, tris: &[[u32; 3]]) -> (bool, f64) {
        let key = |a: u32, b: u32| (a.min(b), a.max(b));
        let mut sides: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::default();
        let mut area = 0.0;
        for &[a, b, c] in tris {
            for (p, q) in [(a, b), (b, c), (c, a)] {
                *sides.entry(key(p, q)).or_default() += 1;
            }
            let [pa, pb, pc] = [a, b, c].map(|i| s.uv[i as usize]);
            area += 0.5 * ((pb.x - pa.x) * (pc.y - pa.y) - (pb.y - pa.y) * (pc.x - pa.x));
        }
        let mut runs: std::collections::HashMap<(u32, u32), u32> =
            std::collections::HashMap::default();
        for &[a, b] in &s.segments {
            *runs.entry(key(a, b)).or_default() += 1;
        }
        (runs.iter().all(|(k, n)| sides.get(k) == Some(n)), area)
    }

    /// The pin's `loops_touching_at_a_shared_vertex_bound_the_face`: two holes touching at a
    /// vertex they share (a ring standing on a perforated plate, tangent to the holes beside it)
    /// each have their copy of the node; welded, the triangulation follows both holes through it.
    #[test]
    fn loops_touching_at_a_shared_vertex_bound_the_face() {
        let outer = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let left = vec![[1.0, 1.0], [1.0, 3.0], [2.0, 2.0]];
        let right = vec![[2.0, 2.0], [3.0, 3.0], [3.0, 1.0]];
        let mut s = gathered(&[outer, left, right]);
        assert_eq!(
            triangulate(&s.uv, &s.segments, &mut Budget::unlimited()),
            Err(CdtError::Duplicate {
                first: 6,
                second: 7
            })
        );
        s.weld().unwrap();
        assert_eq!(s.uv.len(), 9);
        let rings: Vec<Vec<u32>> = s.loops().map(<[u32]>::to_vec).collect();
        assert_eq!(rings, vec![vec![0, 1, 2, 3], vec![4, 5, 6], vec![6, 7, 8]]);
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, area) = closed(&s, &tris);
        assert!(
            ok,
            "the triangles follow both holes through their shared vertex"
        );
        assert!((area - 14.0).abs() < 1e-12, "area {area}");
    }

    /// The pin's `a_slit_in_a_trimmed_face_has_the_face_on_both_sides`: a loop runs up a slit
    /// and back down it (a hole's wall tangent inside the wall round it), the face on both
    /// sides. Welded, the triangles follow the slit both ways and cover the whole square.
    #[test]
    fn a_slit_in_a_face_has_the_face_on_both_sides() {
        // The square [0, 8] x [0, 4], its loop from the slit's tip (3, 1) up to the top, round
        // the square and back down the slit.
        let mut lp: Vec<[f64; 2]> = (1..=4).map(|k| [3.0, f64::from(k)]).collect();
        lp.extend((0..3).rev().map(|k| [f64::from(k), 4.0]));
        lp.extend((0..4).rev().map(|k| [0.0, f64::from(k)]));
        lp.extend((1..=8).map(|k| [f64::from(k), 0.0]));
        lp.extend((1..=4).map(|k| [8.0, f64::from(k)]));
        lp.extend((3..8).rev().map(|k| [f64::from(k), 4.0]));
        lp.extend((2..4).rev().map(|k| [3.0, f64::from(k)]));
        let n = lp.len();
        let mut s = gathered(&[lp]);
        s.weld().unwrap();
        // The slit's three points below the top, and the top's, are each one point.
        assert_eq!(s.uv.len(), n - 3);
        assert_eq!(s.loops().next().map(<[u32]>::len), Some(n));
        let tris = triangulate(&s.uv, &s.segments, &mut Budget::unlimited()).unwrap();
        let (ok, area) = closed(&s, &tris);
        assert!(ok, "the triangles follow the slit both ways");
        assert!((area - 32.0).abs() < 1e-12, "area {area}");
    }

    /// A seam's two uses and a pole's copies are one mesh index at places apart in `uv`: they
    /// are not welded.
    #[test]
    fn a_seams_two_uses_stay_apart() {
        let mut s = gathered(&[vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]]);
        // The right side is the left's seam copy: the same mesh indices.
        s.mesh[1] = s.mesh[0];
        s.mesh[2] = s.mesh[3];
        let before = (s.uv.clone(), s.segments.clone());
        s.weld().unwrap();
        assert_eq!((s.uv.clone(), s.segments.clone()), before);
    }
}
