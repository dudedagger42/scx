// Written for solidcorex. Apache-2.0.
//! Frames along a NURBS trajectory (R10K6): the sweep frame where the path is a spline, not
//! a line, arc or helix.
//!
//! - [`curve_frames`]: a normal carried along the curve from station to station by the
//!   double reflection step ([`super::reflect`], the rule the free-form path sweep uses), and
//!   on a closed curve the closing angle spread evenly in the parameter (#18117). Sampled,
//!   owed [`Owed::SpineFrame`].
//! - [`frame_rate`]: the derivative of the sweep frame `[x | y | z]` at a parameter, `x` the
//!   unit tangent and `z` from a [`NormalSource`], in closed form.
//! - [`cross_tangent`]: the derivative across a sweep `S(u, v) = T(v) + M(v) C(u)`, the
//!   section's exact affine image.
//!
//! | solidcore at the pin (`nurbs::srf_adv::p4`) | here |
//! |---|---|
//! | `create_b_vectors` (projection normal, `B[i] = B[i-1] - (B[i-1] . T[i]) T[i]`; on a closed curve upstream's backward averages) | [`curve_frames`]: double reflection, exact on circles and fourth order where projection is first; the start normal taken square to the start tangent |
//! | `create_b_vectors_closing` (#18117), `closing_gap` | [`curve_frames`] on a curve closed within the resolution with one tangent at the seam and stations over the whole domain: the closing angle spread in proportion to the parameter, the last normal the first |
//! | `rotation_rate_of_change(traj, u, ZSource)` (`ST_GetRotationRateOfChange`) | [`frame_rate`] with [`NormalSource`]; the missing-neighbour refusal is a type ([`Neighbours`]) |
//! | `sweep_cross_tangent_crv` (samples `T' + M' C` and fits by least squares on the section's knots) | [`cross_tangent`]: the affine image of the section's control points, weights kept: exact, rational sections included |
//! | `cross_tangent_row` | [`SweepMotion::cross_tangent_at`] |

use core::fmt;

use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, NurbsError};

use super::{G1_TANGENTS, Rotation, reflect};

/// Why a frame along a curve cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CurveFrameError {
    /// No stations, or parameters that are not finite or do not increase strictly
    /// (`index` the first that does not).
    Parameters {
        /// The station.
        index: usize,
    },
    /// A station's parameter is outside the curve's domain.
    Outside {
        /// The parameter.
        at: f64,
    },
    /// The start normal is not finite or lies along the start tangent.
    Normal,
    /// The curve has no tangent at a station (it stops there).
    Speed {
        /// The parameter.
        at: f64,
    },
    /// The carried normal lost its part square to the tangent: the curve turns back on itself
    /// between two stations.
    TurnsBack {
        /// The station.
        index: usize,
    },
    /// The normal source's `z` is zero, or the up direction lies along the tangent.
    NoNormal,
    /// A finite-difference neighbour lies at the parameter itself.
    Neighbour,
    /// The curve cannot be evaluated. A context frame over the curve's error.
    Curve(NurbsError),
}

impl CurveFrameError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Curve(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Parameters { .. } => "curve_frame_parameters",
            Self::Outside { .. } => "curve_frame_outside",
            Self::Normal => "curve_frame_normal",
            Self::Speed { .. } => "curve_frame_speed",
            Self::TurnsBack { .. } => "curve_frame_turns_back",
            Self::NoNormal => "curve_frame_no_normal",
            Self::Neighbour => "curve_frame_neighbour",
            Self::Curve(_) => "curve_frame_curve",
        }
    }
}

impl fmt::Display for CurveFrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parameters { index } => {
                write!(
                    f,
                    "station {index}'s parameter is not finite or not increasing"
                )
            }
            Self::Outside { at } => write!(f, "the parameter {at} is off the curve's domain"),
            Self::Normal => f.write_str("the start normal is not finite or lies along the tangent"),
            Self::Speed { at } => write!(f, "the curve has no tangent at {at}"),
            Self::TurnsBack { index } => {
                write!(f, "the curve turns back before station {index}")
            }
            Self::NoNormal => {
                f.write_str("the normal source gives no normal square to the tangent")
            }
            Self::Neighbour => f.write_str("a neighbour sample lies at the parameter itself"),
            Self::Curve(_) => f.write_str("the curve cannot be evaluated"),
        }
    }
}

impl core::error::Error for CurveFrameError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Curve(e) => Some(e),
            _ => None,
        }
    }
}

type Result<T> = core::result::Result<T, CurveFrameError>;

/// A station of a frame along a curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveStation {
    /// The curve's parameter.
    pub param: f64,
    /// The point.
    pub at: Point3,
    /// The unit tangent: the frame's `x`.
    pub tangent: UnitVec3,
    /// The carried normal, square to the tangent: the frame's `z` (the pin's B vector).
    pub normal: UnitVec3,
}

impl CurveStation {
    /// The frame's `y`, `z x x`: with `x` and `z` a right-handed frame `[x | y | z]`.
    #[must_use]
    pub fn binormal(&self) -> Vec3 {
        self.normal.as_vec().cross(self.tangent.as_vec())
    }

    /// The frame `[x | y | z]` as a rotation, its columns the axes.
    #[must_use]
    pub fn rotation(&self) -> Rotation {
        Rotation([self.tangent.as_vec(), self.binormal(), self.normal.as_vec()])
    }
}

/// A frame along a curve, one station per parameter asked.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveFrames {
    /// The stations, in the order of the parameters.
    pub stations: Vec<CurveStation>,
    /// Whether the closing angle was spread: the curve is closed and the last normal is the
    /// first.
    pub closed: bool,
    /// Sampled, owed [`Owed::SpineFrame`].
    pub basis: Basis,
}

/// The point and the first `K - 1` derivatives of `c` at `u`, as vectors.
fn derivs<const K: usize>(c: &NurbsCurve<3>, u: f64) -> Result<[Vec3; K]> {
    let d = c
        .derivs::<K>(u, Approach::Above)
        .map_err(CurveFrameError::Curve)?;
    Ok(d.map(|[x, y, z]| Vec3::new(x, y, z)))
}

/// The point and unit tangent of `c` at `u`.
fn point_tangent(c: &NurbsCurve<3>, u: f64) -> Result<(Point3, UnitVec3)> {
    let [p, d] = derivs::<2>(c, u)?;
    let t = d.normalized().ok_or(CurveFrameError::Speed { at: u })?;
    Ok((Point3::new(p.x, p.y, p.z), t))
}

/// The frame along `trajectory` at the parameters `at`: the normal `normal`, taken square to
/// the tangent at `at[0]`, carried by double reflection from station to station.
///
/// On a curve whose ends are within the resolution's zone, whose end tangents are within
/// [`G1_TANGENTS`] of each other, and whose stations run over its whole domain, the frame is
/// closed (#18117): the signed angle about the last tangent from the last normal to the first
/// is spread over the stations in proportion to the parameter, each normal turned about its
/// own tangent, and the last normal is the first.
///
/// Double reflection is exact on a circle (and on a line); elsewhere its error falls as the
/// fourth power of the spacing of the stations, so the caller places stations densely enough
/// (the skin along a spine subdivides each interval). Nothing bounds the drift: the frame is
/// Sampled, owed [`Owed::SpineFrame`].
///
/// # Errors
///
/// [`CurveFrameError::Parameters`] for no stations or parameters that do not increase;
/// [`CurveFrameError::Outside`] for one off the domain; [`CurveFrameError::Normal`],
/// [`CurveFrameError::Speed`], [`CurveFrameError::TurnsBack`]; [`CurveFrameError::Curve`].
pub fn curve_frames(
    trajectory: &NurbsCurve<3>,
    normal: Vec3,
    at: &[f64],
    res: Resolution,
) -> Result<CurveFrames> {
    let (lo, hi) = trajectory.knot_vector().ends();
    let (&first, &last) = at
        .first()
        .zip(at.last())
        .ok_or(CurveFrameError::Parameters { index: 0 })?;
    for (index, w) in at.windows(2).enumerate() {
        if !matches!(w, [a, b] if b > a) {
            return Err(CurveFrameError::Parameters { index: index + 1 });
        }
    }
    if let Some(&u) = at.iter().find(|u| !(lo..=hi).contains(*u)) {
        return Err(CurveFrameError::Outside { at: u });
    }
    let (x0, t0) = point_tangent(trajectory, first)?;
    let n0 = normal - t0.as_vec() * normal.dot(t0.as_vec());
    let n0 = n0
        .normalized()
        .filter(|_| normal.is_finite())
        .ok_or(CurveFrameError::Normal)?;
    let mut stations = Vec::with_capacity(at.len());
    stations.push(CurveStation {
        param: first,
        at: x0,
        tangent: t0,
        normal: n0,
    });
    let (mut x, mut t, mut r) = (x0, t0, n0.as_vec());
    for (index, &u) in at.iter().enumerate().skip(1) {
        let (x1, t1) = point_tangent(trajectory, u)?;
        r = reflect(r, x, t.as_vec(), x1, t1.as_vec())
            .ok_or(CurveFrameError::TurnsBack { index })?;
        (x, t) = (x1, t1);
        stations.push(CurveStation {
            param: u,
            at: x1,
            tangent: t1,
            normal: r.normalized().ok_or(CurveFrameError::TurnsBack { index })?,
        });
    }
    let closed = at.len() > 2
        && first == lo
        && last == hi
        && x0.distance(x) <= res.zone().mm()
        && (t0.as_vec() - t.as_vec()).length() <= G1_TANGENTS;
    if closed {
        spread_closing(&mut stations);
    }
    Ok(CurveFrames {
        stations,
        closed,
        basis: Basis::Sampled {
            owed: Owed::SpineFrame,
        },
    })
}

/// Spreads the closing angle over the stations of a frame carried round a closed curve
/// (#18117; Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008, §6): the signed angle about the
/// last tangent from the last normal to the first, each normal between turned about its own
/// tangent by its share in proportion to its parameter, and the last normal made the first.
/// [`curve_frames`] closes its frame so; the free-form path sweep closes its own.
pub fn spread_closing(stations: &mut [CurveStation]) {
    let (Some(&head), Some(&tail)) = (stations.first(), stations.last()) else {
        return;
    };
    let (first, last) = (head.param, tail.param);
    let (b0, bk, tk) = (
        head.normal.as_vec(),
        tail.normal.as_vec(),
        tail.tangent.as_vec(),
    );
    let angle = fmath::atan2(bk.cross(b0).dot(tk), bk.dot(b0));
    let span = last - first;
    let count = stations.len();
    for s in stations.iter_mut().take(count - 1).skip(1) {
        let turn = angle * (s.param - first) / span;
        let (sn, cs) = fmath::sin_cos(turn);
        let (b, t) = (s.normal.as_vec(), s.tangent.as_vec());
        if let Some(n) = (b * cs + t.cross(b) * sn).normalized() {
            s.normal = n;
        }
    }
    if let Some(s) = stations.last_mut() {
        s.normal = head.normal;
    }
}

/// The derivative of the sweep frame `[x | y | z]` along a trajectory: `x` the unit tangent,
/// `z` from a [`NormalSource`], `y = z x x`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameRate {
    /// The frame `[x, y, z]` at the parameter.
    pub frame: [Vec3; 3],
    /// Its derivative `[x', y', z']` with respect to the trajectory's parameter.
    pub rate: [Vec3; 3],
}

/// Neighbouring samples of `z` for a finite difference: each `(z, parameter)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Neighbours {
    /// The sample before only: a one-sided difference.
    Before((Vec3, f64)),
    /// The sample after only: a one-sided difference.
    After((Vec3, f64)),
    /// Both: the central difference over the two.
    Both((Vec3, f64), (Vec3, f64)),
}

/// Where [`frame_rate`] takes the frame's `z` and its derivative from (the pin's `ZSource`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NormalSource<'a> {
    /// The curve's own direction: `z = Z / |Z|` and its derivative, `Z` this curve at the
    /// same parameter.
    Curve(&'a NurbsCurve<3>),
    /// A sample `z`, used as is, and its derivative by the difference of neighbouring
    /// samples, `(f1 - f2) / (u1 - u2)` with a missing side taken as `(z, u)`.
    Samples {
        /// `z` at the parameter.
        z: Vec3,
        /// The neighbours.
        near: Neighbours,
    },
    /// The up direction's part square to the tangent, `w = up - (up . x) x`, made unit, and
    /// its derivative from `w' = -(up . x') x - (up . x) x'` (the upright sweep).
    Up(Vec3),
    /// `z` of a rotation-minimising frame ([`curve_frames`]), and its rate `z' = -(z . x') x`:
    /// in the limit the frame turns only toward the tangent.
    RotationMinimising(Vec3),
}

/// The sweep frame along `trajectory` at `u` and its derivative (the pin's
/// `rotation_rate_of_change`, `ST_GetRotationRateOfChange`): `x = T' / |T'|`,
/// `x' = T'' / |T'| - T' (T' . T'') / |T'|^3`, `z` and `z'` from `source`, `y = z x x` and
/// `y' = z' x x + z x x'`.
///
/// # Errors
///
/// [`CurveFrameError::Speed`] where the trajectory stops; [`CurveFrameError::NoNormal`] for a
/// zero `Z` curve or an up direction along the tangent; [`CurveFrameError::Neighbour`] for a
/// neighbour at `u`; [`CurveFrameError::Curve`].
pub fn frame_rate(
    trajectory: &NurbsCurve<3>,
    u: f64,
    source: NormalSource<'_>,
) -> Result<FrameRate> {
    let [_, t1, t2] = derivs::<3>(trajectory, u)?;
    let mag = t1.length();
    if !(mag > 0.0 && mag.is_finite()) {
        return Err(CurveFrameError::Speed { at: u });
    }
    let x = t1 * (1.0 / mag);
    let dx = t2 * (1.0 / mag) - t1 * (t1.dot(t2) / (mag * mag * mag));
    let unit_rate = |w: Vec3, dw: Vec3| -> Result<(Vec3, Vec3)> {
        let m = w.length();
        if !(m > 0.0 && m.is_finite()) {
            return Err(CurveFrameError::NoNormal);
        }
        Ok((
            w * (1.0 / m),
            dw * (1.0 / m) - w * (w.dot(dw) / (m * m * m)),
        ))
    };
    let (z, dz) = match source {
        NormalSource::Curve(c) => {
            let [z0, z1] = derivs::<2>(c, u)?;
            unit_rate(z0, z1)?
        }
        NormalSource::Samples { z, near } => {
            let ((f1, u1), (f2, u2)) = match near {
                Neighbours::Before(b) => (b, (z, u)),
                Neighbours::After(a) => ((z, u), a),
                Neighbours::Both(b, a) => (b, a),
            };
            let du = u1 - u2;
            if du == 0.0 {
                return Err(CurveFrameError::Neighbour);
            }
            (z, (f1 - f2) * (1.0 / du))
        }
        NormalSource::Up(up) => {
            let (ux, udx) = (up.dot(x), up.dot(dx));
            unit_rate(up - x * ux, -(x * udx) - dx * ux)?
        }
        NormalSource::RotationMinimising(z) => (z, x * -z.dot(dx)),
    };
    let y = z.cross(x);
    let dy = dz.cross(x) + z.cross(dx);
    Ok(FrameRate {
        frame: [x, y, z],
        rate: [dx, dy, dz],
    })
}

/// How a section moves at one parameter of a sweep `S(u, v) = T(v) + M(v) C(u)`, `M` the
/// frame's columns each scaled: `M = [s_0 f_0 | s_1 f_1 | s_2 f_2]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweepMotion {
    /// The trajectory's derivative `T'`.
    pub velocity: Vec3,
    /// The frame and its derivative.
    pub frame: FrameRate,
    /// The scale of each frame axis.
    pub scale: [f64; 3],
    /// The scales' derivatives.
    pub scale_rate: [f64; 3],
}

impl SweepMotion {
    /// The columns of `M' = [s_j f_j' + s_j' f_j]`.
    fn rate_columns(&self) -> [Vec3; 3] {
        let [f0, f1, f2] = self.frame.frame;
        let [r0, r1, r2] = self.frame.rate;
        let [s0, s1, s2] = self.scale;
        let [d0, d1, d2] = self.scale_rate;
        [r0 * s0 + f0 * d0, r1 * s1 + f1 * d1, r2 * s2 + f2 * d2]
    }

    /// The cross tangent `S_v = T' + M' c` at the section's point `c` (the pin's
    /// `cross_tangent_row`, all three rows).
    #[must_use]
    pub fn cross_tangent_at(&self, c: [f64; 3]) -> Vec3 {
        let [a, b, d] = self.rate_columns();
        let [cx, cy, cz] = c;
        self.velocity + a * cx + b * cy + d * cz
    }
}

/// The cross-tangent curve `S_v(u) = T' + M' C(u)` of a sweep at one trajectory parameter
/// (the pin's `sweep_cross_tangent_crv`): an affine map of the section, so its control
/// points are the map of the section's and its weights the section's, exactly.
///
/// # Errors
///
/// [`CurveFrameError::Curve`] when a mapped control point overflows.
pub fn cross_tangent(section: &NurbsCurve<3>, motion: &SweepMotion) -> Result<NurbsCurve<3>> {
    let points = section
        .points()
        .iter()
        .map(|&c| {
            let v = motion.cross_tangent_at(c);
            [v.x, v.y, v.z]
        })
        .collect();
    NurbsCurve::new(
        section.knot_vector().clone(),
        points,
        section.weights().map(<[f64]>::to_vec),
    )
    .map_err(CurveFrameError::Curve)
}

#[cfg(test)]
mod tests;
