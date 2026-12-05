// Written for solidcorex. Apache-2.0.
//! One part of a spindle torus: the apple or the lemon, each a [`Revolution`] of an arc of
//! its tube (PF1067).
//!
//! A torus `O + (R + r cos v) (cos u X + sin u Y) + r sin v Z` whose minor radius `r` is
//! above `|R|` (a spindle torus; STEP's `TOROIDAL_SURFACE` written so, or a
//! `DEGENERATE_TOROIDAL_SURFACE`) passes through its own axis twice. Its tube splits there
//! into two closed surfaces with the same two apexes on the axis: the **apple**, the outer
//! part, and the **lemon**, the inner part. [`Torus`](crate::Torus) holds neither (it refuses
//! `r >= R`); each part is a whole turn of one arc of a tube circle: the arc of the circle
//! centred `|R|` from the axis that lies on its side of the axis for the apple, the arc of the
//! circle centred `|R|` the other way, also on the near side, for the lemon. `R` may be
//! negative (some writers use that for a spindle torus): the formula is the same, with the
//! two circles swapped.
//!
//! Each part is built as the torus formula takes it, normal and all: on the part whose tube
//! centre is at `R` the generator is the torus's own `u = 0` meridian (`b = r Z`); on the
//! other it is the meridian at `u = 1/2` turned back by half a turn (`b = -r Z`), so the
//! surface normal is the torus formula's `S_u x S_v` on both. The torus's own normal points
//! out of the region the spindle torus encloses past the lemon, so with `R > 0` it points out
//! of the apple and into the lemon, and with `R < 0` the other way.
//!
//! The surface's `u` is the torus's (a turn over `[0, 1]` from `X` on the generator's side);
//! its `v` is the arc's angle `t` in quarter arcs ([`Arcs::turn`]`(1)`), `t = 0` on the
//! circle's point furthest from the axis on that side. [`SpindlePart::over`] is the face box:
//! `u` the whole turn, `v` from apex to apex.

use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurface;
use std::f64::consts::FRAC_PI_2;

use crate::error::{Size, SurfaceError, positive};
use crate::{Procedural, ProceduralError, Revolution};

/// A side point closer than this share of the torus's size to telling the parts apart picks
/// neither: it lies on both (an apex) or on neither nearer.
const SIDE_TIE: f64 = 1e-9;

/// Which closed part of a spindle torus.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TorusPart {
    /// The outer part, round the lemon: STEP's `select_outer` true.
    Apple,
    /// The inner part, inside the apple: STEP's `select_outer` false.
    Lemon,
}

/// The apple or the lemon of a spindle torus as a revolution of its tube arc, with its face
/// box. See the [module](self).
#[derive(Clone, Debug)]
pub struct SpindlePart {
    part: TorusPart,
    surface: Procedural,
    over: Extent2d,
}

impl SpindlePart {
    /// The `part` of the torus `frame.origin + (major + minor cos v) (cos u X + sin u Y) +
    /// minor sin v Z` whose tube reaches its axis (`minor >= |major|`). `major` may be
    /// negative or zero (a zero major radius gives the sphere twice over: the apple with the
    /// torus's normal on `v` in `[-1/4, 1/4]`, outward, and the lemon with it inward).
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::NotFinite`] for either radius,
    /// [`SurfaceError::Negative`] or [`SurfaceError::Degenerate`] for the minor radius;
    /// [`SurfaceError::Degenerate`] ([`Size::Minor`]) when the tube does not reach the axis
    /// (`minor < |major|`, a ring torus: [`Torus::new`](crate::Torus::new)), and for the lemon
    /// of a horn torus (`minor == |major|`), which is a point.
    pub fn new(
        frame: &Frame,
        major: Length,
        minor: Length,
        part: TorusPart,
    ) -> Result<Self, SurfaceError> {
        let (major, minor) = sizes(major, minor)?;
        // The part whose tube centre lies at `+|R|` along X from the axis is the apple; the
        // torus formula's own meridian (`u = 0`) has its centre at `R`.
        let own = (part == TorusPart::Apple) == (major >= 0.0);
        Self::built(frame, major, minor, own, part)
    }

    /// The part of the torus ([`SpindlePart::new`]'s) that `side` lies on: the one whose
    /// tube circle passes nearer `side`.
    ///
    /// # Errors
    ///
    /// [`SpindlePart::new`]'s, and `Refused` [`SurfaceError::SideAmbiguous`] for a side point
    /// that is not finite or is as near one part as the other (an apex, or any point of a
    /// torus with zero major radius, whose two parts are one sphere).
    pub fn at(
        frame: &Frame,
        major: Length,
        minor: Length,
        side: Point3,
    ) -> Result<Self, SurfaceError> {
        let (major, minor) = sizes(major, minor)?;
        let w = side - frame.origin();
        let (x, y, h) = (
            w.dot(frame.x().as_vec()),
            w.dot(frame.y().as_vec()),
            w.dot(frame.z().as_vec()),
        );
        let rho = fmath::hypot(x, y);
        let own = (fmath::hypot(rho - major, h) - minor).abs();
        let other = (fmath::hypot(rho + major, h) - minor).abs();
        let tie = SIDE_TIE * (major.abs() + minor + w.length());
        // (A side point not finite makes the gap NaN, refused with the tie.)
        if (own - other).abs().partial_cmp(&tie) != Some(core::cmp::Ordering::Greater) {
            return Err(SurfaceError::SideAmbiguous { own, other });
        }
        let own = own < other;
        let apple = own == (major >= 0.0);
        let part = if apple {
            TorusPart::Apple
        } else {
            TorusPart::Lemon
        };
        Self::built(frame, major, minor, own, part)
    }

    /// The part on the torus's own meridian (`own`) or on the one across the axis.
    fn built(
        frame: &Frame,
        major: f64,
        minor: f64,
        own: bool,
        part: TorusPart,
    ) -> Result<Self, SurfaceError> {
        let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
        // The tube centre's signed distance from the axis along X, and the meridian plane's
        // normal: `-Y` makes the circle's own y `Z`, `Y` makes it `-Z`.
        let (centre, normal) = if own {
            (major, -frame.y().as_vec())
        } else {
            (-major, frame.y().as_vec())
        };
        let cos = -centre / minor;
        if !(-1.0..1.0).contains(&cos) {
            return Err(SurfaceError::Degenerate {
                size: Size::Minor,
                value: minor,
            });
        }
        let theta = fmath::acos(cos);
        let at = frame.origin() + x * centre;
        let circle_frame =
            Frame::from_axes(at, x, normal).map_err(|_| SurfaceError::NotFinite {
                size: Size::Major,
                value: major,
            })?;
        let circle =
            Circle::new(circle_frame, Length::from_mm(minor), Sense::Forward).map_err(|_| {
                SurfaceError::Degenerate {
                    size: Size::Minor,
                    value: minor,
                }
            })?;
        let k = (theta / FRAC_PI_2).ceil();
        let range = Extent1d::new(-k * FRAC_PI_2, k * FRAC_PI_2)
            .ok_or(SurfaceError::Procedural(ProceduralError::NotFinite))?;
        let rev = Revolution::new(&Curve::Circle(circle), range, frame.origin(), z)
            .map_err(SurfaceError::Procedural)?;
        let surface = Procedural::new(rev).map_err(SurfaceError::Procedural)?;
        let turn = Arcs::turn(1.0);
        let over = Extent2d::from_bounds(0.0, turn.parameter(-theta), 1.0, turn.parameter(theta))
            .ok_or(SurfaceError::Degenerate {
            size: Size::Minor,
            value: minor,
        })?;
        Ok(Self {
            part,
            surface,
            over,
        })
    }

    /// Which part.
    #[must_use]
    pub const fn part(&self) -> TorusPart {
        self.part
    }

    /// The revolution: `u` the torus's turn, `v` the arc's angle in quarter arcs.
    #[must_use]
    pub const fn surface(&self) -> &Procedural {
        &self.surface
    }

    /// The part's face box: `u` over `[0, 1]`, `v` from apex to apex.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The part's exact NURBS form over [`SpindlePart::over`], in the same uv.
    ///
    /// # Errors
    ///
    /// [`Procedural::to_nurbs`]'s, on overflow only.
    pub fn to_nurbs(&self) -> Result<NurbsSurface<3>, SurfaceError> {
        self.surface.to_nurbs(&self.over)
    }
}

/// The finite major radius and the finite positive minor radius.
fn sizes(major: Length, minor: Length) -> Result<(f64, f64), SurfaceError> {
    let major = major.mm();
    if !major.is_finite() {
        return Err(SurfaceError::NotFinite {
            size: Size::Major,
            value: major,
        });
    }
    Ok((major, positive(Size::Minor, minor.mm())?))
}

#[cfg(test)]
#[path = "spindle_tests.rs"]
mod tests;
