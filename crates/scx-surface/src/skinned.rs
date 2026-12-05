// Written for solidcorex. Apache-2.0.
//! [`skinned_surface`]: the surface skinned through cross sections, with optional rails or a
//! spine and derivative strips at its first and last section (the pin's
//! `BSplineSurface::create_skinned_surface` and `create_skinned_surface_mapped`,
//! `CreateSkinnedSurface`).
//!
//! The steps follow the pin:
//!
//! - **Two rails** are made compatible ([`CompatibleCurves::from_curves`]); the second is
//!   mapped onto the first one's domain, and the section parameters (the first rail's) stay
//!   where they are.
//! - **Few sections**: with at most three sections, a rail whose degree is below the
//!   sections plus the strips, less one, is raised to it (the pin's "B542"). A raise that
//!   fails leaves the rail as it was, as in the pin.
//! - **The degree**: without strips, a degree of at least the section count is lowered to the
//!   count less one (one span through the sections).
//! - **Along a spine** ([`Guides::Spine`]): the sections are placed on the spine's carried
//!   frame, starting from the third axis of the unit frame of the spine's tangent at its start
//!   ([`Vec3::make_unit_ortho_vectors`]), with five frame stations between sections (two from
//!   nine sections up), and skinned with the spine's end tangents from degree 2
//!   ([`skin_along_spine`]).
//! - **Otherwise** the sections are skinned with [`skin_strips`]: the strips at the first and
//!   last section are G1 at their `v = v_min` side (the pin's `Bottom`, both), the rails run
//!   along, knots across are removed within `approx_tol` where it is positive, and with rails
//!   and a strip the knots across are the rails' where their count fits the skin.
//!
//! The sections are the surface's iso-curves at constant [`SkinnedOptions::iso`]; each
//! section's knots go to the surface's parameter along the sections by the map
//! [`CompatibleCurves::from_curves`] uses ([`SkinnedSurface::section_maps`], the pin's
//! `KnotMap`s, given on the spine path too).
//!
//! | solidcore at the pin (`nurbs::b_spline_surface_n_lib::p2`) | here |
//! |---|---|
//! | `SkinnedSurfaceOptions` (`rail1`, `rail2`, `rail1_used_as_spine_curve`, `intersections_with_rails`, `section_params`) | [`Guides`]: a spine or rails always with their parameters (the pin's checks for a spine or rails without them are not representable) |
//! | `synchronized` | none: the sections are always made compatible exactly |
//! | `cross_section_surf_param` | [`SkinnedOptions::iso`] |
//! | `deriv_surfs` | [`SkinnedOptions::strips`] |
//! | `approx_tol`, `degree` | [`SkinnedOptions::removal`], [`SkinnedOptions::degree`] |
//! | the second rail's parameters, reintersected after its reparametrisation (`local_curve_intersect`) | not needed: only the first rail's parameters reach the skin, and the first rail keeps its domain |
//! | two rails of different domains both reparametrised onto `[0, 1]` | the second mapped onto the first one's domain |
//! | `make_knots` (Greville knots of the parameters, with strips and no rails) | none: their count never fits a skin with strips, so the pin's skin always refuses them and retries without (its first retry) |
//! | the retries without the knots and then without the strips after a failure | the knots are passed only where their count fits (the skin's first check); a failure is the error (no catch-and-retry) |
//! | `want_maps`, `KnotMap` | [`SkinnedSurface::section_maps`], always |

use core::fmt;

use scx_num::NumError;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::units::Resolution;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve, NurbsError, mapped_parameter};
use scx_nurbs_surface::skin::{Continuity, SkinError, Skinned, Strip, StripSkin, skin_strips};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};

use crate::spine_skin::{Align, SpineDerivs, SpineSkin, SpineSkinError, skin_along_spine};

/// The pin's subdivision level of the spine's frame between sections below
/// [`SPINE_FEW_SECTIONS`] sections.
pub const SPINE_SUBDIVISIONS: usize = 5;

/// The pin's subdivision level from [`SPINE_FEW_SECTIONS`] sections up.
pub const SPINE_SUBDIVISIONS_MANY: usize = 2;

/// The section count from which the spine's frame takes [`SPINE_SUBDIVISIONS_MANY`].
pub const SPINE_FEW_SECTIONS: usize = 9;

/// The most sections for which a rail's degree is raised to fit the constraints.
pub const FEW_SECTIONS: usize = 3;

/// The rails of a railed skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Rails<'a> {
    /// A rail through the sections' first control points.
    First(&'a NurbsCurve<3>),
    /// A rail through their last control points.
    Second(&'a NurbsCurve<3>),
    /// Both.
    Both(&'a NurbsCurve<3>, &'a NurbsCurve<3>),
}

/// What guides the skin across the sections.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Guides<'a> {
    /// Nothing: the sections at `params` (one per section, increasing), or at the chord
    /// lengths of their control points.
    Free {
        /// The parameters across.
        params: Option<&'a [f64]>,
    },
    /// Rails across the sections, section `k` meeting the first rail (or the only one) at
    /// `params[k]`.
    Rails {
        /// The rails.
        rails: Rails<'a>,
        /// The first rail's parameters at the sections.
        params: &'a [f64],
    },
    /// A spine the sections are placed along, section `k` at `params[k]`.
    Spine {
        /// The spine.
        spine: &'a NurbsCurve<3>,
        /// The spine's parameters at the sections.
        params: &'a [f64],
    },
}

/// How [`skinned_surface`] skins.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SkinnedOptions<'a> {
    /// The guides across the sections.
    pub guides: Guides<'a>,
    /// Surfaces whose `v = v_min` side lies on the first and on the last section, met G1.
    pub strips: [Option<&'a NurbsSurface<3>>; 2],
    /// The degree across the sections (with rails, the rails' instead).
    pub degree: usize,
    /// Knots across removed while the surface stays within this distance, where positive.
    pub removal: f64,
    /// The sections are the surface's iso-curves at constant `iso` (the pin's default is
    /// [`ParamAxis::U`]).
    pub iso: ParamAxis,
    /// The resolution of a spine's closure check.
    pub res: Resolution,
}

/// A skinned surface and where each section's knots went.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SkinnedSurface {
    /// The surface with its certified bound through the (placed) sections.
    pub skinned: Skinned<3>,
    /// For each section, each distinct knot and its value in the surface's parameter along
    /// the sections.
    pub section_maps: Vec<Vec<(f64, f64)>>,
    /// [`Owed::SpineFrame`] when the sections were placed on a spine's carried frame.
    pub owed: Option<Owed>,
}

/// Why [`skinned_surface`] makes no surface.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SkinnedError {
    /// No sections.
    NoSections,
    /// Not one parameter per section.
    Parameters {
        /// The parameters given.
        count: usize,
        /// The sections.
        sections: usize,
    },
    /// The sections, or two rails, cannot be made compatible.
    Compatible(NurbsError),
    /// The spine's tangent at its start cannot be read.
    SpineStart(NurbsError),
    /// The spine's tangent at its start has no direction.
    SpineTangent(NumError),
    /// The skin's error.
    Skin(SkinError),
    /// The skin along the spine's error.
    Spine(SpineSkinError),
}

impl SkinnedError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::NoSections | Self::Parameters { .. } => ErrorKind::Refused,
            Self::Compatible(e) | Self::SpineStart(e) => e.kind(),
            Self::SpineTangent(e) => e.kind(),
            Self::Skin(e) => e.kind(),
            Self::Spine(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoSections => "skinned_no_sections",
            Self::Parameters { .. } => "skinned_parameters",
            Self::Compatible(_) => "skinned_compatible",
            Self::SpineStart(_) => "skinned_spine_start",
            Self::SpineTangent(_) => "skinned_spine_tangent",
            Self::Skin(_) => "skinned_skin",
            Self::Spine(_) => "skinned_spine",
        }
    }
}

impl fmt::Display for SkinnedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoSections => f.write_str("no cross sections to skin"),
            Self::Parameters { count, sections } => {
                write!(f, "{count} parameters for {sections} cross sections")
            }
            Self::Compatible(e) => write!(f, "the curves cannot be made compatible: {e}"),
            Self::SpineStart(e) => write!(f, "the spine's start cannot be read: {e}"),
            Self::SpineTangent(e) => write!(f, "the spine's start tangent: {e}"),
            Self::Skin(e) => write!(f, "the skin: {e}"),
            Self::Spine(e) => write!(f, "the skin along the spine: {e}"),
        }
    }
}

impl std::error::Error for SkinnedError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Compatible(e) | Self::SpineStart(e) => Some(e),
            Self::SpineTangent(e) => Some(e),
            Self::Skin(e) => Some(e),
            Self::Spine(e) => Some(e),
            Self::NoSections | Self::Parameters { .. } => None,
        }
    }
}

fn check_params(params: &[f64], sections: usize) -> Result<(), SkinnedError> {
    if params.len() == sections {
        Ok(())
    } else {
        Err(SkinnedError::Parameters {
            count: params.len(),
            sections,
        })
    }
}

/// `rail` raised to degree `constraints - 1` where it is lower; as it was where the raise
/// fails (the pin ignores the status).
fn raised(rail: NurbsCurve<3>, constraints: usize) -> NurbsCurve<3> {
    let degree = rail.degree();
    if degree + 1 < constraints {
        rail.elevate(constraints - 1 - degree).unwrap_or(rail)
    } else {
        rail
    }
}

/// Each section's distinct knots and their images on the first section's domain.
fn section_maps(sections: &[NurbsCurve<3>]) -> Vec<Vec<(f64, f64)>> {
    let Some(first) = sections.first() else {
        return Vec::new();
    };
    let onto = first.domain();
    let onto = [onto.min(), onto.max()];
    sections
        .iter()
        .map(|c| {
            let from = c.domain();
            let from = [from.min(), from.max()];
            let mut out: Vec<(f64, f64)> = Vec::new();
            for &k in c.knots() {
                if out.last().is_none_or(|&(l, _)| l.to_bits() != k.to_bits()) {
                    out.push((k, mapped_parameter(k, from, onto)));
                }
            }
            out
        })
        .collect()
}

/// The surface skinned through `sections` (module docs): the sections are its iso-curves at
/// constant `how.iso`, guided by rails or a spine, meeting the strips G1 at its first and
/// last section.
///
/// # Errors
///
/// [`SkinnedError::NoSections`]; [`SkinnedError::Parameters`] for parameters not one per
/// section; [`SkinnedError::Compatible`] for two rails or sections that cannot be made
/// compatible; [`SkinnedError::SpineStart`] and [`SkinnedError::SpineTangent`] for a
/// spine whose start tangent cannot be had; [`SkinnedError::Skin`] and
/// [`SkinnedError::Spine`] with the skin's cause.
pub fn skinned_surface(
    sections: &[NurbsCurve<3>],
    how: &SkinnedOptions<'_>,
) -> Result<SkinnedSurface, SkinnedError> {
    let count = sections.len();
    if count == 0 {
        return Err(SkinnedError::NoSections);
    }
    let strip_count = how.strips.iter().flatten().count();
    let constraints = count + strip_count;
    let few = |rail: &NurbsCurve<3>| {
        if count <= FEW_SECTIONS {
            raised(rail.clone(), constraints)
        } else {
            rail.clone()
        }
    };
    // Without strips, one span through the sections where the degree allows.
    let degree = if strip_count == 0 && how.degree >= count {
        count - 1
    } else {
        how.degree
    };
    let maps = section_maps(sections);

    let (skinned, owed) = match how.guides {
        Guides::Spine { spine, params } => {
            check_params(params, count)?;
            let start = spine.domain().min();
            let [_, d] = spine
                .derivs::<2>(start, Approach::Above)
                .map_err(SkinnedError::SpineStart)?;
            let [_, _, z] = Vec3::from(d)
                .make_unit_ortho_vectors(None)
                .map_err(SkinnedError::SpineTangent)?;
            let spine = few(spine);
            let profiles =
                CompatibleCurves::from_curves(sections).map_err(SkinnedError::Compatible)?;
            let spine_skin = SpineSkin {
                degree,
                derivs: if degree < 2 {
                    SpineDerivs::None
                } else {
                    SpineDerivs::Ends
                },
                align: Some(Align {
                    normal: z.into(),
                    subdivisions: if count < SPINE_FEW_SECTIONS {
                        SPINE_SUBDIVISIONS
                    } else {
                        SPINE_SUBDIVISIONS_MANY
                    },
                }),
            };
            let s = skin_along_spine(&profiles, &spine, params, &spine_skin, how.res)
                .map_err(SkinnedError::Spine)?;
            (s.skinned, s.owed)
        }
        Guides::Free { params } => {
            if let Some(p) = params {
                check_params(p, count)?;
            }
            let skin = strip_skin(how, degree, params, [None, None], None);
            (
                skin_strips(sections, &skin).map_err(SkinnedError::Skin)?,
                None,
            )
        }
        Guides::Rails { rails, params } => {
            check_params(params, count)?;
            let [first, second] = match rails {
                Rails::First(a) => [Some(few(a)), None],
                Rails::Second(b) => [None, Some(few(b))],
                Rails::Both(a, b) => {
                    let both = CompatibleCurves::from_curves(&[a.clone(), b.clone()])
                        .map_err(SkinnedError::Compatible)?;
                    let a = both.curve(0).unwrap_or_else(|| a.clone());
                    let b = both.curve(1).unwrap_or_else(|| b.clone());
                    [Some(few(&a)), Some(few(&b))]
                }
            };
            // With a strip, the knots across are the rails' where their count fits the skin.
            let knots = (strip_count > 0)
                .then(|| first.as_ref().or(second.as_ref()))
                .flatten()
                .map(NurbsCurve::knot_vector)
                .filter(|k| k.point_count() == constraints)
                .cloned();
            let skin = strip_skin(
                how,
                degree,
                Some(params),
                [first.as_ref(), second.as_ref()],
                knots.as_ref(),
            );
            (
                skin_strips(sections, &skin).map_err(SkinnedError::Skin)?,
                None,
            )
        }
    };
    let skinned = match how.iso {
        ParamAxis::V => skinned,
        ParamAxis::U => Skinned {
            surface: skinned.surface.swapped(),
            through: skinned.through,
        },
    };
    Ok(SkinnedSurface {
        skinned,
        section_maps: maps,
        owed,
    })
}

fn strip_skin<'a>(
    how: &SkinnedOptions<'a>,
    degree: usize,
    params: Option<&'a [f64]>,
    rails: [Option<&'a NurbsCurve<3>>; 2],
    knots: Option<&'a scx_nurbs::KnotVector>,
) -> StripSkin<'a> {
    let strip = |s: Option<&'a NurbsSurface<3>>| {
        s.map(|surface| Strip {
            surface,
            side: Boundary::VMin,
            continuity: Continuity::G1,
        })
    };
    StripSkin {
        degree,
        params,
        knots,
        strips: [strip(how.strips[0]), strip(how.strips[1])],
        rails,
        removal: (how.removal > 0.0).then_some(how.removal),
    }
}
