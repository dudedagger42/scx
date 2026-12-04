// Written for solidcorex. Apache-2.0.
//! The suite's base solids, each from primitives (`scx_testkit::bodies::made`), some also
//! built a second way through a Boolean ([`Build::Joined`]) so the same point set comes with
//! another face structure. [`base`] checks each against its closed-form volume before any
//! blend, so a base scx builds wrong is a set-up failure and never a blend verdict.

use core::f64::consts::PI;

use scx_blend::BlendOptions;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::run::{Kind, asks, doc, mm, run, vol, with_cx};
use super::truth::straight_round;

/// The base solids (plan 2.1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Base {
    /// The block `[0, 40] × [0, 30] × [0, 20]`.
    Box,
    /// The cylinder of radius 15 about z from 0 to 20.
    CylRim,
    /// The L prism along x, 40 long: (y, z) = (0,0) (30,0) (30,30) (20,30) (20,10) (0,10).
    LBlock,
    /// The plate `60 × 60 × 10` with a boss of radius 10, 15 high, centred at (30, 30).
    BossFoot,
    /// [`Base::Box`], for the three edges at its corner (0, 0, 20).
    Corner3,
    /// [`Base::Box`], for its two long top edges.
    TwoEdges,
    /// [`Base::Box`] with its upright edge through (0, 0, 10) rounded r 5.
    Chain,
    /// The cylinder of radius 15 about z from 0 to 40, cut flat at x = 8.
    FlatCyl,
    /// The plate `60 × 40 × 10`, its edge through (60, 20, 10) rounded r 8, with a boss of
    /// radius 10, 15 high, centred at (38, 20).
    PlateAndBoss,
}

/// How a base is built. Both give the same point set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Build {
    /// From one constructor where there is one.
    Direct,
    /// Through a union of two pieces.
    Joined,
}

impl Base {
    /// Every base.
    pub const ALL: [Self; 9] = [
        Self::Box,
        Self::CylRim,
        Self::LBlock,
        Self::BossFoot,
        Self::Corner3,
        Self::TwoEdges,
        Self::Chain,
        Self::FlatCyl,
        Self::PlateAndBoss,
    ];

    /// The name used in case ids.
    pub fn name(self) -> &'static str {
        match self {
            Self::Box => "box",
            Self::CylRim => "cyl",
            Self::LBlock => "lblock",
            Self::BossFoot => "bossfoot",
            Self::Corner3 => "corner3",
            Self::TwoEdges => "twoedges",
            Self::Chain => "chain",
            Self::FlatCyl => "flatcyl",
            Self::PlateAndBoss => "plateandboss",
        }
    }

    /// The closed-form volume, mm³.
    pub fn volume(self) -> f64 {
        match self {
            Self::Box | Self::Corner3 | Self::TwoEdges => 24000.0,
            Self::CylRim => 4500.0 * PI,
            Self::LBlock => 20000.0,
            Self::BossFoot => 36000.0 + 1500.0 * PI,
            // the upright edge is 20 long between square planes
            Self::Chain => 24000.0 - straight_round(5.0, 20.0),
            // the disc less the segment beyond x = 8: r² acos(d/r) − d √(r² − d²)
            Self::FlatCyl => {
                let seg = 225.0 * fmath::acos(8.0 / 15.0) - 8.0 * 161f64.sqrt();
                40.0 * (225.0 * PI - seg)
            }
            // the plate's far edge, 40 long, rounded r 8; the boss stands clear of the round
            Self::PlateAndBoss => 24000.0 - straight_round(8.0, 40.0) + 1500.0 * PI,
        }
    }

    /// Whether [`Build::Joined`] builds it another way.
    pub fn joins(self) -> bool {
        matches!(
            self,
            Self::Box | Self::Corner3 | Self::TwoEdges | Self::CylRim | Self::LBlock
        )
    }
}

fn e(x: impl core::fmt::Debug) -> String {
    format!("{x:?}")
}

/// The block `size` with its least corner at `at`.
pub fn block_at(at: [f64; 3], size: [f64; 3]) -> Result<Brep, String> {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    Ok(made::block(&f, size.map(mm), &doc()).map_err(e)?.body)
}

/// The upright cylinder of radius `r`, `h` high, its base centred at `at`.
pub fn cylinder_at(at: [f64; 3], r: f64, h: f64) -> Result<Brep, String> {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("frame")?;
    Ok(made::cylinder(&f, mm(r), mm(h), &doc()).map_err(e)?.body)
}

/// The prism on the polygon `pts` (its sides in order) of `frame`'s x, y plane, from
/// `z = 0` to `z = h` in the frame.
pub fn prism_in(frame: &Frame, pts: &[[f64; 2]], h: f64) -> Result<Brep, String> {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let doc = doc();
    let region = Region::new(segs, vec![], doc.resolution()).map_err(e)?;
    Ok(
        made::extrude(&region, frame, Span::new(mm(0.0), mm(h)), &doc)
            .map_err(e)?
            .body,
    )
}

/// The Boolean `op` of `a` and `b`.
pub fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    with_cx(|cx| boolean(a, b, op, cx))
        .map(|d| d.body)
        .map_err(|x| format!("{op:?}: {x:?}"))
}

/// The base `b` built `how`, its volume checked against [`Base::volume`] to `1e-12`
/// relative. A base with no second build of its own gives its one build for
/// [`Build::Joined`], except [`Base::Chain`] and nothing else built on [`Base::Box`]: the chain
/// is rounded on the joined box.
///
/// # Errors
///
/// A constructor's, Boolean's or blend's refusal, or a volume off its closed form: every
/// case on the base is then not judged, with this reason.
pub fn base(b: Base, how: Build) -> Result<Brep, String> {
    let joined = how == Build::Joined && b.joins();
    let body = match b {
        Base::Box | Base::Corner3 | Base::TwoEdges if joined => combine(
            &block_at([0.0; 3], [40.0, 30.0, 12.0])?,
            &block_at([0.0, 0.0, 12.0], [40.0, 30.0, 8.0])?,
            BooleanOp::Union,
        )?,
        Base::Box | Base::Corner3 | Base::TwoEdges => block_at([0.0; 3], [40.0, 30.0, 20.0])?,
        Base::CylRim if joined => combine(
            &cylinder_at([0.0; 3], 15.0, 12.0)?,
            &cylinder_at([0.0, 0.0, 12.0], 15.0, 8.0)?,
            BooleanOp::Union,
        )?,
        Base::CylRim => cylinder_at([0.0; 3], 15.0, 20.0)?,
        Base::LBlock if joined => combine(
            &block_at([0.0; 3], [40.0, 30.0, 10.0])?,
            &block_at([0.0, 20.0, 10.0], [40.0, 10.0, 20.0])?,
            BooleanOp::Union,
        )?,
        Base::LBlock => {
            // (u, v) = (y, z): the frame's z is world x, its x world y
            let f = Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .ok_or("frame")?;
            prism_in(
                &f,
                &[
                    [0.0, 0.0],
                    [30.0, 0.0],
                    [30.0, 30.0],
                    [20.0, 30.0],
                    [20.0, 10.0],
                    [0.0, 10.0],
                ],
                40.0,
            )?
        }
        Base::BossFoot => combine(
            &block_at([0.0; 3], [60.0, 60.0, 10.0])?,
            &cylinder_at([30.0, 30.0, 10.0], 10.0, 15.0)?,
            BooleanOp::Union,
        )?,
        Base::Chain => {
            let bx = base(Base::Box, how)?;
            let a = asks(&bx, &[[0.0, 0.0, 10.0]], Kind::Round, 5.0)?;
            run(&bx, &a, &BlendOptions::default())
                .body()
                .cloned()
                .ok_or("the chain's first round does not build")?
        }
        Base::FlatCyl => combine(
            &cylinder_at([0.0; 3], 15.0, 40.0)?,
            &block_at([-20.0, -20.0, -1.0], [28.0, 40.0, 42.0])?,
            BooleanOp::Intersect,
        )?,
        Base::PlateAndBoss => {
            let plate = block_at([0.0; 3], [60.0, 40.0, 10.0])?;
            let a = asks(&plate, &[[60.0, 20.0, 10.0]], Kind::Round, 8.0)?;
            let rounded = run(&plate, &a, &BlendOptions::default())
                .body()
                .cloned()
                .ok_or("the plate's round does not build")?;
            combine(
                &rounded,
                &cylinder_at([38.0, 20.0, 10.0], 10.0, 15.0)?,
                BooleanOp::Union,
            )?
        }
    };
    let (v, want) = (vol(&body)?, b.volume());
    if (v - want).abs() > 1e-12 * want {
        return Err(format!("{} ({how:?}) measures {v}, not {want}", b.name()));
    }
    Ok(body)
}
