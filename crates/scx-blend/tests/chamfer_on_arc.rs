// Written for solidcorex. Apache-2.0.
//! The pin's #2546 tests (`issue_420_chamfer_on_arc.rs`): the cube of #9522 (x, y -15..15, z
//! 0..30) with its four vertical edges rounded R5, then its bottom loop of four lines and
//! four arcs chamfered `d`. Each arc's chamfer is the cone about its round's axis whose apex
//! is `5 - d` below the bottom face; its rail on the bottom face is an arc of radius `5 - d`
//! over a quarter turn, its ends `sqrt(2) (5 - d)` apart.
//!
//! - Short of the rounds' radius, and exactly at it (the cones' apexes on the rounds' axes),
//!   the chamfer builds at the closed form, by the meridian section ([`scx_blend`]'s
//!   closed-form chord).
//! - Where the corner arcs come within the part's resolution (two of the trace's tolerances,
//!   `1e-5` at the default; the pin's is `8e-5`, two of its approximation tolerances), the
//!   chamfer is refused naming the largest size whose arcs the part resolves,
//!   `5 - 1e-5 / sqrt(2)`, and that it closes to a point at 5
//!   (`TraceError::RailBelowResolution`).
//! - Past the rounds' radius the R5 rounds curve tighter than the chamfer's offset: refused
//!   naming 5 (`TraceError::TooTight`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The resolution within which a rail's two end vertices are one: two of the trace's
/// tolerances at the default.
const RESOLUTION: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges whose curve's middle satisfies `keep`.
fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                keep(curve.point(interval.mid())).then_some(e.id())
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

fn rounded_cube() -> Brep {
    let cube = scx_make::block(
        &Frame::new(Point3::new(-15.0, -15.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(30.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let corners = edges_where(&cube, |m| (m.z - 15.0).abs() < 1e-6);
    assert_eq!(corners.len(), 4);
    let ask = BlendAsk {
        edges: corners,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&cube, &[ask], cx)).unwrap().done.body
}

fn chamfered(b: &Brep, d: f64) -> Result<Blended, InsertError> {
    let bottom = edges_where(b, |m| m.z.abs() < 1e-6);
    assert_eq!(bottom.len(), 8);
    let ask = BlendAsk {
        edges: bottom,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The closed form: the rounded cube less the chamfer, by the coarea formula
/// `int_0^d (d - s) (80 + 2 pi (5 - s)) ds` (the bottom face's inward offset by s has
/// perimeter 80 + 2 pi (5 - s), the chamfer's height there is d - s).
fn closed_form(d: f64) -> f64 {
    (900.0 - (4.0 - PI) * 25.0) * 30.0 - (40.0 * d * d + PI * d * d * (5.0 - d / 3.0))
}

/// The chamfer built: a solid that passes the contract, 18 faces (the box's six, four
/// rounds, four plane and four cone chamfers), of the closed-form volume.
fn assert_builds(b: &Brep, d: f64) {
    let got = chamfered(b, d)
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
        .done
        .body;
    assert_eq!(got.faces().count(), 18, "d {d}");
    with_cx(|cx| {
        let report = scx_check::check(&got, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "d {d}: {report:?}");
        scx_check::contract(&got, cx, Contacts::Refused).unwrap();
    });
    let want = closed_form(d);
    let v = vol(&got);
    assert!((v - want).abs() < 1e-9 * want, "d {d}: {v} vs {want}");
}

/// #2546 (WR-740): a chamfer just short of the rounds' radius builds, and exactly as wide as
/// the rounds, the cones' apexes on the rounds' axes. (Read from a certified station, the
/// chamfer's swept point near the axis carried a box too wide for the closed form, and the
/// march stalled from about 4.9995.)
#[test]
fn issue_2546_chamfers_just_short_of_the_rounds_build_at_the_closed_form() {
    let b = rounded_cube();
    for d in [4.99, 4.999, 4.9995, 4.9998, 4.9999, 4.99995, 4.99998, 5.0] {
        assert_builds(&b, d);
    }
}

/// #2546 (WR-739): closer to the rounds' radius than the resolution allows, the corner arcs'
/// ends would be one vertex: refused before the run, naming the largest size whose arcs the
/// part resolves and that the rail closes to a point at 5.
#[test]
fn issue_2546_chamfers_within_the_resolution_of_the_rounds_are_refused_naming_the_limit() {
    let b = rounded_cube();
    let limit = 5.0 - RESOLUTION / SQRT_2;
    for d in [limit + 1e-7, 4.999995, 4.999999] {
        let err = chamfered(&b, d).unwrap_err();
        let (chord, resolution, fits, point_size) = match &err {
            InsertError::Plan(PlanError::Trace {
                cause:
                    TraceError::RailBelowResolution {
                        chord,
                        resolution,
                        fits,
                        point_size,
                        ..
                    },
                ..
            }) => (*chord, *resolution, *fits, *point_size),
            _ => panic!("d {d}: {err:?}"),
        };
        assert_eq!(err.kind(), ErrorKind::Refused, "d {d}");
        assert!((chord - SQRT_2 * (5.0 - d)).abs() < 1e-9, "d {d}: {chord}");
        assert_eq!(resolution, RESOLUTION, "d {d}");
        assert!((fits - limit).abs() < 1e-12, "d {d}: {fits} vs {limit}");
        assert!((point_size - 5.0).abs() < 1e-12, "d {d}: {point_size}");
        let text = err.to_string();
        assert!(
            text.contains(&format!(
                "The part resolves the rail below {fits}, and at exactly {point_size} it closes \
                 to a point"
            )),
            "d {d}: {text}"
        );
    }
}

/// #2546 (WR-739): past the rounds' radius the cones' apexes are above the bottom face and
/// the corner arcs would run on the far side of the rounds' axes. The chamfer's regularity
/// finds it first: the R5 rounds curve tighter than its offset of d, which does not fit them,
/// naming 5.
#[test]
fn issue_2546_chamfers_past_the_rounds_radius_are_refused_naming_it() {
    let b = rounded_cube();
    for d in [5.0001, 5.0002, 5.1] {
        let err = chamfered(&b, d).unwrap_err();
        let InsertError::Plan(PlanError::Trace {
            cause: TraceError::TooTight { fits, .. },
            ..
        }) = err
        else {
            panic!("d {d}: {err:?}");
        };
        assert!((fits - 5.0).abs() < 1e-12, "d {d}: {fits}");
    }
}
