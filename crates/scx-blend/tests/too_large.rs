// Written for solidcorex. Apache-2.0.
//! A size too large or too small is refused naming the size that fits (rows `BL42`, `BL43`):
//!
//! - a 30 x 2 x 10 wall with both top edges chamfered or rounded 1.5: the two bands meet on
//!   the 2-wide top at 1 each, so the fit is 1 and, chamfered at it, each edge loses the
//!   prism of the right triangle of side 1 along the wall's 30 (`30 d²` in all);
//! - the corner of a 40 x 30 x 20 block chamfered 1, 1, 3: the mitre point of the three planes
//!   is inside the corner while the third chamfer is under `1 + 1`, so the fit is 2 (open);
//!   chamfered 1, 2, 3 the third is as wide as the other two together, so the fit is 3 (open);
//! - a crease turning 5 degrees, rounded 1e-4: within the edge's tolerance, refused naming a
//!   size above it that builds, where 0.5 builds.
//!
//! - a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through the plate at the post's
//!   corner, both foot edges rounded 6 (row `BL38c`, the pin's `post_foot` test): each round
//!   ends on its own cap, and the opening's rim, 5 long, is the room for the plate's foot,
//!   so the fit is 5; at 5 the foot is the rim's far vertex, and the body is the plate and
//!   post with the fillet section `25 (1 - pi/4)` along the two 10-long foot edges.
//!
//! Each fit is then built, and the bodies stay as they came in on the refusal.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, FitSite, InsertError, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(size: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: &[EdgeId], size: &Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: size.clone(),
        section,
    }
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    ask(edges, &Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    ask(edges, &Size::Radius(mm(r)), Section::Circle)
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn too_large(e: &InsertError) -> (EdgeId, f64) {
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    match e {
        InsertError::TooLarge { edge, fits, .. } => (*edge, *fits),
        other => panic!("{other}"),
    }
}

fn wall() -> (Brep, [EdgeId; 2]) {
    let b = block([30.0, 2.0, 10.0]);
    let es = [
        edge_at(&b, [15.0, 0.0, 10.0]),
        edge_at(&b, [15.0, 2.0, 10.0]),
    ];
    (b, es)
}

#[test]
fn a_chamfer_too_wide_for_a_wall_names_the_distance_that_builds() {
    let (b, es) = wall();
    let (_, fits) =
        too_large(&run(&b, &[chamfer(&es, 1.5)], &BlendOptions::default()).unwrap_err());
    assert!(fits <= 1.0 && fits > 1.0 - 1e-3, "{fits}");
    let built = run(&b, &[chamfer(&es, fits)], &BlendOptions::default()).unwrap();
    let removed = vol(&b) - vol(&built);
    assert!(
        (removed - 30.0 * fits * fits).abs() <= 1e-8 * removed,
        "{removed}"
    );
}

#[test]
fn a_round_too_big_for_a_wall_names_the_radius_that_builds() {
    let (b, es) = wall();
    let (_, fits) = too_large(&run(&b, &[round(&es, 1.5)], &BlendOptions::default()).unwrap_err());
    assert!(fits <= 1.0 && fits > 0.99, "{fits}");
    run(&b, &[round(&es, fits)], &BlendOptions::default()).unwrap();
}

/// Where a refusal's fit is bound (#24997).
fn site(e: &InsertError) -> FitSite {
    match e {
        InsertError::TooLarge { site: Some(s), .. } => *s,
        other => panic!("no site: {other}"),
    }
}

/// The wall's top face (z = 10), the face its two top edges share.
fn top(b: &Brep, es: [EdgeId; 2]) -> FaceId {
    let fa: Vec<FaceId> = b.edge(es[0]).unwrap().fins().map(|f| f.face).collect();
    b.edge(es[1])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| fa.contains(f))
        .unwrap()
}

/// The refusals name where the bound is (the pin's `BandFit`): two chamfers' bands meet on
/// the wall's top, at the line between them (y = 1); two rounds' bands meet on it, found by a
/// search of radii, which names no point. (A rail off its face, the pin's `FaceFit`, is
/// `fit::tests`.)
#[test]
fn a_fit_names_the_face_and_point_where_the_bands_meet() {
    let (b, es) = wall();
    let face = top(&b, es);
    let near = |p: Point3, y: f64| (p.y - y).abs() < 1e-6 && (p.z - 10.0).abs() < 1e-6;
    let s = site(&run(&b, &[chamfer(&es, 1.5)], &BlendOptions::default()).unwrap_err());
    assert_eq!(s.face, face);
    let at = s.at.unwrap();
    assert!(near(at, 1.0) && at.x > 0.0 && at.x < 30.0, "{at:?}");
    let s = site(&run(&b, &[round(&es, 1.5)], &BlendOptions::default()).unwrap_err());
    assert_eq!((s.face, s.at), (face, None));
}

#[test]
fn a_chamfer_past_its_neighbours_at_a_corner_names_the_size_that_closes_it() {
    let b = block([40.0, 30.0, 20.0]);
    let es = [
        edge_at(&b, [20.0, 30.0, 20.0]),
        edge_at(&b, [40.0, 15.0, 20.0]),
        edge_at(&b, [40.0, 30.0, 10.0]),
    ];
    for (sizes, open) in [([1.0, 1.0, 3.0], 2.0), ([1.0, 2.0, 3.0], 3.0)] {
        for corner in [ChamferCorner::Mitre, ChamferCorner::Facet] {
            let opts = BlendOptions {
                chamfer_corner: corner,
                ..BlendOptions::default()
            };
            let asks: Vec<BlendAsk> = es
                .iter()
                .zip(sizes)
                .map(|(e, d)| chamfer(&[*e], d))
                .collect();
            let (edge, fits) = too_large(&run(&b, &asks, &opts).unwrap_err());
            assert_eq!(edge, es[2], "{sizes:?} {corner:?}");
            assert!(
                fits < open && fits > open - 1e-3,
                "{sizes:?} {corner:?}: {fits}"
            );
            // the fit builds
            let mut at = asks.clone();
            at[2] = chamfer(&[es[2]], fits);
            run(&b, &at, &opts).unwrap();
        }
    }
}

#[test]
fn a_round_within_the_tolerance_of_a_crease_names_the_least_that_changes_the_part() {
    let doc = Document::default();
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (20.0, 0.875),
        (20.0, 10.0),
        (0.0, 10.0),
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&b, [10.0, 0.0, 2.5]);
    let err = run(&b, &[round(&[e], 1e-4)], &BlendOptions::default()).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused, "{err}");
    let InsertError::TooSmall { edge, fits } = err else {
        panic!("{err}");
    };
    assert_eq!(edge, e);
    // the least radius that moves the part past its zone at the crease's middle and spans
    // eight zones across it (the faces turn by the slope of (10, 0.875))
    let zone = doc.resolution().zone().mm();
    let turn = fmath::atan(0.875 / 10.0);
    let least = (zone / (1.0 / fmath::cos(0.5 * turn) - 1.0))
        .max(8.0 * zone / (2.0 * fmath::sin(0.5 * turn)) * (1.0 + 1e-6));
    assert!((fits - least).abs() <= 1e-9 * least, "{fits} != {least}");
    run(&b, &[round(&[e], fits)], &BlendOptions::default()).unwrap();
    run(&b, &[round(&[e], 0.5)], &BlendOptions::default()).unwrap();
}

fn moved_block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

#[test]
fn rounds_ending_apart_past_an_openings_rim_name_its_length_and_build_at_it() {
    let plate = moved_block([0.0; 3], [50.0, 50.0, 4.0]);
    let post = moved_block([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let opening = moved_block([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]);
    let b = combine(
        &combine(&plate, &post, BooleanOp::Union),
        &opening,
        BooleanOp::Subtract,
    );
    let es = [edge_at(&b, [10.0, 5.0, 4.0]), edge_at(&b, [5.0, 10.0, 4.0])];
    let err = run(&b, &[round(&es, 6.0)], &BlendOptions::default()).unwrap_err();
    let (edge, fits) = too_large(&err);
    assert!(es.contains(&edge), "{edge:?}");
    assert!((fits - 5.0).abs() <= 1e-9, "{fits}");
    let built = run(&b, &[round(&es, fits)], &BlendOptions::default()).unwrap();
    let want = 12_900.0 + 20.0 * 25.0 * (1.0 - std::f64::consts::PI / 4.0);
    let got = vol(&built);
    assert!((got - want).abs() <= 1e-9 * want, "{got} {want}");
}
