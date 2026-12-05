// Written for solidcorex. Apache-2.0.
//! `loft` and `loft_guided` (research 75 MK10), judged against closed forms: the cylinder
//! through stacked circles, translated and scaled squares with square ends of given weights
//! (the corner paths are Hermite curves, so volumes and centroids are integrals of
//! polynomials, taken exactly by Gauss-Legendre), the frustum on a straight rail, and the
//! certificate's bound above an exact lower bound of the rail's distance on every span.
//!
//! Ported from the pin's ops `tests/sweep.rs:1334, :1359, :1398` and `tests/loft_rails.rs:147`;
//! each pin number is checked here against the closed form, not against the pin.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, Entity};
use scx_make::MakeError;
use scx_make::loft::{
    Guides, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, MAX_WIRES, RailNode, Section, Wire,
    WireAt, loft, loft_guided,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::check::{Tolerance, violations};

fn at(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn level(z: f64) -> Frame {
    at(Point3::new(0.0, 0.0, z))
}

/// The square of half-side `h` about `(cx, cy)`, counter-clockwise from its lowest corner.
fn square(h: f64, cx: f64, cy: f64) -> Vec<Segment> {
    let p = [
        Point2::new(cx - h, cy - h),
        Point2::new(cx + h, cy - h),
        Point2::new(cx + h, cy + h),
        Point2::new(cx - h, cy + h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn made(sections: &[Section], how: &Loft) -> scx_make::Made<LoftFaces> {
    loft(sections, how, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

fn refused(sections: &[Section], how: &Loft) -> LoftError {
    match loft(sections, how, &mut PlainCx::new().cx(&Document::default())) {
        Err(MakeError::Loft(e)) => e,
        other => panic!("not a loft error: {other:?}"),
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

fn centroid(m: &Mass) -> Point3 {
    m.about + m.first / m.volume
}

fn square_end(weight: f64) -> LoftEnd {
    LoftEnd::Square { weight }
}

/// The 5-point Gauss-Legendre rule on `[0, 1]`: exact for polynomials of degree 9.
fn gauss(f: impl Fn(f64) -> f64) -> f64 {
    let x = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    x.iter()
        .zip(w)
        .map(|(&x, w)| w * f(f64::midpoint(x, 1.0)))
        .sum::<f64>()
        / 2.0
}

/// A coordinate of a corner's path on `s` in `[0, 1]` and its derivative: from `a` to `b`
/// with the end derivatives held where given (a cubic Hermite with both, the quadratic
/// with one, the line with none), as the skin through two sections makes it.
fn path(a: f64, b: f64, d: [Option<f64>; 2], s: f64) -> (f64, f64) {
    match d {
        [Some(d0), Some(d1)] => {
            let h00 = 2.0 * s * s * s - 3.0 * s * s + 1.0;
            let h10 = s * s * s - 2.0 * s * s + s;
            let h01 = -2.0 * s * s * s + 3.0 * s * s;
            let h11 = s * s * s - s * s;
            let g00 = 6.0 * s * s - 6.0 * s;
            let g10 = 3.0 * s * s - 4.0 * s + 1.0;
            let g01 = -6.0 * s * s + 6.0 * s;
            let g11 = 3.0 * s * s - 2.0 * s;
            (
                a * h00 + d0 * h10 + b * h01 + d1 * h11,
                a * g00 + d0 * g10 + b * g01 + d1 * g11,
            )
        }
        [Some(d0), None] => {
            let c = b - a - d0;
            (a + d0 * s + c * s * s, d0 + 2.0 * c * s)
        }
        [None, Some(d1)] => {
            let c = a - b + d1;
            let t = s - 1.0;
            (b + d1 * t + c * t * t, d1 + 2.0 * c * t)
        }
        [None, None] => (a + (b - a) * s, b - a),
    }
}

fn weights(ends: [LoftEnd; 2]) -> [Option<f64>; 2] {
    ends.map(|e| match e {
        LoftEnd::Square { weight } => Some(weight),
        LoftEnd::Free | LoftEnd::Leave(_) => None,
    })
}

// ops `tests/sweep.rs:1359`: three circles of radius 5 at z = 0, 5, 12 loft to the cylinder,
// whichever ends are square: every section is the first moved along z, so every control
// column is the same curve moved, and the skin is the cylinder over z in [0, 12].
#[test]
fn stacked_circles_loft_to_the_cylinder() {
    let sections: Vec<Section> = [0.0, 5.0, 12.0]
        .iter()
        .map(|&z| Section::new(level(z), circle(5.0)))
        .collect();
    for ends in [
        [square_end(1.0), LoftEnd::Free],
        [square_end(1.0), square_end(1.0)],
        [LoftEnd::Free, LoftEnd::Free],
    ] {
        let m = made(&sections, &Loft::new().with_ends(ends[0], ends[1]));
        assert_valid(&m.body);
        // One wall: the circle's section is one edge, its arcs spans of one curve.
        assert_eq!(m.faces.walls.len(), 1, "{ends:?}");
        assert_eq!(m.body.faces().len(), 3, "{ends:?}");
        let mass = measure(&m.body);
        assert_near(mass.volume, 25.0 * PI * 12.0, 1e-9, "cylinder volume");
        assert!(mass.error.volume <= 1e-9 * mass.volume);
        assert_near(
            mass.area,
            2.0 * PI * 5.0 * 12.0 + 2.0 * 25.0 * PI,
            1e-9,
            "area",
        );
        assert!(m.faces.certificate.through <= 1e-9);
        assert_eq!(m.faces.certificate.wires, 3);
    }
}

/// The volume and centroid of the loft of the square of side 10 at `z = 0` to the same
/// square moved by `(dx, 0, dz)`, with `ends`: the cross-section at `s` is the square moved by
/// the corner path `(x(s), z(s))`, so `V = 100 (z(1) - z(0))` and
/// `V x̄ = int 100 (5 + x) z' ds`.
fn shifted_closed_form(dx: f64, dz: f64, ends: [LoftEnd; 2]) -> (f64, Point3) {
    // A square end's derivative is `weight |Q - P|` per unit `s`, along z.
    let c = (dx * dx + dz * dz).sqrt();
    let w = weights(ends);
    let dz_end = w.map(|w| w.map(|w| w * c));
    let dx_end = w.map(|w| w.map(|_| 0.0));
    let x = |s| path(0.0, dx, dx_end, s);
    let z = |s| path(0.0, dz, dz_end, s);
    let v = gauss(|s| 100.0 * z(s).1);
    let mx = gauss(|s| 100.0 * (5.0 + x(s).0) * z(s).1);
    let mz = gauss(|s| 100.0 * z(s).0 * z(s).1);
    (v, Point3::new(mx / v, 5.0, mz / v))
}

// ops `tests/sweep.rs:1334`: the square of side 10 at z = 0 and the same square moved 6 in
// x at z = 8, square ends of weights 1.2 and 0.6: volume 800, centroid (7.55, 5, 4), six
// faces; a square start of 0.8 and a free end put the centroid at x = 7, the reverse at 9.
#[test]
fn shifted_squares_have_their_closed_form_centroids() {
    let sections = [
        Section::new(level(0.0), square(5.0, 5.0, 5.0)),
        Section::new(level(8.0), square(5.0, 11.0, 5.0)),
    ];
    let cases = [
        ([square_end(1.2), square_end(0.6)], 7.55),
        ([square_end(0.8), LoftEnd::Free], 7.0),
        ([LoftEnd::Free, square_end(0.8)], 9.0),
    ];
    for (ends, pin_x) in cases {
        let m = made(&sections, &Loft::new().with_ends(ends[0], ends[1]));
        assert_valid(&m.body);
        assert_eq!(m.body.faces().len(), 6);
        assert_eq!(m.faces.walls.len(), 4);
        let (v, c) = shifted_closed_form(6.0, 8.0, ends);
        // The pin's numbers are the closed form's.
        assert_near(v, 800.0, 1e-12, "closed-form volume");
        assert_near(c.x, pin_x, 1e-12, "closed-form centroid x");
        let mass = measure(&m.body);
        let got = centroid(&mass);
        assert_near(mass.volume, v, 1e-9, "volume");
        for (g, w, what) in [(got.x, c.x, "x"), (got.y, c.y, "y"), (got.z, c.z, "z")] {
            assert!(
                (g - w).abs() <= 1e-7,
                "{ends:?} centroid {what}: {g} vs {w}"
            );
        }
        assert!((c.z - 4.0).abs() <= 1e-12);
    }
}

/// The volume of the loft of the square of half-side 5 at `z = 0` to that of half-side 10
/// at `z = 12`, with `ends`: the cross-section at `s` is the square of half-side `h(s)` at
/// `z(s)`, so `V = int 4 h^2 z' ds`.
fn scaled_volume(ends: [LoftEnd; 2]) -> f64 {
    let c = 194.0_f64.sqrt();
    let w = weights(ends);
    let h = |s| path(5.0, 10.0, w.map(|w| w.map(|_| 0.0)), s);
    let z = |s| path(0.0, 12.0, w.map(|w| w.map(|w| w * c)), s);
    gauss(|s| 4.0 * h(s).0 * h(s).0 * z(s).1)
}

// ops `tests/sweep.rs:1398`: centred squares of half-sides 5 at z = 0 and 10 at z = 12 with
// square ends of weights (1, 1), (0.4, 1), (1.8, 1), (1, 0.4), (1, 1.8): each volume is its
// closed form to 1e-8, and the volume moves the same way as the closed form's in each
// weight.
#[test]
fn centred_squares_follow_their_end_weights() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(12.0), square(10.0, 0.0, 0.0)),
    ];
    let pairs = [(1.0, 1.0), (0.4, 1.0), (1.8, 1.0), (1.0, 0.4), (1.0, 1.8)];
    let mut got = Vec::new();
    for (a, b) in pairs {
        let ends = [square_end(a), square_end(b)];
        let m = made(&sections, &Loft::new().with_ends(ends[0], ends[1]));
        assert_valid(&m.body);
        let want = scaled_volume(ends);
        let v = measure(&m.body).volume;
        assert_near(v, want, 1e-8, &format!("volume at ({a}, {b})"));
        got.push((v, want));
    }
    // The start weight: (0.4, 1), (1, 1), (1.8, 1); the end weight: (1, 0.4), (1, 1), (1, 1.8).
    for [lo, mid, hi] in [[1, 0, 2], [3, 0, 4]] {
        let sign = (got[hi].1 - got[mid].1).signum();
        assert_ne!(sign, 0.0);
        assert_eq!((got[mid].1 - got[lo].1).signum(), sign);
        assert_eq!((got[hi].0 - got[mid].0).signum(), sign);
        assert_eq!((got[mid].0 - got[lo].0).signum(), sign);
    }
}

// The loft does not depend on where it is: the shifted squares of :1334 turned and moved
// far from the origin keep their volume.
#[test]
fn a_loft_moved_keeps_its_volume() {
    let z = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap();
    let x = Vec3::new(-3.0, 0.5, 1.0);
    let o = Point3::new(1250.0, -2125.0, 600.0);
    let f = |h: f64| Frame::new(o + *z * h, *z, x).unwrap();
    let sections = [
        Section::new(f(0.0), square(5.0, 5.0, 5.0)),
        Section::new(f(8.0), square(5.0, 11.0, 5.0)),
    ];
    let ends = [square_end(1.2), square_end(0.6)];
    let m = made(&sections, &Loft::new().with_ends(ends[0], ends[1]));
    assert_valid(&m.body);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(o);
    let mass = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_near(mass.volume, 800.0, 1e-9, "volume");
}

// A square to a circle, and a triangle to a square (a lone vertex cuts the other section):
// valid closed solids, every wall between one segment of each, and the square-to-circle
// volume between the circle's prism and the square's.
#[test]
fn unlike_sections_loft_to_valid_solids() {
    let m = made(
        &[
            Section::new(level(0.0), square(5.0, 0.0, 0.0)),
            Section::new(level(10.0), circle(5.0)),
        ],
        &Loft::new(),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    let v = measure(&m.body).volume;
    assert!(25.0 * PI * 10.0 < v && v < 100.0 * 10.0, "{v}");

    let tri = vec![
        Segment::line(Point2::new(-6.0, -4.0), Point2::new(6.0, -4.0)),
        Segment::line(Point2::new(6.0, -4.0), Point2::new(0.0, 7.0)),
        Segment::line(Point2::new(0.0, 7.0), Point2::new(-6.0, -4.0)),
    ];
    let m = made(
        &[
            Section::new(level(0.0), tri),
            Section::new(level(9.0), square(5.0, 0.0, 0.0)),
        ],
        &Loft::new().with_ends(square_end(1.0), LoftEnd::Free),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    assert_eq!(m.body.faces().len(), 6);
    assert!(measure(&m.body).volume > 0.0);
}

// A loft wound the other way, or with its second plane facing back, is the same solid.
#[test]
fn winding_and_facing_do_not_matter() {
    let reversed: Vec<Segment> = square(5.0, 0.0, 0.0)
        .iter()
        .rev()
        .map(|s| Segment::line(s.end(), s.start()))
        .collect();
    let back = Frame::new(
        Point3::new(0.0, 0.0, 12.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ends = [square_end(1.0), square_end(1.0)];
    let m = made(
        &[
            Section::new(level(0.0), reversed),
            Section::new(back, square(10.0, 0.0, 0.0)),
        ],
        &Loft::new().with_ends(ends[0], ends[1]),
    );
    assert_valid(&m.body);
    assert_near(measure(&m.body).volume, scaled_volume(ends), 1e-8, "volume");
}

#[test]
fn bad_input_is_refused_with_its_cause() {
    let one = [Section::new(level(0.0), square(5.0, 0.0, 0.0))];
    assert!(matches!(
        refused(&one, &Loft::new()),
        LoftError::Refused(LoftRefusal::TooFewSections { count: 1 })
    ));
    let mut open = square(5.0, 0.0, 0.0);
    open.pop();
    let e = refused(
        &[
            Section::new(level(0.0), open),
            Section::new(level(5.0), square(5.0, 0.0, 0.0)),
        ],
        &Loft::new(),
    );
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::Open { section: 0, .. })),
        "{e:?}"
    );
    let flat = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(0.0), square(5.0, 20.0, 0.0)),
    ];
    assert!(matches!(
        refused(&flat, &Loft::new()),
        LoftError::Refused(LoftRefusal::StepInPlane)
    ));
    let two = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = refused(&two, &Loft::new().with_ends(square_end(w), LoftEnd::Free));
        assert!(
            matches!(e, LoftError::Refused(LoftRefusal::Weight { .. })),
            "{e:?}"
        );
        assert_eq!(e.name(), "loft_end_weight");
    }
}

/// Rails through the first corners of the sections, the stations the skin's own rows (no
/// map: the skin is what it is between the sections).
struct Corners {
    rails: Vec<NurbsCurve<3>>,
}

impl Guides for Corners {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.rails
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let t = match wire.at {
            WireAt::Section(k) => k as f64,
            WireAt::Station { span, f } => span as f64 + f,
        };
        Ok(vec![RailNode { t, u: 0.0 }])
    }

    fn station(
        &self,
        _span: usize,
        _f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

fn rail(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points, None).unwrap()
}

fn similar() -> [Section; 2] {
    [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(10.0), square(10.0, 0.0, 0.0)),
    ]
}

fn guided(rails: Vec<NurbsCurve<3>>, tol: f64) -> scx_make::Made<LoftFaces> {
    loft_guided(
        &similar(),
        &Loft::new(),
        &Corners { rails },
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

// `tests/loft_rails.rs:147`: similar sections (the second the first scaled 2 and lifted 10)
// on the straight rail through their first corners give the frustum: the bound on the one
// span is at most 1e-6, no station is added, and the rail is on the skin to 1e-9.
#[test]
fn similar_sections_on_a_straight_rail_are_the_frustum() {
    let line = rail(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    // Held to the resolution (the finest a guided loft takes); the bound is far below it.
    let res = Document::default().resolution().zone().mm();
    let m = guided(vec![line.clone()], res);
    assert_valid(&m.body);
    let cert = &m.faces.certificate;
    assert_eq!(cert.wires, 2);
    assert_eq!(cert.spans.len(), 1);
    assert!(cert.raised.is_empty());
    let SpanBound::Bounded(b) = cert.spans[0].bound else {
        panic!("unbounded");
    };
    assert!(b.mm() <= 1e-6, "{b:?}");
    // The frustum: the walls through the corners' lines, the volume h (A1 + A2 + sqrt(A1 A2)) / 3.
    let v = measure(&m.body).volume;
    assert_near(
        v,
        10.0 * (100.0 + 400.0 + 200.0) / 3.0,
        1e-9,
        "frustum volume",
    );
    let wall = m.body.face(m.faces.walls[0]).unwrap();
    let Surface::Nurbs(s) = wall.surface() else {
        panic!("not a NURBS wall");
    };
    for i in 0..=20 {
        let t = f64::from(i) / 20.0;
        let r = line.point(t, Approach::Above).unwrap();
        let p = s.point([0.0, t], [Approach::Above; 2]).unwrap();
        let d = (0..3)
            .map(|k| (r[k] - p[k]) * (r[k] - p[k]))
            .sum::<f64>()
            .sqrt();
        assert!(d <= 1e-9, "rail off the skin by {d} at {t}");
    }
}

/// The outward distance of `p` from the frustum of [`similar`]: the largest signed distance
/// to its four wall planes. A lower bound of its distance to the frustum's boundary when it
/// is outside.
fn outside(p: [f64; 3]) -> f64 {
    // The wall through x = -5 at z = 0 and x = -10 at z = 10 has the outward normal
    // (-2, 0, -1) / sqrt(5) and passes through (-5, 0, 0); the others by symmetry.
    let k = 5.0_f64.sqrt();
    [(-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)]
        .iter()
        .map(|&(a, b)| (2.0 * (a * p[0] + b * p[1]) - p[2] - 10.0) / k)
        .fold(f64::NEG_INFINITY, f64::max)
}

// The certificate's bound is above an exact sample on every span: a rail bowed out from the
// frustum's corner line, with stations that are the skin's own rows, is never met; on every
// span of the last round each bound is at least the rail's distance from the frustum at
// every sampled parameter (a convex body's distance is at least that to each face's plane),
// the loop stops at the wire cap, and the walls the rail runs by are raised to the bound.
#[test]
fn the_bound_is_above_the_rails_distance_on_every_span() {
    let bowed = rail(vec![
        [-5.0, -5.0, 0.0],
        [-9.0, -9.0, 4.0],
        [-10.0, -10.0, 10.0],
    ]);
    let tol = 1e-3;
    let m = guided(vec![bowed.clone()], tol);
    assert_valid(&m.body);
    let cert = &m.faces.certificate;
    assert_eq!(cert.wires, MAX_WIRES);
    assert_eq!(cert.spans.len(), MAX_WIRES - 1);
    let mut worst = 0.0_f64;
    for s in &cert.spans {
        let SpanBound::Bounded(b) = s.bound else {
            panic!("unbounded span {:?}", s.wires);
        };
        let (t0, t1) = (s.nodes[0].t, s.nodes[1].t);
        for i in 0..=8 {
            let t = t0 + (t1 - t0) * f64::from(i) / 8.0;
            let d = outside(bowed.point(t, Approach::Above).unwrap());
            assert!(
                b.mm() >= d,
                "span {:?}: bound {} below {d}",
                s.wires,
                b.mm()
            );
            worst = worst.max(d);
        }
    }
    assert!(worst > tol, "the bowed rail is off the frustum");
    // The rail runs along u = 0, the seam: the first wall and the last are raised.
    let raised: Vec<_> = cert.raised.iter().map(|r| r.entity).collect();
    assert_eq!(
        raised,
        vec![
            Entity::Face(m.faces.walls[0]),
            Entity::Face(m.faces.walls[3])
        ]
    );
    for r in &cert.raised {
        assert!(r.after.length().mm() > r.before.length().mm());
        assert!(r.after.length().mm() >= worst * (1.0 - 1e-12));
    }
}

#[test]
fn a_guided_tolerance_below_the_resolution_is_refused() {
    let line = rail(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let res = Document::default().resolution().zone().mm();
    let e = loft_guided(
        &similar(),
        &Loft::new(),
        &Corners { rails: vec![line] },
        Accuracy::new(Length::from_mm(res / 2.0)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(
            e,
            Err(MakeError::Loft(LoftError::Refused(
                LoftRefusal::Tolerance { .. }
            )))
        ),
        "{e:?}"
    );
}

/// Circles of radii 5 at z = 0 and 2 at z = 10, free ends: the frustum, of volume
/// `π h (R² + R r + r²) / 3` and area `π (R + r) √(h² + (R - r)²) + π (R² + r²)`.
#[test]
fn two_circles_loft_to_the_frustum() {
    let (big, small, h) = (5.0, 2.0, 10.0);
    let m = made(
        &[
            Section::new(level(0.0), circle(big)),
            Section::new(level(h), circle(small)),
        ],
        &Loft::new(),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 1);
    assert_eq!(m.body.faces().len(), 3);
    let mass = measure(&m.body);
    let volume = PI * h * (big * big + big * small + small * small) / 3.0;
    assert_near(mass.volume, volume, 1e-9, "frustum volume");
    let slant = (h * h + (big - small) * (big - small)).sqrt();
    let area = PI * (big + small) * slant + PI * (big * big + small * small);
    assert_near(mass.area, area, 1e-9, "frustum area");
}

/// Two 40 x 20 rectangles 30 apart, each with a fifth vertex on a side the other does not
/// split (the first on its bottom side, the second on its top): the prism, of volume
/// 40 x 20 x 30, with every vertex of the first section joined straight up.
#[test]
fn a_point_only_one_section_has_splits_the_other_straight_across() {
    let pts = |extra: Point2, after: usize| {
        let mut q = vec![
            Point2::new(0.0, 0.0),
            Point2::new(40.0, 0.0),
            Point2::new(40.0, 20.0),
            Point2::new(0.0, 20.0),
        ];
        q.insert(after + 1, extra);
        (0..5)
            .map(|i| Segment::line(q[i], q[(i + 1) % 5]))
            .collect::<Vec<_>>()
    };
    let m = made(
        &[
            Section::new(level(0.0), pts(Point2::new(15.0, 0.0), 0)),
            Section::new(level(30.0), pts(Point2::new(25.0, 20.0), 2)),
        ],
        &Loft::new(),
    );
    assert_valid(&m.body);
    let mass = measure(&m.body);
    assert_near(mass.volume, 40.0 * 20.0 * 30.0, 1e-9, "prism volume");
    assert_near(
        mass.area,
        2.0 * 40.0 * 20.0 + 2.0 * (40.0 + 20.0) * 30.0,
        1e-9,
        "prism area",
    );
}

/// Pin #23853 (`a_loft_whose_net_turns_back_across_uneven_sections_is_valid`): flanged
/// sections on the planes `x = X`, `2 W` wide and 4.8 high, a line along the bottom and up the
/// right, the parabola through `(0, 2.9)` over the top (the pin's quadratic Bézier of control
/// points `(W, 2.4), (0, 3.4), (-W, 2.4)`, here raised to a cubic, PF19-a3) and a line down the
/// left. The chord-length parameters follow the jump in width, so the net's control lines
/// along x turn back inside a face; SMLib's check refused that and the pin refines the net
/// across the sections. The net is not checked for turning back: the body is valid, and its
/// volume lies between the smallest and largest section's area (`9.6 W + 2 W / 3`, the
/// parabola's segment two thirds of its box) times the length.
#[test]
fn a_loft_whose_net_turns_back_across_uneven_sections_is_valid() {
    const X: [f64; 4] = [0.0, 6.182971801232, 9.715335, 12.617678882943];
    const W: [f64; 4] = [12.354, 16.0, 25.4, 25.4];
    let section = |x: f64, w: f64| {
        let frame = Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let p = Point2::new;
        let (a, b) = (p(w, 2.4), p(-w, 2.4));
        let segments = vec![
            Segment::line(p(-w, -2.4), p(w, -2.4)),
            Segment::line(p(w, -2.4), a),
            Segment::cubic(
                a,
                p(w / 3.0, 2.4 + 2.0 / 3.0),
                p(-w / 3.0, 2.4 + 2.0 / 3.0),
                b,
            ),
            Segment::line(b, p(-w, -2.4)),
        ];
        Section::new(frame, segments)
    };
    let sections: Vec<Section> = X.iter().zip(W).map(|(&x, w)| section(x, w)).collect();
    let m = made(&sections, &Loft::new());
    assert_valid(&m.body);
    let area = |w: f64| 9.6 * w + 2.0 * w / 3.0;
    let v = measure(&m.body).volume;
    let len = X[3];
    assert!(area(W[0]) * len < v && v < area(W[3]) * len, "{v}");
}

/// A box of half-width 2 and depth 1 under the parabola `y = 1 - x² / 4` (the cubic raised
/// from the quadratic Bézier `(2, 0), (0, 2), (-2, 0)`), scaled by `k` about the origin:
/// area `(4 + 8 / 3) k²`.
fn arched(k: f64) -> Vec<Segment> {
    let p = |x: f64, y: f64| Point2::new(k * x, k * y);
    vec![
        Segment::line(p(-2.0, -1.0), p(2.0, -1.0)),
        Segment::line(p(2.0, -1.0), p(2.0, 0.0)),
        Segment::cubic(
            p(2.0, 0.0),
            p(2.0 / 3.0, 4.0 / 3.0),
            p(-2.0 / 3.0, 4.0 / 3.0),
            p(-2.0, 0.0),
        ),
        Segment::line(p(-2.0, 0.0), p(-2.0, -1.0)),
    ]
}

const ARCHED: f64 = 4.0 + 8.0 / 3.0;

/// PF19-a3: sections with a cubic are lofted. Two equal arched sections 5 apart make the
/// prism of volume `area × 5`; the section scaled by 2 at the top makes the frustum of
/// `7 h A / 3` (the area grows as `(1 + t)²` up the height). With the top's arch cut into two
/// cubics at its middle (de Casteljau), the base's arch is cut where the top's is, by its
/// share of the length, so the volume is the same.
#[test]
fn sections_with_a_cubic_loft_to_their_closed_form_volumes() {
    let prism = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(5.0), arched(1.0)),
        ],
        &Loft::new(),
    );
    assert_valid(&prism.body);
    assert_near(measure(&prism.body).volume, 5.0 * ARCHED, 1e-9, "prism");

    let frustum = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), arched(2.0)),
        ],
        &Loft::new(),
    );
    assert_valid(&frustum.body);
    let want = 7.0 * 3.0 * ARCHED / 3.0;
    assert_near(measure(&frustum.body).volume, want, 1e-9, "frustum");

    // The top's arch in two halves: (4, 0), (4/3, 8/3), (-4/3, 8/3), (-4, 0) cut at 1/2.
    let p = Point2::new;
    let mut top = arched(2.0);
    top.splice(
        2..3,
        [
            Segment::cubic(
                p(4.0, 0.0),
                p(8.0 / 3.0, 4.0 / 3.0),
                p(4.0 / 3.0, 2.0),
                p(0.0, 2.0),
            ),
            Segment::cubic(
                p(0.0, 2.0),
                p(-4.0 / 3.0, 2.0),
                p(-8.0 / 3.0, 4.0 / 3.0),
                p(-4.0, 0.0),
            ),
        ],
    );
    let cut = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), top),
        ],
        &Loft::new(),
    );
    assert_valid(&cut.body);
    assert_near(measure(&cut.body).volume, want, 1e-9, "cut frustum");
}

/// The ellipse of half axes `3 k` and `2 k` about the origin, its major axis turned by 0.3,
/// as two elliptical halves: area `6π k²`.
fn ellipse(k: f64) -> Vec<Segment> {
    let (s, c) = scx_num::fmath::sin_cos(0.3);
    let major = scx_num::vector2d::Vec2::new(3.0 * k * c, 3.0 * k * s);
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (o + major, o - major);
    vec![
        Segment::ellipse(o, major, 2.0 / 3.0, [a, b], Sense::Forward),
        Segment::ellipse(o, major, 2.0 / 3.0, [b, a], Sense::Forward),
    ]
}

/// PF19-a3: elliptical sections are lofted. The ellipse to itself scaled by 2, 4 above: the
/// elliptic frustum of `7 h A / 3`.
#[test]
fn elliptical_sections_loft_to_their_closed_form_volumes() {
    let frustum = made(
        &[
            Section::new(level(0.0), ellipse(1.0)),
            Section::new(level(4.0), ellipse(2.0)),
        ],
        &Loft::new(),
    );
    assert_valid(&frustum.body);
    assert_near(
        measure(&frustum.body).volume,
        7.0 * 4.0 * 6.0 * PI / 3.0,
        1e-9,
        "elliptic frustum",
    );
}

/// A hull loft takes lines and circular arcs only: a section with a cubic or an elliptical
/// arc is refused by name, naming the segment.
#[test]
fn a_hull_loft_refuses_a_free_form_segment() {
    let e = scx_make::loft::loft_hull(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), arched(1.0)),
        ],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::FreeForm {
            section: 0,
            segment: 2
        }))
    );
    assert_eq!(e.name(), "loft_hull_free_form");
}

// A plane through a loft's NURBS wall cuts it along its section (the pin's
// `create_planar_section_curves`, which takes NURBS faces too). A ruled loft of two circles
// is the stack of circles between them, so each cut is a circle: centre x 0.1 z, radius
// 5 - 0.2 z.
#[test]
fn a_plane_through_a_lofts_nurbs_wall_cuts_its_circle() {
    let shifted = vec![Segment::circle(Point2::new(1.0, 0.0), 3.0, Sense::Forward)];
    let m = made(
        &[
            Section::new(level(0.0), circle(5.0)),
            Section::new(level(10.0), shifted),
        ],
        &Loft::new(),
    );
    assert!(matches!(
        m.body.faces().next().unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    for z in [2.5, 5.0, 7.5] {
        let plane = Surface::Plane(scx_surface::Plane::new(level(z)));
        let cut = scx_boolean::section(&m.body, &plane, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_valid(&cut.body);
        assert_eq!(cut.body.faces().len(), 1);
        let (c, r) = (0.1 * z, 5.0 - 0.2 * z);
        for e in cut.body.edges() {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge");
            };
            for k in 0..=16 {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 16.0);
                let off = ((q.x - c) * (q.x - c) + q.y * q.y).sqrt() - r;
                assert!(off.abs() <= zone && (q.z - z).abs() <= zone, "{z}: {q:?}");
            }
        }
    }
}
