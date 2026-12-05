// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09: `solidcore-ops/tests/sweep.rs`, the
// `a_loft_sheet_*` tests.
// Changes: ported to scx's calls; areas, the refusals' names, open sections that need matching
// and the cases past the pin's are new.
//! Lofted sheets (`PF123`): the columns, seams and traces the pin's tests hold, and the areas.
//! Flat and developable sheets are held to closed forms, the others to the area of the exact
//! parametrisation, integrated here.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    Loft, LoftError, LoftRefusal, LoftSheet, MAX_SECTION_CURVES, Section, SectionCurve, loft,
    loft_open, loft_sheet,
};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

type P = [f64; 3];

fn p(a: P) -> Point3 {
    Point3::from_array(a)
}

fn line(a: P, b: P) -> PatchSide {
    let c = Line::new(p(a), p(b) - p(a)).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

/// The line through the points, one curve from each to the next.
fn open(at: &[P]) -> Vec<PatchSide> {
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn ring(at: &[P]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The square of side `s` from `(x, y)` at `z`.
fn square(x: f64, y: f64, s: f64, z: f64) -> Vec<PatchSide> {
    ring(&[[x, y, z], [x + s, y, z], [x + s, y + s, z], [x, y + s, z]])
}

/// Two lines over x from 0 to 5 to 10.
fn two(y: P, z: f64) -> Vec<PatchSide> {
    open(&[[0.0, y[0], z], [5.0, y[1], z], [10.0, y[2], z]])
}

/// The arc about the z axis at `z`.
fn arc(r: f64, z: f64, a: f64, b: f64) -> PatchSide {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = Circle::new(frame.unwrap(), Length::from_mm(r), Sense::Forward).unwrap();
    PatchSide::new(Curve::Circle(c), Extent1d::new(a, b).unwrap())
}

fn spline(degree: usize, knots: &[f64], at: &[P]) -> PatchSide {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let c = NurbsCurve::new(knots, at.to_vec(), None).unwrap();
    let on = Extent1d::new(c.knots()[0], c.knots()[c.knots().len() - 1]).unwrap();
    PatchSide::new(Curve::Nurbs(c.into()), on)
}

/// The contract without the search for faces that cross. On neighbouring walls of a ring that
/// are bent or twisted that search takes over a minute or is left undecided (docs/13, "The full check of
/// twisted walls"): an ordinary solid loft's walls are as slow.
const BENT: Scope = Scope::Import;

#[track_caller]
fn made(sections: &[Vec<PatchSide>], degree: usize, scope: Scope) -> Made<LoftSheet> {
    let m = loft_sheet(
        sections,
        degree,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body, scope);
    m
}

#[track_caller]
fn clean(b: &Brep, scope: Scope) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), scope).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
}

fn refusal(r: Result<Made<LoftSheet>, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

fn refused(sections: &[Vec<PatchSide>], degree: usize) -> LoftRefusal {
    refusal(loft_sheet(
        sections,
        degree,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    ))
}

/// Faces, edges that bound something and vertices, and the free edges.
fn counts(b: &Brep) -> ([usize; 3], usize) {
    let edges = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    let free = edges.clone().filter(|e| e.uses().len() == 1).count();
    ([b.faces().len(), edges.count(), b.vertices().len()], free)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want, "{got} vs {want}");
}

/// Each face's sources as the pin numbers them: curve `k` of section `s` is `s n + k`.
fn traced(m: &Made<LoftSheet>, n: usize) -> Vec<Vec<usize>> {
    let faces = m.faces.faces.iter();
    faces
        .map(|f| f.sources.iter().map(|s| s.section * n + s.curve).collect())
        .collect()
}

fn planes(b: &Brep) -> usize {
    let faces = b.faces();
    faces
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// The sheet through `sections`, its counts and its area; a solid's caps are not in it.
#[track_caller]
fn held(
    sections: &[Vec<PatchSide>],
    degree: usize,
    want: ([usize; 3], usize),
    flat: usize,
    a: f64,
) -> Made<LoftSheet> {
    held_in(Scope::Full, sections, degree, want, flat, a)
}

#[track_caller]
fn held_in(
    scope: Scope,
    sections: &[Vec<PatchSide>],
    degree: usize,
    want: ([usize; 3], usize),
    flat: usize,
    a: f64,
) -> Made<LoftSheet> {
    let m = made(sections, degree, scope);
    assert_eq!(counts(&m.body), want);
    assert_eq!(planes(&m.body), flat);
    near(area_of(&m.body), a, 1e-9);
    m
}

/// Three sections of two lines each, kinked between them and bent across.
fn columns() -> [Vec<PatchSide>; 3] {
    [
        two([0.0, 0.0, 0.0], 0.0),
        two([1.0, 6.0, 3.0], 5.0),
        two([0.0, 2.0, 0.0], 10.0),
    ]
}

/// The pin's `a_loft_sheet_s_columns_share_their_seams`.
#[test]
fn a_sheet_s_columns_share_their_seams() {
    let m = held(&columns(), 2, ([2, 7, 6], 6), 0, 144.9825342005579);
    assert_eq!(traced(&m, 2), [[0, 2, 4], [1, 3, 5]]);
    for (k, f) in m.faces.faces.iter().enumerate() {
        let face = m.body.face(f.face).unwrap();
        let (low, high) = face.loops().flat_map(scx_brep::Loop::uses).fold(
            (f64::INFINITY, f64::NEG_INFINITY),
            |(low, high), u| {
                let x = u.start().point().x;
                (low.min(x), high.max(x))
            },
        );
        let from = 5.0 * k as f64;
        assert!((low - from).abs() < 1e-9 && (high - from - 5.0).abs() < 1e-9);
    }
    // Degree 3 is degree 2 through three sections, and degree 1 creases at the middle one.
    held(&columns(), 3, ([2, 7, 6], 6), 0, 144.9825342005579);
    let m = held(&columns(), 1, ([4, 12, 9], 8), 0, 135.54146527144073);
    assert_eq!(traced(&m, 2), [[0, 2, 4], [0, 2, 4], [1, 3, 5], [1, 3, 5]]);
}

/// The pin's `a_loft_sheet_face_across_columns_is_traced_to_each`, and the same over curves
/// whose lengths differ.
#[test]
fn a_face_across_columns_is_traced_to_each() {
    let uneven = |z: f64| open(&[[0.0, 0.0, z], [3.0, 0.0, z], [10.0, 0.0, z]]);
    for sections in [
        [two([0.0; 3], 0.0), two([0.0; 3], 5.0)],
        [uneven(0.0), uneven(5.0)],
        [uneven(0.0), two([0.0; 3], 5.0)],
    ] {
        let m = held(&sections, 1, ([1, 4, 4], 4), 1, 50.0);
        assert_eq!(traced(&m, 2), [[0, 1, 2, 3]]);
    }
}

fn waisted() -> [Vec<PatchSide>; 3] {
    [
        square(0.0, 0.0, 10.0, 0.0),
        square(1.0, 1.0, 8.0, 5.0),
        square(0.0, 0.0, 10.0, 10.0),
    ]
}

/// The pin's `a_loft_sheet_through_closed_sections_is_a_band`. At degree 1 the walls are eight
/// trapezia.
#[test]
fn a_sheet_through_closed_sections_is_a_band() {
    let m = held_in(BENT, &waisted(), 2, ([4, 12, 8], 8), 0, 356.25160234013526);
    assert_eq!(
        traced(&m, 4),
        [[0, 4, 8], [1, 5, 9], [2, 6, 10], [3, 7, 11]]
    );
    let walls = 8.0 * 9.0 * 26f64.sqrt();
    held(&waisted(), 1, ([8, 20, 12], 8), 8, walls);
}

/// The pin's `a_loft_sheet_to_a_turned_square_is_a_band`: each face has one side of each
/// section, every side once.
#[test]
fn a_sheet_to_a_turned_square_is_a_band() {
    let diamond = ring(&[
        [5.0, 0.0, 5.0],
        [10.0, 5.0, 5.0],
        [5.0, 10.0, 5.0],
        [0.0, 5.0, 5.0],
    ]);
    let sections = [square(0.0, 0.0, 10.0, 0.0), diamond];
    let m = held_in(BENT, &sections, 1, ([4, 12, 8], 8), 0, 180.1424437593631);
    assert_eq!(traced(&m, 4), [[0, 4], [1, 5], [2, 6], [3, 7]]);
}

/// The pin's `a_loft_sheet_refuses_bad_sections`, and every other refusal.
#[test]
fn bad_sections_are_refused() {
    let [a, b, c] = columns();
    let one = vec![line([0.0, 0.0, 5.0], [10.0, 0.0, 5.0])];
    let dot = |q: P| spline(1, &[0.0, 0.0, 1.0, 1.0], &[q, q]);
    assert_eq!(
        refused(std::slice::from_ref(&a), 1),
        LoftRefusal::TooFewSections { count: 1 }
    );
    assert_eq!(
        refused(&[a.clone(), one.clone()], 1),
        LoftRefusal::Count {
            section: 1,
            count: 1
        }
    );
    assert_eq!(
        refused(&[vec![], vec![]], 1),
        LoftRefusal::Count {
            section: 0,
            count: 0
        }
    );
    for degree in [0, 4] {
        assert_eq!(
            refused(&[a.clone(), b.clone()], degree),
            LoftRefusal::Degree { degree }
        );
    }
    let many = vec![one[0].clone(); MAX_SECTION_CURVES / 2 + 1];
    assert_eq!(
        refused(&[many.clone(), many], 1),
        LoftRefusal::TooManyCurves {
            count: MAX_SECTION_CURVES + 2
        }
    );
    let gap = vec![
        line([0.0, 0.0, 5.0], [5.0, 0.0, 5.0]),
        line([6.0, 0.0, 5.0], [10.0, 0.0, 5.0]),
    ];
    assert_eq!(
        refused(&[a.clone(), gap], 1),
        LoftRefusal::Gap {
            section: 1,
            curve: 0
        }
    );
    let short = vec![b[0].clone(), dot([5.0, 6.0, 5.0])];
    assert_eq!(
        refused(&[a.clone(), short], 1),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 1
        }
    );
    assert_eq!(
        refused(&[a.clone(), a.clone()], 1),
        LoftRefusal::SectionsTogether { section: 1 }
    );
    let circle = vec![arc(5.0, 0.0, 0.0, TAU)];
    assert_eq!(
        refused(&[circle.clone(), one.clone()], 1),
        LoftRefusal::Mixed { section: 1 }
    );
    // A closed parabola arc whose weight doubles round it, and one whose weights are equal.
    let drop = |w: [f64; 4], z: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let at = vec![[0.0, 0.0, z], [9.0, 0.0, z], [0.0, 9.0, z], [0.0, 0.0, z]];
        let c = NurbsCurve::new(knots, at, Some(w.to_vec())).unwrap();
        let on = Extent1d::new(0.0, 1.0).unwrap();
        vec![PatchSide::new(Curve::Nurbs(c.into()), on)]
    };
    assert_eq!(
        refused(&[drop([1.0; 4], 0.0), drop([1.0, 1.0, 1.0, 2.0], 5.0)], 1),
        LoftRefusal::Seam { section: 1 }
    );
    // Two sections that cross at their middles, and one that runs against the other.
    let vee = open(&[[0.0, 0.0, 5.0], [5.0, 0.0, 0.0], [10.0, 0.0, 5.0]]);
    assert!(matches!(
        refused(&[two([0.0; 3], 0.0), vee], 1),
        LoftRefusal::SectionsMeet { .. }
    ));
    // The pin builds the second (bug:loft-sheet-crosses-itself).
    let back = vec![line([10.0, 0.0, 5.0], [0.0, 0.0, 5.0])];
    let forward = vec![line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])];
    assert!(matches!(
        refused(&[forward, back], 1),
        LoftRefusal::Folded { .. }
    ));
    // A point between two sections.
    assert_eq!(
        refused(&[a, vec![dot([5.0, 5.0, 5.0]); 2], c], 2),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 0
        }
    );
}

/// Straight prisms: a wall the sections run straight across is one plane, even at degree 1.
#[test]
fn flat_walls_are_planes() {
    for heights in [vec![0.0, 10.0], vec![0.0, 5.0, 10.0], vec![0.0, 2.0, 10.0]] {
        let s: Vec<_> = heights.iter().map(|&z| square(0.0, 0.0, 10.0, z)).collect();
        held(&s, 1, ([4, 12, 8], 8), 4, 400.0);
    }
    // A flat wall with curved sides is a plane with those sides.
    let wave = |y: f64| {
        let at = [
            [0.0, y, 0.0],
            [3.0, y + 1.0, 0.0],
            [7.0, y - 1.0, 0.0],
            [10.0, y, 0.0],
        ];
        vec![spline(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &at)]
    };
    held(&[wave(0.0), wave(8.0)], 1, ([1, 4, 4], 4), 1, 80.0);
}

/// A closed section that runs backwards is turned round, and one that is turned round or not
/// parallel to the one before is started where it lies nearest; a parallel one that starts
/// elsewhere is kept, so its walls twist (the pin's rule).
#[test]
fn closed_sections_are_turned_and_restarted() {
    let a = square(0.0, 0.0, 10.0, 0.0);
    let against = |at: [P; 4]| [a.clone(), ring(&at)];
    let back = against([
        [0.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
        [10.0, 10.0, 10.0],
        [10.0, 0.0, 10.0],
    ]);
    let m = held(&back, 1, ([4, 12, 8], 8), 4, 400.0);
    assert_eq!(traced(&m, 4), [[0, 7], [1, 6], [2, 5], [3, 4]]);
    let later = against([
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
        [0.0, 0.0, 10.0],
    ]);
    let m = held_in(BENT, &later, 1, ([4, 12, 8], 8), 0, 360.2848875187262);
    assert_eq!(traced(&m, 4), [[0, 4], [1, 5], [2, 6], [3, 7]]);
    // The square turned upright beside it, however it starts and runs.
    let [p, q, r, s] = [
        [20.0, 0.0, 10.0],
        [20.0, 10.0, 10.0],
        [20.0, 10.0, 20.0],
        [20.0, 0.0, 20.0],
    ];
    for (at, trace) in [
        ([p, q, r, s], [[0, 7], [1, 4], [2, 5], [3, 6]]),
        ([r, s, p, q], [[0, 5], [1, 6], [2, 7], [3, 4]]),
        ([p, s, r, q], [[0, 4], [1, 7], [2, 6], [3, 5]]),
    ] {
        let m = held(&against(at), 1, ([4, 12, 8], 8), 4, 724.2640687119288);
        assert_eq!(traced(&m, 4), trace);
    }
}

/// Sections that start at one point, and a last section that is a point.
#[test]
fn a_sheet_closes_on_a_point() {
    let fan = |z: f64, y: f64| open(&[[0.0; 3], [10.0, y, z]]);
    held(&[fan(0.0, 0.0), fan(5.0, 0.0)], 1, ([1, 3, 3], 3), 1, 25.0);
    let bent = [fan(0.0, 0.0), fan(5.0, 1.0), fan(10.0, 3.0)];
    held(&bent, 2, ([1, 3, 3], 3), 0, 52.68261115374171);
    let dot = |q: P| spline(1, &[0.0, 0.0, 1.0, 1.0], &[q, q]);
    let tent = [two([0.0, 2.0, 0.0], 0.0), vec![dot([5.0, 0.0, 9.0]); 2]];
    let m = held(&tent, 1, ([2, 5, 4], 4), 2, 49.48737212663448);
    assert_eq!(traced(&m, 2), [[0, 2], [1, 3]]);
    // The cone of radius 5 and height 12 (the pin refuses a circle to a point).
    let circle = vec![arc(5.0, 0.0, 0.0, TAU)];
    let apex = vec![dot([0.0, 0.0, 12.0])];
    held(
        &[circle.clone(), apex.clone()],
        1,
        ([1, 2, 2], 1),
        0,
        65.0 * PI,
    );
    held(&[apex, circle], 1, ([1, 2, 2], 1), 0, 65.0 * PI);
}

/// Sections of arcs: cones and cylinders, whatever the arcs they are drawn in.
#[test]
fn sheets_through_circles_are_cones() {
    let ring = |r: f64, z: f64| vec![arc(r, z, 0.0, TAU)];
    let m = held(
        &[ring(5.0, 0.0), ring(5.0, 10.0)],
        1,
        ([1, 3, 2], 2),
        0,
        100.0 * PI,
    );
    assert_eq!(traced(&m, 1), [[0, 1]]);
    let cones = PI * (8.0 * 104f64.sqrt() + 9.0 * 109f64.sqrt());
    let three = [ring(5.0, 0.0), ring(3.0, 10.0), ring(6.0, 20.0)];
    held_in(BENT, &three, 1, ([2, 5, 3], 2), 0, cones);
    for split in [FRAC_PI_2, PI / 3.0] {
        let half = |r: f64, z: f64| vec![arc(r, z, 0.0, split), arc(r, z, split, PI)];
        let m = held(
            &[half(5.0, 0.0), half(3.0, 10.0)],
            1,
            ([1, 4, 4], 4),
            0,
            4.0 * PI * 104f64.sqrt(),
        );
        assert_eq!(traced(&m, 2), [[0, 1, 2, 3]]);
    }
    let arcs = [(5.0, 0.0), (3.0, 10.0), (6.0, 20.0)].map(|(r, z)| vec![arc(r, z, 0.0, PI)]);
    held(&arcs, 2, ([1, 4, 4], 4), 0, 252.71866258403637);
}

/// Where a line runs on into an arc the sheet is cut though its direction does not jump: the
/// two sides are two shapes (the pin's cut where the surface is G1 only).
#[test]
fn a_line_and_its_tangent_arc_are_two_faces() {
    let slot = |x: f64, z: f64| {
        vec![
            line([x, -5.0, z], [0.0, -5.0, z]),
            arc(5.0, z, 1.5 * PI, 2.5 * PI),
        ]
    };
    let m = held(
        &[slot(-5.0, 0.0), slot(-7.0, 10.0)],
        1,
        ([2, 7, 6], 6),
        1,
        60.0 + 50.0 * PI,
    );
    assert_eq!(traced(&m, 2), [[0, 2], [1, 3]]);
}

/// The walls through closed sections are the solid loft's: its area less its ends'. Squares
/// that would cross their own ends at the chord lengths, and swing past their box at the planes'
/// heights, are refused as the solid is.
#[test]
fn a_closed_sheet_is_the_solid_loft_s_walls() {
    let at = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let solid = |sections: &[Section]| {
        let cx = &mut PlainCx::new();
        let b = loft(sections, &Loft::new(), &mut cx.cx(&Document::default()));
        area_of(&b.unwrap().body)
    };
    let flat = |x: f64, y: f64, s: f64, z: f64| {
        let p = [(x, y), (x + s, y), (x + s, y + s), (x, y + s)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(at(z), sides.collect::<Vec<_>>())
    };
    let squares = [
        (0.0, 0.0, 10.0, 0.0),
        (8.0, 1.0, 8.0, 2.0),
        (8.0, 0.0, 10.0, 10.0),
        (20.0, 0.0, 10.0, 11.0),
    ];
    for count in [3, 4] {
        let sheet = squares
            .iter()
            .take(count)
            .map(|&(x, y, s, z)| square(x, y, s, z));
        let body = squares
            .iter()
            .take(count)
            .map(|&(x, y, s, z)| flat(x, y, s, z));
        let sheet: Vec<_> = sheet.collect();
        let body: Vec<_> = body.collect();
        let (mut plain, document) = (PlainCx::new(), Document::default());
        let cx = &mut plain.cx(&document);
        let back = MakeError::Loft(LoftError::Refused(LoftRefusal::BackThroughEnd));
        let sheet = loft_sheet(&sheet, 3, [scx_make::loft::Leave::default(); 2], cx);
        assert_eq!(sheet.unwrap_err(), back);
        assert_eq!(loft(&body, &Loft::new(), cx).unwrap_err(), back);
    }
    let rings = [(5.0, 0.0), (3.0, 10.0), (6.0, 20.0)];
    let body = rings.map(|(r, z)| {
        let c = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(at(z), vec![c])
    });
    let walls = solid(&body) - 61.0 * PI;
    let whole = rings.map(|(r, z)| vec![arc(r, z, 0.0, TAU)]);
    held(&whole, 2, ([1, 3, 2], 2), 0, walls);
    let halves = rings.map(|(r, z)| vec![arc(r, z, 0.0, PI), arc(r, z, PI, TAU)]);
    let m = held(&halves, 2, ([1, 3, 2], 2), 0, walls);
    assert_eq!(traced(&m, 2), [[0, 1, 2, 3, 4, 5]]);
}

/// A curve with a kink inside it is cut there, where the skin keeps the kink.
#[test]
fn a_kink_inside_a_curve_is_an_edge() {
    let kink = |h: f64, z: f64| {
        let at = [
            [0.0, 0.0, z],
            [2.0, h, z],
            [5.0, 3.0, z],
            [8.0, h, z],
            [10.0, 0.0, z],
        ];
        vec![spline(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], &at)]
    };
    for (low, high, count, a) in [
        (0.0, 1.0, ([2, 7, 6], 6), 117.70546242565261),
        (3.0, 1.0, ([2, 7, 6], 6), 118.44931899874709),
        (3.0, 3.0, ([1, 4, 4], 4), 121.89263360057413),
    ] {
        let m = held(&[kink(low, 0.0), kink(high, 10.0)], 1, count, 0, a);
        assert!(traced(&m, 1).iter().all(|t| t == &[0, 1]));
    }
}

/// Free-form sections at each degree across. At degree 1 the sheet creases at both inner
/// sections; the pin leaves it one face, since it reads the creases at three parameters where
/// these sections have none (`bug:crease-read-at-three-parameters`). The areas are the pin's.
#[test]
fn free_form_sections_hold_the_pin_s_areas() {
    let wave = |a: f64, z: f64| {
        let at = [[0.0, 0.0, z], [3.0, a, z], [7.0, -a, z], [10.0, 0.0, z]];
        vec![spline(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &at)]
    };
    let w = [
        wave(1.0, 0.0),
        wave(4.0, 3.0),
        wave(2.0, 10.0),
        wave(0.0, 12.0),
    ];
    held(&w, 3, ([1, 4, 4], 4), 0, 131.99391477751755);
    held(&w, 2, ([1, 4, 4], 4), 0, 131.9587593608924);
    let m = held(&w, 1, ([3, 10, 8], 8), 0, 128.7141716583673);
    assert_eq!(traced(&m, 1), [[0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3]]);
    held(&w[..2], 3, ([1, 4, 4], 4), 0, 32.40732378954387);
}

/// A last section that is the first again: the sheet closes across them.
#[test]
fn a_sheet_whose_last_section_is_its_first_closes() {
    let bar = |x: f64, z: f64| open(&[[x, 0.0, z], [x, 10.0, z]]);
    let prism = [bar(0.0, 0.0), bar(10.0, 0.0), bar(5.0, 8.0), bar(0.0, 0.0)];
    let walls = 10.0 * (10.0 + 2.0 * 89f64.sqrt());
    let m = held(&prism, 1, ([3, 9, 6], 6), 3, walls);
    assert!(traced(&m, 1).iter().all(|t| t == &[0, 1, 2, 3]));
    let tube = [bar(0.0, 0.0), bar(10.0, 0.0), bar(10.0, 8.0), bar(0.0, 0.0)];
    held(&tube, 3, ([1, 3, 2], 2), 0, 367.5469837315121);
    // A square ring carried round an axis: closed along the sections too, so no edge is free.
    let bead = |(c, s): (f64, f64)| {
        ring(&[(10.0, 0.0), (14.0, 0.0), (14.0, 4.0), (10.0, 4.0)].map(|(r, y)| [r * c, y, r * s]))
    };
    let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)].map(bead);
    held_in(BENT, &round, 1, ([16, 32, 16], 0), 16, 927.0580079512688);
    held_in(BENT, &round, 3, ([4, 8, 4], 0), 0, 1227.5920736758562);
}

/// The control points of #23056's two ellipses (the spline the pin's thickening tests loft).
const WIDE: [[f64; 2]; 16] = [
    [0.0, 40.0],
    [22.961, 36.9552],
    [42.4264, 28.2843],
    [55.4328, 15.3073],
    [60.0, 0.0],
    [55.4328, -15.3073],
    [42.4264, -28.2843],
    [22.961, -36.9552],
    [0.0, -40.0],
    [-22.961, -36.9552],
    [-42.4264, -28.2843],
    [-55.4328, -15.3073],
    [-60.0, 0.0],
    [-55.4328, 15.3073],
    [-42.4264, 28.2843],
    [-22.961, 36.9552],
];
const NARROW: [[f64; 2]; 16] = [
    [0.0, 32.0],
    [19.1342, 29.5641],
    [35.3553, 22.6274],
    [46.194, 12.2459],
    [50.0, 0.0],
    [46.194, -12.2459],
    [35.3553, -22.6274],
    [19.1342, -29.5641],
    [0.0, -32.0],
    [-19.1342, -29.5641],
    [-35.3553, -22.6274],
    [-46.194, -12.2459],
    [-50.0, 0.0],
    [-46.194, 12.2459],
    [-35.3553, 22.6274],
    [-19.1342, 29.5641],
];

/// The closed uniform cubic of `cvs`, put in space by `put`, as one curve of its sixteen Bezier
/// pieces from the point at its third control point on towards its second.
fn closed_cubic(cvs: &[[f64; 2]; 16], put: impl Fn(f64, f64) -> P) -> Vec<PatchSide> {
    let q = |j: usize| cvs[(18 - j % 16) % 16];
    let mut at = Vec::new();
    for j in 0..=16 {
        let (b, h, a) = (q(j + 15), q(j), q(j + 1));
        let mix = |w: [f64; 3]| {
            let on = |i: usize| (w[0] * b[i] + w[1] * h[i] + w[2] * a[i]) / (w[0] + w[1] + w[2]);
            put(on(0), on(1))
        };
        at.extend([
            mix([1.0, 4.0, 1.0]),
            mix([0.0, 2.0, 1.0]),
            mix([0.0, 1.0, 2.0]),
        ]);
    }
    at.truncate(49);
    let mut knots = vec![0.0];
    knots.extend((0..51).map(|i| f64::from(i / 3) / 16.0));
    knots.push(1.0);
    vec![spline(3, &knots, &at)]
}

/// A section of one closed curve is restarted at one of the curve's own joints.
#[test]
fn a_closed_curve_is_restarted_at_its_own_knots() {
    let wide = closed_cubic(&WIDE, |x, z| [x, 0.0, z]);
    let level = closed_cubic(&NARROW, |x, z| [x, 60.0, z]);
    let turned = closed_cubic(&NARROW, |x, z| [z + 100.0, x * 0.6 + 60.0, x * 0.8]);
    let want = ([1, 3, 2], 2);
    held(&[wide.clone(), level], 1, want, 0, 17068.8593935445);
    held(&[wide, turned], 1, want, 0, 24639.140734939265);
}

fn level(z: f64, points: &[[f64; 2]]) -> Section {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let sides = points.windows(2).map(|w| Segment::line(at(w[0]), at(w[1])));
    Section::new(frame.unwrap(), sides.collect::<Vec<_>>())
}

#[track_caller]
fn opened(sections: &[Section]) -> Made<LoftSheet> {
    opened_in(Scope::Full, sections)
}

#[track_caller]
fn opened_in(scope: Scope, sections: &[Section]) -> Made<LoftSheet> {
    let m = loft_open(sections, &[], &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body, scope);
    m
}

fn open_refused(sections: &[Section]) -> LoftRefusal {
    refusal(loft_open(
        sections,
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    ))
}

/// Open sections with as many segments as each other are the sheet through their curves.
#[test]
fn matched_open_sections_are_the_sheet_through_them() {
    let m = opened(&[
        level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]]),
        level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]]),
        level(10.0, &[[0.0, 0.0], [5.0, 2.0], [10.0, 0.0]]),
    ]);
    assert_eq!(counts(&m.body), ([2, 7, 6], 6));
    assert_eq!(traced(&m, 2), [[0, 2, 4], [1, 3, 5]]);
    near(area_of(&m.body), 144.9825342005579, 1e-9);
}

/// A section with fewer segments has its longest cut in half until the counts are equal, the
/// last of equal ones first. The wall from the line to the peak's two sides is then two
/// trapezia.
#[test]
fn open_sections_with_fewer_segments_are_halved() {
    let line = level(0.0, &[[0.0, 0.0], [10.0, 0.0]]);
    let peak = level(12.0, &[[0.0, 0.0], [5.0, 5.0], [10.0, 0.0]]);
    let m = opened(&[line.clone(), peak.clone()]);
    assert_eq!(counts(&m.body), ([2, 7, 6], 6));
    let same = made(
        &[
            two([0.0, 0.0, 0.0], 0.0),
            open(&[[0.0, 0.0, 12.0], [5.0, 5.0, 12.0], [10.0, 0.0, 12.0]]),
        ],
        1,
        Scope::Full,
    );
    near(area_of(&m.body), area_of(&same.body), 1e-12);
    let at = |section, curve| SectionCurve { section, curve };
    let sources: Vec<_> = m.faces.faces.iter().map(|f| f.sources.clone()).collect();
    assert_eq!(
        sources,
        [vec![at(0, 0), at(1, 0)], vec![at(0, 0), at(1, 1)]]
    );
    // Three against two unequal ones: the longer is halved. Against two equal: the second.
    let zigzag = level(12.0, &[[0.0, 0.0], [4.0, 3.0], [6.0, -3.0], [10.0, 0.0]]);
    for (bend, halved) in [([7.0, 2.0], 0), ([5.0, 2.0], 1)] {
        let low = level(0.0, &[[0.0, 0.0], bend, [10.0, 0.0]]);
        let m = opened_in(BENT, &[low, zigzag.clone()]);
        let first: Vec<_> = m.faces.faces.iter().map(|f| f.sources[0].curve).collect();
        assert_eq!(first, if halved == 0 { [0, 0, 1] } else { [0, 1, 1] });
    }
}

/// An open section that runs against the one before it is turned, its curves with it.
#[test]
fn an_open_section_that_runs_backwards_is_turned() {
    let low = level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]]);
    let up = level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]]);
    let down = level(5.0, &[[10.0, 3.0], [5.0, 6.0], [0.0, 1.0]]);
    let (a, b) = (opened(&[low.clone(), up]), opened(&[low, down]));
    near(area_of(&b.body), area_of(&a.body), 1e-13);
    assert_eq!(traced(&a, 2), [[0, 2], [1, 3]]);
    assert_eq!(traced(&b, 2), [[0, 3], [1, 2]]);
}

#[test]
fn bad_open_sections_are_refused() {
    let line = |z: f64| level(z, &[[0.0, 0.0], [10.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0)]),
        LoftRefusal::TooFewSections { count: 1 }
    );
    assert_eq!(
        open_refused(&[line(0.0), level(5.0, &[])]),
        LoftRefusal::Count {
            section: 1,
            count: 0
        }
    );
    let closed = level(5.0, &[[0.0, 0.0], [9.0, 0.0], [0.0, 9.0], [0.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0), closed]),
        LoftRefusal::SectionClosed { section: 1 }
    );
    let mut gap = level(5.0, &[[0.0, 0.0], [4.0, 0.0], [6.0, 0.0], [10.0, 0.0]]);
    gap.segments.remove(1);
    assert_eq!(
        open_refused(&[line(0.0), gap]),
        LoftRefusal::Gap {
            section: 1,
            curve: 0
        }
    );
    let stop = level(5.0, &[[0.0, 0.0], [4.0, 0.0], [4.0, 0.0], [10.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0), stop]),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 1
        }
    );
    assert_eq!(
        open_refused(&[line(0.0), line(0.0)]),
        LoftRefusal::SectionsTogether { section: 1 }
    );
}
