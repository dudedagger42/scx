// Written for solidcorex. Apache-2.0.
//! `scx_taper::extrude` of regions with ellipse arcs and cubics (research 78 `TA3b`)
//! against closed-form truth: the ellipse prism's volume by Steiner's formula (perimeter
//! by the arithmetic-geometric mean) both ways, on a descending span and a tilted frame;
//! the ellipse with a round hole; a mixed line, arc and cubic profile by the offset area
//! `A - L d + c d^2` (`c` its corners' and turning's sum); the refusal past the fold
//! height `b^2 / (a t)`. Every body is checked as a closed solid.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_taper::{
    Corner, Span, Taper, TaperError, TaperFaces, TaperRefusal, TaperUnsupported, extrude,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn doc() -> Document {
    Document::default()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// The taper at slope `t` (the angle `atan t`).
fn taper(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    t: f64,
) -> Result<(Brep, TaperFaces), TaperError> {
    let doc = doc();
    extrude(
        r,
        frame,
        Span::new(Length::from_mm(span[0]), Length::from_mm(span[1])),
        Taper::new(fmath::atan(t), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| (m.body, m.faces))
}

fn built(r: &Region, frame: &Frame, span: [f64; 2], t: f64) -> (Brep, TaperFaces) {
    let (b, f) = taper(r, frame, span, t).unwrap();
    for e in b.edges() {
        let fins: Vec<_> = e.fins().collect();
        assert_eq!(fins.len(), 2, "{:?}", e.id());
        assert_ne!(fins[0].sense, fins[1].sense, "{:?}", e.id());
    }
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
    (b, f)
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "got {got}, want {want}"
    );
}

/// The ellipse `a` by `b` about `c` as two half arcs split at the major vertices.
fn ellipse(c: Point2, a: f64, b: f64) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(c.x + a, c.y), p(c.x - a, c.y));
    vec![
        Segment::ellipse(c, m, b / a, [e, w], Sense::Forward),
        Segment::ellipse(c, m, b / a, [w, e], Sense::Forward),
    ]
}

/// The ellipse's perimeter `4 a E(e)` by the arithmetic-geometric mean.
fn ellipse_perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (1.0, b / a);
    let mut c = f64::sqrt(1.0 - y * y);
    let (mut sum, mut pow) = (0.5 * c * c, 1.0);
    for _ in 0..16 {
        (x, y, c) = ((x + y) / 2.0, f64::sqrt(x * y), (x - y) / 2.0);
        pow *= 2.0;
        sum += 0.5 * pow * c * c;
    }
    4.0 * a * PI / (2.0 * x) * (1.0 - sum)
}

/// A section with area `area`, perimeter `len` and offset coefficient `c` moved in by
/// `z t` over `[0, h]`: `∫ (A - L z t + c z² t²) dz`.
fn offset_volume(area: f64, len: f64, c: f64, t: f64, h: f64) -> f64 {
    area * h - len * t * h * h / 2.0 + c * t * t * h * h * h / 3.0
}

/// The net is within half the resolution (1e-5 mm) of the wall, so a volume is good to
/// about that times the wall's area over the volume.
const REL: f64 = 1e-7;

#[test]
fn a_tapered_ellipse_prism_has_steiners_volume() {
    let (a, b) = (4.0, 2.0);
    let r = region(ellipse(p(0.0, 0.0), a, b), vec![]);
    let (area, len) = (PI * a * b, ellipse_perimeter(a, b));
    for (t, h) in [(0.5, 1.8), (-0.3, 2.0)] {
        let (body, f) = built(&r, &plain(), [0.0, h], t);
        assert_eq!(body.faces().len(), 4, "{t}");
        assert_eq!(f.walls[0].len(), 2);
        assert!(!f.ends.is_empty());
        close(
            volume(&body, Point3::new(0.0, 0.0, h / 2.0)),
            offset_volume(area, len, PI, t, h),
            REL,
        );
    }
    // Descending, and on a tilted frame both ways: the same solid's volume.
    let want = offset_volume(area, len, PI, 0.5, 1.8);
    let (body, _) = built(&r, &plain(), [1.0, -0.8], 0.5);
    close(volume(&body, Point3::ORIGIN), want, REL);
    for span in [[0.0, 1.8], [1.8, 0.0]] {
        let (body, _) = built(&r, &tilted(), span, 0.5);
        close(volume(&body, tilted().origin()), want, REL);
    }
}

#[test]
fn an_ellipse_with_a_round_hole_matches_its_integral() {
    let (a, b, rho, t, h) = (4.0, 2.0, 0.3, 0.5, 1.0);
    let hole = vec![Segment::circle(p(1.0, 0.0), rho, Sense::Reversed)];
    let r = region(ellipse(p(0.0, 0.0), a, b), vec![hole]);
    let (body, f) = built(&r, &plain(), [0.0, h], t);
    assert_eq!(f.walls.len(), 2);
    // The hole widens by `z t`: its frustum `pi ∫ (rho + z t)^2 dz` comes off.
    let frustum = PI * (rho * rho * h + rho * t * h * h + t * t * h * h * h / 3.0);
    let want = offset_volume(PI * a * b, ellipse_perimeter(a, b), PI, t, h) - frustum;
    close(volume(&body, Point3::new(0.0, 0.0, 0.5)), want, REL);
}

/// Line, quarter arc, line, cubic, line, line: smooth joints but at `(0, 4)` and `(0, 0)`.
fn mixed() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(4.0, 1.0), p(4.0, 0.0), p(5.0, 1.0), Sense::Forward),
        Segment::line(p(5.0, 1.0), p(5.0, 2.0)),
        Segment::cubic(p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)),
        Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

/// The cubic's length by Simpson's rule on 4000 panels.
fn cubic_length(q: [Point2; 4]) -> f64 {
    let speed = |s: f64| {
        let u = 1.0 - s;
        let w = [
            -3.0 * u * u,
            3.0 * u * u - 6.0 * u * s,
            6.0 * u * s - 3.0 * s * s,
            3.0 * s * s,
        ];
        let dx: f64 = q.iter().zip(w).map(|(c, w)| c.x * w).sum();
        let dy: f64 = q.iter().zip(w).map(|(c, w)| c.y * w).sum();
        fmath::hypot(dx, dy)
    };
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * speed(f64::from(i) * h);
    }
    sum * h / 3.0
}

/// Moved in by `d` (below the cubic's least radius of curvature), the section's area is
/// `A - L d + c d^2`, where `c` sums `tan(θ/2)` over the mitred corners (two right angles:
/// 2) and half the smooth turning (a half turn: `pi / 2`). The same holds moved out.
#[test]
fn a_mixed_line_arc_cubic_profile_matches_its_offset_integral() {
    let r = region(mixed(), vec![]);
    let q = [p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)];
    let len = 11.0 + FRAC_PI_2 + cubic_length(q);
    let c = 2.0 + FRAC_PI_2;
    for (t, h) in [(0.1, 2.0), (-0.2, 1.5)] {
        let (body, f) = built(&r, &plain(), [0.0, h], t);
        assert_eq!(body.faces().len(), 8, "{t}");
        assert_eq!(f.walls[0].len(), 6);
        close(
            volume(&body, Point3::new(2.5, 2.0, h / 2.0)),
            offset_volume(r.area(), len, c, t, h),
            REL,
        );
    }
}

/// The ellipse 4 by 2 has least radius of curvature `b^2 / a = 1`: leaning in at slope
/// `t` its wall folds at height `1 / t`, and is refused there by name.
#[test]
fn past_the_fold_height_the_taper_is_refused() {
    let r = region(ellipse(p(0.0, 0.0), 4.0, 2.0), vec![]);
    for t in [1.0, 0.5] {
        let _ = built(&r, &plain(), [0.0, 0.95 / t], t);
        let e = taper(&r, &plain(), [0.0, 1.05 / t], t).unwrap_err();
        assert_eq!(e.name(), "Folds", "{e}");
        let TaperError::Refused(TaperRefusal::Folds { at, radius, .. }) = e else {
            panic!("{e}");
        };
        assert!((1.0..=1.05).contains(&radius.mm()), "{}", radius.mm());
        assert!((1.0 / t..=1.05 / t).contains(&at.mm()), "{}", at.mm());
    }
    // Leaning out a convex wall does not fold.
    let _ = built(&r, &plain(), [0.0, 3.0], -1.0);
}

/// The cubic's area term `∫ (x y' - y x') / 2` (exact by three-point Gauss-Legendre: the
/// integrand is of degree 5) and its length (by the same rule on 64 panels).
fn cubic_area_length(c: [Point2; 4]) -> (f64, f64) {
    let at = |s: f64| {
        let r = 1.0 - s;
        let b = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        let d = [
            -3.0 * r * r,
            3.0 * r * (r - 2.0 * s),
            3.0 * s * (2.0 * r - s),
            3.0 * s * s,
        ];
        let mut q = [0.0; 4];
        for k in 0..4 {
            q[0] += b[k] * c[k].x;
            q[1] += b[k] * c[k].y;
            q[2] += d[k] * c[k].x;
            q[3] += d[k] * c[k].y;
        }
        q
    };
    let g = f64::sqrt(0.6) / 2.0;
    let rule = [
        (0.5 - g, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + g, 5.0 / 18.0),
    ];
    let mut area = 0.0;
    for (s, w) in rule {
        let [x, y, dx, dy] = at(s);
        area += w * (x * dy - y * dx) / 2.0;
    }
    let panels = 64;
    let mut len = 0.0;
    for i in 0..panels {
        for (s, w) in rule {
            let [_, _, dx, dy] = at((f64::from(i) + s) / f64::from(panels));
            len += w * fmath::hypot(dx, dy) / f64::from(panels);
        }
    }
    (area, len)
}

/// The stadium of [`a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners`]
/// with its top the cubics `top`, and its area and length.
fn stadium(top: [[Point2; 4]; 2]) -> (Vec<Segment>, f64, f64) {
    let r = 24.3;
    let (start, end) = (top[0][0], top[1][3]);
    let (left, right) = (p(end.x, end.y - r), p(start.x, start.y - r));
    let (bl, br) = (p(end.x, end.y - 2.0 * r), p(start.x, start.y - 2.0 * r));
    let mut outer: Vec<Segment> = top
        .iter()
        .map(|c| Segment::cubic(c[0], c[1], c[2], c[3]))
        .collect();
    outer.push(Segment::arc(left, end, bl, Sense::Forward));
    outer.push(Segment::line(bl, br));
    outer.push(Segment::arc(right, br, start, Sense::Forward));
    let (mut area, mut len) = (0.0, 0.0);
    for c in top {
        let (a, l) = cubic_area_length(c);
        area += a;
        len += l;
    }
    // Each half circle: `∫ (x y' - y x') / 2 = r² π / 2 + (centre × chord) / 2`.
    for (centre, a, b) in [(left, end, bl), (right, br, start)] {
        area += r * r * PI / 2.0 + (centre.x * (b.y - a.y) - centre.y * (b.x - a.x)) / 2.0;
        len += PI * r;
    }
    area += (bl.x * br.y - bl.y * br.x) / 2.0;
    len += br.x - bl.x;
    (outer, area, len)
}

/// Pin #23378 and #23598 (`a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners`):
/// a stadium whose top is two cubics within `1e-7` of the line `y = 108.6` (from an imported
/// spline), the half circles of radius 24.3 at its ends and a line along the bottom, drafted
/// 10° outward over 80. The pin recognised the near-straight cubics' walls as planes and lost
/// the corners between them; here a cubic's wall is a drafted surface of its own and no form
/// is recognised. The pin's cubics leave the arcs at kinks of `4e-8` and `4e-7` radians, past
/// the `1e-9` of a smooth joint, and a kink between a cubic and an arc is refused `Seam` (sub-row
/// PF19-a2). With the cubics' end tangents along the line (their inner control points at either
/// end moved onto it, by at most `3e-7`) it is a closed solid of the offset volume
/// `A h - L t h² / 2 + π t² h³ / 3`, `A` and `L` summed from the pieces (the cubics' by
/// Gauss-Legendre).
#[test]
fn a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners() {
    let y = 108.60000000000001;
    let mut top = [
        [
            p(22.9046875, y),
            p(22.1226345485602, 108.59999969569137),
            p(21.340581597201535, 108.59999991448386),
            p(20.558528645833334, y),
        ],
        [
            p(20.558528645833334, y),
            p(19.740407986132755, 108.60000008946011),
            p(18.922287326421745, 108.60000003306719),
            p(18.104166666666668, y),
        ],
    ];
    let t = -fmath::tan(10.0_f64.to_radians());
    let h = 80.0;
    let (outer, _, _) = stadium(top);
    let e = taper(&region(outer, vec![]), &plain(), [0.0, h], t).unwrap_err();
    assert!(
        matches!(e, TaperError::Unsupported(TaperUnsupported::Seam { .. })),
        "{e:?}"
    );
    top[0][1].y = y;
    top[1][2].y = y;
    let (outer, area, len) = stadium(top);
    let (body, _) = built(&region(outer, vec![]), &plain(), [0.0, h], t);
    let want = offset_volume(area, len, PI, t, h);
    close(volume(&body, Point3::ORIGIN), want, REL);
}
