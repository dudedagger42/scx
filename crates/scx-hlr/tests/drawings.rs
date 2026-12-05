// Written for solidcorex. Apache-2.0.
//! Drawings are done (research 74 §55, HL6): the named list of parts drawn with no
//! `uncertain` span, and the primitives, a plate, a cut ball, a wire and many placed bodies
//! against closed-form truth (the cylinder's generators at plus and minus its radius, a
//! sphere's circle of its own radius, the hidden length behind an occluder, every hole of a
//! plate hiding the same part of its bottom circle). Nothing is read from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::many_single_char_names,
    clippy::cast_precision_loss
)]

mod common;

use core::f64::consts::{PI, TAU};

use common::{
    Report, at, draw, draw_with, hidden_length, merged, mm, p, point, settings_with, unit, v, view,
    visible_length,
};
use scx_bodyq::{PointClass, classify_point};
use scx_brep::{Brep, Document, EdgeShape, RegionId, UvSide};
use scx_curve::Curve;
use scx_hlr::{Drawing, DrawnLine, SilhouetteCurve, Source, Visibility};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::invert::Inversion;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{self, Hole};

/// How far a span's length may lie from its closed form, in mm of arc: each of its two ends is
/// a cut certified to the resolution (1e-5 mm). The worst seen over the plate's tilts and the
/// cut ball's 60 views is 5.0e-6 (research 74 §55b; it was 1.9e-4 before HL7 narrowed a meet's
/// bracket near a conic piece's end).
const CUT_ERROR: f64 = 2e-5;

// ---- truth helpers -------------------------------------------------------------------------

/// A sample of `n` directions spread over the sphere (a golden-angle spiral).
fn spread(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|k| {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
            let r = (1.0 - z * z).sqrt();
            let a = k as f64 * PI * (3.0 - 5.0_f64.sqrt());
            v(r * fmath::cos(a), r * fmath::sin(a), z)
        })
        .collect()
}

/// The parameters of the ray from `q` towards the eye (along `-sight`) inside the closed box
/// `[lo, hi]`, as `(entry, exit)`; `None` when it misses.
fn box_span(q: Point3, sight: Vec3, lo: [f64; 3], hi: [f64; 3]) -> Option<(f64, f64)> {
    let (qa, da) = ([q.x, q.y, q.z], [-sight.x, -sight.y, -sight.z]);
    let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        if da[k].abs() < 1e-300 {
            if qa[k] < lo[k] - 1e-9 || qa[k] > hi[k] + 1e-9 {
                return None;
            }
            continue;
        }
        let (a, b) = ((lo[k] - qa[k]) / da[k], (hi[k] - qa[k]) / da[k]);
        s0 = s0.max(a.min(b));
        s1 = s1.min(a.max(b));
    }
    (s1 - s0 > -1e-9).then_some((s0, s1))
}

/// Whether the ray from `q` towards the eye enters the box beyond `q`.
fn box_hides(q: Point3, sight: Vec3, lo: [f64; 3], hi: [f64; 3]) -> bool {
    box_span(q, sight, lo, hi).is_some_and(|(s0, s1)| s1 > 1e-7 && s1 - s0 > -1e-9)
}

/// The span of the ray inside the ball of radius `r` about `c`.
fn ball_span(q: Point3, sight: Vec3, c: Point3, r: f64) -> Option<(f64, f64)> {
    let d = -sight;
    let o = q - c;
    let (b, cc) = (o.dot(d), o.dot(o) - r * r);
    let disc = b * b - cc;
    (disc > 0.0).then(|| (-b - disc.sqrt(), -b + disc.sqrt()))
}

/// Whether the ray from `q` towards the eye enters the ball about the origin of radius `r`
/// without the part beyond the plane `y = cut`.
fn cut_ball_hides(q: Point3, sight: Vec3, r: f64, cut: f64) -> bool {
    let Some((s0, s1)) = ball_span(q, sight, p(0.0, 0.0, 0.0), r) else {
        return false;
    };
    // y(s) = q.y - sight.y s <= cut
    let dy = -sight.y;
    let (h0, h1) = if dy.abs() < 1e-300 {
        if q.y <= cut {
            (f64::NEG_INFINITY, f64::INFINITY)
        } else {
            return false;
        }
    } else {
        let s = (cut - q.y) / dy;
        if dy > 0.0 {
            (f64::NEG_INFINITY, s)
        } else {
            (s, f64::INFINITY)
        }
    };
    let (a, b) = (s0.max(h0), s1.min(h1));
    b > 1e-7 && b - a > 1e-7
}

/// Every span of every line is decided (no `uncertain`, no pending) and agrees with `hides`
/// at nine points inside it.
fn agrees(bodies: &[(&Brep, Frame)], d: &Drawing, sight: Vec3, hides: impl Fn(Point3) -> bool) {
    agrees_except(bodies, d, sight, |_| false, hides);
}

/// As [`agrees`], leaving out the points `skip` names (those on a surface the closed form
/// cannot place a ray against without a tolerance, which another test judges).
fn agrees_except(
    bodies: &[(&Brep, Frame)],
    d: &Drawing,
    sight: Vec3,
    skip: impl Fn(Point3) -> bool,
    hides: impl Fn(Point3) -> bool,
) {
    assert_eq!(d.exhausted, None);
    for line in &d.lines {
        for s in &line.spans {
            for k in 1..10 {
                let t = s.t.min() + s.t.length() * f64::from(k) / 10.0;
                let q = point(bodies, line, t);
                if skip(q) {
                    continue;
                }
                let want = hides(q);
                match s.visibility {
                    Visibility::Visible => assert!(
                        !want,
                        "{sight:?}: {:?} at {t} ({q:?}) is hidden: {line:?}",
                        line.source
                    ),
                    Visibility::Hidden { .. } => assert!(
                        want,
                        "{sight:?}: {:?} at {t} ({q:?}) is seen: {line:?}",
                        line.source
                    ),
                    other => panic!("{:?}: {other:?}", line.source),
                }
            }
        }
    }
}

fn silhouettes(d: &Drawing) -> Vec<&DrawnLine> {
    d.lines
        .iter()
        .filter(|l| matches!(l.source, Source::Silhouette { .. }))
        .collect()
}

fn edge_circles<'a>(
    bodies: &[(&Brep, Frame)],
    d: &'a Drawing,
    body: usize,
) -> Vec<(&'a DrawnLine, scx_curve::Circle)> {
    d.lines
        .iter()
        .filter(|l| l.body == body)
        .filter_map(|l| {
            let Source::Edge(e) = &l.source else {
                return None;
            };
            match bodies[body].0.edge(*e).unwrap().shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some((l, *c)),
                _ => None,
            }
        })
        .collect()
}

// ---- a sphere -------------------------------------------------------------------------------

/// A sphere seen from any direction has the great circle of its own radius about its own
/// centre, in the plane across the view, seen whole.
#[test]
fn a_sphere_from_any_direction_has_a_circle_silhouette_of_its_radius() {
    let doc = Document::default();
    let r = 2.5;
    let s = made::sphere(&Frame::WORLD, mm(r), &doc).unwrap().body;
    // Placed away from the origin and turned, so the answer is in the world's coordinates.
    let place = Frame::new(p(3.0, -2.0, 1.5), v(0.2, 0.3, 1.0), v(1.0, -0.1, 0.0)).unwrap();
    let centre = p(3.0, -2.0, 1.5);
    let bodies = [(&s, place)];
    for dir in spread(60) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        let outlines = silhouettes(&d);
        assert_eq!(outlines.len(), 1, "{sight:?}: {d:#?}");
        let line = outlines[0];
        assert_eq!(line.spans.len(), 1, "{sight:?}");
        assert_eq!(line.spans[0].visibility, Visibility::Visible, "{sight:?}");
        let Source::Silhouette {
            curve: SilhouetteCurve::Circle(c),
            ..
        } = &line.source
        else {
            panic!("a circle: {line:?}")
        };
        assert!((c.radius().mm() - r).abs() < 1e-12, "{sight:?}: {c:?}");
        // Drawn whole.
        assert!((line.spans[0].t.length() - TAU).abs() < 1e-12, "{sight:?}");
        for k in 0..12 {
            let q = point(&bodies, line, TAU * f64::from(k) / 12.0 + 0.1);
            let rel = q - centre;
            assert!((rel.length() - r).abs() < 1e-12, "{sight:?}: {q:?}");
            assert!(rel.dot(sight).abs() < 1e-12, "{sight:?}: {q:?}");
        }
        // The circle only grazes the ball: the ray towards the eye has no length inside it.
        agrees(&bodies, &d, sight, |q| {
            ball_span(q, sight, centre, r).is_some_and(|(s0, s1)| s1 > 1e-7 && s1 - s0 > 1e-6)
        });
    }
}

// ---- a cylinder -----------------------------------------------------------------------------

/// A cylinder's two generators lie at plus and minus its radius from the projected axis, are
/// seen in their whole height, and the caps' rims are half hidden or seen as the tilt says.
#[test]
fn a_cylinder_has_its_generators_at_plus_and_minus_r_from_the_axis() {
    let doc = Document::default();
    let (r, h) = (2.0, 5.0);
    let c = made::cylinder(&Frame::WORLD, mm(r), mm(h), &doc)
        .unwrap()
        .body;
    let place = Frame::new(p(-1.0, 4.0, 2.0), v(0.1, 0.2, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    let bodies = [(&c, place)];
    let axis = *place.z();
    let mut seen = 0;
    for dir in spread(60) {
        let sight = unit(dir);
        // Along the axis a cylinder has no generators (the existing end-on test).
        if sight.dot(axis).abs() > 0.98 {
            continue;
        }
        let d = draw(&bodies, &view(dir));
        let lines: Vec<&DrawnLine> = silhouettes(&d)
            .into_iter()
            .filter(|l| {
                matches!(
                    l.source,
                    Source::Silhouette {
                        curve: SilhouetteCurve::Line(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(lines.len(), 2, "{sight:?}: {d:#?}");
        // The offsets from the axis across the view: one each side, each of length r.
        let across = unit(sight.cross(axis));
        let mut sides = Vec::new();
        for l in &lines {
            assert!(
                (visible_length(&bodies, l) - h).abs() < 1e-9,
                "{sight:?}: {l:?}"
            );
            assert_eq!(hidden_length(&bodies, l), 0.0, "{sight:?}");
            for t in [l.spans[0].t.min(), l.spans[0].t.max()] {
                let q = point(&bodies, l, t);
                let off = (q - place.origin()).dot(across);
                let along = (q - place.origin()).dot(axis);
                assert!((off.abs() - r).abs() < 1e-12, "{sight:?}: {off}");
                // On the axis' own sight plane the offset is the whole radius: no part of
                // the point is along the view.
                assert!((q - place.origin() - axis * along).dot(sight).abs() < 1e-12);
            }
            sides.push((point(&bodies, l, l.spans[0].t.mid()) - place.origin()).dot(across));
        }
        sides.sort_by(f64::total_cmp);
        assert!(sides[0] < 0.0 && sides[1] > 0.0, "{sight:?}: {sides:?}");
        agrees_cylinder(&bodies, &d, sight, place, r, h);
        seen += 1;
    }
    assert!(seen > 50, "{seen}");
}

fn agrees_cylinder(
    bodies: &[(&Brep, Frame)],
    d: &Drawing,
    sight: Vec3,
    place: Frame,
    r: f64,
    h: f64,
) {
    // The cylinder in its own frame: carry the point and the sight in.
    let local = |w: Vec3| v(w.dot(*place.x()), w.dot(*place.y()), w.dot(*place.z()));
    let ls = local(sight);
    agrees(bodies, d, sight, |q| {
        let lq = local(q - place.origin());
        let lq = p(lq.x, lq.y, lq.z);
        let (dx, dy, dz) = (-ls.x, -ls.y, -ls.z);
        let a = dx * dx + dy * dy;
        let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
        if a > 1e-300 {
            let b = lq.x * dx + lq.y * dy;
            let cc = lq.x * lq.x + lq.y * lq.y - r * r;
            let disc = b * b - a * cc;
            // A chord shorter than a micron across is a graze: the rim's own points lie on it.
            if disc <= 0.0 || 2.0 * disc.sqrt() / a.sqrt() < 1e-6 {
                return false;
            }
            s0 = (-b - disc.sqrt()) / a;
            s1 = (-b + disc.sqrt()) / a;
        }
        if dz.abs() > 1e-300 {
            let (u, w) = ((0.0 - lq.z) / dz, (h - lq.z) / dz);
            s0 = s0.max(u.min(w));
            s1 = s1.min(u.max(w));
        }
        s1 > 1e-7 && s1 - s0 > 1e-7
    });
}

// ---- boxes ----------------------------------------------------------------------------------

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> (Brep, Frame) {
    let doc = Document::default();
    let b = made::block(
        &Frame::WORLD,
        [mm(hi[0] - lo[0]), mm(hi[1] - lo[1]), mm(hi[2] - lo[2])],
        &doc,
    )
    .unwrap();
    (b.body, at(p(lo[0], lo[1], lo[2])))
}

/// A box behind a box, seen along y: the back box's two vertical edges at the front box's
/// side are hidden over the front box's height range, and nothing else is hidden.
#[test]
fn a_box_behind_a_box_hides_exactly_the_overlap() {
    // Front: x 0..3, z 1..2. Back: x 1..6, z 0..3, further along the view.
    let (front, ff) = cuboid([0.0, 0.0, 1.0], [3.0, 2.0, 2.0]);
    let (back, fb) = cuboid([1.0, 5.0, 0.0], [6.0, 7.0, 3.0]);
    let bodies = [(&front, ff), (&back, fb)];
    let w = v(0.0, 1.0, 0.0);
    let d = draw(&bodies, &view(w));
    assert_eq!(d.exhausted, None);
    let report = Report::of(&d);
    assert_eq!(
        (report.uncertain, report.pending_total()),
        (0, 0),
        "{report:?}"
    );
    // The back box's edges on its near face (y = 5): only the vertical at x = 1 is covered, for
    // z in 1..2, so its hidden length is 1. Those on its far face (y = 7) lie behind its own
    // faces: every one is hidden, 5 + 5 + 3 + 3 in all.
    let (mut near, mut far) = (0.0, 0.0);
    for l in d.lines.iter().filter(|l| l.body == 1) {
        let mid = point(&bodies, l, l.spans[0].t.mid());
        if (mid.y - 5.0).abs() < 1e-9 {
            near += hidden_length(&bodies, l);
        } else if (mid.y - 7.0).abs() < 1e-9 {
            far += hidden_length(&bodies, l);
            assert!(visible_length(&bodies, l) == 0.0, "{l:?}");
        }
    }
    assert!((near - 1.0).abs() < 1e-12, "{near}");
    assert!((far - 16.0).abs() < 1e-12, "{far}");
    // The front box hides none of its own near edges (y = 0): its far ones (y = 2) lie behind it.
    let front_seen: f64 = d
        .lines
        .iter()
        .filter(|l| l.body == 0 && (point(&bodies, l, l.spans[0].t.mid()).y).abs() < 1e-9)
        .map(|l| hidden_length(&bodies, l))
        .sum();
    assert_eq!(front_seen, 0.0);
    // And in other views the slabs agree.
    for dir in [v(0.3, 1.0, -0.1), v(-0.4, 1.0, 0.2), v(0.0, 1.0, 0.7)] {
        let d = draw(&bodies, &view(dir));
        let sight = unit(dir);
        agrees(&bodies, &d, sight, |q| {
            box_hides(q, sight, [0.0, 0.0, 1.0], [3.0, 2.0, 2.0])
                || box_hides(q, sight, [1.0, 5.0, 0.0], [6.0, 7.0, 3.0])
        });
    }
}

// ---- a plate with round holes -----------------------------------------------------------------

/// Every hole of a plate hides the same part of its bottom circle. The bottom circle (radius
/// `r`, at the far face of a plate `t` thick) is seen where the ray towards the eye stays in
/// the hole to its top rim: with `s = t tan(tilt)` the shift of the rim across the image,
/// where `cos(phi - phi0) >= s / 2r`. So the seen arc is `2 r acos(s / 2r)` and the rest of the
/// circle is hidden.
#[test]
fn every_hole_of_a_plate_hides_the_same_part_of_its_bottom_circle() {
    let doc = Document::default();
    let (r, t) = (2.0, 3.0);
    let holes: Vec<Hole> = (0..6)
        .map(|k| Hole {
            centre: [8.0 + 12.0 * f64::from(k % 3), 8.0 + 12.0 * f64::from(k / 3)],
            radius: r,
        })
        .collect();
    let plate = made::plate(&Frame::WORLD, [36.0, 24.0], mm(t), &holes, &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD)];
    // Looking down, tilted by `tan` in a few azimuths: the shift s = t tan.
    for (az, tan) in [(0.3, 0.2), (1.9, 0.5), (-2.4, 0.9), (4.0, 1.2), (0.0, 0.05)] {
        let dir = v(tan * fmath::cos(az), tan * fmath::sin(az), -1.0);
        let d = draw(&bodies, &view(dir));
        let report = Report::of(&d);
        assert_eq!(
            (report.uncertain, report.pending_total()),
            (0, 0),
            "{report:?}"
        );
        assert_eq!(report.unsupported, 0);
        let s = t * tan;
        let seen = 2.0 * r * fmath::acos((s / (2.0 * r)).min(1.0));
        let bottoms: Vec<_> = edge_circles(&bodies, &d, 0)
            .into_iter()
            .filter(|(_, c)| {
                (c.radius().mm() - r).abs() < 1e-12 && c.frame().origin().z.abs() < 1e-12
            })
            .collect();
        assert_eq!(bottoms.len(), 6, "{dir:?}");
        for (l, c) in bottoms {
            let total = l.spans.iter().map(|x| x.t.length()).sum::<f64>() * c.radius().mm();
            assert!((total - TAU * r).abs() < 1e-9, "{total}");
            let hid = hidden_length(&bodies, l);
            let want = TAU * r - seen;
            // The cuts are at roots certified to the resolution (1e-5 mm), not to rounding: each of the
            // two ends of the seen arc may be a zone off.
            assert!(
                (hid - want).abs() < CUT_ERROR,
                "{dir:?}: hidden {hid}, closed form {want}: {l:?}"
            );
        }
    }
}

/// The plate's whole drawing agrees with slabs and the bore's quadratic: a point is hidden
/// when its ray meets the plate's material, which is the slab less the holes' cylinders.
#[test]
fn a_plate_with_holes_is_decided_everywhere() {
    let doc = Document::default();
    let (r, t) = (2.0, 3.0);
    let centres = [[8.0, 8.0], [20.0, 8.0], [8.0, 20.0]];
    let holes: Vec<Hole> = centres
        .iter()
        .map(|&centre| Hole { centre, radius: r })
        .collect();
    let plate = made::plate(&Frame::WORLD, [30.0, 30.0], mm(t), &holes, &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD)];
    for dir in [
        v(0.2, 0.3, -1.0),
        v(-1.0, -1.0, -1.0),
        v(1.0, -2.0, -0.7),
        v(0.3, 0.1, -1.0),
    ] {
        let d = draw(&bodies, &view(dir));
        let sight = unit(dir);
        // The bores' bottom rims lie on their walls: the closed-form test above judges those.
        let on_wall = |q: Point3| {
            centres
                .iter()
                .any(|c| (fmath::hypot(q.x - c[0], q.y - c[1]) - r).abs() < 1e-4)
        };
        agrees_except(&bodies, &d, sight, on_wall, |q| {
            // The material along the ray: the slab's interval less each bore's.
            let Some((s0, s1)) = box_span(q, sight, [0.0, 0.0, 0.0], [30.0, 30.0, t]) else {
                return false;
            };
            let (mut a, b) = (s0.max(0.0), s1);
            if b - a < 1e-7 {
                return false;
            }
            // Bores cut the interval; the material is what is left. Sample it finely: the
            // pieces are intervals with ends at the bores' roots.
            let mut cuts: Vec<(f64, f64)> = Vec::new();
            for c in &centres {
                let (ox, oy) = (q.x - c[0], q.y - c[1]);
                let (dx, dy) = (-sight.x, -sight.y);
                let aa = dx * dx + dy * dy;
                if aa < 1e-300 {
                    if ox * ox + oy * oy < r * r {
                        cuts.push((f64::NEG_INFINITY, f64::INFINITY));
                    }
                    continue;
                }
                let bb = ox * dx + oy * dy;
                let cc = ox * ox + oy * oy - r * r;
                let disc = bb * bb - aa * cc;
                if disc > 0.0 && 2.0 * disc.sqrt() / aa.sqrt() > 1e-6 {
                    cuts.push(((-bb - disc.sqrt()) / aa, (-bb + disc.sqrt()) / aa));
                }
            }
            cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
            for (lo, hi) in cuts {
                // Material shorter than the resolution is the boundary, not a thing in the way.
                if lo - a > 1e-4 {
                    return true;
                }
                a = a.max(hi);
            }
            b - a > 1e-4
        });
    }
}

// ---- a ball cut by a plane --------------------------------------------------------------------

/// The cut ball's spherical face is the sphere less the cap: `contains_uv` of the foot of a
/// point of the sphere says inside where the point is on the kept side of the cut and outside
/// on the cap. (A check of the builder and of the face's region, before any drawing.)
#[test]
fn the_cut_balls_face_is_the_sphere_less_the_cap() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let made = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc).unwrap();
    let face = made.body.face(made.faces.sphere).unwrap();
    let (mut checked, mut wrong) = (0, Vec::new());
    for dir in spread(600) {
        let q = p(0.0, 0.0, 0.0) + unit(dir) * r;
        if (q.y - cut).abs() < 1e-3 {
            continue;
        }
        let inv = face
            .surface()
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let Inversion::Inside(foot) = inv else {
            panic!("{q:?}: {inv:?}")
        };
        let got = face.contains_uv(foot.at);
        let want = if q.y < cut {
            UvSide::Inside
        } else {
            UvSide::Outside
        };
        checked += 1;
        // A point on the seam is within rounding of the face's boundary there.
        let on_seam = foot.at.x.abs() < 1e-9 || (foot.at.x - TAU).abs() < 1e-9;
        if got != Some(want) && !(on_seam && got == Some(UvSide::Near)) {
            wrong.push((q, foot.at, got));
        }
    }
    assert!(checked > 500);
    assert!(
        wrong.is_empty(),
        "{} of {checked}: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(8)]
    );
}

/// The ball's face has an inner loop (the cut) and a disc closes it: the body is a solid, its
/// silhouette is the great circle where it lies on the face, and every span agrees with the
/// ray test against the cut ball.
#[test]
fn a_sphere_with_an_inner_loop_keeps_its_interior_and_its_outline() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let made = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc).unwrap();
    let body = made.body;
    let bodies = [(&body, Frame::WORLD)];
    // A solid: inside at the centre, outside past the cut and far away.
    let stop = Stop::new();
    for (q, inside) in [
        (p(0.0, 0.0, 0.0), true),
        (p(0.0, 0.5, 0.0), true),
        (p(0.0, 2.0, 0.0), false),
        (p(0.0, -2.0, 0.0), true),
        (p(9.0, 0.0, 0.0), false),
    ] {
        let got = classify_point(&body, q, &mut Budget::unlimited(), &stop).unwrap();
        let solid = matches!(got, PointClass::In(r) if r != RegionId::OUTSIDE);
        assert_eq!(solid, inside, "{q:?}: {got:?}");
    }
    for dir in spread(40).into_iter().chain([
        v(0.0, -1.0, 0.0),
        v(0.0, 0.0, -1.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
    ]) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        let report = Report::of(&d);
        assert_eq!(report.uncertain, 0, "{sight:?}: {report:?}");
        assert_eq!(report.pending_total(), 0, "{sight:?}: {report:?}");
        // The cut circle itself is judged by the test after this one.
        let on_ring = |q: Point3| (q.y - cut).abs() < 1e-9;
        agrees_except(&bodies, &d, sight, on_ring, |q| {
            cut_ball_hides(q, sight, r, cut)
        });
        // Every drawn point of the sphere's silhouette is on the face: not beyond the cut.
        for l in silhouettes(&d) {
            for s in &l.spans {
                for k in 0..=10 {
                    let q = point(&bodies, l, s.t.min() + s.t.length() * f64::from(k) / 10.0);
                    assert!(q.y <= cut + 1e-9, "{sight:?}: {q:?}");
                }
            }
        }
    }
    // Seen down the z axis the silhouette is the great circle in the xy plane less its arc
    // beyond y = cut: it keeps R (pi + 2 asin(cut / R)).
    let d = draw(&bodies, &view(v(0.0, 0.0, -1.0)));
    let drawn: f64 = silhouettes(&d)
        .iter()
        .map(|l| l.spans.iter().map(|s| s.t.length()).sum::<f64>() * r)
        .sum();
    let want = r * (PI + 2.0 * fmath::asin(cut / r));
    assert!((drawn - want).abs() < 1e-9, "{drawn} against {want}");
}

// ---- a wire edge ------------------------------------------------------------------------------

/// An edge no face uses is drawn like any other: seen whole alone, and hidden behind a box
/// over exactly the box's image.
#[test]
fn an_edge_no_face_uses_is_drawn_like_any_other() {
    let doc = Document::default();
    let line = Curve::Line(scx_curve::Line::new(p(-2.0, 5.0, 1.0), v(1.0, 0.0, 0.0)).unwrap());
    let wire = made::wire(
        &line,
        scx_num::extent1d::Extent1d::new(0.0, 8.0).unwrap(),
        &doc,
    )
    .unwrap();
    let alone = [(&wire, Frame::WORLD)];
    let d = draw(&alone, &view(v(0.0, 1.0, 0.0)));
    assert_eq!(d.lines.len(), 1, "{d:#?}");
    assert!(matches!(d.lines[0].source, Source::Edge(_)));
    assert!((visible_length(&alone, &d.lines[0]) - 8.0).abs() < 1e-12);
    // Behind a box x 0..2 (the wire runs x -2..6 at y = 5, z = 1): hidden for x in 0..2.
    let (front, ff) = cuboid([0.0, 0.0, 0.0], [2.0, 2.0, 3.0]);
    let both = [(&front, ff), (&wire, Frame::WORLD)];
    let d = draw(&both, &view(v(0.0, 1.0, 0.0)));
    let l = d.lines.iter().find(|l| l.body == 1).unwrap();
    assert!((hidden_length(&both, l) - 2.0).abs() < 1e-12, "{l:?}");
    assert!((visible_length(&both, l) - 6.0).abs() < 1e-12, "{l:?}");
    // In front of it, nothing is hidden.
    let (back, fb) = cuboid([0.0, 8.0, 0.0], [2.0, 10.0, 3.0]);
    let both = [(&back, fb), (&wire, Frame::WORLD)];
    let d = draw(&both, &view(v(0.0, 1.0, 0.0)));
    let l = d.lines.iter().find(|l| l.body == 1).unwrap();
    assert_eq!(hidden_length(&both, l), 0.0);
    // Oblique, against slabs.
    for dir in [v(0.2, 1.0, -0.3), v(-0.5, 1.0, 0.2)] {
        let sight = unit(dir);
        let both = [(&front, ff), (&wire, Frame::WORLD)];
        let d = draw(&both, &view(dir));
        agrees(&both, &d, sight, |q| {
            box_hides(q, sight, [0.0, 0.0, 0.0], [2.0, 2.0, 3.0])
        });
    }
}

// ---- many placed bodies -------------------------------------------------------------------------

/// The world box of a block of `size` placed by `f` (a quarter turn about z at most).
fn world_box(size: [f64; 3], f: &Frame) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for k in 0..8 {
        let local = [
            if k & 1 == 0 { 0.0 } else { size[0] },
            if k & 2 == 0 { 0.0 } else { size[1] },
            if k & 4 == 0 { 0.0 } else { size[2] },
        ];
        let q = f.origin() + *f.x() * local[0] + *f.y() * local[1] + *f.z() * local[2];
        for (i, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    (lo, hi)
}

/// A few hundred placements of one block draw as one drawing, every span decided and agreeing
/// with the slabs of every placed box; permuting the placements moves only their own lines
/// (bit for bit), and removing one changes only the bodies on its row, the only ones that can
/// see it along this view.
#[test]
fn a_few_hundred_placements_draw_as_one() {
    let doc = Document::default();
    let size = [2.0, 1.0, 1.5];
    let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
    let (nx, ny) = (15, 15);
    let frames = made::grid(nx, ny, 3.0).unwrap();
    assert_eq!(frames.len(), 225);
    let bodies: Vec<(&Brep, Frame)> = frames.iter().map(|f| (&block, *f)).collect();
    // Along the grid's x axis, tilted down: a body can hide only others on its own row.
    let dir = v(1.0, 0.0, -0.4);
    let w = view(dir);
    let d = draw(&bodies, &w);
    let report = Report::of(&d);
    assert_eq!(
        (report.uncertain, report.pending_total(), report.unsupported),
        (0, 0, 0),
        "{report:?}"
    );
    assert!(report.hidden > 0 && report.visible > 0);
    let boxes: Vec<_> = frames.iter().map(|f| world_box(size, f)).collect();
    let sight = unit(dir);
    // Slabs of the row's boxes only, which is all that can hide a point of that row; the
    // truth for the whole scene is every box, checked on a sample of bodies.
    for line in d.lines.iter().filter(|l| l.body % 7 == 0) {
        for s in &line.spans {
            for k in 1..10 {
                let t = s.t.min() + s.t.length() * f64::from(k) / 10.0;
                let q = point(&bodies, line, t);
                let want = boxes.iter().any(|(lo, hi)| box_hides(q, sight, *lo, *hi));
                assert_eq!(
                    matches!(s.visibility, Visibility::Hidden { .. }),
                    want,
                    "body {}: {:?} at {t}: {line:?}",
                    line.body,
                    line.source
                );
            }
        }
    }
    // Permuted: the same drawing, line for line (cut positions to rounding: the two orders
    // meet the same pair of curves the other way round).
    let same_line = |a: &DrawnLine, b: &DrawnLine, what: &str| {
        let (ma, mb) = (merged(a), merged(b));
        assert_eq!(ma.len(), mb.len(), "{what}: {a:?} against {b:?}");
        for (x, y) in ma.iter().zip(&mb) {
            assert!(
                x.2 == y.2 && (x.0 - y.0).abs() < 1e-9 && (x.1 - y.1).abs() < 1e-9,
                "{what}: {x:?} against {y:?}"
            );
        }
    };
    let order: Vec<usize> = (0..bodies.len()).rev().collect();
    let turned: Vec<(&Brep, Frame)> = order.iter().map(|&i| bodies[i]).collect();
    let dp = draw(&turned, &w);
    assert_eq!(dp.lines.len(), d.lines.len());
    for line in &dp.lines {
        let original = order[line.body];
        let same: Vec<&DrawnLine> = d
            .lines
            .iter()
            .filter(|l| l.body == original && l.source == line.source)
            .collect();
        assert_eq!(same.len(), 1);
        same_line(same[0], line, &format!("permuted, body {original}"));
    }
    // Removed: the placement in the middle of row 7. Every body off that row draws as before.
    let gone = 7 * nx + 5;
    let fewer: Vec<(&Brep, Frame)> = bodies
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != gone)
        .map(|(_, b)| *b)
        .collect();
    let dr = draw(&fewer, &w);
    let mut compared = 0;
    for line in &dr.lines {
        let original = if line.body >= gone {
            line.body + 1
        } else {
            line.body
        };
        if original / nx == 7 {
            continue;
        }
        let same: Vec<&DrawnLine> = d
            .lines
            .iter()
            .filter(|l| l.body == original && l.source == line.source)
            .collect();
        assert_eq!(same.len(), 1);
        same_line(same[0], line, &format!("removed, body {original}"));
        compared += 1;
    }
    assert!(compared > 2000, "{compared}");
}

// ---- the named parts ----------------------------------------------------------------------------

/// Drawings are done on the named list: every part of it drawn in every view with no
/// `uncertain` span, the budget never short, and every body's faces supported. The torus waits
/// on step 5 for its contour's crossings; it is the one pending cause, and no part is
/// pending but where it names a torus.
#[test]
fn the_named_parts_draw_with_no_uncertain_span() {
    let mut worst: Vec<(String, Report)> = Vec::new();
    for part in common::primitives().into_iter().chain(common::booleans()) {
        let bodies = part.scene();
        let mut total = Report::default();
        // The Boolean results are large (a gear is thousands of spans): two views each.
        let dirs = common::views();
        let dirs = if part.bodies.len() == 1 && common::PRIMITIVES.contains(&part.name.as_str()) {
            dirs
        } else {
            vec![dirs[1], dirs[5]]
        };
        for dir in dirs {
            let d = draw(&bodies, &view(dir));
            let r = Report::of(&d);
            assert_eq!(r.uncertain, 0, "{}: {dir:?}: {r:?}", part.name);
            assert!(!r.exhausted, "{}: {dir:?}", part.name);
            total.add(&r);
        }
        worst.push((part.name, total));
    }
    for (name, r) in &worst {
        eprintln!(
            "{name}: lines {} spans {} visible {} hidden {} pending {:?} unsupported faces {}",
            r.lines, r.spans, r.visible, r.hidden, r.pending, r.unsupported
        );
    }
    // What is pending is step 5's, and named: a torus's contour, and the T-pipe's edges, which
    // are NURBS curves (the intersection of two cylinders of different radii) with no exact
    // image yet. Every other part has no pending span at all.
    let waits_on_step_five = |name: &str| name.contains("torus") || name == "tpipe";
    let offenders: Vec<_> = worst
        .iter()
        .filter(|(name, r)| {
            !waits_on_step_five(name) && (r.pending_total() > 0 || r.unsupported > 0)
        })
        .collect();
    assert!(offenders.is_empty(), "not done: {offenders:?}");
    for (name, r) in worst.iter().filter(|(name, _)| waits_on_step_five(name)) {
        let causes: Vec<&str> = r.pending.keys().map(String::as_str).collect();
        assert!(
            causes
                .iter()
                .all(|c| ["Curve", "TorusContour", "Outline"].contains(c)),
            "{name}: {causes:?}"
        );
    }
}

/// A budget that is not enough never gives a drawing with no `uncertain` span, so none means
/// decided: below the least complete budget every call refuses or has uncertain spans.
#[test]
fn a_short_budget_never_draws_complete() {
    let part = common::primitives()
        .into_iter()
        .find(|p| p.name == "plate with 6 holes")
        .unwrap();
    let bodies = part.scene();
    let w = view(v(0.3, 0.2, -1.0));
    let complete = |limit: u64| match draw_with(&bodies, &w, &settings_with(limit)) {
        Ok(d) => Report::of(&d).uncertain == 0 && d.exhausted.is_none(),
        Err(_) => false,
    };
    let mut hi = 1u64;
    while !complete(hi) {
        hi *= 2;
        assert!(hi < 1 << 40);
    }
    let mut lo = hi / 2;
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if complete(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let (mut refused, mut partial) = (0, 0);
    for limit in (0..hi).step_by(usize::try_from(hi / 400 + 1).unwrap()) {
        match draw_with(&bodies, &w, &settings_with(limit)) {
            Err(_) => refused += 1,
            Ok(d) => {
                assert!(
                    Report::of(&d).uncertain > 0 || d.exhausted.is_some(),
                    "{limit} of {hi}"
                );
                partial += 1;
            }
        }
    }
    eprintln!(
        "least complete budget {hi}: {refused} budgets below it refuse, {partial} draw with uncertain spans"
    );
    assert!(refused + partial > 0);
}

/// Drawing twice gives the same bits, the named parts included.
#[test]
fn the_named_parts_draw_the_same_bits_twice() {
    for part in common::primitives() {
        let bodies = part.scene();
        let w = view(v(1.0, -2.0, 0.5));
        assert_eq!(draw(&bodies, &w), draw(&bodies, &w), "{}", part.name);
    }
}

/// Where the cut circle's image touches the ball's outline (at the two points where the circle
/// meets the silhouette) the visibility of the circle changes, and the drawing cuts it at both
/// touches in every view, to the resolution: the seen length of the rim is its closed form.
/// The touch at the silhouette's end is not always found between the rounded images (they may
/// miss by a rounding), so the drawing cuts the rim where the silhouette's trim met it in closed
/// form (research 74 §55b).
#[test]
fn the_cut_balls_rim_is_cut_where_it_touches_the_outline() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let body = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc)
        .unwrap()
        .body;
    let bodies = [(&body, Frame::WORLD)];
    let rho = (r * r - cut * cut).sqrt();
    let (mut wrong, mut views, mut worst) = (Vec::new(), 0, 0.0_f64);
    for dir in spread(60) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        views += 1;
        // The rim, c + rho (cos th e1 + sin th e2) about c = (0, cut, 0) in the plane y = cut,
        // is hidden where the ray towards the eye enters the ball below the cut: where the
        // sight looks towards +y and the point is on the far half (q . sight > 0). So the
        // seen arc is where cos(th - phi) < k, k = -cut sight.y / (rho |sight across y|),
        // of length rho (2 pi - 2 acos k); with the sight towards -y the rim is seen whole.
        let across = fmath::hypot(sight.x, sight.z);
        let want = if sight.y <= 0.0 || across == 0.0 {
            TAU * rho
        } else {
            let k = -cut * sight.y / (rho * across);
            rho * (TAU - 2.0 * fmath::acos(k.clamp(-1.0, 1.0)))
        };
        let rims = edge_circles(&bodies, &d, 0);
        assert_eq!(rims.len(), 1, "{sight:?}");
        let seen = visible_length(&bodies, rims[0].0);
        // Seen edge on (sight.y = 0) the rim lies in the cut disc's own plane, which hides
        // its far half by the closed-face convention: no closed form to hold it to.
        if sight.y.abs() > 1e-9 {
            worst = worst.max((seen - want).abs());
        }
        let bad = d.lines.iter().any(|l| {
            l.spans.iter().any(|s| {
                (1..10).any(|k| {
                    let q = point(&bodies, l, s.t.min() + s.t.length() * f64::from(k) / 10.0);
                    (q.y - cut).abs() < 1e-9
                        && matches!(s.visibility, Visibility::Hidden { .. })
                            != cut_ball_hides(q, sight, r, cut)
                })
            })
        });
        if bad {
            wrong.push(sight);
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {views} views: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(3)]
    );
    assert!(worst < CUT_ERROR, "{worst}");
}

// ---- the shadow of an outline not known ---------------------------------------------------------

/// The pin's shadow cuts (`shadow_cuts`, `in_shadow`): a box's edge behind the T-pipe, whose
/// edges are NURBS curves with no exact image, waits on that outline only where it runs inside
/// the T-pipe's image box, and not where a known face hides it; outside the box it is decided.
#[test]
fn an_edge_waits_on_an_unknown_outline_only_inside_its_box() {
    use scx_num::vector3d::Axis;
    let pipe = common::booleans()
        .into_iter()
        .find(|n| n.name == "tpipe")
        .unwrap();
    let body = &pipe.bodies[0].0;
    let b = body.bounding_box().unwrap();
    let (x0, x1) = (b.min_at(Axis::X), b.max_at(Axis::X));
    let (y1, z) = (
        b.max_at(Axis::Y),
        0.5 * (b.min_at(Axis::Z) + b.max_at(Axis::Z)),
    );
    let (back, fb) = cuboid(
        [x0 - 10.0, y1 + 10.0, z - 0.05],
        [x1 + 10.0, y1 + 12.0, z + 0.05],
    );
    let bodies = [(body, Frame::WORLD), (&back, fb)];
    let d = draw(&bodies, &view(v(0.0, 1.0, 0.0)));
    assert_eq!(d.exhausted, None);
    let (mut outside, mut inside) = (0, 0);
    for l in d.lines.iter().filter(|l| l.body == 1) {
        // the box's edges on its near face (the far ones lie behind its own faces)
        if (point(&bodies, l, l.spans[0].t.mid()).y - (y1 + 10.0)).abs() > 1e-9 {
            continue;
        }
        for s in &l.spans {
            let x = point(&bodies, l, s.t.mid()).x;
            if x < x0 - 1e-3 || x > x1 + 1e-3 {
                outside += 1;
                assert_eq!(s.visibility, Visibility::Visible, "x {x}: {s:?}");
            } else {
                // inside the box a span is hidden by a known face (an outline can only hide
                // more) or waits on the outline: never left visible unchecked
                assert!(
                    matches!(
                        s.visibility,
                        Visibility::Hidden { .. }
                            | Visibility::Pending(scx_hlr::Pending::Outline { .. })
                    ),
                    "x {x}: {s:?}"
                );
                inside += 1;
            }
        }
    }
    assert!(outside > 0, "spans outside the box are decided");
    assert!(inside > 0, "spans inside the box are hidden or wait");
}
