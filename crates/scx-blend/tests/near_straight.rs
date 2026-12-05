// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers at near-straight turns (row `BL39`), against closed forms. The plate
//! is the pin's `shallow_corner_plate`: 2 thick, its top outline 50 along x and then 40
//! turning `kink` degrees (towards the plate for `convex`); both top edges are rounded `r = 1`
//! or chamfered 1. Truth:
//!
//! - the volume taken off is the sections' `90 a` corrected by the mitre's first moment,
//!   `± 2 m tan(kink / 2)` (`a = 1 − π/4`, `m = 5/6 − π/4` for the round; `1/2`, `1/6` for
//!   the chamfer);
//! - the mitre's rib ends where both blends' rails cross: on the top face at
//!   `v + r (n_a + n_b) / (1 + n_a · n_b)` (`n` each edge's normal into the top face), and on
//!   the plate's upright edge at `r` below the top (to 1e-9, or the rounding over the turn's
//!   sine where larger);
//! - the body passes the contract and no two faces cross (the room check stays clean); at the
//!   finest turns the intersector leaves the two rounds' faces, nearly tangent along their
//!   mitre, undecided, a pair that meets along an edge.
//!
//! The mitre is asked there (the pin's default turn). By default (row `PF505`) the rounds at a
//! turn away from the plate (their side edge concave) swing round it on the ball's horn torus
//! instead, which takes off `a kink x̄` (Pappus; `x̄ = (10 − 3π) / (3(4 − π))` the section's
//! centroid from the side edge), equal to the mitre's `2 m tan(kink / 2)` but for `m kink³ / 12`.
//!
//! Where the turn is so near straight that the mitre's place along the rounds is not
//! certified within the reach, the round is refused by name (`blend_near_straight`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Contacts, Undecided};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, atan, cos, hypot, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(pts: &[(f64, f64)], h: f64) -> Brep {
    let doc = Document::default();
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % pts.len()])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::extrude(
        &region,
        &frame,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The plate, shifted `dx` along x: the body, its two top edges, its volume, and the corner
/// vertex with the top edges' normals into the top face.
struct Plate {
    body: Brep,
    edges: Vec<EdgeId>,
    volume: f64,
    vertex: Point3,
    normals: [[f64; 2]; 2],
}

fn plate(kink: f64, convex: bool, dx: f64) -> Plate {
    let t = if convex { -kink } else { kink }.to_radians();
    let (c, s) = (cos(t), sin(t));
    let (u, n) = ([c, s], [s, -c]);
    let local = [
        (0.0, 0.0),
        (50.0, 0.0),
        (50.0 + 40.0 * u[0], 40.0 * u[1]),
        (50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]),
        (0.0, -30.0),
    ];
    let area: f64 = (0..local.len())
        .map(|i| {
            let (a, b) = (local[i], local[(i + 1) % local.len()]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
        / 2.0;
    let p: Vec<(f64, f64)> = local.iter().map(|q| (q.0 + dx, q.1)).collect();
    let body = prism(&p, 2.0);
    let at = [
        Point3::new(dx + 25.0, 0.0, 2.0),
        Point3::new(dx + 50.0 + 20.0 * u[0], 20.0 * u[1], 2.0),
    ];
    let edges = at.iter().map(|q| edge_at(&body, *q)).collect();
    Plate {
        body,
        edges,
        volume: area * 2.0,
        vertex: Point3::new(dx + 50.0, 0.0, 2.0),
        normals: [[0.0, -1.0], n],
    }
}

/// The line edge whose midpoint is `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
            let mid = p0 + (p1 - p0) * 0.5;
            (mid - q).length() < 1e-6
        })
        .unwrap()
        .id()
}

fn ask(edges: &[EdgeId], round: bool) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: if round {
            Size::Radius(mm(1.0))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(1.0)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

/// The blend, checked against the contract and for crossing faces when built.
fn run(p: &Plate, round: bool, turn: TurnChoice) -> Result<Brep, InsertError> {
    checked(&p.body, ask(&p.edges, round), turn)
}

/// `ask` on `body`, checked against the contract and for crossing faces when built.
fn checked(body: &Brep, ask: BlendAsk, turn: TurnChoice) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(
        body,
        &[ask],
        &BlendOptions {
            turn,
            ..BlendOptions::default()
        },
        &mut cx,
    )?
    .done
    .body;
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    let f = scx_check::faces_cross(&out, &mut cx).unwrap();
    // no crossing; the intersector may leave undecided only two faces that meet along an
    // edge (the rounds' faces along their mitre at the finest turns, nearly tangent there):
    // the pairs the room check skips as meeting by construction
    assert!(f.list.is_empty(), "{f:?}");
    for u in &f.undecided {
        let Undecided::SsiRefused { a, b, .. } = u else {
            panic!("{u:?}")
        };
        let edges = |x| {
            out.face(x)
                .unwrap()
                .uses()
                .map(|u| u.edge().id())
                .collect::<Vec<_>>()
        };
        let (ea, eb) = (edges(*a), edges(*b));
        assert!(ea.iter().any(|e| eb.contains(e)), "{u:?}");
    }
    Ok(out)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The distance from `q` to the body's nearest vertex.
fn nearest_vertex(b: &Brep, q: Point3) -> f64 {
    b.vertices()
        .map(|v| (v.point() - q).length())
        .fold(f64::INFINITY, f64::min)
}

/// The kinks (degrees) of the pin's
/// `blends_turn_round_a_corner_a_ten_thousandth_of_a_degree_off_straight` and
/// `blends_join_at_a_near_straight_corner_only_within_the_vertex_check`, and two finer still;
/// 0.35 and 0.375 are `a_near_straight_corner_joins_only_below_the_intersection_tolerance`'s
/// convex pair, where the pin's over-side bound (#13911, `blend_corner::join_gap`) joins and
/// then turns: scx mitres both, exactly.
const KINKS: [f64; 15] = [
    3e-7, 1e-6, 1e-5, 5e-5, 1e-4, 2e-4, 3e-4, 1e-3, 1.14e-3, 1.15e-3, 1.5e-3, 2e-3, 1e-2, 0.35,
    0.375,
];

#[test]
fn rounds_and_chamfers_mitre_at_near_straight_turns() {
    for kink in KINKS {
        for convex in [true, false] {
            for round in [true, false] {
                let tag = format!("kink {kink} convex {convex} round {round}");
                let p = plate(kink, convex, 0.0);
                let b = run(&p, round, TurnChoice::Mitre).unwrap_or_else(|e| panic!("{tag}: {e}"));
                let (a, m) = if round {
                    (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0)
                } else {
                    (0.5, 1.0 / 6.0)
                };
                let corner = 2.0 * m * tan(kink.to_radians() / 2.0);
                let want = 90.0 * a + if convex { -corner } else { corner };
                let off = p.volume - vol(&b);
                assert!(
                    (off - want).abs() <= 1e-11 * want,
                    "{tag}: off {off}, want {want}"
                );
                // the rib's ends: on the top face where both top rails cross, and on the
                // upright edge `r` below the top; to 1e-9, or to the rounding over the sine
                // of the turn where that is larger (the meet's conditioning along the axes)
                let tol = 1e-9_f64.max(1e-15 / sin(kink.to_radians()));
                let [na, nb] = p.normals;
                let k = 1.0 / (1.0 + na[0] * nb[0] + na[1] * nb[1]);
                let top = p.vertex + Vec3::new((na[0] + nb[0]) * k, (na[1] + nb[1]) * k, 0.0);
                let side = p.vertex + Vec3::new(0.0, 0.0, -1.0);
                for q in [top, side] {
                    let d = nearest_vertex(&b, q);
                    assert!(d <= tol, "{tag}: no vertex at {q:?} ({d})");
                }
            }
        }
    }
}

/// The default turn, for rounds about a concave side edge: the ball's corner, to the torus's
/// volume. The torus is built where its arc across the turn, `r sin(kink)`, is wider than the
/// section tolerance (2e-5: from 1.15e-3 degrees); within it the two meridians are one rib
/// and the turn is the mitre, refused for the torus before the blend is built
/// (`SweptRefusal::NearStraight`).
#[test]
fn rounds_swing_on_the_ball_at_near_straight_concave_turns_by_default() {
    let x = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let a = 1.0 - PI / 4.0;
    // either side of the torus's bound, and the replay's finest turn
    for kink in [1e-5, 1e-3, 1.14e-3, 1.15e-3, 1e-2] {
        let p = plate(kink, false, 0.0);
        let b = run(&p, true, TurnChoice::default()).unwrap_or_else(|e| panic!("kink {kink}: {e}"));
        let want = 90.0 * a + a * kink.to_radians() * x;
        let off = p.volume - vol(&b);
        assert!(
            (off - want).abs() <= 1e-11 * want,
            "kink {kink}: off {off}, want {want}"
        );
        let torus = b.faces().any(|f| matches!(f.surface(), Surface::Torus(_)));
        assert_eq!(torus, sin(kink.to_radians()) > 2e-5, "kink {kink}");
    }
}

/// Far from the origin the rounding of the coordinates grows: at `x = 1e5` a turn of 1e-5
/// degrees can no longer place the mitre within the reach, and the round is refused by name
/// with the bound that refused it; a turn a hundred times larger there builds.
#[test]
fn a_turn_too_near_straight_to_place_is_refused_by_name() {
    for convex in [true, false] {
        let p = plate(1e-5, convex, 1e5);
        let e = run(&p, true, TurnChoice::default()).expect_err("built");
        assert_eq!(e.name(), "blend_near_straight", "{e}");
        assert_eq!(e.kind(), ErrorKind::Refused);
        let InsertError::NearStraight { sine, drift, .. } = e else {
            unreachable!()
        };
        let want = sin(1e-5_f64.to_radians());
        assert!(
            (sine - want).abs() <= 1e-3 * want,
            "sine {sine}, want {want}"
        );
        assert!(drift > 2e-5, "drift {drift}");
        let p = plate(1e-3, convex, 1e5);
        run(&p, true, TurnChoice::default())
            .unwrap_or_else(|e| panic!("1e-3 at 1e5 (convex {convex}): {e}"));
    }
}

/// A crease the pin refuses as tangent (its `CREASE_ANGLE`: faces within 89.5 degrees of
/// binormal to normal, so turning under half a degree) is rounded here, against truth. The
/// prism's upright edge at `(10, 0)` joins two side planes turning `turn` degrees (convex);
/// it is rounded `r = 1000`. Truth: the round is the cylinder tangent to both planes, so its
/// rails are the upright lines `r tan(turn / 2)` from the edge along each plane (their ends
/// to 1e-9), and it takes off `h r^2 (tan(turn / 2) - turn / 2)`, the section between the
/// two tangents and the arc, times the height.
#[test]
fn rounds_a_crease_the_pin_refuses_as_tangent() {
    let (r, h) = (1000.0, 1.0);
    for turn in [0.3_f64, 0.1] {
        let t = turn.to_radians();
        let (c, s) = (cos(t), sin(t));
        let p2 = (10.0 + 10.0 * c, 10.0 * s);
        let pts = [
            (0.0, 0.0),
            (10.0, 0.0),
            p2,
            (p2.0 - 5.0 * s, p2.1 + 5.0 * c),
            (0.0, 5.0),
        ];
        let area: f64 = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum::<f64>()
            / 2.0;
        let body = prism(&pts, h);
        let edge = edge_at(&body, Point3::new(10.0, 0.0, h / 2.0));
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let b = checked(&body, ask, TurnChoice::default())
            .unwrap_or_else(|e| panic!("turn {turn}: {e}"));
        let d = r * tan(t / 2.0);
        for z in [0.0, h] {
            for q in [
                Point3::new(10.0 - d, 0.0, z),
                Point3::new(10.0 + d * c, d * s, z),
            ] {
                let off = nearest_vertex(&b, q);
                assert!(off <= 1e-9, "turn {turn}: no rail end at {q:?} ({off})");
            }
        }
        let want = h * r * r * (tan(t / 2.0) - t / 2.0);
        let off = area * h - vol(&b);
        assert!(
            (off - want).abs() <= 1e-6 * want,
            "turn {turn}: off {off}, want {want}"
        );
    }
}

/// The plate of [`plate`] drafted (the pin's `drafted_plate`): its outline at `z = 0`, the
/// body running 2 down to `z = -2`, its walls leaning in 30 degrees, so they meet the top
/// cap at 60 degrees and the bottom cap at 120. The two edges at `z` leaving the kink's
/// vertex, the vertex, and the edges' unit normals into the cap there.
fn drafted_plate(kink: f64, convex: bool, z: f64) -> (Brep, [EdgeId; 2], Point3, [[f64; 2]; 2]) {
    let t = if convex { -kink } else { kink }.to_radians();
    let (c, s) = (cos(t), sin(t));
    let (u, n) = ([c, s], [s, -c]);
    // the outline counterclockwise from above (the plate's runs clockwise)
    let mut top = vec![
        [0.0, 0.0],
        [50.0, 0.0],
        [50.0 + 40.0 * u[0], 40.0 * u[1]],
        [50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]],
        [0.0, -30.0],
    ];
    top.reverse();
    let k = top.len();
    // each edge's unit normal into the outline (left of a counterclockwise run)
    let inward: Vec<[f64; 2]> = (0..k)
        .map(|i| {
            let (a, b) = (top[i], top[(i + 1) % k]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l = hypot(dx, dy);
            [-dy / l, dx / l]
        })
        .collect();
    // the bottom outline: every edge moved in by 2 tan 30
    let h = 2.0 * tan(30.0_f64.to_radians());
    let bottom: Vec<[f64; 2]> = (0..k)
        .map(|i| {
            let (na, nb) = (inward[(i + k - 1) % k], inward[i]);
            let m = h / (1.0 + na[0] * nb[0] + na[1] * nb[1]);
            [
                top[i][0] + (na[0] + nb[0]) * m,
                top[i][1] + (na[1] + nb[1]) * m,
            ]
        })
        .collect();
    let corners: Vec<Point3> = top
        .iter()
        .map(|q| Point3::new(q[0], q[1], 0.0))
        .chain(bottom.iter().map(|q| Point3::new(q[0], q[1], -2.0)))
        .collect();
    let mut rings = vec![(0..k).collect::<Vec<_>>(), (k..2 * k).rev().collect()];
    for i in 0..k {
        let j = (i + 1) % k;
        rings.push(vec![i, i + k, j + k, j]);
    }
    let doc = Document::default();
    let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the kink's vertex is the outline's fourth point (index 3 once reversed)
    let ring = if z == 0.0 { &top } else { &bottom };
    let v = ring[3];
    let mid = |q: [f64; 2]| Point3::new((v[0] + q[0]) / 2.0, (v[1] + q[1]) / 2.0, z);
    let edges = [edge_at(&body, mid(ring[2])), edge_at(&body, mid(ring[4]))];
    (
        body,
        edges,
        Point3::new(v[0], v[1], z),
        [inward[2], inward[3]],
    )
}

/// The pin's `a_near_straight_corner_s_join_holds_on_acute_and_obtuse_wedges` (#16627) and
/// its over-side bound (#13911, `blend_corner::join_gap`): rounds r 1 on the drafted plate's
/// edges at a kink of 0.97 and 1.03 times the angle where the pin's shared section stands the
/// intersection tolerance off. The pin joins below it and turns above; scx turns at both, an
/// exact mitre, so no gap bound is read (the module docs of `plan`). Truth: the rails on the
/// cap are the edges moved the ball's reach `r cot(w / 2)` into it (`sqrt 3` on the 60 degree
/// wedge at the top, `1 / sqrt 3` on the 120 degree one at the bottom), so the mitre's rib
/// ends where they cross, `v + d (n_a + n_b) / (1 + n_a . n_b)`.
#[test]
fn rounds_mitre_at_near_straight_turns_on_drafted_walls() {
    let (c, s) = (cos(30.0_f64.to_radians()), sin(30.0_f64.to_radians()));
    let a_max = 2.0 * atan(2e-5_f64 / 2.0);
    let k_max = acos((cos(a_max) - s * s) / (c * c)).to_degrees();
    for (z, reach) in [(0.0, 3.0_f64.sqrt()), (-2.0, 1.0 / 3.0_f64.sqrt())] {
        for f in [0.97, 1.03] {
            for convex in [false, true] {
                let kink = f * k_max;
                let tag = format!("z {z}, kink {kink} (convex {convex})");
                let (body, edges, v, [na, nb]) = drafted_plate(kink, convex, z);
                let b = checked(&body, ask(&edges, true), TurnChoice::Mitre)
                    .unwrap_or_else(|e| panic!("{tag}: {e}"));
                let m = reach / (1.0 + na[0] * nb[0] + na[1] * nb[1]);
                let q = v + Vec3::new((na[0] + nb[0]) * m, (na[1] + nb[1]) * m, 0.0);
                let tol = 1e-9_f64.max(1e-15 / sin(kink.to_radians()));
                let d = nearest_vertex(&b, q);
                assert!(d <= tol, "{tag}: no vertex at {q:?} ({d})");
            }
        }
    }
}

/// The pin's `a_variable_radius_round_takes_only_the_first_order_join_bound` (#13911): on
/// the plate's convex corner 0.35 degrees off straight the pin joins rounds r 1 by its
/// over-side bound, and calls the corner of rounds by a cubic law whose control radii are all
/// 1 the Turn (its bound takes no varying offset). scx reads no gap bound: each top edge
/// rounded by that law (a cross-section law of four values 1 from the edge's start) is the
/// Turn too, the mitre, which scx takes through the setback route and refuses by name there,
/// a round's size not one radius. The pin's own build of that Turn fails as well (its
/// `find_fillet_brep_edge`, probed on the pin 12-05), so neither builds it.
#[test]
fn a_constant_law_round_at_a_near_straight_corner_is_refused_like_the_pin() {
    use scx_blend::{CornerEvent, EdgeLaw, SetbackWhy, TurnKind};
    use scx_surface::blend::{LawRound, Measure};
    let p = plate(0.35, true, 0.0);
    let asks: Vec<BlendAsk> = p
        .edges
        .iter()
        .map(|&e| {
            let from = p.body.edge(e).unwrap().start().id();
            let law =
                EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &[mm(1.0); 4], from).unwrap();
            BlendAsk {
                edges: vec![e],
                size: Size::law(law),
                section: Section::Circle,
            }
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = blend_with(&p.body, &asks, &BlendOptions::default(), &mut cx).expect_err("built");
    assert!(
        matches!(
            e,
            InsertError::ViaSetback {
                event: CornerEvent::Turn(TurnKind::Mitre),
                why: SetbackWhy::SizeNotRadius,
                ..
            }
        ),
        "{e:?}"
    );
}
