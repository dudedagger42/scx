// Written for solidcorex. Apache-2.0.
//! The pin's own blend tests (research 81 §58, row `PR3`) replayed through `scx_blend::blend_with`:
//! the files `solidcore-ops/tests/blend.rs`, `tangent_rollover.rs`, and `solidcore/tests/`
//! `wr697_ball_corner.rs`, `blend_bead_section.rs` and the like, beyond what `t_fillets` runs.
//!
//! **What a case is.** One pin test (or one row of a loop in a test), named
//! `<file>::<test>[#<row>]`. Its input is built in scx with the constructors scx has
//! (`scx_make` and `scx_boolean`), its edges and vertices are found by position as the pin's
//! `edge_at` does, the blend is asked, and the result is judged against the test's closed form
//! (a volume or a section area times a length): the closed form is the truth, never the pin's
//! number. Each case writes one line of `blend_replay_count.txt`:
//!
//! - `built truth`: built, the contract holds, the volume meets the closed form;
//! - `built sampled owed=<Kind>`: the same, by a ported method scx has not certified
//!   (`Basis::Sampled`, 04 §1 12-01), ranked below `built truth`; off the closed form it lands
//!   `differs` like any build;
//! - `refused <name>`: refused by a stable error name (a pass where the pin's test asks for a
//!   refusal);
//! - `unsupported <what>`: an input constructor or an option scx does not have, or a blend scx
//!   names unsupported;
//! - `differs <what> <relative error>`: built, but off the closed form (or the contract).
//!
//! **The gate.** The test fails when a case's line differs from the file's: it lands lower
//! than the file records (built, refused, unsupported, differs, in that order), or higher, or
//! at the same rank by another name (a rise is re-blessed, so the file is never stale and a
//! later fall back to the old rank is caught); and when a recorded case is missing, or a
//! built case fails its truth. `SCX_BLESS_BLEND_REPLAY=1` rewrites the file. `SCX_BLEND_REPLAY_ONLY=text`
//! runs the cases whose ids hold `text`.
//!
//! This is the first slice of the pin's blend tests: the rest are listed in research 81 §60.

// The closed-form oracles use the standard trigonometry: they are the test's own arithmetic,
// not scx geometry.
#![allow(clippy::disallowed_methods)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, InsertError, SetBack, Size, edge_faces_along,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

use super::{boundaries, sampled};

const BLESS: &str = "SCX_BLESS_BLEND_REPLAY";
const COUNT: &str = include_str!("blend_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/blend_replay_count.txt"
);
/// The work one scx blend may spend: deterministic and far above what a built case spends.
const BUDGET: u64 = 1_000_000_000;
/// The relative accuracy the volumes are asked for.
const ACCURACY: f64 = 1e-10;

// ---------------------------------------------------------------------------------------
// Outcomes

#[derive(Clone, Debug, PartialEq)]
enum Out {
    BuiltTruth,
    /// Built by a ported method scx has not certified (`Basis::Sampled`, 04 §1 12-01), and
    /// meeting the closed form.
    BuiltSampled(Owed),
    Refused(String),
    Unsupported(String),
    Differs(String),
}

impl Out {
    fn rank(&self) -> u8 {
        match self {
            Self::BuiltTruth => 4,
            Self::BuiltSampled(_) => 3,
            Self::Refused(_) => 2,
            Self::Unsupported(_) => 1,
            Self::Differs(_) => 0,
        }
    }

    fn line(&self) -> String {
        match self {
            Self::BuiltTruth => "built truth -".to_owned(),
            Self::BuiltSampled(o) => format!("built {}", sampled::words(*o)),
            Self::Refused(w) => format!("refused {w}"),
            Self::Unsupported(w) => format!("unsupported {w}"),
            Self::Differs(w) => format!("differs {w}"),
        }
    }
}

/// What a case builds and what the pin's test expects of it.
enum Want {
    /// A volume and its relative tolerance.
    Volume(f64, f64),
    /// The test expects a refusal.
    Refusal,
}

/// A case: its id and how it runs.
struct Case {
    id: String,
    run: Box<dyn Fn() -> Out + Send + Sync>,
}

// ---------------------------------------------------------------------------------------
// Building

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The box from `lo` of size `d`.
fn bx(lo: [f64; 3], d: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(lo[0], lo[1], lo[2]),
        [mm(d[0]), mm(d[1]), mm(d[2])],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cyl(base: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &frame(base[0], base[1], base[2]),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The prism of a polygon in the plane `z = z0`, `h` tall.
fn prism(pts: &[(f64, f64)], z0: f64, h: f64) -> Brep {
    let doc = Document::default();
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % pts.len()])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &frame(0.0, 0.0, z0),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

/// The distance from `p` to the edge's curve.
pub(crate) fn edge_distance(body: &Brep, e: EdgeId, p: Point3) -> f64 {
    let Some(edge) = body.edge(e) else {
        return f64::INFINITY;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return f64::INFINITY;
    };
    let (a, b) = (interval.min(), interval.max());
    let d = |t: f64| (curve.point(t) - p).length();
    let n = 256;
    let mut best = (f64::INFINITY, 0);
    for k in 0..=n {
        let v = d(a + (b - a) * f64::from(k) / f64::from(n));
        if v < best.0 {
            best = (v, k);
        }
    }
    let w = (b - a) / f64::from(n);
    let (mut lo, mut hi) = (
        (a + w * f64::from(best.1 - 1)).max(a),
        (a + w * f64::from(best.1 + 1)).min(b),
    );
    for _ in 0..100 {
        let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(m1) < d(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    d((lo + hi) / 2.0)
}

/// The edge through `p`, as the pin's `edge_at`: the nearest edge that passes within its own
/// stated accuracy of `p` (its recorded one, or the body's resolution where none is recorded).
/// A proved curve may stand off the exact point it stands for by that much.
fn edge_at(body: &Brep, p: [f64; 3]) -> Result<EdgeId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    let zone = body.resolution().zone().mm();
    body.edges()
        .filter_map(|e| {
            let d = edge_distance(body, e.id(), q);
            let acc = e.accuracy().map_or(zone, |r| r.acc.length().mm());
            (d <= acc).then_some((d, e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, e)| e)
        .ok_or_else(|| Out::Unsupported(format!("no edge at {p:?}")))
}

/// The edge nearest `p` within 0.5, as the pin tests pick (`pick` in its blend regressions):
/// for points copied from a golden run, which lie a little off the edge they mean (the r2 chain
/// of ladder 021: 0.1 and 1e-3 away).
fn edge_near(body: &Brep, p: [f64; 3]) -> Result<EdgeId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    body.edges()
        .map(|e| (edge_distance(body, e.id(), q), e.id()))
        .filter(|(d, _)| *d < 0.5)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, e)| e)
        .ok_or_else(|| Out::Unsupported(format!("no edge near {p:?}")))
}

fn vertex_at(body: &Brep, p: [f64; 3]) -> Result<VertexId, Out> {
    let q = Point3::new(p[0], p[1], p[2]);
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .map(|v| v.id())
        .ok_or_else(|| Out::Unsupported(format!("no vertex at {p:?}")))
}

fn edges_at(body: &Brep, ps: &[[f64; 3]]) -> Result<Vec<EdgeId>, Out> {
    ps.iter().map(|p| edge_at(body, *p)).collect()
}

// ---------------------------------------------------------------------------------------
// Asking

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn chord(edges: &[EdgeId], w: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::ChordWidth(mm(w)),
        section: Section::Circle,
    }
}

fn curvature(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    }
}

/// A chamfer of two distances (or a distance and an angle) whose first leg runs along the face
/// `edge_faces_along` takes for `dir`.
fn chamfer_facing(
    body: &Brep,
    e: EdgeId,
    d: f64,
    second: Second,
    dir: [f64; 3],
) -> Result<BlendAsk, Out> {
    let pair = edge_faces_along(
        body,
        e,
        Vec3::new(dir[0], dir[1], dir[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|w| Out::Refused(format!("edge_faces_along {}", w.name())))?;
    let along = if pair[0].1 >= pair[1].1 {
        pair[0].0
    } else {
        pair[1].0
    };
    let chamfer = match second {
        Second::Distance(s) => Chamfer::Distances {
            first: mm(d),
            second: mm(s),
            along,
        },
        Second::Angle(a) => Chamfer::DistanceAngle {
            distance: mm(d),
            angle: a,
            along,
        },
    };
    Ok(BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(chamfer),
        section: Section::Chord,
    })
}

#[derive(Clone, Copy)]
enum Second {
    Distance(f64),
    Angle(f64),
}

fn set_back(body: &Brep, edges: &[EdgeId], v: VertexId, d: f64) -> Vec<SetBack> {
    edges
        .iter()
        .filter(|e| body.edge(**e).is_some_and(|x| x.ends().contains(&v)))
        .map(|e| SetBack {
            edge: *e,
            vertex: Some(v),
            distance: mm(d),
        })
        .collect()
}

/// A radius law from the end nearest `from`, as `fillet_variable` takes it: the pin's
/// variable round is the envelope of the balls ([`LawRound::RollingBall`]).
fn law(radii: &[f64], from: VertexId) -> Result<Size, Out> {
    let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, from)
        .map(Size::law)
        .map_err(|w| Out::Refused(format!("law {w}")))
}

// ---------------------------------------------------------------------------------------
// Running

fn landed(e: &InsertError) -> Out {
    use scx_blend::PlanError;
    // a two-end-face pass's refusal (row BL14h) lands as its own cause
    if let InsertError::EndFaces { cause, .. } = e {
        return landed(cause);
    }
    let detail = match e {
        InsertError::Plan(PlanError::Trace { cause, .. } | PlanError::Read { cause, .. }) => {
            format!(" {}", cause.name())
        }
        InsertError::Corner { kind, .. } => format!(" {kind:?}"),
        InsertError::Unrolled { why, .. } => format!(
            " {}",
            format!("{why:?}")
                .split([' ', '{', '('])
                .next()
                .unwrap_or("")
        ),
        _ => String::new(),
    };
    let named = match e.row() {
        Some(r) => format!("{r}: {}{detail}", e.name()),
        None => format!("{}{detail}", e.name()),
    };
    let named = named.replace(' ', "_");
    match e {
        InsertError::ViaSetback { why, .. } => Out::Unsupported(format!("setback_{why:?}")),
        _ => match e.kind() {
            ErrorKind::Unsupported => Out::Unsupported(named),
            ErrorKind::Refused => Out::Refused(named),
            _ => Out::Differs(format!("failed {named}")),
        },
    }
}

fn scx_volume(b: &Brep) -> Result<f64, String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?;
    match scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(e) => Ok(e.value),
        Err(_) => {
            let enc = scx_mass::enclose_net_volume(b, 1e-3, &mut Budget::unlimited(), &Stop::new())
                .map_err(|e| e.to_string())?;
            Ok(0.5 * (enc.lo + enc.hi))
        }
    }
}

/// The blend of `body`, judged against `want`.
fn blend(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions, want: &Want) -> Out {
    match blend_body(body, asks, opts) {
        Ok(b) => judge(&b, want),
        Err(Err(o)) => match (want, o) {
            (Want::Refusal, Out::Refused(w)) => Out::Refused(w),
            (_, o) => o,
        },
        Err(Ok(e)) => match (want, landed(&e)) {
            (_, o @ (Out::Refused(_) | Out::Unsupported(_))) => o,
            (_, o) => o,
        },
    }
}

/// The blended body, or why not (`Err(Ok(_))`: the blend's own error; `Err(Err(_))`: scx's
/// harness).
fn blend_body(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Result<Brep, Result<InsertError, Out>> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, opts, &mut cx)
        .map(|b| b.done.body)
        .map_err(Ok)
}

/// A built body against the case's truth and the contract.
fn judge(b: &Brep, want: &Want) -> Out {
    boundaries::look(b);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if let Err(e) = scx_check::contract(b, &mut cx, scx_check::Contacts::Refused) {
        return Out::Differs(format!("contract {e:?}").replace(' ', "_"));
    }
    match want {
        Want::Refusal => Out::Differs("built_where_the_pin_refuses".to_owned()),
        Want::Volume(v, tol) => match scx_volume(b) {
            Ok(got) => {
                let rel = (got - v).abs() / v.abs().max(1.0);
                if rel <= *tol {
                    sampled::owed(b).map_or(Out::BuiltTruth, Out::BuiltSampled)
                } else {
                    Out::Differs(format!("volume {rel:.1e}"))
                }
            }
            Err(e) => Out::Differs(format!("volume? {e}").replace(' ', "_")),
        },
    }
}

/// `f`'s outcome, a panic landing as a defect.
fn guarded(f: impl FnOnce() -> Out) -> Out {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(o) => o,
        Err(_) => Out::Differs("panic".to_owned()),
    }
}

/// `Ok` runs, `Err` is the case's outcome.
fn go(f: impl FnOnce() -> Result<Out, Out>) -> Out {
    f().unwrap_or_else(|o| o)
}

fn case(cs: &mut Vec<Case>, id: impl Into<String>, f: impl Fn() -> Out + Send + Sync + 'static) {
    cs.push(Case {
        id: id.into(),
        run: Box::new(f),
    });
}

// ---------------------------------------------------------------------------------------
// The cases

const ABC: f64 = 6000.0;

/// The 30 x 20 x 10 block at the origin.
fn block() -> Brep {
    bx([0.0; 3], [30.0, 20.0, 10.0])
}

/// A block's rounded edge removes `(1 - pi/4) r^2` per unit length.
fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

fn blend_rs(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    // rounds_and_chamfers_take_their_closed_forms
    let top_front = [15.0, 0.0, 10.0];
    for (row, tol) in [
        ("round", 1e-9),
        ("chamfer", 1e-9),
        ("chord", 1e-8),
        ("curvature", 1e-6),
    ] {
        case(
            cs,
            format!("{f}::rounds_and_chamfers_take_their_closed_forms#{row}"),
            move || {
                go(|| {
                    let b = block();
                    let e = edge_at(&b, top_front)?;
                    let (ask, truth) = match row {
                        "round" => (round(&[e], 2.0), ABC - spandrel(2.0) * 30.0),
                        "chamfer" => (chamfer(&[e], 2.0), ABC - 2.0 * 30.0),
                        "chord" => (
                            chord(&[e], 2.0 * 2.0_f64.sqrt()),
                            ABC - spandrel(2.0) * 30.0,
                        ),
                        _ => (curvature(&[e], 2.0), ABC - spandrel(2.0) * 30.0),
                    };
                    Ok(blend(
                        &b,
                        &[ask],
                        &BlendOptions::default(),
                        &Want::Volume(truth, tol),
                    ))
                })
            },
        );
    }

    // a_block_s_rounds_between_planes_take_their_closed_forms
    let r = 2.0;
    let corner = 1.0 - PI / 6.0;
    let id = format!("{f}::a_block_s_rounds_between_planes_take_their_closed_forms");
    case(cs, format!("{id}#one_edge"), move || {
        go(|| {
            let b = block();
            let e = edge_at(&b, top_front)?;
            Ok(blend(
                &b,
                &[round(&[e], r)],
                &BlendOptions::default(),
                &Want::Volume(ABC - spandrel(r) * 30.0, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#every_edge"), move || {
        go(|| {
            let (a, bb, c) = (30.0, 20.0, 10.0);
            let b = block();
            let mut picks = Vec::new();
            for y in [0.0, bb] {
                for z in [0.0, c] {
                    picks.push([a / 2.0, y, z]);
                }
            }
            for x in [0.0, a] {
                for z in [0.0, c] {
                    picks.push([x, bb / 2.0, z]);
                }
                for y in [0.0, bb] {
                    picks.push([x, y, c / 2.0]);
                }
            }
            let es = edges_at(&b, &picks)?;
            let lengths = 4.0 * (a + bb + c - 6.0 * r);
            let want = ABC - spandrel(r) * lengths - 8.0 * corner * r * r * r;
            Ok(blend(
                &b,
                &[round(&es, r)],
                &BlendOptions::default(),
                &Want::Volume(want, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#concave_edge_of_an_l"), move || {
        go(|| {
            let ell = minus(
                &bx([0.0; 3], [40.0, 30.0, 20.0]),
                &bx([20.0, 15.0, -1.0], [21.0, 16.0, 22.0]),
            );
            let e = edge_at(&ell, [20.0, 15.0, 10.0])?;
            Ok(blend(
                &ell,
                &[round(&[e], r)],
                &BlendOptions::default(),
                &Want::Volume(18000.0 + spandrel(r) * 20.0, 1e-9),
            ))
        })
    });

    // three_rounds_meet_at_a_corner_filled_set_back_or_open (the ball corner)
    let id = format!("{f}::three_rounds_meet_at_a_corner_filled_set_back_or_open");
    let corner_edges = [[15.0, 20.0, 10.0], [30.0, 10.0, 10.0], [30.0, 20.0, 5.0]];
    let ball_vol =
        ABC - spandrel(2.0) * ((30.0 - 2.0) + (20.0 - 2.0) + (10.0 - 2.0)) - corner * 8.0;
    case(cs, format!("{id}#filled"), move || {
        go(|| {
            let b = block();
            let es = edges_at(&b, &corner_edges)?;
            Ok(blend(
                &b,
                &[round(&es, 2.0)],
                &BlendOptions::default(),
                &Want::Volume(ball_vol, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#set_back"), move || {
        go(|| {
            let b = block();
            let es = edges_at(&b, &corner_edges)?;
            let v = vertex_at(&b, [30.0, 20.0, 10.0])?;
            let opts = BlendOptions {
                setbacks: set_back(&b, &es, v, 3.0),
                ..BlendOptions::default()
            };
            Ok(blend(
                &b,
                &[round(&es, 2.0)],
                &opts,
                &Want::Volume(ball_vol, 1e-3),
            ))
        })
    });

    // neighbouring_unequal_chamfers_build_in_either_history_order
    let id = format!("{f}::neighbouring_unequal_chamfers_build_in_either_history_order");
    for scale in [1.0, 0.5, 2.0] {
        for flip_angle in [true, false] {
            for flip_distances in [false, true] {
                for reverse in [false, true] {
                    let name = format!(
                        "{id}#s{scale}_fa{}_fd{}_rev{}",
                        u8::from(flip_angle),
                        u8::from(flip_distances),
                        u8::from(reverse)
                    );
                    case(cs, name, move || {
                        go(|| neighbouring(scale, flip_angle, flip_distances, reverse))
                    });
                }
            }
        }
    }

    // a_full_round_whose_rails_meet_along_part_of_one_of_them (#19502, row BL23)
    let id = format!("{f}::a_full_round_whose_rails_meet_along_part_of_one_of_them");
    let parts: [(&[f64], f64, f64); 2] = [(&[-1.0], 1200.0, 51.0), (&[-1.0, 50.0], 1400.0, 52.0)];
    for (plates, v0, top) in parts {
        for reversed in [false, true] {
            for r in [0.25, 0.4999, 0.5] {
                let name = format!("{id}#p{}_rev{}_r{r}", plates.len(), u8::from(reversed));
                case(cs, name, move || {
                    go(|| {
                        let mut b = bx([0.0, 0.0, 9.0], [50.0, 20.0, 1.0]);
                        for &x in plates {
                            b = union(&b, &bx([x, 0.0, 0.0], [1.0, 20.0, 10.0]));
                        }
                        let mut es = edges_at(&b, &[[25.0, 0.0, 10.0], [25.0, 0.0, 9.0]])?;
                        if reversed {
                            es.reverse();
                        }
                        let want = v0 - (1.0 - PI / 4.0) * r * r * (top + 50.0);
                        Ok(blend(
                            &b,
                            &[round(&es, r)],
                            &BlendOptions::default(),
                            &Want::Volume(want, 1e-9),
                        ))
                    })
                });
            }
        }
    }
}

type Ask<'a> = &'a dyn Fn(&Brep) -> Result<BlendAsk, Out>;
type Row = (&'static str, fn() -> Brep, [f64; 3], f64);

/// The pin's `neighbouring_chamfer_measures` volume: two chamfers on neighbouring edges of a
/// cube of side `l`, the overlap of the two removed prisms integrated over depth.
fn neighbouring_volume(l: f64, a: f64, b: f64, c: f64, d: f64) -> f64 {
    let m = b.min(d);
    let overlap = a * c * (m - m * m * (1.0 / b + 1.0 / d) / 2.0 + m * m * m / (3.0 * b * d));
    l * l * l - l * a * b / 2.0 - l * c * d / 2.0 + overlap
}

fn neighbouring(
    scale: f64,
    flip_angle: bool,
    flip_distances: bool,
    reverse: bool,
) -> Result<Out, Out> {
    let b0 = bx([0.0; 3], [10.0 * scale; 3]);
    let angle_edge = [5.0 * scale, 0.0, 10.0 * scale];
    let dist_edge = [10.0 * scale, 5.0 * scale, 10.0 * scale];
    let angle_ask = |b: &Brep| {
        let e = edge_at(b, angle_edge)?;
        chamfer_facing(
            b,
            e,
            scale,
            Second::Angle(PI / 6.0),
            [0.0, 0.0, if flip_angle { -1.0 } else { 1.0 }],
        )
    };
    let dist_ask = |b: &Brep| {
        let e = edge_at(b, dist_edge)?;
        chamfer_facing(
            b,
            e,
            scale,
            Second::Distance(3.0 * scale),
            [0.0, 0.0, if flip_distances { -1.0 } else { 1.0 }],
        )
    };
    // the second chamfer is asked of the body the first built, its edge found again by position
    let (first, second): (Ask, Ask) = if reverse {
        (&dist_ask, &angle_ask)
    } else {
        (&angle_ask, &dist_ask)
    };
    let ask1 = first(&b0)?;
    let b1 = match blend_body(&b0, &[ask1], &BlendOptions::default()) {
        Ok(b) => b,
        Err(Ok(e)) => return Ok(landed(&e)),
        Err(Err(o)) => return Err(o),
    };
    let ask2 = second(&b1)?;
    let depth = scale * (PI / 6.0).tan();
    let (a, front) = if flip_angle {
        (depth, scale)
    } else {
        (scale, depth)
    };
    let (c, right) = if flip_distances {
        (3.0 * scale, scale)
    } else {
        (scale, 3.0 * scale)
    };
    let want = neighbouring_volume(10.0 * scale, a, front, c, right);
    Ok(blend(
        &b1,
        &[ask2],
        &BlendOptions::default(),
        &Want::Volume(want, 1e-9),
    ))
}

/// The ball-corner and chamfer-corner cases of `wr697_ball_corner.rs`.
fn ball_corner(cs: &mut Vec<Case>) {
    use scx_blend::ChamferCorner;
    let f = "wr697_ball_corner.rs";
    let box_edges = [[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];
    case(
        cs,
        format!("{f}::box_corner_is_the_balls_octant"),
        move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &box_edges)?;
                let r: f64 = 3.0;
                let want = 24000.0 - spandrel(r) * (90.0 - 3.0 * r) - r * r * r * (1.0 - PI / 6.0);
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    let pocket = || {
        minus(
            &bx([0.0; 3], [40.0, 30.0, 20.0]),
            &bx([10.0, 10.0, 10.0], [20.0, 10.0, 11.0]),
        )
    };
    let pocket_edges = [[20.0, 10.0, 10.0], [10.0, 15.0, 10.0], [10.0, 10.0, 15.0]];
    case(
        cs,
        format!("{f}::pocket_corner_is_the_balls_octant"),
        move || {
            go(|| {
                let b = pocket();
                let es = edges_at(&b, &pocket_edges)?;
                let r: f64 = 2.0;
                let want = 22000.0 + spandrel(r) * (40.0 - 3.0 * r) + r * r * r * (1.0 - PI / 6.0);
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    // chamfers of distance d[i] on edges at the given points, the corner as asked
    fn chamfers(
        b: &Brep,
        at: &[[f64; 3]],
        d: &[f64],
        corner: ChamferCorner,
        want: f64,
    ) -> Result<Out, Out> {
        let es = edges_at(b, at)?;
        let asks: Vec<BlendAsk> = es.iter().zip(d).map(|(e, d)| chamfer(&[*e], *d)).collect();
        let opts = BlendOptions {
            chamfer_corner: corner,
            ..BlendOptions::default()
        };
        Ok(blend(b, &asks, &opts, &Want::Volume(want, 1e-9)))
    }
    let dd = std::f64::consts::FRAC_1_SQRT_2;
    for (name, corner, want) in [
        (
            "cube_corners_are_exact_mitres",
            ChamferCorner::Mitre,
            7940.0 + 1.5 * 2.0_f64.sqrt(),
        ),
        (
            "cube_corners_are_exact_facets",
            ChamferCorner::Facet,
            7940.0 + 4.0 / 3.0 * 2.0_f64.sqrt(),
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [20.0, 20.0, 20.0]);
                let es: Vec<EdgeId> = b.edges().map(|e| e.id()).collect();
                let opts = BlendOptions {
                    chamfer_corner: corner,
                    ..BlendOptions::default()
                };
                Ok(blend(
                    &b,
                    &[chamfer(&es, dd)],
                    &opts,
                    &Want::Volume(want, 1e-9),
                ))
            })
        });
    }
    for (name, corner, want) in [
        (
            "unequal_chamfers_at_a_corner_mitre",
            ChamferCorner::Mitre,
            24000.0 - 354.75,
        ),
        (
            "unequal_chamfers_at_a_corner_facet",
            ChamferCorner::Facet,
            24000.0 - 354.75 - 1.25,
        ),
        (
            "per_edge_linear_chamfers_at_a_corner_are_the_mitre",
            ChamferCorner::Mitre,
            24000.0 - 354.75,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                chamfers(&b, &box_edges, &[2.0, 3.0, 4.0], corner, want)
            })
        });
    }
    for (name, corner, want) in [
        (
            "pocket_floor_corner_concave_mitre",
            ChamferCorner::Mitre,
            22000.0 + 1447.0 / 12.0,
        ),
        (
            "pocket_floor_corner_concave_facet",
            ChamferCorner::Facet,
            22000.0 + 364.0 / 3.0,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| chamfers(&pocket(), &pocket_edges, &[3.0, 2.0, 2.0], corner, want))
        });
    }
    // a mitre point outside the corner: refused (the pin names the size that fits)
    for (name, corner) in [
        ("mitre", ChamferCorner::Mitre),
        ("facet", ChamferCorner::Facet),
    ] {
        case(
            cs,
            format!("{f}::a_mitre_point_outside_the_corner_is_refused_with_its_fit#{name}"),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &box_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([1.0, 1.0, 3.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(&b, &asks, &opts, &Want::Refusal))
                })
            },
        );
    }
}

/// The chord in an inside corner of `blend_bead_section.rs`: an equal chamfer of 5 along the
/// corner edge adds the triangle `d^2 sin(alpha) / 2` per unit length.
fn bead_chords(cs: &mut Vec<Case>) {
    let f = "blend_bead_section.rs";
    for (name, alpha) in [
        (
            "the_chord_in_a_square_inside_corner_adds_its_triangle",
            PI / 2.0,
        ),
        (
            "the_chord_in_a_sixty_degree_inside_corner_adds_its_triangle",
            PI / 3.0,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let (arm, reach, length) = (10.0, 40.0, 100.0);
                let (s, c) = alpha.sin_cos();
                let u = (c, s);
                let n = (-s, c);
                let t = (-arm - arm * n.1) / u.1;
                let outer = (arm * n.0 + t * u.0, -arm);
                let pts = [
                    (0.0, 0.0),
                    (reach, 0.0),
                    (reach, -arm),
                    outer,
                    (reach * u.0 + arm * n.0, reach * u.1 + arm * n.1),
                    (reach * u.0, reach * u.1),
                ];
                let area: f64 = (0..pts.len())
                    .map(|i| {
                        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                        a.0 * b.1 - b.0 * a.1
                    })
                    .sum::<f64>()
                    .abs()
                    / 2.0;
                let body = prism(&pts, 0.0, length);
                let e = edge_at(&body, [0.0, 0.0, length / 2.0])?;
                let want = area * length + 25.0 * alpha.sin() / 2.0 * length;
                Ok(blend(
                    &body,
                    &[chamfer(&[e], 5.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-6),
                ))
            })
        });
    }
}

/// Rounds one after another, each edge found again by position on what the last built.
fn sequence(body: &Brep, steps: &[([f64; 3], f64)], want: &Want) -> Out {
    let mut b = body.clone();
    for (k, (at, r)) in steps.iter().enumerate() {
        let e = match edge_at(&b, *at) {
            Ok(e) => e,
            Err(o) => return o,
        };
        let ask = [round(&[e], *r)];
        if k + 1 == steps.len() {
            return blend(&b, &ask, &BlendOptions::default(), want);
        }
        match blend_body(&b, &ask, &BlendOptions::default()) {
            Ok(n) => b = n,
            Err(Ok(e)) => return landed(&e),
            Err(Err(o)) => return o,
        }
    }
    Out::Unsupported("no steps".to_owned())
}

/// The cases of `tangent_rollover.rs` on an L step or a block whose rim is rounded first.
fn rollover(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs";
    let length = 10.0;
    // the concave round r at the wall's foot of the step w wide, after a rim round r1
    let added = move |a: f64, r1: f64, r: f64| -> f64 {
        if r <= a {
            return r * r * (1.0 - PI / 4.0);
        }
        let c = ((r + r1).powi(2) - (r - a).powi(2)).sqrt() - r1;
        let t1 = (c + r1).atan2(r - a);
        let s0 = t1 - PI;
        let arc = |cx: f64, cy: f64, rad: f64, from: f64, to: f64| {
            0.5 * (rad * rad * (to - from) + cx * rad * (to.sin() - from.sin())
                - cy * rad * (to.cos() - from.cos()))
        };
        (arc(a, -r1, r1, PI / 2.0, t1) + arc(r, c, r, s0, -PI)).abs()
    };
    let removed = move |a: f64, r1: f64, r: f64| -> f64 {
        if r <= a {
            return r * r * (1.0 - PI / 4.0);
        }
        let c = ((r1 - r).powi(2) - (r - a).powi(2)).sqrt() - r1;
        let t = (c + r1).atan2(r - a);
        let arc = |cx: f64, cy: f64, rad: f64, from: f64, to: f64| {
            0.5 * (rad * rad * (to - from) + cx * rad * (to.sin() - from.sin())
                - cy * rad * (to.cos() - from.cos()))
        };
        (arc(a, -r1, r1, PI / 2.0, t) + arc(r, c, r, t, PI)).abs()
    };
    let step = move |w: f64| {
        union(
            &bx([-10.0, -5.0, 0.0], [10.0 + w, 5.0, length]),
            &bx([-10.0, 0.0, 0.0], [10.0, 10.0, length]),
        )
    };
    let mut rows: Vec<(String, f64, f64, f64, bool)> = Vec::new();
    for (w, r1, r) in [(3.0, 2.0, 1.0), (3.0, 2.0, 0.5), (3.0, 0.0, 2.0)] {
        rows.push((
            format!("controls_build_exactly#{w}_{r1}_{r}"),
            w,
            r1,
            r,
            false,
        ));
    }
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.5),
        (3.0, 2.0, 2.0),
        (3.0, 2.0, 3.0),
        (2.0, 1.0, 2.0),
    ] {
        rows.push((
            format!("full_length_rollover_builds#{w}_{r1}_{r}"),
            w,
            r1,
            r,
            false,
        ));
    }
    for (name, w, r1, r, _) in rows {
        case(cs, format!("{f}::{name}"), move || {
            let mut steps = Vec::new();
            if r1 > 0.0 {
                steps.push(([w, 0.0, length / 2.0], r1));
            }
            steps.push(([0.0, 0.0, length / 2.0], r));
            let base = (10.0 + w) * 5.0 * length + 10.0 * 10.0 * length;
            let want = base - length * r1 * r1 * (1.0 - PI / 4.0) + length * added(w - r1, r1, r);
            sequence(&step(w), &steps, &Want::Volume(want, 1e-6 / want))
        });
    }
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.3),
        (3.0, 2.0, 1.4),
        (4.0, 3.0, 1.5),
        (4.0, 3.0, 1.8),
        (3.0, 2.0, 0.8),
    ] {
        case(
            cs,
            format!("{f}::full_length_convex_rollover_builds#{w}_{r1}_{r}"),
            move || {
                let b = bx([0.0, -10.0, 0.0], [w, 10.0, length]);
                let want = w * 10.0 * length
                    - length * r1 * r1 * (1.0 - PI / 4.0)
                    - length * removed(w - r1, r1, r);
                sequence(
                    &b,
                    &[([w, 0.0, length / 2.0], r1), ([0.0, 0.0, length / 2.0], r)],
                    &Want::Volume(want, 3e-3 / want),
                )
            },
        );
    }
    for (w, r1, r) in [(3.0, 1.0, 2.5), (3.0, 2.0, 2.4)] {
        case(
            cs,
            format!(
                "{f}::a_convex_round_larger_than_the_round_beyond_is_not_rolled_over#{w}_{r1}_{r}"
            ),
            move || {
                let b = bx([0.0, -10.0, 0.0], [w, 10.0, length]);
                sequence(
                    &b,
                    &[([w, 0.0, length / 2.0], r1), ([0.0, 0.0, length / 2.0], r)],
                    &Want::Refusal,
                )
            },
        );
    }
    onto_sharp_rims(cs, step);
}

/// The concave rounds wider than their narrow face that roll on its sharp far rim (pin
/// edge-support series, row LP1-NG2): the ball touches the wall and passes through the rim,
/// the fill turned (Pappus) or extruded over the section the test writes in closed form.
fn onto_sharp_rims(cs: &mut Vec<Case>, step: impl Fn(f64) -> Brep + Send + Sync + 'static) {
    let f = "tangent_rollover.rs";
    case(
        cs,
        format!("{f}::a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim"),
        || {
            go(|| {
                let b = union(
                    &cyl([0.0, 0.0, 0.0], 7.0, 10.0),
                    &cyl([0.0, 0.0, 10.0], 5.5, 20.0),
                );
                let e = edge_at(&b, [5.5, 0.0, 10.0])?;
                // the section: the wall r = 5.5 for z 10..zc, the ball's arc (centre
                // (15.5, zc), radius 10, zc = 10 + s, s = sqrt(27.75)) down to the rim
                // (7, 10), the step's top back to the wall; its first moment about the axis
                // is 84.5 s - 387.5 pi + 775 asin(0.85)
                let s = 27.75_f64.sqrt();
                let fill = 2.0 * PI * (84.5 * s - 387.5 * PI + 775.0 * 0.85_f64.asin());
                let want = PI * 49.0 * 10.0 + PI * 30.25 * 20.0 + fill;
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_wider_than_a_counterbore_floor_rolls_on_the_hole_s_sharp_rim"),
        || {
            go(|| {
                let (wall, rim, r) = (7.0_f64, 5.5_f64, 3.0_f64);
                let b = minus(
                    &minus(
                        &cyl([0.0, 0.0, 0.0], 12.0, 20.0),
                        &cyl([0.0, 0.0, 10.0], wall, 20.0),
                    ),
                    &cyl([0.0, 0.0, -5.0], rim, 30.0),
                );
                let before = PI * 144.0 * 20.0 - PI * wall * wall * 10.0 - PI * rim * rim * 10.0;
                let on_wall = wall * std::f64::consts::FRAC_1_SQRT_2;
                let e = edge_at(&b, [on_wall, on_wall, 10.0])?;
                // the section: the floor from the rim to the wall, the wall up to the ball's
                // contact (height s), the ball's arc (centre (wall - r, 10 + s)) down to the
                // rim; its first moment about the axis is the boundary integral of rho^2/2 dz
                let reach = wall - rim - r;
                let s = (r * r - reach * reach).sqrt();
                let c = wall - r;
                let theta = (s / -reach).atan();
                let arc = 0.5
                    * r
                    * (c * c * theta.sin()
                        + 2.0 * c * r * (theta / 2.0 + (2.0 * theta).sin() / 4.0)
                        + r * r * (theta.sin() - theta.sin().powi(3) / 3.0));
                let want = before + 2.0 * PI * (0.5 * wall * wall * s - arc);
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_wider_than_a_strip_rolls_on_the_strip_s_sharp_rim"),
        move || {
            go(|| {
                let (w, r, length) = (1.5, 3.0, 10.0);
                let b = step(w);
                let e = edge_at(&b, [0.0, 0.0, length / 2.0])?;
                // the section: x in 0..w under the ball's lower arc, centre (r, c),
                // c^2 = r^2 - (r - w)^2
                let c = (r * r - (r - w) * (r - w)).sqrt();
                let area = w * c - (4.5 * PI / 3.0 - 0.75 * c);
                let want = 1575.0 + length * area;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9 / want),
                ))
            })
        },
    );
}

/// The plate of `blends_turn_round_a_shallow_sharp_corner`: 2 thick, its top outline 50 along
/// x and then 40 turning `kink` degrees (towards the plate for `convex`), with the two top
/// edges' midpoints and the plate's volume.
fn shallow_corner_plate(kink: f64, convex: bool) -> (Brep, [[f64; 3]; 2], f64) {
    let t = if convex { -kink } else { kink }.to_radians();
    let (u, n) = ([t.cos(), t.sin()], [t.sin(), -t.cos()]);
    let p = [
        (0.0, 0.0),
        (50.0, 0.0),
        (50.0 + 40.0 * u[0], 40.0 * u[1]),
        (50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]),
        (0.0, -30.0),
    ];
    let area: f64 = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum::<f64>()
        .abs()
        / 2.0;
    let edges = [[25.0, 0.0, 2.0], [50.0 + 20.0 * u[0], 20.0 * u[1], 2.0]];
    (prism(&p, 0.0, 2.0), edges, area * 2.0)
}

fn shallow(cs: &mut Vec<Case>) {
    let sets: [(&str, &[f64]); 3] = [
        (
            "blends_turn_round_a_shallow_sharp_corner",
            &[0.5, 1.5, 3.0, 6.0],
        ),
        (
            "blends_turn_round_a_corner_a_ten_thousandth_of_a_degree_off_straight",
            &[1e-5, 5e-5, 1e-4, 2e-4, 3e-4],
        ),
        (
            "blends_join_at_a_near_straight_corner_only_within_the_vertex_check",
            &[1e-3, 1.14e-3, 1.15e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 1e-2],
        ),
    ];
    for (name, kinks) in sets {
        for &kink in kinks {
            for convex in [true, false] {
                for kind in ["round", "chamfer"] {
                    let id = format!(
                        "blend.rs::{name}#k{kink}_{}_{kind}",
                        if convex { "convex" } else { "concave" }
                    );
                    case(cs, id, move || {
                        go(|| {
                            let (b, at, before) = shallow_corner_plate(kink, convex);
                            let es = edges_at(&b, &at)?;
                            let (a, m, ask) = if kind == "round" {
                                (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0, round(&es, 1.0))
                            } else {
                                (0.5, 1.0 / 6.0, chamfer(&es, 1.0))
                            };
                            // the mitre's corner, but for rounds turning across the concave
                            // side edge the rolling ball's (row PF505): the spandrel turned
                            // `kink` about the edge, its centroid `x` off it (Pappus)
                            let x = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
                            let corner = match (convex, kind) {
                                (false, "round") => a * kink.to_radians() * x,
                                _ => 2.0 * m * (kink.to_radians() / 2.0).tan(),
                            };
                            let off = 90.0 * a + if convex { -corner } else { corner };
                            Ok(blend(
                                &b,
                                &[ask],
                                &BlendOptions::default(),
                                &Want::Volume(before - off, 1e-6 * off.max(1.0) / (before - off)),
                            ))
                        })
                    });
                }
            }
        }
    }
    // a_rim_round_runs_through_a_near_tangent_corner
    for r in [1.5, 3.0] {
        case(
            cs,
            format!("blend.rs::a_rim_round_runs_through_a_near_tangent_corner#r{r}"),
            move || {
                go(|| {
                    let t = (-3.8_f64).to_radians();
                    let p = [
                        (0.0, 0.0),
                        (40.0, 0.0),
                        (40.0 + 40.0 * t.cos(), 40.0 * t.sin()),
                        (0.0, -30.0),
                    ];
                    let side = |i: usize| {
                        let (a, b) = (p[i], p[(i + 1) % 4]);
                        (b.0 - a.0, b.1 - a.1)
                    };
                    let len = |v: (f64, f64)| (v.0 * v.0 + v.1 * v.1).sqrt();
                    let perimeter: f64 = (0..4).map(|i| len(side(i))).sum();
                    let half_turns: f64 = (0..4)
                        .map(|i| {
                            let (a, b) = (side((i + 3) % 4), side(i));
                            let cos = (a.0 * b.0 + a.1 * b.1) / (len(a) * len(b));
                            (cos.acos() / 2.0).tan()
                        })
                        .sum();
                    let area = 0.5
                        * (0..4)
                            .map(|i| {
                                let (a, b) = (p[i], p[(i + 1) % 4]);
                                a.0 * b.1 - b.0 * a.1
                            })
                            .sum::<f64>()
                            .abs();
                    let b = prism(&p, 0.0, 5.0);
                    let at: Vec<[f64; 3]> = (0..4)
                        .map(|i| {
                            let (a, c) = (p[i], p[(i + 1) % 4]);
                            [(a.0 + c.0) / 2.0, (a.1 + c.1) / 2.0, 5.0]
                        })
                        .collect();
                    let es = edges_at(&b, &at)?;
                    let off = (1.0 - PI / 4.0) * r * r * perimeter
                        - 2.0 * (5.0 / 6.0 - PI / 4.0) * r.powi(3) * half_turns;
                    let before = 5.0 * area;
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(before - off, 1e-9 * off / (before - off)),
                    ))
                })
            },
        );
    }
}

/// The face `edge_faces_along` lists first for `dir`, a chamfer's leg measured along it.
fn first_listed(body: &Brep, e: EdgeId, dir: [f64; 3]) -> Result<scx_brep::FaceId, Out> {
    edge_faces_along(
        body,
        e,
        Vec3::new(dir[0], dir[1], dir[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|p| p[0].0)
    .map_err(|w| Out::Refused(format!("edge_faces_along {}", w.name())))
}

fn tolerances_and_refusals(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let top_front = [15.0, 0.0, 10.0];
    let id = format!("{f}::a_chamfer_angle_past_the_other_face_is_refused_naming_its_bound");
    let rows: Vec<Row> = vec![
        (
            "cylinder_rim",
            || cyl([0.0; 3], 10.0, 20.0),
            [0.0, 10.0, 20.0],
            1.580_797_063_408_824,
        ),
        ("block_at_the_bound", block, top_front, PI / 2.0),
        ("block_past_the_bound", block, top_front, 0.75 * PI),
        (
            "frustum_base",
            || {
                scx_make::cone(
                    &frame(0.0, 0.0, 0.0),
                    [mm(10.0), mm(5.0)],
                    mm(5.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body
            },
            [0.0, 10.0, 0.0],
            2.5,
        ),
    ];
    for (name, body, at, angle) in rows {
        case(cs, format!("{id}#{name}"), move || {
            go(|| {
                let b = body();
                let e = edge_at(&b, at)?;
                let along = first_listed(&b, e, [0.0, 0.0, -1.0])?;
                let ask = BlendAsk {
                    edges: vec![e],
                    size: Size::Chamfer(Chamfer::DistanceAngle {
                        distance: mm(2.0),
                        angle,
                        along,
                    }),
                    section: Section::Chord,
                };
                Ok(blend(&b, &[ask], &BlendOptions::default(), &Want::Refusal))
            })
        });
    }

    // chamfers_by_sides_take_the_face_facing_a_direction and _the_face_asked: 1 and 3 legs
    for (name, dir) in [
        ("up", [0.0, 0.0, 1.0]),
        ("toward_the_front", [0.0, -1.0, 0.0]),
    ] {
        case(
            cs,
            format!("{f}::chamfers_by_sides_take_the_face_facing_a_direction#{name}"),
            move || {
                go(|| {
                    let b = block();
                    let e = edge_at(&b, top_front)?;
                    let ask = chamfer_facing(&b, e, 1.0, Second::Distance(3.0), dir)?;
                    Ok(blend(
                        &b,
                        &[ask],
                        &BlendOptions::default(),
                        &Want::Volume(ABC - 45.0, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::chamfers_by_sides_take_the_face_asked#angle_45"),
        move || {
            go(|| {
                let b = block();
                let e = edge_at(&b, top_front)?;
                let ask = chamfer_facing(&b, e, 2.0, Second::Angle(PI / 4.0), [0.0, 0.0, 1.0])?;
                Ok(blend(
                    &b,
                    &[ask],
                    &BlendOptions::default(),
                    &Want::Volume(ABC - 60.0, 1e-9),
                ))
            })
        },
    );

    // a wall 2 thick, both top edges rounded or chamfered 1.5: refused naming the fit
    let wall = || bx([0.0; 3], [30.0, 2.0, 10.0]);
    let wall_edges = [[15.0, 0.0, 10.0], [15.0, 2.0, 10.0]];
    case(
        cs,
        format!("{f}::a_round_larger_than_its_faces_is_refused_with_the_size_that_fits"),
        move || {
            go(|| {
                let b = wall();
                let es = edges_at(&b, &wall_edges)?;
                Ok(blend(
                    &b,
                    &[round(&es, 1.5)],
                    &BlendOptions::default(),
                    &Want::Refusal,
                ))
            })
        },
    );
    let id = format!("{f}::a_chamfer_too_large_is_refused_with_the_distance_that_builds");
    case(cs, format!("{id}#asked"), move || {
        go(|| {
            let b = wall();
            let es = edges_at(&b, &wall_edges)?;
            Ok(blend(
                &b,
                &[chamfer(&es, 1.5)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    case(cs, format!("{id}#fit"), move || {
        go(|| {
            let b = wall();
            let es = edges_at(&b, &wall_edges)?;
            Ok(blend(
                &b,
                &[chamfer(&es, 1.0 - 1e-6)],
                &BlendOptions::default(),
                &Want::Volume(600.0 - 30.0 * (1.0 - 1e-6) * (1.0 - 1e-6), 1e-9),
            ))
        })
    });

    // a_round_too_small_to_change_the_part_is_refused: a crease of atan(0.0875)
    let crease = || {
        prism(
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (20.0, 0.875),
                (20.0, 10.0),
                (0.0, 10.0),
            ],
            0.0,
            5.0,
        )
    };
    let id = format!("{f}::a_round_too_small_to_change_the_part_is_refused");
    case(cs, format!("{id}#1e-4"), move || {
        go(|| {
            let b = crease();
            let e = edge_at(&b, [10.0, 0.0, 2.5])?;
            Ok(blend(
                &b,
                &[round(&[e], 1e-4)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    case(cs, format!("{id}#0.5"), move || {
        go(|| {
            let b = crease();
            let e = edge_at(&b, [10.0, 0.0, 2.5])?;
            let theta = 0.0875_f64.atan();
            let area: f64 = 200.0 - 0.5 * 10.0 * 0.875;
            let want = 5.0 * (area - 0.25 * ((theta / 2.0).tan() - theta / 2.0));
            Ok(blend(
                &b,
                &[round(&[e], 0.5)],
                &BlendOptions::default(),
                &Want::Volume(want, 1e-7),
            ))
        })
    });
}

/// A post on a plate, with the aperture cut that starts at the shared end of the foot edges.
fn post_foot(cutout: bool) -> Brep {
    let plate = bx([0.0; 3], [50.0, 50.0, 4.0]);
    let post = bx([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let joined = union(&plate, &post);
    if cutout {
        minus(&joined, &bx([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]))
    } else {
        joined
    }
}

fn post_feet(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let feet = [[10.0, 5.0, 4.0], [5.0, 10.0, 4.0]];
    let id = format!("{f}::post_foot_blends_stop_at_a_through_cut_corner");
    for kind in ["chamfer", "round"] {
        for reverse in [false, true] {
            case(
                cs,
                format!("{id}#{kind}_rev{}", u8::from(reverse)),
                move || {
                    go(|| {
                        let b = post_foot(true);
                        let mut es = edges_at(&b, &feet)?;
                        if reverse {
                            es.reverse();
                        }
                        let (ask, section) = if kind == "chamfer" {
                            (chamfer(&es, 5.0), 12.5)
                        } else {
                            (round(&es, 2.0), spandrel(2.0))
                        };
                        let want = 50.0 * 50.0 * 4.0 + 3000.0 - 100.0 + 20.0 * section;
                        Ok(blend(
                            &b,
                            &[ask],
                            &BlendOptions::default(),
                            &Want::Volume(want, 1e-9),
                        ))
                    })
                },
            );
        }
    }
    let id = format!("{f}::post_foot_blends_leave_the_body_intact_when_the_opening_is_too_short");
    for kind in ["chamfer", "round"] {
        case(cs, format!("{id}#{kind}_asked_6"), move || {
            go(|| {
                let b = post_foot(true);
                let es = edges_at(&b, &feet)?;
                let ask = if kind == "chamfer" {
                    chamfer(&es, 6.0)
                } else {
                    round(&es, 6.0)
                };
                Ok(blend(&b, &[ask], &BlendOptions::default(), &Want::Refusal))
            })
        });
        case(cs, format!("{id}#{kind}_fit_5"), move || {
            go(|| {
                let b = post_foot(true);
                let es = edges_at(&b, &feet)?;
                let (ask, section) = if kind == "chamfer" {
                    (chamfer(&es, 5.0), 12.5)
                } else {
                    (round(&es, 5.0), 25.0 * (1.0 - PI / 4.0))
                };
                Ok(blend(
                    &b,
                    &[ask],
                    &BlendOptions::default(),
                    &Want::Volume(12_900.0 + 20.0 * section, 1e-9),
                ))
            })
        });
    }
}

/// The volume of the tetrahedron `v` with every edge rounded `r` and a ball at every corner:
/// Steiner's formula on the inner tetrahedron, `V k^3 + S k^2 r + M k r^2 + 4 pi r^3 / 3`.
fn tetrahedron_rounded_all_over(v: &[Vec3; 4], r: f64) -> f64 {
    let centre = (v[0] + v[1] + v[2] + v[3]) * 0.25;
    let volume = (v[1] - v[0]).cross(v[2] - v[0]).dot(v[3] - v[0]).abs() / 6.0;
    let faces = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
    let mut normals = Vec::new();
    let mut area = 0.0;
    for f in faces {
        let n = (v[f[1]] - v[f[0]]).cross(v[f[2]] - v[f[0]]);
        area += 0.5 * n.length();
        let n = n * (1.0 / n.length());
        normals.push(if n.dot(v[f[0]] - centre) < 0.0 { -n } else { n });
    }
    let mut mean = 0.0;
    for i in 0..4 {
        for j in i + 1..4 {
            let shared: Vec<usize> = faces[i]
                .iter()
                .copied()
                .filter(|a| faces[j].contains(a))
                .collect();
            let turn = normals[i].dot(normals[j]).clamp(-1.0, 1.0).acos();
            mean += 0.5 * (v[shared[0]] - v[shared[1]]).length() * turn;
        }
    }
    let rho = 3.0 * volume / area;
    let k = (rho - r) / rho;
    volume * k.powi(3) + area * k * k * r + mean * k * r * r + 4.0 * PI * r.powi(3) / 3.0
}

fn solids(cs: &mut Vec<Case>) {
    let f = "blend.rs";
    let id = format!("{f}::every_edge_of_a_tetrahedron_rounds_to_its_closed_form");
    for (hname, regular) in [("h16.33", false), ("regular", true)] {
        for r in [0.1, 2.0] {
            case(cs, format!("{id}#{hname}_r{r}"), move || {
                go(|| {
                    let base: [[f64; 2]; 3] = [-30.0_f64, 90.0, 210.0].map(|a| {
                        let a = a.to_radians();
                        [16.3 * a.cos(), 16.3 * a.sin()]
                    });
                    let height = if regular {
                        16.3 * 2.0_f64.sqrt()
                    } else {
                        16.33
                    };
                    let v = [
                        Vec3::new(base[0][0], base[0][1], 0.0),
                        Vec3::new(base[1][0], base[1][1], 0.0),
                        Vec3::new(base[2][0], base[2][1], 0.0),
                        Vec3::new(0.0, 0.0, height),
                    ];
                    let corners: Vec<Point3> =
                        v.iter().map(|p| Point3::new(p.x, p.y, p.z)).collect();
                    let rings: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
                    let b = scx_make::polyhedron(
                        &corners,
                        &rings,
                        &mut PlainCx::new().cx(&Document::default()),
                    )
                    .map_err(|e| Out::Unsupported(format!("polyhedron {e:?}").replace(' ', "_")))?
                    .body;
                    let mut picks = Vec::new();
                    for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                        let m = (v[i] + v[j]) * 0.5;
                        picks.push([m.x, m.y, m.z]);
                    }
                    let es = edges_at(&b, &picks)?;
                    let want = tetrahedron_rounded_all_over(&v, r);
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            });
        }
    }

    // rounds_turn_round_a_boss_edge_mitred_or_swept (the mitred turn), and the chamfer's
    let id = format!("{f}::rounds_turn_round_a_boss_edge_mitred_or_swept");
    let (a, m) = (1.0 - PI / 4.0, 5.0 / 6.0 - PI / 4.0);
    let boss = || {
        union(
            &bx([0.0; 3], [40.0, 30.0, 10.0]),
            &bx([15.0, 10.0, 10.0], [10.0, 10.0, 5.0]),
        )
    };
    let pocket = || {
        minus(
            &bx([0.0; 3], [40.0, 30.0, 10.0]),
            &bx([10.0, 10.0, 5.0], [20.0, 10.0, 6.0]),
        )
    };
    let base_loop = [
        [20.0, 10.0, 10.0],
        [25.0, 15.0, 10.0],
        [20.0, 20.0, 10.0],
        [15.0, 15.0, 10.0],
    ];
    let floor_loop = [
        [20.0, 10.0, 5.0],
        [30.0, 15.0, 5.0],
        [20.0, 20.0, 5.0],
        [10.0, 15.0, 5.0],
    ];
    case(cs, format!("{id}#boss_mitre"), move || {
        go(|| {
            let b = boss();
            let es = edges_at(&b, &base_loop)?;
            // the pin's default turn, the mitre; scx's is Auto (row PF505)
            Ok(blend(
                &b,
                &[round(&es, 1.0)],
                &BlendOptions {
                    turn: scx_blend::TurnChoice::Mitre,
                    ..BlendOptions::default()
                },
                &Want::Volume(12500.0 + 40.0 * a + 8.0 * m, 1e-9),
            ))
        })
    });
    case(cs, format!("{id}#pocket_mitre"), move || {
        go(|| {
            let b = pocket();
            let es = edges_at(&b, &floor_loop)?;
            Ok(blend(
                &b,
                &[round(&es, 1.0)],
                &BlendOptions::default(),
                &Want::Volume(11000.0 + 60.0 * a - 8.0 * m, 1e-9),
            ))
        })
    });
    case(
        cs,
        format!("{f}::auto_turns_are_swept_where_built_and_mitred_where_not#boss_chamfer"),
        move || {
            go(|| {
                let b = boss();
                let es = edges_at(&b, &base_loop)?;
                Ok(blend(
                    &b,
                    &[chamfer(&es, 1.0)],
                    &BlendOptions::default(),
                    &Want::Volume(12500.0 + 40.0 * 0.5 + 8.0 / 6.0, 1e-9),
                ))
            })
        },
    );
    // the swept turn (row PT8b): four horn tori about the boss's upright edges, 2 pi M
    case(
        cs,
        format!("{f}::auto_turns_are_swept_where_built_and_mitred_where_not#boss_swept"),
        move || {
            go(|| {
                let b = boss();
                let es = edges_at(&b, &base_loop)?;
                Ok(blend(
                    &b,
                    &[round(&es, 1.0)],
                    &BlendOptions {
                        turn: scx_blend::TurnChoice::Swept,
                        ..BlendOptions::default()
                    },
                    &Want::Volume(12500.0 + 40.0 * a + 2.0 * PI * m, 1e-9),
                ))
            })
        },
    );
}

/// One step of a sequence of blends on one body, each edge found again by position.
enum Step {
    Round(Vec<[f64; 3]>, f64),
    /// As `Round`, each edge the nearest to its point (within 0.5), as the pin picks.
    RoundNear(Vec<[f64; 3]>, f64),
    /// A linear radius law from `r0` at the end nearest `start` to `r1`.
    Variable([f64; 3], [f64; 3], f64, f64),
}

fn steps(body: &Brep, list: &[Step], want: &Want) -> Out {
    let mut b = body.clone();
    for (k, st) in list.iter().enumerate() {
        let ask = match st {
            Step::Round(at, r) => match edges_at(&b, at) {
                Ok(es) => round(&es, *r),
                Err(o) => return o,
            },
            Step::RoundNear(at, r) => {
                match at
                    .iter()
                    .map(|p| edge_near(&b, *p))
                    .collect::<Result<Vec<_>, _>>()
                {
                    Ok(es) => round(&es, *r),
                    Err(o) => return o,
                }
            }
            Step::Variable(at, start, r0, r1) => {
                let e = match edge_at(&b, *at) {
                    Ok(e) => e,
                    Err(o) => return o,
                };
                let Some(ends) = b.edge(e).map(|x| x.ends()) else {
                    return Out::Unsupported("no_edge".to_owned());
                };
                let s = Point3::new(start[0], start[1], start[2]);
                let dist = |v: VertexId| {
                    b.vertex(v)
                        .map_or(f64::INFINITY, |x| (x.point() - s).length())
                };
                let from = if dist(ends[0]) <= dist(ends[1]) {
                    ends[0]
                } else {
                    ends[1]
                };
                let size = match law(&[*r0, *r1], from) {
                    Ok(z) => z,
                    Err(o) => return o,
                };
                BlendAsk {
                    edges: vec![e],
                    size,
                    section: Section::Circle,
                }
            }
        };
        if k + 1 == list.len() {
            return blend(&b, &[ask], &BlendOptions::default(), want);
        }
        match blend_body(&b, &[ask], &BlendOptions::default()) {
            Ok(n) => b = n,
            Err(Ok(e)) => return landed(&e),
            Err(Err(o)) => return o,
        }
    }
    Out::Unsupported("no_steps".to_owned())
}

/// Files whose bodies are a box, a plate or a stepped block with rounds one after another.
fn ladders(cs: &mut Vec<Case>) {
    // issue_2656_blend_regressions.rs: SolidCraft's closed forms for rounds that run on
    let f = "issue_2656_blend_regressions.rs";
    case(
        cs,
        format!("{f}::ladder_012_variable_round_runs_on_into_the_upright_round"),
        || {
            steps(
                &bx([0.0; 3], [60.0, 40.0, 20.0]),
                &[
                    Step::Round(vec![[60.0, 40.0, 10.0]], 5.0),
                    Step::Variable([27.5, 40.0, 20.0], [0.0, 40.0, 20.0], 1.0, 5.0),
                ],
                &Want::Volume(47_755.125_926, 1e-8),
            )
        },
    );
    case(
        cs,
        format!("{f}::ladder_021_round_runs_on_into_the_earlier_round"),
        || {
            steps(
                &bx([0.0; 3], [60.0, 40.0, 20.0]),
                &[
                    Step::Round(vec![[30.0, 40.0, 20.0]], 5.0),
                    Step::Round(vec![[60.0, 20.0, 20.0]], 3.0),
                    Step::RoundNear(
                        vec![
                            [60.0, 40.0, 7.5],
                            [60.0, 39.791_287_847_477_925, 16.0],
                            [
                                58.931_891_825_700_944,
                                37.559_849_485_548_405,
                                19.294_016_994_391_79,
                            ],
                        ],
                        2.0,
                    ),
                ],
                &Want::Volume(47_589.771_046, 1e-8),
            )
        },
    );
    case(
        cs,
        format!("{f}::rig_1207_round_runs_on_past_the_end_arc"),
        || {
            steps(
                &bx([0.0; 3], [20.0, 20.0, 20.0]),
                &[
                    Step::Round(vec![[10.0, 20.0, 20.0]], 3.0),
                    Step::Round(vec![[0.0, 8.5, 20.0]], 1.0),
                ],
                &Want::Volume(7_957.505_202, 1e-8),
            )
        },
    );
    for r in [2.0, 3.0] {
        case(
            cs,
            format!("{f}::upright_runs_on_into_the_earlier_round#r{r}"),
            move || {
                let want = 36000.0 - (1.0 - PI / 4.0) * (4.0 * 60.0 + r * r * 15.0);
                steps(
                    &bx([0.0; 3], [60.0, 40.0, 15.0]),
                    &[
                        Step::Round(vec![[30.0, 0.0, 15.0]], 2.0),
                        Step::Round(vec![[60.0, 0.0, 7.0]], r),
                    ],
                    &Want::Volume(want, 2.0 / want),
                )
            },
        );
    }

    // round_end_past_side_edge.rs: a stepped block (the pin's x, z as x, y here)
    let f = "round_end_past_side_edge.rs";
    let profile = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (20.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    let sheared = [
        (12.0, 0.0),
        (52.0, 0.0),
        (42.0, 10.0),
        (22.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    for r in [1.5, 2.5, 3.0, 4.0, 6.0] {
        case(
            cs,
            format!("{f}::a_round_past_its_side_edge_end_is_cut_by_the_end_face#r{r}"),
            move || {
                go(|| {
                    let b = prism(&profile, 0.0, 20.0);
                    let e = edge_at(&b, [10.0, 12.0, 0.0])?;
                    let want = 8800.0 - spandrel(r) * 20.0;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 * 8800.0 / want),
                    ))
                })
            },
        );
    }
    for r in [1.5, 3.0] {
        case(
            cs,
            format!("{f}::a_round_past_an_oblique_end_face_is_cut_by_its_plane#r{r}"),
            move || {
                go(|| {
                    let b = prism(&sheared, 0.0, 20.0);
                    let e = edge_at(&b, [10.0, 12.0, 0.0])?;
                    let block = (40.0 * 10.0 + 20.0 * 2.0) * 20.0;
                    let want = block - spandrel(r) * 20.0;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 * block / want),
                    ))
                })
            },
        );
    }

    // round_past_its_wall_on_the_continued_wall.rs
    let f = "round_past_its_wall_on_the_continued_wall.rs";
    let quarter = |u: f64, r: f64| (u * (r * r - u * u).sqrt() + r * r * (u / r).asin()) / 2.0;
    for r in [20.0, 50.0, 90.0] {
        case(
            cs,
            format!("{f}::the_plate_round_is_on_the_continued_wall#r{r}"),
            move || {
                go(|| {
                    let t = 10.0;
                    let b = bx([0.0; 3], [100.0, 100.0, t]);
                    let e = edge_at(&b, [0.0, 50.0, t])?;
                    let xm = r - (r * r - (r - t) * (r - t)).sqrt();
                    let lost = t * xm + r * (r - xm) - quarter(r - xm, r);
                    let want = 100.0 * t * 100.0 - 100.0 * lost;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::the_disc_round_is_on_the_continued_wall"),
        || {
            go(|| {
                let (big, t, r) = (13.0_f64, 2.0_f64, 2.5_f64);
                let s = 3.125 * PI / 2.0 - (0.5 * 6.0_f64.sqrt() / 2.0 + 3.125 * 0.2_f64.asin());
                let removed = PI * (58.75 * 2.0 - 21.0 * s - (12.5 - (15.625 - 0.125) / 3.0));
                let want = 338.0 * PI - removed;
                let b = cyl([0.0; 3], big, t);
                let e = edge_at(&b, [0.0, big, t])?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_round_taking_a_whole_end_face_is_a_hemisphere"),
        || {
            go(|| {
                let b = cyl([0.0; 3], 10.0, 30.0);
                let e = edge_at(&b, [0.0, 10.0, 30.0])?;
                let want = PI * 100.0 * 20.0 + 2.0 / 3.0 * PI * 1000.0;
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
}

/// The cases of `blend_chamfer_corner.rs` (the ops tests of the chamfer corner) on the box's
/// corner `(40, 30, 20)`.
fn chamfer_corner(cs: &mut Vec<Case>) {
    use scx_blend::ChamferCorner;
    let f = "blend_chamfer_corner.rs";
    let corner_edges = [[20.0, 30.0, 20.0], [40.0, 15.0, 20.0], [40.0, 30.0, 10.0]];
    let d: f64 = 2.0;
    let mitre = 45.0 * d * d - 3.0 * d * d * d / 4.0;
    let facet = mitre + d * d * d / 12.0;
    for (name, corner, removed) in [
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#default",
            ChamferCorner::default(),
            mitre,
        ),
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#mitre",
            ChamferCorner::Mitre,
            mitre,
        ),
        (
            "a_box_corner_s_three_chamfers_mitre_or_take_the_facet#facet",
            ChamferCorner::Facet,
            facet,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &corner_edges)?;
                let opts = BlendOptions {
                    chamfer_corner: corner,
                    ..BlendOptions::default()
                };
                Ok(blend(
                    &b,
                    &[chamfer(&es, d)],
                    &opts,
                    &Want::Volume(24000.0 - removed, 1e-9),
                ))
            })
        });
    }
    for (name, corner, removed) in [
        ("mitre", ChamferCorner::Mitre, 354.75),
        ("facet", ChamferCorner::Facet, 356.0),
    ] {
        case(
            cs,
            format!("{f}::a_box_corner_s_unequal_chamfers_mitre_or_take_the_facet#{name}"),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &corner_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([2.0, 3.0, 4.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(
                        &b,
                        &asks,
                        &opts,
                        &Want::Volume(24000.0 - removed, 1e-9),
                    ))
                })
            },
        );
    }
    case(
        cs,
        format!("{f}::a_box_corner_s_two_distance_chamfers_mitre"),
        move || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                let es = edges_at(&b, &corner_edges)?;
                let mut asks = Vec::new();
                for e in es {
                    asks.push(chamfer_facing(
                        &b,
                        e,
                        2.0,
                        Second::Distance(3.0),
                        [0.0, 0.0, 1.0],
                    )?);
                }
                Ok(blend(
                    &b,
                    &asks,
                    &BlendOptions::default(),
                    &Want::Volume(24000.0 - 258.8, 1e-9),
                ))
            })
        },
    );
    for (name, corner) in [
        ("mitre", ChamferCorner::Mitre),
        ("facet", ChamferCorner::Facet),
    ] {
        case(
            cs,
            format!(
                "{f}::a_chamfer_as_wide_as_the_other_two_together_is_refused_with_its_fit#{name}"
            ),
            move || {
                go(|| {
                    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
                    let es = edges_at(&b, &corner_edges)?;
                    let asks: Vec<BlendAsk> = es
                        .iter()
                        .zip([1.0, 2.0, 3.0])
                        .map(|(e, d)| chamfer(&[*e], d))
                        .collect();
                    let opts = BlendOptions {
                        chamfer_corner: corner,
                        ..BlendOptions::default()
                    };
                    Ok(blend(&b, &asks, &opts, &Want::Refusal))
                })
            },
        );
    }
}

/// `issue_2845_stepped_wall.rs` and `round_runs_out_past_its_side_edge.rs`.
fn walls(cs: &mut Vec<Case>) {
    let f = "issue_2845_stepped_wall.rs";
    let stepped = || {
        union(
            &bx([16.0, -20.0, -40.0], [4.0, 40.0, 42.0]),
            &bx([16.0, -20.0, -50.0], [7.0, 40.0, 10.0]),
        )
    };
    let (wall, ledge) = ([20.0, 20.0, -19.0], [23.0, 20.0, -45.0]);
    for r in [2.5, 3.0] {
        case(
            cs,
            format!("{f}::both_rounds_that_fit_build_their_closed_form#r{r}"),
            move || {
                go(|| {
                    let b = stepped();
                    let es = edges_at(&b, &[wall, ledge])?;
                    let want = 9520.0 - spandrel(r) * 52.0;
                    Ok(blend(
                        &b,
                        &[round(&es, r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }
    for r in [4.5, 5.0, 6.0] {
        case(
            cs,
            format!("{f}::the_wall_alone_past_its_width_is_trimmed_at_its_crease#r{r}"),
            move || {
                go(|| {
                    let b = stepped();
                    let e = edge_at(&b, wall)?;
                    let under = |u: f64| {
                        u / 2.0 * (r * r - u * u).max(0.0).sqrt() + r * r / 2.0 * (u / r).asin()
                    };
                    let want = 9520.0 - 42.0 * (4.0 * r - (under(r) - under(r - 4.0)));
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-9),
                    ))
                })
            },
        );
    }

    // round_runs_out_past_its_side_edge.rs: the upright runs on until it leaves the material
    let f = "round_runs_out_past_its_side_edge.rs";
    for r in [2.0, 1.0, 0.7, 0.65, 0.6, 0.55, 0.5, 0.48, 0.45, 0.42] {
        case(
            cs,
            format!("{f}::the_upright_round_runs_on_until_it_leaves_the_material#r{r}"),
            move || {
                go(|| {
                    let b0 = bx([0.0; 3], [60.0, 40.0, 20.0]);
                    let mut b = b0;
                    for (at, rr) in [([30.0, 40.0, 20.0], 5.0), ([60.0, 20.0, 20.0], 3.0)] {
                        let e = edge_at(&b, at)?;
                        b = match blend_body(&b, &[round(&[e], rr)], &BlendOptions::default()) {
                            Ok(n) => n,
                            Err(Ok(e)) => return Ok(landed(&e)),
                            Err(Err(o)) => return Err(o),
                        };
                    }
                    let v0 = scx_volume(&b)
                        .map_err(|e| Out::Differs(format!("volume? {e}").replace(' ', "_")))?;
                    let layer = |z: f64| {
                        let s = |h: f64, c: f64| (h * h - c * c).max(0.0).sqrt();
                        let x = if z <= 17.0 {
                            60.0
                        } else {
                            57.0 + s(3.0, z - 17.0)
                        };
                        let y = if z <= 15.0 {
                            40.0
                        } else {
                            35.0 + s(5.0, z - 15.0)
                        };
                        let (a, bb) = (x - (60.0 - r), y - (40.0 - r));
                        if a <= 0.0 || bb <= 0.0 || a * a + bb * bb <= r * r {
                            return 0.0;
                        }
                        let under = |t: f64| 0.5 * (t * s(r, t) + r * r * (t / r).min(1.0).asin());
                        let x0 = s(r, bb);
                        a * bb - (bb * x0.min(a) + (under(a) - under(x0)).max(0.0))
                    };
                    let n = 20_000;
                    let mut sum = 15.0 * layer(7.5);
                    for (lo, hi) in [(15.0, 17.0), (17.0, 20.0)] {
                        let h = (hi - lo) / f64::from(n);
                        let mut t = layer(lo) + layer(hi);
                        for i in 1..n {
                            t += f64::from(if i % 2 == 1 { 4 } else { 2 })
                                * layer(lo + f64::from(i) * h);
                        }
                        sum += t * h / 3.0;
                    }
                    let e = edge_at(&b, [60.0, 40.0, 8.0])?;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(v0 - sum, 1e-8),
                    ))
                })
            },
        );
    }
}

/// `blend_hollow.rs`: rounds that would open into the hollow behind a thin wall.
fn hollow(cs: &mut Vec<Case>) {
    let f = "blend_hollow.rs";
    let quarter = 1.0 - PI / 4.0;
    let thin = || {
        minus(
            &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
            &bx([-50.0, -30.0, -1.0], [100.0, 60.0, 41.0]),
        )
    };
    let stepped = || {
        let part = minus(
            &bx([-52.0, -32.0, 0.0], [104.0, 64.0, 42.0]),
            &bx([-50.0, -30.0, -1.0], [98.6, 60.0, 41.0]),
        );
        minus(&part, &bx([48.6, -30.0, -1.0], [1.4, 60.5, 41.0]))
    };
    let blind = move || minus(&stepped(), &cyl([0.0, 20.0, 39.0], 1.0, 1.5));
    let u_shell = || {
        let b = minus(
            &bx([0.0; 3], [60.0, 20.0, 50.0]),
            &bx([3.0, -1.0, -1.0], [54.0, 22.0, 48.0]),
        );
        let es = edges_at(&b, &[[3.0, 10.0, 47.0], [57.0, 10.0, 47.0]])?;
        blend_body(&b, &[round(&es, 15.0)], &BlendOptions::default()).map_err(|e| match e {
            Ok(e) => landed(&e),
            Err(o) => o,
        })
    };
    let top = [0.0, 32.0, 42.0];
    let inside = [0.0, 30.0, 40.0];
    let id = format!("{f}::a_round_through_a_thin_wall_is_refused_as_breaking_through");
    case(cs, format!("{id}#r7"), move || {
        go(|| {
            let b = thin();
            let e = edge_at(&b, top)?;
            Ok(blend(
                &b,
                &[round(&[e], 7.0)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    for r in [5.0, 6.8] {
        case(cs, format!("{id}#r{r}"), move || {
            go(|| {
                let b = thin();
                let e = edge_at(&b, top)?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(39552.0 - quarter * r * r * 104.0, 1e-7),
                ))
            })
        });
    }
    case(cs, format!("{id}#top_and_inside_r5"), move || {
        go(|| {
            let b = thin();
            let es = edges_at(&b, &[top, inside])?;
            Ok(blend(
                &b,
                &[round(&es, 5.0)],
                &BlendOptions::default(),
                &Want::Volume(39552.0 - quarter * 25.0 * 4.0, 1e-7),
            ))
        })
    });
    let id = format!("{f}::a_round_past_an_inside_round_is_refused_as_breaking_through");
    let outer = [[0.0, 10.0, 50.0], [60.0, 10.0, 50.0]];
    case(cs, format!("{id}#r30"), move || {
        go(|| {
            let b = u_shell()?;
            let es = edges_at(&b, &outer)?;
            Ok(blend(
                &b,
                &[round(&es, 30.0)],
                &BlendOptions::default(),
                &Want::Refusal,
            ))
        })
    });
    for r in [18.0, 25.0] {
        case(cs, format!("{id}#r{r}"), move || {
            go(|| {
                let b = u_shell()?;
                let es = edges_at(&b, &outer)?;
                let base = 60.0 * 20.0 * 50.0 - 54.0 * 20.0 * 47.0 + 2.0 * quarter * 225.0 * 20.0;
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(base - 2.0 * quarter * r * r * 20.0, 1e-7),
                ))
            })
        });
    }
    let id = format!("{f}::an_inside_round_holds_the_wall_an_outer_round_runs_over");
    for (name, sizes, want) in [
        ("r7_r7", [7.0, 7.0], 39_509.938_040_025_9),
        ("r13.8_r7", [13.8, 7.0], 36_353.196_528_043),
    ] {
        case(cs, format!("{id}#{name}"), move || {
            go(|| {
                let b = thin();
                let t = edge_at(&b, top)?;
                let i = edge_at(&b, inside)?;
                Ok(blend(
                    &b,
                    &[round(&[t], sizes[0]), round(&[i], sizes[1])],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-7),
                ))
            })
        });
    }
    case(
        cs,
        format!("{f}::a_concave_round_too_small_to_fill_is_no_fill#r8_r1"),
        move || {
            go(|| {
                let b = thin();
                let t = edge_at(&b, top)?;
                let i = edge_at(&b, inside)?;
                Ok(blend(
                    &b,
                    &[round(&[t], 8.0), round(&[i], 1.0)],
                    &BlendOptions::default(),
                    &Want::Refusal,
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::an_inside_round_meeting_another_round_is_no_fill"),
        move || {
            go(|| {
                let b = thin();
                let es = edges_at(&b, &[top, inside, [50.0, 0.0, 40.0]])?;
                // Judged by truth, not the pin's refusal (research 80 `BL40`): the top
                // round's arc lies in the concave rounds' material, which meet in a mitre
                // at the hollow's corner; the hollow box's 39552 plus the fillet section
                // `A` over the concave runs (100 + 60 less the mitre's centroid offset
                // `x r`, twice) less `A` over the top round's 104.
                let a = (1.0 - PI / 4.0) * 49.0;
                let pi = PI;
                let x = (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
                let v = 39552.0 + a * (160.0 - 14.0 * x - 104.0);
                Ok(blend(
                    &b,
                    &[round(&es, 7.0)],
                    &BlendOptions::default(),
                    &Want::Volume(v, 1e-9),
                ))
            })
        },
    );
    for (name, two) in [("with_the_inside_round", true), ("alone", false)] {
        case(
            cs,
            format!("{f}::a_hollow_running_on_past_the_inside_round_is_refused#{name}"),
            move || {
                go(|| {
                    let b = stepped();
                    let mut es = vec![edge_at(&b, top)?];
                    if two {
                        es.push(edge_at(&b, inside)?);
                    }
                    Ok(blend(
                        &b,
                        &[round(&es, 7.0)],
                        &BlendOptions::default(),
                        &Want::Refusal,
                    ))
                })
            },
        );
    }
    for (name, make) in [
        (
            "stepped",
            Box::new(stepped) as Box<dyn Fn() -> Brep + Send + Sync>,
        ),
        ("blind_hole", Box::new(blind)),
    ] {
        case(
            cs,
            format!("{f}::a_curved_face_clear_of_the_band_leaves_its_stretches_judged#{name}"),
            move || {
                go(|| {
                    let b = make();
                    let e = edge_at(&b, top)?;
                    Ok(blend(
                        &b,
                        &[round(&[e], 6.5)],
                        &BlendOptions::default(),
                        &Want::Refusal,
                    ))
                })
            },
        );
    }
}

/// The arm and boss of `tangent_rollover.rs`: a rectangle with a half disc on one side, swept 5.
fn arm_and_boss() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(
            p(-54.0, -90.0),
            p(-72.0, -90.0),
            p(-36.0, -90.0),
            Sense::Forward,
        ),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn boss_round_area(r: f64) -> f64 {
    let (bx, by, rb) = (-54.0, -90.0, 18.0);
    let cy = -65.0 - r;
    let cx = bx + ((rb + r).powi(2) - (cy - by).powi(2)).sqrt();
    let line = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |ox: f64, oy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + ox * rad * (to.sin() - from.sin())
            - oy * rad * (to.cos() - from.cos()))
    };
    let toward_b = (by - cy).atan2(bx - cx);
    let from_b = toward_b - PI;
    let total = line((-36.0, -65.0), (cx, -65.0))
        + arc(cx, cy, r, PI / 2.0, toward_b)
        + arc(bx, by, rb, from_b, 0.0)
        + line((-36.0, -90.0), (-36.0, -65.0));
    total.abs()
}

fn boss_rounds(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs::a_round_past_a_side_running_into_a_boss_rolls_onto_the_boss";
    for r in [26.0, 28.0, 30.0] {
        case(cs, format!("{f}#r{r}"), move || {
            go(|| {
                let b = arm_and_boss();
                let e = edge_at(&b, [-36.0, -65.0, 2.5])?;
                let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
                let want = 5.0 * (profile + boss_round_area(r));
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-6 / want),
                ))
            })
        });
    }
    for r in [38.0, 40.0] {
        case(cs, format!("{f}#r{r}_refused"), move || {
            go(|| {
                let b = arm_and_boss();
                let e = edge_at(&b, [-36.0, -65.0, 2.5])?;
                Ok(blend(
                    &b,
                    &[round(&[e], r)],
                    &BlendOptions::default(),
                    &Want::Refusal,
                ))
            })
        });
    }
}

/// `wr697_end_and_join.rs`: closed forms of ends and joins.
fn ends_and_joins(cs: &mut Vec<Case>) {
    let f = "wr697_end_and_join.rs";
    case(
        cs,
        format!("{f}::a_square_bar_rounded_on_its_four_long_edges_is_a_rod"),
        || {
            go(|| {
                let b = bx([0.0; 3], [20.0, 4.0, 4.0]);
                let es = edges_at(
                    &b,
                    &[
                        [10.0, 0.0, 0.0],
                        [10.0, 4.0, 0.0],
                        [10.0, 0.0, 4.0],
                        [10.0, 4.0, 4.0],
                    ],
                )?;
                Ok(blend(
                    &b,
                    &[round(&es, 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(80.0 * PI, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_mixed_convexity_end_on_a_sloped_wall_has_its_closed_form"),
        || {
            go(|| {
                // the upper block's profile in (x, z), swept along y: local y is -z
                let doc = Document::default();
                let pts = [(0.0, 10.0), (20.0, 10.0), (17.0, 20.0), (0.0, 20.0)];
                let p = |q: (f64, f64)| Point2::new(q.0, -q.1);
                let segs: Vec<Segment> = (0..4)
                    .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % 4])))
                    .collect();
                let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                let fr = Frame::new(
                    Point3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let upper = scx_make::extrude(
                    &region,
                    &fr,
                    Span::new(mm(0.0), mm(30.0)),
                    &mut PlainCx::new().cx(&doc),
                )
                .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
                .body;
                let b = union(&bx([0.0; 3], [40.0, 30.0, 10.0]), &upper);
                let e = edge_at(&b, [30.0, 0.0, 10.0])?;
                let want = 17550.0 - 78.0 + 19.4 * PI;
                Ok(blend(
                    &b,
                    &[round(&[e], 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_cut_ball_s_rim_joins_on_its_shared_sections"),
        || {
            go(|| {
                let ball = scx_make::sphere(
                    &Frame::WORLD,
                    mm(10.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .map_err(|e| Out::Unsupported(format!("sphere {e:?}").replace(' ', "_")))?
                .body;
                let b = minus(&ball, &bx([-20.0, -20.0, 4.0], [40.0, 40.0, 20.0]));
                let q = 42.0_f64.sqrt();
                let mut es = edges_at(&b, &[[q, q, 4.0], [-q, -q, 4.0]])?;
                es.dedup();
                Ok(blend(
                    &b,
                    &[round(&es, 2.0)],
                    &BlendOptions::default(),
                    &Want::Volume(3_261.518_762_521_006, 1e-9),
                ))
            })
        },
    );
    case(
        cs,
        format!("{f}::a_tee_s_closed_saddle_is_a_closed_join"),
        || {
            go(|| {
                let doc = Document::default();
                let fr = Frame::new(
                    Point3::new(-50.0, 0.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                )
                .unwrap();
                let pipe =
                    scx_make::cylinder(&fr, mm(20.0), mm(100.0), &mut PlainCx::new().cx(&doc))
                        .map_err(|e| Out::Unsupported(format!("cylinder {e:?}").replace(' ', "_")))?
                        .body;
                let b = union(&pipe, &cyl([0.0; 3], 8.0, 40.0));
                let h = 0.5_f64.sqrt() * 8.0;
                let e = edge_at(&b, [h, h, 368.0_f64.sqrt()])?;
                let want = 129_829.952_905_668_95;
                Ok(blend(
                    &b,
                    &[round(&[e], 3.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 5e-3 / want),
                ))
            })
        },
    );
}

/// `issue_3045_round_at_plate_arc_end.rs`: a round on the edge where a plate's straight side
/// meets its arc end, removing the area between the corner, the side, the arc and the round.
fn plate_arc_end(cs: &mut Vec<Case>) {
    let f = "issue_3045_round_at_plate_arc_end.rs";
    case(
        cs,
        format!("{f}::the_round_builds_for_every_radius#straight_end"),
        || {
            go(|| {
                let b = bx([0.0; 3], [100.0, 30.0, 8.0]);
                let e = edge_at(&b, [100.0, 0.0, 4.0])?;
                let want = 8.0 * (3000.0 - spandrel(10.0));
                Ok(blend(
                    &b,
                    &[round(&[e], 10.0)],
                    &BlendOptions::default(),
                    &Want::Volume(want, 1e-9),
                ))
            })
        },
    );
    let rows: Vec<(f64, f64)> = [3.0, 6.0, 6.25, 6.3, 6.5, 7.0, 10.0, 11.8, 11.9, 12.0]
        .iter()
        .map(|&r| (1.0, r))
        .chain([6.0, 12.5, 13.0, 20.0].iter().map(|&r| (2.0, r)))
        .collect();
    for (sc, r) in rows {
        case(
            cs,
            format!("{f}::the_round_builds_for_every_radius#scale{sc}_r{r}"),
            move || {
                go(|| {
                    let (cx, cy, rc, t) = (93.75 * sc, 15.0 * sc, 16.25 * sc, 8.0 * sc);
                    let doc = Document::default();
                    let p = |x: f64, y: f64| Point2::new(x, y);
                    let segs = vec![
                        Segment::line(p(0.0, 0.0), p(100.0 * sc, 0.0)),
                        Segment::arc(
                            p(cx, cy),
                            p(100.0 * sc, 0.0),
                            p(100.0 * sc, 30.0 * sc),
                            Sense::Forward,
                        ),
                        Segment::line(p(100.0 * sc, 30.0 * sc), p(0.0, 30.0 * sc)),
                        Segment::line(p(0.0, 30.0 * sc), p(0.0, 0.0)),
                    ];
                    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                    let b = scx_make::extrude(
                        &region,
                        &Frame::WORLD,
                        Span::new(mm(0.0), mm(t)),
                        &mut PlainCx::new().cx(&doc),
                    )
                    .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
                    .body;
                    let e = edge_at(&b, [100.0 * sc, 0.0, t / 2.0])?;
                    let turn = 2.0 * (cy / rc).asin();
                    let volume = t * (3000.0 * sc * sc + rc * rc / 2.0 * (turn - turn.sin()));
                    let fx = cx + ((rc - r).powi(2) - (cy - r).powi(2)).sqrt();
                    let contact = (r - cy).atan2(fx - cx);
                    let corner = (-cy).atan2(100.0 * sc - cx);
                    let arc = |(ox, oy): (f64, f64), rad: f64, a: f64, b: f64| {
                        0.5 * (rad * rad * (b - a)
                            + ox * rad * (b.sin() - a.sin())
                            + oy * rad * (a.cos() - b.cos()))
                    };
                    let removed = (arc((fx, r), r, -PI / 2.0, contact)
                        + arc((cx, cy), rc, contact, corner))
                    .abs();
                    let want = volume - t * removed;
                    Ok(blend(
                        &b,
                        &[round(&[e], r)],
                        &BlendOptions::default(),
                        &Want::Volume(want, 1e-6 / want),
                    ))
                })
            },
        );
    }
}

// ---------------------------------------------------------------------------------------
// The fin on the tube (`tangent_rollover.rs`, #19476 and #19505)

/// The tube's radius, the Root rounds' radius, the fin's thickness and the height of its top.
const TUBE: f64 = 10.0;
const ROOT: f64 = 1.0;
const FIN: f64 = 0.62;
const FIN_TOP: f64 = 55.0;

/// #19476's part with its fin at `y0`: a tube of radius [`TUBE`] and height 75 about z (its
/// seam the ruling x = 10, y = 0) with a fin 6 long, [`FIN`] thick and [`FIN_TOP`] high on it
/// at x = 9..15, its sides the planes y = `y0` and y = `y0` + [`FIN`], the fin's root rounded
/// [`ROOT`] on both sides.
fn tube_with_fin(y0: f64) -> Result<Brep, Out> {
    let b = union(
        &cyl([0.0; 3], TUBE, 75.0),
        &bx([9.0, y0, 0.0], [6.0, FIN, FIN_TOP]),
    );
    let on_tube = |y: f64| [(TUBE * TUBE - y * y).sqrt(), y, 30.0];
    let roots = edges_at(&b, &[on_tube(y0 + FIN), on_tube(y0)])?;
    blend_body(&b, &[round(&roots, ROOT)], &BlendOptions::default()).map_err(|e| match e {
        Ok(e) => landed(&e),
        Err(o) => o,
    })
}

/// One side of the fin (the plane y = `y`, its Root round's axis at y = `yc`): W, where the
/// Root round's top arc meets the side's top edge; V, where that arc meets the tube; and W's
/// distance from the tube's axis.
fn fin_side(y: f64, yc: f64) -> ([f64; 2], [f64; 2], f64) {
    let d = TUBE + ROOT;
    let cx = (d * d - yc * yc).sqrt();
    ([cx, y], [TUBE / d * cx, TUBE / d * yc], cx.hypot(y))
}

/// The volume the fin top's round `r` adds: the torus the ball sweeps about the tube's axis
/// (its centre [`TUBE`] + r from the axis, r above the fin's top) over the fin top's face, cut
/// flush with the fin's sides and the Root rounds continued upward. At distance p from the
/// axis the torus stands r - sqrt(r^2 - (TUBE + r - p)^2) above the top, and the face spans
/// the angle from one side to the other: on each side the Root round's arc up to W, then the
/// side's line. With p = TUBE + r - r sin(phi) the integrand is smooth; Simpson's rule between
/// the values of phi where a side's boundary passes W.
fn fin_top_round_volume(y0: f64, r: f64) -> f64 {
    let y1 = y0 + FIN;
    let d = TUBE + ROOT;
    let (_, _, wp) = fin_side(y1, y1 + ROOT);
    let (_, _, wm) = fin_side(y0, y0 - ROOT);
    let centre = |yc: f64| yc.atan2((d * d - yc * yc).sqrt());
    let (ap, am) = (centre(y1 + ROOT), centre(y0 - ROOT));
    let span = |p: f64| {
        let delta = ((p * p + d * d - ROOT * ROOT) / (2.0 * d * p))
            .min(1.0)
            .acos();
        let hi = if p < wp { ap - delta } else { (y1 / p).asin() };
        let lo = if p < wm { am + delta } else { (y0 / p).asin() };
        hi - lo
    };
    let f = |phi: f64| {
        let p = TUBE + r - r * phi.sin();
        r * (1.0 - phi.cos()) * p * span(p) * r * phi.cos()
    };
    let mut cuts = vec![0.0, PI / 2.0];
    for w in [wp, wm] {
        let s = (TUBE + r - w) / r;
        if s > 0.0 && s < 1.0 {
            cuts.push(s.asin());
        }
    }
    cuts.sort_by(f64::total_cmp);
    let simpson = |a: f64, b: f64| {
        let n = 4000;
        let h = (b - a) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (f(a) + f(b) + inner) * h / 3.0
    };
    cuts.windows(2).map(|w| simpson(w[0], w[1])).sum()
}

/// The fin top's round `r` on [`tube_with_fin`]`(y0)`, asked on the fin top's edge against the
/// tube, judged against the input's volume plus [`fin_top_round_volume`].
fn fin_top_round(y0: f64, r: f64) -> Out {
    go(|| {
        let b = tube_with_fin(y0)?;
        let y = y0 + 0.2;
        let e = edge_at(&b, [(TUBE * TUBE - y * y).sqrt(), y, FIN_TOP])?;
        let before = scx_volume(&b).map_err(|e| Out::Differs(format!("input_volume? {e}")))?;
        let v = before + fin_top_round_volume(y0, r);
        let want = Want::Volume(v, 1e-6 / v);
        Ok(blend(
            &b,
            &[round(&[e], r)],
            &BlendOptions::default(),
            &want,
        ))
    })
}

/// The `a_fin_top_*` tests of `tangent_rollover.rs`: the corner Roll-over's concave chain asked
/// on its own (#19476), and its seam turn where the tube's seam lies in a fin side (#19505).
fn fin_on_tube(cs: &mut Vec<Case>) {
    let f = "tangent_rollover.rs";
    let stays = "a_fin_top_round_that_stays_on_the_root_rounds_adds_the_closed_form";
    for (y0, r) in [(-0.62, 0.5), (-0.62, 0.85), (-0.31, 0.85)] {
        case(cs, format!("{f}::{stays}#{y0}_{r}"), move || {
            fin_top_round(y0, r)
        });
    }
    for (name, y0) in [
        (
            "a_fin_top_round_past_the_fin_s_sides_rolls_over_the_root_rounds",
            -0.31,
        ),
        (
            "a_fin_top_round_on_a_tube_with_its_seam_elsewhere_rolls_over_the_root_rounds",
            2.0,
        ),
        (
            "a_fin_top_round_whose_seam_lies_in_the_fin_s_side_rolls_over_the_root_rounds",
            -0.62,
        ),
    ] {
        case(cs, format!("{f}::{name}"), move || fin_top_round(y0, 1.0));
    }
    // the pin refuses 0.93 by its tube's seam vertex, which scx's tube has not: judged against
    // the closed form (bug:fin-top-round-refused-at-seam-section, row PF1054)
    case(
        cs,
        format!("{f}::a_fin_top_round_whose_seam_lies_in_the_fin_s_side_stays_refused_at_0_93"),
        || fin_top_round(-0.62, 0.93),
    );
}

/// `blend.fillet_executive_p3`'s six `box_diff_cyl` goldens rows (#18640): a 10 mm cube about
/// the origin less a 2.5 mm cylinder along x on the top face's centre line, 5 mm long, every
/// edge rounded. The opening's four corners are mixed (two convex edges, one concave), where
/// the pin builds its WR-613 face-sided corner patch. No closed form holds for those corners,
/// so each row is judged against the pin's volume at its mass record's accuracy (1e-4). The
/// `curve-sih` rows set the pin's curve-blend smoothing step, which scx has no ask for, so
/// `r0.1`, `step2` and `source-file` ask the same round here.
fn box_diff_cyl(cs: &mut Vec<Case>) {
    let id = "blend_fillet_executive_p3::box_diff_cyl_all_edges";
    for (row, r, v) in [
        ("curve-sih-r0.1", 0.1, 950.647_934_614_294_3),
        ("curve-sih-r0.25", 0.25, 949.276_353_552_611_3),
        ("curve-sih-r0.5", 0.5, 944.477_109_231_439),
        ("curve-sih-r1.0", 1.0, 925.949_013_406_605_9),
        ("curve-sih-step2", 0.1, 950.647_934_614_294_3),
        ("source-file", 0.1, 950.648_098_797_075_1),
    ] {
        case(cs, format!("{id}#{row}"), move || {
            go(|| {
                let pocket = scx_make::cylinder(
                    &Frame::new(
                        Point3::new(-2.5, 5.0, 0.0),
                        Vec3::new(1.0, 0.0, 0.0),
                        Vec3::new(0.0, 1.0, 0.0),
                    )
                    .unwrap(),
                    mm(2.5),
                    mm(5.0),
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap()
                .body;
                let b = minus(&bx([-5.0, -5.0, -5.0], [10.0, 10.0, 10.0]), &pocket);
                let all: Vec<_> = b.edges().map(|e| e.id()).collect();
                Ok(blend(
                    &b,
                    &[round(&all, r)],
                    &BlendOptions::default(),
                    &Want::Volume(v, 1e-4),
                ))
            })
        });
    }
}

/// #24283's `17346` corpus cases (the pin records their blends' operands as built steps, so
/// `t_fillets` cannot replay them): a round larger than the corner cylinder it runs past, built
/// here from scx's own block and boolean, judged against each case's closed-form volume.
fn tight_corners(cs: &mut Vec<Case>) {
    let f = "fillets/17346";
    // the 40 x 20 x 20 block with the 20 x 10 x 10 pocket open at its front and top, its two
    // vertical corners rounded 2, then the floor's tangent chain rounded `big`
    for (big, v) in [(4.0, 14_139.952_832_593_157), (5.0, 14_204.941_040_741_447)] {
        case(
            cs,
            format!("{f}-pocket-floor-round-r{big}-over-r2-corners"),
            move || {
                go(|| {
                    let b = minus(
                        &bx([0.0; 3], [40.0, 20.0, 20.0]),
                        &bx([10.0, -1.0, 10.0], [20.0, 11.0, 11.0]),
                    );
                    let d = 1.0 / 2f64.sqrt();
                    let arc =
                        |x: f64, s: f64| [x + s * 2.0 * (1.0 - d), 10.0 - 2.0 * (1.0 - d), 10.0];
                    Ok(steps(
                        &b,
                        &[
                            Step::Round(vec![[10.0, 10.0, 15.0], [30.0, 10.0, 15.0]], 2.0),
                            Step::RoundNear(
                                vec![
                                    [20.0, 10.0, 10.0],
                                    [30.0, 4.0, 10.0],
                                    arc(30.0, -1.0),
                                    arc(10.0, 1.0),
                                    [10.0, 4.0, 10.0],
                                ],
                                big,
                            ),
                        ],
                        &Want::Volume(v, 1e-9),
                    ))
                })
            },
        );
    }
    // its convex dual: the block's four vertical edges rounded 2, then its whole top loop 5
    case(
        cs,
        format!("{f}-convex-box-top-round-r5-over-r2-corners"),
        || {
            go(|| {
                let b = bx([0.0; 3], [40.0, 20.0, 20.0]);
                let c = 2.0 * (1.0 - 1.0 / 2f64.sqrt());
                Ok(steps(
                    &b,
                    &[
                        Step::Round(
                            vec![
                                [40.0, 20.0, 10.0],
                                [0.0, 20.0, 10.0],
                                [0.0, 0.0, 10.0],
                                [40.0, 0.0, 10.0],
                            ],
                            2.0,
                        ),
                        Step::RoundNear(
                            vec![
                                [0.0, 10.0, 20.0],
                                [c, c, 20.0],
                                [20.0, 0.0, 20.0],
                                [40.0 - c, c, 20.0],
                                [40.0, 10.0, 20.0],
                                [40.0 - c, 20.0 - c, 20.0],
                                [20.0, 20.0, 20.0],
                                [c, 20.0 - c, 20.0],
                            ],
                            5.0,
                        ),
                    ],
                    &Want::Volume(15_341.179_788_058_147, 1e-9),
                ))
            })
        },
    );
}

/// #24585's design (`fuzz_seed_73_boolean_join`, step 6): the prism of a 45 x 25 rectangle and
/// the arc through (-10, 12.5) on its side x = 0, 27.5 tall; its back face meets the arc at a
/// shallow kink (12.7 degrees). The arc side's back edge and the back face's foot are rounded
/// 3, the two rounds meeting at the corner (0, 25, 0) with the arc's foot sharp. Truth: the
/// prism less the union of the two rounds' cut-offs, slice by slice a closed form in
/// circle-segment primitives (the foot round's strip above y = 22 + sqrt(9 - (3 - z)^2) running
/// on to the arc, and the kink round's circle about (0.3558, 22) beyond the mitre
/// x = z - 3 + 0.3558), integrated over z by Gauss-Legendre in z = 3 - 3 cos t, split where the
/// mitre leaves the kink round (100 and 200 nodes agree to the last digit). The foot round's cut
/// on the arc is marched (Sampled), 8e-10 off.
const SEED_73_FILLET: f64 = 35_972.084_978_098_23;

fn shallow_kink_corner(cs: &mut Vec<Case>) {
    case(
        cs,
        "boolean_regression_tests.rs::fuzz_seed_73_boolean_join_builds#fillet",
        || {
            go(|| {
                let doc = Document::default();
                let p = |x: f64, y: f64| Point2::new(x, y);
                let segs = vec![
                    Segment::line(p(0.0, 0.0), p(45.0, 0.0)),
                    Segment::line(p(45.0, 0.0), p(45.0, 25.0)),
                    Segment::line(p(45.0, 25.0), p(0.0, 25.0)),
                    Segment::arc(p(2.8125, 12.5), p(0.0, 25.0), p(0.0, 0.0), Sense::Forward),
                ];
                let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                let b = scx_make::extrude(
                    &region,
                    &Frame::WORLD,
                    Span::new(mm(0.0), mm(27.5)),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap()
                .body;
                let es = edges_at(&b, &[[0.0, 25.0, 13.75], [22.5, 25.0, 0.0]])?;
                Ok(blend(
                    &b,
                    &[round(&es, 3.0)],
                    &BlendOptions::default(),
                    &Want::Volume(SEED_73_FILLET, 1e-9),
                ))
            })
        },
    );
}

// ---------------------------------------------------------------------------------------
// The lobed disc (`blend.rs`, #23675): a round whose rail never reaches the side edge that
// dips beside it

/// The lobe arcs' radius.
const LOBE_R: f64 = 7.0;

/// The 12-lobed disc's lobe `i`: the centre of its tip arc (radius [`LOBE_R`], 48 from the
/// axis) and the arc's start and end angles about it (110 degrees).
fn lobe(i: usize) -> ([f64; 2], f64, f64) {
    let theta_mid = (i as f64 + 0.5) * std::f64::consts::TAU / 12.0;
    let c = [48.0 * theta_mid.cos(), 48.0 * theta_mid.sin()];
    let half = 55.0_f64.to_radians();
    (c, theta_mid - half, theta_mid + half)
}

/// The cubic Bezier from valley `i` (40 from the axis) to lobe `i`'s start: its control points
/// sit 43 and `bulge` from the axis, 4 and 7 degrees from the valley.
fn spline_before_lobe(i: usize, bulge: f64) -> [[f64; 2]; 4] {
    let theta_i = i as f64 * std::f64::consts::TAU / 12.0;
    let pt = |r: f64, a: f64| [r * a.cos(), r * a.sin()];
    let (c, start, _) = lobe(i);
    [
        pt(40.0, theta_i),
        pt(43.0, theta_i + 4.0_f64.to_radians()),
        pt(bulge, theta_i + 7.0_f64.to_radians()),
        [c[0] + LOBE_R * start.cos(), c[1] + LOBE_R * start.sin()],
    ]
}

/// The pin's 12-lobed disc, `height` thick: lobe tip arcs joined by cubic splines through the
/// valleys (each lobe's second spline the first's mirror image about the lobe's middle). At
/// `bulge` 47 the spline dips inside its lobe's circle by more than half a millimetre before
/// the lobe, at 49 by less (0.37 at the nearest), at 50 it leaves the arc tangentially within
/// the kernel's tolerance.
fn lobed_disc(height: f64, bulge: f64) -> Result<Brep, Out> {
    let doc = Document::default();
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut segs = Vec::new();
    for i in 0..12 {
        let (c, start, end) = lobe(i);
        let before = spline_before_lobe(i, bulge);
        segs.push(Segment::cubic(
            p(before[0]),
            p(before[1]),
            p(before[2]),
            p(before[3]),
        ));
        segs.push(Segment::arc(
            p(c),
            p([c[0] + LOBE_R * start.cos(), c[1] + LOBE_R * start.sin()]),
            p([c[0] + LOBE_R * end.cos(), c[1] + LOBE_R * end.sin()]),
            Sense::Forward,
        ));
        let theta_mid = (i as f64 + 0.5) * std::f64::consts::TAU / 12.0;
        let mirror = |q: [f64; 2]| {
            let (cs, sn) = ((2.0 * theta_mid).cos(), (2.0 * theta_mid).sin());
            [cs * q[0] + sn * q[1], sn * q[0] - cs * q[1]]
        };
        segs.push(Segment::cubic(
            p(mirror(before[3])),
            p(mirror(before[2])),
            p(mirror(before[1])),
            p(mirror(before[0])),
        ));
    }
    let region = Region::new(segs, vec![], doc.resolution())
        .map_err(|e| Out::Unsupported(format!("region {e:?}").replace(' ', "_")))?;
    Ok(scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(height)),
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| Out::Unsupported(format!("extrude {e:?}").replace(' ', "_")))?
    .body)
}

/// The pin's closed form of the volume a round of radius `r` on lobe 0's arc takes off past
/// one of its vertices, by Pappus about the lobe's axis: at each station past the vertex the
/// section between the rail on the top face (`R - r` from the axis) and the spline's edge
/// (`rho` from the axis), above the torus, with first moment
/// `m(rho) = ∫_{R-r}^{rho} x (r - sqrt(r^2 - (x - R + r)^2)) dx` in closed form, integrated over
/// the spline's angle from the vertex back to where the spline reaches the rail or, where it
/// never does, to its nearest approach (the capped End). Returns the volume and whether the
/// spline reaches the rail.
fn run_on_past_vertex(bulge: f64, r: f64) -> (f64, bool) {
    let a = LOBE_R - r;
    let moment = |rho: f64| {
        let u = (rho - a).clamp(0.0, r);
        let q = (r * r - u * u).max(0.0).sqrt();
        r * (u * u / 2.0 + a * u) + q.powi(3) / 3.0
            - r.powi(3) / 3.0
            - a * ((u / 2.0) * q + (r * r / 2.0) * (u / r).clamp(-1.0, 1.0).asin())
    };
    let (c, _, _) = lobe(0);
    let p = spline_before_lobe(0, bulge);
    let at = |t: f64| {
        let b = [
            (1.0 - t).powi(3),
            3.0 * t * (1.0 - t).powi(2),
            3.0 * t * t * (1.0 - t),
            t.powi(3),
        ];
        let x = (0..4).map(|k| b[k] * p[k][0]).sum::<f64>() - c[0];
        let y = (0..4).map(|k| b[k] * p[k][1]).sum::<f64>() - c[1];
        (x.hypot(y), y.atan2(x))
    };
    let n: i32 = 200_000;
    let mut volume = 0.0;
    let mut prev = at(1.0);
    let mut t_prev = 1.0;
    for i in 1..=n {
        let t = 1.0 - f64::from(i) / f64::from(n);
        let (rho, phi) = at(t);
        if rho < a {
            let f = (prev.0 - a) / (prev.0 - rho);
            let phi_x = prev.1 + f * (phi - prev.1);
            volume += 0.5 * (moment(prev.0) + moment(a)) * (phi_x - prev.1).abs();
            return (volume, true);
        }
        if rho > prev.0 && i > 1 {
            let (mut lo, mut hi) = (t, t_prev + (t_prev - t));
            let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..200 {
                let c1 = hi - gold * (hi - lo);
                let c2 = lo + gold * (hi - lo);
                if at(c1).0 < at(c2).0 {
                    hi = c2;
                } else {
                    lo = c1;
                }
            }
            let dip = at(0.5 * (lo + hi));
            volume += 0.5 * (moment(prev.0) + moment(dip.0)) * (dip.1 - prev.1).abs();
            return (volume, false);
        }
        volume += 0.5 * (moment(prev.0) + moment(rho)) * (phi - prev.1).abs();
        prev = (rho, phi);
        t_prev = t;
    }
    (volume, false)
}

/// The volume a round of radius `r` on a lobe arc takes off between its two vertices: the
/// section between the rails less the quarter disc, swept over the arc's 110 degrees (Pappus).
fn capped_round(r: f64) -> f64 {
    let rho = LOBE_R;
    (r * r * (rho - r / 2.0) - (PI * r * r / 4.0) * (rho - r + 4.0 * r / (3.0 * PI)))
        * 110.0_f64.to_radians()
}

/// Rounds lobe 0's top arc edge of the disc at `bulge` with radius 0.5. With `removed`
/// `Some((off, tol))` the round must take `off` off the disc's own volume within `tol` (the
/// pin's test measures what the round removes); with `None` it must refuse.
fn round_lobe(bulge: f64, removed: Option<(f64, f64)>) -> Out {
    go(|| {
        let height = 10.0;
        let theta_mid = 15.0_f64.to_radians();
        let b = lobed_disc(height, bulge)?;
        let e = edge_at(&b, [55.0 * theta_mid.cos(), 55.0 * theta_mid.sin(), height])?;
        let want = match removed {
            Some((off, tol)) => {
                let before = scx_volume(&b).map_err(|e| Out::Unsupported(e.replace(' ', "_")))?;
                Want::Volume(before - off, tol / (before - off))
            }
            None => Want::Refusal,
        };
        Ok(blend(
            &b,
            &[round(&[e], 0.5)],
            &BlendOptions::default(),
            &want,
        ))
    })
}

fn lobed_discs(cs: &mut Vec<Case>) {
    let r = 0.5;
    let built =
        move |bulge: f64| Some((capped_round(r) + 2.0 * run_on_past_vertex(bulge, r).0, 1e-6));
    let f = "blend.rs::a_round_whose_rail_never_reaches_the_dipping_side_edge_is_capped_past_the_vertex";
    for bulge in [47.0, 49.0] {
        case(cs, format!("{f}#bulge{bulge}"), move || {
            round_lobe(bulge, built(bulge))
        });
    }
    case(cs, format!("{f}#bulge50_smooth"), move || {
        round_lobe(50.0, Some((capped_round(r), 1e-7)))
    });
    let f = "blend.rs::the_volume_is_continuous_where_the_side_edge_stops_reaching_the_rail";
    for bulge in [48.0, 48.05, 48.1, 48.11, 48.2, 48.3, 48.5, 49.5] {
        case(cs, format!("{f}#bulge{bulge}"), move || {
            round_lobe(bulge, built(bulge))
        });
    }
    case(cs, format!("{f}#bulge48.13"), || round_lobe(48.13, None));
}

/// The pin's `window_plate`: a 240 x 10 x 160 plate with a window through it, its outline two
/// clamped uniform cubic B-splines in (x, z) whose joins at `x = 0` turn by `atan(d / 25)`
/// (tangent at `d = 0`). The window's spans as cubic Beziers. With `one`, each half is one
/// cubic instead (scx's case, the same joins without the joins between spans).
fn window_spans(d: f64, one: bool) -> Vec<[(f64, f64); 4]> {
    if one {
        // each cubic split at its middle (de Casteljau), a region's piece turning less than
        // a half turn
        let halves = |c: [(f64, f64); 4]| {
            let mid = |a: (f64, f64), b: (f64, f64)| (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1));
            let (p01, p12, p23) = (mid(c[0], c[1]), mid(c[1], c[2]), mid(c[2], c[3]));
            let (p012, p123) = (mid(p01, p12), mid(p12, p23));
            let m = mid(p012, p123);
            [[c[0], p01, p012, m], [m, p123, p23, c[3]]]
        };
        let right = halves([(0.0, -40.0), (107.0, -40.0), (107.0, 60.0), (0.0, 60.0)]);
        let left = halves([
            (0.0, 60.0),
            (-107.0, 60.0 + d),
            (-107.0, -40.0 + d),
            (0.0, -40.0),
        ]);
        return right.into_iter().chain(left).collect();
    }
    window_controls(d)
        .iter()
        .flat_map(|half| {
            let pts: Vec<Point2> = half.iter().map(|q| Point2::new(q.0, q.1)).collect();
            scx_planar::spline::control_beziers(&pts, 3, scx_planar::spline::Closure::Open)
                .unwrap()
                .into_iter()
                .map(|b| {
                    let c = b.controls();
                    [0, 1, 2, 3].map(|i| (c[i].x, c[i].y))
                })
        })
        .collect()
}

/// The pin's `window_plate` outline: two cubic B-splines in (x, z) of nine control points
/// each on clamped uniform knots (six spans), meeting at x = 0 at z = 60 and z = -40. The
/// right half leaves and arrives along x; the left half's second and eighth control points are
/// raised by `d`, so its end tangents stand `atan(d / 25)` off x.
fn window_controls(d: f64) -> [[(f64, f64); 9]; 2] {
    let right = [
        (0.0, -40.0),
        (25.0, -40.0),
        (55.0, -38.0),
        (75.0, -20.0),
        (80.0, 10.0),
        (72.0, 40.0),
        (50.0, 58.0),
        (25.0, 60.0),
        (0.0, 60.0),
    ];
    let left = [
        (0.0, 60.0),
        (-25.0, 60.0 + d),
        (-50.0, 58.0),
        (-72.0, 40.0),
        (-80.0, 10.0),
        (-75.0, -20.0),
        (-55.0, -38.0),
        (-25.0, -40.0 + d),
        (0.0, -40.0),
    ];
    [right, left]
}

/// The outline's halves as the pin draws them, in the plane y = 0.
fn window_halves(d: f64) -> [scx_nurbs::NurbsCurve<3>; 2] {
    let knots: Vec<f64> = [0.0; 3]
        .into_iter()
        .chain((0..=6).map(|i| f64::from(i) / 6.0))
        .chain([1.0; 3])
        .collect();
    window_controls(d).map(|h| {
        scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(3, knots.clone()).unwrap(),
            h.iter().map(|q| [q.0, 0.0, q.1]).collect(),
            None,
        )
        .unwrap()
    })
}

/// The pin's window tool: the outline's two halves moved to `y = -10` and drawn along y
/// by 40, each half's wall one face, as the pin's extrude makes it.
fn window_tool(d: f64) -> Brep {
    let halves = window_halves(d);
    use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace};
    let (y0, y1) = (-10.0, 30.0);
    let at = |c: &scx_nurbs::NurbsCurve<3>, y: f64| {
        scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(3, c.knots().to_vec()).unwrap(),
            c.points().iter().map(|p| [p[0], y, p[2]]).collect(),
            None,
        )
        .unwrap()
    };
    let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let line = |a: Point3, b: Point3| {
        scx_curve::Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(
                scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[a.x, a.y, a.z], [b.x, b.y, b.z]],
                None,
            )
            .unwrap(),
        ))
    };
    let edge = |curve: scx_curve::Curve, ends: [usize; 2]| SplineEdge {
        curve,
        interval: unit,
        ends,
        accuracy: None,
    };
    let nurbs = |c: scx_nurbs::NurbsCurve<3>| scx_curve::Curve::Nurbs(std::sync::Arc::new(c));
    // A0 (0, y0, -40), B0 (0, y0, 60), A1 (0, y1, -40), B1 (0, y1, 60)
    let points = vec![
        Point3::new(0.0, y0, -40.0),
        Point3::new(0.0, y0, 60.0),
        Point3::new(0.0, y1, -40.0),
        Point3::new(0.0, y1, 60.0),
    ];
    let [right, left] = &halves;
    let edges = vec![
        edge(nurbs(at(right, y0)), [0, 1]),
        edge(nurbs(at(left, y0)), [1, 0]),
        edge(nurbs(at(right, y1)), [2, 3]),
        edge(nurbs(at(left, y1)), [3, 2]),
        edge(line(points[0], points[2]), [0, 2]),
        edge(line(points[1], points[3]), [1, 3]),
    ];
    // each wall the half's ruled net along y, as scx's extrude makes a cubic's
    let wall = |c: &scx_nurbs::NurbsCurve<3>| {
        let pts: Vec<[f64; 3]> = c
            .points()
            .iter()
            .flat_map(|p| [[p[0], y0, p[2]], [p[0], y1, p[2]]])
            .collect();
        let net = scx_nurbs_surface::Net::new(c.points().len(), 2, pts).unwrap();
        scx_surface::Surface::Nurbs(std::sync::Arc::new(
            scx_nurbs_surface::NurbsSurface::new(
                scx_nurbs::KnotVector::new(3, c.knots().to_vec()).unwrap(),
                scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                net,
                None,
            )
            .unwrap(),
        ))
    };
    let cap = |y: f64, n: f64| {
        scx_surface::Surface::Plane(scx_surface::Plane::new(
            Frame::new(
                Point3::new(0.0, y, 0.0),
                Vec3::new(0.0, n, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    };
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let body = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces: vec![
            // the walls' natural normals point into the window: the outside is behind
            SplineFace {
                surface: wall(right),
                front: r,
                loops: vec![vec![(0, f), (5, f), (2, r), (4, r)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: wall(left),
                front: r,
                loops: vec![vec![(1, f), (4, f), (3, r), (5, r)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: cap(y0, -1.0),
                front: f,
                loops: vec![vec![(0, f), (1, f)]],
                pcurves: Vec::new(),
            },
            SplineFace {
                surface: cap(y1, 1.0),
                front: f,
                loops: vec![vec![(2, r), (3, r)]],
                pcurves: Vec::new(),
            },
        ],
        kind: BodyKind::Solid,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_make::spline_body(&body, &cx).unwrap().body
}

/// The window's point and velocity on span `c` at `t`.
fn bezier(c: &[(f64, f64); 4], t: f64) -> ((f64, f64), (f64, f64)) {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let dw = [
        -3.0 * s * s,
        3.0 * s * s - 6.0 * s * t,
        6.0 * s * t - 3.0 * t * t,
        3.0 * t * t,
    ];
    let mix = |w: [f64; 4]| {
        (0..4).fold((0.0, 0.0), |a, i| {
            (a.0 + w[i] * c[i].0, a.1 + w[i] * c[i].1)
        })
    };
    (mix(w), mix(dw))
}

fn window_rim(cs: &mut Vec<Case>) {
    // a_window_rim_round_runs_through_its_near_tangent_joins (#23151): the rounds of the
    // window's front rim meet at its joins at a slight angle, the trims there proved
    // and scx's: each half one cubic, so the rounds run between the joins on one face each
    for (one, d) in [false, true]
        .into_iter()
        .flat_map(|one| [0.0, 0.002, 0.02, 0.05, 0.1, 0.2].map(|d| (one, d)))
    {
        let name = if one {
            "a_window_rim_of_two_cubics_rounds_through_its_near_tangent_joins"
        } else {
            "a_window_rim_round_runs_through_its_near_tangent_joins"
        };
        case(cs, format!("blend.rs::{name}#d{d}"), move || {
            go(|| {
                let spans = window_spans(d, one);
                // the pin's tool is its outline's two halves drawn along y, a face each; the
                // two cubics are a region's eight pieces extruded
                let cut = if one {
                    let doc = Document::default();
                    // the profile in (x, z), drawn on the plane y = 30 and cut back to y = -10
                    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
                    let segs: Vec<Segment> = spans
                        .iter()
                        .map(|c| Segment::cubic(p(c[0]), p(c[1]), p(c[2]), p(c[3])))
                        .collect();
                    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
                    let on = Frame::new(
                        Point3::new(0.0, 30.0, 0.0),
                        Vec3::new(0.0, -1.0, 0.0),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap();
                    scx_make::extrude(
                        &region,
                        &on,
                        Span::new(mm(0.0), mm(40.0)),
                        &mut PlainCx::new().cx(&doc),
                    )
                    .unwrap()
                    .body
                } else {
                    window_tool(d)
                };
                let b = minus(&bx([-120.0, 0.0, -70.0], [240.0, 10.0, 160.0]), &cut);
                // the outline's length and area, by 64 x 5-point Gauss on each span
                let (gx, gw) = (
                    [
                        0.0,
                        -0.538_469_310_105_683,
                        0.538_469_310_105_683,
                        -0.906_179_845_938_664,
                        0.906_179_845_938_664,
                    ],
                    [
                        0.568_888_888_888_889,
                        0.478_628_670_499_366,
                        0.478_628_670_499_366,
                        0.236_926_885_056_189,
                        0.236_926_885_056_189,
                    ],
                );
                let (mut length, mut area) = (0.0, 0.0);
                for c in &spans {
                    for k in 0..64 {
                        for (x, w) in gx.iter().zip(gw) {
                            let t = (f64::from(k) + 0.5 * (1.0 + x)) / 64.0;
                            let (q, v) = bezier(c, t);
                            length += w * 0.5 / 64.0 * v.0.hypot(v.1);
                            area += w * 0.5 / 64.0 * 0.5 * (q.0 * v.1 - q.1 * v.0);
                        }
                    }
                }
                // the rim's edges: one per span of the cubics, one per half of the pin's
                let at: Vec<[f64; 3]> = if one {
                    spans
                        .iter()
                        .map(|c| {
                            let (q, _) = bezier(c, 0.5);
                            [q.0, 0.0, q.1]
                        })
                        .collect()
                } else {
                    // (the pin's (+-80, 0, 10) lies about 2 off: its halves' middles here)
                    [3, 9]
                        .map(|i| {
                            let (q, _) = bezier(&spans[i], 0.0);
                            [q.0, 0.0, q.1]
                        })
                        .to_vec()
                };
                let es = at
                    .iter()
                    .map(|p| edge_near(&b, *p))
                    .collect::<Result<Vec<_>, _>>()?;
                let r = 1.0;
                let off = (1.0 - PI / 4.0) * r * r * length
                    + 2.0 * PI * (5.0 / 6.0 - PI / 4.0) * r.powi(3);
                let before = 240.0 * 10.0 * 160.0 - 10.0 * area.abs();
                Ok(blend(
                    &b,
                    &[round(&es, r)],
                    &BlendOptions::default(),
                    &Want::Volume(before - off, 1e-6 * off / (before - off)),
                ))
            })
        });
    }
}

fn all_cases() -> Vec<Case> {
    let mut cs = Vec::new();
    blend_rs(&mut cs);
    ball_corner(&mut cs);
    bead_chords(&mut cs);
    rollover(&mut cs);
    shallow(&mut cs);
    tolerances_and_refusals(&mut cs);
    post_feet(&mut cs);
    solids(&mut cs);
    ladders(&mut cs);
    chamfer_corner(&mut cs);
    walls(&mut cs);
    hollow(&mut cs);
    boss_rounds(&mut cs);
    fin_on_tube(&mut cs);
    ends_and_joins(&mut cs);
    plate_arc_end(&mut cs);
    box_diff_cyl(&mut cs);
    tight_corners(&mut cs);
    shallow_kink_corner(&mut cs);
    lobed_discs(&mut cs);
    window_rim(&mut cs);
    cs.sort_by(|a, b| a.id.cmp(&b.id));
    cs
}

// ---------------------------------------------------------------------------------------
// The count

fn run_all(cs: &[Case]) -> Vec<(String, Out)> {
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, Out)>> = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get().min(16));
    std::thread::scope(|s| {
        for _ in 0..threads {
            std::thread::Builder::new()
                .stack_size(64 << 20)
                .spawn_scoped(s, || {
                    loop {
                        let i = next.fetch_add(1, Ordering::SeqCst);
                        let Some(c) = cs.get(i) else { break };
                        boundaries::enter("blend", &c.id);
                        let o = guarded(|| (c.run)());
                        done.lock().unwrap().push((i, o));
                    }
                })
                .unwrap();
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|(i, _)| *i);
    done.into_iter()
        .map(|(i, o)| (cs[i].id.clone(), o))
        .collect()
}

fn parse_rank(line: &str) -> Option<(String, u8)> {
    let mut it = line.split(' ');
    let id = it.next()?.to_owned();
    let rank = match (it.next()?, it.next()) {
        ("built", Some("sampled")) => 3,
        ("built", _) => 4,
        ("refused", _) => 2,
        ("unsupported", _) => 1,
        ("differs", _) => 0,
        _ => return None,
    };
    Some((id, rank))
}

#[test]
fn blend_replay_progress() {
    let only = std::env::var("SCX_BLEND_REPLAY_ONLY").ok();
    let cs: Vec<Case> = all_cases()
        .into_iter()
        .filter(|c| only.as_deref().is_none_or(|f| c.id.contains(f)))
        .collect();
    let rows = run_all(&cs);
    let text: String = rows
        .iter()
        .map(|(id, o)| format!("{id} {}\n", o.line()))
        .collect();
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    for (_, o) in &rows {
        let kind = o.line().split(' ').next().unwrap_or("").to_owned();
        *tally.entry(kind).or_default() += 1;
    }
    println!("blend replay: {} cases {tally:?}", rows.len());
    let mut bad = boundaries::settle("blend");
    if only.is_some() {
        print!("{text}");
        assert!(bad.is_empty(), "{}", bad.join("\n"));
        return;
    }
    if std::env::var(BLESS).is_ok() {
        std::fs::write(COUNT_FILE, &text).unwrap();
        return;
    }
    let was: BTreeMap<String, (u8, &str)> = COUNT
        .lines()
        .filter_map(|l| {
            let (id, rank) = parse_rank(l)?;
            Some((id, (rank, l.split_once(' ')?.1)))
        })
        .collect();
    for (id, o) in &rows {
        let now = o.line();
        match was.get(id) {
            None => bad.push(format!("{id}: not in the count file ({now})")),
            Some((r, _)) if o.rank() < *r => bad.push(format!("{id}: fell to {now}")),
            // strict (row BL38c): a rise or a new name is a change the file must record, so
            // a stale row cannot hide a later fall to its recorded rank
            Some((r, line)) if *line != now => {
                let how = if o.rank() > *r { "rose" } else { "changed" };
                bad.push(format!("{id}: {how} to {now} from {line} (re-bless)"));
            }
            _ => {}
        }
    }
    for id in was.keys() {
        if !rows.iter().any(|(i, _)| i == id) {
            bad.push(format!("{id}: recorded but not run"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The blend faces' surfaces, their certified bounds cut out of the text, and those bounds.
fn nets(b: &Brep) -> (String, Vec<f64>) {
    let (mut text, mut bounds) = (String::new(), Vec::new());
    for f in b.faces() {
        let blend = matches!(f.surface(), scx_surface::Surface::Procedural(p)
            if matches!(p.definition(), scx_surface::Definition::Blend(_)));
        if !blend {
            continue;
        }
        let all = format!("{:?}", f.surface());
        let mut parts = all.split("bound: ");
        text.push_str(parts.next().unwrap());
        for p in parts {
            let end = p.find([',', ' ', '}']).unwrap();
            bounds.push(p[..end].parse().unwrap());
            text.push_str(&p[end..]);
        }
    }
    (text, bounds)
}

/// A blend body whose nets cross rail joints reads back with every number and label of its
/// faces as written, bounds apart (row PF729). Each joint's box is proved again on reading and
/// the two boxes' hull taken, so a bound beside a joint can be larger by what the hull adds;
/// the joint stays as stored, so no later round trip adds to it.
#[test]
fn a_blend_across_joints_grows_its_bounds_on_the_first_read_alone() {
    let spans = window_spans(0.0, false);
    let plate = bx([-120.0, 0.0, -70.0], [240.0, 10.0, 160.0]);
    let body = minus(&plate, &window_tool(0.0));
    let es = [3, 9].map(|i: usize| {
        let (q, _) = bezier(&spans[i], 0.0);
        edge_near(&body, [q.0, 0.0, q.1]).ok().unwrap()
    });
    let plain = blend_body(&body, &[round(&es, 1.0)], &BlendOptions::default())
        .ok()
        .unwrap();
    let doc = Document::default();
    let turn = scx_num::math::Affine::rotation(
        Point3::new(3.0, -2.0, 1.5),
        Vec3::new(1.0, 2.0, -0.7),
        0.37,
    )
    .unwrap();
    let mut d = plain.edit();
    d.transform(&turn, &doc).unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let read = |b: &Brep| {
        let t = scx_record::encode(b).unwrap();
        let read = scx_record::decode(&t, &doc, scx_record::Limits::default()).unwrap();
        (t, read)
    };
    let (was, bounds) = nets(&moved);
    assert!(bounds.len() > 2);
    let (bytes, once) = read(&moved);
    let first = nets(&once);
    assert!(first.0 == was, "more than a bound changed");
    assert_eq!(first.1.len(), bounds.len());
    let grew: Vec<f64> = first.1.iter().zip(&bounds).map(|(a, b)| a - b).collect();
    assert!(grew.iter().all(|g| (0.0..=1e-12).contains(g)), "{grew:?}");
    let (again, twice) = read(&once);
    assert!(again == bytes, "the second record differs");
    assert!(
        nets(&twice) == first,
        "the second read changed the faces again"
    );
}
