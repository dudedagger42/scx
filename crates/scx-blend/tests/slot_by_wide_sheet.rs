// Written for solidcorex. Apache-2.0.
//! A round on a slot cut into a ring by a wide tilted slab, read back through its record
//! (pin #24818, row PF118). The slot is a half turn of a stepped profile intersected with a
//! slab 6 thick whose sides reach 2000 from the axis, tilted 60 degrees about z; the ring less
//! the slot is rounded by 0.5 on the slot's four edges at its floor and step. The rounded body
//! is written and read back, must check as a solid and keep the pin's volume to 1e-9.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::Limits;
use scx_surface::blend::Section;

/// The pin's slab axes: `x` down the ring's axis, `y` in the slab, `normal` = `x` cross `y`.
const X_DIR: [f64; 3] = [0.0, 0.0, -1.0];
const Y_DIR: [f64; 3] = [-0.866_025_403_784_438_6, 0.500_000_000_000_000_1, 0.0];
const NORMAL: [f64; 3] = [0.500_000_000_000_000_1, 0.866_025_403_784_438_6, 0.0];

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn polygon(pts: &[[f64; 2]]) -> Region {
    let pts: Vec<Point2> = pts.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    Region::new(segs, Vec::new(), Document::default().resolution()).unwrap()
}

/// `region` in `frame` turned about `frame`'s y axis, which is the world z axis here.
fn turned(region: &Region, frame: &Frame, turn: Turn) -> Brep {
    scx_make::revolve(
        region,
        frame,
        turn,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The edge of `b` with a curve sample nearest `p`.
fn nearest_edge(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 400;
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let d = (0..=n)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                        (curve.point(t) - p).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                Some((d, e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// #24818 (SolidCraft #24772): rounding the slot's edges on the wide tilted slab's planes,
/// then writing and reading the body back, keeps a valid solid of the pin's volume, for a
/// slab symmetric about the axis and one reaching further one way.
#[test]
fn a_round_on_a_slot_cut_by_a_wide_slab_reads_back_valid() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    // The ring: radius 18 to 25, z -30 to -15, profile in the plane of `Y_DIR` and z.
    let ring_frame = Frame::new(origin, v3(NORMAL), v3(Y_DIR)).unwrap();
    // The slot's profile in the plane of `NORMAL` and z, turned half way round toward `Y_DIR`.
    let slot_frame = Frame::new(origin, -v3(Y_DIR), v3(NORMAL)).unwrap();
    // The slab's rectangle in the plane of `X_DIR` and `Y_DIR`, 3 either side of it.
    let slab_frame = Frame::new(origin, v3(NORMAL), v3(X_DIR)).unwrap();
    for (label, lo, hi) in [
        ("symmetric_2000", -2000.0, 2000.0),
        ("asymmetric_2000", -200.0, 2000.0),
    ] {
        let ring = turned(
            &polygon(&[[18.0, -15.0], [18.0, -30.0], [25.0, -30.0], [25.0, -15.0]]),
            &ring_frame,
            Turn::Full,
        );
        let s_turn = turned(
            &polygon(&[[25.0, -19.0], [25.0, -26.0], [23.0, -26.0], [23.0, -21.0]]),
            &slot_frame,
            Turn::Partial { from: 0.0, to: PI },
        );
        let slab = extrude(
            &polygon(&[[lo, lo], [hi, lo], [hi, hi], [lo, hi]]),
            &slab_frame,
            Span::new(Length::from_mm(-3.0), Length::from_mm(3.0)),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let slot = with_cx(|cx| boolean(&s_turn, &slab, BooleanOp::Intersect, cx))
            .unwrap()
            .body;
        let part = with_cx(|cx| boolean(&ring, &slot, BooleanOp::Subtract, cx))
            .unwrap()
            .body;

        let picks = [
            [-22.121_301_459_168_087, 9.307_637_737_137_805, -26.0],
            [
                -22.121_301_459_168_087,
                9.307_637_737_137_805,
                -20.000_331_283_678_435,
            ],
            [
                -19.121_301_459_168_087,
                14.503_790_159_844_437,
                -20.000_331_283_678_435,
            ],
            [-19.121_301_459_168_087, 14.503_790_159_844_437, -26.0],
        ];
        let mut edges = Vec::new();
        for p in picks {
            let e = nearest_edge(&part, p);
            if !edges.contains(&e) {
                edges.push(e);
            }
        }
        assert_eq!(edges.len(), 4, "{label}: expected 4 distinct slot edges");
        let ask = BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(0.5)),
            section: Section::Circle,
        };
        let rounded = with_cx(|cx| blend(&part, &[ask], cx))
            .unwrap_or_else(|e| panic!("{label}: round failed: {e}"))
            .done
            .body;

        let bytes = scx_record::encode(&rounded).unwrap();
        let back = scx_record::decode(&bytes, &Document::default(), Limits::default())
            .unwrap_or_else(|e| panic!("{label}: read back failed: {e}"));
        let report = with_cx(|cx| scx_check::check(&back, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
        let v = volume(
            &back,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = 14_112.683_576_307;
        assert!(
            (v - want).abs() < 1e-9 * want,
            "{label}: volume {v} vs expected {want}"
        );
    }
}
