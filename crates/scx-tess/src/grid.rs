// Written for solidcorex. Apache-2.0.
//! NURBS faces (research 72 §6.2 item 2, A9): a NURBS face, or a procedural face read through
//! its NURBS net, triangulated in its own `uv`, every triangle checked against a proved chord
//! bound, as the analytic faces' are ([`crate::curved`]).
//!
//! **The bound.** A triangle's corners lie on the surface, and its points are the affine
//! interpolation `L` of `S` at its `uv` corners. At weights `w` of the corners `p_i`, about
//! `p = sum w_i p_i`, Taylor's theorem with the remainder at points `xi_i` of the segments
//! `p p_i` gives `L(p) - S(p) = 1/2 sum w_i D²S(xi_i)[p_i - p, p_i - p]`, so with
//! `|D²S[d, d]| <= M |d|²` over the triangle's box,
//!
//! `|L(p) - S(p)| <= M/2 sum w_i |p_i - p|² <= M/2 R²`,
//!
//! `R` the radius of the triangle's smallest enclosing circle (`sum w_i |p_i - c|² - |p - c|²`
//! for its centre `c`, at most `R²`). Every point of the triangle is that close to a point of
//! the surface, and every point of the surface over it to a point of the triangle. `M` is
//! the largest eigenvalue of `[[|S_uu|, |S_uv|], [|S_uv|, |S_vv|]]` in the scaled `uv` the face
//! is triangulated in, each bounded over the triangle's `uv` box from the control points
//! ([`NurbsSurface::second_partials_most`]). A procedural face's net is within its bound
//! `delta` of the surface at the same `uv`, which adds `2 delta`: once for the corners, once
//! for the point.
//!
//! **Merged spans.** A net fitted or marched to a tolerance has many short spans joined at knots
//! where it is only C0 by its multiplicity and smooth but for the fit's own small jumps. Its
//! spans are merged first where that moves it by at most [`MERGE`] of the chord ([`coarse`]), and
//! every bound reads the merged net, `delta` holding its gap: the jumps of the partials at the
//! knots dropped, at the crossings of two such lines too, are in that gap, at each parameter.
//! A knot line where the surface bends by more stays, and is a crease.
//!
//! **Points.** Each knot span of the face's box gets a staggered lattice whose side is
//! [`SIDE`] of the equilateral side the span's `M` allows (`R = side / sqrt 3`), kept clear of
//! the boundary. A pole's line is cut at the same side. The edges' samples are short enough
//! in `uv` for a triangle on them to pass ([`step`]), so refinement, which adds the centroid of
//! each failing triangle, ends.
//!
//! A face whose second partials cannot be enclosed (weights not proved positive on a box a
//! sixteenth of its span) has no bound: [`crate::TessUnsupported::FaceKind`], as before.
//!
//! **Angle.** Under an angle bound `a` each box also encloses the normal's turning rate: with
//! `s_u`, `s_v` the scaled first partials and `n = s_u × s_v`, `|dN| <= |D(n)/|n||·|d|`, and
//! `|D n| <= M (|s_u| + |s_v|)|d|`, so `|dN| / |d| <= τ = M tr^{3/2} / det` with
//! `tr = |s_u|² + |s_v|²` and `det = |n|²` taken as interval lower bounds. A triangle passes
//! when `τ` times its longest scaled side is at most `a`: along each side the normal turns at
//! most `a`. The lattice side is cut to `SIDE·a/τ`. On a procedural face with `delta > 0`
//! the turn is the net's, not the exact surface's. A merged net's first partials are within
//! known slopes of the face's, so its normals lean by a bounded `tilt`, charged at both ends of
//! a side. So are those of a periodic net's copies past its cut, whose end rows may be apart by
//! what its period was proved to.
//!
//! **Poles.** Where `det` vanishes along a side of the domain whose row of control points is
//! one point, the box's rate is the pole's own ([`pole_turn`]): the first partial along the
//! pole is `(v - v0)` times a mean of `s_uv`, so the normal is that mean crossed with `s_v`,
//! whose divisor stays away from zero. A box where neither rate is proved is quartered, and
//! a face with one left is refused (`FaceKind`). The corners on a pole take the surface's
//! limit normal along the triangle's way in ([`crate::curved`]).
//!
//! **Creases.** A knot line of multiplicity at least the degree is only C0: the normal may
//! jump across it, and neither bound reaches across. Each such line inside the box is kept
//! as triangle sides ([`Grid::constrain`]): the edges are sampled where their pcurves cross
//! it, and its stretches inside the face go in as constraint segments, so every triangle lies
//! on one side and its box holds that side's partials. A corner on a crease takes the normal
//! of its triangle's side. A crease the boundary crosses between samples (away from a pole)
//! is refused under an angle bound, and read as before under the chord alone.

use core::cell::OnceCell;

use scx_brep::{Brep, Face, UseGeom};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::math::HALF_PI;
use scx_num::vector2d::Point2;
use scx_num::vector3d::sqrt;
use scx_nurbs_surface::{About, Boundary, Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::curved::{
    CLEAR, Corners, Held, Points, ROW, SIDE, SLACK, enclosing_squared, inside, leans, middle,
};
use crate::spec::{Ask, TessSpec};
use scx_nurbs::{Approach, Coarse};

/// How many times a span's box is quartered to prove its weights positive.
const DEPTH: u32 = 4;

/// A cell's width in lattice sides at its span's bound.
const CELL: f64 = 8.0;

/// The most cells one span is cut into each way.
const MAX_PARTS: usize = 64;

/// How near its largest value at a point a span's bound is brought ([`Grid::tight`]), as a
/// ratio of the lattice sides the two allow.
const TIGHT: f64 = 0.85;

/// The most boxes cut in two for that.
const SPLITS: usize = 48;

/// The most cells one face's grid may hold.
const MAX_CELLS: usize = 1 << 20;

/// How many times a pcurve's interval is halved while isolating its crossings of a crease:
/// a piece narrower than a millionth of it that still cannot be proved monotone is refused.
const ISOLATE_DEPTH: u32 = 20;

/// How near a crease, in parts of the box's span across it, a boundary point is moved onto
/// it: a pcurve's crossing bisected to its last bit lands within rounding of the line.
const SNAP: f64 = 1e-9;

/// The share of the chord bound a face's net may move, along each parameter, as its knot spans
/// are merged ([`coarse`]): it costs a cubic's spans little (they go as its fourth root) and
/// the chord's room little.
pub(crate) const MERGE: f64 = 1.0 / 128.0;

/// The most a merged net's normals may lean from the face's under an angle bound, radians.
const MAX_TILT: f64 = 0.05;

/// The most lattice points one face may be given before it is too fine.
const MAX_POINTS: f64 = 4.0e6;

/// A NURBS face's rules: the spec's bounds, the face's scale, its net's gap and the bounds
/// `M` over a grid of cells: each knot span of its box cut evenly to a few lattice sides.
#[derive(Clone, Debug)]
pub(crate) struct Grid {
    chord: f64,
    /// The resolution's zone.
    pub(crate) zone: f64,
    edge: Option<f64>,
    /// The spec's size field ([`TessSpec::size_field`]).
    ask: Ask,
    /// The turning bound, radians.
    angle: Option<f64>,
    /// The face's poles, read under an angle bound on a NURBS face only.
    poles: Vec<Pole>,
    /// The net's C0 knot lines inside the box, which the triangulation keeps as edges.
    pub(crate) creases: Vec<Crease>,
    /// The per-axis scale of `uv` that makes it about isometric at the box's centre.
    pub(crate) scale: (f64, f64),
    /// The face's `uv` box.
    lo: Point2,
    hi: Point2,
    /// The net's gap from the surface.
    delta: f64,
    /// The net every bound reads in place of the face's own, where its spans were merged
    /// ([`coarse`]), its near poles made poles ([`snap_poles`]) or it is read past its cut
    /// ([`unrolled`]); `delta` holds its move.
    read: Option<Box<NurbsSurface<3>>>,
    /// How far the net read's partials lie from the face's net's, in the scaled `uv`.
    apart: Apart,
    /// The cells' cuts in `u` and `v`, ascending, from the box's edge to its edge.
    us: Vec<f64>,
    vs: Vec<f64>,
    /// Each cell's bounds in the scaled `uv`, `u` fastest.
    m: Vec<Bend>,
}

/// The NURBS net of `surface` over the box, and its gap from the surface: a NURBS surface is
/// its own; a procedural one's where its net covers the box.
fn net_of(surface: &Surface, lo: Point2, hi: Point2) -> Option<(&NurbsSurface<3>, f64)> {
    match surface {
        Surface::Nurbs(n) => Some((n, 0.0)),
        Surface::Procedural(p) => {
            let b = Extent2d::from_corners(lo, hi)?;
            p.net_over(&b).filter(|(_, d)| d.is_finite())
        }
        _ => None,
    }
}

/// How far past a net's domain, in parts of its length, a face's box is past it only by the
/// rounding of its pcurves' enclosures.
const ROUNDING: f64 = 1e-9;

/// The most copies of a periodic net's domain a face's box may meet: a face runs at most once
/// round, from anywhere in one copy.
const MAX_COPIES: i32 = 3;

/// `net` over the copies of its domain the box `[lo, hi]` meets along each period, and how far
/// that is from it; `None` where the box is inside the domain, where the net is what it reads.
fn unrolled(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Near> {
    let mut out: Option<Near> = None;
    for (axis, lo, hi) in [(ParamAxis::U, lo.x, hi.x), (ParamAxis::V, lo.y, hi.y)] {
        let Some(period) = net.period(axis) else {
            continue;
        };
        let start = net.knot_vector(axis).domain().min();
        let first = ((lo - start) / period + ROUNDING).floor();
        let last = ((hi - start) / period - ROUNDING).ceil() - 1.0;
        if !(first.abs() < 1e6 && last.abs() < 1e6) {
            continue;
        }
        let (first, last) = (first as i32, (last as i32).max(first as i32));
        if (first, last) == (0, 0) || last - first >= MAX_COPIES {
            continue;
        }
        let (from, gap, apart) = out
            .as_ref()
            .map_or((net, 0.0, Apart::ZERO), |n| (&n.net, n.gap, n.apart));
        if let Some(r) = from.repeated(axis, first..=last) {
            out = Some(Near {
                net: r.surface,
                gap: gap + r.gap,
                apart: apart.plus(Apart {
                    slopes: r.slopes,
                    twist: r.twist,
                }),
            });
        }
    }
    out
}

/// The face's `uv` box: the hull of its pcurves' enclosures.
fn face_box(face: Face<'_>) -> Option<(Point2, Point2)> {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                let (a, b) = (interval.min(), interval.max());
                let e = if a < b {
                    curve.enclose_over(a, b)
                } else {
                    let p = curve.point(a);
                    Point2::new(Ivl::new(p.x, p.x), Ivl::new(p.y, p.y))
                };
                lo = Point2::new(lo.x.min(e.x.lo), lo.y.min(e.y.lo));
                hi = Point2::new(hi.x.max(e.x.hi), hi.y.max(e.y.hi));
            }
            UseGeom::Point(p) => {
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
    }
    (lo.x.is_finite() && lo.y.is_finite() && hi.x.is_finite() && hi.y.is_finite())
        .then_some((lo, hi))
}

/// The box `[lo, hi]` inside the domain of `net`.
fn within(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<(Point2, Point2)> {
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.max(dl.x), lo.y.max(dl.y));
    let hi = Point2::new(hi.x.min(dh.x), hi.y.min(dh.y));
    (lo.x <= hi.x && lo.y <= hi.y).then_some((lo, hi))
}

/// The upper bound of an interval vector's length.
fn norm(v: [Ivl; 3]) -> f64 {
    let s: f64 = v.iter().map(|c| c.mag() * c.mag()).sum();
    sqrt(s) * (1.0 + 4.0 * f64::EPSILON)
}

/// A box's bounds in the scaled `uv`: `m` on `|D²S[d, d]| / |d|²`, and `turn` on the rate
/// the unit normal turns, `|dN| / |d|` (infinite where no angle bound is asked), and `tilt` on
/// the angle between the normals of the net read and of the face's (0 where none is asked).
#[derive(Clone, Copy, Debug)]
struct Bend {
    m: f64,
    turn: f64,
    tilt: f64,
    /// About what `m` is somewhere in the box, so no smaller box's bound makes up for it: 0
    /// where that is not known.
    reached: f64,
}

impl Bend {
    const NONE: Self = Self {
        reached: 0.0,
        m: f64::INFINITY,
        turn: f64::INFINITY,
        tilt: f64::INFINITY,
    };
    const ZERO: Self = Self {
        reached: 0.0,
        m: 0.0,
        turn: 0.0,
        tilt: 0.0,
    };

    fn max(self, o: Self) -> Self {
        Self {
            m: self.m.max(o.m),
            turn: self.turn.max(o.turn),
            tilt: self.tilt.max(o.tilt),
            reached: self.reached.max(o.reached),
        }
    }

    /// The smaller of each, both bounding one box.
    fn min(self, o: Self) -> Self {
        Self {
            m: self.m.min(o.m),
            turn: self.turn.min(o.turn),
            tilt: self.tilt.min(o.tilt),
            reached: self.reached.min(o.reached),
        }
    }
}

/// A side of a NURBS face's box along which its net is one point, so the surface is (a
/// pole): `axis` the parameter constant along it, at `at`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Pole {
    axis: ParamAxis,
    at: f64,
}

impl Pole {
    /// The box `[lo, hi]` grown to reach the pole's line.
    fn reach(self, lo: Point2, hi: Point2) -> (Point2, Point2) {
        match self.axis {
            ParamAxis::U => (
                Point2::new(lo.x.min(self.at), lo.y),
                Point2::new(hi.x.max(self.at), hi.y),
            ),
            ParamAxis::V => (
                Point2::new(lo.x, lo.y.min(self.at)),
                Point2::new(hi.x, hi.y.max(self.at)),
            ),
        }
    }
}

/// The sides of the box `[lo, hi]` that lie on the domain's edge with the net's knots
/// clamped there, so the surface along each is its row of control points: the side, and
/// the [`Pole`] it would be.
fn sides(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Vec<(Boundary, Pole)> {
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let clamped = |axis: ParamAxis| {
        let deg = net.degree(axis);
        let kv = net.knot_vector(axis);
        let mut b = kv.breakpoints();
        let first = b.next();
        let last = b.last();
        first.is_some_and(|(_, m)| m > deg) && last.is_some_and(|(_, m)| m > deg)
    };
    let mut out = Vec::new();
    for (axis, on) in [
        (
            ParamAxis::U,
            [
                (Boundary::UMin, lo.x, lo.x <= dl.x),
                (Boundary::UMax, hi.x, hi.x >= dh.x),
            ],
        ),
        (
            ParamAxis::V,
            [
                (Boundary::VMin, lo.y, lo.y <= dl.y),
                (Boundary::VMax, hi.y, hi.y >= dh.y),
            ],
        ),
    ] {
        if clamped(axis) {
            out.extend(
                on.into_iter()
                    .filter(|&(_, _, on)| on)
                    .map(|(side, at, _)| (side, Pole { axis, at })),
            );
        }
    }
    out
}

/// The control points of `side` (clamped, [`sides`]) as indices into the row-major net: row
/// `i` is the points at the `i`th `u`, so `UMin` is row 0 and `VMin` column 0.
fn side_indices(net: &NurbsSurface<3>, side: Boundary) -> impl Iterator<Item = usize> {
    let pts = net.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    let (start, step, count) = match side {
        Boundary::UMin => (0, 1, cols),
        Boundary::UMax => ((rows - 1) * cols, 1, cols),
        Boundary::VMin => (0, cols, rows),
        Boundary::VMax => (cols - 1, cols, rows),
    };
    (0..count).map(move |k| start + k * step)
}

/// The poles of `net` on the sides of the box `[lo, hi]`: a clamped side on the domain's
/// edge ([`sides`]) whose row of control points is one point, so the surface is that point
/// along the whole side and the first partial along it is zero.
fn poles_of(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Vec<Pole> {
    let pts = net.points().points();
    sides(net, lo, hi)
        .into_iter()
        .filter(|&(side, _)| {
            let mut it = side_indices(net, side).filter_map(|i| pts.get(i));
            let first = it.next();
            first.is_some_and(|f| it.all(|p| p == f))
        })
        .map(|(_, pole)| pole)
        .collect()
}

/// `net` with each side of the box `[lo, hi]` that is a pole to within `reach` but not
/// exactly ([`NurbsSurface::boundary_collapsed`]) made one: its control points moved onto
/// its first, and the bound `reach` on how far the surface moved; `None` when no side is
/// near a pole.
///
/// **Why.** Such a side is a pole the net's maker left spread by rounding (a fillet's
/// collapsed end at 1e-15 is the corpus's), and its first partial along it is not zero, so
/// neither [`pole_turn`] nor the crude rate bounds the normal's turn beside it. Each moved
/// point moves at most the side's certified diameter, at most `reach` (a corner on two such
/// sides goes to the later side's first point, still within that side's diameter); every
/// weight is positive, so each point of the surface is a convex combination of its control
/// points with the same coefficients before and after, and moves at most `reach` too. The
/// moved net's bounds are bounds on a surface within `reach` of the face's.
fn snap_poles(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    reach: f64,
) -> Option<NurbsSurface<3>> {
    let exact = poles_of(net, lo, hi);
    let near: Vec<Boundary> = sides(net, lo, hi)
        .into_iter()
        .filter(|(side, pole)| {
            !exact.contains(pole) && net.boundary_collapsed(*side, reach).unwrap_or(false)
        })
        .map(|(side, _)| side)
        .collect();
    if near.is_empty() {
        return None;
    }
    let old = net.points();
    let mut pts = old.points().to_vec();
    for side in near {
        let mut it = side_indices(net, side);
        let to = it.next().and_then(|i| old.points().get(i).copied())?;
        for i in it {
            if let Some(p) = pts.get_mut(i) {
                *p = to;
            }
        }
    }
    net.with_points(Net::new(old.nrows(), old.ncols(), pts).ok()?)
        .ok()
}

/// A bound on the rate the unit normal of `net` turns over the box `[lo, hi]` in the `uv`
/// scaled by `scale`, near the pole `pole`, whose box partials are `j`, and one on the angle
/// to the normal of a net whose partials are within `apart` and whose pole is the same; `None`
/// when the enclosures fail or the bounds' divisor is not proved positive.
///
/// **Why.** Say the pole is at `v = v0` (`u` alike, the roles swapped). The net is one point
/// along it, so `s_u(u, v0) = 0` and `s_u = (v - v0) h`, `h(u, v) = ∫₀¹ s_uv(u, v0 + t (v -
/// v0)) dt`: `n = s_u × s_v = (v - v0) n'` with `n' = h × s_v`, and `v - v0` has one sign over
/// the box, so the unit normal is `n' / |n'|`, one sign. `h` lies in the enclosure `H` of
/// `s_uv` over the box grown to the pole (a mean of it), `∂_u h` in that of `s_uuv` and `∂_v h`
/// in half that of `s_uvv` (`∫ t dt = 1/2`); so `|∂_u n'| <= |s_uuv| |s_v| + |H| |s_uv|`,
/// `|∂_v n'| <= |s_uvv| |s_v| / 2 + |H| |s_vv|`, and `|dN| / |d| <= |D n'| / |n'|`, `|n'|`
/// from below by `H × s_v`'s enclosure. The crude bound's `det` vanishes at the pole like
/// `(v - v0)²`; this one's divisor does not. The other net's normal is `n'` of its own `h`,
/// a mean of its `s_uv`, so within `apart.twist` of this one's, and its `s_v` ([`lean`]).
fn pole_turn(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    pole: Pole,
    scale: (f64, f64),
    j: &scx_num::jet::SurfaceJet<[Ivl; 3], 2>,
    apart: Apart,
) -> Option<(f64, f64)> {
    let (glo, ghi) = pole.reach(lo, hi);
    let g = net
        .partials_over::<3>(
            [Ivl::new(glo.x, ghi.x), Ivl::new(glo.y, ghi.y)],
            0,
            About::Middle,
        )
        .ok()?;
    let (a, b) = scale;
    let times = |v: [Ivl; 3], k: f64| v.map(|c| c.times_point(k));
    let h = times(g.get(1, 1)?, 1.0 / (a * b));
    let (suuv, suvv) = (
        norm(g.get(2, 1)?) / (a * a * b),
        norm(g.get(1, 2)?) / (a * b * b),
    );
    let (su, sv) = (times(j.get(1, 0)?, 1.0 / a), times(j.get(0, 1)?, 1.0 / b));
    let (suu, suv, svv) = (
        norm(j.get(2, 0)?) / (a * a),
        norm(j.get(1, 1)?) / (a * b),
        norm(j.get(0, 2)?) / (b * b),
    );
    let nh = norm(h);
    let (n, dx, dy) = match pole.axis {
        // `s_u = (v - v0) h`.
        ParamAxis::V => (
            cross(h, sv),
            suuv * norm(sv) + nh * suv,
            0.5 * suvv * norm(sv) + nh * svv,
        ),
        // `s_v = (u - u0) h`: `n' = s_u × h`, `∂_u h` in half `s_uuv`'s, `∂_v h` in `s_uvv`'s.
        ParamAxis::U => (
            cross(su, h),
            suu * nh + norm(su) * 0.5 * suuv,
            suv * nh + norm(su) * suvv,
        ),
    };
    let det: f64 = n.iter().map(|c| c.mig() * c.mig()).sum();
    let t = hypot(dx, dy) / sqrt(det) * (1.0 + 16.0 * f64::EPSILON);
    let [eu, ev] = apart.slopes;
    let tilt = if eu > 0.0 || ev > 0.0 {
        match pole.axis {
            ParamAxis::V => lean([nh, norm(sv)], [apart.twist, ev], det),
            ParamAxis::U => lean([norm(su), nh], [eu, apart.twist], det),
        }
    } else {
        0.0
    };
    (det > 0.0 && t.is_finite()).then_some((t, tilt))
}

/// How far the direction of a cross product turns when its factors, at most `a` and `b` long,
/// move by at most `by`, its own length squared at least `det`. The product moves at most `c`, so its direction turns by
/// at most `asin(c / |a x b|)`, itself at most `pi/2` times its sine.
fn lean([a, b]: [f64; 2], by: [f64; 2], det: f64) -> f64 {
    let [ea, eb] = by;
    let c = ea * b + eb * a + ea * eb;
    HALF_PI * c / sqrt(det) * (1.0 + 16.0 * f64::EPSILON)
}

/// The interval cross product.
fn cross(a: [Ivl; 3], b: [Ivl; 3]) -> [Ivl; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The bounds over the box `[lo, hi]` in the scaled `uv` (see [`Bend`]), or `None` where the
/// enclosure fails, or, with `turn` asked (given the net's [`Grid::apart`]), where the normal's
/// rate has no bound (the first partials may be parallel over the box).
///
/// **The turn.** In the scaled `uv` with first fundamental form `G`, `|II(d, d)| = |N .
/// D²S[d, d]| <= m |d|²`, so every principal curvature is at most `m / lambda_min(G)`, and
/// `|dN| <= kappa_max |dS| <= kappa_max sqrt(lambda_max(G)) |d|`. With `lambda_max <= tr G`
/// and `lambda_min >= det G / tr G`, `det G = |s_u x s_v|²`: `|dN| / |d| <= m tr^(3/2) / det`.
fn bend_over(
    net: &NurbsSurface<3>,
    lo: Point2,
    hi: Point2,
    scale: (f64, f64),
    turn: Option<Apart>,
    poles: &[Pole],
) -> Option<Bend> {
    // A box past the domain by a pcurve's rounding is read at the domain's edge: the
    // partials there are the edge span's, continued.
    let d = net.domain();
    let (dl, dh) = (d.min(), d.max());
    let lo = Point2::new(lo.x.clamp(dl.x, dh.x), lo.y.clamp(dl.y, dh.y));
    let hi = Point2::new(hi.x.clamp(dl.x, dh.x), hi.y.clamp(dl.y, dh.y));
    let uv = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
    let jet = || net.partials_over::<2>(uv, 0, About::Middle).ok();
    let (a, b) = scale;
    // The largest eigenvalue of the form `[[uu, uv], [uv, vv]]` on `(|d_u|, |d_v|)`.
    let m_of = |[uu, uv, vv]: [f64; 3]| {
        let (uu, uv, vv) = (uu / (a * a), uv / (a * b), vv / (b * b));
        (0.5 * (uu + vv) + hypot(0.5 * (uu - vv), uv)) * (1.0 + 16.0 * f64::EPSILON)
    };
    let (m, reached) = if let Some([most, some]) = net.second_partials_most(uv) {
        (m_of(most), m_of(some))
    } else {
        let j = jet()?;
        let m = m_of([norm(j.get(2, 0)?), norm(j.get(1, 1)?), norm(j.get(0, 2)?)]);
        (m, 0.0)
    };
    if !m.is_finite() {
        return None;
    }
    let Some(apart) = turn else {
        return Some(Bend {
            m,
            turn: f64::INFINITY,
            tilt: 0.0,
            reached,
        });
    };
    let j = jet()?;
    let su = j.get(1, 0)?.map(|c| c.times_point(1.0 / a));
    let sv = j.get(0, 1)?.map(|c| c.times_point(1.0 / b));
    let n = cross(su, sv);
    let det: f64 = n.iter().map(|c| c.mig() * c.mig()).sum();
    let (nu, nv) = (norm(su), norm(sv));
    let tr = nu * nu + nv * nv;
    let t = m * tr * sqrt(tr) / det * (1.0 + 16.0 * f64::EPSILON);
    let mut turn = if det > 0.0 && t.is_finite() {
        t
    } else {
        f64::INFINITY
    };
    // Near a pole the crude rate grows without bound: the pole's own, where it is less.
    let [eu, ev] = apart.slopes;
    let mut tilt = if eu > 0.0 || ev > 0.0 {
        lean([nu, nv], [eu, ev], det)
    } else {
        0.0
    };
    for &p in poles {
        if let Some((t, l)) = pole_turn(net, lo, hi, p, scale, &j, apart) {
            turn = turn.min(t);
            tilt = tilt.min(l);
        }
    }
    (turn.is_finite() && tilt < MAX_TILT).then_some(Bend {
        m,
        turn,
        tilt,
        reached,
    })
}

/// A box `[lo, hi]` and its bounds.
type Part = (Point2, Point2, Bend);

/// The largest bounds over `parts`.
fn largest(parts: &[Part]) -> Bend {
    parts.iter().fold(Bend::ZERO, |m, p| m.max(p.2))
}

/// A knot line of the net strictly inside the face's box where the surface is only C0 (its
/// multiplicity at least the degree): the line `axis = at`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Crease {
    axis: ParamAxis,
    at: f64,
}

impl Crease {
    /// A point's coordinate across the line (along its axis).
    fn across(self, p: Point2) -> f64 {
        match self.axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        }
    }

    /// A point's coordinate along the line.
    fn along(self, p: Point2) -> f64 {
        match self.axis {
            ParamAxis::U => p.y,
            ParamAxis::V => p.x,
        }
    }

    /// The point on the line at `along`.
    fn point(self, along: f64) -> Point2 {
        match self.axis {
            ParamAxis::U => Point2::new(self.at, along),
            ParamAxis::V => Point2::new(along, self.at),
        }
    }
}

/// The C0 knot lines of `net` strictly inside the box `(lo, hi)`, `u` lines first.
fn creases_of(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Vec<Crease> {
    let mut out = Vec::new();
    for (axis, a, b) in [(ParamAxis::U, lo.x, hi.x), (ParamAxis::V, lo.y, hi.y)] {
        let degree = net.degree(axis);
        out.extend(
            net.knot_vector(axis)
                .breakpoints()
                .filter(|&(k, mult)| k > a && k < b && mult >= degree)
                .map(|(at, _)| Crease { axis, at }),
        );
    }
    out
}

/// The breaks of `knots` strictly inside `(lo, hi)`, with `lo` and `hi`.
fn cuts(net: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(
        net.knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    out.push(hi);
    out
}

/// Bounds on how far one net's partials lie from another's at each parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Apart {
    /// The first partials by `u` and `v`.
    slopes: [f64; 2],
    /// The mixed partial; infinite where it is not known.
    twist: f64,
}

impl Apart {
    const ZERO: Self = Self {
        slopes: [0.0; 2],
        twist: 0.0,
    };

    /// The bounds of two such moves, one after the other.
    fn plus(self, o: Self) -> Self {
        let ([a, b], [c, d]) = (self.slopes, o.slopes);
        Self {
            slopes: [a + c, b + d],
            twist: self.twist + o.twist,
        }
    }

    /// The bounds in the `uv` scaled by `scale`.
    fn scaled(self, (a, b): (f64, f64)) -> Self {
        let [u, v] = self.slopes;
        Self {
            slopes: [u / a, v / b],
            twist: self.twist / (a * b),
        }
    }
}

/// A net read for another, its spans merged ([`coarse`]) or its copies past its cut
/// ([`unrolled`]): how far it is from that one, and how far its partials are.
struct Near {
    net: NurbsSurface<3>,
    gap: f64,
    apart: Apart,
}

/// `net` with its knot spans merged along `u` and then `v`, each within `tolerance`
/// ([`NurbsSurface::coarsened`]), the gaps added; `None` where none merge.
fn coarse(net: &NurbsSurface<3>, tolerance: f64) -> Option<Near> {
    let u = net.coarsened(ParamAxis::U, tolerance);
    let v = u
        .as_ref()
        .map_or(net, |u| &u.shape)
        .coarsened(ParamAxis::V, tolerance);
    let moved = |c: &Option<Coarse<NurbsSurface<3>>>| {
        c.as_ref().map_or([0.0; 3], |c| [c.gap, c.slope, c.across])
    };
    let ([a, uu, uv], [b, vv, vu]) = (moved(&u), moved(&v));
    Some(Near {
        gap: a + b,
        apart: Apart {
            slopes: [uu + vu, uv + vv],
            twist: f64::INFINITY,
        },
        net: v.or(u)?.shape,
    })
}

/// The grids of a body's faces under one [`TessSpec`], each built when first asked for: a face
/// and each of its edges read the same one.
#[derive(Debug)]
pub(crate) struct Grids(Vec<OnceCell<Option<Box<Grid>>>>);

impl Grids {
    pub(crate) fn new(body: &Brep) -> Self {
        Self(vec![OnceCell::new(); body.face_slots()])
    }

    /// [`Grid::of`] `face`, of the body, under the one spec these are asked with.
    pub(crate) fn of(&self, face: Face<'_>, spec: &TessSpec) -> Option<&Grid> {
        self.0
            .get(face.id().index())?
            .get_or_init(|| Grid::of(face, spec).map(Box::new))
            .as_deref()
    }
}

impl Grid {
    /// The rules of the NURBS (or procedural) `face` under `spec`, or `None` when it has no
    /// bound: not a NURBS kind, no net over its box, second partials that cannot be
    /// enclosed, or, under an angle bound, first partials that may be parallel (a pole).
    pub(crate) fn of(face: Face<'_>, spec: &TessSpec) -> Option<Self> {
        let surface = face.surface();
        let (lo, hi) = face_box(face)?;
        Self::over_box(surface, (lo, hi), spec)
    }

    /// [`Grid::of`] a face on `surface` whose `uv` box is `[lo, hi]`.
    fn over_box(surface: &Surface, (lo, hi): (Point2, Point2), spec: &TessSpec) -> Option<Self> {
        // A net is read past its cut as the copies of it there.
        let round = match surface {
            Surface::Nurbs(n) => unrolled(n, lo, hi),
            _ => None,
        };
        let domain = match (&round, surface) {
            (Some(r), _) => &r.net,
            (None, Surface::Nurbs(n)) => n,
            (None, Surface::Procedural(p)) => p.net(),
            _ => return None,
        };
        let (lo, hi) = within(domain, lo, hi)?;
        let (net, delta) = match &round {
            Some(r) => (&r.net, r.gap),
            None => net_of(surface, lo, hi)?,
        };
        let chord = spec.chord().mm();
        if 2.0 * delta >= 0.5 * chord {
            return None;
        }
        let past = round.as_ref().map(|r| r.apart);
        // Under an angle bound a merged net can fail where the net does not, beside a pole.
        coarse(net, MERGE * chord)
            .and_then(|c| {
                Self::on(
                    surface,
                    spec,
                    (lo, hi),
                    &c.net,
                    delta + c.gap,
                    Some(c.apart.plus(past.unwrap_or(Apart::ZERO))),
                )
            })
            .or_else(|| Self::on(surface, spec, (lo, hi), net, delta, past))
    }

    /// [`Grid::of`] on `net`, within `delta` of the surface: the face's own, or one with its
    /// spans merged or its copies past its cut, whose partials are within `apart` of it.
    fn on(
        surface: &Surface,
        spec: &TessSpec,
        (lo, hi): (Point2, Point2),
        net: &NurbsSurface<3>,
        mut delta: f64,
        apart: Option<Apart>,
    ) -> Option<Self> {
        let zone = spec.resolution().zone().mm();
        // Under an angle bound, a NURBS side that is a pole to within the zone is made one.
        let snapped = match (spec.angle(), surface) {
            (Some(_), Surface::Nurbs(_)) => snap_poles(net, lo, hi, zone),
            _ => None,
        };
        if snapped.is_some() {
            delta += zone;
        }
        let read = match snapped {
            Some(n) => Some(Box::new(n)),
            None => apart.map(|_| Box::new(net.clone())),
        };
        let net = read.as_deref().unwrap_or(net);
        let chord = spec.chord().mm();
        if 2.0 * delta >= 0.5 * chord {
            return None;
        }
        let scale = scale(surface, lo, hi)?;
        let mut grid = Self {
            chord,
            zone,
            edge: spec.edge_length().map(scx_num::units::Length::mm),
            ask: spec.ask(),
            angle: spec.angle(),
            poles: match (spec.angle(), surface) {
                (Some(_), Surface::Nurbs(_)) => poles_of(net, lo, hi),
                _ => Vec::new(),
            },
            creases: creases_of(net, lo, hi),
            scale,
            lo,
            hi,
            delta,
            read: None,
            apart: apart.unwrap_or(Apart::ZERO).scaled(scale),
            us: Vec::new(),
            vs: Vec::new(),
            m: Vec::new(),
        };
        // The spans' own bounds, then each span cut so a cell is about `CELL` lattice sides
        // across at that bound, and each cell bounded on its own.
        let us = cuts(net, ParamAxis::U, lo.x, hi.x);
        let vs = cuts(net, ParamAxis::V, lo.y, hi.y);
        let (nu, nv) = (us.len() - 1, vs.len() - 1);
        let mut parts_u = vec![1usize; nu];
        let mut parts_v = vec![1usize; nv];
        // Each span's bounds, `v` fastest.
        let mut spans = Vec::with_capacity(nu * nv);
        let mut boxes = Vec::new();
        for (i, wu) in us.windows(2).enumerate() {
            for (j, wv) in vs.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let (a, b) = (Point2::new(*u0, *v0), Point2::new(*u1, *v1));
                boxes.clear();
                grid.boxes(net, a, b, DEPTH, &mut boxes)?;
                let m = grid.tight(net, a, b, &mut boxes);
                spans.push(m);
                let mut side = grid.side(m);
                // The size field at the cell's middle: a cell it asks less of is cut finer.
                if grid.ask.is_set() {
                    let mid = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
                    if let Some(a) = grid.ask.at(surface.point(mid)) {
                        side = side.min(SIDE * a);
                    }
                }
                let parts = |w: f64| {
                    let n = (w / (CELL * side)).ceil();
                    if n.is_finite() && n >= 1.0 {
                        (n as usize).min(MAX_PARTS)
                    } else {
                        1
                    }
                };
                if let Some(p) = parts_u.get_mut(i) {
                    *p = (*p).max(parts((u1 - u0) * scale.0));
                }
                if let Some(p) = parts_v.get_mut(j) {
                    *p = (*p).max(parts((v1 - v0) * scale.1));
                }
            }
        }
        let split = |cuts: &[f64], parts: &[usize]| {
            let mut out = Vec::new();
            for (w, &n) in cuts.windows(2).zip(parts) {
                if let [a, b] = w {
                    for k in 0..n {
                        out.push(a + (b - a) * (k as f64) / (n as f64));
                    }
                }
            }
            out.extend(cuts.last().copied());
            out
        };
        grid.us = split(&us, &parts_u);
        grid.vs = split(&vs, &parts_v);
        if (grid.us.len() - 1) * (grid.vs.len() - 1) > MAX_CELLS {
            return None;
        }
        let owners = |parts: &[usize]| -> Vec<usize> {
            let of = |(i, &n): (usize, &usize)| core::iter::repeat_n(i, n);
            parts.iter().enumerate().flat_map(of).collect()
        };
        let (of_u, of_v) = (owners(&parts_u), owners(&parts_v));
        for (wv, &j) in grid.vs.windows(2).zip(&of_v) {
            for (wu, &i) in grid.us.windows(2).zip(&of_u) {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let span = *spans.get(i * nv + j)?;
                // A span that is one cell has its bound.
                let m = if parts_u.get(i) == Some(&1) && parts_v.get(j) == Some(&1) {
                    span
                } else {
                    let (a, b) = (Point2::new(*u0, *v0), Point2::new(*u1, *v1));
                    boxes.clear();
                    grid.boxes(net, a, b, DEPTH, &mut boxes)?;
                    largest(&boxes).min(span)
                };
                grid.m.push(m);
            }
        }
        grid.read = read;
        Some(grid)
    }

    /// [`bend_over`] the box `[lo, hi]` under these rules.
    fn over(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Bend> {
        let turn = self.angle.map(|_| self.apart);
        bend_over(net, lo, hi, self.scale, turn, &self.poles)
    }

    /// The bounds of `net` over the box `[lo, hi]`, quartered up to `depth` times where they
    /// fail, each part onto `parts`.
    fn boxes(
        &self,
        net: &NurbsSurface<3>,
        lo: Point2,
        hi: Point2,
        depth: u32,
        parts: &mut Vec<Part>,
    ) -> Option<()> {
        if let Some(b) = self.over(net, lo, hi) {
            parts.push((lo, hi, b));
            return Some(());
        }
        let depth = depth.checked_sub(1)?;
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        for (a, b) in [
            (lo, mid),
            (Point2::new(mid.x, lo.y), Point2::new(hi.x, mid.y)),
            (Point2::new(lo.x, mid.y), Point2::new(mid.x, hi.y)),
            (mid, hi),
        ] {
            self.boxes(net, a, b, depth, parts)?;
        }
        Some(())
    }

    /// The bounds of `net` over the box `[lo, hi]`, cut into `parts`, with `m` brought near its
    /// largest value there where it asks for a lattice finer than the box: the part of the
    /// largest is halved until a value reached allows a lattice side within [`TIGHT`] of its
    /// own.
    fn tight(&self, net: &NurbsSurface<3>, lo: Point2, hi: Point2, parts: &mut Vec<Part>) -> Bend {
        let whole = largest(parts);
        let (su, sv) = self.scale;
        if self.side(whole) >= ((hi.x - lo.x) * su).max((hi.y - lo.y) * sv) {
            return whole;
        }
        for _ in 0..SPLITS {
            let at = largest(parts).reached;
            let Some((worst, &(a, b, bend))) = parts
                .iter()
                .enumerate()
                .max_by(|(_, x), (_, y)| x.2.m.total_cmp(&y.2.m))
            else {
                break;
            };
            if at >= TIGHT * TIGHT * bend.m {
                break;
            }
            let (u, v) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            // The halves across `u` or across `v`, whichever brings the bound down more.
            let halves = [
                (Point2::new(u, b.y), Point2::new(u, a.y)),
                (Point2::new(b.x, v), Point2::new(a.x, v)),
            ]
            .into_iter()
            .filter_map(|(to, from)| {
                Some([
                    (a, to, self.over(net, a, to)?),
                    (from, b, self.over(net, from, b)?),
                ])
            })
            .min_by(|x, y| largest(x).m.total_cmp(&largest(y).m));
            let Some(halves) = halves else { break };
            parts.swap_remove(worst);
            parts.extend(halves);
        }
        largest(parts)
    }

    /// The cells' indices `[lo, hi)` along one axis that meet `[a, b]`.
    fn range(cuts: &[f64], a: f64, b: f64) -> (usize, usize) {
        let n = cuts.len().saturating_sub(1);
        let lo = cuts
            .partition_point(|&c| c <= a)
            .saturating_sub(1)
            .min(n.saturating_sub(1));
        let hi = cuts
            .partition_point(|&c| c < b)
            .clamp(lo + 1, n.max(lo + 1));
        (lo, hi)
    }

    /// The largest bounds over the cells meeting the box `[lo, hi]`, `grow` more cells each
    /// way.
    fn bend_at(&self, lo: Point2, hi: Point2, grow: usize) -> Bend {
        let (i0, i1) = Self::range(&self.us, lo.x, hi.x);
        let (j0, j1) = Self::range(&self.vs, lo.y, hi.y);
        let nu = self.us.len().saturating_sub(1);
        let nv = self.vs.len().saturating_sub(1);
        let (i0, i1) = (i0.saturating_sub(grow), (i1 + grow).min(nu));
        let (j0, j1) = (j0.saturating_sub(grow), (j1 + grow).min(nv));
        let mut out = Bend::ZERO;
        for j in j0..j1 {
            for i in i0..i1 {
                out = out.max(self.m.get(j * nu + i).copied().unwrap_or(Bend::NONE));
            }
        }
        out
    }

    /// The lattice side `bend` allows, in the scaled `uv`: [`SIDE`] of the equilateral side
    /// whose enclosing radius holds the chord, and of the side over which the normal turns
    /// the angle bound, within the edge-length bound.
    fn side(&self, bend: Bend) -> f64 {
        let room = self.chord - 2.0 * self.delta;
        let m = bend.m;
        let mut s = if m > 0.0 {
            SIDE * sqrt(3.0) * sqrt(2.0 * room / m)
        } else {
            f64::INFINITY
        };
        if let Some(a) = self.angle
            && bend.turn > 0.0
        {
            s = s.min(SIDE * (a - 2.0 * bend.tilt).max(0.5 * a) / bend.turn);
        }
        if let Some(e) = self.edge {
            s = s.min(SIDE * e);
        }
        s
    }

    /// [`Grid::side`] at `bend`, or the box's span where that is not finite.
    fn side_or_span(&self, bend: Bend) -> f64 {
        let s = self.side(bend);
        // a face with no bend (a flat net) still needs a finite span
        if s.is_finite() {
            s
        } else {
            let (a, b) = self.scale;
            ((self.hi.x - self.lo.x) * a).max((self.hi.y - self.lo.y) * b)
        }
    }

    /// How many steps a pole's line from `a` to `b` is cut into.
    pub(crate) fn pole_steps(&self, a: Point2, b: Point2) -> f64 {
        let (su, sv) = self.scale;
        let d = hypot((b.x - a.x) * su, (b.y - a.y) * sv);
        let lo = Point2::new(a.x.min(b.x), a.y.min(b.y));
        let hi = Point2::new(a.x.max(b.x), a.y.max(b.y));
        (d / self.side_or_span(self.bend_at(lo, hi, 1))).max(2.0)
    }

    /// The spec's size field.
    pub(crate) const fn ask(&self) -> &Ask {
        &self.ask
    }

    /// The bound on triangle `t`'s distance from the surface, or `None` when it fails a test
    /// and needs a point inside.
    pub(crate) fn bound(&self, surface: &Surface, t: &Corners) -> Option<Held> {
        self.bound_in(surface, t).ok()
    }

    fn bound_in(&self, surface: &Surface, t: &Corners) -> Result<Held, &'static str> {
        let [a, b, c] = t.at;
        let n = (b - a).cross(c - a);
        let g = middle(t.uv, t.pole);
        let ns = surface
            .normal(g, [Approach::Above; 2])
            .ok_or("normal")?
            .as_vec();
        let up = n.dot(ns);
        if up <= 0.0 {
            return Err("fold");
        }
        let held = |sag| Held {
            sag,
            leans: leans(up, n),
        };
        if let Some(e) = self.edge {
            let longest = [(b - a), (c - b), (a - c)]
                .iter()
                .map(|v| v.length_squared())
                .fold(0.0, f64::max);
            if longest > e * e * (1.0 + SLACK) {
                return Err("edge");
            }
        }
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in t.uv {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let r2 = self.enclosing(t.uv);
        let long2 = self.longest_squared(t.uv);
        let cells = self.bend_at(lo, hi, 0);
        if let Some(sag) = self.sag(cells, self.delta, r2)
            && self.turns(cells, long2)
        {
            return Ok(held(sag));
        }
        // The cells' bounds are too loose for this triangle: its own box's.
        let (net, delta) = match self.read.as_deref() {
            Some(n) => (n, self.delta),
            None => net_of(surface, lo, hi).ok_or("net")?,
        };
        let bend = self.over(net, lo, hi).ok_or("bend")?;
        let sag = self.sag(bend, delta, r2).ok_or("sag")?;
        if self.turns(bend, long2) {
            return Ok(held(sag));
        }
        Err("turn")
    }

    /// The sag of a triangle of squared enclosing radius `r2` (scaled `uv`) under `bend`,
    /// when it holds the chord.
    fn sag(&self, bend: Bend, delta: f64, r2: f64) -> Option<f64> {
        let sag = 0.5 * bend.m * r2 + 2.0 * delta;
        (sag.is_finite() && sag <= self.chord * (1.0 + SLACK)).then_some(sag)
    }

    /// Whether the normal turns at most the angle bound along each side of a triangle of
    /// squared longest side `long2` (scaled `uv`) under `bend`; true with no angle bound.
    fn turns(&self, bend: Bend, long2: f64) -> bool {
        self.angle
            .is_none_or(|a| bend.turn * sqrt(long2) + 2.0 * bend.tilt <= a * (1.0 + SLACK))
    }

    /// The squared longest side of the `uv` triangle, scaled.
    fn longest_squared(&self, uv: [Point2; 3]) -> f64 {
        let (su, sv) = self.scale;
        let xy = uv.map(|p| Point2::new(p.x * su, p.y * sv));
        let d = |p: Point2, q: Point2| (q.x - p.x) * (q.x - p.x) + (q.y - p.y) * (q.y - p.y);
        d(xy[0], xy[1]).max(d(xy[1], xy[2])).max(d(xy[2], xy[0]))
    }

    /// The squared radius of the smallest circle enclosing the `uv` triangle, scaled.
    fn enclosing(&self, uv: [Point2; 3]) -> f64 {
        let (su, sv) = self.scale;
        let xy = uv.map(|p| Point2::new(p.x * su, p.y * sv));
        let d = |p: Point2, q: Point2| (q.x - p.x) * (q.x - p.x) + (q.y - p.y) * (q.y - p.y);
        let sides = [d(xy[0], xy[1]), d(xy[1], xy[2]), d(xy[2], xy[0])];
        let (u, v) = (xy[1] - xy[0], xy[2] - xy[0]);
        let cr = u.x * v.y - u.y * v.x;
        enclosing_squared(sides, cr * cr)
    }

    /// The parameters in `(lo, hi)` where the pcurve `curve` crosses a crease, ascending, or
    /// `None` where a crossing could not be proved found. Each crease's coordinate across it
    /// is enclosed over halves of the interval ([`ISOLATE_DEPTH`] deep): a piece whose
    /// enclosure clears the line, or stays within [`SNAP`] of it (its points are moved onto
    /// it), has no crossing; a piece whose derivative across clears zero is monotone, so has
    /// one crossing at most, found by its ends' signs and bisected to the last bit (an end
    /// whose own enclosure holds the line is the crossing). The edge is sampled there, so the
    /// crease's ends are boundary points ([`Grid::constrain`]).
    pub(crate) fn crease_params(
        &self,
        curve: &scx_curve::Curve2,
        lo: f64,
        hi: f64,
    ) -> Option<Vec<f64>> {
        let mut out = Vec::new();
        if self.creases.is_empty() || lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
            return Some(out);
        }
        for &c in &self.creases {
            let span = match c.axis {
                ParamAxis::U => self.hi.x - self.lo.x,
                ParamAxis::V => self.hi.y - self.lo.y,
            };
            crossings(curve, c, SNAP * span, lo, hi, &mut out)?;
        }
        out.sort_unstable_by(f64::total_cmp);
        out.dedup();
        Some(out)
    }

    /// Keeps each crease as edges of the triangulation, so no triangle crosses one and each
    /// triangle's box holds one side's partials: the boundary points within [`SNAP`] of the
    /// box's span across a crease moved onto it (the edges are sampled at the crossings), a
    /// pole's line cut where a crease meets it, then each stretch of the crease inside the
    /// face cut at the cells' lines and the lattice side, its pieces given as segments twice
    /// (a slit: the region's parity does not see it). Marks the face's normals sided.
    ///
    /// Errors when a crease crosses a boundary segment between its points away from a pole,
    /// and neither of the two is the crossing to the resolution ([`Grid::onto`]): the edge was
    /// not sampled there.
    pub(crate) fn constrain(&self, surface: &Surface, s: &mut Points) -> Result<(), ()> {
        if self.creases.is_empty() {
            return Ok(());
        }
        let uv_at = |s: &Points, i: u32| s.uv.get(i as usize).copied().ok_or(());
        for &c in &self.creases {
            let span = match c.axis {
                ParamAxis::U => self.hi.x - self.lo.x,
                ParamAxis::V => self.hi.y - self.lo.y,
            };
            let tol = SNAP * span;
            for p in &mut s.uv {
                if (c.across(*p) - c.at).abs() <= tol {
                    *p = c.point(c.along(*p));
                }
            }
        }
        // A pole's line crossed: one more point on it, the pole's.
        for &c in &self.creases {
            let mut k = 0;
            while let Some(&[a, b]) = s.segments.get(k) {
                let (p, q) = (uv_at(s, a)?, uv_at(s, b)?);
                let (x, y) = (c.across(p) - c.at, c.across(q) - c.at);
                if (x < 0.0 && y > 0.0) || (x > 0.0 && y < 0.0) {
                    let pole = |i: u32| s.pole.get(i as usize).copied().unwrap_or(false);
                    let f = x / (x - y);
                    let along = c.along(p) + (c.along(q) - c.along(p)) * f;
                    if !(pole(a) && pole(b)) {
                        self.onto(surface, c.point(along), [a, b], s)?;
                        k += 1;
                        continue;
                    }
                    let n = s.uv.len() as u32;
                    let at = *s.at.get(a as usize).ok_or(())?;
                    let mesh = *s.mesh.get(a as usize).ok_or(())?;
                    s.push(c.point(along), at, mesh, true);
                    if let Some(seg) = s.segments.get_mut(k) {
                        *seg = [a, n];
                    }
                    s.segments.push([n, b]);
                }
                k += 1;
            }
        }
        let boundary = s.segments.len();
        // Points already on a crease (lattice points, edge samples) are reused, never doubled.
        let mut placed: std::collections::BTreeMap<(u64, u64), u32> = (0..)
            .zip(&s.uv)
            .filter(|&(_, p)| self.creases.iter().any(|c| c.across(*p) == c.at))
            .map(|(i, p)| (key_of(*p), i))
            .collect();
        let mut slits = Vec::new();
        for &c in &self.creases {
            // The boundary's points on the crease, along it.
            let mut ends: Vec<(f64, u32)> = Vec::new();
            for &[a, b] in s.segments.get(..boundary).unwrap_or(&[]) {
                for i in [a, b] {
                    let p = uv_at(s, i)?;
                    if c.across(p) == c.at {
                        ends.push((c.along(p), i));
                    }
                }
            }
            ends.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            ends.dedup_by_key(|e| e.1);
            for w in ends.windows(2) {
                let [(y0, i0), (y1, i1)] = *w else { continue };
                if y0.partial_cmp(&y1) != Some(core::cmp::Ordering::Less) {
                    continue;
                }
                let along_boundary = s
                    .segments
                    .get(..boundary)
                    .unwrap_or(&[])
                    .iter()
                    .any(|&[a, b]| (a, b) == (i0, i1) || (a, b) == (i1, i0));
                if along_boundary || !Self::inside_at(s, boundary, c, 0.5 * (y0 + y1)) {
                    continue;
                }
                // The stretch cut at the cells' lines across it, then at the lattice side.
                let (cuts, sc, length) = match c.axis {
                    ParamAxis::U => (&self.vs, self.scale.1, self.hi.y - self.lo.y),
                    ParamAxis::V => (&self.us, self.scale.0, self.hi.x - self.lo.x),
                };
                // A cut within the snap of an end is that end: a second point a rounding
                // from it makes triangles whose centroids are one point.
                let near = SNAP * length;
                // Points already on the stretch (the lattice's) are stops too, so no slit
                // passes through a point.
                let mut stops = vec![y0];
                stops.extend(
                    cuts.iter()
                        .copied()
                        .filter(|&v| v - y0 > near && y1 - v > near),
                );
                stops.extend(
                    s.uv.iter()
                        .filter(|p| c.across(**p) == c.at)
                        .map(|p| c.along(*p))
                        .filter(|&v| v > y0 && v < y1),
                );
                stops.sort_by(f64::total_cmp);
                stops.dedup();
                stops.push(y1);
                let mut chain = vec![i0];
                for (k, w) in stops.windows(2).enumerate() {
                    let [a, b] = *w else { continue };
                    let (p, q) = (c.point(a), c.point(b));
                    let lo = Point2::new(p.x.min(q.x), p.y.min(q.y));
                    let hi = Point2::new(p.x.max(q.x), p.y.max(q.y));
                    let side = self.side_or_span(self.bend_at(lo, hi, 1));
                    let n = ((b - a) * sc / side).ceil();
                    let n = if n.is_finite() && n >= 1.0 {
                        (n as u32).min(MAX_PARTS as u32 * CELL as u32)
                    } else {
                        1
                    };
                    // The stretch's first point is its end; each later stop is a point.
                    let first = u32::from(k == 0);
                    for j in first..n {
                        let along = a + (b - a) * f64::from(j) / f64::from(n);
                        let uv = c.point(along);
                        let key = key_of(uv);
                        let i = *placed.entry(key).or_insert_with(|| {
                            let i = s.uv.len() as u32;
                            s.push(uv, surface.point(uv), None, false);
                            i
                        });
                        if chain.last() != Some(&i) {
                            chain.push(i);
                        }
                    }
                }
                chain.push(i1);
                for w in chain.windows(2) {
                    if let [a, b] = *w {
                        slits.push([a, b]);
                        slits.push([a, b]);
                    }
                }
            }
        }
        s.segments.extend_from_slice(&slits);
        slits.dedup();
        s.creases.extend(slits);
        s.sided = true;
        Ok(())
    }

    /// Moves the end of a boundary segment that crosses a crease at `uv` onto it: the end
    /// that is there to the resolution (an edge's end vertex, whose sample on the crease the
    /// sampler dropped as the vertex itself). Within two zones: the sample was within one of
    /// the vertex, the segment's own crossing within another of the sample.
    ///
    /// # Errors
    ///
    /// When neither end is: the crease is crossed away from any sample.
    #[cold]
    fn onto(
        &self,
        surface: &Surface,
        uv: Point2,
        ends: [u32; 2],
        s: &mut Points,
    ) -> Result<(), ()> {
        let at = surface.point(uv);
        for i in ends.map(|i| i as usize) {
            let p = s.at.get(i).ok_or(())?;
            if (*p - at).length() <= 2.0 * self.zone {
                *s.uv.get_mut(i).ok_or(())? = uv;
                return Ok(());
            }
        }
        Err(())
    }

    /// Whether the point of crease `c` at `along` lies inside the face: an odd count of the
    /// first `boundary` segments crossing the ray from it across the crease, upward.
    fn inside_at(s: &Points, boundary: usize, c: Crease, along: f64) -> bool {
        let uv_at = |s: &Points, i: u32| s.uv.get(i as usize).copied();
        let mut odd = false;
        for &[a, b] in s.segments.get(..boundary).unwrap_or(&[]) {
            let (Some(p), Some(q)) = (uv_at(s, a), uv_at(s, b)) else {
                continue;
            };
            let (pa, qa) = (c.along(p), c.along(q));
            if (pa > along) != (qa > along) {
                let x = c.across(p) + (along - pa) * (c.across(q) - c.across(p)) / (qa - pa);
                if x > c.at {
                    odd = !odd;
                }
            }
        }
        odd
    }

    /// The face's inner points: a staggered lattice in each knot span of its box, at the
    /// side the span's `M` allows, each point clear of the boundary.
    pub(crate) fn lattice(&self, surface: &Surface, s: &mut Points) -> Result<(), f64> {
        let (su, sv) = self.scale;
        let nu = self.us.len().saturating_sub(1);
        let mut count = 0.0;
        let mut near: Vec<[u32; 2]> = Vec::new();
        for (j, wv) in self.vs.windows(2).enumerate() {
            // The boundary segments that reach this row of cells, for its rows' crossings.
            if let [v0, v1] = wv {
                near.clear();
                for &[a, b] in &s.segments {
                    let (Some(p), Some(q)) = (s.uv.get(a as usize), s.uv.get(b as usize)) else {
                        continue;
                    };
                    if p.y.max(q.y) >= *v0 && p.y.min(q.y) <= *v1 {
                        near.push([a, b]);
                    }
                }
            }
            for (i, wu) in self.us.windows(2).enumerate() {
                let ([u0, u1], [v0, v1]) = (wu, wv) else {
                    continue;
                };
                let Some(&m) = self.m.get(j * nu + i) else {
                    continue;
                };
                let side = self.side(m);
                if !side.is_finite() {
                    continue;
                }
                let (du, dv) = (side / su, ROW * side / sv);
                let (nu, nv) = (((u1 - u0) / du).ceil(), ((v1 - v0) / dv).ceil());
                count += nu * nv;
                if count.is_nan() || count >= MAX_POINTS {
                    return Err(count);
                }
                let (du, dv) = ((u1 - u0) / nu, (v1 - v0) / nv);
                let (cu, cv) = (CLEAR * du, CLEAR * dv);
                let mut row = 0.0;
                while row < nv {
                    let y = v0 + (row + 0.5) * dv;
                    for (c, yy) in [y - cv, y, y + cv].into_iter().enumerate() {
                        if let Some(buf) = s.cross.get_mut(c) {
                            buf.clear();
                        }
                        crossings_of(s, &near, yy, c);
                    }
                    let shift = if (row as u64).is_multiple_of(2) {
                        0.25
                    } else {
                        0.75
                    };
                    let mut k = 0.0;
                    while k < nu {
                        let x = u0 + (k + shift) * du;
                        if s.cross.iter().all(|xs| inside(xs, x, cu)) {
                            let uv = Point2::new(x, y);
                            s.push(uv, surface.point(uv), None, false);
                        }
                        k += 1.0;
                    }
                    row += 1.0;
                }
            }
        }
        Ok(())
    }
}

/// The per-axis scale of `uv` that makes it about isometric at the box's centre: each axis's
/// chord across the box through the centre over its parameter span, 1 where that is 0.
fn scale(surface: &Surface, lo: Point2, hi: Point2) -> Option<(f64, f64)> {
    let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
    let along = |a: Point2, b: Point2, span: f64| {
        let n = 8;
        let mut len = 0.0;
        let mut prev = surface.point(a);
        for k in 1..=n {
            let f = f64::from(k) / f64::from(n);
            let p = surface.point(Point2::new(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f));
            len += (p - prev).length();
            prev = p;
        }
        let s = len / span;
        if s.is_finite() && s > 0.0 { s } else { 1.0 }
    };
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    if !(du > 0.0 && dv > 0.0) {
        return None;
    }
    let su = along(Point2::new(lo.x, mid.y), Point2::new(hi.x, mid.y), du);
    let sv = along(Point2::new(mid.x, lo.y), Point2::new(mid.x, hi.y), dv);
    Some((su, sv))
}

/// The largest edge-parameter step over `[lo, hi]` that keeps the pcurve `curve`'s segments
/// within `side` in the face's scaled `uv`, from enclosures of its first derivative over
/// sixteen pieces: the least step over them.
pub(crate) fn step(grid: &Grid, curve: &scx_curve::Curve2, lo: f64, hi: f64) -> f64 {
    let (su, sv) = grid.scale;
    let n = 16;
    let mut out = f64::INFINITY;
    for k in 0..n {
        let a = lo + (hi - lo) * f64::from(k) / f64::from(n);
        let b = lo + (hi - lo) * f64::from(k + 1) / f64::from(n);
        if a.partial_cmp(&b) != Some(core::cmp::Ordering::Less) {
            continue;
        }
        let j = curve.enclose_jet_over(a, b);
        let [d] = j.d;
        let p = j.point;
        let side = grid.side_or_span(grid.bend_at(
            Point2::new(p.x.lo, p.y.lo),
            Point2::new(p.x.hi, p.y.hi),
            1,
        ));
        let q = hypot(d.x.mag() * su, d.y.mag() * sv) * (1.0 + 4.0 * f64::EPSILON);
        if q > 0.0 {
            out = out.min(side / q);
        }
    }
    out
}

/// The `x` where the segments `near` cross the line at `y`, ascending, into `s.cross[c]`.
fn crossings_of(s: &mut Points, near: &[[u32; 2]], y: f64, c: usize) {
    let Points { uv, cross, .. } = s;
    let Some(buf) = cross.get_mut(c) else {
        return;
    };
    for &[a, b] in near {
        let (Some(p), Some(q)) = (uv.get(a as usize), uv.get(b as usize)) else {
            continue;
        };
        if (p.y > y) != (q.y > y) {
            buf.push(p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y));
        }
    }
    buf.sort_unstable_by(f64::total_cmp);
}

/// A point's exact place as a map key; `+ 0.0` makes `-0.0` and `0.0` one key, as they
/// are one point.
fn key_of(p: Point2) -> (u64, u64) {
    ((p.x + 0.0).to_bits(), (p.y + 0.0).to_bits())
}

/// The crossings of the line `c` by `curve` in `(lo, hi)`, pushed onto `out` (see
/// [`Grid::crease_params`]); `None` where one could not be proved found. Neighbouring pieces
/// within `tol` of the line are one stretch, whose points are moved onto it: it has one
/// crossing where the curve leaves it on the other side (an inflection on the line), and none
/// where it touches an end of `[lo, hi]`, which is a point already.
fn crossings(
    curve: &scx_curve::Curve2,
    c: Crease,
    tol: f64,
    lo: f64,
    hi: f64,
    out: &mut Vec<f64>,
) -> Option<()> {
    let across = |p: Point2<Ivl>| {
        let x = match c.axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        };
        x - Ivl::new(c.at, c.at)
    };
    let holds_zero = |x: Ivl| !(x.lo > 0.0 || x.hi < 0.0);
    let f = |t: f64| c.across(curve.point(t)) - c.at;
    let pass = |(a, b): (f64, f64), out: &mut Vec<f64>| {
        let (fa, fb) = (f(a), f(b));
        if a > lo && b < hi && ((fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0)) {
            out.push(bisect(f, a, b));
        }
    };
    // The stretch within `tol` so far: the pieces come in ascending order.
    let mut stretch: Option<(f64, f64)> = None;
    let mut stack = vec![(lo, hi, 0u32)];
    while let Some((a, b, depth)) = stack.pop() {
        let g = across(curve.enclose_over(a, b));
        if g.lo >= -tol && g.hi <= tol {
            stretch = Some((stretch.map_or(a, |s| s.0), b));
            continue;
        }
        if !holds_zero(g) {
            if let Some(s) = stretch.take() {
                pass(s, out);
            }
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d[0];
        let dg = match c.axis {
            ParamAxis::U => d.x,
            ParamAxis::V => d.y,
        };
        if !holds_zero(dg) {
            if let Some(s) = stretch.take() {
                pass(s, out);
            }
            let end = |t: f64| across(curve.point_over(Ivl::new(t, t)));
            let (ga, gb) = (end(a), end(b));
            if holds_zero(ga) || holds_zero(gb) {
                out.extend(
                    [a, b]
                        .into_iter()
                        .zip([ga, gb])
                        .filter_map(|(t, g)| (holds_zero(g) && t > lo && t < hi).then_some(t)),
                );
            } else if (ga.hi < 0.0) != (gb.hi < 0.0) {
                let t = bisect(f, a, b);
                if t > lo && t < hi {
                    out.push(t);
                }
            }
            continue;
        }
        let mid = 0.5 * (a + b);
        if depth == ISOLATE_DEPTH || !(a < mid && mid < b) {
            return None;
        }
        stack.push((mid, b, depth + 1));
        stack.push((a, mid, depth + 1));
    }
    // A stretch still open reaches `hi`, a point already.
    Some(())
}

/// The root of `f` between `a` and `b`, whose values there have opposite signs: bisected to
/// the last bit, the end of the last bracket with the smaller `|f|`.
fn bisect(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mut x, mut y, mut fx, mut fy) = (a, b, f(a), f(b));
    loop {
        let m = 0.5 * (x + y);
        if m <= x || m >= y {
            break;
        }
        let fm = f(m);
        if fm == 0.0 {
            return m;
        }
        if (fm < 0.0) == (fx < 0.0) {
            (x, fx) = (m, fm);
        } else {
            (y, fy) = (m, fm);
        }
    }
    if fx.abs() <= fy.abs() { x } else { y }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const LINE: Crease = Crease {
        axis: ParamAxis::V,
        at: 0.5,
    };

    /// `(t, 0.5 + (t - a)(t - b))` over `[0, 1]`, a quadratic Bézier.
    fn dip(a: f64, b: f64) -> Curve2 {
        let y0 = 0.5 + a * b;
        let pts = vec![
            [0.0, y0],
            [0.5, y0 - 0.5 * (a + b)],
            [1.0, 0.5 + (1.0 - a) * (1.0 - b)],
        ];
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    }

    fn found(curve: &Curve2) -> Option<Vec<f64>> {
        let mut out = Vec::new();
        crossings(curve, LINE, 1e-9, 0.0, 1.0, &mut out)?;
        out.sort_unstable_by(f64::total_cmp);
        Some(out)
    }

    #[test]
    fn two_crossings_inside_one_even_step_are_both_found() {
        // Both inside `[25/64, 26/64]`: even steps see no sign change.
        let t = found(&dip(0.4, 0.403)).unwrap();
        assert_eq!(t.len(), 2, "{t:?}");
        assert!(
            (t[0] - 0.4).abs() < 1e-12 && (t[1] - 0.403).abs() < 1e-12,
            "{t:?}"
        );
        let c = dip(0.4, 0.403);
        for x in t {
            assert!((c.point(x).y - 0.5).abs() < 1e-15);
        }
    }

    #[test]
    fn a_line_crosses_once_and_one_along_the_crease_never() {
        let across = Curve2::Line(Line2::new(Point2::new(0.2, 0.0), Vec2::new(0.1, 1.0)).unwrap());
        assert_eq!(found(&across).unwrap(), vec![0.5]);
        let along = Curve2::Line(Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap());
        assert_eq!(found(&along).unwrap(), Vec::<f64>::new());
    }

    /// The unit square in space and `uv`, and its grid with the one crease `u = 0.5`.
    fn creased() -> (Surface, Grid) {
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ],
        )
        .unwrap();
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
        let spec = TessSpec::new(Length::from_mm(0.1), Resolution::default()).unwrap();
        let grid = Grid {
            chord: 0.1,
            zone: 1e-6,
            edge: None,
            ask: spec.ask(),
            angle: None,
            poles: Vec::new(),
            creases: vec![Crease {
                axis: ParamAxis::U,
                at: 0.5,
            }],
            scale: (1.0, 1.0),
            lo: Point2::new(0.0, 0.0),
            hi: Point2::new(1.0, 1.0),
            delta: 0.0,
            read: None,
            apart: Apart::ZERO,
            us: vec![0.0, 1.0],
            vs: vec![0.0, 0.5, 1.0],
            m: vec![Bend::ZERO; 2],
        };
        (surface, grid)
    }

    /// The polygon `ring` in `surface`'s `uv`, its points and its segments in turn.
    fn polygon(surface: &Surface, ring: &[(f64, f64)]) -> Points {
        let mut s = Points::default();
        let n = ring.len() as u32;
        for (i, &(x, y)) in (0u32..).zip(ring) {
            let uv = Point2::new(x, y);
            s.push(uv, surface.point(uv), Some(i), false);
            s.segments.push([i, (i + 1) % n]);
        }
        s
    }

    #[test]
    fn a_vertex_beside_a_crease_is_moved_onto_it_only_within_two_zones() {
        // The bottom edge's vertex is `off` past the crease and its sample on the crease is
        // gone, so the edge crosses it between two points.
        let (surface, grid) = creased();
        for (off, meets) in [(1.5e-6, true), (2.5e-6, false)] {
            let ring = [
                (0.0, 0.0),
                (0.5 + off, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
                (0.5, 1.0),
                (0.0, 1.0),
            ];
            let mut s = polygon(&surface, &ring);
            let at = s.at[1];
            assert_eq!(grid.constrain(&surface, &mut s).is_ok(), meets, "{off}");
            if meets {
                // Moved in `uv` alone: its point is the body's vertex.
                assert_eq!((s.uv[1].x, s.at[1]), (0.5, at));
                assert_eq!(s.uv.get(6..), Some(&[Point2::new(0.5, 0.5)][..]));
            }
        }
    }

    #[test]
    fn a_cut_a_rounding_from_a_creases_end_is_that_end() {
        // The square's top vertex is on the crease one rounding above the cells' last cut
        // `v = 1`: a point there would be a twin of the vertex, and the triangles on the two
        // would have one centroid.
        let top = 1.0 + f64::EPSILON;
        let (surface, grid) = creased();
        let ring = [
            (0.0, 0.0),
            (0.5, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.5, top),
            (0.0, 1.0),
        ];
        let mut s = polygon(&surface, &ring);
        grid.constrain(&surface, &mut s).unwrap();
        // The crease's one inner point is the cut at `v = 0.5`.
        assert_eq!(s.uv.get(6..), Some(&[Point2::new(0.5, 0.5)][..]));
    }

    #[test]
    fn an_inflection_on_the_crease_is_one_crossing() {
        // `0.5 + (t - 0.4)³`: no piece holding the root is monotone by its derivative's
        // enclosure, yet the curve changes side there.
        let y = |a: f64, b: f64, c: f64| 0.5 + (a - 0.4) * (b - 0.4) * (c - 0.4);
        let pts = vec![
            [0.0, y(0.0, 0.0, 0.0)],
            [1.0 / 3.0, y(0.0, 0.0, 1.0)],
            [2.0 / 3.0, y(0.0, 1.0, 1.0)],
            [1.0, y(1.0, 1.0, 1.0)],
        ];
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = Curve2::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
        let t = found(&c).unwrap();
        assert_eq!(t.len(), 1, "{t:?}");
        assert!((c.point(t[0]).y - 0.5).abs() <= 1e-9);
    }

    #[test]
    fn a_crossing_within_the_snap_of_an_end_is_the_end() {
        // The line crossed `1e-10` from the start, which is moved onto it.
        let c =
            Curve2::Line(Line2::new(Point2::new(0.0, 0.5 - 1e-10), Vec2::new(1.0, 1e-10)).unwrap());
        assert_eq!(found(&c).unwrap(), Vec::<f64>::new());
    }

    #[test]
    fn a_touch_within_the_snap_is_no_crossing() {
        // `0.5 + (t - 0.4)²`: a double root; its pieces near it fall within the snap.
        assert_eq!(found(&dip(0.4, 0.4)).unwrap(), Vec::<f64>::new());
    }

    /// A net about the z axis, 32 cubic arcs round, its last row across `off` from its first
    /// but where that is a pole (`top` 0), with its period read back.
    fn round(off: f64, top: f64) -> Surface {
        let step = HALF_PI / 8.0;
        let (q, p) = scx_num::fmath::sin_cos(0.25 * step);
        let handle = 4.0 / 3.0 * q / p;
        let mut pts = Vec::new();
        for i in 0..=96 {
            // The arc's end nearest the point, and the way its handle points.
            let (end, way) = ((i + 1) / 3 % 32, [0.0, handle, -handle][i % 3]);
            let (s, c) = scx_num::fmath::sin_cos(step * end as f64);
            let (x, y) = (10.0 * (c - way * s), 10.0 * (s + way * c));
            let d = if i == 96 { off } else { 0.0 };
            for (w, z) in [(1.0, 0.0), (1.0, 5.0), (top, 10.0)] {
                pts.push([w * (x + d), w * y, z]);
            }
        }
        let knots = [0.0]
            .into_iter()
            .chain((0..=32).flat_map(|k| [f64::from(k); 3]))
            .chain([32.0]);
        let net = NurbsSurface::new(
            KnotVector::new(3, knots.collect()).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(97, 3, pts).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net.with_stated_period(ParamAxis::U).unwrap()))
    }

    #[test]
    fn a_net_past_its_cut_is_charged_what_its_end_rows_are_apart() {
        let spec = |chord| {
            TessSpec::new(Length::from_mm(chord), Resolution::default())
                .unwrap()
                .with_angle(0.2)
                .unwrap()
        };
        let uv = (Point2::new(28.0, 0.0), Point2::new(36.0, 1.0));
        // The rows apart by the stated closure: arcs merged, the net's own arcs
        // (a chord too small to merge at), and beside a pole, where the merged net has no tilt.
        for (top, chord, merged) in [(1.0, 1.0, true), (1.0, 1e-3, false), (0.0, 1.0, false)] {
            let off = 5e-8;
            let g = Grid::over_box(&round(off, top), uv, &spec(chord)).unwrap();
            let least = [3.0 * off / g.scale.0, off / g.scale.1];
            for (s, l) in g.apart.slopes.iter().zip(least) {
                assert!(*s >= l, "{top} {chord}: {s} under {l}");
            }
            assert_eq!(g.apart.twist.is_infinite(), merged, "{top} {chord}");
            assert!(g.m.iter().all(|b| b.tilt > 0.0), "{top} {chord}");
        }
        // Equal rows are charged nothing.
        let g = Grid::over_box(&round(0.0, 0.0), uv, &spec(0.1)).unwrap();
        assert_eq!(g.apart, Apart::ZERO);
    }
}
