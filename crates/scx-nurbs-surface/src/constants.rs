// Written for solidcorex. Apache-2.0.
//! A surface's size constants for a mesher: chord heights and turning angles in the u, v
//! and diagonal directions, from the control net ([`NurbsSurface::net_constants`], the pin's
//! `nurbs_srf::compute_net_constants`, `sm_ComputeNetConstants`) or from a 5 x 5 grid of
//! evaluations over a box of parameters ([`surf_constants`], the pin's
//! `compute_surf_constants`, `sm_ComputeSurfConstants`).
//!
//! The values are estimates, not bounds: the polygons and the grid are what the pin reads,
//! with its quirks kept (a row with no chord base is skipped by its angle walk too; a turning
//! angle past [`LIMIT_ANG_RAD`] is scaled by an integer quotient; a failed evaluation of the
//! net's diagonal reuses the point the walks before it left).
//!
//! | pin (`solidcore::nurbs::nurbs_srf`) | here |
//! |---|---|
//! | `compute_net_constants(None, sur, ..)` | [`NurbsSurface::net_constants`] |
//! | `compute_net_constants(Some((eval, dom)), ..)` | the caller calls [`surf_constants`] |
//! | `compute_surf_constants` | [`surf_constants`] |
//! | `ConstantsRequest`, `NetConstants` | [`ConstantsRequest`], [`NetConstants`] |
//! | `chord_sq` | `chord_sq` over `scx_algo::geom::line::line_closest_point` |
//! | `turn` | `turn` |

use scx_algo::geom::line::line_closest_point;
use scx_num::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::acos;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, rad_to_deg};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;

use crate::{Net, NurbsSurface};

/// The pin's `dLimitAngRad`: a polygon's turning angle stops being summed past this (more
/// than one and a half turns).
pub const LIMIT_ANG_RAD: f64 = 10.0;

/// Which outputs of [`NurbsSurface::net_constants`] and [`surf_constants`] are wanted (the
/// pin's non-null output pointers).
// Five independent switches, as the pin's five optional outputs.
#[allow(clippy::struct_excessive_bools)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ConstantsRequest {
    /// The u chord height.
    pub u_chord_height: bool,
    /// The v chord height.
    pub v_chord_height: bool,
    /// The u turning angle.
    pub u_angle_deg: bool,
    /// The v turning angle.
    pub v_angle_deg: bool,
    /// The diagonal chord height.
    pub uv_chord_height: bool,
}

impl ConstantsRequest {
    /// Every output.
    pub const ALL: Self = Self {
        u_chord_height: true,
        v_chord_height: true,
        u_angle_deg: true,
        v_angle_deg: true,
        uv_chord_height: true,
    };
}

impl Default for ConstantsRequest {
    fn default() -> Self {
        Self::ALL
    }
}

/// Chord heights and turning angles, `Some` for each requested output.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct NetConstants {
    /// The largest distance of a u-direction polygon point from its base line.
    pub u_chord_height: Option<f64>,
    /// The largest distance of a v-direction polygon point from its base line.
    pub v_chord_height: Option<f64>,
    /// The largest turning angle (degrees) along a u-direction polygon.
    pub u_angle_deg: Option<f64>,
    /// The largest turning angle (degrees) along a v-direction polygon.
    pub v_angle_deg: Option<f64>,
    /// The largest distance of a diagonal point from its base line.
    pub uv_chord_height: Option<f64>,
    /// A requested angle walk met a step whose length is not finite; the angles keep the
    /// pin's arithmetic, which can hide that (a direction divided by infinity is zero).
    pub nonfinite_angle_length: bool,
    /// [`Owed::SizeSamples`]: the values are estimates from polygons and samples.
    pub owed: Owed,
}

/// The squared outputs before the final conversion.
#[derive(Debug, Clone, Copy, Default)]
struct Acc {
    u_ch: f64,
    v_ch: f64,
    uv_ch: f64,
    max_u_ang_rad: f64,
    max_v_ang_rad: f64,
    nonfinite_angle_length: bool,
}

impl Acc {
    fn finish(self, req: ConstantsRequest) -> NetConstants {
        NetConstants {
            u_chord_height: req.u_chord_height.then(|| sqrt(self.u_ch)),
            v_chord_height: req.v_chord_height.then(|| sqrt(self.v_ch)),
            u_angle_deg: req.u_angle_deg.then(|| rad_to_deg(self.max_u_ang_rad)),
            v_angle_deg: req.v_angle_deg.then(|| rad_to_deg(self.max_v_ang_rad)),
            uv_chord_height: req.uv_chord_height.then(|| sqrt(self.uv_ch)),
            nonfinite_angle_length: self.nonfinite_angle_length,
            owed: Owed::SizeSamples,
        }
    }
}

/// The squared distance of `next` from the line `line_pnt + t line_vec`; `None` when the line
/// has no direction or the foot is not finite.
fn chord_sq(line_pnt: Point3, line_vec: Vec3, next: Point3) -> Option<f64> {
    let t = line_closest_point(line_pnt, line_vec, next)?;
    Some((next - (line_pnt + line_vec * t)).length_squared())
}

/// `*max = c` where `c` beats it.
fn raise(max: &mut f64, c: Option<f64>) {
    if let Some(c) = c
        && c > *max
    {
        *max = c;
    }
}

/// The turning angle (radians) between the unit vectors `curr` and `last`.
fn turn(curr: Vec3, last: Vec3) -> f64 {
    acos(curr.dot(last).clamp(-1.0, 1.0))
}

fn degenerate(v: Vec3) -> bool {
    v.length_squared() < EFF_ZERO_SQ
}

/// The points the pin's net walks keep in function-scope variables: its diagonal walk over
/// evaluations reads them back where an evaluation fails.
#[derive(Debug, Clone, Copy, Default)]
struct Carry {
    line_pnt: Point3,
    last_point: Point3,
    try_point: Point3,
    next: Point3,
    line_vec: Vec3,
}

/// One direction's walks over the polygons of a net.
struct Walks {
    chord: bool,
    angle: bool,
    zone_tol: f64,
    over_limit: bool,
}

impl Walks {
    /// One polygon `pts`: its chord heights raise `ch`; its turning angle (radians), or
    /// `None` where the chord is wanted and the polygon has no base line (the pin skips the
    /// rest of the row).
    fn polygon(
        &mut self,
        pts: &[Point3],
        carry: &mut Carry,
        ch: &mut f64,
        nonfinite: &mut bool,
    ) -> Option<f64> {
        let (&first, rest) = pts.split_first()?;
        if self.chord {
            let (&last, init) = pts.split_last()?;
            carry.line_pnt = first;
            carry.last_point = last;
            carry.line_vec = last - first;
            // First and last point together: try the points before the last, back to the
            // first.
            if degenerate(carry.line_vec) {
                for &p in init.iter().rev() {
                    carry.try_point = p;
                    carry.line_vec = p - first;
                    if !degenerate(carry.line_vec) {
                        break;
                    }
                }
            }
            if degenerate(carry.line_vec) {
                return None;
            }
        }

        let k = rest.len();
        let mut total = 0.0;
        let mut last_vec = Vec3::ZERO;
        let mut curr = first;
        for (ii, &next) in (1_usize..).zip(rest) {
            carry.next = next;
            if self.chord {
                raise(ch, chord_sq(carry.line_pnt, carry.line_vec, next));
            }
            if self.angle {
                if total > LIMIT_ANG_RAD {
                    if !self.over_limit {
                        self.over_limit = true;
                        // A rough whole turning angle (an integer quotient in the pin).
                        total *= (k / ii) as f64;
                        if !self.chord {
                            break;
                        }
                    }
                    continue;
                }
                let step = next - curr;
                let dist = step.length();
                *nonfinite |= !dist.is_finite();
                // Points within the zone tolerance are skipped.
                if dist < self.zone_tol {
                    continue;
                }
                let step = step / dist;
                if !degenerate(last_vec) {
                    total += turn(step, last_vec);
                }
                last_vec = step;
            }
            curr = next;
        }
        Some(total)
    }

    /// Every polygon of `polys`: the largest turning angle raises `max_ang`.
    fn run<'a>(
        &mut self,
        polys: impl Iterator<Item = &'a [Point3]>,
        carry: &mut Carry,
        ch: &mut f64,
        max_ang: &mut f64,
        nonfinite: &mut bool,
    ) {
        for pts in polys {
            let Some(total) = self.polygon(pts, carry, ch, nonfinite) else {
                continue;
            };
            if total > *max_ang {
                *max_ang = total;
            }
            if self.over_limit && !self.chord {
                break;
            }
        }
    }
}

impl NurbsSurface<3> {
    /// Approximate chord heights and turning angles of the control net in the u, v and
    /// diagonal directions (the pin's `compute_net_constants` without a surface,
    /// `sm_ComputeNetConstants`): the u values from the polygons along u (the net's
    /// columns), the v values from those along v (its rows). Steps shorter than `zone_tol`
    /// are skipped by the angle walks. The diagonal chord height also reads the surface at
    /// five points along each diagonal of its domain, and the net's two diagonals.
    ///
    /// [`Owed::SizeSamples`]: estimates, not bounds.
    #[must_use]
    pub fn net_constants(&self, zone_tol: f64, req: ConstantsRequest) -> NetConstants {
        let net: Net<Point3> = self.points().map(|&p| Point3::from(p));
        let mut acc = Acc::default();
        let mut carry = Carry::default();

        // v: along each row, u held.
        Walks {
            chord: req.v_chord_height,
            angle: req.v_angle_deg,
            zone_tol,
            over_limit: false,
        }
        .run(
            net.rows(),
            &mut carry,
            &mut acc.v_ch,
            &mut acc.max_v_ang_rad,
            &mut acc.nonfinite_angle_length,
        );

        // u: along each column, v held.
        let columns: Vec<Vec<Point3>> = (0..net.ncols())
            .filter_map(|j| net.column(j).map(|c| c.copied().collect()))
            .collect();
        Walks {
            chord: req.u_chord_height,
            angle: req.u_angle_deg,
            zone_tol,
            over_limit: false,
        }
        .run(
            columns.iter().map(Vec::as_slice),
            &mut carry,
            &mut acc.u_ch,
            &mut acc.max_u_ang_rad,
            &mut acc.nonfinite_angle_length,
        );

        if req.uv_chord_height {
            self.evaluated_diagonals(&mut carry, &mut acc.uv_ch);
            net_diagonals(&net, &mut acc.uv_ch);
        }
        acc.finish(req)
    }

    /// The diagonal chord heights of the surface along its domain's two diagonals, from
    /// `[0, 0]` to `[1, 1]` and from `[0, 1]` to `[1, 0]`, on the pieces above each knot (the
    /// pin's `N_SrfEvalPt` at `NL_LEFT`). A failed evaluation leaves the point as it was
    /// (`carry`), as the pin's does.
    fn evaluated_diagonals(&self, carry: &mut Carry, uv_ch: &mut f64) {
        let dom = self.domain();
        let (u, v) = (dom.x_interval(), dom.y_interval());
        let at = |du: f64, dv: f64| {
            self.point([u.evaluate(du), v.evaluate(dv)], [Approach::Above; 2])
                .ok()
                .map(Point3::from)
        };
        for jj in 0..2_i32 {
            let ds = if jj == 0 { -0.25 } else { 0.25 };
            let jjf = f64::from(jj);
            if let Some(p) = at(0.0, jjf) {
                carry.line_pnt = p;
            }
            if let Some(p) = at(1.0, 1.0 - jjf) {
                carry.last_point = p;
            }
            carry.line_vec = carry.last_point - carry.line_pnt;
            let mut itr = 0_i32;
            // First and last corner together: try a middle point.
            while itr <= 3 && degenerate(carry.line_vec) {
                let du = 1.0 - 0.25 * f64::from(itr);
                let dv = f64::from(1 - jj) + ds * f64::from(itr);
                if let Some(p) = at(du, dv) {
                    carry.try_point = p;
                }
                carry.line_vec = carry.try_point - carry.line_pnt;
                itr += 1;
            }
            // A singular diagonal.
            if itr == 4 {
                continue;
            }
            for itr in 1..=3_i32 {
                let du = 0.25 * f64::from(itr);
                let dv = jjf - ds * f64::from(itr);
                if let Some(p) = at(du, dv) {
                    carry.next = p;
                }
                raise(uv_ch, chord_sq(carry.line_pnt, carry.line_vec, carry.next));
            }
        }
    }
}

/// The diagonal chord heights of the net's two diagonals, from `[0, 0]` to `[c, c]` and
/// from `[0, m]` to `[c, m - c]`, `c` the smaller of the last row and column indices.
fn net_diagonals(net: &Net<Point3>, uv_ch: &mut f64) {
    let (n, m) = (net.nrows() - 1, net.ncols() - 1);
    let cnt = m.min(n);
    let p = |i: usize, j: usize| net.get(i, j).copied();
    for down in [false, true] {
        // Column of the diagonal at row `itr`, and of the base's tries back from row `cnt`.
        let col = |itr: usize| if down { m - itr } else { itr };
        let (Some(line_pnt), Some(last_point)) = (p(0, col(0)), p(cnt, col(cnt))) else {
            continue;
        };
        let mut line_vec = last_point - line_pnt;
        let mut itr = 1;
        // First and last point together: try a middle point.
        while itr < cnt && degenerate(line_vec) {
            let Some(try_point) = p(cnt - itr, col(cnt - itr)) else {
                break;
            };
            line_vec = try_point - line_pnt;
            itr += 1;
        }
        // A singular diagonal (the pin's test, true too where the last try found a base).
        if itr == cnt {
            continue;
        }
        for itr in 1..=cnt {
            if let Some(next) = p(itr, col(itr)) {
                raise(uv_ch, chord_sq(line_pnt, line_vec, next));
            }
        }
    }
}

/// Approximate chord heights and turning angles of a surface in the u, v and diagonal
/// directions from a 5 x 5 grid of evaluations over `domain` (the pin's
/// `compute_surf_constants`, `sm_ComputeSurfConstants`); `eval` is the surface's point at
/// `[u, v]`.
///
/// [`Owed::SizeSamples`]: estimates, not bounds.
///
/// # Errors
///
/// The first error of `eval`.
pub fn surf_constants<E>(
    mut eval: impl FnMut([f64; 2]) -> Result<[f64; 3], E>,
    domain: &Extent2d,
    req: ConstantsRequest,
) -> Result<NetConstants, E> {
    let mut acc = Acc::default();
    let mut at = |du: f64, dv: f64| {
        let p = domain.evaluate(du, dv);
        eval([p.x, p.y]).map(Point3::from)
    };
    // The grid's point `k` of 4 along a polygon, and the point across it.
    let quarter = |k: u32| f64::from(k) / 4.0;

    // v: for every u row, along v.
    for jj in 0..=4 {
        let du = quarter(jj);
        let mut line_pnt = Point3::ORIGIN;
        let mut line_vec = Vec3::ZERO;
        if req.v_chord_height {
            line_pnt = at(du, 0.0)?;
            let last_point = at(du, 1.0)?;
            line_vec = last_point - line_pnt;
            let mut try_index = 3;
            // First and last point together: try a middle point.
            while degenerate(line_vec) {
                let try_point = at(du, quarter(try_index))?;
                line_vec = try_point - line_pnt;
                if try_index == 0 {
                    break;
                }
                try_index -= 1;
            }
            if degenerate(line_vec) {
                continue;
            }
        }
        let mut total = 0.0;
        let mut last_vec = Vec3::ZERO;
        let mut curr = at(du, 0.0)?;
        for ii in 1..=4 {
            let next = at(du, quarter(ii))?;
            if req.v_chord_height {
                raise(&mut acc.v_ch, chord_sq(line_pnt, line_vec, next));
            }
            if req.v_angle_deg {
                let step = next - curr;
                let dist = step.length();
                acc.nonfinite_angle_length |= !dist.is_finite();
                if dist < EFF_ZERO {
                    break;
                }
                let step = step / dist;
                if !degenerate(last_vec) {
                    total += turn(step, last_vec);
                }
                last_vec = step;
            }
            curr = next;
        }
        if total > acc.max_v_ang_rad {
            acc.max_v_ang_rad = total;
        }
    }

    // u: for every v column, along u.
    for jj in 0..=4 {
        let dv = quarter(jj);
        let mut line_pnt = Point3::ORIGIN;
        let mut line_vec = Vec3::ZERO;
        if req.u_chord_height {
            line_pnt = at(0.0, dv)?;
            let last_point = at(1.0, dv)?;
            line_vec = last_point - line_pnt;
            let mut try_index = 3;
            while degenerate(line_vec) {
                let try_point = at(quarter(try_index), dv)?;
                line_vec = try_point - line_pnt;
                if try_index == 0 {
                    break;
                }
                try_index -= 1;
            }
            if degenerate(line_vec) {
                continue;
            }
        }
        let mut total = 0.0;
        let mut last_vec = Vec3::ZERO;
        let mut curr = at(0.0, dv)?;
        for ii in 1..=4 {
            let next = at(quarter(ii), dv)?;
            if req.u_chord_height {
                raise(&mut acc.u_ch, chord_sq(line_pnt, line_vec, next));
            }
            if req.u_angle_deg {
                let step = next - curr;
                let dist = step.length();
                acc.nonfinite_angle_length |= !dist.is_finite();
                if dist < EFF_ZERO {
                    break;
                }
                let step = step / dist;
                // The pin turns from the second step on here (from the first nonzero
                // direction along v).
                if ii > 1 {
                    total += turn(step, last_vec);
                }
                last_vec = step;
            }
            curr = next;
        }
        if total > acc.max_u_ang_rad {
            acc.max_u_ang_rad = total;
        }
    }

    // The diagonals from [0, 0] to [1, 1] and from [0, 1] to [1, 0].
    if req.uv_chord_height {
        for jj in 0..2_i32 {
            let ds = if jj == 0 { -0.25 } else { 0.25 };
            let jjf = f64::from(jj);
            let line_pnt = at(0.0, jjf)?;
            let last_point = at(1.0, 1.0 - jjf)?;
            let mut line_vec = last_point - line_pnt;
            let mut itr = 0_i32;
            while itr <= 3 && degenerate(line_vec) {
                let du = 1.0 - 0.25 * f64::from(itr);
                let dv = f64::from(1 - jj) + ds * f64::from(itr);
                let try_point = at(du, dv)?;
                line_vec = try_point - line_pnt;
                itr += 1;
            }
            if itr == 4 {
                continue;
            }
            // The first point is evaluated and not used, as in the pin (its error counts).
            at(0.0, jjf)?;
            for itr in 1..=3_i32 {
                let du = 0.25 * f64::from(itr);
                let dv = jjf - ds * f64::from(itr);
                let next = at(du, dv)?;
                raise(&mut acc.uv_ch, chord_sq(line_pnt, line_vec, next));
            }
        }
    }

    Ok(acc.finish(req))
}
