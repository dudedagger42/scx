// Written for solidcorex. Apache-2.0.
//! The suite's closed forms (invariant I5): plain `f64`, no kernel type, each derived in its
//! doc comment. `A(r) = r² (1 − π/4)` is the spandrel: a square corner of side `r` less the
//! quarter disc of radius `r` a round leaves in it. Lengths in mm, volumes in mm³.
//!
//! Two references that need no closed form of their own: [`convex_volume`] (a convex
//! polyhedron by clipping a box, the truth of chamfers with mitred corners) and [`integral`]
//! (Gauss-Legendre panels, for a truth that is a one-dimensional integral of an exact
//! section area).

use core::f64::consts::PI;

use scx_num::fmath;

/// `A(r) = r² (1 − π/4)`: the square `r × r` less its inscribed quarter disc.
pub fn spandrel(r: f64) -> f64 {
    r * r * (1.0 - PI / 4.0)
}

/// The spandrel's centroid, from each of the two faces it stands on:
/// `c(r) = r (10 − 3π) / (3 (4 − π))`. The square's first moment about a face is `r³/2`;
/// the quarter disc's is `r³/3` about a diameter, so about the far side of the square
/// `(π r²/4) r − r³/3`. Their difference over `A(r)`:
/// `(r³/2 − π r³/4 + r³/3) / A(r) = r (10 − 3π) / (12 (1 − π/4)) = r (10 − 3π) / (3 (4 − π))`.
pub fn spandrel_centroid(r: f64) -> f64 {
    r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI))
}

/// A round of radius `r` along a straight edge `len` long between two square planes: its
/// section is the spandrel all along, `A(r) · len`.
pub fn straight_round(r: f64, len: f64) -> f64 {
    spandrel(r) * len
}

/// A chamfer of distances `d1`, `d2` along a straight square edge `len` long: the right
/// triangle `d1 d2 / 2` all along.
pub fn straight_chamfer(d1: f64, d2: f64, len: f64) -> f64 {
    d1 * d2 / 2.0 * len
}

/// A round of radius `r` on a circular edge of radius `big_r` between a plane and a coaxial
/// cylinder, swept through `turn` radians (`2π` for a whole rim). By Pappus, the spandrel's
/// area times the path of its centroid: `turn · (R ∓ c(r)) · A(r)`. On a convex rim (the
/// material inside the cylinder) the centroid lies `c` inside the rim, so `−`; at a concave
/// foot (a boss standing on a plane, the fillet outside the cylinder) it lies `c` outside, so
/// `+`.
pub fn ring_round(big_r: f64, r: f64, convex: bool, turn: f64) -> f64 {
    let c = spandrel_centroid(r);
    let at = if convex { big_r - c } else { big_r + c };
    turn * at * spandrel(r)
}

/// An equal chamfer `d` on a circular edge of radius `big_r`, as [`ring_round`]: the triangle
/// `d²/2` with its centroid `d/3` from each leg, `turn · (R ∓ d/3) · d²/2`.
pub fn ring_chamfer(big_r: f64, d: f64, convex: bool, turn: f64) -> f64 {
    let at = if convex {
        big_r - d / 3.0
    } else {
        big_r + d / 3.0
    };
    turn * at * d * d / 2.0
}

/// Three equal rounds `r` meeting at a box corner on a ball: the corner cube `r³` less the
/// ball's octant `π r³ / 6`, `r³ (1 − π/6)`. The three rounds' straight parts each stop `r`
/// from the corner, so a box's blended volume is
/// `V − Σ A(r) (Lᵢ − r) − r³ (1 − π/6)`.
pub fn ball_corner(r: f64) -> f64 {
    r * r * r * (1.0 - PI / 6.0)
}

/// What two rounds `r` along the two edges of a square turn (two edges meeting at 90° on one
/// face, on a box) take twice if each is counted as a straight round to the corner: the two
/// prisms `A(r) · r` over the corner cell, less the mitred corner they really take there.
/// In the `r × r × r` cell at the corner, each round takes the spandrel's points on its own
/// side of the mitre plane: with `s` the distance from the round's axis plane, the spandrel is
/// `r − √(r² − s²)` deep and the mitre leaves it `s` wide, so each side takes
/// `∫₀^r s (r − √(r² − s²)) ds = r³/2 − r³/3 = r³/6`, together `r³/3`, against
/// `2 r³ (1 − π/4)` counted: the overlap is `r³ (5/3 − π/2)`.
pub fn mitre_turn(r: f64) -> f64 {
    r * r * r * (5.0 / 3.0 - PI / 2.0)
}

/// Three equal chamfers `d` at a box corner with a mitred corner: each straight chamfer runs
/// the edge's whole length, `d²/2` each, and the three prisms over the corner overlap in a
/// volume `3 · d³/3 − d³/4 = 3d³/4` (each pair shares the pyramid `d³/3`, and the three share
/// the tetrahedron `d³/4` over the mitre point): what is added back.
pub fn chamfer_mitre3(d: f64) -> f64 {
    3.0 * d * d * d / 4.0
}

/// As [`chamfer_mitre3`] with a facet at the corner: the facet through the three rails'
/// meeting points takes the tetrahedron `d³/12` more, so `3d³/4 − d³/12 = 2d³/3`.
pub fn chamfer_facet3(d: f64) -> f64 {
    2.0 * d * d * d / 3.0
}

/// A planar polygon, its vertices in order counter-clockwise seen from outside.
type Poly = Vec<[f64; 3]>;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The box `[lo, hi]` as six outward faces.
fn box_faces(lo: [f64; 3], hi: [f64; 3]) -> Vec<Poly> {
    let p = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    // corners by bits (x, y, z); each face listed counter-clockwise from outside
    [
        [0, 4, 6, 2], // x = lo
        [1, 3, 7, 5], // x = hi
        [0, 1, 5, 4], // y = lo
        [2, 6, 7, 3], // y = hi
        [0, 2, 3, 1], // z = lo
        [4, 5, 7, 6], // z = hi
    ]
    .iter()
    .map(|f| f.iter().map(|&i| p(i)).collect())
    .collect()
}

/// The pseudo-angle of `(u, v)` in `[0, 4)`, increasing counter-clockwise like the angle: no
/// transcendental, so the order is the same bits everywhere.
fn pseudo_angle(u: f64, v: f64) -> f64 {
    let s = u.abs() + v.abs();
    if s == 0.0 {
        return 0.0;
    }
    let t = u / s;
    if v >= 0.0 { 1.0 - t } else { 3.0 + t }
}

/// The faces clipped to `n · x <= c`, with the cap the plane leaves.
fn clip(faces: &[Poly], n: [f64; 3], c: f64) -> Vec<Poly> {
    let mut out = Vec::new();
    let mut cap: Vec<[f64; 3]> = Vec::new();
    // a face lying on the plane is the cap already: another would count it twice
    let mut on_plane = false;
    for f in faces {
        on_plane |= f.iter().all(|&p| dot(n, p) - c == 0.0);
        let mut kept: Poly = Vec::new();
        let k = f.len();
        for i in 0..k {
            let (a, b) = (f[i], f[(i + 1) % k]);
            let (da, db) = (dot(n, a) - c, dot(n, b) - c);
            if da <= 0.0 {
                kept.push(a);
            }
            if (da < 0.0 && db > 0.0) || (da > 0.0 && db < 0.0) {
                let t = da / (da - db);
                let x = [
                    a[0] + t * (b[0] - a[0]),
                    a[1] + t * (b[1] - a[1]),
                    a[2] + t * (b[2] - a[2]),
                ];
                kept.push(x);
                cap.push(x);
            } else if da == 0.0 {
                cap.push(a);
            }
        }
        if kept.len() >= 3 {
            out.push(kept);
        }
    }
    if cap.len() >= 3 && !on_plane {
        let m = cap.len() as f64;
        let mid = cap.iter().fold([0.0; 3], |s, p| {
            [s[0] + p[0] / m, s[1] + p[1] / m, s[2] + p[2] / m]
        });
        // a basis (u, v) of the plane with u × v along n: counter-clockwise seen from outside
        let a = if n[0].abs() < 0.9 * dot(n, n).sqrt() {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let u = cross(a, n);
        let v = cross(n, u);
        let mut keyed: Vec<(f64, [f64; 3])> = cap
            .iter()
            .map(|&p| {
                let d = sub(p, mid);
                (pseudo_angle(dot(d, u), dot(d, v)), p)
            })
            .collect();
        keyed.sort_by(|x, y| x.0.total_cmp(&y.0));
        out.push(keyed.into_iter().map(|(_, p)| p).collect());
    }
    out
}

/// The volume of the convex polyhedron `{x : nᵢ · x <= cᵢ}` inside the box `bound`
/// (`[lo, hi]`), by clipping the box with each half-space in turn and summing, over the
/// faces, the tetrahedra from the origin (the divergence theorem). Exact up to rounding: the
/// truth of a chamfered convex polyhedron with mitred corners, whose planes are the body's
/// and one per chamfer. A normal need not be a unit vector.
pub fn convex_volume(planes: &[([f64; 3], f64)], bound: [[f64; 3]; 2]) -> f64 {
    let mut faces = box_faces(bound[0], bound[1]);
    for &(n, c) in planes {
        faces = clip(&faces, n, c);
    }
    let mut v = 0.0;
    for f in &faces {
        for i in 1..f.len().saturating_sub(1) {
            v += dot(f[0], cross(f[i], f[i + 1]));
        }
    }
    v / 6.0
}

/// The nodes and weights of Gauss-Legendre's rule of `n` points on `[-1, 1]`, by Newton's
/// method on the Legendre polynomial from the usual cosine guesses.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut x = fmath::cos(PI * (i as f64 + 0.75) / (nf + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let kf = k as f64;
                let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                p0 = p1;
                p1 = p2;
            }
            dp = nf * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() <= 4e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// `∫ f` over `[a, b]` by 20-point Gauss-Legendre panels, the panel count doubled until two
/// estimates agree to `1e-13` of `∫ |f|` (at most 4096 panels). For a truth that is a
/// one-dimensional integral of an exact section area.
///
/// # Panics
///
/// If the panels do not settle: the integrand is not smooth enough for this rule.
pub fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let rule = gauss_legendre(20);
    let on = |panels: usize| {
        let h = (b - a) / panels as f64;
        let (mut s, mut mag) = (0.0, 0.0);
        for k in 0..panels {
            let mid = a + h * (k as f64 + 0.5);
            for &(x, w) in &rule {
                let y = w * f(mid + 0.5 * h * x);
                s += y;
                mag += y.abs();
            }
        }
        (s * 0.5 * h, mag * 0.5 * h.abs())
    };
    let mut last = on(1).0;
    let mut panels = 2;
    while panels <= 4096 {
        let (now, mag) = on(panels);
        // relative to ∫|f|, so an integral of zero settles too
        if (now - last).abs() <= 1e-13 * mag.max(f64::MIN_POSITIVE) {
            return now;
        }
        last = now;
        panels *= 2;
    }
    panic!("the integral over [{a}, {b}] did not settle: {last}");
}

/// The spandrel's first moment about either face it stands on, `∫ b dA` with `b` the depth
/// into the other face: `r³ (5/6 − π/4)`. The square `r × r` gives `r · r²/2`; the quarter
/// disc (centre at the square's far corner) gives its area `π r²/4` times its centroid's
/// distance `r − 4r/(3π)`, `π r³/4 − r³/3`; their difference is `r³/2 − π r³/4 + r³/3`. It
/// equals `c(r) A(r)` ([`spandrel_centroid`], [`spandrel`]). A round ended by a face at angle
/// `β` to its edge (measured inside the face it runs along) is `b cot β` short at depth `b`,
/// so it removes `cot β` times this less than a square end.
pub fn spandrel_moment(r: f64) -> f64 {
    r * r * r * (5.0 / 6.0 - PI / 4.0)
}

/// The section a round of radius `r` leaves between two planes meeting at the interior angle
/// `angle` (radians, in `(0, π)`): the kite from the edge to the two tangent points and the
/// centre, `r² cot(angle/2)`, less the circular sector at the centre, `(π − angle) r²/2`. At
/// a right angle it is [`spandrel`].
pub fn wedge_spandrel(r: f64, angle: f64) -> f64 {
    r * r * (1.0 / fmath::tan(angle / 2.0) - (PI - angle) / 2.0)
}

/// The suitcase corner (scx's row `BL13`): the cube of side `a` with rounds `r` on the two top
/// edges at one corner and a round `big >= r` on the upright edge there, all running the
/// edges' whole lengths. Below the top `r` each section across the upright is the square
/// `a × a` with its corner rounded by `big`. In the top `r`, at `t` above the rounds' axis
/// height with `h = √(r² − t²)`, each top round leaves the square `a − r + h` wide, and the
/// corner is the torus about the upright's axis (major radius `big − r`, minor `r`), whose
/// section there is a circle of radius `big − r + h` tangent to both sides: the square
/// `(a − r + h)²` less the spandrel of that radius. The top `r` is integrated by [`integral`]
/// under `t = r sin θ`, which makes the integrand smooth at `t = r`.
pub fn suitcase(a: f64, r: f64, big: f64) -> f64 {
    let below = (a - r) * (a * a - spandrel(big));
    let top = integral(
        |th| {
            let h = r * fmath::cos(th);
            let w = a - r + h;
            (w * w - spandrel(big - r + h)) * r * fmath::cos(th)
        },
        0.0,
        PI / 2.0,
    );
    below + top
}

/// `½ ∮ (x dy − y dx)` along the segment from `a` to `b`: a line's share of the area of a
/// loop by Green's theorem.
fn green_line(a: [f64; 2], b: [f64; 2]) -> f64 {
    0.5 * (a[0] * b[1] - b[0] * a[1])
}

/// `½ ∮ (x dy − y dx)` along the arc of the circle about `c` of radius `r` from the angle
/// `t0` to `t1` (either way). With `x = cₓ + r cos t`, `y = c_y + r sin t` the integrand is
/// `r² + cₓ r cos t + c_y r sin t`, so the share is
/// `½ (r² (t₁ − t₀) + cₓ r (sin t₁ − sin t₀) − c_y r (cos t₁ − cos t₀))`.
fn green_arc(c: [f64; 2], r: f64, t0: f64, t1: f64) -> f64 {
    0.5 * (r * r * (t1 - t0) + c[0] * r * (fmath::sin(t1) - fmath::sin(t0))
        - c[1] * r * (fmath::cos(t1) - fmath::cos(t0)))
}

/// The section a round `r` of a square corner changes when it rolls over a rounded rim
/// (scx's whole-length tangent roll-over, row `BL25`). In the section plane, the corner is
/// at the origin between the strip `y = 0`, `0 <= x <= a + r1`, and the face `x = 0`; the
/// strip's far edge `(a + r1, 0)` is rounded `r1`, so the strip is flat for `0 <= x <= a`
/// and the rim's arc about `(a, −r1)` runs on from `Q = (a, 0)`. With `a < r` the ball does
/// not fit on the strip: it touches `x = 0` (its centre at `x = r`) and the rim's arc. On
/// the side `outside` (a concave corner: the face `x = 0` stands on the strip) it touches the
/// rim from outside, `r1 + r` from the rim's axis; else (a convex corner: the face `x = 0`
/// falls from the strip) from inside, `r1 − r` from it. So the ball's centre is
/// `(r, c_y)`, `c_y = −r1 + √(reach² − (r − a)²)`, the contact `T` lies on the rim at the
/// angle `t = atan2(c_y + r1, r − a)` about its axis, and the ball's foot on `x = 0` is
/// `W = (0, c_y)`. The section changed is the loop `P = (0, 0)`, the strip to `Q`, the rim's
/// arc to `T`, the ball's arc to `W` (outside from the angle `t − π` to `−π`, inside from
/// `t` to `π`) and back to `P`: its area, by Green's theorem on those lines and arcs. Added
/// to the solid outside, taken from it inside; a prism `L` long changes by `L` times it.
pub fn roll_section(a: f64, r1: f64, r: f64, outside: bool) -> f64 {
    let rim = [a, -r1];
    let reach = if outside { r1 + r } else { r1 - r };
    let cy = rim[1] + (reach * reach - (r - a) * (r - a)).sqrt();
    let t = fmath::atan2(cy - rim[1], r - a);
    let (from, to) = if outside { (t - PI, -PI) } else { (t, PI) };
    let loop_area = green_line([0.0, 0.0], [a, 0.0])
        + green_arc(rim, r1, PI / 2.0, t)
        + green_arc([r, cy], r, from, to)
        + green_line([0.0, cy], [0.0, 0.0]);
    loop_area.abs()
}
