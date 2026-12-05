// Written for solidcorex. Apache-2.0.
//! Tests of [`scx_nurbs_surface::constants`], the pin's `nurbs_srf::compute_net_constants`
//! and `compute_surf_constants`: its unit tests (a plane has no chord height and no turn,
//! the request picks the outputs, the angle-length diagnostic reads differences not
//! positions) and its 36 golden cases on three upstream test surfaces
//! (`the_pins_goldens`, `data/srf_constants.txt`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::Owed;
use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::constants::{ConstantsRequest, NetConstants, surf_constants};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError};

fn knots(degree: usize, knots: Vec<f64>) -> KnotVector {
    KnotVector::new(degree, knots).unwrap()
}

/// Clamped knots on `[0, 1]` with the `interior` knots.
fn clamped(p: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; p + 1];
    k.extend_from_slice(interior);
    k.extend(vec![1.0; p + 1]);
    knots(p, k)
}

/// The surface with points `f(i, j)` for `i <= n`, `j <= m`.
fn grid(
    u: KnotVector,
    v: KnotVector,
    n: usize,
    m: usize,
    f: impl Fn(usize, usize) -> [f64; 3],
) -> NurbsSurface<3> {
    let pts = (0..=n)
        .flat_map(|i| (0..=m).map(move |j| (i, j)))
        .map(|(i, j)| f(i, j));
    let net = Net::new(n + 1, m + 1, pts.collect()).unwrap();
    NurbsSurface::new(u, v, net, None).unwrap()
}

/// The pin's test bicubic-by-quadratic: a 5 x 4 net with a wavy height.
fn bicubic() -> NurbsSurface<3> {
    grid(clamped(3, &[0.4]), clamped(2, &[0.5]), 4, 3, |i, j| {
        [i as f64, j as f64, ((i * j) % 3) as f64 * 0.5]
    })
}

fn values(c: &NetConstants) -> [Option<f64>; 5] {
    [
        c.u_chord_height,
        c.v_chord_height,
        c.u_angle_deg,
        c.v_angle_deg,
        c.uv_chord_height,
    ]
}

#[test]
fn plane_has_zero_chord_heights() {
    let s = grid(clamped(3, &[]), clamped(3, &[]), 3, 3, |i, j| {
        [i as f64, j as f64, 0.0]
    });
    let c = s.net_constants(1e-9, ConstantsRequest::ALL);
    assert_eq!(values(&c), [Some(0.0); 5]);
    assert_eq!(c.owed, Owed::SizeSamples);
}

#[test]
fn request_selects_outputs() {
    let req = ConstantsRequest {
        u_chord_height: false,
        v_chord_height: true,
        u_angle_deg: true,
        v_angle_deg: false,
        uv_chord_height: false,
    };
    let c = bicubic().net_constants(1e-9, req);
    let [u_ch, v_ch, u_ang, v_ang, uv_ch] = values(&c);
    assert!(u_ch.is_none() && v_ang.is_none() && uv_ch.is_none());
    assert!(v_ch.is_some() && u_ang.is_some());
}

#[test]
fn surf_constants_of_a_plane() {
    let dom = Extent2d::from_bounds(0.0, 0.0, 2.0, 3.0).unwrap();
    let f = |[u, v]: [f64; 2]| Ok::<_, ()>([u, v, 0.0]);
    let c = surf_constants(f, &dom, ConstantsRequest::ALL).unwrap();
    assert_eq!(c.u_chord_height, Some(0.0));
    assert_eq!(c.uv_chord_height, Some(0.0));
    assert_eq!(c.u_angle_deg, Some(0.0));
    assert!(!c.nonfinite_angle_length);
}

#[test]
fn angle_length_diagnostic_uses_differences_not_positions() {
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let angles = ConstantsRequest {
        u_chord_height: false,
        v_chord_height: false,
        uv_chord_height: false,
        ..ConstantsRequest::ALL
    };
    for x in [0.0, 1e155] {
        let eval = |[u, v]: [f64; 2]| Ok::<_, ()>([x, u, v]);
        let c = surf_constants(eval, &dom, angles).unwrap();
        assert!(!c.nonfinite_angle_length, "translation {x}");
        assert_eq!((c.u_angle_deg, c.v_angle_deg), (Some(0.0), Some(0.0)));
    }

    let eval = |[u, v]: [f64; 2]| Ok::<_, ()>([u * 1e300, v, 0.0]);
    let c = surf_constants(eval, &dom, angles).unwrap();
    assert!(c.nonfinite_angle_length);
    // The pin's arithmetic is kept: dividing by infinity makes the u direction zero, which
    // turns 90 degrees at each of three steps.
    assert_eq!((c.u_angle_deg, c.v_angle_deg), (Some(270.0), Some(0.0)));

    let no_angles = ConstantsRequest {
        u_angle_deg: false,
        v_angle_deg: false,
        ..angles
    };
    let c = surf_constants(eval, &dom, no_angles).unwrap();
    assert!(!c.nonfinite_angle_length, "unrequested walks do not run");
}

/// The evaluator's first error is the answer.
#[test]
fn an_evaluator_error_is_returned() {
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let eval = |[u, _]: [f64; 2]| if u > 0.5 { Err(u) } else { Ok([u, 0.0, 0.0]) };
    assert_eq!(surf_constants(eval, &dom, ConstantsRequest::ALL), Err(0.75));
}

/// Over [`scx_nurbs_surface::constants::LIMIT_ANG_RAD`] the walk stops and scales the sum
/// by the integer quotient of the steps: a zig-zag row of 9 points turns pi at each turn; the
/// sum is 4 pi after the 5th step, past the limit at the 6th, and scaled there by 8 / 6 = 1.
#[test]
fn a_turn_past_the_limit_is_scaled_by_an_integer_quotient() {
    let s = grid(
        clamped(1, &[]),
        clamped(1, &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]),
        1,
        8,
        |i, j| [(j % 2) as f64, i as f64, 0.0],
    );
    let req = ConstantsRequest {
        u_chord_height: false,
        v_chord_height: false,
        u_angle_deg: false,
        v_angle_deg: true,
        uv_chord_height: false,
    };
    let c = s.net_constants(1e-9, req);
    assert!((c.v_angle_deg.unwrap() - 720.0).abs() < 1e-9, "{c:?}");
}

struct Case {
    name: String,
    surface: String,
    net: bool,
    zone: f64,
    want: ConstantsRequest,
    domain: Option<Extent2d>,
    values: [f64; 5],
}

fn floats(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

fn data() -> (Vec<(String, NurbsSurface<3>)>, Vec<Case>) {
    let mut surfaces = Vec::new();
    let mut cases = Vec::new();
    for line in include_str!("data/srf_constants.txt").lines() {
        let f: Vec<&str> = line.split(" | ").map(str::trim).collect();
        match f[0] {
            "surface" => {
                let pq = floats(f[2]);
                let rc = floats(f[3]);
                let (rows, cols) = (rc[0] as usize, rc[1] as usize);
                let pts = floats(f[4]).chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
                let net = Net::new(rows, cols, pts).unwrap();
                let u = knots(pq[0] as usize, floats(f[5]));
                let v = knots(pq[1] as usize, floats(f[6]));
                surfaces.push((f[1].to_owned(), NurbsSurface::new(u, v, net, None).unwrap()));
            }
            "case" => {
                let w: Vec<bool> = f[5].split(' ').map(|x| x == "1").collect();
                let domain = (f[6] != "-").then(|| {
                    let d = floats(f[6]);
                    Extent2d::from_bounds(d[0], d[1], d[2], d[3]).unwrap()
                });
                assert_eq!(f[7], "0", "every golden succeeds");
                let v = floats(f[8]);
                cases.push(Case {
                    name: f[1].to_owned(),
                    surface: f[2].to_owned(),
                    net: f[3] == "net",
                    zone: if f[4] == "-" {
                        0.0
                    } else {
                        f[4].parse().unwrap()
                    },
                    want: ConstantsRequest {
                        u_chord_height: w[0],
                        v_chord_height: w[1],
                        u_angle_deg: w[2],
                        v_angle_deg: w[3],
                        uv_chord_height: w[4],
                    },
                    domain,
                    values: [v[0], v[1], v[2], v[3], v[4]],
                });
            }
            _ => {}
        }
    }
    (surfaces, cases)
}

/// The pin's 36 golden cases: every value within 1e-9 of the pin's (relative above 1), the
/// unwanted ones absent.
#[test]
fn the_pins_goldens() {
    let (surfaces, cases) = data();
    assert_eq!((surfaces.len(), cases.len()), (3, 36));
    for c in &cases {
        let s = &surfaces.iter().find(|(n, _)| *n == c.surface).unwrap().1;
        let got = if c.net {
            s.net_constants(c.zone, c.want)
        } else {
            let eval = |uv: [f64; 2]| s.point(uv, [Approach::Above; 2]);
            surf_constants::<NurbsSurfaceError>(eval, &c.domain.unwrap(), c.want).unwrap()
        };
        for (g, want) in values(&got).iter().zip(c.values) {
            match g {
                None => assert_eq!(want, 0.0, "{}", c.name),
                Some(g) => assert!(
                    (g - want).abs() <= 1e-9 * want.abs().max(1.0),
                    "{}: {g} against {want}",
                    c.name
                ),
            }
        }
    }
}
