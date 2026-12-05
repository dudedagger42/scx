// Written for solidcorex. Apache-2.0.
//! Tests of the blend suite's helpers (`suite`) themselves: the closed forms against numbers
//! worked by hand, the convex-clip volume and the quadrature against the closed forms they
//! must agree with, every base solid against its volume, the representation changes (and the
//! two points the plan left open: what `Draft::heal` merges, which plane cuts
//! `split_faces` takes on a cylinder), the picks and the smooth run, and the judges: a right
//! body is right, a deliberately wrong truth is seen as wrong, a sized refusal meets I4, and
//! the tally fails on a stale or class-changed `KNOWN` entry. Synthetic cases, written for
//! scx; no kernel output is a truth here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::BlendOptions;
use scx_boolean::{Tool, split_faces};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::relations::Known;

use crate::suite::alter::{Alter, apply, cut_edge, split_by_plane, turn};
use crate::suite::bodies::{Base, Build, base, block_at};
use crate::suite::judge::{
    Case, CaseN, Class, Expect, Invariant, Tally, Verdict, against_truth, malformed, named_size,
    same, sound, table, table_n,
};
use crate::suite::run::{
    Kind, Outcome, asks, chain, edge_at, healed, run, try_edge_at, try_face_at, vol, with_cx,
};
use crate::suite::truth::{
    ball_corner, chamfer_facet3, chamfer_mitre3, convex_volume, integral, mitre_turn, ring_chamfer,
    ring_round, spandrel, straight_chamfer, straight_round,
};

const TOP: [f64; 3] = [20.0, 15.0, 20.0];

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} != {b}");
}

#[test]
fn the_closed_forms_give_the_numbers_worked_by_hand() {
    // the six bases' round and chamfer truths (plan 3.2)
    let a = spandrel;
    let tau = 2.0 * PI;
    close(24000.0 - straight_round(4.0, 40.0), 23862.654824574, 1e-12);
    close(24000.0 - straight_chamfer(4.0, 4.0, 40.0), 23680.0, 1e-15);
    close(
        4500.0 * PI - ring_round(15.0, 3.0, true, tau),
        13963.267231755,
        1e-12,
    );
    close(
        4500.0 * PI - ring_chamfer(15.0, 3.0, true, tau),
        13741.326266802,
        1e-12,
    );
    close(20000.0 + straight_round(4.0, 40.0), 20137.345175426, 1e-12);
    close(20000.0 + straight_chamfer(4.0, 4.0, 40.0), 20320.0, 1e-15);
    let foot = 36000.0 + 1500.0 * PI;
    close(
        foot + ring_round(10.0, 3.0, false, tau),
        40841.875469979,
        1e-12,
    );
    close(
        foot + ring_chamfer(10.0, 3.0, false, tau),
        41023.406653090,
        1e-12,
    );
    close(
        24000.0 - straight_round(4.0, 90.0 - 12.0) - ball_corner(4.0),
        23701.687229558,
        1e-12,
    );
    close(24000.0 - 8.0 * 90.0 + chamfer_mitre3(4.0), 23328.0, 1e-15);
    close(24000.0 - 80.0 * a(6.0), 23381.946710585, 1e-12);
    close(24000.0 - straight_chamfer(6.0, 6.0, 80.0), 22560.0, 1e-15);
}

/// The block `[0, 40] × [0, 30] × [0, 20]` as half-spaces.
const BLOCK: [([f64; 3], f64); 6] = [
    ([-1.0, 0.0, 0.0], 0.0),
    ([1.0, 0.0, 0.0], 40.0),
    ([0.0, -1.0, 0.0], 0.0),
    ([0.0, 1.0, 0.0], 30.0),
    ([0.0, 0.0, -1.0], 0.0),
    ([0.0, 0.0, 1.0], 20.0),
];

#[test]
fn the_convex_clip_agrees_with_the_chamfer_corner_forms() {
    let bound = [[-1.0; 3], [41.0, 31.0, 21.0]];
    close(convex_volume(&BLOCK, bound), 24000.0, 1e-14);
    // planes on the bound's own faces, and a plane given twice, count once
    close(
        convex_volume(&BLOCK, [[0.0; 3], [40.0, 30.0, 20.0]]),
        24000.0,
        1e-14,
    );
    let mut twice = BLOCK.to_vec();
    twice.extend(BLOCK);
    twice.push(([0.0, 0.0, 0.5], 10.0));
    close(convex_volume(&twice, bound), 24000.0, 1e-14);
    // the unit tetrahedron x, y, z >= 0, x + y + z <= 1
    let tet = [
        ([-1.0, 0.0, 0.0], 0.0),
        ([0.0, -1.0, 0.0], 0.0),
        ([0.0, 0.0, -1.0], 0.0),
        ([1.0, 1.0, 1.0], 1.0),
    ];
    close(convex_volume(&tet, [[-1.0; 3], [2.0; 3]]), 1.0 / 6.0, 1e-14);
    // three chamfers d = 4 at the corner (0, 0, 20): the edges along x and y on the top and
    // the upright one
    let d = 4.0;
    let mut planes = BLOCK.to_vec();
    planes.extend([
        ([0.0, -1.0, 1.0], 20.0 - d),
        ([-1.0, 0.0, 1.0], 20.0 - d),
        ([-1.0, -1.0, 0.0], -d),
    ]);
    // each chamfer also runs the whole of its edge: 40, 30 and 20 long, d²/2 each
    let mitre = 24000.0 - straight_chamfer(d, d, 90.0) + chamfer_mitre3(d);
    let all_edges_kept = |v: f64| v + straight_chamfer(d, d, 90.0) - chamfer_mitre3(d);
    close(convex_volume(&planes, bound), mitre, 1e-13);
    close(all_edges_kept(mitre), 24000.0, 1e-15);
    // the facet through the three points where the rails meet: x + y − z >= 2d − 20
    planes.push(([-1.0, -1.0, 1.0], 20.0 - 2.0 * d));
    let facet = 24000.0 - straight_chamfer(d, d, 90.0) + chamfer_facet3(d);
    close(convex_volume(&planes, bound), facet, 1e-13);
    close(mitre - facet, d * d * d / 12.0, 1e-12);
}

#[test]
fn the_integral_meets_integrals_known_in_closed_form() {
    close(integral(scx_num::fmath::sin, 0.0, PI), 2.0, 1e-13);
    close(integral(|x| x * x * x * x, -1.0, 2.0), 33.0 / 5.0, 1e-13);
    close(
        integral(|x| (1.0 - x * x).sqrt(), -0.5, 0.5),
        {
            // the area under the unit circle between ±1/2: x √(1 − x²) + asin x, at 1/2, twice
            let h: f64 = 0.5;
            h * (1.0 - h * h).sqrt() + scx_num::fmath::asin(h)
        },
        1e-13,
    );
    // the mitred turn's overlap: two prisms of the spandrel over the corner cell, less what
    // the mitre takes there, each side `∫₀^r s (r − √(r² − s²)) ds`
    let r = 4.0;
    // with s = r sin t, so the root's kink at s = r goes
    let side = integral(
        |t| {
            let (sn, cs) = scx_num::fmath::sin_cos(t);
            r * sn * (r - r * cs) * r * cs
        },
        0.0,
        PI / 2.0,
    );
    close(mitre_turn(r), 2.0 * spandrel(r) * r - 2.0 * side, 1e-13);
    // a linear radius law r(x) = s (0.75 + 0.5 x / 40) along 40: ∫ r² = 40 s² · 49/48
    let s = 4.0;
    let r = |x: f64| s * (0.75 + 0.5 * x / 40.0);
    close(
        integral(|x| r(x) * r(x), 0.0, 40.0),
        40.0 * s * s * 49.0 / 48.0,
        1e-13,
    );
}

#[test]
fn every_base_builds_both_ways_to_its_closed_form() {
    for b in Base::ALL {
        let direct = base(b, Build::Direct).unwrap_or_else(|e| panic!("{e}"));
        sound(&direct).unwrap_or_else(|e| panic!("{b:?}: {e}"));
        if b.joins() {
            // the same point set, and the Boolean merges its coplanar operand faces itself
            let joined = base(b, Build::Joined).unwrap_or_else(|e| panic!("{e}"));
            sound(&joined).unwrap_or_else(|e| panic!("{b:?} joined: {e}"));
            assert_eq!(joined.faces().len(), direct.faces().len(), "{b:?}");
        }
    }
}

#[test]
fn heal_merges_the_pieces_of_a_split_face_back_into_one() {
    // plan 2.2's open point (a): a plane face split along a line
    let bx = base(Base::Box, Build::Direct).unwrap();
    let top = split_by_plane(&bx, TOP, [0.0, 8.0, 0.0], [0.0, 1.0, 0.0]).unwrap();
    assert_eq!(top.faces().len(), 7);
    assert_eq!(healed(&top).unwrap().faces().len(), 6);
    // two strips and a slanted cut across them, one face at a time
    let plane = |y: f64, n: [f64; 3]| Alter::Plane {
        face_at: TOP,
        origin: [0.0, y, 0.0],
        normal: n,
    };
    let cut = apply(
        &bx,
        &[
            plane(1.0, [0.0, 1.0, 0.0]),
            plane(2.5, [0.0, 1.0, 0.0]),
            plane(2.0, [-0.1, 1.0, 0.0]),
        ],
    )
    .unwrap();
    assert_eq!(cut.faces().len(), 9);
    assert_eq!(healed(&cut).unwrap().faces().len(), 6);
    // a cylinder's wall split square to its axis: two pieces of one cylinder
    let cyl = base(Base::CylRim, Build::Direct).unwrap();
    let ring = split_by_plane(&cyl, WALL, [0.0, 0.0, 12.0], [0.0, 0.0, 1.0]).unwrap();
    assert_eq!(ring.faces().len(), 4);
    assert_eq!(healed(&ring).unwrap().faces().len(), 3);
}

const WALL: [f64; 3] = [0.0, 15.0, 6.0];

#[test]
fn split_faces_takes_square_slanted_and_axial_plane_cuts_on_a_cylinder() {
    // plan 3.1's open point (b): every plane cut of the wall below splits it, keeps the
    // volume and heals back to the three faces
    let cyl = base(Base::CylRim, Build::Direct).unwrap();
    let cuts: [(&str, [f64; 3], [f64; 3], usize); 6] = [
        ("square, a circle", [0.0, 0.0, 12.0], [0.0, 0.0, 1.0], 4),
        (
            "slanted 0.05, an ellipse",
            [0.0, 0.0, 17.0],
            [-0.05, 0.0, 1.0],
            4,
        ),
        (
            "slanted 0.3, an ellipse",
            [0.0, 0.0, 10.0],
            [0.3, 0.0, 1.0],
            4,
        ),
        (
            "slanted out through the rim",
            [0.0, 0.0, 18.0],
            [0.3, 0.0, 1.0],
            5,
        ),
        (
            "through the axis, two lines",
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            5,
        ),
        (
            "along the wall off the axis",
            [5.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            5,
        ),
    ];
    for (name, o, n, faces) in cuts {
        let b = split_by_plane(&cyl, WALL, o, n).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(b.faces().len(), faces, "{name}");
        assert_eq!(healed(&b).unwrap().faces().len(), 3, "{name}");
        close(vol(&b).unwrap(), 4500.0 * PI, 1e-13);
        sound(&b).unwrap_or_else(|e| panic!("{name}: {e}"));
    }
    // two plane cuts that cross on the wall, in one call: a plane's crossings with another
    // section are closed forms on any face (`split_faces`' docs), so it splits. An
    // `Alter::Plane` splits only the one face it names: the slant after the square cut parts
    // the lower piece alone
    let square = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 12.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let slant = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 12.0),
            Vec3::new(0.3, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let both = with_cx(|cx| {
        split_faces(
            &cyl,
            &[try_face_at(&cyl, WALL).unwrap()],
            &[Tool::Surface(&square), Tool::Surface(&slant)],
            cx,
        )
    })
    .unwrap()
    .body;
    assert_eq!(both.faces().len(), 7);
    close(vol(&both).unwrap(), 4500.0 * PI, 1e-13);
    sound(&both).unwrap();
    assert_eq!(healed(&both).unwrap().faces().len(), 3);
    let one_by_one = apply(
        &cyl,
        &[
            Alter::Plane {
                face_at: WALL,
                origin: [0.0, 0.0, 12.0],
                normal: [0.0, 0.0, 1.0],
            },
            Alter::Plane {
                face_at: [0.0, 15.0, 3.0],
                origin: [0.0, 0.0, 12.0],
                normal: [0.3, 0.0, 1.0],
            },
        ],
    );
    assert_eq!(one_by_one.unwrap().faces().len(), 6);
    // the flat cylinder's wall, slanted (the axes grid's split, plan 3.4)
    let flat = base(Base::FlatCyl, Build::Direct).unwrap();
    let b = split_by_plane(
        &flat,
        [-15.0, 0.0, 20.0],
        [0.0, 0.0, 20.0],
        [0.02, 0.0, 1.0],
    )
    .unwrap();
    assert_eq!(b.faces().len(), flat.faces().len() + 1);
    close(vol(&b).unwrap(), Base::FlatCyl.volume(), 1e-13);
    sound(&b).unwrap();
}

#[test]
fn edge_cuts_and_seam_turns_keep_the_solid() {
    let bx = base(Base::Box, Build::Direct).unwrap();
    let cut = cut_edge(&bx, [20.0, 0.0, 20.0], [15.0, 0.0, 20.0]).unwrap();
    assert_eq!(cut.edges().len(), 13);
    close(vol(&cut).unwrap(), 24000.0, 1e-13);
    sound(&cut).unwrap();
    let cyl = base(Base::CylRim, Build::Direct).unwrap();
    let rim = cut_edge(&cyl, [0.0, 15.0, 20.0], [-15.0, 0.0, 20.0]).unwrap();
    assert_eq!(rim.edges().len(), cyl.edges().len() + 1);
    close(vol(&rim).unwrap(), 4500.0 * PI, 1e-13);
    sound(&rim).unwrap();
    let turned = turn(&cyl, [0.0, 15.0, 6.0], 0.3125).unwrap();
    close(vol(&turned).unwrap(), 4500.0 * PI, 1e-13);
    sound(&turned).unwrap();
}

#[test]
fn picks_name_one_entity_and_the_run_goes_over_split_pieces_only() {
    let bx = base(Base::Box, Build::Direct).unwrap();
    // a pick anywhere along an edge, not only at its middle
    assert!(try_edge_at(&bx, [3.0, 0.0, 20.0]).is_ok());
    // at a vertex: three edges
    assert!(try_edge_at(&bx, [0.0, 0.0, 20.0]).is_err());
    assert!(try_face_at(&bx, [20.0, 15.0, 20.0]).is_ok());
    assert!(try_face_at(&bx, [20.0, 0.0, 20.0]).is_err());
    // a box's edge runs on into nothing
    assert_eq!(chain(&bx, edge_at(&bx, [20.0, 0.0, 20.0])).len(), 1);
    // the two pieces of a cut edge are one run, from either piece
    let cut = cut_edge(&bx, [20.0, 0.0, 20.0], [15.0, 0.0, 20.0]).unwrap();
    let run = chain(&cut, edge_at(&cut, [7.0, 0.0, 20.0]));
    assert_eq!(run.len(), 2);
    assert_eq!(
        chain(&cut, edge_at(&cut, [30.0, 0.0, 20.0])).len(),
        2,
        "{run:?}"
    );
    // a face split meeting the edge cuts it too: one run past the split line's vertex
    let split = split_by_plane(&bx, [20.0, 15.0, 20.0], [15.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
    assert_eq!(chain(&split, edge_at(&split, [7.0, 0.0, 20.0])).len(), 2);
    // a closed rim is its own run
    let cyl = base(Base::CylRim, Build::Direct).unwrap();
    assert_eq!(chain(&cyl, edge_at(&cyl, [0.0, 15.0, 20.0])).len(), 1);
    // one ask over both pieces
    let a = asks(&cut, &[[7.0, 0.0, 20.0]], Kind::Round, 4.0).unwrap();
    assert_eq!(a.len(), 1);
    assert_eq!(a[0].edges.len(), 2);
}

fn box_round() -> f64 {
    24000.0 - straight_round(4.0, 40.0)
}

fn box_round_wrong() -> f64 {
    box_round() + 1.0
}

fn box_chamfer() -> f64 {
    24000.0 - straight_chamfer(4.0, 4.0, 40.0)
}

const FRONT: [[f64; 3]; 1] = [[20.0, 0.0, 20.0]];

const CASES: &[Case] = &[
    Case::new(
        "box-none-round",
        Base::Box,
        &[],
        &FRONT,
        Kind::Round,
        4.0,
        Expect::Volume {
            mm3: box_round,
            faces: 7,
        },
    ),
    Case::new(
        "box-none-chamfer",
        Base::Box,
        &[],
        &FRONT,
        Kind::Chamfer,
        4.0,
        Expect::Volume {
            mm3: box_chamfer,
            faces: 7,
        },
    ),
    // a split outside the band, judged by its truth and against the unsplit run
    Case::new(
        "box-out-round",
        Base::Box,
        &[Alter::Plane {
            face_at: TOP,
            origin: [0.0, 8.0, 0.0],
            normal: [0.0, 1.0, 0.0],
        }],
        &FRONT,
        Kind::Round,
        4.0,
        Expect::Volume {
            mm3: box_round,
            faces: 7,
        },
    ),
    // the same as a reference row
    Case::new(
        "box-out-chamfer",
        Base::Box,
        &[Alter::Plane {
            face_at: TOP,
            origin: [0.0, 8.0, 0.0],
            normal: [0.0, 1.0, 0.0],
        }],
        &FRONT,
        Kind::Chamfer,
        4.0,
        Expect::Same {
            of: "box-none-chamfer",
        },
    ),
    // a deliberately wrong truth: the judge must see the right body as wrong
    Case::new(
        "box-none-round-wrong-truth",
        Base::Box,
        &[],
        &FRONT,
        Kind::Round,
        4.0,
        Expect::Volume {
            mm3: box_round_wrong,
            faces: 7,
        },
    )
    .quick(),
    // a deliberately wrong face count
    Case::new(
        "box-none-round-wrong-faces",
        Base::Box,
        &[],
        &FRONT,
        Kind::Round,
        4.0,
        Expect::Volume {
            mm3: box_round,
            faces: 8,
        },
    )
    .quick(),
    // a deliberately different body against its reference: the judge must see it differ
    Case::new(
        "box-none-round-4.5",
        Base::Box,
        &[],
        &FRONT,
        Kind::Round,
        4.5,
        Expect::Same {
            of: "box-none-round",
        },
    )
    .quick(),
    // the other kinds, through scx: two distances (4 along the top, 2.5 down the front),
    // a G2 round inside the square prism's bounds, a linear law
    Case::new(
        "box-none-chamfer2",
        Base::Box,
        &[],
        &FRONT,
        Kind::Chamfer2 {
            second: 0.625,
            along: [0.0, 1.0, 0.0],
        },
        4.0,
        Expect::Volume {
            mm3: box_chamfer2,
            faces: 7,
        },
    ),
    Case::new(
        "box-none-g2",
        Base::Box,
        &[],
        &FRONT,
        Kind::G2,
        4.0,
        Expect::Bounds {
            lo: box_less_prism,
            hi: box_volume,
        },
    ),
    Case::new(
        "box-none-law",
        Base::Box,
        &[],
        &FRONT,
        Kind::Law {
            from: 0.75,
            to: 1.25,
        },
        4.0,
        Expect::Volume {
            mm3: box_law,
            faces: 7,
        },
    ),
];

fn box_chamfer2() -> f64 {
    24000.0 - straight_chamfer(4.0, 2.5, 40.0)
}

fn box_volume() -> f64 {
    24000.0
}

fn box_less_prism() -> f64 {
    24000.0 - 16.0 * 40.0
}

/// A linear law between square planes: each section is the spandrel of its local radius,
/// `r(x) = 4 (0.75 + 0.5 x / 40)`, so `(1 − π/4) ∫ r²`.
fn box_law() -> f64 {
    let r = |x: f64| 4.0 * (0.75 + 0.5 * x / 40.0);
    24000.0 - (1.0 - PI / 4.0) * integral(|x| r(x) * r(x), 0.0, 40.0)
}

/// The deliberate misses of [`CASES`].
const KNOWN: &[Known] = &[
    Known {
        case: "box-none-round-wrong-truth",
        cause: "wrong: the truth is off by one on purpose, volume off by -4.2e-5",
        row: "selftest/box-none-round",
    },
    Known {
        case: "box-none-round-wrong-faces",
        cause: "wrong: the face count is off by one on purpose, volume off by 0",
        row: "selftest/box-none-round",
    },
    Known {
        case: "box-none-round-4.5",
        cause: "differs from unsplit: a larger round on purpose",
        row: "selftest/box-none-round",
    },
];

#[test]
fn the_judges_pass_a_right_body_and_see_a_wrong_truth() {
    let mut tally = Tally::new(KNOWN);
    table(CASES, |_| true, &mut tally);
    let report = tally.report("selftest, box");
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert_eq!(tally.by_class.get(&Class::Right), Some(&7), "{report}");
    assert_eq!(tally.by_class.get(&Class::Wrong), Some(&2), "{report}");
    assert_eq!(tally.by_class.get(&Class::Differs), Some(&1), "{report}");
    assert_eq!(tally.sweep.known.len(), 3, "{report}");
    for inv in [
        Invariant::Contract,
        Invariant::Truth,
        Invariant::SplitSame,
        Invariant::Determinism,
        Invariant::Order,
    ] {
        let (held, checked) = tally.invariants[&inv];
        assert!(checked > 0, "{inv:?} never ran: {report}");
        match inv {
            // the two deliberate misses, and the deliberately different body
            Invariant::Truth => assert_eq!(held + 2, checked, "{report}"),
            Invariant::SplitSame => assert_eq!(held + 1, checked, "{report}"),
            _ => assert_eq!(held, checked, "{inv:?}: {report}"),
        }
    }
}

#[test]
fn a_blend_that_makes_nothing_is_wrong_even_inside_its_bounds() {
    let body = base(Base::Box, Build::Direct).unwrap();
    let built = |made: usize| Outcome::Built {
        body: body.clone(),
        volume: 24000.0,
        faces: 6,
        healed_faces: Some(6),
        made,
        fills: 0,
        work: 0,
        sound: Ok(()),
    };
    let bounds = Expect::Bounds {
        lo: box_less_prism,
        hi: box_volume,
    };
    let v = against_truth(&built(0), &bounds);
    assert_eq!(v.class, Class::Wrong, "{}", v.why);
    // its text would make a well-formed `wrong:` entry
    assert!(v.why.contains("volume off by"), "{}", v.why);
    assert_eq!(against_truth(&built(1), &bounds).class, Class::Right);
}

fn wall() -> Result<scx_brep::Brep, String> {
    block_at([0.0; 3], [30.0, 2.0, 10.0])
}

fn one() -> f64 {
    1.0
}

fn just_under_one() -> f64 {
    1.0 - 1e-3
}

fn default_opts() -> BlendOptions {
    BlendOptions::default()
}

/// scx's own wall case (`too_large.rs`): two chamfers 1.5 on a wall 2 thick meet at 1.
const SIZED: &[CaseN] = &[CaseN {
    id: "wall-two-bands-chamfer",
    body: wall,
    alters: &[],
    asks: &[(&[[15.0, 0.0, 10.0], [15.0, 2.0, 10.0]], Kind::Chamfer, 1.5)],
    opts: default_opts,
    expect: Expect::Refused {
        at_least: just_under_one,
        at_most: one,
    },
    full: false,
}];

#[test]
fn a_sized_refusal_is_put_through_the_named_size_check() {
    let mut tally = Tally::new(&[]);
    table_n(SIZED, |_| true, &mut tally);
    let report = tally.report("selftest, sized");
    println!("{report}");
    assert!(tally.clean(), "{report}");
    assert_eq!(
        tally.by_class.get(&Class::RefusedRight),
        Some(&1),
        "{report}"
    );
    assert_eq!(tally.invariants[&Invariant::NamedSize], (1, 1), "{report}");
    // the check sees a size that is not the fit: the same wall, a refusal claimed at 0.5
    let b = wall().unwrap();
    let a = asks(
        &b,
        &[[15.0, 0.0, 10.0], [15.0, 2.0, 10.0]],
        Kind::Chamfer,
        1.5,
    )
    .unwrap();
    let Outcome::Refused {
        kind,
        name,
        row,
        edge,
        text,
        error,
        ..
    } = run(&b, &a, &BlendOptions::default())
    else {
        panic!("the wall's chamfers build");
    };
    let claimed = Outcome::Refused {
        kind,
        name,
        row,
        fits: Some(0.5),
        edge,
        text,
        error,
    };
    assert!(named_size(&b, &a, &BlendOptions::default(), &claimed).is_err());
    // I3 sees refusals that name another size or another error, and a body against a
    // refusal
    let real = run(&b, &a, &BlendOptions::default());
    assert!(same(&real, &real).is_ok());
    assert!(same(&real, &claimed).is_err());
    let Outcome::Refused {
        kind,
        row,
        fits,
        edge,
        text,
        error,
        ..
    } = real.clone()
    else {
        panic!("refused above");
    };
    let renamed = Outcome::Refused {
        kind,
        name: "blend_other",
        row,
        fits,
        edge,
        text,
        error,
    };
    assert!(same(&real, &renamed).is_err());
    let built = run(
        &b,
        &asks(&b, &[[15.0, 0.0, 10.0]], Kind::Chamfer, 0.5).unwrap(),
        &BlendOptions::default(),
    );
    assert!(built.body().is_some());
    assert!(same(&built, &real).is_err() && same(&real, &built).is_err());
}

/// A reference id that no row has, and an id two rows share.
const FAULTY: &[Case] = &[
    Case::new(
        "box-none-chamfer",
        Base::Box,
        &[],
        &FRONT,
        Kind::Chamfer,
        4.0,
        Expect::Same { of: "box-gone" },
    )
    .quick(),
    Case::new(
        "box-none-chamfer",
        Base::Box,
        &[],
        &FRONT,
        Kind::Round,
        4.0,
        Expect::Volume {
            mm3: box_round,
            faces: 7,
        },
    )
    .quick(),
];

#[test]
fn a_missing_reference_and_a_repeated_id_fail_the_tally() {
    let mut tally = Tally::new(&[]);
    table(FAULTY, |c| c.id == "box-none-chamfer", &mut tally);
    let report = tally.report("faulty");
    assert!(!tally.clean(), "{report}");
    assert_eq!(tally.faults.len(), 2, "{report}");
    assert!(
        tally
            .faults
            .iter()
            .any(|f| f.contains("no reference row box-gone")),
        "{report}"
    );
    assert!(
        tally.faults.iter().any(|f| f.contains("two rows")),
        "{report}"
    );
}

const STALE: &[Known] = &[Known {
    case: "a",
    cause: "unsupported: blend_unrolled",
    row: "selftest/a",
}];

const MOVED: &[Known] = &[Known {
    case: "b-*",
    cause: "unsupported: blend_unrolled",
    row: "selftest/b",
}];

const BAD: &[Known] = &[
    Known {
        case: "c",
        cause: "blend_unrolled",
        row: "selftest/c",
    },
    Known {
        case: "d",
        cause: "wrong: off",
        row: "selftest/d",
    },
    Known {
        case: "e",
        cause: "unsupported: x",
        row: "BL16",
    },
];

#[test]
fn the_tally_fails_on_a_stale_or_class_changed_known_entry() {
    let mut t = Tally::new(STALE);
    t.judge("a", Verdict::new(Class::Right, "built"));
    assert!(!t.clean(), "{}", t.report("stale"));
    assert_eq!(t.sweep.stale, ["a"]);

    let mut t = Tally::new(MOVED);
    t.judge("b-1", Verdict::new(Class::Unsupported, "blend_unrolled"));
    assert!(t.clean(), "{}", t.report("known"));
    t.judge("b-2", Verdict::new(Class::Wrong, "volume off by 1e-3"));
    assert!(!t.clean(), "{}", t.report("moved"));
    assert_eq!(t.sweep.broken.len(), 1);
    t.judge("b-3", Verdict::new(Class::NotJudged, "base"));
    assert_eq!(t.sweep.not_judged.len(), 1);

    let t = Tally::new(BAD);
    assert_eq!(t.faults.len(), 3, "{}", t.report("bad"));
    assert!(!t.clean());
    assert!(BAD.iter().all(|k| malformed(k).is_some()));
    assert!(malformed(&KNOWN[0]).is_none());
    assert_eq!(Tally::new(KNOWN).unused().len(), KNOWN.len());
}
