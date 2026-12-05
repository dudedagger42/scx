// Written for solidcorex. Apache-2.0.
//! Operands with a cavity, whose result's lumps can be bounded by a cavity's faces and none of
//! the operand's outside (PF940; research 88 "PF940 as built").
//!
//! The boxes' corners are whole numbers, so a result's volume is the number of unit cells in it;
//! the round cavity's is a closed form.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::panic,
    clippy::unwrap_used
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

/// A box from its least corner, by its sides.
#[derive(Clone, Copy)]
struct Cells {
    at: [i32; 3],
    size: [i32; 3],
}

impl Cells {
    fn holds(self, p: [i32; 3]) -> bool {
        let axes = self.at.iter().zip(self.size).zip(p);
        axes.into_iter().all(|((&a, s), p)| a <= p && p < a + s)
    }
}

/// A box less a cavity.
#[derive(Clone, Copy)]
struct Operand {
    outer: Cells,
    cavity: Option<Cells>,
}

impl Operand {
    fn holds(self, p: [i32; 3]) -> bool {
        self.outer.holds(p) && !self.cavity.is_some_and(|c| c.holds(p))
    }

    fn body(self, turn: &Turn) -> Brep {
        let outer = turn.block(self.outer);
        match self.cavity {
            Some(c) => go(&outer, &turn.block(c), BooleanOp::Subtract),
            None => outer,
        }
    }
}

/// A frame's origin and its z and x axes.
struct Turn(Vec3, Vec3, Vec3);

impl Turn {
    /// As the boxes are written, and turned about a skew axis and moved.
    fn all() -> [Self; 2] {
        [
            Self(
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
            Self(
                Vec3::new(31.0, -17.0, 8.0),
                Vec3::new(0.36, -0.48, 0.8),
                Vec3::new(0.8, 0.6, 0.0),
            ),
        ]
    }

    fn frame(&self, at: [f64; 3]) -> Frame {
        let Self(o, z, x) = *self;
        let [a, b, c] = at;
        let p = o + x * a + z.cross(x) * b + z * c;
        Frame::new(Point3::new(p.x, p.y, p.z), z, x).unwrap()
    }

    fn block(&self, c: Cells) -> Brep {
        let mm = |v: i32| Length::from_mm(f64::from(v));
        let doc = Document::default();
        block(&self.frame(c.at.map(f64::from)), c.size.map(mm), &doc)
            .unwrap()
            .body
    }
}

fn go(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Checks `body` against its volume and its number of lumps and shells.
fn is(body: &Brep, volume: f64, lumps: usize, what: &str) {
    let doc = Document::default();
    scx_check::contract(body, &mut PlainCx::new().cx(&doc), Contacts::Radial)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(body, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value;
    assert!((v - volume).abs() < 1e-10 * volume, "{what}: {v} {volume}");
    let solid = body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solid, lumps, "{what}: lumps");
}

/// All three operations both ways round, against the cells they hold. `lumps` are the union's,
/// the common part's, `a` less `b`'s and `b` less `a`'s.
fn sweep(a: Operand, b: Operand, lumps: [usize; 4], what: &str) {
    for (n, turn) in Turn::all().iter().enumerate() {
        let (x, y) = (a.body(turn), b.body(turn));
        let count = |keep: &dyn Fn(bool, bool) -> bool| {
            let span = || -5..35;
            let cells =
                span().flat_map(|i| span().flat_map(move |j| span().map(move |k| [i, j, k])));
            cells.filter(|&p| keep(a.holds(p), b.holds(p))).count() as f64
        };
        let [union, common, a_less, b_less] = lumps;
        let sum = count(&|p, q| p || q);
        let both = count(&|p, q| p && q);
        for (p, q, less, way) in [
            (&x, &y, (count(&|p, q| p && !q), a_less), "a, b"),
            (&y, &x, (count(&|p, q| q && !p), b_less), "b, a"),
        ] {
            let what = format!("{what}, {way}, turn {n}");
            is(
                &go(p, q, BooleanOp::Union),
                sum,
                union,
                &format!("{what}: union"),
            );
            is(
                &go(p, q, BooleanOp::Intersect),
                both,
                common,
                &format!("{what}: common"),
            );
            is(
                &go(p, q, BooleanOp::Subtract),
                less.0,
                less.1,
                &format!("{what}: difference"),
            );
        }
    }
}

const HOLLOW: Operand = Operand {
    outer: Cells {
        at: [0; 3],
        size: [20; 3],
    },
    cavity: Some(Cells {
        at: [5; 3],
        size: [10; 3],
    }),
};

#[test]
fn a_piece_beside_a_cavity_keeps_none_of_the_outside() {
    // The tool stands over a corner of the cavity and inside the outside: the common part is
    // its corner round the cavity's, and the tool less the block is the part in the cavity.
    let tool = Operand {
        outer: Cells {
            at: [4; 3],
            size: [8; 3],
        },
        cavity: None,
    };
    sweep(HOLLOW, tool, [1; 4], "over a corner");
}

#[test]
fn pieces_on_both_sides_of_a_cavity_are_lumps_of_their_own() {
    // A bar across the cavity, its ends in the two walls: two lumps in common, each with one
    // face of the cavity.
    let tool = Operand {
        outer: Cells {
            at: [3, 7, 8],
            size: [14, 3, 4],
        },
        cavity: None,
    };
    sweep(HOLLOW, tool, [1, 2, 1, 1], "across the cavity");
}

#[test]
fn two_hollow_blocks_open_each_others_cavities() {
    let b = Operand {
        outer: Cells {
            at: [7, 3, 2],
            size: [20; 3],
        },
        cavity: Some(Cells {
            at: [12, 8, 7],
            size: [10; 3],
        }),
    };
    sweep(HOLLOW, b, [1, 1, 2, 2], "both hollow");
}

#[test]
fn a_piece_beside_a_round_cavity() {
    // A ball of radius 5 out of a block's middle, and a cube with one corner at its centre: an
    // eighth of the ball is cut from the cube's corner.
    let eighth = PI * 125.0 / 6.0; // 4/3 pi r^3 / 8
    let mm = Length::from_mm;
    for (n, turn) in Turn::all().iter().enumerate() {
        let round = go(
            &turn.block(HOLLOW.outer),
            &sphere(&turn.frame([10.0; 3]), mm(5.0), &Document::default())
                .unwrap()
                .body,
            BooleanOp::Subtract,
        );
        let cube = turn.block(Cells {
            at: [10; 3],
            size: [8; 3],
        });
        let whole = 8000.0 - 8.0 * eighth;
        let what = |s: &str| format!("{s}, turn {n}");
        for (p, q) in [(&round, &cube), (&cube, &round)] {
            is(
                &go(p, q, BooleanOp::Union),
                whole + eighth,
                1,
                &what("union"),
            );
            is(
                &go(p, q, BooleanOp::Intersect),
                512.0 - eighth,
                1,
                &what("common"),
            );
        }
        is(
            &go(&round, &cube, BooleanOp::Subtract),
            whole - 512.0 + eighth,
            1,
            &what("block less"),
        );
        is(
            &go(&cube, &round, BooleanOp::Subtract),
            eighth,
            1,
            &what("cube less"),
        );
    }
}
