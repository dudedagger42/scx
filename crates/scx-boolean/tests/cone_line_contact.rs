// Written for solidcorex. Apache-2.0.
//! A cone lying on a block's top face along a generator, its apex inside the face: the two
//! solids touch in a line, so they share no volume, the union is both and a difference is its
//! first operand. The cone's axis is written in decimals, so the top plane is tangent only to
//! rounding: where it came out a hair less steep than the generator its section was a needle
//! of an ellipse, and the Boolean failed (`loose_section`).
//!
//! The block is `[0, x] x [0, y] x [0, z]` (`x y z`), the cone has base radius `r` and height
//! `h` (`pi r^2 h / 3`). The base's centre is `h z_c` up the axis from the apex, `z_c` the
//! axis's third component, and the generator below it lies in the top plane: `r = h tan a`
//! with `sin a = -z_c`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone};

/// A block's sizes and a cone on its top: the base's centre, the axis toward the apex, the
/// base's radius and the height.
struct Pair {
    size: [f64; 3],
    base: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    height: f64,
}

const PAIRS: [Pair; 2] = [
    Pair {
        size: [
            12.030_812_349_005_995,
            10.864_163_024_088_263,
            7.529_949_076_684_332,
        ],
        base: [
            3.991_116_769_344_16,
            3.717_642_190_340_307,
            9.249_622_365_563_212,
        ],
        axis: [0.920_410_503_839_586_1, 0.0, -0.390_953_327_677_050_43],
        radius: 1.868_376_427_371_361_7,
        height: 4.398_666_457_443_3,
    },
    Pair {
        size: [
            11.546_809_997_460_86,
            13.553_516_350_393_162,
            6.266_833_472_008_175,
        ],
        base: [
            3.201_716_692_944_855_5,
            7.203_332_373_644_122,
            8.081_084_561_774_784,
        ],
        axis: [0.943_051_217_279_828_9, 0.0, -0.332_647_563_627_081_26],
        radius: 1.923_809_710_992_897_8,
        height: 5.453_973_779_289_413,
    },
];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

impl Pair {
    /// The block, the cone and their volumes.
    fn bodies(&self) -> ([Brep; 2], [f64; 2]) {
        let doc = Document::default();
        let a = block(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            self.size.map(mm),
            &doc,
        )
        .unwrap()
        .body;
        let b = cone(
            &frame(self.base, self.axis, [0.0, 1.0, 0.0]),
            [mm(self.radius), mm(0.0)],
            mm(self.height),
            &doc,
        )
        .unwrap()
        .body;
        let [x, y, z] = self.size;
        (
            [a, b],
            [
                x * y * z,
                PI * self.radius * self.radius * self.height / 3.0,
            ],
        )
    }
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// `op`'s result volume (none of an empty result), the result held to the contract.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> f64 {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    if body.faces().next().is_none() {
        return 0.0;
    }
    scx_check::contract(&body, &mut cx, Contacts::Radial)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_cone_on_a_block_along_a_generator_shares_no_volume() {
    let turn = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let maps = [
        None,
        Some(Affine::translation(Vec3::new(40.0, -30.0, 20.0)) * turn.unwrap()),
    ];
    for (i, pair) in PAIRS.iter().enumerate() {
        let (bodies, [va, vb]) = pair.bodies();
        for map in &maps {
            let [a, b] = bodies
                .each_ref()
                .map(|s| map.as_ref().map_or_else(|| s.clone(), |m| moved(s, m)));
            for (what, got, want) in [
                ("a + b", run(&a, &b, BooleanOp::Union), va + vb),
                ("b + a", run(&b, &a, BooleanOp::Union), va + vb),
                ("a & b", run(&a, &b, BooleanOp::Intersect), 0.0),
                ("b & a", run(&b, &a, BooleanOp::Intersect), 0.0),
                ("a - b", run(&a, &b, BooleanOp::Subtract), va),
                ("b - a", run(&b, &a, BooleanOp::Subtract), vb),
            ] {
                assert!(
                    (got - want).abs() <= 1e-9 * va,
                    "pair {i}, moved {}, {what}: {got} against {want}",
                    map.is_some()
                );
            }
        }
    }
}
