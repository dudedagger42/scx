// Written for solidcorex. Apache-2.0.
//! The radial order round a line edge where a block meets a cylinder tangent to it (#18639):
//! the block's face lies `d` off the cylinder's wall, within the contact tolerance, so the
//! union's line edge carries four fins, two of them (the block's face and the cylinder's)
//! leaving it in one direction. The check reads that tie past the tangent faces' contact
//! band, as the pin's `tangent_sections` does, and finds the order kept: no finding and no
//! undecided order, where the tie was left `Why::Tangent` before (bodyq port slice 14).

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Finding, Scope, Undecided, check};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

#[test]
fn a_block_tangent_to_a_cylinder_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Exactly tangent, inside by the issue's 5e-6 and by 1e-8, and outside by 5e-6.
    for d in [0.0, 5e-6, 1e-8, -5e-6] {
        let at = Frame::new(
            Point3::new(1.0 - d, -0.5, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let drum = cylinder(&Frame::WORLD, mm(1.0), mm(1.0), &doc)
            .unwrap()
            .body;
        let brick = block(&at, [1.0, 1.0, 1.0].map(mm), &doc).unwrap().body;
        let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        let fins: Vec<usize> = u
            .edges()
            .map(|e| e.fins().len())
            .filter(|&n| n > 2)
            .collect();
        assert_eq!(fins, [4], "d {d}: one four-fin edge");
        let f = check(&u, &mut cx, Scope::Import).unwrap();
        assert!(
            !f.list
                .iter()
                .any(|x| matches!(x, Finding::RadialOrder { .. })),
            "d {d}: {:?}",
            f.list
        );
        assert!(
            !f.undecided
                .iter()
                .any(|x| matches!(x, Undecided::RadialOrder { .. })),
            "d {d}: {:?}",
            f.undecided
        );
    }
}
