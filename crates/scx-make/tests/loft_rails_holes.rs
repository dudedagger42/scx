// Written for solidcorex. Apache-2.0.
//! A loft along a guide rail whose sections have holes (SolidCraft refuses it today with
//! "not supported yet: guide rails on a loft whose sections have holes"; the same loft without
//! the rail makes a body). Synthetic, from a SolidCraft report; no kernel output in any
//! expectation.
//!
//! The case: squares of half-sides 5 and 10, ten apart on z, each with a round hole about the
//! axis (radii 1 and 2), on the straight rail through the squares' first corners. Every station
//! of the rail loft is the frustum's row (see `loft_rails.rs`), and the holes carried through
//! make the cone between their circles, so the solid is
//!
//! ```text
//! V = h (A1 + A2 + sqrt(A1 A2)) / 3  -  pi h (r1^2 + r1 r2 + r2^2) / 3
//!   = 10 (100 + 400 + 200) / 3  -  10 pi (1 + 2 + 4) / 3
//! ```
//!
//! a closed solid with both caps carrying two loops (the square and its hole) and the hole's wall
//! a surface of its own. `loft_rails` takes one loop per section (`Section` has no holes), so the
//! case waits for an entry point that does: the test is ignored the way the suite marks a limit,
//! and the helper below is the one place to point at it.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::Brep;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::check::{Tolerance, violations};

/// A holed section: the half-side of its square, the radius of its hole, the height of its plane.
#[allow(dead_code)] // read by the entry point this case waits for
struct Holed {
    half_side: f64,
    hole_radius: f64,
    z: f64,
}

/// The loft of `sections` along the straight rail from `rail[0]` to `rail[1]`, holes carried
/// through. There is no such entry in scx-make yet, so it refuses.
///
/// When one exists (`loft_rails` over sections of several loops, the rails driving the outer loop
/// and the holes lofted and matched between the sections), call it here and un-ignore the test.
fn railed_with_holes(sections: &[Holed], rail: [[f64; 3]; 2]) -> Result<Brep, String> {
    let _ = (sections.len(), rail);
    Err("scx-make has no rail loft of sections with holes: `Section` carries one loop".into())
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[test]
#[ignore = "limit: loft_rails takes one loop per section (Section has no holes); a holed section on rails has no entry point yet (SolidCraft refuses it: guide rails on a loft whose sections have holes)"]
fn one_straight_rail_on_holed_square_sections_gives_the_frustum_with_its_passage() {
    let sections = [
        Holed {
            half_side: 5.0,
            hole_radius: 1.0,
            z: 0.0,
        },
        Holed {
            half_side: 10.0,
            hole_radius: 2.0,
            z: 10.0,
        },
    ];
    let b = railed_with_holes(&sections, [[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]])
        .unwrap_or_else(|e| panic!("the holed rail loft is refused: {e}"));
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let want = 10.0 * (100.0 + 400.0 + 200.0) / 3.0 - 10.0 * PI * (1.0 + 2.0 + 4.0) / 3.0;
    let v = volume(&b);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
    // both caps carry the square and its hole
    let capped = b.faces().filter(|f| f.loops().count() == 2).count();
    assert_eq!(capped, 2, "the caps with a hole loop");
}
