// Written for solidcorex. Apache-2.0.
//! The winged plate's wings (the pin's #22151): the cusps of either roll over alike (row PF901).

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::t_blend_replay::edge_distance;

const PLATE: &str = "22151-fillet-wing-cusps-tangent-chain-r2";

/// What the round takes from one wing: the plate's volume less [`super::TRUTHS`]'s.
const REMOVED: f64 = 122_036.244_645_549 - 121_980.822_988;

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether `e` lies in the plate's top plane.
fn on_top(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|g| {
        g.ends().iter().all(|v| {
            body.vertex(*v)
                .is_some_and(|v| (v.point().z - 20.0).abs() < 1e-6)
        })
    })
}

/// The pin's `a_wing_through_its_cusps_rolls_over_alike_on_either_side`: a wing's four top
/// edges at r 2, the arc at the boss's foot concave and the outer arc and the two lines convex.
/// The lines run tangentially into the foot's arc, so the wing's top narrows to a cusp at
/// either end of it. The right wing is the corpus's own row; the left has the cone's seam
/// elsewhere, and loses the same volume.
#[test]
fn a_wing_through_its_cusps_rolls_over_alike_on_either_side() {
    let calls = super::calls_of(|name| name == PLATE);
    let body = super::open(&calls.first().unwrap().record).unwrap().body;
    let before = volume(&body);
    // each line and arc, both halves of one whose surface's seam ends at the point
    let edges: Vec<_> = [
        [24.301_584_610_165_037, 0.0],
        [26.789_241_024_481_07, -18.818_968_619_381_54],
        [59.301_584_610_165_02, 0.0],
        [26.789_241_024_481_12, 18.818_968_619_381_565],
    ]
    .iter()
    .flat_map(|&[x, y]| {
        let at = Point3::new(-x, y, 20.0);
        let on: Vec<_> = body
            .edges()
            .map(|e| e.id())
            .filter(|&e| on_top(&body, e) && edge_distance(&body, e, at) < 1e-6)
            .collect();
        assert!(!on.is_empty(), "{at:?}");
        on
    })
    .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(super::mm(2.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let wing = blend(&body, &[ask], &mut cx).unwrap().done.body;
    scx_check::contract(&wing, &mut cx, scx_check::Contacts::Refused).unwrap();
    super::forward::check(&wing, Some(2.0), super::ZONE_DEFAULT).unwrap();
    let removed = before - volume(&wing);
    assert!((removed - REMOVED).abs() <= 2e-6, "{removed}");
}
