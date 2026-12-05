// Written for solidcorex. Apache-2.0.
//! Row `PF899`, the pin's #12342 (`12342-round-wall-and-ledge-edges-r5-refused`): a wall 4 wide
//! stands on a base 3 wider, and the wall's upright edge and the ledge's are both rounded, the
//! wall's round wider than the wall and the ledge's wide enough to pass under it. Row `PF978`: the
//! wall's round of 1 and the ledge's both run out on the ledge's top. Row `PF984`: the ledge's
//! round is capped on the ledge's top wherever it runs out there, as the pin caps it. The volumes
//! are in closed form, from the sections.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, InsertError, RollWhy, Size, blend};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, mirrored, moved, turned};

/// The width of the wall, and of the corpus case's base.
const WALL: f64 = 4.0;
const BASE: f64 = 7.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The base, x from 23 - `base` to 23 and z from -50 to -40, and the wall on it, x from
/// 20 - `wall` to 20 and z up to 2, its top moved by `lean` towards -x. Both run along y from -20 to 20.
fn part(wall: f64, base: f64, lean: f64) -> Brep {
    let (x, inner) = (23.0 - base, 20.0 - wall);
    let mut p = vec![
        (x, -50.0),
        (23.0, -50.0),
        (23.0, -40.0),
        (20.0, -40.0),
        (20.0 - lean, 2.0),
        (inner - lean, 2.0),
    ];
    if x < inner {
        p.extend([(inner, -40.0), (x, -40.0)]);
    }
    p.push(p[0]);
    let p: Vec<Point2> = p.into_iter().map(|(x, z)| Point2::new(x, z)).collect();
    let doc = Document::default();
    let segs = p.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 20.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
    made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body
}

/// The middle of the wall's edge and of the ledge's.
fn middles(lean: f64) -> [Point3; 2] {
    [
        Point3::new(20.0 - 0.5 * lean, 20.0, -19.0),
        Point3::new(23.0, 20.0, -45.0),
    ]
}

fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length() <= 1e-9,
        EdgeShape::Collapsed => false,
    });
    let one = found.next().unwrap().id();
    assert!(found.next().is_none());
    one
}

fn rounds(of: &[(EdgeId, f64)]) -> Vec<BlendAsk> {
    let ask = |&(e, r): &(EdgeId, f64)| BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    of.iter().map(ask).collect()
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn sound(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The area a round of radius `r` takes from a square corner of a face `w` wide.
fn taken(r: f64, w: f64) -> f64 {
    let under = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r));
    let w = w.min(r);
    r * w - (under(r) - under(r - w))
}

/// The part's volume with the wall's edge rounded `wall` and the ledge's `ledge`, the wall
/// `width` wide on a base `base` wide. The two regions lie on either side of z = -40, so their
/// volumes add.
fn rounded([width, base]: [f64; 2], [wall, ledge]: [f64; 2]) -> f64 {
    let whole = 40.0 * (10.0 * base + 42.0 * width);
    whole - 42.0 * taken(wall, width) - 10.0 * taken(ledge, base)
}

/// Both rounds on `width`, `base` and `lean`, asked in the order given and reversed: the
/// result, the same both ways, or the refusal.
fn both(
    [width, base, lean]: [f64; 3],
    [wall, ledge]: [f64; 2],
    map: &Map,
) -> Result<Brep, InsertError> {
    let given = part(width, base, lean);
    let [w, l] = middles(lean).map(|m| edge_at(&given, m));
    let body = moved(&given, map).unwrap();
    let mut out = Vec::new();
    for of in [[(w, wall), (l, ledge)], [(l, ledge), (w, wall)]] {
        out.push(with_cx(|cx| blend(&body, &rounds(&of), cx)).map(|b| b.done.body));
    }
    let second = out.pop().unwrap();
    let first = out.pop().unwrap();
    match (&first, &second) {
        (Ok(a), Ok(b)) => {
            assert_eq!(counts(a), counts(b));
            assert!((vol(a) - vol(b)).abs() <= 1e-11 * vol(a));
        }
        (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{a:?} {b:?}"),
        _ => panic!("{first:?} {second:?}"),
    }
    first
}

/// The ledge's round runs out under the wall, and the wall's round, wider than the wall and cut
/// on the ledge's top, takes all that would stand over it. The pin's volumes and counts.
#[test]
fn a_round_under_the_wall_is_built_where_the_walls_round_takes_the_rest() {
    let cases = [
        (5.0, 5.0, 9_242.426_134_804_866, [10, 24, 16]),
        (5.0, 3.5, 9_269.787_868_971_69, [10, 24, 16]),
        (6.0, 4.0, 9_170.681_147_174_535, [10, 24, 16]),
        // row PF984: the ledge's round of 3 under a wall's round of 5 or 6
        (5.0, 3.0, 9_276.762_428_661_274, [10, 24, 16]),
        (6.0, 3.0, 9_185.703_275_736_716, [10, 24, 16]),
    ];
    for (wall, ledge, pin, counted) in cases {
        let want = rounded([WALL, BASE], [wall, ledge]);
        assert!((want - pin).abs() <= 1e-12 * want, "{want} {pin}");
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let out = both([WALL, BASE, 0.0], [wall, ledge], &map).unwrap();
            sound(&out);
            let shown = format!("{wall} {ledge} {}", map.name);
            assert!((vol(&out) - want).abs() <= 1e-11 * want, "{shown}");
            assert_eq!(counts(&out), counted, "{shown}");
        }
    }
}

/// The ledge alone is capped on its top and leaves the wall's underside, as on main and in the
/// pin.
#[test]
fn the_ledge_alone_leaves_the_underside() {
    let given = part(WALL, BASE, 0.0);
    let l = edge_at(&given, middles(0.0)[1]);
    let out = with_cx(|cx| blend(&given, &rounds(&[(l, 5.0)]), cx))
        .unwrap()
        .done
        .body;
    sound(&out);
    assert!((vol(&out) - 9_466.349_540_849_362).abs() <= 1e-9);
    assert_eq!(counts(&out), [10, 23, 15]);
}

/// Row `PF984`: a wall 4.5 wide on a base 7.5 wide, where the ledge's section reaches past what
/// the wall's round takes (from a ledge round of about 7.21385). The ledge's round is capped on
/// the ledge's top all the same, as the pin caps it: the pin's volumes and counts, which are the
/// closed form's.
#[test]
fn a_ledge_round_capped_past_what_the_walls_round_takes() {
    let cases = [
        (7.2138, 10_223.166_877_457_206),
        (7.2139, 10_223.163_781_246_292),
        (7.3, 10_220.482_016_283_906),
    ];
    for (ledge, pin) in cases {
        let want = rounded([4.5, 7.5], [5.0, ledge]);
        assert!((want - pin).abs() <= 1e-12 * want, "{want} {pin}");
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let out = both([4.5, 7.5, 0.0], [5.0, ledge], &map).unwrap();
            sound(&out);
            let shown = format!("{ledge} {}", map.name);
            assert!((vol(&out) - want).abs() <= 1e-11 * want, "{shown}");
            assert_eq!(counts(&out), [10, 24, 16], "{shown}");
        }
    }
}

/// Row `PF984`: a leaning wall (its top moved 1 towards -x or +x), its faces not square to the
/// ledge's top, the wall's round 5 and the ledge's 5 or 6. The ledge's round is capped on the
/// ledge's top as upright: the pin's volumes and counts.
#[test]
fn a_leaning_wall() {
    let cases = [
        (1.0, 5.0, 9_442.008_843_703_665),
        (1.0, 6.0, 9_418.402_641_677_385),
        (-1.0, 5.0, 9_042.831_939_689_228),
        (-1.0, 6.0, 9_019.225_737_662_95),
    ];
    for (lean, ledge, pin) in cases {
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let out = both([WALL, BASE, lean], [5.0, ledge], &map).unwrap();
            sound(&out);
            let shown = format!("{lean} {ledge} {}", map.name);
            assert!(
                (vol(&out) - pin).abs() <= 1e-11 * pin,
                "{shown} {}",
                vol(&out)
            );
            assert_eq!(counts(&out), [10, 24, 16], "{shown}");
        }
    }
}

/// Where the base also stands out on the wall's inner side, the pin refuses the pair (a blend
/// past its faces on the boundary away from its creases); the ledge's round is capped on the
/// ledge's top as elsewhere, and the volume is the sum of the two regions'.
#[test]
fn a_base_wider_on_both_sides() {
    for (base, ledge, counted) in [(7.5, 5.0, [11, 27, 18]), (15.0, 5.0, [11, 27, 18])] {
        let want = rounded([WALL, base], [5.0, ledge]);
        let out = both([WALL, base, 0.0], [5.0, ledge], &Map::IDENTITY).unwrap();
        sound(&out);
        assert!((vol(&out) - want).abs() <= 1e-11 * want, "{base}");
        assert_eq!(counts(&out), counted, "{base}");
    }
}

/// A ledge round of 7 has its rail on the wall's inner edge, x = 16, where the plan's reading of
/// the rail as running out or as off its face goes either way. Upright it runs out and is capped: the pin's volume and counts. Turned or mirrored it is off its face and refused as
/// before (`Interacts`), though the pin builds it: row `PF899`'s open part.
#[test]
fn a_ledge_round_whose_rail_is_on_the_walls_edge() {
    let (want, pin) = (rounded([WALL, BASE], [5.0, 7.0]), 9_190.921_694_020_253);
    assert!((want - pin).abs() <= 1e-12 * want);
    for map in [Map::IDENTITY, turned(), mirrored()] {
        match both([WALL, BASE, 0.0], [5.0, 7.0], &map) {
            Ok(out) => {
                sound(&out);
                assert!((vol(&out) - want).abs() <= 1e-11 * want, "{}", map.name);
                assert_eq!(counts(&out), [9, 21, 14]);
            }
            Err(e) => {
                assert!(map.name != Map::IDENTITY.name, "{e:?}");
                let near = matches!(
                    &e,
                    InsertError::Unrolled {
                        why: RollWhy::Interacts { .. },
                        ..
                    }
                );
                assert!(near, "{e:?}");
            }
        }
    }
}

/// Row `PF978`: the wall's round of 1 and the ledge's round both run out on the ledge's top, from
/// above and from below. The body less each round's region, as the pin takes them one after the
/// other: the pin's volumes and counts, which are the closed form's.
#[test]
fn two_rounds_that_run_out_on_the_ledge_from_either_side() {
    let cases = [
        (3.0, 9_491.672_557_568_465, [10, 24, 16]),
        (5.0, 9_457.336_263_712_055, [11, 26, 17]),
        (6.0, 9_433.730_061_685_776, [11, 26, 17]),
        (6.5, 9_420.317_446_898_116, [11, 26, 17]),
    ];
    for (ledge, pin, counted) in cases {
        let want = rounded([WALL, BASE], [1.0, ledge]);
        assert!((want - pin).abs() <= 1e-12 * want, "{want} {pin}");
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let out = both([WALL, BASE, 0.0], [1.0, ledge], &map).unwrap();
            sound(&out);
            let shown = format!("{ledge} {}", map.name);
            assert!((vol(&out) - want).abs() <= 1e-11 * want, "{shown}");
            assert_eq!(counts(&out), counted, "{shown}");
        }
    }
}

/// Between a ledge round of 3 and one of about 4.97447, where the ledge's rib crosses the wall's
/// round's end arc short of its middle, the pin refuses the pair (`NoRoom`; `TooLarge` at 4, where
/// the two arcs touch). The same two regions are taken away: the closed form.
#[test]
fn two_rounds_that_run_out_where_the_pin_finds_no_room() {
    for (ledge, counted) in [(3.5, [10, 24, 16]), (4.5, [11, 26, 17])] {
        let want = rounded([WALL, BASE], [1.0, ledge]);
        let out = both([WALL, BASE, 0.0], [1.0, ledge], &Map::IDENTITY).unwrap();
        sound(&out);
        assert!((vol(&out) - want).abs() <= 1e-11 * want, "{ledge}");
        assert_eq!(counts(&out), counted, "{ledge}");
    }
}

/// Just past the two sizes where the case degenerates (the ledge's foot within 1e-3 of the
/// wall's face at 3, the two arcs crossing by up to 4e-6 at 4) the pair is built (row
/// `PF983`), in either order and placed every way, at the closed form; the pin refuses these
/// sizes inside the blend, so this builds beyond it. Mirrored too (row `PF991`): the cusp a
/// few 1e-9 wide between the ledge round's arc and the cap's line, cut 1e-4 from where they
/// meet, is one edge, not a face of its own. The round meets the face below along that 1e-4,
/// then along its tangent seam: one vertex and edge more than at 2 (10/24/16).
#[test]
fn just_past_where_the_case_degenerates_the_pair_is_built() {
    for ledge in [3.00004, 3.0001, 3.001, 4.001, 4.003, 4.005] {
        let want = rounded([WALL, BASE], [1.0, ledge]);
        for map in [Map::IDENTITY, turned(), mirrored()] {
            let got = both([WALL, BASE, 0.0], [1.0, ledge], &map);
            let out = got.unwrap_or_else(|e| panic!("{ledge} {}: {e:?}", map.name));
            sound(&out);
            assert_eq!(counts(&out), [10, 25, 17], "{ledge} {}", map.name);
            assert!(
                (vol(&out) - want).abs() <= 1e-11 * want,
                "{ledge} {}",
                map.name
            );
        }
    }
}

/// Either side of the case: a ledge round of 2 ends on the ledge's top and is built by the insert
/// as before. The wall's round alone is unchanged.
#[test]
fn either_side_of_two_rounds_that_run_out() {
    let want = rounded([WALL, BASE], [1.0, 2.0]);
    let out = both([WALL, BASE, 0.0], [1.0, 2.0], &Map::IDENTITY).unwrap();
    sound(&out);
    assert!((vol(&out) - want).abs() <= 1e-11 * want);
    assert!((vol(&out) - 9_502.402_649_398_591).abs() <= 1e-9);
    assert_eq!(counts(&out), [10, 24, 16]);
    let given = part(WALL, BASE, 0.0);
    let w = edge_at(&given, middles(0.0)[0]);
    let out = with_cx(|cx| blend(&given, &rounds(&[(w, 1.0)]), cx))
        .unwrap()
        .done
        .body;
    sound(&out);
    assert!((vol(&out) - 9_510.986_722_862_694).abs() <= 1e-9);
    assert_eq!(counts(&out), [9, 21, 14]);
}
/// Row `PF989`: a ledge round as wide as the base or wider. At 7 its rail on the front face lies
/// along the base's far edge, the face running on up the wall, so the round is off that face; the
/// wall's round runs on the face too, and the two regions meet back to back on the ledge's top.
/// The pin's bodies and volumes at 7 and 7.01, alone and in pairs.
#[test]
fn a_ledge_round_as_wide_as_the_base() {
    let cases = [
        (1.0, 7.0, [11, 25, 16], 9_405.831_822_927_443),
        (1.0, 7.01, [11, 25, 16], 9_405.531_165_992_117),
        (5.0, 7.0, [9, 21, 14], 9_190.921_694_020_253),
    ];
    for map in [Map::IDENTITY, turned(), mirrored()] {
        for (wall, ledge, counted, pin) in cases {
            let want = rounded([WALL, BASE], [wall, ledge]);
            let out = both([WALL, BASE, 0.0], [wall, ledge], &map).unwrap();
            sound(&out);
            let v = vol(&out);
            assert!((v - want).abs() <= 1e-11 * want, "{} {ledge} {v}", map.name);
            assert!((v - pin).abs() <= 1e-9 * pin, "{} {ledge} {v}", map.name);
            assert_eq!(counts(&out), counted, "{} {ledge}", map.name);
        }
        // the ledge's round alone, the pin's 10/22/14
        let given = part(WALL, BASE, 0.0);
        let l = edge_at(&given, middles(0.0)[1]);
        let body = moved(&given, &map).unwrap();
        let out = with_cx(|cx| blend(&body, &rounds(&[(l, 7.0)]), cx))
            .unwrap()
            .done
            .body;
        sound(&out);
        let want = 40.0 * (10.0 * BASE + 42.0 * WALL) - 10.0 * taken(7.0, BASE);
        assert!((vol(&out) - want).abs() <= 1e-11 * want, "{}", map.name);
        assert!((vol(&out) - 9_414.845_100_064_75).abs() <= 1e-9 * want);
        assert_eq!(counts(&out), [10, 22, 14], "{}", map.name);
    }
}

/// A ledge round wider than the base, beside the wall's round: each region is cut at the base's
/// back face and the two meet back to back on the ledge's top, at the closed form. The pin
/// refuses these (`NoRoom`).
#[test]
fn a_ledge_round_wider_than_the_base_where_the_pin_finds_no_room() {
    let cases = [
        (5.0, 7.5, [9, 21, 14]),
        (5.0, 9.0, [10, 23, 15]),
        (1.0, 7.5, [11, 26, 17]),
        (1.0, 9.0, [11, 26, 17]),
    ];
    for map in [Map::IDENTITY, turned(), mirrored()] {
        for (wall, ledge, counted) in cases {
            let want = rounded([WALL, BASE], [wall, ledge]);
            let out = both([WALL, BASE, 0.0], [wall, ledge], &map).unwrap();
            sound(&out);
            assert!(
                (vol(&out) - want).abs() <= 1e-11 * want,
                "{} {wall} {ledge}",
                map.name
            );
            assert_eq!(counts(&out), counted, "{} {wall} {ledge}", map.name);
        }
    }
}

/// Row `PF1007`: the wall leaning out over the ledge (lean -1), its round 1 and the ledge's 3.
/// The ledge round's rail on the front face ends at the wall's foot, a vertex where it crosses
/// two edges of its face at once: the ledge's top and the wall's face. Which one it crosses first
/// is not decided by the bounds, and was decided by rounding, so the pair was built upright and
/// refused turned or mirrored (`TooLarge`). Now the rail leaves past the end face's corner,
/// onto the wall's face, wherever the part is placed: the pin's volume and counts, in both
/// orders.
#[test]
fn a_ledge_rail_through_the_leaning_walls_foot() {
    let pin = 9_291.670_003_146_664;
    for map in [Map::IDENTITY, turned(), mirrored()] {
        let out = both([WALL, BASE, -1.0], [1.0, 3.0], &map);
        let out = out.unwrap_or_else(|e| panic!("{}: {e:?}", map.name));
        sound(&out);
        let v = vol(&out);
        assert!((v - pin).abs() <= 1e-11 * pin, "{} {v}", map.name);
        assert_eq!(counts(&out), [10, 24, 16], "{}", map.name);
    }
}
