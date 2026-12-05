// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09 (`feature-sheet-metal` `flat/tests.rs`, the
// perforation cases).
//! A perforation field's holes (#24355, #23998): a hole through a flat panel is the cylinder in
//! closed form; one a bend runs through keeps the cylinder's volume at a K-factor of 0.5; the
//! refusals; and which holes a cut field puts through the solid. The pin's bracket is the
//! fixture: a base 100 x 60 and a flange 100 x 20 joined by a quarter bend.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_sheetmetal::{
    Aim, Anchor, Bend, BendRule, BendSide, Circle, Datum, Development, FieldCut, FieldHole, Fold,
    HoleBend, HoleRefusal, Joint, JointId, JointKind, Material, Outline, Panel, PanelId, Relief,
    Rigid2, Rigid3, RollNeutral, Seg, Sheet, SheetParts, Surface, Tail, Zone, ZoneEnds, cut_holes,
    develop, flat_hole_masses, fold, hole_masses,
};

const T: f64 = 2.0;
const R: f64 = 2.0;
const K: f64 = 0.5;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(c: &[Point2]) -> Outline {
    let segs = (0..c.len())
        .map(|i| Seg::Line {
            start: c[i],
            end: c[(i + 1) % c.len()],
        })
        .collect();
    Outline::new(segs, Vec::new()).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    polygon(&[p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)])
}

fn plane(name: &str, region: Outline) -> Panel {
    Panel {
        name: name.into(),
        surface: Surface::Plane,
        region: Some(region),
    }
}

fn anchor(panel: u32, origin: Point2, dir: Vec2) -> Anchor {
    Anchor {
        panel: PanelId::new(panel),
        origin,
        dir,
    }
}

/// A quarter bend of radius `R` at its sharp, turned `side`, its zone's ends 0 and 100.
fn bend(side: BendSide) -> Bend {
    Bend {
        angle: FRAC_PI_2,
        radius: len(R),
        side,
        datum: Datum::Sharp,
        ends: ZoneEnds {
            length: len(100.0),
            near: (0.0, 100.0),
            far: (0.0, 100.0),
        },
        tails: (Tail::Keep, Tail::Trim),
        relief: (Relief::None, Relief::None),
    }
}

/// The pin's L bracket: a 100 x 60 base and a 20 mm flange drawn in a chart of its own.
fn bracket(b: Bend) -> Sheet {
    let (s, c) = fmath::sin_cos(1.1);
    let chart = Rigid2::onto(
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        p(7.0, -3.0),
        Vec2::new(c, s),
    )
    .unwrap();
    Sheet::new(
        len(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        SheetParts {
            panels: vec![
                plane("base", rect(0.0, 0.0, 100.0, 60.0)),
                plane("flange", chart.outline(&rect(0.0, -20.0, 100.0, 0.0))),
            ],
            joints: vec![Joint {
                a: anchor(0, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
                b: anchor(
                    1,
                    chart.point(p(0.0, 0.0)),
                    chart.vector(Vec2::new(1.0, 0.0)),
                ),
                kind: JointKind::Bend(b),
            }],
            ..SheetParts::default()
        },
    )
    .unwrap()
}

/// The bracket folded with its base where it is drawn: the fold, each panel's material in the
/// flat, its bend as holes reach it, and the zone.
struct Perforated {
    fold: Fold,
    material: Vec<(PanelId, Outline)>,
    bends: Vec<HoleBend>,
    zone: Zone,
}

fn perforated(side: BendSide) -> Perforated {
    let sheet = bracket(bend(side));
    let dev: Development = develop(
        &sheet,
        &[(PanelId::new(0), Rigid2::IDENTITY)],
        Aim::default(),
    )
    .unwrap();
    let fold = fold(&sheet, &dev, &[(PanelId::new(0), Rigid3::IDENTITY)]).unwrap();
    let material = sheet
        .panel_ids()
        .filter_map(|i| dev.panel(i).map(|f| (i, f.outline.clone())))
        .collect();
    let [zone] = dev.zones() else {
        panic!("one zone")
    };
    let bends = vec![HoleBend {
        zone: zone.clone(),
        bent: *fold.bend(JointId::new(0)).unwrap(),
        tabs: Vec::new(),
    }];
    Perforated {
        fold,
        material,
        bends,
        zone: zone.clone(),
    }
}

fn circle(c: Point2, r: f64) -> Circle {
    Circle {
        centre: c,
        radius: r,
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * b.abs().max(1.0)
}

/// A hole through a flat panel is a cylinder through the thickness: its volume `π r² t`, its
/// walls `2π r t` less the two disks it opens, its centroid mid-depth over its centre, and its
/// inertia the cylinder's, `V (3r² + t²)/12` across its axis and `V r²/2` about it, turned with
/// the panel. Here the panel's normal is the world's x.
#[test]
fn a_perforation_hole_through_a_flat_panel_is_a_cylinder() {
    let (r, t) = (1.5, T);
    let frame = Rigid3::frame(Point3::new(1.0, 2.0, 3.0), Vec3::Y, Vec3::Z).unwrap();
    let masses = flat_hole_masses(&frame, &[circle(p(10.0, 20.0), r)], t).unwrap();
    let [hole] = masses.as_slice() else {
        panic!("one hole")
    };
    let v = PI * r * r * t;
    assert!(close(hole.volume, v), "{}", hole.volume);
    assert!(
        close(hole.area, 2.0 * PI * r * t - 2.0 * PI * r * r),
        "{}",
        hole.area
    );
    assert!(
        hole.centroid
            .distance(Point3::new(1.0 + t / 2.0, 12.0, 23.0))
            < 1e-12,
        "{:?}",
        hole.centroid
    );
    let (across, about) = (v * (3.0 * r * r + t * t) / 12.0, v * r * r / 2.0);
    let want = [[about, 0.0, 0.0], [0.0, across, 0.0], [0.0, 0.0, across]];
    for (row, want_row) in hole.inertia.iter().zip(want) {
        for (got, want) in row.iter().zip(want_row) {
            assert!(close(*got, want), "{:?}", hole.inertia);
        }
    }
    assert_eq!(
        flat_hole_masses(&frame, &[circle(p(0.0, 0.0), r)], 0.0),
        Err(HoleRefusal::Thickness)
    );
}

/// A bend that runs through a hole bends it with the sheet, and the hole's volume stays
/// `π r² t` when the neutral fibre lies mid-thickness (K = 0.5): the bend stretches the metal by
/// its distance from the axis over the neutral radius, which averages 1 through the thickness.
/// A hole wider than the zone has parts on both panels too; a hole beside the bend is the
/// cylinder through its panel, mid-depth over its centre.
#[test]
fn a_perforation_hole_a_bend_runs_through_keeps_its_volume() {
    for side in [BendSide::TowardMaterial, BendSide::AwayFromMaterial] {
        let b = perforated(side);
        let [n0, n1] = b.zone.near;
        let [f0, f1] = b.zone.far;
        let middle = p(
            (n0.x + n1.x + f0.x + f1.x) / 4.0,
            (n0.y + n1.y + f0.y + f1.y) / 4.0,
        );
        // One inside the zone, one across it onto both panels, one clear of it on the base.
        let width = f0.distance(n0);
        let beside = middle + (n0 - f0) * (12.0 / width);
        let holes = [
            circle(middle, 0.4 * width),
            circle(middle, 2.0 * width),
            circle(beside, 2.0),
        ];
        let masses = hole_masses(&b.fold, &b.material, &b.bends, &holes, T).unwrap();
        for (h, m) in holes.iter().zip(&masses) {
            let v = PI * h.radius * h.radius * T;
            assert!(
                (m.volume - v).abs() <= 1e-9 * v,
                "{side:?}: {} against {v}",
                m.volume
            );
        }
        let base = b.fold.panel(PanelId::new(0)).unwrap();
        let cylinder = masses[2];
        assert!(
            cylinder.centroid.distance(base.point(beside, T / 2.0)) < 1e-12,
            "{side:?}: {:?}",
            cylinder.centroid
        );
        let r = 2.0;
        assert!(close(cylinder.area, 2.0 * PI * r * T - 2.0 * PI * r * r));
    }
}

/// What the holes' masses are not found for: a hole a bend's end runs through, a hole on no
/// panel's material, a thickness that is no number, and a hole whose centre or radius is no
/// number or whose radius is not positive.
#[test]
fn perforation_holes_the_masses_are_refused_for() {
    let b = perforated(BendSide::TowardMaterial);
    let [n0, _] = b.zone.near;
    let [f0, _] = b.zone.far;
    let end = p((n0.x + f0.x) / 2.0, (n0.y + f0.y) / 2.0);
    let refused =
        |c: Point2, t: f64| hole_masses(&b.fold, &b.material, &b.bends, &[circle(c, 1.0)], t).err();
    assert_eq!(refused(end, T), Some(HoleRefusal::AcrossBendEnd));
    assert_eq!(refused(p(500.0, 500.0), T), Some(HoleRefusal::NoPanel));
    assert_eq!(
        refused(p(50.0, 40.0), f64::NAN),
        Some(HoleRefusal::Thickness)
    );
    let flat = Rigid3::frame(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    for hole in [
        circle(p(50.0, 40.0), f64::NAN),
        circle(p(50.0, 40.0), -1.0),
        circle(p(50.0, 40.0), 0.0),
        circle(p(f64::INFINITY, 40.0), 1.0),
        circle(p(50.0, f64::NAN), 1.0),
    ] {
        assert_eq!(
            hole_masses(&b.fold, &b.material, &b.bends, &[hole], T).err(),
            Some(HoleRefusal::Hole),
            "{hole:?}"
        );
        assert_eq!(
            flat_hole_masses(&flat, &[hole], T),
            Err(HoleRefusal::Hole),
            "{hole:?}"
        );
    }
}

fn field(c: Point2, r: f64, field: u64, cut: FieldCut) -> FieldHole {
    FieldHole {
        circle: circle(c, r),
        field,
        cut,
    }
}

/// Which holes go into the solid ([`cut_holes`]): those of a field cut into the solid that lie
/// on a flat panel clear of the bend, each through its panel. One the bend reaches, and every
/// hole of a field that is not cut, stay out. Holes of two cut fields that meet or touch, and a
/// cut hole that meets a keep-out region, are refused; holes that keep clear of both are not.
#[test]
fn perforation_holes_cut_into_the_solid_are_those_on_a_flat_panel() {
    let b = perforated(BendSide::TowardMaterial);
    let [n0, n1] = b.zone.near;
    let [f0, f1] = b.zone.far;
    let middle = p(
        (n0.x + n1.x + f0.x + f1.x) / 4.0,
        (n0.y + n1.y + f0.y + f1.y) / 4.0,
    );
    let base = p(50.0, 40.0);
    let cut = |holes: &[FieldHole], keep: &[Outline]| {
        cut_holes(&b.fold, &b.material, &b.bends, holes, keep)
    };
    let holes = [
        field(base, 1.0, 7, FieldCut::Solid),
        field(middle, 0.5, 7, FieldCut::Solid),
        field(base + Vec2::new(5.0, 0.0), 1.0, 8, FieldCut::Measure),
    ];
    let out = cut(&holes, &[]).unwrap();
    let on: Vec<Option<PanelId>> = out.iter().map(|h| h.as_ref().map(|h| h.panel)).collect();
    assert_eq!(on, vec![Some(PanelId::new(0)), None, None]);
    // The hole through the base as a cut-out: two half circles round it, clockwise.
    let through = out[0].as_ref().unwrap();
    assert_eq!(through.outline.len(), 2);
    let area: f64 = through.outline.iter().map(|s| s.area_term().value).sum();
    assert!((area + PI).abs() < 1e-9, "{area}");
    assert!(
        through
            .outline
            .iter()
            .all(|s| matches!(s, Seg::Arc { centre, sense, start, .. }
        if centre.distance(base) < 1e-12 && *sense == Sense::Reversed
            && (start.distance(base) - 1.0).abs() < 1e-12))
    );
    let pair = |dx: f64| {
        [
            field(base, 1.0, 9, FieldCut::Solid),
            field(base + Vec2::new(dx, 0.0), 1.0, 7, FieldCut::Solid),
        ]
    };
    assert_eq!(
        cut(&pair(1.5), &[]),
        Err(HoleRefusal::Meet { fields: [7, 9] })
    );
    assert_eq!(
        cut(&pair(2.0), &[]),
        Err(HoleRefusal::Meet { fields: [7, 9] }),
        "touching"
    );
    assert!(cut(&pair(2.5), &[]).is_ok());
    // A bead's footprint 3 wide beside the hole: one 1.5 from the hole's edge is clear of it.
    let footprint = |x: f64| rect(x, 30.0, x + 3.0, 50.0);
    let one = [field(base, 1.0, 7, FieldCut::Solid)];
    assert_eq!(
        cut(&one, &[footprint(50.5)]),
        Err(HoleRefusal::KeepOut { field: 7 })
    );
    assert!(cut(&one, &[footprint(52.5)]).is_ok());
}

/// Holes of two cut fields that touch are refused whatever their sizes and wherever they fall
/// on the grids: two of radius 1 just within the contact distance whose centres lie two
/// diameters' cells apart, and a wide hole that touches one of a field of narrow ones beside it
/// (each a hole's width apart), which the wide hole's cells must not hide.
#[test]
fn cut_holes_meet_across_a_grids_cells_and_sizes() {
    let b = perforated(BendSide::TowardMaterial);
    let cut = |holes: &[FieldHole]| cut_holes(&b.fold, &b.material, &b.bends, holes, &[]);
    let pair = [
        field(p(49.999_999_75, 40.0), 1.0, 1, FieldCut::Solid),
        field(p(52.000_000_25, 40.0), 1.0, 2, FieldCut::Solid),
    ];
    assert_eq!(cut(&pair), Err(HoleRefusal::Meet { fields: [1, 2] }));
    let narrow: Vec<FieldHole> = (0..20)
        .flat_map(|i| {
            (0..20).map(move |j| {
                let at = p(49.0 + 0.1 * f64::from(i), 39.0 + 0.1 * f64::from(j));
                field(at, 0.04, 1, FieldCut::Solid)
            })
        })
        .collect();
    let with_wide = |gap: f64| {
        let mut holes = narrow.clone();
        holes.push(field(
            p(49.0 + 1.9 + 0.04 + 2.0 + gap, 40.0),
            2.0,
            2,
            FieldCut::Solid,
        ));
        cut(&holes)
    };
    assert_eq!(
        with_wide(0.0),
        Err(HoleRefusal::Meet { fields: [1, 2] }),
        "touching"
    );
    let clear = with_wide(0.01).unwrap();
    assert!(
        clear
            .iter()
            .all(|h| h.as_ref().map(|h| h.panel) == Some(PanelId::new(0))),
        "{clear:?}"
    );
}

/// A hole on a panel that is not on a plane is refused, not yet supported: a floor 100 x 40, a
/// quarter roll of radius 30 and a wall, joined by seams, with a hole in the middle of the
/// roll's flat.
#[test]
fn a_hole_on_a_roll_is_refused() {
    let seam = |a: u32, ya: f64, b: u32, yb: f64| Joint {
        a: anchor(a, p(100.0, ya), Vec2::new(-1.0, 0.0)),
        b: anchor(b, p(100.0, yb), Vec2::new(-1.0, 0.0)),
        kind: JointKind::Seam,
    };
    let sheet = Sheet::new(
        len(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        SheetParts {
            panels: vec![
                plane("floor", rect(0.0, 0.0, 100.0, 40.0)),
                Panel {
                    name: "roll".into(),
                    surface: Surface::Cylinder {
                        radius: len(30.0),
                        material: Material::Inside,
                    },
                    region: Some(rect(0.0, 0.0, 100.0, FRAC_PI_2)),
                },
                plane("wall", rect(0.0, 0.0, 100.0, 30.0)),
            ],
            joints: vec![seam(0, 40.0, 1, 0.0), seam(1, FRAC_PI_2, 2, 0.0)],
            ..SheetParts::default()
        },
    )
    .unwrap();
    let dev = develop(
        &sheet,
        &[(PanelId::new(0), Rigid2::IDENTITY)],
        Aim::default(),
    )
    .unwrap();
    let fold = fold(&sheet, &dev, &[(PanelId::new(0), Rigid3::IDENTITY)]).unwrap();
    let material: Vec<(PanelId, Outline)> = sheet
        .panel_ids()
        .filter_map(|i| dev.panel(i).map(|f| (i, f.outline.clone())))
        .collect();
    let roll = &material[1].1;
    let hull = roll
        .outer()
        .iter()
        .map(|s| s.hull().unwrap())
        .reduce(scx_num::extent2d::Extent2d::union)
        .unwrap();
    let centre = hull.mid();
    assert_eq!(
        hole_masses(&fold, &material, &[], &[circle(centre, 1.0)], T),
        Err(HoleRefusal::OnRoll)
    );
    // The same hole on the floor is its cylinder.
    assert!(hole_masses(&fold, &material, &[], &[circle(p(50.0, 20.0), 1.0)], T).is_ok());
}
