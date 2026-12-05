// Written for solidcorex (docs/research/74-step6-idiom-prep.md §64).
//! The writer (SP3). A body written and read back keeps its topology, its geometry within the
//! context's uncertainty and its signed volume; the file's own entities, read without this
//! crate's reader, say every face's normal points out of the material and its loops run
//! counter-clockwise about it; the validation properties are the body's. The truths are closed
//! forms (a box's 30, a cylinder's pi r^2 h) and the file's entity graph, never a number the
//! pin wrote.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Reads, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{Exchange, parse};
use scx_step::validation::{self, Quantity};
use scx_step::write::{
    Body, Child, ContextUncertainty, FaceName, Part, WriteError, WriteOptions, Written, write,
    write_bodies,
};
use scx_step::{Import, Note, ReadOptions, Uncertainty, import, read};

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: V, z: V, x: V) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn at(o: V) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Runs `f` with a context in the default document.
fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn doc() -> Document {
    Document::default()
}

fn block(o: V, size: V) -> Brep {
    scx_make::block(&at(o), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `(volume, area, first moments)` of `b` from the mass integrals, about the origin.
fn measure(b: &Brep) -> (f64, f64, V) {
    run(|cx| {
        let spec =
            MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
        let m = mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        (m.volume, m.area, [m.first.x, m.first.y, m.first.z])
    })
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} vs {b}");
}

fn written(body: &Brep, name: &str) -> Written {
    run(|cx| write_bodies("part", &[Body { name, body }], &WriteOptions::default(), cx)).unwrap()
}

fn read_back(text: &str) -> (Exchange, Import) {
    let ex = parse(text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    (ex, imp)
}

/// Writes `body`, reads it back, and checks what every round trip keeps: one body built, none
/// turned or recognised (so the file's `same_sense`, loops and shell senses agree), the same
/// volume and area within the mass integrals' own estimates, and the context's uncertainty
/// the document's resolution. Returns the file and the built body.
fn round_trip(body: &Brep, name: &str) -> (Exchange, Brep) {
    let w = written(body, name);
    let (ex, imp) = read_back(&w.text);
    assert_eq!(ex, w.exchange, "parse(write(x)) == x");
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = &imp.built[0];
    assert_eq!(built.name, name);
    let turned: Vec<_> = built
        .notes
        .iter()
        .filter(|n| !matches!(n, Note::PastRatio { .. }))
        .collect();
    assert!(
        turned.is_empty(),
        "the reader had to turn or recognise: {turned:?}"
    );
    // The findings the body itself has: none, and the radial orders the check leaves
    // undecided (faces tangent along an edge of four uses).
    let own = run(|cx| scx_check::check(body, cx, scx_check::Scope::Import)).unwrap();
    assert!(own.list.is_empty(), "{own:?}");
    let undecided = |f: &scx_check::Findings| -> Vec<_> {
        f.undecided.iter().map(core::mem::discriminant).collect()
    };
    assert!(
        built.findings.list.is_empty() && undecided(&built.findings) == undecided(&own),
        "{:?} against the body's own {own:?}",
        built.findings
    );
    assert!(
        imp.read.report.raised.is_empty(),
        "{:?}",
        imp.read.report.raised
    );
    let (v0, a0, f0) = measure(body);
    let (v1, a1, f1) = measure(&built.body);
    close(v1, v0, 1e-7);
    close(a1, a0, 1e-7);
    for i in 0..3 {
        close(f1[i], f0[i], 1e-6);
    }
    assert_eq!(
        imp.read.bodies[0].context.uncertainty,
        Uncertainty::Stated(doc().resolution().zone().mm())
    );
    (ex, built.body.clone())
}

// ---- the file read without the reader: the entity graph's own signed volume -------------

fn get(ex: &Exchange, id: u64) -> &Instance {
    ex.get(id).unwrap_or_else(|| panic!("no #{id}"))
}

fn rid(p: &Param) -> u64 {
    p.as_ref_id().unwrap()
}

fn reals(p: &Param) -> V {
    let l = p.as_list().unwrap();
    [
        l[0].as_f64().unwrap(),
        l[1].as_f64().unwrap(),
        l[2].as_f64().unwrap(),
    ]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V) -> V {
    let n = dot(a, a).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}

fn vertex(ex: &Exchange, id: u64) -> V {
    let p = get(ex, id).params();
    reals(&get(ex, rid(&p[1])).params()[1])
}

/// `(origin, z, x)` of an `AXIS2_PLACEMENT_3D`.
fn axis(ex: &Exchange, id: u64) -> (V, V, V) {
    let p = get(ex, id).params();
    let dir = |i: usize| reals(&get(ex, rid(&p[i])).params()[1]);
    (
        reals(&get(ex, rid(&p[1])).params()[1]),
        unit(dir(2)),
        unit(dir(3)),
    )
}

/// A face as the file states it: its normal out of the material, its bounds (each the polygon
/// of its edges' vertices in the order the bound runs) and its surface.
struct FaceIn {
    surface: u64,
    same_sense: bool,
    loops: Vec<(bool, Vec<V>)>,
}

fn face(ex: &Exchange, id: u64) -> FaceIn {
    let p = get(ex, id).params();
    let mut loops = Vec::new();
    for b in p[1].as_list().unwrap() {
        let bi = get(ex, rid(b));
        let outer = bi.name() == "FACE_OUTER_BOUND";
        let orientation = bi.params()[2].as_bool().unwrap();
        let lp = get(ex, rid(&bi.params()[1]));
        let mut points = Vec::new();
        if lp.name() == "VERTEX_LOOP" {
            points.push(vertex(ex, rid(&lp.params()[1])));
        } else {
            for oe in lp.params()[1].as_list().unwrap() {
                let oe = get(ex, rid(oe)).params();
                let along = oe[4].as_bool().unwrap();
                let e = get(ex, rid(&oe[3])).params();
                let same = e[4].as_bool().unwrap();
                let from = if along == same { &e[1] } else { &e[2] };
                points.push(vertex(ex, rid(from)));
            }
        }
        if !orientation {
            points.reverse();
        }
        loops.push((outer, points));
    }
    FaceIn {
        surface: rid(&p[2]),
        same_sense: p[3].as_bool().unwrap(),
        loops,
    }
}

/// The signed volume of a closed shell by the divergence theorem over its planar faces
/// (`V = 1/3 sum p0 . A`, `A` the face's area vector from its bounds): the sum of the shell's
/// faces, each with its loops counter-clockwise about the normal it states.
fn planar_volume(ex: &Exchange, shell: u64) -> f64 {
    let mut volume = 0.0;
    for f in get(ex, shell).params()[1].as_list().unwrap() {
        let f = face(ex, rid(f));
        let s = get(ex, f.surface);
        assert_eq!(s.name(), "PLANE", "planar bodies only");
        let (_, z, _) = axis(ex, rid(&s.params()[1]));
        let e = if f.same_sense { z } else { z.map(|c| -c) };
        let (mut area, mut p0) = ([0.0; 3], None);
        for (_, pts) in &f.loops {
            p0 = p0.or_else(|| pts.first().copied());
            for (i, p) in pts.iter().enumerate() {
                let q = pts[(i + 1) % pts.len()];
                let c = cross(*p, q);
                for k in 0..3 {
                    area[k] += 0.5 * c[k];
                }
            }
        }
        assert!(
            dot(area, e) > 0.0,
            "the loops run clockwise about the face's normal"
        );
        volume += dot(p0.unwrap(), area) / 3.0;
    }
    volume
}

/// The signed volume of a `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`: the outer shell's, and
/// each void's (negative: its normals point into the void).
fn solid_volume(ex: &Exchange, solid: u64) -> f64 {
    let p = get(ex, solid).params();
    let mut v = planar_volume(ex, rid(&p[1]));
    if get(ex, solid).name() == "BREP_WITH_VOIDS" {
        for o in p[2].as_list().unwrap() {
            let o = get(ex, rid(o)).params();
            assert_eq!(o[3].as_bool(), Some(true));
            v += planar_volume(ex, rid(&o[2]));
        }
    }
    v
}

fn solids(ex: &Exchange) -> Vec<u64> {
    ex.instances()
        .filter(|(_, e)| matches!(e.name(), "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"))
        .map(|(id, _)| id)
        .collect()
}

/// For a convex solid about `c0`: every face's stated normal at each of its vertices (from the
/// STEP surface's own formula, and the face's `same_sense`) points away from `c0`.
fn normals_point_out(ex: &Exchange, solid: u64, c0: V) {
    let shell = rid(&get(ex, solid).params()[1]);
    for f in get(ex, shell).params()[1].as_list().unwrap() {
        let f = face(ex, rid(f));
        let s = get(ex, f.surface);
        let sp = s.params();
        let (o, z, _) = axis(ex, rid(&sp[1]));
        let radial = |p: V| {
            let d = sub(p, o);
            let r = d.map(|_| 0.0);
            let along = dot(d, z);
            let _ = r;
            sub(d, z.map(|c| c * along))
        };
        for (_, pts) in &f.loops {
            for &p in pts {
                let n = match s.name() {
                    "PLANE" => z,
                    "CYLINDRICAL_SURFACE" => radial(p),
                    "SPHERICAL_SURFACE" => sub(p, o),
                    "CONICAL_SURFACE" => {
                        let rho = radial(p);
                        if dot(rho, rho) < 1e-18 {
                            continue;
                        }
                        let a = sp[3].as_f64().unwrap();
                        let d = unit(rho);
                        sub(d, z.map(|c| c * fmath::tan(a)))
                    }
                    "TOROIDAL_SURFACE" => {
                        let d = unit(radial(p));
                        let big = sp[2].as_f64().unwrap();
                        sub(p, [o[0] + big * d[0], o[1] + big * d[1], o[2] + big * d[2]])
                    }
                    other => panic!("{other}"),
                };
                if dot(n, n) < 1e-18 {
                    continue;
                }
                let e = if f.same_sense { n } else { n.map(|c| -c) };
                assert!(
                    dot(e, sub(p, c0)) > 0.0,
                    "{} face's normal points into the material at {p:?}",
                    s.name()
                );
            }
        }
    }
}

// ---- the tests -------------------------------------------------------------------------

#[test]
fn a_box_written_has_a_positive_signed_volume_from_its_own_entities() {
    let b = block([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]);
    let (ex, built) = round_trip(&b, "Box");
    let s = solids(&ex);
    assert_eq!(s.len(), 1);
    close(solid_volume(&ex, s[0]), 30.0, 1e-12);
    // 6 faces, 12 edges, 8 vertices, as the source has them.
    assert_eq!(built.faces().len(), 6);
    assert_eq!(built.edges().len(), 12);
    assert_eq!(built.vertices().len(), 8);
    let count = |n: &str| ex.instances().filter(|(_, e)| e.name() == n).count();
    assert_eq!(
        (
            count("ADVANCED_FACE"),
            count("EDGE_CURVE"),
            count("VERTEX_POINT")
        ),
        (6, 12, 8)
    );
    close(measure(&built).0, 30.0, 1e-9);
}

#[test]
fn a_box_with_a_cavity_is_written_as_a_void_and_its_signed_volume_is_the_difference() {
    let outer = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cavity = block([3.0, 3.0, 3.0], [3.0, 3.0, 3.0]);
    let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (ex, _) = round_trip(&body, "Hollow");
    let s = solids(&ex);
    assert_eq!(s.len(), 1);
    assert_eq!(get(&ex, s[0]).name(), "BREP_WITH_VOIDS");
    close(solid_volume(&ex, s[0]), 1000.0 - 27.0, 1e-12);
}

#[test]
fn a_plate_with_a_round_hole_turns_faces_whose_normal_points_into_the_material() {
    let plate = block([0.0, 0.0, 0.0], [20.0, 20.0, 4.0]);
    let pin = scx_make::cylinder(
        &at([10.0, 10.0, -1.0]),
        mm(3.0),
        mm(6.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body = run(|cx| boolean(&plate, &pin, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let (_, built) = round_trip(&body, "Plate");
    close(measure(&built).0, 20.0 * 20.0 * 4.0 - PI * 9.0 * 4.0, 1e-7);
}

#[test]
fn a_cylinder_a_cone_a_ball_and_a_torus_keep_their_closed_form_volumes_and_face_outward() {
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64, V)> = vec![
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
            [0.5, -1.0, 4.5],
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(1.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
            [0.5, -1.0, 3.5],
        ),
        (
            "Cone",
            scx_make::cone(
                &frame,
                [mm(3.0), mm(0.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 9.0 * 4.0 / 3.0,
            [0.5, -1.0, 2.8],
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5_f64 * 2.5 * 2.5),
            [0.5, -1.0, 2.0],
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
            [0.5, -1.0, 2.0],
        ),
    ];
    for (name, body, volume, c0) in cases {
        let (ex, built) = round_trip(&body, name);
        close(measure(&built).0, volume, 1e-6);
        let s = solids(&ex);
        assert_eq!(s.len(), 1, "{name}");
        normals_point_out(&ex, s[0], c0);
    }
}

#[test]
fn the_context_states_the_resolution_and_a_worse_entity_is_listed_by_its_entity() {
    let b = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let zone = doc().resolution().zone().mm();
    let bad = 12.0 * zone;
    // One vertex recorded as worse than the resolution.
    let mut d = b.edit();
    let v = b.vertices().next().unwrap().id();
    let rec = Recorded {
        acc: Accuracy::new(mm(bad)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::EndsAtVertex(EdgeEnd::Start),
            bound: mm(bad),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    };
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(rec));
    let (marked, _) = d.finish(&doc()).unwrap();
    let w = written(&marked, "Marked");
    assert_eq!(w.uncertainty, zone);
    assert_eq!(w.accuracies.len(), 1);
    assert_eq!(w.accuracies[0].accuracy, bad);
    let id = w.vertices[0][0].iter().find(|(x, _)| *x == v).unwrap().1;
    assert_eq!(w.accuracies[0].entity, id);
    // The file's context says the resolution; Loosest says the worst.
    let (_, imp) = read_back(&w.text);
    assert_eq!(
        imp.read.bodies[0].context.uncertainty,
        Uncertainty::Stated(zone)
    );
    let loose = run(|cx| {
        write_bodies(
            "p",
            &[Body {
                name: "Marked",
                body: &marked,
            }],
            &WriteOptions::default().stating(ContextUncertainty::Loosest),
            cx,
        )
    })
    .unwrap();
    assert_eq!(loose.uncertainty, bad);
    let imp = read(
        &parse(&loose.text).unwrap().exchange,
        &ReadOptions::default(),
    )
    .unwrap();
    assert_eq!(imp.bodies[0].context.uncertainty, Uncertainty::Stated(bad));
}

#[test]
fn one_context_serves_every_body_of_the_document() {
    let a = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = scx_make::cylinder(
        &at([5.0, 0.0, 0.0]),
        mm(1.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let w = run(|cx| {
        write_bodies(
            "p",
            &[
                Body {
                    name: "A",
                    body: &a,
                },
                Body {
                    name: "B",
                    body: &b,
                },
            ],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let contexts = w
        .exchange
        .instances()
        .filter(|(_, e)| e.has("GEOMETRIC_REPRESENTATION_CONTEXT"))
        .count();
    assert_eq!(contexts, 1);
    let (_, imp) = read_back(&w.text);
    assert_eq!(imp.built.len(), 2);
}

#[test]
fn validation_properties_are_the_bodys_volume_area_and_centroid() {
    let b = block([1.0, -2.0, 4.0], [2.0, 3.0, 5.0]);
    let w = written(&b, "Box");
    assert_eq!(w.validation.len(), 1);
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let ex = parse(&w.text).unwrap().exchange;
    let props = validation::read(&ex);
    let figures: Vec<Quantity> = props.iter().map(|s| s.quantity).collect();
    let [
        Quantity::Volume(volume),
        Quantity::Area(area),
        Quantity::Centre(c),
    ] = figures[..]
    else {
        panic!("{figures:?}")
    };
    assert!(props.iter().all(|s| s.definition == props[0].definition));
    close(volume, 30.0, 1e-9);
    close(area, 62.0, 1e-9);
    for (got, want) in c.iter().zip([2.0, -0.5, 6.5]) {
        close(*got, want, 1e-9);
    }
    // And they agree with the mass integrals of the body read back.
    let (_, built) = round_trip(&b, "Box");
    let (v, a, _) = measure(&built);
    close(volume, v, 1e-7);
    close(area, a, 1e-7);
    // Off, none is written.
    let w = run(|cx| {
        write_bodies(
            "p",
            &[Body {
                name: "Box",
                body: &b,
            }],
            &WriteOptions::default().without_validation(),
            cx,
        )
    })
    .unwrap();
    assert!(validation::read(&w.exchange).is_empty());
}

#[test]
fn a_cavity_body_has_the_volume_of_its_material_in_its_validation_properties() {
    let outer = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cavity = block([3.0, 3.0, 3.0], [3.0, 3.0, 3.0]);
    let body = run(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let w = written(&body, "Hollow");
    let figures: Vec<Quantity> = validation::read(&w.exchange)
        .iter()
        .map(|s| s.quantity)
        .collect();
    let [
        Quantity::Volume(volume),
        Quantity::Area(area),
        Quantity::Centre(c),
    ] = figures[..]
    else {
        panic!("{figures:?}")
    };
    close(volume, 973.0, 1e-9);
    close(area, 600.0 + 54.0, 1e-9);
    // The cavity is off centre, so the centroid moves away from it: (5*1000 - 4.5*27)/973.
    close(c[0], (5.0 * 1000.0 - 4.5 * 27.0) / 973.0, 1e-9);
}

#[test]
fn an_assembly_places_each_child_where_its_frame_says() {
    let unit = block([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let turned = frame([10.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let lifted = at([0.0, 0.0, 7.0]);
    let parts = [
        Part {
            name: "Root",
            bodies: vec![],
            children: vec![
                Child {
                    part: 1,
                    placement: turned,
                    name: "",
                },
                Child {
                    part: 1,
                    placement: lifted,
                    name: "second",
                },
            ],
        },
        Part {
            name: "Brick",
            bodies: vec![Body {
                name: "Brick",
                body: &unit,
            }],
            children: vec![],
        },
    ];
    let w = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&w.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    // The body is built once and placed twice.
    assert_eq!(imp.built.len(), 1);
    let body = imp.built[0].entity;
    let placed: Vec<_> = imp.read.products.placements_of(body).collect();
    assert_eq!(placed.len(), 2);
    let origin = |p: &scx_step::PlacedBody| {
        let a = p.world.placed().unwrap();
        (
            a.apply(Point3::new(0.0, 0.0, 0.0)),
            a.apply(Point3::new(1.0, 0.0, 0.0)),
        )
    };
    let mut found = placed.iter().map(|p| origin(p)).collect::<Vec<_>>();
    found.sort_by(|a, b| a.0.x.partial_cmp(&b.0.x).unwrap());
    // The lifted brick: origin (0,0,7), its x axis along x.
    assert!((found[0].0 - Point3::new(0.0, 0.0, 7.0)).length() < 1e-12);
    assert!((found[0].1 - Point3::new(1.0, 0.0, 7.0)).length() < 1e-12);
    // The turned brick: origin (10,0,0), its x axis along y.
    assert!((found[1].0 - Point3::new(10.0, 0.0, 0.0)).length() < 1e-12);
    assert!((found[1].1 - Point3::new(10.0, 1.0, 0.0)).length() < 1e-12);
    assert!(
        ex.instances()
            .any(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                && e.params()[0].as_str() == Some("Brick:1"))
    );
    assert!(
        ex.instances()
            .any(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                && e.params()[0].as_str() == Some("second"))
    );
}

/// #23253: each `ADVANCED_FACE` is written with the name given for its part, body and face,
/// and nothing else in the file changes; a quote in a name is doubled.
#[test]
fn named_faces_are_written_with_their_names_and_nothing_else_changes() {
    let unit = block([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let parts = [
        Part {
            name: "Root",
            bodies: vec![
                Body {
                    name: "Air",
                    body: &unit,
                },
                Body {
                    name: "Steel",
                    body: &unit,
                },
            ],
            children: vec![Child {
                part: 1,
                placement: at([5.0, 0.0, 0.0]),
                name: "",
            }],
        },
        Part {
            name: "Insert",
            bodies: vec![Body {
                name: "Magnet",
                body: &unit,
            }],
            children: vec![],
        },
    ];
    let plain = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap();
    let faces = |p: usize, b: usize| plain.faces[p][b].clone();
    let (root, insert) = (faces(0, 0), faces(1, 0));
    let names = [
        (0, 0, root[2], "outer"),
        (0, 0, root[4], "outer"),
        (1, 0, insert[1], "probe's face"),
        // An empty name leaves the face unnamed.
        (0, 1, faces(0, 1)[0], ""),
    ];
    let opts =
        WriteOptions::default().naming_faces(names.iter().map(|&(part, body, f, name)| FaceName {
            part,
            body,
            face: f.0,
            name: name.to_owned(),
        }));
    let named = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(named.faces, plain.faces);
    let mut expected = plain.text.clone();
    for (id, encoded) in [
        (root[2].1, "outer"),
        (root[4].1, "outer"),
        (insert[1].1, "probe''s face"),
    ] {
        let prefix = format!("#{id}=ADVANCED_FACE(''");
        assert!(expected.contains(&prefix), "{prefix}");
        expected = expected.replace(&prefix, &format!("#{id}=ADVANCED_FACE('{encoded}'"));
    }
    assert_eq!(named.text, expected);
    // The reader gets the faces back by name.
    let ex = parse(&named.text).unwrap().exchange;
    let face_name = |id: u64| ex.get(id).unwrap().params()[0].as_str().unwrap().to_owned();
    assert_eq!(face_name(insert[1].1), "probe's face");
}

#[test]
fn the_files_that_cannot_be_written_are_typed_errors() {
    fn part<'a>(unit: &'a Brep, children: Vec<Child<'a>>) -> Part<'a> {
        Part {
            name: "P",
            bodies: vec![Body {
                name: "B",
                body: unit,
            }],
            children,
        }
    }
    let unit = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let opts = WriteOptions::default();
    // A root that is not a part, and parts with nothing in them.
    assert_eq!(
        run(|cx| write(&[], 0, &opts, cx)).unwrap_err(),
        WriteError::Nothing
    );
    let empty = Part::default();
    assert_eq!(
        run(|cx| write(&[empty], 0, &opts, cx)).unwrap_err(),
        WriteError::Nothing
    );
    // A child that is not a part, and a part inside itself.
    let bad = [part(
        &unit,
        vec![Child {
            part: 3,
            placement: at([0.0; 3]),
            name: "",
        }],
    )];
    assert_eq!(
        run(|cx| write(&bad, 0, &opts, cx)).unwrap_err(),
        WriteError::BadReference { part: 0 }
    );
    let own = [part(
        &unit,
        vec![Child {
            part: 0,
            placement: at([0.0; 3]),
            name: "",
        }],
    )];
    let e = run(|cx| write(&own, 0, &opts, cx)).unwrap_err();
    assert_eq!(e, WriteError::Recursive);
    assert_eq!(e.name(), "step_write_recursive");
}

#[test]
fn the_same_body_written_twice_is_the_same_bits() {
    let b = scx_make::torus(
        &at([0.0; 3]),
        mm(5.0),
        mm(1.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(written(&b, "T").text, written(&b, "T").text);
}

/// A mirror image turns every quadric's sense ([`scx_num::frame::Sense::Reversed`]) and its
/// frame left-handed: the writer must state the same points and the face's normal out of the
/// material all the same.
#[test]
fn a_mirrored_body_is_written_with_its_reversed_surfaces_facing_out() {
    use scx_num::math::Affine;
    let mirror = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.3, -0.4)).unwrap();
    let frame = at([0.5, -1.0, 2.0]);
    let cases: Vec<(&str, Brep, f64, V)> = vec![
        (
            "Cylinder",
            scx_make::cylinder(&frame, mm(2.0), mm(5.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            PI * 4.0 * 5.0,
            [0.5, -1.0, 4.5],
        ),
        (
            "Frustum",
            scx_make::cone(
                &frame,
                [mm(1.0), mm(3.0)],
                mm(4.0),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap()
            .body,
            PI * 4.0 / 3.0 * (9.0 + 3.0 + 1.0),
            [0.5, -1.0, 4.0],
        ),
        (
            "Ball",
            scx_make::sphere(&frame, mm(2.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            4.0 / 3.0 * PI * (2.5_f64 * 2.5 * 2.5),
            [0.5, -1.0, 2.0],
        ),
        (
            "Torus",
            scx_make::torus(&frame, mm(5.0), mm(1.5), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body,
            2.0 * PI * PI * 5.0 * 1.5 * 1.5,
            [0.5, -1.0, 2.0],
        ),
    ];
    for (name, body, volume, c0) in cases {
        let mut d = body.edit();
        d.transform(&mirror, &doc()).unwrap();
        let (m, _) = d.finish(&doc()).unwrap();
        use scx_num::frame::Sense::Reversed;
        use scx_surface::Surface as S;
        assert!(
            m.faces().any(|f| match f.surface() {
                S::Cylinder(c) => c.sense() == Reversed,
                S::Cone(c) => c.sense() == Reversed,
                S::Sphere(c) => c.sense() == Reversed,
                S::Torus(c) => c.sense() == Reversed,
                _ => false,
            }),
            "{name}: the mirror left every sense forward"
        );
        let (ex, built) = round_trip(&m, name);
        close(measure(&built).0, volume, 1e-6);
        let c = mirror.apply(Point3::new(c0[0], c0[1], c0[2]));
        let s = solids(&ex);
        normals_point_out(&ex, s[0], [c.x, c.y, c.z]);
    }
}

#[test]
fn a_horn_torus_written_and_read_back_keeps_its_closed_form_volume_and_area() {
    // SP9: the writer gives a DEGENERATE_TOROIDAL_SURFACE, the reader the horn torus.
    let b = scx_make::torus(
        &at([0.0; 3]),
        mm(2.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let w = written(&b, "horn");
    assert!(w.text.contains("DEGENERATE_TOROIDAL_SURFACE"));
    assert!(!w.text.contains("=TOROIDAL_SURFACE"));
    let (ex, imp) = read_back(&w.text);
    assert_eq!(ex, w.exchange, "parse(write(x)) == x");
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = &imp.built[0].body;
    // The pole is a pinch (two lobes meet there), the one finding a horn torus has, as the
    // made body's has.
    assert!(matches!(
        imp.built[0].findings.list[..],
        [scx_check::Finding::VertexNotManifold { pieces: 2, .. }]
    ));
    assert_eq!(
        (built.faces().len(), built.shells().len()),
        (b.faces().len(), b.shells().len())
    );
    let (v, a, _) = measure(built);
    close(v, 2.0 * PI * PI * 2.0 * 4.0, 1e-8);
    close(a, 4.0 * PI * PI * 2.0 * 2.0, 1e-8);
}

/// Every `EDGE_CURVE` of a written file has exactly two uses: the file's own entity graph.
fn edges_have_two_uses(ex: &Exchange) {
    let mut uses = std::collections::BTreeMap::<u64, usize>::new();
    for (_, inst) in ex.instances() {
        if inst.name() == "ORIENTED_EDGE" {
            *uses.entry(rid(&inst.params()[3])).or_default() += 1;
        }
    }
    assert!(!uses.is_empty());
    assert!(uses.values().all(|&n| n == 2), "{uses:?}");
}

/// `body`, which has one edge of four uses, written: one `EDGE_CURVE` more than the body has
/// edges (one for each wedge of material at the line), each used twice.
fn four_uses_written(body: &Brep, name: &str) -> Written {
    assert_eq!(body.edges().filter(|e| e.fins().len() == 4).count(), 1);
    let w = written(body, name);
    assert_eq!(w.edges[0][0].len(), body.edges().count() + 1);
    edges_have_two_uses(&w.exchange);
    w
}

#[test]
fn a_solid_with_an_edge_of_four_uses_is_written_as_two_manifold_edges() {
    // Research 88 `BB1`: two blocks united along one shared edge, which the Boolean builds
    // as an edge of four uses (D5, BO31), as it does where a bore runs within the resolution
    // of a tube's wall. A `MANIFOLD_SOLID_BREP` uses each edge twice: the line is written
    // as two `EDGE_CURVE`s on the same two vertices, one for each wedge of material (the pin
    // splits it the same way, `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`).
    let a = block([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = block([1.0, 1.0, 0.0], [1.0, 1.0, 1.0]);
    let body = run(|cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let w = four_uses_written(&body, "touch");
    // The wedges meet only along the line, whose two edges the file does not join: the two
    // blocks read back as two solids, of the faces and the volume the body has.
    let (_, imp) = read_back(&w.text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 2);
    assert!(imp.built.iter().all(|b| b.findings.list.is_empty()));
    let faces: usize = imp.built.iter().map(|b| b.body.faces().len()).sum();
    assert_eq!(faces, body.faces().len());
    let volume: f64 = imp.built.iter().map(|b| measure(&b.body).0).sum();
    close(volume, measure(&body).0, 1e-7);
    close(volume, 2.0, 1e-7);
    // Each block alone writes, and the two apart write as two solids.
    let apart = block([1.5, 1.5, 0.0], [1.0, 1.0, 1.0]);
    let two = run(|cx| boolean(&a, &apart, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let (ex, _) = read_back(&written(&two, "apart").text);
    assert_eq!(solids(&ex).len(), 2);
}

/// `block` less a cylinder, the Boolean's body; the cylinder's frame is at `o`.
fn block_less_cylinder(size: V, o: V, radius: f64, height: f64) -> Brep {
    let a = block([0.0; 3], size);
    let hole = scx_make::cylinder(
        &at(o),
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    run(|cx| boolean(&a, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[test]
fn a_hole_tangent_to_the_outline_is_written_as_a_manifold_boundary() {
    // The pin's `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary`: the
    // material touches itself along the tangent line, where the body's one shell uses the edge
    // four times; the file has two edges there, each bounding one wedge of material, so every
    // `EDGE_CURVE` has two uses. Truth: the block less the hole's cylinder, from the closed
    // form, and the body's own faces.
    let body = block_less_cylinder([31.0, 29.0, 10.0], [5.0, 14.5, -1.0], 5.0, 12.0);
    four_uses_written(&body, "tangent");
    // The reader joins the two into the edge of four uses (PF1070).
    let (_, built) = round_trip(&body, "tangent");
    assert_eq!(built.faces().len(), body.faces().len());
    assert_eq!(built.edges().count(), body.edges().count());
    close(
        measure(&built).0,
        31.0 * 29.0 * 10.0 - PI * 25.0 * 10.0,
        1e-7,
    );
}

#[test]
fn a_blind_hole_tangent_to_a_side_is_written_as_a_manifold_boundary() {
    // The pin's `a_blind_hole_tangent_to_a_side_leaves_the_side_a_crack`: the side is one face
    // on both sides of the tangent line (joined below the hole). Its two wedges of material are
    // the side's one use and a half of the hole, and the other half of the hole and the side's
    // other use; each is an `EDGE_CURVE` of two uses.
    let body = block_less_cylinder([30.0, 20.0, 10.0], [10.0, 15.0, 2.0], 5.0, 9.0);
    four_uses_written(&body, "blind");
    // The reader joins the two into the edge of four uses (PF1070).
    let (_, built) = round_trip(&body, "blind");
    assert_eq!(built.faces().len(), body.faces().len());
    assert_eq!(built.edges().count(), body.edges().count());
    close(measure(&built).0, 6000.0 - PI * 25.0 * 8.0, 1e-7);
}
