// Written for solidcorex (docs/research/74-step6-idiom-prep.md §29).
//! The analytic build (SP2) on small files written here entity by entity: boxes in each
//! style, a cylinder with its seam, a ball and a cone through their poles, a plate with a
//! through hole, a void, sheets, conic edges, units, the gaps the build raises, the kinds it
//! leaves pending and the files it refuses. Ported from the pin's topology and assembly
//! tests; the truths are closed forms (a box's volume, a cone's third of its cylinder, a
//! parabolic segment's area), never the pin's output.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::PI;
use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, EdgeShape, PcurveWriteError, UseGeom};
use scx_check::Class;
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_p21::{Exchange, parse};
use scx_step::{
    BuildError, Built, GapKind, Note, ReadOptions, SolidOrSheet, Waits, build, build_closing_gaps,
    import, read,
};
use scx_surface::{Cylinder, Sphere, Surface};

type V = [f64; 3];

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn sub3(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn neg(a: V) -> V {
    [-a[0], -a[1], -a[2]]
}

fn b(x: bool) -> &'static str {
    if x { ".T." } else { ".F." }
}

fn list(ids: &[u64]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// Writes a STEP data section one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn pt(&mut self, p: V) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p[0]),
            real(p[1]),
            real(p[2])
        ))
    }
    fn dir(&mut self, d: V) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d[0]),
            real(d[1]),
            real(d[2])
        ))
    }
    fn axis(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn vertex(&mut self, p: V) -> u64 {
        let p = self.pt(p);
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A line edge from `a` to `b`; with `same_sense` false its LINE runs from b to a.
    fn line_edge(&mut self, (va, pa): (u64, V), (vb, pb): (u64, V), same_sense: bool) -> u64 {
        let (o, d) = if same_sense {
            (pa, sub3(pb, pa))
        } else {
            (pb, sub3(pa, pb))
        };
        let (o, d) = (self.pt(o), self.dir(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        let l = self.add(format!("LINE('',#{o},#{v})"));
        self.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},{})", b(same_sense)))
    }
    fn circle(&mut self, c: V, z: V, x: V, r: f64) -> u64 {
        let a = self.axis(c, z, x);
        self.add(format!("CIRCLE('',#{a},{})", real(r)))
    }
    fn oe(&mut self, edge: u64, orientation: bool) -> u64 {
        self.add(format!("ORIENTED_EDGE('',*,*,#{edge},{})", b(orientation)))
    }
    fn bound(&mut self, oes: &[u64], outer: bool, orientation: bool) -> u64 {
        let l = self.add(format!("EDGE_LOOP('',({}))", list(oes)));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(format!("{kind}('',#{l},{})", b(orientation)))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let a = self.axis(o, z, x);
        self.add(format!("PLANE('',#{a})"))
    }
    fn face(&mut self, bounds: &[u64], surface: u64, same_sense: bool) -> u64 {
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            list(bounds),
            b(same_sense)
        ))
    }
    /// The file: millimetres, radians, an uncertainty of 1e-7 mm, every item in one
    /// representation.
    fn file(self, items: &[u64]) -> Exchange {
        self.file_in(items, 1e-7, false)
    }

    /// [`W::file`] with the file's uncertainty (in the file's unit) and its length unit the
    /// inch when `inch`.
    fn file_in(mut self, items: &[u64], uncertainty: f64, inch: bool) -> Exchange {
        self.rep(items, uncertainty, inch);
        exchange(&self.s)
    }

    /// [`W::file`] with the representation the shape of one part.
    fn part(mut self, items: &[u64]) -> Exchange {
        let rep = self.rep(items, 1e-7, false);
        let app = self.add("APPLICATION_CONTEXT('')");
        let ctx = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let product = self.add("PRODUCT('p','p','',())");
        let formation = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let pd = self.add(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{ctx})"
        ));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        exchange(&self.s)
    }

    /// The shape representation of `items`, with its context; its id.
    fn rep(&mut self, items: &[u64], uncertainty: f64, inch: bool) -> u64 {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let l = if inch {
            let m = self.add(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{mm})"
            ));
            let d = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
            self.add(format!(
                "(CONVERSION_BASED_UNIT('INCH',#{m})LENGTH_UNIT()NAMED_UNIT(#{d}))"
            ))
        } else {
            mm
        };
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let u = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{l},'distance_accuracy_value','')",
            real(uncertainty)
        ));
        let c = self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list(items)
        ))
    }
}

fn exchange(data: &str) -> Exchange {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    match parse(&t) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{t}", e.one_line()),
    }
}

/// How a box is written.
#[derive(Clone, Copy, Default)]
struct BoxStyle {
    /// Every other face on a plane facing into the box, with same_sense .F.
    flip_faces: bool,
    /// Every other edge with same_sense .F. (its line running from its end to its start).
    flip_edges: bool,
    /// Every face's bound written the other way round with orientation .F.
    flip_bounds: bool,
    /// One face's same_sense written wrong (its plane facing in, same_sense .T.).
    wrong_face: bool,
    /// One edge's same_sense written wrong (its line running from start to end, same_sense .F.).
    wrong_edge: bool,
    /// The first edge starts at a second VERTEX_POINT at its first corner's point moved by
    /// the given distance along x (0 for the same point).
    dup_vertex: Option<f64>,
    /// Corner 0's VERTEX_POINT written the given distance along x off the corner its edges'
    /// lines run through.
    off_vertex: Option<f64>,
}

/// The box from `lo` to `hi`: its faces (outward normals), with the extra inner bounds of
/// its top and bottom faces written by `inner` (given the face's axis sign).
fn box_faces(
    w: &mut W,
    lo: V,
    hi: V,
    style: BoxStyle,
    inner: &mut dyn FnMut(&mut W, f64) -> Vec<u64>,
) -> Vec<u64> {
    let corner = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let vs: Vec<(u64, V)> = (0..8)
        .map(|i| {
            let mut at = corner(i);
            if i == 0 {
                at[0] += style.off_vertex.unwrap_or(0.0);
            }
            (w.vertex(at), corner(i))
        })
        .collect();
    let mut edges: std::collections::BTreeMap<(usize, usize), u64> = Default::default();
    let mut faces = Vec::new();
    let mut count = 0;
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let mut oes = Vec::new();
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let key = (p.min(q), p.max(q));
                let e = if let Some(e) = edges.get(&key) {
                    *e
                } else {
                    let n = edges.len();
                    let flip = style.flip_edges && n % 2 == 1;
                    let e = if style.wrong_edge && n == 3 {
                        // Its line runs from start to end, but it says it runs against it.
                        let (va, pa) = vs[key.0];
                        let (vb, pb) = vs[key.1];
                        let (o, d) = (w.pt(pa), w.dir(sub3(pb, pa)));
                        let v = w.add(format!("VECTOR('',#{d},1.)"));
                        let l = w.add(format!("LINE('',#{o},#{v})"));
                        w.add(format!("EDGE_CURVE('',#{va},#{vb},#{l},.F.)"))
                    } else if let Some(off) = style.dup_vertex.filter(|_| n == 0) {
                        let at = [vs[key.0].1[0] + off, vs[key.0].1[1], vs[key.0].1[2]];
                        let twin = (w.vertex(at), at);
                        w.line_edge(twin, vs[key.1], !flip)
                    } else {
                        w.line_edge(vs[key.0], vs[key.1], !flip)
                    };
                    edges.insert(key, e);
                    e
                };
                oes.push(w.oe(e, p == key.0));
            }
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [
                0.5 * (lo[0] + hi[0]),
                0.5 * (lo[1] + hi[1]),
                0.5 * (lo[2] + hi[2]),
            ];
            center[a] = if side { hi[a] } else { lo[a] };
            let mut bounds = if style.flip_bounds {
                let rev: Vec<u64> = oes
                    .iter()
                    .rev()
                    .map(|&oe| {
                        // The same edges, the other way round.
                        let line =
                            w.s.lines()
                                .find(|l| l.starts_with(&format!("#{oe}=")))
                                .unwrap()
                                .to_string();
                        let flipped = if line.ends_with(".T.);") {
                            line.replace(".T.);", ".F.);")
                        } else {
                            line.replace(".F.);", ".T.);")
                        };
                        let body = flipped.split_once('=').unwrap().1.trim_end_matches(';');
                        w.add(body)
                    })
                    .collect();
                vec![w.bound(&rev, true, false)]
            } else {
                vec![w.bound(&oes, true, true)]
            };
            if a == 2 {
                bounds.extend(inner(w, normal[2]));
            }
            let flip = style.flip_faces && count % 2 == 1;
            let wrong = style.wrong_face && count == 4;
            let plane = w.plane(center, if flip || wrong { neg(normal) } else { normal }, x);
            faces.push(w.face(&bounds, plane, !flip));
            count += 1;
        }
    }
    faces
}

fn closed_shell(w: &mut W, faces: &[u64]) -> u64 {
    w.add(format!("CLOSED_SHELL('',({}))", list(faces)))
}

fn cube(style: BoxStyle) -> Exchange {
    let mut w = W::default();
    let faces = box_faces(&mut w, [0.0; 3], [10.0, 20.0, 30.0], style, &mut |_, _| {
        Vec::new()
    });
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.file(&[solid])
}

/// The file's one body, built in a document at the default resolution.
fn try_built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// The file's one body, built, with no findings and nothing raised.
#[track_caller]
fn built(ex: &Exchange) -> Built {
    let b = try_built(ex).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    b
}

/// [regions, shells, faces, edges, vertices]. A solid's closed shell is two shells, one
/// each side: the outside's and the material's (a void's, the cavity's and the lining).
fn counts(b: &Built) -> [usize; 5] {
    let body = &b.body;
    [
        body.regions().len(),
        body.shells().len(),
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The solid regions' volume; `volume` refuses a body set inside out, so a value is also
/// the proof every shell faces away from its material.
fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sheet_area(b: &Built) -> f64 {
    area(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs().max(1.0),
        "{got} against {want}"
    );
}

#[test]
fn a_cube_in_each_style_is_six_faces_twelve_edges_eight_vertices() {
    for style in [
        BoxStyle::default(),
        BoxStyle {
            flip_faces: true,
            ..Default::default()
        },
        BoxStyle {
            flip_edges: true,
            ..Default::default()
        },
        BoxStyle {
            flip_bounds: true,
            ..Default::default()
        },
        BoxStyle {
            flip_faces: true,
            flip_edges: true,
            flip_bounds: true,
            ..Default::default()
        },
    ] {
        let s = built(&cube(style));
        assert_eq!((s.name.as_str(), s.kind), ("cube", SolidOrSheet::Solid));
        assert!(s.notes.is_empty(), "{:?}", s.notes);
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
        assert_eq!(s.findings.class, Class::Solid);
        assert_eq!((s.faces.len(), s.edges.len(), s.vertices.len()), (6, 12, 8));
        near(vol(&s), 6000.0);
        // Every edge is used twice, and no accuracy is recorded: every gap is in the zone.
        for e in s.body.edges() {
            assert_eq!(e.uses().count(), 2);
            assert!(e.accuracy().is_none());
        }
    }
}

/// A cube whose top face lies on an `OFFSET_SURFACE` of a flat bicubic B-spline sheet 2 below
/// it, its normal up (the pin's #25462, issue #15527: such a face was left out and the part
/// came in open): the face is built on the offset's certified net, noted as a recognition
/// within the file's uncertainty, and the cube closes with its volume.
#[test]
fn a_face_on_an_offset_of_a_spline_is_built() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let top = faces[5];
    // The sheet over x in [-5, 15], y in [-5, 25] at z = 28: rows along x, so S_u x S_v is +z.
    let rows: Vec<String> = (0..4)
        .map(|i| {
            let ids: Vec<u64> = (0..4)
                .map(|j| w.pt([-5.0 + 20.0 * i as f64 / 3.0, -5.0 + 10.0 * j as f64, 28.0]))
                .collect();
            format!("({})", list(&ids))
        })
        .collect();
    let sheet = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(4,4),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    let off = w.add(format!("OFFSET_SURFACE('',#{sheet},2.,.F.)"));
    let line =
        w.s.lines()
            .find(|l| l.starts_with(&format!("#{top}=")))
            .unwrap()
            .to_string();
    let (head, plane) = line.trim_end_matches(",.T.);").rsplit_once(',').unwrap();
    assert!(plane.starts_with('#'), "{line}");
    w.s = w.s.replace(&line, &format!("{head},#{off},.T.);"));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    assert_eq!(s.findings.class, Class::Solid);
    let on_net = s
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(on_net, 1);
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { face, deviation } if *face == top && *deviation <= 1e-7)),
        "{:?}",
        s.notes
    );
    near(vol(&s), 6000.0);
}

/// The pin turned these without saying which entity; the build keeps the loops and the
/// vertices and names each entity it turned.
#[test]
fn faces_and_edges_written_against_their_sense_are_read_by_their_loops_and_vertices() {
    let s = built(&cube(BoxStyle {
        wrong_face: true,
        wrong_edge: true,
        ..Default::default()
    }));
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    assert_eq!(
        s.notes
            .iter()
            .filter(|n| matches!(n, Note::TurnedFace { .. }))
            .count(),
        1,
        "{:?}",
        s.notes
    );
    assert_eq!(
        s.notes
            .iter()
            .filter(|n| matches!(n, Note::TurnedEdge { .. }))
            .count(),
        1,
        "{:?}",
        s.notes
    );
    near(vol(&s), 6000.0);
}

/// Deliberate difference from the pin, which joins two vertices at one point (R3: the
/// importer makes no change to the file's topology). Two `VERTEX_POINT`s at one corner stay
/// two, the loops through them do not close, and the body is refused: a stitch (SP4) or
/// the file's writer joins them.
#[test]
fn two_vertices_at_one_point_are_not_joined() {
    for off in [0.0, 1.0] {
        let e = try_built(&cube(BoxStyle {
            dup_vertex: Some(off),
            ..Default::default()
        }))
        .unwrap_err();
        // The loops do not join and the records do not finish, as the pin refuses a loop
        // that is not connected. A vertex 1 mm off also leaves its line 1 mm off a face,
        // past the largest tolerance a record takes, but the pin reads the loop first.
        assert!(matches!(e, BuildError::Unfinished(_)), "{off}: {e:?}");
    }
}

/// A corner written off the lines through it: the vertex's accuracy is raised to its
/// certified gap, once, and recorded.
#[test]
fn a_vertex_off_its_edges_is_raised_to_its_gap() {
    let off = 1e-3;
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(off),
        ..Default::default()
    }))
    .unwrap();
    let raised: Vec<_> = s
        .raised
        .iter()
        .filter(|r| r.gap == GapKind::VertexToEdge)
        .collect();
    assert_eq!(raised.len(), 1, "{:?}", s.raised);
    let r = raised[0];
    assert_eq!(r.before, 1e-5, "the zone, wider than the file's 1e-7 mm");
    // The certified bound encloses the gap and is within half the zone of it.
    assert!(r.after >= off && r.after <= off + 1e-5, "{r:?}");
    let v = s.body.vertices().find(|v| v.accuracy().is_some()).unwrap();
    assert!(v.accuracy().unwrap().acc.length().mm() >= off);
    // No edge moved: the lines meet the faces' planes.
    assert!(s.raised.iter().all(|r| r.gap != GapKind::EdgeToFace));
    assert!(!s.notes.iter().any(|n| matches!(n, Note::PastRatio { .. })));
    // The import check takes the raised ball as the vertex's: clean.
    assert!(
        s.findings.list.is_empty() && s.findings.undecided.is_empty(),
        "{:?}",
        s.findings
    );
}

/// A gap past `MAX_ACCURACY_RATIO` zones is still raised (R3), with a note.
#[test]
fn a_raise_past_the_accuracy_ratio_is_made_and_noted() {
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(0.05),
        ..Default::default()
    }))
    .unwrap();
    assert_eq!(s.raised.len(), 1, "{:?}", s.raised);
    let ratio = s
        .notes
        .iter()
        .find_map(|n| match n {
            Note::PastRatio { ratio, .. } => Some(*ratio),
            _ => None,
        })
        .unwrap();
    assert!((5000.0..5001.0).contains(&ratio), "{ratio}");
    // Under `Scope::Import` a wide accuracy is a recorded fact, not a finding.
    assert!(
        s.findings.list.is_empty() && s.findings.undecided.is_empty(),
        "{:?}",
        s.findings
    );
}

/// The cylinder of radius `r` from z0 to z1 about (cx, cy): its vertices on the seam at
/// angle 0, its circles (counter-clockwise about +z) and its seam line (upwards).
struct Cyl {
    circles: [u64; 2],
    seam: u64,
    surface: u64,
}

fn cylinder(w: &mut W, c: [f64; 2], r: f64, z: [f64; 2]) -> Cyl {
    let p = |h: f64| [c[0] + r, c[1], h];
    let (v0, v1) = (w.vertex(p(z[0])), w.vertex(p(z[1])));
    let circle = |w: &mut W, v: u64, h: f64| {
        let k = w.circle([c[0], c[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let circles = [circle(w, v0, z[0]), circle(w, v1, z[1])];
    let seam = w.line_edge((v0, p(z[0])), (v1, p(z[1])), true);
    let a = w.axis([c[0], c[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    Cyl {
        circles,
        seam,
        surface,
    }
}

/// The cylinder's side as a face whose normal points out of the cylinder (`outward`) or
/// into it.
fn side(w: &mut W, c: &Cyl, outward: bool) -> u64 {
    let [b, t] = c.circles;
    // Counter-clockwise in (angle, height): about the outward normal.
    let ring = [(b, true), (c.seam, true), (t, false), (c.seam, false)];
    let oes: Vec<u64> = if outward {
        ring.iter().map(|&(e, o)| w.oe(e, o)).collect()
    } else {
        ring.iter().rev().map(|&(e, o)| w.oe(e, !o)).collect()
    };
    let bound = w.bound(&oes, true, true);
    w.face(&[bound], c.surface, outward)
}

#[test]
fn a_cylinder_has_a_seam_used_twice_by_its_side() {
    let mut w = W::default();
    let c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    // The seam's two uses are in the side face; each circle closes on its one vertex.
    let seam = s.edges.iter().find(|&&(e, _)| e == c.seam).unwrap().1;
    let seam = s.body.edge(seam).unwrap();
    let faces: Vec<_> = seam.uses().map(|u| u.face().id()).collect();
    assert_eq!(faces.len(), 2);
    assert_eq!(faces[0], faces[1]);
    near(vol(&s), PI * 25.0 * 10.0);
}

#[test]
fn a_ball_bounded_by_its_seam_alone() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let (n, south) = ([0.0, 0.0, 5.0], [0.0, 0.0, -5.0]);
        let (vn, vs) = (w.vertex(n), w.vertex(south));
        // The meridian through +x: angle 0 at the north pole, pi at the south.
        let axis = if same_sense {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, -1.0, 0.0]
        };
        let k = w.circle([0.0; 3], axis, [0.0, 0.0, 1.0], 5.0);
        let e = w.add(format!("EDGE_CURVE('',#{vn},#{vs},#{k},{})", b(same_sense)));
        let (o1, o2) = (w.oe(e, true), w.oe(e, false));
        let bound = w.bound(&[o1, o2], true, true);
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
        let face = w.face(&[bound], sphere, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s =
            try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("same_sense {same_sense}: {e}"));
        // One face, the meridian and the two vertices of the file; the writer's collapsed
        // edges at the poles are the only other edges.
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!(
            [regions, shells, faces, vertices],
            [2, 2, 1, 2],
            "{same_sense}"
        );
        assert_eq!(s.edges.len(), 1);
        near(vol(&s), 4.0 / 3.0 * PI * 125.0);
    }
}

/// A whole torus is one face whose loop runs round both seams, the equator and a meridian,
/// from their one shared vertex.
#[test]
fn a_torus_is_one_face_bounded_by_its_two_seams() {
    let mut w = W::default();
    let v = w.vertex([12.0, 0.0, 0.0]);
    // The outer equator: u from 0 at v = 0. The meridian at u = 0: v from 0, up first.
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    // Counter-clockwise in (u, v): about the outward normal.
    let ring = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&ring, true, true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), 2.0 * PI * PI * 10.0 * 4.0);
}

/// The cone from its apex at z = 10 widening to radius 5 at z = 0, and its base disk: its
/// side has a seam to the apex, or, given `point`, no seam and a `VERTEX_LOOP` there.
fn cone_with(w: &mut W, point: Option<V>) -> u64 {
    let (p, top) = ([5.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let (v, apex) = (w.vertex(p), w.vertex(top));
    let k = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let a = w.axis([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let cone = w.add(format!(
        "CONICAL_SURFACE('',#{a},5.,{})",
        real(fmath::atan(0.5))
    ));
    let side = if let Some(q) = point {
        let o = w.oe(e, true);
        let outer = w.bound(&[o], true, true);
        let at = if q == top { apex } else { w.vertex(q) };
        let vl = w.add(format!("VERTEX_LOOP('',#{at})"));
        let point = w.add(format!("FACE_BOUND('',#{vl},.T.)"));
        w.face(&[outer, point], cone, true)
    } else {
        let seam = w.line_edge((v, p), (apex, top), true);
        let uses = [w.oe(e, true), w.oe(seam, true), w.oe(seam, false)];
        let outer = w.bound(&uses, true, true);
        w.face(&[outer], cone, true)
    };
    let o = w.oe(e, false);
    let base_bound = w.bound(&[o], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base = w.face(&[base_bound], plane, false);
    let shell = closed_shell(w, &[side, base]);
    w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"))
}

#[test]
fn a_cone_with_its_seam_to_the_apex_is_a_third_of_its_cylinder() {
    let mut w = W::default();
    let solid = cone_with(&mut w, None);
    let s = built(&w.file(&[solid]));
    let [regions, shells, faces, _, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2]);
    assert_eq!(s.edges.len(), 2);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), PI * 25.0 * 10.0 / 3.0);
}

/// A cone whose side is its base circle and a `VERTEX_LOOP` at the apex, with no seam (ISO
/// 10303-42 allows the point bound): the read adds the seam from the circle's vertex to the
/// apex vertex the loop names, and the solid is a third of its cylinder, `pi r^2 h / 3`.
#[test]
fn a_cone_reaching_its_apex_through_a_vertex_loop_is_a_third_of_its_cylinder() {
    let mut w = W::default();
    let solid = cone_with(&mut w, Some([0.0, 0.0, 10.0]));
    let s = built(&w.file(&[solid]));
    let [regions, shells, faces, _, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2]);
    // The file's one edge; the seam is the read's, not listed as a file edge.
    assert_eq!(s.edges.len(), 1);
    assert_eq!(s.vertices.len(), 2);
    near(vol(&s), PI * 25.0 * 10.0 / 3.0);
}

/// A `VERTEX_LOOP` at a point of the cone that is not its apex bounds nothing the read can
/// join to a seam: it waits, by name.
#[test]
fn a_vertex_loop_off_the_apex_waits() {
    let mut w = W::default();
    let solid = cone_with(&mut w, Some([2.5, 0.0, 5.0]));
    let e = try_built(&w.file(&[solid])).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::VertexLoop,
                ..
            }
        ),
        "{e:?}"
    );
}

fn plate(marked: bool) -> Exchange {
    let mut w = W::default();
    let c = cylinder(&mut w, [10.0, 10.0], 3.0, [0.0, 5.0]);
    let mut inner = |w: &mut W, up: f64| {
        // About the face's outward normal the hole runs clockwise.
        let oe = if up > 0.0 {
            w.oe(c.circles[1], false)
        } else {
            w.oe(c.circles[0], true)
        };
        vec![w.bound(&[oe], false, true)]
    };
    let mut faces = box_faces(
        &mut w,
        [0.0; 3],
        [20.0, 20.0, 5.0],
        BoxStyle::default(),
        &mut inner,
    );
    if !marked {
        w.s = w.s.replace("FACE_OUTER_BOUND", "FACE_BOUND");
        // The hole first.
        let mut lines: Vec<String> = w.s.lines().map(str::to_string).collect();
        for l in &mut lines {
            if l.contains("ADVANCED_FACE") && l.matches('#').count() == 4 {
                let (head, rest) = l.split_once("',(").unwrap();
                let (bounds, tail) = rest.split_once(')').unwrap();
                let parts: Vec<&str> = bounds.split(',').rev().collect();
                *l = format!("{head}',({}){tail}", parts.join(","));
            }
        }
        w.s = lines.join("\n") + "\n";
    }
    faces.push(side(&mut w, &c, false));
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    w.file(&[solid])
}

#[test]
fn a_plate_with_a_through_hole() {
    for marked in [true, false] {
        let s = built(&plate(marked));
        assert_eq!(counts(&s), [2, 2, 7, 15, 10], "marked {marked}");
        let holed = s.body.faces().filter(|f| f.loops().len() == 2).count();
        assert_eq!(holed, 2);
        near(vol(&s), 20.0 * 20.0 * 5.0 - PI * 9.0 * 5.0);
    }
}

#[test]
fn a_solid_with_a_void() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let style = BoxStyle {
        flip_faces: true,
        ..Default::default()
    };
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], style, none);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [3, 4, 12, 24, 16]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    near(vol(&s), 1000.0 - 8.0);
}

/// A void written with its faces pointing into the cavity and no `ORIENTED_CLOSED_SHELL`:
/// the certified volume sign turns it, and says so.
#[test]
fn a_void_written_inside_out_is_turned_by_its_volume_sign() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], BoxStyle::default(), none);
    let inner = closed_shell(&mut w, &inner);
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{inner}))"));
    let s = built(&w.file(&[solid]));
    assert_eq!(s.notes, vec![Note::TurnedShell { shell: inner }]);
    near(vol(&s), 1000.0 - 8.0);
}

#[test]
fn a_surface_model_of_open_shells_is_a_sheet() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let mut faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    faces.pop();
    let open = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let single = box_faces(&mut w, [5.0; 3], [6.0; 3], BoxStyle::default(), none);
    let one = w.add(format!("OPEN_SHELL('',(#{}))", single[0]));
    let model = w.add(format!(
        "SHELL_BASED_SURFACE_MODEL('sheet',(#{open},#{one}))"
    ));
    let s = built(&w.file(&[model]));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(s.findings.class, Class::Sheet);
    assert_eq!(counts(&s)[2..], [6, 12 + 4, 8 + 4]);
    let once = s.body.edges().filter(|e| e.uses().count() == 1).count();
    assert_eq!(once, 4 + 4);
    near(sheet_area(&s), 6.0);
}

/// A plane face bounded by a conic arc from t = -1.5 to 1.5 and its chord: the area is the
/// segment's closed form, for the parabola `(t^2 / 2, t)` and the hyperbola `(cosh t, sinh t)`.
#[test]
fn parabola_and_hyperbola_edges_bound_faces() {
    let u: f64 = 1.5;
    for (kind, want) in [
        // 2 * integral over [0, u] of (u^2 / 2 - y^2 / 2).
        (
            "PARABOLA('',#{a},0.5)",
            2.0 * (fmath::powi(u, 3) / 2.0 - fmath::powi(u, 3) / 6.0),
        ),
        // The triangle to the origin less the hyperbolic sector.
        (
            "HYPERBOLA('',#{a},1.,1.)",
            fmath::cosh(u) * fmath::sinh(u) - u,
        ),
    ] {
        let mut w = W::default();
        let at = |t: f64| {
            if kind.starts_with("PARABOLA") {
                [0.5 * t * t, t, 0.0]
            } else {
                [fmath::cosh(t), fmath::sinh(t), 0.0]
            }
        };
        let (p1, p2) = (at(-u), at(u));
        let (v1, v2) = (w.vertex(p1), w.vertex(p2));
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let conic = w.add(kind.replace("{a}", &a.to_string()));
        let e1 = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{conic},.T.)"));
        let e2 = w.line_edge((v2, p2), (v1, p1), true);
        let (o1, o2) = (w.oe(e1, true), w.oe(e2, true));
        let bound = w.bound(&[o1, o2], true, true);
        let plane = w.plane([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let face = w.face(&[bound], plane, true);
        let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let s = built(&w.file(&[model]));
        assert_eq!(counts(&s), [1, 1, 1, 2, 2], "{kind}");
        near(sheet_area(&s), want);
    }
}

#[test]
fn an_inch_file_is_built_in_millimetres() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [1.0, 2.0, 3.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-7, true));
    near(vol(&s), 6.0 * fmath::powi(25.4, 3));
}

#[test]
fn building_twice_gives_the_same_body() {
    let ex = plate(true);
    let (a, b) = (built(&ex), built(&ex));
    assert_eq!(format!("{:?}", a.body), format!("{:?}", b.body));
    assert_eq!(
        (&a.faces, &a.edges, &a.vertices),
        (&b.faces, &b.edges, &b.vertices)
    );
    assert_eq!(vol(&a).to_bits(), vol(&b).to_bits());
}

/// A unit square sheet whose edge from (1, 0) to (1, 1) is a degree-1 B-spline: built
/// (SP5), the edge its written spline.
#[test]
fn a_spline_edge_is_built_as_its_spline() {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let (c0, c1) = (w.pt(p[1]), w.pt(p[2]));
    let spline = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,(#{c0},#{c1}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)"
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)")),
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let b = built(&w.file(&[model]));
    assert_eq!(counts(&b)[2..], [1, 4, 4]);
    let e = b.edges.iter().find(|&&(ec, _)| ec == edges[1]).unwrap().1;
    match b.body.edge(e).unwrap().shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => assert_eq!(n.degree(), 1),
        other => panic!("{other:?}"),
    }
    assert!(b.raised.is_empty(), "{:?}", b.raised);
}

/// The same square with a 1e-3 mm peak in its spline edge, off the plane over 0.26 to 0.34
/// of its length: between two of `pcurve_of`'s samples (every eighth), so the edge still has
/// its exact pcurve and the body is built. What the import proves of the edge is its gap to
/// the faces that use it, which says nothing of where their surfaces cross (row PF816).
#[test]
fn an_edge_off_its_face_claims_the_surfaces_not_their_intersection() {
    let off = 1e-3;
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let net: Vec<u64> = [(0.0, 0.0), (0.26, 0.0), (0.3, off), (0.34, 0.0), (1.0, 0.0)]
        .iter()
        .map(|&(y, z)| w.pt([1.0, y, z]))
        .collect();
    let spline = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,1,1,2),(0.,0.26,0.3,0.34,1.),.UNSPECIFIED.)",
        list(&net)
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)")),
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let s = try_built(&w.file(&[model])).unwrap();
    let peaked = s.edges.iter().find(|&&(e, _)| e == edges[1]).unwrap().1;
    let recorded: Vec<_> = s.body.edges().filter(|e| e.accuracy().is_some()).collect();
    assert_eq!(recorded.len(), 1);
    assert_eq!(recorded[0].id(), peaked);
    let Basis::Certified(cert) = &recorded[0].accuracy().unwrap().basis else {
        panic!("{:?}", recorded[0].accuracy())
    };
    assert_eq!(cert.claim, Claim::CurveOnSurfaces);
    let bound = cert.bound.mm();
    assert!(bound >= off && bound <= off + 1e-5, "{bound}");
}

/// `import` builds each body once and leaves the placing to the product tree; a body that
/// cannot be built is listed with its cause and the rest are built.
#[test]
fn import_builds_each_body_once_and_lists_the_rest() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    let shell = closed_shell(&mut w, &faces);
    let good = w.add(format!("MANIFOLD_SOLID_BREP('good',#{shell})"));
    let bad = cone_with(&mut w, Some([2.5, 0.0, 5.0]));
    let ex = w.part(&[good, bad]);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
    assert_eq!(got.built[0].entity, good);
    assert_eq!(got.unbuilt.len(), 1);
    assert_eq!(got.unbuilt[0].entity, bad);
    assert_eq!(got.read.products.placements_of(good).count(), 1);
    assert!(got.read.report.raised.is_empty());
    near(vol(&got.built[0]), 1.0);
}

/// An edge used by three faces is not a manifold edge: it waits.
#[test]
fn an_edge_of_three_faces_waits() {
    let mut w = W::default();
    let p = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let (va, vb) = ((w.vertex(p[0]), p[0]), (w.vertex(p[1]), p[1]));
    let shared = w.line_edge(va, vb, true);
    let mut faces = Vec::new();
    for far in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]] {
        let q = [[1.0, far[1], far[2]], [0.0, far[1], far[2]]];
        let (vc, vd) = ((w.vertex(q[0]), q[0]), (w.vertex(q[1]), q[1]));
        let edges = [
            w.line_edge(vb, vc, true),
            w.line_edge(vc, vd, true),
            w.line_edge(vd, va, true),
        ];
        let mut oes = vec![w.oe(shared, true)];
        oes.extend(edges.iter().map(|&e| w.oe(e, true)));
        let bound = w.bound(&oes, true, true);
        let n = if far[2] == 0.0 {
            [0.0, 0.0, 1.0]
        } else {
            [0.0, -1.0, 0.0]
        };
        let plane = w.plane([0.0; 3], n, [1.0, 0.0, 0.0]);
        faces.push(w.face(&[bound], plane, true));
    }
    let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let e = try_built(&w.file(&[model])).unwrap_err();
    assert_eq!(
        e,
        BuildError::Pending {
            entity: shared,
            waits: Waits::NonManifold
        }
    );
}

#[test]
fn an_edge_of_no_length_is_refused() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    // The first LINE edge made to start and end at one vertex.
    let text = {
        let (head, rest) = w.s.split_once("EDGE_CURVE('',#").unwrap();
        let (first, rest) = rest.split_once(",#").unwrap();
        let (_, rest) = rest.split_once(',').unwrap();
        format!("{head}EDGE_CURVE('',#{first},#{first},{rest}")
    };
    w.s = text;
    let e = try_built(&w.file(&[solid])).unwrap_err();
    assert!(matches!(e, BuildError::Degenerate { .. }), "{e:?}");
}

// ---------------------------------------------------------------- SP2b: quadrics written as other kinds
//
// A cone written with a semi angle of zero never reaches the build: `scx-p21` refuses it as
// `ConeShape`, so the angle-zero route is tested on `geom::surface` (geom.rs tests).

/// A cylinder body (radius 5, axis +z through (1, 2), height 0 to 10) whose side is written as
/// the exact rational B-spline of the cylinder, `bump` added to one control point's x. Its
/// edges and end caps are the analytic ones of [`cylinder`].
fn bspline_cylinder_body(bump: f64) -> (Exchange, u64) {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let truth = Surface::Cylinder(Cylinder::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
    let n = truth
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap())
        .unwrap();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut rows_of_points = Vec::new();
    let mut rows_of_weights = Vec::new();
    for i in 0..rows {
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for j in 0..cols {
            let mut p = n.points().points()[i * cols + j];
            if (i, j) == (2, 1) {
                p[0] += bump;
            }
            pts.push(format!("#{}", w.pt(p)));
            ws.push(real(n.weights().unwrap().points()[i * cols + j]));
        }
        rows_of_points.push(format!("({})", pts.join(",")));
        rows_of_weights.push(format!("({})", ws.join(",")));
    }
    let knots = |a: ParamAxis| {
        let kv = n.knot_vector(a);
        let (k, m): (Vec<f64>, Vec<usize>) = kv.breakpoints().unzip();
        let k: Vec<_> = k.into_iter().map(real).collect();
        let m: Vec<_> = m.iter().map(usize::to_string).collect();
        (kv.degree(), m.join(","), k.join(","))
    };
    let (ud, um, uk) = knots(ParamAxis::U);
    let (vd, vm, vk) = knots(ParamAxis::V);
    let surface = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({ud},{vd},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        rows_of_points.join(","),
        rows_of_weights.join(",")
    ));
    c.surface = surface;
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    (w.file(&[solid]), surface)
}

#[test]
fn a_cylinder_written_as_a_bspline_is_built_as_the_cylinder() {
    let (ex, surface) = bspline_cylinder_body(0.0);
    let b = built(&ex);
    assert_eq!(counts(&b), [2, 2, 3, 3, 2]);
    near(vol(&b), PI * 25.0 * 10.0);
    let [r] = b.recognized.as_slice() else {
        panic!("{:?}", b.recognized)
    };
    assert_eq!(r.surface, surface);
    match &r.built_on {
        Surface::Cylinder(c) => assert!((c.radius().mm() - 5.0).abs() < 1e-9),
        other => panic!("{other:?}"),
    }
    assert!((0.0..1e-9).contains(&r.deviation.mm()), "{:?}", r.deviation);
    assert!(
        b.notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { face, .. } if *face == r.face)),
        "{:?}",
        b.notes
    );
    assert!(b.raised.is_empty());
}

/// A B-spline moved off the cylinder past the stated uncertainty is built as its own net
/// (SP5; the net itself is checked in geom.rs's unit tests), never the cylinder. Its edges,
/// the cylinder's whole circles, then lie off the net (a radian of the cylinder) by up to its
/// diameter. They are fitted, as the pin fits them; the fit fails (the circle's uv jumps), and
/// the build waits for the fitter by name. Were the fit to pass, the edges' gap and their run
/// past the patch would refuse the body, as they refuse it in the pin.
#[test]
fn a_bspline_beyond_coincidence_with_a_cylinder_is_its_net_not_the_cylinder() {
    // The control point moved 0.05 mm against a stated uncertainty of 1e-7.
    let (ex, _) = bspline_cylinder_body(0.05);
    let e = try_built(&ex).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::PcurveFit,
                ..
            }
        ),
        "{e:?}"
    );
    // Moved 1e-9 it is the cylinder, within the stated uncertainty.
    let (ex, _) = bspline_cylinder_body(1e-9);
    let b = built(&ex);
    assert_eq!(b.recognized.len(), 1);
    assert!(b.recognized[0].deviation.mm() <= 1e-7);
}

/// An elliptic tube (semi-axes 7.5 along x and 5 along y about (1, 2), z from 0 to 10) whose
/// side is the exact rational B-spline of that elliptic cylinder, closed round its axis, and
/// bounded by its two rim ellipses with no seam edge (the pin's #22870 family; PF121's
/// `spline_axis_in`): the read joins the rims along the spline's own iso line, and the solid is
/// `pi a b h`. The top rim's vertex is on the bottom's line, or opposite it, when the top rim is
/// split where the seam meets it.
#[test]
fn a_closed_spline_band_with_no_seam_edge_gets_its_iso_line_as_seam() {
    let (a, bb, h) = (7.5, 5.0, 10.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(bb), Sense::Forward).unwrap());
    let turn = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, h).unwrap())
        .unwrap();
    for top_opposite in [false, true] {
        let mut w = W::default();
        let surface = stretched_rational(&mut w, &n, a / bb);
        let rim = |w: &mut W, z: f64, x: f64| {
            let v = w.vertex([1.0 + a * x, 2.0, z]);
            let ax = w.axis([1.0, 2.0, z], [0.0, 0.0, 1.0], [x, 0.0, 0.0]);
            let e = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(bb)));
            w.add(format!("EDGE_CURVE('',#{v},#{v},#{e},.T.)"))
        };
        let eb = rim(&mut w, 0.0, 1.0);
        let et = rim(&mut w, h, if top_opposite { -1.0 } else { 1.0 });
        let (ob, ot) = (w.oe(eb, true), w.oe(et, false));
        let bounds = [w.bound(&[ob], true, true), w.bound(&[ot], false, true)];
        let wall = w.face(&bounds, surface, true);
        let ob = w.oe(eb, false);
        let bottom_bound = w.bound(&[ob], true, true);
        let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let bottom = w.face(&[bottom_bound], bottom_plane, false);
        let ot = w.oe(et, true);
        let top_bound = w.bound(&[ot], true, true);
        let top_plane = w.plane([1.0, 2.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let top = w.face(&[top_bound], top_plane, true);
        let shell = closed_shell(&mut w, &[bottom, wall, top]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert!(s.recognized.is_empty(), "{:?}", s.recognized);
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert_eq!(s.faces.len(), 3);
        // The rims, plus the top's second piece where it is split.
        let pieces = if top_opposite { 3 } else { 2 };
        assert_eq!(s.edges.len(), pieces, "{top_opposite}");
        // The seam is the spline's iso line, the one NURBS curve.
        let seams: Vec<_> = s
            .body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(seams.len(), 1, "{top_opposite}");
        // Placed from the sampled feet: the seam owes the placement's proof.
        let owed = seams[0].accuracy().and_then(|r| r.basis.owed());
        assert_eq!(owed, Some(Owed::SeamWinding), "{top_opposite}");
        near(vol(&s), PI * a * bb * h);
    }
}

/// SP5 (74 §67): the cylinder of `cylinder` (radius 5 about (1, 2), 0 to 10 high) with each
/// circle written as the rational quadratic B-spline of the circle (nine points, closed,
/// from the seam's corner counter-clockwise): each circle edge is its written spline, whole
/// from its one vertex. The cylinder and the caps have charts, so its pcurves are the
/// closed forms through them and nothing is fitted. Truths: the volume `pi r^2 h`, and each
/// spline's pcurve image within the zone of its circle, sampled.
#[test]
fn a_cylinder_with_spline_circles_is_built_on_its_charts() {
    let (o, r, h) = ([1.0, 2.0], 5.0, 10.0);
    let mut w = W::default();
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let corners = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let spline_circle = |w: &mut W, z: f64| {
        let pts: Vec<String> = corners
            .iter()
            .map(|&(x, y)| format!("#{}", w.pt([o[0] + r * x, o[1] + r * y, z])))
            .collect();
        let ws: Vec<String> = (0..9)
            .map(|i| real(if i % 2 == 0 { 1.0 } else { s }))
            .collect();
        w.add(format!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.CIRCULAR_ARC.,.T.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
             REPRESENTATION_ITEM(''))",
            pts.join(","),
            ws.join(",")
        ))
    };
    let p = |z: f64| [o[0] + r, o[1], z];
    let (v0, v1) = (w.vertex(p(0.0)), w.vertex(p(h)));
    let (k0, k1) = (spline_circle(&mut w, 0.0), spline_circle(&mut w, h));
    let circles = [
        w.add(format!("EDGE_CURVE('',#{v0},#{v0},#{k0},.T.)")),
        w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{k1},.T.)")),
    ];
    let seam = w.line_edge((v0, p(0.0)), (v1, p(h)), true);
    let a = w.axis([o[0], o[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let c = Cyl {
        circles,
        seam,
        surface,
    };
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([o[0], o[1], 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([o[0], o[1], h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let b = try_built(&w.file(&[solid])).unwrap();
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    // The radial-order pass (CF2c) decides each circle: its exact pcurve on the cylinder has no
    // finite uv box over the whole turn, so the pass halves the piece (CF2h) until each box is
    // finite. A decided pass has nothing undecided.
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    assert_eq!(counts(&b), [2, 2, 3, 3, 2]);
    near(vol(&b), PI * r * r * h);
    assert!(b.raised.is_empty(), "{:?}", b.raised);
    let zone = Document::default().resolution().zone().mm();
    let mut uses = 0;
    for face in b.body.faces() {
        let sf = face.surface();
        for u in face.uses() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            if !matches!(curve, Curve::Nurbs(_)) {
                continue;
            }
            uses += 1;
            for k in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 64.0;
                let d = (sf.point(pc.point(t)) - curve.point(t)).length();
                assert!(d <= zone, "{d} past {zone}");
            }
        }
    }
    // Each circle in its cap and in the side.
    assert_eq!(uses, 4);
    assert!(
        !b.notes.iter().any(|n| matches!(n, Note::Fitted { .. })),
        "{:?}",
        b.notes
    );
}

/// SP5 (74 §67): a sheet on the saddle `z = x y` over the unit square, written as the
/// bilinear B-spline of its corners (no quadric), bounded by its four sides. The side at
/// `x = 1` is written as a quadratic B-spline of that line whose parameter runs unevenly
/// (its middle point a tenth of the way along), so its pcurve is no uv line and the step-5
/// fitter fits it. Truths: the fitted pcurve's image within the zone of the edge, sampled
/// apart from the fitter's certificate, noted once and proved; the area of the saddle over
/// the square, by the closed form's quadrature.
#[test]
fn an_unevenly_written_side_of_a_saddle_is_fitted_within_the_zone() {
    let mut w = W::default();
    let p: [V; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0],
    ];
    let vs: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let net = [p[0], p[3], p[1], p[2]].map(|q| w.pt(q));
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,\
         (2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
        net[0], net[1], net[2], net[3]
    ));
    let (c0, c1, c2) = (w.pt(p[1]), w.pt([1.0, 0.1, 0.1]), w.pt(p[2]));
    let spline = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{c0},#{c1},#{c2}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"
    ));
    let (v1, v2) = (vs[1].0, vs[2].0);
    let uneven = w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{spline},.T.)"));
    let edges = [
        w.line_edge(vs[0], vs[1], true),
        uneven,
        w.line_edge(vs[2], vs[3], true),
        w.line_edge(vs[3], vs[0], true),
    ];
    let oes: Vec<u64> = edges.iter().map(|&e| w.oe(e, true)).collect();
    let bound = w.bound(&oes, true, true);
    let face = w.face(&[bound], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let b = built(&w.file(&[model]));
    assert_eq!(counts(&b)[2..], [1, 4, 4]);
    assert!(b.raised.is_empty(), "{:?}", b.raised);
    let fitted: Vec<_> = b
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::Fitted {
                edge,
                bound,
                proved,
                ..
            } => Some((*edge, *bound, *proved)),
            _ => None,
        })
        .collect();
    let zone = Document::default().resolution().zone().mm();
    let [(e, bound, true)] = fitted.as_slice() else {
        panic!("{fitted:?}")
    };
    assert_eq!(*e, uneven);
    assert!(*bound <= zone, "{bound}");
    let id = b.edges.iter().find(|&&(ec, _)| ec == uneven).unwrap().1;
    let f = b.body.faces().next().unwrap();
    let u = f.uses().find(|u| u.edge().id() == id).unwrap();
    let (UseGeom::Pcurve { curve: pc, .. }, EdgeShape::Curve { curve, interval }) =
        (u.geom(), u.edge().shape())
    else {
        panic!()
    };
    for k in 0..=256 {
        let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 256.0;
        let d = (f.surface().point(pc.point(t)) - curve.point(t)).length();
        assert!(d <= zone, "{d} past {zone} at {t}");
    }
    // The saddle's area over the unit square: the integral of sqrt(1 + x^2 + y^2).
    let want = {
        let n = 400;
        let h = 1.0 / f64::from(n);
        let mut sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                let (x, y) = ((f64::from(i) + 0.5) * h, (f64::from(j) + 0.5) * h);
                sum += (1.0 + x * x + y * y).sqrt() * h * h;
            }
        }
        sum
    };
    let got = sheet_area(&b);
    assert!((got - want).abs() <= 1e-5, "{got} against {want}");
}

/// SP6 (74 §63): the cylinder of `cylinder`, its side written as `SURFACE_OF_REVOLUTION` of
/// its seam's line about its axis or as `SURFACE_OF_LINEAR_EXTRUSION` of its bottom circle;
/// either sweeps outward (the standard's normal), so the face agrees with it.
fn swept_cylinder(revolved: bool) -> Exchange {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [1.0, 2.0], 5.0, [0.0, 10.0]);
    c.surface = if revolved {
        let (p, d) = (w.pt([6.0, 2.0, 0.0]), w.dir([0.0, 0.0, 1.0]));
        let v = w.add(format!("VECTOR('',#{d},1.)"));
        let line = w.add(format!("LINE('',#{p},#{v})"));
        let (o, z) = (w.pt([1.0, 2.0, 0.0]), w.dir([0.0, 0.0, 1.0]));
        let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
        w.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"))
    } else {
        let k = w.circle([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
        let d = w.dir([0.0, 0.0, 1.0]);
        let v = w.add(format!("VECTOR('',#{d},10.)"));
        w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{k},#{v})"))
    };
    let side_face = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([1.0, 2.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(&mut w, &[bottom, side_face, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.file(&[solid])
}

#[test]
fn a_cylinder_side_swept_by_revolution_or_extrusion_builds_as_the_cylinder() {
    for revolved in [true, false] {
        let s = built(&swept_cylinder(revolved));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{revolved}");
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::Recognized { deviation, .. } if *deviation == 0.0)),
            "{:?}",
            s.notes
        );
        near(vol(&s), PI * 25.0 * 10.0);
    }
}

/// The torus of `a_torus_is_one_face_bounded_by_its_two_seams` written as the revolution of
/// its meridian (whose turn about +z faces out) is the same solid.
#[test]
fn a_torus_swept_by_revolving_its_meridian_builds_as_the_torus() {
    let mut w = W::default();
    let v = w.vertex([12.0, 0.0, 0.0]);
    let equator = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 12.0);
    let meridian = w.circle([10.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
    let eu = w.add(format!("EDGE_CURVE('',#{v},#{v},#{equator},.T.)"));
    let ev = w.add(format!("EDGE_CURVE('',#{v},#{v},#{meridian},.T.)"));
    let ring = [
        w.oe(eu, true),
        w.oe(ev, true),
        w.oe(eu, false),
        w.oe(ev, false),
    ];
    let bound = w.bound(&ring, true, true);
    let (o, z) = (w.pt([0.0; 3]), w.dir([0.0, 0.0, 1.0]));
    let axis = w.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let torus = w.add(format!("SURFACE_OF_REVOLUTION('',#{meridian},#{axis})"));
    let face = w.face(&[bound], torus, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 1, 2, 1]);
    near(vol(&s), 2.0 * PI * PI * 10.0 * 4.0);
}

/// A circle extruded askew sweeps an elliptic cylinder: no quadric the build takes, so the
/// face waits as its kind before any of the body is built.
#[test]
fn a_circle_extruded_askew_waits_as_an_extrusion() {
    let mut w = W::default();
    let mut c = cylinder(&mut w, [0.0, 0.0], 5.0, [0.0, 10.0]);
    let k = w.circle([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0);
    let d = w.dir([0.6, 0.0, 0.8]);
    let v = w.add(format!("VECTOR('',#{d},10.)"));
    c.surface = w.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{k},#{v})"));
    let face = side(&mut w, &c, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let e = try_built(&w.file(&[model])).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::Extrusion,
                ..
            }
        ),
        "{e:?}"
    );
}

// ---- SP4: closing gaps (74 §68) ----

/// The box 10 x 20 x 30 with every face written on edges and vertices of its own, each
/// corner of each face moved in the face's plane by `gap` (a different way each time): the
/// faces close on themselves and not on each other. A solid (`CLOSED_SHELL`) or, with
/// `sheet`, a `SHELL_BASED_SURFACE_MODEL` of an `OPEN_SHELL`; the file states `uncertainty`.
fn gapped_box(gap: f64, uncertainty: f64, sheet: bool) -> Exchange {
    let (lo, hi) = ([0.0; 3], [10.0, 20.0, 30.0]);
    let mut w = W::default();
    let mut faces = Vec::new();
    let mut count = 0usize;
    for a in 0..3 {
        for side in [false, true] {
            let (bx, cx) = ((a + 1) % 3, (a + 2) % 3);
            let bit = |axis: usize| 1usize << axis;
            let base = if side { bit(a) } else { 0 };
            let mut ring = [
                base,
                base | bit(bx),
                base | bit(bx) | bit(cx),
                base | bit(cx),
            ];
            if !side {
                ring.reverse();
            }
            let corner = |i: usize| {
                [
                    if i & 1 == 0 { lo[0] } else { hi[0] },
                    if i & 2 == 0 { lo[1] } else { hi[1] },
                    if i & 4 == 0 { lo[2] } else { hi[2] },
                ]
            };
            let vs: Vec<(u64, V)> = ring
                .iter()
                .enumerate()
                .map(|(k, &i)| {
                    let angle = 0.7 * (count * 4 + k) as f64 + 0.3;
                    let mut at = corner(i);
                    at[bx] += gap * fmath::cos(angle);
                    at[cx] += gap * fmath::sin(angle);
                    (w.vertex(at), at)
                })
                .collect();
            let oes: Vec<u64> = (0..4)
                .map(|k| {
                    let e = w.line_edge(vs[k], vs[(k + 1) % 4], true);
                    w.oe(e, true)
                })
                .collect();
            let bound = w.bound(&oes, true, true);
            let mut normal = [0.0; 3];
            normal[a] = if side { 1.0 } else { -1.0 };
            let mut x = [0.0; 3];
            x[bx] = 1.0;
            let mut center = [0.0; 3];
            for (c, (l, h)) in center.iter_mut().zip(lo.iter().zip(&hi)) {
                *c = 0.5 * (l + h);
            }
            center[a] = if side { hi[a] } else { lo[a] };
            let plane = w.plane(center, normal, x);
            faces.push(w.face(&[bound], plane, true));
            count += 1;
        }
    }
    let item = if sheet {
        let shell = w.add(format!("OPEN_SHELL('',({}))", list(&faces)));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('gapped',(#{shell}))"))
    } else {
        let shell = closed_shell(&mut w, &faces);
        w.add(format!("MANIFOLD_SOLID_BREP('gapped',#{shell})"))
    };
    w.file_in(&[item], uncertainty, false)
}

fn imported(ex: &Exchange, opts: &ReadOptions) -> scx_step::Import {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    import(ex, opts, &mut cx).unwrap()
}

/// A solid whose faces miss each other by less than the file's uncertainty is refused as
/// written, and is a closed, checked body with the box's volume when gaps are closed.
#[test]
fn a_solid_with_small_edge_gaps_is_closed_by_close_gaps() {
    let (gap, area) = (1e-3, 2.0 * (200.0 + 300.0 + 600.0));
    let ex = gapped_box(gap, 0.01, false);
    // As written: every edge has one fin, the shell is not closed.
    let off = imported(&ex, &ReadOptions::default());
    assert!(off.built.is_empty());
    assert!(
        matches!(off.unbuilt[0].why, BuildError::Unfinished(_)),
        "{:?}",
        off.unbuilt
    );
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.unbuilt.is_empty(), "{:?}", on.unbuilt);
    let s = &on.built[0];
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(
        s.findings.undecided.is_empty(),
        "{:?}",
        s.findings.undecided
    );
    assert_eq!(s.findings.class, Class::Solid);
    assert_eq!(counts(s), [2, 2, 6, 12, 8]);
    assert_eq!(s.faces.len(), 6);
    for e in s.body.edges() {
        assert_eq!(e.uses().count(), 2);
    }
    let report = s.stitch.as_ref().unwrap();
    assert_eq!(report.joined.len(), 12, "{report:?}");
    assert_eq!(report.identified.len(), 8, "{report:?}");
    assert!(report.left.is_empty(), "{report:?}");
    // The maps follow the stitch: the file wrote each face its own 4 edges and 4 vertices
    // (24 of each), and the box has 12 edges each of two faces' copies, 8 vertices each of
    // three faces'. No file entity is lost, none is listed twice, and every result entity
    // is reached.
    let once = |m: Vec<(u64, u64)>| {
        let mut entities: Vec<u64> = m.iter().map(|p| p.0).collect();
        entities.sort_unstable();
        entities.dedup();
        entities.len() == m.len()
    };
    let edges: Vec<_> = s
        .edges
        .iter()
        .map(|&(e, id)| (e, id.index() as u64))
        .collect();
    let vertices: Vec<_> = s
        .vertices
        .iter()
        .map(|&(e, id)| (e, id.index() as u64))
        .collect();
    assert_eq!((edges.len(), vertices.len()), (24, 24));
    assert!(once(edges) && once(vertices));
    for e in s.body.edges() {
        assert_eq!(s.edges.iter().filter(|p| p.1 == e.id()).count(), 2);
    }
    for v in s.body.vertices() {
        assert_eq!(s.vertices.iter().filter(|p| p.1 == v.id()).count(), 3);
    }
    // The box's volume, to the reach of the moved corners.
    assert!((vol(s) - 6000.0).abs() <= 3.0 * gap * area, "{}", vol(s));
}

/// Corners further apart than the allowance are not joined: the solid is refused with the
/// stitch's typed cause, and as written it is refused too.
#[test]
fn a_gap_past_the_allowance_is_refused_with_a_typed_error() {
    // Corners 0.03 mm off, so the same corner of two faces is up to 0.06 apart: past 0.01.
    let ex = gapped_box(0.03, 0.01, false);
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.built.is_empty());
    let why = &on.unbuilt[0].why;
    assert!(
        matches!(why, BuildError::Stitch(_)),
        "{why:?} ({})",
        why.name()
    );
    assert_eq!(why.kind(), scx_num::error::ErrorKind::Refused);
    assert_eq!(why.name(), "not_solid");
    let off = imported(&ex, &ReadOptions::default());
    assert!(matches!(off.unbuilt[0].why, BuildError::Unfinished(_)));
}

/// A solid that closes as written is built exactly as without the option: no stitch runs.
#[test]
fn close_gaps_leaves_a_closed_solid_as_written() {
    let ex = cube(BoxStyle::default());
    let r = read(&ex, &ReadOptions::default().closing_gaps()).unwrap();
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let on = build_closing_gaps(&ex, &r.bodies[0], &mut cx).unwrap();
    let off = build(&ex, &r.bodies[0], &mut cx).unwrap();
    assert!(on.stitch.is_none());
    assert_eq!(counts(&on), counts(&off));
    assert_eq!(on.faces, off.faces);
    assert_eq!(on.edges, off.edges);
    assert_eq!(on.vertices, off.vertices);
    assert_eq!(vol(&on), vol(&off));
}

/// A sheet model of the gapped faces is sewn too: one sheet of six faces, no open edge.
#[test]
fn a_sheet_with_small_edge_gaps_is_sewn_by_close_gaps() {
    let ex = gapped_box(1e-3, 0.01, true);
    let off = imported(&ex, &ReadOptions::default());
    // As written, one shell of six faces that do not meet is not a shell.
    assert!(matches!(off.unbuilt[0].why, BuildError::Unfinished(_)));
    let on = imported(&ex, &ReadOptions::default().closing_gaps());
    assert!(on.unbuilt.is_empty(), "{:?}", on.unbuilt);
    let s = &on.built[0];
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(s)[2..], [6, 12, 8]);
    assert!(s.body.edges().all(|e| e.fins().len() == 2));
    assert!(s.stitch.as_ref().unwrap().left.is_empty());
    assert!((sheet_area(s) - 2200.0).abs() <= 0.1);
}

/// The cube whose first edge starts at a twin of its first corner: as written the loops
/// through it do not close. Within the allowance the option joins the twin to its corner;
/// 1 mm off it does not, and that face's loop does not close in uv (the pin refuses the body
/// too: its loop is not connected).
#[test]
fn a_vertex_written_twice_is_joined_by_close_gaps_within_the_allowance() {
    let close = ReadOptions::default().closing_gaps();
    for off in [0.0, 5e-6] {
        let ex = cube(BoxStyle {
            dup_vertex: Some(off),
            ..Default::default()
        });
        let on = imported(&ex, &close);
        assert!(on.unbuilt.is_empty(), "{off}: {:?}", on.unbuilt);
        let s = &on.built[0];
        assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
        assert_eq!(counts(s), [2, 2, 6, 12, 8]);
        // The box's volume, to the reach of the moved corner over the surface area.
        assert!((vol(s) - 6000.0).abs() <= 1e-6 + off * 2200.0, "{}", vol(s));
    }
    let ex = cube(BoxStyle {
        dup_vertex: Some(1.0),
        ..Default::default()
    });
    let on = imported(&ex, &close);
    assert!(on.built.is_empty());
    assert!(
        matches!(
            on.unbuilt[0].why,
            BuildError::Pcurve {
                cause: PcurveWriteError::LoopOpen { .. },
                ..
            }
        ),
        "{:?}",
        on.unbuilt
    );
}

/// `n` written as a `RATIONAL_B_SPLINE_SURFACE`, its control points stretched by `sx` along x
/// about x = 1 (an affine image of a rational B-spline is the rational B-spline of its
/// points, so the surface is exactly the stretched one).
fn stretched_rational(w: &mut W, n: &scx_nurbs_surface::NurbsSurface<3>, sx: f64) -> u64 {
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut rows_of_points = Vec::new();
    let mut rows_of_weights = Vec::new();
    for i in 0..rows {
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for j in 0..cols {
            let mut p = n.points().points()[i * cols + j];
            p[0] = 1.0 + (p[0] - 1.0) * sx;
            pts.push(format!("#{}", w.pt(p)));
            ws.push(real(n.weights().unwrap().points()[i * cols + j]));
        }
        rows_of_points.push(format!("({})", pts.join(",")));
        rows_of_weights.push(format!("({})", ws.join(",")));
    }
    let knots = |ax: ParamAxis| {
        let kv = n.knot_vector(ax);
        let (k, m): (Vec<f64>, Vec<usize>) = kv.breakpoints().unzip();
        let k: Vec<_> = k.into_iter().map(real).collect();
        let m: Vec<_> = m.iter().map(usize::to_string).collect();
        (kv.degree(), m.join(","), k.join(","))
    };
    let (ud, um, uk) = knots(ParamAxis::U);
    let (vd, vm, vk) = knots(ParamAxis::V);
    w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE({ud},{vd},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))REPRESENTATION_ITEM('')SURFACE())",
        rows_of_points.join(","),
        rows_of_weights.join(",")
    ))
}

/// The upper half of an ellipsoid (semi-axes 7.5 along x, 5 along y and z about (1, 2, 0))
/// whose dome is the exact rational B-spline of the stretched half sphere, closed round its
/// axis with its top row one point, bounded by its rim ellipse alone: no seam edge and no
/// `VERTEX_LOOP` at the top (the pin's `spline_axis_in` pole). The read runs a seam from the
/// rim's vertex up the spline's iso line to the pole, and the solid is `2/3 pi a b c`.
#[test]
fn a_closed_spline_dome_with_no_seam_edge_gets_a_seam_to_its_pole() {
    let (a, r) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    // u a turn, v from the equator (0.5) to the north pole (1).
    let n = ball
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let dome = stretched_rational(&mut w, &n, a / r);
    let v = w.vertex([1.0 + a, 2.0, 0.0]);
    let ax = w.axis([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let e = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(r)));
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{e},.T.)"));
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], true, true);
    let top = w.face(&[bound], dome, true);
    let o = w.oe(rim, false);
    let bound = w.bound(&[o], true, true);
    let plane = w.plane([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let base = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[base, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.recognized.is_empty(), "{:?}", s.recognized);
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    let seams: Vec<_> = s
        .body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .collect();
    assert_eq!(seams.len(), 1);
    // Placed from the sampled feet: the seam owes the placement's proof.
    let owed = seams[0].accuracy().and_then(|r| r.basis.owed());
    assert_eq!(owed, Some(Owed::SeamWinding));
    near(vol(&s), 2.0 / 3.0 * PI * a * r * r);
}

/// A patch of the elliptic tube of [`stretched_rational`] (semi-axes 7.5 along x and 5 along
/// y about (1, 2)), written as its exact rational B-spline over the angles `0..turn` (a turn
/// for the closed tube, half a turn for an open half), between the angles `t0` and `t1` and
/// the heights 2 and 8: two arcs of its ellipses and two of its straight lines, alone as a
/// sheet.
fn elliptic_patch(turn: f64, t0: f64, t1: f64) -> Exchange {
    let (a, bb) = (7.5, 5.0);
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(bb), Sense::Forward).unwrap());
    let whole = round.domain().u.period().unwrap();
    let n = round
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, whole * turn, 10.0).unwrap())
        .unwrap();
    let mut w = W::default();
    let surface = stretched_rational(&mut w, &n, a / bb);
    let at = |t: f64, z: f64| [1.0 + a * fmath::cos(t), 2.0 + bb * fmath::sin(t), z];
    let [p00, p10, p11, p01] = [at(t0, 2.0), at(t1, 2.0), at(t1, 8.0), at(t0, 8.0)];
    let [v00, v10, v11, v01] = [p00, p10, p11, p01].map(|p| w.vertex(p));
    let arc = |w: &mut W, z: f64, s: u64, e: u64| {
        let ax = w.axis([1.0, 2.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let el = w.add(format!("ELLIPSE('',#{ax},{},{})", real(a), real(bb)));
        w.add(format!("EDGE_CURVE('',#{s},#{e},#{el},.T.)"))
    };
    let bottom = arc(&mut w, 2.0, v00, v10);
    let top = arc(&mut w, 8.0, v01, v11);
    let right = w.line_edge((v10, p10), (v11, p11), true);
    let left = w.line_edge((v00, p00), (v01, p01), true);
    let oes = [
        w.oe(bottom, true),
        w.oe(right, true),
        w.oe(top, false),
        w.oe(left, false),
    ];
    let bx = w.bound(&oes, true, true);
    let face = w.face(&[bx], surface, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let item = w.add(format!("SHELL_BASED_SURFACE_MODEL('patch',(#{shell}))"));
    w.file(&[item])
}

/// The pin's `reseam` (`reseamed`, `gap_middle_of`): a face lying across a closed spline's
/// seam with no seam edge. The pin moves the patch's start into the widest gap its boundary
/// leaves; scx lifts the loop across the period as it is, so the face is built on the patch
/// as written, with the area of the same patch lying away from the seam (the ellipse's
/// mirror image across its minor axis).
#[test]
fn a_patch_across_a_closed_splines_seam_is_built_as_one_away_from_it() {
    let across = built(&elliptic_patch(1.0, -PI / 6.0, PI / 6.0));
    let away = built(&elliptic_patch(1.0, 5.0 * PI / 6.0, 7.0 * PI / 6.0));
    assert_eq!(across.faces.len(), 1);
    let (x, y) = (sheet_area(&across), sheet_area(&away));
    assert!((x - y).abs() < 1e-9 * y, "{x} against {y}");
}

/// The pin's `extend` (`extended`, `MAX_EXTENSION`): a face whose edges run a little past
/// its spline patch's knot range (the open half tube, the face from just before its start, or
/// to just past its end) is built on the patch continued by its end pieces, with a note,
/// and has the area of the same patch on the closed tube, which reaches it. Past five percent
/// of the end span (a quarter turn) the patch is not continued and the face is refused, as
/// the pin's record refuses a pcurve past the knot range.
#[test]
fn a_spline_patch_short_of_its_edges_is_continued_to_them() {
    for (t0, t1) in [(-0.001, 0.4), (-0.05, 0.4), (PI - 0.4, PI + 0.01)] {
        let s = built(&elliptic_patch(0.5, t0, t1));
        let truth = sheet_area(&built(&elliptic_patch(1.0, t0, t1)));
        let x = sheet_area(&s);
        assert!(
            (x - truth).abs() < 1e-9 * truth,
            "{t0} {t1}: {x} against {truth}"
        );
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::PatchContinued { .. })),
            "{t0} {t1}: {:?}",
            s.notes
        );
    }
    let on = built(&elliptic_patch(0.5, 0.0, 0.4));
    assert!(
        !on.notes
            .iter()
            .any(|n| matches!(n, Note::PatchContinued { .. }))
    );
    let past = try_built(&elliptic_patch(0.5, -0.1, 0.4)).unwrap_err();
    assert!(matches!(past, BuildError::PastPatch { .. }), "{past:?}");
}
