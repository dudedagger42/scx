// Written for solidcorex. Apache-2.0.
//! The analytic build on cases the pin's topology and assembly tests pose, judged against
//! closed forms (research 81 §27, TP-step-a): a cylinder under an uncertainty wider than its
//! radius, a line whose parameter scale is huge, two nested loops of nearly one size, a dome
//! and a rod's cap on spheres of every frame, faces the read seams (bands, caps, poles and
//! apexes reached by a `VERTEX_LOOP`), `ORIENTED_FACE`s in a shell, the kinds and shapes the
//! build still waits on or refuses, and a file hostile at each reference. The files are written
//! here entity by entity.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    dead_code
)]

use std::f64::consts::{PI, TAU};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::{Exchange, parse};
use scx_step::{BuildError, Built, Note, ReadOptions, SolidOrSheet, Waits, build, import, read};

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
    /// The body of entity `id` as written (after `#id=`, without the `;`).
    fn text(&self, id: u64) -> String {
        let tag = format!("#{id}=");
        self.s
            .lines()
            .find_map(|l| l.strip_prefix(tag.as_str()))
            .map(|b| b.trim_end_matches(';').to_string())
            .unwrap_or_default()
    }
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

/// The cylinder body: radius `r`, height `h`, about (0, 0), its end caps on planes.
fn cylinder_body(w: &mut W, r: f64, h: f64) -> u64 {
    let c = cylinder(w, [0.0, 0.0], r, [0.0, h]);
    let side_face = side(w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(c.circles[1], true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(w, &[bottom, side_face, top]);
    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
}

/// A uncertainty wider than the whole part is the file's own statement: a cylinder 0.05 mm in
/// radius and 0.1 mm tall under an uncertainty of 0.01 and of 0.005 mm is still that
/// cylinder, with the volume of its closed form, never a prism or a body the accuracy swallows.
#[test]
fn a_small_cylinder_under_a_coarse_uncertainty_keeps_its_volume() {
    for uncertainty in [0.01, 0.005, 1e-7] {
        let mut w = W::default();
        let solid = cylinder_body(&mut w, 0.05, 0.1);
        let ex = w.file_in(&[solid], uncertainty, false);
        let s = try_built(&ex).unwrap_or_else(|e| panic!("{uncertainty}: {e} ({})", e.name()));
        assert_eq!(counts(&s), [2, 2, 3, 3, 2], "{uncertainty}");
        let want = PI * 0.05 * 0.05 * 0.1;
        assert!(
            (vol(&s) - want).abs() < 1e-9 * want,
            "{uncertainty}: {} against {want}",
            vol(&s)
        );
    }
}

/// A quarter of a cylinder 0.05 mm in radius, a sheet 1 mm long, under an uncertainty of 0.1 mm,
/// twice its radius: its area is the quarter turn times radius times length.
#[test]
fn a_round_thinner_than_the_uncertainty_is_still_its_area() {
    let r = 0.05;
    let mut w = W::default();
    let (p0, p1, p2, p3) = ([r, 0.0, 0.0], [r, 1.0, 0.0], [0.0, 1.0, r], [0.0, 0.0, r]);
    let v: Vec<u64> = [p0, p1, p2, p3].iter().map(|&p| w.vertex(p)).collect();
    // The cylinder's frame: axis -y, angle 0 on +x, a quarter turn on +z.
    let (axis, x) = ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let along = w.line_edge((v[0], p0), (v[1], p1), true);
    let k1 = w.circle([0.0, 1.0, 0.0], axis, x, r);
    let far = w.add(format!("EDGE_CURVE('',#{},#{},#{k1},.T.)", v[1], v[2]));
    let back = w.line_edge((v[2], p2), (v[3], p3), true);
    let k0 = w.circle([0.0; 3], axis, x, r);
    let near_arc = w.add(format!("EDGE_CURVE('',#{},#{},#{k0},.T.)", v[0], v[3]));
    let a = w.axis([0.0; 3], axis, x);
    let cylinder = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let uses = [
        w.oe(along, true),
        w.oe(far, true),
        w.oe(back, true),
        w.oe(near_arc, false),
    ];
    let bound = w.bound(&uses, true, true);
    let face = w.face(&[bound], cylinder, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    let s = try_built(&w.file_in(&[model], 0.1, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&s), [1, 1, 1, 4, 4]);
    let want = 0.5 * PI * r * 1.0;
    assert!(
        (sheet_area(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        sheet_area(&s)
    );
}

/// A line's parameter scale is the file's own number: the same cube written with every
/// `VECTOR` of magnitude 1, 1e8 and 1e-8 is one and the same body, since an edge is bounded
/// by its vertices. A magnitude of 1e13 is past the reader's bound on a number (1e9): the file
/// is refused at the read with a typed cause, not built on a curve no edge can use.
#[test]
fn a_line_edge_does_not_depend_on_its_parameter_scale() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    let items = [solid];
    let rep = w.rep(&items, 1e-7, false);
    let _ = rep;
    let text = w.s.clone();
    let mut first: Option<String> = None;
    for magnitude in ["1.", "1.E8", "1.E-8"] {
        let scaled: String = text
            .lines()
            .map(|l| {
                if l.contains("=VECTOR(") {
                    l.replacen(",1.);", &format!(",{magnitude});"), 1)
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(magnitude == "1." || scaled != text, "the edit applied");
        let s = built(&exchange(&format!("{scaled}\n")));
        assert_eq!(counts(&s), [2, 2, 6, 12, 8], "{magnitude}");
        near(vol(&s), 6000.0);
        let shape = format!("{:?}", s.body);
        match &first {
            None => first = Some(shape),
            Some(f) => assert_eq!(&shape, f, "{magnitude}"),
        }
    }
    let huge = text
        .lines()
        .map(|l| {
            if l.contains("=VECTOR(") {
                l.replacen(",1.);", ",1.E13);", 1)
            } else {
                l.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let ex = exchange(&format!("{huge}\n"));
    assert!(try_built(&ex).is_err());
}

/// A tube whose two circles are 0.05 mm apart at a radius of 1550 mm, with every bound
/// written `FACE_BOUND` and the hole first: no bound is marked outer, so the outer loop is the
/// one whose region alone is bounded, however near in size the two are. The volume is the
/// annulus times the height.
#[test]
fn nested_loops_of_nearly_one_size_are_told_apart_without_a_mark() {
    let (ro, ri, h) = (1550.0, 1549.95, 10.0);
    let mut w = W::default();
    let outer = cylinder(&mut w, [0.0, 0.0], ro, [0.0, h]);
    let inner = cylinder(&mut w, [0.0, 0.0], ri, [0.0, h]);
    let wall_out = side(&mut w, &outer, true);
    let wall_in = side(&mut w, &inner, false);
    // Top (normal +z): the outer circle counter-clockwise, the hole clockwise.
    let (o_top, i_top) = (w.oe(outer.circles[1], true), w.oe(inner.circles[1], false));
    let (b_hole, b_out) = (
        w.bound(&[i_top], false, true),
        w.bound(&[o_top], false, true),
    );
    let top_plane = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[b_hole, b_out], top_plane, true);
    // Bottom (normal -z, from a +z plane with same_sense false).
    let (o_bot, i_bot) = (w.oe(outer.circles[0], false), w.oe(inner.circles[0], true));
    let (b_hole, b_out) = (
        w.bound(&[i_bot], false, true),
        w.bound(&[o_bot], false, true),
    );
    let bottom_plane = w.plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[b_hole, b_out], bottom_plane, false);
    let shell = closed_shell(&mut w, &[top, bottom, wall_out, wall_in]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(counts(&s), [2, 2, 4, 6, 4]);
    let want = PI * (ro * ro - ri * ri) * h;
    assert!(
        (vol(&s) - want).abs() < 1e-7 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// A rod 25 mm long capped by a half sphere, and a cylinder capped by a dome: the cap's rim is
/// a great circle, so it runs through both poles of the sphere when the sphere's axis lies in
/// the rim's plane. Whatever the sphere's axis and reference direction, the solid is the rod
/// plus half a ball: `pi r^2 h + 2/3 pi r^3` in volume and `2 pi r h + 3 pi r^2` in area.
fn capped_rod(r: f64, h: f64, cap_axis: V, cap_ref: V) -> Exchange {
    capped_rod_with(r, h, cap_axis, cap_ref, false)
}

/// [`capped_rod`], the cap also bounded by a `VERTEX_LOOP` at its sphere's pole on the dome's
/// side (`pole_loop`; the sphere's axis then runs along the rod).
fn capped_rod_with(r: f64, h: f64, cap_axis: V, cap_ref: V, pole_loop: bool) -> Exchange {
    let x = [1.0, 0.0, 0.0];
    let mut w = W::default();
    let (vb, vt) = (w.vertex([0.0, 0.0, r]), w.vertex([h, 0.0, r]));
    let kb = w.circle([0.0; 3], x, [0.0, 0.0, 1.0], r);
    let kt = w.circle([h, 0.0, 0.0], x, [0.0, 0.0, 1.0], r);
    let bottom = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let top = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let seam = w.line_edge((vb, [0.0, 0.0, r]), (vt, [h, 0.0, r]), true);
    let a = w.axis([0.0; 3], x, [0.0, 0.0, 1.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let uses = [
        w.oe(bottom, true),
        w.oe(seam, true),
        w.oe(top, false),
        w.oe(seam, false),
    ];
    let bx = w.bound(&uses, true, true);
    let wall = w.face(&[bx], cyl, true);
    let plane = w.plane([0.0; 3], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let o = w.oe(bottom, false);
    let bx = w.bound(&[o], true, true);
    let base = w.face(&[bx], plane, true);
    let a = w.axis([h, 0.0, 0.0], cap_axis, cap_ref);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},{})", real(r)));
    let o = w.oe(top, true);
    let bx = w.bound(&[o], true, true);
    let cap = if pole_loop {
        let at = [h + r, 0.0, 0.0];
        let pole = w.vertex(at);
        let vl = w.add(format!("VERTEX_LOOP('',#{pole})"));
        let point = w.add(format!("FACE_BOUND('',#{vl},.T.)"));
        w.face(&[bx, point], sphere, true)
    } else {
        w.face(&[bx], sphere, true)
    };
    let shell = closed_shell(&mut w, &[wall, base, cap]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('rod',#{shell})"));
    w.file(&[solid])
}

fn check_cap(axis: V, reference: V) -> Result<(), String> {
    check_rod(&capped_rod(1.0, 25.0, axis, reference), axis, reference)
}

fn check_rod(ex: &Exchange, axis: V, reference: V) -> Result<(), String> {
    let (r, h) = (1.0, 25.0);
    let want_v = PI * r * r * h + 2.0 / 3.0 * PI * r * r * r;
    let want_a = 2.0 * PI * r * h + 3.0 * PI * r * r;
    let s = try_built(ex).map_err(|e| format!("{axis:?} {reference:?}: {e} ({})", e.name()))?;
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(s.findings.list.is_empty(), "{:?}", s.findings.list);
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    assert!(
        (vol(&s) - want_v).abs() < 1e-6 * want_v,
        "{axis:?} {reference:?}: {} against {want_v}",
        vol(&s)
    );
    assert!(
        (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
        "{axis:?} {reference:?}: {} against {want_a}",
        sheet_area(&s)
    );
    Ok(())
}

/// The sphere's axis along the rod: the rim is the sphere's equator and clears both poles, and
/// the cap's one loop winds round the sphere's axis with no seam edge in the file (ISO
/// 10303-42 asks for none). The read adds a meridian from the rim's vertex to the pole on the
/// dome's side, and the solid is the rod plus half a ball in each frame, the dome north or
/// south of the sphere's equator.
#[test]
fn a_half_sphere_cap_whose_rim_clears_the_poles_is_half_a_ball() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let mx = [-1.0, 0.0, 0.0];
    for (axis, reference) in [(x, z), (x, y), (mx, z), (mx, y), (x, [0.0, -0.6, 0.8])] {
        check_cap(axis, reference).unwrap();
    }
}

/// The cap bounded by its rim and a `VERTEX_LOOP` at its sphere's pole (an exporter's way of
/// saying the face reaches the pole): the seam runs from the rim to the loop's vertex, and the
/// solid is the rod plus half a ball.
#[test]
fn a_half_sphere_cap_with_a_vertex_loop_at_its_pole_is_half_a_ball() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    for (axis, reference) in [(x, z), (x, y)] {
        check_rod(
            &capped_rod_with(1.0, 25.0, axis, reference, true),
            axis,
            reference,
        )
        .unwrap();
    }
}

/// The sphere's axis across the rod: the rim is a great circle through both poles. The read
/// splits the rim at the poles it crosses (in the wall too, which shares it), and the solid
/// is the rod plus half a ball in each frame.
#[test]
fn a_half_sphere_cap_is_half_a_ball_when_its_rim_runs_through_both_poles() {
    let (x, z, y) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    for (axis, reference) in [(z, x), (y, x), (z, y), ([0.0, -0.6, 0.8], x)] {
        check_cap(axis, reference).unwrap();
    }
}

/// A sphere bounded by two `VERTEX_LOOP`s at its poles: the read gives it a meridian from
/// pole to pole through the loops' vertices, and the ball is `4/3 pi r^3` in volume and
/// `4 pi r^2` in area, in either sense of the face.
#[test]
fn a_ball_bounded_by_vertex_loops_at_its_poles_is_a_ball() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
        let (n, s_) = (w.vertex([0.0, 0.0, 5.0]), w.vertex([0.0, 0.0, -5.0]));
        let (ln, ls) = (
            w.add(format!("VERTEX_LOOP('',#{n})")),
            w.add(format!("VERTEX_LOOP('',#{s_})")),
        );
        let (bn, bs) = (
            w.add(format!("FACE_OUTER_BOUND('',#{ln},.T.)")),
            w.add(format!("FACE_BOUND('',#{ls},.T.)")),
        );
        let face = w.face(&[bn, bs], sphere, same_sense);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s = built(&w.file(&[solid]));
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 1, 2]);
        assert!(s.edges.is_empty(), "{:?}", s.edges);
        near(vol(&s), 4.0 / 3.0 * PI * 125.0);
        near(sheet_area(&s), 4.0 * PI * 25.0);
    }
}

/// A `VERTEX_LOOP` at a point of a sphere that is not a pole: no seam the read adds reaches
/// it, so the face waits by name.
#[test]
fn a_vertex_loop_off_the_poles_waits() {
    let mut w = W::default();
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"));
    let p = w.vertex([5.0, 0.0, 0.0]);
    let lp = w.add(format!("VERTEX_LOOP('',#{p})"));
    let bp = w.add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
    let face = w.face(&[bp], sphere, true);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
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

/// A cylinder radius 3, height 5, about `z`, whose side is bounded by its two rim circles and
/// no seam: the bottom rim's vertex at angle 0, the top's at `top_angle`. The seam runs from
/// the bottom vertex up the ruling; where the top has no vertex there, the top circle is split
/// where the ruling meets it.
fn band(w: &mut W, top_angle: f64, outward: bool) -> u64 {
    let (r, h) = (3.0, 5.0);
    let (c, s) = (fmath::cos(top_angle), fmath::sin(top_angle));
    let (vb, vt) = (w.vertex([r, 0.0, 0.0]), w.vertex([r * c, r * s, h]));
    let z = [0.0, 0.0, 1.0];
    let kb = w.circle([0.0; 3], z, [1.0, 0.0, 0.0], r);
    let kt = w.circle([0.0, 0.0, h], z, [c, s, 0.0], r);
    let eb = w.add(format!("EDGE_CURVE('',#{vb},#{vb},#{kb},.T.)"));
    let et = w.add(format!("EDGE_CURVE('',#{vt},#{vt},#{kt},.T.)"));
    let a = w.axis([0.0; 3], z, [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let (b, t) = (w.oe(eb, outward), w.oe(et, !outward));
    let (bound_b, bound_t) = (w.bound(&[b], true, true), w.bound(&[t], false, true));
    let wall = w.face(&[bound_b, bound_t], surface, outward);
    let ob = w.oe(eb, false);
    let bottom_bound = w.bound(&[ob], true, true);
    let bottom_plane = w.plane([0.0; 3], z, [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bottom_bound], bottom_plane, false);
    let ot = w.oe(et, true);
    let top_bound = w.bound(&[ot], true, true);
    let top_plane = w.plane([0.0, 0.0, h], z, [1.0, 0.0, 0.0]);
    let top = w.face(&[top_bound], top_plane, true);
    let shell = closed_shell(w, &[bottom, wall, top]);
    w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"))
}

/// A band round its axis with no seam edge: the read joins its two rims by a ruling, and
/// the cylinder is `pi r^2 h` in volume and `2 pi r (r + h)` in area, with its rims' vertices
/// on one ruling or apart (the top rim then split where the seam meets it), and with the
/// side's normal written either way.
#[test]
fn a_band_round_its_axis_with_no_seam_edge_is_its_cylinder() {
    for (top_angle, outward) in [(0.0, true), (0.0, false), (PI / 2.0, true), (2.0, false)] {
        let mut w = W::default();
        let solid = band(&mut w, top_angle, outward);
        let s = built(&w.file(&[solid]));
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        // The file's three faces and two edges (a split rim lists both pieces).
        assert_eq!(s.faces.len(), 3);
        let pieces = if top_angle == 0.0 { 2 } else { 3 };
        assert_eq!(s.edges.len(), pieces, "{top_angle}");
        near(vol(&s), PI * 9.0 * 5.0);
        near(sheet_area(&s), 2.0 * PI * 3.0 * 8.0);
    }
}

/// A wall of radius 5 from z 0 to 10 about z with no seam edge, its rims one closed edge
/// each, and `windows` through it, each by its corners (angle in degrees, unwrapped, and
/// height), its sides rulings and arcs about z: an open shell of one face (pin
/// `topology_tests::wall_file`).
fn wall_with_windows(windows: &[&[(f64, f64)]]) -> Exchange {
    let (radius, deg) = (5.0, PI / 180.0);
    let at = |angle: f64, z: f64| {
        [
            radius * fmath::cos(angle * deg),
            radius * fmath::sin(angle * deg),
            z,
        ]
    };
    let mut w = W::default();
    let foot = ring_edge(&mut w, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
    let top = ring_edge(
        &mut w,
        [0.0, 0.0, 10.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        radius,
    );
    // Outward: the foot runs +u, the top -u.
    let (f, t) = (w.oe(foot, true), w.oe(top, false));
    let mut bounds = vec![w.bound(&[f], true, true), w.bound(&[t], false, true)];
    for corners in windows {
        let vs: Vec<u64> = corners.iter().map(|&(a, z)| w.vertex(at(a, z))).collect();
        let mut oes = Vec::new();
        for i in 0..corners.len() {
            let j = (i + 1) % corners.len();
            let ((a0, z0), (a1, z1)) = (corners[i], corners[j]);
            let oe = if a0 == a1 {
                let e = w.line_edge((vs[i], at(a0, z0)), (vs[j], at(a1, z1)), true);
                w.oe(e, true)
            } else {
                // An arc about z, counter-clockwise from the lower angle.
                let (lo, hi) = if a0 < a1 { (i, j) } else { (j, i) };
                let k = w.circle([0.0, 0.0, z0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], radius);
                let e = w.add(format!("EDGE_CURVE('',#{},#{},#{k},.T.)", vs[lo], vs[hi]));
                w.oe(e, a0 < a1)
            };
            oes.push(oe);
        }
        bounds.push(w.bound(&oes, false, true));
    }
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(radius)));
    let face = w.face(&bounds, surface, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('windows',(#{open}))"));
    w.file(&[model])
}

/// [`wall_with_windows`]'s wall, built as a sheet: its area is the wall's `2 pi r h` less
/// each window's `r (a1 - a0) (z1 - z0)` (`cut`, each window's angles in degrees and heights).
#[track_caller]
fn wall_built(windows: &[&[(f64, f64)]], cut: &[([f64; 2], [f64; 2])]) -> Built {
    let s = built(&wall_with_windows(windows));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let holes: f64 = cut
        .iter()
        .map(|([a0, a1], [z0, z1])| 5.0 * (a1 - a0) * PI / 180.0 * (z1 - z0))
        .sum();
    near(sheet_area(&s), 2.0 * PI * 5.0 * 10.0 - holes);
    s
}

/// Pin #25089 (`a_band_whose_windows_together_cover_every_angle_gets_its_seam_through_one`):
/// two windows overlapping in angle, one from -100 to 100 degrees at z 2 to 4, one from 80 to
/// 280 at z 6 to 8, so no ruling from rim to rim misses both. The seam runs along a ruling
/// through one window: from the foot up to it, and on from its top to the rim. The foot, the
/// top and the window's two arcs are split, and two seam edges are added: 2 + 2 + 6 + 4 + 2
/// edges and 2 + 2 + 8 + 2 vertices, the pin's counts. Truth: the area less the windows.
#[test]
fn a_band_whose_windows_together_cover_every_angle_gets_its_seam_through_one() {
    let low: &[(f64, f64)] = &[(-100.0, 2.0), (-100.0, 4.0), (100.0, 4.0), (100.0, 2.0)];
    let high: &[(f64, f64)] = &[(80.0, 6.0), (80.0, 8.0), (280.0, 8.0), (280.0, 6.0)];
    let s = wall_built(
        &[low, high],
        &[([-100.0, 100.0], [2.0, 4.0]), ([80.0, 280.0], [6.0, 8.0])],
    );
    assert_eq!(counts(&s), [1, 1, 1, 2 + 2 + 6 + 4 + 2, 2 + 2 + 8 + 2]);
}

/// Pin #25089 (`a_band_seam_never_crosses_one_window_twice`): a window shaped like a C opening
/// east, two bars from 210 round to 510 degrees at z 2 to 3 and 6 to 7 joined by its back
/// from 210 to 240, and a small window from 140 to 220 at z 8 to 9 over the C's gap. A ruling
/// through both bars would join the C to itself and cut the face in two, so the seam goes
/// through the C's back or the small window. Truth: the area less the windows.
#[test]
fn a_band_seam_never_crosses_one_window_twice() {
    let c: &[(f64, f64)] = &[
        (210.0, 2.0),
        (210.0, 7.0),
        (510.0, 7.0),
        (510.0, 6.0),
        (240.0, 6.0),
        (240.0, 3.0),
        (510.0, 3.0),
        (510.0, 2.0),
    ];
    let small: &[(f64, f64)] = &[(140.0, 8.0), (140.0, 9.0), (220.0, 9.0), (220.0, 8.0)];
    // The C: its two bars and its back.
    let cut = [
        ([210.0, 510.0], [2.0, 3.0]),
        ([210.0, 510.0], [6.0, 7.0]),
        ([210.0, 240.0], [3.0, 6.0]),
        ([140.0, 220.0], [8.0, 9.0]),
    ];
    let s = wall_built(&[c, small], &cut);
    assert_eq!(counts(&s)[..3], [1, 1, 1]);
}

/// Pin #25089 (`a_band_seam_runs_through_two_windows_from_one_to_the_next`): three windows,
/// each 240 degrees wide and overlapping the next by 120, at z 1 to 2, 4 to 5 and 7 to 8.
/// Every ruling crosses two of them, so the seam has three edges: foot to the lower window,
/// window to window, and on to the top. The pin's counts: 2 + 2 + 4 + 4 + 4 + 4 + 3 edges,
/// 2 + 2 + 12 + 4 vertices. Truth: the area less the windows.
#[test]
fn a_band_seam_runs_through_two_windows_from_one_to_the_next() {
    let w1: &[(f64, f64)] = &[(0.0, 1.0), (0.0, 2.0), (240.0, 2.0), (240.0, 1.0)];
    let w2: &[(f64, f64)] = &[(120.0, 4.0), (120.0, 5.0), (360.0, 5.0), (360.0, 4.0)];
    let w3: &[(f64, f64)] = &[(240.0, 7.0), (240.0, 8.0), (480.0, 8.0), (480.0, 7.0)];
    let s = wall_built(
        &[w1, w2, w3],
        &[
            ([0.0, 240.0], [1.0, 2.0]),
            ([120.0, 360.0], [4.0, 5.0]),
            ([240.0, 480.0], [7.0, 8.0]),
        ],
    );
    assert_eq!(
        counts(&s),
        [1, 1, 1, 2 + 2 + 4 + 4 + 4 + 4 + 3, 2 + 2 + 12 + 4]
    );
}

/// A full circle on one vertex, as an edge.
fn ring_edge(w: &mut W, c: V, n: V, x: V, r: f64) -> u64 {
    let v = w.vertex([c[0] + r * x[0], c[1] + r * x[1], c[2] + r * x[2]]);
    let k = w.circle(c, n, x, r);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
}

/// The upper half of a torus (major 20, minor 5) between its rims at radius 15 and 25, closed
/// by the annulus between them, with no seam edge: the read adds one round the tube, and the
/// solid is half the torus, `pi^2 R r^2` in volume and `2 pi^2 R r + pi (25^2 - 15^2)` in
/// area.
#[test]
fn a_half_torus_between_its_rims_with_no_seam_edge_is_half_the_torus() {
    let mut w = W::default();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (inner, outer) = (
        ring_edge(&mut w, [0.0; 3], z, x, 15.0),
        ring_edge(&mut w, [0.0; 3], z, x, 25.0),
    );
    let a = w.axis([0.0; 3], z, x);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},20.,5.)"));
    let (ox, iy) = (w.oe(outer, true), w.oe(inner, false));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let tube = w.face(&[bx, by], torus, true);
    let plane = w.plane([0.0; 3], z, x);
    let (ox, iy) = (w.oe(outer, false), w.oe(inner, true));
    let (bx, by) = (w.bound(&[ox], true, true), w.bound(&[iy], false, true));
    let annulus = w.face(&[bx, by], plane, false);
    let shell = closed_shell(&mut w, &[tube, annulus]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    // The two rims and the added seam.
    assert_eq!(counts(&s), [2, 2, 2, 3, 2]);
    assert_eq!(s.edges.len(), 2);
    near(vol(&s), PI * PI * 20.0 * 25.0);
    near(
        sheet_area(&s),
        2.0 * PI * PI * 20.0 * 5.0 + PI * (625.0 - 225.0),
    );
}

/// A quarter elbow: a torus face (major 20, minor 5) between its tube circles at a quarter
/// turn apart, closed by the two disks they bound, with no seam edge: the read adds one round
/// the axis, and the solid is `pi r^2 (pi R / 2)` in volume and `pi^2 R r + 2 pi r^2` in
/// area.
#[test]
fn a_quarter_elbow_with_no_seam_edge_is_its_quarter_torus() {
    let mut w = W::default();
    // Each tube circle runs about the tube's backward direction there.
    let start = ring_edge(
        &mut w,
        [20.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        5.0,
    );
    let end = ring_edge(
        &mut w,
        [0.0, 20.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        5.0,
    );
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},20.,5.)"));
    let (x, y) = (w.oe(start, false), w.oe(end, true));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let tube = w.face(&[bx, by], torus, true);
    let p0 = w.plane([20.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let x = w.oe(start, true);
    let bx = w.bound(&[x], true, true);
    let d0 = w.face(&[bx], p0, true);
    let p1 = w.plane([0.0, 20.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let x = w.oe(end, false);
    let bx = w.bound(&[x], true, true);
    let d1 = w.face(&[bx], p1, true);
    let shell = closed_shell(&mut w, &[tube, d0, d1]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('elbow',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert!(s.raised.is_empty(), "{:?}", s.raised);
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert_eq!(s.edges.len(), 2);
    near(vol(&s), PI * 25.0 * PI * 10.0);
    near(sheet_area(&s), PI * PI * 100.0 + 50.0 * PI);
}

/// A cone (rim radius 3 at z = 0, apex at z = -6) reaching its apex through a `VERTEX_LOOP`
/// whose vertex is up to 1e-6 off the apex, in a file of uncertainty 1e-5, closed by its rim's
/// disk: the vertex is the apex within the file's tolerance, the read seams the face to it,
/// and the solid is `pi r^2 h / 3`.
#[test]
fn a_cone_whose_apex_vertex_is_a_little_off_its_apex_is_its_cone() {
    for off in [[6e-7, 8e-7, 0.0], [0.0, 0.0, 1e-6], [0.0, 0.0, -1e-6]] {
        let mut w = W::default();
        let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let rim = ring_edge(&mut w, [0.0; 3], z, x, 3.0);
        let apex = w.vertex([off[0], off[1], -6.0 + off[2]]);
        let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
        let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
        let a = w.axis([0.0; 3], z, x);
        let cone = w.add(format!(
            "CONICAL_SURFACE('',#{a},3.,{})",
            real(fmath::atan(0.5))
        ));
        // The cone's normal points out and down: the face lies below its rim, which runs -u.
        let rx = w.oe(rim, false);
        let bx = w.bound(&[rx], false, true);
        let side = w.face(&[point, bx], cone, true);
        let plane = w.plane([0.0; 3], z, x);
        let rx = w.oe(rim, true);
        let bx = w.bound(&[rx], false, true);
        let disk = w.face(&[bx], plane, true);
        let shell = closed_shell(&mut w, &[side, disk]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('point',#{shell})"));
        let s = try_built(&w.file_in(&[solid], 1e-5, false))
            .unwrap_or_else(|e| panic!("{off:?}: {e} ({})", e.name()));
        let [regions, shells, faces, _, vertices] = counts(&s);
        assert_eq!([regions, shells, faces, vertices], [2, 2, 2, 2], "{off:?}");
        let v = vol(&s);
        assert!((v - PI * 9.0 * 6.0 / 3.0).abs() < 1e-4, "{off:?}: {v}");
    }
}

/// A circle written between two vertices at one point is not closed on one vertex: the
/// build does not join them (74 §29.3), so the loops through it do not close and the body is
/// refused with a typed cause, never built open.
#[test]
fn a_full_circle_between_two_vertices_at_one_point_is_refused_not_joined() {
    let mut w = W::default();
    let (r, h) = (5.0, 10.0);
    let p = |z: f64| [r, 0.0, z];
    let (v0, v1) = (w.vertex(p(0.0)), w.vertex(p(h)));
    let twin = w.vertex(p(0.0));
    let circle = |w: &mut W, a: u64, b_: u64, z: f64| {
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{a},#{b_},#{k},.T.)"))
    };
    let circles = [circle(&mut w, v0, twin, 0.0), circle(&mut w, v1, v1, h)];
    let seam = w.line_edge((v0, p(0.0)), (v1, p(h)), true);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(r)));
    let c = Cyl {
        circles,
        seam,
        surface,
    };
    let wall = side(&mut w, &c, true);
    let ob = w.oe(c.circles[0], false);
    let bb = w.bound(&[ob], true, true);
    let bp = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bottom = w.face(&[bb], bp, false);
    let ot = w.oe(c.circles[1], true);
    let tb = w.bound(&[ot], true, true);
    let tp = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.face(&[tb], tp, true);
    let shell = closed_shell(&mut w, &[bottom, wall, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let e = try_built(&w.file(&[solid])).unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Unfinished(_)
                | BuildError::Degenerate { .. }
                | BuildError::Malformed { .. }
        ),
        "{e:?}"
    );
}

/// A cube file with one reference or kind spoilt at a time: each is a typed refusal (a body
/// skipped with its reason, an unbuilt body with its cause, or an error of the whole file) and
/// the unspoilt cube is the only body built; none panics.
#[test]
fn a_hostile_topology_is_a_typed_refusal_never_a_panic() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    w.rep(&[solid], 1e-7, false);
    let text = w.s.clone();
    let imported = |t: &str| {
        let ex = exchange(t);
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        import(&ex, &ReadOptions::default(), &mut cx).map(|i| i.built.len())
    };
    assert_eq!(imported(&text), Ok(1));
    let first_id = |t: &str, head: &str| -> String {
        t.split_once(head)
            .unwrap()
            .1
            .chars()
            .take_while(char::is_ascii_digit)
            .collect()
    };
    let cases: Vec<(&str, String)> = vec![
        (
            "missing shell",
            text.replace("MANIFOLD_SOLID_BREP('',#", "MANIFOLD_SOLID_BREP('',#9999"),
        ),
        (
            "missing face",
            text.replacen("CLOSED_SHELL('',(#", "CLOSED_SHELL('',(#9999,#", 1),
        ),
        ("a face twice", {
            let f = first_id(&text, "CLOSED_SHELL('',(#");
            text.replacen("CLOSED_SHELL('',(#", &format!("CLOSED_SHELL('',(#{f},#"), 1)
        }),
        ("a face missing", {
            let (head, rest) = text.split_once("CLOSED_SHELL('',(#").unwrap();
            let (_, rest) = rest.split_once(',').unwrap();
            format!("{head}CLOSED_SHELL('',({rest}")
        }),
        (
            "a cycle of oriented faces",
            format!("{text}#9000=ORIENTED_FACE('',*,#9000,.T.);").replacen(
                "CLOSED_SHELL('',(#",
                "CLOSED_SHELL('',(#9000,#",
                1,
            ),
        ),
        (
            "a cycle of oriented edges",
            format!("{text}#9000=ORIENTED_EDGE('',*,*,#9000,.T.);").replacen(
                "EDGE_LOOP('',(#",
                "EDGE_LOOP('',(#9000,#",
                1,
            ),
        ),
        ("an open loop", {
            let (head, rest) = text.split_once("EDGE_LOOP('',(#").unwrap();
            let (_, rest) = rest.split_once(',').unwrap();
            format!("{head}EDGE_LOOP('',({rest}")
        }),
        (
            "an unsupported vertex",
            text.replacen("=VERTEX_POINT(", "=VERTEX_X(", 1),
        ),
        (
            "an unsupported edge",
            text.replacen("=EDGE_CURVE(", "=SUBEDGE(", 1),
        ),
        (
            "a face on a hyperbola's plane",
            text.replacen("PLANE('',", "HYPERBOLA('',", 1),
        ),
        ("a degenerate torus", {
            let (head, rest) = text.split_once("PLANE('',#").unwrap();
            let a: String = rest.chars().take_while(char::is_ascii_digit).collect();
            let (_, rest) = rest.split_once(')').unwrap();
            format!("{head}DEGENERATE_TOROIDAL_SURFACE('',#{a},1.,2.,.T.){rest}")
        }),
        ("a non-boolean same_sense", {
            let (head, rest) = text.split_once("ADVANCED_FACE(").unwrap();
            format!(
                "{head}ADVANCED_FACE({}",
                rest.replacen(",.T.);", ",.U.);", 1)
            )
        }),
        (
            "an unsupported loop",
            text.replacen("EDGE_LOOP(", "POLY_LOOP(", 1),
        ),
    ];
    for (what, t) in &cases {
        assert_ne!(t, &text, "{what}: the edit applied");
        assert_ne!(imported(t), Ok(1), "{what}: still built a body");
    }
}

/// The data section of a file of one cube, one cylinder and one cube with a void: the three
/// bases the sweep below spoils, and the source of the check that a body read back from them
/// passes the import check with nothing found.
fn fuzz_bases() -> Vec<String> {
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let mut bases = Vec::new();
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        none,
    );
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{shell})"));
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    let mut w = W::default();
    let solid = cylinder_body(&mut w, 5.0, 10.0);
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    let mut w = W::default();
    let outer = box_faces(&mut w, [0.0; 3], [10.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let flip = BoxStyle {
        flip_faces: true,
        ..Default::default()
    };
    let inner = box_faces(&mut w, [4.0; 3], [6.0; 3], flip, none);
    let inner = closed_shell(&mut w, &inner);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    w.rep(&[solid], 1e-7, false);
    bases.push(w.s);
    bases
}

/// Parse and import `data` as a file; whatever the file says, the answer is an `Ok` or a
/// typed `Err`, never a panic. Returns the number of bodies built.
fn import_text(data: &str) -> Option<usize> {
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{data}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let ex = parse(&t).ok()?.exchange;
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        import(&ex, &ReadOptions::default(), &mut cx)
            .ok()
            .map(|i| i.built.len())
    }));
    outcome.unwrap_or_else(|_| panic!("a panic on:\n{t}"))
}

/// Every unspoilt base builds its one body with nothing found by the import check; then
/// seeded changes (a digit, a number past any range, a line deleted or doubled, a reference
/// moved to another entity) to each base are read and built without a panic.
#[test]
fn a_file_spoilt_at_random_is_a_typed_answer_never_a_panic() {
    use scx_num::hash::Rng;
    for base in fuzz_bases() {
        assert_eq!(import_text(&base), Some(1));
        let ex = exchange(&base);
        let r = read(&ex, &ReadOptions::default()).unwrap();
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = build(&ex, &r.bodies[0], &mut cx).unwrap();
        assert!(
            got.findings.list.is_empty() && got.findings.undecided.is_empty(),
            "{:?}",
            got.findings
        );
        let lines: Vec<&str> = base.lines().collect();
        let mut rng = Rng::new(0x57E9_0001);
        let numbers = [
            "1.E308", "-1.E308", "0.", "1.E-300", "-0.", "9.E9", "2.", "-1.",
        ];
        for _ in 0..250 {
            let mut v: Vec<String> = lines.iter().map(|s| (*s).to_string()).collect();
            for _ in 0..=(rng.next_u64() % 3) {
                let i = (rng.next_u64() as usize) % v.len();
                match rng.next_u64() % 5 {
                    0 => {
                        v.remove(i);
                    }
                    1 => {
                        let dup = v[i].clone();
                        v.insert(i, dup);
                    }
                    2 => {
                        // One digit becomes another.
                        let digits: Vec<usize> = v[i]
                            .match_indices(|c: char| c.is_ascii_digit())
                            .map(|(k, _)| k)
                            .collect();
                        if let Some(&k) =
                            digits.get((rng.next_u64() as usize) % digits.len().max(1))
                        {
                            let d = char::from(b'0' + (rng.next_u64() % 10) as u8);
                            v[i].replace_range(k..=k, &d.to_string());
                        }
                    }
                    3 => {
                        // The first real number of the line becomes an awkward one.
                        if let Some(k) = v[i]
                            .find(['(', ','])
                            .and_then(|k| v[i][k..].find("0.").map(|j| j + k))
                        {
                            let end = v[i][k..].find([',', ')']).map_or(v[i].len(), |j| j + k);
                            let n = numbers[(rng.next_u64() as usize) % numbers.len()];
                            v[i].replace_range(k..end, n);
                        }
                    }
                    _ => {
                        // A reference moves to another entity.
                        if let Some(k) = v[i]
                            .find("=")
                            .and_then(|k| v[i][k..].find('#').map(|j| j + k))
                        {
                            let end = v[i][k + 1..]
                                .find(|c: char| !c.is_ascii_digit())
                                .map_or(v[i].len(), |j| j + k + 1);
                            let to = 1 + rng.next_u64() % (lines.len() as u64);
                            v[i].replace_range(k..end, &format!("#{to}"));
                        }
                    }
                }
                if v.is_empty() {
                    break;
                }
            }
            let _ = import_text(&(v.join("\n") + "\n"));
        }
    }
}

/// An `ORIENTED_FACE` in a shell wraps a face and may reverse it: a sheet of one face of the
/// unit cube, listed as the face and as an oriented face of either orientation, is the same
/// sheet of area 1 (a closed form), whichever way the wrapper turns the face, and the built
/// face maps to the wrapped face's entity.
#[test]
fn a_shell_listing_an_oriented_face_reads_the_face_it_wraps() {
    for wrapper in [None, Some(".T."), Some(".F.")] {
        let mut w = W::default();
        let none = &mut |_: &mut W, _: f64| Vec::new();
        let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
        let listed = match wrapper {
            None => faces[0],
            Some(o) => w.add(format!("ORIENTED_FACE('',*,#{},{o})", faces[0])),
        };
        let shell = w.add(format!("OPEN_SHELL('',(#{listed}))"));
        let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let s = try_built(&w.file(&[model]))
            .unwrap_or_else(|e| panic!("{wrapper:?}: {e} ({})", e.name()));
        assert_eq!(s.kind, SolidOrSheet::Sheet);
        assert_eq!(s.faces.len(), 1);
        assert_eq!(s.faces[0].0, faces[0]);
        assert!(
            (sheet_area(&s) - 1.0).abs() < 1e-9,
            "{wrapper:?}: {}",
            sheet_area(&s)
        );
    }
}

/// The unit cube with each face listed through an `ORIENTED_FACE` of either orientation, a
/// `.F.` one wrapping the face written inside out (its surface sense and bounds turned): the
/// solid is the cube, volume 1 and area 6, its shell oriented by the wrappers (no face is
/// turned by parity or by the volume sign).
#[test]
fn a_closed_shell_of_oriented_faces_of_both_senses_is_the_cube() {
    for turned in [false, true] {
        let mut w = W::default();
        let none = &mut |_: &mut W, _: f64| Vec::new();
        let faces = box_faces(&mut w, [0.0; 3], [1.0; 3], BoxStyle::default(), none);
        let listed: Vec<u64> = faces
            .iter()
            .enumerate()
            .map(|(i, &f)| {
                if turned && i % 2 == 0 {
                    let inner = inside_out(&mut w, f);
                    w.add(format!("ORIENTED_FACE('',*,#{inner},.F.)"))
                } else {
                    w.add(format!("ORIENTED_FACE('',*,#{f},.T.)"))
                }
            })
            .collect();
        let shell = closed_shell(&mut w, &listed);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(s.faces.len(), 6);
        assert!(
            !s.notes
                .iter()
                .any(|n| matches!(n, Note::TurnedFace { .. } | Note::TurnedShell { .. })),
            "{turned}: {:?}",
            s.notes
        );
        near(vol(&s), 1.0);
        near(sheet_area(&s), 6.0);
    }
}

/// A copy of the `ADVANCED_FACE` `face` written inside out: its `same_sense` and each bound's
/// orientation flipped (an `ORIENTED_FACE` of `.F.` round it is the face again).
fn inside_out(w: &mut W, face: u64) -> u64 {
    let text = w.text(face);
    let flip = |t: &str| {
        t.replace(",.T.)", ",.X.)")
            .replace(",.F.)", ",.T.)")
            .replace(",.X.)", ",.F.)")
    };
    let ids = ids_in(&text);
    let (&surface, bounds) = ids.split_last().unwrap();
    let bounds: Vec<u64> = bounds
        .iter()
        .map(|&b| {
            let t = flip(&w.text(b));
            w.add(t)
        })
        .collect();
    let same = text.contains(",.T.)");
    w.add(format!(
        "ADVANCED_FACE('',({}),#{surface},{})",
        list(&bounds),
        b(!same)
    ))
}

/// The entity references in `text`, in order.
fn ids_in(text: &str) -> Vec<u64> {
    text.split('#')
        .skip(1)
        .filter_map(|p| p.split(|c: char| !c.is_ascii_digit()).next()?.parse().ok())
        .collect()
}

/// A wedge of a cylinder 10 mm in radius and 5 mm high, from -120 to 180 degrees, whose one top
/// corner is written 8 um off the cylinder and 0.1 um low, under an uncertainty of 0.02 mm. The
/// gap is inside the uncertainty, but the edge from that corner is a line 8 um skew to every
/// ruling of the cylinder, so it has no closed-form pcurve there: its pcurve is fitted, its
/// certified bound within the uncertainty, as the pin fits it.
#[test]
fn a_line_a_hair_skew_to_its_cylinders_ruling_is_fitted() {
    let (r, h): (f64, f64) = (10.0, 5.0);
    let (from, to) = (-2.0 * PI / 3.0, PI);
    let (off, below, past) = (0.008, 1e-4, 1e-4);
    let mut w = W::default();
    let v = |w: &mut W, p: V| (w.vertex(p), p);
    let on = |a: f64, rr: f64, z: f64| [rr * fmath::cos(a), rr * fmath::sin(a), z];
    let (a0, a1) = (v(&mut w, [0.0; 3]), v(&mut w, [0.0, 0.0, h]));
    let (p0, p1) = (v(&mut w, on(from, r, 0.0)), v(&mut w, on(from, r, h)));
    let (q0, q1) = (
        v(&mut w, on(to, r, 0.0)),
        v(&mut w, on(to + past, r + off, h - below)),
    );
    let edge = |w: &mut W, a: (u64, V), b: (u64, V)| w.line_edge(a, b, true);
    let (axis, e_p, e_q) = (
        edge(&mut w, a0, a1),
        edge(&mut w, p0, p1),
        edge(&mut w, q0, q1),
    );
    let (r_pb, r_qb) = (edge(&mut w, a0, p0), edge(&mut w, a0, q0));
    let (r_pt, r_qt) = (edge(&mut w, a1, p1), edge(&mut w, a1, q1));
    let arc = |w: &mut W, a: (u64, V), b: (u64, V), z: f64| {
        let c = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0))
    };
    let (arc_b, arc_t) = (arc(&mut w, p0, q0, 0.0), arc(&mut w, p1, q1, h));
    let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cyl = w.add(format!("CYLINDRICAL_SURFACE('',#{ax},{})", real(r)));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64, same_sense: bool| {
        let oes: Vec<u64> = uses.iter().map(|&(e, f)| w.oe(e, f)).collect();
        let b = w.bound(&oes, true, true);
        w.face(&[b], surface, same_sense)
    };
    let bottom = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = w.plane([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let side_q = w.plane(
        [0.0; 3],
        [-fmath::sin(to), fmath::cos(to), 0.0],
        [fmath::cos(to), fmath::sin(to), 0.0],
    );
    let side_p = w.plane(
        [0.0; 3],
        [fmath::sin(from), -fmath::cos(from), 0.0],
        [fmath::cos(from), fmath::sin(from), 0.0],
    );
    let faces = [
        face(
            &mut w,
            &[(e_q, true), (arc_t, false), (e_p, false), (arc_b, true)],
            cyl,
            true,
        ),
        face(
            &mut w,
            &[(r_qb, true), (arc_b, false), (r_pb, false)],
            bottom,
            false,
        ),
        face(
            &mut w,
            &[(r_pt, true), (arc_t, true), (r_qt, false)],
            top,
            true,
        ),
        face(
            &mut w,
            &[(axis, true), (r_qt, true), (e_q, false), (r_qb, false)],
            side_q,
            true,
        ),
        face(
            &mut w,
            &[(r_pb, true), (e_p, true), (r_pt, false), (axis, false)],
            side_p,
            true,
        ),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wedge',#{shell})"));
    let s = try_built(&w.file_in(&[solid], 2e-2, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert!(
        s.notes.iter().any(|n| matches!(
            n,
            Note::Fitted { edge, bound, .. } if *edge == e_q && *bound <= 2e-2
        )),
        "{:?}",
        s.notes
    );
}

/// A corner written 5 mm off the lines through it, under an uncertainty of 0.1 um, is not
/// refused for its size: the build raises the vertex's accuracy to the certified gap, which
/// encloses the 5 mm, records the raise, and notes that it is past the accuracy ratio.
/// The pin refuses it (`raise_vertex`, 1.5 times the gap past its 1 mm largest tolerance,
/// an SMLib limit): scx keeps the body, true to its record (more correct).
#[test]
fn a_vertex_far_off_its_edges_is_raised_and_noted_not_refused() {
    let off = 5.0;
    let s = try_built(&cube(BoxStyle {
        off_vertex: Some(off),
        ..Default::default()
    }))
    .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    let raised: Vec<_> = s.raised.iter().collect();
    assert_eq!(raised.len(), 1, "{raised:?}");
    assert!(
        raised[0].after >= off && raised[0].after <= off + 1e-3,
        "{:?}",
        raised[0]
    );
    assert!(
        s.notes.iter().any(|n| matches!(n, Note::PastRatio { .. })),
        "{:?}",
        s.notes
    );
}

/// One full horn torus (`R = r`) face, as pin #23153 writes it: a `TOROIDAL_SURFACE` (or
/// `DEGENERATE_TOROIDAL_SURFACE`) bounded by the meridian circle at longitude `meridian` and,
/// with `parallel` `Some(w)`, the parallel at tube angle `w`, the loop
/// `(-meridian, +parallel, +meridian, -parallel)`; with `None` by the meridian slit alone,
/// its vertex at tube angle `start` (`PI` is the pinch pole).
#[allow(clippy::too_many_arguments)]
fn horn_torus_face(
    w: &mut W,
    origin: V,
    axis: V,
    ref_dir: V,
    r: f64,
    meridian: f64,
    parallel: Option<f64>,
    start: f64,
    degenerate: bool,
    same_sense: bool,
) -> u64 {
    let dot = |a: V, b: V| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let scale = |a: V, s: f64| [a[0] * s, a[1] * s, a[2] * s];
    let plus = |a: V, b: V| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let unit = |a: V| scale(a, 1.0 / dot(a, a).sqrt());
    let cross = |a: V, b: V| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let z = unit(axis);
    let x = unit(sub3(ref_dir, scale(z, dot(ref_dir, z))));
    let y = cross(z, x);
    let (su, cu) = fmath::sin_cos(meridian);
    let radial = plus(scale(x, cu), scale(y, su));
    let tangent = cross(z, radial);
    let (sw, cw) = fmath::sin_cos(parallel.unwrap_or(start));
    let at = plus(
        origin,
        plus(scale(radial, r * (1.0 + cw)), scale(z, r * sw)),
    );
    let v = w.vertex(at);
    let m_ref = plus(scale(radial, cw), scale(z, sw));
    let mc = w.circle(plus(origin, scale(radial, r)), neg(tangent), m_ref, r);
    let m = w.add(format!("EDGE_CURVE('',#{v},#{v},#{mc},.T.)"));
    let oes = if parallel.is_some() {
        let pc = w.circle(plus(origin, scale(z, r * sw)), z, radial, r * (1.0 + cw));
        let p = w.add(format!("EDGE_CURVE('',#{v},#{v},#{pc},.T.)"));
        vec![w.oe(m, false), w.oe(p, true), w.oe(m, true), w.oe(p, false)]
    } else {
        vec![w.oe(m, false), w.oe(m, true)]
    };
    let bound = w.bound(&oes, true, true);
    let a = w.axis(origin, z, x);
    let surface = if degenerate {
        w.add(format!(
            "DEGENERATE_TOROIDAL_SURFACE('',#{a},{},{},.T.)",
            real(r),
            real(r)
        ))
    } else {
        w.add(format!("TOROIDAL_SURFACE('',#{a},{},{})", real(r), real(r)))
    };
    w.face(&[bound], surface, same_sense)
}

/// The horn torus face closed as one solid, built: `2 pi^2 r^3` in volume and `4 pi^2 r^2` in
/// area.
#[track_caller]
fn horn_torus_is_its_closed_form(w: W, face: u64, uncertainty: f64, r: f64, label: &str) {
    let mut w = w;
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
    let s = try_built(&w.file_in(&[solid], uncertainty, false))
        .unwrap_or_else(|e| panic!("{label}: {e} ({})", e.name()));
    assert!(s.findings.list.is_empty(), "{label}: {:?}", s.findings.list);
    assert_eq!(counts(&s)[0], 2, "{label}: {:?}", counts(&s));
    let (v, a) = (2.0 * PI * PI * r * r * r, 4.0 * PI * PI * r * r);
    assert!(
        (vol(&s) - v).abs() <= 1e-7 * v,
        "{label}: volume {} vs {v}",
        vol(&s)
    );
    assert!(
        (sheet_area(&s) - a).abs() <= 1e-7 * a,
        "{label}: area {} vs {a}",
        sheet_area(&s)
    );
}

/// Pin #23153 (#21218): a full horn torus, one face bounded by a meridian and a parallel
/// seam, imports as one solid of the closed form's volume and area, in every frame, at any
/// meridian and parallel, written as a `DEGENERATE_TOROIDAL_SURFACE` (outer part).
#[test]
#[ignore = "Open: the horn's meridian is not split at the pinch pole (pole_not_vertex); split there, the edge gap at the pole does not converge and a slit-only loop's enclosure is undecided"]
fn a_full_horn_torus_with_meridian_and_parallel_is_its_closed_form() {
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let cases = [
        ("origin, uncertainty 2e-5", [0.0; 3], z, x, 0.0, 0.0, 2e-5),
        (
            "tilted off the origin",
            [17.3, -9.4, 5.2],
            [1.0, 2.0, 3.0],
            [2.0, -1.0, 0.0],
            0.0,
            0.0,
            1e-7,
        ),
        ("meridian off the reference", [0.0; 3], z, x, 0.7, 0.0, 1e-7),
        ("parallel at the top", [0.0; 3], z, x, 0.0, PI / 2.0, 1e-7),
        ("parallel near the pinch", [0.0; 3], z, x, 0.7, 3.0, 1e-7),
    ];
    for (label, o, axis, rd, lon, par, tol) in cases {
        let mut w = W::default();
        let f = horn_torus_face(&mut w, o, axis, rd, 5.0, lon, Some(par), 0.0, true, true);
        horn_torus_is_its_closed_form(w, f, tol, 5.0, label);
    }
}

/// A spike on a disk (the pin's `torus_spike`): the part of a torus whose tube reaches its
/// axis (major radius `major`, minor radius `minor` no smaller, centre `c`) from the circle a
/// tube radius below `c` up to the nearest point where the tube meets the axis, its face
/// bounded by that circle and a `VERTEX_LOOP` there, closed by the disk in the circle. The
/// torus is a plain `TOROIDAL_SURFACE`, or with `outer` a `DEGENERATE_TOROIDAL_SURFACE` of that
/// `select_outer`. Built, with no findings.
fn torus_spike(c: V, major: f64, minor: f64, outer: Option<bool>) -> Built {
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let below = [c[0], c[1], c[2] - minor];
    let mut w = W::default();
    let v = w.vertex([c[0] + major, c[1], c[2] - minor]);
    let k = w.circle(below, z, x, major);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let apex = w.vertex([c[0], c[1], c[2] - (minor * minor - major * major).sqrt()]);
    let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
    let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
    let a = w.axis(c, z, x);
    let torus = w.add(torus_entity(a, major, minor, outer));
    // The torus's normal points out of its tube, into the spike: the face is its other side.
    let o = w.oe(rim, true);
    let bound = w.bound(&[o], false, true);
    let side = w.face(&[point, bound], torus, false);
    let plane = w.plane(below, z, x);
    let o = w.oe(rim, false);
    let bound = w.bound(&[o], false, true);
    let disk = w.face(&[bound], plane, false);
    let shell = closed_shell(&mut w, &[side, disk]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('spike',#{shell})"));
    built(&w.file(&[solid]))
}

/// The torus entity on the axis placement `a`: plain, or degenerate with `select_outer`.
fn torus_entity(a: u64, major: f64, minor: f64, outer: Option<bool>) -> String {
    match outer {
        Some(outer) => format!(
            "DEGENERATE_TOROIDAL_SURFACE('',#{a},{},{},{})",
            real(major),
            real(minor),
            if outer { ".T." } else { ".F." }
        ),
        None => format!("TOROIDAL_SURFACE('',#{a},{},{})", real(major), real(minor)),
    }
}

/// [`torus_spike`] of a horn torus of radius `r`, written plain or (with `degenerate`) as
/// the `DEGENERATE_TOROIDAL_SURFACE` (outer part) scx writes: its pole at `c`.
fn horn_torus_spike(c: V, r: f64, degenerate: bool) -> Built {
    torus_spike(c, r, r, degenerate.then_some(true))
}

/// Pin `a_horn_torus_face_to_its_pole_has_a_form_that_ends_on_the_pole`: a horn torus face
/// that reaches its pole, the torus off the origin as far as 1e6, is read as the horn (its
/// radii equal), its face ending on the pole. The solid has the volume under the tube's
/// quarter arc, `pi r^3 (5/3 - pi/2)` (truth: the disk's cylinder less the tube's quarter
/// revolved, Pappus). Both STEP forms of the horn read the same.
#[test]
fn a_horn_torus_face_to_its_pole_is_the_spike_under_its_quarter_arc() {
    let r: f64 = 1.3;
    let want = PI * r * r * r * (5.0 / 3.0 - 0.5 * PI);
    for c in [
        [0.0; 3],
        [137.3, 23.7, 17.9],
        [44.58, -23.18, 17.91],
        [3.3, 3.3, 3.3],
        [1e3, 1e3, 1e3],
        [0.0, 0.0, 1e6],
    ] {
        for degenerate in [false, true] {
            let s = horn_torus_spike(c, r, degenerate);
            assert_eq!(s.kind, SolidOrSheet::Solid, "{c:?} {degenerate}");
            assert!(
                (vol(&s) - want).abs() <= 1e-5 * want,
                "{c:?} {degenerate}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The volume of [`torus_spike`]: the disk's cylinder below the tube, `pi R^2 r`, less the
/// tube's lower arc from the rim to the apex turned about the axis,
/// `2 pi int_0^R rho sqrt(r^2 - (R - rho)^2) d rho = 2 pi (R A - B)` with
/// `A = (R sqrt(r^2 - R^2) + r^2 asin(R / r)) / 2` and `B = (r^3 - (r^2 - R^2)^(3/2)) / 3`.
fn spike_volume(major: f64, minor: f64) -> f64 {
    let (big, r) = (major, minor);
    let root = (r * r - big * big).sqrt();
    let a = 0.5 * (big * root + r * r * fmath::asin(big / r));
    let b = (r * r * r - root * root * root) / 3.0;
    PI * big * big * r - 2.0 * PI * (big * a - b)
}

/// Pin `a_spindle_torus_a_hair_from_a_horn_ends_its_form_where_its_tube_crosses_the_axis`, and
/// spindles well past a horn: a torus face whose tube crosses its axis is the apple (the outer
/// part, its tube arc on the face's side of the axis, PF1067) up to the apex, written plain (the
/// part by the face's side) or degenerate with `select_outer` true. A hair from a horn
/// (minor 1e-9 over major) the apex is 5.1e-5 below the centre, not on it. The solid has the
/// volume [`spike_volume`] (Pappus).
#[test]
fn a_spindle_torus_spike_is_its_apple_up_to_the_apex() {
    let pin = [[0.0; 3], [137.3, 23.7, 17.9], [0.0, 0.0, 1e4]];
    for (major, minor) in [(1.3, 1.3 + 1e-9), (1.3, 2.0), (0.5, 2.0)] {
        let want = spike_volume(major, minor);
        for &c in &pin {
            for outer in [None, Some(true)] {
                let s = torus_spike(c, major, minor, outer);
                assert_eq!(s.kind, SolidOrSheet::Solid, "{c:?} {outer:?}");
                assert!(
                    (vol(&s) - want).abs() <= 1e-5 * want,
                    "{major} {minor} {c:?} {outer:?}: {} vs {want}",
                    vol(&s)
                );
            }
        }
    }
}

/// Half a lemon: the inner part of a spindle torus (centre `c`) from its widest circle, in the
/// plane of `c`, down to the apex below, closed by the disk in that circle; the torus plain or
/// degenerate with `select_outer` false. The volume `pi int_0^h (sqrt(r^2 - z^2) - R)^2 dz`,
/// `h = sqrt(r^2 - R^2)`, is `pi ((r^2 + R^2) h - h^3 / 3 - R (h R + r^2 asin(h / r)))`.
#[test]
fn a_face_on_a_spindle_torus_lemon_is_the_lemon() {
    let (major, minor): (f64, f64) = (0.5, 2.0);
    let h = (minor * minor - major * major).sqrt();
    let want = PI
        * ((minor * minor + major * major) * h
            - h * h * h / 3.0
            - major * (h * major + minor * minor * fmath::asin(h / minor)));
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for c in [[0.0; 3], [137.3, 23.7, 17.9]] {
        for outer in [None, Some(false)] {
            let mut w = W::default();
            let v = w.vertex([c[0] + minor - major, c[1], c[2]]);
            let k = w.circle(c, z, x, minor - major);
            let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
            let apex = w.vertex([c[0], c[1], c[2] - h]);
            let point = w.add(format!("VERTEX_LOOP('',#{apex})"));
            let point = w.add(format!("FACE_BOUND('',#{point},.T.)"));
            let a = w.axis(c, z, x);
            let torus = w.add(torus_entity(a, major, minor, outer));
            // The torus's normal points into the lemon: the face is its other side.
            let o = w.oe(rim, false);
            let bound = w.bound(&[o], false, true);
            let side = w.face(&[point, bound], torus, false);
            let plane = w.plane(c, z, x);
            let o = w.oe(rim, true);
            let bound = w.bound(&[o], false, true);
            let disk = w.face(&[bound], plane, true);
            let shell = closed_shell(&mut w, &[side, disk]);
            let solid = w.add(format!("MANIFOLD_SOLID_BREP('lemon',#{shell})"));
            let s = built(&w.file(&[solid]));
            assert!(
                (vol(&s) - want).abs() <= 1e-5 * want,
                "{c:?} {outer:?}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// The pin's `spindle_torus_band`: a band round a spindle torus (as the round end of a pin),
/// between its widest circle (its vertex at angle `at`) and the circle 60 degrees down the
/// tube (its vertex at 0.3 rad), closed by a disk on each, is the apple's band: built, with no
/// findings, the volume `pi int_0^h (R + sqrt(r^2 - z^2))^2 dz`, `h = r sin(pi / 3)`, which is
/// `pi ((R^2 + r^2) h - h^3 / 3 + R (h sqrt(r^2 - h^2) + r^2 asin(h / r)))`.
fn spindle_torus_band(major: f64, minor: f64, at: f64) {
    let low = -PI / 3.0;
    let (r_low, z_low) = (major + minor * fmath::cos(low), minor * fmath::sin(low));
    let mut w = W::default();
    let ring = |w: &mut W, r: f64, z: f64, at: f64| {
        let x = [fmath::cos(at), fmath::sin(at), 0.0];
        let v = w.vertex([r * x[0], r * x[1], z]);
        let k = w.circle([0.0, 0.0, z], [0.0, 0.0, 1.0], x, r);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let equator = ring(&mut w, major + minor, 0.0, at);
    let lower = ring(&mut w, r_low, z_low, 0.3);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(torus_entity(a, major, minor, None));
    // The band lies below the equator (running -u) and above the lower circle (running +u).
    let (x, y) = (w.oe(equator, false), w.oe(lower, true));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let band = w.face(&[bx, by], torus, true);
    let top = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(equator, true);
    let bx = w.bound(&[x], true, true);
    let top = w.face(&[bx], top, true);
    let bottom = w.plane([0.0, 0.0, z_low], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(lower, false);
    let bx = w.bound(&[x], true, true);
    let bottom = w.face(&[bx], bottom, true);
    let shell = closed_shell(&mut w, &[band, top, bottom]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('pin end',#{shell})"));
    let s = built(&w.file(&[solid]));
    let (big, r, h) = (major, minor, -z_low);
    let want = PI
        * ((big * big + r * r) * h - h * h * h / 3.0
            + big * (h * (r * r - h * h).sqrt() + r * r * fmath::asin(h / r)));
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{major} {minor} {at}: {} vs {want}",
        vol(&s)
    );
}

/// Pin `a_band_round_a_spindle_torus_gets_its_seam_on_a_quarter_line`: the pin end's radii,
/// both circles' vertices off the quarter lines (at 0.5 and 0.3 rad), so the seam lies on the
/// form's start line with both circles split there (PF1068); a seam at a vertex left the
/// widest circle's use across the period's end, where its pcurve fit missed.
#[test]
fn a_band_round_a_spindle_torus_is_its_apple_band() {
    spindle_torus_band(0.84455, 1.905, 0.5);
}

/// Pin `a_spindle_torus_band_splits_its_circle_just_short_of_a_vertex_near_the_quarter_line`:
/// a widest circle of radius 100 with its vertex 5e-9 rad round from the quarter line.
#[test]
fn a_spindle_torus_band_with_its_vertex_a_hair_off_the_quarter_line_is_its_apple_band() {
    spindle_torus_band(40.0, 60.0, 5e-9);
}

/// Pin #23153 wrote the horn torus as a plain `TOROIDAL_SURFACE` of equal radii too; the pin
/// reads it, its radii equal, as the horn ([`horn_torus_spike`]), and so does scx. Bounded by
/// its meridian and a parallel, the full horn reads as the degenerate form does (both wait on
/// the pole split, the ignored full-horn tests): the same surface, not a refusal of its
/// geometry.
#[test]
fn a_full_horn_torus_written_as_a_plain_toroidal_surface_reads_as_the_horn() {
    let outcome = |degenerate: bool| {
        let mut w = W::default();
        let f = horn_torus_face(
            &mut w,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            5.0,
            0.0,
            Some(0.0),
            0.0,
            degenerate,
            true,
        );
        let shell = closed_shell(&mut w, &[f]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
        try_built(&w.file_in(&[solid], 1e-7, false))
            .map(|s| vol(&s))
            .map_err(|e| e.name())
    };
    let plain = outcome(false);
    assert_ne!(plain, Err("step_bad_geometry"));
    assert_eq!(plain, outcome(true));
}

/// Pin #23153: a full horn torus bounded by its meridian slit alone, starting at the outer
/// equator, off the grid, or at the pinch pole, is the same solid.
#[test]
#[ignore = "Open: the horn's meridian is not split at the pinch pole (pole_not_vertex); split there, the edge gap at the pole does not converge and a slit-only loop's enclosure is undecided"]
fn a_full_horn_torus_with_its_meridian_slit_alone_is_its_closed_form() {
    for (label, start) in [("equator", 0.0), ("off the grid", 0.3), ("pinch pole", PI)] {
        let mut w = W::default();
        let f = horn_torus_face(
            &mut w,
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            5.0,
            0.4,
            None,
            start,
            true,
            true,
        );
        horn_torus_is_its_closed_form(w, f, 1e-7, 5.0, label);
    }
}

/// Pin #23153: a full horn torus as a void in a 40 cube takes `2 pi^2 r^3` from it.
#[test]
#[ignore = "Open: the horn's meridian is not split at the pinch pole (pole_not_vertex); split there, the edge gap at the pole does not converge and a slit-only loop's enclosure is undecided"]
fn a_full_horn_torus_void_in_a_cube_takes_its_closed_form() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [-20.0; 3], [20.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let f = horn_torus_face(
        &mut w,
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        5.0,
        0.0,
        Some(0.0),
        0.0,
        true,
        false,
    );
    let inner = closed_shell(&mut w, &[f]);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.T.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    let want = 40.0 * 40.0 * 40.0 - 2.0 * PI * PI * 125.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-7 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin #22997: a ring torus (R 11, r 1) whose one face has no bounds at all, the writer
/// leaving out both its seams: all of the surface, a closed solid. Truth `2 pi^2 R r^2` and
/// `4 pi^2 R r`, both face senses.
#[test]
fn a_ring_torus_with_no_bounds_is_its_closed_form() {
    for same_sense in [true, false] {
        let mut w = W::default();
        let a = w.axis([3.0, -4.0, 2.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},11.,1.)"));
        let face = w.face(&[], torus, same_sense);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"));
        let s = built(&w.file(&[solid]));
        near(vol(&s), 22.0 * PI * PI);
        near(sheet_area(&s), 44.0 * PI * PI);
    }
}

/// Pin #22997: an unbounded ring torus (R 3, r 1) facing inward, the void of a 10 cube.
/// Truth `1000 - 6 pi^2`.
#[test]
fn an_unbounded_inward_ring_torus_is_a_void() {
    let mut w = W::default();
    let none = &mut |_: &mut W, _: f64| Vec::new();
    let outer = box_faces(&mut w, [-5.0; 3], [5.0; 3], BoxStyle::default(), none);
    let outer = closed_shell(&mut w, &outer);
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},3.,1.)"));
    let face = w.face(&[], torus, false);
    let inner = closed_shell(&mut w, &[face]);
    let void = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.T.)"));
    let solid = w.add(format!("BREP_WITH_VOIDS('',#{outer},(#{void}))"));
    let s = built(&w.file(&[solid]));
    near(vol(&s), 1000.0 - 6.0 * PI * PI);
}

/// Pin #22997: the seams are taken as missing only on a ring torus with no bounds: a horn
/// (R = r) or spindle (R < r) torus with none, and a ring with a vertex loop, are not read
/// as whole tori.
#[test]
fn only_a_ring_torus_with_no_bounds_is_read_whole() {
    for (major, vertex_bound) in [(1.0, false), (0.5, false), (3.0, true)] {
        let mut w = W::default();
        let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let torus = w.add(format!("TOROIDAL_SURFACE('',#{a},{},1.)", real(major)));
        let mut bounds = Vec::new();
        if vertex_bound {
            let v = w.vertex([major + 1.0, 0.0, 0.0]);
            let l = w.add(format!("VERTEX_LOOP('',#{v})"));
            bounds.push(w.add(format!("FACE_BOUND('',#{l},.T.)")));
        }
        let face = w.face(&bounds, torus, true);
        let shell = closed_shell(&mut w, &[face]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let e = try_built(&w.file(&[solid]));
        assert!(e.is_err(), "R {major}: read as a body");
    }
}

/// `a × b`.
fn cross3(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The cubic B-spline basis function `i` of the knots `k` at `t`, the last knot included.
fn spline_basis(k: &[f64], i: usize, p: usize, t: f64) -> f64 {
    if p == 0 {
        let last = k[k.len() - 1];
        let inside = (k[i] <= t && t < k[i + 1])
            || (t == last && k[i] < t && t == k[i + 1] && k[i + 1] == last);
        return if inside { 1.0 } else { 0.0 };
    }
    let mut v = 0.0;
    let d = k[i + p] - k[i];
    if d > 0.0 {
        v += (t - k[i]) / d * spline_basis(k, i, p - 1, t);
    }
    let d = k[i + p + 1] - k[i + 1];
    if d > 0.0 {
        v += (k[i + p + 1] - t) / d * spline_basis(k, i + 1, p - 1, t);
    }
    v
}

/// `a x = b` for points, by elimination with the largest pivot of the column.
fn solve_points(mut a: Vec<Vec<f64>>, mut b: Vec<V>) -> Vec<V> {
    for c in 0..a.len() {
        let p = (c + 1..a.len()).fold(c, |best, r| {
            if a[r][c].abs() > a[best][c].abs() {
                r
            } else {
                best
            }
        });
        a.swap(c, p);
        b.swap(c, p);
        let d = a[c][c];
        a[c].iter_mut().for_each(|x| *x /= d);
        b[c].iter_mut().for_each(|x| *x /= d);
        let (pivot_row, pivot_point) = (a[c].clone(), b[c]);
        for (r, (row, point)) in a.iter_mut().zip(b.iter_mut()).enumerate() {
            if r != c && row[c] != 0.0 {
                let f = row[c];
                row.iter_mut()
                    .zip(&pivot_row)
                    .for_each(|(x, y)| *x -= f * y);
                point
                    .iter_mut()
                    .zip(&pivot_point)
                    .for_each(|(x, y)| *x -= f * y);
            }
        }
    }
    b
}

/// The knots of a clamped cubic of `n` control points, its spans equal over `[a, b]`.
fn clamped_knots(n: usize, a: f64, b: f64) -> Vec<f64> {
    let spans = n - 3;
    let mut knots = vec![a; 4];
    knots.extend((1..spans).map(|i| a + (b - a) * i as f64 / spans as f64));
    knots.extend([b; 4]);
    knots
}

/// The knots of a uniform periodic cubic of `n` spans: from -3 to `n + 3`, one apart.
fn periodic_knots(n: usize) -> Vec<f64> {
    (0..n + 7).map(|i| i as f64 - 3.0).collect()
}

/// The `n + 3` control points (the last three the first three again) of the uniform
/// periodic cubic on [`periodic_knots`] through `through(k)` at each whole `k` of `0..n`.
fn periodic_through(n: usize, through: impl Fn(usize) -> V) -> Vec<V> {
    let knots = periodic_knots(n);
    let mut basis = vec![vec![0.0; n]; n];
    for (k, row) in basis.iter_mut().enumerate() {
        for j in 0..n + 3 {
            row[j % n] += spline_basis(&knots, j, 3, k as f64);
        }
    }
    let mut points = solve_points(basis, (0..n).map(through).collect());
    points.extend_from_within(0..3);
    points
}

/// The knots without repeats, and how often each came.
fn distinct_knots(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let (mut distinct, mut mults): (Vec<f64>, Vec<usize>) = (Vec::new(), Vec::new());
    for &k in knots {
        if distinct.last() == Some(&k) {
            if let Some(m) = mults.last_mut() {
                *m += 1;
            }
        } else {
            distinct.push(k);
            mults.push(1);
        }
    }
    (distinct, mults)
}

const COIL_R: f64 = 7.5;
const COIL_TUBE: f64 = 0.55;

/// The volume of two turns of a tube of radius 0.55 mm round a helix of radius 7.5 mm about
/// z, of the given pitch, below the plane `z = z_end`: the tube integrated over the helix
/// angle, the radius and the angle round the wire, with the `(R + s cos f) s` measure.
fn coil_wire_volume_below(pitch: f64, z_end: f64) -> f64 {
    let c = pitch / (2.0 * PI);
    let (nt, ns, nf) = (800_usize, 16_usize, 48_usize);
    let mut sum = 0.0;
    for i in 0..nt {
        let z0 = c * (i as f64 + 0.5) / nt as f64 * 4.0 * PI;
        for j in 0..ns {
            let s = (j as f64 + 0.5) / ns as f64 * COIL_TUBE;
            for k in 0..nf {
                let f = (k as f64 + 0.5) / nf as f64 * 2.0 * PI;
                if z0 + s * fmath::sin(f) < z_end {
                    sum += (COIL_R + s * fmath::cos(f)) * s;
                }
            }
        }
    }
    sum * (4.0 * PI / nt as f64) * (COIL_TUBE / ns as f64) * (2.0 * PI / nf as f64)
}

/// A coil spring wire written as one face with two bounds and no seam (the pin's #23038
/// layout): a tube round two turns of a helix, one B-spline surface closed round the wire on
/// uniform periodic knots (6 spans round, `spans` along it, through points on a tube `scale`
/// times the wire's radius), a flat cap square to the wire at its start and a flat end at
/// `z = z_cut`. The wire's face is bounded by the cap's circle and the cut, each one closed
/// edge round the wire on its exact tube, and nothing joins the two. Uncertainty 1e-5 mm.
fn two_bound_coil_wire(pitch: f64, spans: usize, scale: f64, z_cut: f64) -> Exchange {
    const ROUND: usize = 6;
    const CUT_POINTS: usize = 96;
    let tau = 2.0 * PI;
    let c = pitch / tau;
    let l = fmath::hypot(COIL_R, c);
    // The tangent, the normal towards the axis and the binormal of the helix at angle `a`.
    let frame = |a: f64| -> (V, V, V) {
        let (s, co) = (fmath::sin(a), fmath::cos(a));
        let t = [-COIL_R * s / l, COIL_R * co / l, c / l];
        let n = [-co, -s, 0.0];
        (t, n, cross3(t, n))
    };
    let tube = |a: f64, phi: f64, rho: f64| -> V {
        let (_, n, b) = frame(a);
        let h = [COIL_R * fmath::cos(a), COIL_R * fmath::sin(a), c * a];
        let (cp, sp) = (fmath::cos(phi), fmath::sin(phi));
        [0, 1, 2].map(|i| h[i] + (n[i] * cp + b[i] * sp) * rho)
    };
    let nv = spans + 3;
    let kv = clamped_knots(nv, 0.0, 2.0 * tau);
    let gv: Vec<f64> = (0..nv)
        .map(|i| (kv[i + 1] + kv[i + 2] + kv[i + 3]) / 3.0)
        .collect();
    let av: Vec<Vec<f64>> = gv
        .iter()
        .map(|&t| (0..nv).map(|i| spline_basis(&kv, i, 3, t)).collect())
        .collect();
    let rows: Vec<Vec<V>> = gv
        .iter()
        .map(|&a| {
            periodic_through(ROUND, |k| {
                tube(a, tau * k as f64 / ROUND as f64, COIL_TUBE * scale)
            })
        })
        .collect();
    let net: Vec<Vec<V>> = (0..ROUND + 3)
        .map(|k| solve_points(av.clone(), rows.iter().map(|r| r[k]).collect()))
        .collect();
    let cut_at = |phi: f64| {
        tube(
            (z_cut - COIL_TUBE * fmath::sin(phi) * COIL_R / l) / c,
            phi,
            COIL_TUBE,
        )
    };
    let cut = periodic_through(CUT_POINTS, |k| cut_at(tau * k as f64 / CUT_POINTS as f64));

    let mut w = W {
        s: String::new(),
        n: 0,
    };
    let join = |v: Vec<String>| v.join(",");
    let ones = |n: usize| join(vec!["1".to_string(); n]);
    let reals = |k: &[f64]| join(k.iter().map(|x| real(*x)).collect());
    let surface_rows: Vec<String> = net
        .iter()
        .map(|row| {
            let ids: Vec<u64> = row.iter().map(|p| w.pt(*p)).collect();
            format!("({})", list(&ids))
        })
        .collect();
    let (v_knots, v_mults) = distinct_knots(&kv);
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
        join(surface_rows),
        ones(ROUND + 7),
        join(v_mults.iter().map(|m| m.to_string()).collect()),
        reals(&periodic_knots(ROUND)),
        reals(&v_knots)
    ));
    let (t0, n0, _) = frame(0.0);
    let v_ring = w.vertex(tube(0.0, 0.0, COIL_TUBE));
    let ring = w.circle(tube(0.0, 0.0, 0.0), t0, n0, COIL_TUBE);
    let e_ring = w.add(format!("EDGE_CURVE('',#{v_ring},#{v_ring},#{ring},.T.)"));
    let cut_ids: Vec<u64> = cut.iter().map(|p| w.pt(*p)).collect();
    let cut_curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({}),({}),.UNSPECIFIED.)",
        list(&cut_ids),
        ones(CUT_POINTS + 7),
        reals(&periodic_knots(CUT_POINTS))
    ));
    let v_cut = w.vertex(cut_at(0.0));
    let e_cut = w.add(format!("EDGE_CURVE('',#{v_cut},#{v_cut},#{cut_curve},.T.)"));
    // The surface's normal points out of the wire: round it (u) then along it (v).
    let oe_start = w.oe(e_ring, true);
    let start = w.bound(&[oe_start], false, true);
    let oe_end = w.oe(e_cut, false);
    let end = w.bound(&[oe_end], false, true);
    let wire = w.face(&[start, end], surface, true);
    let cap_plane = w.plane(tube(0.0, 0.0, 0.0), neg(t0), n0);
    let oe_cap = w.oe(e_ring, false);
    let cap_bound = w.bound(&[oe_cap], true, true);
    let cap = w.face(&[cap_bound], cap_plane, true);
    let end_plane = w.plane([0.0, 0.0, z_cut], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let oe_top = w.oe(e_cut, true);
    let top_bound = w.bound(&[oe_top], true, true);
    let top = w.face(&[top_bound], end_plane, true);
    let shell = closed_shell(&mut w, &[wire, cap, top]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wire',#{shell})"));
    w.file_in(&[solid], 1e-5, false)
}

/// The pin's #23038: a coil spring wire written as one face bounded by the cap's circle and
/// the cut, each a closed edge once round the wire, with no seam edge between them, is one
/// closed solid of the volume of the wire below its end plane (to 1 %, the fit's own error),
/// its surface on the wire's tube or a little inside or outside it. Two loops that each go
/// once round a closed surface bound a band of it, joined by a seam along the surface's own
/// iso line; where the surface lies off the loops' vertices by more than the uncertainty the
/// seam still starts at each vertex's foot on the surface.
#[test]
fn a_coil_spring_wire_bounded_by_two_closed_edges_and_no_seam_is_its_wire() {
    let mut failed = Vec::new();
    for (pitch, spans, scale, z_cut) in [
        (3.0, 16, 1.0, 4.98),
        (3.0, 16, 0.998, 4.98),
        (3.0, 22, 0.998, 4.98),
        (1.125, 22, 0.996, 1.62),
        (1.125, 22, 1.002, 1.62),
    ] {
        let want = coil_wire_volume_below(pitch, z_cut) * scale * scale;
        let case = format!("pitch {pitch}, {spans} spans, scale {scale}");
        match try_built(&two_bound_coil_wire(pitch, spans, scale, z_cut)) {
            Err(e) => failed.push(format!("{case}: {e} ({})", e.name())),
            Ok(b) => {
                let got = vol(&b);
                if (got - want).abs() > 0.01 * want {
                    failed.push(format!("{case}: {got} against {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

fn dot3(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn unit3(a: V) -> V {
    let l = dot3(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// The lens of the pin's #22669 on the sphere of radius 100 about the origin, bounded by two
/// circle arcs that meet at A = (60, 69.28, −40) and B = (60, 69.28, 40): the sphere's circle
/// in the plane x = 60 from A to B through (60, 80, 0), and its circle through B, (`x1`, y, 0)
/// and A back to A. The sphere's frame has its axis along `pole` and its reference direction
/// +z. Written as an open shell, or `closed` by the two planes of the circles, which meet along
/// AB. Returns the file and, in closed form (Gauss-Bonnet), the lens's area, the closed
/// wedge's area and its volume.
fn sphere_lens(x1: f64, pole: V, closed: bool) -> (Exchange, f64, f64, f64) {
    let (radius, x0) = (100.0_f64, 60.0_f64);
    let r1 = (radius * radius - x0 * x0).sqrt();
    let (a, b) = (
        [x0, r1 * 0.75_f64.sqrt(), -0.5 * r1],
        [x0, r1 * 0.75_f64.sqrt(), 0.5 * r1],
    );
    let p = [x1, (radius * radius - x1 * x1).sqrt(), 0.0];
    let n = unit3(cross3(sub3(a, p), sub3(b, p)));
    let d = dot3(n, p);
    let c2 = [n[0] * d, n[1] * d, n[2] * d];
    let r2 = (radius * radius - d * d).sqrt();
    let t1 = unit3(cross3([1.0, 0.0, 0.0], sub3(a, [x0, 0.0, 0.0])));
    let t2 = unit3(cross3(sub3(a, c2), n));
    let alpha = fmath::acos(dot3(t1, t2));
    let phi1 = PI / 3.0;
    let phi2 = fmath::acos(dot3(unit3(sub3(b, c2)), unit3(sub3(a, c2))));
    let lens = radius * radius * (2.0 * alpha - x0 / radius * phi1 + d.abs() / radius * phi2);
    let segment = |r: f64, phi: f64| 0.5 * r * r * (phi - fmath::sin(phi));
    let (s1, s2) = (segment(r1, phi1), segment(r2, phi2));
    let area = lens + s1 + s2;
    let volume = (radius * lens - x0 * s1 + d.abs() * s2) / 3.0;

    let mut w = W::default();
    let (va, vb) = (w.vertex(a), w.vertex(b));
    let k1 = w.circle([x0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], r1);
    let arc1 = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k1},.T.)"));
    let k2 = w.circle(c2, n, unit3(sub3(b, c2)), r2);
    let arc2 = w.add(format!("EDGE_CURVE('',#{vb},#{va},#{k2},.T.)"));
    let fs = w.axis([0.0; 3], unit3(pole), [0.0, 0.0, 1.0]);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{fs},{})", real(radius)));
    let (o1, o2) = (w.oe(arc1, true), w.oe(arc2, true));
    let bound = w.bound(&[o1, o2], false, true);
    let lens_face = w.face(&[bound], sphere, true);
    let item = if closed {
        let chord = w.line_edge((va, a), (vb, b), true);
        let plane1 = w.plane([x0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let plane2 = w.plane(c2, unit3(c2), unit3(sub3(b, c2)));
        let (o1, o2) = (w.oe(arc1, false), w.oe(chord, true));
        let bound = w.bound(&[o1, o2], false, true);
        let side1 = w.face(&[bound], plane1, true);
        let (o1, o2) = (w.oe(arc2, false), w.oe(chord, false));
        let bound = w.bound(&[o1, o2], false, true);
        let side2 = w.face(&[bound], plane2, true);
        let shell = closed_shell(&mut w, &[lens_face, side1, side2]);
        w.add(format!("MANIFOLD_SOLID_BREP('wedge',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{lens_face}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('lens',(#{shell}))"))
    };
    (w.file(&[item]), lens, area, volume)
}

/// The pin's #22812 (#22669): a sphere face whose sphere's frame holds its pole inside the
/// face reads as the same face as with the pole outside: the issue's lens with the pole at
/// (100, 0, 0), outside it, then with the pole inside, on the lens up to x = 62 and on the
/// thinner one up to x = 61 (whose arcs pass 0.6 mm from the pole), each as a sheet and
/// closed. The pin refused the sheet ("a loop round a pole that misses its seam's angle") and
/// read the closed wedge open before the fix.
#[test]
fn a_sphere_face_that_holds_its_frames_pole_reads_as_with_the_pole_outside() {
    let mut failed = Vec::new();
    for (x1, pole) in [
        (62.0, [1.0, 0.0, 0.0]),
        (62.0, [61.0, 79.6806, 0.0]),
        (61.0, [60.5, 79.6225, 0.0]),
    ] {
        for closed in [false, true] {
            let case = format!("x1 {x1}, pole {pole:?}, closed {closed}");
            let (ex, lens, area, volume) = sphere_lens(x1, pole, closed);
            let s = match try_built(&ex) {
                Ok(s) => s,
                Err(e) => {
                    failed.push(format!("{case}: {e} ({})", e.name()));
                    continue;
                }
            };
            let kind = if closed {
                SolidOrSheet::Solid
            } else {
                SolidOrSheet::Sheet
            };
            if s.kind != kind || !s.findings.list.is_empty() {
                failed.push(format!("{case}: {:?} {:?}", s.kind, s.findings.list));
                continue;
            }
            let rel = |got: f64, want: f64| (got - want).abs() / want.abs();
            if closed {
                let (a, v) = (sheet_area(&s), vol(&s));
                if rel(a, area) > 1e-6 || rel(v, volume) > 1e-6 {
                    failed.push(format!(
                        "{case}: area {a} vs {area}, volume {v} vs {volume}"
                    ));
                }
            } else {
                let a = sheet_area(&s);
                if rel(a, lens) > 1e-6 {
                    failed.push(format!("{case}: area {a} vs {lens}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A ball of radius 10 about the origin cut flat at x = 6 (the pin's #25090), the sphere face
/// bounded by the cut's circle alone, run clockwise about the sphere's outward normal, with no
/// seam edge, and the flat running it counter-clockwise about its own: its sphere's frame
/// `frame_z` along `z`, along `x` (where the circle is a latitude and winds) or oblique. With
/// `closed` the two make the ball less its cap past the cut; the sphere face alone is a sheet.
fn ball_cut_flat(frame_z: V, closed: bool) -> Exchange {
    let mut w = W::default();
    let x = [1.0, 0.0, 0.0];
    let rr = 8.0;
    let v = w.vertex([6.0, 0.0, rr]);
    let k = w.circle([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0], rr);
    let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
    let hint = if frame_z == x { [0.0, 0.0, 1.0] } else { x };
    let a = w.axis([0.0; 3], frame_z, hint);
    let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"));
    let o = w.oe(rim, false);
    let bx = w.bound(&[o], true, true);
    let ball = w.face(&[bx], sphere, true);
    let item = if closed {
        let plane = w.plane([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0]);
        let o = w.oe(rim, true);
        let bx = w.bound(&[o], true, true);
        let flat = w.face(&[bx], plane, true);
        let shell = closed_shell(&mut w, &[ball, flat]);
        w.add(format!("MANIFOLD_SOLID_BREP('cut',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{ball}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('cut',(#{shell}))"))
    };
    w.file(&[item])
}

/// The pin's #25090 (`complete_sphere_outside`, `patch_beside`, `plane_settled`): the ball
/// cut flat is the ball less its cap, in every frame. The flat's loop is proved the right way
/// round, so the sphere face's clockwise loop bounds the rest of the sphere: its sphere is
/// seated with the axis into the cap and the face gets its seam to the lower pole. Before, a
/// frame whose axis the circle does not wind round read the face as the cap turned over, a
/// solid of the cap alone with no finding. Volume `4/3 pi 1000 - pi 16 (30 - 4) / 3`, area
/// `4 pi 100 - 2 pi 10 4 + pi 64`.
#[test]
fn a_ball_cut_flat_is_the_ball_less_its_cap() {
    let cap = PI * 16.0 * 26.0 / 3.0;
    let want_v = 4.0 / 3.0 * PI * 1000.0 - cap;
    let want_a = 400.0 * PI - 80.0 * PI + 64.0 * PI;
    for frame_z in [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [0.48, 0.6, 0.64],
        [0.0, -0.6, 0.8],
    ] {
        let s = built(&ball_cut_flat(frame_z, true));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{frame_z:?}");
        assert!(
            s.findings.list.is_empty(),
            "{frame_z:?}: {:?}",
            s.findings.list
        );
        assert!(s.raised.is_empty(), "{frame_z:?}: {:?}", s.raised);
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{frame_z:?}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{frame_z:?}: {}",
            sheet_area(&s)
        );
    }
}

/// With no face beside it to settle the loop's way round, the sphere face is left as read,
/// as the pin leaves it: alone as a sheet, its loop not winding round its sphere's axis, it is
/// the cap (`2 pi 10 4`).
#[test]
fn a_ball_cut_flat_with_no_flat_is_left_as_read() {
    let s = built(&ball_cut_flat([0.0, 0.0, 1.0], false));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    near(sheet_area(&s), 80.0 * PI);
}

/// The pin's #15046: a ball written as two faces on one sphere sharing one loop, the cap past
/// x = 6 and the rest round it, each loop as it bounds its own face (the rest's clockwise about
/// the outward normal). The rest faces the same way on the same sphere, so it is completed
/// into the sphere less the cap: the whole ball, `4/3 pi 1000` and `4 pi 100`. Before, it read
/// as the cap turned over.
#[test]
fn a_ball_as_a_cap_and_the_rest_round_it_is_the_whole_ball() {
    for frame_z in [[0.0, 0.0, 1.0], [0.48, 0.6, 0.64]] {
        let mut w = W::default();
        let x = [1.0, 0.0, 0.0];
        let v = w.vertex([6.0, 0.0, 8.0]);
        let k = w.circle([6.0, 0.0, 0.0], x, [0.0, 0.0, 1.0], 8.0);
        let rim = w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"));
        let a = w.axis([0.0; 3], frame_z, x);
        let sphere = w.add(format!("SPHERICAL_SURFACE('',#{a},10.)"));
        let o = w.oe(rim, false);
        let bx = w.bound(&[o], true, true);
        let rest = w.face(&[bx], sphere, true);
        let o = w.oe(rim, true);
        let bx = w.bound(&[o], true, true);
        let cap = w.face(&[bx], sphere, true);
        let shell = closed_shell(&mut w, &[rest, cap]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('ball',#{shell})"));
        let s = built(&w.file(&[solid]));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{frame_z:?}");
        assert!(
            s.findings.list.is_empty(),
            "{frame_z:?}: {:?}",
            s.findings.list
        );
        let (want_v, want_a) = (4.0 / 3.0 * PI * 1000.0, 400.0 * PI);
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{frame_z:?}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{frame_z:?}: {}",
            sheet_area(&s)
        );
    }
}

/// A ring (major radius 10, tube 2, about `z`) written as two faces on its torus sharing one
/// loop: the patch `u0 <= u <= u0 + pi/2`, `v0 <= v <= v0 + pi/2` (angles), bounded by two
/// arcs round the axis and two round the tube, its loop counter-clockwise about the outward
/// normal, and the rest round it, the same loop run back. With `closed` the two make a solid;
/// else the rest alone is a sheet.
fn ring_patch(u0: f64, v0: f64, closed: bool) -> Exchange {
    use core::f64::consts::FRAC_PI_2;
    let (big, r) = (10.0, 2.0);
    let at = |a: f64, b: f64| -> V {
        let rho = big + r * fmath::cos(b);
        [rho * fmath::cos(a), rho * fmath::sin(a), r * fmath::sin(b)]
    };
    let (u1, v1) = (u0 + FRAC_PI_2, v0 + FRAC_PI_2);
    let mut w = W::default();
    let [a, b, c, d] = [at(u0, v0), at(u1, v0), at(u1, v1), at(u0, v1)].map(|p| w.vertex(p));
    let ring = |w: &mut W, v: f64| {
        w.circle(
            [0.0, 0.0, r * fmath::sin(v)],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            big + r * fmath::cos(v),
        )
    };
    let tube = |w: &mut W, u: f64| {
        let radial = [fmath::cos(u), fmath::sin(u), 0.0];
        w.circle(
            [big * fmath::cos(u), big * fmath::sin(u), 0.0],
            [fmath::sin(u), -fmath::cos(u), 0.0],
            radial,
            r,
        )
    };
    let k = ring(&mut w, v0);
    let e1 = w.add(format!("EDGE_CURVE('',#{a},#{b},#{k},.T.)"));
    let k = tube(&mut w, u1);
    let e2 = w.add(format!("EDGE_CURVE('',#{b},#{c},#{k},.T.)"));
    let k = ring(&mut w, v1);
    let e3 = w.add(format!("EDGE_CURVE('',#{d},#{c},#{k},.T.)"));
    let k = tube(&mut w, u0);
    let e4 = w.add(format!("EDGE_CURVE('',#{a},#{d},#{k},.T.)"));
    let ax = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let torus = w.add(format!("TOROIDAL_SURFACE('',#{ax},10.,2.)"));
    let oes = [
        w.oe(e4, true),
        w.oe(e3, true),
        w.oe(e2, false),
        w.oe(e1, false),
    ];
    let bx = w.bound(&oes, true, true);
    let rest = w.face(&[bx], torus, true);
    let item = if closed {
        let oes = [
            w.oe(e1, true),
            w.oe(e2, true),
            w.oe(e3, false),
            w.oe(e4, false),
        ];
        let bx = w.bound(&oes, true, true);
        let patch = w.face(&[bx], torus, true);
        let shell = closed_shell(&mut w, &[patch, rest]);
        w.add(format!("MANIFOLD_SOLID_BREP('ring',#{shell})"))
    } else {
        let shell = w.add(format!("OPEN_SHELL('',(#{rest}))"));
        w.add(format!("SHELL_BASED_SURFACE_MODEL('ring',(#{shell}))"))
    };
    w.file(&[item])
}

/// The pin's #17930 (`complete_outsides`, `widest_free`, `torus_seams`): a ring written as a
/// patch and the rest round it is the whole ring, wherever the patch lies. The rest's loop
/// runs clockwise and the patch beside it, on the same torus facing the same way, settles
/// that: it gets the torus's two seams through the middle of the widest stretches of `u` and
/// `v` its loop leaves free, and its loop becomes a hole. Before, the rest read as the patch
/// turned over and the solid was refused, its volume enclosure holding zero. Volume and area
/// `2 pi^2 10 4` and `4 pi^2 20`.
#[test]
fn a_ring_as_a_patch_and_the_rest_round_it_is_the_whole_ring() {
    let want_v = 2.0 * PI * PI * 10.0 * 4.0;
    let want_a = 4.0 * PI * PI * 20.0;
    for (u0, v0) in [(0.0, 0.0), (3.0, 1.5), (5.5, 4.0)] {
        let s = built(&ring_patch(u0, v0, true));
        assert_eq!(s.kind, SolidOrSheet::Solid, "{u0} {v0}");
        assert!(
            (vol(&s) - want_v).abs() < 1e-6 * want_v,
            "{u0} {v0}: {}",
            vol(&s)
        );
        assert!(
            (sheet_area(&s) - want_a).abs() < 1e-6 * want_a,
            "{u0} {v0}: {}",
            sheet_area(&s)
        );
    }
}

/// With no face beside it to settle the loop's way round, the rest is left as read, as the
/// pin leaves it: alone as a sheet it is the patch, `2 (pi/2) (10 pi/2 + 2)`.
#[test]
fn a_ring_rest_with_no_patch_is_left_as_read() {
    let s = built(&ring_patch(0.0, 0.0, false));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    near(sheet_area(&s), PI * (5.0 * PI + 2.0));
}

/// A corner of the square sheet [`touching_holes`] writes, or a point of its own.
#[derive(Clone, Copy)]
enum Pt {
    Corner(usize),
    At(V),
}

/// A square sheet, 10 on a side in z = 0, with triangular holes, each written as a bound of
/// its own, clockwise about +z, through the corners it names: such a hole touches the outer
/// loop there.
fn touching_holes(holes: &[[Pt; 3]]) -> Exchange {
    let mut w = W::default();
    let p = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ];
    let v: Vec<(u64, V)> = p.iter().map(|&q| (w.vertex(q), q)).collect();
    let outer: Vec<u64> = (0..4)
        .map(|k| {
            let e = w.line_edge(v[k], v[(k + 1) % 4], true);
            w.oe(e, true)
        })
        .collect();
    let mut bounds = vec![w.bound(&outer, true, true)];
    for hole in holes {
        let at: Vec<(u64, V)> = hole
            .iter()
            .map(|pt| match *pt {
                Pt::Corner(k) => v[k],
                Pt::At(q) => (w.vertex(q), q),
            })
            .collect();
        let oes: Vec<u64> = (0..3)
            .map(|k| {
                let e = w.line_edge(at[k], at[(k + 1) % 3], true);
                w.oe(e, true)
            })
            .collect();
        bounds.push(w.bound(&oes, false, true));
    }
    let plane = w.plane([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&bounds, plane, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    w.file(&[model])
}

/// Holes written as bounds of their own that touch the outer loop at one corner each (one,
/// then two at two corners) are one loop through each corner twice, as ISO 10303-42 and the
/// kernel have such a face: the sheet is the square less the holes (21/2 and 9), and says so.
#[test]
fn holes_that_touch_the_outer_loop_at_a_vertex_are_one_loop_with_it() {
    let first = [
        Pt::Corner(0),
        Pt::At([2.0, 5.0, 0.0]),
        Pt::At([5.0, 2.0, 0.0]),
    ];
    let second = [
        Pt::Corner(1),
        Pt::At([6.0, 2.0, 0.0]),
        Pt::At([9.0, 5.0, 0.0]),
    ];
    for holes in [vec![first], vec![first, second]] {
        let s = try_built(&touching_holes(&holes)).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
        assert_eq!(s.kind, SolidOrSheet::Sheet);
        let n = holes.len();
        assert_eq!(counts(&s), [1, 1, 1, 4 + 3 * n, 4 + 2 * n]);
        let face = s.body.faces().next().unwrap();
        assert_eq!(face.loops().count(), 1);
        let want = 100.0 - [10.5, 9.0].iter().take(n).sum::<f64>();
        let got = sheet_area(&s);
        assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
        assert!(
            s.notes
                .iter()
                .any(|n| matches!(n, Note::LoopsJoined { .. }))
        );
    }
}

/// A hole that touches the outer loop at two corners cuts the face in two, which is two faces
/// and not one loop: it is left as written, and the face is refused as before.
#[test]
fn a_hole_touching_the_outer_loop_twice_is_left_as_written() {
    let hole = [Pt::Corner(0), Pt::At([5.0, 3.0, 0.0]), Pt::Corner(1)];
    let got = try_built(&touching_holes(&[hole])).map(|b| b.notes);
    assert!(
        matches!(&got, Err(e) if e.name() == "vertex_on_two_loops"),
        "{got:?}"
    );
}

/// One face of `surface` bounded by a slit alone: an arc of the circle about `c` (normal `z`,
/// `x` its start direction, radius `r`) from angle `t0` to `t1` (one vertex when they are a
/// turn apart), out and back, closed as a solid with `same_sense`.
#[allow(clippy::too_many_arguments)]
fn slit_face(
    c: V,
    z: V,
    x: V,
    r: f64,
    [t0, t1]: [f64; 2],
    surface: &dyn Fn(&mut W) -> u64,
    same_sense: bool,
) -> Result<Built, BuildError> {
    let mut w = W::default();
    let y = [
        z[1] * x[2] - z[2] * x[1],
        z[2] * x[0] - z[0] * x[2],
        z[0] * x[1] - z[1] * x[0],
    ];
    let p = |t: f64| {
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        [
            c[0] + r * (ct * x[0] + st * y[0]),
            c[1] + r * (ct * x[1] + st * y[1]),
            c[2] + r * (ct * x[2] + st * y[2]),
        ]
    };
    let va = w.vertex(p(t0));
    let vb = if (t1 - t0 - 2.0 * PI).abs() < 1e-12 {
        va
    } else {
        w.vertex(p(t1))
    };
    let k = w.circle(c, z, x, r);
    let e = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{k},.T.)"));
    let (o1, o2) = (w.oe(e, true), w.oe(e, false));
    let bound = w.bound(&[o1, o2], true, true);
    let s = surface(&mut w);
    let face = w.face(&[bound], s, same_sense);
    let shell = closed_shell(&mut w, &[face]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('slit',#{shell})"));
    try_built(&w.file(&[solid]))
}

fn torus_10_2(w: &mut W) -> u64 {
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    w.add(format!("TOROIDAL_SURFACE('',#{a},10.,2.)"))
}

fn sphere_5(w: &mut W) -> u64 {
    let a = w.axis([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    w.add(format!("SPHERICAL_SURFACE('',#{a},5.)"))
}

/// The pin's `complete_slits` (#21218): a face bounded by a slit alone, out along an arc and
/// straight back, is the whole of its closed surface. On a ring torus (R 10, r 2) the slit
/// lies on a circle round the tube (part of it, or all of it on one vertex) or round the axis
/// (on the top, or the outer equator): the circle is closed and the other circle through the
/// slit's start is the second seam. On a sphere (r 5) the slit lies on part of a meridian, run
/// on to both poles, or on a great circle off every meridian, the sphere seated on it. Truth:
/// `2 pi^2 R r^2` and `4/3 pi r^3`, both face senses, no findings. Before, the sphere's built
/// with no volume and the torus's sign was undecided.
#[test]
fn a_face_bounded_by_a_slit_alone_is_its_whole_closed_surface() {
    let u: f64 = 0.3;
    let radial = [fmath::cos(u), fmath::sin(u), 0.0];
    let tangent = [-fmath::sin(u), fmath::cos(u), 0.0];
    let on_ring = [10.0 * radial[0], 10.0 * radial[1], 0.0];
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half = 0.5f64.sqrt();
    let torus = 2.0 * PI * PI * 10.0 * 4.0;
    let ball = 4.0 / 3.0 * PI * 125.0;
    #[allow(clippy::type_complexity)]
    let cases: [(&str, V, V, V, f64, [f64; 2], &dyn Fn(&mut W) -> u64, f64); 7] = [
        (
            "tube arc",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 1.4],
            &torus_10_2,
            torus,
        ),
        (
            "whole tube circle",
            on_ring,
            tangent,
            radial,
            2.0,
            [0.2, 0.2 + 2.0 * PI],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the top",
            [0.0, 0.0, 2.0],
            z,
            x,
            10.0,
            [0.4, 2.0],
            &torus_10_2,
            torus,
        ),
        (
            "arc round the outer equator",
            [0.0; 3],
            z,
            x,
            12.0,
            [0.4, 2.0],
            &torus_10_2,
            torus,
        ),
        (
            "part of a meridian",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 1.0],
            &sphere_5,
            ball,
        ),
        (
            "a meridian to its pole",
            [0.0; 3],
            [0.0, -1.0, 0.0],
            x,
            5.0,
            [0.3, 0.5 * PI],
            &sphere_5,
            ball,
        ),
        (
            "a great circle off the meridians",
            [0.0; 3],
            [0.0, -half, half],
            x,
            5.0,
            [0.2, 1.1],
            &sphere_5,
            ball,
        ),
    ];
    for (label, c, n, x, r, ts, surface, want) in cases {
        for same_sense in [true, false] {
            let s = slit_face(c, n, x, r, ts, surface, same_sense)
                .unwrap_or_else(|e| panic!("{label} {same_sense}: {e} ({})", e.name()));
            assert!(
                s.findings.list.is_empty(),
                "{label} {same_sense}: {:?}",
                s.findings.list
            );
            assert!(
                (vol(&s) - want).abs() <= 1e-9 * want,
                "{label} {same_sense}: {} vs {want}",
                vol(&s)
            );
        }
    }
}

/// A slit off its surface's seam lines (on a sphere, an arc of a small circle, no great
/// circle) bounds no whole surface the build can close: it waits for a seam
/// (`step_waits_seamless`), as the pin refuses it ("a face bounded by a slit off its
/// surface's seam lines"), never a body of no volume.
#[test]
fn a_slit_off_its_surfaces_seam_lines_waits_for_a_seam() {
    let e = slit_face(
        [0.0, 0.0, 3.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        4.0,
        [0.2, 1.4],
        &sphere_5,
        true,
    )
    .map(|_| ())
    .unwrap_err();
    assert!(
        matches!(
            e,
            BuildError::Pending {
                waits: Waits::Seamless,
                ..
            }
        ),
        "{e:?}"
    );
}

/// The control points of the octagon of radius 5 at height `z`, its first three repeated at
/// the end, as exporters write a closed uniform cubic.
fn wrapped_octagon(z: f64) -> Vec<V> {
    let octagon: Vec<V> = (0..8)
        .map(|k| f64::from(k) * PI / 4.0)
        .map(|t| [5.0 * fmath::cos(t), 5.0 * fmath::sin(t), z])
        .collect();
    octagon
        .iter()
        .chain(octagon.iter().take(3))
        .copied()
        .collect()
}

/// The area the closed uniform cubic on `wrapped_octagon` bounds: `1/2 int (x y' - y x') dt`
/// over its eight spans, each a cubic, so 3-point Gauss-Legendre is exact.
fn octagon_spline_area() -> f64 {
    let p = wrapped_octagon(0.0);
    let gauss = [
        (-(0.6f64.sqrt()), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        (0.6f64.sqrt(), 5.0 / 9.0),
    ];
    let mut area = 0.0;
    for i in 0..8 {
        let q = &p[i..i + 4];
        for (x, wt) in gauss {
            let t = 0.5 * (x + 1.0);
            let s = 1.0 - t;
            let b = [
                s * s * s / 6.0,
                (3.0 * t * t * t - 6.0 * t * t + 4.0) / 6.0,
                (-3.0 * t * t * t + 3.0 * t * t + 3.0 * t + 1.0) / 6.0,
                t * t * t / 6.0,
            ];
            let d = [
                -s * s / 2.0,
                (9.0 * t * t - 12.0 * t) / 6.0,
                (-9.0 * t * t + 6.0 * t + 3.0) / 6.0,
                t * t / 2.0,
            ];
            let at = |c: usize, w: &[f64; 4]| (0..4).map(|j| w[j] * q[j][c]).sum::<f64>();
            area += 0.5 * wt * 0.5 * (at(0, &b) * at(1, &d) - at(1, &b) * at(0, &d));
        }
    }
    area
}

/// A closed uniform cubic on `wrapped_octagon(z)` (unclamped knots 0..14, as written) and the
/// edge round it from its domain's start, `(P0 + 4 P1 + P2) / 6`.
fn octagon_edge(w: &mut W, z: f64) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    let k = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ));
    let o = wrapped_octagon(z);
    let v = w.vertex([
        (o[0][0] + 4.0 * o[1][0] + o[2][0]) / 6.0,
        (o[0][1] + 4.0 * o[1][1] + o[2][1]) / 6.0,
        z,
    ]);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
}

/// The ruled spline between `rows` of `wrapped_octagon`'s control points, closed in v.
fn octagon_ruled(w: &mut W, rows: [Vec<V>; 2]) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let rows: Vec<String> = rows
        .iter()
        .map(|r| {
            let pts: Vec<u64> = r.iter().map(|p| w.pt(*p)).collect();
            format!("({})", list(&pts))
        })
        .collect();
    w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,3,({}),.RULED_SURF.,.F.,.T.,.F.,(2,2),({ones}),(0.,1.),({knots}),.UNSPECIFIED.)",
        rows.join(",")
    ))
}

/// Pin `a_spline_closed_in_v_without_a_seam_gets_one`: a prism over a closed periodic cubic
/// (an octagon's uniform B-spline, written unclamped with `v_closed` .T.) from z = 0 to 4,
/// its side a ruled spline closed in v bounded by the two closed curves without a seam edge,
/// closed by two planar caps. Built, with no findings: the side gets its seam, and the
/// volume is the curve's area (Green, exact Gauss) times 4.
#[test]
fn a_spline_closed_in_v_without_a_seam_is_the_prism() {
    let mut w = W::default();
    let (bottom, top) = (octagon_edge(&mut w, 0.0), octagon_edge(&mut w, 4.0));
    let surface = octagon_ruled(&mut w, [wrapped_octagon(0.0), wrapped_octagon(4.0)]);
    // The side's normal points in: same_sense .F.; outward, the bottom curve runs
    // counter-clockwise about +z, the top clockwise.
    let (x, y) = (w.oe(bottom, true), w.oe(top, false));
    let (bx, by) = (w.bound(&[x], true, true), w.bound(&[y], false, true));
    let side = w.face(&[bx, by], surface, false);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(bottom, false);
    let bx = w.bound(&[x], true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(top, true);
    let bx = w.bound(&[x], true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('prism',#{shell})"));
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s)[2..], [3, 3, 2]);
    let want = 4.0 * octagon_spline_area();
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_spline_cone_closed_in_v_gets_a_seam_to_its_apex`: a cone as a B-spline surface
/// closed in v whose first u row collapses to its apex, bounded by its base curve alone and a
/// planar cap. Built, with no findings: the surface is taken with u and v exchanged so its
/// apex is a pole in v, a seam runs from the base curve's vertex to a new vertex at the apex,
/// and the volume is a third of the base's area times the height 4.
#[test]
fn a_spline_cone_closed_in_v_is_the_cone_to_its_apex() {
    let mut w = W::default();
    let edge = octagon_edge(&mut w, 0.0);
    let apex = vec![[0.0, 0.0, 4.0]; 11];
    let surface = octagon_ruled(&mut w, [apex, wrapped_octagon(0.0)]);
    let x = w.oe(edge, true);
    let bx = w.bound(&[x], true, true);
    let side = w.face(&[bx], surface, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(edge, false);
    let bx = w.bound(&[x], true, true);
    let cap = w.face(&[bx], plane, false);
    let shell = closed_shell(&mut w, &[side, cap]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cone',#{shell})"));
    let s = built(&w.file(&[solid]));
    // The base curve, the seam and the apex's collapsed edge (the pin keeps no edge there).
    assert_eq!(counts(&s)[2..], [2, 3, 2]);
    let want = 4.0 * octagon_spline_area() / 3.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// A closed uniform cubic on `wrapped_octagon(z)` and the edge round it from the point at
/// knot `3 + k`, `(P_k + 4 P_{k+1} + P_{k+2}) / 6`: off the curve's domain start for `k > 0`.
fn octagon_edge_from(w: &mut W, z: f64, k: usize) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    let c = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ));
    let o = wrapped_octagon(z);
    let v = w.vertex([
        (o[k][0] + 4.0 * o[k + 1][0] + o[k + 2][0]) / 6.0,
        (o[k][1] + 4.0 * o[k + 1][1] + o[k + 2][1]) / 6.0,
        z,
    ]);
    w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
}

/// The closed uniform cubic on `wrapped_octagon(z)`, as written.
fn octagon_curve(w: &mut W, z: f64) -> u64 {
    let knots = (0..15)
        .map(|k| real(f64::from(k)))
        .collect::<Vec<_>>()
        .join(",");
    let ones = vec!["1"; 15].join(",");
    let pts: Vec<u64> = wrapped_octagon(z).iter().map(|p| w.pt(*p)).collect();
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({ones}),({knots}),.UNSPECIFIED.)",
        list(&pts)
    ))
}

/// The point of `octagon_curve(z)` at knot `3 + k`: `(P_k + 4 P_{k+1} + P_{k+2}) / 6`.
fn octagon_knot_point(z: f64, k: usize) -> V {
    let o = wrapped_octagon(z);
    [
        (o[k][0] + 4.0 * o[k + 1][0] + o[k + 2][0]) / 6.0,
        (o[k][1] + 4.0 * o[k + 1][1] + o[k + 2][1]) / 6.0,
        z,
    ]
}

/// The prism of `a_spline_closed_in_v_without_a_seam_is_the_prism` from z = 0 to 4, each rim
/// the loop `rim(w, z)` gives (its edges the curve's way, counter-clockwise about +z), in a
/// file of `uncertainty`.
fn octagon_prism(rim: impl Fn(&mut W, f64) -> Vec<u64>, uncertainty: f64) -> Built {
    let mut w = W::default();
    let (bottom, top) = (rim(&mut w, 0.0), rim(&mut w, 4.0));
    let surface = octagon_ruled(&mut w, [wrapped_octagon(0.0), wrapped_octagon(4.0)]);
    let ring = |w: &mut W, edges: &[u64], forward: bool| -> Vec<u64> {
        let mut uses: Vec<u64> = edges.iter().map(|&e| w.oe(e, forward)).collect();
        if !forward {
            uses.reverse();
        }
        uses
    };
    let (x, y) = (ring(&mut w, &bottom, true), ring(&mut w, &top, false));
    let (bx, by) = (w.bound(&x, true, true), w.bound(&y, false, true));
    let side = w.face(&[bx, by], surface, false);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = ring(&mut w, &bottom, false);
    let bx = w.bound(&x, true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = ring(&mut w, &top, true);
    let bx = w.bound(&x, true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('prism',#{shell})"));
    built(&w.file_in(&[solid], uncertainty, false))
}

/// Pin `a_closed_edge_whose_vertex_is_off_its_closed_splines_seam_starts_there`: each rim is
/// one closed edge on the closed spline, its one vertex half way round the curve (at knot 7 of
/// the domain 3..11), not at the curve's closing point. The edge is the whole curve started
/// at its vertex (the curve restarted there, the same points), so the prism is built with no
/// findings and nothing raised, and its volume is the curve's area (Green, exact Gauss) times
/// 4. Before, the edge ran from the curve's closing point, its vertex 5 mm off both ends, and
/// the shell's volume sign was undecided.
#[test]
fn a_closed_edge_whose_vertex_is_off_its_closed_splines_seam_starts_there() {
    let want = 4.0 * octagon_spline_area();
    for k in [0, 4] {
        let s = octagon_prism(
            |w, z| {
                let c = octagon_curve(w, z);
                let v = w.vertex(octagon_knot_point(z, k));
                vec![w.add(format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))]
            },
            1e-7,
        );
        assert!(s.raised.is_empty(), "{:?}", s.raised);
        assert!(
            (vol(&s) - want).abs() <= 1e-9 * want,
            "{k}: {} vs {want}",
            vol(&s)
        );
        // At the closing point the side's seam meets the rims at their vertices; half way
        // round, it runs on the surface's form start line and cuts each rim there.
        let want_counts = if k == 0 { [3, 3, 2] } else { [3, 5, 4] };
        assert_eq!(counts(&s)[2..], want_counts, "{k}");
    }
}

/// Pin `an_edge_to_a_vertex_a_hair_off_a_closed_splines_seam_ends_at_the_seam`: each rim is two
/// edges on the closed spline, between a vertex half way round and one 5 µm off the curve's
/// closing point, within the file's 1e-3 mm. The edge to that vertex runs to the curve's end
/// and the next from its start, not refused as crossing the closing point: the prism is
/// built with no findings, and its volume is the curve's area times 4.
#[test]
fn an_edge_to_a_vertex_a_hair_off_a_closed_splines_seam_ends_at_the_seam() {
    let want = 4.0 * octagon_spline_area();
    let s = octagon_prism(
        |w, z| {
            let c = octagon_curve(w, z);
            let start = octagon_knot_point(z, 0);
            let mid = w.vertex(octagon_knot_point(z, 4));
            let off = w.vertex([start[0] + 5e-6, start[1], z]);
            vec![
                w.add(format!("EDGE_CURVE('',#{mid},#{off},#{c},.T.)")),
                w.add(format!("EDGE_CURVE('',#{off},#{mid},#{c},.T.)")),
            ]
        },
        1e-3,
    );
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_closed_spline_whose_ends_meet_within_the_tolerance_restarts_at_its_vertex`'s open
/// edge: each rim is two edges on the closed spline between vertices at knots 5 and 9 (a
/// quarter and three quarters round), the edge from 9 to 5 the curve's way running across the
/// curve's closing point. That edge is the curve restarted at its start, from 9 round to 5,
/// not the piece from 5 to 9 (the other edge's) turned: the prism is built with no findings,
/// nothing turned, and the curve's volume.
#[test]
fn an_edge_across_a_closed_splines_closing_point_restarts_the_curve_at_its_start() {
    let want = 4.0 * octagon_spline_area();
    let s = octagon_prism(
        |w, z| {
            let c = octagon_curve(w, z);
            let a = w.vertex(octagon_knot_point(z, 2));
            let b = w.vertex(octagon_knot_point(z, 6));
            vec![
                w.add(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)")),
                w.add(format!("EDGE_CURVE('',#{b},#{a},#{c},.T.)")),
            ]
        },
        1e-7,
    );
    assert!(
        !s.notes.iter().any(|n| matches!(n, Note::TurnedEdge { .. })),
        "{:?}",
        s.notes
    );
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// Pin `a_wavy_spline_prism_with_its_seam_gets_no_other`: a prism whose side is a B-spline
/// surface closed round u (its first and last control columns the same), extruded from a
/// closed quintic on 121 points of a wavy outline (radius 5 ± 2 mm, thirty waves round), as a
/// fit-point spline is written; the side's loop has its seam, a line at the knots' start used
/// both ways, in a file of 0.01 mm. The pin counted a turn the loop does not make (its
/// parameters found from the last point's alone settled on another wave) and refused the
/// side. Built with no findings and no seam added: three faces, three edges, two vertices, and
/// the volume the cap's area times 5 (the cap's own area, by the mass integrals).
#[test]
fn a_wavy_spline_prism_with_its_seam_gets_no_other() {
    let n: u32 = 121;
    let outline: Vec<V> = (0..n)
        .map(|k| {
            // The last point is the first, exactly.
            let t = TAU * f64::from(k % (n - 1)) / f64::from(n - 1);
            let r = 5.0 + 2.0 * fmath::sin(30.0 * t);
            [r * fmath::cos(t), r * fmath::sin(t), 0.0]
        })
        .collect();
    // Clamped quintic knots: 0 and 1 six times, evenly between.
    let mults: Vec<&str> = (0..n - 4)
        .map(|k| if k == 0 || k == n - 5 { "6" } else { "1" })
        .collect();
    let knots: Vec<String> = (0..n - 4)
        .map(|k| real(f64::from(k) / f64::from(n - 5)))
        .collect();
    let (mults, knots) = (mults.join(","), knots.join(","));
    let at = |p: V, z: f64| [p[0], p[1], z];
    let mut w = W::default();
    let curve = |w: &mut W, z: f64| {
        let pts: Vec<u64> = outline.iter().map(|p| w.pt(at(*p, z))).collect();
        w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',5,({}),.UNSPECIFIED.,.T.,.F.,({mults}),({knots}),.UNSPECIFIED.)",
            list(&pts)
        ))
    };
    let (v0, v1) = (w.vertex(at(outline[0], 0.0)), w.vertex(at(outline[0], 5.0)));
    let (kb, kt) = (curve(&mut w, 0.0), curve(&mut w, 5.0));
    let bottom = w.add(format!("EDGE_CURVE('',#{v0},#{v0},#{kb},.T.)"));
    let top = w.add(format!("EDGE_CURVE('',#{v1},#{v1},#{kt},.T.)"));
    let seam = w.line_edge((v0, at(outline[0], 0.0)), (v1, at(outline[0], 5.0)), true);
    let rows: Vec<String> = outline
        .iter()
        .map(|p| {
            let (a, b) = (w.pt(at(*p, 0.0)), w.pt(at(*p, 5.0)));
            format!("(#{a},#{b})")
        })
        .collect();
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',5,1,({}),.UNSPECIFIED.,.T.,.F.,.F.,({mults}),(2,2),({knots}),(0.,5.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    // Along the outline (counter-clockwise about +z) and up: the side's normal points out. Its
    // loop runs round the bottom, up the seam, back round the top and down the seam.
    let uses = [
        w.oe(bottom, true),
        w.oe(seam, true),
        w.oe(top, false),
        w.oe(seam, false),
    ];
    let bx = w.bound(&uses, true, true);
    let side = w.face(&[bx], surface, true);
    let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(bottom, false);
    let bx = w.bound(&[x], true, true);
    let cap_b = w.face(&[bx], plane_b, false);
    let plane_t = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let x = w.oe(top, true);
    let bx = w.bound(&[x], true, true);
    let cap_t = w.face(&[bx], plane_t, true);
    let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('wavy prism',#{shell})"));
    let s = built(&w.file_in(&[solid], 0.01, false));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    assert!(s.notes.is_empty(), "{:?}", s.notes);
    let flat: Vec<f64> = std::iter::once(0.0)
        .chain(std::iter::repeat_n(0.0, 5))
        .chain((1..n - 5).map(|k| f64::from(k) / f64::from(n - 5)))
        .chain(std::iter::repeat_n(1.0, 6))
        .collect();
    let want = 5.0 * spline_area(&flat, &outline, 5);
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// The area a closed plane B-spline of degree `p` on the clamped knots `k` and the points
/// `pts` (their x and y) bounds: `1/2 int (x y' - y x') dt`, span by span, the integrand a
/// polynomial of degree `2p - 1`, so Gauss-Legendre of `p` points is exact; the derivative
/// from the difference curve of degree `p - 1` on the knots less their ends.
fn spline_area(k: &[f64], pts: &[V], p: usize) -> f64 {
    let q: Vec<V> = (0..pts.len() - 1)
        .map(|i| {
            let d = p as f64 / (k[i + p + 1] - k[i + 1]);
            sub3(pts[i + 1], pts[i]).map(|x| x * d)
        })
        .collect();
    let kq = &k[1..k.len() - 1];
    let at = |knots: &[f64], ps: &[V], deg: usize, t: f64| -> V {
        let mut v = [0.0; 3];
        for (i, pt) in ps.iter().enumerate() {
            let b = spline_basis(knots, i, deg, t);
            for c in 0..3 {
                v[c] += b * pt[c];
            }
        }
        v
    };
    // Gauss-Legendre on [-1, 1]: the roots of P5 and their weights.
    let r = (5.0 - 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let s = (5.0 + 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let wr = (322.0 + 13.0 * 70.0f64.sqrt()) / 900.0;
    let ws = (322.0 - 13.0 * 70.0f64.sqrt()) / 900.0;
    let gauss = [(-s, ws), (-r, wr), (0.0, 128.0 / 225.0), (r, wr), (s, ws)];
    assert!(p <= 5);
    let mut area = 0.0;
    for span in k.windows(2).filter(|w| w[1] > w[0]) {
        let (a, b) = (span[0], span[1]);
        for (x, wt) in gauss {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let (c, d) = (at(k, pts, p, t), at(kq, &q, p - 1, t));
            area += 0.5 * wt * 0.5 * (b - a) * (c[0] * d[1] - c[1] * d[0]);
        }
    }
    area
}

/// Pin `a_spline_face_whose_side_closes_to_its_vertex_within_the_tolerance_reads_with_an_exact_pole`:
/// a tetrahedron A B C D whose face A B D (on y = 0) is a degree 1 spline whose side at v = 1
/// should be the vertex D, but whose control point over A lies 2e-4 mm off it, in a file of
/// uncertainty 1e-3 mm. That side is made an exact pole at D (the side's farthest point 2e-4
/// off it), then the face is recognised as its plane: one `Recognized` note of the pole's
/// move, built with no findings; the volume is the tetrahedron's, 1000 / 6.
#[test]
fn a_spline_face_whose_side_closes_to_its_vertex_within_the_tolerance_reads_with_an_exact_pole() {
    let (a, bp, c, d) = (
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
    );
    let mut w = W::default();
    let (va, vb, vc, vd) = (w.vertex(a), w.vertex(bp), w.vertex(c), w.vertex(d));
    let edge =
        |w: &mut W, (vp, p): (u64, V), (vq, q): (u64, V)| w.line_edge((vp, p), (vq, q), true);
    let ab = edge(&mut w, (va, a), (vb, bp));
    let ac = edge(&mut w, (va, a), (vc, c));
    let ad = edge(&mut w, (va, a), (vd, d));
    let bc = edge(&mut w, (vb, bp), (vc, c));
    let bd = edge(&mut w, (vb, bp), (vd, d));
    let cd = edge(&mut w, (vc, c), (vd, d));
    let face = |w: &mut W, uses: &[(u64, bool)], surface: u64| {
        let oes: Vec<u64> = uses.iter().map(|&(e, o)| w.oe(e, o)).collect();
        let bound = w.bound(&oes, true, true);
        w.face(&[bound], surface, true)
    };
    let z0 = w.plane(a, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let x0 = w.plane(a, [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let r3 = 1.0 / 3.0_f64.sqrt();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let slope = w.plane(bp, [r3, r3, r3], [-h, h, 0.0]);
    let (p00, p01, p10, p11) = (w.pt(a), w.pt([2e-4, 0.0, 10.0]), w.pt(bp), w.pt(d));
    let spline = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#{p00},#{p01}),(#{p10},#{p11})),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)"
    ));
    let faces = [
        face(&mut w, &[(ac, true), (bc, false), (ab, false)], z0),
        face(&mut w, &[(ad, true), (cd, false), (ac, false)], x0),
        face(&mut w, &[(bc, true), (cd, true), (bd, false)], slope),
        face(&mut w, &[(ab, true), (bd, true), (ad, false)], spline),
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let s = built(&w.file_in(&[solid], 1e-3, false));
    // The pole moved the side's off point by 2e-4 onto D; every control point is then on
    // y = 0, the plane recognised within a rounding.
    assert!(
        matches!(s.notes[..], [Note::Recognized { deviation, .. }] if (deviation - 2e-4).abs() < 1e-12),
        "{:?}",
        s.notes
    );
    assert_eq!(counts(&s)[2..], [4, 6, 4]);
    let want = 1000.0 / 6.0;
    assert!(
        (vol(&s) - want).abs() <= 1e-9 * want,
        "{} vs {want}",
        vol(&s)
    );
}

/// A square tube of side 10 and height 5, its side one degree-1 spline (u round it, v along
/// it) whose first and last control columns lie `gap` apart, with a seam and two plane caps,
/// in a file of accuracy 1e-3: the solid built.
fn square_spline_tube(gap: f64) -> Built {
    {
        let mut w = W::default();
        let sq = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let vs: Vec<[(u64, V); 4]> = [0.0, 5.0]
            .iter()
            .map(|&z| {
                let mut r = [(0, [0.0; 3]); 4];
                for (i, [x, y]) in sq.iter().enumerate() {
                    let p = [*x, *y, z];
                    r[i] = (w.vertex(p), p);
                }
                r
            })
            .collect();
        let rim = |w: &mut W, r: &[(u64, V); 4]| -> Vec<u64> {
            (0..4)
                .map(|i| w.line_edge(r[i], r[(i + 1) % 4], true))
                .collect()
        };
        let (bot, top) = (rim(&mut w, &vs[0]), rim(&mut w, &vs[1]));
        let seam = w.line_edge(vs[0][0], vs[1][0], true);
        let cols: Vec<String> = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [gap, 0.0],
        ]
        .iter()
        .map(|[x, y]| {
            let (a, b) = (w.pt([*x, *y, 0.0]), w.pt([*x, *y, 5.0]));
            format!("(#{a},#{b})")
        })
        .collect();
        let surface = w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(2,1,1,1,2),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)",
            cols.join(",")
        ));
        let mut uses: Vec<u64> = bot.iter().map(|&e| w.oe(e, true)).collect();
        uses.push(w.oe(seam, true));
        for &e in top.iter().rev() {
            uses.push(w.oe(e, false));
        }
        uses.push(w.oe(seam, false));
        let bx = w.bound(&uses, true, true);
        let side = w.face(&[bx], surface, true);
        let plane_b = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let u: Vec<u64> = bot.iter().rev().map(|&e| w.oe(e, false)).collect();
        let bx = w.bound(&u, true, true);
        let cap_b = w.face(&[bx], plane_b, false);
        let plane_t = w.plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let u: Vec<u64> = top.iter().map(|&e| w.oe(e, true)).collect();
        let bx = w.bound(&u, true, true);
        let cap_t = w.face(&[bx], plane_t, true);
        let shell = closed_shell(&mut w, &[side, cap_b, cap_t]);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
        try_built(&w.file_in(&[solid], 1e-3, false)).unwrap_or_else(|e| panic!("{gap}: {e:?}"))
    }
}

/// A spline side whose first and last control columns meet within the file's accuracy but
/// not exactly is closed on itself, both columns made their mean (the pin's
/// `a_spline_surface_whose_ends_meet_within_the_tolerance_is_closed`): it reads as the tube
/// one closed exactly does, noted as built within half the gap of the file's surface, and the
/// volume moves by no more than that over the side. The side's corners are creases either
/// way (a degree-1 net), the one finding both bodies share.
#[test]
fn a_spline_side_whose_ends_meet_within_the_accuracy_is_closed() {
    let exact = square_spline_tube(0.0);
    let near = square_spline_tube(1e-4);
    assert_eq!(counts(&near), counts(&exact));
    assert!(
        !exact
            .notes
            .iter()
            .any(|n| matches!(n, Note::Recognized { .. }))
    );
    let moved: Vec<f64> = near
        .notes
        .iter()
        .filter_map(|n| match n {
            Note::Recognized { deviation, .. } => Some(*deviation),
            _ => None,
        })
        .collect();
    assert_eq!(moved, [5e-5]);
    assert_eq!(near.findings.list, exact.findings.list);
    // The side's area times the move bounds the volume's change.
    assert!((vol(&near) - vol(&exact)).abs() <= 200.0 * 5e-5);
    assert!((vol(&exact) - 500.0).abs() <= 1e-9 * 500.0);
}

/// A unit-free square sheet of side 10 on z = 0 bounded by two edges on one closed degree-1
/// spline round it (its closing point at the origin, its last side coming down x = 0): the
/// first from `a` to `b` and the second from `b` back to `a`, both the curve's way, in a file
/// of 1e-3: the sheet built.
fn square_on_a_closed_spline(a: V, b: V) -> Built {
    let mut w = W::default();
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let pts: Vec<u64> = corners.iter().map(|&p| w.pt(p)).collect();
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.POLYLINE_FORM.,.T.,.F.,(2,1,1,1,2),(0.,1.,2.,3.,4.),.UNSPECIFIED.)",
        list(&pts)
    ));
    let (va, vb) = (w.vertex(a), w.vertex(b));
    let first = w.add(format!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"));
    let second = w.add(format!("EDGE_CURVE('',#{vb},#{va},#{curve},.T.)"));
    let uses = [w.oe(first, true), w.oe(second, true)];
    let bound = w.bound(&uses, true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let open = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
    try_built(&w.file_in(&[model], 1e-3, false)).unwrap_or_else(|e| panic!("{a:?} {b:?}: {e:?}"))
}

/// Pin `an_edge_round_a_closed_spline_between_two_vertices_at_its_seam_is_the_whole_curve`:
/// an edge from a vertex 0.2 µm before the closing point round to one 0.8 µm before it (the
/// 0.6 µm between them a second edge) is the whole curve, its two vertices at the closing
/// point, told from the edge's pieces' certified lengths. It was taken for the 0.2 µm from
/// its start to the closing point, and the sheet was refused. Pin
/// `a_short_edge_across_a_closed_splines_seam_is_that_edge_not_the_whole_curve`: an edge from
/// 0.5 µm before the closing point to 0.5 µm after it is those 1 µm, on the curve restarted at
/// its start, and the rest of the curve the second edge. Both read as the square, area 100.
#[test]
fn edges_between_two_vertices_at_a_closed_splines_seam_are_told_by_their_lengths() {
    let round = square_on_a_closed_spline([0.0, 2e-4, 0.0], [0.0, 8e-4, 0.0]);
    assert_eq!(round.kind, SolidOrSheet::Sheet);
    assert_eq!(counts(&round)[2..], [1, 2, 2]);
    assert!(
        (sheet_area(&round) - 100.0).abs() <= 1e-9 * 100.0,
        "{}",
        sheet_area(&round)
    );
    let across = square_on_a_closed_spline([0.0, 5e-4, 0.0], [5e-4, 0.0, 0.0]);
    assert_eq!(counts(&across)[2..], [1, 2, 2]);
    assert!(
        !across
            .notes
            .iter()
            .any(|n| matches!(n, Note::TurnedEdge { .. }))
    );
    assert!(
        (sheet_area(&across) - 100.0).abs() <= 1e-9 * 100.0,
        "{}",
        sheet_area(&across)
    );
}

/// The pin's `a_spline_edge_that_runs_out_of_its_start_vertex_the_wrong_way_reads_without_a_turn_back`
/// (#19471): a 10 × 20 × 30 mm block, in a file of uncertainty 0.01 mm, whose edge from
/// (0, 0, 30) to (0, 20, 30) is a cubic spline that first runs 1 µm the wrong way (and 1e-9 mm
/// down) before going on to its end, all inside its first Bézier piece. Read, the run out is
/// mirrored through the edge's start, so its curve leaves the vertex the way the edge goes; the
/// block builds with no findings and its volume.
#[test]
fn a_spline_edge_that_runs_out_of_its_start_vertex_the_wrong_way_reads_without_a_turn_back() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    // The first edge box_faces writes runs from corner 4 to corner 6, on its first LINE.
    let (a, z) = ([0.0, 0.0, 30.0], [0.0, 20.0, 30.0]);
    let line =
        w.s.lines()
            .find(|l| l.contains("=LINE("))
            .map(str::to_string)
            .unwrap();
    let id = line.split_once('=').unwrap().0.to_string();
    // Two Bézier pieces along the edge: the first, 1e-4 of the parameter, holds the run out
    // and the turn back.
    let polygon = [
        a,
        [0.0, -1e-3, 30.0 - 1e-9],
        [0.0, 2e-3, 30.0],
        [0.0, 4e-3, 30.0],
        [0.0, 8.0, 30.0],
        [0.0, 14.0, 30.0],
        z,
    ];
    let ids: Vec<u64> = polygon.iter().map(|&p| w.pt(p)).collect();
    let spline = format!(
        "{id}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,3,4),(0.,1.E-4,1.),.UNSPECIFIED.);",
        list(&ids)
    );
    w.s = w.s.replace(&line, &spline);
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    let b = built(&w.file_in(&[solid], 1e-2, false));
    assert_eq!(counts(&b), [2, 2, 6, 12, 8]);
    let v = vol(&b);
    assert!((v - 6000.0).abs() < 1e-6 * 6000.0, "{v}");
    let nurbs: Vec<_> = b
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            } => Some(n.clone()),
            _ => None,
        })
        .collect();
    let [n] = &nurbs[..] else {
        panic!("one spline edge: {nurbs:?}")
    };
    let mirrored = [0.0, 1e-3, 30.0 + 1e-9];
    assert!(
        n.points()[1]
            .iter()
            .zip(mirrored)
            .all(|(p, q)| (p - q).abs() <= 1e-12),
        "its run out mirrored through its start: {:?}",
        n.points()[1]
    );
}

/// A cylinder of radius 2 and height 5 whose two rims are each written as five quarter turns
/// of the rational quadratic circle from (0, -2), a turn whose seam moved written as a spline
/// that runs on past it (the pin's `loop_on_open_curve`, #17808). Each rim is a closed edge
/// whose vertex, on the seam at (2, 0), the spline passes at 1 and at 5: the edge is the
/// turn between. Refused on main as an edge of no length; built now with no findings, the
/// cylinder's counts and its volume, 20 pi.
#[test]
fn a_cylinder_whose_rims_are_splines_running_on_past_a_full_turn_is_its_cylinder() {
    let (r, h) = (2.0, 5.0);
    let mut w = W::default();
    let solid = cylinder_body(&mut w, r, h);
    let corners = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
    ];
    let circles: Vec<String> =
        w.s.lines()
            .filter(|l| l.contains("=CIRCLE("))
            .map(str::to_string)
            .collect();
    assert_eq!(circles.len(), 2);
    for (line, z) in circles.iter().zip([0.0, h]) {
        let id = line.split_once('=').unwrap().0.to_string();
        let pts: Vec<String> = (0..=10)
            .map(|i| corners[(6 + i) % 8])
            .map(|(x, y)| format!("#{}", w.pt([r * x, r * y, z])))
            .collect();
        let ws: Vec<String> = (0..=10)
            .map(|i| {
                real(if i % 2 == 0 {
                    1.0
                } else {
                    std::f64::consts::FRAC_1_SQRT_2
                })
            })
            .collect();
        let spline = format!(
            "{id}=(BOUNDED_CURVE()B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.F.,.F.)\
             B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,2,3),(0.,1.,2.,3.,4.,5.),.UNSPECIFIED.)\
             CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))\
             REPRESENTATION_ITEM(''));",
            pts.join(","),
            ws.join(",")
        );
        w.s = w.s.replace(line.as_str(), &spline);
    }
    let s = built(&w.file(&[solid]));
    assert_eq!(counts(&s), [2, 2, 3, 3, 2]);
    let want = PI * r * r * h;
    assert!(
        (vol(&s) - want).abs() < 1e-9 * want,
        "{} against {want}",
        vol(&s)
    );
}

/// The pin's `a_face_bounded_by_an_unclamped_periodic_spline_reads` (`assembly::spline_curve`):
/// a disk bounded by a closed quadratic B-spline written unclamped (uniform knots from -2 to
/// 6, its first two points repeated at its end, as periodic writers give one). The curve is
/// read clamped on its domain `[0, 4]`, so it starts and ends at its end control points, the
/// middle of its first two corners where its vertex is; the face reads, a sheet whose area is
/// the square's less the four corner pieces the quadratic cuts off (each a third of the
/// corner's triangle), 400 - 4 * 50 / 3.
#[test]
fn a_face_bounded_by_an_unclamped_periodic_spline_reads() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    let mut w = W::default();
    let corners = [
        [-10.0, -10.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 10.0, 0.0],
        [-10.0, 10.0, 0.0],
    ];
    let p: Vec<u64> = corners.iter().map(|c| w.pt(*c)).collect();
    let curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{},#{},#{},#{}),.UNSPECIFIED.,.T.,.U.,(1,1,1,1,1,1,1,1,1),(-2.,-1.,0.,1.,2.,3.,4.,5.,6.),.UNSPECIFIED.)",
        p[0], p[1], p[2], p[3], p[0], p[1]
    ));
    let v = w.vertex([0.0, -10.0, 0.0]);
    let e = w.add(format!("EDGE_CURVE('',#{v},#{v},#{curve},.T.)"));
    let oe = w.oe(e, true);
    let bound = w.bound(&[oe], true, true);
    let plane = w.plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let face = w.face(&[bound], plane, true);
    let shell = w.add(format!("OPEN_SHELL('',(#{face}))"));
    let model = w.add(format!("SHELL_BASED_SURFACE_MODEL('disk',(#{shell}))"));
    let s = try_built(&w.file_in(&[model], 1e-6, false))
        .unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Sheet);
    let nurbs: Vec<_> = s
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                ..
            } => Some(n.clone()),
            _ => None,
        })
        .collect();
    let [n] = &nurbs[..] else {
        panic!("one spline edge: {nurbs:?}")
    };
    let knots = n.knots();
    assert_eq!(
        (knots[..3].to_vec(), knots[knots.len() - 3..].to_vec()),
        (vec![0.0; 3], vec![4.0; 3])
    );
    let start = n.points()[0];
    assert!(
        start
            .iter()
            .zip([0.0, -10.0, 0.0])
            .all(|(a, b)| (a - b).abs() <= 1e-12),
        "{start:?}"
    );
    let want = 400.0 - 4.0 * 50.0 / 3.0;
    assert!(
        (sheet_area(&s) - want).abs() < 1e-6 * want,
        "{} against {want}",
        sheet_area(&s)
    );
}

/// A 20 x 30 x 10 mm block (uncertainty 1e-6 mm) whose 12 edges are straight cubic Beziers on
/// the knots (0, `span`), as Siemens NX writes them (`span` 1.020781457822e-7), and whose edge
/// from (0, 0, 0) to (20, 0, 0) is split `split` mm from its start: a micro edge and the rest,
/// both on that edge's curve, in its place in both its faces' loops (the pin's `bezier_block`).
fn bezier_block(span: f64, split: f64) -> Exchange {
    let mut w = W::default();
    let size = [20.0, 30.0, 10.0];
    let corner = |i: usize| -> [f64; 3] {
        let c = [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ][i];
        [0, 1, 2].map(|k| f64::from(c[k]) * size[k])
    };
    let vs: Vec<u64> = (0..8).map(|i| w.vertex(corner(i))).collect();
    let cut = w.vertex([split, 0.0, 0.0]);
    let pairs = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    let mut edges = Vec::new();
    for (k, &(a, z)) in pairs.iter().enumerate() {
        let (p, q) = (corner(a), corner(z));
        let pts: Vec<u64> = (0..4)
            .map(|j| {
                let t = f64::from(j) / 3.0;
                w.pt([0, 1, 2].map(|i| p[i] + t * (q[i] - p[i])))
            })
            .collect();
        let c = w.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,{}),.PIECEWISE_BEZIER_KNOTS.)",
            list(&pts),
            real(span)
        ));
        if k == 0 {
            edges.push(w.add(format!("EDGE_CURVE('',#{},#{cut},#{c},.T.)", vs[0])));
            edges.push(w.add(format!("EDGE_CURVE('',#{cut},#{},#{c},.T.)", vs[1])));
        } else {
            edges.push(w.add(format!("EDGE_CURVE('',#{},#{},#{c},.T.)", vs[a], vs[z])));
        }
    }
    // Edge k of `pairs` (k > 0) is `edges[k + 1]`; pair 0 is the micro edge then the rest.
    let e = |k: usize| edges[k + 1];
    // Each face's loop as (pair, forward), its outward normal and a point on it; pair 0 is
    // written as its two edges, 12 standing for the rest.
    /// A face: its loop, a point on its plane and its outward normal.
    type Face = (Vec<(usize, bool)>, [f64; 3], [f64; 3]);
    let faces: [Face; 6] = [
        (
            vec![(3, false), (2, false), (1, false), (12, false), (0, false)],
            [0.0; 3],
            [0.0, 0.0, -1.0],
        ),
        (
            vec![(4, true), (5, true), (6, true), (7, true)],
            [0.0, 0.0, 10.0],
            [0.0, 0.0, 1.0],
        ),
        (
            vec![(0, true), (12, true), (9, true), (4, false), (8, false)],
            [0.0; 3],
            [0.0, -1.0, 0.0],
        ),
        (
            vec![(1, true), (10, true), (5, false), (9, false)],
            [20.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        (
            vec![(2, true), (11, true), (6, false), (10, false)],
            [20.0, 30.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        (
            vec![(3, true), (8, true), (7, false), (11, false)],
            [0.0, 30.0, 0.0],
            [-1.0, 0.0, 0.0],
        ),
    ];
    let mut ids = Vec::new();
    for (lp, o, n) in faces {
        let oes: Vec<u64> = lp
            .iter()
            .map(|&(k, fwd)| {
                let edge = match k {
                    0 => edges[0],
                    12 => edges[1],
                    k => e(k),
                };
                w.oe(edge, fwd)
            })
            .collect();
        let bound = w.bound(&oes, true, true);
        let x = if n[0] == 0.0 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let plane = w.plane(o, n, x);
        ids.push(w.face(&[bound], plane, true));
    }
    let shell = closed_shell(&mut w, &ids);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    w.file_in(&[solid], 1e-6, false)
}

/// The pin's `a_micro_edge_on_a_bezier_with_a_tiny_knot_span_reads_as_the_block`
/// (`topology::resolvable`): a micro edge cut from the start of a straight cubic Bezier whose
/// knots span 1.02e-7 (Siemens NX writes both) lies on [0, 6.5e-15] of the file's parameter
/// for 1.283e-6 mm. The pin rescales such a curve's knots, since its kernel cannot tell knots
/// 1e-12 apart; scx keeps the file's parameter (a float tells such knots apart at any scale).
/// With the 1.26e-3 mm micro edge the block is the closed 6000 mm^3 block with no findings on
/// either span, each edge on the file's knots over a non-empty interval.
///
/// Departure: the 1.283e-6 mm micro edge is shorter than the default document's resolution
/// zone (1e-5 mm, which the allowance never goes below, above the file's 1e-6), so on either
/// span the body check refuses it as an edge no longer than its accuracy (`edge_too_short`),
/// where the pin reads the block. The knot span plays no part in it.
#[test]
fn a_micro_edge_on_a_bezier_with_a_tiny_knot_span_reads_as_the_block() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    for span in [20.0, 1.020781457822e-7] {
        let e = try_built(&bezier_block(span, 1.283e-6)).unwrap_err();
        assert_eq!(e.name(), "edge_too_short", "knots (0, {span}): {e}");
        for split in [1.26e-3] {
            let case = format!("knots (0, {span}), micro edge {split} mm");
            let b = built(&bezier_block(span, split));
            assert_eq!(counts(&b), [2, 2, 6, 13, 9], "{case}");
            let v = vol(&b);
            assert!((v - 6000.0).abs() <= 1e-9 * 6000.0, "{case}: volume {v}");
            for edge in b.body.edges() {
                let EdgeShape::Curve {
                    curve: Curve::Nurbs(n),
                    interval,
                    ..
                } = edge.shape()
                else {
                    panic!("{case}: {:?}", edge.shape())
                };
                assert_eq!(
                    n.knots(),
                    &[0.0, 0.0, 0.0, 0.0, span, span, span, span],
                    "{case}"
                );
                assert!(interval.max() > interval.min(), "{case}: {interval:?}");
            }
        }
    }
}

/// The pin's `an_inside_out_outer_shell_is_read_facing_out` (#21738): a closed shell written
/// consistently but facing inward (the outer shell given through an `ORIENTED_CLOSED_SHELL`
/// with orientation `.F.`) is turned outward, and noted: the block builds with its volume
/// (which `volume` refuses for a shell facing in).
#[test]
fn an_inside_out_outer_shell_is_read_facing_out() {
    let mut w = W::default();
    let faces = box_faces(
        &mut w,
        [0.0; 3],
        [10.0, 20.0, 30.0],
        BoxStyle::default(),
        &mut |_, _| Vec::new(),
    );
    let shell = closed_shell(&mut w, &faces);
    let oriented = w.add(format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('cube',#{oriented})"));
    let s = try_built(&w.file(&[solid])).unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(s.kind, SolidOrSheet::Solid);
    assert_eq!(counts(&s), [2, 2, 6, 12, 8]);
    let v = vol(&s);
    assert!((v - 6000.0).abs() < 1e-9 * 6000.0, "{v}");
    assert!(
        s.notes
            .iter()
            .any(|n| matches!(n, Note::TurnedShell { .. })),
        "{:?}",
        s.notes
    );
}

/// The pin's `plate_with_a_hole_touching_an_edge`: a plate 10 mm deep and 5 mm thick whose
/// side at x = 10 leans out to x = 15 at its bottom, with a through hole of radius 2 about
/// (8, 5). The hole's top rim touches the top face's edge x = 10 at the one point (10, 5, 5),
/// where the rim's vertex is a vertex of that edge too; the leaning side runs clear of the hole
/// below it. The top face is written with the hole as a bound of its own, as a boolean writes
/// it.
fn plate_with_a_hole_touching_an_edge() -> Exchange {
    let mut w = W::default();
    let at = |w: &mut W, p: V| (w.vertex(p), p);
    let [a0, b0, c0, d0] = [
        [0.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
        [15.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ]
    .map(|p| at(&mut w, p));
    let [a, b, c, d] = [
        [0.0, 0.0, 5.0],
        [10.0, 0.0, 5.0],
        [10.0, 10.0, 5.0],
        [0.0, 10.0, 5.0],
    ]
    .map(|p| at(&mut w, p));
    let (touch, under) = (at(&mut w, [10.0, 5.0, 5.0]), at(&mut w, [10.0, 5.0, 0.0]));
    let line = |w: &mut W, p: (u64, V), q: (u64, V)| w.line_edge(p, q, true);
    let bottom = [
        line(&mut w, a0, b0),
        line(&mut w, b0, c0),
        line(&mut w, c0, d0),
        line(&mut w, d0, a0),
    ];
    let top = [
        line(&mut w, a, b),
        line(&mut w, b, touch),
        line(&mut w, touch, c),
        line(&mut w, c, d),
        line(&mut w, d, a),
    ];
    let up = [
        line(&mut w, a0, a),
        line(&mut w, b0, b),
        line(&mut w, c0, c),
        line(&mut w, d0, d),
    ];
    let rim = |w: &mut W, v: u64, h: f64| {
        let k = w.circle([8.0, 5.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0);
        w.add(format!("EDGE_CURVE('',#{v},#{v},#{k},.T.)"))
    };
    let rims = [rim(&mut w, under.0, 0.0), rim(&mut w, touch.0, 5.0)];
    let seam = line(&mut w, under, touch);
    let axis = w.axis([8.0, 5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let surface = w.add(format!("CYLINDRICAL_SURFACE('',#{axis},2.)"));
    let wall = side(
        &mut w,
        &Cyl {
            circles: rims,
            seam,
            surface,
        },
        false,
    );
    // Each face's outer bound counter-clockwise about its outward normal, then its hole.
    let face = |w: &mut W, uses: &[(u64, bool)], hole: Option<(u64, bool)>, o: V, z: V, x: V| {
        let oes: Vec<u64> = uses.iter().map(|&(e, forward)| w.oe(e, forward)).collect();
        let mut bounds = vec![w.bound(&oes, false, true)];
        if let Some((e, forward)) = hole {
            let oe = w.oe(e, forward);
            bounds.push(w.bound(&[oe], false, true));
        }
        let plane = w.plane(o, z, x);
        w.face(&bounds, plane, true)
    };
    let lean = 0.5_f64.sqrt();
    let faces = [
        face(
            &mut w,
            &[
                (top[0], true),
                (top[1], true),
                (top[2], true),
                (top[3], true),
                (top[4], true),
            ],
            Some((rims[1], false)),
            a.1,
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[3], false),
                (bottom[2], false),
                (bottom[1], false),
                (bottom[0], false),
            ],
            Some((rims[0], true)),
            a0.1,
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[0], true),
                (up[1], true),
                (top[0], false),
                (up[0], false),
            ],
            None,
            a0.1,
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (up[3], true),
                (top[3], false),
                (up[2], false),
                (bottom[2], true),
            ],
            None,
            d0.1,
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (up[0], true),
                (top[4], false),
                (up[3], false),
                (bottom[3], true),
            ],
            None,
            a0.1,
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ),
        face(
            &mut w,
            &[
                (bottom[1], true),
                (up[2], true),
                (top[2], false),
                (top[1], false),
                (up[1], false),
            ],
            None,
            b0.1,
            [lean, 0.0, lean],
            [0.0, 1.0, 0.0],
        ),
        wall,
    ];
    let shell = closed_shell(&mut w, &faces);
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('plate',#{shell})"));
    w.file(&[solid])
}

/// The pin's `a_hole_that_touches_its_faces_outer_edge_at_one_vertex_is_in_the_outer_loop`
/// (solidcraft#19165, a part from OpenCascade's booleans): the plate whose hole's top rim
/// touches the top face's outer edge at one vertex builds as the closed solid it is written
/// as, with no findings: its faces, edges and vertices, and its volume, the leaning prism less
/// the hole, 10 x (10 + 15) / 2 x 5 - pi 2^2 x 5.
#[test]
fn a_hole_that_touches_its_faces_outer_edge_at_one_vertex_is_in_the_outer_loop() {
    let s = built(&plate_with_a_hole_touching_an_edge());
    assert_eq!(s.kind, SolidOrSheet::Solid);
    let [regions, shells, faces, edges, vertices] = counts(&s);
    assert_eq!([regions, shells, faces, edges, vertices], [2, 2, 7, 16, 10]);
    let want = 625.0 - 20.0 * PI;
    let v = vol(&s);
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}
