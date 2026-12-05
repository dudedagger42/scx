// Written for solidcorex. Apache-2.0.
//! The bodies the corpora build, asked whether a face's own edges cross or lie along each
//! other (`scx_check::loops_cross`, row `PF776`): what no count line shows, since such a body
//! closes, meets its contract and has a volume. A suite names the case it runs ([`enter`]),
//! hands over each body it builds ([`look`]) and adds what [`settle`] returns to its failures.
//!
//! A finding on a case not in [`EXPECTED`] fails the suite, and so does a case in it without
//! its finding: its fix takes the line off. An undecided pair fails nothing; the suite prints
//! them. A body with either is asked again with its vertices, edges, faces and loops in
//! another order, which must say the same. `SCX_BOUNDARIES=1` prints every finding and
//! undecided pair in full.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;
use std::thread::{self, ThreadId};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeId, FaceId, FaceRecord, LoopRecord, RegionId, ShellId, ShellRecord,
    VertexId,
};
use scx_check::{Finding, Findings, Undecided};
use scx_num::budget::Stop;

/// The bodies known to have such a face: `suite:case`, the finding, and the row that mends it.
const EXPECTED: &[(&str, &str, &str)] = &[];

/// The suite and the case each thread runs.
static RUNS: Mutex<Vec<(ThreadId, &'static str, String)>> = Mutex::new(Vec::new());

#[derive(Default)]
struct Seen {
    /// The cases entered.
    entered: BTreeSet<String>,
    bodies: usize,
    /// `case finding` and how often.
    found: BTreeMap<(String, &'static str), usize>,
    undecided: BTreeMap<String, usize>,
    /// The bodies that say something else in another order.
    turned: Vec<String>,
    work: u64,
}

static SEEN: Mutex<BTreeMap<&'static str, Seen>> = Mutex::new(BTreeMap::new());

/// The case this thread runs from here on.
pub fn enter(suite: &'static str, case: &str) {
    let me = thread::current().id();
    let mut runs = RUNS.lock().unwrap();
    runs.retain(|(t, ..)| *t != me);
    runs.push((me, suite, case.to_owned()));
    drop(runs);
    SEEN.lock()
        .unwrap()
        .entry(suite)
        .or_default()
        .entered
        .insert(case.to_owned());
}

/// Asks a body the case built. Nothing outside a named case (a test of its own) is kept.
pub fn look(body: &Brep) {
    let me = thread::current().id();
    let runs = RUNS.lock().unwrap().clone();
    let Some((_, suite, case)) = runs.into_iter().find(|(t, ..)| *t == me) else {
        return;
    };
    let told = ask(body);
    let turned = (!told.is_clean()).then(|| {
        let (other, edges, faces) = turned(body);
        let same = |e: EdgeId| edges.get(&e).copied().unwrap();
        let mut want = names(&told, same, |f| faces.get(&f).copied().unwrap());
        let mut got = names(&ask(&other), |e| e, |f| f);
        want.sort_unstable();
        got.sort_unstable();
        (want, got)
    });
    let full = std::env::var_os("SCX_BOUNDARIES").is_some();
    let mut all = SEEN.lock().unwrap();
    let seen = all.entry(suite).or_default();
    seen.bodies += 1;
    seen.work += told.spent.work;
    if let Some((want, got)) = turned.filter(|(w, g)| w != g) {
        seen.turned
            .push(format!("{case}: {want:?} in one order, {got:?} in another"));
    }
    for f in &told.list {
        let name = match f {
            Finding::LoopsCross { .. } => "crosses",
            Finding::EdgesOverlap { .. } => "overlaps",
            _ => "other",
        };
        if full {
            eprintln!("BOUNDARY {suite}:{case} {f:?}");
        }
        *seen.found.entry((case.clone(), name)).or_default() += 1;
    }
    for u in &told.undecided {
        if full {
            eprintln!("BOUNDARY {suite}:{case} undecided {u:?}");
        }
        let why = match u {
            Undecided::LoopsCross { why, .. } => format!("{why:?}"),
            _ => "other".to_owned(),
        };
        *seen.undecided.entry(format!("{case} {why}")).or_default() += 1;
    }
    if full {
        eprintln!("BOUNDARY {suite}:{case} work {}", told.spent.work);
    }
}

fn ask(body: &Brep) -> Findings {
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::loops_cross(body, &mut cx).unwrap()
}

/// What was found, by kind, face and edges.
fn names(
    told: &Findings,
    edge: impl Fn(EdgeId) -> EdgeId,
    face: impl Fn(FaceId) -> FaceId,
) -> Vec<(String, FaceId, [EdgeId; 2])> {
    let pair = |a: EdgeId, b: EdgeId| {
        let (a, b) = (edge(a), edge(b));
        [a.min(b), a.max(b)]
    };
    let found = told.list.iter().filter_map(|f| match f {
        Finding::LoopsCross { face: f, a, b, .. } => {
            Some(("crosses".into(), face(*f), pair(*a, *b)))
        }
        Finding::EdgesOverlap { face: f, a, b, .. } => {
            Some(("overlaps".into(), face(*f), pair(*a, *b)))
        }
        _ => None,
    });
    let open = told.undecided.iter().filter_map(|u| match u {
        Undecided::LoopsCross {
            face: f, a, b, why, ..
        } => Some((format!("{why:?}"), face(*f), pair(*a, *b))),
        _ => None,
    });
    found.chain(open).collect()
}

/// The same body with its vertices, edges and faces added last first, each loop from its
/// second use on and the holes last first, and the new ids by the old.
fn turned(body: &Brep) -> (Brep, BTreeMap<EdgeId, EdgeId>, BTreeMap<FaceId, FaceId>) {
    let mut d = Draft::new();
    let mut regions = BTreeMap::from([(RegionId::OUTSIDE, RegionId::OUTSIDE)]);
    for r in body.regions().filter(|r| !r.is_outside()) {
        regions.insert(r.id(), d.add_region(r.is_solid()).unwrap());
    }
    let vertices: BTreeMap<VertexId, VertexId> = body
        .vertices()
        .rev()
        .map(|v| (v.id(), d.add_vertex(v.record().clone()).unwrap()))
        .collect();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for e in body.edges().rev() {
        let mut g = e.geometry().clone();
        g.ends = g.ends.map(|v| vertices[&v]);
        edges.insert(e.id(), d.add_edge(g).unwrap());
    }
    let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for s in body.shells() {
        let mut new = ShellRecord::new(regions[&s.record().region]);
        new.wires = s.record().wires.iter().map(|e| edges[e]).collect();
        new.lone_vertices = s
            .record()
            .lone_vertices
            .iter()
            .map(|v| vertices[v])
            .collect();
        shells.insert(s.id(), d.add_shell(new).unwrap());
    }
    let mut faces: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for f in body.faces().rev() {
        let mut loops: Vec<LoopRecord> = f.record().loops.clone();
        for l in &mut loops {
            l.uses.rotate_left(1);
            for u in &mut l.uses {
                u.edge = edges[&u.edge];
            }
        }
        if let Some(holes) = loops.get_mut(1..) {
            holes.reverse();
        }
        let sides = f.record().sides.map(|s| shells[&s]);
        let new = FaceRecord::new(f.surface().clone(), sides, loops);
        faces.insert(f.id(), d.add_face(new).unwrap());
    }
    // `add_face` adds the fins in its order; the radial order is the body's.
    for e in body.edges() {
        let adj = d.adjacency_mut(edges[&e.id()]).unwrap();
        adj.fins = e.fins().collect();
        for f in &mut adj.fins {
            f.face = faces[&f.face];
        }
    }
    let doc = Document::with_resolution(body.resolution());
    let (body, _) = d.finish(&doc).map_err(|u| u.cause).unwrap();
    (body, edges, faces)
}

/// The suite's failures, after it prints what it saw.
pub fn settle(suite: &'static str) -> Vec<String> {
    let all = SEEN.lock().unwrap();
    let Some(seen) = all.get(suite) else {
        return Vec::new();
    };
    eprintln!(
        "{suite} boundaries: {} bodies, work {}; found {:?}; undecided {:?}",
        seen.bodies, seen.work, seen.found, seen.undecided
    );
    let listed = |case: &str, what: &str| {
        EXPECTED
            .iter()
            .any(|(k, w, _)| k.split_once(':') == Some((suite, case)) && *w == what)
    };
    let new = seen
        .found
        .iter()
        .filter(|((case, what), _)| !listed(case, what))
        .map(|((case, what), n)| format!("{case}: a face's boundary {what} itself, {n} times"));
    let gone = EXPECTED.iter().filter_map(|(k, what, row)| {
        let (_, case) = k.split_once(':').filter(|(s, _)| *s == suite)?;
        let ran = seen.entered.contains(case);
        let found = seen.found.keys().any(|(c, w)| c == case && w == what);
        (ran && !found)
            .then(|| format!("{case}: no boundary {what} any more ({row}): take it off EXPECTED"))
    });
    new.chain(gone).chain(seen.turned.iter().cloned()).collect()
}
