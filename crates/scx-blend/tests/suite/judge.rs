// Written for solidcorex. Apache-2.0.
//! The suite's invariants, one helper each (plan 2.4), the verdict classes they give, and the
//! tally every family test ends with:
//!
//! - **I1 contract** ([`sound`]): the checker at `Scope::Import` finds a solid and nothing
//!   else, and the contract holds with contacts refused.
//! - **I2 no silent wrong body** ([`against_truth`]): a built body is compared with the
//!   truth (a closed-form volume and the healed face count, or closed-form bounds), never
//!   only checked for validity.
//! - **I3 split invariance** ([`same`]): an altered body blends as its unaltered reference.
//! - **I4 a named size builds, and the next size up does not** ([`named_size`]).
//! - **I5 closed forms**: `suite::truth`.
//! - **I6 determinism** ([`twice`]): two runs, the same record bytes or the same error.
//! - **I7 order** ([`any_order`]): the asks reordered give the same body
//!   (`scx_testkit::relations::all_same`).
//!
//! [`table`] and [`table_n`] run a family's rows through all of them that apply. A
//! [`Tally`] counts each case against the family's `KNOWN` list (`relations::Known`, used
//! unchanged): a known case still runs, its holding is reported as stale and fails the test,
//! and a known case whose verdict class differs from the class its `cause` starts with is a
//! new break, so a known entry may not change class silently.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_blend::{BlendAsk, BlendOptions};
use scx_brep::Brep;
use scx_check::{Contacts, Scope};
use scx_num::error::ErrorKind;
use scx_testkit::relations::{self, Known, Sweep};

use super::alter::{Alter, apply};
use super::bodies::{Base, Build, base};
use super::run::{BUDGET, Kind, Outcome, asks, blend_raw, chain, doc, run, scaled, with_cx};

/// What a case's outcome came to, by scx's error kinds and the truth.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Class {
    /// Meets its expectation.
    Right,
    /// The truth is a sized refusal, and scx refuses naming a size inside the bounds that
    /// meets I4.
    RefusedRight,
    /// The truth is a sized refusal; scx refuses (kind `Refused`) with no size.
    RefusedNoSize,
    /// The truth is a sized refusal; the size is outside the bounds or fails I4.
    RefusedWrongSize,
    /// The truth is a body or a refusal; scx says `Unsupported` by name.
    Unsupported,
    /// The truth is a body; scx says `Refused`.
    RefusedBuildable,
    /// `Expect::Same`, or a row with alterations: not what the unaltered reference gave.
    Differs,
    /// Built, and the volume or the healed face count is off its truth, or built where the
    /// truth is a refusal.
    Wrong,
    /// `ErrorKind::Defect` (or `Cancelled`), a built body the checker or the contract
    /// refuses, two runs that differ, or orders that differ.
    Defect,
    /// The budget ran out.
    Exhausted,
    /// The case could not be set up, or its reference does not build: counted, not judged.
    NotJudged,
}

impl Class {
    /// Every class, in report order.
    pub const ALL: [Self; 11] = [
        Self::Right,
        Self::RefusedRight,
        Self::RefusedNoSize,
        Self::RefusedWrongSize,
        Self::Unsupported,
        Self::RefusedBuildable,
        Self::Differs,
        Self::Wrong,
        Self::Defect,
        Self::Exhausted,
        Self::NotJudged,
    ];

    /// The class's name in reports, and the prefix (with `:`) of a `KNOWN` entry's cause.
    pub fn tag(self) -> &'static str {
        match self {
            Self::Right => "right",
            Self::RefusedRight => "refused right",
            Self::RefusedNoSize => "refused, no size",
            Self::RefusedWrongSize => "refused, wrong size",
            Self::Unsupported => "unsupported",
            Self::RefusedBuildable => "refused, buildable",
            Self::Differs => "differs from unsplit",
            Self::Wrong => "wrong",
            Self::Defect => "defect",
            Self::Exhausted => "exhausted",
            Self::NotJudged => "not judged",
        }
    }

    /// Whether the case passes: `Right` or `RefusedRight`.
    pub fn passes(self) -> bool {
        matches!(self, Self::Right | Self::RefusedRight)
    }

    /// Whether a `KNOWN` entry may carry it: a failing class (not a pass, not `NotJudged`).
    pub fn fails(self) -> bool {
        !self.passes() && self != Self::NotJudged
    }
}

/// A case's class and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Verdict {
    /// The class.
    pub class: Class,
    /// Why, for the report.
    pub why: String,
}

impl Verdict {
    /// A verdict of `class` for `why`.
    pub fn new(class: Class, why: impl Into<String>) -> Self {
        Self {
            class,
            why: why.into(),
        }
    }
}

/// The invariants a tally counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Invariant {
    /// I1.
    Contract,
    /// I2 with I5: a built body against its truth.
    Truth,
    /// I3.
    SplitSame,
    /// I4.
    NamedSize,
    /// I6.
    Determinism,
    /// I7.
    Order,
}

impl Invariant {
    /// Every invariant, in report order.
    pub const ALL: [Self; 6] = [
        Self::Contract,
        Self::Truth,
        Self::SplitSame,
        Self::NamedSize,
        Self::Determinism,
        Self::Order,
    ];

    /// The name in reports.
    pub fn name(self) -> &'static str {
        match self {
            Self::Contract => "contract",
            Self::Truth => "truth",
            Self::SplitSame => "split-same",
            Self::NamedSize => "named-size",
            Self::Determinism => "determinism",
            Self::Order => "order",
        }
    }
}

/// Why a `KNOWN` entry is not well formed, if it is not: its `cause` must start with a
/// failing class's tag and `:`, a `wrong:` cause must give the measured volume error
/// (`volume off by`), and its `row` must name the family and the recipe as
/// `<family>/<recipe id>` (the coordinator's ruling on plan §7.3).
pub fn malformed(k: &Known) -> Option<String> {
    let class = Class::ALL
        .iter()
        .copied()
        .filter(|c| c.fails())
        .find(|c| k.cause.starts_with(&format!("{}:", c.tag())));
    let Some(class) = class else {
        return Some(format!(
            "known {}: the cause does not start with a failing class's tag: {}",
            k.case, k.cause
        ));
    };
    if class == Class::Wrong && !k.cause.contains("volume off by") {
        return Some(format!(
            "known {}: a `wrong:` entry gives the measured volume error",
            k.case
        ));
    }
    match k.row.split_once('/') {
        Some((family, recipe)) if !family.is_empty() && !recipe.is_empty() => None,
        _ => Some(format!(
            "known {}: the row is not `<family>/<recipe id>`: {}",
            k.case, k.row
        )),
    }
}

/// A family test's count: scx's `Sweep` judged against the family's `KNOWN`, the classes
/// and the invariants.
#[derive(Debug)]
pub struct Tally {
    /// The family's known failures.
    pub known: &'static [Known],
    /// The sweep, as `relations` keeps it.
    pub sweep: Sweep,
    /// Cases by class.
    pub by_class: BTreeMap<Class, usize>,
    /// Each invariant: (held, checked).
    pub invariants: BTreeMap<Invariant, (usize, usize)>,
    /// The `KNOWN` entries (by index) that covered a case here.
    pub used: BTreeSet<usize>,
    /// Malformed `KNOWN` entries ([`malformed`]): each fails the tally.
    pub faults: Vec<String>,
}

impl Tally {
    /// A tally against `known`, each entry checked by [`malformed`].
    pub fn new(known: &'static [Known]) -> Self {
        Self {
            known,
            sweep: Sweep::default(),
            by_class: BTreeMap::new(),
            invariants: BTreeMap::new(),
            used: BTreeSet::new(),
            faults: known.iter().filter_map(malformed).collect(),
        }
    }

    /// Counts one check of `inv`.
    pub fn count(&mut self, inv: Invariant, held: bool) {
        let e = self.invariants.entry(inv).or_default();
        e.1 += 1;
        if held {
            e.0 += 1;
        }
    }

    /// Counts `v` for the case `id`. A pass on a known case is stale; a fail on a known case
    /// whose `cause` starts with another class's tag is a new break.
    pub fn judge(&mut self, id: &str, v: Verdict) {
        *self.by_class.entry(v.class).or_default() += 1;
        let k = self.known.iter().position(|k| k.covers(id));
        if let Some(i) = k {
            self.used.insert(i);
        }
        let entry = k.and_then(|i| self.known.get(i));
        let moved = entry
            .filter(|k| v.class.fails() && !k.cause.starts_with(&format!("{}:", v.class.tag())));
        let outcome = match v.class {
            c if c.passes() => relations::Outcome::Holds,
            Class::NotJudged => relations::Outcome::NotJudged(v.why),
            c => relations::Outcome::Broken(match moved {
                Some(k) => format!("known as `{}`, now {}: {}", k.cause, c.tag(), v.why),
                None => format!("{}: {}", c.tag(), v.why),
            }),
        };
        let known: &[Known] = if moved.is_some() { &[] } else { self.known };
        self.sweep.case(known, id, || outcome);
    }

    /// Nothing new broke, no known entry is stale and every entry is well formed.
    pub fn clean(&self) -> bool {
        self.sweep.clean() && self.faults.is_empty()
    }

    /// The `KNOWN` entries that covered no case of this tally (a family whose tests each run
    /// a slice of one table checks this over all its tallies, not per test).
    pub fn unused(&self) -> Vec<&'static str> {
        self.known
            .iter()
            .enumerate()
            .filter(|(i, _)| !self.used.contains(i))
            .map(|(_, k)| k.case)
            .collect()
    }

    /// The sweep's report, then one line of classes, one of invariants and every malformed
    /// entry.
    pub fn report(&self, name: &str) -> String {
        let mut s = self.sweep.report(name);
        let classes: Vec<String> = Class::ALL
            .iter()
            .filter_map(|c| self.by_class.get(c).map(|n| format!("{} {n}", c.tag())))
            .collect();
        let _ = write!(s, "\n  classes: {}", classes.join(" | "));
        let inv: Vec<String> = Invariant::ALL
            .iter()
            .filter_map(|i| {
                self.invariants
                    .get(i)
                    .map(|(h, c)| format!("{} {h}/{c}", i.name()))
            })
            .collect();
        let _ = write!(s, "\n  invariants (held/checked): {}", inv.join(" | "));
        for f in &self.faults {
            let _ = write!(s, "\n  MALFORMED {f}");
        }
        s
    }
}

/// I1: `body` passes the checker at `Scope::Import` as a solid with no finding and nothing
/// undecided, and the contract with contacts refused.
///
/// # Errors
///
/// What the checker or the contract found.
pub fn sound(body: &Brep) -> Result<(), String> {
    with_cx(|cx| {
        let found =
            scx_check::check(body, cx, Scope::Import).map_err(|e| format!("check: {e:?}"))?;
        if found.class != scx_check::Class::Solid {
            return Err(format!("check: a {:?} body, not a solid", found.class));
        }
        if !found.list.is_empty() || !found.undecided.is_empty() {
            return Err(format!(
                "check: {} findings ({:?}), {} undecided ({:?})",
                found.list.len(),
                found.list.first(),
                found.undecided.len(),
                found.undecided.first()
            ));
        }
        scx_check::contract(body, cx, Contacts::Refused)
            .map(|_| ())
            .map_err(|e| format!("contract: {e:?}"))
    })
}

/// What a case must give.
#[derive(Clone, Copy, Debug)]
pub enum Expect {
    /// Builds, with this volume (closed form) to `1e-9` relative and this many faces once
    /// healed.
    Volume {
        /// The volume, mm³.
        mm3: fn() -> f64,
        /// The healed face count.
        faces: usize,
    },
    /// Builds and passes I1; the volume lies in `[lo, hi]` (closed-form bounds).
    Bounds {
        /// The least volume.
        lo: fn() -> f64,
        /// The greatest.
        hi: fn() -> f64,
    },
    /// Refused naming a size in `[at_least, at_most]` (closed forms) that meets I4.
    Refused {
        /// The least size.
        at_least: fn() -> f64,
        /// The greatest.
        at_most: fn() -> f64,
    },
    /// The same as the case `of` of the same table (its unaltered reference).
    Same {
        /// The reference's id.
        of: &'static str,
    },
}

/// The class of a refusal or set-up failure by its error kind, where the truth is a body.
fn refused_class(out: &Outcome) -> Verdict {
    match out {
        Outcome::Refused { kind, .. } => {
            let class = match kind {
                ErrorKind::Unsupported => Class::Unsupported,
                ErrorKind::Refused => Class::RefusedBuildable,
                ErrorKind::Exhausted => Class::Exhausted,
                _ => Class::Defect,
            };
            Verdict::new(class, out.line())
        }
        Outcome::SetUp(s) => Verdict::new(Class::NotJudged, s.clone()),
        Outcome::Built { .. } => Verdict::new(Class::Right, "built"),
    }
}

/// I2 (with I1 on the body): `out` against `expect`. `Expect::Same` is judged by [`same`]
/// against its reference, so here it asks only I1. A sized refusal where the truth is a
/// refusal is judged by the size's bounds here and by [`named_size`] in [`table`].
pub fn against_truth(out: &Outcome, expect: &Expect) -> Verdict {
    let tol = |x: f64| 1e-9 * x.abs().max(1.0);
    match (out, expect) {
        (Outcome::Built { sound: Err(e), .. }, _) => {
            Verdict::new(Class::Defect, format!("built, but {e}"))
        }
        (Outcome::Built { volume, .. }, _) if !volume.is_finite() => {
            Verdict::new(Class::Defect, "built, but the volume does not measure")
        }
        (
            Outcome::Built {
                volume,
                healed_faces,
                ..
            },
            Expect::Volume { mm3, faces },
        ) => {
            let want = mm3();
            if (volume - want).abs() > tol(want) {
                Verdict::new(
                    Class::Wrong,
                    format!(
                        "volume {volume}, truth {want}: volume off by {:.3e} relative",
                        (volume - want) / want
                    ),
                )
            } else if let Some(h) = *healed_faces
                && h != *faces
            {
                Verdict::new(
                    Class::Wrong,
                    format!("{h} faces once healed, truth {faces}: volume off by 0, faces off"),
                )
            } else if healed_faces.is_none() {
                Verdict::new(Class::Defect, "built, but the heal refuses the body")
            } else {
                Verdict::new(Class::Right, format!("volume {volume}, {faces} faces"))
            }
        }
        (
            Outcome::Built {
                volume,
                made,
                fills,
                ..
            },
            Expect::Bounds { lo, hi },
        ) => {
            let (lo, hi) = (lo(), hi());
            // most bounds have the unblended body as one end, where a blend that makes
            // nothing would sit and pass
            if *made == 0 && *fills == 0 {
                Verdict::new(
                    Class::Wrong,
                    format!("built with no blend face made, volume {volume}: volume off by 0"),
                )
            } else if *volume < lo - tol(lo) || *volume > hi + tol(hi) {
                Verdict::new(
                    Class::Wrong,
                    format!(
                        "volume {volume} outside [{lo}, {hi}]: volume off by {:.3e} relative",
                        if *volume < lo {
                            (volume - lo) / lo
                        } else {
                            (volume - hi) / hi
                        }
                    ),
                )
            } else {
                Verdict::new(Class::Right, format!("volume {volume} in [{lo}, {hi}]"))
            }
        }
        (Outcome::Built { volume, .. }, Expect::Refused { .. }) => Verdict::new(
            Class::Wrong,
            format!(
                "built (volume {volume}) where no blend of this size fits: volume off by 1 (no body)"
            ),
        ),
        (Outcome::Built { .. }, Expect::Same { .. }) => Verdict::new(Class::Right, "built"),
        (Outcome::Refused { kind, fits, .. }, Expect::Refused { at_least, at_most }) => {
            match (kind, fits) {
                (ErrorKind::Refused, Some(s)) => {
                    let (a, b) = (at_least(), at_most());
                    if *s < a || *s > b {
                        Verdict::new(
                            Class::RefusedWrongSize,
                            format!("names {s}, outside [{a}, {b}]"),
                        )
                    } else {
                        Verdict::new(Class::RefusedRight, format!("names {s} in [{a}, {b}]"))
                    }
                }
                (ErrorKind::Refused, None) => Verdict::new(Class::RefusedNoSize, out.line()),
                _ => refused_class(out),
            }
        }
        (Outcome::Refused { .. } | Outcome::SetUp(_), _) => refused_class(out),
    }
}

/// I3: `altered` gave what `reference` gave. Both built: volumes to `1e-9` relative and the
/// same healed face count (the counts of made faces and fills may differ). Both refused:
/// the same `name()`, and where both name a size, sizes to `1e-6` relative.
///
/// # Errors
///
/// The difference.
pub fn same(reference: &Outcome, altered: &Outcome) -> Result<(), String> {
    match (reference, altered) {
        (
            Outcome::Built {
                volume: v0,
                healed_faces: f0,
                ..
            },
            Outcome::Built {
                volume: v1,
                healed_faces: f1,
                ..
            },
        ) => {
            if (v0 - v1).abs() > 1e-9 * v0.abs().max(1.0) {
                Err(format!("volume {v1}, unaltered {v0}"))
            } else if f0 != f1 {
                Err(format!("{f1:?} faces once healed, unaltered {f0:?}"))
            } else {
                Ok(())
            }
        }
        (
            Outcome::Refused {
                name: n0, fits: s0, ..
            },
            Outcome::Refused {
                name: n1, fits: s1, ..
            },
        ) => {
            if n0 != n1 {
                Err(format!("refused {n1}, unaltered refused {n0}"))
            } else if let (Some(a), Some(b)) = (s0, s1)
                && (a - b).abs() > 1e-6 * a.abs()
            {
                Err(format!("names {b}, unaltered names {a}"))
            } else {
                Ok(())
            }
        }
        (a, b) => Err(format!("{}; unaltered {}", b.line(), a.line())),
    }
}

/// `asks` with every size scaled by `k`.
fn scaled_asks(asks: &[BlendAsk], k: f64) -> Result<Vec<BlendAsk>, String> {
    asks.iter()
        .map(|a| {
            Ok(BlendAsk {
                edges: a.edges.clone(),
                size: scaled(&a.size, k).ok_or("a law's size is not scaled here")?,
                section: a.section,
            })
        })
        .collect()
}

/// I4 on a sized refusal `out` of `asks` on `body`: with `s` the size it names and `a` the
/// asked size of the ask holding its edge, (a) `0 < s < a` (`s > a` for `blend_too_small`);
/// (b) every ask scaled by `s / a` (their ratios kept, as scx's `fits` means) builds and
/// passes I1; (c) scaled one step past `s` (`max(2e-3 s, 1e3 · zone)` up, or `2e-3 s` down
/// for a size too small) it is refused again by the same name. scx finds the fit by building
/// and stops within about `1e-3` of the open bound, hence `2e-3`. Returns `s`.
///
/// Every ask is scaled, as `Size::scale` and the plain `fits` mean. Some of scx's corner
/// refusals find their fit with the other asks held (their own docs say which); a case of
/// those may fail (b) or (c) here without scx being wrong, and its family says so in
/// `KNOWN`. A law's size is not scaled: [`table`] does not run I4 on a law.
///
/// # Errors
///
/// Not a sized refusal, or the part that fails.
pub fn named_size(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    out: &Outcome,
) -> Result<f64, String> {
    let Outcome::Refused {
        fits: Some(s),
        edge: Some(edge),
        name,
        ..
    } = out
    else {
        return Err(format!("not a sized refusal: {}", out.line()));
    };
    let s = *s;
    let ask = asks
        .iter()
        .find(|a| a.edges.contains(edge))
        .ok_or("the named edge is in no ask")?;
    let a = ask.size.scale().mm();
    let small = *name == "blend_too_small";
    if !(s > 0.0 && if small { s > a } else { s < a }) {
        return Err(format!("names {s} against the asked {a}"));
    }
    let at = |size: f64| -> Result<Outcome, String> {
        Ok(run(body, &scaled_asks(asks, size / a)?, opts))
    };
    match at(s)? {
        Outcome::Built { sound, .. } => {
            sound.map_err(|e| format!("built at the named {s}, but {e}"))?;
        }
        other => return Err(format!("at the named {s}: {}", other.line())),
    }
    // a size too small is a few zones at most: the step down is a share of it
    let next = if small {
        s * (1.0 - 2e-3)
    } else {
        s + (2e-3 * s).max(1e3 * doc().resolution().zone().mm())
    };
    match at(next)? {
        Outcome::Refused {
            kind: ErrorKind::Refused,
            name: n,
            ..
        } if n == *name => Ok(s),
        other => Err(format!(
            "past the named {s}, at {next}, not refused as {name}: {}",
            other.line()
        )),
    }
}

/// I6: two runs of `asks` on `body` give the same record bytes, or the same error.
///
/// # Errors
///
/// The difference.
pub fn twice(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<(), String> {
    let a = blend_raw(body, asks, opts, BUDGET);
    let b = blend_raw(body, asks, opts, BUDGET);
    match (a, b) {
        (Ok(x), Ok(y)) => {
            let ex = scx_record::encode(&x.done.body).map_err(|e| format!("encode: {e:?}"))?;
            let ey = scx_record::encode(&y.done.body).map_err(|e| format!("encode: {e:?}"))?;
            if ex == ey {
                Ok(())
            } else {
                Err("two runs give different record bytes".into())
            }
        }
        (Err(x), Err(y)) if x == y => Ok(()),
        (x, y) => Err(format!(
            "two runs differ: {} then {}",
            x.map_or_else(|e| e.to_string(), |_| "built".into()),
            y.map_or_else(|e| e.to_string(), |_| "built".into())
        )),
    }
}

/// The orders I7 compares: as given; each ask's edges reversed; the asks reversed; one ask
/// per edge, where no edge runs on smoothly into another (splitting a smooth run into asks
/// asks for ends there).
pub fn orders(body: &Brep, asks: &[BlendAsk]) -> Vec<(&'static str, Vec<BlendAsk>)> {
    let mut out = vec![("as given", asks.to_vec())];
    if asks.iter().any(|a| a.edges.len() > 1) {
        let r = asks
            .iter()
            .map(|a| BlendAsk {
                edges: a.edges.iter().rev().copied().collect(),
                ..a.clone()
            })
            .collect();
        out.push(("edges reversed", r));
    }
    if asks.len() > 1 {
        out.push(("asks reversed", asks.iter().rev().cloned().collect()));
    }
    let edges: Vec<_> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let lone = edges.iter().all(|&e| chain(body, e).len() == 1);
    let law = asks
        .iter()
        .any(|a| matches!(a.size, scx_blend::Size::Law(_)));
    if edges.len() > asks.len() && lone && !law {
        let one = asks
            .iter()
            .flat_map(|a| {
                a.edges.iter().map(|&e| BlendAsk {
                    edges: vec![e],
                    ..a.clone()
                })
            })
            .collect();
        out.push(("one ask per edge", one));
    }
    out
}

/// I7: every order of [`orders`] gives the same body by `relations::all_same` (measures and
/// counts), or every one refuses by the same name. Ids may differ, so record bytes are not
/// compared across orders.
pub fn any_order(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> relations::Outcome {
    let runs: Vec<(&str, Result<Brep, String>)> = orders(body, asks)
        .into_iter()
        .map(|(name, a)| {
            (
                name,
                blend_raw(body, &a, opts, BUDGET)
                    .map(|b| b.done.body)
                    .map_err(|e| e.name().to_string()),
            )
        })
        .collect();
    match relations::all_same(&runs) {
        relations::Outcome::NotJudged(_) => {
            let names: BTreeSet<&str> = runs
                .iter()
                .filter_map(|(_, r)| r.as_ref().err().map(String::as_str))
                .collect();
            if names.len() == 1 {
                relations::Outcome::Holds
            } else {
                relations::Outcome::Broken(format!("orders refuse differently: {names:?}"))
            }
        }
        other => other,
    }
}

/// One case.
#[derive(Clone, Copy, Debug)]
pub struct Case {
    /// The id, `<base>-<transform>-<kind>`.
    pub id: &'static str,
    /// The body, built [`Build::Direct`].
    pub base: Base,
    /// The changes of representation, in order.
    pub alters: &'static [Alter],
    /// A point on each picked edge after the alterations; [`asks`] adds the smooth run.
    pub picks: &'static [[f64; 3]],
    /// What is blended.
    pub kind: Kind,
    /// Its size, mm.
    pub size: f64,
    /// What it must give.
    pub expect: Expect,
    /// Whether I6 and I7 run on it ([`Case::quick`] switches them off for a slow case).
    pub full: bool,
}

impl Case {
    /// A case with I6 and I7 on.
    pub const fn new(
        id: &'static str,
        base: Base,
        alters: &'static [Alter],
        picks: &'static [[f64; 3]],
        kind: Kind,
        size: f64,
        expect: Expect,
    ) -> Self {
        Self {
            id,
            base,
            alters,
            picks,
            kind,
            size,
            expect,
            full: true,
        }
    }

    /// The case without I6 and I7 (the tally still counts the checks that ran).
    pub const fn quick(mut self) -> Self {
        self.full = false;
        self
    }
}

/// A case with several asks, options or its own body.
#[derive(Clone, Copy, Debug)]
pub struct CaseN {
    /// The id.
    pub id: &'static str,
    /// The body before the alterations.
    pub body: fn() -> Result<Brep, String>,
    /// The changes of representation, in order.
    pub alters: &'static [Alter],
    /// The asks: picks (each with its smooth run), kind and size.
    pub asks: &'static [(&'static [[f64; 3]], Kind, f64)],
    /// The options.
    pub opts: fn() -> BlendOptions,
    /// What it must give.
    pub expect: Expect,
    /// Whether I6 and I7 run on it.
    pub full: bool,
}

/// What a row of either form comes to, ready to run.
struct Prepared {
    id: &'static str,
    body: Result<Brep, String>,
    alters: &'static [Alter],
    asks: Vec<(&'static [[f64; 3]], Kind, f64)>,
    opts: BlendOptions,
    expect: Expect,
    full: bool,
    /// What identifies the unaltered run, so rows sharing one run it once.
    unaltered: String,
}

impl From<&Case> for Prepared {
    fn from(c: &Case) -> Self {
        Self {
            id: c.id,
            body: base(c.base, Build::Direct),
            alters: c.alters,
            asks: vec![(c.picks, c.kind, c.size)],
            opts: BlendOptions::default(),
            expect: c.expect,
            full: c.full,
            unaltered: format!("{:?} {:?} {:?} {}", c.base, c.picks, c.kind, c.size),
        }
    }
}

impl From<&CaseN> for Prepared {
    fn from(c: &CaseN) -> Self {
        Self {
            id: c.id,
            body: (c.body)(),
            alters: c.alters,
            asks: c.asks.to_vec(),
            opts: (c.opts)(),
            expect: c.expect,
            full: c.full,
            unaltered: format!("{} unaltered", c.id),
        }
    }
}

/// The asks of a prepared row on `body`.
fn asks_on(body: &Brep, p: &Prepared) -> Result<Vec<BlendAsk>, String> {
    let mut out = Vec::new();
    for &(picks, kind, size) in &p.asks {
        out.extend(asks(body, picks, kind, size)?);
    }
    Ok(out)
}

/// A row's body after its alterations, its asks and the outcome.
fn run_prepared(p: &Prepared, altered: bool) -> (Option<(Brep, Vec<BlendAsk>)>, Outcome) {
    let body = match &p.body {
        Ok(b) => b,
        Err(e) => return (None, Outcome::SetUp(format!("base: {e}"))),
    };
    let body = if altered {
        match apply(body, p.alters) {
            Ok(b) => b,
            Err(e) => return (None, Outcome::SetUp(format!("alteration: {e}"))),
        }
    } else {
        body.clone()
    };
    let a = match asks_on(&body, p) {
        Ok(a) => a,
        Err(e) => return (None, Outcome::SetUp(format!("asks: {e}"))),
    };
    let out = run(&body, &a, &p.opts);
    (Some((body, a)), out)
}

/// The runs of a table, kept so a row that is also a reference runs once.
#[derive(Default)]
struct Runs {
    /// Each row's own run by id: its altered body and asks, and the outcome.
    rows: BTreeMap<&'static str, Ran>,
    /// The unaltered runs, by what identifies them.
    unaltered: BTreeMap<String, Outcome>,
}

/// A row's body after its alterations with its asks (when set up), and the outcome.
type Ran = (Option<(Brep, Vec<BlendAsk>)>, Outcome);

impl Runs {
    fn row(&mut self, p: &Prepared) -> Ran {
        self.rows
            .entry(p.id)
            .or_insert_with(|| run_prepared(p, true))
            .clone()
    }

    fn unaltered(&mut self, p: &Prepared) -> Outcome {
        self.unaltered
            .entry(p.unaltered.clone())
            .or_insert_with(|| run_prepared(p, false).1)
            .clone()
    }
}

/// The verdict of an `Expect::Same` row: `out` against its reference `r` (plan I3).
fn against_reference(r: &Outcome, out: &Outcome, expect: &Expect, tally: &mut Tally) -> Verdict {
    let unjudged = |why: &str| Verdict::new(Class::NotJudged, format!("{why}: {}", r.line()));
    match (r, out) {
        (_, Outcome::SetUp(e)) => Verdict::new(Class::NotJudged, e.clone()),
        (Outcome::Built { .. }, Outcome::Built { .. }) => {
            let t = against_truth(out, expect);
            if !t.class.passes() {
                return t;
            }
            let s = same(r, out);
            tally.count(Invariant::SplitSame, s.is_ok());
            match s {
                Ok(()) => t,
                Err(e) => Verdict::new(Class::Differs, e),
            }
        }
        // a defect or a run out of budget is its own class, whatever the reference gave
        (
            _,
            Outcome::Refused {
                kind: ErrorKind::Defect | ErrorKind::Exhausted | ErrorKind::Cancelled,
                ..
            },
        ) => refused_class(out),
        (Outcome::Built { .. }, Outcome::Refused { .. }) => {
            tally.count(Invariant::SplitSame, false);
            Verdict::new(
                Class::Differs,
                format!("{}; the reference builds", out.line()),
            )
        }
        (Outcome::Refused { .. }, Outcome::Refused { .. }) => {
            let s = same(r, out);
            tally.count(Invariant::SplitSame, s.is_ok());
            match s {
                Ok(()) => unjudged("refused as the reference is, which does not build"),
                Err(e) => Verdict::new(Class::Differs, e),
            }
        }
        (
            Outcome::Refused {
                kind: ErrorKind::Refused,
                ..
            },
            Outcome::Built { .. },
        ) => {
            tally.count(Invariant::SplitSame, false);
            let t = against_truth(out, expect);
            if t.class.passes() {
                Verdict::new(
                    Class::Differs,
                    format!("builds; the reference {}", r.line()),
                )
            } else {
                t
            }
        }
        (_, Outcome::Built { sound: Err(e), .. }) => {
            Verdict::new(Class::Defect, format!("built, but {e}"))
        }
        _ => unjudged("the reference does not build"),
    }
}

/// Judges one prepared row into `tally`; `reference` gives an `Expect::Same` row's
/// reference outcome, `None` for an id not in the table.
fn judge_prepared(
    p: &Prepared,
    runs: &mut Runs,
    reference: impl FnOnce(&mut Runs, &'static str) -> Option<Outcome>,
    tally: &mut Tally,
) {
    let (ran, out) = runs.row(p);
    if let Outcome::Built { sound, .. } = &out {
        tally.count(Invariant::Contract, sound.is_ok());
    }
    let mut v = match p.expect {
        Expect::Same { of } => {
            if let Some(r) = reference(runs, of) {
                against_reference(&r, &out, &p.expect, tally)
            } else {
                tally
                    .faults
                    .push(format!("{}: no reference row {of} in the table", p.id));
                Verdict::new(Class::NotJudged, format!("no row {of}"))
            }
        }
        expect => {
            let mut t = against_truth(&out, &expect);
            if out.body().is_some() {
                tally.count(Invariant::Truth, t.class.passes());
            }
            if let (Some((b, a)), Outcome::Refused { fits: Some(_), .. }) = (&ran, &out)
                && !a.iter().any(|x| matches!(x.size, scx_blend::Size::Law(_)))
            {
                let n = named_size(b, a, &p.opts, &out);
                tally.count(Invariant::NamedSize, n.is_ok());
                if let Err(e) = n {
                    if t.class == Class::RefusedRight {
                        t = Verdict::new(Class::RefusedWrongSize, e);
                    } else {
                        let _ = write!(t.why, "; named size: {e}");
                    }
                }
            }
            if !p.alters.is_empty() {
                let r = runs.unaltered(p);
                if !matches!(r, Outcome::SetUp(_)) && !matches!(out, Outcome::SetUp(_)) {
                    let s = same(&r, &out);
                    tally.count(Invariant::SplitSame, s.is_ok());
                    if let Err(e) = s {
                        if t.class.passes() {
                            t = Verdict::new(Class::Differs, e);
                        } else {
                            let _ = write!(t.why, "; differs from unsplit: {e}");
                        }
                    }
                }
            }
            t
        }
    };
    if p.full
        && let Some((b, a)) = &ran
    {
        let d = twice(b, a, &p.opts);
        tally.count(Invariant::Determinism, d.is_ok());
        let o = any_order(b, a, &p.opts);
        if !matches!(o, relations::Outcome::NotJudged(_)) {
            tally.count(Invariant::Order, !o.is_broken());
        }
        for e in [d.err(), o.is_broken().then(|| o.to_string())]
            .into_iter()
            .flatten()
        {
            if v.class.passes() {
                v = Verdict::new(Class::Defect, e);
            } else {
                let _ = write!(v.why, "; {e}");
            }
        }
    }
    tally.judge(p.id, v);
}

/// Runs the rows of `table` that `pick` takes, in order, into `tally`. An `Expect::Same`
/// row's reference is looked up in the whole table (picked or not) and each row runs once;
/// a reference id the table does not hold, or an id two rows share, is a fault of the tally.
pub fn table(table: &[Case], pick: impl Fn(&Case) -> bool, tally: &mut Tally) {
    tally.faults.extend(repeated(table.iter().map(|c| c.id)));
    let mut runs = Runs::default();
    for c in table.iter().filter(|c| pick(c)) {
        judge_prepared(
            &Prepared::from(c),
            &mut runs,
            |runs, of| {
                if let Some(r) = runs.rows.get(of) {
                    return Some(r.1.clone());
                }
                let r = table.iter().find(|r| r.id == of)?;
                Some(runs.row(&Prepared::from(r)).1)
            },
            tally,
        );
    }
}

/// [`table`] for rows of [`CaseN`].
pub fn table_n(table: &[CaseN], pick: impl Fn(&CaseN) -> bool, tally: &mut Tally) {
    tally.faults.extend(repeated(table.iter().map(|c| c.id)));
    let mut runs = Runs::default();
    for c in table.iter().filter(|c| pick(c)) {
        judge_prepared(
            &Prepared::from(c),
            &mut runs,
            |runs, of| {
                if let Some(r) = runs.rows.get(of) {
                    return Some(r.1.clone());
                }
                let r = table.iter().find(|r| r.id == of)?;
                Some(runs.row(&Prepared::from(r)).1)
            },
            tally,
        );
    }
}

/// Each id more than one row of a table has: a row's run is kept by its id, so two rows of
/// one id would share the first one's outcome.
fn repeated(ids: impl Iterator<Item = &'static str>) -> Vec<String> {
    let mut seen = BTreeSet::new();
    let mut twice = BTreeSet::new();
    for id in ids {
        if !seen.insert(id) {
            twice.insert(id);
        }
    }
    twice
        .into_iter()
        .map(|id| format!("{id}: two rows of the table have this id"))
        .collect()
}
