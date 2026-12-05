// Written for solidcorex. Apache-2.0.
//! The surface a query reads a face as: a procedural face through its certified net when the
//! net is close enough, else the surface itself (BO32, `BO32c`, `BO32f`). One rule for every
//! caller (the Boolean's face-face stage and contact, the body query's ray cast and pick).

use std::borrow::Cow;
use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface};

use crate::Surface;

/// `uv` with each periodic direction it spans a whole period or more of replaced by the
/// surface's own period, `[base, base + period]`. A face's box is a rounded-out enclosure,
/// so a face that closes around the surface (a whole cylinder wall) has one a few ulps wider
/// than the period, which the surface's NURBS image refuses. A face covers each point of
/// its surface once, so the period covers it whole; the general intersector's answer is in
/// 3D, so nothing downstream reads which window it was traced in.
///
/// A bounded direction is cut back to the domain the same way: a NURBS surface has no
/// points past its knots and a sphere none past its poles, and the few ulps a rounded box
/// pokes past them left the patch enclosure and the NURBS image nothing to read (BO23). A
/// direction bounded at one end is cut back at that end: a cone has no points past its
/// apex, and a face running to the apex has a box a few ulps past it, which the cone's
/// NURBS image refuses (PF1032).
#[must_use]
pub fn one_period(s: &Surface, uv: Extent2d) -> Extent2d {
    let d = s.domain();
    let axis = |dom: ParamDomain, e: Extent1d| match dom {
        ParamDomain::Periodic { period, base, .. } if e.length() >= period => {
            Extent1d::new(base, base + period).unwrap_or(e)
        }
        ParamDomain::Bounded(b) => e.intersect(b).unwrap_or(e),
        ParamDomain::AtLeast { from, .. } if e.min() < from => {
            Extent1d::new(from, e.max()).unwrap_or(e)
        }
        ParamDomain::AtMost { to, .. } if to < e.max() => Extent1d::new(e.min(), to).unwrap_or(e),
        _ => e,
    };
    let (u, v) = (axis(d.u, uv.x_interval()), axis(d.v, uv.y_interval()));
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap_or(uv)
}

/// The surface a curve or another face is intersected with for `surface` over `uv`, and the
/// gap that adds. A procedural face is read through its net, as the pin reads its screw
/// walls (they are their nets there): the net and the definition share their `uv`, and the
/// net's bound holds where its knots' box covers `uv`. Its certificate is the net's
/// ([`Procedural::net_over`](crate::Procedural::net_over): certified, or a fit's
/// conservative upper bound), and the read is taken only when it lies within `zone`, so the
/// face's points stay one with the net's; the caller widens its reach by the gap. Any
/// other surface, or a net past `zone` or short of `uv`, is read as itself with no gap (a
/// procedural one is then refused by the intersector's own name). The net is asked of `uv`
/// as the intersector reads it, each direction cut to one period or the domain
/// ([`one_period`]): a face that closes around a screw wall's profile has a box a few ulps
/// past the net's knots, and the net covers the period whole (CO33).
#[must_use]
pub fn read_as<'s>(surface: &'s Surface, uv: &Extent2d, zone: f64) -> (Cow<'s, Surface>, f64) {
    if let Surface::Procedural(p) = surface {
        let window = one_period(surface, *uv);
        let read = p.net_over(&window).or_else(|| {
            let (cut, strip) = past_the_seam(surface, p.net(), window)?;
            p.net_over(&cut).map(|(net, bound)| (net, bound + strip))
        });
        if let Some((net, bound)) = read
            && bound <= zone
        {
            return (Cow::Owned(Surface::Nurbs(Arc::new(net.clone()))), bound);
        }
    }
    (Cow::Borrowed(surface), 0.0)
}

/// A box `uv` that pokes past one end of a periodic direction's period `[base, base +
/// period]` while spanning less than the period, on a net that covers the period whole: the
/// box cut back to the period, and a bound on how far a point of the strip cut off lies from
/// the box kept. The strip is the period's other end on the net (the surface is the same a
/// period on), and each of its points is within `delta sup |S_u|` (`S_v` in `v`) of the point
/// on the period's end on the same line, which the box kept holds: `delta` the strip's width
/// rounded up, `|S_u|` enclosed over the strip on the net. A face's box is a rounded-out
/// enclosure, so a face that starts on the seam (a partial revolution's first side at `u =
/// 0`) has one a little past it. `None` where no direction pokes past so, or the partials
/// cannot be enclosed.
fn past_the_seam(s: &Surface, net: &NurbsSurface<3>, uv: Extent2d) -> Option<(Extent2d, f64)> {
    let d = s.domain();
    let have = net.domain();
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let (u, gu) = cut_back(net, d.u, have.x_interval(), u, v, true)?;
    let (v, gv) = cut_back(net, d.v, have.y_interval(), v, u, false)?;
    let gap = (gu + gv).hi;
    (gap > 0.0)
        .then(|| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()))
        .flatten()
        .map(|b| (b, gap))
}

/// One direction of [`past_the_seam`]: `e` (along `u` where `along_u`, else `v`, with
/// `other` the box's other direction) cut back to the period, and the strip's bound;
/// `e` itself and no gap where it does not poke past so.
fn cut_back(
    net: &NurbsSurface<3>,
    dom: ParamDomain,
    covered: Extent1d,
    e: Extent1d,
    other: Extent1d,
    along_u: bool,
) -> Option<(Extent1d, Ivl)> {
    let none = Some((e, Ivl::from(0.0)));
    let ParamDomain::Periodic { period, base, .. } = dom else {
        return none;
    };
    let top = base + period;
    if !(covered.min() <= base && top <= covered.max()) || e.length() >= period {
        return none;
    }
    // the strip's width rounded up, and the strip at the other end rounded out
    let width = |a: f64, b: f64| (Ivl::from(a) - Ivl::from(b)).hi;
    let (cut, delta, strip) = if e.min() < base && e.max() <= top {
        let delta = width(base, e.min());
        let from = (Ivl::from(top) - Ivl::from(delta)).lo;
        (Extent1d::new(base, e.max())?, delta, Ivl::new(from, top))
    } else if e.max() > top && e.min() >= base {
        let delta = width(e.max(), top);
        let to = (Ivl::from(base) + Ivl::from(delta)).hi;
        (Extent1d::new(e.min(), top)?, delta, Ivl::new(base, to))
    } else {
        return none;
    };
    let other = Ivl::new(other.min(), other.max());
    let (b, along) = if along_u {
        ([strip, other], (1, 0))
    } else {
        ([other, strip], (0, 1))
    };
    let jet = net.partials_over::<1>(b, 0, About::Middle).ok()?;
    let p = jet.get(along.0, along.1)?;
    let speed = Vec3::new(p[0], p[1], p[2]).norm();
    Some((cut, Ivl::from(delta) * speed))
}
