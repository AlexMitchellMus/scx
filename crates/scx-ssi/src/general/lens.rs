//! The depth of a traced closed loop on the field path (04 11-30, SS4 thin lens; research
//! 73, "SS-align as built").
//!
//! A closed loop whose lens is no deeper than the coincidence is a touch, in every method:
//! the closed forms type it by the depth `big - |d| <= tol` of their cap or lens, and the
//! field path by this proof. The loop's lens is the part of the net side inside it, which
//! lies on the far side of the field surface; it is no deeper than the coincidence when
//! every point of it is within the coincidence of the field surface.
//!
//! Let `B` be the box of the chain's vertices in the net side's uv and `G` that box grown
//! by half its larger side on every side (and clipped to the extent). The trace claims every
//! zero of the field over the extent (topology up to the coincidence, 73 §4.6), so when no
//! other chain's box, no critical cell and no coincident region meets `G`, the loop is the
//! only zero there: the field has one sign `s` outside the loop in `G` and the other inside.
//! `s` is proved at `G`'s corners, which lie outside the loop. Then
//!
//! `s g + c W^k > 0` over every square of the pieces that meets `G`,
//!
//! with `c` the piece's coincidence bound (field module docs: `|g| <= c W^k` puts the point
//! within the coincidence of the field surface), proves the lens shallow: inside the loop
//! `s g < 0`, so `|g| < c W^k` there. The squares are the pieces' own, halved exactly
//! (Bernstein quarters), so the proof reads the same coefficients the trace does.
//!
//! A loop deeper than the coincidence fails the proof by its own depth, and fails it at
//! once: the value `s g + c W^k` at the vertices' centroid, or at the middle of a square the
//! coefficients do not settle, proved negative, keeps the loop. So does any proof not
//! closed within [`LEVELS`] halvings below `G`'s size or [`SQUARES`] squares, and any
//! piece of `G` no pair names (it is apart from the field side by the survey's boxes, so a
//! lens reaching it is deep). A loop within the shifts and the net's distance of the
//! coincidence (`c` is `m (tol - shift - delta)`, not `m tol`) stays traced: the proof errs
//! only towards the trace.

use scx_algo::bernstein::{Bounded, Half};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::field::bounds;
use super::implicit::Implicit;
use super::net::Net;
use super::zeros::{Chain, Near, casteljau_err, strict_sign};
use crate::error::SsiError;

/// Halvings below `G`'s larger side past which a square the coefficients do not settle
/// leaves the loop traced.
const LEVELS: u32 = 6;

/// Squares per loop past which the proof leaves the loop traced.
const SQUARES: usize = 4096;

/// One piece's field over its uv, with its coincidence bound.
struct Field {
    uv: Extent2d,
    g: Bounded,
    wk: Bounded,
    c: f64,
}

/// What the trace around the loops holds, besides the chains.
pub(super) struct Around<'a> {
    pub(super) ns: &'a Surface,
    pub(super) ne: &'a Extent2d,
    pub(super) form: &'a Implicit,
    /// The pieces of the net side the pairs name: uv and box.
    pub(super) pieces: &'a [(Extent2d, Extent3d)],
    pub(super) near: &'a [Near],
    pub(super) overlaps: bool,
    pub(super) tol: f64,
}

/// For each chain, the net uv of its touch when it is a closed loop proved no deeper than
/// the coincidence (module docs); `None` keeps it.
pub(super) fn shallow(
    chains: &[Chain],
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Option<Point2>>, SsiError> {
    let boxes: Vec<Option<Extent2d>> = chains
        .iter()
        .map(|c| Extent2d::hull(c.verts.iter().map(|(uv, _)| *uv)))
        .collect();
    let mut out = Vec::with_capacity(chains.len());
    for (i, chain) in chains.iter().enumerate() {
        let lens = match boxes.get(i).copied().flatten() {
            Some(b) if chain.ends.is_none() && chain.verts.len() >= 3 && !around.overlaps => {
                one(chain, i, b, &boxes, around, budget, stop)?
            }
            _ => None,
        };
        out.push(lens);
    }
    Ok(out)
}

/// The proof for chain `i` with vertex box `b`.
fn one(
    chain: &Chain,
    i: usize,
    b: Extent2d,
    boxes: &[Option<Extent2d>],
    around: &Around<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, SsiError> {
    let side = b.max_dimension();
    let Some(g_box) = (side > 0.0)
        .then(|| b.expanded(0.5 * side))
        .flatten()
        .and_then(|g| g.intersect(*around.ne))
    else {
        return Ok(None);
    };
    let meets = |o: &Extent2d| o.intersect(g_box).is_some();
    let alone = boxes
        .iter()
        .enumerate()
        .all(|(j, o)| j == i || o.is_none_or(|o| !meets(&o)))
        && around.near.iter().all(|n| !meets(&n.rect));
    if !alone {
        return Ok(None);
    }
    // The pieces over `G`, and whether they cover it.
    let mut fields = Vec::new();
    let mut area = Ivl::from(0.0);
    for (uv, bbox) in around.pieces {
        let Some(part) = uv.intersect(g_box) else {
            continue;
        };
        let built = || -> Option<Field> {
            let net = Net::of(around.ns, uv)?;
            let g = around.form.field(&net)?;
            let wk = net.weight_power(around.form.degree())?;
            let c = bounds(around.form, bbox, net.delta, around.tol)?.coincident;
            (c > 0.0).then_some(Field { uv: *uv, g, wk, c })
        };
        let Some(f) = built() else {
            return Ok(None);
        };
        area = area + Ivl::from(part.x_length()) * Ivl::from(part.y_length());
        fields.push(f);
    }
    let whole = Ivl::from(g_box.x_length()) * Ivl::from(g_box.y_length());
    if area.hi < whole.lo {
        return Ok(None);
    }
    // The sign outside the loop, at `G`'s corners.
    let corners = [
        g_box.min(),
        Point2::new(g_box.x_max(), g_box.y_min()),
        Point2::new(g_box.x_min(), g_box.y_max()),
        g_box.max(),
    ];
    let mut sign = None;
    for p in corners {
        let s = at(&fields, p).and_then(|(g, _, _)| {
            if g.lo > 0.0 {
                Some(1.0)
            } else if g.hi < 0.0 {
                Some(-1.0)
            } else {
                None
            }
        });
        match (s, sign) {
            (Some(s), None) => sign = Some(s),
            (Some(s), Some(t)) if s == t => {}
            _ => return Ok(None),
        }
    }
    let Some(s) = sign else {
        return Ok(None);
    };
    // The deepest point found: (s g / W^k, uv); the centroid first, which also answers a
    // deep loop at once.
    let n = chain.verts.len() as f64;
    let sum = chain
        .verts
        .iter()
        .fold((0.0, 0.0), |(x, y), (uv, _)| (x + uv.x, y + uv.y));
    let centroid = Point2::new(sum.0 / n, sum.1 / n);
    let mut best: Option<(f64, Point2)> = None;
    if let Some((g, w, c)) = at(&fields, centroid) {
        let sg = Ivl::from(s) * g;
        if (sg + Ivl::from(c) * w).hi < 0.0 {
            return Ok(None);
        }
        best = Some((sg.mid() / w.mid(), centroid));
    }
    let floor = g_box.max_dimension() / f64::from(1_u32 << LEVELS);
    let mut squares = 0_usize;
    for f in &fields {
        let mut stack = vec![(f.uv, f.g.clone(), f.wk.clone())];
        while let Some((rect, g, wk)) = stack.pop() {
            if rect.intersect(g_box).is_none() {
                continue;
            }
            budget.charge(1)?;
            stop.check()?;
            squares += 1;
            let Ok(p) = g.scale(s).add_scaled(&wk, f.c) else {
                return Ok(None);
            };
            if strict_sign(&p) == Some(1) {
                continue;
            }
            let (du, dv) = p.f.degrees();
            let e = casteljau_err(&p, du + dv);
            let mid = rect.mid();
            let inner = g_box.contains_point(mid, 0.0);
            if inner && (Ivl::from(p.f.eval(0.5, 0.5)) + Ivl::from(e)).hi < 0.0 {
                return Ok(None);
            }
            let depth = s * g.f.eval(0.5, 0.5) / wk.f.eval(0.5, 0.5);
            if inner && best.is_none_or(|(d, _)| depth < d) {
                best = Some((depth, mid));
            }
            if rect.max_dimension() <= floor || squares >= SQUARES {
                return Ok(None);
            }
            for (hu, hv) in [
                (Half::Lower, Half::Lower),
                (Half::Upper, Half::Lower),
                (Half::Lower, Half::Upper),
                (Half::Upper, Half::Upper),
            ] {
                let pick = |h: Half, lo: f64, hi: f64| {
                    let m = 0.5 * (lo + hi);
                    match h {
                        Half::Lower => (lo, m),
                        Half::Upper => (m, hi),
                    }
                };
                let (x0, x1) = pick(hu, rect.x_min(), rect.x_max());
                let (y0, y1) = pick(hv, rect.y_min(), rect.y_max());
                let Some(r) = Extent2d::from_bounds(x0, y0, x1, y1) else {
                    return Ok(None);
                };
                stack.push((r, g.quarter(hu, hv), wk.quarter(hu, hv)));
            }
        }
    }
    Ok(best.map(|(_, uv)| uv))
}

/// `g`, `W^k` (each with its rounding) and the coincidence bound at `uv`, from the first
/// piece holding it.
fn at(fields: &[Field], uv: Point2) -> Option<(Ivl, Ivl, f64)> {
    let f = fields.iter().find(|f| f.uv.contains_point(uv, 0.0))?;
    let local = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
    let su = local(uv.x, f.uv.x_min(), f.uv.x_max());
    let sv = local(uv.y, f.uv.y_min(), f.uv.y_max());
    let value = |b: &Bounded| {
        let (du, dv) = b.f.degrees();
        let e = Ivl::from(casteljau_err(b, du + dv));
        let v = Ivl::from(b.f.eval(su, sv));
        Ivl::new((v - e).lo, (v + e).hi)
    };
    Some((value(&f.g), value(&f.wk), f.c))
}
