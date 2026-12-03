// Written for solidcorex. Apache-2.0.
//! Rails of two blends that meet at a point on a support they share (row `LP1-NG7`; the
//! pin's `split_touching_rails`, tangency-labs/solidcraft#23835).
//!
//! Two rounds whose bands only touch leave the support between their rails pinched to a
//! point: the support's boundary there is one loop that passes through the touch twice, so
//! the point is a vertex of both rails. Each rail is split where another blend's rail on the
//! same support meets it ([`meetings`]), and the support's two loops through the vertex
//! become one ([`crate::insert`]). A meeting within one vertex's reach of a rail's end is at
//! that end: that rail is not split, and the other is split at that end. A meeting at an end
//! of both rails (a corner's, a join's) splits neither; nor does a stretch where two rails
//! run together.
//!
//! | pin (`session/touching_rails.rs`) | here |
//! |---|---|
//! | `split_touching_rails`: each rail split at `curve_contacts` with another blend's rail on its face | [`meetings`], the splits written with the rails ([`crate::insert`]) |
//! | `foot`: an end of one rail dropped on the other | the meeting's own parameter on the other rail: one search answers both |
//! | `rail_side`, `insert_rail_pieces_after`: the pseudo-B-rep's rail lists | none: a rail's pieces are its slot's, in spine order |
//!
//! **Search.** Each pair of rails on one support, of different faces, is sampled at
//! [`SAMPLES`] points each; a pair whose nearest samples lie further apart than the two
//! sample spacings cannot meet. Otherwise the nearest pair is refined by golden-section
//! search, the distance to the other rail itself a golden-section minimum around its sample:
//! a meeting is a point where the two lie within the reach. One meeting per pair is taken
//! (rails that cross twice overlap, and the room check refuses that).

use scx_num::budget::{Budget, Exhausted};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::BlendFace;
use scx_curve::Curve;

/// Points each rail is sampled at before the nearest pair is refined.
const SAMPLES: usize = 32;

/// Golden-section steps for each refinement: the bracket shrinks to 0.618^60 of a sample
/// spacing, below rounding.
const STEPS: usize = 60;

/// One rail of a meeting: its chain, face and rail (0 or 1), the parameter on its curve,
/// and the end (0 or 1) the meeting is at, if it is at one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RailAt {
    pub(crate) chain: usize,
    pub(crate) face: usize,
    pub(crate) rail: usize,
    pub(crate) t: f64,
    pub(crate) end: Option<usize>,
}

/// Two rails of different faces on one support meeting at `point`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Meeting {
    pub(crate) a: RailAt,
    pub(crate) b: RailAt,
    pub(crate) point: Point3,
}

struct Sampled<'a> {
    chain: usize,
    face: usize,
    rail: usize,
    curve: &'a Curve,
    over: Extent1d,
    points: Vec<Point3>,
    /// The largest distance between two consecutive samples.
    spacing: f64,
}

fn param(over: Extent1d, k: usize) -> f64 {
    over.min() + over.length() * (k as f64) / ((SAMPLES - 1) as f64)
}

/// The minimum of `g` over `[lo, hi]` by golden-section search: its argument and value.
fn golden(lo: f64, hi: f64, g: impl Fn(f64) -> f64) -> (f64, f64) {
    const R: f64 = 0.618_033_988_749_894_9;
    let (mut a, mut b) = (lo, hi);
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let (mut gc, mut gd) = (g(c), g(d));
    for _ in 0..STEPS {
        if gc <= gd {
            b = d;
            d = c;
            gd = gc;
            c = b - R * (b - a);
            gc = g(c);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + R * (b - a);
            gd = g(d);
        }
    }
    if gc <= gd { (c, gc) } else { (d, gd) }
}

/// The meetings of every pair of rails of different faces on one support, `reach` the
/// distance within which two points are one vertex.
pub(crate) fn meetings(
    all: &[Vec<BlendFace>],
    reach: f64,
    budget: &mut Budget,
) -> Result<Vec<Meeting>, Exhausted> {
    // the rails, unsampled: most blends have no two faces' rails on one support, and those
    // pay nothing past this list
    let mut found = Vec::new();
    for (chain, got) in all.iter().enumerate() {
        for (face, f) in got.iter().enumerate() {
            for (rail, r) in f.rails().iter().enumerate() {
                if !r.is_pole() {
                    found.push((r.face(), chain, face, rail, r));
                }
            }
        }
    }
    let pairs: Vec<(usize, usize)> = found
        .iter()
        .enumerate()
        .flat_map(|(i, a)| {
            found
                .iter()
                .enumerate()
                .skip(i + 1)
                .filter(move |(_, b)| a.0 == b.0 && (a.1, a.2) != (b.1, b.2))
                .map(move |(j, _)| (i, j))
        })
        .collect();
    if pairs.is_empty() {
        return Ok(Vec::new());
    }
    let mut sampled: Vec<Option<Sampled<'_>>> = Vec::new();
    sampled.resize_with(found.len(), || None);
    for &(i, j) in &pairs {
        for k in [i, j] {
            let (Some(slot), Some(&(_, chain, face, rail, r))) = (sampled.get_mut(k), found.get(k))
            else {
                continue;
            };
            if slot.is_some() {
                continue;
            }
            let over = r.over();
            let points: Vec<Point3> = (0..SAMPLES)
                .map(|k| r.curve().point(param(over, k)))
                .collect();
            let spacing = points
                .windows(2)
                .map(|w| match w {
                    [p, q] => (*q - *p).length(),
                    _ => 0.0,
                })
                .fold(0.0, f64::max);
            *slot = Some(Sampled {
                chain,
                face,
                rail,
                curve: r.curve(),
                over,
                points,
                spacing,
            });
        }
    }
    let mut out = Vec::new();
    for (i, j) in pairs {
        let (Some(Some(a)), Some(Some(b))) = (sampled.get(i), sampled.get(j)) else {
            continue;
        };
        budget.charge(1)?;
        if let Some(m) = meet(a, b, reach) {
            out.push(m);
        }
    }
    Ok(out)
}

/// Where rails `a` and `b` meet, if they do at a point inside one of them.
fn meet(a: &Sampled<'_>, b: &Sampled<'_>, reach: f64) -> Option<Meeting> {
    let mut best = (f64::INFINITY, 0, 0);
    for (k, p) in a.points.iter().enumerate() {
        for (l, q) in b.points.iter().enumerate() {
            let d = (*q - *p).length();
            if d < best.0 {
                best = (d, k, l);
            }
        }
    }
    let (d0, k, l) = best;
    if d0 > a.spacing + b.spacing + reach {
        return None;
    }
    let bracket = |s: &Sampled<'_>, k: usize| {
        let lo = param(s.over, k.saturating_sub(1));
        let hi = param(s.over, (k + 1).min(SAMPLES - 1));
        (lo, hi)
    };
    let (alo, ahi) = bracket(a, k);
    // a closed rail's nearest sample at its seam: the other side of the seam is near too
    let closed = (b.curve.point(b.over.min()) - b.curve.point(b.over.max())).length() <= reach;
    let across = match l {
        0 if closed => Some(bracket(b, SAMPLES - 1)),
        _ if closed && l == SAMPLES - 1 => Some(bracket(b, 0)),
        _ => None,
    };
    let near = bracket(b, l);
    let on_b = |p: Point3| {
        let dist = |u: f64| (b.curve.point(u) - p).length();
        let one = golden(near.0, near.1, dist);
        match across {
            Some((lo, hi)) => {
                let two = golden(lo, hi, dist);
                if two.1 < one.1 { two } else { one }
            }
            None => one,
        }
    };
    let (ta, d) = golden(alo, ahi, |t| on_b(a.curve.point(t)).1);
    if d > reach {
        return None;
    }
    let gap = |t: f64| on_b(a.curve.point(t)).1;
    // a stretch where the rails run together is not a point: a quarter sample on either
    // side they still lie within the reach
    let step = a.over.length() / ((SAMPLES - 1) as f64) / 4.0;
    let (lo, hi) = (ta - step, ta + step);
    if [lo, hi]
        .into_iter()
        .any(|t| a.over.contains_value(t, 0.0) && gap(t) <= reach)
    {
        return None;
    }
    let pa = a.curve.point(ta);
    let (tb, _) = on_b(pa);
    let pb = b.curve.point(tb);
    let end = |s: &Sampled<'_>, p: Point3| {
        [s.over.min(), s.over.max()]
            .iter()
            .position(|&t| (s.curve.point(t) - p).length() <= reach)
    };
    let (ea, eb) = (end(a, pa), end(b, pb));
    if ea.is_some() && eb.is_some() {
        return None;
    }
    let at = |s: &Sampled<'_>, t: f64, end: Option<usize>| RailAt {
        chain: s.chain,
        face: s.face,
        rail: s.rail,
        t,
        end,
    };
    Some(Meeting {
        a: at(a, ta, ea),
        b: at(b, tb, eb),
        point: pa + (pb - pa) * 0.5,
    })
}
