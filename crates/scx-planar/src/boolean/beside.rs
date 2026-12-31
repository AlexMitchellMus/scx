// Written for solidcorex. Apache-2.0.
//! Where a chorded curve of one operand runs beside a line, an arc or a circle of the other
//! part way along both: a hole's spline section touching the side of a sheet's flat, say.
//!
//! The arrangement draws a cubic as chords, and a chord lies off its curve by its sag, which
//! grows with the cubic. Between two chord ends a touch is out of its sight: the curve reaches
//! the other's side there and the chord does not, or the curve dips past it and the chord stays
//! short, or crosses it far from where the curve does. So the curve is cut where its gap to the
//! side is stationary too ([`crate::touch_split::beside`]):
//!
//! - Within the resolution of the side, to the rounding of the numbers, the two touch there, and
//!   the chords meet at the side's own point: one vertex of both, whatever is asked of it later.
//! - Farther off, the chords meet at the curve's own point. The side is cut below it as well: a
//!   dip's chords leave the side within the resolution at both of its ends, so a stretch of the
//!   side that spans the dip can have its ends and its middle all within the resolution of the
//!   curve, and no point test says which side of the curve it is on; the point below the deepest
//!   one is clear of it. The side's two pieces are one again in the answer, where nothing else
//!   meets them.
//! - Between such a point, or an end of the curve beside the side, and the next one on the other
//!   side of it, the curve crosses the side; it is cut there, at the side's point. An even cut
//!   that near the side by then, but not at the crossing, is left out: its vertex would glue the
//!   side to the curve and cut the dip short (as [`super::below_lines`] leaves such cuts out).

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;

use super::{Atom, Cut, Cuts, RegionBooleanError, chorded, dist, even_cuts, lies_on, paid};
use crate::profiles::{at, chords};
use crate::region::{Loop, Region};
use crate::segment::Segment;
use scx_num::vector2d::Point2;

/// The most stretches of a curve looked at beside one other curve. A touch is bracketed in some
/// tens; a curve that lies along the other keeps being halved, and has no one point to cut at.
const MOST: usize = 256;

/// The segments of `rs`, in the order the chorded operands number them.
fn segments<'r>(rs: &'r [&Region]) -> impl Iterator<Item = &'r Segment> {
    rs.iter()
        .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
        .flat_map(Loop::segments)
}

/// The cuts beside the other operand's sides, for both operands.
#[derive(Default)]
pub(super) struct Beside {
    /// For each operand segment, by its number, how its cuts change beside a side; not at all for
    /// a segment that is not chorded.
    pub(super) cuts: Vec<Change>,
    /// The points of sides below a curve's point farther from them than the resolution, each with
    /// the number of the side's segment.
    feet: Vec<(u32, Point2)>,
}

/// How the cuts of a chorded curve change beside the other operand's sides.
#[derive(Default)]
pub(super) struct Change {
    /// The cuts added.
    pub(super) more: Vec<Cut>,
    /// The parameters of the even cuts left out.
    pub(super) less: Vec<f64>,
}

impl Beside {
    pub(super) fn of(
        a: &[&Region],
        b: &[&Region],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, RegionBooleanError> {
        let mut out = Self::default();
        let before = segments(a).count();
        cuts(a, (b, before), res, &mut out, budget, stop)?;
        cuts(b, (a, 0), res, &mut out, budget, stop)?;
        Ok(out)
    }

    /// Adds the feet to `into`, the cuts of `atoms` (which run by their segments' numbers).
    pub(super) fn cut_sides(
        &self,
        atoms: &[Atom],
        zone: f64,
        into: &mut Cuts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), RegionBooleanError> {
        for &(source, foot) in &self.feet {
            let from = atoms.partition_point(|a| a.src < source);
            for (i, atom) in atoms
                .iter()
                .enumerate()
                .skip(from)
                .take_while(|(_, a)| a.src == source)
            {
                paid(1, budget, stop)?;
                if lies_on(atom, foot, zone) {
                    into.at.entry(i).or_default().push(foot);
                }
            }
        }
        Ok(())
    }
}

/// For each segment of `rs`, its cuts beside a line, an arc or a circle of `others`; none for a
/// segment that is not chorded. Each segment, each pair whose boxes come near and each stretch
/// looked at is a unit of `budget`, paid before it is read ([`MOST`] stretches at once), and `stop`
/// is asked at each payment. `others` come with the number of their first segment.
///
/// A curve with an end of the other on it (within [`Resolution::xsect`]) is left as it is: the
/// two may be one curve drawn twice, and that end is a cut already ([`super::chord_cuts`]).
///
/// # Errors
///
/// [`RegionBooleanError::Exhausted`] and [`RegionBooleanError::Stopped`].
fn cuts(
    rs: &[&Region],
    (others, first): (&[&Region], usize),
    res: Resolution,
    out: &mut Beside,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RegionBooleanError> {
    let zone = res.zone().mm();
    let mut pay = |units: usize| paid(units, budget, stop);
    let mut sides: Vec<(&Segment, Extent2d, u32)> = Vec::new();
    for (s, number) in segments(others).zip(first as u32..) {
        pay(1)?;
        if matches!(
            s,
            Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
        ) && let Some(b) = s.bounds()
        {
            sides.push((s, b, number));
        }
    }
    pay(sides.len())?;
    let tree = BoxTree::new(&sides.iter().map(|&(_, b, _)| b).collect::<Vec<_>>());
    for seg in segments(rs) {
        pay(1)?;
        let mut change = Change::default();
        if chorded(seg)
            && !sides.is_empty()
            && let Some(b) = seg.bounds()
        {
            let n = chords(seg);
            pay(n)?;
            let reach = zone + sag(seg, n);
            for k in tree.overlapping(&b, reach) {
                let Some(&(o, _, number)) = sides.get(k) else {
                    continue;
                };
                pay(MOST)?;
                let near = near_side(seg, o, n, (zone, reach));
                if !near.is_empty() && clear_ends(seg, o, res.xsect().mm()) {
                    for c in near {
                        match c {
                            Near::On(t, foot) => change.more.push((t, foot)),
                            Near::Glued(t) => change.less.push(t),
                            Near::Below(foot) => out.feet.push((number, foot)),
                            Near::Off(t, p, foot) if touches(o, p, zone) => {
                                change.more.push((t, foot));
                            }
                            Near::Off(t, p, foot) => {
                                change.more.push((t, p));
                                out.feet.push((number, foot));
                            }
                        }
                    }
                }
            }
        }
        out.cuts.push(change);
    }
    Ok(())
}

/// Where a curve runs beside a side of the other operand, by the curve's parameter.
enum Near {
    /// It crosses the side, at this point of it.
    On(f64, Point2),
    /// Its gap to the side is stationary: its own point, and the side's below it.
    Off(f64, Point2, Point2),
    /// The side's point below an end of the curve that is farther from it than the resolution.
    Below(Point2),
    /// An even cut that would glue the side to it.
    Glued(f64),
}

/// Whether `p` is within the `zone` of the line or circle `o` is a piece of, to rounding.
fn touches(o: &Segment, p: Point2, zone: f64) -> bool {
    let off = gap(o, p).abs();
    off <= zone + gamma(16) * (p.x.abs() + p.y.abs() + off)
}

/// What two points about `p` apart by `q - p`, and that distance, are rounded by.
fn rounding(p: Point2, q: Point2) -> f64 {
    gamma(16) * (p.x.abs() + p.y.abs() + dist(p, q))
}

/// The stationary points of the gap of `seg` to `o` within `reach`, and the crossings next to
/// them or to an end of `seg` within `reach`, none whose foot is past an end of `o` and no
/// stationary point within the `zone` of an end of `seg`, which stands for it; and which of
/// the `n` even cuts they replace.
fn near_side(seg: &Segment, o: &Segment, n: usize, (zone, reach): (f64, f64)) -> Vec<Near> {
    let foot = |p: Point2| {
        let q = o.closest_param(p).map(|u| at(o, u))?;
        ((dist(p, q) - gap(o, p).abs()).abs() <= rounding(p, q)).then_some(q)
    };
    let stationary = crate::touch_split::beside(seg, o, reach, &mut { MOST });
    let mut out = Vec::new();
    let mut knots = vec![0.0];
    knots.extend(&stationary);
    knots.push(1.0);
    for (&s, &t) in knots.iter().zip(knots.iter().skip(1)) {
        let (p, q) = (at(seg, s), at(seg, t));
        let (g, h) = (gap(o, p), gap(o, q));
        // Within the resolution of the side it touches there, and crosses it nowhere near.
        if g * h < 0.0
            && g.abs().min(h.abs()) <= reach
            && !touches(o, p, zone)
            && !touches(o, q, zone)
        {
            let x = root(|u| gap(o, at(seg, u)), s, t, g);
            if let Some(q) = foot(at(seg, x)) {
                out.push(Near::On(x, q));
                out.extend(
                    (1..n)
                        .map(|i| i as f64 / n as f64)
                        .filter(|&e| s < e && e < t && gap(o, at(seg, e)).abs() <= zone)
                        .map(Near::Glued),
                );
            }
        }
    }
    for e in [seg.start(), seg.end()] {
        if gap(o, e).abs() <= reach
            && let Some(q) = foot(e)
            && !touches(o, e, zone)
        {
            out.push(Near::Below(q));
        }
    }
    for t in stationary {
        let p = at(seg, t);
        let clear = |e: Point2| dist(p, e) > zone;
        if gap(o, p).abs() <= reach
            && clear(seg.start())
            && clear(seg.end())
            && let Some(q) = foot(p)
        {
            let e = (t * n as f64).round() / n as f64;
            if e > 0.0 && e < 1.0 && dist(at(seg, e), p) <= rounding(p, q) {
                out.push(Near::Glued(e));
            }
            // One contact is one point: the even cuts beside it that are within the resolution
            // too would bend the side to them.
            if touches(o, p, zone) {
                let first = (t * n as f64).floor();
                out.extend(
                    [first, first + 1.0]
                        .map(|i| i / n as f64)
                        .into_iter()
                        .filter(|&e| e > 0.0 && e < 1.0 && gap(o, at(seg, e)).abs() <= zone)
                        .map(Near::Glued),
                );
            }
            out.push(Near::Off(t, p, q));
        }
    }
    out
}

/// The signed gap of `p` to the line or circle that `o` is a piece of.
fn gap(o: &Segment, p: Point2) -> f64 {
    match *o {
        Segment::Line { start, end } => {
            let d = end - start;
            let v = p - start;
            (d.x * v.y - d.y * v.x) / dist(start, end)
        }
        Segment::Arc { centre, start, .. } => dist(centre, p) - dist(centre, start),
        Segment::Circle { centre, radius, .. } => dist(centre, p) - radius,
        _ => f64::INFINITY,
    }
}

/// Where `f` changes sign between `a` and `b`, `f(a)` being `fa`, halved down to the float.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, fa: f64) -> f64 {
    loop {
        let m = a + 0.5 * (b - a);
        if m <= a || m >= b {
            return m;
        }
        if (f(m) < 0.0) == (fa < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
}

/// Twice the most the `n` even chords of `seg` lie off it at their middles.
fn sag(seg: &Segment, n: usize) -> f64 {
    let even = even_cuts(seg, n);
    even.iter()
        .zip(even.iter().skip(1))
        .filter(|((_, p), (_, q))| p != q)
        .map(|(&(s, p), &(t, q))| gap(&Segment::line(p, q), at(seg, 0.5 * (s + t))).abs())
        .fold(0.0, f64::max)
        * 2.0
}

/// Whether both ends of `o` are farther than `reach` from `seg`; a whole circle has none.
fn clear_ends(seg: &Segment, o: &Segment, reach: f64) -> bool {
    matches!(o, Segment::Circle { .. })
        || [o.start(), o.end()].into_iter().all(|e| {
            seg.closest_param(e)
                .is_some_and(|t| dist(at(seg, t), e) > reach)
        })
}
