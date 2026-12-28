// Written for solidcorex. Apache-2.0.
//! Whether one loop of a face stays clear of another in the face's uv, all along both.
//!
//! One point of an opening says which piece of a face the opening is in only where the whole
//! opening keeps off every piece's boundary: a loop that touches the boundary, or runs over it, has
//! points on both sides, and which of them is read is where its record happens to start. So the two
//! loops' curves are enclosed in boxes, halved while two boxes meet, until no two do. On a closed
//! direction the two may be drawn whole turns apart, and every turn that brings them near is read.

use scx_brep::{EdgeUse, LoopRecord, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::{InsertError, spend};

/// Halvings of a curve's part, or of two parts together, before the two are taken to touch.
const DEEPEST: u32 = 96;
/// Pairs of boxes read for one opening against one loop before the two are not told apart.
// perf: two lines side by side take about their length over the gap between them
const MOST_PAIRS: u32 = 1 << 18;
/// The most parts one curve is cut in to have a finite box each: a chart's inverse has none over a
/// part whose box in space meets the surface's axis.
const MOST_PARTS: usize = 1024;

/// A box in uv.
type Cell = [Ivl; 2];

/// What a part of a loop runs along.
#[derive(Debug, Clone, Copy)]
enum Along<'a> {
    Curve(&'a Curve2),
    /// The step from where one use ends to where the next starts, over `[0, 1]`.
    Step(Point2, Point2),
}

/// A part of a loop: the curve over `[a, b]`, in its box.
#[derive(Debug, Clone, Copy)]
struct Part<'a> {
    along: Along<'a>,
    over: [f64; 2],
    cell: Cell,
}

/// Charges `n` units at once, the stop polled first.
pub(super) fn pay(budget: &mut Budget, stop: &Stop, n: u64) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(n)?)
}

/// The spans of a spline `[a, b]` reaches, one for any other curve: what one box of it reads.
fn spans(curve: &Curve2, a: f64, b: f64) -> u64 {
    match curve {
        Curve2::Nurbs(n) => {
            let knots = n.knots();
            let past = knots.partition_point(|&k| k <= a);
            1 + knots.partition_point(|&k| k < b).saturating_sub(past) as u64
        }
        Curve2::OnChart(c) => c.spans_over(a, b) as u64,
        _ => 1,
    }
}

impl<'a> Part<'a> {
    /// The part over `[a, b]`; its box may not be finite.
    fn new(
        along: Along<'a>,
        [a, b]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let cell = match along {
            Along::Curve(c) => {
                pay(budget, stop, spans(c, a, b))?;
                let p = c.enclose_over(a, b);
                [p.x, p.y]
            }
            Along::Step(p, q) => {
                spend(budget, stop)?;
                let t = Ivl::new(a, b);
                [(p.x, q.x), (p.y, q.y)]
                    .map(|(p, q)| Ivl::from(p) + (Ivl::from(q) - Ivl::from(p)) * t)
            }
        };
        Ok(Self {
            along,
            over: [a, b],
            cell,
        })
    }

    fn is_finite(&self) -> bool {
        self.cell.iter().all(|x| x.is_finite())
    }

    fn width(&self) -> f64 {
        self.cell.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max)
    }

    /// Its two halves; `None` where its parameters are next to each other.
    fn halves(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<[Self; 2]>, InsertError> {
        let [a, b] = self.over;
        let m = 0.5 * (a + b);
        if !(a < m && m < b) {
            return Ok(None);
        }
        Ok(Some([
            Self::new(self.along, [a, m], budget, stop)?,
            Self::new(self.along, [m, b], budget, stop)?,
        ]))
    }
}

/// A loop as parts with finite boxes: `edges` those along its edges, `seams` those along an edge it
/// runs on both sides of, which is no end of the region: past it the region goes on.
#[derive(Debug, Default)]
pub(super) struct Outline<'a> {
    edges: Vec<Part<'a>>,
    seams: Vec<Part<'a>>,
}

/// Where a use starts and ends, in the loop's order.
fn ends(u: &EdgeUse) -> Option<[Point2; 2]> {
    match &u.geom {
        UseGeom::Pcurve { .. } => super::uv_ends(u),
        UseGeom::Point(p) => Some([*p, *p]),
    }
}

impl<'a> Outline<'a> {
    /// The outline of `lp`; `None` where a use has no finite boxes.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: every box pays for the spans it
    /// reads before it is made.
    pub(super) fn of(
        lp: &'a LoopRecord,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let mut out = Self::default();
        let mut ids = Vec::with_capacity(lp.uses.len());
        for u in &lp.uses {
            spend(budget, stop)?;
            ids.push(u.edge);
        }
        ids.sort_unstable();
        for (u, next) in lp.uses.iter().zip(lp.uses.iter().cycle().skip(1)) {
            let first = ids.partition_point(|&e| e < u.edge);
            let twice = ids.get(first + 1) == Some(&u.edge);
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                let whole = [interval.min(), interval.max()];
                let held = if twice {
                    &mut out.seams
                } else {
                    &mut out.edges
                };
                let mut left = vec![(Part::new(Along::Curve(curve), whole, budget, stop)?, 0)];
                let mut made = 0;
                while let Some((part, deep)) = left.pop() {
                    if part.is_finite() {
                        held.push(part);
                        made += 1;
                        continue;
                    }
                    if deep == DEEPEST || made + left.len() >= MOST_PARTS {
                        return Ok(None);
                    }
                    let Some([one, two]) = part.halves(budget, stop)? else {
                        return Ok(None);
                    };
                    left.extend([(two, deep + 1), (one, deep + 1)]);
                }
            }
            let Some(([_, end], [start, _])) = ends(u).zip(ends(next)) else {
                return Ok(None);
            };
            if end != start {
                let step = Part::new(Along::Step(end, start), [0.0, 1.0], budget, stop)?;
                if !step.is_finite() {
                    return Ok(None);
                }
                out.edges.push(step);
            }
        }
        Ok(Some(out))
    }

    /// The box of the whole loop; `None` where it has no part.
    fn hull(&self) -> Option<Cell> {
        (self.edges.iter().chain(&self.seams))
            .map(|p| p.cell)
            .reduce(|a, b| [a[0].hull(b[0]), a[1].hull(b[1])])
    }

    /// Whether the loop, all of it, is proved clear of every end `of` has of its region, on each turn
    /// of `surface`. `false` where they touch, or it is not decided in [`MOST_PAIRS`].
    ///
    /// The answer does not depend on where either loop starts.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: a unit for each pair of boxes, and
    /// each new box for the spans it reads.
    pub(super) fn is_clear_of(
        &self,
        of: &Self,
        surface: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let periods = periods(surface);
        let Some(hull) = self.hull() else {
            return Ok(false);
        };
        let mut pairs = MOST_PAIRS;
        for theirs in &of.edges {
            spend(budget, stop)?;
            // perf: most edges of a face are nowhere near one opening
            let Some(near) = turns_near(&hull, &theirs.cell, periods) else {
                return Ok(false);
            };
            if near.iter().any(|(a, b)| a > b) {
                continue;
            }
            for ours in self.edges.iter().chain(&self.seams) {
                spend(budget, stop)?;
                let Some([(u0, u1), (v0, v1)]) = turns_near(&ours.cell, &theirs.cell, periods)
                else {
                    return Ok(false);
                };
                let turns = |lo: f64, hi: f64| {
                    core::iter::successors(Some(lo), |k| Some(k + 1.0))
                        .take_while(move |&k| k <= hi)
                };
                for u in turns(u0, u1) {
                    for v in turns(v0, v1) {
                        let by = [(u, periods[0]), (v, periods[1])]
                            .map(|(k, p)| Ivl::from(k) * Ivl::from(p.unwrap_or(0.0)));
                        if !apart((*ours, by), *theirs, &mut pairs, budget, stop)? {
                            return Ok(false);
                        }
                    }
                }
            }
        }
        Ok(true)
    }
}

/// The surface's periods.
fn periods(surface: &Surface) -> [Option<f64>; 2] {
    let d = surface.domain();
    [d.u.period(), d.v.period()]
}

/// The first and last whole turns `a` may be moved by to meet `b`, in each direction: none where the
/// first is past the last. `None` where a number is not finite.
fn turns_near(a: &Cell, b: &Cell, periods: [Option<f64>; 2]) -> Option<[(f64, f64); 2]> {
    let one = |k: usize| -> Option<(f64, f64)> {
        let (a, b) = (a.get(k)?, b.get(k)?);
        let Some(p) = periods.get(k).copied().flatten() else {
            let meet = a.lo <= b.hi && b.lo <= a.hi;
            return Some(if meet { (0.0, 0.0) } else { (1.0, 0.0) });
        };
        // a turn within rounding of meeting is read too
        let slack = 1e-9;
        let (lo, hi) = ((b.lo - a.hi) / p - slack, (b.hi - a.lo) / p + slack);
        (lo.is_finite() && hi.is_finite()).then(|| (lo.ceil(), hi.floor()))
    };
    Some([one(0)?, one(1)?])
}

/// Whether `a`, moved `by`, is proved clear of `b`.
fn apart<'a>(
    (a, by): (Part<'a>, Cell),
    b: Part<'a>,
    pairs: &mut u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut left = vec![(a, b, 0_u32)];
    while let Some((a, b, deep)) = left.pop() {
        spend(budget, stop)?;
        let clear = (a.cell.iter().zip(&by).zip(&b.cell)).any(|((a, by), b)| {
            let a = *a + *by;
            a.hi < b.lo || b.hi < a.lo
        });
        if clear {
            continue;
        }
        if deep == DEEPEST || *pairs == 0 {
            return Ok(false);
        }
        *pairs -= 1;
        // the wider first; where it cannot be halved, the other
        let ours = a.width() >= b.width();
        let first = if ours { &a } else { &b }.halves(budget, stop)?;
        let (ours, halves) = match first {
            Some(h) => (ours, h),
            None => match if ours { &b } else { &a }.halves(budget, stop)? {
                Some(h) => (!ours, h),
                None => return Ok(false),
            },
        };
        left.extend(halves.map(|h| {
            if ours {
                (h, b, deep + 1)
            } else {
                (a, h, deep + 1)
            }
        }));
    }
    Ok(true)
}
