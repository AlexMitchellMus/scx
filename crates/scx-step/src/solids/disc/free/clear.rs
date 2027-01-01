// Written for solidcorex. Apache-2.0.
//! Whether no two sections of a disc meet on its way along a free path.
//!
//! **Near one another.** Where the radius of curvature is larger than the disc's all along
//! ([`regular`]), two sections with less than half a turn between them do not meet: the plane
//! square to the way halfway through that turn is between them. Each point of the disc, carried
//! along without a twist, goes forward along the tangent, which leans from the normal of that
//! plane by less than a right angle on both sides of it.
//!
//! **Where it comes back** ([`keeps_clear`]) each other pair of sections is shown to have a plane
//! between them. In a direction `e` a disc of radius `r` that faces along `T` reaches `r |T × e|`
//! from its centre. The pairs are taken many at a time, by the boxes of long parts of the path and
//! then by smaller and smaller pieces of it.

use std::f64::consts::PI;

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use crate::curves::directrix::way::{Piece, Way, over};
use crate::import::DirectrixFault;

/// The most pieces that a path is looked at in for its bend, and the most pairs of them for where it
/// comes back.
const MOST: usize = 1 << 17;

/// A piece of the path.
pub(super) struct Cell<'a> {
    /// Which of its runs it is of, and which piece of that.
    pub(super) run: usize,
    of: &'a Piece,
    pub(super) span: [f64; 2],
    /// The most that the path turns on it, in radians.
    pub(super) turn: f64,
}

/// The pieces of `way`, one after another, on each of which its radius of curvature is proved to be
/// more than `radius` by the document's `zone`, and it turns by no more than a sixteenth of a turn.
/// `spend` is asked before each is looked at. Else why there are none, and on which run: the least radius
/// of that, to a part of the zone, where one is found that is no larger.
///
/// With q = |C'|² and h = |C' × C''|² that radius squared is q³ / h. What is tested is a difference, as
/// h is nothing where the path is straight.
///
/// # Errors
///
/// Those of `spend`.
pub(super) fn regular<'a, E>(
    way: &'a Way,
    radius: f64,
    zone: f64,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<Vec<Cell<'a>>, (usize, DirectrixFault)>, E> {
    let mut out = Vec::new();
    for (at, run) in way.runs.iter().enumerate() {
        for of in &run.pieces {
            if let Err(why) = piece_regular((at, of), [radius, zone], &mut out, spend)? {
                return Ok(Err((at, why)));
            }
        }
    }
    Ok(Ok(out))
}

/// [`regular`] of one piece, whose cells are added to `out`.
fn piece_regular<'a, E>(
    (run, of): (usize, &'a Piece),
    [radius, zone]: [f64; 2],
    out: &mut Vec<Cell<'a>>,
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<(), DirectrixFault>, E> {
    if let Some(bend) = of.tightest().filter(|bend| radius >= bend - zone) {
        return Ok(Err(DirectrixFault::Tight(bend)));
    }
    let limit = (radius + zone).next_up();
    let least = (of.span[1] - of.span[0]) / f64::from(1_u32 << 31);
    let mut best = f64::INFINITY;
    let mut todo = vec![of.span];
    let mut proved = true;
    for _ in 0..MOST {
        let Some(span @ [lo, hi]) = todo.pop() else {
            break;
        };
        spend(1)?;
        let [_, v, a] = of.jet(over(span));
        let cross = v.cross(a);
        let (q, h) = (v.dot(v), cross.dot(cross));
        let speed = q.range();
        if speed.lo > 0.0 && speed.is_finite() && h.range().is_finite() {
            for t in [-1.0, 0.0, 1.0] {
                let (s, k) = (q.at(t), h.at(t));
                if k.lo > 0.0 {
                    best = best.min((s.square() * s / k).sqrt().hi);
                }
            }
            let target = if best <= limit {
                (best - zone * 0.25).max(0.0)
            } else {
                limit
            };
            let clear = q * q * q - h.scale(Ivl::from(target).square());
            let turn = ((Ivl::from(hi) - Ivl::from(lo)) * h.range().sqrt() / speed).hi;
            if clear.range().lo > 0.0 && turn <= PI / 8.0 {
                out.push(Cell {
                    run,
                    of,
                    span,
                    turn,
                });
                continue;
            }
        }
        let mid = f64::midpoint(lo, hi);
        if hi - lo <= least || mid <= lo || mid >= hi {
            // A path that stops there and goes back is no less smooth to its numbers than any other.
            if let Some(turn) = goes_back(of, span).filter(|_| best > limit) {
                return Ok(Err(DirectrixFault::Corner(turn)));
            }
            proved = false;
            break;
        }
        todo.extend([[mid, hi], [lo, mid]]);
    }
    Ok(if best <= limit {
        Err(DirectrixFault::Tight(best))
    } else if proved && todo.is_empty() {
        Ok(())
    } else {
        Err(DirectrixFault::Wall)
    })
}

/// The box around the path on some cells, and which those are.
#[derive(Clone, Copy)]
struct Part {
    from: usize,
    to: usize,
    at: Vec3<Ivl>,
}

/// The angle between the ways just before and just after the short part `[lo, hi]` of a piece, where it
/// is more than a right one. They are looked at so far off that rounding does not turn them.
fn goes_back(of: &Piece, [lo, hi]: [f64; 2]) -> Option<f64> {
    let [first, last] = of.span;
    let by = (last - first) / f64::from(1_u32 << 16);
    let [a, b] = [lo - by, hi + by].map(|t| of.jet(t.clamp(first, last))[1]);
    (a.dot(b) < 0.0).then(|| fmath::atan2(a.cross(b).length(), a.dot(b)))
}

/// Whether each two sections of a disc of `radius` with half a turn or more between them are apart by
/// more than `zone`, on the `cells` of a path; on a `closed` one they have as much between them either
/// way round. Else two fractions of the path where that is not proved. `spend` is asked before so many
/// pairs are looked at.
///
/// # Errors
///
/// Those of `spend`.
pub(super) fn keeps_clear<E>(
    cells: &[Cell<'_>],
    closed: bool,
    [radius, zone]: [f64; 2],
    spend: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<Result<(), [f64; 2]>, E> {
    // How much it has turned at most where each cell starts, and at the end.
    let mut turned = vec![Ivl::from(0.0)];
    for cell in cells {
        let last = turned.last().map_or_else(Ivl::whole, |t| *t);
        turned.push(last + Ivl::from(cell.turn));
    }
    let turned_at = |k: usize| turned.get(k).copied().unwrap_or(Ivl::whole());
    // From the start of one cell to the end of another, and from the start of that one round to the end
    // of the one.
    let all = turned_at(cells.len());
    let between = |[from, start]: [usize; 2], [end, to]: [usize; 2]| {
        let round = if closed {
            all - turned_at(start) + turned_at(end)
        } else {
            Ivl::from(f64::INFINITY)
        };
        [(turned_at(to) - turned_at(from)).hi, round.hi]
    };
    let little = |turn: [f64; 2]| turn.into_iter().any(|turn| turn < PI);
    if little([all.hi, f64::INFINITY]) {
        return Ok(Ok(()));
    }
    spend(cells.len())?;
    let bound = Bound {
        radius: Ivl::from(radius),
        zone: Ivl::from(zone),
    };
    // Each level has the boxes of twice as many cells.
    let mut levels: Vec<Vec<Part>> = vec![
        cells
            .iter()
            .enumerate()
            .map(|(k, cell)| Part {
                from: k,
                to: k + 1,
                at: cell.of.jet(Ivl::new(cell.span[0], cell.span[1]))[0],
            })
            .collect(),
    ];
    while let Some(below) = levels.last().filter(|l| l.len() > 1) {
        let both = |pair: &[Part]| match pair {
            &[a, b] => Some(Part {
                from: a.from,
                to: b.to,
                at: hull(a.at, b.at),
            }),
            pair => pair.first().copied(),
        };
        let level = below.chunks(2).filter_map(both).collect();
        levels.push(level);
    }
    let part = |[level, at]: [usize; 2]| levels.get(level).and_then(|l| l.get(at)).copied();
    let halves = |[level, at]: [usize; 2]| -> Vec<[usize; 2]> {
        let below = level.checked_sub(1);
        let of = below.map(|below| [[below, 2 * at], [below, 2 * at + 1]]);
        of.into_iter()
            .flatten()
            .filter(|h| part(*h).is_some())
            .collect()
    };
    let top = [levels.len() - 1, 0];
    let mut todo = vec![[top, top]];
    let mut looked = 0;
    while let Some([a, b]) = todo.pop() {
        looked += 1;
        spend(1)?;
        let (Some(one), Some(other)) = (part(a), part(b)) else {
            continue;
        };
        let turns = between([one.from, other.from], [one.to, other.to]);
        if little(turns) || bound.boxes(one.at, other.at) {
            continue;
        }
        let failed = [one.from, other.from];
        if looked > MOST {
            return Ok(Err(failed.map(|k| fraction(k, cells.len()))));
        }
        let (of_a, of_b) = (halves(a), halves(b));
        if a == b {
            // Its halves, each with itself and one with the other.
            if let &[l, r] = &of_a[..] {
                todo.extend([[l, l], [l, r], [r, r]]);
            } else {
                todo.extend(of_a.iter().map(|&h| [h, h]));
            }
        } else if of_a.is_empty() && of_b.is_empty() {
            let pair = [one.from, other.from].map(|k| cells.get(k));
            let [Some(p), Some(q)] = pair else {
                continue;
            };
            if !bound.apart([p, q], turns, &mut looked, spend)? {
                return Ok(Err(failed.map(|k| fraction(k, cells.len()))));
            }
        } else if of_b.is_empty() || (!of_a.is_empty() && a[0] >= b[0]) {
            todo.extend(of_a.into_iter().map(|h| [h, b]));
        } else {
            todo.extend(of_b.into_iter().map(|h| [a, h]));
        }
    }
    Ok(Ok(()))
}

/// The start of the cell `k` of so many, as a part of the way.
fn fraction(k: usize, of: usize) -> f64 {
    let [k, of] = [k, of].map(|n| u32::try_from(n).map_or(f64::INFINITY, f64::from));
    k / of
}

fn hull(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// What two sections have to be apart by.
struct Bound {
    radius: Ivl,
    zone: Ivl,
}

impl Bound {
    /// Whether balls as wide as the disc about all of one box are apart from those about another.
    fn boxes(&self, a: Vec3<Ivl>, b: Vec3<Ivl>) -> bool {
        let gap = (b - a).map(|d| Ivl::from(d.mig()));
        gap.norm().lo > (self.radius * Ivl::from(2.0) + self.zone).hi
    }

    /// Whether the sections on two pieces are apart, wherever there is half a turn or more between
    /// them: `on` is the most from the start of the first to the end of the second, and `round` from the
    /// start of the second to the end of the first.
    fn apart<E>(
        &self,
        [p, q]: [&Cell<'_>; 2],
        [on, round]: [f64; 2],
        looked: &mut usize,
        spend: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<bool, E> {
        let rate = |c: &Cell<'_>| Ivl::from(c.turn) / (Ivl::from(c.span[1]) - Ivl::from(c.span[0]));
        let (rate_p, rate_q) = (rate(p), rate(q));
        let mut todo = vec![[p.span, q.span]];
        while let Some([a, b]) = todo.pop() {
            // What is before the one and after the other is not between them, nor what is after the one
            // and before the other the other way round.
            let part = |rate: Ivl, from: f64, to: f64| rate * (Ivl::from(to) - Ivl::from(from));
            let less = part(rate_p, p.span[0], a[0]) + part(rate_q, b[1], q.span[1]);
            let more = part(rate_p, a[1], p.span[1]) + part(rate_q, q.span[0], b[0]);
            if (Ivl::from(on) - less).hi < PI || (Ivl::from(round) - more).hi < PI {
                continue;
            }
            *looked += 1;
            spend(1)?;
            let [Some(one), Some(other)] =
                [(p.of, a, rate_p), (q.of, b, rate_q)].map(|(of, s, r)| Reach::of(of, s, r))
            else {
                return Ok(false);
            };
            if self.plane_between(&one, &other) {
                continue;
            }
            // The longer one in halves.
            let first = one.moves.norm().hi >= other.moves.norm().hi;
            let [lo, hi] = if first { a } else { b };
            let mid = f64::midpoint(lo, hi);
            if *looked > MOST || mid <= lo || mid >= hi {
                return Ok(false);
            }
            let halves = [[mid, hi], [lo, mid]];
            todo.extend(halves.map(|h| if first { [h, b] } else { [a, h] }));
        }
        Ok(true)
    }

    /// Whether a plane is between all sections on the one piece and all on the other: square to the
    /// way between their middles, or to the way that one of them faces, or both on the whole.
    fn plane_between(&self, a: &Reach, b: &Reach) -> bool {
        let apart = b.middle - a.middle;
        let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
        let (faces_a, faces_b) = (mid(a.faces), mid(b.faces));
        let ways = [
            mid(apart),
            faces_a + faces_b,
            faces_a - faces_b,
            faces_a,
            faces_b,
        ];
        ways.into_iter().any(|way| {
            let way = way.map(Ivl::from);
            let along = apart.dot(way);
            let sign = Ivl::from(if along.mid() < 0.0 { -1.0 } else { 1.0 });
            let swing = |r: &Reach| {
                let by = r.moves.dot(way).mag();
                Ivl::new(-by, by)
            };
            let gap = (along + swing(a) + swing(b) + b.rest.dot(way) - a.rest.dot(way)) * sign;
            let need = (a.wide(way) + b.wide(way)) * self.radius + self.zone * way.norm();
            gap.lo > need.hi
        })
    }
}

/// The path on a short piece: `middle + s moves + rest` for some `s` from -1 to 1, and the way it
/// faces there.
struct Reach {
    middle: Vec3<Ivl>,
    moves: Vec3<Ivl>,
    rest: Vec3<Ivl>,
    faces: Vec3<Ivl>,
}

impl Reach {
    /// On `span`, where it turns by no more than `rate` for one of the parameter.
    fn of(piece: &Piece, [lo, hi]: [f64; 2], rate: Ivl) -> Option<Self> {
        let mid = f64::midpoint(lo, hi);
        let half = (hi - mid).max(mid - lo).next_up();
        let [middle, v, _] = piece.jet(Ivl::from(mid));
        let [_, _, a] = piece.jet(Ivl::new(lo, hi));
        let speed = v.norm();
        if speed.lo <= 0.0 {
            return None;
        }
        let half = Ivl::from(half);
        let lean = (rate * half).hi;
        let square = Ivl::new(0.0, (half.square() * Ivl::from(0.5)).hi);
        Some(Self {
            middle,
            moves: v * half,
            rest: a * square,
            faces: v.map(|x| x / speed + Ivl::new(-lean, lean)),
        })
    }

    /// How far a disc of radius one reaches along `way` from its centre, for each it faces along,
    /// times the length of `way`. The first is the closer one where that is nearly square to it, the
    /// other where it is nearly along it.
    fn wide(&self, way: Vec3<Ivl>) -> Ivl {
        let along = self.faces.dot(way).mig();
        let left = way.norm_squared() - Ivl::from(along).square();
        let least = Ivl::from(left.hi.max(0.0)).sqrt().hi;
        Ivl::from(least.min(self.faces.cross(way).norm().hi))
    }
}
