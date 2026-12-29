// Written for solidcorex. Apache-2.0.
//! [`hole_stacks`]: the bores that line up through two or more touching bodies (research 74
//! §2.3, §33, BW6; the pin's `eval::hole_stacks::stacks`).
//!
//! Round holes whose axes sit within `axis_tolerance` of one line form one line of holes;
//! along it, runs of bores whose extents sit within `touching` of each other are stacks, one
//! layer per body's stretch (a counterbore and its through hole are one layer, of their
//! narrowest opening), and a stack needs two bodies. A slot joins the line of any round hole
//! that runs through it; slots that no round hole runs through stack on the axis through the
//! middle of the length they share.
//!
//! **The two lengths are the caller's** ([`Options`]): how far apart layers may be and how
//! far apart axes may be are the design's, not the kernel's. Everything else is the
//! coincidence of the bodies: two axes are parallel when they part by no more than
//! `axis_tolerance` over the bores' extent, so there is no `1 - 1e-5` on a dot product.
//!
//! **The work is the budget's.** The pin refused past 4,000,000 comparisons and 20,000
//! faces; here each comparison charges one unit of the caller's budget, and running out is
//! [`BodyqError::Exhausted`]. The holes of one direction are looked for in a grid of
//! cells little wider than `axis_tolerance`, so a design of many parallel holes, however shallow,
//! compares neighbours only.
//!
//! **Deterministic.** Bores are visited in `(body, bore)` order, cells in key order, groups
//! in root order; stacks are sorted by their start points.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use scx_base::union_find;
use scx_brep::Brep;

use super::bores::{Bore, Slot, bores, parallel};
use crate::error::{BodyqError, BodyqRefusal};

/// What shapes the stacks.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    touching: f64,
    axis_tolerance: f64,
    slots: bool,
    diameters: Vec<(f64, f64)>,
}

impl Options {
    /// The largest gap between the layers of one stack (`touching`, at least 0) and the
    /// largest offset between the axes of one line of holes (`axis_tolerance`, above 0).
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::BadOption`] for a length that is not finite, a `touching` below 0 or
    /// an `axis_tolerance` of 0 or less.
    pub fn new(touching: Length, axis_tolerance: Length) -> Result<Self, BodyqError> {
        let (t, a) = (touching.mm(), axis_tolerance.mm());
        if !(t.is_finite() && t >= 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "touching",
            }));
        }
        if !(a.is_finite() && a > 0.0) {
            return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "axis_tolerance",
            }));
        }
        Ok(Self {
            touching: t,
            axis_tolerance: a,
            slots: true,
            diameters: Vec::new(),
        })
    }

    /// Whether obround slots count (they do unless set off). [`hole_stacks`] only.
    #[must_use]
    pub fn with_slots(mut self, slots: bool) -> Self {
        self.slots = slots;
        self
    }

    /// Only bores whose diameter (a slot's width) lies in one of these ranges `(min, max)`
    /// count; none given takes every size. [`hole_stacks`] only.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::BadOption`] for a range that is not finite or has `min > max`.
    pub fn with_diameters(mut self, ranges: &[(Length, Length)]) -> Result<Self, BodyqError> {
        let mut out = Vec::with_capacity(ranges.len());
        for &(lo, hi) in ranges {
            let (lo, hi) = (lo.mm(), hi.mm());
            if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
                return Err(BodyqError::Refused(BodyqRefusal::BadOption {
                    name: "diameters",
                }));
            }
            out.push((lo, hi));
        }
        self.diameters = out;
        Ok(self)
    }

    fn keeps(&self, b: &Bore) -> bool {
        (self.slots || b.slot.is_none())
            && (self.diameters.is_empty()
                || self
                    .diameters
                    .iter()
                    .any(|&(lo, hi)| b.d >= lo && b.d <= hi))
    }
}

/// The hole stacks among `bodies`: every set of coaxial bores through two or more touching
/// bodies, and the bores in none. Each body's [`bores`] are read first; a slot with
/// `with_slots(false)` and a bore outside every diameter range count as not there. The
/// indices in the answer are into the bores each body kept, in [`bores`] order.
///
/// One unit of `budget` per face read and per comparison made.
///
/// # Errors
///
/// As [`bores`] and [`stack_bores`].
pub fn hole_stacks(
    bodies: &[&Brep],
    o: &Options,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stacks, BodyqError> {
    let mut all: Vec<Vec<Bore>> = Vec::with_capacity(bodies.len());
    for b in bodies {
        let mut kept = bores(b, budget, stop)?;
        kept.retain(|x| o.keeps(x));
        all.push(kept);
    }
    let slices: Vec<&[Bore]> = all.iter().map(Vec::as_slice).collect();
    stack_bores(&slices, o, budget, stop)
}

/// One layer of a stack: the bores of one body that run together.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layer {
    /// The body, by its index into the `bodies` given.
    pub body: usize,
    /// The layer's narrowest bore, by its index into that body's bores.
    pub bore: usize,
    /// The layer's narrowest diameter.
    pub d: f64,
    /// The extent from the stack's start.
    pub t: [f64; 2],
    /// The narrowest bore's slot shape.
    pub slot: Option<Slot>,
}

/// Bores that line up through two or more touching bodies.
#[derive(Debug, Clone, PartialEq)]
pub struct Stack {
    /// Unit, from the start into the stack.
    pub axis: UnitVec3,
    /// The point on the axis the first layer starts at.
    pub start: Point3,
    /// The clamped thickness.
    pub grip: f64,
    /// The point on the axis the last layer ends at.
    pub end: Point3,
    /// The stack's layers, from its start along `axis`.
    pub layers: Vec<Layer>,
}

/// A bore in no stack, oriented the stack's way round: the largest component of `axis`
/// negative, `at` its entry point and `depth` its wall's extent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lone {
    /// The body, by its index into the `bodies` given.
    pub body: usize,
    /// The bore, by its index into that body's bores.
    pub bore: usize,
    /// The bore's entry point.
    pub at: Point3,
    /// Unit axis, from the entry point into the bore.
    pub axis: UnitVec3,
    /// The bore's diameter.
    pub d: f64,
    /// The wall's extent.
    pub depth: f64,
    /// The slot's shape.
    pub slot: Option<Slot>,
}

/// The stacks among bodies' bores, and the bores in none.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stacks {
    /// The stacks, ordered by their start points.
    pub stacks: Vec<Stack>,
    /// The bores in no stack.
    pub lone: Vec<Lone>,
}

/// One line of holes: its axis and a point on it, and the bores that sit on it.
struct Line {
    point: Vec3,
    axis: Vec3,
    members: Vec<usize>,
}

/// A bore's reference: body and index.
type Ref = (usize, usize);

/// What a pass charges and polls.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    n: u64,
}

impl Meter<'_> {
    /// Pays for one unit before it is done, and polls at the first and at every 64th: a unit is
    /// at most the 27 buckets of one width.
    fn tick(&mut self) -> Result<(), BodyqError> {
        self.budget.charge(1)?;
        if self.n.is_multiple_of(64) {
            self.stop.check()?;
        }
        self.n += 1;
        Ok(())
    }
}

/// The stacks among `bodies`' bores (each body's, from [`bores`](super::bores)), and the bores
/// in none.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] when the comparisons outrun `budget`, [`BodyqError::Cancelled`]
/// when `stop` is set.
pub fn stack_bores(
    bodies: &[&[Bore]],
    o: &Options,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stacks, BodyqError> {
    stop.check()?;
    let refs: Vec<Ref> = bodies
        .iter()
        .enumerate()
        .flat_map(|(b, bs)| (0..bs.len()).map(move |i| (b, i)))
        .collect();
    let bore = |r: usize| -> Option<&Bore> {
        refs.get(r)
            .and_then(|&(b, i)| bodies.get(b).and_then(|bs| bs.get(i)))
    };
    let mut meter = Meter { budget, stop, n: 0 };
    let mut parent: Vec<usize> = (0..refs.len()).collect();
    let (mut rounds, mut slots) = (Vec::new(), Vec::new());
    let mut points = Vec::new();
    for i in 0..refs.len() {
        // reading 64 bores is no more work than looking in the buckets of one width
        if i.is_multiple_of(64) {
            meter.tick()?;
        }
        match bore(i) {
            Some(b) if b.slot.is_none() => {
                points.extend(Some(b.point.to_vec()).filter(|p| p.is_finite()));
                rounds.push(i);
            }
            _ => slots.push(i),
        }
    }
    // Round holes join through their lines' feet ([`Lines`]), one direction with another, and only
    // those that may be on one line are compared, exactly. A line too far out for a foot is
    // compared with every other.
    let centre = middle(&points);
    let mut near: Vec<(usize, &Bore)> = Vec::new();
    let mut footless: Vec<usize> = Vec::new();
    for &r in &rounds {
        meter.tick()?;
        let Some(b) = bore(r).filter(|b| finite(b)) else {
            continue;
        };
        if has_foot(b, centre) {
            near.push((r, b));
        } else {
            footless.push(r);
        }
    }
    let on_one_line = |i: usize, j: usize| {
        bore(i).zip(bore(j)).is_some_and(|(a, b)| {
            axes_parallel(a, b, o.axis_tolerance) && within(a, b, o.axis_tolerance)
        })
    };
    let mut lines = Lines::of(&near, centre, o.axis_tolerance, &mut meter)?;
    for (few, many) in std::mem::take(&mut lines.pairs) {
        for at in 0..lines.ways.get(few).map_or(0, |w| w.members.len()) {
            let Some((i, met)) = lines.met(few, at, many, &mut meter)? else {
                continue;
            };
            for j in met {
                // each pair of one direction once
                if few == many && j <= i {
                    continue;
                }
                meter.tick()?;
                if on_one_line(i, j) {
                    union_find::join(&mut parent, i, j);
                }
            }
        }
    }
    for &i in &footless {
        for &j in &rounds {
            meter.tick()?;
            if i != j && on_one_line(i, j) {
                union_find::join(&mut parent, i, j);
            }
        }
    }
    // Each line of round holes, and the slots its axis runs through.
    let mut threaded = vec![false; refs.len()];
    let mut lines: Vec<Line> = Vec::new();
    for members in groups(&mut parent, &rounds) {
        let Some(first) = members.first().and_then(|&i| bore(i)) else {
            continue;
        };
        let (p, axis) = (first.point.to_vec(), canonical(*first.axis));
        let mut members = members;
        for &s in &slots {
            meter.tick()?;
            if let Some(sl) = bore(s)
                && parallel(*sl.axis, axis, reach(sl), o.axis_tolerance)
                && offset(p, axis, sl) <= o.axis_tolerance
            {
                // The slot joins the line only where a round bore could actually run with
                // it: a bore far along the axis never reaches the slot's stretch.
                let st = extent(sl, p, axis);
                let near = members.iter().any(|&m| {
                    bore(m).is_some_and(|b| {
                        let (m0, m1) = extent(b, p, axis);
                        m0 <= st.1 + o.touching && st.0 <= m1 + o.touching
                    })
                });
                if near {
                    members.push(s);
                    if let Some(x) = threaded.get_mut(s) {
                        *x = true;
                    }
                }
            }
        }
        lines.push(Line {
            point: p,
            axis,
            members,
        });
    }
    // Slots that no round hole runs through, on one centre line: the axis through the middle
    // of the length they share.
    let free: Vec<usize> = slots
        .iter()
        .copied()
        .filter(|&s| !threaded.get(s).copied().unwrap_or(true))
        .collect();
    for (k, &i) in free.iter().enumerate() {
        for &j in free.iter().skip(k + 1) {
            meter.tick()?;
            if let (Some(a), Some(b)) = (bore(i), bore(j))
                && same_slot_line(a, b, o.axis_tolerance)
            {
                union_find::join(&mut parent, i, j);
            }
        }
    }
    for members in groups(&mut parent, &free) {
        let Some(first) = members.first().and_then(|&i| bore(i)) else {
            continue;
        };
        let Some(sa) = first.slot else { continue };
        // A chain of slots can run past the end of where it began (slots centred at 0, 5,
        // 10 and 15 mm): every pair meets its neighbour, but no one axis runs through all.
        // Cut the chain into runs that share a centre interval, earliest first, and run
        // each run's axis through the middle of what it shares.
        let mut spans: Vec<(f64, f64, usize)> = members
            .iter()
            .filter_map(|&i| bore(i).map(|h| (i, h)))
            .filter_map(|(i, h)| {
                let s = h.slot?;
                let c = (h.point - first.point).dot(*sa.along);
                let half = ((s.length - h.d) / 2.0).max(0.0);
                Some((c, half, i))
            })
            .collect();
        spans.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.2.cmp(&b.2)));
        let mut run: Vec<usize> = Vec::new();
        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;
        for (c, half, i) in spans {
            if lo.max(c - half) > hi.min(c + half) && !run.is_empty() {
                let mid = lo / 2.0 + hi / 2.0;
                lines.push(Line {
                    point: first.point.to_vec() + *sa.along * mid,
                    axis: canonical(*first.axis),
                    members: std::mem::take(&mut run),
                });
                lo = f64::NEG_INFINITY;
                hi = f64::INFINITY;
            }
            run.push(i);
            lo = lo.max(c - half);
            hi = hi.min(c + half);
        }
        if !run.is_empty() {
            let mid = lo / 2.0 + hi / 2.0;
            lines.push(Line {
                point: first.point.to_vec() + *sa.along * mid,
                axis: canonical(*first.axis),
                members: run,
            });
        }
    }
    // Along each line, runs of extents that sit within `touching`, one layer per body's
    // stretch: a clevis around its lug gives two layers of one body.
    let mut in_stack = vec![false; refs.len()];
    let mut out = Vec::new();
    for line in &lines {
        let mut pieces: Vec<(f64, f64, usize)> = Vec::new();
        for &m in &line.members {
            if let Some(h) = bore(m) {
                let (t0, t1) = extent(h, line.point, line.axis);
                pieces.push((t0, t1, m));
            }
        }
        pieces.sort_by(|a, b| {
            a.0.total_cmp(&b.0)
                .then(a.1.total_cmp(&b.1))
                .then(a.2.cmp(&b.2))
        });
        let mut runs: Vec<Vec<(f64, f64, usize)>> = Vec::new();
        let mut reach_end = f64::NEG_INFINITY;
        for piece in pieces {
            match runs.last_mut() {
                Some(run) if piece.0 <= reach_end + o.touching => {
                    run.push(piece);
                    reach_end = reach_end.max(piece.1);
                }
                _ => {
                    runs.push(vec![piece]);
                    reach_end = piece.1;
                }
            }
        }
        for run in runs {
            let mut layers: Vec<(Layer, Vec<usize>)> = Vec::new();
            for (t0, t1, m) in &run {
                let (Some(h), Some(&(body, bi))) = (bore(*m), refs.get(*m)) else {
                    continue;
                };
                let layer = Layer {
                    body,
                    bore: bi,
                    d: h.d,
                    t: [*t0, *t1],
                    slot: h.slot,
                };
                match layers.last_mut() {
                    Some((l, ids)) if l.body == body => {
                        l.t[0] = l.t[0].min(layer.t[0]);
                        l.t[1] = l.t[1].max(layer.t[1]);
                        if layer.d < l.d {
                            l.d = layer.d;
                            l.slot = layer.slot;
                            l.bore = layer.bore;
                        }
                        ids.push(*m);
                    }
                    _ => layers.push((layer, vec![*m])),
                }
            }
            let distinct: BTreeSet<usize> = layers.iter().map(|(l, _)| l.body).collect();
            if distinct.len() < 2 {
                continue;
            }
            let t_start = layers
                .iter()
                .map(|(l, _)| l.t[0])
                .fold(f64::INFINITY, f64::min);
            let t_end = layers
                .iter()
                .map(|(l, _)| l.t[1])
                .fold(f64::NEG_INFINITY, f64::max);
            for (_, ids) in &layers {
                for i in ids {
                    if let Some(x) = in_stack.get_mut(*i) {
                        *x = true;
                    }
                }
            }
            let layers = layers
                .into_iter()
                .map(|(mut l, _)| {
                    l.t[0] -= t_start;
                    l.t[1] -= t_start;
                    l
                })
                .collect();
            let Some(axis) = line.axis.normalized() else {
                continue;
            };
            out.push(Stack {
                axis,
                start: (line.point + line.axis * t_start).to_point(),
                grip: t_end - t_start,
                end: (line.point + line.axis * t_end).to_point(),
                layers,
            });
        }
    }
    out.sort_by(|a, b| {
        a.start
            .x
            .total_cmp(&b.start.x)
            .then(a.start.y.total_cmp(&b.start.y))
            .then(a.start.z.total_cmp(&b.start.z))
    });
    let lone = (0..refs.len())
        .filter(|i| !in_stack.get(*i).copied().unwrap_or(true))
        .filter_map(|i| {
            let (body, index) = refs.get(i).copied()?;
            let h = bodies.get(body)?.get(index)?;
            // The stack's way round: the largest component negative, so a lone hole reports
            // from its top, and its entry point and depth come with it.
            let axis = canonical(*h.axis);
            let axis = axis.normalized()?;
            let t = if axis.dot(*h.axis) >= 0.0 {
                h.t
            } else {
                [-h.t[1], -h.t[0]]
            };
            Some(Lone {
                body,
                bore: index,
                at: (h.point.to_vec() + *axis * t[0]).to_point(),
                axis,
                d: h.d,
                depth: t[1] - t[0],
                slot: h.slot,
            })
        })
        .collect();
    Ok(Stacks { stacks: out, lone })
}

/// The extent a bore's wall reaches along its axis.
fn reach(h: &Bore) -> f64 {
    h.t[1] - h.t[0]
}

fn axes_parallel(a: &Bore, b: &Bore, tol: f64) -> bool {
    parallel(*a.axis, *b.axis, reach(a).max(reach(b)), tol)
}

/// Where round bores' lines are looked for: at their feet, their nearest points to the middle of
/// all the bores, one direction at a time.
///
/// Two bores on one line need not be parallel to the last digit, and the feet of lines at a small
/// angle part by that angle times their distance from the middle. How far two may lean by what
/// [`parallel`] allows says little: over a thin plate that is a wide angle, though its holes are
/// all upright. So the bores are gathered in [`Way`]s, of one direction within `slack`. If a bore
/// is on one line with one of a way, its end `p` is within `axis_tolerance` of that one's line, and
/// `p`'s nearest point to the middle along the way's axis is off that one's foot by no more than
/// the tolerance and `slack` times `p`'s distance: only the feet that near are met. Between two
/// ways the bores of the smaller look for those of the larger.
struct Lines<'a> {
    ways: Vec<Way<'a>>,
    /// The ways that may share a line, the one with fewer bores first, and each with itself.
    pairs: Vec<(usize, usize)>,
    centre: Vec3,
    tol: f64,
    slack: f64,
}

/// Bores of about one direction, either way round.
struct Way<'a> {
    axis: Vec3,
    /// The greatest sine that [`parallel`] allows one of them against another bore.
    sine: f64,
    members: Vec<(usize, &'a Bore)>,
    /// The members' feet.
    feet: Near,
}

impl<'a> Lines<'a> {
    /// The finest grain of directions is the one that parts feet by about the tolerance. Where
    /// so many directions differ that comparing them outgrows the bores, a coarser one is taken.
    fn of(
        bores: &[(usize, &'a Bore)],
        centre: Vec3,
        tol: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Self, BodyqError> {
        let mut far: Vec<f64> = bores
            .iter()
            .map(|(_, b)| norm(b.point.to_vec() - centre))
            .collect();
        let half = far.len() / 2;
        let usual = if half < far.len() {
            *far.select_nth_unstable_by(half, f64::total_cmp).1
        } else {
            0.0
        };
        let mut grain = 0.0625;
        while grain * usual > tol && grain > 1e-12 {
            grain *= 0.5;
        }
        loop {
            // in a cell of this grain, about its middle
            let slack = 3.0_f64.sqrt() * grain;
            let ways = Self::ways(bores, centre, tol, grain, meter)?;
            let most = (grain < 0.25).then_some(2 * bores.len());
            if let Some(pairs) = Self::pairs(&ways, grain, slack, most, meter)? {
                return Ok(Self {
                    ways,
                    pairs,
                    centre,
                    tol,
                    slack,
                });
            }
            grain *= 2.0;
        }
    }

    fn ways(
        bores: &[(usize, &'a Bore)],
        centre: Vec3,
        tol: f64,
        grain: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<Way<'a>>, BodyqError> {
        let mut by: BTreeMap<[i64; 3], Vec<(usize, &'a Bore)>> = BTreeMap::new();
        for (n, &(i, b)) in bores.iter().enumerate() {
            if n.is_multiple_of(16) {
                meter.tick()?;
            }
            // An axis of the frame is in the middle of a cell, so noise in it parts nothing.
            let Vec3 { x, y, z } = canonical(*b.axis) * (1.0 / grain);
            let cell = [x, y, z].map(|x| x.round() as i64);
            by.entry(cell).or_default().push((i, b));
        }
        let way = |members: Vec<(usize, &'a Bore)>| {
            let axis = canonical(*members.first()?.1.axis);
            // past a right angle there is no more to part by
            let sine = |b: &Bore| {
                let long = reach(b);
                if long > tol { tol / long } else { 1.0 }
            };
            let foot = |b: &Bore| across(b.point.to_vec() - centre, *b.axis);
            Some(Way {
                axis,
                sine: members.iter().map(|(_, b)| sine(b)).fold(0.0, f64::max),
                feet: Near::new(members.iter().map(|&(i, b)| (i, foot(b))).collect(), tol),
                members,
            })
        };
        Ok(by.into_values().filter_map(way).collect())
    }

    /// The pairs of `ways` that may share a line, or `None` where there are more than `most` to
    /// compare.
    fn pairs(
        ways: &[Way<'_>],
        grain: f64,
        slack: f64,
        most: Option<usize>,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Vec<(usize, usize)>>, BodyqError> {
        let mut axes = Near::new(ways.iter().map(|w| w.axis).enumerate().collect(), grain);
        let (mut pairs, mut seen) = (Vec::new(), 0);
        for (i, a) in ways.iter().enumerate() {
            pairs.push((i, i));
            // Two unit vectors differ by no more than 1.42 times the sine between their lines.
            let apart = |sine: f64| 1.5 * sine + 2.0 * slack;
            let mut met = BTreeSet::new();
            for axis in [a.axis, -a.axis] {
                met.extend(axes.around(axis, apart(a.sine), meter)?);
            }
            for j in met.into_iter().filter(|&j| j > i) {
                meter.tick()?;
                seen += 1;
                if most.is_some_and(|most| seen > most) {
                    return Ok(None);
                }
                let Some(b) = ways.get(j) else { continue };
                let off = norm(a.axis - b.axis).min(norm(a.axis + b.axis));
                if off <= apart(a.sine.min(b.sine)) {
                    let fewer = a.members.len() <= b.members.len();
                    pairs.push(if fewer { (i, j) } else { (j, i) });
                }
            }
        }
        Ok(Some(pairs))
    }

    /// The bore at `at` of the way `of`, and those of the way `to` that may be on its line.
    fn met(
        &mut self,
        of: usize,
        at: usize,
        to: usize,
        meter: &mut Meter<'_>,
    ) -> Result<Option<(usize, Vec<usize>)>, BodyqError> {
        let Some(&(i, b)) = self.ways.get(of).and_then(|w| w.members.get(at)) else {
            return Ok(None);
        };
        let Some(way) = self.ways.get_mut(to) else {
            return Ok(None);
        };
        let end = end_of(b, self.centre);
        // the last term is for rounding
        let within = self.tol
            + self.slack * (norm(end) + self.tol)
            + norm(end * 1e-12)
            + norm(self.centre * 1e-12);
        let met = way.feet.around(across(end, way.axis), within, meter)?;
        Ok(Some((i, met)))
    }
}

/// Places by the buckets they fall in, of the widths asked for: `unit` times powers of two.
struct Near {
    places: Vec<(usize, Vec3)>,
    unit: f64,
    by_width: BTreeMap<u32, BTreeMap<[i64; 3], Vec<usize>>>,
}

impl Near {
    fn new(places: Vec<(usize, Vec3)>, unit: f64) -> Self {
        Self {
            places,
            unit,
            by_width: BTreeMap::new(),
        }
    }

    /// Those in the buckets around `at` that hold every place within `reach` of it. A width is
    /// paid for when it is first asked for, a unit for every 16 places.
    fn around(
        &mut self,
        at: Vec3,
        reach: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<usize>, BodyqError> {
        let (mut width, mut level) = (self.unit, 0);
        while width < reach {
            width *= 2.0;
            level += 1;
        }
        let cell = |v: Vec3| [v.x, v.y, v.z].map(|x| bucket(x, width));
        let buckets = match self.by_width.entry(level) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => {
                let mut buckets: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
                for (n, &(i, v)) in self.places.iter().enumerate() {
                    if n.is_multiple_of(16) {
                        meter.tick()?;
                    }
                    buckets.entry(cell(v)).or_default().push(i);
                }
                e.insert(buckets)
            }
        };
        meter.tick()?;
        let met = around(cell(at)).filter_map(|c| buckets.get(&c));
        Ok(met.flatten().copied().collect())
    }
}

/// What of `v` is square to the unit `axis`.
fn across(v: Vec3, axis: Vec3) -> Vec3 {
    v - axis * v.dot(axis)
}

/// The end of a bore its extent starts at, from `centre`.
fn end_of(b: &Bore, centre: Vec3) -> Vec3 {
    b.point.to_vec() - centre + *b.axis * b.t[0]
}

/// Whether a bore's line is near enough to `centre` to work out its foot, and its end's along
/// any axis, in numbers.
fn has_foot(b: &Bore, centre: Vec3) -> bool {
    let near = |v: Vec3| norm(v) <= 0.25 * f64::MAX;
    near(b.point.to_vec() - centre) && near(end_of(b, centre))
}

/// The length of `v`, also where its square is past the largest number.
fn norm(v: Vec3) -> f64 {
    fmath::hypot(fmath::hypot(v.x, v.y), v.z)
}

/// The middle of the bores' `points`, the median of each coordinate; the origin where there
/// is none. A few bores far from the rest leave it among the rest, whose drifts then stay small
/// (the middle of their box would be drawn half way to the farthest).
fn middle(points: &[Vec3]) -> Vec3 {
    let median = |along: fn(&Vec3) -> f64| {
        let mut at: Vec<f64> = points.iter().map(along).collect();
        let half = at.len() / 2;
        (half < at.len()).then(|| *at.select_nth_unstable_by(half, f64::total_cmp).1)
    };
    match (median(|p| p.x), median(|p| p.y), median(|p| p.z)) {
        (Some(x), Some(y), Some(z)) => Vec3::new(x, y, z),
        _ => Vec3::new(0.0, 0.0, 0.0),
    }
}

/// Whether a bore's place and extent are numbers: one that has none is on no line.
fn finite(b: &Bore) -> bool {
    b.point.to_vec().is_finite() && b.t.iter().all(|t| t.is_finite())
}

/// A bucket and its neighbours. One far enough out to saturate has no representable neighbour
/// past the edge, and none is named.
fn around([x, y, z]: [i64; 3]) -> impl Iterator<Item = [i64; 3]> {
    let near = |c: i64| (-1..=1).filter_map(move |d| c.checked_add(d));
    near(x).flat_map(move |x| near(y).flat_map(move |y| near(z).map(move |z| [x, y, z])))
}

/// The bucket a coordinate falls in. The cast saturates, so a coordinate beyond any bucket
/// only collides with the other coordinates out there, which the exact tests then reject.
fn bucket(x: f64, cell: f64) -> i64 {
    (x / cell).floor() as i64
}

/// The groups of a union-find, each with its members in id order, the groups in root order.
fn groups(parent: &mut [usize], ids: &[usize]) -> Vec<Vec<usize>> {
    let mut by_root: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &i in ids {
        let root = union_find::root(parent, i);
        by_root.entry(root).or_default().push(i);
    }
    by_root.into_values().collect()
}

/// The distance, across `axis`, from the axis line through `p` to a bore's centre line (a
/// point for a round hole, a segment for a slot).
fn offset(p: Vec3, axis: Vec3, h: &Bore) -> f64 {
    let flat = |v: Vec3| v - axis * v.dot(axis);
    let w = flat(h.point.to_vec() - p);
    match h.slot {
        None => w.length(),
        Some(s) => {
            let half = ((s.length - h.d) / 2.0).max(0.0);
            let along = w.dot(*s.along).clamp(-half, half);
            (w - *s.along * along).length()
        }
    }
}

/// A bore's extent along `axis`, measured from `p`: its own extent, turned round when its
/// axis points the other way.
fn extent(h: &Bore, p: Vec3, axis: Vec3) -> (f64, f64) {
    let base = (h.point.to_vec() - p).dot(axis);
    let d = h.axis.dot(axis);
    // A bore's ends land on the line at its own axial step times how much of its axis points
    // along the line's, either way round.
    let (t0, t1) = (h.t[0] * d.abs(), h.t[1] * d.abs());
    if d >= 0.0 {
        (base + t0, base + t1)
    } else {
        (base - t1, base - t0)
    }
}

/// Whether each of two round bores' ends is within `tol` of the other's line. Skewed lines drift
/// apart along the axis, so one measurement at a frame origin can read tight while the bores sit
/// apart. Both bores' own ends are measured, so the answer is the same whichever comes first.
fn within(a: &Bore, b: &Bore, tol: f64) -> bool {
    let near = |of: &Bore, line: &Bore| {
        of.t.iter().all(|&t| {
            let w = (of.point - line.point) + *of.axis * t;
            norm(w - *line.axis * w.dot(*line.axis)) <= tol
        })
    };
    near(a, b) && near(b, a)
}

/// Two slots on one axis line: parallel, the same way across, one centre line, overlapping.
fn same_slot_line(a: &Bore, b: &Bore, tol: f64) -> bool {
    let (Some(sa), Some(sb)) = (a.slot, b.slot) else {
        return false;
    };
    let across = sa.length.max(sb.length);
    if !axes_parallel(a, b, tol) || !parallel(*sa.along, *sb.along, across, tol) {
        return false;
    }
    let w = b.point.to_vec() - a.point.to_vec();
    let flat = w - *a.axis * w.dot(*a.axis);
    let along = flat.dot(*sa.along);
    let off = (flat - *sa.along * along).length();
    let (ha, hb) = (
        ((sa.length - a.d) / 2.0).max(0.0),
        ((sb.length - b.d) / 2.0).max(0.0),
    );
    off <= tol && along.abs() <= ha + hb + tol
}

/// The stack's way along an axis: the largest component negative (-z for a vertical axis), so
/// a stack of plates lying on the XY plane starts at its top.
fn canonical(a: Vec3) -> Vec3 {
    let big = if a.x.abs() >= a.y.abs() && a.x.abs() >= a.z.abs() {
        a.x
    } else if a.y.abs() >= a.z.abs() {
        a.y
    } else {
        a.z
    };
    if big > 0.0 { -a } else { a }
}
