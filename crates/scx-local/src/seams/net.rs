// Written for solidcorex. Apache-2.0.
//! What of an edge counts as behind a replaced net: [`super::was_behind`]'s question where the
//! surface has no closed form that parts all of space, answered stretch by stretch.
//!
//! A net ends at its rim, so a curve can pass round it from behind to in front without meeting
//! it, and no number of its points says on which side the rest lies. What is asked is
//! [`super::behind`]'s own reading, the side of the net's normal at the point's foot, shown for
//! every point of the edge. A stretch is behind where every part of the net that can hold the foot
//! of one of its points has the whole stretch on its back; one that is not shown to be is halved.
//! A part holds no foot where some known point of the net is nearer to every point of the stretch.
//!
//! So a drum's rims are behind the wall of a hole in it, whose far side is no foot of theirs; what
//! stands over the hole's open end, within its bore, is in front of it, as it is of the whole
//! cylinder. That a point lies outside the hull of the wall says neither.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_curve::{Curve, CurveError, arcs::Arcs, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Generator, Procedural, Surface};

use super::unless_spent;
use crate::error::LocalError;

/// The stretch of an edge, of its interval, that is not halved any more: under a degree and a
/// half of a whole turn, so that what is left undecided where the edge meets the net takes no
/// room from a seam.
const FINEST: f64 = 1.0 / 256.0;

/// Pieces of a net ([`Reader::pieces`]) one edge is read against before the rest of the edge is
/// left undecided. What does not fit in what is left of them is not read.
const MOST_READ: u64 = 16_384;

/// Parts of the net one stretch is read against before the stretch is halved.
const PARTS_AT_ONCE: u32 = 256;

/// The knot spans a curve or a net is enclosed over at once; what holds more is halved unread.
const SPANS_AT_ONCE: usize = 64;

/// Whether a surface is read as a net here: it has no closed form for `super::Excess`.
pub(super) const fn is_net(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// What an edge is asked against a net.
pub(super) struct Ask<'a> {
    pub net: &'a Surface,
    /// The sign of the normal whose side is in front.
    pub out: f64,
    pub zone: f64,
    /// Whether a stretch is behind only with a point of it shown to be behind by more than the
    /// zone, as [`super::stays_behind`] has it; else where none of it is in front by more.
    pub deep: bool,
    /// The pieces of the net that are read at most.
    pub most: u64,
}

/// The stretches of `curve` over `pieces` that are not shown to have been behind the wall `old`
/// already (the side `-out` of its normal): each that is has no point in front by more than `zone`
/// and one behind by more. So an edge along the wall, or a hair to either side of it, stays, as it
/// does with a plane.
///
/// # Errors
///
/// As [`super::turn`].
pub(super) fn not_behind(
    old: &Surface,
    out: f64,
    curve: &Curve,
    pieces: Vec<Extent1d>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, LocalError> {
    let ask = Ask {
        net: old,
        out,
        zone,
        deep: true,
        most: MOST_READ,
    };
    not_shown(&ask, curve, pieces, budget, stop)
}

/// The stretches of `curve` over `pieces` that the wall `new` may leave behind: all but those shown
/// to be in front of it (the side `out` of its normal), on it or behind by no more than `zone`.
///
/// # Errors
///
/// As [`super::turn`].
pub(super) fn not_in_front(
    new: &Surface,
    out: f64,
    curve: &Curve,
    pieces: Vec<Extent1d>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, LocalError> {
    let ask = Ask {
        net: new,
        out: -out,
        zone,
        deep: false,
        most: MOST_READ,
    };
    not_shown(&ask, curve, pieces, budget, stop)
}

/// The stretches of `curve` over `pieces` that are not shown to stand behind the net as `ask` has
/// it, in their order; none where all of it is (module docs). An edge that ends on the net, or
/// passes it beyond its rim, may keep a stretch of [`FINEST`] of its piece there: the net is never
/// read as the plane or the round it may lie on. All of `pieces` where the net has no ends, its
/// normal no enclosure or its enclosures no count ([`Reader`]).
///
/// The widest stretches are read first, of all the pieces: where [`Ask::most`] ends the reading,
/// what stays is the finest of what is hard to tell (a stretch off a pole of the net, where its
/// normal goes to nought) and not all that comes after it along the edge.
///
/// perf: for each stretch of the edge a foot and some tens of enclosures of the net.
///
/// # Errors
///
/// As [`super::turn`].
pub(super) fn not_shown(
    ask: &Ask<'_>,
    curve: &Curve,
    pieces: Vec<Extent1d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, LocalError> {
    let Some(reader) = Reader::new(ask.net) else {
        return Ok(pieces);
    };
    let domain = ask.net.domain();
    let ends = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    };
    let Some((u, v)) = ends(domain.u).zip(ends(domain.v)) else {
        return Ok(pieces);
    };
    let mut read = Read {
        ask,
        whole: Extent2d::from_intervals(u, v),
        units: reader.units(),
        reader,
        left: ask.most,
    };
    let units = enclosure_units(curve);
    let mut undecided = Vec::new();
    // Each with the stretch of its piece that is halved no more. The halves go behind all that
    // wait, so each piece is read whole, then in halves, then in quarters.
    let mut stretches: VecDeque<(Extent1d, f64)> = pieces
        .into_iter()
        .map(|piece| (piece, FINEST * (piece.max() - piece.min())))
        .collect();
    while let Some((part, finest)) = stretches.pop_front() {
        if read.left == 0 {
            undecided.push(part);
            continue;
        }
        let (from, to) = (part.min(), part.max());
        let mid = 0.5 * (from + to);
        let spans = match curve {
            Curve::Nurbs(n) => spans_within(n.knots(), part),
            _ => Some(1),
        };
        charge(
            budget,
            stop,
            units.saturating_mul(spans.unwrap_or(1) as u64),
        )?;
        let side = if spans.is_none() {
            // Too many to enclose at once.
            read.left -= 1;
            Side::Either
        } else {
            let p = curve.enclose_jet_over(from, to).point;
            let centre = Point3::new(p.x.mid(), p.y.mid(), p.z.mid());
            let foot = unless_spent(ask.net.invert(centre, None, None, budget, stop))?;
            // The net's point at the foot, enclosed: a point of the net whatever the search
            // rounded.
            let near = match foot.map(|at| at.foot().at) {
                Some(at) => read.known(at, budget, stop)?,
                None => None,
            };
            match near {
                Some(near) => match read.side(p, near, budget, stop)? {
                    Side::Within if ask.deep => {
                        charge(budget, stop, units)?;
                        let middle = curve.point_over(Ivl::from(mid));
                        match read.side(middle, near, budget, stop)? {
                            Side::Deep => Side::Deep,
                            _ => Side::Within,
                        }
                    }
                    side => side,
                },
                None => Side::Unread,
            }
        };
        let halves = Extent1d::new(from, mid).zip(Extent1d::new(mid, to));
        match (side, halves) {
            (Side::Deep, _) => {}
            (Side::Within | Side::Level, _) if !ask.deep => {}
            (Side::Either | Side::Within, Some((a, b))) if to - from > finest => {
                stretches.extend([(a, finest), (b, finest)]);
            }
            _ => undecided.push(part),
        }
    }
    undecided.sort_by(|a, b| a.min().total_cmp(&b.min()));
    let mut kept: Vec<Extent1d> = Vec::new();
    for part in undecided {
        // Beside the last one: one stretch.
        let joined = kept
            .last()
            .filter(|last| last.max() == part.min())
            .and_then(|last| Extent1d::new(last.min(), part.max()));
        match (joined, kept.last_mut()) {
            (Some(joined), Some(last)) => *last = joined,
            _ => kept.push(part),
        }
    }
    Ok(kept)
}

/// Where a stretch of an edge is shown to stand to every part of a net that may hold one of its
/// feet.
#[derive(Clone, Copy, PartialEq)]
enum Side {
    /// All behind by more than the zone.
    Deep,
    /// All within the zone, before or behind.
    Level,
    /// None in front by more than the zone, and how far behind not shown for all of it.
    Within,
    /// All in front, or on it.
    Front,
    /// Not shown to be all on one side.
    Either,
    /// The net has no enclosure there, or no foot was found.
    Unread,
}

impl Side {
    /// What two parts of the net say together.
    fn and(self, other: Self) -> Self {
        let behind = |s| matches!(s, Self::Deep | Self::Level | Self::Within);
        if self == other {
            self
        } else if behind(self) && behind(other) {
            Self::Within
        } else {
            Self::Either
        }
    }
}

/// What the enclosures of a net read, so that it is counted before any is made. The box and the
/// normal of a net read its knot spans; those of a revolution, an extrusion and a drafted wall
/// read its generator too, once for each part of the arcs they are cut at.
struct Reader<'a> {
    net: &'a NurbsSurface<3>,
    swept: Option<Swept>,
}

/// A wall defined by a generator.
struct Swept {
    /// The direction the generator runs in, and its curve where it has knots.
    along: ParamAxis,
    generator: Option<Arc<NurbsCurve<3>>>,
    /// The arcs the wall's box and normal are cut at.
    arcs: [Option<Arcs>; 2],
}

/// The parts a box takes of each arc ([`Surface::box_over`]), where a normal takes one.
const PARTS_AN_ARC: u64 = 4;

impl<'a> Reader<'a> {
    /// Of `s`; `None` for a closed form, and for a wall that is not read here: an offset reads its
    /// base, an in-volume surface its map and a sweep its motion, which no net of its own counts.
    fn new(s: &'a Surface) -> Option<Self> {
        let p = match s {
            Surface::Nurbs(net) => return Some(Self { net, swept: None }),
            Surface::Procedural(p) => p,
            _ => return None,
        };
        let swept = match p.definition() {
            // It is its net.
            Definition::Blend(_) => None,
            Definition::Revolution(r) => Some(Swept::new(p, ParamAxis::V, r.generator())?),
            Definition::Extrusion(e) => Some(Swept::new(p, ParamAxis::U, e.generator())?),
            Definition::DraftWall(w) => Some(Swept::new(p, ParamAxis::U, w.generator())?),
            _ => return None,
        };
        let net = p.shared_net();
        Some(Self { net, swept })
    }

    /// The units one piece costs, as [`enclosure_units`] of a curve's.
    fn units(&self) -> u64 {
        let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| self.net.degree(a) as u64 + 1);
        let generator = self.swept.as_ref().and_then(|s| s.generator.as_ref());
        let line = generator.map_or(1, |g| g.degree() as u64 + 1);
        u.saturating_mul(v)
            .max(line.saturating_mul(line))
            .div_ceil(16)
    }

    /// The pieces the box and the normal over `uv` read: the net's knot spans and, for each part
    /// of the arcs, the generator's. `None` past [`SPANS_AT_ONCE`] of either.
    fn pieces(&self, uv: Extent2d) -> Option<u64> {
        let (a, b) = (uv.min(), uv.max());
        let over = [Extent1d::new(a.x, b.x)?, Extent1d::new(a.y, b.y)?];
        let along = |axis, over| spans_within(self.net.knots(axis), over);
        let net = along(ParamAxis::U, over[0])?.checked_mul(along(ParamAxis::V, over[1])?)?;
        if net > SPANS_AT_ONCE {
            return None;
        }
        let swept = match &self.swept {
            Some(swept) => swept.pieces(over)?,
            None => 0,
        };
        Some(swept.saturating_add(net as u64))
    }
}

impl Swept {
    /// `None` for a generator that is certified again as it is read.
    fn new(p: &Procedural, along: ParamAxis, generator: Generator) -> Option<Self> {
        let generator = match generator {
            Generator::Line { .. } | Generator::Conic { .. } => None,
            Generator::Nurbs(g) => Some(g),
            _ => return None,
        };
        Some(Self {
            along,
            generator,
            arcs: p.near_arcs(),
        })
    }

    /// The generator's spans, once for each part the box and the normal over `over` are cut in.
    fn pieces(&self, over: [Extent1d; 2]) -> Option<u64> {
        let (mut boxes, mut normals) = (1_u64, 1_u64);
        for (arcs, over) in self.arcs.iter().zip(over) {
            if let Some(arcs) = arcs {
                let met = arcs.breaks(over.min(), over.max())?.len() as u64 + 1;
                boxes = boxes.saturating_mul(met.saturating_mul(PARTS_AN_ARC));
                normals = normals.saturating_mul(met);
            }
        }
        let [u, v] = over;
        let along = match self.along {
            ParamAxis::U => u,
            ParamAxis::V => v,
        };
        let line = match &self.generator {
            Some(g) => spans_within(g.knots(), along)? as u64,
            None => 1,
        };
        Some(boxes.saturating_add(normals).saturating_mul(line))
    }
}

/// A net as one edge is read against it.
struct Read<'a> {
    ask: &'a Ask<'a>,
    reader: Reader<'a>,
    whole: Extent2d,
    /// [`Reader::units`].
    units: u64,
    /// The pieces that may still be read.
    left: u64,
}

/// What one part of a net says of a stretch, over all points of both.
struct Says {
    /// How much farther than the known point of the net it is: the difference of the squares. The
    /// part holds none of the stretch's feet where this is above nought.
    farther: Ivl,
    /// How far the stretch is in front of it, times the length of the normal.
    front: Ivl,
}

impl Read<'_> {
    /// Takes `pieces` of the net from what may be read, with a look at the stop and their units of
    /// the budget: asked before they are enclosed. Where they do not fit the reading is over.
    ///
    /// # Errors
    ///
    /// As [`super::turn`].
    fn pay(&mut self, pieces: u64, budget: &mut Budget, stop: &Stop) -> Result<bool, LocalError> {
        let Some(left) = self.left.checked_sub(pieces) else {
            self.left = 0;
            return Ok(false);
        };
        charge(budget, stop, self.units.saturating_mul(pieces))?;
        self.left = left;
        Ok(true)
    }

    /// The net's point at `at`, enclosed; `None` where it is not read.
    ///
    /// # Errors
    ///
    /// As [`super::turn`].
    fn known(
        &mut self,
        at: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3<Ivl>>, LocalError> {
        let point = Extent1d::point(at.x).zip(Extent1d::point(at.y));
        let Some(uv) = point.map(|(u, v)| Extent2d::from_intervals(u, v)) else {
            return Ok(None);
        };
        let Some(pieces) = self.reader.pieces(uv) else {
            return Ok(None);
        };
        if !self.pay(pieces, budget, stop)? {
            return Ok(None);
        }
        Ok(self.ask.net.box_over(uv).map(of_box))
    }

    /// The side on which every part of the net that may hold a foot of a point of the box `p` has
    /// all of `p`; `near` holds a point of the net. A part that does not show it is read in its
    /// four quarters, [`PARTS_AT_ONCE`] parts enclosed in all.
    ///
    /// # Errors
    ///
    /// As [`super::turn`].
    fn side(
        &mut self,
        p: Point3<Ivl>,
        near: Point3<Ivl>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Side, LocalError> {
        let point = |x: Ivl| Ivl::from(x.mid());
        let centre = Point3::new(point(p.x), point(p.y), point(p.z));
        let mut found: Option<Side> = None;
        let mut parts = vec![self.whole];
        let mut read = 0;
        while let Some(uv) = parts.pop() {
            if read == PARTS_AT_ONCE {
                return Ok(Side::Either);
            }
            let pieces = self.reader.pieces(uv);
            if !self.pay(pieces.unwrap_or(1), budget, stop)? {
                return Ok(Side::Either);
            }
            if pieces.is_none() {
                // Too many to enclose at once.
                let Some(four) = quarters(uv) else {
                    return Ok(Side::Either);
                };
                parts.extend(four);
                continue;
            }
            read += 1;
            let on = self.ask.net.box_over(uv).map(of_box);
            let Some((on, normal)) = on.zip(self.ask.net.normal_over(uv)) else {
                return Ok(Side::Unread);
            };
            let here = self.says(p, near, on, normal);
            if here.farther.lo > 0.0 {
                continue;
            }
            let zone = Ivl::from(self.ask.zone) * normal.dot(normal).sqrt();
            let least = zone.lo.max(0.0);
            let side = if here.front.hi < -zone.hi {
                Side::Deep
            } else if here.front.hi <= least && here.front.lo >= -least {
                Side::Level
            } else if here.front.hi <= least {
                Side::Within
            } else if here.front.lo >= 0.0 {
                Side::Front
            } else {
                // Halved is what the more of the width comes from: the part of the net while it
                // is wider than the stretch in either reading, then the stretch.
                let alone = self.says(centre, near, on, normal);
                let of_part = |a: Ivl, all: Ivl| 2.0 * (a.hi - a.lo) > all.hi - all.lo;
                if !of_part(alone.farther, here.farther) && !of_part(alone.front, here.front) {
                    return Ok(Side::Either);
                }
                let Some(four) = quarters(uv) else {
                    return Ok(Side::Either);
                };
                parts.extend(four);
                continue;
            };
            let side = found.map_or(side, |other| other.and(side));
            if side == Side::Either {
                return Ok(side);
            }
            found = Some(side);
        }
        // No part can be all farther than a point of the net: the foot's own is not.
        Ok(found.unwrap_or(Side::Either))
    }

    /// What the part of the net in the box `on`, its normals in `n`, says of the box `p`.
    fn says(&self, p: Point3<Ivl>, near: Point3<Ivl>, on: Point3<Ivl>, n: Vec3<Ivl>) -> Says {
        // For each p one difference, |d|^2 - 2 (p - near) . d with d = on - near, and not two.
        let along = |p: Ivl, near: Ivl, on: Ivl| {
            let d = on - near;
            d.square() - Ivl::from(2.0) * (p - near) * d
        };
        Says {
            farther: along(p.x, near.x, on.x) + along(p.y, near.y, on.y) + along(p.z, near.z, on.z),
            front: Vec3::new(p.x - on.x, p.y - on.y, p.z - on.z).dot(n) * Ivl::from(self.ask.out),
        }
    }
}

/// The spans of the rising `knots` that `over` meets, `None` past [`SPANS_AT_ONCE`]: a search for
/// each, so that no more than those are read.
fn spans_within(knots: &[f64], over: Extent1d) -> Option<usize> {
    let mut count = 1;
    let mut next = knots.partition_point(|&k| k <= over.min());
    while let Some(&k) = knots.get(next).filter(|&&k| k < over.max()) {
        count += 1;
        if count > SPANS_AT_ONCE {
            return None;
        }
        next = knots.partition_point(|&x| x <= k);
    }
    Some(count)
}

/// A look at the stop and `units` of the budget.
///
/// # Errors
///
/// As [`super::turn`].
fn charge(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(units).map_err(CurveError::from)?;
    Ok(())
}

/// `uv` halved both ways; `None` where a side is too short to halve.
fn quarters(uv: Extent2d) -> Option<[Extent2d; 4]> {
    let halves = |a: f64, b: f64| {
        let mid = 0.5 * (a + b);
        (a < mid && mid < b).then_some(())?;
        Extent1d::new(a, mid).zip(Extent1d::new(mid, b))
    };
    let (a, b) = (uv.min(), uv.max());
    let ((u0, u1), (v0, v1)) = halves(a.x, b.x).zip(halves(a.y, b.y))?;
    Some([(u0, v0), (u0, v1), (u1, v0), (u1, v1)].map(|(u, v)| Extent2d::from_intervals(u, v)))
}

/// An extent as three ranges.
fn of_box(e: Extent3d) -> Point3<Ivl> {
    let (a, b) = (e.min(), e.max());
    Point3::new(Ivl::new(a.x, b.x), Ivl::new(a.y, b.y), Ivl::new(a.z, b.z))
}
