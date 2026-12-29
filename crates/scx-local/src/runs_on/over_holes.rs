// Written for solidcorex. Apache-2.0.
//! Which stretches of an old edge stand over the holes of an end (rows PF11338, PF11339).
//!
//! A boss on a plate stands in a hole of the plate's top. The raised top takes the boss in, and the boss's edges are not
//! gone round. That holds for the stretch that stands over the hole or on its rim, and for no more of the edge: a long
//! one may cross a small hole.
//!
//! - A stretch is told whole where every rim is further from the foot of its middle than it reaches from there. On a
//!   rim it is where that distance and the reach together are within the resolution, or where it runs along one
//!   straight rim edge. A round one along a round rim is told by how far its foot is off the rim's circle at the
//!   middle and how much that can change over it: centre, radius, lean and what the rim leaves open count together
//!   ([`Cling`]). Else it is halved.
//! - A piece far shorter than the resolution that is still not told crosses the border of the exemption. It goes with
//!   a stretch beside it that is not exempt, and where there is none it is kept, with doubt.
//! - What is not told after [`ASKS`] stretches of one edge is [`Over::Unread`], and no exemption.
//! - Work: a box round a stretch is paid for by the spans of the curve that it walks ([`walked`]), before it is made.
use std::f64::consts::{PI, TAU};

use scx_bodyq::BodyqError;
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceRecord, PaidRegion, Use, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Exhausted;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use super::{Meter, straight};
use crate::error::LocalError;

/// How many stretches of one edge are asked for.
const ASKS: usize = 256;

/// The part of the resolution that a stretch still not told is not halved below.
const BORDER: f64 = 0.125;

/// How many times the resolution a stretch reaches that is halved on where it may run along a rim.
const SHORT: f64 = 8.;

/// Where a stretch stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Over {
    /// Over a hole or on its rim, all of it.
    Hole,
    /// Over no hole, but for less than the resolution at its ends.
    Beside,
    /// Not told, and far shorter than the resolution.
    Border,
    Unread,
}

/// The holes of a flat face, each read once.
pub(super) struct Holes<'a> {
    body: &'a Brep,
    end: FaceId,
    /// The plane without each hole.
    regions: Vec<PaidRegion>,
    /// Each rim edge with where it starts and ends along `axis`, by where it starts.
    rims: Vec<([f64; 2], Edge<'a>)>,
    /// The way the rims spread most, and the longest of them along it.
    axis: Vec3,
    longest: f64,
    /// Whether some loop was not told for a hole or the outline.
    unread: bool,
    /// A ball round all the rims.
    centre: Point3,
    radius: f64,
}

/// An error of a read: a halt is one, any other says nothing.
fn halted(e: &BodyqError) -> Result<(), LocalError> {
    match e {
        BodyqError::Cancelled => Err(LocalError::Stopped),
        BodyqError::Exhausted { limit } => {
            Err(CurveError::Exhausted(Exhausted { limit: *limit }).into())
        }
        _ => Ok(()),
    }
}

/// The stored points that a walk along `curve` from `a` to `b` reads: those of the spans it comes to.
pub(super) fn walked(curve: &Curve, [a, b]: [f64; 2]) -> usize {
    let Curve::Nurbs(n) = curve else {
        return 1;
    };
    // perf: two searches of the knots, no walk.
    let from = n.knots().partition_point(|&k| k <= a);
    let to = n.knots().partition_point(|&k| k < b);
    1 + n.degree() + to.saturating_sub(from)
}

/// The corners of a box round `curve` over `[a, b]`, paid for before it is made.
pub(super) fn corners(
    curve: &Curve,
    [a, b]: [f64; 2],
    meter: &mut Meter<'_>,
) -> Result<impl Iterator<Item = Point3> + use<>, LocalError> {
    meter.spend(walked(curve, [a, b]))?;
    let c = curve.enclose_over(a, b);
    Ok((0..8).map(move |i| {
        let of = |bit: usize, lo: f64, hi: f64| if i & bit == 0 { lo } else { hi };
        Point3::new(
            of(1, c.x.lo, c.x.hi),
            of(2, c.y.lo, c.y.hi),
            of(4, c.z.lo, c.z.hi),
        )
    }))
}

/// The least and the greatest corner of the box round `points`.
fn around(points: impl Iterator<Item = Point3>) -> [Point3; 2] {
    let far = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    points.fold([far, Point3::ORIGIN - far.to_vec()], |[l, h], p| {
        [
            Point3::new(l.x.min(p.x), l.y.min(p.y), l.z.min(p.z)),
            Point3::new(h.x.max(p.x), h.y.max(p.y), h.z.max(p.z)),
        ]
    })
}

impl<'a> Holes<'a> {
    /// The holes of `end`. A face of one loop has none.
    pub(super) fn of(
        body: &'a Brep,
        end: Face<'a>,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let mut out = Self {
            body,
            end: end.id(),
            regions: Vec::new(),
            rims: Vec::new(),
            axis: Vec3::X,
            longest: 0.,
            unread: false,
            centre: Point3::ORIGIN,
            radius: 0.,
        };
        let rec = end.record();
        if rec.loops.len() < 2 {
            return Ok(out);
        }
        let mut rims: Vec<Edge<'a>> = Vec::new();
        for (l, lp) in end.loops().zip(&rec.loops) {
            meter.spend(1 + lp.uses.len())?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            let alone = PaidRegion::read(alone, &mut |n| pay(meter, n))?;
            match alone.is_bounded() {
                Some(true) => {}
                Some(false) => {
                    out.regions.push(alone);
                    rims.extend(l.uses().map(Use::edge));
                }
                None => out.unread = true,
            }
        }
        let mut boxes = Vec::with_capacity(rims.len());
        for e in &rims {
            boxes.push(match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    around(corners(curve, [interval.min(), interval.max()], meter)?)
                }
                EdgeShape::Collapsed => around([e.start().point()].into_iter()),
            });
        }
        if boxes.is_empty() {
            return Ok(out);
        }
        let [l, h] = around(boxes.iter().flatten().copied());
        let size = h - l;
        out.centre = l + size * 0.5;
        out.radius = 0.5 * size.length();
        out.axis = if size.x >= size.y && size.x >= size.z {
            Vec3::X
        } else if size.y >= size.z {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let along = |p: Point3| p.to_vec().dot(out.axis);
        out.rims = boxes
            .iter()
            .zip(rims)
            .map(|(&[l, h], e)| ([along(l), along(h)], e))
            .collect();
        out.longest = out.rims.iter().map(|([l, h], _)| h - l).fold(0., f64::max);
        out.rims.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
        Ok(out)
    }

    /// `[a, b]` of `curve` cut into the stretches that are not over a hole, each with whether it may be. `foot` takes a
    /// point back onto the end along `ahead`.
    pub(super) fn beside(
        &self,
        curve: &Curve,
        [a, b]: [f64; 2],
        ahead: Vec3,
        foot: impl Fn(Point3) -> Point3,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<([f64; 2], bool)>, LocalError> {
        if self.unread {
            return Ok(vec![([a, b], true)]);
        }
        if self.rims.is_empty() {
            return Ok(vec![([a, b], false)]);
        }
        let mut out: Vec<([f64; 2], bool)> = Vec::new();
        let mut last = None;
        let (mut next, mut asks) = (vec![[a, b]], 0);
        while let Some([a, b]) = next.pop() {
            asks += 1;
            let told = if asks > ASKS {
                Some(Over::Unread)
            } else {
                self.over(curve, [a, b], ahead, &foot, zone, meter)?
            };
            let Some(told) = told else {
                let m = 0.5 * (a + b);
                next.extend([[m, b], [a, m]]);
                continue;
            };
            match (told, out.last_mut()) {
                (Over::Hole, _) => {}
                // The last one kept goes on.
                (_, Some((known, _))) if last == Some(told) => known[1] = b,
                (Over::Border, Some((known, _))) if last == Some(Over::Beside) => {
                    known[1] = b;
                    continue;
                }
                (Over::Beside, Some((known, doubt))) if last == Some(Over::Border) => {
                    (known[1], *doubt) = (b, false);
                }
                _ => out.push(([a, b], told != Over::Beside)),
            }
            last = Some(told);
        }
        Ok(out)
    }

    /// Where the whole stretch stands, `None` where it is to be halved.
    fn over(
        &self,
        curve: &Curve,
        [a, b]: [f64; 2],
        ahead: Vec3,
        foot: impl Fn(Point3) -> Point3,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Over>, LocalError> {
        let m = 0.5 * (a + b);
        // How far a foot of the stretch may be from that of its middle.
        let around = corners(curve, [a, b], meter)?;
        let at = curve.point(m);
        let reach = around
            .map(|c| (c - at) - ahead * (c - at).dot(ahead))
            .map(Vec3::length)
            .fold(0., f64::max);
        let at = foot(at);
        if at.distance(self.centre) > self.radius + reach + zone {
            return Ok(Some(Over::Beside));
        }
        // Only what is no further than the stretch reaches matters.
        let far = reach.max(zone);
        let x = at.to_vec().dot(self.axis);
        let from = self
            .rims
            .partition_point(|(r, _)| r[0] < x - far - self.longest);
        let mut near: Option<(f64, Edge<'a>)> = None;
        for &([_, to], e) in self
            .rims
            .iter()
            .skip(from)
            .take_while(|(r, _)| r[0] <= x + far)
        {
            meter.spend(1)?;
            if to < x - far {
                continue;
            }
            let round = Cling::of(curve, [a, b], e, at, ahead);
            if let Some(c) = &round {
                if c.within(zone) {
                    return Ok(Some(Over::Hole));
                }
                if c.clear(zone) {
                    continue;
                }
            }
            let Some(d) = self.rim_gap(e, at, meter)? else {
                return Ok(Some(Over::Unread));
            };
            if near.is_none_or(|(n, _)| d < n) {
                near = Some((d, e));
            }
        }
        let Some((gap, rim)) = near.filter(|n| n.0 <= far) else {
            return self.side(at, zone, meter).map(Some);
        };
        if gap + reach <= zone {
            return Ok(Some(Over::Hole));
        }
        if reach <= BORDER * zone {
            return Ok(Some(Over::Border));
        }
        if gap > zone || Cling::of(curve, [a, b], rim, at, ahead).is_some() {
            return Ok(None);
        }
        // The middle is on a rim. It may run along it.
        for t in [a, b] {
            match self.rim_gap(rim, foot(curve.point(t)), meter)? {
                Some(d) if d <= zone => {}
                Some(_) => return Ok(None),
                None => return Ok(Some(Over::Unread)),
            }
        }
        // Between its ends a straight one is no further from a straight rim than there.
        if curve.as_line().is_some() && straight(rim) {
            return Ok(Some(Over::Hole));
        }
        // A short one, as at a corner of the hole, is told by a few more halvings. For a long one that may run along
        // the rim they would not end.
        Ok((reach > SHORT * zone).then_some(Over::Unread))
    }

    fn rim_gap(
        &self,
        e: Edge<'_>,
        p: Point3,
        meter: &mut Meter<'_>,
    ) -> Result<Option<f64>, LocalError> {
        meter.spend(1)?;
        match scx_bodyq::edge_distance(self.body, e.id(), p, meter.budget, meter.stop) {
            Ok(d) => Ok(Some(d.mm())),
            Err(e) => halted(&e).map(|()| None),
        }
    }

    /// Where `p` on the end's plane, off every rim, stands.
    fn side(&self, p: Point3, zone: f64, meter: &mut Meter<'_>) -> Result<Over, LocalError> {
        meter.spend(1)?;
        let uv = match scx_bodyq::face_uv(self.body, self.end, p, meter.budget, meter.stop) {
            Ok(x) if x.gap.mm() <= zone => x.uv,
            // A net that ends short of `p` has no hole there.
            Ok(_) => return Ok(Over::Beside),
            Err(e) => return halted(&e).map(|()| Over::Unread),
        };
        let Some(cell) = Extent2d::from_point(uv) else {
            return Ok(Over::Unread);
        };
        let mut told = Over::Beside;
        for r in &self.regions {
            match r.side_cell(cell, &mut |n| pay(meter, n))? {
                Some(UvSide::Outside) => return Ok(Over::Hole),
                Some(UvSide::Inside) => {}
                Some(UvSide::Near) | None => told = Over::Unread,
            }
        }
        Ok(told)
    }
}

fn pay(meter: &mut Meter<'_>, n: u64) -> Result<(), LocalError> {
    meter.spend(usize::try_from(n).unwrap_or(usize::MAX))
}

/// A stretch of a circle beside a round rim, both seen along the end's way.
///
/// With the foot at `q` from the rim's centre, `e` how far the two centres are apart, `R` the circle's radius
/// and `k`, `s` the cosine and the sine of its lean, `|q|` is in `[R k - e, R + e]`, and over a unit of angle it changes by no more
/// than `R (e + R s^2 / 2) / (R k - e)`.
struct Cling {
    /// How far off the rim's circle the feet are, at the least and at the most, outside it being more than 0.
    off: [f64; 2],
    /// How far the feet run on past the ends of the rim along its circle, at the most.
    past: f64,
}

impl Cling {
    /// `None` where one of the two is no circle, or the feet may come to the rim's centre.
    fn of(
        curve: &Curve,
        [a, b]: [f64; 2],
        rim: Edge<'_>,
        foot: Point3,
        ahead: Vec3,
    ) -> Option<Self> {
        let Curve::Circle(c) = curve else {
            return None;
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(r),
            interval,
        } = rim.shape()
        else {
            return None;
        };
        let level = |v: Vec3| v - ahead * v.dot(ahead);
        let lean = |z: Vec3| (z.dot(ahead).abs(), z.cross(ahead).length());
        let (size, rim_size) = (c.radius().mm(), r.radius().mm());
        let e = level(c.frame().origin() - r.frame().origin()).length();
        let (k, s) = lean(c.frame().z().into());
        let least = size * k - e;
        if least <= 0. {
            return None;
        }
        let half = 0.5 * (b - a);
        let q = level(foot - r.frame().origin());
        let (at, drift) = (q.length(), half * size * (e + 0.5 * size * s * s) / least);
        // The rim leans too: its feet are off its own circle by its radius times 1 - k, and turned by no more
        // than the square of its lean.
        let (rk, rs) = lean(r.frame().z().into());
        let own = rim_size * rs * rs / (1. + rk);
        let off = [
            least.max(at - drift) - rim_size - own,
            (size + e).min(at + drift) - rim_size + own,
        ];
        let turn = fmath::atan2(
            r.sense().sign() * q.dot(r.frame().y().into()),
            q.dot(r.frame().x().into()),
        );
        let (mid, wide) = (
            0.5 * (interval.min() + interval.max()),
            0.5 * (interval.max() - interval.min()),
        );
        let from = (turn - mid).rem_euclid(TAU);
        let from = from.min(TAU - from) + half * size / least + rs * rs;
        let past = (from - wide).min(PI - wide).max(0.) * rim_size;
        Some(Self { off, past })
    }

    /// Whether every foot is within `zone` of the rim.
    fn within(&self, zone: f64) -> bool {
        let [lo, hi] = self.off;
        hi.max(-lo) + self.past <= zone
    }

    /// Whether every foot is further than `zone` from the rim, on one side of it.
    fn clear(&self, zone: f64) -> bool {
        let [lo, hi] = self.off;
        lo > zone || hi < -zone
    }
}
