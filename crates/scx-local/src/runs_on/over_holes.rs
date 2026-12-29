// Written for solidcorex. Apache-2.0.
//! Which stretches of an old edge stand over the holes of an end (rows PF11338, PF11339).
//!
//! A boss on a plate stands in a hole of the plate's top. The raised top takes the boss in, and the boss's edges are not
//! gone round. That holds for the stretch that stands over the hole or on its rim, and for no more of the edge: a long
//! one may cross a small hole.
//!
//! - A stretch is told whole where the foot of its middle is further from every rim than the stretch reaches from
//!   there, or where it runs along one rim edge (both straight, or both round about one axis). Else it is halved.
//! - What is not told after [`ASKS`] stretches of one edge is [`Over::Unread`], and no exemption.
use scx_bodyq::BodyqError;
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceRecord, PaidRegion, Use, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Exhausted;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};

use super::{Meter, straight};
use crate::error::LocalError;

/// How many stretches of one edge are asked for.
const ASKS: usize = 256;

/// Where a stretch stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Over {
    /// Over a hole or on its rim, all of it.
    Hole,
    /// Over no hole, but for less than the resolution at its ends.
    Beside,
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

/// The corners of a box round `curve` over `[a, b]`.
fn corners(curve: &Curve, a: f64, b: f64) -> impl Iterator<Item = Point3> {
    let c = curve.enclose_over(a, b);
    (0..8).map(move |i| {
        let of = |bit: usize, lo: f64, hi: f64| if i & bit == 0 { lo } else { hi };
        Point3::new(
            of(1, c.x.lo, c.x.hi),
            of(2, c.y.lo, c.y.hi),
            of(4, c.z.lo, c.z.hi),
        )
    })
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
            meter.spend(1)?;
            boxes.push(match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    around(corners(curve, interval.min(), interval.max()))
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
            if told != Over::Hole {
                match out.last_mut() {
                    Some((known, _)) if last == Some(told) => known[1] = b,
                    _ => out.push(([a, b], told == Over::Unread)),
                }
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
        meter.spend(1)?;
        let m = 0.5 * (a + b);
        let at = curve.point(m);
        // How far a foot of the stretch may be from that of its middle.
        let reach = corners(curve, a, b)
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
        if gap > zone {
            return Ok(None);
        }
        if reach <= zone {
            return Ok(Some(Over::Hole));
        }
        // The middle is on a rim. It may run along it.
        for t in [a, b] {
            match self.rim_gap(rim, foot(curve.point(t)), meter)? {
                Some(d) if d <= zone => {}
                Some(_) => return Ok(None),
                None => return Ok(Some(Over::Unread)),
            }
        }
        Ok(runs_along(curve, [a, b], rim, ahead, zone))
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

/// Whether `[a, b]` of `curve`, whose ends and middle stand on `rim`, does so all along; `None` where halves may tell.
fn runs_along(
    curve: &Curve,
    [a, b]: [f64; 2],
    rim: Edge<'_>,
    ahead: Vec3,
    zone: f64,
) -> Option<Over> {
    if curve.as_line().is_some() && straight(rim) {
        return Some(Over::Hole);
    }
    let EdgeShape::Curve {
        curve: Curve::Circle(r),
        interval,
    } = rim.shape()
    else {
        return Some(Over::Unread);
    };
    let Curve::Circle(c) = curve else {
        return Some(Over::Unread);
    };
    let off = r.frame().origin() - c.frame().origin();
    let size = c.radius().mm();
    if (off - ahead * off.dot(ahead)).length() > zone
        || (size - r.radius().mm()).abs() > zone
        || c.frame().z().cross(ahead).length() * size > zone
    {
        return Some(Over::Unread);
    }
    // Neither half may span what the rim leaves open.
    let open = std::f64::consts::TAU - (interval.max() - interval.min());
    (open * size <= zone || 0.5 * (b - a) < open).then_some(Over::Hole)
}
