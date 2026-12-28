// Written for solidcorex. Apache-2.0.
//! The room a sheet of several faces leaves round the axis of the surface they lie on (row
//! PF11396): a ruling or a meridian turned about that axis meets the sheet's own other side
//! after less than a turn, and past it the sheet would lie on itself.
//!
//! The arcs beside the turned edge say so for a sheet of one face, for one arc then grows past
//! its own whole turn ([`ExtendRefusal::Wraps`]). Where the sheet is cut into faces round the
//! axis each arc grows by its own face's share only, so the sheet's boundary is read instead, as
//! the pin's `trim_extend::turn::room_to_a_turn` does (solidcore#38414): the faces joined to the edge's across
//! shared edges that lie on its surface, and of their edges the first met on the way out that
//! shares a length of the ruling or meridian with the turned edge. An edge turned towards it takes
//! its own turn off the way. A rest no wider than one section tolerance where the two are nearest
//! the axis is none, as for one arc ([`whole_turn`](crate::turns)).
//!
//! What two edges share is measured along the ruling or meridian itself: along the axis a band by
//! a sphere's pole, or on a flat cone, has next to no height.
//!
//! The pin asks it of cylinders, and tells nothing where an edge that is no ruling stands in the
//! way (it builds). Here cones, spheres and tori are read too, and any other edge in the way is
//! enclosed piece by piece: a point of it the turned edge sweeps over is a refusal, every piece
//! past the sweep or off its length is room; what neither settles is
//! [`ExtendUnsupported::RunBackUndecided`] under [`Proofs::Prove`], and owed otherwise.

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Owing;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::{ExtendRefusal, ExtendUnsupported, Grow, Moved, SQUARE, Turn};
use crate::error::LocalError;
use crate::replace::absent;

/// The most pieces one edge is cut into: a limit on the work, past which it is not settled.
const MAX_PIECES: usize = 4096;

/// What a ruling or a meridian of the surface is.
#[derive(Clone, Copy)]
enum Along {
    /// A cylinder's ruling, this far from the axis.
    Straight(f64),
    /// A cone's: its radius at the base, and the sine and cosine of its half angle.
    Slant { rho: f64, sin: f64, cos: f64 },
    /// A sphere's meridian, of its radius.
    Meridian(f64),
    /// A torus's, round the tube: its spine and tube radii.
    Tube { spine: f64, tube: f64 },
}

/// The turned edge's surface, read about its axis from where the edge stood.
struct Round {
    base: Point3,
    axis: Vec3,
    /// The unit directions from the axis to the edge as it stood, and square to it the way it
    /// is turned.
    from: Vec3,
    out: Vec3,
    along: Along,
    /// Where the turned edge lies: lengths along the ruling or meridian it is.
    low: f64,
    high: f64,
}

/// What stands in the way of a turned edge.
enum Way {
    /// A ruling or a meridian this far round, in `[0, 2 pi)`, `0` for one where the edge
    /// stands, and the least radius of what they share.
    Ruling(f64, f64),
    /// Nothing beside the edge.
    Clear,
    /// Any other curve.
    Other,
}

impl Round {
    fn of(s: &Surface, t: &Turn, curve: &Curve, over: Extent1d) -> Option<Self> {
        let from = t.from.normalized()?.as_vec();
        let round = t.axis.cross(from);
        let mut at = Self {
            base: t.base,
            axis: t.axis,
            from,
            out: if t.by < 0.0 { round * -1.0 } else { round },
            along: match s {
                Surface::Cylinder(k) => Along::Straight(k.radius().mm()),
                Surface::Cone(k) => Along::Slant {
                    rho: k.radius().mm(),
                    sin: fmath::sin(k.half_angle()),
                    cos: fmath::cos(k.half_angle()),
                },
                Surface::Sphere(k) => Along::Meridian(k.radius().mm()),
                Surface::Torus(k) => Along::Tube {
                    spine: k.major().mm(),
                    tube: k.minor().mm(),
                },
                _ => return None,
            },
            low: 0.0,
            high: 0.0,
        };
        [at.low, at.high] = at.lies(curve, over);
        Some(at)
    }

    fn radial(&self, p: Point3) -> Vec3 {
        let rel = p - self.base;
        rel - self.axis * rel.dot(self.axis)
    }

    /// Where `p` lies along its ruling or meridian, a length.
    fn place(&self, p: Point3) -> f64 {
        let (h, rho) = ((p - self.base).dot(self.axis), self.radial(p).length());
        match self.along {
            Along::Straight(_) => h,
            Along::Slant { sin, cos, .. } => h * cos + rho * sin,
            Along::Meridian(r) => r * fmath::atan2(h, rho),
            Along::Tube { spine, tube } => tube * fmath::atan2(h, rho - spine),
        }
    }

    /// At most how far the places of points within `ball` of `c` are from `c`'s; `None` where
    /// they may be anywhere.
    fn spread(&self, c: Point3, ball: f64) -> Option<f64> {
        let (h, rho) = ((c - self.base).dot(self.axis), self.radial(c).length());
        // the angle a ball takes up seen from the centre of the meridian's circle
        let (r, off) = match self.along {
            Along::Straight(_) | Along::Slant { .. } => return Some(ball),
            Along::Meridian(r) => (r, (h * h + rho * rho).sqrt()),
            Along::Tube { spine, tube } => {
                let x = rho - spine;
                (tube, (h * h + x * x).sqrt())
            }
        };
        (ball < off).then(|| r * fmath::asin(ball / off) * (1.0 + 1e-12))
    }

    /// The least and the greatest radius of the surface over the places `[lo, hi]`.
    fn radii(&self, lo: f64, hi: f64) -> [f64; 2] {
        let of = |s: f64| match self.along {
            Along::Straight(r) => r,
            Along::Slant { rho, sin, cos } => rho * cos * cos + s * sin,
            Along::Meridian(r) => r * fmath::cos(s / r),
            Along::Tube { spine, tube } => spine + tube * fmath::cos(s / tube),
        };
        let (a, b) = (of(lo), of(hi));
        let [mut least, mut most] = [a.min(b), a.max(b)];
        // the circles' own extremes inside: the equator, the tube's outside and inside
        let holds = |at: f64, turn: f64| {
            let k = ((lo - at) / turn).ceil();
            at + k * turn <= hi
        };
        match self.along {
            Along::Straight(_) | Along::Slant { .. } => {}
            Along::Meridian(r) => {
                if lo <= 0.0 && hi >= 0.0 {
                    most = r;
                }
            }
            Along::Tube { spine, tube } => {
                if holds(0.0, TAU * tube) {
                    most = spine + tube;
                }
                if holds(PI * tube, TAU * tube) {
                    least = spine - tube;
                }
            }
        }
        [least, most]
    }

    /// How far round `p` lies on the way out, in `[0, 2 pi)`.
    fn way(&self, p: Point3) -> f64 {
        let r = self.radial(p);
        let turned = fmath::atan2(r.dot(self.out), r.dot(self.from));
        if turned < 0.0 { turned + TAU } else { turned }
    }

    /// Where a ruling or a meridian lies.
    fn lies(&self, curve: &Curve, over: Extent1d) -> [f64; 2] {
        if let (Along::Tube { tube, .. }, Curve::Circle(_)) = (self.along, curve) {
            // its parameter's step is the tube's angle
            let (mid, half) = (
                self.place(curve.point(over.mid())),
                0.5 * tube * over.length(),
            );
            return [mid - half, mid + half];
        }
        let [a, b] = [over.min(), over.max()].map(|t| self.place(curve.point(t)));
        [a.min(b), a.max(b)]
    }

    /// The whole turns of the tube that bring one place beside another; none elsewhere.
    fn turns(&self) -> impl Iterator<Item = f64> + use<> {
        let by = match self.along {
            Along::Tube { tube, .. } => [-TAU * tube, 0.0, TAU * tube],
            _ => [0.0; 3],
        };
        let n = if by[0] < 0.0 { 3 } else { 1 };
        by.into_iter().take(n)
    }

    /// The least and the greatest radius of what `[lo, hi]` shares with the turned edge, where
    /// it shares more than `near`.
    fn shared(&self, [lo, hi]: [f64; 2], near: f64) -> Option<[f64; 2]> {
        self.turns()
            .filter_map(|by| {
                let (a, b) = ((lo + by).max(self.low), (hi + by).min(self.high));
                (b - a > near).then(|| self.radii(a, b))
            })
            .reduce(|x, y| [x[0].min(y[0]), x[1].max(y[1])])
    }

    /// Whether every place within `by` of `at` is off the turned edge, or within `near` of its
    /// ends.
    fn off(&self, at: f64, by: f64, near: f64) -> bool {
        self.turns()
            .all(|t| at + t + by <= self.low + near || at + t - by >= self.high - near)
    }

    /// `curve` over `over`, an edge on the same surface, in the way of the turned edge.
    fn meets(&self, curve: &Curve, over: Extent1d, tol: f64) -> Way {
        let straight = match curve {
            Curve::Line(_) => true,
            Curve::Circle(c) => {
                let z = c.frame().z().as_vec();
                if z.cross(self.axis).length() <= SQUARE {
                    // A parallel: the edges at its ends are in the way before it is.
                    return Way::Clear;
                }
                z.dot(self.axis).abs() <= SQUARE
                    && (c.frame().origin() - self.base).dot(z).abs() <= tol
            }
            _ => false,
        };
        let at = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        let radii = at.map(|p| self.radial(p).length());
        let far = at
            .into_iter()
            .zip(radii)
            .fold((at[1], radii[1]), |m, x| if x.1 > m.1 { x } else { m });
        // One across the axis stands on two sides of it.
        let side = self.radial(far.0);
        if !straight || at.iter().any(|p| self.radial(*p).dot(side) < -tol * far.1) {
            return Way::Other;
        }
        let Some([least, most]) = self.shared(self.lies(curve, over), tol) else {
            return Way::Clear;
        };
        // what ends on the axis meets every other there
        let rho = if least > tol { least } else { most };
        let way = self.way(far.0);
        Way::Ruling(if (TAU - way) * rho <= tol { 0.0 } else { way }, rho)
    }

    /// Whether the edge turned by `by` sweeps over a point of `curve`; `None` where it is not
    /// settled.
    fn sweeps(
        &self,
        curve: &Curve,
        over: Extent1d,
        by: f64,
        tol: f64,
        mut charge: impl FnMut() -> Result<(), LocalError>,
    ) -> Result<Option<bool>, LocalError> {
        let mut parts = vec![(over.min(), over.max())];
        for _ in 0..MAX_PIECES {
            let Some((a, b)) = parts.pop() else {
                return Ok(Some(false));
            };
            charge()?;
            let box_ = curve.enclose_over(a, b);
            let c = Point3::new(box_.x.mid(), box_.y.mid(), box_.z.mid());
            // a ball about the box, a little over it for the rounding
            let ball = Vec3::from([box_.x, box_.y, box_.z].map(|i| i.hi - i.lo)).length()
                * (0.5 + 1e-12)
                + 1e-12 * (1.0 + (c - self.base).length());
            let rho = self.radial(c).length();
            if let Some(by) = self.spread(c, ball)
                && self.off(self.place(c), by, tol)
            {
                continue;
            }
            if rho > ball {
                let (way, wide) = (self.way(c), fmath::asin(ball / rho));
                if way - wide > by + tol / (rho - ball) && way + wide < TAU {
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            let p = curve.point(m);
            if self.radial(p).length() > tol
                && self.way(p) <= by
                && !self.off(self.place(p), 0.0, tol)
            {
                return Ok(Some(true));
            }
            if ball <= tol || !(a < m && m < b) {
                return Ok(None);
            }
            parts.push((m, b));
            parts.push((a, m));
        }
        Ok(parts.is_empty().then_some(false))
    }
}

/// One step of a walk: the stop asked, `work` paid.
fn step(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(work).map_err(CurveError::Exhausted)?)
}

/// What enclosing a part of `curve` costs: a net's points, each its degree and one times.
fn enclosing(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(n) => u64::try_from(n.points().len() * (n.degree() + 1)).unwrap_or(u64::MAX),
        _ => 1,
    }
}

/// The faces on one surface joined across the edges they share.
struct Joined {
    faces: BTreeSet<FaceId>,
    /// Their edges, ascending.
    edges: Vec<EdgeId>,
}

/// The faces of `body` on the surface of `f` joined to it across the edges they share.
fn joined(body: &Brep, f: FaceId, budget: &mut Budget, stop: &Stop) -> Result<Joined, LocalError> {
    let first = body.face(f).ok_or_else(|| absent(f.into()))?;
    // every face asked, with whether it is on the surface
    let mut asked: BTreeMap<FaceId, bool> = BTreeMap::from([(f, true)]);
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut queue = vec![f];
    while let Some(g) = queue.pop() {
        let g = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in g.uses() {
            step(1, budget, stop)?;
            let e = u.record().edge;
            if !edges.insert(e) {
                continue;
            }
            let e = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for h in e.fins().map(|x| x.face) {
                step(1, budget, stop)?;
                if asked.contains_key(&h) {
                    continue;
                }
                let other = body.face(h).ok_or_else(|| absent(h.into()))?;
                let same = matches!(
                    (first.bounding_box(), other.bounding_box()),
                    (Some(a), Some(b)) if same_surface(
                        first.surface(),
                        other.surface(),
                        &a.union(b),
                        body.resolution(),
                    )
                );
                asked.insert(h, same);
                if same {
                    queue.push(h);
                }
            }
        }
    }
    Ok(Joined {
        faces: asked
            .into_iter()
            .filter_map(|(f, on)| on.then_some(f))
            .collect(),
        edges: edges.into_iter().collect(),
    })
}

impl Grow<'_, '_> {
    /// Refuses a turned edge of `moved` that would sweep over its own sheet (see the
    /// [module](self)). A sheet of one face on the surface is left to the arcs beside the edge
    /// and to its loops' own check.
    pub(super) fn room_round(
        &mut self,
        moved: &BTreeMap<EdgeId, Moved>,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let (body, tol) = (self.work.body, self.work.tol);
        let turned = |e: EdgeId| moved.get(&e).and_then(|m| m.turn);
        // Read once for all the edges turned on it: the same face, or one of its own on the
        // very same surface, for "the same" within a tolerance is not passed on.
        let mut read: Vec<(FaceId, Joined)> = Vec::new();
        for (&e, m) in moved {
            let (budget, stop) = (&mut *self.work.budget, self.work.stop);
            step(1, budget, stop)?;
            let Some(turn) = m.turn else { continue };
            let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
            let mut known = None;
            for (k, (f, sheet)) in read.iter().enumerate() {
                step(1, budget, stop)?;
                if sheet.faces.contains(&m.face) && surface(*f) == surface(m.face) {
                    known = Some(k);
                    break;
                }
            }
            let known = if let Some(k) = known {
                k
            } else {
                read.push((m.face, joined(body, m.face, budget, stop)?));
                read.len() - 1
            };
            let Some((_, sheet)) = read.get(known) else {
                continue;
            };
            if sheet.faces.len() < 2 {
                continue;
            }
            let own = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = own.shape() else {
                continue;
            };
            let s = self.work.surface_of(m.face)?;
            let round = Round::of(s, &turn, curve, *interval).ok_or(ExtendUnsupported::Curve(e))?;
            for &n in &sheet.edges {
                step(1, &mut *self.work.budget, self.work.stop)?;
                if n == e {
                    continue;
                }
                let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                match round.meets(curve, *interval, tol) {
                    Way::Clear => {}
                    Way::Ruling(way, rho) => {
                        // One turned the other way comes to meet this one.
                        let theirs = turned(n)
                            .filter(|t| t.by * turn.by * t.axis.dot(turn.axis) < 0.0)
                            .map_or(0.0, |t| t.by.abs());
                        if (way - theirs - turn.by.abs()) * rho <= tol {
                            return Err(ExtendRefusal::Wraps(e).into());
                        }
                    }
                    // the turned edge's own neighbour runs on to it
                    Way::Other if own.ends().iter().any(|v| edge.ends().contains(v)) => {}
                    Way::Other => {
                        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
                        let work = enclosing(curve);
                        let swept = round.sweeps(curve, *interval, turn.by.abs(), tol, || {
                            step(work, budget, stop)
                        })?;
                        match swept {
                            Some(true) => return Err(ExtendRefusal::Wraps(e).into()),
                            Some(false) => {}
                            None if proofs == Proofs::Prove => {
                                return Err(ExtendUnsupported::RunBackUndecided(m.face).into());
                            }
                            None => self.owed.push(Owing {
                                owed: Owed::RunsBack,
                                at: Some(m.face.into()),
                                basis: Basis::Sampled {
                                    owed: Owed::RunsBack,
                                },
                            }),
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn round(along: Along) -> Round {
        Round {
            base: Point3::ORIGIN,
            axis: Vec3::new(0.0, 0.0, 1.0),
            from: Vec3::new(1.0, 0.0, 0.0),
            out: Vec3::new(0.0, 1.0, 0.0),
            along,
            low: 0.0,
            high: 0.0,
        }
    }

    /// The least and the greatest radius over a length of a ring's tube of 10 and 2 and of a ball
    /// of 10: at the ends, or at the inside, the outside or the equator where one is between.
    #[test]
    fn the_radii_are_over_all_that_is_shared() {
        let ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let near = |got: [f64; 2], want: [f64; 2]| {
            let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
            assert!(off < 1e-12, "{got:?} {want:?}");
        };
        let at = |a: f64| 2.0 * a * PI;
        near(ring.radii(at(0.0), at(4.0 / 3.0)), [8.0, 12.0]);
        near(
            ring.radii(at(0.5), at(0.75)),
            [10.0 + 2.0 * fmath::cos(0.75 * PI), 10.0],
        );
        near(
            ring.radii(at(-1.25), at(-0.75)),
            [8.0, 10.0 + 2.0 * fmath::cos(0.75 * PI)],
        );
        near(ring.radii(at(1.5), at(2.5)), [10.0, 12.0]);
        let ball = round(Along::Meridian(10.0));
        near(ball.radii(-5.0, 2.0), [10.0 * fmath::cos(0.5), 10.0]);
    }

    /// Over the tube's cut both parts shared count, the inside in the far one too.
    #[test]
    fn a_length_over_the_tubes_cut_is_shared_twice() {
        let mut ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let at = |a: f64| 2.0 * a * PI;
        [ring.low, ring.high] = [at(0.1), at(1.9)];
        // from 1.8 on over the cut to 2.2: 1.8 to 1.9 and 0.1 to 0.2
        let got = ring.shared([at(1.8), at(2.2)], 1e-5).unwrap();
        assert!((got[0] - (10.0 + 2.0 * fmath::cos(0.2 * PI))).abs() < 1e-12);
        assert!((got[1] - (10.0 + 2.0 * fmath::cos(0.1 * PI))).abs() < 1e-12);
        assert!(ring.shared([at(1.95), at(2.05)], 1e-5).is_none());
    }
}
