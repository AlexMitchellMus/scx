// Written for solidcorex. Apache-2.0.
//! Whether an area that is turned meets its axis at a point, or only comes nearer to it than the
//! document tells apart.
//!
//! The constructor makes one point of both, and joining the area's curves moves an end by as much, so
//! the body and the region say nothing of it. What does is a *witness*: numbers the file itself
//! writes. That is the point of a trim or of a vertex, a point of a polyline or a spline that is on
//! the curve, and a circle's centre with its radius. A point that is only computed, from a parameter or by
//! a replica's operator, is none.
//!
//! - **Differences first.** A witness less the axis's point is exact, coordinate by coordinate, and
//!   only then taken along the direction away from the axis. Where the part stands along its axis
//!   or across its plane has no share in it.
//! - **A touch is proved** where that is zero, or no more than the last digits of those same
//!   numbers can make it ([`Axis::digits`]), where these numbers are rounded apart from one another: of a
//!   part that stands turned, in a unit that is scaled to millimetres, and of a circle's centre
//!   against its radius. Those digits are no more than [`FINEST`] of the document's zone then: far enough
//!   out they are, and a touch there is not known to be one.
//! - **The price** is that a hole of up to twice that, two millionths of the zone, may be read as a touch
//!   by one of those three, and not by a polyline of a part that stands straight, in millimetres.
//! - **All else is refused,** a place without a witness too. What the file says of its own accuracy is not
//!   asked: that may tell why a hole is there, and not that there is none.

use std::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{UNIT, gamma};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::CurveRegion;

use crate::curves::CurvePiece;
use crate::import::BuildError;
use crate::solids::area::Area;

/// The most of the document's zone that the last digits of a witness may be, for it to prove a touch.
const FINEST: f64 = 1e-6;
/// How far (radians) past an end of an arc its point nearest the axis is still taken for one of it:
/// the end is no farther from the axis than that by the square of this, half the radius times.
const PAST: f64 = 1e-8;

/// How an area lies to its axis at one place, or a witness of it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Touch {
    /// It is on the axis, as the file writes it.
    Proved,
    /// It is not known to be: it is this far (mm) from it, where that is known.
    Open(Option<f64>),
}

/// The witnesses of an area that are near its axis.
#[derive(Debug)]
pub(super) struct Near {
    /// Each with its height.
    witnesses: Vec<(Touch, f64)>,
    zone: f64,
}

impl Near {
    /// Those of `pieces`, the curves round the area turned about `axis`; each is a unit of `work`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] past the budget, and [`BuildError::Cancelled`] once `stop` is set.
    pub(super) fn of(
        pieces: &[CurvePiece],
        axis: &Axis,
        (work, stop): (&mut Budget, &Stop),
    ) -> Result<Self, BuildError> {
        let mut witnesses = Vec::new();
        for piece in pieces {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let count = witnesses.len();
            axis.witnesses(piece, &mut witnesses);
            let more = witnesses.len() - count;
            work.charge(more as u64 + 1)
                .map_err(BuildError::Exhausted)?;
        }
        Ok(Self {
            witnesses,
            zone: axis.zone,
        })
    }

    /// How the area lies to the axis at `height`, where the body it is turned to touches itself: a
    /// witness there proves the touch, and none there may be beside the axis. All are there that may have
    /// been brought to that point, by the zone along the axis.
    ///
    /// # Errors
    ///
    /// As [`of`](Self::of): each witness is a unit of `work` here too.
    pub(super) fn at(&self, height: f64, work: &mut Budget) -> Result<Touch, BuildError> {
        work.charge(self.witnesses.len() as u64)
            .map_err(BuildError::Exhausted)?;
        let (mut proved, mut hole) = (false, None::<f64>);
        for (touch, _) in self
            .witnesses
            .iter()
            .filter(|(_, at)| (at - height).abs() <= self.zone)
        {
            match touch {
                Touch::Proved => proved = true,
                Touch::Open(Some(by)) => hole = Some(hole.unwrap_or(f64::INFINITY).min(*by)),
                Touch::Open(None) => {}
            }
        }
        Ok(if proved && hole.is_none() {
            Touch::Proved
        } else {
            Touch::Open(hole)
        })
    }
}

/// The axis an area is turned about.
#[derive(Clone, Copy, Debug)]
pub(super) struct Axis {
    /// Its point, as the file writes it.
    at: Point3,
    /// Square to it in the area's plane, to the side the area is on.
    out: Vec3,
    /// Along it.
    up: Vec3,
    /// Whether `out` is along a coordinate: no number is added to another then.
    straight: bool,
    /// Whether the file's lengths are scaled to millimetres.
    scaled: bool,
    zone: f64,
}

impl Axis {
    /// That of `area`, made into `region`, at a document's `zone` (mm).
    pub(super) fn new(area: &Area, region: &CurveRegion, scaled: bool, zone: f64) -> Self {
        Self::along(
            area.axis,
            area.frame.x().as_vec() * side(region),
            area.frame.y().as_vec(),
            scaled,
            zone,
        )
    }

    fn along(at: Point3, out: Vec3, up: Vec3, scaled: bool, zone: f64) -> Self {
        let none = out.to_array().iter().filter(|c| **c == 0.0).count();
        Self {
            at,
            out,
            up,
            straight: none == 2,
            scaled,
            zone,
        }
    }

    /// Adds to `to` what `piece` tells of the places at which an area it bounds can meet the axis alone.
    /// At any other at which a curve comes near it and leaves again the constructor refuses the area, or
    /// the body has no point that it touches itself in.
    fn witnesses(&self, piece: &CurvePiece, to: &mut Vec<(Touch, f64)>) {
        let (range, written) = (piece.range, piece.written);
        let ends = piece.ends();
        for (k, p) in written.ends.into_iter().enumerate() {
            let (Some(p), Some(&on), Some(&other)) = (p, ends.get(k), ends.get(1 - k)) else {
                continue;
            };
            if self.is_at(p, on, (p - other).length()) {
                self.tell(p, None, to);
            }
        }
        if !written.curve {
            return;
        }
        match &piece.curve {
            Curve::Nurbs(n) => {
                let (knots, degree) = (n.knot_vector().knots(), n.knot_vector().degree());
                for (i, p) in n.points().iter().enumerate() {
                    // A point of the curve itself: as many knots as its degree are one.
                    let (Some(&a), Some(&b)) = (knots.get(i + 1), knots.get(i + degree)) else {
                        continue;
                    };
                    if a == b && range.min() <= a && a <= range.max() {
                        self.tell(Point3::from_array(*p), None, to);
                    }
                }
            }
            Curve::Circle(c) if self.comes_by(c, range) => {
                self.tell(c.frame().origin(), Some(c), to);
            }
            _ => {}
        }
    }

    /// Whether the end `p` a piece is written to have is the end `on` it has, but for what putting
    /// it there rounds; the piece is `size` across.
    fn is_at(&self, p: Point3, on: Point3, size: f64) -> bool {
        let (p, on) = (p.to_array(), on.to_array());
        p.iter()
            .zip(on)
            .all(|(a, b)| (a - b).abs() <= gamma(16) * (a.abs() + size) + FINEST * self.zone)
    }

    /// Adds what the point `p` tells, or the circle `round` it, if it is near the axis.
    fn tell(&self, p: Point3, round: Option<&Circle>, to: &mut Vec<(Touch, f64)>) {
        let (touch, off) = self.touch(p, round);
        // The zone twice: by it an end is moved to the one it is joined to, and that to the axis.
        if off.abs() <= 2.0 * self.zone {
            to.push((touch, (p - self.at).dot(self.up)));
        }
    }

    /// How `p` lies to the axis, or the point of the circle `round` it that is nearest; and how far
    /// from it.
    fn touch(&self, p: Point3, round: Option<&Circle>) -> (Touch, f64) {
        let (a, o, out) = (p.to_array(), self.at.to_array(), self.out.to_array());
        let mut off = Expansion::default();
        let mut same = true;
        for ((a, o), out) in a.iter().zip(o).zip(out) {
            let less = Expansion::difference(*a, o);
            same &= less.sign() == 0;
            off = off.add(&less.mul(&Expansion::of(out)));
        }
        if let Some(c) = round {
            // One that leans out of the plane reaches less far.
            let (r, lean) = (c.radius().mm(), c.frame().z().as_vec().dot(self.out));
            let less = 0.5 * r * lean * lean;
            off = off.sub(&Expansion::of(r)).add(&Expansion::of(less));
        }
        let by = off.enclosure().mid();
        // One number of the file against one other: they are one, or not.
        let plain = self.straight && !self.scaled && round.is_none();
        let digits = if plain { 0.0 } else { self.digits(p, round) };
        let exact = !self.scaled
            && if self.straight {
                off.sign() == 0
            } else {
                round.is_none() && same
            };
        let known = exact || (by.abs() <= digits && digits <= FINEST * self.zone);
        let touch = if known {
            Touch::Proved
        } else {
            Touch::Open((by > digits).then_some(by))
        };
        (touch, by)
    }

    /// The most (mm) that the last digits of the numbers of `p`, of the circle `round` it and of the
    /// axis's point can put `p` out: half of one each, or all where it is scaled as well. Of the turned
    /// direction, what a few operations on it round.
    fn digits(&self, p: Point3, round: Option<&Circle>) -> f64 {
        let half = |x: f64| {
            let last = if x == 0.0 {
                0.0
            } else {
                x.abs().next_up() - x.abs()
            };
            if self.scaled { last } else { 0.5 * last }
        };
        let (a, o, out) = (p.to_array(), self.at.to_array(), self.out.to_array());
        let of = a.iter().zip(o).zip(out);
        let mut all: f64 = of
            .map(|((a, o), out)| out.abs() * (half(*a) + half(o)))
            .sum();
        if let Some(c) = round {
            all += half(c.radius().mm());
        }
        if !self.straight {
            all += 8.0 * UNIT * (p - self.at).length();
        }
        all
    }

    /// Whether the point of `c` nearest the axis is one of `range`.
    fn comes_by(&self, c: &Circle, range: Extent1d) -> bool {
        let f = c.frame();
        let towards = |d: Vec3| -d.dot(self.out);
        let angle = atan2(towards(f.y().as_vec()), towards(f.x().as_vec())) * c.sense().sign();
        let (lo, hi) = (range.min() - PAST, range.max() + PAST);
        angle + ((lo - angle) / TAU).ceil() * TAU <= hi
    }
}

/// The side of the axis the area is on: that of the point farthest from it.
fn side(region: &CurveRegion) -> f64 {
    let ends = region.region.outer().segments().iter().flat_map(|s| {
        let of = s.bounds().map(|b| [b.min().x, b.max().x]);
        of.unwrap_or_else(|| [s.start().x, s.end().x])
    });
    let farthest = ends.fold(0.0_f64, |a, b| if b.abs() > a.abs() { b } else { a });
    if farthest < 0.0 { -1.0 } else { 1.0 }
}

#[cfg(test)]
mod tests {
    use scx_num::error::ErrorKind;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    const ZONE: f64 = 1e-5;

    /// A place is a touch where a witness there proves it and none is beside the axis.
    #[test]
    fn a_touch_has_a_witness() {
        let at = |of: &[(Touch, f64)]| {
            let near = Near {
                witnesses: of.to_vec(),
                zone: ZONE,
            };
            near.at(3.0, &mut Budget::unlimited()).unwrap()
        };
        let (yes, hole, none) = (Touch::Proved, Touch::Open(Some(1e-7)), Touch::Open(None));
        assert_eq!(at(&[]), none);
        assert_eq!(at(&[(none, 3.0)]), none);
        assert_eq!(at(&[(yes, 3.0), (none, 3.0), (hole, 3.1)]), yes);
        assert_eq!(at(&[(yes, 3.1)]), none);
        assert_eq!(at(&[(yes, 3.0), (hole, 3.0)]), hole);
        let both = [(Touch::Open(Some(5e-6)), 3.0), (hole, 3.0)];
        assert_eq!(at(&both), hole);
        // Each is a unit of the work.
        let near = Near {
            witnesses: both.to_vec(),
            zone: ZONE,
        };
        let why = near.at(3.0, &mut Budget::new(1)).unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Exhausted);
    }

    /// The axis along y at `at`, or one that leans, the area to its right.
    fn axis(at: Point3, turned: bool, scaled: bool, zone: f64) -> Axis {
        let (out, up) = if turned {
            let third = |x: f64, y: f64, z: f64| Vec3::new(x / 3.0, y / 3.0, z / 3.0);
            (third(2.0, 1.0, -2.0), third(-2.0, 2.0, -1.0))
        } else {
            (Vec3::X, Vec3::Y)
        };
        Axis::along(at, out, up, scaled, zone)
    }

    fn circle(at: Point3, radius: f64) -> Circle {
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()
    }

    /// The last digits of a body's numbers are far below what may be taken for a touch: a seventh of it a
    /// metre from the origin in every coordinate and as large, a fifth where they are scaled.
    #[test]
    fn a_body_near_the_origin_has_digits_to_spare() {
        for (turned, scaled, most) in [
            (false, false, 0.14),
            (true, false, 0.14),
            (false, true, 0.2),
            (true, true, 0.2),
        ] {
            let at = |c: f64| Point3::new(c, c, c);
            let of = axis(at(999.9), turned, scaled, ZONE);
            let c = circle(at(424.7), 995.9);
            let digits = of.digits(at(424.7), Some(&c));
            assert!(digits <= most * FINEST * ZONE, "{digits:e}");
        }
    }

    /// Decimals that are not one another's difference to the last digit, as they are read: a touch by a
    /// circle, as closely as the document's zone lets it be, and a hole where the radius is a little less.
    #[test]
    fn a_circle_in_decimals() {
        let (o, at) = (Point3::new(90.1, 0.0, 0.0), Point3::new(100.1, 7.0, 0.0));
        let touch = |radius: f64, zone: f64| {
            let c = circle(at, radius);
            axis(o, false, false, zone).touch(at, Some(&c)).0
        };
        assert_ne!(100.1 - 90.1, 10.0);
        assert_eq!(touch(10.0, ZONE), Touch::Proved);
        assert_eq!(touch(10.0, 1e-3 * ZONE), Touch::Open(None));
        let Touch::Open(Some(hole)) = touch(10.0 - 1e-10, ZONE) else {
            panic!("a hole");
        };
        assert!((hole - 1e-10).abs() < 1e-13, "{hole:e}");
    }

    /// A point against the axis's: one number each, so nothing is let pass, however near.
    #[test]
    fn a_point_is_on_the_axis_or_not() {
        let o = Point3::new(0.1, 1e6, 1e6);
        let of = axis(o, false, false, ZONE);
        let at = |x: f64| of.touch(Point3::new(x, 5.0, 1e6), None).0;
        assert_eq!(at(0.1), Touch::Proved);
        assert!(matches!(at(0.1f64.next_up()), Touch::Open(Some(_))));
        assert_eq!(at(0.1f64.next_down()), Touch::Open(None));
    }
}
