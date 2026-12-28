// Written for solidcorex. Apache-2.0.
//! The arcs a new circular edge stands for, read whole from the two runs it replaces, in however
//! many pieces their edges are (row `PF10718`).

use std::f64::consts::TAU;

use scx_brep::{EdgeShape, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};

use super::{Bound, Run, Work, absent, bound_use};
use crate::LocalError;

/// One edge of a run, as the run goes over it.
struct Piece<'a> {
    curve: &'a Curve,
    interval: Extent1d,
    sense: Sense,
    ends: [Point3; 2],
}

/// The middles of the arcs that a new circular edge `c` stands for, one from each of the two runs
/// it replaces, where both lie on the same side of the axis. The new edge's ends are given as the
/// first run goes; the second goes the other way. `None` where a run is no such arc
/// ([`middle`]).
///
/// One unit for each edge of a run before it is read, and one for each piece of its arc gone over
/// for the middle, each after a look at the stop.
pub(super) fn replaced(
    work: &mut Work<'_, '_>,
    [r, o]: [&Run; 2],
    c: &Curve,
    [from, to]: [Point3; 2],
) -> Result<Option<[Point3; 2]>, LocalError> {
    let Curve::Circle(c) = c else {
        return Ok(None);
    };
    let Some(a) = of_run(work, r, c, [from, to])? else {
        return Ok(None);
    };
    let Some(b) = of_run(work, o, c, [to, from])? else {
        return Ok(None);
    };
    Ok((out_from(c, a).dot(out_from(c, b)) > 0.0).then_some([a, b]))
}

/// [`middle`] of the edges of `r`.
fn of_run(
    work: &mut Work<'_, '_>,
    r: &Run,
    c: &Circle,
    ends: [Point3; 2],
) -> Result<Option<Point3>, LocalError> {
    let (body, tol) = (work.body, work.tol);
    let place = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mut read = |b: &Bound| {
        let used = bound_use(body, b)?;
        let edge = body
            .edge(used.edge)
            .ok_or_else(|| absent(used.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        Ok(Some(Piece {
            curve,
            interval: *interval,
            sense: used.sense,
            ends: [place(b.from)?, place(b.to)?],
        }))
    };
    let mut pay = || crate::room::pay(1, work.budget, work.stop);
    middle(c, tol, ends, &r.bounds, &mut read, &mut pay)
}

/// How far apart the circles of a run are: the box of their centres and the range of their radii.
/// It is the same whichever circle comes first.
#[derive(Clone, Copy)]
struct Spread {
    centres: [Point3; 2],
    radii: [f64; 2],
}

impl Spread {
    fn of(k: &Circle) -> Self {
        Self {
            centres: [k.frame().origin(); 2],
            radii: [k.radius().mm(); 2],
        }
    }

    fn with(self, k: &Circle) -> Self {
        let ([lo, hi], p) = (self.centres, k.frame().origin());
        let ([least, most], r) = (self.radii, k.radius().mm());
        Self {
            centres: [
                Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            ],
            radii: [least.min(r), most.max(r)],
        }
    }

    /// Whether any two of the circles have one centre and one radius within `tol`.
    fn within(&self, tol: f64) -> bool {
        let ([lo, hi], [least, most]) = (self.centres, self.radii);
        lo.distance(hi) <= tol && most - least <= tol
    }
}

/// From the axis of `c` to `p`, square to the axis.
fn out_from(c: &Circle, p: Point3) -> Vec3 {
    let (d, z) = (p - c.frame().origin(), c.frame().z().as_vec());
    d - z * d.dot(z)
}

/// The middle of the arc that a run goes along, by its angle: one arc about the axis of `c`, in any
/// number of pieces, with at most straight feet before and after it, also in any number (the stops
/// of a chamfer on an arc have them). Every piece lies square to the axis, all have one centre and
/// one radius, and all go round the axis the same way. Each foot stays within a quarter turn of the
/// end of the new edge it leads to, so the arc and the new edge turn about the axis the same way,
/// with middles less than a quarter turn apart.
///
/// `None` where the run is anything else. Each of `run` is paid for before `read` looks it up.
fn middle<'a, B>(
    c: &Circle,
    tol: f64,
    [first, last]: [Point3; 2],
    run: &[B],
    read: &mut dyn FnMut(&B) -> Result<Option<Piece<'a>>, LocalError>,
    pay: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<Option<Point3>, LocalError> {
    let beside = |p: Point3, end: Point3| out_from(c, p).dot(out_from(c, end)) > 0.0;
    let z = c.frame().z().as_vec();
    let mut on: Option<(Spread, bool)> = None;
    let mut arc: Vec<(&Circle, Extent1d, Sense)> = Vec::new();
    let mut whole = 0.0;
    let mut past = false;
    let mut end = None;
    for b in run {
        pay()?;
        let Some(Piece {
            curve,
            interval,
            sense,
            ends: [from, to],
        }) = read(b)?
        else {
            return Ok(None);
        };
        if end.is_none() && !beside(from, first) {
            return Ok(None);
        }
        end = Some(to);
        match curve {
            // A foot is straight, so it stays where its two ends do.
            Curve::Line(_) => {
                past = !arc.is_empty();
                let end = if past { last } else { first };
                if !beside(from, end) || !beside(to, end) {
                    return Ok(None);
                }
            }
            Curve::Circle(k) if !past => {
                let (at, up) = (k.frame().origin(), k.frame().z().as_vec());
                if out_from(c, at).length() > tol || up.cross(z).length() * k.radius().mm() > tol {
                    return Ok(None);
                }
                let left = (up.dot(z) > 0.0) == (k.sense() == sense);
                let (spread, way) =
                    on.map_or_else(|| (Spread::of(k), left), |(s, way)| (s.with(k), way));
                if way != left || !spread.within(tol) {
                    return Ok(None);
                }
                on = Some((spread, way));
                whole += interval.length();
                arc.push((k, interval, sense));
            }
            _ => return Ok(None),
        }
    }
    if !end.is_some_and(|p| beside(p, last)) {
        return Ok(None);
    }
    if let [(k, i, _)] = arc[..] {
        return Ok(Some(k.point(i.mid())));
    }
    // All of one radius, so the middle by angle is the middle by length.
    if whole >= TAU {
        return Ok(None);
    }
    let mut rest = 0.5 * whole;
    for (k, i, sense) in arc {
        pay()?;
        if rest <= i.length() {
            let at = match sense {
                Sense::Forward => i.min() + rest,
                Sense::Reversed => i.max() - rest,
            };
            return Ok(Some(k.point(at)));
        }
        rest -= i.length();
    }
    Ok(None)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::fmath::acos;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    const TOL: f64 = 1e-8;

    /// An edge that a run goes over: a circle, its angles in degrees as the run meets them, and
    /// whether the edge itself runs that way.
    type Bow = (Circle, [f64; 2], Sense);

    fn circle(z: Vec3, x: Vec3, sense: Sense) -> Circle {
        let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
        Circle::new(frame, Length::from_mm(1.0), sense).unwrap()
    }

    /// [`middle`] of `bows`, and how many of them were read.
    fn read(
        ends: [Point3; 2],
        bows: &[Bow],
        pay: &mut dyn FnMut() -> Result<(), LocalError>,
    ) -> (Result<Option<Point3>, LocalError>, u64) {
        let new = circle(Vec3::Z, Vec3::X, Sense::Forward);
        let curves: Vec<_> = bows.iter().map(|(k, ..)| Curve::Circle(*k)).collect();
        let run: Vec<_> = bows.iter().zip(&curves).collect();
        let mut reads = 0;
        let got = middle(
            &new,
            TOL,
            ends,
            &run,
            &mut |((k, on, sense), curve)| {
                reads += 1;
                let [a, b] = on.map(f64::to_radians);
                assert_eq!(a < b, *sense == Sense::Forward);
                Ok(Some(Piece {
                    curve,
                    interval: Extent1d::new(a.min(b), a.max(b)).unwrap(),
                    sense: *sense,
                    ends: [k.point(a), k.point(b)],
                }))
            },
            pay,
        );
        (got, reads)
    }

    fn free(ends: [Point3; 2], bows: &[Bow]) -> Option<Point3> {
        read(ends, bows, &mut || Ok(())).0.unwrap()
    }

    fn at(deg: f64) -> Point3 {
        circle(Vec3::Z, Vec3::X, Sense::Forward).point(deg.to_radians())
    }

    fn near(p: Option<Point3>, q: Point3) -> bool {
        p.is_some_and(|p| p.distance(q) < 1e-12)
    }

    /// Great circles of one ball have one centre and one radius: a piece that leaves the arc's
    /// plane is none of it, first or last.
    #[test]
    fn a_piece_on_another_plane_is_no_part_of_the_arc() {
        let flat = circle(Vec3::Z, Vec3::X, Sense::Forward);
        // From +X up towards +Z.
        let up = circle(-Vec3::Y, Vec3::X, Sense::Forward);
        let there: [Bow; 2] = [
            (flat, [-60.0, 0.0], Sense::Forward),
            (up, [0.0, 60.0], Sense::Forward),
        ];
        let back: [Bow; 2] = [
            (up, [60.0, 0.0], Sense::Reversed),
            (flat, [0.0, -60.0], Sense::Reversed),
        ];
        assert_eq!(free([at(-60.0), at(0.0)], &there), None);
        assert_eq!(free([at(0.0), at(-60.0)], &back), None);
        // Each alone, for the ends it has.
        assert!(near(free([at(-60.0), at(0.0)], &there[..1]), at(-30.0)));
        assert_eq!(free([at(0.0), at(0.0)], &there[1..]), None);
    }

    /// Three circles, the first in the middle: the other two are farther from each other than from
    /// it, so what counts is the farthest two, and the run says the same both ways.
    #[test]
    fn the_first_circle_does_not_decide() {
        let unit = |x: f64, r: f64| {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let turn = |k: Circle, a: f64, b: f64| -> Bow {
            (k, [a.to_degrees(), b.to_degrees()], Sense::Forward)
        };
        for (part, one) in [(0.75, false), (0.4, true)] {
            let d = part * TOL;
            // Each piece ends where the next circle crosses its own.
            let apart = [
                turn(unit(0.0, 1.0), 0.0, acos(0.5 * d)),
                turn(unit(d, 1.0), acos(-0.5 * d), TAU - acos(-d)),
                turn(unit(-d, 1.0), TAU - acos(d), 330_f64.to_radians()),
            ];
            let sized = [
                turn(unit(0.0, 1.0), 0.0, 1.5),
                turn(unit(0.0, 1.0 + d), 1.5, 4.5),
                turn(unit(0.0, 1.0 - d), 4.5, 330_f64.to_radians()),
            ];
            for there in [apart, sized] {
                let back: Vec<Bow> = there
                    .iter()
                    .rev()
                    .map(|&(k, [a, b], _)| (k, [b, a], Sense::Reversed))
                    .collect();
                for got in [
                    free([at(0.0), at(330.0)], &there),
                    free([at(330.0), at(0.0)], &back),
                ] {
                    assert_eq!(got.is_some(), one, "{part}");
                    assert!(got.is_none_or(|p| p.distance(at(165.0)) < 2.0 * TOL));
                }
            }
        }
    }

    /// The middle is the arc's, whatever the pieces, the way each edge runs, the side its circle's
    /// axis points to and the sense of its circle. A piece that goes back is no part of it.
    #[test]
    fn the_middle_is_the_same_for_every_division() {
        let up = |s| circle(Vec3::Z, Vec3::X, s);
        let down = |s| circle(-Vec3::Z, Vec3::X, s);
        // The four ways to say a circle, each with the sign of its angle about +Z.
        let (f, r) = (Sense::Forward, Sense::Reversed);
        let kinds = [(up(f), 1.0), (up(r), -1.0), (down(f), -1.0), (down(r), 1.0)];
        let bow = |(k, sign): (Circle, f64), a: f64, b: f64| -> Bow {
            let on = [sign * a, sign * b];
            (k, on, if on[0] < on[1] { f } else { r })
        };
        for (lo, hi) in [(10.0, 100.0), (-120.0, 120.0)] {
            let mid = at(0.5 * (lo + hi));
            let cuts: [&[f64]; 4] = [&[], &[0.01], &[0.4, 0.9], &[0.1, 0.2, 0.3, 0.99]];
            for cut in cuts {
                let mut stations = vec![lo];
                stations.extend(cut.iter().map(|t| lo + t * (hi - lo)));
                stations.push(hi);
                for shift in 0..4 {
                    let kind = |i: usize| kinds[(i + shift) % 4];
                    let mut there: Vec<Bow> = stations
                        .windows(2)
                        .enumerate()
                        .map(|(i, w)| bow(kind(i), w[0], w[1]))
                        .collect();
                    assert!(near(free([at(lo), at(hi)], &there), mid), "{cut:?} {shift}");
                    let back: Vec<Bow> = stations
                        .windows(2)
                        .enumerate()
                        .map(|(i, w)| bow(kind(i), w[1], w[0]))
                        .rev()
                        .collect();
                    assert!(near(free([at(hi), at(lo)], &back), mid), "{cut:?} {shift}");
                    there.push(bow(kind(0), hi, hi - 5.0));
                    assert_eq!(free([at(lo), at(hi)], &there), None);
                }
            }
        }
    }

    /// Every piece is paid for before it is read, and again on the way to the middle: a short grant or
    /// a stop ends the reading there, also where the last piece turns the arc down.
    #[test]
    fn a_long_division_is_paid_for_piece_by_piece() {
        const PIECES: u32 = 1000;
        let flat = circle(Vec3::Z, Vec3::X, Sense::Forward);
        let step = |k: u32| 100.0 * f64::from(k) / f64::from(PIECES);
        let arc: Vec<Bow> = (0..PIECES)
            .map(|k| (flat, [step(k), step(k + 1)], Sense::Forward))
            .collect();
        let mut turned = arc.clone();
        turned.push((
            circle(Vec3::Y, Vec3::Z, Sense::Forward),
            [0.0, 1.0],
            Sense::Forward,
        ));
        let ends = [at(0.0), at(100.0)];
        let paid = |bows: &[Bow], grant: u64, stop_at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut asked = 0;
            let (got, reads) = read(ends, bows, &mut || {
                asked += 1;
                if Some(asked) == stop_at {
                    stop.set();
                }
                crate::room::pay(1, &mut budget, &stop)
            });
            (got.map_err(|e| e.kind()), asked, reads)
        };
        let all = u64::from(PIECES);
        for (bows, least, most) in [
            // Half of the pieces lie before the middle.
            (&arc, all + all / 2, all + all / 2 + 1),
            (&turned, all + 1, all + 1),
        ] {
            let (got, asked, reads) = paid(bows, u64::MAX, None);
            assert_eq!(reads, bows.len() as u64);
            assert_eq!(got.unwrap().is_some(), bows.len() == arc.len());
            assert!((least..=most).contains(&asked), "{asked}");
            assert!(paid(bows, asked, None).0.is_ok());
            for short in [0, 1, all / 2, all, asked - 1] {
                let reads = short.min(bows.len() as u64);
                let end = (Err(ErrorKind::Exhausted), short + 1, reads);
                assert_eq!(paid(bows, short, None), end);
                let end = (Err(ErrorKind::Cancelled), short + 1, reads);
                assert_eq!(paid(bows, u64::MAX, Some(short + 1)), end);
            }
        }
    }
}
