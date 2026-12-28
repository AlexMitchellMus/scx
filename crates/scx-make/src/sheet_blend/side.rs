// Written for solidcorex. Apache-2.0.
//! The side a blend square to its chain leaves the chain on: out of the support faces or back
//! over them, one side for the whole chain ([`Walk::leaves_outward`]).
//!
//! The side is a sum over the chain's pieces of the way out of the face, `tangent x normal`,
//! each as long as the piece. A piece stands for its part of the chain by its chord and by one
//! normal, so neither may turn much over it. Even steps of the parameter do not keep to that:
//! uneven knots put most of a rim into one of them. The pieces are cut at the edge's knots, then
//! halved until the edge's tangents and the face's normals over each keep within [`TURN`] of one
//! direction, both by their proved cones ([`Curve::tangent_cone`], [`Surface::normal_cone_over`]).
//!
//! **What is sampled.** The sum itself, with that turn a piece; and the pieces no cone settles,
//! each read at its middle: one across less than [`LEAST`] of the chain (at a cusp, a crease or
//! an apex), what is left of an edge after [`MOST`] halvings, and, on a surface kind with no
//! enclosure of its normal, one whose normals at its ends and middle agree. The side is a choice
//! between two blends that are both right on their own terms, so a sum near the edge of
//! [`EVEN`]'s tie proves nothing false: it says which of the two is built.

use std::collections::VecDeque;

use scx_brep::{Brep, Face, FaceId, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, SurfaceError};

use super::error::SheetBlendError;
use super::frames::{Run, Station, Walk};

/// How far a chain's parts that face one way and those that face the other can differ, as a part
/// of them all, and still cancel out: the chain then faces both ways alike. A round rim that runs
/// all but round (past about 330 degrees) is so left as the whole ring is, and not over its face
/// for the sake of its gap.
const EVEN: f64 = 0.15;

/// The angle off a chain (radians) that is only rounding: a direction no further to one side runs
/// along the chain.
const LEVEL: f64 = 1e-9;

/// The most the edge's tangents and the face's normals over a piece turn from one direction
/// (radians): a sixteenth of a circle keeps within 0.2.
const TURN: f64 = 0.3;

/// The part of the chain's length a piece may lie across and be read at its middle, however it
/// turns.
const LEAST: f64 = 1e-6;

/// The most halvings of one edge's pieces, for each of its knot spans and beside those.
const MOST: [usize; 2] = [16, 1024];

/// The halvings of a knot span before the normals are read at points, where they have no cone.
const SAMPLED: u32 = 4;

/// A piece of an edge: its parameters, the lesser first, and how often its knot span was halved.
#[derive(Debug, Clone, Copy)]
struct Piece {
    ends: [f64; 2],
    halved: u32,
}

/// An edge and its use of the face it is left by, as its pieces are read.
struct Read<'w> {
    walk: &'w Walk,
    run: usize,
    r: &'w Run,
    f: Face<'w>,
    u: Use<'w>,
    /// Whether the surface's normals have a cone where the edge's middle lies.
    coned: bool,
    /// The size below which a piece is not halved.
    least: f64,
}

impl Walk {
    /// Whether a blend that leaves the chain square to it goes out of the faces `faces` (one a
    /// run; a run without one is passed over), and not back over them: the side that `toward`
    /// lies on along the chain as a whole. One side for all of it: a rim that turns past a
    /// quarter from `toward` still leaves its face the same way there. Out where neither side is
    /// more towards it (a whole ring in a plane, [`EVEN`]).
    ///
    /// The work is charged to `budget` before it is done, and `stop` polled with it: a unit for
    /// each edge, each of its knots, and each piece as it is told, with one for every knot of the
    /// pcurve and patch of the surface under it, and as it is summed.
    pub(super) fn leaves_outward(
        &self,
        body: &Brep,
        faces: &[Option<FaceId>],
        toward: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SheetBlendError> {
        let least = LEAST * self.length();
        let (mut sum, mut size, mut length) = (0.0, 0.0, 0.0);
        for (run, (r, &face)) in self.runs.iter().zip(faces).enumerate() {
            let Some(face) = face else { continue };
            charge(1, budget, stop)?;
            let (f, u) = Self::use_of(body, face, r.edge)?;
            let mut read = Read {
                walk: self,
                run,
                r,
                f,
                u,
                coned: false,
                least,
            };
            for [a, b] in read.pieces(budget, stop)? {
                charge(1, budget, stop)?;
                let on = self.on_use(r, f, u, &station(run, r, 0.5 * (a + b)))?;
                let Some(n) = on.normal() else {
                    continue;
                };
                // `tangent x n` summed over the piece: its chord the way the use runs, whatever
                // the curve's speed
                let chord = r.curve.point(b) - r.curve.point(a);
                let part = (chord * on.sense).cross(n).dot(toward);
                sum += part;
                size += part.abs();
                length += chord.length();
            }
        }
        Ok(sum >= -(EVEN * size).max(LEVEL * length * toward.length()))
    }
}

impl Read<'_> {
    /// The parameters the edge is cut between so that neither it nor the face along it turns past
    /// [`TURN`] over a piece (module docs). In no order.
    fn pieces(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, SheetBlendError> {
        let mut left = spans(self.r, budget, stop)?;
        let middle = 0.5 * (self.r.interval.min() + self.r.interval.max());
        self.coned = self.normals([middle; 2], budget, stop)?.is_some();
        let most = MOST[0] * left.len() + MOST[1];
        let mut out = Vec::with_capacity(left.len());
        let mut halvings = 0;
        // the widest of a span first, so that a budget of halvings is spent evenly
        while let Some(piece) = left.pop_front() {
            charge(1, budget, stop)?;
            let [a, b] = piece.ends;
            let m = 0.5 * (a + b);
            if halvings >= most || !(a < m && m < b) || self.settled(&piece, budget, stop)? {
                out.push(piece.ends);
                continue;
            }
            halvings += 1;
            let halved = piece.halved + 1;
            left.extend([[a, m], [m, b]].map(|ends| Piece { ends, halved }));
        }
        Ok(out)
    }

    /// Whether `piece` is read at its middle as it is.
    fn settled(
        &self,
        piece: &Piece,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SheetBlendError> {
        let [a, b] = piece.ends;
        let cone = self.r.curve.tangent_cone(a, b);
        let straight = cone.is_some_and(|c| c.half_angle <= TURN);
        if straight {
            let level = if self.coned {
                self.normals(piece.ends, budget, stop)?
                    .is_some_and(|h| h <= TURN)
            } else {
                piece.halved >= SAMPLED && self.normals_agree(piece.ends)?
            };
            if level {
                return Ok(true);
            }
        }
        let across = self.r.curve.enclose_over(a, b);
        let wide = [across.x, across.y, across.z].map(|c| c.hi - c.lo);
        Ok(wide.iter().all(|w| *w <= self.least))
    }

    /// The half angle of a cone proved to hold the face's normals along the edge between `ends`.
    /// Charged for each span of the pcurve and each patch of a net that it reads.
    fn normals(
        &self,
        ends: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, SheetBlendError> {
        let uv = match self.u.geom() {
            UseGeom::Pcurve { curve, .. } => {
                if let Curve2::Nurbs(n) = curve {
                    charge(inside(n.knots(), ends, false), budget, stop)?;
                }
                let q = curve.enclose_boxed_over(ends[0], ends[1]);
                Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)
            }
            UseGeom::Point(p) => Extent2d::from_corners(*p, *p),
        };
        let Some(uv) = uv else { return Ok(None) };
        let surface = self.f.surface();
        if let Surface::Nurbs(n) = surface {
            let (lo, hi) = (uv.min(), uv.max());
            let spans = |axis, over| inside(n.knots(axis), over, n.period(axis).is_some()) + 1;
            let across = [
                spans(ParamAxis::U, [lo.x, hi.x]),
                spans(ParamAxis::V, [lo.y, hi.y]),
            ];
            charge(across[0].saturating_mul(across[1]) - 1, budget, stop)?;
        }
        Ok(surface.normal_cone_over(uv).map(|(_, half)| half))
    }

    /// Whether the normals at `ends` keep within [`TURN`] of the one midway.
    fn normals_agree(&self, [a, b]: [f64; 2]) -> Result<bool, SheetBlendError> {
        let at = |t: f64| -> Result<Option<Vec3>, SheetBlendError> {
            let s = station(self.run, self.r, t);
            Ok(self.walk.on_use(self.r, self.f, self.u, &s)?.normal())
        };
        let (Some(m), Some(x), Some(y)) = (at(0.5 * (a + b))?, at(a)?, at(b)?) else {
            return Ok(false);
        };
        Ok([x, y].iter().all(|n| m.dot(*n) >= fmath::cos(TURN)))
    }
}

fn station(run: usize, r: &Run, t: f64) -> Station {
    Station {
        run,
        t,
        p: r.curve.point(t),
    }
}

/// The run's interval cut at its curve's knots.
fn spans(r: &Run, budget: &mut Budget, stop: &Stop) -> Result<VecDeque<Piece>, SheetBlendError> {
    let (lo, hi) = (r.interval.min(), r.interval.max());
    let knots = match &r.curve {
        Curve::Nurbs(n) => {
            let ks = n.knots();
            ks.get(ks.partition_point(|&k| k <= lo)..ks.partition_point(|&k| k < hi))
                .unwrap_or_default()
        }
        _ => &[],
    };
    charge(knots.len() as u64, budget, stop)?;
    let mut out = VecDeque::new();
    let mut from = lo;
    for &k in knots.iter().chain([&hi]) {
        if from < k {
            out.push_back(Piece {
                ends: [from, k],
                halved: 0,
            });
            from = k;
        }
    }
    Ok(out)
}

/// How many of `knots` lie inside `over`. Past their ends the end span goes on, without a knot;
/// where the direction `repeats` a period can take it to any, and all of them are counted.
fn inside(knots: &[f64], [lo, hi]: [f64; 2], repeats: bool) -> u64 {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return 0;
    };
    if repeats && (lo < first || last < hi) {
        return knots.len() as u64;
    }
    let (lo, hi) = (lo.max(first), hi.min(last));
    let below = |x: f64, with: bool| knots.partition_point(|&k| k < x || (with && k <= x));
    below(hi, false).saturating_sub(below(lo, true)) as u64
}

fn charge(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), SheetBlendError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    budget.charge(work).map_err(SurfaceError::Exhausted)?;
    Ok(())
}
