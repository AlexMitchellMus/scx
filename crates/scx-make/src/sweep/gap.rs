// Written for solidcorex. Apache-2.0.
//! The planar faces filling the gap between an open sweep's two cut runs at a corner next to
//! an arc piece (PF1536, KC-18 item 1 part b; the 12-06 ruling "KC-18 sheet corner next to an
//! arc").
//!
//! Each run's sheet is trimmed on the corner's mitre plane ([`cornered`](super::cornered)).
//! A point of the section at the joint standing `h` from the plane reaches it along a line or
//! a lead on one side and, where that side's piece is an arc, along the arc's walls on the
//! other: past the plane (`h > 0`) on the arriving piece, short of it (`h < 0`) on the
//! leaving one. The two runs' cut curves therefore share every point a line or a lead carries
//! to the plane on both sides, and part where an arc carries it, by about `h^2` over the
//! arc's radius. A point on the plane (`h = 0`, on the corner's axis) is on both curves as it
//! stands: the joint section crosses the plane there, and both runs' cuts pass from the arc's
//! walls to the lead's at that point, so it is a vertex of both.
//!
//! So the section is split where it crosses the plane, and each stretch an arc carries is one
//! gap, a face of the mitre plane bounded by the arriving run's cut edges over the stretch,
//! the leaving run's back, and, at a chain end, the straight edge between the two runs' ends
//! on the plane (both images found in closed form: a lead's by its line, an arc's by turning
//! the point about the arc's axis to the plane). The faces copy the runs' cut edges (curve,
//! interval, accuracy) and vertices, so the stitch joins them to the runs edge for edge: the
//! sheet is exact, never sewn over a gap.
//!
//! Where a stretch meets the plane at a point inside the section's segment, the two cut
//! curves leave that point along one tangent (they differ by `h^2`), so the face has a cusp
//! there, as the solid's union of the runs does (SG1-1).
//!
//! Each segment's stretches are their own faces, ending at its vertices like chain ends: a
//! segment whose two cuts lie on one line of the plane (a side along the corner's axis,
//! whose points the two runs carry to that one line) parts with no area and adds no face, so
//! a gap never doubles back along such a side. A closed chain's cut is a loop: a stretch is
//! taken the way round it that passes the stretch's middle, through the loop's start where
//! it does (PF1536 remainder, kc-make5).
//!
//! What is refused ([`Unsupported::CornerOnArc`]): a segment other than a line or an arc
//! crossing the plane, a cut end or crossing that is not a vertex of the run's cut, and an
//! arc that does not carry its point to the plane within its own turn.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;
use scx_surface::frames::Rotation;
use scx_surface::{Plane, Surface};

use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Unsupported};

/// An arc piece next to the corner: its centre, unit axis and signed turn.
pub(super) type ArcPiece = (Point3, UnitVec3, f64);

/// One side of the corner: the section's place at the joint (its axes), the unit tangent
/// there and the arc piece on that side, if one.
#[derive(Clone, Copy)]
pub(super) struct Side {
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) tangent: Vec3,
    pub(super) arc: Option<ArcPiece>,
}

/// A cut corner whose runs part: the joint, the mitre plane's unit normal (along the leaving
/// run), the chain and the two sides.
pub(super) struct Corner<'a> {
    pub(super) number: usize,
    pub(super) at: Point3,
    pub(super) normal: Vec3,
    pub(super) chain: &'a [Segment],
    pub(super) arriving: Side,
    pub(super) leaving: Side,
    pub(super) zone: f64,
}

/// A stretch of the section between two [`End`]s, the side of the plane it lies on and a
/// profile point inside it.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    from: End,
    to: End,
    side: i8,
    mid: Point2,
}

/// Where a stretch of the chain ends: a chain end (first or last) or a crossing of the
/// plane, as a point of the profile.
#[derive(Clone, Copy, Debug)]
enum End {
    Chain(Point2),
    Crossing(Point2),
}

impl Corner<'_> {
    fn refused(&self) -> MakeError {
        MakeError::Unsupported(Unsupported::CornerOnArc {
            corner: self.number,
        })
    }

    /// The height of profile point `p` above the plane (along its normal), the section at the
    /// joint on the arriving side.
    fn height(&self, p: Point2) -> f64 {
        (self.arriving.x * p.x + self.arriving.y * p.y).dot(self.normal)
    }

    /// The section's stretches between its ends and its crossings of the plane, each with the
    /// side of the plane it lies on (`1` past it, `-1` short of it, `0` on it) and a point of
    /// the profile inside it.
    fn stretches(&self) -> Result<Vec<Stretch>, MakeError> {
        let d = (
            self.arriving.x.dot(self.normal),
            self.arriving.y.dot(self.normal),
        );
        let first = self
            .chain
            .first()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let last = self
            .chain
            .last()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        // (segment, parameter, end)
        let mut events = vec![(0usize, 0.0, End::Chain(first.start()))];
        for (i, s) in self.chain.iter().enumerate() {
            // each segment's stretch is its own (module docs): its walls' cuts part or meet
            // on their own, and a segment whose cuts lie on one line adds no face
            if i > 0 {
                events.push((i, 0.0, End::Chain(s.start())));
            }
            for t in self.crossings(s, d)? {
                events.push((i, t, End::Crossing(s.point_at(t))));
            }
        }
        events.push((self.chain.len() - 1, 1.0, End::Chain(last.end())));
        let mut out = Vec::with_capacity(events.len());
        for w in events.windows(2) {
            let &[(i, s, a), (j, t, b)] = w else { continue };
            // the side at the stretch's middle: the middle of its first segment's piece
            let (k, m) = if i == j {
                (i, 0.5 * (s + t))
            } else {
                (i, 0.5 * (s + 1.0))
            };
            let seg = self
                .chain
                .get(k)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let mid = seg.point_at(m);
            let h = self.height(mid);
            let side = if h > self.zone {
                1
            } else if h < -self.zone {
                -1
            } else {
                0
            };
            out.push(Stretch {
                from: a,
                to: b,
                side,
                mid,
            });
        }
        Ok(out)
    }

    /// Where segment `s` crosses the plane, by its parameter, strictly inside it and in order;
    /// `d` the plane normal's profile components. A line's is linear; an arc's, the angles
    /// where its circle meets the line. Another kind straddling the plane is refused.
    fn crossings(&self, s: &Segment, d: (f64, f64)) -> Result<Vec<f64>, MakeError> {
        let h = |p: Point2| p.x * d.0 + p.y * d.1;
        let inside = |t: f64| t > 0.0 && t < 1.0;
        match *s {
            Segment::Line { start, end } => {
                let (h0, h1) = (h(start), h(end));
                if (h0 > 0.0 && h1 < 0.0) || (h0 < 0.0 && h1 > 0.0) {
                    let t = h0 / (h0 - h1);
                    Ok(if inside(t) { vec![t] } else { Vec::new() })
                } else {
                    Ok(Vec::new())
                }
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = start.distance(centre);
                let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
                let tau = core::f64::consts::TAU;
                let ccw = |from: f64, to: f64| (to - from).rem_euclid(tau);
                let sweep = match sense {
                    Sense::Forward => ccw(a0, a1),
                    Sense::Reversed => ccw(a1, a0),
                };
                let rho = fmath::hypot(d.0, d.1);
                let hc = h(centre);
                if sweep <= 0.0 || rho * r <= 0.0 {
                    return Ok(Vec::new());
                }
                let c = -hc / (rho * r);
                if !(-1.0..=1.0).contains(&c) {
                    return Ok(Vec::new());
                }
                let psi = fmath::atan2(d.1, d.0);
                let spread = fmath::acos(c);
                let mut ts: Vec<f64> = [psi + spread, psi - spread]
                    .iter()
                    .map(|&a| {
                        let along = match sense {
                            Sense::Forward => ccw(a0, a),
                            Sense::Reversed => ccw(a, a0),
                        };
                        along / sweep
                    })
                    .filter(|&t| inside(t))
                    .collect();
                ts.sort_by(f64::total_cmp);
                ts.dedup_by(|a, b| (*a - *b).abs() * sweep * r <= self.zone);
                Ok(ts)
            }
            _ => {
                let (lo, hi) = (h(s.start()), h(s.end()));
                // a general segment wholly to one side by its ends alone is not proved so:
                // refuse any that could cross (its ends on opposite sides, or one on the plane)
                if lo * hi <= 0.0 {
                    Err(self.refused())
                } else {
                    Ok(Vec::new())
                }
            }
        }
    }

    /// Where the point `p` of the section on `side` reaches the plane: along the side's tangent
    /// where `arc` is `None` (a line or a lead), else turned about the arc's axis, back along
    /// it on the arriving side (`back`), on along it on the leaving one, within its turn.
    fn image(&self, side: &Side, p: Point2, arc: Option<ArcPiece>, back: bool) -> Option<Point3> {
        let q = self.at + side.x * p.x + side.y * p.y;
        let h = (q - self.at).dot(self.normal);
        match arc {
            None => {
                let along = side.tangent.dot(self.normal);
                (along.abs() > 0.0).then(|| q - side.tangent * (h / along))
            }
            Some((centre, axis, angle)) => {
                let k = axis.as_vec();
                let v = q - centre;
                let kv = k.dot(v);
                let perp = v - k * kv;
                let sign = if (angle < 0.0) == back { 1.0 } else { -1.0 };
                // (centre + turn(sign phi) v - at) . normal = g + a cos phi + sign b sin phi
                let a = perp.dot(self.normal);
                let b = sign * k.cross(v).dot(self.normal);
                let g = (centre - self.at).dot(self.normal) + kv * k.dot(self.normal);
                let rho = fmath::hypot(a, b);
                if rho <= 0.0 {
                    return None;
                }
                let c = -g / rho;
                if !(-1.0..=1.0).contains(&c) {
                    return None;
                }
                let psi = fmath::atan2(b, a);
                let spread = fmath::acos(c);
                let tau = core::f64::consts::TAU;
                let phi = [psi + spread, psi - spread]
                    .iter()
                    .map(|&t| t.rem_euclid(tau))
                    .filter(|&t| t > 0.0 && t <= angle.abs())
                    .min_by(f64::total_cmp)?;
                Some(centre + Rotation::about(axis, sign * phi).apply(v))
            }
        }
    }
}

/// A run's cut on the plane: its free edges lying on it, in order along the path they make
/// from one end to the other.
struct Cut<'b> {
    body: &'b Brep,
    path: Vec<(EdgeId, Sense)>,
    /// Whether the path closes on itself (a closed chain's cut).
    closed: bool,
    /// The largest accuracy of its edges and vertices, with the zone: how near a point must
    /// be to lie on it.
    tol: f64,
}

/// A piece of a cut edge as a gap face copies it: its ends (point and accuracy), the edge's
/// curve over the piece's interval, run in `sense`, and the edge's accuracy.
#[derive(Clone)]
struct Copied {
    edge: EdgeId,
    start: (Point3, Option<Recorded>),
    end: (Point3, Option<Recorded>),
    curve: Curve,
    interval: Extent1d,
    sense: Sense,
    accuracy: Option<Recorded>,
}

impl Copied {
    fn reversed(self) -> Self {
        Self {
            start: self.end,
            end: self.start,
            sense: flip(self.sense),
            ..self
        }
    }
}

impl<'b> Cut<'b> {
    /// The cut of `body` on `c`'s plane; `None` where its free edges on the plane are not
    /// one path, open or closed.
    fn of(body: &'b Brep, c: &Corner<'_>) -> Option<Self> {
        let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        let on = |p: Point3, acc: f64| (p - c.at).dot(c.normal).abs() <= c.zone + acc;
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        let mut tol = c.zone;
        for e in body.edges() {
            if e.uses().len() != 1 {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let acc = mm(e.accuracy());
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            let (s, t) = (e.start(), e.end());
            if on(s.point(), acc) && on(t.point(), acc) && on(mid, acc) {
                at.entry(s.id()).or_default().push(e.id());
                at.entry(t.id()).or_default().push(e.id());
                tol = tol.max(c.zone + acc + mm(s.accuracy()).max(mm(t.accuracy())));
            }
        }
        // walk from an end (a vertex with one cut edge), or round a loop from any vertex
        let end = at.iter().find(|(_, es)| es.len() == 1);
        let closed = end.is_none();
        let (&first, edges) = match end {
            Some(e) => e,
            None => at.iter().next()?,
        };
        let mut path = Vec::new();
        let (mut v, mut e) = (first, *edges.first()?);
        loop {
            let edge = body.edge(e)?;
            let (s, t) = (edge.start().id(), edge.end().id());
            let (sense, next) = if s == v {
                (Sense::Forward, t)
            } else {
                (Sense::Reversed, s)
            };
            path.push((e, sense));
            if closed && next == first {
                break;
            }
            match at.get(&next)?.iter().find(|&&f| f != e) {
                Some(&f) if path.len() < at.len() => (v, e) = (next, f),
                Some(_) => return None,
                None => break,
            }
        }
        // every cut edge on the one path
        (2 * path.len() == at.values().map(Vec::len).sum::<usize>()).then_some(Self {
            body,
            path,
            closed,
            tol,
        })
    }

    /// Where `p` lies along the path, within the cut's tolerance: `i + u` for the point a
    /// fraction `u` along its `i`th edge as the path runs; `None` off the path.
    fn locate(&self, p: Point3, cx: &mut Cx<'_>) -> Result<Option<f64>, MakeError> {
        let mut budget = cx.budget();
        let mut best: Option<(f64, f64)> = None;
        for (i, &(e, sense)) in self.path.iter().enumerate() {
            let Some(edge) = self.body.edge(e) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let span = interval.max() - interval.min();
            if span <= 0.0 {
                continue;
            }
            // the nearest point of the edge itself: the foot inside its interval, else the
            // nearer end (an outside foot of a line's or a conic's lies off the edge)
            let (distance, t) =
                match curve.invert_within(p, Some(interval), &mut budget, cx.stop)? {
                    Inversion::Inside(f) => (f.distance, f.at),
                    Inversion::Outside(_) => {
                        let (lo, hi) = (interval.min(), interval.max());
                        let (dl, dh) = (curve.point(lo).distance(p), curve.point(hi).distance(p));
                        if dl <= dh { (dl, lo) } else { (dh, hi) }
                    }
                };
            if distance > self.tol {
                continue;
            }
            let u = ((t - interval.min()) / span).clamp(0.0, 1.0);
            let u = match sense {
                Sense::Forward => u,
                Sense::Reversed => 1.0 - u,
            };
            #[allow(clippy::cast_precision_loss)]
            let at = i as f64 + u;
            if best.is_none_or(|(d, _)| distance < d) {
                best = Some((distance, at));
            }
        }
        Ok(best.map(|(_, at)| at))
    }

    /// The pieces of the path from position `from` to `to` that pass `mid`: on an open path
    /// [`Self::between`]; on a closed one the way round from `from` to `to` that passes
    /// `mid`, through the path's start where that way does.
    fn around(&self, from: f64, mid: f64, to: f64) -> Result<Vec<Copied>, MakeError> {
        if !self.closed {
            return self.between(from, to);
        }
        #[allow(clippy::cast_precision_loss)]
        let n = self.path.len() as f64;
        let wrap = |x: f64| {
            let x = x.rem_euclid(n);
            if x >= n { 0.0 } else { x }
        };
        let (from, mid, to) = (wrap(from), wrap(mid), wrap(to));
        let up = (mid - from).rem_euclid(n) < (to - from).rem_euclid(n);
        let mut out = match (up, from <= to) {
            (true, true) | (false, false) => return self.between(from, to),
            (true, false) => self.between(from, n)?,
            (false, true) => self.between(from, 0.0)?,
        };
        out.extend(self.between(if up { 0.0 } else { n }, to)?);
        Ok(out)
    }

    /// The pieces of the path from position `from` to `to` (as [`Self::locate`] gives them),
    /// in the order and sense run that way. A position within the zone of a vertex is
    /// taken at the vertex.
    fn between(&self, from: f64, to: f64) -> Result<Vec<Copied>, MakeError> {
        let defect = || MakeError::Defect(Defect::Interval);
        let (lo, hi) = if from <= to { (from, to) } else { (to, from) };
        let mut out = Vec::new();
        for (i, &(e, sense)) in self.path.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let (a, b) = ((lo - i as f64).max(0.0), (hi - i as f64).min(1.0));
            if b <= a {
                continue;
            }
            let edge = self.body.edge(e).ok_or_else(defect)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(defect());
            };
            let span = interval.max() - interval.min();
            // a fraction along the path's run to the curve's parameter
            let param = |u: f64| match sense {
                Sense::Forward => interval.min() + u * span,
                Sense::Reversed => interval.max() - u * span,
            };
            let acc = edge.accuracy().copied();
            let (v0, v1) = match sense {
                Sense::Forward => (edge.start(), edge.end()),
                Sense::Reversed => (edge.end(), edge.start()),
            };
            let near = |u: f64| -> bool {
                curve.point(param(u)).distance(curve.point(param(0.0))) <= self.tol
                    || curve.point(param(u)).distance(curve.point(param(1.0))) <= self.tol
            };
            let end_at = |u: f64| -> (Point3, Option<Recorded>) {
                if u <= 0.0 || (near(u) && curve.point(param(u)).distance(v0.point()) <= self.tol) {
                    (v0.point(), v0.accuracy().copied())
                } else if u >= 1.0 || near(u) {
                    (v1.point(), v1.accuracy().copied())
                } else {
                    (curve.point(param(u)), acc)
                }
            };
            let (start, end) = (end_at(a), end_at(b));
            if start.0.distance(end.0) <= self.tol {
                continue;
            }
            let ta = if start.0 == v0.point() {
                param(0.0)
            } else {
                param(a)
            };
            let tb = if end.0 == v1.point() {
                param(1.0)
            } else {
                param(b)
            };
            let (t0, t1) = if ta <= tb { (ta, tb) } else { (tb, ta) };
            out.push(Copied {
                edge: e,
                start,
                end,
                curve: curve.clone(),
                interval: Extent1d::new(t0, t1).ok_or_else(defect)?,
                sense,
                accuracy: acc,
            });
        }
        if from > to {
            out.reverse();
            out = out.into_iter().map(Copied::reversed).collect();
        }
        Ok(out)
    }
}

/// The gap faces at corner `c` between the arriving run's cut sheet `a` and the leaving
/// run's `b`, each a sheet of its own (module docs).
pub(super) fn filled(
    c: &Corner<'_>,
    a: &Brep,
    b: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Vec<Brep>, MakeError> {
    let stretches = c.stretches()?;
    // a point past the plane reaches it on each run's piece at the corner (the arriving run's
    // before the joint, the leaving run's after it); one short of it, on both runs' leads.
    // So the runs part past the plane, where either piece is an arc.
    let gap = |side: i8| side > 0 && (c.arriving.arc.is_some() || c.leaving.arc.is_some());
    let (Some(cut_a), Some(cut_b)) = (Cut::of(a, c), Cut::of(b, c)) else {
        return Err(c.refused());
    };
    // a vertex on the plane is a crossing like any other
    let mut stretches = stretches;
    let crossing = |e: End| match e {
        End::Chain(p) if c.height(p).abs() <= c.zone => End::Crossing(p),
        e => e,
    };
    for st in &mut stretches {
        (st.from, st.to) = (crossing(st.from), crossing(st.to));
    }
    let mut out = Vec::new();
    for &Stretch {
        from,
        to,
        side,
        mid,
    } in &stretches
    {
        if !gap(side) {
            continue;
        }
        cx.stop.check()?;
        // where each run reaches the plane at the stretch's two ends
        let ends = |e: End| -> Result<(Point3, Point3), MakeError> {
            match e {
                End::Crossing(p) => {
                    let q = c.at + c.arriving.x * p.x + c.arriving.y * p.y;
                    Ok((q, q))
                }
                End::Chain(p) => {
                    let ia = c.image(&c.arriving, p, c.arriving.arc, true);
                    let ib = c.image(&c.leaving, p, c.leaving.arc, false);
                    ia.zip(ib).ok_or_else(|| c.refused())
                }
            }
        };
        let (fa, fb) = ends(from)?;
        let (ta, tb) = ends(to)?;
        let mut on = |cut: &Cut<'_>, p: Point3| -> Result<f64, MakeError> {
            cut.locate(p, cx)?.ok_or_else(|| c.refused())
        };
        let (a0, a1) = (on(&cut_a, fa)?, on(&cut_a, ta)?);
        let (b0, b1) = (on(&cut_b, fb)?, on(&cut_b, tb)?);
        // the stretch's middle on each cut, which way round a closed cut runs
        let (ma, mb) = if cut_a.closed || cut_b.closed {
            let ia = c.image(&c.arriving, mid, c.arriving.arc, true);
            let ib = c.image(&c.leaving, mid, c.leaving.arc, false);
            let (ia, ib) = ia.zip(ib).ok_or_else(|| c.refused())?;
            (on(&cut_a, ia)?, on(&cut_b, ib)?)
        } else {
            (a0, b0)
        };
        let run_a = cut_a.around(a0, ma, a1)?;
        let run_b = cut_b.around(b0, mb, b1)?;
        if run_a.is_empty() || run_b.is_empty() {
            return Err(c.refused());
        }
        out.extend(lens(c, &cut_a, run_a, run_b, *cx.doc)?);
    }
    Ok(out)
}

/// The face of the plane bounded by `ra` (over the arriving cut), `rb` (over the leaving
/// cut, run back), and a straight edge wherever one piece's end and the next's start part
/// (at a chain end): copies of the runs' edges and vertices. It runs each copied arriving
/// edge against the arriving face's use, so the sheet keeps one side, and its plane faces
/// the way that loop turns.
fn lens(
    c: &Corner<'_>,
    cut_a: &Cut<'_>,
    ra: Vec<Copied>,
    rb: Vec<Copied>,
    doc: scx_brep::Document,
) -> Result<Option<Brep>, MakeError> {
    let defect = || MakeError::Defect(Defect::Interval);
    let first = ra.first().ok_or_else(defect)?;
    let face_sense = cut_a
        .body
        .edge(first.edge)
        .and_then(|e| e.uses().next().map(scx_brep::Use::sense))
        .ok_or_else(defect)?;
    let keep = face_sense != first.sense;
    let mut ps: Vec<Copied> = ra;
    ps.extend(rb.into_iter().rev().map(Copied::reversed));
    if !keep {
        ps.reverse();
        ps = ps.into_iter().map(Copied::reversed).collect();
    }
    let mm = |r: Option<Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let mut asm = Assembly::sheets(&doc);
    let n = ps.len();
    // whether piece `i`'s start parts from the one before's end: apart by more than the zone
    // and both points' accuracies (two cuts' points at one crossing are one vertex)
    let mut parts = Vec::with_capacity(n);
    let mut starts: Vec<VertexId> = Vec::with_capacity(n);
    for (i, p) in ps.iter().enumerate() {
        let prev = ps.get((i + n - 1) % n).ok_or_else(defect)?;
        let gap = prev.end.0.distance(p.start.0);
        let apart = gap > c.zone + mm(prev.end.1) + mm(p.start.1);
        let acc = if apart {
            mm(p.start.1)
        } else {
            mm(p.start.1).max(mm(prev.end.1)).max(gap)
        };
        starts.push(asm.vertex_within(p.start.0, (acc > c.zone).then_some(acc))?);
        parts.push(apart);
    }
    let mut uses: Vec<(EdgeId, Sense)> = Vec::with_capacity(n + 2);
    let mut outline: Vec<Point3> = Vec::new();
    for (i, p) in ps.iter().enumerate() {
        let from = *starts.get(i).ok_or_else(defect)?;
        let next = (i + 1) % n;
        let next_start = *starts.get(next).ok_or_else(defect)?;
        let parts = *parts.get(next).ok_or_else(defect)?;
        let to = if parts {
            let acc = mm(p.end.1);
            asm.vertex_within(p.end.0, (acc > c.zone).then_some(acc))?
        } else {
            next_start
        };
        let ends = match p.sense {
            Sense::Forward => [from, to],
            Sense::Reversed => [to, from],
        };
        let (lo, hi) = (p.interval.min(), p.interval.max());
        for k in 0..8_u8 {
            let f = f64::from(k) / 8.0;
            let t = match p.sense {
                Sense::Forward => lo + f * (hi - lo),
                Sense::Reversed => hi - f * (hi - lo),
            };
            outline.push(p.curve.point(t));
        }
        let e = asm.edge_within(p.curve.clone(), p.interval, ends, p.accuracy)?;
        uses.push((e, p.sense));
        if parts {
            uses.push(asm.line(to, next_start)?);
        }
    }
    // the plane faces the way the loop turns about it
    let axis = c
        .normal
        .cross(c.arriving.tangent)
        .normalized()
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        .as_vec();
    let other = c.normal.cross(axis);
    let mut area = 0.0;
    let mut perimeter = 0.0;
    for (i, p) in outline.iter().enumerate() {
        let q = outline.get((i + 1) % outline.len()).ok_or_else(defect)?;
        perimeter += p.distance(*q);
        let (pu, pv) = ((*p - c.at).dot(axis), (*p - c.at).dot(other));
        let (qu, qv) = ((*q - c.at).dot(axis), (*q - c.at).dot(other));
        area += pu * qv - qu * pv;
    }
    // A gap with no area (the section and the path in one plane: both cuts on one line of
    // the mitre plane) is no face; the stitch cuts the longer cut at the shorter's end.
    if 0.5 * area.abs() <= c.zone * perimeter {
        return Ok(None);
    }
    let z = if area >= 0.0 { c.normal } else { -c.normal };
    let frame = Frame::new(c.at, z, axis).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    asm.sheet_face(Surface::Plane(Plane::new(frame)), &[uses])?;
    asm.finish().map(Some)
}

const fn flip(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}
