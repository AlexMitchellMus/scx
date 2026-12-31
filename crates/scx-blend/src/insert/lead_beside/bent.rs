// Written for solidcorex. Apache-2.0.
//! What a chamfer takes of a flat beside an edge that bends, or whose other face does (row
//! `PF13305`): no point of it further from the edge than the chamfer's foot there, so a piece of a
//! ring along an arc. Past an end where the flat's next side leans outward the chamfer runs on to
//! that side; what it takes there is held by the edge's circle of curvature carried on.

use scx_curve::{Circle, CurveError, Line};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_nurbs::Approach;

use super::super::{
    BlendAsk, Brep, Budget, Curve, EdgeId, EdgeShape, Extent1d, FaceId, InsertError, Ivl, Point3,
    Stop, UseGeom, Vec3,
};
use crate::flat::pay;
use crate::{PlanError, TraceError};

/// How closely the angle between an edge's faces is bounded, in its cosine.
const WEDGE_GAP: f64 = 1e-3;

/// The greatest radius of curvature read as a circle's: past it the edge is carried on straight.
const NEARLY_STRAIGHT: f64 = 1e7;

/// The points of a flat within a distance of the edge a chamfer is asked on.
pub(super) struct Band<'a> {
    along: Vec<Piece<'a>>,
}

/// A curve, and how near it the chamfer's foot may come.
struct Piece<'a> {
    curve: std::borrow::Cow<'a, Curve>,
    over: Extent1d,
    /// Less the reach by which a rail may come inside unseen.
    near: f64,
}

impl<'a> Band<'a> {
    /// What the chamfer `ask` of the convex edge `e` takes of its face `f` at most. `None` where it
    /// takes nothing: `e` is not convex, or has no curve.
    // perf: one reading of the edge's bend; where the foot depends on the angle between the faces, that
    // angle's bounds; a unit a side walked past the ends
    pub(super) fn of(
        body: &'a Brep,
        (e, ask): (EdgeId, &BlendAsk),
        (f, faces): (FaceId, [FaceId; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let tol = body.resolution().approx().mm();
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let size = ask.size.scale().mm();
        match crate::plan::convex(body, e, size, budget, stop) {
            Ok(true) => {}
            Ok(false) => return Ok(None),
            Err(PlanError::Exhausted(x)) => return Err(x.into()),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(cause) => return Err(InsertError::Plan(cause)),
        }
        let on = usize::from(faces[1] == f);
        let foot = foot_at_most(body, (e, ask), (faces, on), budget, stop)?;
        // a rail may come inside by the resolution
        let within = 1.125 * tol;
        let mut along = vec![Piece {
            curve: std::borrow::Cow::Borrowed(curve),
            over: *interval,
            near: foot - within,
        }];
        if let Some(face) = body.face(f) {
            for l in face.loops() {
                pay(1 + l.len() as u64, budget, stop)?;
            }
        }
        if let Some(own) = edge.uses_on(|x| x.id() == f).next() {
            for on in [false, true] {
                let Some(guide) = Guide::of(own, curve, *interval, on) else {
                    continue;
                };
                let past = guide.past(own, (foot, tol), on, budget, stop)?;
                if past > tol
                    && let Some((curve, over)) = guide.carried_on(past)
                {
                    // another curve than a line or a circle leaves its circle of curvature further on
                    let reach = if guide.exact { foot } else { 2.0 * foot };
                    along.push(Piece {
                        curve: std::borrow::Cow::Owned(curve),
                        over,
                        near: reach - within,
                    });
                }
            }
        }
        Ok(Some(Self { along }))
    }

    /// Whether `rail` over `over` may come inside by more than the resolution: it does where it is
    /// not proved to stay out.
    pub(super) fn may_hold(
        &self,
        rail: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        for p in &self.along {
            if p.near <= 0.0 {
                continue;
            }
            if !p.near.is_finite() {
                return Ok(true);
            }
            let near = Length::from_mm(p.near);
            let apart = p
                .curve
                .proved_apart_within(p.over, rail, over, near, budget, stop);
            match apart {
                Ok(true) => {}
                Ok(false) => return Ok(true),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(_) => return Ok(true),
            }
        }
        Ok(false)
    }
}

/// The furthest that the chamfer `ask` of `e` sets its foot back on `faces[on]` anywhere along `e`.
/// Infinite where the angle between the faces that it depends on is not bounded.
// perf: nothing where the distance is the one asked; else the angle's bounds
fn foot_at_most(
    body: &Brep,
    (e, ask): (EdgeId, &BlendAsk),
    (faces, on): ([FaceId; 2], usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    use crate::{Chamfer, Size};
    let at = |wedge: f64| super::foot(&ask.size, e, (faces, on), wedge).unwrap_or(f64::INFINITY);
    if matches!(
        ask.size,
        Size::Chamfer(Chamfer::Equal(_) | Chamfer::Distances { .. })
    ) {
        return Ok(at(core::f64::consts::FRAC_PI_2));
    }
    pay(1, budget, stop)?;
    let stopped = |_| stop.is_set();
    let least = crate::wedge::narrowest_wedge(body, e, WEDGE_GAP, &stopped, budget);
    let most = crate::wedge::widest_wedge(body, e, WEDGE_GAP, &|_| stop.is_set(), budget);
    pay(1, budget, stop)?;
    let bound = |r: Result<f64, TraceError>| match r {
        Ok(w) => Ok(Some(w)),
        Err(TraceError::Exhausted(x)) => Err(InsertError::from(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    };
    // each setback, as the wedge opens, only falls or falls and then rises: it is greatest at an end
    Ok(match (bound(least.map(|w| w.bound))?, bound(most)?) {
        (Some(a), Some(b)) => at(a).max(at(b)),
        _ => f64::INFINITY,
    })
}

/// An edge at one of its ends, carried on along its circle of curvature, or straight.
struct Guide {
    end: Point3,
    /// Out of the edge.
    ahead: Vec3,
    /// Into the face.
    into: Vec3,
    /// The circle's centre and radius.
    round: Option<(Point3, f64)>,
    /// Whether the edge's own curve runs on so.
    exact: bool,
}

impl Guide {
    /// The edge of `own` at the end that the use runs to for `on`, else at its start.
    fn of(own: scx_brep::Use<'_>, curve: &Curve, over: Extent1d, on: bool) -> Option<Self> {
        let with = own.sense() == scx_num::frame::Sense::Forward;
        let (t, side, out) = if on == with {
            (over.max(), Approach::Below, 1.0)
        } else {
            (over.min(), Approach::Above, -1.0)
        };
        let ahead = Vec3::from(curve.tangent_dir(t, side)?) * out;
        let UseGeom::Pcurve { curve: on_face, .. } = own.geom() else {
            return None;
        };
        let n = own
            .face()
            .surface()
            .normal(on_face.point(t), [Approach::Above; 2])?
            .as_vec();
        // the face lies to the left of its use
        let into = n.cross(if on { ahead } else { -ahead });
        let d = curve.jet::<2>(t, side).d;
        let speed2 = d[0].dot(d[0]);
        let bend = (d[1] - ahead * d[1].dot(ahead)) * (1.0 / speed2);
        let end = (if on { own.end() } else { own.start() }).point();
        let k2 = bend.dot(bend);
        let round = (k2 * NEARLY_STRAIGHT * NEARLY_STRAIGHT > 1.0)
            .then(|| (end + bend * (1.0 / k2), 1.0 / k2.sqrt()));
        Some(Self {
            end,
            ahead,
            into,
            round,
            exact: matches!(curve, Curve::Line(_) | Curve::Circle(_)),
        })
    }

    /// How far on from the end a point is, along the curve carried on, and how far into the face.
    fn place(&self, p: Point3) -> [f64; 2] {
        let Some((c, r)) = self.round else {
            let v = p - self.end;
            return [v.dot(self.ahead), v.dot(self.into)];
        };
        let v = p - c;
        let out = (self.end - c) * (1.0 / r);
        let turn = scx_num::fmath::atan2(v.dot(self.ahead), v.dot(out));
        let off = v.length() - r;
        [r * turn, if out.dot(self.into) > 0.0 { off } else { -off }]
    }

    /// The place on the straight side from `a` to `b` where it is first `foot` into the face; `b`
    /// where it is not.
    fn leaves(&self, a: Point3, b: Point3, foot: f64) -> Point3 {
        let d = b - a;
        let at = match self.round {
            None => {
                let ([_, w0], [_, w1]) = (self.place(a), self.place(b));
                (w1 > foot && w1 > w0).then(|| (foot - w0) / (w1 - w0))
            }
            Some((c, r)) => {
                let far = if (self.end - c).dot(self.into) > 0.0 {
                    r + foot
                } else {
                    r - foot
                };
                let v = a - c;
                let (dd, dv) = (d.dot(d), d.dot(v));
                let off = v.dot(v) - far * far;
                let root = dv * dv - dd * off;
                (far > 0.0 && root >= 0.0 && dd > 0.0)
                    .then(|| {
                        let s = root.sqrt();
                        [(-dv - s) / dd, (-dv + s) / dd]
                    })
                    .and_then(|at| at.into_iter().find(|t| (0.0..=1.0).contains(t)))
            }
        };
        at.map_or(b, |t| a + d * t.clamp(0.0, 1.0))
    }

    /// How far past the end the face's boundary comes before it is `foot` into the face or back at the
    /// edge carried on. A curved side counts by its box, so for no less than it takes.
    // perf: a unit a side walked, and an enclosure of each curved one
    fn past(
        &self,
        own: scx_brep::Use<'_>,
        (foot, tol): (f64, f64),
        on: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, InsertError> {
        let far = |u: scx_brep::Use<'_>| (if on { u.end() } else { u.start() }).point();
        // no further than half round
        let most = self.round.map_or(f64::INFINITY, |(_, r)| {
            r * core::f64::consts::PI * (1.0 - 1e-9)
        });
        let mut past = 0.0_f64;
        let mut from = self.end;
        let mut u = if on { own.next() } else { own.prev() };
        while u.position() != own.position() {
            pay(1, budget, stop)?;
            let to = far(u);
            let [_, deep] = self.place(to);
            match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {
                    if deep > tol || self.place(from)[1] > tol {
                        past = past.max(self.place(self.leaves(from, to, foot))[0]);
                    }
                }
                EdgeShape::Curve { curve, interval } => {
                    let units = scx_curve::enclosure_units(curve);
                    let spans = curve.spans_over(interval.min(), interval.max()) as u64;
                    pay(units.saturating_mul(spans), budget, stop)?;
                    past = past.max(self.box_ahead(
                        curve.enclose_over(interval.min(), interval.max()),
                        most,
                    ));
                }
                EdgeShape::Collapsed => {}
            }
            if deep >= foot || deep <= tol {
                break;
            }
            from = to;
            u = if on { u.next() } else { u.prev() };
        }
        Ok(past.min(most))
    }

    /// How far on from the end a box comes at most; `most` where it holds the centre or goes round
    /// behind it.
    fn box_ahead(&self, b: Point3<Ivl>, most: f64) -> f64 {
        let corners = [b.x.lo, b.x.hi].into_iter().flat_map(|x| {
            [b.y.lo, b.y.hi]
                .into_iter()
                .flat_map(move |y| [b.z.lo, b.z.hi].map(|z| Point3::new(x, y, z)))
        });
        let mut far = 0.0_f64;
        for p in corners {
            if let Some((c, _)) = self.round
                && (p - c).dot(self.end - c) <= 0.0
            {
                return most;
            }
            far = far.max(self.place(p)[0]);
        }
        far
    }

    /// The curve carried on by `past`.
    fn carried_on(&self, past: f64) -> Option<(Curve, Extent1d)> {
        match self.round {
            None => Some((
                Curve::Line(Line::new(self.end, self.ahead).ok()?),
                Extent1d::new(0.0, past)?,
            )),
            Some((c, r)) => {
                let out = self.end - c;
                let frame = Frame::new(c, out.cross(self.ahead), out)?;
                let circle =
                    Circle::new(frame, Length::from_mm(r), scx_num::frame::Sense::Forward).ok()?;
                Some((Curve::Circle(circle), Extent1d::new(0.0, past / r)?))
            }
        }
    }
}
