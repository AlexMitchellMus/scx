// Written for solidcorex. Apache-2.0.
//! The spline view of a piece (TE6): [`Piece::nurbs`] fits an outline's curve with FT3's
//! [`fit_within`], every span of the result carrying a certified bound against the exact
//! piece, and [`Piece::draw`] turns that fit into cubic profile segments ([`Drawn`]).
//!
//! The pin held a flank as a fitted spline in the outline (`Piece::Spline`, `fit.rs` and
//! `bspline.rs`: greedy least squares sampling the curve at `tol/40`, 2,240 and 510 lines). The
//! outline holds the exact piece now; the spline is a view of it with a bound proved by
//! interval jets, not sampled.
//!
//! # The parameter of the view
//!
//! The fit follows the piece *as the outline runs it*: a [`Side::Lower`] piece by the curve's own
//! parameter `t` (the curve mirrored in the x axis), a [`Side::Upper`] piece by `-t` (the
//! curve run back), so the domain of the upper fit is the curve's negated. A span's bound is
//! the distance at the same parameter.

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_nurbs::fit::{CurveFn, Ended, FitAim, Fitted, fit_within};
use scx_planar::Segment;

use crate::outline::{Piece, Side};
use crate::view::ViewError;

/// A curve piece as the outline runs it: mirrored for the lower side, run back for the upper.
pub(crate) struct Run<'a, C> {
    curve: &'a C,
    side: Side,
    domain: Extent1d,
    breaks: Vec<f64>,
}

impl<'a, C: CurveFn<2>> Run<'a, C> {
    pub(crate) fn new(curve: &'a C, side: Side) -> Self {
        let d = curve.domain();
        let (domain, breaks) = match side {
            Side::Lower => (d, curve.breaks().to_vec()),
            Side::Upper => (
                d.negated(),
                curve.breaks().iter().rev().map(|b| -b).collect(),
            ),
        };
        Self {
            curve,
            side,
            domain,
            breaks,
        }
    }
}

impl<C: CurveFn<2>> CurveFn<2> for Run<'_, C> {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        match self.side {
            Side::Lower => {
                let [x, y] = self.curve.eval(t);
                [x, -y]
            }
            Side::Upper => self.curve.eval(-t),
        }
    }
}

/// Runs `$body` with `$run` bound to the piece's curve as the outline runs it, for a curve
/// piece, else evaluates to `$none`.
macro_rules! on_run {
    ($piece:expr, $none:expr, |$run:ident| $body:expr) => {
        match $piece {
            Piece::Flank(c, side) => {
                let $run = $crate::spline::Run::new(c, *side);
                $body
            }
            Piece::Fillet(c, side) => {
                let $run = $crate::spline::Run::new(c, *side);
                $body
            }
            Piece::HubFlank(c, side) => {
                let $run = $crate::spline::Run::new(c, *side);
                $body
            }
            _ => $none,
        }
    };
}
pub(crate) use on_run;

/// A piece drawn as profile segments: its own segment, or the cubic spans of its fit.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    segments: Vec<Segment>,
    bound: f64,
}

impl Drawn {
    /// A piece that is one segment already.
    pub(crate) fn exact(segment: Segment) -> Self {
        Self {
            segments: vec![segment],
            bound: 0.0,
        }
    }

    /// A run of segments as a floor piece (for [`section`](crate::section)): the segments of
    /// a loop between two of its pieces, say, reversed. `bound` is the distance bound they
    /// carry; `None` for no segments.
    #[must_use]
    pub fn from_segments(segments: Vec<Segment>, bound: f64) -> Option<Self> {
        (!segments.is_empty() && bound.is_finite()).then_some(Self { segments, bound })
    }

    /// The segments, in the order the outline runs the piece.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// A bound of the distance, at the same parameter, between each point of the segments and
    /// the exact piece: 0 for a piece that is a segment.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// Where two spans of one curve meet: the start of every segment after the first.
    pub fn joints(&self) -> impl Iterator<Item = Point2> + '_ {
        self.segments.iter().skip(1).map(Segment::start)
    }

    /// The same piece run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            segments: self.segments.iter().rev().map(Segment::reversed).collect(),
            bound: self.bound,
        }
    }
}

impl Piece {
    /// The spline view: the piece as a clamped spline of `degree` through its two ends, every
    /// span within `within` of the exact piece at the same parameter (see the module docs for
    /// the parameter), with each span's certified bound ([`Fitted::spans`]). `None` for a
    /// piece that is a segment: it is exact already.
    ///
    /// The result is FT3's: read [`Fitted::ended`] (a fit that is not [`Ended::Within`] has
    /// spans past the aim, and says by how much).
    ///
    /// # Errors
    /// [`ViewError::Fit`] for what [`fit_within`] refuses (the aim, the degree, a source that is
    /// not finite), and [`ViewError::Exhausted`] or [`ViewError::Stopped`] through it.
    pub fn nurbs(
        &self,
        within: f64,
        degree: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Fitted<2>>, ViewError> {
        let aim = FitAim {
            within,
            degree,
            start: None,
            end: None,
        };
        on_run!(self, Ok(None), |run| fit_within(&run, &aim, budget, stop)
            .map(Some)
            .map_err(ViewError::Fit))
    }

    /// The piece as profile segments: a segment as it is, a curve as the cubic spans of its fit
    /// within `within` ([`Piece::nurbs`] at degree 3), each span a [`Segment::Cubic`].
    ///
    /// # Errors
    /// As [`Piece::nurbs`]; [`ViewError::NotWithin`] where the fit ended short of the aim
    /// (the cap on spans, an aim under the rounding, no room to halve);
    /// [`ViewError::SpanTurns`] for a span that turns half a turn or more.
    pub fn draw(&self, within: f64, budget: &mut Budget, stop: &Stop) -> Result<Drawn, ViewError> {
        if let Self::Segment(s) = self {
            return Ok(Drawn::exact(*s));
        }
        let Some(fit) = self.nurbs(within, 3, budget, stop)? else {
            return Err(ViewError::NotDrawable);
        };
        if fit.ended != Ended::Within {
            return Err(ViewError::NotWithin {
                ended: fit.ended,
                bound: fit.bound,
            });
        }
        // Every interior knot to multiplicity 3: the controls are then the cubic Bezier spans
        // end to end, sharing their end controls.
        let knots = fit.curve.knots();
        let interior = knots.get(4..knots.len().saturating_sub(4)).unwrap_or(&[]);
        let mut bezier = fit.curve.clone();
        for &u in interior {
            bezier = bezier.insert_knot(u, 2)?;
        }
        let pts = bezier.points();
        let mut segments = Vec::with_capacity(pts.len() / 3);
        for (span, c) in pts.windows(4).step_by(3).enumerate() {
            let [p0, p1, p2, p3] = c else {
                return Err(ViewError::NotFinite);
            };
            if !c.iter().flatten().all(|v| v.is_finite()) {
                return Err(ViewError::NotFinite);
            }
            let p = |q: &[f64; 2]| Point2::new(q[0], q[1]);
            let ctrl = [p(p0), p(p1), p(p2), p(p3)];
            if !half_plane(ctrl) {
                return Err(ViewError::SpanTurns { span });
            }
            segments.push(Segment::cubic(ctrl[0], ctrl[1], ctrl[2], ctrl[3]));
        }
        Ok(Drawn {
            segments,
            bound: fit.bound,
        })
    }
}

/// Whether the legs of a control polygon are all nonzero and lie in one open half-plane of
/// directions (the condition [`Segment::Cubic`] states): their angles from the first leg span
/// less than a half turn.
fn half_plane([a, b, c, d]: [Point2; 4]) -> bool {
    let leg = |p: Point2, q: Point2| [q.x - p.x, q.y - p.y];
    let legs = [leg(a, b), leg(b, c), leg(c, d)];
    if legs.iter().any(|l| l[0] == 0.0 && l[1] == 0.0) {
        return false;
    }
    let first = legs[0];
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for l in legs {
        let cross = first[0] * l[1] - first[1] * l[0];
        let dot = first[0] * l[0] + first[1] * l[1];
        let a = scx_num::fmath::atan2(cross, dot);
        lo = lo.min(a);
        hi = hi.max(a);
    }
    hi - lo < core::f64::consts::PI
}
