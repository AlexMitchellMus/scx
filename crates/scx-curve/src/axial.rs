// Written for solidcorex. Apache-2.0.
//! [`AxialRange`]: how far a set of curves (a face's boundary) reaches along an axis, each
//! side the height of a point of a curve, within a tolerance of the true extreme: the pin's
//! `eval::query::Query::cylinder_axial_extent` (PF4754, solidcore #33023 reads a tapped
//! wall's extent from it instead of the display mesh).
//!
//! The height of a point `p` is `(p - origin) . axis`, `axis` a unit vector.
//!
//! - **Closed form** for a line (its ends), a circle and an ellipse: the height is
//!   `h0 + a cos t + b sin t`, stationary only at `atan2(b, a) + k pi`, so its extremes over
//!   the interval are among the ends and those angles in range (the pin's
//!   `conic_axial_extent`; the angles are [`Curve2::extent_over`](crate::Curve2::extent_over)'s).
//! - **Bezier hulls** for every other kind (parabola, hyperbola, NURBS), on the curve's exact
//!   NURBS form over the interval ([`Curve::nurbs_form`]) cut into its Bezier spans: a span's
//!   heights lie within its control points' (the convex hull, weights above zero), so a span
//!   whose control heights lie within `tol` of the range met so far is done; else it is
//!   halved (de Casteljau, on the homogeneous points) and its middle point's height taken
//!   (the pin's `bezier_axial_extent`, its `MAX_HALVINGS` and `MAX_PIECES`).
//!
//! Every curve's closed forms and span ends are read before any span is halved, so a span
//! already inside the range of the whole set is dropped unhalved (the pin's first pass).
//! Where a span is still outside after the halving budget, the answer says so
//! ([`AxialExtent::within_tolerance`] false) and its range is the points met (not certified).
//!
//! That range lies inside the true one, up to the tolerance short at each end.
//! [`AxialRange::outward`] gives one that holds every point, for a caller that must not miss one.
//!
//! The pin's traced-intersection arm (`sample_edge_axial_extent`, chords and tangent turns)
//! has no counterpart: every scx edge curve has an exact NURBS form.

use core::convert::Infallible;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::bezier::{bezier_spans, split};

use crate::curve::Curve;
use crate::error::CurveError;
use crate::extent::angles;

/// The most halvings of one Bezier piece: the pin's `MAX_HALVINGS` (past them a piece lies
/// within rounding of its chord).
const MAX_HALVINGS: u32 = 52;
/// The most halvings over one curve's pieces: the pin's `MAX_PIECES`.
const MAX_PIECES: usize = 1 << 14;
/// Over the roundings between a stored line, circle or ellipse and the height of a point of it.
const CLOSED_ROUNDINGS: f64 = 64.0;

/// A homogeneous control point `[x w, y w, z w, w]`.
type Hom = [f64; 4];

/// How far a set of curves reaches along an axis ([`AxialRange::extent`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxialExtent {
    /// The lowest and highest heights, `lo < hi`.
    pub range: [f64; 2],
    /// Whether every curve's extremes are within the tolerance of `range` (no Bezier piece
    /// was left outside it by the halving budget).
    pub within_tolerance: bool,
}

/// The heights met so far along an axis, and the Bezier pieces still to be read (see the
/// module notes).
#[derive(Debug, Clone)]
pub struct AxialRange {
    origin: Point3,
    axis: UnitVec3,
    tol: f64,
    lo: f64,
    hi: f64,
    /// A bound of what rounding does to a height, met or of a control point.
    rounding: f64,
    /// Each curve's pieces, halved after every curve's ends are in.
    pieces: Vec<Vec<Vec<Hom>>>,
}

impl AxialRange {
    /// Nothing met yet, heights from `origin` along `axis`, read to within `tol`. `None` for
    /// an origin that is not finite or a `tol` that is not finite and above zero.
    #[must_use]
    pub fn new(origin: Point3, axis: UnitVec3, tol: f64) -> Option<Self> {
        (origin.is_finite() && tol.is_finite() && tol > 0.0).then(|| Self {
            origin,
            axis,
            tol,
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            rounding: 0.0,
            pieces: Vec::new(),
        })
    }

    /// The height of `p`, when finite.
    fn height(&self, p: Point3) -> Option<f64> {
        let h = (p - self.origin).dot(self.axis.as_vec());
        h.is_finite().then_some(h)
    }

    /// Widens the bound of the rounding for `steps` operations on lengths up to `size`.
    fn rounds(&mut self, steps: f64, size: f64) {
        let by = steps * f64::EPSILON * (size + size_of(self.origin));
        // a bound that is not a number is none
        self.rounding = if by.is_nan() {
            f64::INFINITY
        } else {
            self.rounding.max(by)
        };
    }

    /// Takes in the height `h`.
    fn meet(&mut self, h: f64) {
        self.lo = self.lo.min(h);
        self.hi = self.hi.max(h);
    }

    /// Takes in the point `p`. `None` when its height is not finite.
    #[must_use]
    pub fn add_point(&mut self, p: Point3) -> Option<()> {
        let h = self.height(p)?;
        self.rounds(CLOSED_ROUNDINGS, size_of(p));
        self.meet(h);
        Some(())
    }

    /// Takes in `curve` over `over`: a line's, circle's or ellipse's extremes now; any other
    /// kind's span ends now and its spans after every curve is in ([`AxialRange::extent`]).
    /// `None` when a height is not finite or the curve has no NURBS form over `over`.
    #[must_use]
    pub fn add(&mut self, curve: &Curve, over: Extent1d) -> Option<()> {
        let (t0, t1) = (over.min(), over.max());
        if !(t0.is_finite() && t1.is_finite()) {
            return None;
        }
        let k = self.axis.as_vec();
        let conic = |frame: &scx_num::frame::Frame, a: f64, b: f64| {
            let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
            (a * x.dot(k), b * y.dot(k))
        };
        // an angle's own rounding grows with it
        let turns = 1.0 + t0.abs().max(t1.abs());
        let (ca, cb) = match curve {
            Curve::Line(l) => {
                self.rounds(
                    CLOSED_ROUNDINGS,
                    size_of(l.origin()) + l.direction().length() * turns,
                );
                for t in [t0, t1] {
                    self.add_point(curve.point(t))?;
                }
                return Some(());
            }
            Curve::Circle(c) => {
                let r = c.radius().mm();
                self.rounds(CLOSED_ROUNDINGS, size_of(c.frame().origin()) + r * turns);
                conic(c.frame(), r, r * c.sense().sign())
            }
            Curve::Ellipse(e) => {
                let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
                self.rounds(
                    CLOSED_ROUNDINGS,
                    size_of(e.frame().origin()) + a.max(b) * turns,
                );
                conic(e.frame(), a, b * e.sense().sign())
            }
            _ => return self.add_spans(curve, over),
        };
        self.add_point(curve.point(t0))?;
        self.add_point(curve.point(t1))?;
        for t in angles(ca, cb, t0, t1) {
            self.add_point(curve.point(t))?;
        }
        Some(())
    }

    /// The spans of `curve`'s NURBS form over `over`: their ends now, the spans queued.
    fn add_spans(&mut self, curve: &Curve, over: Extent1d) -> Option<()> {
        if over.min() == over.max() {
            return self.add_point(curve.point(over.min()));
        }
        let form = curve.nurbs_form(over).ok()?;
        let spans = bezier_spans(&form.curve)?;
        let mut pieces = Vec::with_capacity(spans.len());
        for span in spans {
            let piece: Vec<Hom> = span.iter().map(|&([x, y, z], w)| [x, y, z, w]).collect();
            self.span_rounds(&piece);
            for h in [piece.first()?, piece.last()?] {
                let h = self.height(point_of(*h)?)?;
                self.meet(h);
            }
            pieces.push(piece);
        }
        if pieces.is_empty() {
            return None;
        }
        self.pieces.push(pieces);
        Some(())
    }

    /// The bound of the rounding for one Bezier span: cut out of its curve and halved, each a
    /// mean of homogeneous points at every one of `degree` levels, and divided by its weight.
    fn span_rounds(&mut self, piece: &[Hom]) {
        let (mut light, mut heavy, mut size) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        for &h in piece {
            light = light.min(h[3]);
            heavy = heavy.max(h[3]);
            size = size.max(point_of(h).map_or(f64::INFINITY, size_of));
        }
        #[allow(clippy::cast_precision_loss)]
        let order = piece.len() as f64;
        let levels = order * (order + f64::from(MAX_HALVINGS));
        let uneven = if light > 0.0 {
            heavy / light
        } else {
            f64::INFINITY
        };
        self.rounds(8.0 * levels * uneven, size);
    }

    /// The range of every curve taken in, each queued span halved until it lies within the
    /// tolerance of it or the budget is spent (module notes). `None` for a range with no
    /// height (nothing in, or every point at one height) or a span with a weight not above
    /// zero or a point not finite.
    #[must_use]
    pub fn extent(self) -> Option<AxialExtent> {
        let Ok(read) = self.read(|| Ok::<_, Infallible>(()));
        read.0.filter(|e| e.range[0] < e.range[1])
    }

    /// A range that holds the height of every point of every curve taken in: [`Self::extent`]'s
    /// widened at both ends by the tolerance it may be short by and by the rounding. Curves at one
    /// height have one too: an arc across the axis is at one place along it. `None` as
    /// [`Self::extent`] otherwise, and where a span was left outside after the halving budget.
    ///
    /// One unit of `budget` a halving, `stop` polled at each.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`].
    pub fn outward(self, budget: &mut Budget, stop: &Stop) -> Result<Option<[f64; 2]>, CurveError> {
        let tol = self.tol;
        let (read, rounding) = self.read(|| {
            stop.check()?;
            Ok::<_, CurveError>(budget.charge(1)?)
        })?;
        let out = tol + rounding;
        Ok(read.filter(|e| e.within_tolerance).map(|e| {
            let [lo, hi] = e.range;
            [(lo - out).next_down(), (hi + out).next_up()]
        }))
    }

    /// The range met with every queued span halved, `lo <= hi`, `tick` asked before each halving,
    /// and the bound of its rounding.
    fn read<E>(
        mut self,
        mut tick: impl FnMut() -> Result<(), E>,
    ) -> Result<(Option<AxialExtent>, f64), E> {
        let mut within_tolerance = true;
        for pieces in core::mem::take(&mut self.pieces) {
            match self.halve(pieces, &mut tick)? {
                Some(within) => within_tolerance &= within,
                None => return Ok((None, self.rounding)),
            }
        }
        let met = self.lo.is_finite() && self.hi.is_finite();
        let read = met.then_some(AxialExtent {
            range: [self.lo, self.hi],
            within_tolerance,
        });
        Ok((read, self.rounding))
    }

    /// The height range of a piece's control points (weights above zero), which holds the
    /// piece's heights (the pin's `piece_axial_bounds`).
    fn hull(&self, piece: &[Hom]) -> Option<[f64; 2]> {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for h in piece {
            if h[3].is_nan() || h[3] <= 0.0 {
                return None;
            }
            let z = self.height(point_of(*h)?)?;
            lo = lo.min(z);
            hi = hi.max(z);
        }
        Some([lo, hi])
    }

    /// Whether `[lo, hi]` reaches past the range met by more than the tolerance.
    fn outside(&self, [lo, hi]: [f64; 2]) -> bool {
        lo < self.lo - self.tol || hi > self.hi + self.tol
    }

    /// One curve's pieces halved (the pin's `bezier_axial_extent`): `Some(false)` when the
    /// budget left a piece outside, `None` for a weight not above zero or a point not finite.
    fn halve<E>(
        &mut self,
        pieces: Vec<Vec<Hom>>,
        tick: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<bool>, E> {
        let mut todo: Vec<(Vec<Hom>, u32)> = Vec::new();
        for piece in pieces {
            let Some(hull) = self.hull(&piece) else {
                return Ok(None);
            };
            if self.outside(hull) {
                todo.push((piece, 0));
            }
        }
        let mut halved = 0usize;
        let mut within_tolerance = true;
        while let Some((c, depth)) = todo.pop() {
            let Some(hull) = self.hull(&c) else {
                return Ok(None);
            };
            if !self.outside(hull) {
                continue;
            }
            if depth >= MAX_HALVINGS || halved >= MAX_PIECES {
                within_tolerance = false;
                continue;
            }
            tick()?;
            halved += 1;
            let Some(halves) = self.half(&c) else {
                return Ok(None);
            };
            todo.extend(halves.into_iter().flatten().map(|h| (h, depth + 1)));
        }
        Ok(Some(within_tolerance))
    }

    /// The halves of a piece that reach outside once its middle point is met, the one reaching
    /// further out last, to be halved first.
    fn half(&mut self, c: &[Hom]) -> Option<[Option<Vec<Hom>>; 2]> {
        let (left, right) = split(c, 0.5).ok()?;
        if let Some(mid) = left.last() {
            if mid[3].is_nan() || mid[3] <= 0.0 {
                return None;
            }
            let h = self.height(point_of(*mid)?)?;
            self.meet(h);
        }
        let (l, r) = (self.hull(&left)?, self.hull(&right)?);
        let excess = |[a, b]: [f64; 2]| (self.lo - a).max(b - self.hi);
        Some(match (self.outside(l), self.outside(r)) {
            (true, true) if excess(l) >= excess(r) => [Some(right), Some(left)],
            (true, true) => [Some(left), Some(right)],
            (true, false) => [Some(left), None],
            (false, true) => [Some(right), None],
            (false, false) => [None, None],
        })
    }
}

impl Curve {
    /// How far the curve over `over` reaches from `origin` along `axis`, to within `tol`
    /// ([`AxialRange`] with this curve alone). `None` as [`AxialRange::new`],
    /// [`AxialRange::add`] and [`AxialRange::extent`].
    #[must_use]
    pub fn axial_extent(
        &self,
        over: Extent1d,
        origin: Point3,
        axis: UnitVec3,
        tol: f64,
    ) -> Option<AxialExtent> {
        let mut r = AxialRange::new(origin, axis, tol)?;
        r.add(self, over)?;
        r.extent()
    }
}

/// The sum of the sizes of a point's coordinates.
fn size_of(p: Point3) -> f64 {
    p.x.abs() + p.y.abs() + p.z.abs()
}

/// The point of a homogeneous control point, when its weight is not zero and it is finite.
fn point_of(h: Hom) -> Option<Point3> {
    let p = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    (h[3].abs() > f64::MIN_POSITIVE && p.is_finite()).then_some(p)
}

#[cfg(test)]
#[path = "axial_tests.rs"]
mod tests;
