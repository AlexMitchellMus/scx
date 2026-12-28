// Written for solidcorex. Apache-2.0.
//! Named sets of bounded curves in a part's wireframe representation (ISO 10303-42).

use core::f64::consts::{FRAC_PI_2, TAU};
use core::fmt;

use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};

use super::{WriteError, geometry, r, refs, s};
use crate::curves::{LETTERS, MAX_CURVE_SETS, MAX_CURVES, weight};
use crate::geom::FURTHEST_ANGLE;

/// A named set in the part's own coordinates. Each member is independent. A set
/// carries no connectivity, so two neighbours can have a gap between them.
#[derive(Clone, Debug)]
pub struct CurveSet<'a> {
    /// Name of the `GEOMETRIC_CURVE_SET`.
    pub name: &'a str,
    /// Its members, in the order to write them. An empty set is refused.
    pub curves: Vec<CurveUse<'a>>,
}

/// One bounded use of a line, circle, ellipse or B-spline, in millimetres and radians.
/// A circular arc is a use of a circle over part of a turn. A full turn can start at
/// any angle. Uses may share a basis and run opposite ways.
///
/// Read back it has the same points, in the order of the use. Its interval is the same on a
/// circle, a spline and an ellipse whose x axis is the longer, unless the use is reversed. A
/// line is read by the millimetre along it, and an ellipse by its longer axis.
#[derive(Clone, Copy, Debug)]
pub struct CurveUse<'a> {
    /// Name of this use, empty for an unnamed member.
    pub name: &'a str,
    /// The basis in the part's frame.
    pub curve: &'a Curve,
    /// An interval of positive length on the given curve, within the knots for a spline and of
    /// one turn at most on a circle or an ellipse.
    pub range: Extent1d,
    /// Run from the high parameter to the low one.
    pub reversed: bool,
}

/// Why a set or one of its members cannot be written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum CurveCause {
    /// A set without a member.
    Empty,
    /// A curve other than the supported kinds, or one with no exact file form.
    Unsupported,
    /// No positive interval, an end outside the spline domain, more than one turn of a circle
    /// or an ellipse, or unrepresentable trims.
    Interval,
    /// The file would exceed the reader's [`MAX_CURVE_SETS`] or [`MAX_CURVES`].
    Limit,
    /// The exchange structure refused a record.
    Exchange(Box<P21Error>),
}

impl CurveCause {
    pub(super) fn kind(&self) -> ErrorKind {
        match self {
            Self::Empty | Self::Interval => ErrorKind::Refused,
            Self::Unsupported => ErrorKind::Unsupported,
            Self::Limit => ErrorKind::Exhausted,
            Self::Exchange(e) => e.kind(),
        }
    }

    pub(super) const fn name(&self) -> &'static str {
        match self {
            Self::Empty => "step_write_curve_empty",
            Self::Unsupported => "step_write_curve_unsupported",
            Self::Interval => "step_write_curve_interval",
            Self::Limit => "step_write_curve_limit",
            Self::Exchange(_) => "step_write_curve_exchange",
        }
    }
}

impl fmt::Display for CurveCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("the set has no curves"),
            Self::Unsupported => f.write_str("the curve has no supported exact form"),
            Self::Interval => f.write_str("the curve cannot be trimmed to this interval"),
            Self::Limit => f.write_str("the sets exceed the file's free curve limit"),
            Self::Exchange(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for CurveCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Exchange(e) => Some(e.as_ref()),
            _ => None,
        }
    }
}

impl From<P21Error> for CurveCause {
    fn from(e: P21Error) -> Self {
        Self::Exchange(Box::new(e))
    }
}

impl CurveUse<'_> {
    /// The file's trims. A line's vector retains its magnitude. An ellipse whose longer
    /// axis was y is written with y as the first axis (see `geometry::curve`), so the
    /// angle measured from that axis is a quarter turn less.
    fn trims(self) -> Result<[f64; 2], CurveCause> {
        let (lo, hi) = (self.range.min(), self.range.max());
        if lo >= hi || !self.range.length().is_finite() {
            return Err(CurveCause::Interval);
        }
        let shift = match self.curve {
            Curve::Line(_) => 0.0,
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let turn = matches!(self.curve, Curve::Ellipse(e) if e.semi_y() > e.semi_x());
                let shift = if turn { FRAC_PI_2 } else { 0.0 };
                // The trims of a closed curve are points of it (ISO 10303-42), so a file cannot
                // say how many times round, and readers differ on a turn and a half. A whole turn
                // from any start may be a rounding of its ends longer.
                let rounding = 2.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(TAU);
                if hi - lo > TAU + rounding {
                    return Err(CurveCause::Interval);
                }
                if (lo - shift).abs().max((hi - shift).abs()) > FURTHEST_ANGLE
                    || lo - shift >= hi - shift
                {
                    return Err(CurveCause::Interval);
                }
                shift
            }
            Curve::Nurbs(n) => {
                if lo < n.domain().min() || hi > n.domain().max() {
                    return Err(CurveCause::Interval);
                }
                0.0
            }
            _ => return Err(CurveCause::Unsupported),
        };
        let ends = [lo, hi].map(|t| self.curve.point(t));
        if ends.iter().any(|p| !p.is_finite())
            || (matches!(self.curve, Curve::Line(_)) && ends[0] == ends[1])
        {
            return Err(CurveCause::Interval);
        }
        let mut trims = [lo - shift, hi - shift];
        if self.reversed {
            trims.reverse();
        }
        Ok(trims)
    }

    fn write(self, w: &mut Writer) -> Result<u64, CurveCause> {
        let [first, last] = self.trims()?;
        let geometry = geometry::curve(self.curve).map_err(|_| CurveCause::Unsupported)?;
        // Share only the basis. A SET would swallow a repeated use with the same entity id.
        let basis = p42::curve(w, &geometry)?;
        let trim = |t| Param::List(vec![Param::typed("PARAMETER_VALUE", Param::Real(t))]);
        let sense = Param::Enum(if self.reversed { "F" } else { "T" }.into());
        let params = vec![
            s(self.name),
            r(basis),
            trim(first),
            trim(last),
            sense,
            Param::Enum("PARAMETER".into()),
        ];
        Ok(w.add_distinct(Instance::simple("TRIMMED_CURVE", params))?)
    }
}

/// What the reader follows across all parts. Each use has its own trim, so it pays
/// for its basis even where another use has the same one.
#[derive(Default)]
pub(super) struct Counts {
    sets: usize,
    curves: usize,
}

impl Counts {
    pub(super) fn write(
        &mut self,
        w: &mut Writer,
        part: usize,
        sets: &[CurveSet<'_>],
        stop: &Stop,
    ) -> Result<Vec<u64>, WriteError> {
        let mut ids = Vec::new();
        for (set, given) in sets.iter().enumerate() {
            let at = |curve, cause| WriteError::Curve {
                part,
                set,
                curve,
                cause,
            };
            if given.curves.is_empty() {
                return Err(at(None, CurveCause::Empty));
            }
            if self.sets >= MAX_CURVE_SETS {
                return Err(at(None, CurveCause::Limit));
            }
            self.sets += 1;
            let mut members = Vec::new();
            for (i, entry) in given.curves.iter().enumerate() {
                if stop.is_set() {
                    return Err(WriteError::Cancelled);
                }
                let points = match entry.curve {
                    Curve::Nurbs(n) => n.points().len(),
                    _ => 0,
                };
                self.curves += 1 + entry.name.len() / LETTERS + weight(points);
                if self.curves > MAX_CURVES {
                    return Err(at(Some(i), CurveCause::Limit));
                }
                members.push(entry.write(w).map_err(|e| at(Some(i), e))?);
            }
            let item = Instance::simple("GEOMETRIC_CURVE_SET", vec![s(given.name), refs(&members)]);
            ids.push(w.add_distinct(item).map_err(|e| at(None, e.into()))?);
        }
        Ok(ids)
    }
}
