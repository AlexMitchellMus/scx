// Written for solidcorex. Apache-2.0.
// After solidcore at commit ba1011fe0d: `solidcore-kernel/src/sweep/skin_ends.rs`
// (`drafted_rider`, `draft_piece`, `DraftPiece`, #27691).
// Upstream record (verbatim from there): Upstream: none (not in SMLib).
// Changes: a section's pieces are read off its own segments by type (a line, a circle arc),
// and a free-form segment as the line or arc `Segment::exact_form` proves it, not fitted
// through nine samples within the model tolerance; each span of the section's curve takes the
// piece its middle lies on. The refusals are typed ([`DraftMiss`]).

//! A drafted loft end's rider ([`LoftEnd::Drafted`](super::LoftEnd::Drafted)): the end
//! section's curve with each control point moved by its drafted direction. The rider less
//! the section is the end's derivative field at unit length.
//!
//! **The field.** The end leaves along `n` (unit, into the loft at the start, past it at the
//! end) at draft 0. At a draft `a`, a point `P` of a piece of the section leaves along
//! `cos a n + sin a m(P)`, `m` the section's outward normal in its plane (outward from its
//! winding about `n`): on a line one vector; on a circle arc about `c` of radius `r`,
//! `(P - c) / r` signed, which is affine in `P`. A rational arc's homogeneous field
//! `sum N_j w_j (cos a n + sin a (P_j - c) / r)` is then `W (cos a n + sin a m)` at every point
//! of the arc, so the skin leaves along the cone's rulings all along it, however the arc is
//! held. The pieces are the curve's spans between the knots it passes through (of full
//! multiplicity). A control point on such a knot (its Greville abscissa there) takes the
//! direction both pieces give where they join smoothly, and at a corner of two lines the line
//! the two drafted planes share, of the same height along `n`: `e cos a / (e . n)`.
//!
//! **Refused** ([`LoftRefusal::DraftNotExact`]): a section that does not wind about `n`; a
//! piece that is neither a line nor a circle arc, by type or as proved; a corner where an arc
//! meets another piece; a corner of two lines whose drafted planes share no line that rises.

use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;

use scx_nurbs::CompatibleCurves;

use super::error::{DraftMiss, End, LoftDefect, LoftError, LoftRefusal};
use super::runs::moved;
use super::section::{Piece, Placed, area_centroid};

/// One smooth piece of a drafted end's section, in space: a line, its outward normal; or a
/// circle arc, its centre, radius and which way its outward normal runs (`1` away from the
/// centre, `-1` towards it).
#[derive(Clone, Copy, Debug)]
enum DraftPiece {
    Line {
        tangent: Vec3,
        outward: Vec3,
    },
    Arc {
        centre: Point3,
        radius: f64,
        away: f64,
    },
}

impl DraftPiece {
    /// The drafted direction at a control point `p` of the piece (not of unit length off the
    /// curve): `cos a n + sin a m(p)`.
    fn at(&self, p: Point3, n: Vec3, (cos, sin): (f64, f64)) -> Vec3 {
        match *self {
            Self::Line { outward, .. } => n * cos + outward * sin,
            Self::Arc {
                centre,
                radius,
                away,
            } => n * cos + (p - centre) * (sin * away / radius),
        }
    }
}

/// A drafted end's section as given: placed, and written as the skin's row on its own knots
/// (the pin builds the rider on the section before the sections are made compatible).
#[derive(Debug, Clone)]
pub(super) struct DraftEnd {
    pub(super) placed: Placed,
    pub(super) curve: NurbsCurve<3>,
}

impl DraftEnd {
    /// The end's unit field on `row` (the end section made compatible with the others):
    /// each control point's drafted direction, the [`rider`] refined as `row` was, less the
    /// row. `n` the unit direction the end leaves along at draft 0, `angle` its draft
    /// (the pin's `angle * toward`: as given at the start, the other way at the end).
    ///
    /// # Errors
    ///
    /// As [`rider`]; a defect where `row` is not the section refined.
    pub(super) fn field(
        &self,
        end: End,
        row: &NurbsCurve<3>,
        n: Vec3,
        angle: f64,
        res: f64,
    ) -> Result<Vec<Vec3>, LoftError> {
        let rider = rider(end, &self.placed, &self.curve, n, angle, res)?;
        let both = CompatibleCurves::from_curves(&[row.clone(), rider])?;
        let defect = || LoftError::Defect(LoftDefect::Matching);
        let (Some(on), Some(rider)) = (both.curve(0), both.curve(1)) else {
            return Err(defect());
        };
        // The row already on the refined knots: refining it again adds none.
        if on.knots() != row.knots() || on.degree() != row.degree() {
            return Err(defect());
        }
        Ok(row
            .points()
            .iter()
            .zip(rider.points())
            .map(|(p, m)| Point3::from_array(*m) - Point3::from_array(*p))
            .collect())
    }
}

/// The rider of a drafted end at `end` of the loft: `curve` (the end section `placed` as the
/// skin's row, before it is made compatible with the others) with each control point moved by
/// its drafted direction at the draft `angle`, `n` the unit direction the end leaves along at
/// draft 0 ([module](self)). On the curve's knots and weights.
///
/// # Errors
///
/// [`LoftRefusal::DraftNotExact`] as the [module](self) names; a defect for a curve whose
/// spans the section's pieces do not cover.
pub(super) fn rider(
    end: End,
    placed: &Placed,
    curve: &NurbsCurve<3>,
    n: Vec3,
    angle: f64,
    res: f64,
) -> Result<NurbsCurve<3>, LoftError> {
    let miss = |why| LoftError::Refused(LoftRefusal::DraftNotExact { end, why });
    let defect = || LoftError::Defect(LoftDefect::Matching);
    // The winding about `n`: the loop's signed area in its own axes, turned to `n`.
    let (area, _) = area_centroid(&placed.pieces);
    let facing = placed.a.cross(placed.s).dot(n);
    let turn = area * facing;
    if !(turn != 0.0 && turn.is_finite()) {
        return Err(miss(DraftMiss::NoWinding));
    }
    let sense = turn.signum();
    // Each piece as a line or an arc in space, outward from the winding.
    let pieces: Vec<(Segment, Option<DraftPiece>)> = placed
        .pieces
        .iter()
        .map(|p| {
            let seg = p.segment().ok_or_else(defect)?;
            Ok((seg, draft_piece(placed, p, &seg, n, sense, res)))
        })
        .collect::<Result<_, LoftError>>()?;
    let p = curve.degree();
    let kv = curve.knot_vector();
    let dom = curve.domain();
    let (u0, u1) = (dom.min(), dom.max());
    let span = u1 - u0;
    if !(span > 0.0 && span.is_finite()) {
        return Err(defect());
    }
    // The knots the curve passes through: the pieces' ends.
    let mut breaks = vec![u0];
    breaks.extend(
        kv.breakpoints()
            .filter(|&(u, m)| m >= p && u > u0 && u < u1)
            .map(|(u, _)| u),
    );
    breaks.push(u1);
    // Each span's piece: the one its middle lies on.
    let mut spans = Vec::with_capacity(breaks.len() - 1);
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let mid = curve
            .point(0.5 * (a + b), scx_nurbs::Approach::Above)
            .map_err(|_| defect())?;
        let q = placed.local(Point3::from_array(mid));
        let nearest = nearest_piece(&pieces, q).ok_or_else(defect)?;
        let piece = pieces
            .get(nearest)
            .and_then(|(_, d)| *d)
            .ok_or_else(|| miss(DraftMiss::NotLineOrArc))?;
        spans.push(piece);
    }
    let (sin, cos) = fmath::sin_cos(angle);
    let over = 1.0 / p.max(1) as f64;
    let knots = curve.knots();
    let last = spans.len().saturating_sub(1);
    let mut moved_to = Vec::with_capacity(curve.points().len());
    for (j, cp) in curve.points().iter().enumerate() {
        let window = knots.get(j + 1..=j + p).ok_or_else(defect)?;
        let greville = window.iter().sum::<f64>() * over;
        let at = Point3::from_array(*cp);
        let on_break = breaks
            .iter()
            .position(|b| (greville - b).abs() <= 1e-12 * span);
        let d = if let Some(b) = on_break {
            // (the closed curve's ends are one point between its last piece and its first)
            let before = if b == 0 { last } else { b - 1 };
            let after = if b + 1 == breaks.len() { 0 } else { b };
            let (Some(pa), Some(pb)) = (spans.get(before), spans.get(after)) else {
                return Err(defect());
            };
            let (da, db) = (pa.at(at, n, (cos, sin)), pb.at(at, n, (cos, sin)));
            if (da - db).length() <= 1e-9 {
                da
            } else if let (
                DraftPiece::Line { tangent: ta, .. },
                DraftPiece::Line { tangent: tb, .. },
            ) = (pa, pb)
            {
                // The line both drafted planes share, risen as far as the planes' rulings.
                let e = ta.cross(da).cross(tb.cross(db));
                let h = e.dot(n);
                if !(h.abs() > 1e-9 * e.length() && h.is_finite()) {
                    return Err(miss(DraftMiss::NoRise));
                }
                e * (cos / h)
            } else {
                return Err(miss(DraftMiss::ArcCorner));
            }
        } else {
            let k = breaks
                .windows(2)
                .position(|w| matches!(w, [a, b] if greville > *a && greville < *b))
                .ok_or_else(defect)?;
            spans.get(k).ok_or_else(defect)?.at(at, n, (cos, sin))
        };
        let to = at + d;
        if !to.is_finite() {
            return Err(defect());
        }
        moved_to.push(to);
    }
    moved(curve, |k| moved_to.get(k).copied())
}

/// The piece of `pieces` whose segment lies nearest the point `q` of the section's plane.
fn nearest_piece(pieces: &[(Segment, Option<DraftPiece>)], q: Point2) -> Option<usize> {
    pieces
        .iter()
        .enumerate()
        .filter_map(|(k, (s, _))| s.distance_to(q).map(|d| (k, d)))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(k, _)| k)
}

/// The piece `piece` of `placed` (its segment `seg`) as a drafted end follows it: a line, or a
/// circle arc, by type or as [`Segment::exact_form`] proves it within `res`; outward from the
/// winding `sense` about `n`. `None` for any other.
fn draft_piece(
    placed: &Placed,
    piece: &Piece,
    seg: &Segment,
    n: Vec3,
    sense: f64,
    res: f64,
) -> Option<DraftPiece> {
    let proved = match piece {
        Piece::Free { .. } => seg.exact_form(res),
        _ => *seg,
    };
    let world = |p: Point2| placed.world(p);
    match proved {
        Segment::Line { start, end } => {
            let tangent: Vec3 = (world(end) - world(start)).normalized()?.into();
            let outward: Vec3 = tangent.cross(n).normalized()?.into();
            Some(DraftPiece::Line {
                tangent,
                outward: outward * sense,
            })
        }
        Segment::Arc { centre, .. } | Segment::Circle { centre, .. } => {
            let radius = (proved.start() - centre).length();
            let mid = proved.point_at(0.5);
            let t = proved.derivative_at(0.5);
            let tangent = placed.a * t.x + placed.s * t.y;
            let outward: Vec3 = tangent.cross(n).normalized()?.into();
            let outward = outward * sense;
            let c = world(centre);
            let away = if (world(mid) - c).dot(outward) > 0.0 {
                1.0
            } else {
                -1.0
            };
            (radius > res && radius.is_finite()).then_some(DraftPiece::Arc {
                centre: c,
                radius,
                away,
            })
        }
        _ => None,
    }
}
