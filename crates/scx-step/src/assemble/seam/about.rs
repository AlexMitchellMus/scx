// Written for solidcorex. Apache-2.0.
//! Angles about the axis of a cylinder, a cone or a sphere, read from the Bezier pieces of the
//! NURBS forms of a face's edges (the pin's `Perpendicular`, `Piece`, `padded`,
//! `angular_sign`, `overlapping_pairs`, `overlap`, `Blocked` and the kernel's
//! `ruling::angle_crossing`).
//!
//! A seam on such a face runs along the line at one angle about the axis (a ruling or a
//! meridian), and the angles a face's loops can reach are those of their pieces' control
//! hulls: a Bezier piece lies in the wedge of its control points' angles, widened by their
//! rounding and by the tolerance at the least radius the hull reaches. A piece whose angular
//! speed has one strict sign over its whole parameter (a Bernstein certificate of `A x A'`)
//! passes each angle of its arc once. So an angle no blocked arc reaches is certified clear,
//! with no sampling.
//!
//! Deviation from the pin: the pin measures angles from a direction it picks square to the
//! axis and offsets them by a vertex's surface parameter; here they are measured from the
//! surface's own frame, where an angle and the surface's `u` map one to the other by the
//! surface's quarter arcs ([`Arcs`]), so no offset is needed. The frame's angle 0 (a band with
//! nothing blocked) is then the surface's `u = 0`, where its form starts, instead of an
//! arbitrary direction.
use core::f64::consts::{PI, TAU};
use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, bezier};
use scx_surface::Surface;

/// How many times a piece that reaches half a turn is halved for an arc of its own (the pin's
/// `MAX_HALVINGS`).
const MAX_HALVINGS: u32 = 4;

/// `x` wrapped into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    x - (x / TAU).round() * TAU
}

/// Directions square to an axis, to measure angles about it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Perpendicular {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The surface's `u` round the turn: an angle's parameter and back.
    turn: Arcs,
}

/// A Bezier piece of an edge's NURBS form: the arc of angles about the axis it lies within, and
/// the way its angle runs along the edge (1 up, -1 down; `None` where it is not certainly one
/// way).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Piece {
    pub(super) arc: [f64; 2],
    /// How far its arc is widened where it blocks a seam ([`Perpendicular::span`]).
    pub(super) pad: f64,
    pub(super) runs: Option<i8>,
    /// Its parameters on the form, lowest first.
    pub(super) on: [f64; 2],
}

/// How a monotone piece's angle meets the angle of a seam ([`Perpendicular::meet`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Meet {
    /// The piece's angle reaches it at the form's parameter `t`, at `point`.
    At { point: Point3, t: f64 },
    /// It does not between the piece's ends.
    Misses,
}

impl Perpendicular {
    /// The frame of a cylinder's, a cone's or a sphere's axis, its angles the surface's `u`
    /// through its quarter arcs over its period in `u`.
    pub(super) fn of(surface: &Surface) -> Option<Self> {
        let frame = match surface {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            Surface::Sphere(s) => s.frame(),
            _ => return None,
        };
        let period = surface.domain().u.period()?;
        Some(Self::from_frame(frame, Arcs::turn(period)))
    }

    /// Angles about `frame`'s `z` from its `x` towards its `y`, `turn` their parameter.
    pub(super) fn from_frame(frame: &Frame, turn: Arcs) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            turn,
        }
    }

    /// The angle at the surface's `u`.
    pub(super) fn angle_at(&self, u: f64) -> f64 {
        self.turn.angle(u)
    }

    /// The surface's `u` at `angle`.
    pub(super) fn u_at(&self, angle: f64) -> f64 {
        self.turn.parameter(angle)
    }

    /// `p`'s angle about the axis.
    pub(super) fn angle(&self, p: Point3) -> f64 {
        let d = p - self.origin;
        fmath::atan2(d.dot(self.y), d.dot(self.x))
    }

    /// The Bezier pieces of an edge's NURBS `form` (none: the curve has no form): each piece's
    /// arc of angles and the way its angle runs, a piece that reaches half a turn in halves
    /// ([`MAX_HALVINGS`]); the whole turn where a hull is still not clear of the axis.
    pub(super) fn pieces(&self, form: Option<&NurbsCurve<3>>, tol: f64) -> Vec<Piece> {
        let whole = |on: [f64; 2]| {
            vec![Piece {
                arc: [0.0, TAU],
                pad: 0.0,
                runs: None,
                on,
            }]
        };
        let Some(form) = form else {
            return whole([0.0, 0.0]);
        };
        let d = form.domain();
        let Some(spans) = bezier_spans(form) else {
            return whole([d.min(), d.max()]);
        };
        let mut todo: Vec<([f64; 2], Vec<[f64; 4]>, u32)> =
            spans.into_iter().rev().map(|(on, h)| (on, h, 0)).collect();
        let mut out = Vec::new();
        while let Some(([s, t], piece, halvings)) = todo.pop() {
            if piece.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
                return whole([d.min(), d.max()]);
            }
            let points: Vec<Point3> = piece
                .iter()
                .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
                .collect();
            let Some((arc, pad)) = self.span(&points, tol) else {
                // A piece that reaches half a turn about the axis (a closed spline of two
                // pieces, each half way round) has no arc of its own: halved until each part
                // has.
                let middle = 0.5 * (s + t);
                let halves = bezier::split(&piece, 0.5);
                let (Ok((lo, hi)), true) =
                    (halves, halvings < MAX_HALVINGS && s < middle && middle < t)
                else {
                    return whole([d.min(), d.max()]);
                };
                todo.push(([middle, t], hi, halvings + 1));
                todo.push(([s, middle], lo, halvings + 1));
                continue;
            };
            // The homogeneous coordinates square to the axis: the angle of the piece's points.
            let flat: Vec<[f64; 2]> = piece
                .iter()
                .map(|h| {
                    let v = Vec3::new(
                        h[0] - self.origin.x * h[3],
                        h[1] - self.origin.y * h[3],
                        h[2] - self.origin.z * h[3],
                    );
                    [v.dot(self.x), v.dot(self.y)]
                })
                .collect();
            out.push(Piece {
                arc,
                pad,
                runs: angular_sign(&flat),
                on: [s, t],
            });
        }
        out
    }

    /// The arc of angles `[from, to]` (`to - from` under pi) that points spanning less than
    /// half a turn reach, measured from the first, and how far to widen it where it blocks a
    /// seam: its rounding (each angle's `atan2` and coordinates, `gamma` of the operations at
    /// the points' distance over their radius) and `tol` at the smallest radius the points'
    /// hull reaches (the least radius times the cosine of half the arc, as their convex hull
    /// lies within the wedge). `None` when a point is not finite or on the axis, or they reach
    /// half a turn.
    pub(super) fn span(&self, points: &[Point3], tol: f64) -> Option<([f64; 2], f64)> {
        let first = *points.first()?;
        let a0 = self.angle(first);
        let (mut lo, mut hi, mut least, mut far) = (0.0f64, 0.0f64, f64::INFINITY, 0.0f64);
        for &p in points {
            if !p.is_finite() {
                return None;
            }
            let d = p - self.origin;
            let r = fmath::hypot(d.dot(self.x), d.dot(self.y));
            if r.is_nan() || r <= 0.0 {
                return None;
            }
            let t = wrap(self.angle(p) - a0);
            if !t.is_finite() {
                return None;
            }
            (lo, hi, least, far) = (lo.min(t), hi.max(t), least.min(r), far.max(d.length() / r));
        }
        if (hi - lo).is_nan() || hi - lo >= PI {
            return None;
        }
        let r = least * fmath::cos(0.5 * (hi - lo));
        let pad = gamma(16) * (PI + far) + if tol > 0.0 { tol / r } else { 0.0 };
        (pad.is_finite() && r > 0.0).then_some(([a0 + lo, a0 + hi], pad))
    }

    /// A vertex loop's point as a blocked arc: its angle, widened as [`Self::span`] widens one.
    pub(super) fn point_arc(&self, p: Point3, tol: f64) -> [f64; 2] {
        match self.span(&[p], tol) {
            Some((arc, pad)) => padded(arc, pad),
            None => [0.0, TAU],
        }
    }

    /// Where the piece `[start, end]` of `form`, its angle monotone and under half a turn,
    /// reaches angle `theta`: bisected on the form's parameter until the interval stops
    /// shrinking (the kernel's `angle_crossing`). `None` where the form cannot be evaluated.
    pub(super) fn meet(
        &self,
        form: &NurbsCurve<3>,
        [start, end]: [f64; 2],
        theta: f64,
    ) -> Option<Meet> {
        let off = |at: f64| -> Option<(f64, Point3)> {
            let [x, y, z] = form.point(at, Approach::Above).ok()?;
            let point = Point3::new(x, y, z);
            Some((wrap(self.angle(point) - theta), point))
        };
        let ((off_start, at_start), (off_end, at_end)) = (off(start)?, off(end)?);
        if off_start == 0.0 {
            return Some(Meet::At {
                point: at_start,
                t: start,
            });
        }
        if off_end == 0.0 {
            return Some(Meet::At {
                point: at_end,
                t: end,
            });
        }
        // The wrap is at pi: a piece under half a turn whose offsets differ in sign across it
        // does not reach theta (its angle passes theta + pi instead).
        if off_start.signum() == off_end.signum() || (off_end - off_start).abs() >= PI {
            return Some(Meet::Misses);
        }
        let (mut lo, mut hi, mut off_lo) = (start, end, off_start);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            let (off_mid, _) = off(mid)?;
            if off_mid == 0.0 {
                (lo, hi) = (mid, mid);
                break;
            }
            if off_mid.signum() == off_lo.signum() {
                (lo, off_lo) = (mid, off_mid);
            } else {
                hi = mid;
            }
        }
        let mid = 0.5 * (lo + hi);
        off(mid).map(|(_, point)| Meet::At { point, t: mid })
    }
}

/// A Bezier piece's parameters on its form and its homogeneous control points.
type Span = ([f64; 2], Vec<[f64; 4]>);

/// The Bezier pieces of a clamped form, one a knot span: each span's parameters and its
/// homogeneous control points, cut out exactly by knot insertion ([`NurbsCurve::split`]).
fn bezier_spans(form: &NurbsCurve<3>) -> Option<Vec<Span>> {
    let homogeneous = |c: &NurbsCurve<3>| -> Vec<[f64; 4]> {
        match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => wp
                .iter()
                .zip(w)
                .map(|(p, &w)| [p[0], p[1], p[2], w])
                .collect(),
            _ => c.points().iter().map(|p| [p[0], p[1], p[2], 1.0]).collect(),
        }
    };
    let degree = form.degree();
    if degree == 0 {
        return None;
    }
    let mut out = Vec::new();
    let mut rest = form.clone();
    loop {
        let d = rest.domain();
        let (lo, hi) = (d.min(), d.max());
        if lo.is_nan() || hi.is_nan() || lo >= hi {
            return None;
        }
        let cut = rest.knots().iter().copied().find(|&k| k > lo && k < hi);
        let Some(cut) = cut else {
            let h = homogeneous(&rest);
            if h.len() != degree + 1 {
                return None;
            }
            out.push(([lo, hi], h));
            return Some(out);
        };
        let (left, right) = rest.split(cut).ok()?;
        let h = homogeneous(&left);
        if h.len() != degree + 1 {
            return None;
        }
        out.push(([lo, cut], h));
        rest = right;
    }
}

/// `arc` widened by `pad` at both ends; the whole turn where that reaches round.
pub(super) fn padded([a, b]: [f64; 2], pad: f64) -> [f64; 2] {
    if (b - a + 2.0 * pad).is_nan() || b - a + 2.0 * pad >= TAU {
        return [0.0, TAU];
    }
    [a - pad, b + pad]
}

impl Piece {
    /// The arc the piece blocks: its own, widened by its pad.
    pub(super) fn blocked(&self) -> [f64; 2] {
        padded(self.arc, self.pad)
    }
}

/// The sign of the angular speed of the planar Bezier curve with homogeneous control points
/// `a` (`x w`, `y w` about the axis; the angle of the point is the angle of these): `A x A'`,
/// a polynomial of degree `2n - 1` whose Bernstein coefficients are
/// `sum_{i+j=k} C(n,i) C(n-1,j) / C(2n-1,k) n (a_i x (a_{j+1} - a_j))`. All of one strict sign:
/// the angle runs that way over the whole piece. A coefficient's sign counts only where it
/// exceeds its rounding, `gamma` of the sum of its terms' magnitudes (a ruling's coefficients
/// are 0, computed as a rounding either way): otherwise `None`.
pub(super) fn angular_sign(a: &[[f64; 2]]) -> Option<i8> {
    let n = a.len().checked_sub(1).filter(|n| *n > 0)?;
    #[allow(clippy::cast_precision_loss)]
    let binomial = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    // Each coefficient: n + 1 terms of a binomial ratio (3n operations at most), a difference,
    // a cross product and the sum.
    let bound = gamma(6 * n + 8);
    let mut sign = 0i8;
    for k in 0..2 * n {
        let (mut c, mut size) = (0.0, 0.0);
        for i in 0..=n.min(k) {
            let j = k - i;
            if j > n - 1 {
                continue;
            }
            let (Some(&ai), Some(&aj), Some(&aj1)) = (a.get(i), a.get(j), a.get(j + 1)) else {
                return None;
            };
            #[allow(clippy::cast_precision_loss)]
            let f = binomial(n, i) * binomial(n - 1, j) / binomial(2 * n - 1, k) * n as f64;
            let (d0, d1) = (aj1[0] - aj[0], aj1[1] - aj[1]);
            c += f * (ai[0] * d1 - ai[1] * d0);
            size += f
                * (ai[0].abs() * (aj1[1].abs() + aj[1].abs())
                    + ai[1].abs() * (aj1[0].abs() + aj[0].abs()));
        }
        if !(c.is_finite() && size.is_finite()) {
            return None;
        }
        let s = if c > bound * size {
            1
        } else if c < -bound * size {
            -1
        } else {
            return None;
        };
        if sign != 0 && s != sign {
            return None;
        }
        sign = s;
    }
    Some(sign)
}

/// The pairs `(i, j)`, `i < j`, of pieces whose arcs may share an angle ([`overlap`]), found by
/// a sweep over the arcs' starts instead of every pair: each arc (under half a turn) is laid on
/// the line from its start taken in `[0, 2 pi)`, and once more a turn before and after, so two
/// arcs that meet across a whole turn meet there too; sorted by start, an arc meets those
/// still open when it starts (an end at its start included).
pub(super) fn overlapping_pairs(pieces: &[Piece]) -> Vec<(usize, usize)> {
    let mut laid: Vec<(f64, f64, usize)> = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        let [a, b] = p.arc;
        let start = a.rem_euclid(TAU);
        if !(start.is_finite() && (b - a).is_finite()) {
            continue;
        }
        for shift in [-TAU, 0.0, TAU] {
            laid.push((start + shift, start + shift + (b - a), i));
        }
    }
    laid.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut open: Vec<(f64, usize)> = Vec::new();
    let mut pairs = std::collections::BTreeSet::new();
    for (start, end, i) in laid {
        open.retain(|(e, _)| *e >= start);
        for &(_, j) in &open {
            if i != j {
                pairs.insert((i.min(j), i.max(j)));
            }
        }
        open.push((end, i));
    }
    pairs.into_iter().collect()
}

/// The angles two arcs both reach (none, one arc, or two where they meet round both ends).
pub(super) fn overlap(p: [f64; 2], q: [f64; 2]) -> Vec<[f64; 2]> {
    let w1 = p[1] - p[0];
    let s = (q[0] - p[0]).rem_euclid(TAU);
    let e = s + (q[1] - q[0]);
    let mut out = Vec::new();
    for shift in [0.0, -TAU] {
        let (lo, hi) = ((s + shift).max(0.0), (e + shift).min(w1));
        if lo <= hi {
            out.push([p[0] + lo, p[0] + hi]);
        }
    }
    out
}

/// Arcs of angle about an axis that a seam must keep clear of ([`super::Assembler`]'s
/// `blocked_angles`).
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct Blocked {
    pub(super) arcs: Vec<[f64; 2]>,
}

impl Blocked {
    /// `angle` is outside every arc.
    pub(super) fn clear(&self, angle: f64) -> bool {
        self.arcs
            .iter()
            .all(|[a, b]| (angle - a).rem_euclid(TAU) > b - a)
    }

    /// The middle of the widest range of angles no arc reaches, if any is left (with no arcs,
    /// the frame's angle 0), by [`super::widest_free`] on the arcs as fractions of a turn.
    pub(super) fn widest_clear(&self) -> Option<f64> {
        if self.arcs.is_empty() {
            return Some(0.0);
        }
        let spans: Vec<(f64, f64)> = self
            .arcs
            .iter()
            .map(|[a, b]| {
                let s = a.rem_euclid(TAU) / TAU;
                (s, s + (b - a) / TAU)
            })
            .collect();
        super::widest_free(&spans, 0.0).map(|m| m * TAU)
    }
}

#[cfg(test)]
mod tests;
