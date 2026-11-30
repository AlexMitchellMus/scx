// Written for solidcorex. Apache-2.0.
//! Ellipse arcs and cubic Béziers in a region: one parameter `s` in `[0, 1]` over every kind
//! of segment, enclosures of a piece of it rounded outward, and the region's decisions on
//! them by subdivision (research 78, task `TA3b`).
//!
//! A line is `a + s (b - a)`; an arc, a circle or an ellipse arc is
//! `c + A cos φ + B sin φ` with `φ = φ0 + s Δ` (an arc's `A` and `B` the band of radii its two
//! ends allow, as [`crate::contact`] reads it); a cubic is its Bernstein form. A piece's points
//! are enclosed by the natural interval form met with the mean-value form
//! `P(m) + (s - m) P'(s)`, so a box shrinks with the piece's length squared.
//!
//! An ellipse arc stands for the ellipse between the parameters of its two ends (each `φ`
//! rounded once from the given point, `atan2(y / b, x / a)` in the ellipse's axes): its
//! ends lie within the resolution of its curve, and the short bridge from each given end to
//! the curve is part of the loop. An arc's angles are widened by a few ulps, so its pieces
//! hold the arc between the exact directions of its ends.
//!
//! Two segments are apart when every pair of pieces is proved more than the resolution apart
//! or lies within a shared joint's neighbourhood, after subdivision; a pair still undecided
//! when both pieces are smaller than a sixteenth of the resolution, or when the work cap is
//! reached, is reported touching. A crossing is not told from a touch here (both refuse
//! the region).

use core::f64::consts::TAU;

use scx_num::certified::Verdict;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, greater};
use crate::contact::{Contact, Shape};
use crate::error::{LoopId, SegmentRef};
use crate::region::Region;
use crate::segment::Segment;

/// The most pairs of pieces a contact looks at before it reports the pair touching.
pub(crate) const MAX_PIECE_PAIRS: usize = 1 << 16;

/// A segment over `s` in `[0, 1]`.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Param {
    Line {
        a: IP,
        d: IP,
    },
    Conic {
        c: IP,
        ax: IP,
        bx: IP,
        phi0: Iv,
        sweep: Iv,
    },
    Cubic {
        p: [IP; 4],
    },
}

fn widened(x: f64) -> Iv {
    let e = 4.0 * f64::EPSILON * (1.0 + x.abs());
    Iv(Ivl::new(x - e, x + e))
}

/// The sweep from `phi0` to `phi1` in `sense`: in `(0, 2π]` counter-clockwise, `[-2π, 0)`
/// clockwise.
pub(crate) fn sweep(phi0: f64, phi1: f64, sense: Sense) -> f64 {
    let mut d = phi1 - phi0;
    match sense {
        Sense::Forward => {
            while d <= 0.0 {
                d += TAU;
            }
            while d > TAU {
                d -= TAU;
            }
        }
        Sense::Reversed => {
            while d >= 0.0 {
                d -= TAU;
            }
            while d < -TAU {
                d += TAU;
            }
        }
    }
    d
}

/// An ellipse's parameter at `p`: `atan2(y / b, x / a)` in its axes, rounded once.
pub(crate) fn ellipse_phi(
    centre: Point2,
    major: scx_num::vector2d::Vec2,
    ratio: f64,
    p: Point2,
) -> f64 {
    let (dx, dy) = (p.x - centre.x, p.y - centre.y);
    let a2 = major.x * major.x + major.y * major.y;
    let x = (dx * major.x + dy * major.y) / a2;
    let y = (dy * major.x - dx * major.y) / (a2 * ratio);
    fmath::atan2(y, x)
}

impl Param {
    pub(crate) fn of(seg: &Segment) -> Self {
        match *seg {
            Segment::Line { start, end } => {
                let a = IP::exact(start);
                Self::Line {
                    a,
                    d: IP::exact(end).sub(a),
                }
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let ic = IP::exact(centre);
                let r = IP::exact(start)
                    .sub(ic)
                    .norm2()
                    .sqrt()
                    .hull(IP::exact(end).sub(ic).norm2().sqrt());
                let p0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let p1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
                Self::circle(ic, r, widened(p0), widened(sweep(p0, p1, sense)))
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => {
                let ic = IP::exact(centre);
                let s = seg.start();
                let r = Iv::exact(radius).hull(IP::exact(s).sub(ic).norm2().sqrt());
                Self::circle(ic, r, Iv::exact(0.0), widened(sense.sign() * TAU))
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let ax = IP::exact(Point2::new(major.x, major.y));
                let bx = ax.perp().scale(Iv::exact(ratio));
                let p0 = ellipse_phi(centre, major, ratio, start);
                let p1 = ellipse_phi(centre, major, ratio, end);
                Self::Conic {
                    c: IP::exact(centre),
                    ax,
                    bx,
                    phi0: Iv::exact(p0),
                    sweep: Iv::exact(sweep(p0, p1, sense)),
                }
            }
            Segment::Cubic { start, c1, c2, end } => Self::Cubic {
                p: [
                    IP::exact(start),
                    IP::exact(c1),
                    IP::exact(c2),
                    IP::exact(end),
                ],
            },
        }
    }

    fn circle(c: IP, r: Iv, phi0: Iv, sweep: Iv) -> Self {
        let zero = Iv::exact(0.0);
        Self::Conic {
            c,
            ax: IP { x: r, y: zero },
            bx: IP { x: zero, y: r },
            phi0,
            sweep,
        }
    }

    /// The natural enclosure of the point at `s`.
    pub(crate) fn point(&self, s: Iv) -> IP {
        match *self {
            Self::Line { a, d } => a.add(d.scale(s)),
            Self::Conic {
                c,
                ax,
                bx,
                phi0,
                sweep,
            } => {
                let (sn, cs) = Trig::sin_cos((phi0 + sweep * s).0);
                c.add(ax.scale(Iv(cs))).add(bx.scale(Iv(sn)))
            }
            Self::Cubic { p } => {
                let t = Iv::exact(1.0) - s;
                let three = Iv::exact(3.0);
                let w = [t * t * t, three * t * t * s, three * t * s * s, s * s * s];
                p[0].scale(w[0])
                    .add(p[1].scale(w[1]))
                    .add(p[2].scale(w[2]))
                    .add(p[3].scale(w[3]))
            }
        }
    }

    /// The natural enclosure of `dP/ds` at `s`.
    pub(crate) fn deriv(&self, s: Iv) -> IP {
        match *self {
            Self::Line { d, .. } => d,
            Self::Conic {
                ax,
                bx,
                phi0,
                sweep,
                ..
            } => {
                let (sn, cs) = Trig::sin_cos((phi0 + sweep * s).0);
                bx.scale(Iv(cs)).sub(ax.scale(Iv(sn))).scale(sweep)
            }
            Self::Cubic { p } => {
                let t = Iv::exact(1.0) - s;
                let d = [p[1].sub(p[0]), p[2].sub(p[1]), p[3].sub(p[2])];
                let two = Iv::exact(2.0);
                d[0].scale(t * t)
                    .add(d[1].scale(two * t * s))
                    .add(d[2].scale(s * s))
                    .scale(Iv::exact(3.0))
            }
        }
    }

    /// A box holding every point of the piece over `[s0, s1]`: the natural form met with
    /// the mean-value form.
    pub(crate) fn enclose(&self, s0: f64, s1: f64) -> IP {
        let s = Iv(Ivl::new(s0, s1));
        let nat = self.point(s);
        let m = s0 + 0.5 * (s1 - s0);
        let mv = self
            .point(Iv::exact(m))
            .add(self.deriv(s).scale(s - Iv::exact(m)));
        IP {
            x: meet(nat.x, mv.x),
            y: meet(nat.y, mv.y),
        }
    }

    /// The point at `s`, to the nearest float of its enclosure's middle.
    pub(crate) fn at(&self, s: f64) -> Point2 {
        let p = self.point(Iv::exact(s));
        Point2::new(p.x.0.mid(), p.y.0.mid())
    }
}

/// The intersection of two enclosures of one value (either alone when they miss, which
/// only rounding can cause).
fn meet(a: Iv, b: Iv) -> Iv {
    let (lo, hi) = (a.0.lo.max(b.0.lo), a.0.hi.min(b.0.hi));
    if lo <= hi { Iv(Ivl::new(lo, hi)) } else { a }
}

/// The segment a [`Shape`] was made from, as a parameter.
pub(crate) fn param_of_shape(s: &Shape) -> Param {
    match s {
        Shape::Line(l) => Param::of(&Segment::line(l.a, l.b)),
        Shape::Arc(g) => {
            let p0 = fmath::atan2(g.s.y - g.c.y, g.s.x - g.c.x);
            let sw = if g.full {
                TAU
            } else {
                let p1 = fmath::atan2(g.e.y - g.c.y, g.e.x - g.c.x);
                sweep(p0, p1, Sense::Forward)
            };
            Param::circle(IP::exact(g.c), g.r, widened(p0), widened(sw))
        }
        Shape::General(seg) => Param::of(seg),
    }
}

/// A length over which the segment stays within the resolution of its tangent, squared
/// over the resolution: the radius for an arc, the largest radius of curvature `a^2 / b`
/// for an ellipse, the box's diagonal for a cubic, 0 for a line.
fn reach(s: &Shape) -> f64 {
    match s {
        Shape::Line(_) => 0.0,
        Shape::Arc(g) => g.r.hi(),
        Shape::General(Segment::Ellipse { major, ratio, .. }) => {
            let a = major.length();
            let b = a * ratio;
            (a * a / b).max(b * b / a)
        }
        Shape::General(_) => {
            let b = s.bbox(0.0);
            fmath::hypot(b[1] - b[0], b[3] - b[2])
        }
    }
}

fn width(b: &IP) -> f64 {
    (b.x.0.hi - b.x.0.lo).max(b.y.0.hi - b.y.0.lo)
}

/// The two boxes are proved more than `res` apart.
fn boxes_apart(a: &IP, b: &IP, res: Iv) -> bool {
    let gap = |p: Iv, q: Iv| {
        let g1 = Iv::exact(q.0.lo) - Iv::exact(p.0.hi);
        let g2 = Iv::exact(p.0.lo) - Iv::exact(q.0.hi);
        let lo = g1.0.lo.max(g2.0.lo).max(0.0);
        Iv::exact(lo)
    };
    let (gx, gy) = (gap(a.x, b.x), gap(a.y, b.y));
    greater(gx.sq() + gy.sq(), res.sq()) == Verdict::Yes
}

/// The box lies within `rho` of `j`: its farthest corner is proved closer.
fn within(b: &IP, j: Point2, rho2: Iv) -> bool {
    let far = |p: Iv, c: f64| {
        let d = (Iv::exact(p.0.hi) - Iv::exact(c)).hull(Iv::exact(c) - Iv::exact(p.0.lo));
        Iv::exact(d.0.hi.max(0.0))
    };
    let (fx, fy) = (far(b.x, j.x), far(b.y, j.y));
    greater(rho2, fx.sq() + fy.sq()) == Verdict::Yes
}

/// The contact of two segments one of which (at least) is general, by subdivision:
/// [`Contact::Apart`] or [`Contact::Touching`].
pub(crate) fn contact(a: &Shape, b: &Shape, joints: &[Point2], res: f64) -> Contact {
    let (pa, pb) = (param_of_shape(a), param_of_shape(b));
    let r = reach(a).max(reach(b));
    let rho = 4.0 * (r * res).sqrt() + 4.0 * res;
    let rho2 = Iv::exact(rho * rho);
    let ires = Iv::exact(res);
    let small = res / 16.0;
    let mut stack = vec![((0.0, 1.0), (0.0, 1.0))];
    let mut count = 0usize;
    while let Some(((a0, a1), (b0, b1))) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return Contact::Touching;
        }
        let ba = pa.enclose(a0, a1);
        let bb = pb.enclose(b0, b1);
        if boxes_apart(&ba, &bb, ires) {
            continue;
        }
        if joints
            .iter()
            .any(|&j| within(&ba, j, rho2) && within(&bb, j, rho2))
        {
            continue;
        }
        let (wa, wb) = (width(&ba), width(&bb));
        if wa.max(wb) < small {
            return Contact::Touching;
        }
        if wa >= wb {
            let m = a0 + 0.5 * (a1 - a0);
            if m <= a0 || m >= a1 {
                return Contact::Touching;
            }
            stack.push(((a0, m), (b0, b1)));
            stack.push(((m, a1), (b0, b1)));
        } else {
            let m = b0 + 0.5 * (b1 - b0);
            if m <= b0 || m >= b1 {
                return Contact::Touching;
            }
            stack.push(((a0, a1), (b0, m)));
            stack.push(((a0, a1), (m, b1)));
        }
    }
    Contact::Apart
}

/// Whether `p` is proved more than `res` from the general segment `seg` (its given ends
/// and its curve).
pub(crate) fn point_apart(p: IP, seg: &Segment, res: Iv) -> Verdict {
    let res2 = res.sq();
    for q in [seg.start(), seg.end()] {
        if greater(p.sub(IP::exact(q)).norm2(), res2) != Verdict::Yes {
            return Verdict::Undecided;
        }
    }
    let par = Param::of(seg);
    let pt = IP { x: p.x, y: p.y };
    let mut stack = vec![(0.0, 1.0)];
    let mut count = 0usize;
    let small = res.hi() / 16.0;
    while let Some((s0, s1)) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return Verdict::Undecided;
        }
        let b = par.enclose(s0, s1);
        if boxes_apart(&b, &pt, res) {
            continue;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if width(&b) < small || m <= s0 || m >= s1 {
            return Verdict::Undecided;
        }
        stack.push((s0, m));
        stack.push((m, s1));
    }
    Verdict::Yes
}

/// A box holding the general segment, its given ends included: `[x_lo, x_hi, y_lo, y_hi]`.
pub(crate) fn bbox(seg: &Segment) -> [f64; 4] {
    const N: u32 = 16;
    let par = Param::of(seg);
    let (s, e) = (seg.start(), seg.end());
    let mut b = [s.x.min(e.x), s.x.max(e.x), s.y.min(e.y), s.y.max(e.y)];
    for i in 0..N {
        let s0 = f64::from(i) / f64::from(N);
        let s1 = f64::from(i + 1) / f64::from(N);
        let q = par.enclose(s0, s1);
        b = [
            b[0].min(q.x.0.lo),
            b[1].max(q.x.0.hi),
            b[2].min(q.y.0.lo),
            b[3].max(q.y.0.hi),
        ];
    }
    b
}

/// The angle the general segment sweeps seen from `p`, which is off it: its curve cut into
/// pieces whose boxes (with their chord ends) miss `p`, each piece sweeping its chord's
/// angle, and the bridges from its given ends to its curve. `None` when `p` is not proved
/// off a piece.
pub(crate) fn swept(seg: &Segment, p: Point2) -> Option<f64> {
    let par = Param::of(seg);
    let angle = |a: Point2, b: Point2| {
        let (ax, ay) = (a.x - p.x, a.y - p.y);
        let (bx, by) = (b.x - p.x, b.y - p.y);
        fmath::atan2(ax * by - ay * bx, ax * bx + ay * by)
    };
    let first = par.at(0.0);
    let last = par.at(1.0);
    let mut sum = angle(seg.start(), first) + angle(last, seg.end());
    // Depth-first, left to right, so consecutive chords share their float ends.
    let mut stack = vec![(0.0_f64, 1.0_f64, first, last, 0u32)];
    while let Some((s0, s1, q0, q1, depth)) = stack.pop() {
        let b = par.enclose(s0, s1);
        let lo_x = b.x.0.lo.min(q0.x).min(q1.x);
        let hi_x = b.x.0.hi.max(q0.x).max(q1.x);
        let lo_y = b.y.0.lo.min(q0.y).min(q1.y);
        let hi_y = b.y.0.hi.max(q0.y).max(q1.y);
        if p.x < lo_x || p.x > hi_x || p.y < lo_y || p.y > hi_y {
            sum += angle(q0, q1);
            continue;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if depth >= 60 || m <= s0 || m >= s1 {
            return None;
        }
        let qm = par.at(m);
        stack.push((m, s1, qm, q1, depth + 1));
        stack.push((s0, m, q0, qm, depth + 1));
    }
    Some(sum)
}

/// The signed area a general segment adds to the shoelace about `o`, with the magnitude its
/// rounding is bounded by: an ellipse arc's chord term plus its segment `ab (Δ - sin Δ) / 2`;
/// a cubic's `∫ (P - o) x P' ds / 2`, a polynomial of degree 5 that three Gauss points
/// integrate exactly.
pub(crate) fn area_term(seg: &Segment, o: Point2) -> (f64, f64) {
    match *seg {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => {
            let (a, b) = (start - o, end - o);
            let chord = 0.5 * (a.x * b.y - a.y * b.x);
            let p0 = ellipse_phi(centre, major, ratio, start);
            let p1 = ellipse_phi(centre, major, ratio, end);
            let d = sweep(p0, p1, sense);
            let ab = ratio * major.length_squared();
            let seg_area = 0.5 * ab * (d - fmath::sin(d));
            let mag = 0.5 * (a.x * b.y).abs() + 0.5 * (a.y * b.x).abs() + seg_area.abs() + ab * TAU;
            (chord + seg_area, mag)
        }
        Segment::Cubic { start, c1, c2, end } => {
            let q = [start - o, c1 - o, c2 - o, end - o];
            let pt = |s: f64| {
                let t = 1.0 - s;
                let w = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
                (
                    w[0] * q[0].x + w[1] * q[1].x + w[2] * q[2].x + w[3] * q[3].x,
                    w[0] * q[0].y + w[1] * q[1].y + w[2] * q[2].y + w[3] * q[3].y,
                )
            };
            let dv = |s: f64| {
                let t = 1.0 - s;
                let w = [3.0 * t * t, 6.0 * t * s, 3.0 * s * s];
                let d = [q[1] - q[0], q[2] - q[1], q[3] - q[2]];
                (
                    w[0] * d[0].x + w[1] * d[1].x + w[2] * d[2].x,
                    w[0] * d[0].y + w[1] * d[1].y + w[2] * d[2].y,
                )
            };
            let g = 0.5 * (3.0_f64 / 5.0).sqrt();
            let mut sum = 0.0;
            let mut mag = 0.0;
            for (s, w) in [
                (0.5 - g, 5.0 / 18.0),
                (0.5, 8.0 / 18.0),
                (0.5 + g, 5.0 / 18.0),
            ] {
                let (x, y) = pt(s);
                let (dx, dy) = dv(s);
                sum += w * (x * dy - y * dx);
                mag += w * ((x * dy).abs() + (y * dx).abs());
            }
            (0.5 * sum, 0.5 * mag)
        }
        _ => (0.0, 0.0),
    }
}

/// A cubic's tangent keeps within an open half turn: its control legs' directions are all
/// proved on the positive side of the bisector of its end legs (both non-zero).
pub(crate) fn cubic_turns_less_than_half(seg: &Segment) -> bool {
    let Segment::Cubic { start, c1, c2, end } = *seg else {
        return true;
    };
    let d0 = IP::exact(c1).sub(IP::exact(start));
    let d1 = IP::exact(c2).sub(IP::exact(c1));
    let d2 = IP::exact(end).sub(IP::exact(c2));
    let n0 = d0.norm2();
    let n2 = d2.norm2();
    if n0.pos() != Verdict::Yes || n2.pos() != Verdict::Yes {
        return false;
    }
    let u = d0
        .scale(Iv::exact(1.0).div(n0.sqrt()))
        .add(d2.scale(Iv::exact(1.0).div(n2.sqrt())));
    let zero1 = c1 == c2;
    u.dot(d0).pos() == Verdict::Yes
        && u.dot(d2).pos() == Verdict::Yes
        && (zero1 || u.dot(d1).pos() == Verdict::Yes)
}

/// Why a general segment is degenerate at resolution `res`, if it is: an ellipse whose
/// semi-axes are not proved above the resolution, or whose ends are not proved within it of
/// the ellipse; a cubic whose tangent is not proved to turn less than a half turn.
pub(crate) fn degenerate(seg: &Segment, res: f64) -> Option<crate::error::Degenerate> {
    use crate::error::Degenerate;
    let ires = Iv::exact(res);
    match *seg {
        Segment::Ellipse {
            major,
            ratio,
            start,
            end,
            ..
        } => {
            let a = IP::exact(Point2::new(major.x, major.y)).norm2().sqrt();
            if greater(a, ires) != Verdict::Yes
                || greater(a * Iv::exact(ratio), ires) != Verdict::Yes
                || ratio.is_nan()
                || ratio <= 0.0
            {
                return Some(Degenerate::Radius);
            }
            let par = Param::of(seg);
            let res2 = ires.sq();
            for (s, q) in [(0.0, start), (1.0, end)] {
                let gap = par.point(Iv::exact(s)).sub(IP::exact(q)).norm2();
                if greater(res2, gap) != Verdict::Yes {
                    return Some(Degenerate::EndOffCircle);
                }
            }
            None
        }
        Segment::Cubic { .. } => (!cubic_turns_less_than_half(seg)).then_some(Degenerate::Turns),
        _ => None,
    }
}

/// The relative cross product below which two tangents at a joint are one direction.
const SMOOTH: f64 = 1e-9;

/// The angle kept clear of a half turn by a chain's tangent cone, radians.
const CONE_MARGIN: f64 = 1e-6;

/// Whether the joint from `a`'s end to `b`'s start is smooth: their tangents there point
/// the same way, the cross product of the unit tangents within `1e-9`.
#[must_use]
pub fn smooth_joint(a: &Segment, b: &Segment) -> bool {
    let (t, u) = (a.derivative_at(1.0), b.derivative_at(0.0));
    let (lt, lu) = (t.length(), u.length());
    if !(lt > 0.0 && lu > 0.0) {
        return false;
    }
    let cross = (t.x * u.y - t.y * u.x) / (lt * lu);
    let dot = t.x * u.x + t.y * u.y;
    cross.abs() <= SMOOTH && dot > 0.0
}

/// What [`walls_apart`] proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Clearance {
    /// No two moved segments meet but at their shared joints.
    Apart,
    /// The moved walls of the two segments were not proved apart (equal for one segment
    /// whose moved pieces were not proved apart from each other).
    Undecided {
        /// The two segments.
        between: [SegmentRef; 2],
    },
}

/// One segment's place for [`walls_apart`].
struct Slot {
    seg: Segment,
    at: SegmentRef,
    param: Param,
    /// Its chain (a run of smooth joints) and its position along it.
    chain: usize,
    pos: usize,
    /// Its moved points stay on its normals: not a line at a corner of two lines, whose
    /// moved end runs past them to the meet.
    on_normals: bool,
}

/// Whether every segment of `region`, each point `p` moved to `p + v offset n(p)` for `v`
/// in `[0, 1]` (`n` the unit left normal; at a corner of two lines, the moved lines' meet)
/// and so by at most `reach` (a taper's largest joint travel over its heights, at least
/// `|offset|`), is proved not to meet
/// another, or another part of itself, but at a shared joint, given that no moved segment
/// folds (the fold check of each wall, and a moved arc's radius above zero, are the
/// caller's).
///
/// By subdivision of pairs of pieces: a pair passes when their boxes are proved more than
/// `2 reach` plus the resolution apart, or the boxes swept by their moved points (the box
/// plus `[0, 1] offset` times the enclosure of its normals) are proved more than the
/// resolution apart (not for a line at a corner of two lines); when both are one line or arc; when they are two
/// lines meeting at a corner; or when they lie on one run of smooth joints and the tangents
/// over the run from one to the other keep within an open half turn (a direction `w` with
/// `T·w > 0` along it: the run and every unfolded offset of it are monotone along `w`, so
/// none meets itself). The tangent test is in floating point with a margin of `1e-6`
/// radians. A pair still undecided after [`MAX_PIECE_PAIRS`] pieces, or when its pieces are
/// a sixteenth of the resolution, is reported [`Clearance::Undecided`].
#[must_use]
pub fn walls_apart(region: &Region, offset: f64, reach: f64) -> Clearance {
    let res = region.resolution().zone().mm();
    let mut slots: Vec<Slot> = Vec::new();
    let mut chains: Vec<(Vec<usize>, bool)> = Vec::new();
    let mut corners: Vec<[usize; 2]> = Vec::new();
    let loops = core::iter::once((LoopId::Outer, region.outer())).chain(
        region
            .holes()
            .iter()
            .enumerate()
            .map(|(i, l)| (LoopId::Hole(i), l)),
    );
    for (in_loop, lp) in loops {
        let segs = lp.segments();
        let n = segs.len();
        let first = slots.len();
        // Joint `j` runs from segment `j` to the next.
        let next = |j: usize| (j + 1) % n;
        let smooth: Vec<bool> = segs
            .iter()
            .zip(segs.iter().cycle().skip(1))
            .map(|(a, b)| smooth_joint(a, b))
            .collect();
        // Chains start after a corner (anywhere when every joint is smooth).
        let start = smooth.iter().position(|&s| !s).map_or(0, next);
        let cyclic = smooth.iter().all(|&s| s);
        let mut chain: Vec<usize> = Vec::new();
        let mut order = vec![(0, 0); n];
        for k in 0..n {
            let j = (start + k) % n;
            if let Some(o) = order.get_mut(j) {
                *o = (chains.len(), chain.len());
            }
            chain.push(first + j);
            if smooth.get(j) == Some(&false) {
                chains.push((core::mem::take(&mut chain), false));
                if let (Some(Segment::Line { .. }), Some(Segment::Line { .. })) =
                    (segs.get(j), segs.get(next(j)))
                {
                    corners.push([first + j, first + next(j)]);
                }
            }
        }
        if !chain.is_empty() {
            chains.push((chain, cyclic));
        }
        for ((j, seg), &(chain, pos)) in segs.iter().enumerate().zip(&order) {
            slots.push(Slot {
                seg: *seg,
                at: SegmentRef {
                    in_loop,
                    segment: j,
                },
                param: Param::of(seg),
                chain,
                pos,
                on_normals: true,
            });
        }
    }
    for c in &corners {
        for &k in c {
            if let Some(sl) = slots.get_mut(k) {
                sl.on_normals = false;
            }
        }
    }
    let gap = Iv::exact(2.0 * reach + res);
    for (i, a) in slots.iter().enumerate() {
        for (j, b) in slots.iter().enumerate().skip(i) {
            let simple = matches!(
                a.seg,
                Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
            );
            if (i == j && simple) || corners.iter().any(|c| *c == [i, j] || *c == [j, i]) {
                continue;
            }
            if !pair_apart(a, b, &chains, &slots, [gap, Iv::exact(offset)], res) {
                return Clearance::Undecided {
                    between: [a.at, b.at],
                };
            }
        }
    }
    Clearance::Apart
}

fn pair_apart(
    a: &Slot,
    b: &Slot,
    chains: &[(Vec<usize>, bool)],
    slots: &[Slot],
    [gap, offset]: [Iv; 2],
    res: f64,
) -> bool {
    let small = res / 16.0;
    let ires = Iv::exact(res);
    let mut stack = vec![((0.0, 1.0), (0.0, 1.0))];
    let mut count = 0usize;
    while let Some(((a0, a1), (b0, b1))) = stack.pop() {
        count += 1;
        if count > MAX_PIECE_PAIRS {
            return false;
        }
        let ba = a.param.enclose(a0, a1);
        let bb = b.param.enclose(b0, b1);
        if boxes_apart(&ba, &bb, gap) {
            continue;
        }
        if a.on_normals && b.on_normals {
            let sa = swept_box(&a.param, (a0, a1), &ba, offset);
            let sb = swept_box(&b.param, (b0, b1), &bb, offset);
            if let (Some(sa), Some(sb)) = (sa, sb)
                && boxes_apart(&sa, &sb, ires)
            {
                continue;
            }
        }
        if a.chain == b.chain && chained(a, (a0, a1), b, (b0, b1), chains, slots) {
            continue;
        }
        let (wa, wb) = (width(&ba), width(&bb));
        if wa.max(wb) < small {
            return false;
        }
        if wa >= wb {
            let m = a0 + 0.5 * (a1 - a0);
            if m <= a0 || m >= a1 {
                return false;
            }
            stack.push(((a0, m), (b0, b1)));
            stack.push(((m, a1), (b0, b1)));
        } else {
            let m = b0 + 0.5 * (b1 - b0);
            if m <= b0 || m >= b1 {
                return false;
            }
            stack.push(((a0, a1), (b0, m)));
            stack.push(((a0, a1), (m, b1)));
        }
    }
    true
}

/// The box `b` of the piece over `[s0, s1]` plus `[0, 1] offset` times the enclosure of its
/// unit left normals; `None` where the tangent's enclosure reaches zero.
fn swept_box(par: &Param, (s0, s1): (f64, f64), b: &IP, offset: Iv) -> Option<IP> {
    let d = par.deriv(Iv(Ivl::new(s0, s1)));
    let len = (d.x.sq() + d.y.sq()).sqrt();
    if len.0.lo <= 0.0 {
        return None;
    }
    let zero = Iv::exact(0.0);
    let (nx, ny) = ((zero - d.y).div(len), d.x.div(len));
    Some(IP {
        x: b.x + (nx * offset).hull(zero),
        y: b.y + (ny * offset).hull(zero),
    })
}

/// The two pieces lie on one chain and a path along it from one to the other keeps its
/// tangents within an open half turn.
fn chained(
    a: &Slot,
    (a0, a1): (f64, f64),
    b: &Slot,
    (b0, b1): (f64, f64),
    chains: &[(Vec<usize>, bool)],
    slots: &[Slot],
) -> bool {
    let Some((chain, cyclic)) = chains.get(a.chain) else {
        return false;
    };
    let m = chain.len();
    // The runs `(position, from, to)` forward along the chain from `(p0, s0)` to `(p1, s1)`,
    // round its end when `p1` is not after `p0`.
    let path = |(p0, s0): (usize, f64), (p1, s1): (usize, f64)| -> Vec<(usize, f64, f64)> {
        let mut out = vec![(p0, s0, 1.0)];
        let mut p = (p0 + 1) % m;
        while p != p1 {
            if out.len() > m {
                return Vec::new();
            }
            out.push((p, 0.0, 1.0));
            p = (p + 1) % m;
        }
        out.push((p1, 0.0, s1));
        out
    };
    let mut paths = Vec::new();
    if a.pos == b.pos {
        paths.push(vec![(a.pos, a0.min(b0), a1.max(b1))]);
        if *cyclic {
            paths.push(path((a.pos, a0.max(b0)), (a.pos, a1.min(b1))));
        }
    } else {
        let (lo, hi) = if a.pos < b.pos {
            ((a.pos, a0, a1), (b.pos, b0, b1))
        } else {
            ((b.pos, b0, b1), (a.pos, a0, a1))
        };
        paths.push(path((lo.0, lo.1), (hi.0, hi.2)));
        if *cyclic {
            paths.push(path((hi.0, hi.1), (lo.0, lo.2)));
        }
    }
    paths.iter().any(|runs| {
        !runs.is_empty() && {
            let mut dirs = Vec::new();
            for &(p, s0, s1) in runs {
                if let Some(slot) = chain.get(p).and_then(|&k| slots.get(k)) {
                    tangent_cone(&slot.param, s0, s1, &mut dirs);
                }
            }
            within_half_turn(&dirs)
        }
    })
}

/// Directions whose positive cone holds every tangent of the piece over `[s0, s1]`, in order
/// along it.
fn tangent_cone(par: &Param, s0: f64, s1: f64, out: &mut Vec<(f64, f64)>) {
    let mid = |v: IP| (v.x.0.mid(), v.y.0.mid());
    match *par {
        Param::Line { d, .. } => out.push(mid(d)),
        Param::Conic { sweep, .. } => {
            // Steps of at most a quarter turn of the parameter: the hodograph's arc over
            // one lies in the cone of its ends.
            let sw = sweep.0.mid().abs() * (s1 - s0);
            let n = (sw / (0.5 * core::f64::consts::PI)).ceil().max(1.0);
            let steps = n as usize;
            for k in 0..=steps {
                let s = s0 + (s1 - s0) * (k as f64) / n;
                out.push(mid(par.deriv(Iv::exact(s))));
            }
        }
        Param::Cubic { p } => {
            let pm = |q: IP| Point2::new(q.x.0.mid(), q.y.0.mid());
            let q = [pm(p[0]), pm(p[1]), pm(p[2]), pm(p[3])];
            let h = [
                (q[1].x - q[0].x, q[1].y - q[0].y),
                (q[2].x - q[1].x, q[2].y - q[1].y),
                (q[3].x - q[2].x, q[3].y - q[2].y),
            ];
            // The hodograph's quadratic blossom at (x, y).
            let blossom = |x: f64, y: f64| {
                let w = [(1.0 - x) * (1.0 - y), (1.0 - x) * y + x * (1.0 - y), x * y];
                (
                    w[0] * h[0].0 + w[1] * h[1].0 + w[2] * h[2].0,
                    w[0] * h[0].1 + w[1] * h[1].1 + w[2] * h[2].1,
                )
            };
            out.push(blossom(s0, s0));
            out.push(blossom(s0, s1));
            out.push(blossom(s1, s1));
        }
    }
}

/// The directions, each within a half turn of the one before, keep within an open half
/// turn less the margin: their unwrapped angles span less than `π - 1e-6`.
fn within_half_turn(dirs: &[(f64, f64)]) -> bool {
    let mut prev: Option<(f64, f64)> = None;
    let (mut cum, mut lo, mut hi) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &(x, y) in dirs {
        if x == 0.0 && y == 0.0 {
            continue;
        }
        if let Some((px, py)) = prev {
            cum += fmath::atan2(px * y - py * x, px * x + py * y);
            lo = lo.min(cum);
            hi = hi.max(cum);
        }
        prev = Some((x, y));
    }
    prev.is_some() && hi - lo < core::f64::consts::PI - CONE_MARGIN
}
