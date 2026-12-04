// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_sections.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). SolidCraft's loft
// section matching (`crates/kernel/src/ build.rs` `loft_numbered_loops`, `loft_pairing.rs`, and
// the circle re-splitting of `numbered.rs`), moved into the kernel so no application builds it.
// Changes: the pairing is MK9's (`pair.rs`); here are the winding, the carried frame, the cuts
// and the circle splitting. Every section is wound counter-clockwise about the normal the
// sections share by its signed area (the pin kept the first section's winding as given and
// flipped later ones by the planes alone). Areas and centroids of arcs are in closed form. A
// loft of circles only starts each circle at the carried frame's x axis (the pin followed the
// last circle's seam). Errors are typed. Ellipse arcs and cubics are taken as the pin's
// curved segments of #16943 are (task PF19-a3, [`free`](super::free)).

//! The sections of a loft matched one to one (research 75 §4.1; task MK10): every section in
//! the carried frame, wound alike, cut where the other's lone vertices land, and circles split
//! at their neighbour's directions, so that segment `j` of every section bounds wall `j`.
//!
//! - **The shared normal.** The first section's normal is its plane's, turned toward the
//!   second section's centre. Each next one is its plane's, flipped when the step from the
//!   centre before to its own has the two normals on opposite sides (the pin's `faces_back`).
//! - **The carried frame.** The first plane's x axis, carried from each normal to the next by
//!   the least rotation between them, then projected onto the plane: each section is read in
//!   `(a, n × a)`, so that sections that turn keep one sense of "round".
//! - **Winding.** Each section is wound counter-clockwise about its normal, by signed area.
//! - **Pairing.** Each section that is not a full circle is aligned with the last one before it
//!   that is not ([`align`]). Each lone vertex lands at the same share of the length between
//!   the pairs either side of it (with no pair at all, the first section's vertex 0 pairs with
//!   its nearest point of the other); two lone vertices at one share pair. Each landing cuts
//!   its segment at that share of its length, in the section and in every section before,
//!   and the new section is turned to start at the partner of the first's vertex 0.
//! - **Circles.** A full circle is split at the directions, from its centroid, of the
//!   vertices of the section before it (the first section that is not a circle, when the
//!   circle comes first), seen in its own plane; when those do not go round once in order, at
//!   that section's perimeter shares. It is started where its vertices line up best with the
//!   section's. A loft of circles only keeps each circle whole, started at the carried x axis.
//! - **Kinds.** Lines, arcs and circles, and ellipse arcs and cubics as free-form pieces
//!   ([`free`](super::free), task PF19-a3): a cut lands on one at its share of the length, the
//!   parameter there found from the summed length. A whole ellipse (equal ends) or a cubic of
//!   no length is refused `Degenerate`.

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::free::Free;
use super::pair::{Event, align};

/// The smallest arc a circle is split into (radians), and the least step between breaks.
const MIN_SWEEP: f64 = 1e-9;
/// Two lone vertices whose shares of the gap between two pairs are closer than this pair.
const SAME_SHARE: f64 = 1e-9;
/// A cut this close to a segment's end (as a share of its length) is a defect of the match.
const END_SHARE: f64 = 1e-12;

/// One section of a loft: a closed loop of segments in the `x, y` plane of `frame`.
///
/// The segments run end to start round the loop, within the document's resolution, or the
/// loop is one [`Segment::Circle`]. Either winding is taken.
#[derive(Debug, Clone, PartialEq)]
pub struct Section {
    /// The section's plane and its coordinates.
    pub frame: Frame,
    /// The loop, in `frame`'s `x, y` coordinates.
    pub segments: Vec<Segment>,
}

impl Section {
    /// The section of `segments` in `frame`'s plane.
    #[must_use]
    pub const fn new(frame: Frame, segments: Vec<Segment>) -> Self {
        Self { frame, segments }
    }
}

/// A piece of a matched section in its carried coordinates: a line, a circular arc or a
/// free-form segment, its ends kept as given so that pieces meet exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Piece {
    /// From `a` to `b`.
    Line { a: Point2, b: Point2 },
    /// About `c` of radius `r`, from the angle `from` through `sweep` (counter-clockwise when
    /// positive), from `a` to `b`.
    Arc {
        c: Point2,
        r: f64,
        from: f64,
        sweep: f64,
        a: Point2,
        b: Point2,
    },
    /// The ellipse arc or cubic `f`, from `a` to `b`, of length `len`.
    Free {
        f: Free,
        a: Point2,
        b: Point2,
        len: f64,
    },
}

impl Piece {
    /// The free-form segment `f` from `a` to `b`.
    pub(super) fn free(f: Free, a: Point2, b: Point2) -> Self {
        Self::Free {
            f,
            a,
            b,
            len: f.length(),
        }
    }

    pub(super) const fn start(&self) -> Point2 {
        match *self {
            Self::Line { a, .. } | Self::Arc { a, .. } | Self::Free { a, .. } => a,
        }
    }

    pub(super) const fn end(&self) -> Point2 {
        match *self {
            Self::Line { b, .. } | Self::Arc { b, .. } | Self::Free { b, .. } => b,
        }
    }

    /// The point at the share `t` of the length.
    pub(super) fn point(&self, t: f64) -> Point2 {
        match *self {
            Self::Line { a, b } => a + (b - a) * t,
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => {
                if t == 0.0 {
                    a
                } else if t == 1.0 {
                    b
                } else {
                    on_circle(c, r, from + sweep * t)
                }
            }
            Self::Free { f, a, b, len } => {
                if t == 0.0 {
                    a
                } else if t == 1.0 {
                    b
                } else {
                    f.point(f.param_at(t, len))
                }
            }
        }
    }

    pub(super) fn length(&self) -> f64 {
        match *self {
            Self::Line { a, b } => (b - a).length(),
            Self::Arc { r, sweep, .. } => r * sweep.abs(),
            Self::Free { len, .. } => len,
        }
    }

    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => Self::Arc {
                c,
                r,
                from: from + sweep,
                sweep: -sweep,
                a: b,
                b: a,
            },
            Self::Free { f, a, b, len } => Self::Free {
                f: f.reversed(),
                a: b,
                b: a,
                len,
            },
        }
    }

    /// The piece moved by `d`.
    pub(super) fn shifted(&self, d: Vec2) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: a + d, b: b + d },
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => Self::Arc {
                c: c + d,
                r,
                from,
                sweep,
                a: a + d,
                b: b + d,
            },
            Self::Free { f, a, b, len } => Self::Free {
                f: f.mapped(|p| p + d, |v| v),
                a: a + d,
                b: b + d,
                len,
            },
        }
    }

    /// The piece cut at the share `t` of its length.
    pub(super) fn split(&self, t: f64) -> (Self, Self) {
        match *self {
            Self::Line { a, b } => {
                let m = self.point(t);
                (Self::Line { a, b: m }, Self::Line { a: m, b })
            }
            Self::Arc {
                c,
                r,
                from,
                sweep,
                a,
                b,
            } => {
                let m = self.point(t);
                (
                    Self::Arc {
                        c,
                        r,
                        from,
                        sweep: sweep * t,
                        a,
                        b: m,
                    },
                    Self::Arc {
                        c,
                        r,
                        from: from + sweep * t,
                        sweep: sweep * (1.0 - t),
                        a: m,
                        b,
                    },
                )
            }
            Self::Free { f, a, b, len } => {
                // Cut at the parameter of that length; the part before is `t` of it.
                let (head, tail) = f.split(f.param_at(t, len));
                let m = head.point(1.0);
                let first = t * len;
                (
                    Self::Free {
                        f: head,
                        a,
                        b: m,
                        len: first,
                    },
                    Self::Free {
                        f: tail,
                        a: m,
                        b,
                        len: len - first,
                    },
                )
            }
        }
    }

    /// The segment MK9's pairing reads.
    fn segment(&self) -> Segment {
        match *self {
            Self::Line { a, b } => Segment::line(a, b),
            Self::Arc {
                c, sweep, a, b, r, ..
            } => {
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                if sweep.abs() >= TAU - MIN_SWEEP {
                    Segment::circle(c, r, sense)
                } else {
                    Segment::arc(c, a, b, sense)
                }
            }
            Self::Free { f, a, b, .. } => f.segment(a, b),
        }
    }

    /// Green's terms: twice the signed area, and twice the moments `∬ x` and `∬ y` swept
    /// between the piece and the origin.
    fn green(&self) -> (f64, f64, f64) {
        match *self {
            Self::Line { a, b } => {
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                let area = a.x * b.y - b.x * a.y;
                let mx = dy * (a.x * a.x + a.x * dx + dx * dx / 3.0);
                let my = -dx * (a.y * a.y + a.y * dy + dy * dy / 3.0);
                (area, mx, my)
            }
            Self::Arc {
                c, r, from, sweep, ..
            } => {
                let (t0, t1) = (from, from + sweep);
                let (s0, c0) = fmath::sin_cos(t0);
                let (s1, c1) = fmath::sin_cos(t1);
                let (ds, dc) = (s1 - s0, c1 - c0);
                // ∮ x dy - y dx.
                let area = c.x * r * ds - c.y * r * dc + r * r * sweep;
                // ∮ x² dy = r ∫ (cx² cos + 2 cx r cos² + r² cos³).
                let cos2 = sweep / 2.0 + (fmath::sin(2.0 * t1) - fmath::sin(2.0 * t0)) / 4.0;
                let sin2 = sweep / 2.0 - (fmath::sin(2.0 * t1) - fmath::sin(2.0 * t0)) / 4.0;
                let cos3 = ds - (s1 * s1 * s1 - s0 * s0 * s0) / 3.0;
                let sin3 = -dc + (c1 * c1 * c1 - c0 * c0 * c0) / 3.0;
                let mx = r * (c.x * c.x * ds + 2.0 * c.x * r * cos2 + r * r * cos3);
                // -∮ y² dx = r ∫ (cy² sin + 2 cy r sin² + r² sin³).
                let my = r * (-c.y * c.y * dc + 2.0 * c.y * r * sin2 + r * r * sin3);
                (area, mx, my)
            }
            Self::Free { f, .. } => f.green(),
        }
    }
}

fn on_circle(c: Point2, r: f64, angle: f64) -> Point2 {
    let (s, co) = fmath::sin_cos(angle);
    Point2::new(c.x + r * co, c.y + r * s)
}

/// The signed area of a loop and its centroid (by area; the mean of its starts with none).
pub(super) fn area_centroid(pieces: &[Piece]) -> (f64, Point2) {
    let (a2, mx, my) = pieces
        .iter()
        .map(Piece::green)
        .fold((0.0, 0.0, 0.0), |s, g| (s.0 + g.0, s.1 + g.1, s.2 + g.2));
    let area = a2 / 2.0;
    // `mx` and `my` are twice the moments, as `a2` is twice the area.
    let c = Point2::new(mx / a2, my / a2);
    if area != 0.0 && c.x.is_finite() && c.y.is_finite() {
        return (area, c);
    }
    let n = pieces.len().max(1) as f64;
    let (sx, sy) = pieces
        .iter()
        .fold((0.0, 0.0), |s, p| (s.0 + p.start().x, s.1 + p.start().y));
    (area, Point2::new(sx / n, sy / n))
}

/// A section placed: its plane's origin, the carried axes `a`, `s = n × a` and the shared
/// normal `n`, and its loop in `(a, s)` coordinates about the origin.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Placed {
    pub(super) origin: Point3,
    pub(super) a: Vec3,
    pub(super) s: Vec3,
    pub(super) n: Vec3,
    pub(super) pieces: Vec<Piece>,
}

impl Placed {
    pub(super) fn world(&self, p: Point2) -> Point3 {
        self.origin + self.a * p.x + self.s * p.y
    }

    /// The loop's centroid in space.
    pub(super) fn centre(&self) -> Point3 {
        self.world(area_centroid(&self.pieces).1)
    }
}

/// The loop of `segments` (in the plane of `frame`) as pieces in the coordinates of the
/// orthonormal axes `a`, `s` of that plane.
pub(super) fn pieces_in(
    section: usize,
    frame: &Frame,
    segments: &[Segment],
    a: Vec3,
    s: Vec3,
) -> Result<Vec<Piece>, LoftError> {
    let (x, y) = (*frame.x(), *frame.y());
    let m = [[x.dot(a), y.dot(a)], [x.dot(s), y.dot(s)]];
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    let map = |p: Point2| Point2::new(m[0][0] * p.x + m[0][1] * p.y, m[1][0] * p.x + m[1][1] * p.y);
    let turn = |v: Vec2| Vec2::new(m[0][0] * v.x + m[0][1] * v.y, m[1][0] * v.x + m[1][1] * v.y);
    let not_finite = || LoftError::Refused(LoftRefusal::NotFinite { section });
    let mut out = Vec::with_capacity(segments.len());
    for (k, seg) in segments.iter().enumerate() {
        let degenerate = || {
            LoftError::Refused(LoftRefusal::Degenerate {
                section,
                segment: k,
            })
        };
        let piece = match *seg {
            Segment::Line { start, end } => Piece::Line {
                a: map(start),
                b: map(end),
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let r = u.length();
                let (t0, t1) = (fmath::atan2(u.y, u.x), fmath::atan2(v.y, v.x));
                let turn = if sense == Sense::Forward {
                    (t1 - t0).rem_euclid(TAU)
                } else {
                    (t0 - t1).rem_euclid(TAU)
                };
                if !(turn > MIN_SWEEP && r > 0.0) {
                    return Err(degenerate());
                }
                let c = map(centre);
                let a0 = map(start);
                let d = a0 - c;
                Piece::Arc {
                    c,
                    r,
                    from: fmath::atan2(d.y, d.x),
                    sweep: turn * sense.sign() * det.signum(),
                    a: a0,
                    b: map(end),
                }
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => {
                if radius.is_nan() || radius <= 0.0 {
                    return Err(degenerate());
                }
                let c = map(centre);
                let seam = map(centre + Vec2::new(radius, 0.0));
                let d = seam - c;
                Piece::Arc {
                    c,
                    r: radius,
                    from: fmath::atan2(d.y, d.x),
                    sweep: TAU * sense.sign() * det.signum(),
                    a: seam,
                    b: seam,
                }
            }
            Segment::Ellipse { start, end, .. } | Segment::Cubic { start, end, .. } => {
                let ellipse_whole = matches!(seg, Segment::Ellipse { .. }) && start == end;
                let f = Free::of(seg).ok_or_else(degenerate)?.mapped(map, turn);
                let piece = Piece::free(f, map(start), map(end));
                let len = piece.length();
                if ellipse_whole || len.is_nan() || len <= 0.0 {
                    return Err(degenerate());
                }
                piece
            }
            _ => return Err(degenerate()),
        };
        let (p, q) = (piece.start(), piece.end());
        if ![p.x, p.y, q.x, q.y].iter().all(|c| c.is_finite()) {
            return Err(not_finite());
        }
        out.push(piece);
    }
    Ok(out)
}

/// Checks that `segments` close round within `res` and are finite.
pub(super) fn closed(section: usize, segments: &[Segment], res: f64) -> Result<(), LoftError> {
    let open = |segment| LoftError::Refused(LoftRefusal::Open { section, segment });
    if segments.is_empty() {
        return Err(open(0));
    }
    let circles = segments
        .iter()
        .filter(|s| matches!(s, Segment::Circle { .. }))
        .count();
    if circles > 0 {
        return if segments.len() == 1 {
            Ok(())
        } else {
            Err(open(0))
        };
    }
    for (k, s) in segments.iter().enumerate() {
        let next = segments
            .get(k + 1)
            .or_else(|| segments.first())
            .ok_or_else(|| open(k))?;
        let gap = s.end().distance(next.start());
        if !gap.is_finite() {
            return Err(LoftError::Refused(LoftRefusal::NotFinite { section }));
        }
        if gap > res {
            return Err(open(k));
        }
    }
    Ok(())
}

/// The pin's `faces_back`: whether the two normals point to opposite sides of the step.
pub(super) fn faces_back(
    before_normal: Vec3,
    before_middle: Point3,
    normal: Vec3,
    middle: Point3,
) -> bool {
    let step = middle - before_middle;
    let (a, b) = (before_normal.dot(step), normal.dot(step));
    (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)
}

/// `axis` (square to the unit normal `from`) carried onto the plane of the unit normal `to`
/// by the least rotation taking `from` onto `to`, then projected onto it.
fn carried(axis: Vec3, from: Vec3, to: Vec3) -> Vec3 {
    let k = from.cross(to);
    let (sin, cos) = (k.length(), from.dot(to));
    let turned = match k.normalized() {
        Some(k) if sin > 1e-12 => {
            let k = *k;
            axis * cos + k.cross(axis) * sin + k * (k.dot(axis) * (1.0 - cos))
        }
        _ => axis,
    };
    let projected = turned - to * to.dot(turned);
    projected
        .normalized()
        .map_or_else(|| any_square(to), |u| *u)
}

/// A unit vector square to the unit `n`.
fn any_square(n: Vec3) -> Vec3 {
    let other = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    n.cross(other)
        .normalized()
        .map_or(Vec3::new(1.0, 0.0, 0.0), |u| *u)
}

/// Whether a section is one full circle.
fn is_circle(segments: &[Segment]) -> bool {
    matches!(segments, [Segment::Circle { .. }])
}

/// The sections matched one to one (the [module](self)'s rules), each with the same number of
/// pieces, piece `j` of each bounding wall `j`. `apex` is a point the loft runs on to after
/// the last section (a collapsed section, task `CO32b`): with one section only, the first
/// normal is turned toward it.
pub(super) fn matched(
    sections: &[Section],
    apex: Option<Point3>,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, LoftError> {
    if sections.len() + usize::from(apex.is_some()) < 2 {
        return Err(LoftError::Refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    let mut middles = Vec::with_capacity(sections.len());
    for (k, s) in sections.iter().enumerate() {
        if !s.frame.origin().is_finite() {
            return Err(LoftError::Refused(LoftRefusal::NotFinite { section: k }));
        }
        closed(k, &s.segments, res)?;
        let own = pieces_in(k, &s.frame, &s.segments, *s.frame.x(), *s.frame.y())?;
        let (_, c) = area_centroid(&own);
        middles.push(s.frame.origin() + *s.frame.x() * c.x + *s.frame.y() * c.y);
    }
    let (Some(first), Some(&m0), Some(m1)) = (
        sections.first(),
        middles.first(),
        middles.get(1).copied().or(apex),
    ) else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let z0 = *first.frame.z();
    let side = z0.dot(m1 - m0);
    if side.is_nan() || side.abs() <= res {
        return Err(LoftError::Refused(LoftRefusal::StepInPlane));
    }
    let mut normal = if side > 0.0 { z0 } else { -z0 };
    let mut axis = *first.frame.x();
    let mut placed: Vec<Placed> = Vec::with_capacity(sections.len());
    for (k, s) in sections.iter().enumerate() {
        let pn = *s.frame.z();
        let n = if k == 0 {
            normal
        } else {
            let before = middles.get(k - 1).copied().unwrap_or(m0);
            let here = middles.get(k).copied().unwrap_or(m0);
            let n = if faces_back(normal, before, pn, here) {
                -pn
            } else {
                pn
            };
            axis = carried(axis, normal, n);
            n
        };
        normal = n;
        let side = n.cross(axis);
        let mut pieces = pieces_in(k, &s.frame, &s.segments, axis, side)?;
        if area_centroid(&pieces).0 < 0.0 {
            pieces = pieces.iter().rev().map(Piece::reversed).collect();
        }
        placed.push(Placed {
            origin: s.frame.origin(),
            a: axis,
            s: side,
            n,
            pieces,
        });
    }
    pair_all(sections, &mut placed, budget, stop)?;
    split_circles(sections, &mut placed)?;
    let n = placed.first().map_or(0, |p| p.pieces.len());
    if n == 0 || placed.iter().any(|p| p.pieces.len() != n) {
        return Err(LoftError::Defect(LoftDefect::Matching));
    }
    Ok(placed)
}

/// Pairs each section that is not a circle with the last one before it that is not, cutting
/// it and every one before it alike.
fn pair_all(
    sections: &[Section],
    placed: &mut [Placed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LoftError> {
    let mut paired: Vec<usize> = Vec::new();
    for k in 0..placed.len() {
        let circle = sections.get(k).is_some_and(|s| is_circle(&s.segments));
        if circle {
            continue;
        }
        let Some(&last) = paired.last() else {
            paired.push(k);
            continue;
        };
        let (a, b) = match (placed.get(last), placed.get(k)) {
            (Some(a), Some(b)) => (a.pieces.clone(), b.pieces.clone()),
            _ => return Err(LoftError::Defect(LoftDefect::Matching)),
        };
        let first: Vec<Segment> = a.iter().map(Piece::segment).collect();
        let second: Vec<Segment> = b.iter().map(Piece::segment).collect();
        let alignment = align(&first, &second, budget, stop)
            .map_err(|cause| LoftError::Pair { section: k, cause })?;
        let m = correspond(&a, &b, &alignment.events)?;
        for &q in &paired {
            if let Some(p) = placed.get_mut(q) {
                p.pieces = cut(&p.pieces, &m.a_cuts)?;
            }
        }
        if let Some(p) = placed.get_mut(k) {
            let mut next = cut(&p.pieces, &m.b_cuts)?;
            next.rotate_left(m.b_start);
            p.pieces = next;
        }
        paired.push(k);
    }
    Ok(())
}

/// The cuts that make two aligned loops correspond one to one: by segment, the shares of its
/// length to cut at (increasing), and the new second loop's vertex that partners the first's
/// vertex 0.
struct Match {
    a_cuts: Vec<Vec<f64>>,
    b_cuts: Vec<Vec<f64>>,
    b_start: usize,
}

/// A point of a matched pair of loops: its place along each, by length from the loop's
/// vertex 0, and whether it is a vertex of that loop already.
#[derive(Clone, Copy)]
struct Twin {
    a: f64,
    a_vertex: bool,
    b: f64,
    b_vertex: bool,
}

/// The lengths before each vertex of a loop, and its whole length.
fn stations(pieces: &[Piece]) -> (Vec<f64>, f64) {
    let mut out = Vec::with_capacity(pieces.len());
    let mut total = 0.0;
    for p in pieces {
        out.push(total);
        total += p.length();
    }
    (out, total)
}

/// The place of the point nearest `q` on `pieces`, by length from vertex 0.
fn nearest(pieces: &[Piece], before: &[f64], q: Point2) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for (p, &s0) in pieces.iter().zip(before) {
        let t = match *p {
            Piece::Line { a, b } => {
                let d = b - a;
                let l2 = d.dot(d);
                if l2 > 0.0 {
                    ((q - a).dot(d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                }
            }
            Piece::Arc { c, from, sweep, .. } => {
                let d = q - c;
                let ang = fmath::atan2(d.y, d.x);
                // The angle from the start in the arc's direction, in [0, 2π).
                let along = ((ang - from) * sweep.signum()).rem_euclid(TAU);
                let span = sweep.abs();
                if along <= span {
                    along / span
                } else if along - span < TAU - along {
                    1.0
                } else {
                    0.0
                }
            }
            Piece::Free { f, .. } => {
                // By its own parameter, not a share of its length.
                let s = f.nearest(q);
                let dist = f.point(s).distance(q);
                if dist < best.0 {
                    best = (dist, s0 + f.length_to(s));
                }
                continue;
            }
        };
        let dist = p.point(t).distance(q);
        if dist < best.0 {
            best = (dist, s0 + t * p.length());
        }
    }
    best.1
}

/// The [`Match`] of the loops `a` and `b` aligned by `events` (MK9's).
fn correspond(a: &[Piece], b: &[Piece], events: &[Event]) -> Result<Match, LoftError> {
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let (sa, la) = stations(a);
    let (sb, lb) = stations(b);
    let at = |s: &[f64], i: usize| s.get(i).copied().ok_or_else(bad);
    // The pairs, in order round both.
    let mut anchors: Vec<(f64, f64)> = Vec::new();
    let mut lone_a: Vec<usize> = Vec::new();
    let mut lone_b: Vec<usize> = Vec::new();
    for e in events {
        match *e {
            Event::Pair { first, second } => anchors.push((at(&sa, first)?, at(&sb, second)?)),
            Event::FirstAlone { vertex, .. } => lone_a.push(vertex),
            Event::SecondAlone { vertex, .. } => lone_b.push(vertex),
        }
    }
    let mut twins: Vec<Twin> = Vec::new();
    if anchors.is_empty() {
        // No pair: vertex 0 of `a` pairs with its nearest point of `b`, both at unit area
        // about their centroids.
        let (area_a, ca) = area_centroid(a);
        let (area_b, cb) = area_centroid(b);
        let scale = (area_b.abs() / area_a.abs()).sqrt();
        let p0 = a.first().ok_or_else(bad)?.start();
        let q = cb + (p0 - ca) * scale;
        let s = nearest(b, &sb, q);
        let b_vertex = sb.contains(&s);
        anchors.push((0.0, s));
        lone_a.retain(|&v| v != 0);
        if b_vertex {
            lone_b.retain(|&v| sb.get(v).is_none_or(|&x| x != s));
        }
        twins.push(Twin {
            a: 0.0,
            a_vertex: true,
            b: s,
            b_vertex,
        });
    } else {
        for &(x, y) in &anchors {
            twins.push(Twin {
                a: x,
                a_vertex: true,
                b: y,
                b_vertex: true,
            });
        }
    }
    // Each run between two pairs (the last round to the first, a loop on).
    let count = anchors.len();
    for r in 0..count {
        let (a0, b0) = *anchors.get(r).ok_or_else(bad)?;
        let (mut a1, mut b1) = *anchors.get((r + 1) % count).ok_or_else(bad)?;
        if a1 <= a0 {
            a1 += la;
        }
        if b1 <= b0 {
            b1 += lb;
        }
        let (ra, rb) = (a1 - a0, b1 - b0);
        let share = |s: f64, s0: f64, l: f64, run: f64| (s - s0).rem_euclid(l) / run;
        let mut ins: Vec<(f64, bool)> = lone_a
            .iter()
            .filter_map(|&v| sa.get(v).map(|&s| share(s, a0, la, ra)))
            .filter(|f| *f > 0.0 && *f < 1.0)
            .map(|f| (f, true))
            .collect();
        ins.extend(
            lone_b
                .iter()
                .filter_map(|&v| sb.get(v).map(|&s| share(s, b0, lb, rb)))
                .filter(|f| *f > 0.0 && *f < 1.0)
                .map(|f| (f, false)),
        );
        ins.sort_by(|x, y| x.0.total_cmp(&y.0).then(y.1.cmp(&x.1)));
        let mut i = 0;
        while let Some(&(f, from_a)) = ins.get(i) {
            let pairs_next = ins
                .get(i + 1)
                .is_some_and(|&(g, other)| other != from_a && g - f <= SAME_SHARE);
            let (pa, pb) = ((a0 + f * ra).rem_euclid(la), (b0 + f * rb).rem_euclid(lb));
            if pairs_next {
                let (g, _) = *ins.get(i + 1).ok_or_else(bad)?;
                let (fa, fb) = if from_a { (f, g) } else { (g, f) };
                twins.push(Twin {
                    a: (a0 + fa * ra).rem_euclid(la),
                    a_vertex: true,
                    b: (b0 + fb * rb).rem_euclid(lb),
                    b_vertex: true,
                });
                i += 2;
            } else {
                twins.push(Twin {
                    a: pa,
                    a_vertex: from_a,
                    b: pb,
                    b_vertex: !from_a,
                });
                i += 1;
            }
        }
    }
    // The cuts, by segment.
    let cuts = |pieces: &[Piece], before: &[f64], places: &mut dyn Iterator<Item = f64>| {
        let mut out = vec![Vec::new(); pieces.len()];
        for s in places {
            let e = before.partition_point(|&x| x <= s).saturating_sub(1);
            let (p, s0) = (pieces.get(e).ok_or_else(bad)?, at(before, e)?);
            let t = (s - s0) / p.length();
            if !(t > END_SHARE && t < 1.0 - END_SHARE) {
                return Err(bad());
            }
            out.get_mut(e).ok_or_else(bad)?.push(t);
        }
        for c in &mut out {
            c.sort_by(f64::total_cmp);
        }
        Ok(out)
    };
    let a_cuts = cuts(
        a,
        &sa,
        &mut twins.iter().filter(|t| !t.a_vertex).map(|t| t.a),
    )?;
    let b_cuts = cuts(
        b,
        &sb,
        &mut twins.iter().filter(|t| !t.b_vertex).map(|t| t.b),
    )?;
    // The order round each: `a`'s from its vertex 0, and `b`'s must be the same, turned.
    twins.sort_by(|x, y| x.a.total_cmp(&y.a));
    let mut by_b: Vec<(f64, usize)> = twins.iter().enumerate().map(|(i, t)| (t.b, i)).collect();
    by_b.sort_by(|x, y| x.0.total_cmp(&y.0));
    let n = twins.len();
    let mut rank = vec![0; n];
    for (r, &(_, i)) in by_b.iter().enumerate() {
        *rank.get_mut(i).ok_or_else(bad)? = r;
    }
    let b_start = *rank.first().ok_or_else(bad)?;
    if rank
        .iter()
        .enumerate()
        .any(|(i, &r)| r != (b_start + i) % n)
    {
        return Err(bad());
    }
    Ok(Match {
        a_cuts,
        b_cuts,
        b_start,
    })
}

/// `pieces` with segment `e` cut at each share in `cuts[e]` (increasing).
fn cut(pieces: &[Piece], cuts: &[Vec<f64>]) -> Result<Vec<Piece>, LoftError> {
    if cuts.len() != pieces.len() {
        return Err(LoftError::Defect(LoftDefect::Matching));
    }
    let mut out = Vec::with_capacity(pieces.len());
    for (p, ts) in pieces.iter().zip(cuts) {
        let mut rest = *p;
        let mut done = 0.0;
        for &t in ts {
            let (head, tail) = rest.split((t - done) / (1.0 - done));
            out.push(head);
            rest = tail;
            done = t;
        }
        out.push(rest);
    }
    Ok(out)
}

/// Splits each full circle at the directions of the section it follows (the [module](self)'s
/// rule); a loft of circles only keeps each whole, started at the carried x axis.
fn split_circles(sections: &[Section], placed: &mut [Placed]) -> Result<(), LoftError> {
    let circle = |k: usize| sections.get(k).is_some_and(|s| is_circle(&s.segments));
    let lead = (0..placed.len()).find(|&k| !circle(k));
    let Some(lead) = lead else {
        for p in placed.iter_mut() {
            if let Some(Piece::Arc { c, r, sweep, .. }) = p.pieces.first().copied() {
                let seam = Point2::new(c.x + r, c.y);
                p.pieces = vec![Piece::Arc {
                    c,
                    r,
                    from: 0.0,
                    sweep: TAU * sweep.signum(),
                    a: seam,
                    b: seam,
                }];
            }
        }
        return Ok(());
    };
    for k in 0..placed.len() {
        if !circle(k) {
            continue;
        }
        let followed = if k == 0 { lead } else { k - 1 };
        let (corners, shares) = {
            let f = placed
                .get(followed)
                .ok_or(LoftError::Defect(LoftDefect::Matching))?;
            let centre = f.centre();
            let corners: Vec<Vec3> = f
                .pieces
                .iter()
                .map(|p| f.world(p.start()) - centre)
                .collect();
            let (before, total) = stations(&f.pieces);
            let shares: Vec<f64> = before.iter().map(|s| s / total).collect();
            (corners, shares)
        };
        let p = placed
            .get_mut(k)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        let Some(Piece::Arc { c, r, .. }) = p.pieces.first().copied() else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let local: Vec<Vec2> = corners
            .iter()
            .map(|d| Vec2::new(d.dot(p.a), d.dot(p.s)))
            .collect();
        let angles: Vec<f64> = local.iter().map(|d| fmath::atan2(d.y, d.x)).collect();
        let breaks = circle_breaks(corners.len(), &angles, &shares);
        let mut pieces: Vec<Piece> = Vec::with_capacity(breaks.len());
        let points: Vec<Point2> = breaks.iter().map(|&t| on_circle(c, r, t)).collect();
        for (i, &t0) in breaks.iter().enumerate() {
            let t1 = breaks
                .get(i + 1)
                .copied()
                .unwrap_or_else(|| breaks.first().map_or(0.0, |f| f + TAU));
            let (a, b) = (
                points.get(i).copied(),
                points.get(i + 1).or_else(|| points.first()).copied(),
            );
            let (Some(a), Some(b)) = (a, b) else {
                return Err(LoftError::Defect(LoftDefect::Matching));
            };
            pieces.push(Piece::Arc {
                c,
                r,
                from: t0,
                sweep: t1 - t0,
                a,
                b,
            });
        }
        // Start where the vertices line up best with the followed section's.
        let m = pieces.len();
        let fit = |k: usize| -> f64 {
            local
                .iter()
                .enumerate()
                .filter_map(|(i, d)| pieces.get((i + k) % m).map(|s| (s.start() - c).dot(*d)))
                .sum()
        };
        let mut best = 0;
        for j in 1..m {
            if fit(j) > fit(best) {
                best = j;
            }
        }
        pieces.rotate_left(best);
        p.pieces = pieces;
    }
    Ok(())
}

/// `n` increasing break angles of one turn (the pin's `circle_breaks`, counter-clockwise):
/// `angles` when they go round once in order, else from the first of them at the perimeter
/// `shares`, or evenly.
fn circle_breaks(n: usize, angles: &[f64], shares: &[f64]) -> Vec<f64> {
    if angles.len() == n
        && let Some(run) = one_turn(angles)
    {
        return run;
    }
    let start = angles
        .first()
        .copied()
        .filter(|a| a.is_finite())
        .unwrap_or(0.0);
    let usable = shares.len() == n
        && shares.first().is_some_and(|f| f.abs() < MIN_SWEEP)
        && shares
            .windows(2)
            .all(|w| matches!(w, [a, b] if b - a > MIN_SWEEP))
        && shares
            .last()
            .is_some_and(|f| f.is_finite() && *f < 1.0 - MIN_SWEEP);
    if usable {
        shares.iter().map(|f| start + TAU * f).collect()
    } else {
        (0..n).map(|i| start + TAU * i as f64 / n as f64).collect()
    }
}

/// `along` unwrapped into one increasing turn, or `None` when they do not go round once in
/// order.
fn one_turn(along: &[f64]) -> Option<Vec<f64>> {
    let mut out: Vec<f64> = Vec::with_capacity(along.len());
    for &x in along {
        if !x.is_finite() {
            return None;
        }
        let next = match out.last() {
            Some(&prev) => {
                let step = (x - prev).rem_euclid(TAU);
                if step <= MIN_SWEEP {
                    return None;
                }
                prev + step
            }
            None => x,
        };
        out.push(next);
    }
    let (first, last) = (*out.first()?, *out.last()?);
    (last - first < TAU - MIN_SWEEP).then_some(out)
}
