// Written for solidcorex. Apache-2.0.
//! The surfaces of a contour flange's profile: the drawn profile of lines and circular arcs moved
//! a depth through the sheet, end to end again (ported from the pin's `develop/contour.rs`).
//!
//! Every joint is a closed form: two lines meet at `corner + depth·(n₁ + n₂)/(1 + n₁·n₂)`, a line
//! or an arc beside an arc where the shifted line and circle, or the two circles, cross nearest
//! the corner; an arc's radius moves by the depth and its ends stay on its circle.
//!
//! | pin | here |
//! |---|---|
//! | `flip: bool` | [`ContourSide`] |
//! | a free-form piece returned unshifted | refused: [`ContourRefusal::FreeForm`] |
//! | a zero tangent at the first or last end read as no shift (`unwrap_or(Vec2::ZERO)`) | refused: [`ContourRefusal::ZeroLength`] |
//! | an arc's angles kept where its joint is smooth, so its end and its neighbour's could part | every joint one point; an arc's end there on its circle |
//! | bare `1e-9`, `1e-12` | [`CONTOUR_TOL`], [`PARALLEL_TOL`] |
//! | refusals without a place | each names its piece or joint |
//!
//! No recursion.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};

use crate::seg::{SegFault, arc_angles};
use scx_planar::Segment;

/// The least a line or an arc of the shifted profile may keep, the least `1 + n₁·n₂` at a sharp
/// joint of two lines, and the least an arc's shifted radius may leave (mm, or radians for an
/// arc's sweep): the pin's.
pub const CONTOUR_TOL: f64 = 1e-9;

/// Two shifted lines whose directions' cross product is below this are parallel: they do not
/// cross.
pub const PARALLEL_TOL: f64 = 1e-12;

/// Which side of the profile's travel the material lies on. The surfaces lie on the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContourSide {
    /// On the right of the travel (the pin's `flip = false`).
    Right,
    /// On the left of the travel (the pin's `flip = true`).
    Left,
}

/// Why a contour profile has no surfaces at the depth asked. Each names the piece (its index in
/// the profile) or the joint (the index of the piece after it).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContourRefusal {
    /// The profile is empty.
    Empty,
    /// The depth or the thickness is not finite, or the thickness is not above 0.
    NotFinite,
    /// A piece is not a segment ([`Segment::check`]).
    Piece {
        /// Which piece.
        piece: usize,
        /// Why.
        fault: SegFault,
    },
    /// A piece is a conic, a cubic or a Bézier: only lines and circular arcs are shifted exactly.
    FreeForm {
        /// Which piece.
        piece: usize,
    },
    /// A piece has no direction at an end, so none to shift it across.
    ZeroLength {
        /// Which piece.
        piece: usize,
    },
    /// Two lines meet turning back on each other, so their shifted lines never meet.
    TurnsBack {
        /// Which joint.
        joint: usize,
    },
    /// At a sharp joint beside an arc, the shifted line and circle (or two circles) miss.
    CornersMiss {
        /// Which joint.
        joint: usize,
    },
    /// A line is shorter than the shifted joints at its ends leave it.
    LineTooShort {
        /// Which piece.
        piece: usize,
    },
    /// An arc's shifted radius is no larger than the sheet is thick where the material lies
    /// inside it (no larger than zero otherwise).
    RadiusTooSmall {
        /// Which piece.
        piece: usize,
    },
    /// An arc is shorter than the shifted joints at its ends leave it.
    ArcTooShort {
        /// Which piece.
        piece: usize,
    },
}

/// The surfaces of a contour flange's profile `segs` drawn `depth` into the material from the
/// face the surfaces are: each line shifted, each arc's radius changed, end to end again. The
/// material lies on `side` of the travel; a surface lies on the other side of the profile, and
/// `thickness` is the sheet's.
///
/// Where two pieces meet turning no more than `smooth` radians, the shifted pieces meet on the
/// common normal (on an arc's circle where the piece after the joint is an arc); at a sharper
/// joint they meet where the shifted curves cross: two lines at
/// `corner + depth·(n₁ + n₂)/(1 + n₁·n₂)`, a line or an arc beside an arc where the shifted line
/// and circle, or the two circles, cross nearest the corner. A depth of 0 gives the profile back.
///
/// # Errors
/// A [`ContourRefusal`] naming why the shifted profile does not hold together, and where.
pub fn offset_contour(
    segs: &[Segment],
    depth: f64,
    thickness: f64,
    side: ContourSide,
    smooth: f64,
) -> Result<Vec<Segment>, ContourRefusal> {
    if segs.is_empty() {
        return Err(ContourRefusal::Empty);
    }
    if !(depth.is_finite() && thickness.is_finite() && thickness > 0.0) {
        return Err(ContourRefusal::NotFinite);
    }
    let pieces = segs
        .iter()
        .enumerate()
        .map(|(piece, seg)| Piece::new(piece, seg, side))
        .collect::<Result<Vec<_>, _>>()?;
    if depth == 0.0 {
        return Ok(segs.to_vec());
    }
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Err(ContourRefusal::Empty);
    };
    let mut at = Vec::with_capacity(pieces.len() + 1);
    let mut sharp = vec![false; pieces.len() + 1];
    at.push(first.shifted_end(first.start, first.n_start, depth));
    for (joint, (a, b)) in (1..).zip(pieces.iter().zip(pieces.iter().skip(1))) {
        let corner = a.end;
        let (na, nb) = (a.n_end, b.n_start);
        // The turn between the two travels: the normals turn as they do.
        let turn = fmath::atan2(na.cross(nb).abs(), na.dot(nb));
        let point = if turn <= smooth {
            match b.kind {
                Kind::Arc { .. } => b.shifted_end(corner, nb, depth),
                Kind::Line => a.shifted_end(corner, na, depth),
            }
        } else if let (Kind::Line, Kind::Line) = (a.kind, b.kind) {
            let meet = 1.0 + na.dot(nb);
            if meet.is_nan() || meet <= CONTOUR_TOL {
                return Err(ContourRefusal::TurnsBack { joint });
            }
            corner + (na + nb) * (depth / meet)
        } else {
            if let Some(s) = sharp.get_mut(joint) {
                *s = true;
            }
            crossing(
                a.shifted(corner, na, depth),
                b.shifted(corner, nb, depth),
                corner,
            )
            .ok_or(ContourRefusal::CornersMiss { joint })?
        };
        at.push(point);
    }
    at.push(last.shifted_end(last.end, last.n_end, depth));
    pieces
        .iter()
        .zip(at.iter().zip(at.iter().skip(1)))
        .enumerate()
        .map(|(i, (p, (&from, &to)))| p.cut(i, from, to, depth, thickness))
        .collect()
}

/// A piece's kind as far as its shift is concerned.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Line,
    Arc {
        centre: Point2,
        sense: Sense,
        /// Its radius once shifted by a depth of 1 per unit: `radius + grow · depth`.
        grow: f64,
        radius: f64,
        /// Its signed sweep as drawn.
        sweep: f64,
        /// The material lies toward its centre.
        inward: bool,
    },
}

/// A profile piece with its ends and its normals away from the material there (unit).
#[derive(Debug, Clone, Copy)]
struct Piece {
    kind: Kind,
    start: Point2,
    end: Point2,
    n_start: Vec2,
    n_end: Vec2,
}

impl Piece {
    fn new(piece: usize, seg: &Segment, side: ContourSide) -> Result<Self, ContourRefusal> {
        crate::seg::check_segment(seg).map_err(|fault| ContourRefusal::Piece { piece, fault })?;
        let short = ContourRefusal::ZeroLength { piece };
        // Away from the material: the travel turned toward the side it is not on.
        let away = |t: Vec2| -> Result<Vec2, ContourRefusal> {
            let d = t.normalized().ok_or(short)?.as_vec();
            Ok(match side {
                ContourSide::Right => d.perp(),
                ContourSide::Left => -d.perp(),
            })
        };
        let (start, end) = (seg.start(), seg.end());
        match *seg {
            Segment::Line { .. } => {
                let n = away(end - start)?;
                Ok(Self {
                    kind: Kind::Line,
                    start,
                    end,
                    n_start: n,
                    n_end: n,
                })
            }
            Segment::Arc { centre, sense, .. } => {
                let [radius, _, sweep] = arc_angles(centre, start, end, sense);
                // The travel is the radius turned a quarter the arc's way.
                let travel = |p: Point2| match sense {
                    Sense::Forward => (p - centre).perp(),
                    Sense::Reversed => -(p - centre).perp(),
                };
                // Counter-clockwise, the right of the travel is outside the circle.
                let inward = matches!(
                    (sense, side),
                    (Sense::Reversed, ContourSide::Right) | (Sense::Forward, ContourSide::Left)
                );
                Ok(Self {
                    kind: Kind::Arc {
                        centre,
                        sense,
                        grow: if inward { 1.0 } else { -1.0 },
                        radius,
                        sweep,
                        inward,
                    },
                    start,
                    end,
                    n_start: away(travel(start))?,
                    n_end: away(travel(end))?,
                })
            }
            _ => Err(ContourRefusal::FreeForm { piece }),
        }
    }

    /// The point `depth` from `p` (an end of this piece) along `n`: on the shifted circle, along
    /// its radius, for an arc.
    fn shifted_end(&self, p: Point2, n: Vec2, depth: f64) -> Point2 {
        match self.kind {
            Kind::Line => p + n * depth,
            Kind::Arc {
                centre,
                grow,
                radius,
                ..
            } => match (p - centre).normalized() {
                Some(u) => centre + u.as_vec() * (radius + grow * depth),
                None => p + n * depth,
            },
        }
    }

    /// This piece's surface near `corner`, extended past its ends.
    fn shifted(&self, corner: Point2, n: Vec2, depth: f64) -> Shifted {
        match self.kind {
            Kind::Arc {
                centre,
                grow,
                radius,
                ..
            } => Shifted::Circle {
                c: centre,
                r: radius + grow * depth,
            },
            Kind::Line => Shifted::Line {
                p: corner + n * depth,
                d: Vec2::new(n.y, -n.x),
            },
        }
    }

    /// The shifted piece `i` from `from` to `to`.
    fn cut(
        &self,
        i: usize,
        from: Point2,
        to: Point2,
        depth: f64,
        thickness: f64,
    ) -> Result<Segment, ContourRefusal> {
        match self.kind {
            Kind::Line => {
                let d = (self.end - self.start)
                    .normalized()
                    .ok_or(ContourRefusal::ZeroLength { piece: i })?;
                let along = (to - from).dot(d.as_vec());
                if along.is_nan() || along <= CONTOUR_TOL {
                    return Err(ContourRefusal::LineTooShort { piece: i });
                }
                Ok(Segment::Line {
                    start: from,
                    end: to,
                })
            }
            Kind::Arc {
                centre,
                sense,
                grow,
                radius,
                sweep: drawn,
                inward,
            } => {
                let shifted = radius + grow * depth;
                let inner = if inward { thickness } else { 0.0 };
                if !(shifted.is_finite() && shifted - inner > CONTOUR_TOL) {
                    return Err(ContourRefusal::RadiusTooSmall { piece: i });
                }
                // The sweep from `from` to `to` nearest the drawn one, the same way round.
                let [_, _, now] = arc_angles(centre, from, to, sense);
                let off = now - drawn;
                let cut = drawn + (off - TAU * (off / TAU).round());
                if !(cut.signum() == drawn.signum() && cut.abs() > CONTOUR_TOL) {
                    return Err(ContourRefusal::ArcTooShort { piece: i });
                }
                Ok(Segment::Arc {
                    centre,
                    start: from,
                    end: to,
                    sense,
                })
            }
        }
    }
}

/// A profile piece's surface near a joint, extended past its ends.
#[derive(Debug, Clone, Copy)]
enum Shifted {
    /// Through `p` along `d` (unit).
    Line { p: Point2, d: Vec2 },
    /// About `c` at radius `r`.
    Circle { c: Point2, r: f64 },
}

/// Where two shifted surfaces cross, the crossing nearest `corner` where there are two; `None`
/// where they miss (or are parallel lines).
fn crossing(a: Shifted, b: Shifted, corner: Point2) -> Option<Point2> {
    let nearest = |p0: Point2, p1: Point2| {
        if p1.distance(corner) < p0.distance(corner) {
            p1
        } else {
            p0
        }
    };
    match (a, b) {
        (Shifted::Line { p, d }, Shifted::Circle { c, r })
        | (Shifted::Circle { c, r }, Shifted::Line { p, d }) => {
            // |p + s d − c| = r with |d| = 1: s² + 2 s d·(p − c) + |p − c|² − r² = 0.
            let w = p - c;
            let (half_b, q) = (d.dot(w), w.dot(w) - r * r);
            let disc = half_b * half_b - q;
            (disc >= 0.0).then(|| {
                let root = disc.sqrt();
                nearest(p + d * (-half_b - root), p + d * (-half_b + root))
            })
        }
        (Shifted::Circle { c: c0, r: r0 }, Shifted::Circle { c: c1, r: r1 }) => {
            let between = c1 - c0;
            let dd = between.dot(between);
            if dd.is_nan() || dd <= 0.0 {
                return None;
            }
            let dist = dd.sqrt();
            let along = (dd + r0 * r0 - r1 * r1) / (2.0 * dist);
            let h2 = r0 * r0 - along * along;
            (h2 >= 0.0).then(|| {
                let u = between / dist;
                let (mid, across) = (c0 + u * along, u.perp() * h2.sqrt());
                nearest(mid + across, mid - across)
            })
        }
        (Shifted::Line { p: p0, d: d0 }, Shifted::Line { p: p1, d: d1 }) => {
            let det = d0.cross(d1);
            (det.abs() > PARALLEL_TOL).then(|| p0 + d0 * ((p1 - p0).cross(d1) / det))
        }
    }
}
