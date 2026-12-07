// Written for solidcorex. Apache-2.0.
//! A face developed: its loops' edges in the flat, each a line, an arc, a pcurve's image or
//! certified Hermite spans (ported from the pin's `develop/face.rs`, first part).
//!
//! This slice carries the flat edge and face, their rigid motion and mirror, their ends, and
//! the certified class ([`develop_certified_face`]). The exact class (`develop_face`, the
//! chart's `segment` and `point_bound`, a general pcurve on a cylinder or a cone developed as
//! spans) and the comparison of two images (`same_image` and its helpers) are the next slice;
//! research 88 records the plan.
//!
//! | pin (`develop/face.rs`) | here |
//! |---|---|
//! | `FlatEdge::{Seg { seg: Seg2, ends }, Curve, Spans}` | [`FlatEdge::{Line, Arc, Curve, Spans}`](FlatEdge): only lines and arcs are the exact class, so `Seg2`'s other kinds are unrepresentable |
//! | `FlatFace` | [`FlatFace`] |
//! | `along` | [`along`], through [`NurbsCurve::reversed`] (knots negated, exact) |
//! | `FlatEdge::{ends, bound, moved, mirrored}` | the same; `moved` refuses [`FaceRefusal`] |
//! | `FlatFace::{moved, mirrored, bound}` | the same |
//! | `develop_certified_face` | [`develop_certified_face`], refusing with [`WalkRefusal`] |
//! | `flip`, `flip_vec`, `grow`, `control_growth`, `grow_vector`, `mirror_seg`, `mirror_curve`, `flat_ends`, `clamped` | private helpers; `clamped` is [`KnotVector::is_clamped`](scx_nurbs::KnotVector::is_clamped) |
//!
//! An arc here is its centre, its two end points and its sense (scx-planar's arc), not the
//! pin's radius and angles, so its moved rounding is that of the three points it stores; the
//! pin's term for `radius` times each angle has no counterpart.
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-2;
//! N. J. Higham, *Accuracy and Stability of Numerical Algorithms* (2002), §3.1 (`γ_n`).

use core::fmt;

use scx_num::certified::gamma;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::motion2::Rigid2;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;

use crate::spline_edge::{FlatSpan, Pose};
use crate::spline_flat::SplineFlat;
use crate::spline_walk::{WalkRefusal, walk_face};
use crate::uncertainty::{l1, moved_pcurve};

/// A flat edge: a line or an arc of the exact class, a pcurve's image by a linear chart, or
/// Hermite spans of the certified class. Each exact kind carries the proved bound of its two
/// ends' rounding, `[start, end]`.
#[derive(Clone, Debug, PartialEq)]
pub enum FlatEdge {
    /// A line.
    Line {
        /// Its start.
        start: Point2,
        /// Its end.
        end: Point2,
        /// The bound of each end's rounding, `[start, end]`.
        ends: [f64; 2],
    },
    /// A circular arc from `start` to `end` about `centre`, counter-clockwise for
    /// [`Sense::Forward`].
    Arc {
        /// Its centre.
        centre: Point2,
        /// Its start.
        start: Point2,
        /// Its end.
        end: Point2,
        /// Its turning sense.
        sense: Sense,
        /// The bound of each end's rounding, `[start, end]`; each also bounds the centre's.
        ends: [f64; 2],
    },
    /// The image of a pcurve by a linear chart.
    Curve {
        /// The image curve.
        curve: NurbsCurve<2>,
        /// The bound of each end's rounding, `[start, end]`.
        ends: [f64; 2],
        /// The largest bound of any control point's rounding.
        points: f64,
    },
    /// Cubic Hermite spans of the certified class, each within its own `bound` of the
    /// developed edge; `bound` the largest.
    Spans {
        /// The spans in parameter order.
        spans: Vec<FlatSpan>,
        /// The largest span bound.
        bound: f64,
    },
}

/// A developed face: for each loop, its edges' images in order, in the flat frame.
#[derive(Clone, Debug, PartialEq)]
pub struct FlatFace {
    /// The loops, in the face's order.
    pub loops: Vec<Vec<FlatEdge>>,
}

/// Why a flat edge or face is not moved, or has no ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FaceRefusal {
    /// An edge has no ends: a curve on unclamped knots, or spans with none.
    NoExactImage,
    /// A moved control point overflows.
    NotFinite,
}

impl fmt::Display for FaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoExactImage => f.write_str("a flat edge has no exact ends"),
            Self::NotFinite => f.write_str("a moved flat edge is not finite"),
        }
    }
}

impl std::error::Error for FaceRefusal {}

/// The pcurve run with its loop: itself for a forward use; for a backward one its controls
/// reversed and its knots negated in reverse order, each exact.
#[must_use]
pub fn along(c: &NurbsCurve<2>, forward: bool) -> NurbsCurve<2> {
    if forward { c.clone() } else { c.reversed() }
}

/// The reflection `(x, y) -> (x, -y)` of a point.
fn flip(p: Point2) -> Point2 {
    Point2::new(p.x, -p.y)
}

/// The reflection of a vector.
fn flip_vec(v: Vec2) -> Vec2 {
    Vec2::new(v.x, -v.y)
}

/// The rounding a point gains under a rigid motion: two products, a sum and the shift per
/// coordinate.
fn grow(m: &Rigid2, p: Point2) -> f64 {
    let s = m.shift();
    gamma(4) * (p.x.abs() + p.y.abs() + s.x.abs() + s.y.abs())
}

/// The largest rounding a rigid motion adds to a control point of `c`; a rational one's also
/// carries the division by its weight.
fn control_growth(m: &Rigid2, c: &NurbsCurve<2>) -> f64 {
    let rational = c.weights().is_some();
    c.points()
        .iter()
        .map(|&[x, y]| {
            let p = Point2::new(x, y);
            let own = if rational {
                gamma(1) * l1(m.point(p))
            } else {
                0.0
            };
            grow(m, p) + own
        })
        .fold(0.0, f64::max)
}

/// The rounding a rigid motion adds to the rate `d`, `gamma(4)` of its components' sizes.
fn grow_vector(d: Vec2) -> f64 {
    gamma(4) * (d.x.abs() + d.y.abs())
}

/// The end control points of a curve on clamped knots.
fn curve_ends(c: &NurbsCurve<2>) -> Option<[Point2; 2]> {
    if !c.knot_vector().is_clamped() {
        return None;
    }
    match (c.points().first(), c.points().last()) {
        (Some(&[x0, y0]), Some(&[x1, y1])) => Some([Point2::new(x0, y0), Point2::new(x1, y1)]),
        _ => None,
    }
}

impl FlatEdge {
    /// The two ends' images and their proved rounding bounds.
    ///
    /// # Errors
    ///
    /// [`FaceRefusal::NoExactImage`] for a curve on unclamped knots or spans with none.
    pub fn ends(&self) -> Result<([Point2; 2], [f64; 2]), FaceRefusal> {
        match self {
            Self::Line { start, end, ends }
            | Self::Arc {
                start, end, ends, ..
            } => Ok(([*start, *end], *ends)),
            Self::Curve { curve, ends, .. } => curve_ends(curve)
                .map(|p| (p, *ends))
                .ok_or(FaceRefusal::NoExactImage),
            Self::Spans { spans, bound } => match (spans.first(), spans.last()) {
                (Some(first), Some(last)) => Ok(([first.p[0], last.p[1]], [*bound, *bound])),
                _ => Err(FaceRefusal::NoExactImage),
            },
        }
    }

    /// The largest proved rounding bound of the edge's ends, or its largest span bound.
    #[must_use]
    pub fn bound(&self) -> f64 {
        match self {
            Self::Line { ends: [a, b], .. }
            | Self::Arc { ends: [a, b], .. }
            | Self::Curve { ends: [a, b], .. } => a.max(*b),
            Self::Spans { bound, .. } => *bound,
        }
    }

    /// The line or arc as a planar segment; `None` for a curve or spans.
    #[must_use]
    pub fn segment(&self) -> Option<Segment> {
        match *self {
            Self::Line { start, end, .. } => Some(Segment::Line { start, end }),
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ..
            } => Some(Segment::Arc {
                centre,
                start,
                end,
                sense,
            }),
            Self::Curve { .. } | Self::Spans { .. } => None,
        }
    }

    /// The edge carried by a rigid motion, its ends' bounds grown by the rounding the motion
    /// adds.
    ///
    /// # Errors
    ///
    /// [`FaceRefusal::NoExactImage`] for an edge with no ends ([`FlatEdge::ends`]);
    /// [`FaceRefusal::NotFinite`] where a moved control point overflows.
    pub fn moved(&self, m: &Rigid2) -> Result<Self, FaceRefusal> {
        let ([a, b], [ea, eb]) = self.ends()?;
        Ok(match self {
            Self::Line { start, end, .. } => Self::Line {
                start: m.point(*start),
                end: m.point(*end),
                ends: [ea + grow(m, a), eb + grow(m, b)],
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ..
            } => {
                let c = grow(m, *centre);
                Self::Arc {
                    centre: m.point(*centre),
                    start: m.point(*start),
                    end: m.point(*end),
                    sense: *sense,
                    ends: [ea + grow(m, a).max(c), eb + grow(m, b).max(c)],
                }
            }
            Self::Curve { curve, points, .. } => Self::Curve {
                curve: moved_pcurve(m, curve).ok_or(FaceRefusal::NotFinite)?,
                ends: [ea + grow(m, a), eb + grow(m, b)],
                points: points + control_growth(m, curve),
            },
            Self::Spans { spans, .. } => {
                let spans: Vec<FlatSpan> = spans
                    .iter()
                    .map(|sp| {
                        let FlatSpan {
                            t,
                            p: [p0, p1],
                            d: [d0, d1],
                            bound,
                        } = *sp;
                        FlatSpan {
                            t,
                            p: [m.point(p0), m.point(p1)],
                            d: [m.vector(d0), m.vector(d1)],
                            bound: bound
                                + grow(m, p0).max(grow(m, p1))
                                + (t[1] - t[0]) * grow_vector(d0).max(grow_vector(d1)),
                        }
                    })
                    .collect();
                let bound = spans.iter().map(|s| s.bound).fold(0.0, f64::max);
                Self::Spans { spans, bound }
            }
        })
    }

    /// The edge's image under the reflection `(x, y) -> (x, -y)`: an arc turns the other way,
    /// a curve's knots are kept; bounds and parameters kept (negation is exact).
    #[must_use]
    pub fn mirrored(&self) -> Self {
        match self {
            Self::Line { start, end, ends } => Self::Line {
                start: flip(*start),
                end: flip(*end),
                ends: *ends,
            },
            Self::Arc {
                centre,
                start,
                end,
                sense,
                ends,
            } => Self::Arc {
                centre: flip(*centre),
                start: flip(*start),
                end: flip(*end),
                sense: sense.reversed(),
                ends: *ends,
            },
            Self::Curve {
                curve,
                ends,
                points,
            } => Self::Curve {
                curve: mirror_curve(curve),
                ends: *ends,
                points: *points,
            },
            Self::Spans { spans, bound } => Self::Spans {
                spans: spans
                    .iter()
                    .map(|sp| FlatSpan {
                        t: sp.t,
                        p: sp.p.map(flip),
                        d: sp.d.map(flip_vec),
                        bound: sp.bound,
                    })
                    .collect(),
                bound: *bound,
            },
        }
    }
}

/// A pcurve under the reflection `(u, v) -> (u, -v)`, controls (and weighted controls) negated
/// in v; the knots and weights kept. Negation is exact, so the curve stays valid.
fn mirror_curve(c: &NurbsCurve<2>) -> NurbsCurve<2> {
    let kv = c.knot_vector().clone();
    let flipped = |ps: &[[f64; 2]]| ps.iter().map(|&[x, y]| [x, -y]).collect::<Vec<_>>();
    let mirrored = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) => NurbsCurve::from_homogeneous(kv, flipped(wp), w.to_vec()),
        _ => NurbsCurve::new(kv, flipped(c.points()), None),
    };
    // The knots, the counts and the weights are the valid curve's own and every control is
    // finite (negated), so the construction cannot refuse; keep the curve if it ever did.
    mirrored.unwrap_or_else(|_| c.clone())
}

impl FlatFace {
    /// The face carried by a rigid motion, edge by edge; loops and their order kept.
    ///
    /// # Errors
    ///
    /// As [`FlatEdge::moved`].
    pub fn moved(&self, m: &Rigid2) -> Result<Self, FaceRefusal> {
        Ok(Self {
            loops: self
                .loops
                .iter()
                .map(|lp| lp.iter().map(|e| e.moved(m)).collect::<Result<Vec<_>, _>>())
                .collect::<Result<Vec<_>, _>>()?,
        })
    }

    /// The face's image under the reflection `(x, y) -> (x, -y)`, edge by edge.
    #[must_use]
    pub fn mirrored(&self) -> Self {
        Self {
            loops: self
                .loops
                .iter()
                .map(|lp| lp.iter().map(FlatEdge::mirrored).collect())
                .collect(),
        }
    }

    /// The largest rounding bound over every edge; `0` for a face with no edge.
    #[must_use]
    pub fn bound(&self) -> f64 {
        self.loops
            .iter()
            .flatten()
            .map(FlatEdge::bound)
            .fold(0.0, f64::max)
    }
}

/// Every loop of a face on `flat`, a B-spline surface certified to lie flat, developed at
/// `depth` (the certified class): each edge as spans within `target`, walked from the first
/// loop's first edge, whose start is the flat's origin and whose heading is `+x`.
///
/// # Errors
///
/// The walk's refusals ([`walk_face`]).
pub fn develop_certified_face(
    flat: &SplineFlat<'_>,
    depth: f64,
    loops: &[Vec<NurbsCurve<2>>],
    target: f64,
) -> Result<FlatFace, WalkRefusal> {
    let start = Pose {
        point: [Ivl::from(0.0), Ivl::from(0.0)],
        direction: [Ivl::from(1.0), Ivl::from(0.0)],
    };
    let walked = walk_face(flat, depth, loops, &start, target)?;
    Ok(FlatFace {
        loops: walked
            .loops
            .into_iter()
            .map(|l| {
                l.edges
                    .into_iter()
                    .map(|e| FlatEdge::Spans {
                        spans: e.spans,
                        bound: e.bound,
                    })
                    .collect()
            })
            .collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    fn line_curve(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![a, b],
            None,
        )
        .unwrap()
    }

    fn quarter_turn_shift() -> Rigid2 {
        Rigid2::new(core::f64::consts::FRAC_PI_2, Vec2::new(10.0, -3.0)).unwrap()
    }

    // The pin's a_backward_use_runs_its_pcurve_the_other_way: a backward use reverses the
    // controls and negates the knots; a forward one keeps the curve; twice back is the curve.
    #[test]
    fn a_backward_use_runs_its_pcurve_the_other_way() {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 2.0], [2.0, 0.5], [3.0, 1.0]],
            None,
        )
        .unwrap();
        assert_eq!(along(&c, true), c);
        let back = along(&c, false);
        assert_eq!(
            back.points(),
            &[[3.0, 1.0], [2.0, 0.5], [1.0, 2.0], [0.0, 0.0]]
        );
        assert_eq!(back.knots(), &[-1.0, -1.0, -1.0, -0.5, 0.0, 0.0, 0.0]);
        assert_eq!(along(&back, false), c);
    }

    // The pin's a_flat_edge_moves_with_its_ends: a line, an arc and a curve keep their ends'
    // images under the motion, and the bounds grow by at least the motion's rounding.
    #[test]
    fn a_flat_edge_moves_with_its_ends() {
        let m = quarter_turn_shift();
        let line = FlatEdge::Line {
            start: Point2::new(1.0, 0.0),
            end: Point2::new(4.0, 2.0),
            ends: [1e-15, 2e-15],
        };
        let arc = FlatEdge::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(2.0, 0.0),
            end: Point2::new(0.0, 2.0),
            sense: Sense::Forward,
            ends: [0.0, 0.0],
        };
        let curve = FlatEdge::Curve {
            curve: line_curve([1.0, 1.0], [5.0, -2.0]),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        for e in [line, arc, curve] {
            let ([a, b], [ea, eb]) = e.ends().unwrap();
            let moved = e.moved(&m).unwrap();
            let ([ma, mb], [fa, fb]) = moved.ends().unwrap();
            let near = |p: Point2, q: Point2| (p - q).length() <= 1e-13;
            assert!(near(ma, m.point(a)) && near(mb, m.point(b)));
            assert!(fa >= ea + grow(&m, a) && fb >= eb + grow(&m, b));
            assert!(moved.bound() >= e.bound());
        }
    }

    // The pin's a_moved_span_bound_carries_the_rate_rounding: a span's moved bound carries the
    // rounding of both its ends and its rates over its parameter length.
    #[test]
    fn a_moved_span_bound_carries_the_rate_rounding() {
        let m = quarter_turn_shift();
        let span = FlatSpan {
            t: [0.0, 2.0],
            p: [Point2::new(0.0, 0.0), Point2::new(3.0, 0.0)],
            d: [Vec2::new(1.5, 0.0), Vec2::new(1.5, 0.0)],
            bound: 1e-9,
        };
        let e = FlatEdge::Spans {
            spans: vec![span],
            bound: 1e-9,
        };
        let FlatEdge::Spans { spans, bound } = e.moved(&m).unwrap() else {
            panic!("spans stay spans");
        };
        let want =
            1e-9 + grow(&m, span.p[0]).max(grow(&m, span.p[1])) + 2.0 * grow_vector(span.d[0]);
        assert_eq!(spans[0].bound, want);
        assert_eq!(bound, want);
    }

    // A mirror twice is the edge back, bit for bit, and turns an arc the other way.
    #[test]
    fn a_mirror_twice_is_the_edge() {
        let arc = FlatEdge::Arc {
            centre: Point2::new(1.0, 1.0),
            start: Point2::new(3.0, 1.0),
            end: Point2::new(1.0, 3.0),
            sense: Sense::Forward,
            ends: [1e-15, 1e-15],
        };
        let FlatEdge::Arc { sense, end, .. } = arc.mirrored() else {
            panic!("an arc stays an arc");
        };
        assert_eq!(sense, Sense::Reversed);
        assert_eq!(end, Point2::new(1.0, -3.0));
        assert_eq!(arc.mirrored().mirrored(), arc);
        let curve = FlatEdge::Curve {
            curve: line_curve([1.0, 1.0], [5.0, -2.0]),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        assert_eq!(curve.mirrored().mirrored(), curve);
        let face = FlatFace {
            loops: vec![vec![arc, curve]],
        };
        assert_eq!(face.mirrored().mirrored(), face);
        assert_eq!(face.bound(), 1e-15);
    }

    // An edge with no ends refuses to move: spans with none, a curve on unclamped knots.
    #[test]
    fn an_edge_with_no_ends_is_refused() {
        let empty = FlatEdge::Spans {
            spans: Vec::new(),
            bound: 0.0,
        };
        assert_eq!(empty.ends(), Err(FaceRefusal::NoExactImage));
        let open = FlatEdge::Curve {
            curve: NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 1.0, 2.0, 3.0]).unwrap(),
                vec![[0.0, 0.0], [1.0, 1.0]],
                None,
            )
            .unwrap(),
            ends: [0.0, 0.0],
            points: 0.0,
        };
        assert_eq!(
            open.moved(&quarter_turn_shift()),
            Err(FaceRefusal::NoExactImage)
        );
    }
}
