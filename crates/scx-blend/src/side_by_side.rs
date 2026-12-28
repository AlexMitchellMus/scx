// Written for solidcorex. Apache-2.0.
//! Whether two edges of a body run side by side, and whether one is a piece of another's line or circle, for
//! the kept far edges of a request of several rounds ([`crate::kept_first`], row `PF7336`).
//!
//! Each question has three answers ([`Told`]). Yes and no are shown: yes by two edges known to be straight
//! ([`crate::outline::line_edge`], every pole of a net's curve within its tolerance) or two arcs about one
//! axis, with a stretch in common; no by the same, or by a point of a curve that stands off the line. Points
//! that stand *on* it show nothing, however many: a cubic may cross a line in three places and lie elsewhere.
//! What is left is undecided, and the caller says what it does then.

use std::collections::BTreeMap;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape};
use scx_curve::{Circle, Curve, Line};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::insert::InsertError;
use crate::kept_first::Walk;
use crate::outline::DIR_TOL;

/// What is known of a question about two edges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Told {
    /// Shown to be so.
    Yes,
    /// Shown not to be.
    No,
    /// Neither.
    Undecided,
}

impl Told {
    pub(crate) const fn of(is: bool) -> Self {
        if is { Self::Yes } else { Self::No }
    }

    /// Both this and `other`.
    pub(crate) const fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::No, _) | (_, Self::No) => Self::No,
            (Self::Yes, Self::Yes) => Self::Yes,
            _ => Self::Undecided,
        }
    }
}

/// An edge as it is compared.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Shape {
    /// Known to be straight: its line and its ends.
    Line(Line, [Point3; 2]),
    /// An arc or a whole circle: half of what it turns through, and its middle.
    Arc {
        circle: Circle,
        half: f64,
        middle: Point3,
    },
    /// Any other.
    Other,
}

/// The edges of one body as they were read, each once: to know a net's curve straight takes all its poles.
/// They are paid for before, 16 to a unit, and the stop is looked at as they are ([`Walk`]); the reading
/// itself ([`scx_curve::Curve::line_within`]) then runs in one go.
#[derive(Default)]
pub(crate) struct Shapes(BTreeMap<EdgeId, Shape>);

impl Shapes {
    /// Edge `e`, its poles paid for on `walk` before they are read.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn of(
        &mut self,
        body: &Brep,
        e: EdgeId,
        walk: &mut Walk<'_>,
    ) -> Result<Shape, InsertError> {
        walk.step()?;
        if let Some(&known) = self.0.get(&e) {
            return Ok(known);
        }
        let shape = match body.edge(e).map(|ed| (ed, ed.shape())) {
            Some((
                ed,
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                },
            )) => ed.middle().map(|middle| Shape::Arc {
                circle: *c,
                half: 0.5 * (interval.max() - interval.min()),
                middle,
            }),
            Some((_, EdgeShape::Curve { curve, .. })) => {
                if let Curve::Nurbs(n) = curve {
                    walk.steps(n.points().len())?;
                }
                crate::outline::line_edge(body, e).map(|(l, ends)| Shape::Line(l, ends))
            }
            _ => None,
        }
        .unwrap_or(Shape::Other);
        self.0.insert(e, shape);
        Ok(shape)
    }

    /// Whether edges `x` and `y` run side by side for a stretch longer than `tol`: of two parallel straight
    /// edges, their extents along them overlap; of two arcs about one axis, their turns do. Two straight
    /// edges that are not parallel do not where `y` has no such stretch along `x`, and are undecided where it
    /// has; so is every other pair.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn abreast(
        &mut self,
        body: &Brep,
        [x, y]: [EdgeId; 2],
        tol: f64,
        walk: &mut Walk<'_>,
    ) -> Result<Told, InsertError> {
        let pair = (self.of(body, x, walk)?, self.of(body, y, walk)?);
        Ok(match pair {
            (Shape::Line(_, [p, q]), Shape::Line(_, other)) => {
                let (Some(d), Some(w)) = (way(p, q), way(other[0], other[1])) else {
                    return Ok(Told::Undecided);
                };
                let [s, t] = other.map(|o| (o - p).dot(d));
                if (q - p).dot(d).min(s.max(t)) - s.min(t).max(0.0) <= tol {
                    Told::No
                } else if d.cross(w).length() <= DIR_TOL {
                    Told::Yes
                } else {
                    Told::Undecided
                }
            }
            (
                Shape::Arc {
                    circle: c,
                    half,
                    middle: m,
                },
                Shape::Arc {
                    circle: k,
                    half: other,
                    middle: n,
                },
            ) if one_axis(&c, &k, body.resolution().approx().mm()) => {
                // how far the middles are turned from each other, against half of what each turns
                let a = Vec3::from(c.frame().z());
                let out = |p: Point3| {
                    let d = p - c.frame().origin();
                    d - a * d.dot(a)
                };
                let (m, n) = (out(m), out(n));
                let apart = fmath::atan2(m.cross(n).length(), m.dot(n));
                Told::of((half + other - apart) * c.radius().mm() > tol)
            }
            _ => Told::Undecided,
        })
    }

    /// Whether edge `x` is a piece of the line or the circle of edge `far`: both known to be straight, or
    /// both arcs, and on it. No, where a point of `x` stands off it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn piece_of(
        &mut self,
        body: &Brep,
        [x, far]: [EdgeId; 2],
        walk: &mut Walk<'_>,
    ) -> Result<Told, InsertError> {
        if x == far {
            return Ok(Told::Yes);
        }
        let tol = body.resolution().approx().mm();
        let on = self.of(body, far, walk)?;
        Ok(match (self.of(body, x, walk)?, on) {
            (Shape::Line(_, ends), Shape::Line(..)) => {
                Told::of(ends.iter().all(|&p| off(on, p).is_some_and(|d| d <= tol)))
            }
            (Shape::Arc { circle: c, .. }, Shape::Arc { circle: k, .. }) => {
                let level = (c.frame().origin() - k.frame().origin()).length() <= tol;
                let wide = (c.radius().mm() - k.radius().mm()).abs() <= tol;
                Told::of(level && wide && one_axis(&c, &k, tol))
            }
            (_, Shape::Other) => Told::Undecided,
            _ => match body.edge(x) {
                Some(ed) if leaves(ed, on, tol, walk)? => Told::No,
                _ => Told::Undecided,
            },
        })
    }

    /// Whether edge `x` is known to be straight and parallel to `e`, itself known to be straight. No, where
    /// a point of `x` stands off the line through its ends, or that line is not parallel.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn along(
        &mut self,
        body: &Brep,
        [x, e]: [EdgeId; 2],
        walk: &mut Walk<'_>,
    ) -> Result<Told, InsertError> {
        let (Shape::Line(_, [p, q]), Some(ed)) = (self.of(body, e, walk)?, body.edge(x)) else {
            return Ok(Told::Undecided);
        };
        let [s, t] = [ed.start().point(), ed.end().point()];
        let (Some(d), Some(w)) = (way(p, q), way(s, t)) else {
            return Ok(Told::No);
        };
        if d.cross(w).length() > DIR_TOL {
            return Ok(Told::No);
        }
        let shape = self.of(body, x, walk)?;
        if matches!(shape, Shape::Line(..)) {
            return Ok(Told::Yes);
        }
        let Ok(chord) = Line::new(s, w) else {
            return Ok(Told::Undecided);
        };
        let tol = body.resolution().approx().mm();
        let gone = leaves(ed, Shape::Line(chord, [s, t]), tol, walk)?;
        Ok(if gone { Told::No } else { Told::Undecided })
    }
}

/// The unit direction from `p` to `q`.
fn way(p: Point3, q: Point3) -> Option<Vec3> {
    (q - p).normalized().map(Vec3::from)
}

/// Whether two circles turn about one axis.
fn one_axis(c: &Circle, k: &Circle, tol: f64) -> bool {
    let a = Vec3::from(c.frame().z());
    let between = k.frame().origin() - c.frame().origin();
    a.cross(Vec3::from(k.frame().z())).length() <= DIR_TOL && between.cross(a).length() <= tol
}

/// How far `p` stands off the line or the circle `on`; `None` where it is neither.
fn off(on: Shape, p: Point3) -> Option<f64> {
    match on {
        Shape::Line(_, [s, t]) => Some((p - s).cross(way(s, t)?).length()),
        Shape::Arc { circle, .. } => {
            let a = Vec3::from(circle.frame().z());
            let d = p - circle.frame().origin();
            let up = d.dot(a);
            let out = (d - a * up).length() - circle.radius().mm();
            Some((up * up + out * out).sqrt())
        }
        Shape::Other => None,
    }
}

/// Whether a point of the curve of edge `x` stands farther than `tol` off the line or the circle `on`. On
/// each polynomial piece of degree `n` more points are read than one not on it has in common with it: `n`
/// with a line, `2n` with a circle.
///
/// # Errors
///
/// A spent budget or a stop.
fn leaves(x: Edge<'_>, on: Shape, tol: f64, walk: &mut Walk<'_>) -> Result<bool, InsertError> {
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return Ok(false);
    };
    let (whole, conic) = ([interval.min(), interval.max()], 2);
    let (knots, degree) = match curve {
        Curve::Nurbs(n) => (n.knots(), n.degree()),
        _ => (&whole[..], conic),
    };
    let points = 2 * degree;
    for piece in knots.windows(2) {
        walk.step()?;
        let &[lo, hi] = piece else {
            continue;
        };
        let (lo, hi) = (lo.max(interval.min()), hi.min(interval.max()));
        if lo >= hi {
            continue;
        }
        for i in 0..=points {
            walk.step()?;
            #[allow(clippy::cast_precision_loss)] // a small degree
            let t = lo + (hi - lo) * (i as f64 / points as f64);
            if off(on, curve.point(t)).is_some_and(|d| d > tol) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}
