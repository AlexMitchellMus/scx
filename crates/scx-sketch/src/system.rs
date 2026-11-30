// Written for solidcorex. Apache-2.0.
//! A 2-D constraint system: scalar variables (free or fixed), points as pairs of them, and
//! constraints over points whose residuals are SK1's ([`crate::residual`]), written once
//! over a [`Scalar`] and evaluated in `f64`, [`Grad`] (the exact Jacobian) and
//! [`Ivl`](scx_num::interval::Ivl) (the certificate).
//!
//! The system holds the structure only. The values are the solve's input
//! ([`solve`](crate::solve::solve)'s `start`), so one system serves many starts (a drag).
//! A fixed variable takes its value from the start and is never moved.
//!
//! Every residual is a length (mm), and every variable a coordinate: the Jacobian is
//! unitless, which the solve's damping relies on (research 79 §32).

use core::fmt;

use scx_num::vector3d::Point3;

use crate::Grad;
use crate::error::ResidualError;
use crate::residual::{point_on_circle, point_on_line};
use crate::scalar::Scalar;

/// A variable of a [`System`]: its index in the values.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Var(u32);

impl Var {
    pub(crate) const fn new(index: u32) -> Self {
        Self(index)
    }

    /// The variable's index in the values.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A point of a [`System`]: two variables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PointVar {
    /// The x coordinate.
    pub x: Var,
    /// The y coordinate.
    pub y: Var,
}

/// A constraint of a [`System`]: its index in the order added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ConstraintId(u32);

impl ConstraintId {
    pub(crate) const fn new(index: u32) -> Self {
        Self(index)
    }

    /// The constraint's index in the order added.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A constraint on points. Each residual is a length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Constraint {
    /// `a` and `b` are one point: two rows, `b - a`.
    Coincident {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `a` and `b` are `distance` apart: one row, `|b - a| - distance`. A distance of 0 is
    /// [`Constraint::Coincident`]'s two rows, since the length has no derivative where it
    /// is met.
    Distance {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
        /// The distance, finite and not negative (mm).
        distance: f64,
    },
    /// `a` and `b` have one y: one row, `b.y - a.y`.
    Horizontal {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `a` and `b` have one x: one row, `b.x - a.x`.
    Vertical {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `p` lies on the line through `a` and `b`: one row, the signed distance (SK1's
    /// [`point_on_line`] in the plane `z = 0`, its one nonzero component).
    PointOnLine {
        /// The point held.
        p: PointVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
    },
    /// `p` lies on the circle through `a`, `b` and `c`: one row, the radial error (SK1's
    /// [`point_on_circle`] in the plane `z = 0`; its height is zero there).
    PointOnCircle {
        /// The point held.
        p: PointVar,
        /// A point of the circle.
        a: PointVar,
        /// A second point of the circle.
        b: PointVar,
        /// A third point of the circle.
        c: PointVar,
    },
}

/// The most variables one constraint reads ([`Constraint::PointOnCircle`]'s four points).
pub(crate) const MAX_LOCAL: usize = 8;
/// The most rows one constraint gives.
pub(crate) const MAX_ROWS: usize = 2;

/// A constraint's rows in a ring: `len` of the `MAX_ROWS` are used.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rows<T> {
    pub(crate) r: [T; MAX_ROWS],
    pub(crate) len: usize,
}

/// One constraint's rows in `f64` and their exact gradients in its local variables.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Linearized {
    pub(crate) r: [f64; MAX_ROWS],
    pub(crate) d: [[f64; MAX_LOCAL]; MAX_ROWS],
    pub(crate) len: usize,
}

impl Constraint {
    /// The variables the constraint reads, in the order its residual takes them, and how
    /// many of the `MAX_LOCAL` are used.
    pub(crate) fn vars(&self) -> ([Var; MAX_LOCAL], usize) {
        let z = Var(0);
        let flat = |ps: &[PointVar]| {
            let mut out = [z; MAX_LOCAL];
            let mut k = 0;
            for (slot, v) in out.iter_mut().zip(ps.iter().flat_map(|p| [p.x, p.y])) {
                *slot = v;
                k += 1;
            }
            (out, k)
        };
        match *self {
            Self::Coincident { a, b }
            | Self::Distance { a, b, .. }
            | Self::Horizontal { a, b }
            | Self::Vertical { a, b } => flat(&[a, b]),
            Self::PointOnLine { p, a, b } => flat(&[p, a, b]),
            Self::PointOnCircle { p, a, b, c } => flat(&[p, a, b, c]),
        }
    }

    /// The number of rows.
    pub(crate) fn rows(&self) -> usize {
        match *self {
            Self::Coincident { .. } | Self::Distance { distance: 0.0, .. } => 2,
            _ => 1,
        }
    }

    /// The target length the constraint carries (a distance), for the solve's scale.
    pub(crate) fn target(&self) -> f64 {
        match *self {
            Self::Distance { distance, .. } => distance,
            _ => 0.0,
        }
    }

    /// The rows over local values `x` (in [`Constraint::vars`]' order; the unused tail
    /// ignored), one body for every ring.
    pub(crate) fn residual<T: Scalar>(&self, x: [T; MAX_LOCAL]) -> Result<Rows<T>, ResidualError> {
        let zero = T::lift(0.0);
        let [x0, y0, x1, y1, x2, y2, x3, y3] = x;
        let p3 = |x: T, y: T| Point3::new(x, y, zero);
        let one = |r: T| Rows {
            r: [r, zero],
            len: 1,
        };
        let rows = match *self {
            Self::Coincident { .. } => Rows {
                r: [x1 - x0, y1 - y0],
                len: 2,
            },
            Self::Distance { distance, .. } => {
                if distance == 0.0 {
                    Rows {
                        r: [x1 - x0, y1 - y0],
                        len: 2,
                    }
                } else {
                    one(T::hypot3(x1 - x0, y1 - y0, zero) - T::lift(distance))
                }
            }
            Self::Horizontal { .. } => one(y1 - y0),
            Self::Vertical { .. } => one(x1 - x0),
            Self::PointOnLine { .. } => {
                let [_, _, z] = point_on_line(p3(x0, y0), p3(x1, y1), p3(x2, y2))?;
                one(z)
            }
            Self::PointOnCircle { .. } => {
                let [_, radial] = point_on_circle(p3(x0, y0), p3(x1, y1), p3(x2, y2), p3(x3, y3))?;
                one(radial)
            }
        };
        if rows.r.iter().take(rows.len).all(|t| t.representable()) {
            Ok(rows)
        } else {
            Err(ResidualError::Unrepresentable)
        }
    }

    /// The rows in `f64` at local values `x`.
    pub(crate) fn value(&self, x: [f64; MAX_LOCAL]) -> Result<Rows<f64>, ResidualError> {
        self.residual(x)
    }

    /// The rows and their exact gradients at local values `x`, through [`Grad`] of the
    /// constraint's own width (2, 4, 6 or 8 variables).
    pub(crate) fn linearize(&self, x: [f64; MAX_LOCAL]) -> Result<Linearized, ResidualError> {
        match self.vars().1 {
            4 => self.linearize_n::<4>(x),
            6 => self.linearize_n::<6>(x),
            _ => self.linearize_n::<8>(x),
        }
    }

    fn linearize_n<const K: usize>(
        &self,
        x: [f64; MAX_LOCAL],
    ) -> Result<Linearized, ResidualError> {
        let mut i = 0;
        let seeded = x.map(|v| {
            let mut d = [0.0; K];
            if let Some(e) = d.get_mut(i) {
                *e = 1.0;
            }
            i += 1;
            Grad::<K> { v, d }
        });
        let rows = self.residual(seeded)?;
        let mut out = Linearized {
            r: [0.0; MAX_ROWS],
            d: [[0.0; MAX_LOCAL]; MAX_ROWS],
            len: rows.len,
        };
        for ((r, d), g) in out.r.iter_mut().zip(&mut out.d).zip(rows.r) {
            *r = g.v;
            for (e, f) in d.iter_mut().zip(g.d) {
                *e = f;
            }
        }
        Ok(out)
    }

    /// The local values of the constraint's variables, read from `values`.
    pub(crate) fn gather<T: Copy>(&self, mut x: impl FnMut(Var) -> T, pad: T) -> [T; MAX_LOCAL] {
        let (vars, k) = self.vars();
        let mut out = [pad; MAX_LOCAL];
        for (o, &v) in out.iter_mut().zip(vars.iter().take(k)) {
            *o = x(v);
        }
        out
    }

    fn points(&self) -> impl Iterator<Item = PointVar> {
        let (a, b, c, d) = match *self {
            Self::Coincident { a, b }
            | Self::Distance { a, b, .. }
            | Self::Horizontal { a, b }
            | Self::Vertical { a, b } => (a, b, None, None),
            Self::PointOnLine { p, a, b } => (p, a, Some(b), None),
            Self::PointOnCircle { p, a, b, c } => (p, a, Some(b), Some(c)),
        };
        [Some(a), Some(b), c, d].into_iter().flatten()
    }
}

/// Why a constraint was not added.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SystemError {
    /// The constraint names a variable the system does not have.
    UnknownVar {
        /// The variable's index.
        index: usize,
    },
    /// A distance that is negative or not finite.
    BadDistance {
        /// The distance given.
        distance: f64,
    },
}

impl fmt::Display for SystemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownVar { index } => write!(f, "variable {index} is not in the system"),
            Self::BadDistance { distance } => {
                write!(f, "the distance {distance} is negative or not finite")
            }
        }
    }
}

impl core::error::Error for SystemError {}

/// A constraint system: its variables (free or fixed) and its constraints, in the order
/// added. The order is the solve's: columns, rows and components follow it.
#[derive(Debug, Clone, Default)]
pub struct System {
    fixed: Vec<bool>,
    constraints: Vec<Constraint>,
}

impl System {
    /// An empty system.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            fixed: Vec::new(),
            constraints: Vec::new(),
        }
    }

    fn push(&mut self, fixed: bool) -> Var {
        let v = Var(u32::try_from(self.fixed.len()).unwrap_or(u32::MAX));
        self.fixed.push(fixed);
        v
    }

    /// A free variable: the solve may move it.
    pub fn var(&mut self) -> Var {
        self.push(false)
    }

    /// A fixed variable: it keeps its start value.
    pub fn fixed_var(&mut self) -> Var {
        self.push(true)
    }

    /// A point of two free variables.
    pub fn point(&mut self) -> PointVar {
        PointVar {
            x: self.var(),
            y: self.var(),
        }
    }

    /// A point of two fixed variables.
    pub fn fixed_point(&mut self) -> PointVar {
        PointVar {
            x: self.fixed_var(),
            y: self.fixed_var(),
        }
    }

    /// Adds a constraint.
    ///
    /// # Errors
    /// [`SystemError::UnknownVar`] when it names a variable not in the system;
    /// [`SystemError::BadDistance`] for a negative or non-finite distance.
    pub fn add(&mut self, c: Constraint) -> Result<ConstraintId, SystemError> {
        for p in c.points() {
            for v in [p.x, p.y] {
                if v.index() >= self.fixed.len() {
                    return Err(SystemError::UnknownVar { index: v.index() });
                }
            }
        }
        if let Constraint::Distance { distance, .. } = c
            && !(distance.is_finite() && distance >= 0.0)
        {
            return Err(SystemError::BadDistance { distance });
        }
        let id = ConstraintId(u32::try_from(self.constraints.len()).unwrap_or(u32::MAX));
        self.constraints.push(c);
        Ok(id)
    }

    /// The number of variables.
    #[must_use]
    pub fn len_vars(&self) -> usize {
        self.fixed.len()
    }

    /// Whether `v` is fixed.
    #[must_use]
    pub fn is_fixed(&self, v: Var) -> bool {
        self.fixed.get(v.index()).copied().unwrap_or(true)
    }

    /// The constraints, in the order added.
    #[must_use]
    pub fn constraints(&self) -> &[Constraint] {
        &self.constraints
    }
}
