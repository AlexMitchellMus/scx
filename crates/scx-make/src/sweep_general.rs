// Written for solidcorex. Apache-2.0.
//! `CO26` (research 74): general motions for [`sweep_solid`](crate::sweep_solid): a motion
//! made of two steady motions run together ([`Motion::Composed`](crate::Motion::Composed)),
//! and a path made of pieces run one after another ([`sweep_solid_pieces`]).
//!
//! **Pieces.** A body moved by the pieces `m_1, ..., m_n` in turn, each starting where the
//! last one left the body, fills the union of what each piece sweeps from its own start. That
//! is the definition of the swept set read piece by piece, so the union is exact; each piece
//! is built by its own route (and carries its own proof), and the union is BO12's balanced
//! fold [`boolean_all`], the same fold the slide's covering uses.
//!
//! **Composed motions.** `then(t) . first(t)`, `t` in `[0, 1]`, each factor a slide, a turn or
//! a screw at a steady rate. Where the two factors commute the product is one steady motion
//! again, and is swept as that motion:
//! - two slides are the slide by their sum;
//! - two turns or screws about one line are the screw (or turn) by the sum of their angles
//!   and advances;
//! - a turn or screw with a slide along its axis is the screw with the slide added to its
//!   advance.
//!
//! "One line" and "along the axis" are judged within the resolution, and every position of
//! the product is then within the resolution of the reduced motion's position at the same `t`
//! (the slide's part square to the axis is at most the zone; the axes' offset is at most half
//! the zone, and a turn about a line moved by `d` moves each point by at most `2 d`).
//!
//! Any other product is a motion no steady one equals, and is refused by what its swept solid
//! would need:
//! - a ball (a body bounded by one sphere) under any motion fills the tube about the path of
//!   its centre with a half ball at each end: its wall is a pipe surface about a curve that is
//!   neither a line nor a circle ([`SweepSolidUnsupported::Pipe`]);
//! - turns about parallel axes and slides square to them keep every point in its plane: the
//!   body's section sweeps a region bounded by the trochoids of its corners and the envelopes
//!   of its sides ([`SweepSolidUnsupported::Planar`]);
//! - anything else (turns about skew axes, a screw with a slide across it) tumbles the body
//!   in space ([`SweepSolidUnsupported::Spatial`]).

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sweep_solid::{
    Motion, PARALLEL, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept,
    joined, sweep_solid,
};

/// One steady factor of a [`Motion::Composed`]: a slide, a turn or a screw at a steady rate
/// over `t` in `[0, 1]`, as [`Motion`]'s own.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Steady {
    /// A straight move by the vector, in millimetres.
    Slide(Vec3),
    /// A turn by `angle` radians, right-handed about the line through `origin` along `axis`.
    Turn {
        /// A point of the axis.
        origin: Point3,
        /// The axis direction (any length).
        axis: Vec3,
        /// The angle, in radians.
        angle: f64,
    },
    /// A screw: the turn with an advance of `pitch` millimetres along the axis per whole turn.
    Screw {
        /// A point of the axis.
        origin: Point3,
        /// The axis direction (any length).
        axis: Vec3,
        /// The angle, in radians.
        angle: f64,
        /// The advance per whole turn, in millimetres.
        pitch: f64,
    },
}

impl Steady {
    /// The factor as a motion of its own.
    #[must_use]
    pub const fn motion(self) -> Motion {
        match self {
            Self::Slide(v) => Motion::Translate(v),
            Self::Turn {
                origin,
                axis,
                angle,
            } => Motion::Turn {
                origin,
                axis,
                angle,
            },
            Self::Screw {
                origin,
                axis,
                angle,
                pitch,
            } => Motion::Screw {
                origin,
                axis,
                angle,
                pitch,
            },
        }
    }
}

/// A factor normalized: a slide, or a turn (`advance` zero) or screw about a unit axis.
#[derive(Debug, Clone, Copy)]
enum Twist {
    /// The identity: no slide, no turn.
    Still,
    Slide(Vec3),
    Helix {
        origin: Point3,
        axis: Vec3,
        /// Radians, right-handed about `axis`, never zero.
        angle: f64,
        /// The whole advance along `axis`, in millimetres.
        advance: f64,
    },
}

impl Twist {
    fn of(s: Steady) -> Result<Self, SweepSolidError> {
        let refused = || SweepSolidError::Refused(SweepSolidRefusal::Composed);
        match s {
            Steady::Slide(v) if v.is_finite() => Ok(if v.length() == 0.0 {
                Self::Still
            } else {
                Self::Slide(v)
            }),
            Steady::Turn {
                origin,
                axis,
                angle,
            } => helix(origin, axis, angle, 0.0).ok_or_else(refused),
            Steady::Screw {
                origin,
                axis,
                angle,
                pitch,
            } if angle != 0.0 => helix(origin, axis, angle, pitch).ok_or_else(refused),
            Steady::Slide(_) | Steady::Screw { .. } => Err(refused()),
        }
    }
}

/// A turn or screw checked: `None` for a value not finite or a zero axis; a zero angle is
/// [`Twist::Still`].
fn helix(origin: Point3, axis: Vec3, angle: f64, pitch: f64) -> Option<Twist> {
    if !(origin.is_finite() && axis.is_finite() && angle.is_finite() && pitch.is_finite()) {
        return None;
    }
    let axis = axis.normalized()?.as_vec();
    if angle == 0.0 {
        return Some(Twist::Still);
    }
    Some(Twist::Helix {
        origin,
        axis,
        angle,
        advance: pitch * angle / core::f64::consts::TAU,
    })
}

/// The screw (or turn, or slide) about `origin`, `axis` with this angle and advance.
fn screw_motion(origin: Point3, axis: Vec3, angle: f64, advance: f64) -> Motion {
    if angle == 0.0 {
        return Motion::Translate(axis * advance);
    }
    if advance == 0.0 {
        return Motion::Turn {
            origin,
            axis,
            angle,
        };
    }
    Motion::Screw {
        origin,
        axis,
        angle,
        pitch: advance * core::f64::consts::TAU / angle,
    }
}

/// The part of `v` square to the unit `axis`.
fn across(v: Vec3, axis: Vec3) -> Vec3 {
    v - axis * v.dot(axis)
}

/// The one steady motion the product `then . first` equals within the resolution, if the
/// factors commute (the module docs).
fn reduced(first: Twist, then: Twist, zone: f64) -> Option<Motion> {
    match (first, then) {
        (Twist::Still, Twist::Still) => Some(Motion::Translate(Vec3::new(0.0, 0.0, 0.0))),
        (Twist::Still, t) | (t, Twist::Still) => Some(match t {
            Twist::Slide(v) => Motion::Translate(v),
            Twist::Helix {
                origin,
                axis,
                angle,
                advance,
            } => screw_motion(origin, axis, angle, advance),
            Twist::Still => Motion::Translate(Vec3::new(0.0, 0.0, 0.0)),
        }),
        (Twist::Slide(a), Twist::Slide(b)) => Some(Motion::Translate(a + b)),
        (
            Twist::Helix {
                origin,
                axis,
                angle,
                advance,
            },
            Twist::Slide(v),
        )
        | (
            Twist::Slide(v),
            Twist::Helix {
                origin,
                axis,
                angle,
                advance,
            },
        ) => (across(v, axis).length() <= zone)
            .then(|| screw_motion(origin, axis, angle, advance + v.dot(axis))),
        (
            Twist::Helix {
                origin: o1,
                axis: a1,
                angle: t1,
                advance: d1,
            },
            Twist::Helix {
                origin: o2,
                axis: a2,
                angle: t2,
                advance: d2,
            },
        ) => {
            let on_line =
                a1.cross(a2).length() <= PARALLEL && across(o2 - o1, a1).length() <= zone / 2.0;
            on_line.then(|| {
                let sense = a1.dot(a2).signum();
                screw_motion(o1, a1, t1 + sense * t2, d1 + sense * d2)
            })
        }
    }
}

/// [`sweep_solid`] for [`Motion::Composed`].
pub(crate) fn sweep_composed(
    body: &Brep,
    first: Steady,
    then: Steady,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let (f, t) = (Twist::of(first)?, Twist::of(then)?);
    if let Some(m) = reduced(f, t, zone) {
        return sweep_solid(body, &m, cx);
    }
    let mut faces = body.faces();
    if let (Some(face), None) = (faces.next(), faces.next())
        && matches!(face.surface(), Surface::Sphere(_))
    {
        return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Pipe {
            face: face.id(),
        }));
    }
    Err(SweepSolidError::Unsupported(if planar(f, t, zone) {
        SweepSolidUnsupported::Planar
    } else {
        SweepSolidUnsupported::Spatial
    }))
}

/// Whether the product keeps every point in a plane square to one direction: its turns about
/// parallel axes with no advance, its slides square to them.
fn planar(first: Twist, then: Twist, zone: f64) -> bool {
    let normal = [first, then].iter().find_map(|t| match *t {
        Twist::Helix { axis, .. } => Some(axis),
        Twist::Slide(_) | Twist::Still => None,
    });
    let Some(n) = normal else {
        return true;
    };
    [first, then].iter().all(|t| match *t {
        Twist::Still => true,
        Twist::Slide(v) => v.dot(n).abs() <= zone,
        Twist::Helix { axis, advance, .. } => {
            axis.cross(n).length() <= PARALLEL && advance.abs() <= zone
        }
    })
}

/// The map that carries the body from where `m` starts it to where `m` leaves it.
fn end_of(m: &Motion) -> Option<Affine> {
    Some(match *m {
        Motion::Translate(v) => Affine::translation(v),
        Motion::Turn {
            origin,
            axis,
            angle,
        } => Affine::rotation(origin, axis, angle).ok()?,
        Motion::Screw {
            origin,
            axis,
            angle,
            pitch,
        } => {
            let unit = axis.normalized()?.as_vec();
            let rise = unit * (pitch * angle / core::f64::consts::TAU);
            Affine::translation(rise) * Affine::rotation(origin, axis, angle).ok()?
        }
        Motion::Composed { first, then } => end_of(&then.motion())? * end_of(&first.motion())?,
    })
}

/// The solid `body` fills as it runs the pieces of a path one after another, each piece
/// starting where the last left the body: the union of what each piece sweeps from its own
/// start (the module docs), each by [`sweep_solid`].
///
/// # Errors
///
/// [`SweepSolidRefusal::NoPieces`] for an empty path; else the first error of a piece's
/// sweep, as [`sweep_solid`] gives it, and the union's.
pub fn sweep_solid_pieces(
    body: &Brep,
    pieces: &[Motion],
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let mut at = body.clone();
    let mut swept: Vec<Brep> = Vec::with_capacity(pieces.len());
    let mut count = 0;
    for (k, piece) in pieces.iter().enumerate() {
        let s = sweep_solid(&at, piece, cx)?;
        count += s.pieces + 1;
        swept.push(s.body);
        if k + 1 < pieces.len() {
            let end = end_of(piece).ok_or(SweepSolidError::Defect {
                why: "a swept piece has no end map",
            })?;
            let mut draft = at.edit();
            draft
                .transform(&end, &doc)
                .map_err(SweepSolidError::Transform)?;
            at = draft
                .finish(&doc)
                .map_err(|e| SweepSolidError::Finish(e.cause))?
                .0;
        }
    }
    let Some((head, rest)) = swept.split_first() else {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::NoPieces));
    };
    if rest.is_empty() {
        return Ok(Swept {
            body: head.clone(),
            route: Route::Pieces,
            pieces: count,
        });
    }
    let rest: Vec<&Brep> = rest.iter().collect();
    let done = boolean_all(head, &rest, BooleanOp::Union, cx)?;
    Ok(Swept {
        body: joined(done.body, cx)?,
        route: Route::Pieces,
        pieces: count,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn turn(o: [f64; 3], a: [f64; 3], angle: f64) -> Twist {
        helix(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(a[0], a[1], a[2]),
            angle,
            0.0,
        )
        .unwrap()
    }

    #[test]
    fn a_turn_and_a_slide_along_its_axis_are_one_screw() {
        let t = turn([1.0, 2.0, 0.0], [0.0, 0.0, 2.0], 3.0);
        let s = Twist::Slide(Vec3::new(0.0, 0.0, 6.0));
        for (a, b) in [(t, s), (s, t)] {
            let Some(Motion::Screw { angle, pitch, .. }) = reduced(a, b, 1e-6) else {
                panic!("not a screw")
            };
            assert_eq!(angle, 3.0);
            assert!((pitch - 6.0 * core::f64::consts::TAU / 3.0).abs() < 1e-12);
        }
    }

    #[test]
    fn two_turns_about_one_line_are_one_turn_and_opposite_ones_cancel_to_nothing() {
        let a = turn([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], 1.0);
        let b = turn([0.0, 0.0, -3.0], [0.0, 0.0, -1.0], 0.25);
        let Some(Motion::Turn { angle, .. }) = reduced(a, b, 1e-6) else {
            panic!("not a turn")
        };
        assert!((angle - 0.75).abs() < 1e-15);
        let c = turn([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], -1.0);
        assert_eq!(
            reduced(a, c, 1e-6),
            Some(Motion::Translate(Vec3::new(0.0, 0.0, 0.0)))
        );
    }

    #[test]
    fn turns_about_parallel_lines_are_planar_and_about_skew_ones_are_not() {
        let a = turn([0.0; 3], [0.0, 0.0, 1.0], 1.0);
        let b = turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], -3.0);
        assert_eq!(reduced(a, b, 1e-6), None);
        assert!(planar(a, b, 1e-6));
        let slide = Twist::Slide(Vec3::new(25.0, 0.0, 0.0));
        assert_eq!(reduced(a, slide, 1e-6), None);
        assert!(planar(a, slide, 1e-6));
        let skew = turn([0.0, 1.0, 0.0], [1.0, 0.2, 0.3], 1.0);
        assert!(!planar(a, skew, 1e-6));
    }

    #[test]
    fn a_composed_end_is_the_outer_factor_after_the_inner() {
        let m = Motion::Composed {
            first: Steady::Turn {
                origin: Point3::new(0.0, 0.0, 0.0),
                axis: Vec3::new(0.0, 0.0, 1.0),
                angle: core::f64::consts::PI,
            },
            then: Steady::Slide(Vec3::new(25.0, 0.0, 0.0)),
        };
        let p = end_of(&m).unwrap().apply(Point3::new(5.0, 0.0, 0.0));
        assert!(p.distance(Point3::new(20.0, 0.0, 0.0)) < 1e-12);
    }
}
