// Written for solidcorex. Apache-2.0.
//! Sizes (row `BL17`; research 80 §2.7): what an ask names, and the blend definition's
//! [`scx_surface::blend::Size`] it becomes at an edge.
//!
//! An ask's [`Size`] is what the caller means: a ball's radius, a chord's width, or a
//! chamfer's distances back from the edge. The definition keeps what the station solves
//! for: how far the point whose feet are the rails stands off each support. A ball stands
//! off both by its radius ([`scx_surface::blend::Size::Constant`]), and a chamfer of
//! unequal setbacks by two offsets ([`scx_surface::blend::Size::Offsets`], a chord only).
//!
//! **A chamfer's offsets.** In the plane square to the edge the supports meet at the wedge
//! angle `a`, the angle of the wedge the ball sits in. A point `r1` off support 1 and `r2`
//! off support 2 has its feet at the setbacks
//!
//! ```text
//! d1 = (r2 + r1 cos a) / sin a,   d2 = (r1 + r2 cos a) / sin a
//! ```
//!
//! along supports 1 and 2 (the two right triangles of the edge, the point and its feet), so
//! `r1 = (d2 - d1 cos a) / sin a` and `r2 = (d1 - d2 cos a) / sin a`. An offset that is not
//! positive is a chamfer that folds: the chord would leave the wedge ([`SizeError::Folds`]).
//! A distance `d` along support 1 and the chamfer's angle `θ` to it set
//! `d2 = d sin θ / sin(a + θ)` (the triangle of the edge and the two feet, by the law of
//! sines), with `a + θ < π` ([`SizeError::AngleTooLarge`]). Equal setbacks `d` are a ball's
//! chord: the radius `d tan(a/2)` twice.
//!
//! The wedge is read at the edge's middle. Between planes it is the same all along, and so
//! are the setbacks. Elsewhere the offsets, not the setbacks, hold along the edge (the
//! station keeps them), so the setbacks drift as the wedge does; holding setbacks at every
//! station is another definition, not built (the 80 BL17 write-up, Open).
//!
//! A chamfer is a chord: asked with another section it is refused
//! ([`SizeError::ChamferNeedsChord`]), never quietly rounded.

use core::f64::consts::PI;
use core::fmt;

use scx_brep::{EdgeId, FaceId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{Section, Size as DefSize};

/// The size an ask names (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Size {
    /// A ball of this radius: the round's size, or with [`Section::Chord`] the chord across
    /// the ball's feet.
    Radius(Length),
    /// The distance between the two feet, the same at every station; the radius follows
    /// from the wedge.
    ChordWidth(Length),
    /// A chamfer's distances back from the edge (a [`Section::Chord`] only).
    Chamfer(Chamfer),
}

/// A chamfer's distances back from the edge along its two faces (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Chamfer {
    /// The same setback along both faces.
    Equal(Length),
    /// `first` back along `along`, `second` back along the edge's other face.
    Distances {
        /// The setback along `along`.
        first: Length,
        /// The setback along the other face.
        second: Length,
        /// The face the first setback is along; one of each asked edge's two faces.
        along: FaceId,
    },
    /// `distance` back along `along`, the chamfer at `angle` (radians) to that face.
    DistanceAngle {
        /// The setback along `along`.
        distance: Length,
        /// The chamfer's angle to `along`, `0 < angle < π - a` for the wedge angle `a`.
        angle: f64,
        /// The face the setback and angle are measured on.
        along: FaceId,
    },
}

impl Size {
    /// The largest length the size names: the scale the edge reads (smooth or sharp, the
    /// knife-edge rule) are judged at.
    #[must_use]
    pub const fn scale(self) -> Length {
        match self {
            Self::Radius(l) | Self::ChordWidth(l) | Self::Chamfer(Chamfer::Equal(l)) => l,
            Self::Chamfer(Chamfer::Distances { first, second, .. }) => {
                if first.mm() >= second.mm() {
                    first
                } else {
                    second
                }
            }
            Self::Chamfer(Chamfer::DistanceAngle { distance, .. }) => distance,
        }
    }

    /// The ball's radius where the size is one, else `None`.
    #[must_use]
    pub const fn radius(self) -> Option<Length> {
        match self {
            Self::Radius(r) => Some(r),
            _ => None,
        }
    }

    /// The definition's size at `edge`, whose faces are `faces` in the trace's support
    /// order, across a wedge of angle `wedge` (radians), for `section` (module docs).
    ///
    /// # Errors
    ///
    /// The [`SizeError`] causes.
    pub fn at_wedge(
        self,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
        section: Section,
    ) -> Result<AtWedge, SizeError> {
        let positive = |l: Length| -> Result<f64, SizeError> {
            let x = l.mm();
            if x.is_finite() && x > 0.0 {
                Ok(x)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
            return Err(SizeError::NoWedge { edge, wedge });
        }
        let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
        let half_tan = fmath::tan(0.5 * wedge);
        let ball = |r: f64, size: DefSize| AtWedge {
            size,
            offsets: [r; 2],
            setbacks: [r / half_tan; 2],
        };
        let chamfer = match self {
            Self::Radius(r) => {
                let r = positive(r)?;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Self::ChordWidth(w) => {
                // feet `w` apart at equal setbacks: `w = 2 d sin(a/2)`, `r = d tan(a/2)`
                let d = positive(w)? / (2.0 * fmath::sin(0.5 * wedge));
                return Ok(ball(d * half_tan, DefSize::ChordWidth(w)));
            }
            Self::Chamfer(chamfer) => chamfer,
        };
        if section != Section::Chord {
            return Err(SizeError::ChamferNeedsChord { section });
        }
        // the setbacks along the asked face and the other, then in the support order
        let (d, along) = match chamfer {
            Chamfer::Equal(d) => {
                let r = positive(d)? * half_tan;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Chamfer::Distances {
                first,
                second,
                along,
            } => ([positive(first)?, positive(second)?], along),
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            } => {
                let d = positive(distance)?;
                if !(angle.is_finite() && angle > 0.0) {
                    return Err(SizeError::AngleOutOfRange { angle });
                }
                if angle + wedge >= PI {
                    return Err(SizeError::AngleTooLarge {
                        edge,
                        angle,
                        room: PI - wedge,
                    });
                }
                (
                    [d, d * fmath::sin(angle) / fmath::sin(wedge + angle)],
                    along,
                )
            }
        };
        let [d1, d2] = match faces {
            [f, _] if f == along => d,
            [_, f] if f == along => [d[1], d[0]],
            _ => return Err(SizeError::NotAlong { edge, face: along }),
        };
        let offsets = [(d2 - d1 * c) / s, (d1 - d2 * c) / s];
        if !offsets.iter().all(|r| r.is_finite() && *r > 0.0) {
            return Err(SizeError::Folds { edge, offsets });
        }
        let [r1, r2] = offsets;
        Ok(AtWedge {
            size: DefSize::Offsets([Length::from_mm(r1), Length::from_mm(r2)]),
            offsets,
            setbacks: [d1, d2],
        })
    }
}

/// An ask's size at one edge (module docs): the definition's size, how far its centre
/// stands off each support, and how far back from the edge its feet lie along each, in
/// the trace's support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtWedge {
    /// The definition's size.
    pub size: DefSize,
    /// The offsets, in millimetres.
    pub offsets: [f64; 2],
    /// The setbacks, in millimetres.
    pub setbacks: [f64; 2],
}

/// Why an ask's size gives no definition at an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SizeError {
    /// A length is not finite and above zero.
    NotPositive {
        /// The length.
        size: Length,
    },
    /// A chamfer's angle is not finite and above zero.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The wedge at the edge is not inside `(0, π]`.
    NoWedge {
        /// The edge.
        edge: EdgeId,
        /// The wedge angle read, radians.
        wedge: f64,
    },
    /// The chamfer's angle and the wedge's sum to `π` or more: the chamfer never meets the
    /// other face.
    AngleTooLarge {
        /// The edge.
        edge: EdgeId,
        /// The angle asked.
        angle: f64,
        /// `π` less the wedge: the angle must be below it.
        room: f64,
    },
    /// The chamfer's distances fold at the wedge: an offset is not above zero (a setback at
    /// most the other's times `cos a`), so the chord would leave the wedge.
    Folds {
        /// The edge.
        edge: EdgeId,
        /// The offsets, millimetres.
        offsets: [f64; 2],
    },
    /// The face a chamfer's first distance is along is not one of the edge's.
    NotAlong {
        /// The edge.
        edge: EdgeId,
        /// The face named.
        face: FaceId,
    },
    /// A chamfer was asked with a section other than [`Section::Chord`].
    ChamferNeedsChord {
        /// The section asked.
        section: Section,
    },
}

impl SizeError {
    /// The cause's kind (research 62 §10): every one is a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotPositive { .. } => "size_not_positive",
            Self::AngleOutOfRange { .. } => "size_angle_out_of_range",
            Self::NoWedge { .. } => "size_no_wedge",
            Self::AngleTooLarge { .. } => "size_angle_too_large",
            Self::Folds { .. } => "size_folds",
            Self::NotAlong { .. } => "size_not_along",
            Self::ChamferNeedsChord { .. } => "size_chamfer_needs_chord",
        }
    }
}

impl fmt::Display for SizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositive { size } => {
                write!(f, "the size {} mm is not finite and above zero", size.mm())
            }
            Self::AngleOutOfRange { angle } => {
                write!(
                    f,
                    "the chamfer's angle {angle} is not finite and above zero"
                )
            }
            Self::NoWedge { edge, wedge } => {
                write!(
                    f,
                    "the wedge {wedge} at edge {edge:?} is not inside (0, pi]"
                )
            }
            Self::AngleTooLarge { edge, angle, room } => write!(
                f,
                "the chamfer's angle {angle} at edge {edge:?} is not below {room}, pi less \
                 the wedge"
            ),
            Self::Folds { edge, offsets } => write!(
                f,
                "the chamfer's distances fold at edge {edge:?} (offsets {offsets:?})"
            ),
            Self::NotAlong { edge, face } => {
                write!(f, "face {face:?} is not one of edge {edge:?}'s faces")
            }
            Self::ChamferNeedsChord { section } => {
                write!(f, "a chamfer takes a chord section, not {section:?}")
            }
        }
    }
}

impl std::error::Error for SizeError {}
