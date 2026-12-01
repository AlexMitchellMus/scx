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
//! The wedge is read at the edge's middle. Where the supports have an analytic class (two
//! planes, a plane square to a cylinder's or cone's axis, coaxial pairs: the definition's
//! `exact()`) it is the same all along, and so are the setbacks: the middle's offsets are the
//! chamfer, and its closed form stays. Elsewhere the wedge varies, and a chamfer of
//! distances (equal or two) holds its setbacks at every station instead
//! ([`DefSize::Setbacks`], the 80 `BL17c` write-up): each foot lies its distance back from
//! the edge along its support's tangent plane, square to the spine, read in the plane of the
//! two feet's normals. A distance and angle is converted at the middle: by the wedge where
//! both supports' sections square to the edge are lines, and beside a curved face by the
//! true chamfer's feet, its line ending on that face (row `BL30`, `crate::angle`).
//!
//! A chamfer is a chord: asked with another section it is refused
//! ([`SizeError::ChamferNeedsChord`]), never quietly rounded.
//!
//! **A law** ([`EdgeLaw`], the 80 `BL17b` write-up) is a radius or chord width varying along
//! one edge: a polynomial in Bernstein form whose first value is at the vertex `from` and
//! whose last is at the edge's other vertex. On the edge it becomes the definition's
//! [`scx_surface::blend::Law`] over the edge's parameter ([`EdgeLaw::on`]), and the station
//! reads it at every point, so every certificate holds the varying size. The trace reaches by
//! the top of the law's certified range over the edge, refuses a law whose range there is
//! not above zero ([`SizeError::LawNotPositive`]), and past an open end marches no further
//! than the law stays, certified, above half its least value on the edge.

use core::f64::consts::PI;
use core::fmt;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{LAW_VALUES, Law, LawError, LawRound, Measure, Section, Size as DefSize};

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
    /// A radius or chord width varying along the edge (module docs).
    Law(EdgeLaw),
}

/// A radius or chord width varying along one edge, from its vertex `from` to its other
/// (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeLaw {
    measure: Measure,
    round: LawRound,
    values: [f64; LAW_VALUES],
    count: usize,
    from: VertexId,
}

impl EdgeLaw {
    /// The law of `measure` asking for `round` ([`LawRound`]), with Bernstein values
    /// `values` (two to four), the first at vertex `from`.
    ///
    /// # Errors
    ///
    /// [`SizeError::Law`] for values a [`Law`] does not take.
    pub fn new(
        measure: Measure,
        round: LawRound,
        values: &[Length],
        from: VertexId,
    ) -> Result<Self, SizeError> {
        let mm: Vec<f64> = values.iter().map(|l| l.mm()).collect();
        let law =
            Law::new(measure, round, &mm, 0.0, 1.0).map_err(|cause| SizeError::Law { cause })?;
        let mut v = [0.0; LAW_VALUES];
        for (slot, x) in v.iter_mut().zip(law.values()) {
            *slot = *x;
        }
        Ok(Self {
            measure,
            round,
            values: v,
            count: law.values().len(),
            from,
        })
    }

    /// What it measures.
    #[must_use]
    pub const fn measure(&self) -> Measure {
        self.measure
    }

    /// Which round it asks for.
    #[must_use]
    pub const fn round(&self) -> LawRound {
        self.round
    }

    /// The Bernstein values, millimetres.
    #[must_use]
    pub fn values(&self) -> &[f64] {
        self.values.get(..self.count).unwrap_or(&[])
    }

    /// The vertex the first value is at.
    #[must_use]
    pub const fn from(&self) -> VertexId {
        self.from
    }

    /// The largest value: the law's top over the edge.
    #[must_use]
    pub fn largest(&self) -> f64 {
        self.values().iter().copied().fold(0.0, f64::max)
    }

    /// The definition's law on `edge`, whose parameter runs over `interval` from its vertex
    /// `ends[0]` to `ends[1]`.
    ///
    /// # Errors
    ///
    /// [`SizeError::LawNotOnEdge`] when `from` is neither end, or the edge is closed on
    /// itself (both ends one vertex, so the law has no start); [`SizeError::Law`] for an
    /// interval of no length.
    pub fn on(
        &self,
        edge: EdgeId,
        interval: [f64; 2],
        ends: [VertexId; 2],
    ) -> Result<Law, SizeError> {
        let [ta, tb] = interval;
        let span = tb - ta;
        let (origin, scale) = match ends {
            [a, b] if a == b => {
                return Err(SizeError::LawNotOnEdge {
                    edge,
                    from: self.from,
                });
            }
            [a, _] if a == self.from => (ta, 1.0 / span),
            [_, b] if b == self.from => (tb, -1.0 / span),
            _ => {
                return Err(SizeError::LawNotOnEdge {
                    edge,
                    from: self.from,
                });
            }
        };
        Law::new(self.measure, self.round, self.values(), origin, scale)
            .map_err(|cause| SizeError::Law { cause })
    }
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
    pub fn scale(self) -> Length {
        match self {
            Self::Law(law) => Length::from_mm(law.largest()),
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

    /// A chamfer's setbacks in the trace's support order, `faces`, to be held at every
    /// station ([`DefSize::Setbacks`]; module docs), else `None`: a radius, a chord width,
    /// a law, or a distance and angle (whose second setback follows the wedge).
    ///
    /// # Errors
    ///
    /// [`SizeError::NotPositive`] for a setback not finite and above zero,
    /// [`SizeError::NotAlong`] for `along` not one of `faces`.
    pub fn held(self, edge: EdgeId, faces: [FaceId; 2]) -> Result<Option<[Length; 2]>, SizeError> {
        let positive = |l: Length| {
            if l.mm().is_finite() && l.mm() > 0.0 {
                Ok(l)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        match self {
            Self::Chamfer(Chamfer::Equal(d)) => {
                let d = positive(d)?;
                Ok(Some([d, d]))
            }
            Self::Chamfer(Chamfer::Distances {
                first,
                second,
                along,
            }) => {
                let d = [positive(first)?, positive(second)?];
                match faces {
                    [f, _] if f == along => Ok(Some(d)),
                    [_, f] if f == along => Ok(Some([d[1], d[0]])),
                    _ => Err(SizeError::NotAlong { edge, face: along }),
                }
            }
            _ => Ok(None),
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
            Self::Law(_) => return Err(SizeError::LawNotMapped { edge }),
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

/// A law's size at spine parameter `t` across a wedge of angle `wedge` (radians): the
/// definition's [`DefSize::Law`] and the offsets and setbacks of the law's value at `t`
/// (module docs).
///
/// # Errors
///
/// [`SizeError::NoWedge`] for a wedge not inside `(0, π]`, [`SizeError::LawNotPositive`] for
/// a value at `t` not above zero.
pub fn law_at_wedge(law: Law, edge: EdgeId, t: f64, wedge: f64) -> Result<AtWedge, SizeError> {
    if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
        return Err(SizeError::NoWedge { edge, wedge });
    }
    let v = law.at(t);
    if !(v.is_finite() && v > 0.0) {
        return Err(SizeError::LawNotPositive { edge, low: v });
    }
    let half_tan = fmath::tan(0.5 * wedge);
    let r = match law.measure() {
        Measure::Radius => v,
        Measure::ChordWidth => v / (2.0 * fmath::sin(0.5 * wedge)) * half_tan,
    };
    Ok(AtWedge {
        size: DefSize::Law(law),
        offsets: [r; 2],
        setbacks: [r / half_tan; 2],
    })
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
    /// A law's values do not make a [`Law`].
    Law {
        /// Why.
        cause: LawError,
    },
    /// A law's vertex `from` is not an end of the edge, or the edge is closed on itself.
    LawNotOnEdge {
        /// The edge.
        edge: EdgeId,
        /// The vertex named.
        from: VertexId,
    },
    /// A law was read at a wedge without its edge's map ([`Size::at_wedge`]; the trace maps
    /// it with [`EdgeLaw::on`] and reads it with [`law_at_wedge`]).
    LawNotMapped {
        /// The edge.
        edge: EdgeId,
    },
    /// A law's certified range over its edge is not above zero: `low` is its bottom.
    LawNotPositive {
        /// The edge.
        edge: EdgeId,
        /// The range's bottom, millimetres.
        low: f64,
    },
    /// A distance-and-angle chamfer is measured along a face whose section square to the
    /// edge is curved: no reading of the distance on it is settled (row `BL30`; Open).
    AlongCurved {
        /// The edge.
        edge: EdgeId,
        /// The face measured along.
        face: FaceId,
    },
    /// A distance-and-angle chamfer's line never meets the other face's curved section
    /// inside the wedge.
    AngleMissesFace {
        /// The edge.
        edge: EdgeId,
        /// The angle asked, radians.
        angle: f64,
    },
    /// A distance-and-angle chamfer beside a curved face whose supports have no class that
    /// keeps the section the same along the edge: the true chamfer is not one pair of
    /// offsets, and the per-station definition is not built (row `BL30`; Open).
    AngleNotHeld {
        /// The edge.
        edge: EdgeId,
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
            Self::Law { .. } => "size_law",
            Self::LawNotOnEdge { .. } => "size_law_not_on_edge",
            Self::LawNotMapped { .. } => "size_law_not_mapped",
            Self::LawNotPositive { .. } => "size_law_not_positive",
            Self::AlongCurved { .. } => "size_along_curved",
            Self::AngleMissesFace { .. } => "size_angle_misses_face",
            Self::AngleNotHeld { .. } => "size_angle_not_held",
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
            Self::Law { cause } => write!(f, "the size law does not build: {cause}"),
            Self::LawNotOnEdge { edge, from } => write!(
                f,
                "the size law's vertex {from:?} is not an end of edge {edge:?} (or the edge \
                 is closed)"
            ),
            Self::LawNotMapped { edge } => {
                write!(
                    f,
                    "the size law at edge {edge:?} was read without its edge's map"
                )
            }
            Self::LawNotPositive { edge, low } => write!(
                f,
                "the size law at edge {edge:?} falls to {low} mm, not above zero, on the edge"
            ),
            Self::AlongCurved { edge, face } => write!(
                f,
                "a distance-and-angle chamfer at edge {edge:?} is measured along face \
                 {face:?}, whose section is curved"
            ),
            Self::AngleMissesFace { edge, angle } => write!(
                f,
                "the chamfer's line at angle {angle} at edge {edge:?} never meets the other face"
            ),
            Self::AngleNotHeld { edge } => write!(
                f,
                "the distance-and-angle chamfer at edge {edge:?} beside a curved face varies \
                 along the edge (no analytic class holds it)"
            ),
        }
    }
}

impl std::error::Error for SizeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Law { cause } => Some(cause),
            _ => None,
        }
    }
}
