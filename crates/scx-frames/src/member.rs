// Written for solidcorex. Apache-2.0.
//! A member: a section swept along a tangent chain of lines and arcs, its section's axes, its
//! ends and the planes they lie in (research 86 §4, task FR1).
//!
//! **Axes** ([`Axes::square_to`]): the section's `y` as near world up (`+Z`) as the path's
//! tangent allows, `x = y × tangent`, then both turned by the member's [`Turn`] about the
//! tangent. A tangent within [`VERTICAL_SINE`] of vertical has no "nearest up"; its `x` is the
//! part of world `+X` square to it. Both are unit and square to the tangent to rounding, and
//! `x × y` is the tangent.
//!
//! **End frames** ([`Member::end_frames`]): the section's frame at each end. The start's is
//! the axes at the path's start; the end's is the start's carried by the path's
//! rotation-minimising frame (scx-make's [`frames`], the rotation the sweep itself places the
//! end cap with), at the path's end. Both `z` axes point along travel.
//!
//! **End planes** ([`Member::end_planes`]): the plane each [`End`] lies in, as a [`Cut`] whose
//! normal points along travel: square at the path's end, the caller's plane, or a mitre's
//! bisecting plane through the path's end.
//!
//! **The body** ([`member`]): the section swept along the path by scx-make's plain sweep,
//! returned as an operation's [`Done`] (86 R19). The caller runs the result contract (80
//! R17). Bend clearance is the sweep's refusal of a section reaching an arc's axis.

use scx_brep::Changes;
use scx_brep::op::{Cx, Done, Report};
use scx_make::{Path, PathFrame, Shape, Station, Stop, SweepFaces, frames, sweep};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Region;

use crate::error::{Defect, FramesError, Unsupported, Which};
use crate::path::chain;

/// The sine of the angle from vertical below which a member's tangent counts as vertical for
/// its axes: SolidCraft's frame-member convention, kept as the switch between two rules for
/// `x` (there is no continuous choice of "nearest up" through vertical), not as a tolerance on
/// any geometry.
pub const VERTICAL_SINE: f64 = 1e-6;

/// The section's turn about the path (radians, finite).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Turn(f64);

impl Turn {
    /// No turn.
    pub const NONE: Self = Self(0.0);

    /// A turn of `radians`.
    ///
    /// # Errors
    ///
    /// [`FramesError::Turn`] when it is not finite.
    pub fn radians(radians: f64) -> Result<Self, FramesError> {
        if radians.is_finite() {
            Ok(Self(radians))
        } else {
            Err(FramesError::Turn(radians))
        }
    }

    /// The turn (radians).
    #[must_use]
    pub const fn get(self) -> f64 {
        self.0
    }
}

/// A section's axes square to a tangent: `x × y` is the tangent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Axes {
    /// The section's x axis.
    pub x: UnitVec3,
    /// Its y axis.
    pub y: UnitVec3,
}

impl Axes {
    /// The axes of a section square to `tangent`, turned by `turn` (module docs).
    #[must_use]
    pub fn square_to(tangent: UnitVec3, turn: Turn) -> Self {
        let d = tangent.as_vec();
        // `Z × d` is exact in its two nonzero coordinates; `d × (Z × d) = Z - d (d · Z)` is
        // the part of up square to `d`, without the cancellation of `1 - dz^2`.
        let across = Vec3::Z.cross(d);
        let (x, y) = match (d.cross(across)).normalized() {
            Some(y) if across.length() > VERTICAL_SINE => (y.as_vec().cross(d), y.as_vec()),
            _ => {
                let x = Vec3::X - d * d.x;
                (x, d.cross(x))
            }
        };
        let (s, c) = (fmath::sin(turn.0), fmath::cos(turn.0));
        let unit = |v: Vec3, fallback: UnitVec3| v.normalized().unwrap_or(fallback);
        // A unit tangent always leaves a nonzero x and y above; the fallbacks are never taken.
        let x0 = unit(x, UnitVec3::X);
        let y0 = unit(y, UnitVec3::Y);
        Self {
            x: unit(x0.as_vec() * c + y0.as_vec() * s, x0),
            y: unit(y0.as_vec() * c - x0.as_vec() * s, y0),
        }
    }
}

/// A plane an end lies in: a point of it and its unit normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cut {
    /// A point of the plane.
    pub at: Point3,
    /// Its unit normal.
    pub normal: UnitVec3,
}

/// How a member ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum End {
    /// Square to the path, at the path's end.
    Square,
    /// In the caller's plane (trimmed or extended to it; the cut is FR2's).
    Plane(Cut),
    /// Mitred with a member that runs away from the joint along `other`: in the plane
    /// bisecting the two at the path's end.
    Mitre {
        /// The direction the mating member runs away from the joint.
        other: UnitVec3,
    },
}

/// A pair of values, one per end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ends<T> {
    /// At the path's start.
    pub start: T,
    /// At the path's end.
    pub end: T,
}

impl<T> Ends<T> {
    /// The value at `which`.
    #[must_use]
    pub const fn get(&self, which: Which) -> &T {
        match which {
            Which::Start => &self.start,
            Which::End => &self.end,
        }
    }
}

/// A member laid out: a section swept along a tangent chain, with its ends. Built only by
/// [`Member::new`], which checks the path and ends once.
#[derive(Debug, Clone, PartialEq)]
pub struct Member {
    path: Path,
    section: Region,
    turn: Turn,
    ends: Ends<End>,
    stations: Ends<Station>,
}

impl Member {
    /// The member sweeping `section` along `path`, the section drawn in its own plane with
    /// the path through its origin and turned by `turn` from [`Axes::square_to`]'s axes.
    ///
    /// # Errors
    ///
    /// [`FramesError::NotTangent`] for a path with a corner; [`FramesError::Closed`] for one
    /// that ends where it starts; [`FramesError::CutAlong`] for a cut plane whose normal is
    /// square to its end's tangent; [`FramesError::MitreFolds`] for a mitre whose mating
    /// member runs back along this one.
    pub fn new(
        path: Path,
        section: Region,
        turn: Turn,
        ends: Ends<End>,
    ) -> Result<Self, FramesError> {
        let res = section.resolution();
        chain(&path, res)?;
        let stations = match frames(&path, &[Stop::At(0.0), Stop::At(1.0)])?.as_slice() {
            [s, e] => Ends { start: *s, end: *e },
            _ => return Err(FramesError::Path(scx_make::FrameError::Pieces(0))),
        };
        let m = Self {
            path,
            section,
            turn,
            ends,
            stations,
        };
        for which in [Which::Start, Which::End] {
            m.cut(which)?;
        }
        Ok(m)
    }

    /// The path.
    #[must_use]
    pub const fn path(&self) -> &Path {
        &self.path
    }

    /// The section.
    #[must_use]
    pub const fn section(&self) -> &Region {
        &self.section
    }

    /// The section's turn.
    #[must_use]
    pub const fn turn(&self) -> Turn {
        self.turn
    }

    /// How each end ends.
    #[must_use]
    pub const fn ends(&self) -> &Ends<End> {
        &self.ends
    }

    /// The section's axes at the path's start.
    #[must_use]
    pub fn axes(&self) -> Axes {
        Axes::square_to(self.stations.start.tangent, self.turn)
    }

    /// The section's frame at each end, `z` along travel (module docs).
    ///
    /// # Errors
    ///
    /// [`FramesError::Defect`] if a frame cannot be laid (never, for a member
    /// [`Member::new`] made).
    pub fn end_frames(&self) -> Result<Ends<Frame>, FramesError> {
        let x = self.axes().x.as_vec();
        let lay = |s: &Station, x: Vec3, end: Which| {
            Frame::new(s.at, s.tangent.as_vec(), x)
                .ok_or(FramesError::Defect(Defect::Frame { end }))
        };
        let (s, e) = (&self.stations.start, &self.stations.end);
        Ok(Ends {
            start: lay(s, x, Which::Start)?,
            end: lay(e, e.turn.apply(x), Which::End)?,
        })
    }

    /// The plane each end lies in, its normal along travel (module docs).
    #[must_use]
    pub fn end_planes(&self) -> Ends<Cut> {
        // `new` checked both cuts; the square plane stands in for one it would have refused.
        let or_square = |which: Which| {
            self.cut(which).unwrap_or_else(|_| {
                let s = self.stations.get(which);
                Cut {
                    at: s.at,
                    normal: s.tangent,
                }
            })
        };
        Ends {
            start: or_square(Which::Start),
            end: or_square(Which::End),
        }
    }

    /// The plane end `which` lies in, its normal along travel.
    fn cut(&self, which: Which) -> Result<Cut, FramesError> {
        let s = self.stations.get(which);
        let t = s.tangent.as_vec();
        match *self.ends.get(which) {
            End::Square => Ok(Cut {
                at: s.at,
                normal: s.tangent,
            }),
            End::Plane(c) => {
                let along = c.normal.dot(t);
                if along == 0.0 {
                    return Err(FramesError::CutAlong { end: which });
                }
                let normal = if along > 0.0 { c.normal } else { -c.normal };
                Ok(Cut { at: c.at, normal })
            }
            End::Mitre { other } => {
                // Where the mate runs on along the member (at the end) or arrives along it
                // (at the start) the plane is square: `t + other` at the end, `t - other` at
                // the start.
                let o = other.as_vec();
                let n = match which {
                    Which::Start => t - o,
                    Which::End => t + o,
                };
                let normal = n
                    .normalized()
                    .filter(|n| n.dot(t) > 0.0)
                    .ok_or(FramesError::MitreFolds { end: which })?;
                Ok(Cut { at: s.at, normal })
            }
        }
    }
}

/// A member made: the operation's result and the sweep's faces by role.
#[derive(Debug, Clone)]
pub struct Framed {
    /// The body, its changes (none: a new body, every entity new, 72 S6) and the report.
    pub done: Done<NoItems>,
    /// The caps and walls, as the sweep names them.
    pub faces: SweepFaces,
}

/// A member has no items to skip: it is made whole or refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The member's body: its section swept along its path (module docs).
///
/// The work charged is one unit per wall (path pieces times section segments) and one per
/// cap, before the sweep starts.
///
/// # Errors
///
/// [`FramesError::Unsupported`] for an end that is not square (FR2);
/// [`FramesError::Exhausted`] when the work is past the budget; [`FramesError::Stopped`];
/// [`FramesError::Make`] for the sweep's refusal (a section reaching an arc's axis is
/// [`Refusal::TightArc`](scx_make::Refusal::TightArc)) or failure.
pub fn member(m: &Member, cx: &Cx<'_>) -> Result<Framed, FramesError> {
    for which in [Which::Start, Which::End] {
        if *m.ends.get(which) != End::Square {
            return Err(FramesError::Unsupported(Unsupported::CutEnd { end: which }));
        }
    }
    let segments = m.section.outer().segments().len()
        + m.section
            .holes()
            .iter()
            .map(|h| h.segments().len())
            .sum::<usize>();
    let pieces = m.path.joints().count();
    let work = (pieces as u64)
        .saturating_mul(segments as u64)
        .saturating_add(2);
    let mut budget = cx.budget();
    budget.charge(work).map_err(FramesError::Exhausted)?;
    cx.stop.check().map_err(FramesError::Stopped)?;
    let frame = m.end_frames()?.start;
    let made = sweep(
        &m.section,
        &frame,
        &m.path,
        &PathFrame::Shaped(Shape::PLAIN),
        cx.doc,
    )?;
    Ok(Framed {
        done: Done::new(made.body, Changes::default(), Report::empty(budget.used())),
        faces: made.faces,
    })
}
