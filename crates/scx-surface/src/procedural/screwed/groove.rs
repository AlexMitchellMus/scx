// Written for solidcorex. Apache-2.0.
//! The width along the axis of a thread's groove whose two flanks are moved, enclosed over a
//! range of radii (row `PF10713`): the pin's `section_order::Band` (its `state_cell` and
//! `positive_gap_through`), which orders the two moved sections of a periodic thread and asks
//! that the gap between them stay above nought and under the pitch.
//!
//! Each flank is a line swept by one screw. In the half-plane through the axis that holds both
//! lines a moved flank is a graph of its radius ([`Flank`]), at the height
//! [`super::section::MeridianBounds`] encloses with the turn's own lift taken off. The width is
//! the upper flank's height less the lower's, brought into the pitch by whole turns where the
//! flanks have not moved. Turns of the moved groove stand apart at a radius exactly where the
//! width there is under the pitch, and the groove is open exactly where it is above nought.
//!
//! Deviations: the pin proves the gap's sign by its rate along the radius, one sign over the
//! whole band, and refuses a thread without; here the radii are covered by cells, halved until
//! each is decided, so a square thread, whose width hardly changes, is read too. The pin moves
//! both flanks by one distance; here each has its own.

use scx_num::budget::{Stop, Stopped};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::ScrewLine;
use super::order::{Affine, Flank, STOPPED};
use super::section::LineSection;

/// The most cells the radii are cut into, and the most times one is halved (the pin's caps).
const CELLS: usize = 4096;
const DEPTH: u32 = 32;

/// How far, as a fraction of their size, the screws of two flanks read back from nets may
/// stand apart and be one: two readings of [`super::RECOGNISED`] each, and their rounding.
const ONE_SCREW: f64 = 4.0 * super::RECOGNISED;

/// The two flanks of a thread's groove (module docs).
pub struct ThreadGroove {
    flanks: [Side; 2],
    /// Which of the two bounds the groove from below along the axis.
    lower: usize,
    pitch: f64,
    /// The rise that brings the upper flank into the pitch above the lower.
    turns: f64,
    radial: Vec3,
}

/// One flank: its line's section, unmoved, and how the radius runs along the line.
struct Side {
    section: LineSection,
    /// Which way along the line's normal the groove grows, 1 or -1.
    grows: f64,
    /// The radius at the line's start, and its rate.
    radius: [f64; 2],
}

/// Whether a condition holds over a range of radii.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OverRadii {
    /// At every radius, proved.
    Everywhere,
    /// Proved to fail at some radius.
    Fails,
    /// Neither is proved.
    Undecided,
}

impl Side {
    /// The height of the flank moved by `by` out of the groove, over the radii `r`.
    fn height(&self, by: f64, r: Ivl, radial: Vec3, stop: &Stop) -> Result<Ivl, &'static str> {
        let d = self.grows * by;
        let [start, rate] = self.radius;
        // A point moves by `|d|`, so its radius changes by no more; the ends of the line's piece
        // stand past the radii by a little more than that, for the root to lie strictly inside.
        let past = d.abs() + 1.0e-6 * r.hi;
        let (near, far) = (r.lo - past, r.hi + past);
        if near <= 0.0 {
            return Err("the flank's line would run on to the axis");
        }
        let (a, b) = ((near - start) / rate, (far - start) / rate);
        let flank = Flank {
            section: &self.section,
            radius: Affine {
                origin: Ivl::from(start),
                rate: Ivl::from(rate),
            },
            distance: Affine::fixed(Ivl::from(d)),
            radial,
            stop,
        };
        let family = Ivl::from(0.0);
        let at = flank.inverse(Ivl::new(a.min(b), a.max(b)), Affine::fixed(r), family)?;
        let found = (self.section).family_bounds(at.lo, at.hi, radial, Ivl::from(d))?;
        found
            .map(|b| b.section.height)
            .ok_or("the flank's height is not enclosed")
    }
}

impl ThreadGroove {
    /// The groove between two flanks, each with the way along its own normal in which the groove
    /// grows (1 or -1); `None` where the two are not lines of one screw in one half-plane
    /// through its axis, where one of them runs along the axis, or where they do not bound the
    /// groove from below and from above.
    #[must_use]
    pub fn new(flanks: [(&ScrewLine, f64); 2]) -> Option<Self> {
        let [(first, _), (second, _)] = flanks;
        let (screw, other) = (&first.screw, &second.screw);
        let (origin, axis, pitch) = (screw.origin(), screw.axis().as_vec(), screw.pitch());
        let size = (first.points.iter().chain(&second.points))
            .map(|&p| (p - origin).length())
            .fold(pitch.abs(), f64::max);
        let near = ONE_SCREW * size;
        let out = |v: Vec3| v - axis * v.dot(axis);
        let one = (other.axis().as_vec() - axis).length() <= ONE_SCREW
            && (other.pitch() - pitch).abs() <= near
            && out(other.origin() - origin).length() <= near;
        let radial = out(first.points[0] - origin);
        let far = radial.length();
        if !one || pitch == 0.0 || far <= near {
            return None;
        }
        let radial = radial * (1.0 / far);
        let side = |(line, grows): (&ScrewLine, f64)| {
            let [a, b] = line.points;
            // Both ends on the half-plane, so the radius runs evenly along the line.
            let on = |p| {
                let v = out(p - origin);
                let r = v.dot(radial);
                (r > 0.0 && (v - radial * r).length() <= near).then_some(r)
            };
            let (from, to) = (on(a)?, on(b)?);
            let section = LineSection::new((a, b), (0.0, 1.0), (origin, axis, pitch), 0.0)?;
            ((to - from).abs() > near).then_some(Side {
                section,
                grows,
                radius: [from, to - from],
            })
        };
        let [a, b] = [side(flanks[0])?, side(flanks[1])?];
        // Which way each flank's height goes as the groove grows, and where it stands, halfway.
        let read = |s: &Side| {
            let b = s
                .section
                .family_bounds(0.5, 0.5, radial, Ivl::from(0.0))
                .ok()??;
            let up = b.height_distance * Ivl::from(s.grows);
            let up = if up.lo > 0.0 {
                true
            } else if up.hi < 0.0 {
                false
            } else {
                return None;
            };
            Some((up, b.section.height.mid()))
        };
        let (at_a, at_b) = (read(&a)?, read(&b)?);
        let (lower, width) = match (at_a.0, at_b.0) {
            (false, true) => (0, at_b.1 - at_a.1),
            (true, false) => (1, at_a.1 - at_b.1),
            _ => return None,
        };
        let pitch = pitch.abs();
        Some(Self {
            flanks: [a, b],
            lower,
            pitch,
            turns: -(width / pitch).floor(),
            radial,
        })
    }

    /// The rise of one turn, above nought.
    #[must_use]
    pub const fn pitch(&self) -> f64 {
        self.pitch
    }

    /// Over the radii `r` the width along the axis of the groove with its flanks, in the order
    /// they were given, moved out of it by `moves`: enclosed, and below nought where the flanks
    /// have passed each other. `Ok(None)` where it is not read over so wide a range.
    ///
    /// # Errors
    ///
    /// The operation's stop.
    pub fn width(&self, moves: [f64; 2], r: Ivl, stop: &Stop) -> Result<Option<Ivl>, Stopped> {
        let [a, b] = &self.flanks;
        let heights =
            [(a, moves[0]), (b, moves[1])].map(|(side, by)| side.height(by, r, self.radial, stop));
        let (first, second) = match heights {
            [Ok(a), Ok(b)] => (a, b),
            [Err(STOPPED), _] | [_, Err(STOPPED)] => return Err(Stopped),
            _ => return Ok(None),
        };
        let (low, high) = if self.lower == 0 {
            (first, second)
        } else {
            (second, first)
        };
        let lift = Ivl::from(self.turns) * Ivl::from(self.pitch);
        Ok(Some(high - low + lift))
    }

    /// Whether the groove with its flanks moved by `moves` is narrower than the pitch at every
    /// radius of `radii`, so that no two of its turns touch.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn turns_apart(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        stop: &Stop,
    ) -> Result<OverRadii, Stopped> {
        self.held(moves, radii, stop, |w| Ivl::from(self.pitch) - w)
    }

    /// Whether the groove with its flanks moved by `moves` is wider than nought at every radius
    /// of `radii`.
    ///
    /// # Errors
    ///
    /// As [`Self::width`].
    pub fn open(
        &self,
        moves: [f64; 2],
        radii: [f64; 2],
        stop: &Stop,
    ) -> Result<OverRadii, Stopped> {
        self.held(moves, radii, stop, |w| w)
    }

    /// Whether `room` of the width is above nought at every radius (module docs).
    fn held(
        &self,
        moves: [f64; 2],
        [from, to]: [f64; 2],
        stop: &Stop,
        room: impl Fn(Ivl) -> Ivl,
    ) -> Result<OverRadii, Stopped> {
        let mut pending = vec![(Ivl::new(from.min(to), from.max(to)), 0_u32)];
        let mut decided = true;
        for _ in 0..CELLS {
            let Some((cell, depth)) = pending.pop() else {
                return Ok(if decided {
                    OverRadii::Everywhere
                } else {
                    OverRadii::Undecided
                });
            };
            let room = self.width(moves, cell, stop)?.map(&room);
            if room.is_some_and(|x| x.lo > 0.0) {
                continue;
            }
            if room.is_some_and(|x| x.hi <= 0.0) {
                return Ok(OverRadii::Fails);
            }
            let mid = cell.mid();
            if depth >= DEPTH || !(cell.lo < mid && mid < cell.hi) {
                decided = false;
                continue;
            }
            pending.push((Ivl::new(mid, cell.hi), depth + 1));
            pending.push((Ivl::new(cell.lo, mid), depth + 1));
        }
        Ok(OverRadii::Undecided)
    }
}
