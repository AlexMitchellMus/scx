// Written for solidcorex. Apache-2.0.
//! A panel's material, a cut, or a flat pattern's piece: an outer loop and its holes of
//! [`Segment`]s (research 78 Q10).

use scx_num::motion2::Rigid2;
use scx_planar::{LoopId, Region, Segment};

use crate::seg::{Measure, Seg, SegFault, SegMeasure, check_segment};

/// An outer loop and the holes in it, each a closed chain of [`Segment`]s: every segment checked,
/// each ending exactly where the next starts, the outer loop counter-clockwise and every hole
/// clockwise. Made by [`Outline::new`], which turns a loop given the other way round.
///
/// Unlike `scx-planar`'s `Region`, it does not check that its loops do not cross or that its
/// holes lie inside its outer loop (research 78 SH2 as built).
#[derive(Debug, Clone, PartialEq)]
pub struct Outline {
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
}

/// Why [`Outline::new`] refuses its loops: which loop, which segment of it where one is to
/// blame, and the fault.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OutlineError {
    /// The loop.
    pub in_loop: LoopId,
    /// The segment of it, where one is to blame.
    pub at: Option<usize>,
    /// What is wrong.
    pub fault: OutlineFault,
}

/// What is wrong with a loop given to [`Outline::new`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutlineFault {
    /// No segments.
    Empty,
    /// A segment that is not one ([`Segment::check`]).
    Seg(SegFault),
    /// A segment that does not start exactly where the one before it ends (the last before the
    /// first).
    Open,
    /// A loop whose area is not proved above or below 0: which way it runs is not known.
    Undecided,
}

impl core::fmt::Display for OutlineFault {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Empty => f.write_str("it has no segments"),
            Self::Seg(s) => write!(f, "a segment is not valid: {s}"),
            Self::Open => f.write_str("a segment does not start where the one before it ends"),
            Self::Undecided => f.write_str("which way the loop runs is not decided"),
        }
    }
}

impl core::fmt::Display for OutlineError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self.in_loop {
            LoopId::Outer => f.write_str("outer loop")?,
            LoopId::Hole(i) => write!(f, "hole {i} loop")?,
        }
        if let Some(i) = self.at {
            write!(f, ", segment {i}")?;
        }
        write!(f, ": {}", self.fault)
    }
}

impl std::error::Error for OutlineError {}

/// The loop checked and run `ccw` (counter-clockwise when true).
fn checked(segs: Vec<Segment>, in_loop: LoopId, ccw: bool) -> Result<Vec<Segment>, OutlineError> {
    let err = |at, fault| OutlineError { in_loop, at, fault };
    let Some(last) = segs.last() else {
        return Err(err(None, OutlineFault::Empty));
    };
    let mut before = last.end();
    for (i, s) in segs.iter().enumerate() {
        check_segment(s).map_err(|f| err(Some(i), OutlineFault::Seg(f)))?;
        if s.start() != before {
            return Err(err(Some(i), OutlineFault::Open));
        }
        before = s.end();
    }
    match area(&segs).sign() {
        None => Err(err(None, OutlineFault::Undecided)),
        Some(up) if up == ccw => Ok(segs),
        Some(_) => Ok(segs.iter().rev().map(Segment::reversed).collect()),
    }
}

fn area(segs: &[Segment]) -> Measure {
    segs.iter().fold(
        Measure {
            value: 0.0,
            within: 0.0,
        },
        |a, s| a.plus(s.area_term()),
    )
}

impl Outline {
    /// The outline moved by `m`, loop by loop and segment by segment. Each loop stays closed (a
    /// shared end moves to one point) and keeps its turning (no reflection).
    #[must_use]
    pub fn moved(&self, m: &Rigid2) -> Self {
        let moved = |segs: &[Segment]| segs.iter().map(|s| s.moved(m)).collect::<Vec<_>>();
        Self::from_checked(
            moved(self.outer()),
            self.holes().iter().map(|h| moved(h)).collect(),
        )
    }

    /// The outline of the loose `outer` with `holes`: each segment made a checked
    /// [`Segment`] ([`Seg::to_segment`]), then as [`Outline::of_segments`].
    ///
    /// # Errors
    /// The first loop's fault, the outer loop first, then the holes in order; in each loop an
    /// empty one first, then each segment's check and its joint to the one before, in order,
    /// then its direction.
    pub fn new(outer: Vec<Seg>, holes: Vec<Vec<Seg>>) -> Result<Self, OutlineError> {
        let lp = |in_loop: LoopId, segs: Vec<Seg>| {
            segs.iter()
                .enumerate()
                .map(|(i, s)| {
                    s.to_segment().map_err(|fault| OutlineError {
                        in_loop,
                        at: Some(i),
                        fault: OutlineFault::Seg(fault),
                    })
                })
                .collect::<Result<Vec<_>, _>>()
        };
        let outer = lp(LoopId::Outer, outer)?;
        let holes = holes
            .into_iter()
            .enumerate()
            .map(|(i, h)| lp(LoopId::Hole(i), h))
            .collect::<Result<_, _>>()?;
        Self::of_segments(outer, holes)
    }

    /// The outline of the checked segments `outer` with `holes`.
    ///
    /// # Errors
    /// The first loop's fault, the outer loop first, then the holes in order; in each loop an
    /// empty one first, then each segment's [`check_segment`] and its joint to the one before,
    /// in order, then its direction.
    pub fn of_segments(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
    ) -> Result<Self, OutlineError> {
        let outer = checked(outer, LoopId::Outer, true)?;
        let holes = holes
            .into_iter()
            .enumerate()
            .map(|(i, h)| checked(h, LoopId::Hole(i), false))
            .collect::<Result<_, _>>()?;
        Ok(Self { outer, holes })
    }

    /// Loops already checked, and run as an outline's: a chart's image of an outline, whose map
    /// keeps every joint and every loop's direction.
    pub(crate) const fn from_checked(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Self {
        Self { outer, holes }
    }

    /// The outer loop, counter-clockwise.
    #[must_use]
    pub fn outer(&self) -> &[Segment] {
        &self.outer
    }

    /// The holes, each clockwise.
    #[must_use]
    pub fn holes(&self) -> &[Vec<Segment>] {
        &self.holes
    }

    /// The outer loop, then every hole.
    pub fn loops(&self) -> impl Iterator<Item = &[Segment]> {
        core::iter::once(self.outer.as_slice()).chain(self.holes.iter().map(Vec::as_slice))
    }

    /// The area within it: the outer loop's less its holes', with a proved bound on its
    /// rounding (its holes taken to lie inside it and apart).
    #[must_use]
    pub fn area(&self) -> Measure {
        self.loops().map(area).fold(area(&[]), Measure::plus)
    }
}

/// A planar segment as the sheet holds it: a whole circle is two arcs, from its seam to the
/// point across and back (a sheet's loop has a vertex at each joint); every other kind as it is.
fn segs_of(s: &Segment) -> Vec<Segment> {
    match *s {
        Segment::Circle {
            centre,
            radius,
            seam: dir,
            sense,
        } => {
            let seam = s.start();
            let across = scx_planar::circle_point(centre, dir, -radius, 0.0);
            vec![
                Segment::arc(centre, seam, across, sense),
                Segment::arc(centre, across, seam, sense),
            ]
        }
        _ => vec![*s],
    }
}

impl TryFrom<&Region> for Outline {
    type Error = OutlineError;

    /// A planar region's loops as an outline's, every kind read (a whole circle as two arcs).
    ///
    /// # Errors
    /// [`Outline::of_segments`]'s.
    fn try_from(r: &Region) -> Result<Self, OutlineError> {
        let lp = |segments: &[Segment]| segments.iter().flat_map(segs_of).collect::<Vec<_>>();
        let outer = lp(r.outer().segments());
        let holes = r.holes().iter().map(|h| lp(h.segments())).collect();
        Self::of_segments(outer, holes)
    }
}
