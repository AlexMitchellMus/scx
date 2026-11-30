// Written for solidcorex. Apache-2.0.
//! End trims of straight members (research 86 §4, task FR2): where a member's middle line is and
//! where its ends cross it, the range its section runs over, and which end each target moves
//! and where it is cut. The pin's `frame_trim` (`axis`, `extent`, `trim`) over its kernel's
//! `prism::member` (`to_plane`, `butt`).
//!
//! Every function takes a [`Member`] whose path is one straight line
//! ([`FramesError::NotStraight`] otherwise) and returns typed values: [`trim`] gives the
//! member's [`Ends`] as [`End`]s (the plane an end moves to is an [`End::Plane`]; an end no
//! target moves keeps the end it had), where the pin gave `[Option<Cut>; 2]`. The body is
//! then [`member`](crate::member) of a [`Member`] rebuilt with those ends: the cut is one
//! Boolean there, not a recipe here.
//!
//! A cut's normal is out of the member (the pin's convention); [`Member::new`] turns any
//! plane's normal along travel, so either sign is accepted back.

use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::cut::{MIN_CROSSING, MIN_LENGTH, Plan, plan, reach, section_box};
use crate::error::{FramesError, Which};
use crate::member::{Cut, End, Ends, Member};

/// Two lines are alongside each other, for a butt joint, when the squared sine of the angle
/// between them is at most this.
const ALONGSIDE: f64 = 1e-12;
/// A butt joint's contact point may stand this far (relative to the target's size and length,
/// mm per mm) outside the target's section and length: rounding, not a gap.
const MEETS: f64 = 1e-6;

/// A member's middle line (through the middle of its section's box): its point at the path's
/// start, how far along from there each end crosses it, and the length between them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Axis {
    /// The middle line's point at the path's start.
    pub centre: Point3,
    /// The line's unit direction (the path's).
    pub dir: UnitVec3,
    /// Where the start crosses it, along the line from `centre`.
    pub t0: f64,
    /// Where the end crosses it.
    pub t1: f64,
}

impl Axis {
    /// The length between the ends' crossings.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.t1 - self.t0
    }
}

/// The range along the line a member's section is run over from the section's frame at the
/// path's start, and which ends are then cut at a slant. A square end is the range's own end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extent {
    /// Where the run starts (negative: before the section's frame).
    pub from: f64,
    /// Where it ends.
    pub to: f64,
    /// Whether the start and the end are cut in their planes after the run (a slanted end:
    /// the run goes past it, so the cut meets material everywhere).
    pub cut: Ends<bool>,
}

/// Which end a target moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Moves {
    /// The end nearer the target.
    Nearer,
    /// The path's start.
    Start,
    /// The path's end.
    End,
}

/// A side of a member's section box, in the section's x and y (`Right` is +x, `Top` +y).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// +x.
    Right,
    /// -x.
    Left,
    /// +y.
    Top,
    /// -y.
    Bottom,
}

/// What a member is trimmed to.
#[derive(Debug, Clone, Copy)]
pub enum Target<'a> {
    /// A side of another member, as it is now: the side asked for, or the side the trimmed
    /// member meets.
    Member {
        /// The target member.
        member: &'a Member,
        /// The side asked for.
        side: Option<Side>,
    },
    /// A plane.
    Plane(Cut),
}

/// A member's line: its start section's frame, direction and length.
struct Line {
    frame: scx_num::frame::Frame,
    dir: Vec3,
    length: f64,
}

fn line(m: &Member, target: Option<usize>) -> Result<Line, FramesError> {
    let one = m.path().joints().count() == 1;
    let straight = one
        && matches!(
            m.path().joints().next(),
            Some((scx_make::Piece::Line { .. }, ..))
        );
    if !straight {
        return Err(FramesError::NotStraight { target });
    }
    let f = m.end_frames()?;
    Ok(Line {
        dir: f.start.z().as_vec(),
        length: f.start.origin().distance(f.end.origin()),
        frame: f.start,
    })
}

fn middle(m: &Member, l: &Line) -> Point3 {
    let (lo, hi) = section_box(m.section());
    l.frame.origin()
        + l.frame.x().as_vec() * (0.5 * (lo.x + hi.x))
        + l.frame.y().as_vec() * (0.5 * (lo.y + hi.y))
}

/// How far along `dir` from `p` the line crosses the plane of `cut`.
fn crossing(dir: Vec3, p: Point3, cut: &Cut, end: Which) -> Result<f64, FramesError> {
    let n = cut.normal.as_vec();
    let cos = n.dot(dir);
    if !(cos.abs() >= MIN_CROSSING) {
        return Err(FramesError::CutAlong { end });
    }
    Ok(n.dot(cut.at - p) / cos)
}

/// The middle line of `m` and where its ends cross it (the planes of [`Member::end_planes`]:
/// square at the path's ends unless cut).
///
/// # Errors
///
/// [`FramesError::NotStraight`]; [`FramesError::CutAlong`] for an end's plane that leans less
/// than [`MIN_CROSSING`] from along the line.
pub fn axis(m: &Member) -> Result<Axis, FramesError> {
    let l = line(m, None)?;
    let centre = middle(m, &l);
    let planes = m.end_planes();
    let at = |which: Which, default: f64| match m.ends().get(which) {
        End::Square => Ok(default),
        _ => crossing(l.dir, centre, planes.get(which), which),
    };
    Ok(Axis {
        centre,
        dir: l.frame.z(),
        t0: at(Which::Start, 0.0)?,
        t1: at(Which::End, l.length)?,
    })
}

/// The range `m`'s section is run over for its ends, and which ends are then cut at a slant.
/// It is what [`member`](crate::member) builds before its cut: the ends leave the whole
/// section between them, found at the corners of the section's box.
///
/// # Errors
///
/// [`FramesError::NotStraight`]; [`FramesError::CutAlong`]; [`FramesError::TooFar`] past
/// [`MAX_REACH`](crate::MAX_REACH); [`FramesError::EndsCross`] when nothing of the section is left.
pub fn extent(m: &Member) -> Result<Extent, FramesError> {
    let l = line(m, None)?;
    let frames = m.end_frames()?;
    let planes = m.end_planes();
    let bx = section_box(m.section());
    let (lo, hi) = bx;
    let diag = lo.distance(hi);
    let zone = m.section().resolution().zone().mm();
    let rho = |which: Which| match m.ends().get(which) {
        End::Square => Ok([0.0; 4]),
        _ => reach(frames.get(which), bx, planes.get(which), which),
    };
    let (rs, re) = (rho(Which::Start)?, rho(Which::End)?);
    if rs
        .iter()
        .zip(&re)
        .any(|(a, b)| !(l.length + a + b > MIN_LENGTH))
    {
        return Err(FramesError::EndsCross);
    }
    let run = |p: Plan| match p {
        Plan::Keep => (0.0, false),
        Plan::Move(r) => (r, false),
        Plan::Cut { ext } => (ext, true),
    };
    let ((out_s, cut_s), (out_e, cut_e)) = (run(plan(&rs, zone, diag)), run(plan(&re, zone, diag)));
    Ok(Extent {
        from: -out_s,
        to: l.length + out_e,
        cut: Ends {
            start: cut_s,
            end: cut_e,
        },
    })
}

/// The end of `m` that moves to a target crossing its middle line at `t`.
fn which_end(t: f64, axis: &Axis, moves: Moves) -> Which {
    match moves {
        Moves::Start => Which::Start,
        Moves::End => Which::End,
        Moves::Nearer => {
            if (t - axis.t0).abs() > (t - axis.t1).abs() {
                Which::End
            } else {
                Which::Start
            }
        }
    }
}

/// The end that moves to `plane` and where it is cut: `gap` short of the plane, the normal out
/// of the member. `None` when the member runs along the plane.
fn to_plane(l: &Line, axis: &Axis, moves: Moves, plane: &Cut, gap: f64) -> Option<(Which, Cut)> {
    let t = crossing(l.dir, axis.centre, plane, Which::Start).ok()?;
    let which = which_end(t, axis, moves);
    // The member stays on the side its kept end is: the normal turned towards it.
    let keep = match which {
        Which::Start => l.dir,
        Which::End => -l.dir,
    };
    let n = plane.normal.as_vec();
    let n = if n.dot(keep) < 0.0 { -n } else { n };
    Some((
        which,
        Cut {
            at: plane.at + n * gap,
            normal: (-n).normalized()?,
        },
    ))
}

/// The end of `m` that butts against a side of `target` and where it is cut: `gap` short of
/// that side, the normal out of `m`. No side asked for: the side `m`'s kept end lies beyond.
/// `None` when `m`'s middle line runs alongside `target`, or misses its section or its length.
#[allow(clippy::too_many_arguments)]
fn butt(
    l: &Line,
    axis: &Axis,
    moves: Moves,
    target: (&Member, &Line, &Axis),
    side: Option<Side>,
    gap: f64,
    index: usize,
) -> Result<Option<(Which, Cut)>, FramesError> {
    let (tm, tl, ta) = target;
    let (d, td) = (l.dir, tl.dir);
    if !(d.cross(td).length_squared() > ALONGSIDE) {
        return Ok(None);
    }
    // Where the two middle lines come closest: along `m` from its centre, along the target
    // from its (two unit lines).
    let w = axis.centre - ta.centre;
    let (b, dd, e) = (d.dot(td), d.dot(w), td.dot(w));
    let denom = 1.0 - b * b;
    let (t, s) = ((b * e - dd) / denom, (e - b * dd) / denom);
    // That point must lie in the target's section and along its length.
    let (tf, (lo, hi)) = (&tl.frame, section_box(tm.section()));
    let rel = axis.centre + d * t - tf.origin();
    let (u, v) = (rel.dot(tf.x().as_vec()), rel.dot(tf.y().as_vec()));
    let size = lo.distance(hi);
    let tol = MEETS * (1.0 + size + tl.length);
    let inside = u >= lo.x - tol
        && u <= hi.x + tol
        && v >= lo.y - tol
        && v <= hi.y + tol
        && s >= ta.t0 - tol
        && s <= ta.t1 + tol;
    if !inside {
        return Ok(None);
    }
    let which = which_end(t, axis, moves);
    let keep = match which {
        Which::Start => d,
        Which::End => -d,
    };
    let (o, x, y) = (tf.origin(), tf.x().as_vec(), tf.y().as_vec());
    let sides = [
        (Side::Right, x, o + x * hi.x),
        (Side::Left, -x, o + x * lo.x),
        (Side::Top, y, o + y * hi.y),
        (Side::Bottom, -y, o + y * lo.y),
    ];
    let pick = match side {
        Some(want) => sides.iter().find(|(s, _, _)| *s == want),
        None => sides
            .iter()
            .max_by(|a, b| a.1.dot(keep).total_cmp(&b.1.dot(keep))),
    };
    let Some(&(_, n, q)) = pick else {
        return Ok(None);
    };
    if !(n.dot(keep) >= MIN_CROSSING) {
        return Err(FramesError::FacesAway { target: index });
    }
    // The cut faces out of the member: back towards the target.
    Ok((-n).normalized().map(|normal| {
        (
            which,
            Cut {
                at: q + n * gap,
                normal,
            },
        )
    }))
}

/// The ends of `m` after trimming it to `targets`, in order: each end a target moves is an
/// [`End::Plane`] where the cut goes, `gap` short of the target; an end no target moves is
/// the end `m` has. `moves` chooses which end each target moves.
///
/// A target the member runs alongside, or whose section or length it misses, moves nothing.
///
/// # Errors
///
/// [`FramesError::NotStraight`] for the member or a target; [`FramesError::FacesAway`] for a
/// side asked for that faces away; [`FramesError::SameEnd`] for two targets moving one end;
/// [`FramesError::MeetsNone`] when none moves an end; [`FramesError::CutAlong`] for an end
/// plane of the member that leans less than [`MIN_CROSSING`] from along it.
pub fn trim(
    m: &Member,
    moves: Moves,
    targets: &[Target<'_>],
    gap: f64,
) -> Result<Ends<End>, FramesError> {
    let l = line(m, None)?;
    let a = axis(m)?;
    let mut out = m.ends().clone();
    let mut by: Ends<Option<usize>> = Ends {
        start: None,
        end: None,
    };
    for (k, target) in targets.iter().enumerate() {
        let moved = match target {
            Target::Member { member, side } => {
                let tl = line(member, Some(k))?;
                let ta = axis(member).map_err(|e| match e {
                    FramesError::NotStraight { .. } => FramesError::NotStraight { target: Some(k) },
                    e => e,
                })?;
                butt(&l, &a, moves, (member, &tl, &ta), *side, gap, k)?
            }
            Target::Plane(plane) => to_plane(&l, &a, moves, plane, gap),
        };
        let Some((which, cut)) = moved else { continue };
        let (slot, end) = match which {
            Which::Start => (&mut by.start, &mut out.start),
            Which::End => (&mut by.end, &mut out.end),
        };
        if let Some(first) = *slot {
            return Err(FramesError::SameEnd {
                first,
                second: k,
                end: which,
            });
        }
        *slot = Some(k);
        *end = End::Plane(cut);
    }
    if by.start.is_none() && by.end.is_none() {
        return Err(FramesError::MeetsNone);
    }
    Ok(out)
}
