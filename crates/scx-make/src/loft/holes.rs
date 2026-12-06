// Written for solidcorex. Apache-2.0.
// After SolidCraft's kernel crate at the pin (303f928276): `build.rs` `loft_regions_by` (the
// hole pairing) and `loft_reversed` (the canonical section order).
// Changes: refusals are typed; the loops' areas and centroids are the loft's own closed forms
// (`section::area_centroid`).
//! Which hole of each loft section goes with which ([`pair_holes`]; KC-17): the pairing
//! SolidCraft did before it called the loft, so that [`loft_capped_loops`](super::loft_capped_loops)
//! (which pairs hole `k` with hole `k`) can be called with the holes in any order.
//!
//! - **Canonical order.** The sections are matched in the order whose step from the first
//!   outer loop's centroid to the last's has a positive largest component, so that giving the
//!   sections last first changes nothing (the app's `loft_reversed`).
//! - **Positions.** A hole's position is the step from its section's outer centroid to its own
//!   centroid, in space, divided by the square root of the outer loop's area: holes keep their
//!   place in a section that grows or shrinks.
//! - **Nearest.** Each hole of the section before (in matched order) takes the nearest hole of
//!   the next. A hole taken twice, or a nearest that ties with another within [`TIE`], is
//!   refused ([`LoftRefusal::HolesAmbiguous`]): no position decides it.

use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_planar::Segment;

use super::error::{LoftError, LoftRefusal};
use super::section::{area_centroid, closed, pieces_in};

/// The most holes a section may have for [`pair_holes`]: the matching is quadratic in them
/// (the app's bound, `holes > 128`, in `loft_regions_by`).
pub const MAX_HOLES: usize = 128;

/// How near (in scaled positions) two holes' distances from a hole before may be and tie: the
/// app's `1e-9` in `loft_regions_by`.
const TIE: f64 = 1e-9;

/// A loft section with holes: its plane, its outer loop and its holes, each a closed loop in
/// `frame`'s `x, y` coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct HoledSection {
    /// The section's plane and its coordinates.
    pub frame: Frame,
    /// The outer loop.
    pub outer: Vec<Segment>,
    /// The holes, in any order.
    pub holes: Vec<Vec<Segment>>,
}

/// For each section, its holes' indices in paired order: entry `k` of every section's list is
/// one hole lofted through them all ([module](self)). The first section in matched order keeps
/// its holes as given.
///
/// # Errors
///
/// [`LoftError::Refused`]: fewer than two sections ([`LoftRefusal::TooFewSections`]), a section
/// with not as many holes as the first ([`LoftRefusal::Loops`]), more than [`MAX_HOLES`]
/// ([`LoftRefusal::TooManyHoles`]), a loop not closed within `res` or not finite, and holes no
/// position pairs ([`LoftRefusal::HolesAmbiguous`]).
pub fn pair_holes(sections: &[HoledSection], res: f64) -> Result<Vec<Vec<usize>>, LoftError> {
    if sections.len() < 2 {
        return Err(LoftError::Refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    let holes = sections.first().map_or(0, |s| s.holes.len());
    for (k, s) in sections.iter().enumerate() {
        if s.holes.len() != holes {
            return Err(LoftError::Refused(LoftRefusal::Loops {
                section: k,
                count: s.holes.len() + 1,
            }));
        }
    }
    if holes > MAX_HOLES {
        return Err(LoftError::Refused(LoftRefusal::TooManyHoles {
            count: holes,
        }));
    }
    // each section's outer centroid in space and its holes' scaled positions
    let mut placed: Vec<(Vec3, Vec<Vec3>)> = Vec::with_capacity(sections.len());
    for (k, s) in sections.iter().enumerate() {
        let (x, y) = (*s.frame.x(), *s.frame.y());
        let loop_of = |segments: &[Segment]| {
            closed(k, segments, res)?;
            Ok::<_, LoftError>(area_centroid(&pieces_in(k, &s.frame, segments, x, y)?))
        };
        let (area, c) = loop_of(&s.outer)?;
        let centre = s.frame.origin() + x * c.x + y * c.y;
        // the app's `.max(1e-9)` keeps a loop of no area from dividing by zero
        let scale = area.abs().sqrt().max(TIE);
        let mut at = Vec::with_capacity(holes);
        for h in &s.holes {
            let (_, ch) = loop_of(h)?;
            at.push((x * (ch.x - c.x) + y * (ch.y - c.y)) * (1.0 / scale));
        }
        placed.push((centre - scx_num::vector3d::Point3::ORIGIN, at));
    }
    let rev = reversed(&placed);
    let mut ordered: Vec<(usize, &Vec<Vec3>)> =
        placed.iter().map(|(_, at)| at).enumerate().collect();
    if rev {
        ordered.reverse();
    }
    let mut paired: Vec<(usize, Vec<usize>)> = Vec::with_capacity(sections.len());
    let mut previous: Vec<Vec3> = Vec::new();
    for (k, positions) in ordered {
        let picked = if previous.is_empty() {
            (0..holes).collect()
        } else {
            nearest(k, &previous, positions)?
        };
        previous = picked
            .iter()
            .filter_map(|&i| positions.get(i).copied())
            .collect();
        paired.push((k, picked));
    }
    paired.sort_by_key(|(k, _)| *k);
    Ok(paired.into_iter().map(|(_, picked)| picked).collect())
}

/// Whether the sections are matched last first: the step from the first outer centroid to
/// the last has a negative largest component.
fn reversed(placed: &[(Vec3, Vec<Vec3>)]) -> bool {
    let (Some(first), Some(last)) = (placed.first(), placed.last()) else {
        return false;
    };
    let step = last.0 - first.0;
    let big = [step.x, step.y, step.z]
        .into_iter()
        .max_by(|a, b| a.abs().total_cmp(&b.abs()))
        .unwrap_or(0.0);
    big < 0.0
}

/// For each of `previous`, the index of its nearest of `positions` (section `section`),
/// refused when one is taken twice or a nearest ties.
fn nearest(section: usize, previous: &[Vec3], positions: &[Vec3]) -> Result<Vec<usize>, LoftError> {
    let ambiguous = || LoftError::Refused(LoftRefusal::HolesAmbiguous { section });
    let mut used = vec![false; positions.len()];
    let mut out = Vec::with_capacity(previous.len());
    for &point in previous {
        let dist = |p: &Vec3| (*p - point).length();
        let (k, d) = positions
            .iter()
            .enumerate()
            .map(|(k, p)| (k, dist(p)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or_else(ambiguous)?;
        let tie = positions
            .iter()
            .enumerate()
            .any(|(j, p)| j != k && (dist(p) - d).abs() <= TIE);
        let taken = used.get_mut(k).ok_or_else(ambiguous)?;
        if *taken || !d.is_finite() || tie {
            return Err(ambiguous());
        }
        *taken = true;
        out.push(k);
    }
    Ok(out)
}
