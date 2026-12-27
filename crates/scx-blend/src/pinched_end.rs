// Written for solidcorex. Apache-2.0.
//! A blend whose end is cut by several faces, two of the cuts meeting on its other end (row
//! `PF10625`).
//!
//! Over two feet the lower edges of a wide blend rise to where they meet, and the wider it is the
//! higher. Where that point comes to stand on the blend's other end, the face is pinched there: its
//! boundary meets itself in the middle of an edge, though the volume is right and no two faces
//! cross. So each such point is held against the other end as it is made: each of its edges'
//! curves over the edge's own span, or a cap's plane. Within the reach that makes two points one
//! it is on it, on either side, and the blend is refused; so it is where the other end can't be
//! read.

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::corner::Cap;
use crate::geom::GeomError;
use crate::insert::InsertError;
use crate::{BlendFace, FaceEnd, Plan, Rib};

/// Refuses a face two of whose cuts at one end meet within `reach` of its other end.
///
/// # Errors
///
/// [`GeomError::Crossing`] of such a face, naming the edge whose cuts meet; a spent budget or a
/// stop.
// perf: PF10625: one inversion for each point where two cuts meet and each edge of the other end
pub(crate) fn none_pinched(
    plan: &Plan,
    all: &[Vec<BlendFace>],
    caps: &[Cap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    debug_assert_eq!(plan.chains().len(), all.len());
    for (chain, faces) in all.iter().enumerate() {
        for face in faces {
            let [a, b] = face.ends();
            for (near, far) in [(a, b), (b, a)] {
                let FaceEnd::Cuts { edges, cuts, .. } = near else {
                    continue;
                };
                for (pair, &other) in cuts.windows(2).zip(edges.iter()) {
                    budget.charge(1)?;
                    let [(_, before), (_, after)] = pair else {
                        continue;
                    };
                    let p = met(before, after);
                    if !clear(p, face, far, caps, reach, budget, stop)? {
                        return Err(InsertError::Geom {
                            chain,
                            cause: GeomError::Crossing {
                                edge: face.edges().lead(),
                                other,
                            },
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// Where two cuts that follow each other meet: the end of one nearest an end of the other.
fn met(before: &Rib, after: &Rib) -> Point3 {
    let ends = |r: &Rib| [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
    let ([p, q], next) = (ends(before), ends(after));
    let off = |p: Point3| {
        let [a, b] = next.map(|x| (x - p).length());
        a.min(b)
    };
    if off(p) <= off(q) { p } else { q }
}

/// Whether `p` is shown farther than `reach` from the end `far` of `face`.
fn clear(
    p: Point3,
    face: &BlendFace,
    far: &FaceEnd,
    caps: &[Cap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    if let FaceEnd::Corner { vertex } = far {
        // closed by a cap, whose plane holds the whole of that end
        let mut on = caps
            .iter()
            .filter(|c| c.vertex == *vertex && face.edges().covers(c.edge));
        return Ok(match (on.next().map(|c| &c.plane), on.next()) {
            (Some(Surface::Plane(cap)), None) => {
                let f = cap.frame();
                (p - f.origin()).dot(f.z().as_vec()).abs() > reach
            }
            _ => false,
        });
    }
    let ribs = ribs_of(far);
    for r in &ribs {
        let foot = r.curve().invert_within(p, Some(&r.over()), budget, stop);
        let foot = crate::foot::on_curve(foot)?;
        let off = r.curve().foot_within(&r.over(), p, foot).distance;
        if off.is_nan() || off <= reach {
            return Ok(false);
        }
    }
    Ok(!ribs.is_empty())
}

/// Every edge the end `end` is closed by, as made; none at a corner a cap closes.
fn ribs_of(end: &FaceEnd) -> Vec<&Rib> {
    match end {
        FaceEnd::Join { rib, .. }
        | FaceEnd::Cut { rib, .. }
        | FaceEnd::Capped { rib, .. }
        | FaceEnd::Open { rib, .. }
        | FaceEnd::Seam { rib, .. }
        | FaceEnd::Rounded { rib, .. }
        | FaceEnd::Valley { rib, .. } => vec![rib],
        FaceEnd::Cuts { cuts, .. } => cuts.iter().map(|(_, rib)| rib).collect(),
        FaceEnd::Crest { ribs, .. } | FaceEnd::SideCut { ribs, .. } => ribs.iter().collect(),
        FaceEnd::SideCuts { ribs, .. } => ribs.iter().collect(),
        FaceEnd::Lens { ribs, lens, .. } => ribs.iter().chain([&lens.cut]).collect(),
        FaceEnd::Mitred { ribs, .. } => ribs.iter().map(|(_, rib)| rib).collect(),
        FaceEnd::Corner { .. } => Vec::new(),
    }
}
