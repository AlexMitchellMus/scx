// Written for solidcorex. Apache-2.0.
//! Cliff joins beyond the plane cliff of row `BL12` (88 row `PT17`): where an asked chain runs
//! through a vertex and an edge not asked there is sharp, the shared section ends on a cliff
//! ([`JoinKind::Cliff`](crate::JoinKind::Cliff)). Two shapes are built here besides
//! `BL12`'s pinched step (in `corner`):
//!
//! - **A tangent cliff** ([`tangent`], rows `SE1g` and `PT17`): one concave chain between a
//!   plane `S` and a wall `L` runs through the vertex where it touches one plane cliff `W`
//!   tangentially, its edges there one closed edge or two linked ones (`S` may be two faces
//!   of one plane there, split at the vertex). Each run on either side is cut by `W`; the
//!   two cuts meet on `L`'s rail at the touching point.
//! - **Square cliffs** ([`square`]): two linked concave lines between planes that share no
//!   face (a concave edge running on through a vertex where the notch it lies in turns to the
//!   other side), each run ending on its own plane cliff `W_i` the line crosses squarely. Each
//!   run is cut by its `W_i` as at an end face.
//!
//! The pin builds both by its cliff overflow (`fillet_cliff_overflow`): the fillet runs on
//! past the vertex on the support faces' surfaces continued and is cut at the open end by the
//! end face's plane (`cut_fillet_at_open_end`, refused for an end face that is not planar).
//! scx keeps the cut and its planar-only rule and builds the cut where the corner is cut
//! ([`crate::geom`]'s cliff end), so these are classifier rules: the geometry and topology are
//! the plane cliff's. A round of the tangent cliff whose rail overflows `S` lands on the
//! overflow's own refusal (`BL16`), not here.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::{Bend, Corner, Plan};

/// The largest cosine between a cliff `W` and a direction lying in it (the touching chain's
/// tangent), and the largest sine between a square cliff's normal and the line it cuts.
const LIES: f64 = 1e-9;

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// The unit normal of a plane face; `None` for any other face.
fn plane(body: &Brep, f: FaceId) -> Option<Vec3> {
    body.face(f).and_then(|x| match x.surface() {
        Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        _ => None,
    })
}

fn concave(plan: &Plan, e: EdgeId) -> bool {
    crate::corner::planned_of(plan, e).map(crate::Planned::bend) == Some(Bend::Concave)
}

/// Whether a cliff join is a tangent cliff (the module docs): the blended edges one closed
/// edge or two linked ones, concave, sharing the face `L`, their other faces `S` (planes);
/// the corner's other edges two lines (or NURBS curves proved straight) between `S` and one
/// plane `W`, and for a closed edge
/// `L`'s seam; and the chain's direction at the vertex lying in `W`, from both sides.
pub(crate) fn tangent(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    tangent_cliff(body, plan, corner).is_some()
}

/// The cliff `W` of a tangent cliff ([`tangent`]); `None` where the join is none.
pub(crate) fn tangent_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> Option<FaceId> {
    let v = corner.vertex();
    let blended = corner.blended();
    if blended.iter().any(|&e| !concave(plan, e)) {
        return None;
    }
    // each blended edge's curve, interval and the approach of its end at `v`: a closed edge
    // gives both of its ends
    let mut ends = Vec::new();
    for &e in blended {
        let edge = body.edge(e)?;
        let ([s, t], EdgeShape::Curve { curve, interval }) = (edge.ends(), edge.shape()) else {
            return None;
        };
        if s == v {
            ends.push((curve.clone(), interval.min(), Approach::Above));
        }
        if t == v {
            ends.push((curve.clone(), interval.max(), Approach::Below));
        }
    }
    let seams = match blended {
        [_] if ends.len() == 2 => 1,
        [a, b] if a != b && ends.len() == 2 => 0,
        _ => return None,
    };
    // the faces the chain lies on: `L` shared by every blended edge, and `S` (one face, or
    // one per edge where the cliff's touch split it)
    let mut sides: Vec<FaceId> = Vec::new();
    let mut each = Vec::new();
    for &e in blended {
        let f = faces_on(body, e)?;
        if f.len() != 2 {
            return None;
        }
        sides.extend(&f);
        each.push(f);
    }
    if !each
        .iter()
        .flatten()
        .any(|f| each.iter().all(|fs| fs.contains(f)))
    {
        return None;
    }
    sides.sort_unstable();
    sides.dedup();
    // the two lines on S, each between S and the one cliff W; for a closed edge, L's seam
    let mut cliff = None;
    let (mut lines, mut seam) = (0, 0);
    let tol = body.resolution().approx().mm();
    for &o in corner.others() {
        let f = faces_on(body, o)?;
        // a line, or a NURBS curve proved to lie on one (an imported straight edge, as the
        // pin's rim of two planes is whatever curve it is written as)
        let line = matches!(
            body.edge(o).map(scx_brep::Edge::shape),
            Some(EdgeShape::Curve { curve, interval })
                if crate::flat::line_of(curve, *interval, tol).is_some()
        );
        match f[..] {
            [only] if sides.contains(&only) => seam += 1,
            [f0, f1] if line && (sides.contains(&f0) != sides.contains(&f1)) => {
                let (s, w) = if sides.contains(&f0) {
                    (f0, f1)
                } else {
                    (f1, f0)
                };
                if plane(body, s).is_none() || cliff.is_some_and(|c| c != w) {
                    return None;
                }
                cliff = Some(w);
                lines += 1;
            }
            _ => return None,
        }
    }
    let w = cliff?;
    if (lines, seam) != (2, seams) {
        return None;
    }
    let n = plane(body, w)?;
    ends.iter()
        .all(|(curve, t, side)| {
            curve
                .tangent_dir(*t, *side)
                .is_some_and(|d| Vec3::from(d).dot(n).abs() <= LIES)
        })
        .then_some(w)
}

/// Whether a cliff join is two square cliffs (the module docs): two linked concave lines
/// between planes, sharing no face; each line's two faces bounded at the vertex by one other
/// edge apiece, both onto one plane `W_i` that is not a face of either line and that the line
/// crosses squarely; and no other edge.
pub(crate) fn square(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| !concave(plan, e) || !crate::corner::plane_round(body, e))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    if fa.iter().any(|f| fb.contains(f)) {
        return false;
    }
    let mut used = 0;
    for (e, sides) in [(*a, &fa), (*b, &fb)] {
        // the other edges bounding this line's faces, each onto the one cliff
        let mut cliff = None;
        let mut bounded = Vec::new();
        for &o in others {
            let Some(f) = faces_on(body, o) else {
                return false;
            };
            let [f0, f1] = f[..] else {
                continue;
            };
            let w = match (sides.contains(&f0), sides.contains(&f1)) {
                (true, false) => f1,
                (false, true) => f0,
                (false, false) => continue,
                (true, true) => return false,
            };
            if fa.contains(&w) || fb.contains(&w) || cliff.is_some_and(|c| c != w) {
                return false;
            }
            cliff = Some(w);
            bounded.push(if w == f1 { f0 } else { f1 });
        }
        bounded.sort_unstable();
        bounded.dedup();
        let Some(w) = cliff else {
            return false;
        };
        if bounded.len() != 2 || bounded != *sides {
            return false;
        }
        used += 2;
        let Some(n) = plane(body, w) else {
            return false;
        };
        let Some(EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        }) = body.edge(e).map(|x| x.shape().clone())
        else {
            return false;
        };
        let Some(d) = line.direction().normalized() else {
            return false;
        };
        if Vec3::from(d).cross(n).length() > LIES {
            return false;
        }
    }
    used == others.len()
}
