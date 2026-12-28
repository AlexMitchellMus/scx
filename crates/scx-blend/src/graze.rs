// Written for solidcorex. Apache-2.0.
//! Where a chamfer whose rail stands just past an edge of its face breaks through the wall
//! beyond that edge (row PF11295).
//!
//! The grazing rule (row `PF2434`) holds a foot on its face while it is within the tolerance
//! of the face's boundary, so a rail that dips that little across an edge runs on as if it
//! stayed. That is right while the blend's sheet then meets the wall across the edge within
//! the tolerance of the edge too: the strip left out is thinner than the resolution. A round
//! always does, as its section leaves the foot along the face and is below the wall's edge
//! within the foot's own overhang. A chamfer's chord does not: at an angle `a` to the wall it
//! meets it `d / tan(a)` below the edge for an overhang `d`. The chamfer of a deep ball
//! pocket's rim runs 9 degrees off the wall beside it, and a rail `1e-5` past the wall leaves a
//! notch `6.3e-5` deep and `0.012` long: held, the chamfer crossed the wall there.

use scx_brep::{Brep, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section};

use crate::TraceError;
use crate::leave::Candidate;

/// How far under the tolerance a strip counts as thinner than it, as a share. One of exactly the
/// resolution stays (D190), so its notch is cut; read as thinner by rounding alone, the crossing
/// left standing would lie where the full check cannot tell it from its allowance.
const EXACT: f64 = 1e-3;

/// Whether the chord of `blend` from the foot `p` to the other foot `q` goes through the face
/// across `c`'s edge farther than the resolution (and `slack`, the edge's accuracy and the
/// rail's) from that edge, where `p` stands past the edge within the
/// grazing rule's reach of its point `on_edge`. The wall is read by its tangent plane at
/// `on_edge`: over the few resolutions the answer turns on, a curved wall strays from it by the
/// square of that over its radius. The point met must lie on the wall's face: past a concave
/// edge the chord rises off the wall and breaks nothing.
///
/// `false` for any other section (module docs), and where the wall has no normal there or the
/// chord does not come back to it.
///
/// perf: two inversions for a held foot of a chamfer, none elsewhere.
///
/// # Errors
///
/// An inversion's: the budget's, the stop's, or its failure.
#[allow(clippy::too_many_arguments)]
pub(crate) fn breaks_wall(
    body: &Brep,
    blend: &Blend,
    c: &Candidate<'_>,
    [p, q]: [Point3; 2],
    on_edge: Point3,
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    if blend.section() != Section::Chord {
        return Ok(false);
    }
    let (Some(wall), Some(over)) = (
        body.face(c.onto),
        Extent1d::new(c.interval[0], c.interval[1]),
    ) else {
        return Ok(false);
    };
    let surface = wall.surface();
    budget.charge(1)?;
    let foot = crate::foot::on_surface(surface.invert(on_edge, None, None, budget, stop))?;
    let Some(n) = foot.and_then(|i| surface.normal(i.foot().at, [Approach::Above; 2])) else {
        return Ok(false);
    };
    let n = n.as_vec();
    let (past, fall) = ((p - on_edge).dot(n), (p - q).dot(n));
    let s = past / fall;
    if !(s > 0.0 && s < 1.0) {
        return Ok(false);
    }
    let within = body.resolution().zone().mm() * (1.0 - EXACT) + slack;
    let met = p + (q - p) * s;
    // `p` is within the tolerance of the edge, so most chords are done here
    if !(met.distance(on_edge) > within) {
        return Ok(false);
    }
    budget.charge(1)?;
    let near = crate::foot::on_curve(c.curve.invert_within(met, Some(&over), budget, stop))?;
    if !(near.foot().distance > within) {
        return Ok(false);
    }
    let foot = crate::foot::on_surface(surface.invert(met, None, None, budget, stop))?;
    Ok(foot
        .and_then(|i| crate::trace::side_told(wall, i.foot().at))
        .is_some_and(|side| side == UvSide::Inside))
}
