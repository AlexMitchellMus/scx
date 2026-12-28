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
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section};
use scx_surface::{Contact, CurveSurfaceHit, Surface, intersect_curve};

use crate::TraceError;
use crate::leave::Candidate;

/// The share of the resolution a chord is cut with a curved wall at, so that what the cut leaves
/// open is small against the resolution the answer turns on.
const FINER: f64 = 1.0 / 65536.0;

/// The share of the resolution up to which the uncertainty of a place is rounding alone: a
/// strip of exactly the resolution stays (D190), so one that this little leaves open counts as it.
const EXACT: f64 = 1.0 / 1024.0;

/// What the chamfer's chord does at a wall ([`breaks_wall`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Wall {
    /// It goes through the wall the resolution or more from the edge.
    Broken,
    /// It is proved not to.
    Clear,
    /// Neither is proved.
    NotTold,
}

/// Whether the chord of `blend` from the foot `p` to the other foot `q` goes through the face
/// across `c`'s edge the resolution or more from that edge, where `p` stands within the
/// grazing rule's reach of it. Exactly the resolution is through (D190). The point met must lie on
/// the wall's own face: past a concave edge the chord rises off the wall and breaks nothing.
///
/// What is not known is kept apart from that limit: the feet to `bound` each, the edge to its
/// accuracy past the resolution, the cut's own tolerance and rounding. Where they
/// reach across the limit the answer is [`Wall::NotTold`], as it is where a wall cannot be cut.
///
/// A plane is cut in closed form. Any other wall is cut as it is, not by its tangent plane: at a
/// small radius the two part by more than the answer turns on.
///
/// [`Wall::Clear`] for any other section (module docs).
///
/// perf: one cut and an inversion a place met, for a held foot of a chamfer; none elsewhere.
///
/// # Errors
///
/// The budget's, the stop's, or an inversion's failure.
#[allow(clippy::too_many_arguments)]
pub(crate) fn breaks_wall(
    body: &Brep,
    blend: &Blend,
    c: &Candidate<'_>,
    feet: [Point3; 2],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Wall, TraceError> {
    if blend.section() != Section::Chord {
        return Ok(Wall::Clear);
    }
    chord_at(body, c, feet, bound, budget, stop)
}

/// [`breaks_wall`] of the chord from `p` to `q`.
fn chord_at(
    body: &Brep,
    c: &Candidate<'_>,
    [p, q]: [Point3; 2],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Wall, TraceError> {
    stop.check().map_err(|_| TraceError::Stopped)?;
    budget.charge(1)?;
    let limit = body.resolution().zone().mm();
    let (Some(wall), Some(over)) = (
        body.face(c.onto),
        Extent1d::new(c.interval[0], c.interval[1]),
    ) else {
        return Ok(Wall::NotTold);
    };
    let size = [p, q]
        .iter()
        .flat_map(|x| [x.x, x.y, x.z])
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let slop = 64.0 * f64::EPSILON * size;
    let (met, cut) = match wall.surface() {
        Surface::Plane(plane) => {
            let n = plane.normal(Point2::ORIGIN).as_vec();
            let (past, fall) = ((p - plane.frame().origin()).dot(n), (p - q).dot(n));
            let s = past / fall;
            // a chord on one side of the plane by more than its feet are known to meets it nowhere
            let off = bound + slop;
            let same = (past > off && past - fall > off) || (past < -off && past - fall < -off);
            if same {
                (Vec::new(), 0.0)
            } else if s.is_finite() {
                let point = p + (q - p) * s;
                let hit = CurveSurfaceHit::Point {
                    t: s,
                    uv: plane.invert(point, None).foot().at,
                    point,
                    contact: Contact::Crossing,
                };
                (vec![hit], 0.0)
            } else {
                return Ok(Wall::NotTold);
            }
        }
        s => {
            let Ok(chord) = Line::through(p, q) else {
                return Ok(Wall::NotTold);
            };
            let cut = FINER * limit;
            let (Some(se), Some(fine), Some(along)) = (
                wall.uv_box().and_then(|b| crate::closed::padded(&b)),
                Resolution::new(Length::from_mm(cut)),
                Extent1d::new(-(bound + cut) / (q - p).length(), 1.0),
            ) else {
                return Ok(Wall::NotTold);
            };
            match intersect_curve(&Curve::Line(chord), &along, s, &se, fine, budget, stop) {
                Ok(hits) => (hits, cut),
                Err(e) => return crate::closed::surface_err(e).map_or(Ok(Wall::NotTold), Err),
            }
        }
    };
    let mut told = Wall::Clear;
    for h in met {
        let CurveSurfaceHit::Point {
            point, contact, uv, ..
        } = h
        else {
            // the chord lies in the wall: it goes through nowhere that is told
            told = Wall::NotTold;
            continue;
        };
        budget.charge(1)?;
        let near = crate::foot::on_curve(c.curve.invert_within(point, Some(&over), budget, stop))?;
        let d = near.foot().distance;
        // the chord moves by no more than its feet do; what it meets, by that over the sine of
        // its angle to the wall
        let sine = wall
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map_or(0.0, |n| ((q - p).dot(n.as_vec()) / (q - p).length()).abs());
        let off = (bound + cut + slop) / sine + (c.accuracy - limit).max(0.0) + slop;
        if d + off < limit {
            continue;
        }
        // no angle at all (or NaN) is not told
        let far = d - off >= limit || off <= limit * EXACT;
        match crate::trace::side_told(wall, uv) {
            Some(UvSide::Outside) => {}
            Some(UvSide::Inside) if far && contact == Contact::Crossing => {
                return Ok(Wall::Broken);
            }
            _ => told = Wall::NotTold,
        }
    }
    Ok(told)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// A coarse resolution, so that a wall of radius 1 is one of a hundred resolutions.
    const T: f64 = 1e-2;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// A body whose flat top (`z = 0`) ends at the edge `x = 0`, the wall below it a plane, or a
    /// cylinder of radius 1 about y that falls away under the edge (`bend` 1) or swells out
    /// from it (`bend` -1).
    fn walled(bend: i32, cx: &mut Cx<'_>) -> Brep {
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, -2.0, z), Vec3::Z, Vec3::X).unwrap();
        let round = |x: f64, cx: &mut Cx<'_>| {
            let axis = Frame::new(Point3::new(x, -2.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            scx_make::cylinder(&axis, mm(1.0), mm(4.0), cx)
                .unwrap()
                .body
        };
        let (keep, tool) = match bend {
            0 => {
                return scx_make::block(&at(-3.0, -0.5), [3.0, 4.0, 0.5].map(mm), cx)
                    .unwrap()
                    .body;
            }
            1 => (
                round(-1.0, cx),
                scx_make::block(&at(-3.0, 0.0), [4.0, 4.0, 2.0].map(mm), cx)
                    .unwrap()
                    .body,
            ),
            _ => (
                scx_make::block(&at(-3.0, -0.5), [3.5, 4.0, 0.5].map(mm), cx)
                    .unwrap()
                    .body,
                round(1.0, cx),
            ),
        };
        boolean(&keep, &tool, BooleanOp::Subtract, cx).unwrap().body
    }

    /// The straight chord that meets the wall's tangent plane `down` resolutions below the edge.
    fn asked(
        bend: i32,
        down: f64,
        bound: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wall, TraceError> {
        let doc = Document::with_resolution(Resolution::new(mm(T)).unwrap());
        let (settings, mut scratch, own) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &own, &NoTrace);
        let body = walled(bend, &mut cx);
        let on_edge = |c: &Candidate<'_>| {
            let e = c
                .curve
                .invert_within(Point3::ORIGIN, None, &mut Budget::unlimited(), &own);
            e.unwrap().foot().distance < 1e-9
        };
        let (top, k) = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .find_map(|f| {
                let flat = f.bounding_box()?;
                let all = crate::leave::candidates_of(&body, None, f.id()).ok()?;
                let k = all.iter().position(on_edge)?;
                (flat.max().z - flat.min().z < 0.1 && flat.min().z > -0.1).then_some((f.id(), k))
            })
            .expect("the top and its edge");
        let c = &crate::leave::candidates_of(&body, None, top).unwrap()[k];
        let at = |h: f64| Point3::new(0.2 * (down - h) * T, 0.0, -h * T);
        chord_at(&body, c, [at(0.0), at(5.0)], bound, budget, stop)
    }

    fn told(bend: i32, down: f64, bound: f64) -> Wall {
        asked(bend, down, bound, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// Exactly the resolution is a break (D190), and what is under it by a two-thousandth is none.
    #[test]
    fn a_flat_wall_is_broken_from_the_resolution_on() {
        for (down, want) in [
            (0.5, Wall::Clear),
            (0.9995, Wall::Clear),
            (1.0, Wall::Broken),
            (1.0005, Wall::Broken),
            (3.0, Wall::Broken),
            (-0.5, Wall::Clear),
        ] {
            assert_eq!(told(0, down, 0.0), want, "{down}");
        }
    }

    /// At 100 resolutions' radius a wall falling away is met 1.0242 below the edge where its
    /// tangent plane is met 0.998 below, and one swelling out 0.985 where the plane is met 1.01.
    #[test]
    fn a_bent_wall_is_cut_as_it_is_and_not_by_its_tangent_plane() {
        assert_eq!(told(1, 0.998, 0.0), Wall::Broken);
        assert_eq!(told(1, 0.95, 0.0), Wall::Clear);
        assert_eq!(told(-1, 1.01, 0.0), Wall::Clear);
        assert_eq!(told(-1, 1.05, 0.0), Wall::Broken);
        assert_eq!(told(0, 0.998, 0.0), Wall::Clear);
        assert_eq!(told(0, 1.01, 0.0), Wall::Broken);
    }

    /// Feet not known well enough neither grant a hold nor hide a break.
    #[test]
    fn what_the_feet_leave_open_is_not_told() {
        let bound = 0.02 * T;
        for bend in [-1, 0, 1] {
            assert_eq!(told(bend, 1.0, bound), Wall::NotTold, "{bend}");
            assert_eq!(told(bend, 0.5, bound), Wall::Clear, "{bend}");
            assert_eq!(told(bend, 1.5, bound), Wall::Broken, "{bend}");
        }
    }

    #[test]
    fn the_wall_test_is_paid_and_polled() {
        for bend in [0, 1] {
            let none = asked(bend, 1.5, 0.0, &mut Budget::new(0), &Stop::new());
            assert!(matches!(none, Err(TraceError::Exhausted(_))), "{none:?}");
            let stop = Stop::new();
            stop.set();
            let none = asked(bend, 1.5, 0.0, &mut Budget::unlimited(), &stop);
            assert!(matches!(none, Err(TraceError::Stopped)), "{none:?}");
        }
    }
}
