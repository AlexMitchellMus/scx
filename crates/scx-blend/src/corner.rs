// Written for solidcorex. Apache-2.0.
//! Corners (row `BL9`; research 80 §5.6, R11-R17): [`classify`] routes every planned corner
//! to the builder that takes it, [`setbacks`] gives the setback distances along each round
//! at a corner in closed form, and the corner solves (crate-private) trim the rounds at a
//! mitre or a ball and give the ribs and faces they meet on.
//!
//! **Routes.** [`classify`] is total: an exhaustive match on the plan's [`CornerKind`], with
//! no arm that refuses. A corner is [`CornerRoute::Built`] where this row builds it: an end
//! cut by one end face at a vertex of three edges, a plain join, a turn of two equal plane
//! rounds meeting on one sharp edge (a mitre: the two cylinders meet on their bisector plane,
//! in one ellipse), and three equal plane rounds of one convexity meeting at a vertex of
//! three edges (a ball: the sphere of the same radius about the point the three axes meet,
//! the zero-setback case; or, where two equal rounds `r` meet a larger round `R >= 2 r`
//! square to both, a suitcase corner: the torus the small ball sweeps about the large round's
//! axis, row `BL13`), and a corner where rounds of both convexities meet, built in two
//! passes, the concave rounds first and the convex ones on that body (row `BL11`: each
//! pass's corners are of one convexity, and the convex round ends on the fillet's tangent
//! line, an end or a smooth end the passes build in closed form). A corner the vertex blend
//! fills (row `BL14d`) is [`CornerRoute::ViaSetback`], with why it cannot take a closed form
//! ([`SetbackWhy`]). A corner another row builds without a setback is
//! [`CornerRoute::Unsupported`] with that row (`BL10`: ends that run out, and smooth ends
//! other than the plane round along a line, whose plane cap is built here; `BL12`: a cliff
//! other than two concave rounds run on onto plane cliffs meeting on a
//! line in their shared support, which is built here;
//! `BL15`: a chord's or a chamfer's mitre or facet). A corner where a
//! round sized by a law or a chord width ([`SetbackWhy::SizeNotRadius`]) or a Smooth or Conic
//! round ([`SetbackWhy::Section`]) meets is the vertex blend's: a law's rail tilts by its
//! slope and its surface is the net's, so no sphere or bisector plane meets it tangentially
//! (research 80 `BL17c`).
//!
//! **Setbacks.** For a corner of plane rounds on line edges, each round's rail lies
//! `r cot(φ/2)` into each face (`φ` the wedge the round sits in). On a face between round `i`
//! and edge `j` (a round or a sharp edge, whose rail is zero) at angle `θ`, the least
//! distance along `i` at which `i`'s section clears `j`'s rail is
//! `(rail_j + rail_i cos θ) / sin θ`; the default is `max(1.5 r, least + r/4)`, the
//! distances measured on the app's three-edge corners (research 80, `BL21`). An asked
//! [`SetBack`] overrides the default and is refused below the least.
//!
//! Any size the trace takes has rails at the wedge (`BL17c`): a ball's `r cot(φ/2)` (any
//! section of radius `r`), a chord width's `w / 2 sin(φ/2)`, a chamfer's own setbacks per
//! face. A linear law's rail is a straight line `ρ(x) = α + β x` in each face, and the rails
//! of `i` and `j` meet where `x (sin θ - β_i cos θ - β_j cos θ - β_i β_j sin θ) =
//! α_j + α_i cos θ + β_j α_i sin θ`, closed form; rails that run apart never clear
//! ([`SetbackError::NeverClears`]), and a law that is not linear has no straight rail
//! ([`SetbackError::LawNotLinear`]). The default's `r` is the round's radius at the vertex.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, ShellId, VertexId};
use scx_curve::{Circle, Curve, Curve2, Ellipse};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{ExactRound, Measure, NetFit, Section};
use scx_surface::{PcurveError, Plane, Sphere, Surface, pcurve_of};

use crate::size::{Size, SizeError};
use crate::{
    Bend, BlendAsk, BlendFace, Corner, CornerKind, EndKind, FaceEnd, FaceRail, JoinKind, Plan, Rib,
};

/// How a turn of two rounds is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnKind {
    /// The two rounds meet on their bisector plane; two chords or chamfers, on the line their
    /// planes meet in (row `BL15`).
    Mitre,
}

/// How three chords or chamfers meeting at a corner are built (row `BL15`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChamferCorner {
    /// Each chamfer's plane runs on until it meets the other two, at one apex.
    #[default]
    Mitre,
    /// The plane through the three points where the chamfers' rails cross on the supports:
    /// a triangle at the corner, each chamfer ending on one straight edge of it.
    Facet,
}

/// The event a corner is, as its builder names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerEvent {
    /// One chain ends.
    End(EndKind),
    /// Two faces of one chain, or two chains running on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity turn at a vertex with one sharp edge.
    Turn(TurnKind),
    /// Three rounds of one convexity meet at a ball: three equal rounds on a sphere, or two
    /// equal rounds and a larger one square to both on a torus (a suitcase corner, row
    /// `BL13`). The one builder reads which from the rounds' radii.
    Ball,
    /// Rounds of both convexities meet: built concave first (row `BL11`).
    Mixed,
    /// Three chords or chamfers meet on the plane through their rails' crossings
    /// ([`ChamferCorner::Facet`], row `BL15`).
    Facet,
    /// Three chords or chamfers run on to the point their planes meet in
    /// ([`ChamferCorner::Mitre`]).
    Apex,
    /// Rounds meet where no closed form takes them: the vertex blend's.
    Setback,
}

/// Why a corner goes to the vertex blend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackWhy {
    /// The rounds are of different sizes.
    UnequalSizes,
    /// A round is not between two planes along a line.
    NotPlanar,
    /// The vertex has more edges than the closed form takes.
    Crowded,
    /// A setback was asked at the corner ([`BlendOptions::setbacks`]).
    AskedSetback,
    /// Rounds of both convexities meet.
    MixedConvexity,
    /// The end face does not cut both rails: the round's end needs a cap.
    CapNeedsFill,
    /// A round's size is not one radius: a chord width, or a law varying along the edge
    /// (research 80 `BL17c`). Its rail tilts or its radius follows the wedge, so neither the
    /// sphere nor the mitre's bisector plane meets it tangentially.
    SizeNotRadius,
    /// A round's section is not a circle (Smooth or Conic): its surface is the net's, with
    /// no closed form for a sphere or a plane to meet (research 80 `BL17c`); or a chord or
    /// chamfer meets a round, whose ball no plane face meets tangentially (row `BL15`).
    Section,
    /// Two equal rounds `r` meet a larger round `R` square to both, but `R < 2 r`: the torus
    /// the small ball sweeps about the large round's axis would be a spindle torus, whose
    /// tube crosses the axis (row `BL13`).
    SpindleTorus,
}

/// What the vertex blend falls back on where it refuses a corner.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fallback {
    /// Round the concave edges first, then the convex ones on the result: each pass's
    /// corners are of one convexity.
    ConcaveFirst {
        /// The concave rounds, first.
        concave: Vec<EdgeId>,
        /// The convex rounds, after.
        convex: Vec<EdgeId>,
    },
}

/// Which builder takes a corner ([`classify`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CornerRoute {
    /// [`blend`](crate::blend) builds it, in closed form.
    Built(CornerEvent),
    /// The vertex blend fills it (row `BL14d`), from the setbacks ([`setbacks`]).
    ViaSetback {
        /// The event.
        event: CornerEvent,
        /// Why no closed form takes it.
        why: SetbackWhy,
        /// What the fill falls back on where it refuses the corner.
        fallback: Option<Fallback>,
    },
    /// Another row builds it, without a setback.
    Unsupported {
        /// The event.
        event: CornerEvent,
        /// The row that builds it.
        row: &'static str,
    },
}

/// A setback asked along one round.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SetBack {
    /// The round's edge.
    pub edge: EdgeId,
    /// The corner it is asked at; `None` for both ends.
    pub vertex: Option<VertexId>,
    /// The distance from the vertex along the edge.
    pub distance: Length,
}

/// The choices [`blend_with`](crate::blend_with) takes besides the asks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlendOptions {
    /// Setbacks asked along single rounds, overriding the default at their corners. A corner
    /// with one goes to the vertex blend.
    pub setbacks: Vec<SetBack>,
    /// What a net face's spans may spend (row BL26): exact, reduce or taper, the caller's
    /// choice, with no retry. An exact round (a cylinder or a torus) has no net and is
    /// the same under every fit. A Gⁿ section asked with reduce or taper answers
    /// [`GeomError::Net`](crate::GeomError::Net) naming
    /// [`NetError::ContactNeedsExact`](scx_surface::blend::NetError::ContactNeedsExact).
    pub fit: NetFit,
    /// How three chords or chamfers meet at a corner (row `BL15`).
    pub chamfer_corner: ChamferCorner,
    /// What a G2 corner does beside a curved face, where its fill can only be G1 (row
    /// `BL14c`; 04, 11-27 and 11-29).
    pub continuity: ContinuityDemand,
}

/// What a corner whose rounds ask G2 does where its fill cannot be: beside a face that is not
/// a plane (research 61 F11, 04 11-27). The fill's continuity is never asserted, only
/// recorded ([`FillContinuity`](crate::FillContinuity)).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum ContinuityDemand {
    /// Build the fill G1, record it and warn
    /// ([`FillContinuity::G1Beside`](crate::FillContinuity::G1Beside)): the default.
    #[default]
    AcceptG1Fill,
    /// Refuse the corner ([`FillError::BelowG2`](crate::FillError::BelowG2)).
    RefuseBelowG2,
}

impl BlendOptions {
    pub(crate) fn asked(&self, edge: EdgeId, v: VertexId) -> Option<Length> {
        self.setbacks
            .iter()
            .find(|s| s.edge == edge && s.vertex.is_none_or(|x| x == v))
            .map(|s| s.distance)
    }
}

/// Routes `corner` of `plan` (planned from `asks` on `body`) to the builder that takes it.
/// Total: every corner gets a route, read from the plan and the body.
#[must_use]
pub fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let via = |event, why| CornerRoute::ViaSetback {
        event,
        why,
        fallback: None,
    };
    // equal rounds, or a ball's suitcase (only read where the sizes differ)
    let sizes = |event: CornerEvent| {
        if equal_sizes(plan, asks, blended) {
            Ok(())
        } else if event == CornerEvent::Ball {
            suitcase(body, plan, asks, corner).map(|_| ())
        } else {
            Err(SetbackWhy::UnequalSizes)
        }
    };
    // the closed forms' conditions, in the order they are refused
    let closed = |event: CornerEvent, sharp: usize| {
        let ask = |e: EdgeId| ask_of(plan, asks, e);
        let chords = blended
            .iter()
            .filter(|&&e| ask(e).is_some_and(|a| a.section == Section::Chord))
            .count();
        if chords > 0 && chords == blended.len() {
            // chords and chamfers alone: plane faces, a corner of their own
            chord_corner(body, plan, asks, corner, opts)
        } else if chords > 0 {
            // a chord meeting rounds: no sphere or bisector plane meets both tangentially
            via(event, SetbackWhy::Section)
        } else if blended
            .iter()
            .any(|&e| ask(e).is_some_and(|a| a.size.radius().is_none()))
        {
            via(event, SetbackWhy::SizeNotRadius)
        } else if !blended.iter().all(|&e| ball_round(plan, asks, e)) {
            via(event, SetbackWhy::Section)
        } else if blended.iter().any(|&e| opts.asked(e, v).is_some()) {
            via(event, SetbackWhy::AskedSetback)
        } else if let Err(why) = sizes(event) {
            via(event, why)
        } else if !blended.iter().all(|&e| plane_round(body, e)) {
            via(event, SetbackWhy::NotPlanar)
        } else if corner.others().len() != sharp {
            via(event, SetbackWhy::Crowded)
        } else {
            CornerRoute::Built(event)
        }
    };
    match corner.kind() {
        CornerKind::End(EndKind::OnEndFace) => {
            let event = CornerEvent::End(EndKind::OnEndFace);
            if corner.others().len() == 2 {
                CornerRoute::Built(event)
            } else {
                via(event, SetbackWhy::Crowded)
            }
        }
        CornerKind::End(kind @ EndKind::AtSmooth { .. }) => {
            let event = CornerEvent::End(kind);
            match blended {
                [e] if ball_round(plan, asks, *e)
                    && plane_round(body, *e)
                    && cap(body, plan, v, *e).is_some() =>
                {
                    CornerRoute::Built(event)
                }
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        CornerKind::End(kind @ EndKind::RunsOut) => CornerRoute::Unsupported {
            event: CornerEvent::End(kind),
            row: "BL10",
        },
        CornerKind::Join(JoinKind::Plain) => CornerRoute::Built(CornerEvent::Join(JoinKind::Plain)),
        CornerKind::Join(JoinKind::Unequal) => via(
            CornerEvent::Join(JoinKind::Unequal),
            SetbackWhy::UnequalSizes,
        ),
        CornerKind::Join(JoinKind::Cliff) => {
            let event = CornerEvent::Join(JoinKind::Cliff);
            // two equal ball rounds between planes along lines, else the row's (no setback:
            // a cliff is no corner of rounds)
            let rounds = blended
                .iter()
                .all(|&e| ball_round(plan, asks, e) && plane_round(body, e));
            if rounds && equal_sizes(plan, asks, blended) && plane_cliff(body, plan, corner) {
                CornerRoute::Built(event)
            } else {
                CornerRoute::Unsupported { event, row: "BL12" }
            }
        }
        CornerKind::Turn => closed(CornerEvent::Turn(TurnKind::Mitre), 1),
        CornerKind::Meet { bend: Some(_) } if blended.len() == 3 => closed(CornerEvent::Ball, 0),
        CornerKind::Meet { bend: Some(_) } if all_chords(plan, asks, blended) => {
            chord_corner(body, plan, asks, corner, opts)
        }
        CornerKind::Meet { bend: Some(_) } => via(CornerEvent::Setback, SetbackWhy::Crowded),
        // concave rounds first, then the convex ones on that body (row BL11)
        CornerKind::Mixed | CornerKind::Meet { bend: None } => {
            CornerRoute::Built(CornerEvent::Mixed)
        }
    }
}

/// Whether every edge at the corner is blended by a chord or a chamfer.
fn all_chords(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    !blended.is_empty()
        && blended
            .iter()
            .all(|&e| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord))
}

/// Routes a corner where chords and chamfers alone meet (row `BL15`). Each is a plane face
/// between plane supports along a line edge, so the corner is a polyhedron's: two at a turn
/// mitre on the line their planes meet in, where both rails beside the sharp edge reach it at
/// one point ([`chord_turn_closes`]); three at a vertex of three edges take the facet through
/// their rails' crossings ([`ChamferCorner::Facet`]) or run on to their apex. The rest (a
/// turn whose rails reach the sharp edge apart, a law's ruled chord, curved supports, four or
/// more chamfers, a crowded vertex, the apex) are row `BL22`'s generalised chamfer, or the
/// vertex blend's where a setback is asked.
fn chord_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let (event, sharp) = match (corner.kind(), blended.len()) {
        (CornerKind::Turn, _) => (CornerEvent::Turn(TurnKind::Mitre), 1),
        (CornerKind::Meet { .. }, 3) => match opts.chamfer_corner {
            ChamferCorner::Facet => (CornerEvent::Facet, 0),
            ChamferCorner::Mitre => (CornerEvent::Apex, 0),
        },
        _ => (CornerEvent::Setback, 0),
    };
    let later = CornerRoute::Unsupported { event, row: "BL22" };
    let law = blended
        .iter()
        .any(|&e| ask_of(plan, asks, e).is_none_or(|a| matches!(a.size, Size::Law(_))));
    if blended.iter().any(|&e| opts.asked(e, v).is_some()) {
        CornerRoute::ViaSetback {
            event,
            why: SetbackWhy::AskedSetback,
            fallback: None,
        }
    } else if event == CornerEvent::Setback
        || law
        || !blended.iter().all(|&e| plane_round(body, e))
        || corner.others().len() != sharp
    {
        later
    } else if event == CornerEvent::Apex {
        // each chamfer would end on two ribs, to the apex from its two neighbours' rails
        CornerRoute::Unsupported { event, row: "BL15" }
    } else if sharp == 1 && !chord_turn_closes(body, plan, asks, corner) {
        later
    } else if event == CornerEvent::Facet && facet_crossings(body, plan, asks, corner).is_none() {
        // a chamfer as deep as its neighbours together: the facet lies along it, or beyond
        later
    } else {
        CornerRoute::Built(event)
    }
}

/// Whether two chords at a turn mitre: on each face beside the sharp edge, the chord's rail
/// `d` back from its edge, at angle `θ` to the sharp edge, reaches it `d / sin θ` from the
/// vertex; the mitre closes where both reach it at one point (to the body's resolution).
fn chord_turn_closes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let Ok((us, beside_s)) = away(body, *s, v) else {
        return false;
    };
    let reach = |e: EdgeId| -> Option<f64> {
        let (ue, faces) = away(body, e, v).ok()?;
        let side = faces.into_iter().find(|f| beside_s.contains(f))?;
        let rails = rails_at(body, plan, asks, corner.blended(), e, v).ok()?;
        let [d, _] = rails.on(side)?;
        let sin = ue.cross(us).length();
        (sin > 1e-9).then(|| d / sin)
    };
    let (Some(ra), Some(rb)) = (reach(*a), reach(*b)) else {
        return false;
    };
    (ra - rb).abs() <= body.resolution().approx().mm()
}

/// The three points where the chords' rails at `corner` cross, one per support, where the
/// facet through them crosses each chord: every chord's edge runs through the facet's plane
/// to the same side, so each chord ends on a proper side of the triangle. `None` where the
/// facet lies along a chord or tilts past it (one chamfer as deep as its two neighbours
/// together, on a cube corner).
fn facet_crossings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<[Point3; 3]> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(3);
    let mut dirs = Vec::with_capacity(3);
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push(a);
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        for face in faces {
            if cross.iter().any(|(f, _)| *f == face) {
                continue;
            }
            let j = beside(body, face, e, v).ok()?;
            let (b, _) = away(body, j, v).ok()?;
            let theirs = rails_at(body, plan, asks, blended, j, v).ok()?;
            let ([di, _], [dj, _]) = (mine.on(face)?, theirs.on(face)?);
            let (cos, sin) = (a.dot(b), a.cross(b).length());
            if !(sin > 1e-9) {
                return None;
            }
            let w = (b - a * cos).normalized()?.as_vec();
            cross.push((face, at + a * ((dj + di * cos) / sin) + w * di));
        }
    }
    let [(_, x0), (_, x1), (_, x2)] = cross.as_slice() else {
        return None;
    };
    let n = (*x1 - *x0).cross(*x2 - *x0).normalized()?.as_vec();
    let ups: Vec<f64> = dirs.iter().map(|d| d.dot(n)).collect();
    let one_side = ups.iter().all(|u| *u > 1e-9) || ups.iter().all(|u| *u < -1e-9);
    one_side.then_some([*x0, *x1, *x2])
}

/// The planned chain holding `e`.
fn planned_of(plan: &Plan, e: EdgeId) -> Option<&crate::Planned> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
}

fn bend_of(plan: &Plan, e: EdgeId) -> Option<Bend> {
    planned_of(plan, e).map(crate::Planned::bend)
}

/// The ask that blends `e`.
pub(crate) fn ask_of<'a>(plan: &Plan, asks: &'a [BlendAsk], e: EdgeId) -> Option<&'a BlendAsk> {
    planned_of(plan, e).and_then(|c| asks.get(c.ask()))
}

/// The ball's radius of the ask that blends `e`; `None` for a size that is not a ball's.
fn size_of(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> Option<Length> {
    ask_of(plan, asks, e).and_then(|a| a.size.radius())
}

/// Whether `e` is blended by a ball's circular round, the only one the closed corners take.
fn ball_round(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    planned_of(plan, e)
        .and_then(|c| asks.get(c.ask()))
        .is_some_and(|a| a.section == Section::Circle && a.size.radius().is_some())
}

/// Whether every round at the corner has one size (to a part in 10^12).
fn equal_sizes(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    let sizes: Option<Vec<f64>> = blended
        .iter()
        .map(|&e| size_of(plan, asks, e).map(Length::mm))
        .collect();
    sizes.is_some_and(|s| {
        s.windows(2)
            .all(|w| matches!(w, [a, b] if (a - b).abs() <= 1e-12 * a.abs().max(b.abs())))
    })
}

/// A suitcase corner at `corner` (row `BL13`): three convex plane rounds on line edges, two
/// of one radius `r` and the third, the returned edge, of radius `R >= 2 r` square to both.
/// The torus the small ball sweeps about the large round's axis meets all three: its outer
/// equator is the large round's section, its meridians the small rounds' sections, and its
/// top circle lies on the small rounds' shared face. `R = 2 r` is the horn torus.
///
/// # Errors
///
/// [`SetbackWhy::SpindleTorus`] where `r < R < 2 r`; [`SetbackWhy::UnequalSizes`] for any
/// other unequal corner (no pair of equal radii, the odd one smaller, a round not a plane
/// round along a line, an edge not square to the others, or concave rounds).
fn suitcase(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<EdgeId, SetbackWhy> {
    let no = SetbackWhy::UnequalSizes;
    let v = corner.vertex();
    let [a, b, c] = *corner.blended() else {
        return Err(no);
    };
    if corner.kind()
        != (CornerKind::Meet {
            bend: Some(Bend::Convex),
        })
    {
        return Err(no);
    }
    let size = |e| size_of(plan, asks, e).map(Length::mm).ok_or(no);
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (sa, sb, sc) = (size(a)?, size(b)?, size(c)?);
    let (big, small, big_r, r) = if same(sa, sb) {
        (c, [a, b], sc, sa)
    } else if same(sa, sc) {
        (b, [a, c], sb, sa)
    } else if same(sb, sc) {
        (a, [b, c], sa, sb)
    } else {
        return Err(no);
    };
    if !(big_r > r) || ![a, b, c].iter().all(|&e| plane_round(body, e)) {
        return Err(no);
    }
    let dir = |e| away(body, e, v).map(|(d, _)| d).map_err(|_| no);
    let ub = dir(big)?;
    for e in small {
        if !(dir(e)?.dot(ub).abs() <= SQUARE) {
            return Err(no);
        }
    }
    if !(big_r >= 2.0 * r) && !same(big_r, 2.0 * r) {
        return Err(SetbackWhy::SpindleTorus);
    }
    Ok(big)
}

/// The cosine below which a suitcase's small edges are square to its large one.
const SQUARE: f64 = 1e-9;

/// One side of a cap at a smooth vertex ([`cap_spokes`]): the support `face`, the rail's
/// foot on it at the vertex, and its edge `next` at the vertex besides the round's, which
/// either leans away from the round (the spoke is a new line on `face` from the foot to the
/// vertex) or runs from the vertex through the foot (`split`: the edge is split at the foot,
/// and its piece to the vertex is the spoke, between the cap and its other face).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Spoke {
    pub(crate) face: FaceId,
    pub(crate) foot: Point3,
    pub(crate) next: EdgeId,
    pub(crate) split: bool,
}

/// The least cosine between the edge's direction out through a smooth vertex and a next
/// edge that leans away from the round there (a next edge square to it lies in the cap
/// plane, and is a spoke or crosses the round).
const LEAN: f64 = 1e-9;

/// The largest cosine between a plane cliff's apex line and its shared support's normal
/// (the line lies in the support).
const APEX: f64 = 1e-9;

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), read off the
/// body before anything is written.
#[derive(Debug, Clone)]
pub(crate) struct Cap {
    pub(crate) vertex: VertexId,
    pub(crate) point: Point3,
    /// The spokes, in the run's support order.
    pub(crate) spokes: [Spoke; 2],
    /// The plane through the vertex square to the edge, its normal out of the solid.
    pub(crate) plane: Surface,
    /// Its sides: support 0's, turned where support 0's front is the solid's.
    pub(crate) sides: [ShellId; 2],
}

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), its spokes in
/// the run's support order; `None` where no plane cap closes it: a support with
/// no one edge at `v` besides `e`, or one whose edge leans over the round (the cap would cut
/// it: a held cap, research 80 `BL10` Open), or runs through the foot but is no line or ends
/// short of it.
pub(crate) fn cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let run = planned_of(plan, e)?
        .trace()?
        .runs()
        .iter()
        .find(|r| r.edge() == e)?;
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at_start = edge.start().id() == v;
    let (t, side, sign) = if at_start {
        (interval.min(), Approach::Above, -1.0)
    } else {
        (interval.max(), Approach::Below, 1.0)
    };
    // the edge's direction out through the vertex
    let out = Vec3::from(curve.tangent_dir(t, side)?) * sign;
    let point = body.vertex(v)?.point();
    let others: Vec<EdgeId> = body
        .vertex(v)?
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    let mut spokes = Vec::with_capacity(2);
    for (s, face) in run.blend().supports().iter().zip(run.faces()) {
        let foot = s.surface().point(s.rail().point(t));
        let w = foot - point;
        let d = w.length();
        let on: Vec<EdgeId> = others
            .iter()
            .copied()
            .filter(|&x| {
                body.edge(x)
                    .is_some_and(|g| g.fins().any(|f| f.face == face))
            })
            .collect();
        let [next] = on.as_slice() else {
            return None;
        };
        let g = body.edge(*next)?;
        let EdgeShape::Curve {
            curve: nc,
            interval: ni,
        } = g.shape()
        else {
            return None;
        };
        let (nt, nside, nsign) = if g.start().id() == v {
            (ni.min(), Approach::Above, 1.0)
        } else {
            (ni.max(), Approach::Below, -1.0)
        };
        let tau = Vec3::from(nc.tangent_dir(nt, nside)?) * nsign;
        let lean = tau.dot(out);
        // along the spoke: the edge's line holds the foot, and reaches past it
        let along = matches!(nc, Curve::Line(_))
            && tau.dot(w) > 0.0
            && (tau.cross(w)).length() <= tol
            && (g.start().point() - g.end().point()).length() > d + tol;
        let split = if along {
            true
        } else if lean > LEAN {
            false
        } else {
            return None;
        };
        spokes.push(Spoke {
            face,
            foot,
            next: *next,
            split,
        });
    }
    let spokes: [Spoke; 2] = spokes.try_into().ok()?;
    // the solid lies beyond the cap where the round cuts material away (convex), before it
    // where the round fills (concave)
    let normal = match bend_of(plan, e) {
        Some(Bend::Concave) => out,
        _ => -out,
    };
    let frame = Frame::new(point, normal, spokes[0].foot - point)?;
    let f0 = body.face(spokes[0].face)?;
    let [front, back] = f0.record().sides;
    let sides = if f0.shell(FaceSide::Front).region().is_solid() {
        [back, front]
    } else {
        [front, back]
    };
    Some(Cap {
        vertex: v,
        point,
        spokes,
        plane: Surface::Plane(Plane::new(frame)),
        sides,
    })
}

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// Whether a cliff join is the plane cliff this row builds (row `BL12`): two concave rounds
/// sharing one support `S`, each other support `L_i` pinched at the vertex by one plane cliff
/// face `W_i` (the corner's edge between `L_i` and `W_i`), the two cliffs meeting on the
/// corner's third edge, a line in `S`'s plane. Each round runs on onto its cliff and is cut
/// by it; the cuts meet on `S`'s rail where the line, run on, crosses it. The rounds' own
/// conditions (equal ball radii, planes along lines) are checked by [`classify`].
fn plane_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others @ [_, _, _]) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| bend_of(plan, e) != Some(Bend::Concave))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    let ([a0, a1], [b0, b1]) = (fa.as_slice(), fb.as_slice()) else {
        return false;
    };
    let shared: Vec<FaceId> = fa.iter().filter(|f| fb.contains(f)).copied().collect();
    let [s] = shared[..] else {
        return false;
    };
    let la = if *a0 == s { *a1 } else { *a0 };
    let lb = if *b0 == s { *b1 } else { *b0 };
    // the one other edge on `l`, and the cliff face across it
    let rim = |l: FaceId| -> Option<(EdgeId, FaceId)> {
        let mut hit = None;
        for &o in others {
            let f = faces_on(body, o)?;
            if let [f0, f1] = f[..]
                && (f0 == l || f1 == l)
            {
                if hit.is_some() {
                    return None;
                }
                hit = Some((o, if f0 == l { f1 } else { f0 }));
            }
        }
        hit
    };
    let (Some((ea, wa)), Some((eb, wb))) = (rim(la), rim(lb)) else {
        return false;
    };
    if ea == eb || wa == wb || [wa, wb].iter().any(|w| [s, la, lb].contains(w)) {
        return false;
    }
    let Some(&apex) = others.iter().find(|&&o| o != ea && o != eb) else {
        return false;
    };
    let mut cliffs = vec![wa, wb];
    cliffs.sort_unstable();
    if faces_on(body, apex) != Some(cliffs) {
        return false;
    }
    let plane = |f: FaceId| {
        body.face(f).and_then(|x| match x.surface() {
            Surface::Plane(p) => Some(Vec3::from(
                p.normal(scx_num::vector2d::Point2::new(0.0, 0.0)),
            )),
            _ => None,
        })
    };
    let (Some(n), Some(_), Some(_)) = (plane(s), plane(wa), plane(wb)) else {
        return false;
    };
    let Some(EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    }) = body.edge(apex).map(|e| e.shape().clone())
    else {
        return false;
    };
    line.direction()
        .normalized()
        .is_some_and(|d| Vec3::from(d).dot(n).abs() <= APEX)
}

/// Whether `e` is a line between two plane faces (its round a cylinder).
fn plane_round(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let line = matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    );
    let fins: Vec<_> = edge.fins().collect();
    line && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// One round's setback at a corner ([`setbacks`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSetback {
    /// The round's edge.
    pub edge: EdgeId,
    /// The least distance along the edge at which its section clears the rails of the
    /// edges beside it.
    pub least: Length,
    /// The default distance.
    pub default: Length,
    /// The distance taken: the asked one ([`BlendOptions::setbacks`]), else the default.
    pub chosen: Length,
    /// The round's two supports, in the edge's fin order.
    pub faces: [FaceId; 2],
    /// The rail ends at the chosen distance, on each support: the hole's corners there.
    pub section: [Point3; 2],
}

/// Why [`setbacks`] gives no distances.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SetbackError {
    /// The edge is not a line in the body, or not between two faces.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// A face at the corner is not a plane.
    NotPlanar {
        /// The face.
        face: FaceId,
    },
    /// A face's corner at the vertex is not between two edges of the vertex, or its angle
    /// there is not inside `(0, π)`.
    FaceCorner {
        /// The face.
        face: FaceId,
    },
    /// The corner's vertex is not in the body.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// The round's edge has no planned size.
    NoSize {
        /// The edge.
        edge: EdgeId,
    },
    /// The asked setback is shorter than the least.
    TooShort {
        /// The edge.
        edge: EdgeId,
        /// The least.
        least: Length,
    },
    /// The round's size gives no rail at the corner's wedge.
    Size {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SizeError,
    },
    /// The round's law is not linear along the edge, so its rail is no straight line and
    /// the least has no closed form (research 80 `BL17c`, Open).
    LawNotLinear {
        /// The edge.
        edge: EdgeId,
    },
    /// The round's section never clears the rail of the edge beside it: the rails run
    /// apart along the edges.
    NeverClears {
        /// The round's edge.
        edge: EdgeId,
        /// The edge beside it.
        beside: EdgeId,
    },
}

impl SetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooShort { .. } | Self::NeverClears { .. } => ErrorKind::Refused,
            Self::Size { cause, .. } => cause.kind(),
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotLine { edge } => write!(f, "edge {edge:?} is not a line between two faces"),
            Self::NotPlanar { face } => write!(f, "face {face:?} at the corner is not a plane"),
            Self::FaceCorner { face } => {
                write!(f, "face {face:?} has no convex corner at the vertex")
            }
            Self::NoVertex { vertex } => write!(f, "vertex {vertex:?} is not in the body"),
            Self::NoSize { edge } => write!(f, "edge {edge:?} has no planned size"),
            Self::TooShort { edge, least } => write!(
                f,
                "the setback asked along edge {edge:?} is under the least, {} mm",
                least.mm()
            ),
            Self::Size { edge, cause } => {
                write!(f, "the size along edge {edge:?} gives no rail: {cause}")
            }
            Self::LawNotLinear { edge } => {
                write!(f, "the law along edge {edge:?} is not linear")
            }
            Self::NeverClears { edge, beside } => write!(
                f,
                "the round along edge {edge:?} never clears the rail of edge {beside:?}"
            ),
        }
    }
}

impl std::error::Error for SetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Size { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// The unit direction of line edge `e` away from its end `v`, and its faces.
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Result<(Vec3, [FaceId; 2]), SetbackError> {
    let bad = SetbackError::NotLine { edge: e };
    let edge = body.edge(e).ok_or(bad)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return Err(bad);
    };
    let [a, b] = edge.ends();
    let (from, to) = if a == v { (a, b) } else { (b, a) };
    let p = |x: VertexId| body.vertex(x).map(scx_brep::Vertex::point);
    let (Some(p0), Some(p1)) = (p(from), p(to)) else {
        return Err(bad);
    };
    let dir = (p1 - p0).normalized().ok_or(bad)?.as_vec();
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return Err(bad);
    };
    Ok((dir, [f0.face, f1.face]))
}

/// The edge of `face` other than `e` that ends at `v`.
fn beside(body: &Brep, face: FaceId, e: EdgeId, v: VertexId) -> Result<EdgeId, SetbackError> {
    let bad = SetbackError::FaceCorner { face };
    let f = body.face(face).ok_or(bad)?;
    let mut found = None;
    for u in f.uses() {
        let x = u.edge().id();
        if x != e && (u.start().id() == v || u.end().id() == v) {
            if found.is_some_and(|y| y != x) {
                return Err(bad);
            }
            found = Some(x);
        }
    }
    found.ok_or(bad)
}

/// The setback of each round at `corner` of `plan` (planned from `asks` on `body`), in
/// closed form for plane rounds on line edges (module doc).
///
/// # Errors
///
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`] and [`SetbackError::FaceCorner`]
/// where the closed form does not hold; [`SetbackError::NoSize`] for a round the plan does
/// not hold; [`SetbackError::TooShort`] for an asked setback under the least.
pub fn setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Vec<EdgeSetback>, SetbackError> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body
        .vertex(v)
        .map(scx_brep::Vertex::point)
        .ok_or(SetbackError::NoVertex { vertex: v })?;
    // each edge's rails at `v`: per face (fin order), the rail's distance from the edge
    // `x` along it as `alpha + beta x`, and the round's radius at `v`; zero for a sharp edge
    let rails = |e: EdgeId| rails_at(body, plan, asks, blended, e, v);
    let mut out = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v)?;
        let mine = rails(e)?;
        let mut least = 0.0_f64;
        let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
        for ((slot, face), [ai, bi]) in into.iter_mut().zip(faces).zip(mine.line) {
            if !body
                .face(face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
            {
                return Err(SetbackError::NotPlanar { face });
            }
            let j = beside(body, face, e, v)?;
            let (b, _) = away(body, j, v)?;
            let cos = a.dot(b);
            let sin = a.cross(b).length();
            if !(sin > 1e-9) {
                return Err(SetbackError::FaceCorner { face });
            }
            // the rail of `e` meets the rail of `j` on this face where
            // `x sin - rho_e(x) cos = rho_j(y)`, `y = x cos + rho_e(x) sin` along `j`:
            // linear in `x`, the constant rails' `(rho_j + rho_e cos) / sin`
            let theirs = rails(j)?;
            let [aj, bj] = theirs.on(face).ok_or(SetbackError::FaceCorner { face })?;
            let slope = sin - bi * cos - bj * cos - bj * bi * sin;
            let reach = aj + ai * cos + bj * ai * sin;
            if !(slope > 1e-12) {
                return Err(SetbackError::NeverClears { edge: e, beside: j });
            }
            least = least.max(reach / slope);
            *slot = (b - a * cos)
                .normalized()
                .ok_or(SetbackError::FaceCorner { face })?
                .as_vec();
        }
        let r = mine.radius;
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            Some(d) if !(d.mm() >= least * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) => d.mm(),
            None => default,
        };
        let foot = at + a * chosen;
        let [p0, p1] = [0, 1].map(|k| {
            let [al, be] = mine.line.get(k).copied().unwrap_or([0.0; 2]);
            foot + into.get(k).copied().unwrap_or(a) * (al + be * chosen)
        });
        out.push(EdgeSetback {
            edge: e,
            least: Length::from_mm(least),
            default: Length::from_mm(default),
            chosen: Length::from_mm(chosen),
            faces,
            section: [p0, p1],
        });
    }
    Ok(out)
}

/// An edge's rails at a corner: on each face (fin order) the rail's distance from the edge
/// at `x` along it from the vertex, `alpha + beta x`, and the round's radius at the vertex
/// (the default setback's scale).
struct Rails {
    faces: [FaceId; 2],
    line: [[f64; 2]; 2],
    radius: f64,
}

impl Rails {
    /// The rail on `face`.
    fn on(&self, face: FaceId) -> Option<[f64; 2]> {
        self.faces
            .iter()
            .zip(self.line)
            .find_map(|(f, l)| (*f == face).then_some(l))
    }
}

/// The rails of edge `e` at its end `v`, per face (fin order): a round's of `blended`
/// ([`rails_of`], at the wedge its faces' other edges at `v` span), zero for a sharp edge.
fn rails_at(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Rails, SetbackError> {
    let (a, faces) = away(body, e, v)?;
    if !blended.contains(&e) {
        return Ok(Rails {
            faces,
            line: [[0.0; 2]; 2],
            radius: 0.0,
        });
    }
    let ask = ask_of(plan, asks, e).ok_or(SetbackError::NoSize { edge: e })?;
    let mut w = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (slot, face) in w.iter_mut().zip(faces) {
        let (b, _) = away(body, beside(body, face, e, v)?, v)?;
        *slot = (b - a * b.dot(a))
            .normalized()
            .ok_or(SetbackError::FaceCorner { face })?
            .as_vec();
    }
    let phi = fmath::acos(w[0].dot(w[1]).clamp(-1.0, 1.0));
    rails_of(body, e, v, ask, faces, phi)
}

/// The rails of round `e` (asked by `ask`) at its end `v`, between planes `faces` meeting
/// at the wedge `phi` (module docs): a size's setbacks at the wedge ([`Size::at_wedge`](crate::Size::at_wedge)),
/// constant along the line; a law's run linearly from its value at `v` to its value at the
/// edge's other end, where the law is linear.
fn rails_of(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    ask: &BlendAsk,
    faces: [FaceId; 2],
    phi: f64,
) -> Result<Rails, SetbackError> {
    let size = |cause| SetbackError::Size { edge: e, cause };
    let Size::Law(law) = ask.size else {
        let at = ask
            .size
            .at_wedge(e, faces, phi, ask.section)
            .map_err(size)?;
        let [d0, d1] = at.setbacks;
        return Ok(Rails {
            faces,
            line: [[d0, 0.0], [d1, 0.0]],
            radius: at.offsets[0].max(at.offsets[1]),
        });
    };
    // a polynomial in Bernstein form is linear where its values step evenly
    let vals = law.values();
    let (Some(&first), Some(&last)) = (vals.first(), vals.last()) else {
        return Err(SetbackError::LawNotLinear { edge: e });
    };
    let n = vals.len().saturating_sub(1).max(1) as f64;
    let tol = 1e-12 * vals.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let linear = vals
        .iter()
        .enumerate()
        .all(|(i, x)| (x - (first + (last - first) * i as f64 / n)).abs() <= tol);
    if !linear {
        return Err(SetbackError::LawNotLinear { edge: e });
    }
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let [p0, p1] = edge
        .ends()
        .map(|x| body.vertex(x).map(scx_brep::Vertex::point));
    let (Some(p0), Some(p1)) = (p0, p1) else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let length = (p1 - p0).length();
    let (here, there) = if law.from() == v {
        (first, last)
    } else {
        (last, first)
    };
    if !(here.is_finite() && here > 0.0 && length > 0.0) {
        return Err(size(SizeError::LawNotPositive { edge: e, low: here }));
    }
    // the rail and the radius are each a fixed multiple of the law's value at the wedge
    // (crate::size): a radius `r` lies `r cot(phi/2)` back; a chord width `w`, `w / 2 sin(phi/2)`
    if !(phi.is_finite() && phi > 0.0 && phi <= core::f64::consts::PI) {
        return Err(size(SizeError::NoWedge {
            edge: e,
            wedge: phi,
        }));
    }
    let half_tan = fmath::tan(0.5 * phi);
    let (k, kr) = match law.measure() {
        Measure::Radius => (1.0 / half_tan, 1.0),
        Measure::ChordWidth => {
            let k = 1.0 / (2.0 * fmath::sin(0.5 * phi));
            (k, k * half_tan)
        }
    };
    let slope = (there - here) / length * k;
    Ok(Rails {
        faces,
        line: [[here * k, slope]; 2],
        radius: here * kr,
    })
}

/// Why a built corner's closed form does not close.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerError {
    /// A face at the corner is not a cylinder on line rails, or ends there otherwise.
    NotCylinder {
        /// The round's edge.
        edge: EdgeId,
    },
    /// A face at a chamfer's corner is not a plane.
    NotPlane {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The faces at the corner are not the ones its route names.
    Faces,
    /// The rounds' axes do not meet within the reach: their gap.
    AxesApart {
        /// The gap, in mm.
        gap: f64,
    },
    /// A rail does not cross the corner's plane, or crosses it outside its run.
    Trim {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two rails that should end at one point do not: their gap.
    Apart {
        /// The gap, in mm.
        gap: f64,
    },
    /// The ball's feet are not inside one open hemisphere.
    Wide,
    /// A rib or ball has no closed-form curve or surface.
    Shape,
    /// A rib has no closed-form pcurve.
    Pcurve(PcurveError),
}

impl fmt::Display for CornerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCylinder { edge } => write!(f, "the round of edge {edge:?} is not a cylinder"),
            Self::NotPlane { edge } => write!(f, "the chamfer of edge {edge:?} is not a plane"),
            Self::Faces => write!(f, "the faces at the corner are not its route's"),
            Self::AxesApart { gap } => write!(f, "the rounds' axes pass {gap} mm apart"),
            Self::Trim { edge } => write!(f, "a rail of edge {edge:?} does not cross the corner"),
            Self::Apart { gap } => write!(f, "two rail ends are {gap} mm apart"),
            Self::Wide => write!(f, "the ball's feet span a hemisphere"),
            Self::Shape => write!(f, "a rib or ball has no closed form"),
            Self::Pcurve(c) => write!(f, "a rib has no closed-form pcurve: {c:?}"),
        }
    }
}

impl std::error::Error for CornerError {}

/// A face the corner adds: its surface and its loop of the corner's ribs, by slot, each with
/// its pcurve on the face.
pub(crate) struct CornerFace {
    pub(crate) vertex: VertexId,
    pub(crate) surface: Surface,
    pub(crate) ribs: Vec<(usize, Curve2)>,
    /// The blend face (chain, run) whose sides it takes, across its rib `slot`.
    pub(crate) like: (usize, usize, usize),
    /// New edges it meets a support face on (a suitcase's top circle), in the loop's gap
    /// there between two rails' ends.
    pub(crate) contacts: Vec<Contact>,
}

/// A corner face's new edge on a support face: its curve over `over`, and its pcurves on
/// the corner face and on the support.
pub(crate) struct Contact {
    pub(crate) face: FaceId,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_corner: Curve2,
    pub(crate) on_face: Curve2,
}

/// A face end at the corner: chain, run, end.
pub(crate) type At = (usize, usize, usize);

/// The face ends at vertex `v`, in chain and run order.
fn ends_at(all: &[Vec<BlendFace>], v: VertexId) -> Vec<At> {
    let mut out = Vec::new();
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                if matches!(end, FaceEnd::Corner { vertex } if *vertex == v) {
                    out.push((c, r, k));
                }
            }
        }
    }
    out
}

fn face_at(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

/// The cylinder of a face, and its axis direction toward its end `k`.
fn axis(f: &BlendFace, k: usize) -> Result<(scx_surface::Cylinder, Vec3), CornerError> {
    let bad = CornerError::NotCylinder { edge: f.edge };
    let Some(ExactRound::Cylinder(c)) = f.exact else {
        return Err(bad);
    };
    let rail = &f.rails[0];
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let (lo, hi) = (rail.over.min(), rail.over.max());
    let toward = if k == 0 {
        l.point(lo) - l.point(hi)
    } else {
        l.point(hi) - l.point(lo)
    };
    let z = c.frame().z().as_vec();
    Ok((c, if toward.dot(z) >= 0.0 { z } else { -z }))
}

/// The point nearest the lines `(o_i, z_i)` (unit `z_i`) in least squares, and its largest
/// distance from one of them.
fn meet(lines: &[(Point3, Vec3)]) -> Option<(Point3, f64)> {
    // sum (I - z z^T) c = sum (I - z z^T) o, M symmetric: its columns are its rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (o, z) in lines {
        let o = *o - Point3::ORIGIN;
        c0 = c0 + Vec3::new(1.0, 0.0, 0.0) - *z * z.x;
        c1 = c1 + Vec3::new(0.0, 1.0, 0.0) - *z * z.y;
        c2 = c2 + Vec3::new(0.0, 0.0, 1.0) - *z * z.z;
        rhs = rhs + o - *z * z.dot(o);
    }
    // Cramer's rule by triple products
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    let p = Point3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    );
    let gap = lines
        .iter()
        .map(|(o, z)| {
            let w = p - *o;
            (w - *z * w.dot(*z)).length()
        })
        .fold(0.0, f64::max);
    Some((p, gap))
}

/// Moves rail end `k` of `rail` (a line, by the spine parameter) to where it crosses the
/// plane through `q` normal to `n`, and rebuilds its pcurves there.
fn trim_rail(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    q: Point3,
    n: Vec3,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let along = n.dot(l.direction());
    if !(along.abs() > 1e-12) || !rail.closed_form {
        return Err(bad);
    }
    let t = n.dot(q - l.origin()) / along;
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    let support = body.face(rail.face).ok_or(bad)?.surface();
    rail.on_blend = pcurve_of(&rail.curve, surface, over, res).map_err(CornerError::Pcurve)?;
    rail.on_support = pcurve_of(&rail.curve, support, over, res).map_err(CornerError::Pcurve)?;
    rail.over = over;
    Ok(rail.curve.point(t))
}

/// The rib of `curve` over `over` on blend face `f`.
fn rib_on(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
) -> Result<Rib, CornerError> {
    Ok(Rib {
        curve: curve.clone(),
        over,
        on_blend: pcurve_of(curve, &f.surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: None,
    })
}

/// The arc `[s, s + d]` of a closed curve from parameter `a` to `b` the short way, `d < π`.
fn short_arc(a: f64, b: f64) -> Option<Extent1d> {
    let tau = core::f64::consts::TAU;
    let d = (b - a).rem_euclid(tau);
    let (s, d) = if d <= core::f64::consts::PI {
        (a, d)
    } else {
        (b, tau - d)
    };
    Extent1d::new(s, s + d).filter(|x| x.length() > 0.0)
}

/// Solves a mitre at `v`: trims both rounds' rails at their bisector plane and ends both on
/// the one ellipse they meet in there.
pub(crate) fn mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let at = ends_at(all, v);
    let [a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (a, b) = (*a, *b);
    if let (Some(pa), Some(pb)) = (plane_of(face_at(all, a)?), plane_of(face_at(all, b)?)) {
        return chord_mitre(body, all, v, [a, b], [pa, pb], reach, res);
    }
    let (ca, ua) = axis(face_at(all, a)?, a.2)?;
    let (cb, ub) = axis(face_at(all, b)?, b.2)?;
    let r = ca.radius().mm();
    let (m, gap) = meet(&[(ca.frame().origin(), ua), (cb.frame().origin(), ub)])
        .ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    let n = (ua - ub).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim the four rails; the two on the shared support must meet, and the other two
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(4);
    for x in [a, b] {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = trim_rail(body, &surface, rail, x.2, m, n, res, edge)?;
            points.push((rail.face, p));
        }
    }
    let [(fa0, pa0), (fa1, pa1), (fb0, pb0), (fb1, pb1)] = points.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (shared, side) = if fa0 == fb0 || fa0 == fb1 {
        let other = if fa0 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa0 == fb0 { *pb1 } else { *pb0 };
        ((*pa0, other), (*pa1, rest))
    } else if fa1 == fb0 || fa1 == fb1 {
        let other = if fa1 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa1 == fb0 { *pb1 } else { *pb0 };
        ((*pa1, other), (*pa0, rest))
    } else {
        return Err(CornerError::Faces);
    };
    for (p, q) in [shared, side] {
        let gap = (p - q).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the ellipse: centre m, semi-axis r / |u.n| along u's part in the plane, r across
    let j = (ua - n * ua.dot(n))
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let semi = r / ua.dot(n).abs();
    let frame = Frame::new(m, n, j).ok_or(CornerError::Shape)?;
    let ellipse = Ellipse::new(
        frame,
        Length::from_mm(semi),
        Length::from_mm(r),
        Sense::Forward,
    )
    .map_err(|_| CornerError::Shape)?;
    let y = frame.y().as_vec();
    let param = |p: Point3| {
        let w = p - m;
        fmath::atan2(w.dot(y) / r, w.dot(j) / semi)
    };
    let over = short_arc(param(shared.0), param(side.0)).ok_or(CornerError::Shape)?;
    let curve = Curve::Ellipse(ellipse);
    for x in [a, b] {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The plane of a chord's or a chamfer's face, as a point on it and its unit normal.
fn plane_of(f: &BlendFace) -> Option<(Point3, Vec3)> {
    match f.exact {
        Some(ExactRound::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Trims both rails of face end `x` at the plane through `q` normal to `n`, and gives their
/// new ends, by support.
fn trim_both(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    x: At,
    q: Point3,
    n: Vec3,
    res: Resolution,
) -> Result<[(FaceId, Point3); 2], CornerError> {
    let f = face_at(all, x)?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let [r0, r1] = &mut f.rails;
    let p0 = trim_rail(body, &surface, r0, x.2, q, n, res, edge)?;
    let p1 = trim_rail(body, &surface, r1, x.2, q, n, res, edge)?;
    Ok([(r0.face, p0), (r1.face, p1)])
}

/// The straight rib from `p` to `q`.
fn segment(p: Point3, q: Point3) -> Result<(Curve, Extent1d), CornerError> {
    let line = scx_curve::Line::through(p, q).map_err(|_| CornerError::Shape)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    Ok((Curve::Line(line), over))
}

/// Solves the mitre of two chords or chamfers at `v` (row `BL15`): each face's rails are
/// trimmed at the other's plane, and both end on the line the planes meet in, from their
/// rails' crossing on the shared support to the sharp edge, where [`classify`] found both
/// side rails arrive at one point.
fn chord_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [(qa, na), (qb, nb)]: [(Point3, Vec3); 2],
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let ends_a = trim_both(body, all, a, qb, nb, res)?;
    let ends_b = trim_both(body, all, b, qa, na, res)?;
    // pair the ends by support: one shared, and the two beside the sharp edge
    let mut shared = None;
    let mut side = Vec::with_capacity(2);
    for (f, p) in ends_a {
        match ends_b.iter().find(|(g, _)| *g == f) {
            Some((_, q)) => shared = Some((p, *q)),
            None => side.push(p),
        }
    }
    for (g, q) in ends_b {
        if !ends_a.iter().any(|(f, _)| *f == g) {
            side.push(q);
        }
    }
    let (Some(shared), [s0, s1]) = (shared, side.as_slice()) else {
        return Err(CornerError::Faces);
    };
    for (p, q) in [shared, (*s0, *s1)] {
        let gap = (p - q).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    let (curve, over) = segment(shared.0, *s0)?;
    for x in [a, b] {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// Solves the facet of three chords or chamfers at `v` (row `BL15`,
/// [`ChamferCorner::Facet`]): on each support two chamfers' rails cross; the facet is the
/// plane through the three crossings, and each chamfer, trimmed there, ends on the straight
/// rib between its two crossings, one side of the facet's triangle.
pub(crate) fn facet(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let at = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    let mut planes = Vec::with_capacity(3);
    for &x in &at {
        let f = face_at(all, x)?;
        planes.push(plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?);
    }
    // each support's crossing, where one chamfer's rail on it meets the other's plane; the
    // other's rail meets the first's plane there too, within the reach
    let mut rails: Vec<(FaceId, usize, Point3, Vec3)> = Vec::with_capacity(6);
    for (k, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        for rail in &f.rails {
            let Curve::Line(l) = &rail.curve else {
                return Err(CornerError::Trim { edge: f.edge });
            };
            rails.push((rail.face, k, l.origin(), l.direction()));
        }
    }
    let hit = |o: Point3, d: Vec3, (q, n): (Point3, Vec3)| {
        let along = n.dot(d);
        (along.abs() > 1e-12).then(|| o + d * (n.dot(q - o) / along))
    };
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(3);
    for (k, &(s, i, o, d)) in rails.iter().enumerate() {
        let Some(&(_, j, oj, dj)) = rails.iter().skip(k + 1).find(|r| r.0 == s) else {
            continue;
        };
        let (Some(&pi), Some(&pj)) = (planes.get(i), planes.get(j)) else {
            return Err(CornerError::Faces);
        };
        let (Some(x), Some(y)) = (hit(o, d, pj), hit(oj, dj, pi)) else {
            return Err(CornerError::Shape);
        };
        let gap = (x - y).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
        cross.push((s, x));
    }
    let [(_, x0), (_, x1), (_, x2)] = cross.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (x0, x1, x2) = (*x0, *x1, *x2);
    let n = (x1 - x0)
        .cross(x2 - x0)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let frame = Frame::new(x0, n, x1 - x0).ok_or(CornerError::Shape)?;
    let plane = Surface::Plane(Plane::new(frame));
    let at_support = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let mut ribs = Vec::with_capacity(3);
    for (slot, &x) in at.iter().enumerate() {
        let ends = trim_both(body, all, x, x0, n, res)?;
        let mut feet = [x0; 2];
        for (foot, (f, p)) in feet.iter_mut().zip(ends) {
            *foot = at_support(f)?;
            let gap = (p - *foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let [f0, f1] = feet;
        let (curve, over) = segment(f0, f1)?;
        end_on(all, x, v, slot, &curve, over, &plane, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface: plane,
        ribs,
        like,
        contacts: Vec::new(),
    })
}

/// Solves a ball at `v`: trims each of the three rounds at its section through the point
/// their axes meet, ends each on that section's arc, and gives the sphere they meet on.
/// Where the radii differ (a suitcase corner [`classify`] routed here, row `BL13`), the
/// torus instead ([`suitcase_ball`]): one builder for both, read from the radii.
pub(crate) fn ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let at = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    let mut axes = Vec::with_capacity(3);
    for &x in &at {
        let (c, u) = axis(face_at(all, x)?, x.2)?;
        axes.push((c, u));
    }
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    let equal = axes
        .iter()
        .all(|(c, _)| (c.radius().mm() - r).abs() <= 1e-12 * r.abs().max(c.radius().mm()));
    if !equal {
        // two equal rounds and a larger one: the suitcase corner classify routed here
        return suitcase_ball(body, all, v, &at, &axes, reach, res);
    }
    let lines: Vec<(Point3, Vec3)> = axes.iter().map(|(c, u)| (c.frame().origin(), *u)).collect();
    let (centre, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // trim each round's rails at its section through the centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(3);
    for (&x, (_, u)) in at.iter().zip(&axes) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, centre, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, centre, *u, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each support's two rail ends are one foot
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(3);
    for &(face, p) in feet.iter().flatten() {
        match points.iter().find(|(g, _)| *g == face) {
            Some((_, q)) => {
                let gap = (p - *q).length();
                if !(gap <= reach) {
                    return Err(CornerError::Apart { gap });
                }
            }
            None => points.push((face, p)),
        }
    }
    if points.len() != 3 {
        return Err(CornerError::Faces);
    }
    let dirs: Vec<Vec3> = points.iter().map(|(_, p)| *p - centre).collect();
    let sum = dirs.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, d| s + *d);
    let d = sum.normalized().ok_or(CornerError::Wide)?.as_vec();
    if !dirs.iter().all(|w| w.dot(d) > 1e-9 * r) {
        return Err(CornerError::Wide);
    }
    // the sphere: the seam opposite the feet, the poles a quarter turn from their middle
    let first = dirs.first().copied().ok_or(CornerError::Faces)?;
    let frame = Frame::new(centre, d.cross(first), -d).ok_or(CornerError::Shape)?;
    let sphere = Surface::Sphere(
        Sphere::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| CornerError::Shape)?,
    );
    let mut ribs = Vec::with_capacity(3);
    for (slot, ((&x, (_, u)), pair)) in at.iter().zip(&axes).zip(&feet).enumerate() {
        let [(_, p), (_, q)] = *pair;
        let (curve, over) = arc(centre, *u, r, p, q)?;
        end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        contacts: Vec::new(),
    })
}

/// The circle about `axis` through `centre` from `p` to `q` (both at `radius`), the short way
/// round (under a half turn), and its arc.
fn arc(
    centre: Point3,
    axis: Vec3,
    radius: f64,
    p: Point3,
    q: Point3,
) -> Result<(Curve, Extent1d), CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let z = if axis.dot(wp.cross(wq)) >= 0.0 {
        axis
    } else {
        -axis
    };
    let frame = Frame::new(centre, z, wp).ok_or(CornerError::Shape)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let y = frame.y().as_vec();
    let x_axis = frame.x().as_vec();
    let angle = fmath::atan2(wq.dot(y), wq.dot(x_axis));
    let over = Extent1d::new(0.0, angle)
        .filter(|o| o.length() > 0.0 && angle < core::f64::consts::PI)
        .ok_or(CornerError::Shape)?;
    Ok((Curve::Circle(circle), over))
}

/// Ends face end `x` on rib `curve` over `over` at `slot`, and adds the rib's pcurve on the
/// corner's `surface` to `ribs`.
#[allow(clippy::too_many_arguments)]
fn end_on(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    let on_corner = pcurve_of(curve, surface, over, res).map_err(CornerError::Pcurve)?;
    ribs.push((slot, on_corner));
    let f = face_at(all, x)?;
    let rib = rib_on(f, curve, over, res)?;
    if let Some(end) = f.ends.get_mut(x.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// Solves a suitcase corner at `v` (row `BL13`; [`suitcase`] routed it): the large round `R`
/// is trimmed at its section through the torus's centre, where its axis meets the plane of
/// the small axes, and each small round `r` at its section through its axis's foot from the
/// large axis, `R - r` from the centre. The torus (major `R - r`, minor `r`, a horn torus at
/// `R = 2 r`) meets the large round on its outer equator, each small round on a meridian,
/// and the small rounds' shared face on its top circle, a new edge there.
fn suitcase_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let radius = |k: usize| axes.get(k).map_or(0.0, |(c, _)| c.radius().mm());
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (big, small) = if same(radius(0), radius(1)) {
        (2, [0, 1])
    } else if same(radius(0), radius(2)) {
        (1, [0, 2])
    } else {
        (0, [1, 2])
    };
    let (big_r, r) = (radius(big), radius(small[0]));
    let m = big_r - r;
    let (cb, ub) = axes.get(big).ok_or(CornerError::Faces)?;
    let ob = cb.frame().origin();
    // the centre: the large axis meets the plane of the small axes (square to it)
    let (c0, _) = axes.get(small[0]).ok_or(CornerError::Faces)?;
    let centre = ob + *ub * ub.dot(c0.frame().origin() - ob);
    // each small axis's foot from the large axis, R - r out in that plane
    let mut feet_axis = [centre; 2];
    for (foot, &k) in feet_axis.iter_mut().zip(&small) {
        let (c, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let o = c.frame().origin();
        let f = o + *u * u.dot(centre - o);
        let w = f - centre;
        let gap = w.dot(*ub).abs().max((w.length() - m).abs());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *foot = f;
    }
    // trim: the large round at the centre's section, each small one at its foot's
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(3);
    for (k, (&x, (_, u))) in at.iter().zip(axes).enumerate() {
        let q = match small.iter().position(|&s| s == k) {
            Some(i) => feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
            None => centre,
        };
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, q, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, q, *u, res, edge)?;
        ends.push([(r0.face, p0), (r1.face, p1)]);
    }
    let get = |k: usize| ends.get(k).copied().ok_or(CornerError::Faces);
    let (eb, e0, e1) = (get(big)?, get(small[0])?, get(small[1])?);
    // the shared face of the small rounds, and each one's foot there
    let top = e0
        .iter()
        .map(|(g, _)| *g)
        .find(|g| e1.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
    let on = |e: [(FaceId, Point3); 2], g: FaceId| {
        e.iter()
            .find(|(h, _)| *h == g)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let off = |e: [(FaceId, Point3); 2]| {
        e.iter()
            .find(|(h, _)| *h != top)
            .copied()
            .ok_or(CornerError::Faces)
    };
    let (t0, t1) = (on(e0, top)?, on(e1, top)?);
    // each small round's other foot is the large round's on that face
    for e in [e0, e1] {
        let (g, p) = off(e)?;
        let gap = (p - on(eb, g)?).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the large axis toward the corner, the seam opposite the patch
    let mid = (feet_axis[0] - centre) + (feet_axis[1] - centre);
    let frame = Frame::new(centre, *ub, -mid).ok_or(CornerError::Shape)?;
    let torus = if same(m, r) {
        scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
    } else {
        scx_surface::Torus::new(
            frame,
            Length::from_mm(m),
            Length::from_mm(r),
            Sense::Forward,
        )
    }
    .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    let mut ribs = Vec::with_capacity(3);
    for (k, &x) in at.iter().enumerate() {
        let (_, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let [(_, p), (_, q)] = get(k)?;
        let (curve, over) = match small.iter().position(|&s| s == k) {
            Some(i) => arc(
                feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
                *u,
                r,
                p,
                q,
            )?,
            None => arc(centre, *u, big_r, p, q)?,
        };
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the top circle, R - r about the large axis on the shared face
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let lift = t0 - feet_axis[0];
    let (curve, over) = arc(centre + lift, *ub, m, t0, t1)?;
    let contact = Contact {
        face: top,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
        curve,
        over,
    };
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        contacts: vec![contact],
    })
}

/// Solves a setback corner at `v` (row `BL14d`) on its `hole`: each round's rails trimmed at
/// its section's plane (through the ball's centre, square to the edge), each rail end checked
/// against the section's end on its face within `reach`, and the face's end at `v` the
/// section arc as rib `slot` `i` (section `i`'s round). Gives each section's face end, in
/// the hole's loop order.
pub(crate) fn setback(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    hole: &crate::SetbackHole,
    reach: f64,
    res: Resolution,
) -> Result<Vec<At>, CornerError> {
    let at = ends_at(all, v);
    if at.len() != hole.sections.len() {
        return Err(CornerError::Faces);
    }
    let mut out = Vec::with_capacity(at.len());
    for (slot, section) in hole.sections.iter().enumerate() {
        let x = *at
            .iter()
            .find(|x| {
                all.get(x.0)
                    .and_then(|f| f.get(x.1))
                    .is_some_and(|f| f.edge == section.edge)
            })
            .ok_or(CornerError::Faces)?;
        let Curve::Circle(circle) = &section.curve else {
            return Err(CornerError::Shape);
        };
        let (q, n) = (circle.frame().origin(), circle.frame().z().as_vec());
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        for r in &mut f.rails {
            let p = trim_rail(body, &surface, r, x.2, q, n, res, edge)?;
            let want = section
                .faces
                .iter()
                .zip(section.ends)
                .find_map(|(g, e)| (*g == r.face).then_some(e))
                .ok_or(CornerError::Faces)?;
            let gap = (p - want).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let rib = rib_on(f, &section.curve, section.over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
        out.push(x);
    }
    Ok(out)
}
