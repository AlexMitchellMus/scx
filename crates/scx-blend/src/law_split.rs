// Written for solidcorex. Apache-2.0.
//! A law of several pieces, or one asked along a tangent chain of edges, is blended on its
//! edges placed and cut at its breaks (row `PT200`; the pin's `fillet_variable` with a
//! knotted law, `blend_law_corners`, and its law along a tangent chain, `chain_of_radii`,
//! #19147).
//!
//! Each piece of an [`EdgeLaw`] is one polynomial, which the definition's
//! [`scx_surface::blend::Law`] holds, and a span's series never crosses a break. So before
//! the blend, the ask's edges are walked as one open chain from the law's `from`, each edge
//! given its share of the law, and each cut at every break inside its share
//! ([`scx_brep::Draft::split_edge`]). The pieces stay in the one ask (one chain, so each
//! break's vertex, with only the two pieces at it, is a plain join), and the law is
//! [`EdgeLaw::placed`] on every edge and piece, so each reads its own part of the law. A
//! trace step lands on the break, as the pin's does on a law corner (pin #22016,
//! `landed_on_through_point`): the join's limit is the vertex.
//!
//! An edge's share is the pin's (#19147): its parameter interval, stretched so the chain's
//! speed agrees where two edges meet (each edge's stretch is the one before's times its
//! entry speed over the one before's exit speed), so the law is one function of the joined
//! curve's parameter; for lines and arcs, of length along the chain.
//!
//! The pin cuts its round only at the law's corners and marches a smooth knot through; here
//! every break is cut, smooth or not (a span's series may not cross a polynomial break), so a
//! smooth knot leaves an edge between two faces of the round that meet tangent there.
//!
//! [`LawRound::CrossSection`]'s sections are the ball's great circles, the same either side
//! of a break, so the pieces' faces meet on one section. [`LawRound::RollingBall`]'s touch
//! circles differ either side of a corner (the slope changes): the pieces end on them, and the
//! corner ball's zone (where its circles lie apart) or the pieces' crossing (where they run
//! past each other) joins them ([`crate::law_corner`]).
//!
//! Asks with no law of several pieces or edges cost one scan of the asks and nothing else.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, SplitError, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{BlendError, LawRound, Measure, Section, linear};

use crate::corner::{CornerEvent, SetbackWhy, reflex_at};
use crate::error::{PlanError, TraceError};
use crate::geom::{BlendFace, FaceEnd, FaceRail};
use crate::plan::{CornerKind, EndKind, Plan};
use crate::runout::{leaving, outward};
use crate::tight::faces_of;
use crate::{BlendAsk, InsertError, Size, SizeError};

/// The body with the asked law edges cut at their laws' breaks.
pub(crate) struct Cut {
    /// The cut body.
    pub body: Brep,
    /// What the cut changed.
    pub changes: Changes,
    /// The asks on the cut body: each law edge's pieces in its place, the law placed.
    pub asks: Vec<BlendAsk>,
    /// Each piece of a cut edge to the asked edge it is part of.
    pub back: BTreeMap<EdgeId, EdgeId>,
}

/// [`Cut`] of `body` for `asks`; `None` where no ask's law has more than one piece or edge.
///
/// # Errors
///
/// [`InsertError::Plan`] with a [`SizeError`] for a law whose `from` is not an end of its
/// chain ([`SizeError::LawNotOnEdge`]), edges that are not one open chain from there
/// ([`SizeError::LawChain`]), or an edge that does not cut
/// ([`SizeError::LawBreaks`]); [`InsertError::Full`] and [`InsertError::Finish`] for the
/// draft.
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let placed =
        |a: &BlendAsk| matches!(&a.size, Size::Law(l) if l.pieces() > 1 || a.edges.len() > 1);
    if !asks.iter().any(placed) {
        return Ok(None);
    }
    let refuse = |ask: usize, edge: EdgeId, cause: SizeError| {
        InsertError::Plan(PlanError::Trace {
            ask,
            cause: TraceError::Size { edge, cause },
        })
    };
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    for (i, ask) in out.iter_mut().enumerate() {
        let Size::Law(law) = &ask.size else {
            continue;
        };
        if !placed(ask) {
            continue;
        }
        if ask.edges.is_empty() {
            continue;
        }
        let links = chain(body, &ask.edges, law.from()).map_err(|(e, c)| refuse(i, e, c))?;
        let total: f64 = links.iter().map(|l| l.share).sum();
        let mut placed_law = crate::EdgeLaw::clone(law);
        let mut pieces = Vec::with_capacity(links.len() + law.pieces());
        let mut run = 0.0;
        for (n, link) in links.iter().enumerate() {
            let e = link.edge;
            let s0 = run / total;
            run += link.share;
            // the chain's far end is 1 exactly
            let s1 = if n + 1 == links.len() {
                1.0
            } else {
                run / total
            };
            let Some((tf, length)) = place(link.ends, s0, s1) else {
                return Err(refuse(i, e, SizeError::LawChain { edge: e }));
            };
            // cut from the top of the parameter down: `e` keeps the bottom each time; a break
            // within a rounding of a chain vertex is that vertex
            let slack = 1e-9;
            let mut at: Vec<f64> = law
                .breaks()
                .iter()
                .skip(1)
                .take(law.pieces().saturating_sub(1))
                .filter(|&&b| b > s0 + slack && b < s1 - slack)
                .map(|b| tf + b * length)
                .collect();
            at.sort_by(|a, b| b.total_cmp(a));
            let mut cut = vec![e];
            for t in at {
                let (_, new) = draft.split_edge(e, t).map_err(|c| match c {
                    SplitError::Full(_) => InsertError::Full,
                    _ => refuse(i, e, SizeError::LawBreaks { edge: e }),
                })?;
                back.insert(new, e);
                cut.push(new);
            }
            for &piece in &cut {
                placed_law = placed_law.placed(piece, [tf, tf + length]);
            }
            pieces.extend(cut);
        }
        ask.size = Size::law(placed_law);
        ask.edges = pieces;
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    Ok(Some(Cut {
        body,
        changes,
        asks: out,
        back,
    }))
}

/// The pin's refusal of a radius law on an edge closed on itself that ends at another radius
/// than it starts at (`FilletSession::refuse_law_ends_apart` over
/// `blend_refusal::law_ends_apart`, before the edges are prepared). The edge's two ends are one
/// vertex, so the round ends there twice, with a ball of the law's radius at the edge's start
/// and one of its radius at the end; the closed round meets itself in one section only where
/// the two balls are one within the body's intersection tolerance
/// ([`scx_num::units::Resolution::xsect`], the pin's `xsect_tol_3d_of_brep`).
///
/// The balls are compared by a lower bound on how far apart their centres stand: both touch
/// the same face at the vertex, each centre its own radius off it, and a point's distance to a
/// face changes no faster than the point moves, so the centres stand at least `|r0 - r1|`
/// apart whatever the angle between the faces. The bound is shrunk by the rounding of the two
/// radii and their difference, sixteen `eps` of the larger (the pin's), so a law whose balls
/// are one is never refused. A law the edge's map does not take, or whose radii are not finite,
/// is left to the trace's own refusals; so is a chord-width law (the pin's laws are radii).
///
/// # Errors
///
/// [`SizeError::LawEndsApart`] in [`TraceError::Size`], naming the first such edge.
pub(crate) fn ends_apart(body: &Brep, asks: &[BlendAsk]) -> Result<(), InsertError> {
    let tolerance = body.resolution().xsect().mm();
    for (i, a) in asks.iter().enumerate() {
        let Size::Law(law) = &a.size else { continue };
        if law.measure() != Measure::Radius {
            continue;
        }
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else { continue };
            let ends = edge.ends();
            if ends[0] != ends[1] {
                continue;
            }
            let Ok((_, [ta, tb])) = crate::chain::curve_of(body, e) else {
                continue;
            };
            let Ok(on) = law.on(e, [ta, tb], ends) else {
                continue;
            };
            let (start, end) = (on.at(ta), on.at(tb));
            if !(start.is_finite() && end.is_finite()) {
                continue;
            }
            let rounding = 16.0 * f64::EPSILON * start.abs().max(end.abs());
            if (start - end).abs() - rounding >= tolerance {
                return Err(InsertError::Plan(PlanError::Trace {
                    ask: i,
                    cause: TraceError::Size {
                        edge: e,
                        cause: SizeError::LawEndsApart {
                            edge: e,
                            start,
                            end,
                            tolerance,
                        },
                    },
                }));
            }
        }
    }
    Ok(())
}

/// Where a law runs to zero at an end of its chain, the round has no width at the vertex
/// there and its rails meet on it. That is built where every other asked edge at the vertex
/// runs to zero there too: a round of some width beside one of none is not. Decided before
/// any trace runs.
///
/// # Errors
///
/// [`SizeError::LawNotPositive`], naming the law's edge: at a vertex shared with a round of
/// some width other than a turn (row `PF712`, whose mitre [`crate::law_turn`] takes), on a
/// closed chain (its ends are one vertex), and under a [`Section::Smooth`]
/// (its control points are read over the wedge of its size, which is not one at no width).
/// [`TraceError::Blend`] for a curved rolling-ball law of another section, and [`InsertError::ViaSetback`] for
/// two rounds whose rails cross at once from the vertex (the rest is [`apart_at_zeros`]'s).
pub(crate) fn zero_ends(body: &Brep, asks: &[BlendAsk]) -> Result<(), InsertError> {
    let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
    // the chains' vertices where a law is zero, each with its ask and its edge there
    let mut zeros: Vec<(usize, EdgeId, VertexId)> = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let Size::Law(law) = &a.size else { continue };
        let Some(&first) = a.edges.first().filter(|_| law.zero_end()) else {
            continue;
        };
        if matches!(a.section, Section::Smooth { .. }) {
            return Err(not_positive(i, first));
        }
        // a curved rolling-ball law is the net of its touch circles (row PF1092), with a
        // circle or a chord section only
        if law.round() == LawRound::RollingBall
            && !matches!(a.section, Section::Circle | Section::Chord)
            && (0..law.pieces()).any(|j| !linear(law.values(j)))
        {
            return Err(InsertError::Plan(PlanError::Trace {
                ask: i,
                cause: TraceError::Blend {
                    cause: BlendError::RollingBallLaw,
                },
            }));
        }
        let at: Vec<(EdgeId, VertexId)> = a
            .edges
            .iter()
            .flat_map(|&e| ends(e).into_iter().flatten().map(move |v| (e, v)))
            .collect();
        let known = zeros.len();
        for &(e, v) in &at {
            let open = at.iter().filter(|(_, w)| *w == v).count() == 1;
            if open && law.zero_at_end(v == law.from()) {
                zeros.push((i, e, v));
            }
        }
        let asked = [true, false].into_iter().filter(|&k| law.zero_at_end(k));
        if zeros.len() - known != asked.count() {
            return Err(not_positive(i, first));
        }
    }
    for &(i, edge, v) in &zeros {
        let beside = asks.iter().enumerate().any(|(j, a)| {
            a.edges
                .iter()
                .any(|&e| ends(e).is_some_and(|x| x.contains(&v)) && !zeros.contains(&(j, e, v)))
        });
        // a turn (row PF712): the vertex's third edge stays sharp, and the corner's route
        // (`law_turn`) mitres the zero round with the other, or refuses it typed
        if beside && !turn_at(body, asks, v) {
            return Err(not_positive(i, edge));
        }
    }
    for (k, &(i, e, v)) in zeros.iter().enumerate() {
        let rest = zeros.iter().skip(k + 1).filter(|z| z.2 == v);
        for &(j, g, _) in rest {
            if let (Some(a), Some(b)) = (asks.get(i), asks.get(j))
                && cross_at(body, v, [(a, e), (b, g)]) == Some(true)
            {
                return Err(not_apart(v));
            }
        }
    }
    Ok(())
}

/// Where rounds run to zero at one vertex ([`zero_ends`]), two that share a face must keep
/// their rails apart on it: their cones from the vertex, in the plane of the two edges'
/// tangents there, are proved to have no direction in common. Rails that cross would need a
/// corner between the two rounds, however narrow.
///
/// # Errors
///
/// [`InsertError::ViaSetback`] of [`SetbackWhy::RailsNotApart`] where the cones are not
/// proved apart.
pub(crate) fn apart_at_zeros(
    body: &Brep,
    plan: &Plan,
    all: &[Vec<BlendFace>],
) -> Result<(), InsertError> {
    for c in plan.corners() {
        let kind = CornerKind::End(EndKind::Vanishes);
        if c.kind() != kind || c.blended().len() < 2 {
            continue;
        }
        let v = c.vertex();
        let ends_here = |f: &&BlendFace| {
            f.ends()
                .iter()
                .any(|e| matches!(e, FaceEnd::Corner { vertex } if *vertex == v))
        };
        let faces: Vec<&BlendFace> = all.iter().flatten().filter(ends_here).collect();
        let apart = faces.iter().enumerate().all(|(i, f)| {
            faces
                .iter()
                .skip(i + 1)
                .all(|g| rails_apart(body, v, f, g) == Some(true))
        });
        if !apart {
            return Err(not_apart(v));
        }
    }
    Ok(())
}

/// Whether the rails of `f` and `g` on each face they share leave `v` in cones with no
/// direction in common; `None` where that is not read.
///
/// The cones are measured in the plane of the two edges' tangents at `v`. Where the edges run
/// straight on through each other (a mitre's joint split where its faces are tangent, row
/// PF1255) there is no such plane: each shared face is curved there, and a rail's hull
/// projected on its tangent plane folds back over the apex once the rail turns round the
/// face. The cones are then read in the face's parameter plane ([`uv_cone`]), the edges
/// half a turn apart there too.
fn rails_apart(body: &Brep, v: VertexId, f: &BlendFace, g: &BlendFace) -> Option<bool> {
    let p = body.vertex(v)?.point();
    let least = body.resolution().approx().mm();
    let (a, b) = (leaving(body, f.edge(), v)?, leaving(body, g.edge(), v)?);
    let plane = match a.cross(b).normalized() {
        Some(n) => Some((n.as_vec(), fmath::atan2(a.cross(b).length(), a.dot(b)))),
        None if a.dot(b) < 0.0 => None,
        None => return None,
    };
    // the least and greatest angle of a rail's hull from `x`, turning about `m`
    let cone = |rail: &FaceRail, x: Vec3, m: Vec3| -> Option<[f64; 2]> {
        let ends = [rail.over().min(), rail.over().max()];
        let hull: Vec<Point3> = match rail.curve() {
            Curve::Line(_) => ends.map(|t| rail.curve().point(t)).to_vec(),
            Curve::Nurbs(n) => n.points().iter().map(|&q| Point3::from_array(q)).collect(),
            _ => return None,
        };
        let y = m.cross(x);
        Some(widest(
            hull.iter()
                .map(|&q| q - p)
                .filter(|d| d.length() > least)
                .map(|d| fmath::atan2(d.dot(y), d.dot(x))),
        ))
    };
    for r in f.rails() {
        for s in g.rails().iter().filter(|s| s.face() == r.face()) {
            let ([a0, a1], [b0, b1], between) = match plane {
                Some((n, between)) => (cone(r, a, n)?, cone(s, b, -n)?, between),
                None => (
                    uv_cone(body, r, a, 1.0, p)?,
                    uv_cone(body, s, b, -1.0, p)?,
                    core::f64::consts::PI,
                ),
            };
            let inner = a1 + b1 < between - ANGLE_SLACK;
            let outer = -a0 - b0 < core::f64::consts::TAU - between - ANGLE_SLACK;
            if !(inner && outer) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The least and greatest of `angles`, and 0 (the edge's own direction).
fn widest(angles: impl Iterator<Item = f64>) -> [f64; 2] {
    angles.fold([0.0, 0.0], |[lo, hi], t| [t.min(lo), t.max(hi)])
}

/// The least and greatest angle, on its support's parameter plane, of `rail`'s directions
/// from its end at `p` (its end nearer `p`) to its points, from the edge's direction `x`
/// there (read into the plane through the surface's first partials), turning by `turn` (1
/// or -1). The chart maps the face one to one, so cones apart there are apart on the face,
/// and a linear map keeps the edges' directions opposite. The rail is read by the spans of
/// its 3-D curve: a span away from the end by the pcurve's enclosure of its points, the
/// span at the end by the enclosure of its derivative (every chord from the end is a mean of
/// it). `None` where a box holds the end or a derivative box holds 0, or where the surface
/// has no tangent plane at the end.
fn uv_cone(body: &Brep, rail: &FaceRail, x: Vec3, turn: f64, p: Point3) -> Option<[f64; 2]> {
    let surface = body.face(rail.face())?.surface();
    let [t0, t1] = [rail.over().min(), rail.over().max()];
    let off = |t: f64| (rail.curve().point(t) - p).length();
    let at_start = off(t0) <= off(t1);
    let pc = rail.on_support();
    let apex = pc.point(if at_start { t0 } else { t1 });
    let jet = surface.jet::<1>(apex, [Approach::Above, Approach::Above]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    // x = du su + dv sv, by the first fundamental form
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (xu, xv) = (x.dot(su), x.dot(sv));
    let det = e * g - f * f;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let (du, dv) = ((g * xu - f * xv) / det, (e * xv - f * xu) / det);
    let angle = |wu: f64, wv: f64| fmath::atan2(turn * (du * wv - dv * wu), du * wu + dv * wv);
    // the angles of a box's corners, `None` where it holds the origin (a box's directions
    // lie between its corners'; one across the far direction reads wider, never narrower)
    let corners = |[u, v]: [Ivl; 2]| -> Option<[f64; 4]> {
        if u.lo <= 0.0 && 0.0 <= u.hi && v.lo <= 0.0 && 0.0 <= v.hi {
            return None;
        }
        Some([(u.lo, v.lo), (u.lo, v.hi), (u.hi, v.lo), (u.hi, v.hi)].map(|(a, b)| angle(a, b)))
    };
    let mut breaks = vec![t0];
    if let Curve::Nurbs(n) = rail.curve() {
        breaks.extend(n.knots().iter().copied().filter(|&k| k > t0 && k < t1));
        breaks.dedup();
    }
    breaks.push(t1);
    let last = breaks.len().checked_sub(2)?;
    let mut angles = Vec::with_capacity(4 * breaks.len());
    for (i, w) in breaks.windows(2).enumerate() {
        let [lo, hi] = [*w.first()?, *w.last()?];
        let at_end = if at_start { i == 0 } else { i == last };
        let corners = if at_end {
            let d = pc.enclose_jet_over(lo, hi).d[0];
            // a chord toward the end is the derivative's mean, reversed
            let s = if at_start { 1.0 } else { -1.0 };
            corners([d.x * Ivl::from(s), d.y * Ivl::from(s)])?
        } else {
            let q = pc.enclose_over(lo, hi);
            corners([q.x - Ivl::from(apex.x), q.y - Ivl::from(apex.y)])?
        };
        angles.extend(corners);
    }
    Some(widest(angles.into_iter()))
}

/// The angle two rails' cones must keep between them, in radians: the rounding of the angles.
const ANGLE_SLACK: f64 = 1e-9;

/// How far each rail of `ask`'s law round leaves its edge per unit along it at `v`, where
/// the law is zero: the angle, in radians. `None` unless the ask is one line edge between two
/// planes, where a foot is `r tan(b/2)` back for the angle `b` between the planes' normals.
fn leaves_at(body: &Brep, ask: &BlendAsk, v: VertexId) -> Option<f64> {
    let (Size::Law(law), [e]) = (&ask.size, ask.edges.as_slice()) else {
        return None;
    };
    let edge = body.edge(*e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let long = (edge.end().point() - edge.start().point()).length();
    let [m, n] = faces_of(body, *e)?.map(|f| outward(body, f));
    let (m, n) = (m?, n?);
    // the law's value beside its zero end, over that piece's share of the edge
    let j = if v == law.from() { 0 } else { law.pieces() - 1 };
    let (values, breaks) = (law.values(j), law.breaks());
    let beside = if v == law.from() {
        values.get(1)?
    } else {
        values.get(values.len().checked_sub(2)?)?
    };
    let over = (breaks.get(j + 1)? - breaks.get(j)?) * long;
    let rate = beside * (values.len() - 1) as f64 / over;
    let half = 0.5 * fmath::atan2(m.cross(n).length(), m.dot(n));
    let back = match law.measure() {
        Measure::Radius => fmath::tan(half),
        Measure::ChordWidth => 0.5 / fmath::cos(half),
    };
    Some(fmath::atan2(rate * back, 1.0))
}

/// Whether the rails of the two asks' rounds cross at once on a plane the edges share at
/// `v`, by the directions they leave `v` in: the angles they turn through from their edges
/// are more than the face's angle there. [`apart_at_zeros`] could not prove these apart.
fn cross_at(body: &Brep, v: VertexId, [f, g]: [(&BlendAsk, EdgeId); 2]) -> Option<bool> {
    let beside = faces_of(body, g.1)?;
    let shared = faces_of(body, f.1)?
        .into_iter()
        .find(|a| beside.contains(a))?;
    if reflex_at(body, shared, v)? {
        return None;
    }
    let (a, b) = (leaving(body, f.1, v)?, leaving(body, g.1, v)?);
    let between = fmath::atan2(a.cross(b).length(), a.dot(b));
    Some(leaves_at(body, f.0, v)? + leaves_at(body, g.0, v)? > between)
}

/// Whether `v` is a turn of the plan's ([`crate::CornerKind::Turn`]) that the law turn's
/// mitre builds with a round run to zero ([`crate::law_turn`]): a vertex of three edges, two
/// of them asked in separate asks, both analytic rounds
/// ([`crate::law_turn::analytic_round`]), and the third sharp. A net beside it reaches the
/// sharp edge apart from the zero end, which no mitre of nets builds, so it stays refused
/// here, as cheaply as before.
fn turn_at(body: &Brep, asks: &[BlendAsk], v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let edges: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
    let asked: Vec<usize> = edges
        .iter()
        .filter_map(|e| asks.iter().position(|a| a.edges.contains(e)))
        .collect();
    edges.len() == 3
        && matches!(asked.as_slice(), [i, j] if i != j)
        && asked
            .iter()
            .all(|&i| asks.get(i).is_some_and(crate::law_turn::analytic_round))
}

/// The corner at `v` of rounds whose rails are not proved apart, which is not built.
fn not_apart(v: VertexId) -> InsertError {
    InsertError::ViaSetback {
        vertex: v,
        event: CornerEvent::End(EndKind::Vanishes),
        why: SetbackWhy::RailsNotApart,
    }
}

fn not_positive(ask: usize, edge: EdgeId) -> InsertError {
    InsertError::Plan(PlanError::Trace {
        ask,
        cause: TraceError::Size {
            edge,
            cause: SizeError::LawNotPositive { edge, low: 0.0 },
        },
    })
}

/// One edge of a law's chain.
struct Link {
    edge: EdgeId,
    /// The edge's parameters at its end toward the law's `from` and at its other end.
    ends: [f64; 2],
    /// Its share of the chain (module docs).
    share: f64,
}
/// The edge parameter where the law's `s = 0` falls and the edge length of a unit of `s`, for an edge of the chain
/// running `ends` (edge parameters, its far end second, so a reversed edge runs down) over
/// the chain's shares `s0` to `s1`; `None` when the shares have no width or the placement
/// is not finite (the pin's `chain_law_map`: shares that round together, as a running sum
/// of halvings does, are refused rather than placed by a zero width).
fn place([ts, te]: [f64; 2], s0: f64, s1: f64) -> Option<(f64, f64)> {
    if !(s0.is_finite() && s1.is_finite() && s1 > s0) {
        return None;
    }
    let length = (te - ts) / (s1 - s0);
    let tf = ts - s0 * length;
    (length.is_finite() && tf.is_finite() && (tf + length).is_finite()).then_some((tf, length))
}

/// `edges` walked as one open chain from vertex `from`, each with its share (module docs),
/// or the edge that refuses and why.
fn chain(body: &Brep, edges: &[EdgeId], from: VertexId) -> Result<Vec<Link>, (EdgeId, SizeError)> {
    let mut left = edges.to_vec();
    let mut links: Vec<Link> = Vec::with_capacity(edges.len());
    let mut at = from;
    let (mut stretch, mut exit) = (1.0, None::<f64>);
    while let Some(&head) = left.first() {
        let next = left
            .iter()
            .position(|&e| body.edge(e).is_some_and(|g| g.ends().contains(&at)));
        let Some(k) = next else {
            let e = head;
            return Err(if links.is_empty() {
                (e, SizeError::LawNotOnEdge { edge: e, from })
            } else {
                (e, SizeError::LawChain { edge: e })
            });
        };
        let e = left.remove(k);
        let not_on = (e, SizeError::LawNotOnEdge { edge: e, from });
        let g = body.edge(e).ok_or(not_on)?;
        let EdgeShape::Curve { curve, interval } = g.shape() else {
            return Err((e, SizeError::LawBreaks { edge: e }));
        };
        let (lo, hi) = (interval.min(), interval.max());
        let (ends, side, far) = match g.ends() {
            // An edge closed on itself is a law's whole chain alone (the pin runs it from its
            // interval's start, its two ends tied); in a longer chain it is a loop.
            [a, b] if a == b && !(a == at && edges.len() == 1) => return Err(not_on),
            [a, b] if a == at => ([lo, hi], [Approach::Above, Approach::Below], b),
            [a, _] => ([hi, lo], [Approach::Below, Approach::Above], a),
        };
        let speed = |t: f64, s: Approach| curve.jet::<1>(t, s).d[0].length();
        let (entry, leave) = (speed(ends[0], side[0]), speed(ends[1], side[1]));
        if !(entry.is_finite() && leave.is_finite() && entry > 0.0 && leave > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        if let Some(before) = exit {
            stretch *= entry / before;
        }
        exit = Some(leave);
        let share = (hi - lo) * stretch;
        if !(share.is_finite() && share > 0.0) {
            return Err((e, SizeError::LawChain { edge: e }));
        }
        links.push(Link {
            edge: e,
            ends,
            share,
        });
        at = far;
        // an open chain: it does not come back to its start
        if at == from && !left.is_empty() {
            return Err((e, SizeError::LawChain { edge: e }));
        }
    }
    if let [_, .., last] = links.as_slice()
        && at == from
    {
        return Err((last.edge, SizeError::LawChain { edge: last.edge }));
    }
    Ok(links)
}

#[cfg(test)]
mod tests {
    use super::place;

    /// The pin's `chain_law_map` test: 56 shares 1, 1/2, ... are each above zero, but their
    /// running sum rounds to the total before the last two, so some edge's shares have no
    /// width and it is refused; a placement over a quarter to three quarters of an edge
    /// running either way puts the law's ends half an edge's run either side.
    #[test]
    fn shares_that_round_together_are_refused() {
        let shares: Vec<f64> = (0..56).map(|i| scx_num::fmath::powi(2.0, -i)).collect();
        let total: f64 = shares.iter().sum();
        let mut run = 0.0;
        let mut refused = 0;
        for share in shares {
            let from = run / total;
            run += share;
            if place([0.0, 1.0], from, run / total).is_none() {
                refused += 1;
            }
        }
        assert!(refused > 0);
        assert_eq!(place([0.0, 1.0], 0.5, 0.5), None);
        assert_eq!(place([2.0, 4.0], 0.25, 0.75), Some((1.0, 4.0)));
        assert_eq!(place([4.0, 2.0], 0.25, 0.75), Some((5.0, -4.0)));
    }
}
