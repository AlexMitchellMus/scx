// Written for solidcorex. Apache-2.0.
//! Row `BL40`, the room check: a round or chamfer whose face reaches past a thin wall into
//! the cavity behind it is refused by name ([`BreaksThrough`]), not built.
//!
//! **What breaks through.** A convex round removes the region between its face and the edge
//! it rounds; a concave one adds the region between its face and its edge. Where that region
//! holds part of the body's boundary other than the supports (the corner of a hollow behind a
//! 2 mm wall), the new face runs through the cavity: the face, as built on its rails and ribs,
//! passes through the faces that bound the cavity, and the "body" crosses itself. No valid
//! body is the blend the caller asked for there: the round would have to open the cavity (a
//! slot along the edge), a change of topology no round makes. So the test is the truth
//! criterion itself, on the blended body: **a new face (a blend face or a setback fill face)
//! that crosses a face it shares no vertex with is a break-through.** Rounds of one pass that
//! fill each other's way are judged together for free: a concave round of the same pass that
//! fills the hollow's corner is a face of the body checked, so the outer round's arc lies in
//! material and nothing crosses (#1668's R7 pair builds; with R8 outside and R1 inside, the
//! outer arc dips into the inside round's ball and crosses its face, and is refused).
//!
//! **Neighbours** (row `BL28`). A blend face's section can also cut the interior of a face it
//! shares a vertex with and that is not one of its supports (an end face, a face across a
//! rail's end), while both rails stay on their supports. That face
//! meets the new one along an edge or at a point by construction, and a crossing that runs
//! into both faces past the coincidence away from what they share is still a self-crossing
//! body. Such a crossing is refused as [`CutsNeighbour`], naming the face cut. The supports
//! (the faces across the blend face's edges whose surface is a support's) are not asked: the
//! blend face is tangent to them along its rails by construction, and the crossing test's
//! contact classifier would decide them from the shared edge alone. Nor are the faces the
//! same pass made (a neighbouring round, a corner's fill): they are built to meet the blend
//! face along what they share, and their tangent contact is what the crossing test leaves
//! undecided at the most work (a block corner's three rounds and fill would add its whole
//! cost to every such corner). A fill face keeps the vertex rule above.
//!
//! **Cost.** Each new face's box against the body's box tree ([`Brep::faces_meeting`]); a face
//! that shares no vertex with the new face goes to `scx_check`'s certified crossing test
//! ([`scx_check::faces_cross_pairs`], `CF3`/`CF4`). A neighbour of a blend face goes there
//! only when the half-space test does not part them first ([`apart`]): where either face is a
//! plane and the other's box lies within the pair's coincidence of one closed side of it (an
//! end face square to a straight round, the usual case), no crossing past the coincidence is
//! possible and the pair is not asked. On a round of a block's edge no pair is left, and the
//! check is the boxes and two projections per end. A neighbour pair that is asked gets at
//! most `NEIGHBOUR_WORK` (2048 units) of the budget: a round that ends on a curved end face
//! (a blend net, a NURBS face) can take the crossing test far longer than the round itself,
//! and a pair it cannot decide within that is left undecided, which builds as any undecided
//! pair does.
//!
//! **The fit.** For a circular round of constant radius between two planes along a line (the
//! cylinder face), the section is the same at every station, and each part of the boundary
//! it meets that is parallel to the spine is a point or a circle in the section: a line edge
//! (a point `q`) of a crossed face is uncovered once the arc passes it, `|C(r) - q| = r`, and a
//! cylinder face of the same axis direction with the cavity inside it (a concave round's ball)
//! is cut once the arc reaches inside it, `|C(r) - c| = r - rho`. The ball's centre runs
//! straight out of the edge, `C(r) = E + r d` with `d = (m0 + m1) / (1 + m0.m1)` from the two
//! planes' normals toward the ball, so each is a quadratic in `r` and its larger root is the
//! size at which the arc reaches that obstacle. [`BreaksThrough::fit`] is the least such
//! root under the asked radius when every crossed face is a plane parallel or square to the
//! spine or such a cylinder: every size below it keeps clear of every obstacle found. Any
//! other crossed face, size or section gives no fit (`None`), not a guess.
//!
//! **Not decided here.** A pair the crossing test leaves undecided is not a refusal (the
//! blend is built, as before the check); a cavity wholly inside the region a round takes, with
//! no face crossing the new face, is not seen (a void shell left outside the body).

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide, VertexId};
use scx_check::{CheckError, Finding};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Section, Size};

use crate::{InsertError, MadeFace, MadeFill};

/// The new face that breaks through.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Breaker {
    /// A blend face: the input body's edge it rounds and the ask it answers.
    Round {
        /// The edge (as [`MadeFace::edge`]).
        edge: EdgeId,
        /// The ask (an index into the asks given).
        ask: usize,
    },
    /// A face of a setback corner's fill.
    Fill {
        /// The corner's vertex (as [`MadeFill::vertex`]).
        vertex: VertexId,
    },
}

/// A round, chamfer or fill whose new face runs through the cavity behind a wall (module
/// docs): the blended body would cross itself.
#[derive(Debug, Clone, PartialEq)]
pub struct BreaksThrough {
    by: Breaker,
    at: Point3,
    depth: Length,
    fit: Option<Length>,
}

impl BreaksThrough {
    /// The new face that breaks through.
    #[must_use]
    pub const fn by(&self) -> Breaker {
        self.by
    }

    /// A point of the crossing.
    #[must_use]
    pub const fn at(&self) -> Point3 {
        self.at
    }

    /// How far the crossing runs into both faces (the certified lower bound).
    #[must_use]
    pub const fn depth(&self) -> Length {
        self.depth
    }

    /// The radius at which the round reaches the cavity, where it has a closed form (module
    /// docs): every smaller radius keeps clear of what it crosses. `None` where no closed
    /// form is claimed.
    #[must_use]
    pub const fn fit(&self) -> Option<Length> {
        self.fit
    }
}

/// A blend face whose section cuts the interior of a face it shares a vertex with and that is
/// not one of its supports (module docs, row `BL28`): the blended body would cross itself.
#[derive(Debug, Clone, PartialEq)]
pub struct CutsNeighbour {
    by: Breaker,
    face: FaceId,
    at: Point3,
    depth: Length,
}

impl CutsNeighbour {
    /// The new face that cuts.
    #[must_use]
    pub const fn by(&self) -> Breaker {
        self.by
    }

    /// The face it cuts, in the blended body's ids.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// A point of the crossing.
    #[must_use]
    pub const fn at(&self) -> Point3 {
        self.at
    }

    /// How far the crossing runs into both faces (the certified lower bound).
    #[must_use]
    pub const fn depth(&self) -> Length {
        self.depth
    }
}

/// The most work the crossing test spends on one neighbour pair (row `BL28`, module docs).
const NEIGHBOUR_WORK: u64 = 2048;

/// Whether the faces `a` and `b` are proved not to cross past their coincidence by a plane
/// between them (module docs): one of them is a plane, and the other's box, shrunk by the
/// margin it was grown by, lies within the pair's coincidence `allowed` of one closed side of
/// it. The face then reaches no further than `allowed` past the plane, so whatever it meets
/// of the plane's face is a contact within the tolerance every operation intersects them to
/// (the crossing test's strip rule), never a crossing.
fn apart(body: &Brep, a: Face<'_>, b: Face<'_>) -> bool {
    let res = body.resolution();
    let acc = |f: Face<'_>| f.accuracy().unwrap_or(Accuracy::ZERO);
    let allowed = coincident(res, acc(a), acc(b)).mm();
    let side = |p: Face<'_>, q: Face<'_>| {
        let Surface::Plane(plane) = p.surface() else {
            return false;
        };
        let Some(bx) = q.bounding_box() else {
            return false;
        };
        let o = plane.point(Point2::new(0.0, 0.0));
        let [lo, hi] = bx.span_along(o, plane.normal(Point2::new(0.0, 0.0)).as_vec());
        // the margin `q`'s box was grown by (at most what `Face::bounding_box` added), less
        // a rounding of the projection's arithmetic
        let reach = [bx.min(), bx.max(), o]
            .iter()
            .flat_map(|p| p.to_array().map(f64::abs))
            .fold(1.0, f64::max);
        let grown = acc(q).length().mm() + res.zone().mm() - 64.0 * f64::EPSILON * reach;
        lo + grown >= -allowed || hi - grown <= allowed
    };
    side(a, b) || side(b, a)
}

/// The faces across a blend face's edges that lie on one of its supports' surfaces.
fn supports(face: Face<'_>, m: &MadeFace) -> BTreeSet<FaceId> {
    let on = m.blend().supports();
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .flat_map(|u| u.edge().uses())
        .map(scx_brep::Use::face)
        .filter(|f| f.id() != face.id() && on.iter().any(|s| s.surface() == f.surface()))
        .map(Face::id)
        .collect()
}

/// The vertices of a face's loops.
fn vertices(face: Face<'_>) -> BTreeSet<VertexId> {
    face.loops()
        .flat_map(|l| l.uses().map(|u| u.start().id()))
        .collect()
}

/// The room check of one pass (module docs) on its blended body `out`, whose new faces are
/// `made` and `fills`'.
///
/// # Errors
///
/// [`InsertError::BreaksThrough`] for a proved crossing (the lowest pair in `scx_check`'s
/// order), [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn room(
    out: &Brep,
    made: &[MadeFace],
    fills: &[MadeFill],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut new: Vec<(FaceId, Breaker)> = made
        .iter()
        .map(|m| {
            (
                m.face(),
                Breaker::Round {
                    edge: m.edge(),
                    ask: m.ask(),
                },
            )
        })
        .collect();
    for f in fills {
        new.extend(
            f.faces()
                .iter()
                .map(|&id| (id, Breaker::Fill { vertex: f.vertex() })),
        );
    }
    let mut pairs = BTreeSet::new();
    // (new face, neighbour) pairs asked under row BL28
    let mut neighbours = BTreeSet::new();
    let fresh: BTreeSet<FaceId> = new.iter().map(|&(id, _)| id).collect();
    for &(id, by) in &new {
        let Some(face) = out.face(id) else {
            continue;
        };
        let Some(bx) = face.bounding_box() else {
            continue;
        };
        let near = vertices(face);
        let round = match by {
            Breaker::Round { .. } => made.iter().find(|m| m.face() == id),
            Breaker::Fill { .. } => None,
        };
        let on = round.map(|m| supports(face, m));
        for other in out.faces_meeting(bx) {
            let o = other.id();
            if o == id || other.bounding_box().is_none() {
                continue;
            }
            if other
                .loops()
                .any(|l| l.uses().any(|u| near.contains(&u.start().id())))
            {
                let Some(on) = &on else {
                    continue;
                };
                if on.contains(&o) || fresh.contains(&o) || apart(out, face, other) {
                    continue;
                }
                neighbours.insert((id, o));
            }
            pairs.insert((id.min(o), id.max(o)));
        }
    }
    if pairs.is_empty() {
        return Ok(());
    }
    let lift = |e| match e {
        CheckError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
        _ => InsertError::Stopped,
    };
    let (near, far): (Vec<_>, Vec<_>) = pairs
        .into_iter()
        .partition(|&(a, b)| neighbours.contains(&(a, b)) || neighbours.contains(&(b, a)));
    let (mut found, _undecided) =
        scx_check::faces_cross_pairs(out, &far, budget, stop).map_err(lift)?;
    if !near.is_empty() {
        // row BL28's pairs share at most `NEIGHBOUR_WORK` each (module docs)
        let cap = NEIGHBOUR_WORK
            .saturating_mul(near.len() as u64)
            .min(budget.remaining());
        let mut share = Budget::new(cap);
        let (more, _undecided) =
            scx_check::faces_cross_pairs(out, &near, &mut share, stop).map_err(lift)?;
        // the share is at most what was left, so this charge fits
        let _ = budget.charge(share.used());
        found.extend(more);
    }
    let crossed: Vec<(FaceId, FaceId, Point3, f64)> = found
        .iter()
        .filter_map(|f| match f {
            Finding::FacesCross {
                a,
                b,
                witness,
                depth,
                ..
            } => Some((*a, *b, *witness, depth.lower())),
            _ => None,
        })
        .collect();
    let breaker = |id: FaceId| new.iter().find(|(f, _)| *f == id).map(|&(_, b)| b);
    let Some((face, by, other, at, depth)) = crossed.iter().find_map(|&(a, b, at, depth)| {
        breaker(a)
            .map(|by| (a, by, b, at, depth))
            .or_else(|| breaker(b).map(|by| (b, by, a, at, depth)))
    }) else {
        return Ok(());
    };
    // a neighbour pair holds one new face (the blend face that asked it) and one it did not make
    if neighbours.contains(&(face, other)) {
        return Err(InsertError::CutsNeighbour(Box::new(CutsNeighbour {
            by,
            face: other,
            at,
            depth: Length::from_mm(depth),
        })));
    }
    let across: Vec<FaceId> = crossed
        .iter()
        .filter_map(|&(a, b, _, _)| {
            if a == face {
                Some(b)
            } else if b == face {
                Some(a)
            } else {
                None
            }
        })
        .collect();
    let fit = made
        .iter()
        .find(|m| m.face() == face)
        .and_then(|m| fit(out, m, &across));
    Err(InsertError::BreaksThrough(Box::new(BreaksThrough {
        by,
        at,
        depth: Length::from_mm(depth),
        fit: fit.map(Length::from_mm),
    })))
}

/// A unit normal of an analytic face's surface at its uv origin.
fn normal_at_origin(s: &Surface) -> Option<Vec3> {
    match s {
        Surface::Plane(p) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
        Surface::Cylinder(c) => Some(c.normal(Point2::new(0.0, 0.0)).as_vec()),
        _ => None,
    }
}

/// The section's closed-form fit of a circular round between planes (module docs), against
/// the faces it crosses.
fn fit(out: &Brep, m: &MadeFace, across: &[FaceId]) -> Option<f64> {
    const SQUARE: f64 = 1e-9;
    let blend = m.blend();
    let (Size::Constant(r), Section::Circle) = (blend.size(), blend.section()) else {
        return None;
    };
    let r = r.mm();
    let face = out.face(m.face())?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return None;
    };
    let t = cyl.frame().z().as_vec();
    let o = cyl.frame().origin();
    let mut ms = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (m, s) in ms.iter_mut().zip(blend.supports().iter()) {
        let Surface::Plane(_) = s.surface() else {
            return None;
        };
        *m = normal_at_origin(s.surface())? * s.side().sign();
    }
    let [m0, m1] = ms;
    let c = m0.dot(m1);
    if !c.is_finite() || 1.0 + c <= SQUARE {
        return None;
    }
    let d = (m0 + m1) * (1.0 / (1.0 + c));
    let a = d.dot(d) - 1.0;
    if !a.is_finite() || a <= SQUARE {
        return None;
    }
    let e = o - d * r;
    // the face's run along the spine
    let along: Vec<f64> = vertices(face)
        .into_iter()
        .filter_map(|v| out.vertex(v).map(|v| (v.point() - o).dot(t)))
        .collect();
    let lo = along.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = along.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let flat = |v: Vec3| v - t * v.dot(t);
    // the larger root of `a x^2 + 2 b x + k = 0`
    let root = |b: f64, k: f64| {
        let disc = b * b - a * k;
        (disc >= 0.0).then(|| (-b + disc.sqrt()) / a)
    };
    let inside = |q: Point3| ms.iter().all(|m| (q - e).dot(*m) > 0.0);
    let mut best: Option<f64> = None;
    let mut take = |x: Option<f64>| {
        if let Some(x) = x
            && x < r
            && x > 0.0
        {
            best = Some(best.map_or(x, |b: f64| b.min(x)));
        }
    };
    for &id in across {
        let f = out.face(id)?;
        let n = normal_at_origin(f.surface())?;
        match f.surface() {
            Surface::Plane(_) if n.dot(t).abs() > 1.0 - SQUARE => continue,
            Surface::Plane(_) if n.dot(t).abs() < SQUARE => {}
            Surface::Cylinder(k) if k.frame().z().as_vec().dot(t).abs() > 1.0 - SQUARE => {
                // the cavity inside it: the material lies away from the axis
                let p = k.point(Point2::new(0.0, 0.0));
                let solid_front = f.shell(FaceSide::Front).region().is_solid();
                let into = if solid_front { n } else { n * -1.0 };
                let centre = k.frame().origin();
                if into.dot(flat(centre - p)) >= 0.0 || !inside(centre) {
                    return None;
                }
                let rho = k.radius().mm();
                let w = flat(e - centre);
                take(root(w.dot(d) + rho, w.dot(w) - rho * rho));
            }
            _ => return None,
        }
        // its line edges along the spine, within the face's run: points of the section
        for l in f.loops() {
            for u in l.uses() {
                let edge = u.edge();
                let EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval,
                } = edge.shape()
                else {
                    continue;
                };
                let dir = line.direction();
                if flat(dir).length() > SQUARE * dir.length() {
                    continue;
                }
                let ends = [interval.min(), interval.max()].map(|s| (line.point(s) - o).dot(t));
                if ends[0].max(ends[1]) <= lo || ends[0].min(ends[1]) >= hi {
                    continue;
                }
                let q = line.point(interval.mid());
                if !inside(q) {
                    continue;
                }
                let w = flat(e - q);
                take(root(w.dot(d), w.dot(w)));
            }
        }
    }
    best
}
