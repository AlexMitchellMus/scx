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
//! **Cost.** Each new face's box against the body's box tree ([`Brep::faces_meeting`]); a face
//! that shares a vertex with the new face is its support, an end face, a neighbouring blend or
//! a fill side, and is not asked (those meet it along an edge or a point by construction; a
//! section that cuts a neighbour's interior is row `BL28`'s). Only the pairs left go to
//! `scx_check`'s certified crossing test ([`scx_check::faces_cross_pairs`], `CF3`/`CF4`): on a
//! round of a block's edge none is left, and the check is the boxes alone.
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
use scx_num::units::Length;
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
    for &(id, _) in &new {
        let Some(face) = out.face(id) else {
            continue;
        };
        let Some(bx) = face.bounding_box() else {
            continue;
        };
        let near = vertices(face);
        for other in out.faces_meeting(bx) {
            let o = other.id();
            if o == id || other.bounding_box().is_none() {
                continue;
            }
            if other
                .loops()
                .any(|l| l.uses().any(|u| near.contains(&u.start().id())))
            {
                continue;
            }
            pairs.insert((id.min(o), id.max(o)));
        }
    }
    if pairs.is_empty() {
        return Ok(());
    }
    let pairs: Vec<_> = pairs.into_iter().collect();
    let (found, _undecided) =
        scx_check::faces_cross_pairs(out, &pairs, budget, stop).map_err(|e| match e {
            CheckError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
            _ => InsertError::Stopped,
        })?;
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
    let Some((face, by, at, depth)) = crossed.iter().find_map(|&(a, b, at, depth)| {
        breaker(a)
            .map(|by| (a, by, at, depth))
            .or_else(|| breaker(b).map(|by| (b, by, at, depth)))
    }) else {
        return Ok(());
    };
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
