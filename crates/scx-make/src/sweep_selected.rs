// Written for solidcorex. Apache-2.0.
//! The sweep of a body's own faces, edges and vertices, each one dimension higher, kept in
//! the body (the pin's `non_manifold_sweep` and `non_manifold_rotational_sweep`,
//! `SmApiNonManifoldSweep` and `SmApiNonManifoldRotationalSweep`).
//!
//! Each selected entity sweeps a piece of its own, built exactly:
//!
//! - **A face** sweeps a solid. Under a slide it is the oblique prism of the face (the
//!   [`sweep_solid`](crate::sweep_solid) planar route's prism); under a turn it is the
//!   revolve of the face's region about the axis, which must lie in the face's plane.
//! - **An edge** sweeps a face: under a slide, the face between the edge and its moved copy
//!   (a plane for a line, a cylinder for a circle slid along its axis), bounded by the edge
//!   itself, the two segments its ends slide along and the moved copy.
//! - **A vertex** sweeps an edge: the segment of the slide, or the arc of the turn, from the
//!   vertex itself.
//!
//! The body and the faces' solids are kept together as one cellular body
//! ([`merge`](scx_boolean::merge)): every cell in some operand is solid and the faces between
//! two cells all stay (the wall where a face's solid meets the body). The edges' faces and
//! the vertices' edges are then written onto that body, on the body's own edge or vertex
//! and in the shell of the outside round it, as the pin's topology sweep writes them
//! (without its merge: what they cross is not cut). The body's own entities keep their
//! identity in the changes; the pieces' are new.
//!
//! **Refused, as the pin refuses them** (not upstream): a planar face of a solid slid into
//! its body ([`SweepSolidRefusal::IntoBody`]), an edge between two planar faces of a solid
//! slid into the body or along one of them ([`SweepSolidRefusal::OntoBody`]), and a face
//! that stays in its own plane ([`SweepSolidRefusal::InItsPlane`]: the pin refuses it under
//! a turn and its sweep builds nothing under a slide). The pin sweeps the whole B-rep when
//! nothing is selected; here that is [`SweepSolidRefusal::NothingSelected`], the whole
//! body's sweep being [`sweep_solid`](crate::sweep_solid). A turned edge, an edge slid other
//! than as a line or a circle along its axis, and a face turned about an axis off its plane
//! are not built yet, by name.

use scx_boolean::{Faces, Membership, NoItems, Rule, merge, order_fins};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, Face, FaceId, FaceRecord, FaceSide, Operand,
    ShellId, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::MakeError;
use crate::revolve::{Turn, revolve};
use crate::sweep_solid::{
    Motion, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, face_region, prism,
};

/// What [`sweep_selected`] sweeps: ids of the body's faces, edges and vertices.
#[derive(Debug, Clone, Copy, Default)]
pub struct Selection<'a> {
    /// Faces, each swept into a solid.
    pub faces: &'a [FaceId],
    /// Edges, each swept into a face.
    pub edges: &'a [EdgeId],
    /// Vertices, each swept into an edge.
    pub vertices: &'a [VertexId],
}

/// The slide or turn a selection is swept by, checked.
#[derive(Debug, Clone, Copy)]
enum Move {
    Slide(Vec3),
    Turn {
        origin: Point3,
        /// Unit.
        axis: Vec3,
        angle: f64,
    },
}

/// Sweeps `selection` of `body` by `motion`, each entity one dimension higher, and keeps the
/// pieces in the body as cells of their own (module docs). The changes are against `body`.
///
/// # Errors
///
/// - [`SweepSolidRefusal::NothingSelected`] for an empty selection,
///   [`SweepSolidRefusal::NotInBody`] for an id not in `body`.
/// - [`SweepSolidRefusal::Motion`] for a slide not finite or not longer than the
///   resolution, [`SweepSolidRefusal::Turn`] for a turn not finite or with a zero axis.
/// - [`SweepSolidUnsupported::SelectionMotion`] for a screw or a composed motion.
/// - For a face: [`SweepSolidRefusal::IntoBody`], [`SweepSolidRefusal::InItsPlane`],
///   [`SweepSolidUnsupported::Surface`] for one not planar,
///   [`SweepSolidUnsupported::OffMeridian`] for one turned about an axis outside its
///   plane, [`SweepSolidUnsupported::Edge`] for an edge neither a line nor a circle, and
///   the prism's or the revolve's errors ([`SweepSolidError::Make`]).
/// - For an edge: [`SweepSolidRefusal::OntoBody`], [`SweepSolidUnsupported::TurnedEdge`]
///   under a turn, [`SweepSolidUnsupported::SlidEdge`] for one other than a line or a
///   circle slid along its axis, and its face's pcurves' errors ([`SweepSolidError::Make`]).
/// - For a vertex: [`SweepSolidRefusal::OnAxis`].
/// - The merge's errors ([`SweepSolidError::Boolean`]), and [`SweepSolidError::Finish`]
///   when the body with the edges' faces and the vertices' edges written does not finish.
pub fn sweep_selected(
    body: &Brep,
    selection: &Selection<'_>,
    motion: &Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, SweepSolidError> {
    cx.stop.check().map_err(MakeError::from)?;
    if selection.faces.is_empty() && selection.edges.is_empty() && selection.vertices.is_empty() {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::NothingSelected));
    }
    let zone = cx.doc.resolution().zone();
    let step = checked(motion, zone)?;
    let missing = |entity| SweepSolidError::Refused(SweepSolidRefusal::NotInBody { entity });
    // Every check before any build: a refusal costs no piece.
    let mut faces = Vec::with_capacity(selection.faces.len());
    for &f in selection.faces {
        let face = body.face(f).ok_or_else(|| missing(Entity::Face(f)))?;
        check_face(face, step, zone.mm())?;
        faces.push(face);
    }
    let mut edges = Vec::with_capacity(selection.edges.len());
    for &e in selection.edges {
        body.edge(e).ok_or_else(|| missing(Entity::Edge(e)))?;
        edges.push(check_edge(body, e, step, zone.mm())?);
    }
    for &v in selection.vertices {
        let p = body
            .vertex(v)
            .ok_or_else(|| missing(Entity::Vertex(v)))?
            .point();
        if let Move::Turn { origin, axis, .. } = step
            && off_axis(p, origin, axis) <= zone.mm()
        {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v,
            }));
        }
    }
    // The faces' solids, kept with the body as cells.
    let merged = if faces.is_empty() {
        None
    } else {
        let mut pieces: Vec<Brep> = Vec::with_capacity(faces.len());
        for face in faces {
            cx.stop.check().map_err(MakeError::from)?;
            pieces.push(face_piece(face, step, cx)?);
        }
        let mut operands: Vec<&Brep> = Vec::with_capacity(1 + pieces.len());
        operands.push(body);
        operands.extend(pieces.iter());
        let cells = merge(&operands, cx).map_err(SweepSolidError::Boolean)?;
        let in_some = |m: Membership| m != Membership::NONE;
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &in_some,
            faces: Faces::Where(&every),
        };
        Some(cells.select(&rule, cx).map_err(SweepSolidError::Boolean)?)
    };
    if selection.edges.is_empty() && selection.vertices.is_empty() {
        return merged.ok_or(SweepSolidError::Defect {
            why: "a selection of faces made no cells",
        });
    }
    // The edges' faces and the vertices' edges, written on the body (or on the cells, whose
    // changes keep the body's ids).
    let base = merged.as_ref().map_or(body, |d| &d.body);
    let mut draft = base.edit();
    for (e, (curve, interval)) in selection.edges.iter().zip(&edges) {
        cx.stop.check().map_err(MakeError::from)?;
        attach_edge(base, &mut draft, *e, curve, *interval, step, cx)?;
    }
    for &v in selection.vertices {
        attach_vertex(base, &mut draft, v, step)?;
    }
    let (out, written) = draft
        .finish(cx.doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(match merged {
        Some(done) => {
            let changes = done.changes.then(written, &out, |o: Operand| o);
            Done::new(out, changes, done.report)
        }
        None => Done::new(out, written, Report::empty(0)),
    })
}

/// The motion as a slide or a turn, or why it is neither.
fn checked(motion: &Motion, zone: Length) -> Result<Move, SweepSolidError> {
    match *motion {
        Motion::Translate(v) => {
            if v.is_finite() && v.length() > zone.mm() {
                Ok(Move::Slide(v))
            } else {
                Err(SweepSolidError::Refused(SweepSolidRefusal::Motion {
                    vector: [v.x, v.y, v.z],
                    floor: zone,
                }))
            }
        }
        Motion::Turn {
            origin,
            axis,
            angle,
        } => {
            let refused = SweepSolidError::Refused(SweepSolidRefusal::Turn {
                origin: [origin.x, origin.y, origin.z],
                axis: [axis.x, axis.y, axis.z],
                angle,
            });
            if !(origin.is_finite() && angle.is_finite() && angle != 0.0) {
                return Err(refused);
            }
            let unit = axis.normalized().ok_or(refused)?;
            Ok(Move::Turn {
                origin,
                axis: unit.as_vec(),
                angle,
            })
        }
        _ => Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::SelectionMotion,
        )),
    }
}

/// `p`'s distance from the line through `origin` along the unit `axis`.
fn off_axis(p: Point3, origin: Point3, axis: Vec3) -> f64 {
    let d = p - origin;
    (d - axis * d.dot(axis)).length()
}

/// A planar face's plane normal, and its outward normal when it bounds a solid on one side
/// only.
fn normals(face: Face<'_>) -> Result<(Vec3, Option<Vec3>), SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Surface { face: face.id() },
        ));
    };
    let n = plane.frame().z().as_vec();
    let solid = |side| face.shell(side).region().is_solid();
    let outward = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(n),
        (true, false) => Some(-n),
        _ => None,
    };
    Ok((n, outward))
}

/// The refusals of a face, before anything is built.
fn check_face(face: Face<'_>, step: Move, zone: f64) -> Result<(), SweepSolidError> {
    let (n, outward) = normals(face)?;
    let id = face.id();
    match step {
        Move::Slide(v) => {
            if let Some(out) = outward
                && v.dot(out) < -zone
            {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::IntoBody {
                    face: id,
                    depth: -v.dot(out),
                }));
            }
            let drift = v.dot(n).abs();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
        }
        Move::Turn { origin, axis, .. } => {
            let corners = face
                .bounding_box()
                .ok_or(SweepSolidError::Defect {
                    why: "a selected face has no box",
                })?
                .corners();
            // The farthest the face reaches from the axis: distance to a line is convex, so
            // a box's corners bound it over the box.
            let reach = corners
                .iter()
                .map(|&c| off_axis(c, origin, axis))
                .fold(0.0_f64, f64::max);
            // A turn moves a point at distance `r` by a vector square to the axis and at
            // most `2 r` long, whose part along `n` is at most `2 r |n x a|` (the pin's bound).
            let drift = 2.0 * reach * n.cross(axis).length();
            if drift <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::InItsPlane {
                    face: id,
                    drift,
                }));
            }
            let Surface::Plane(plane) = face.surface() else {
                return Err(SweepSolidError::Defect {
                    why: "a checked face is not planar",
                });
            };
            let height = (origin - plane.frame().origin()).dot(n).abs();
            if height > zone || n.dot(axis).abs() * reach > zone {
                return Err(SweepSolidError::Unsupported(
                    SweepSolidUnsupported::OffMeridian { face: id },
                ));
            }
        }
    }
    Ok(())
}

/// The refusals of an edge, before anything is built, and its curve and interval.
fn check_edge(
    body: &Brep,
    e: EdgeId,
    step: Move,
    zone: f64,
) -> Result<(Curve, Extent1d), SweepSolidError> {
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a checked edge is gone",
    })?;
    let Move::Slide(v) = step else {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::TurnedEdge { edge: e },
        ));
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SweepSolidError::Defect {
            why: "a selected edge is collapsed",
        });
    };
    // Built: a line, and a circle slid along its axis (the face is a plane or a cylinder).
    let built = match curve {
        Curve::Line(_) => true,
        Curve::Circle(c) => v.cross(c.frame().z().as_vec()).length() <= zone,
        _ => false,
    };
    if !built {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::SlidEdge { edge: e },
        ));
    }
    let fins: Vec<_> = edge.fins().collect();
    if let [a, b] = fins.as_slice() {
        let outward = |f: FaceId| -> Result<Option<Vec3>, SweepSolidError> {
            let face = body.face(f).ok_or(SweepSolidError::Defect {
                why: "a fin's face is gone",
            })?;
            match face.surface() {
                Surface::Plane(_) => Ok(normals(face)?.1),
                _ => Ok(None),
            }
        };
        if let (Some(n1), Some(n2)) = (outward(a.face)?, outward(b.face)?) {
            // Near the edge the body lies on the inner side of both planes where the edge is
            // convex, and of at least one where it is concave: a slide whose parts along
            // both outward normals are within the resolution moves the edge into the body
            // or along a face (the pin's rule; a concave edge slid out of one face is left to
            // the merge).
            let out = v.dot(n1).max(v.dot(n2));
            if out <= zone {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::OntoBody {
                    edge: e,
                    outward: out,
                }));
            }
        }
    }
    Ok((curve.clone(), *interval))
}

/// A face's solid.
fn face_piece(face: Face<'_>, step: Move, cx: &mut Cx<'_>) -> Result<Brep, SweepSolidError> {
    match step {
        Move::Slide(v) => prism(face, v, cx)?.ok_or(SweepSolidError::Defect {
            why: "a checked face's prism is flat",
        }),
        Move::Turn {
            origin,
            axis,
            angle,
        } => {
            let (n, _) = normals(face)?;
            // The region in the meridian plane: the frame's y the axis, its z the face's
            // normal, so its x runs out from the axis in the face's plane.
            let frame = Frame::new(origin, n, axis.cross(n)).ok_or(SweepSolidError::Defect {
                why: "a meridian frame has parallel axes",
            })?;
            let region = face_region(face, &frame, cx.doc.resolution())?;
            let turn = if angle.abs() >= core::f64::consts::TAU {
                Turn::Full
            } else if angle > 0.0 {
                Turn::Partial {
                    from: 0.0,
                    to: angle,
                }
            } else {
                Turn::Partial {
                    from: angle,
                    to: 0.0,
                }
            };
            Ok(revolve(&region, &frame, turn, cx)?.body)
        }
    }
}

/// The shell of the outside next to `face`, if either side of it is outside.
fn void_shell(face: Face<'_>) -> Option<ShellId> {
    [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|side| face.shell(side))
        .find(|sh| !sh.region().is_solid())
        .map(scx_brep::Shell::id)
}

/// The shell of the outside a new piece at the edge `e` of `body` joins.
fn shell_at_edge(body: &Brep, e: EdgeId) -> Result<ShellId, SweepSolidError> {
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    for fin in edge.fins() {
        if let Some(sh) = body.face(fin.face).and_then(void_shell) {
            return Ok(sh);
        }
    }
    // A wire edge: the shell that holds it.
    body.shells()
        .find(|sh| sh.record().wires.contains(&e))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected edge has no outside beside it",
        })
}

/// The shell of the outside a new edge at the vertex `v` of `body` joins.
fn shell_at_vertex(body: &Brep, v: VertexId) -> Result<ShellId, SweepSolidError> {
    if let Some(e) = body.edges().find(|e| e.ends().contains(&v)) {
        return shell_at_edge(body, e.id());
    }
    body.shells()
        .find(|sh| sh.record().lone_vertices.contains(&v))
        .map(scx_brep::Shell::id)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex has no shell",
        })
}

/// A straight edge from `a` to `b`, over `[0, 1]`.
fn segment(
    draft: &mut Draft,
    a: VertexId,
    p: Point3,
    b: VertexId,
    q: Point3,
) -> Result<EdgeId, SweepSolidError> {
    let line = Line::new(p, q - p).map_err(MakeError::from)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(SweepSolidError::Defect {
        why: "the unit interval",
    })?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            },
            [a, b],
        ))
        .map_err(MakeError::from)?)
}

/// Writes the face the edge `e` (its curve and interval in `body`) sweeps under the slide
/// onto `draft`: on the body's edge, with the segments its ends slide along and the edge's
/// moved copy, in the outside's shell at the edge.
fn attach_edge(
    body: &Brep,
    draft: &mut Draft,
    e: EdgeId,
    curve: &Curve,
    interval: Extent1d,
    step: Move,
    cx: &Cx<'_>,
) -> Result<(), SweepSolidError> {
    let doc = cx.doc;
    let zone = doc.resolution().zone().mm();
    let Move::Slide(v) = step else {
        return Err(SweepSolidError::Defect {
            why: "a turned edge passed its check",
        });
    };
    let edge = body.edge(e).ok_or(SweepSolidError::Defect {
        why: "a selected edge is gone from the cells",
    })?;
    let [a, b] = edge.ends();
    let (p, q) = (edge.start().point(), edge.end().point());
    // The surface, and whether the loop edge, side at the end, copy back, side at the
    // start runs counter-clockwise seen from its front.
    let unsupported = SweepSolidError::Unsupported(SweepSolidUnsupported::SlidEdge { edge: e });
    let (surface, forward) = match curve {
        Curve::Line(_) => {
            // `z = d x v`: in the frame `(d, z x d)` the slide has a positive `y`, so the loop
            // `p, q, q + v, p + v` runs counter-clockwise.
            let d = q - p;
            let frame = Frame::new(p, d.cross(v), d).ok_or(unsupported)?;
            (Surface::Plane(Plane::new(frame)), true)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let z = f.z().as_vec();
            if v.cross(z).length() > zone {
                return Err(unsupported);
            }
            // `u` runs counter-clockwise about `z` and `v` along it: the loop runs
            // counter-clockwise when the edge does and the slide goes up `z`, or neither.
            let ccw = c.sense() == Sense::Forward;
            let up = v.dot(z) > 0.0;
            let cyl = Cylinder::new(*f, c.radius(), Sense::Forward).map_err(MakeError::from)?;
            (Surface::Cylinder(cyl), ccw == up)
        }
        _ => return Err(unsupported),
    };
    let (moved, shift) = curve
        .transformed(&Affine::translation(v))
        .map_err(MakeError::from)?;
    let far = shift.extent(interval).ok_or(SweepSolidError::Defect {
        why: "a slid edge's interval overflows",
    })?;
    let p2 = draft
        .add_vertex(VertexRecord::new(p + v))
        .map_err(MakeError::from)?;
    let closed = a == b;
    let q2 = if closed {
        p2
    } else {
        draft
            .add_vertex(VertexRecord::new(q + v))
            .map_err(MakeError::from)?
    };
    let copy = draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: moved,
                interval: far,
            },
            [p2, q2],
        ))
        .map_err(MakeError::from)?;
    let side_p = segment(draft, a, p, p2, p + v)?;
    let side_q = if closed {
        side_p
    } else {
        segment(draft, b, q, q2, q + v)?
    };
    let mut uses = vec![
        (e, Sense::Forward),
        (side_q, Sense::Forward),
        (copy, Sense::Reversed),
        (side_p, Sense::Reversed),
    ];
    if !forward {
        uses.reverse();
        for u in &mut uses {
            u.1 = u.1.reversed();
        }
    }
    let shell = shell_at_edge(body, e)?;
    let records = draft
        .exact_loops(&surface, &[uses], doc)
        .map_err(MakeError::from)?;
    draft
        .add_face(FaceRecord::new(surface, [shell, shell], records))
        .map_err(MakeError::from)?;
    // The sheet ends at the edge, so its fin goes between the body's two by angle.
    order_fins(draft, e, true, zone).map_err(SweepSolidError::Boolean)
}

/// Writes the edge the vertex `v` of `body` sweeps onto `draft`, as a wire from the vertex
/// in the outside's shell at it: the slide's segment, or the turn's arc (a whole circle on
/// the vertex alone for a whole turn or more).
fn attach_vertex(
    body: &Brep,
    draft: &mut Draft,
    v: VertexId,
    step: Move,
) -> Result<(), SweepSolidError> {
    let p = body
        .vertex(v)
        .ok_or(SweepSolidError::Defect {
            why: "a selected vertex is gone from the cells",
        })?
        .point();
    let edge = match step {
        Move::Slide(d) => {
            let q = draft
                .add_vertex(VertexRecord::new(p + d))
                .map_err(MakeError::from)?;
            segment(draft, v, p, q, p + d)?
        }
        Move::Turn {
            origin,
            axis,
            angle,
        } => {
            let centre = origin + axis * (p - origin).dot(axis);
            let out = p - centre;
            let frame = Frame::new(centre, axis, out).ok_or(SweepSolidError::Defect {
                why: "a vertex's turn frame has parallel axes",
            })?;
            let circle = Circle::new(frame, Length::from_mm(out.length()), Sense::Forward)
                .map_err(MakeError::from)?;
            let tau = core::f64::consts::TAU;
            let whole = angle.abs() >= tau;
            let span = angle.clamp(-tau, tau);
            let interval = if whole {
                Extent1d::new(0.0, tau)
            } else {
                Extent1d::new(span.min(0.0), span.max(0.0))
            }
            .ok_or(SweepSolidError::Defect {
                why: "a turned vertex's interval",
            })?;
            // The arc starts on the vertex for a positive turn and ends there for a negative.
            let ends = if whole {
                [v, v]
            } else {
                let q = draft
                    .add_vertex(VertexRecord::new(circle.point(span)))
                    .map_err(MakeError::from)?;
                if span > 0.0 { [v, q] } else { [q, v] }
            };
            draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Circle(circle),
                        interval,
                    },
                    ends,
                ))
                .map_err(MakeError::from)?
        }
    };
    let shell = shell_at_vertex(body, v)?;
    draft
        .shell_mut(shell)
        .ok_or(SweepSolidError::Defect {
            why: "the outside's shell is gone",
        })?
        .wires
        .push(edge);
    Ok(())
}
