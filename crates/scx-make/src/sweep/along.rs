// Written for solidcorex. Apache-2.0.
//! The sweep by laws along a smooth path of lines and arcs (task CO31): the profile
//! perpendicular to the path, twisted and scaled in proportion to the arc length, its walls
//! faces on the procedural path sweep ([`scx_surface::PathMotion`], research 77 `PK3b`).
//!
//! - **One motion for every wall.** Each profile segment's wall is the procedural sweep of
//!   that segment by one [`PathMotion`]: the definition is the law exactly (the placement at
//!   every arc length), and the net is `FT7`'s fit within the resolution's approximation
//!   tolerance, carrying its own proof ([`scx_surface::Procedural::proof`]).
//! - **A wall's face** is the `uv` rectangle `[0, L] x [v0, v1]` of its surface, `L` the
//!   path's length. Its generator runs against the profile loop, so the surface's natural
//!   normal (`dS/du x dS/dv`, the tangent crossed with the generator's travel) faces away
//!   from the solid for the counter-clockwise outer loop and the clockwise holes alike.
//! - **Edges.** The profile at the start is the generator itself; at the end it is the
//!   generator placed by the end's [`Placement`] (a similarity, so a line stays a line over
//!   `[0, 1]`, a circle a circle over the same angles and an arc's rational form its image).
//!   A profile vertex's path is the net's row through it on the wall whose generator starts
//!   there: on that wall exactly the net's, on the wall ending there within both nets'
//!   bounds of it, since both are within their bound of the one definition curve.
//! - **Caps** are the profile at each end, in the planes square to the path there.
//!
//! The pin builds a sweep with laws by skinning sections at stations (`sweep_stations`),
//! which carries no bound between them, and refuses an arc with an end scale ("ledger
//! path-scaled"); this build carries the law itself.

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Document, EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::certified::{Bounded, Verdict, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{PathMotion, Plane, Procedural, ProceduralError, Surface, SurfaceError, Sweep};

use super::{Placement, Shape};
use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{given, loops_of, segment_nurbs};
use crate::frames::{G1_TANGENTS, Path, Piece, Stop, frames};
use crate::screw::{arc_nurbs, circle_nurbs};
use crate::sweep::walls::{Run, SweepFaces, farthest, rail_length};

/// One wall: its generator (running against the loop), the generator's range, and the
/// generator placed at the path's end over the same range.
struct Wall {
    generator: Curve,
    range: Extent1d,
    end: Curve,
}

/// A profile loop: its walls in the stored order, its vertices' points at the start and
/// at the end (vertex `i` at the start of stored segment `i`), and where each wall goes in
/// [`SweepFaces::walls`].
struct Lp {
    walls: Vec<Wall>,
    starts: Vec<Point3>,
    ends: Vec<Point3>,
    given: Vec<usize>,
}

/// A procedural error from a motion already checked: the caller's defect never, ours.
fn procedural(e: ProceduralError) -> MakeError {
    MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e)))
}

fn interval(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval))
}

/// Sweeps `profile`, placed in `plane`'s `x, y` plane at the path's start, along the smooth
/// open `path` of lines and arcs by `shape` (perpendicular), with `end` the end's placement.
///
/// # Errors
///
/// - [`Unsupported::HelixPiece`] for a helix piece (module [`super`]'s docs).
/// - [`Refusal::Placement`] when `plane` is not at the path's start along its tangent.
/// - [`Refusal::TightArc`] when the profile, at its largest along the path, reaches an arc
///   piece's axis; [`Refusal::ArcTurn`] for an arc piece of a whole turn or more.
/// - [`Unsupported::Segment`] for a profile segment of a kind [`segment_nurbs`] does not
///   take.
/// - A [`Defect`] when a surface or the body does not finish, or [`MakeError::Full`].
pub(super) fn build(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    shape: &Shape,
    (at, placed): (&[f64], &[Placement]),
    doc: Document,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = doc.resolution();
    let end = placed.last().ok_or(MakeError::Defect(Defect::Interval))?;
    let zone = res.zone().mm();
    for (i, (piece, ..)) in path.joints().enumerate() {
        if matches!(piece, Piece::Helix { .. }) {
            return Err(MakeError::Unsupported(Unsupported::HelixPiece { piece: i }));
        }
    }
    let [first] = *frames(path, &[Stop::At(0.0)])
        .map_err(|e| MakeError::Defect(Defect::Station(e)))?
        .as_slice()
    else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let offset = plane.origin().distance(first.at);
    let tilt = (*plane.z() - first.tangent.as_vec()).length();
    if !(offset <= zone && tilt <= G1_TANGENTS) {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    let (x, y) = (*plane.x(), *plane.y());
    let lift = |q: Point2| plane.origin() + (x * q.x + y * q.y);
    let place = |q: Point2| end.place(lift(q));

    // The profile at its largest stays off every arc's axis: a twist turns it, so its
    // farthest point is the reach in every direction.
    // Every piece moves each profile vertex provably farther than the resolution, the plain
    // route's rule (SW1): the chords between the stations inside the piece (its ends among
    // them) bound the vertex's path from below, each certified by `rail_length`. A shorter
    // piece is refused by name, never built a resolution long.
    let joints: Vec<f64> = path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
    // The path's own point with the vertices: the plain route's edges along a line piece
    // are exactly the piece long, whatever the twist does to a vertex.
    let vertices: Vec<Point3> = core::iter::once(profile.outer())
        .chain(profile.holes())
        .flat_map(|l| l.segments().iter().map(|s| lift(s.start())))
        .chain([plane.origin()])
        .collect();
    for (p, ends) in joints.windows(2).enumerate() {
        let [f0, f1] = *ends else { continue };
        let inside: Vec<&Placement> = at
            .iter()
            .zip(placed)
            .filter(|&(&f, _)| f >= f0 && f <= f1)
            .map(|(_, pl)| pl)
            .collect();
        for &q in &vertices {
            let mut length = Bounded {
                value: 0.0,
                bound: 0.0,
            };
            for w in inside.windows(2) {
                let [a, b] = *w else { continue };
                let l = rail_length(Run::Line, a.place(q), b.place(q));
                length.value += l.value;
                length.bound += l.bound;
            }
            // the sum's own roundings, one a term
            length.bound += gamma(inside.len()) * length.value;
            if length.above(zone) != Verdict::Yes {
                return Err(MakeError::Refused(Refusal::ShortPiece {
                    piece: p,
                    length: length.value,
                }));
            }
        }
    }

    let outer = profile.outer().segments();
    let largest = farthest(outer) * shape.end_scale.max(1.0);
    for (i, (piece, ..)) in path.joints().enumerate() {
        if let Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } = *piece
        {
            let d = start - centre;
            let radius = (d - axis.as_vec() * axis.as_vec().dot(d)).length();
            if (radius - largest).is_nan() || radius - largest <= zone {
                return Err(MakeError::Refused(Refusal::TightArc {
                    piece: i,
                    radius,
                    reach: largest,
                }));
            }
            if angle.is_nan() || angle >= TAU {
                return Err(MakeError::Refused(Refusal::ArcTurn { piece: i, angle }));
            }
        }
    }

    let unit = interval(0.0, 1.0)?;
    let mut loops = Vec::new();
    for (lp, turned, id) in loops_of(profile) {
        let segments = lp.segments();
        let n = segments.len();
        let mut walls = Vec::with_capacity(n);
        for (i, s) in segments.iter().enumerate() {
            let wall = match *s {
                Segment::Line { start, end: e } => Wall {
                    generator: Curve::Line(Line::new(lift(e), lift(start) - lift(e))?),
                    range: unit,
                    end: Curve::Line(Line::new(place(e), place(start) - place(e))?),
                },
                Segment::Arc {
                    centre,
                    start,
                    end: e,
                    sense,
                } => Wall {
                    generator: Curve::Nurbs(Arc::new(arc_nurbs(
                        centre,
                        e,
                        start,
                        sense.reversed(),
                        &lift,
                    )?)),
                    range: unit,
                    end: Curve::Nurbs(Arc::new(arc_nurbs(
                        centre,
                        e,
                        start,
                        sense.reversed(),
                        &place,
                    )?)),
                },
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                } => {
                    // The four rational quarter arcs over `[0, 1]`: the procedural sweep's
                    // own parameter of a circle generator, so the rims and the walls'
                    // pcurves share it.
                    let b = y * (radius * sense.reversed().sign());
                    let a = x * radius;
                    Wall {
                        generator: Curve::Nurbs(Arc::new(circle_nurbs(lift(centre), a, b)?)),
                        range: unit,
                        end: Curve::Nurbs(Arc::new(circle_nurbs(
                            place(centre),
                            end.apply(a),
                            end.apply(b),
                        )?)),
                    }
                }
                // An ellipse arc, a cubic, a hyperbola arc or a Bézier: its exact NURBS form,
                // run from its end as the others are (PF1045).
                _ => {
                    let at = given(id, turned, n, i);
                    let back = s.reversed();
                    let generator = segment_nurbs(&back, &|q| lift(q).to_array(), at)?;
                    let range = generator.domain();
                    Wall {
                        generator: Curve::Nurbs(Arc::new(generator)),
                        range,
                        end: Curve::Nurbs(Arc::new(segment_nurbs(
                            &back,
                            &|q| place(q).to_array(),
                            at,
                        )?)),
                    }
                }
            };
            walls.push(wall);
        }
        let starts: Vec<Point3> = segments.iter().map(|s| lift(s.start())).collect();
        let ends: Vec<Point3> = segments.iter().map(|s| place(s.start())).collect();
        let given = (0..n).map(|i| given(id, turned, n, i).segment).collect();
        loops.push(Lp {
            walls,
            starts,
            ends,
            given,
        });
    }

    let motion =
        PathMotion::new(path.clone(), shape.twist, shape.end_scale, res).map_err(procedural)?;
    let length = path.length();
    let along = interval(0.0, length)?;
    let mut asm = Assembly::new(&doc)?;
    let mut faces = Vec::with_capacity(loops.len());
    let mut start_rims: Vec<Vec<EdgeId>> = Vec::with_capacity(loops.len());
    let mut end_rims: Vec<Vec<EdgeId>> = Vec::with_capacity(loops.len());
    for lp in &loops {
        let n = lp.walls.len();
        let mut surfaces = Vec::with_capacity(n);
        for w in &lp.walls {
            let s = Sweep::new(&w.generator, w.range, motion.clone())
                .and_then(Procedural::new)
                .map_err(procedural)?;
            surfaces.push(Arc::new(s));
        }
        let mut v0: Vec<VertexId> = Vec::with_capacity(n);
        let mut v1: Vec<VertexId> = Vec::with_capacity(n);
        for (a, b) in lp.starts.iter().zip(&lp.ends) {
            v0.push(asm.vertex(*a)?);
            v1.push(asm.vertex(*b)?);
        }
        let at = |v: &[VertexId], i: usize| {
            v.get(i % n.max(1))
                .copied()
                .ok_or(MakeError::Defect(Defect::Interval))
        };
        // Vertex `j`'s path: the row of the net of wall `j - 1`, whose generator starts
        // there (segment `j - 1` ends at vertex `j`).
        let mut paths = Vec::with_capacity(n);
        for j in 0..n {
            let w = (j + n - 1) % n;
            let (s, wall) = surfaces
                .get(w)
                .zip(lp.walls.get(w))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let row = s
                .net()
                .iso(ParamAxis::V, wall.range.min())
                .map_err(|e| procedural(ProceduralError::Net(e)))?;
            paths.push(asm.edge(
                Curve::Nurbs(Arc::new(row)),
                along,
                [at(&v0, j)?, at(&v1, j)?],
            )?);
        }
        let mut rims0 = Vec::with_capacity(n);
        let mut rims1 = Vec::with_capacity(n);
        for (i, w) in lp.walls.iter().enumerate() {
            // The generator of segment `i` runs from vertex `i + 1` to vertex `i`.
            rims0.push(asm.edge(w.generator.clone(), w.range, [at(&v0, i + 1)?, at(&v0, i)?])?);
            rims1.push(asm.edge(w.end.clone(), w.range, [at(&v1, i + 1)?, at(&v1, i)?])?);
        }
        let mut per: Vec<Option<FaceId>> = vec![None; n];
        for (i, (w, s)) in lp.walls.iter().zip(&surfaces).enumerate() {
            let pc = |o: Point2, d: Vec2, iv: Extent1d| -> Result<UseGeom, MakeError> {
                Ok(UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(o, d)?),
                    interval: iv,
                })
            };
            let (lo, hi) = (w.range.min(), w.range.max());
            let get = |v: &[EdgeId], k: usize| {
                v.get(k % n.max(1))
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))
            };
            let u_dir = Vec2::new(1.0, 0.0);
            let v_dir = Vec2::new(0.0, 1.0);
            let uses = vec![
                EdgeUse::new(
                    get(&paths, i + 1)?,
                    Sense::Forward,
                    pc(Point2::new(0.0, lo), u_dir, along)?,
                ),
                EdgeUse::new(
                    get(&rims1, i)?,
                    Sense::Forward,
                    pc(Point2::new(length, 0.0), v_dir, w.range)?,
                ),
                EdgeUse::new(
                    get(&paths, i)?,
                    Sense::Reversed,
                    pc(Point2::new(0.0, hi), u_dir, along)?,
                ),
                EdgeUse::new(
                    get(&rims0, i)?,
                    Sense::Reversed,
                    pc(Point2::new(0.0, 0.0), v_dir, w.range)?,
                ),
            ];
            let face = asm.face_records(
                Surface::Procedural(Arc::clone(s)),
                vec![LoopRecord::new(uses)],
            )?;
            let slot = lp
                .given
                .get(i)
                .and_then(|&g| per.get_mut(g))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            *slot = Some(face);
        }
        faces.push(
            per.into_iter()
                .collect::<Option<Vec<_>>>()
                .ok_or(MakeError::Defect(Defect::Interval))?,
        );
        start_rims.push(rims0);
        end_rims.push(rims1);
    }

    // The caps: the start's front back along the path, the end's on along it. The rims
    // run against each loop, which is clockwise seen from the start cap's front.
    let t_end = end.apply(first.tangent.as_vec());
    let start_frame = Frame::new(first.at, first.tangent.as_vec() * -1.0, x)
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let end_frame = Frame::new(end.place(first.at), t_end, end.apply(x))
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let start_loops: Vec<Vec<(EdgeId, Sense)>> = start_rims
        .iter()
        .map(|r| r.iter().rev().map(|&e| (e, Sense::Forward)).collect())
        .collect();
    let end_loops: Vec<Vec<(EdgeId, Sense)>> = end_rims
        .iter()
        .map(|r| r.iter().map(|&e| (e, Sense::Reversed)).collect())
        .collect();
    let start = asm.face(Surface::Plane(Plane::new(start_frame)), &start_loops)?;
    let end_cap = asm.face(Surface::Plane(Plane::new(end_frame)), &end_loops)?;
    Ok(Made {
        body: asm.finish()?,
        faces: SweepFaces {
            start: Some(start),
            end: Some(end_cap),
            walls: vec![
                faces
                    .into_iter()
                    .map(|l: Vec<FaceId>| l.into_iter().map(crate::Wall::Face).collect())
                    .collect(),
            ],
        },
    })
}
