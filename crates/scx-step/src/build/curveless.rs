// Written for solidcorex. Apache-2.0.
//! Edges the file gives no curve (the pin's `Builder::curve_from_faces`, row PF1852). Some
//! exporters write an edge between two faces as `EDGE_CURVE('', #a, #b, $, .T.)`: its curve is
//! where the two faces' surfaces meet. Here that curve is the intersector's
//! ([`scx_ssi::intersect`]: the closed forms first, the general method for a pair they do not
//! answer), over a box of each surface's parameters round the edge's two vertices (the pin's
//! `trace_box`), and the edge is the piece of it that runs through both vertices.
//!
//! The pin marches the intersection from one vertex towards the other and keeps the march's
//! curve, a spline even where the surfaces meet in a line or a circle. Here a closed form gives
//! the exact curve (a line, a circle): the same edge, held exactly. The refusals are the pin's:
//! an edge that closes on one vertex, other than two faces using it, a vertex off a face's
//! surface by more than the body's allowance, and surfaces that do not meet along the way.
//!
//! The faces are those of the body being built that use the edge (the pin indexes the whole
//! file's faces; an edge a face of another body also uses is not this body's to rebuild from
//! it). The index is made at the first edge with no curve, so a file without one pays nothing.

use std::collections::BTreeMap;

use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Hull3d;
use scx_num::invert::Inversion;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_p21::{Exchange, Param};
use scx_ssi::Answer;
use scx_ssi::analytic::Intersection;
use scx_surface::Surface;

use super::{Reading, Result, made};
use crate::ImportedBody;
use crate::geom;
use crate::import::{Apart, BuildError, Curveless, GeomCause, Note};

/// Each `EDGE_CURVE` of `body` the file gives no curve (`$`), with the faces of `body` whose
/// loops use it (each once, in id order) and each face's surface entity. Walked as the build
/// reads the faces: bounds, `EDGE_LOOP`s, `ORIENTED_EDGE`s (or `SEAM_EDGE`s).
pub(super) fn curveless_faces(ex: &Exchange, body: &ImportedBody) -> BTreeMap<u64, Vec<[u64; 2]>> {
    let list = |p: &[Param], i: usize| {
        p.get(i)
            .and_then(Param::as_list)
            .into_iter()
            .flatten()
            .filter_map(Param::as_ref_id)
            .collect::<Vec<_>>()
    };
    let mut index: BTreeMap<u64, Vec<[u64; 2]>> = BTreeMap::new();
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        let Some(fp) = ex.get(plan.entity).and_then(|f| {
            f.record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))
        }) else {
            continue;
        };
        for bid in list(fp, 1) {
            let lp = ex.get(bid).and_then(|be| {
                let bp = be
                    .record("FACE_OUTER_BOUND")
                    .or_else(|| be.record("FACE_BOUND"))?;
                ex.get(bp.get(1)?.as_ref_id()?)?.record("EDGE_LOOP")
            });
            let Some(lp) = lp else { continue };
            for oid in list(lp, 1) {
                let edge = ex.get(oid).and_then(|oe| {
                    let op = oe
                        .record("ORIENTED_EDGE")
                        .or_else(|| oe.record("SEAM_EDGE"))?;
                    let ec = op.get(3)?.as_ref_id()?;
                    let p = ex.get(ec)?.record("EDGE_CURVE")?;
                    matches!(p.get(3), Some(Param::Unset)).then_some(ec)
                });
                if let Some(ec) = edge {
                    let faces = index.entry(ec).or_default();
                    if !faces.iter().any(|f| f[0] == plan.entity) {
                        faces.push([plan.entity, plan.surface]);
                    }
                }
            }
        }
    }
    for faces in index.values_mut() {
        faces.sort_unstable();
    }
    index
}

/// A curve where the two surfaces meet, the span of it inside both boxes (`None`: the whole
/// curve), and how far it is proved to lie from the surfaces.
struct Piece {
    curve: Curve,
    span: Option<Extent1d>,
    off: Length,
    /// Whether it closes on itself: a whole turn of a periodic curve inside the boxes, or a
    /// traced closed loop.
    closed: bool,
}

impl Reading<'_> {
    /// The curve of `EDGE_CURVE` `id`, which the file gives none, from `start` to `end`: where
    /// the surfaces of the two faces of the body that use it meet ([`scx_ssi::intersect`]),
    /// the piece through both vertices. With it, whether the edge runs the curve's way from
    /// `start` to `end` (its `same_sense`). The pin's `Builder::curve_from_faces` and
    /// `kernel::intersection_between`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Curveless`] where the edge closes on one vertex, where other than two
    /// faces use it, and where the surfaces do not meet along it ([`Apart`]); a face's surface
    /// read's or a foot's refusal.
    pub(super) fn curve_from_faces(
        &mut self,
        id: u64,
        ends: [Point3; 2],
        rec: &mut geom::Recognize<'_>,
    ) -> Result<(Curve, bool)> {
        let refuse = |cause| BuildError::Curveless { edge: id, cause };
        let [ps, pe] = ends;
        if ps == pe {
            return Err(refuse(Curveless::ClosesOnOneVertex));
        }
        let ex = self.ex;
        let body = self.body;
        let index = self
            .curveless
            .get_or_insert_with(|| curveless_faces(ex, body));
        let faces = index.get(&id).cloned().unwrap_or_default();
        let [[fa, sa], [fb, sb]] = faces.as_slice() else {
            return Err(refuse(Curveless::Faces(faces.len())));
        };
        let pair = [*fa, *fb];
        let apart = |why| refuse(Curveless::Apart { faces: pair, why });
        let reach = self.asm.allowance();
        let chord = (pe - ps).length();
        // The vertices' box: a swept surface unbounded along a direction is made over it.
        let mut hull = Hull3d::EMPTY;
        hull.add(ps);
        hull.add(pe);
        let around = hull.finish();
        let mut surfaces = Vec::with_capacity(2);
        for (face, surface) in [(*fa, *sa), (*fb, *sb)] {
            let trimmed = self.reader.surface(surface).map_err(|x| x.within(face))?;
            let (read, _) = geom::untrimmed(&trimmed);
            let reach_box = geom::reaches(read).then_some(around).flatten();
            let (surf, deviation) = geom::cornered(read, rec, &[ps, pe], reach_box.as_ref())
                .map_err(|n| made(surface, n))?;
            let foot = |p: Point3, rec: &mut geom::Recognize<'_>| {
                surf.invert(p, None, None, rec.budget, rec.stop)
                    .map(Inversion::into_foot)
                    .map_err(|e| BuildError::Geometry {
                        entity: surface,
                        cause: GeomCause::Surface(e),
                    })
            };
            let (fp, fq) = (foot(ps, rec)?, foot(pe, rec)?);
            for f in [&fp, &fq] {
                if f.distance.is_nan() || f.distance > reach {
                    return Err(apart(Apart::VertexOff {
                        face,
                        distance: f.distance,
                    }));
                }
            }
            let ext = trace_box(&surf, fp.at, fq.at, chord)
                .ok_or_else(|| apart(Apart::NoBox { face }))?;
            let acc = deviation.map_or(Some(Accuracy::ZERO), Accuracy::new);
            surfaces.push((surf, ext, acc));
        }
        let [(a, ae, acc_a), (b, be, acc_b)] = surfaces.as_slice() else {
            return Err(apart(Apart::NoPiece));
        };
        let (Some(acc_a), Some(acc_b)) = (*acc_a, *acc_b) else {
            return Err(apart(Apart::NoPiece));
        };
        let answer = scx_ssi::intersect(
            a,
            ae,
            b,
            be,
            [acc_a, acc_b],
            self.asm.resolution(),
            Length::from_mm(reach),
            rec.budget,
            rec.stop,
        )
        .map_err(|e| apart(Apart::Intersector(e)))?;
        let pieces: Vec<Piece> = match answer {
            Answer::Closed(
                Intersection::Pieces { curves, .. } | Intersection::Mixed { curves, .. },
            ) => curves
                .into_iter()
                .map(|c| {
                    let closed = c
                        .curve
                        .domain()
                        .period()
                        .is_some_and(|t| c.span.length() >= t);
                    Piece {
                        curve: c.curve,
                        span: Some(c.span),
                        off: c.near,
                        closed,
                    }
                })
                .collect(),
            Answer::Closed(_) => Vec::new(),
            Answer::Traced(t) => {
                if let Some(owed) = t.owed {
                    // The intersector's own fallback (its doc's `Owed`), carried to the build's
                    // operation as its answer asks.
                    self.owed.push(owed);
                }
                t.branches
                    .into_iter()
                    .map(|br| Piece {
                        closed: matches!(br.ends, scx_ssi::general::Ends::Closed),
                        off: br.certificate.curve.to_surfaces(),
                        span: None,
                        curve: Curve::Nurbs(br.curve),
                    })
                    .collect()
            }
        };
        // The piece both vertices lie on, within the allowance, nearest them.
        let mut best: Option<(f64, Piece, [f64; 2])> = None;
        for piece in pieces {
            let mut at = [0.0; 2];
            let mut far = 0.0_f64;
            let mut on = true;
            for (t, p) in at.iter_mut().zip([ps, pe]) {
                let inv = piece
                    .curve
                    .invert_within(p, piece.span.as_ref(), rec.budget, rec.stop)
                    .map_err(|e| BuildError::Geometry {
                        entity: id,
                        cause: GeomCause::Curve(e),
                    })?;
                match inv {
                    Inversion::Inside(f) if f.distance <= reach => {
                        *t = f.at;
                        far = far.max(f.distance);
                    }
                    _ => on = false,
                }
            }
            if on && best.as_ref().is_none_or(|(d, ..)| far < *d) {
                best = Some((far, piece, at));
            }
        }
        let Some((_, piece, [ts, te])) = best else {
            return Err(apart(Apart::NoPiece));
        };
        if piece.off.mm().is_nan() || piece.off.mm() > reach {
            return Err(apart(Apart::Off(piece.off.mm())));
        }
        let same = if piece.closed {
            // Either arc of a closed curve joins the vertices: the edge is the one that leaves
            // the start towards the end (the pin's trace runs from the start along `end -
            // start`). Vertices each known only to the allowance tell it only where the
            // tangent's lean towards the chord passes what moving one by it can turn.
            let d = piece.curve.jet::<1>(ts, Approach::Above);
            let tangent = d.d.first().copied().unwrap_or_default();
            let lean = tangent.dot(pe - ps) / (tangent.length() * chord);
            if lean.is_nan() || lean.abs() <= reach / chord {
                return Err(apart(Apart::EitherWay));
            }
            lean > 0.0
        } else if ts == te {
            return Err(BuildError::Degenerate { edge: id });
        } else {
            ts < te
        };
        self.asm.note(Note::CurveFromFaces {
            edge: id,
            faces: pair,
        });
        Ok((piece.curve, same))
    }
}

/// The box of `surface`'s parameters the intersection between `uv_p` and `uv_q` (the feet of
/// two points `chord` apart) is found over (the pin's `kernel::trace_box`): a spline's whole
/// domain; else the two feet's box (the second on the period nearest the first, so the box
/// is the short way round) widened on each side by twice the chord in parameter (the chord
/// over the surface's speed along that parameter at `uv_p`), held to one period and to the
/// surface's range (a cone's to its nappe). `None` where the speed is zero or not finite and
/// the range is open, or where the box is empty.
fn trace_box(surface: &Surface, uv_p: Point2, uv_q: Point2, chord: f64) -> Option<Extent2d> {
    let domain = surface.domain();
    if let Surface::Nurbs(_) = surface {
        let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (domain.u, domain.v) else {
            return None;
        };
        return Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max());
    }
    let jet = surface.jet::<1>(uv_p, [Approach::Above; 2]);
    let speeds = [jet.get(1, 0)?.length(), jet.get(0, 1)?.length()];
    let mut out = [[0.0; 2]; 2];
    for (i, (dom, (speed, o))) in [domain.u, domain.v]
        .into_iter()
        .zip(speeds.into_iter().zip(out.iter_mut()))
        .enumerate()
    {
        let a = if i == 0 { uv_p.x } else { uv_p.y };
        let mut b = if i == 0 { uv_q.x } else { uv_q.y };
        let period = dom.period().filter(|t| *t > 0.0);
        if let Some(t) = period {
            b -= t * ((b - a) / t).round();
        }
        let pad = 2.0 * chord / speed;
        let range = match dom {
            ParamDomain::Bounded(r) => Some((r.min(), r.max())),
            _ => None,
        };
        let (mut lo, mut hi) = match (pad.is_finite(), range) {
            (true, _) => (a.min(b) - pad, a.max(b) + pad),
            (false, Some(r)) => r,
            (false, None) => return None,
        };
        if let Some(t) = period
            && hi - lo > t
        {
            let mid = 0.5 * (lo + hi);
            (lo, hi) = (mid - 0.5 * t, mid + 0.5 * t);
        }
        match dom {
            ParamDomain::Bounded(r) => (lo, hi) = (lo.max(r.min()), hi.min(r.max())),
            ParamDomain::AtLeast { from, .. } => lo = lo.max(from),
            ParamDomain::AtMost { to, .. } => hi = hi.min(to),
            _ => {}
        }
        *o = [lo, hi];
    }
    let [[u0, u1], [v0, v1]] = out;
    if !(u0 < u1 && v0 < v1) {
        return None;
    }
    Extent2d::from_bounds(u0, v0, u1, v1)
}
