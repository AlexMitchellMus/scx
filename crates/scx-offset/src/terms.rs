// Written for solidcorex. Apache-2.0.
//! The inward sharp shell of a body read as a union of terms of its faces' sides
//! (research 80 `OF15`): where the face-by-face offset changes topology on a body with a
//! concave edge, so it is not the intersection of its sides (`regions`), not revolved and not
//! a prism.
//!
//! Each face's surface bounds a side `L_f` on its material side: a plane's half-space, the
//! inside or outside of a cylinder or cone. At a convex edge the body is locally
//! `L_f ∩ L_g`; at a concave one `L_f ∪ L_g`. So the body is read as the union of the terms
//! `T_D = ∩ L_f (f ∉ D)`, one per way `D` of dropping one side of every concave edge
//! (Shapiro and Vossler's construction of a body as a Boolean of its faces' half-spaces,
//! restricted to the faces' own sides: no separating half-space is added).
//!
//! **Certificate.** A term is kept only when the Boolean proves it inside the body
//! (`T − body` empty), and the reading only when the kept terms cover it (`body − ∪ T`
//! empty). Then `body = ∪ T` exactly, each side read once per term.
//!
//! **Cavity.** The sharp inward offset by the wall is the same union with every closed
//! face's side moved by the wall into the material: a moved side meets its neighbours by
//! extension (∩ at a convex edge, ∪ at a concave one), and a face whose moved side no
//! longer reaches the body's moved boundary drops out (a step face that vanishes). An open
//! face's side is dropped from the cavity, so the cavity runs out through it; it must hold
//! the whole body (in no concave edge, so in every term). The shell is the body less the
//! cavity.
//!
//! A body that needs a side no face lies on (a cylinder face that is half a turn, its ends
//! tangent to planes) fails the certificate, and the caller keeps its refusal: never a
//! wrong body. Every side is a plane, cylinder or cone; at most [`MAX_CONCAVE`] concave
//! edge pairs (so at most 16 terms). Every Boolean failure gives `None`.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Face, FaceId};
use scx_make::{block, cone, cylinder};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::regions::outward;
use crate::round::fins;
use crate::shell::{Shelled, solid_boolean as boolean};

/// The angle below which two faces are tangent (no convexity).
const SMOOTH: f64 = 1e-4;

/// The most concave side pairs read (`2^4` terms at most).
const MAX_CONCAVE: usize = 4;

/// A face's side, its material where the inequality holds.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `(q - p) . n <= 0`, `n` the unit normal away from the material.
    Plane { p: Point3, n: Vec3 },
    /// Inside (`inside`) or outside the round of radius `r0 + k v` about the axis through
    /// `o` along the unit `z`, `v = (q - o) . z`.
    Round {
        o: Point3,
        z: Vec3,
        r0: f64,
        k: f64,
        inside: bool,
    },
}

impl Side {
    /// The side moved by `w > 0` into its material.
    fn moved(self, w: f64) -> Self {
        match self {
            Self::Plane { p, n } => Self::Plane { p: p - n * w, n },
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
            } => {
                let dr = w * (1.0 + k * k).sqrt();
                Self::Round {
                    o,
                    z,
                    r0: if inside { r0 - dr } else { r0 + dr },
                    k,
                    inside,
                }
            }
        }
    }

    /// Whether `self` and `other` are one side, to `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        let par = |a: Vec3, b: Vec3| a.cross(b).length() <= 1e-12 && a.dot(b) > 0.0;
        match (*self, *other) {
            (Self::Plane { p, n }, Self::Plane { p: q, n: m }) => {
                par(n, m) && (q - p).dot(n).abs() <= tol
            }
            (
                Self::Round {
                    o,
                    z,
                    r0,
                    k,
                    inside,
                },
                Self::Round {
                    o: o2,
                    z: z2,
                    r0: r2,
                    k: k2,
                    inside: i2,
                },
            ) => {
                let d = o2 - o;
                let along = d.dot(z);
                inside == i2
                    && par(z, z2)
                    && (d - z * along).length() <= tol
                    && (k - k2).abs() <= 1e-12
                    && (r0 + k * along - r2).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The side face `face` bounds; `None` for a surface other than a plane, cylinder or cone.
fn side_of(face: Face<'_>) -> Option<Side> {
    let (q, n) = outward(face)?;
    let (frame, r0, k) = match face.surface() {
        Surface::Plane(_) => return Some(Side::Plane { p: q, n }),
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (*c.frame(), c.radius().mm(), c.slope()),
        _ => return None,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let radial = (q - o) - z * (q - o).dot(z);
    Some(Side::Round {
        o,
        z,
        r0,
        k,
        inside: radial.dot(n) > 0.0,
    })
}

/// A frame at `origin` with the unit `z`.
fn frame_along(origin: Point3, z: Vec3) -> Option<Frame> {
    let hint = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(origin, z, hint)
}

/// The box `bx` as a block.
fn box_solid(bx: &Extent3d, cx: &Cx<'_>) -> Option<Brep> {
    let (lo, hi) = (bx.min(), bx.max());
    let fr = frame_along(lo, Vec3::new(0.0, 0.0, 1.0))?;
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    block(&fr, size, cx.doc).ok().map(|m| m.body)
}

/// What a side holds of the box.
enum Piece {
    /// Nothing of it (a round wholly past its apex).
    Empty,
    /// A solid covering the side's part of the box.
    Solid(Brep),
}

/// A solid holding exactly the side `s`'s part of the box `bx` (of half-diagonal `big`);
/// `None` when it does not build.
fn side_solid(s: Side, bx: &Extent3d, big: f64, cx: &mut Cx<'_>) -> Option<Piece> {
    match s {
        Side::Plane { p, n } => {
            let fr = frame_along(p, -n)?;
            let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
            let fr = Frame::new(p - x * big - y * big, -n, x)?;
            let size = Length::from_mm(2.0 * big);
            block(&fr, [size; 3], cx.doc)
                .ok()
                .map(|m| Piece::Solid(m.body))
        }
        Side::Round {
            o,
            z,
            r0,
            k,
            inside,
        } => {
            let (lo, hi) = (bx.min(), bx.max());
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let a = (c - o).dot(z);
                v = [v[0].min(a), v[1].max(a)];
            }
            let (mut a, mut b) = (v[0] - 1.0, v[1] + 1.0);
            let r = |t: f64| r0 + k * t;
            let floor = cx.doc.resolution().zone().mm();
            // Keep the nappe where the radius is positive; an end at the apex is a point.
            let mut apex = [false; 2];
            if k != 0.0 {
                let va = -r0 / k;
                if va > a && va < b {
                    if k > 0.0 {
                        a = va;
                        apex[0] = true;
                    } else {
                        b = va;
                        apex[1] = true;
                    }
                }
            }
            let inner = if r(a).max(r(b)) <= floor || b - a <= floor {
                None
            } else {
                let fr = frame_along(o + z * a, z)?;
                let h = Length::from_mm(b - a);
                let made = if k == 0.0 {
                    cylinder(&fr, Length::from_mm(r0), h, cx.doc).ok()?.body
                } else {
                    let end = |t: f64, at: bool| Length::from_mm(if at { 0.0 } else { r(t) });
                    cone(&fr, [end(a, apex[0]), end(b, apex[1])], h, cx.doc)
                        .ok()?
                        .body
                };
                Some(made)
            };
            match (inside, inner) {
                (true, None) => Some(Piece::Empty),
                (true, Some(s)) => Some(Piece::Solid(s)),
                (false, None) => box_solid(bx, cx).map(Piece::Solid),
                (false, Some(s)) => {
                    let all = box_solid(bx, cx)?;
                    let d = boolean(&all, &s, BooleanOp::Subtract, cx).ok()?;
                    Some(Piece::Solid(d.body))
                }
            }
        }
    }
}

/// The intersection of `sides` with the box, with its Boolean work; `Ok(None)` when it is
/// empty, `Err(())` when a solid or Boolean does not build.
fn term(
    sides: &[Side],
    bx: &Extent3d,
    big: f64,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, ()> {
    let mut acc = box_solid(bx, cx).ok_or(())?;
    for &s in sides {
        let solid = match side_solid(s, bx, big, cx).ok_or(())? {
            Piece::Empty => return Ok(None),
            Piece::Solid(b) => b,
        };
        let d = boolean(&acc, &solid, BooleanOp::Intersect, cx).map_err(|_| ())?;
        *work = work.saturating_add(d.report.work);
        if empty(&d.body) {
            return Ok(None);
        }
        acc = d.body;
    }
    Ok(Some(acc))
}

fn empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// `a op b`, with its work; `None` when the Boolean refuses.
fn op(a: &Brep, b: &Brep, o: BooleanOp, work: &mut u64, cx: &mut Cx<'_>) -> Option<Brep> {
    let d = boolean(a, b, o, cx).ok()?;
    *work = work.saturating_add(d.report.work);
    Some(d.body)
}

/// The union of `terms`, each a list of sides, in the box (`None` when every one is empty);
/// `Err(())` when one does not build.
fn union_of(
    terms: &[Vec<Side>],
    bx: &Extent3d,
    big: f64,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, ()> {
    let mut acc: Option<Brep> = None;
    for t in terms {
        let Some(solid) = term(t, bx, big, work, cx)? else {
            continue;
        };
        acc = Some(match acc {
            None => solid,
            Some(prev) => op(&prev, &solid, BooleanOp::Union, work, cx).ok_or(())?,
        });
    }
    Ok(acc)
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, read as a union
/// of terms of its faces' sides (module docs); `None` when the reading is not proved.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads.
pub(crate) fn by_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut sides: Vec<Side> = Vec::new();
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in body.faces() {
        let Some(s) = side_of(face) else {
            return Ok(None);
        };
        let i = sides
            .iter()
            .position(|q| q.same(&s, tol))
            .unwrap_or_else(|| {
                sides.push(s);
                sides.len() - 1
            });
        of_face.insert(face.id(), i);
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut budget = cx.budget();
    for edge in body.edges() {
        let e = edge.id();
        let Some([fa, fb]) = fins(body, e) else {
            return Ok(None);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(None);
        };
        if a == b {
            continue;
        }
        match convex_along(body, e, SMOOTH, &mut budget, cx.stop) {
            Ok(ConvexAlong::Concave) => {
                pairs.insert((a.min(b), a.max(b)));
            }
            Ok(ConvexAlong::Convex | ConvexAlong::Tangent) => {}
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Ok(None),
        }
    }
    let mut work = budget.used();
    if pairs.is_empty() || pairs.len() > MAX_CONCAVE {
        return Ok(None);
    }
    let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
    // An open face's side must hold the whole body: in no concave pair, so in every term.
    let open: BTreeSet<usize> = opened
        .iter()
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let shared = of_face
        .iter()
        .any(|(f, i)| !opened.contains(f) && open.contains(i));
    if shared
        || pairs
            .iter()
            .any(|&(a, b)| open.contains(&a) || open.contains(&b))
    {
        return Ok(None);
    }
    let drops: BTreeSet<BTreeSet<usize>> = (0..1_u32 << pairs.len())
        .map(|mask| {
            pairs
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| if mask >> i & 1 == 1 { b } else { a })
                .collect()
        })
        .collect();
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let (lo, hi) = (bb.min(), bb.max());
    let diag = (hi - lo).length();
    let Some(bx) = bb.expanded(-t + 0.25 * diag) else {
        return Ok(None);
    };
    let big = 2.0 * (bx.max() - bx.min()).length();
    // The certificate: each kept term inside the body, and the kept terms cover it.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut cover: Option<Brep> = None;
    for d in &drops {
        let ids: Vec<usize> = (0..sides.len()).filter(|i| !d.contains(i)).collect();
        let list: Vec<Side> = ids.iter().filter_map(|&i| sides.get(i).copied()).collect();
        let Ok(solid) = term(&list, &bx, big, &mut work, cx) else {
            return Ok(None);
        };
        let Some(solid) = solid else {
            continue;
        };
        let Some(out) = op(&solid, body, BooleanOp::Subtract, &mut work, cx) else {
            return Ok(None);
        };
        if !empty(&out) {
            continue;
        }
        kept.push(ids);
        cover = Some(match cover {
            None => solid,
            Some(prev) => {
                let Some(u) = op(&prev, &solid, BooleanOp::Union, &mut work, cx) else {
                    return Ok(None);
                };
                u
            }
        });
    }
    let Some(cover) = cover else {
        return Ok(None);
    };
    match op(body, &cover, BooleanOp::Subtract, &mut work, cx) {
        Some(rest) if empty(&rest) => {}
        _ => return Ok(None),
    }
    // The cavity: the kept terms with the closed sides moved by the wall, the open dropped.
    let moved: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| {
            ids.iter()
                .filter(|i| !open.contains(i))
                .filter_map(|&i| sides.get(i).map(|s| s.moved(-t)))
                .collect()
        })
        .collect();
    let Ok(cavity) = union_of(&moved, &bx, big, &mut work, cx) else {
        return Ok(None);
    };
    // No cavity: the wall fills the body; left to the caller's refusal.
    let Some(cavity) = cavity else {
        return Ok(None);
    };
    let Some(made) = boolean(body, &cavity, BooleanOp::Subtract, cx).ok() else {
        return Ok(None);
    };
    work = work.saturating_add(made.report.work);
    Ok(Some(Done::new(
        made.body,
        made.changes,
        Report::empty(work),
    )))
}
