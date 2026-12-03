// Written for solidcorex. Apache-2.0.
//! A blend's chain taken off the seam of a closed face where the chain splits the seam
//! (pin #24554, `blend/seam_pieces.rs`): a hole whose opening crosses a cylinder's seam
//! leaves the seam in pieces, the opening's edges between them, and where a piece of the
//! chain there is no longer than the blend reaches, or the chain is one closed edge that
//! the seam only touches, the blend's solvers either side of the seam vertex cannot meet
//! (a fold, or a loop on the face).
//!
//! The face's seam is turned into the middle of the widest gap its loops leave
//! ([`seam_room`] with [`Region::Loops`]) by [`turn_seam`], which carries the split seam
//! whole and joins the chain's edges at the old seam's vertices where they run on. The
//! asks are mapped onto the joined edges and blended on the turned body. The seam is not
//! put back, as in the pin: put back, it would split the blend's rail at the old seam's
//! line, as close to the corner as the piece was.
//!
//! **Which faces.** A face of an asked edge, on a surface with a seam, whose seam is in
//! two or more pieces of one curve, where an asked edge ends at a piece's end other than
//! the seam's two ends, and an asked edge there is closed or no longer than its ask's
//! largest size (proved: an upper bound on its length from its derivative's enclosure). Edges
//! joined are in one ask; a join that would run an asked edge on into one not asked, or
//! join two asks, leaves the body as it was and the blend runs as before.
//!
//! Asks on faces with no split seam cost one look at each asked edge's faces' surfaces.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::seam::{Region, seam_room, turn_seam};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::fmath;
use scx_surface::Surface;

use crate::plan::BlendAsk;

/// The body with the seams taken off the chains, its changes, and the asks on it.
pub(crate) struct Off {
    /// The turned body.
    pub body: Brep,
    /// What the turns changed.
    pub changes: Changes,
    /// The asks with each joined edge's survivor in place of its pieces.
    pub asks: Vec<BlendAsk>,
}

/// The parameter steps a piece's length is bounded over.
const PIECES: u32 = 16;

/// The relative margin on the length bound for the rounding of its sum.
const MARGIN: f64 = 1e-12;

/// [`Off`] for `asks` on `body`; `None` where no face's split seam meets a short piece of
/// the chain (module docs), no turn joined anything the asks can use, or the turned draft
/// does not finish: the blend then runs on the body as given.
pub(crate) fn off_split_seams(body: &Brep, asks: &[BlendAsk], cx: &mut Cx<'_>) -> Option<Off> {
    let faces = split_seam_faces(body, asks);
    if faces.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut turned = false;
    let mut back: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for f in faces {
        let Ok(room) = seam_room(body, f, &Region::Loops) else {
            continue;
        };
        let Ok(t) = turn_seam(&mut draft, f, &room, cx.doc) else {
            continue;
        };
        turned |= t.carried_whole();
        for j in t.joins() {
            back.insert(j.absorbed, j.survivor);
        }
    }
    if !turned {
        return None;
    }
    let survivor = |mut e: EdgeId| {
        while let Some(&s) = back.get(&e) {
            e = s;
        }
        e
    };
    // Which ask each edge is in, after the joins: one ask an edge, and no asked edge run on
    // into one not asked.
    let mut owner: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, a) in asks.iter().enumerate() {
        for &e in &a.edges {
            if *owner.entry(survivor(e)).or_insert(i) != i {
                return None;
            }
        }
    }
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    if back.iter().any(|(&gone, &kept)| asked(gone) != asked(kept)) {
        return None;
    }
    let out: Vec<BlendAsk> = asks
        .iter()
        .map(|a| {
            let mut edges: Vec<EdgeId> = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                let s = survivor(e);
                if !edges.contains(&s) {
                    edges.push(s);
                }
            }
            BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            }
        })
        .collect();
    let (body, changes) = draft.finish(cx.doc).ok()?;
    Some(Off {
        body,
        changes,
        asks: out,
    })
}

/// The faces whose split seam meets a short piece of the chain (module docs), in order.
fn split_seam_faces(body: &Brep, asks: &[BlendAsk]) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = Vec::new();
    for a in asks {
        let reach = a.size.scale().mm();
        for &e in &a.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            for fin in edge.fins() {
                if faces.contains(&fin.face) {
                    continue;
                }
                let Some(face) = body.face(fin.face) else {
                    continue;
                };
                if !matches!(
                    face.surface(),
                    Surface::Cylinder(_)
                        | Surface::Cone(_)
                        | Surface::Sphere(_)
                        | Surface::Torus(_)
                ) {
                    continue;
                }
                let inner = inner_seam_vertices(body, fin.face);
                let short = edge.ends().iter().any(|v| {
                    inner.contains(v)
                        && asks.iter().flat_map(|b| &b.edges).any(|&n| {
                            body.edge(n).is_some_and(|g| {
                                g.ends().contains(v)
                                    && (g.ends()[0] == g.ends()[1] || {
                                        no_longer_than(g.shape(), reach)
                                    })
                            })
                        })
                });
                if short {
                    faces.push(fin.face);
                }
            }
        }
    }
    faces
}

/// The ends of `face`'s seam pieces other than the seam's own two ends, where its seam is
/// in two or more pieces of one curve; empty otherwise.
fn inner_seam_vertices(body: &Brep, face: FaceId) -> Vec<VertexId> {
    let Some(f) = body.face(face) else {
        return Vec::new();
    };
    let uses: Vec<EdgeId> = f
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let mut pieces: Vec<(f64, f64, [VertexId; 2])> = Vec::new();
    let mut curve = None;
    let mut seen: Vec<EdgeId> = Vec::new();
    for &e in &uses {
        if seen.contains(&e) || uses.iter().filter(|&&x| x == e).count() != 2 {
            continue;
        }
        seen.push(e);
        let Some(g) = body.edge(e) else {
            return Vec::new();
        };
        let EdgeShape::Curve { curve: c, interval } = g.shape() else {
            continue;
        };
        if g.ends()[0] == g.ends()[1] {
            continue;
        }
        match curve {
            None => curve = Some(c),
            Some(k) if k == c => {}
            Some(_) => return Vec::new(),
        }
        pieces.push((interval.min(), interval.max(), g.ends()));
    }
    if pieces.len() < 2 {
        return Vec::new();
    }
    pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Vec::new();
    };
    let ends = [first.2[0], last.2[1]];
    let mut inner: Vec<VertexId> = pieces
        .iter()
        .flat_map(|p| p.2)
        .filter(|v| !ends.contains(v))
        .collect();
    inner.sort_unstable();
    inner.dedup();
    inner
}

/// Whether the edge is proved no longer than `reach` (mm): over each of [`PIECES`] equal
/// parameter steps, the step times the largest speed the curve's derivative enclosure
/// allows there, summed with a margin for the rounding, is at most `reach`. A collapsed
/// edge has no length.
fn no_longer_than(shape: &EdgeShape, reach: f64) -> bool {
    let EdgeShape::Curve { curve, interval } = shape else {
        return true;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(PIECES);
    let mut bound = 0.0;
    for k in 0..PIECES {
        let (a, b) = (at(k), at(k + 1));
        if b <= a {
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d;
        let [v] = d;
        let speed = fmath::hypot(fmath::hypot(v.x.mag(), v.y.mag()), v.z.mag());
        bound += (b - a) * speed;
    }
    bound.is_finite() && bound * (1.0 + MARGIN) <= reach
}
