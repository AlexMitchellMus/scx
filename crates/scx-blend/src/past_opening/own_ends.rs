// Written for solidcorex. Apache-2.0.
//! What of a blend belongs to which picked piece of an edge that openings part
//! (tangency-labs/scx#2998).
//!
//! With the openings filled the pieces are one edge, so every new edge on its blend names each of
//! them, however far off. Here each piece keeps what lies beside it. At an opening a piece ends at the
//! plane that halves the gap, and what lies wholly past that plane is not the piece's:
//!
//! - where the next piece is not picked, the plane of the blend's flat end
//!   ([`super::lone_piece`]);
//! - where it is, the plane through the middle between the two ends whose normal is the difference of
//!   the walls' normals there. For a bore it holds the axis, however the bore leans.
//!
//! A piece in two parts, which meet at a vertex that no opening made, ends there too.
//!
//! So where the blend stops on both sides of an opening each piece has its own side, and **what runs
//! across the opening belongs to both pieces**. The new edges on the walls that meet end to end are
//! read as one, so an edge across a bore belongs to both also where the bore's seam parts it.

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Origin, Origins, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};

use super::lone_piece::{Notch, allowance};
use super::{Meter, edge_middle, end_onward, faces_at, faces_of};
use crate::cliff::outward_at;
use crate::insert::InsertError;

/// A plane a piece ends at: a point, the unit normal on past the piece, and how near is near.
type Until = (Point3, Vec3, f64);

/// An end of a picked piece.
struct End {
    at: Point3,
    onward: Vec3,
    /// The normal of the wall it ends on, out of the part; `None` where that is not one wall that
    /// tells it.
    wall: Option<Vec3>,
}

/// A picked piece.
struct Piece {
    pick: EdgeId,
    straight: bool,
    ends: Vec<End>,
    /// The planes of the blend's flat ends.
    flats: Vec<Until>,
}

/// The picked pieces, to tell which of them a part of the blend belongs to ([module docs](self)).
pub(super) struct Pieces(Vec<Piece>);

impl Pieces {
    /// The `picked` edges of `body`, the blend ended flat at the `notches`.
    ///
    /// **Cost.** The faces about the ends of the picks, once.
    pub(super) fn of(body: &Brep, picked: &[EdgeId], notches: &[Notch]) -> Self {
        let piece = |&pick: &EdgeId| {
            let edge = body.edge(pick)?;
            let sides = faces_of(body, pick);
            let end = |v: VertexId| {
                let (at, onward, _) = end_onward(body, pick, v)?;
                let mut walls = faces_at(body, v);
                walls.retain(|f| !sides.contains(f));
                let wall = match walls[..] {
                    [wall] => outward_at(body, wall, at),
                    _ => None,
                };
                Some(End { at, onward, wall })
            };
            let flats = notches.iter().filter(|n| n.edge == pick);
            Some(Piece {
                pick,
                straight: matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
                ends: edge.ends().into_iter().filter_map(end).collect(),
                flats: flats.filter_map(Notch::until).collect(),
            })
        };
        Self(picked.iter().filter_map(piece).collect())
    }

    /// Those of the picks `among`, pieces of one edge, that what goes through the points `at` belongs
    /// to; all of them where it would be none.
    ///
    /// **Cost.** The picks against each other, and each with every point: the caller's to charge.
    pub(super) fn beside(
        &self,
        among: &[EdgeId],
        at: &[Point3],
        body: &Brep,
        cx: &Cx<'_>,
    ) -> Vec<EdgeId> {
        let named: Vec<&Piece> = self.0.iter().filter(|p| among.contains(&p.pick)).collect();
        let past = |p: &Piece| {
            let until = p.until(&named, body, cx);
            at.iter().all(|x| p.past(&until, *x))
        };
        let own: Vec<EdgeId> = named.iter().filter(|p| !past(p)).map(|p| p.pick).collect();
        if own.is_empty() { among.to_vec() } else { own }
    }

    /// Takes the pieces it does not lie beside out of the origins of each new edge on the faces
    /// `made`.
    ///
    /// **Cost.** Each new edge once. Those that name more than one pick against each other, and the
    /// picks of each against each other.
    ///
    /// # Errors
    ///
    /// A spent budget.
    pub(super) fn give_back(
        &self,
        changes: &mut Changes,
        out: &Brep,
        body: &Brep,
        made: &[FaceId],
        m: &mut Meter,
        cx: &mut Cx<'_>,
    ) -> Result<(), InsertError> {
        if self.0.len() < 2 {
            return Ok(());
        }
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        let new = changes.edges.created.len() + changes.edges.merged.len();
        m.charge(count(new), cx)?;
        let mut left = self.shared(changes, out, body, made);
        let named = left
            .iter()
            .map(|s| s.picks.len().saturating_mul(s.picks.len()));
        let named = named.fold(0, usize::saturating_add);
        let each = left.len().saturating_mul(left.len());
        m.charge(count(each.saturating_add(named)), cx)?;
        while let Some(first) = left.pop() {
            let mut run = vec![first];
            let mut i = 0;
            while let Some(of) = run.get(i) {
                i += 1;
                let meets = |s: &mut Shared| {
                    !of.along && !s.along && s.ends.iter().any(|v| of.ends.contains(v))
                };
                let next: Vec<Shared> = left.extract_if(.., meets).collect();
                run.extend(next);
            }
            let at = run.iter().flat_map(|s| {
                let ends = s.ends.into_iter().filter_map(|v| out.vertex(v));
                ends.map(Vertex::point).chain(edge_middle(out, s.edge))
            });
            let at: Vec<Point3> = at.collect();
            for s in &run {
                let own = self.beside(&s.picks, &at, body, cx);
                for &pick in s.picks.iter().filter(|p| !own.contains(p)) {
                    disown(changes, pick, |e| e != s.edge);
                }
            }
        }
        Ok(())
    }

    /// The new edges on the faces `made` that name more than one pick.
    fn shared(&self, changes: &Changes, out: &Brep, body: &Brep, made: &[FaceId]) -> Vec<Shared> {
        let created = changes.edges.created.iter();
        let created = created.map(|(e, os)| (*e, os.as_slice()));
        let merged = changes.edges.merged.iter();
        let merged = merged.map(|m| (m.survivor, m.taken.as_slice()));
        let mut all = Vec::new();
        for (edge, os) in created.chain(merged) {
            let picks = self.0.iter().map(|p| p.pick);
            let picks: Vec<EdgeId> = picks.filter(|p| os.contains(&Origin::Edge(*p))).collect();
            let Some(e) = out.edge(edge).filter(|_| picks.len() > 1) else {
                continue;
            };
            let (blend, beside): (Vec<FaceId>, Vec<FaceId>) =
                e.fins().map(|f| f.face).partition(|f| made.contains(f));
            if blend.is_empty() {
                continue;
            }
            let side = |p: &EdgeId| {
                let mut sides = faces_of(body, *p).into_iter();
                sides.any(|f| changes.faces.kept(f).iter().any(|g| beside.contains(g)))
            };
            all.push(Shared {
                edge,
                ends: e.ends(),
                along: picks.iter().any(side),
                picks,
            });
        }
        all
    }
}

/// A new edge of the blend that names more than one pick.
struct Shared {
    edge: EdgeId,
    ends: [VertexId; 2],
    /// Whether it runs along the picks, on one of their own faces: such a one joins the edges at one
    /// opening to those at the next.
    along: bool,
    picks: Vec<EdgeId>,
}

impl Piece {
    /// The planes it ends at, each with its end there, the next pieces those of `named`.
    fn until(&self, named: &[&Self], body: &Brep, cx: &Cx<'_>) -> Vec<(Point3, Until)> {
        let mut until = Vec::new();
        for a in &self.ends {
            let others = named.iter().filter(|p| p.pick != self.pick);
            // the piece across the opening, or the one it goes on in at a bare vertex
            let facing = others.flat_map(|p| &p.ends).filter(|b| {
                let gap = b.at - a.at;
                b.onward.dot(a.onward) < 0.0
                    && (a.at == b.at || gap.dot(a.onward) > 0.0 && gap.dot(b.onward) < 0.0)
            });
            let next = facing.min_by(|b, c| b.at.distance(a.at).total_cmp(&c.at.distance(a.at)));
            if let Some(b) = next {
                let gap = b.at - a.at;
                let walls = a.wall.zip(b.wall).map(|(m, n)| m - n);
                let normal = walls.filter(|n| n.dot(gap) > 0.0).unwrap_or(gap);
                if let Some(normal) = normal.normalized().or_else(|| a.onward.normalized()) {
                    let near = allowance(body, a.at, gap.length(), cx);
                    until.push((a.at, (a.at + gap * 0.5, normal.into(), near)));
                }
            }
        }
        until.extend(self.flats.iter().map(|f| (f.0, *f)));
        until
    }

    /// Whether `x` is past the piece. Past a straight one is past any of its planes. On an arc a plane
    /// tells only what is nearer to its end than to the other: farther round it turns back.
    fn past(&self, until: &[(Point3, Until)], x: Point3) -> bool {
        until.iter().any(|&(end, (on, normal, near))| {
            let nearest = || {
                let mut ends = self.ends.iter();
                ends.all(|e| x.distance(end) <= x.distance(e.at))
            };
            (x - on).dot(normal) > near && (self.straight || nearest())
        })
    }
}

/// Takes the edge `from` out of the origins of the new edges that are not its `own`.
fn disown(changes: &mut Changes, from: EdgeId, own: impl Fn(EdgeId) -> bool) {
    let origin = Origin::Edge(from);
    for (id, os) in &mut changes.edges.created {
        if os.contains(origin) && !own(*id) {
            *os = Origins::new(os.iter().copied().filter(|o| *o != origin).collect());
        }
    }
    for split in changes.edges.split.iter_mut().filter(|s| s.from == from) {
        split.pieces.retain(|p| own(*p));
    }
    // one piece left is that edge with a new name, which its origin says
    changes
        .edges
        .split
        .retain(|s| s.from != from || s.pieces.len() > 1);
    for m in &mut changes.edges.merged {
        if m.taken.contains(&origin) && !own(m.survivor) {
            m.taken.retain(|o| *o != origin);
        }
    }
}

/// The corners of the face `f`.
pub(super) fn corners(body: &Brep, f: FaceId) -> Vec<Point3> {
    let face = body.face(f).into_iter();
    let uses = face
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses);
    let ends = uses.flat_map(|u| Edge::ends(u.edge()));
    let ends = ends.filter_map(|v| body.vertex(v));
    ends.map(Vertex::point).collect()
}
