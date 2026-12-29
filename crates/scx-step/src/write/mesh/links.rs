// Written for solidcorex. Apache-2.0.
//! Exact links of imported tessellated items. The file supplies the SELECT arm, the caller
//! supplies the correspondence. Neither can be concluded from the triangles.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_p21::Exchange;
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};

use super::{Mesh, MeshEdge, OuterLink};
use crate::tessellated::{ImportedMesh, MeshKind};

/// The caller's correspondence between exact STEP entities and the bodies, faces and edges of
/// one output part. Build it once for all the part's meshes. Give only the chosen successor
/// of a split face. Two different successors leave the link unresolved, in either order.
///
/// The numbers are of one file, and mean other entities in another. Meshes from several files
/// need a map for each file, also where they go into the same part.
#[derive(Clone, Debug, Default)]
pub struct MeshLinks {
    targets: BTreeMap<u64, Target>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Target {
    Body {
        index: usize,
        solids: usize,
        shells: usize,
    },
    Face(usize, FaceId),
    Plane(usize, FaceId),
    Edge(usize, EdgeId),
    Line(usize, EdgeId),
    Ambiguous,
}

impl Target {
    fn owner(self) -> Option<usize> {
        match self {
            Self::Face(b, _) | Self::Edge(b, _) | Self::Plane(b, _) | Self::Line(b, _) => Some(b),
            _ => None,
        }
    }
}

impl MeshLinks {
    /// Map an exact solid or shell named by [`ImportedMesh::link`] to its body index in the part.
    /// Give the [layout](crate::write::layout) of that output body. Its index identifies an
    /// owner for its faces even when several solids or shells share the index.
    pub fn add_body(&mut self, entity: u64, body: usize, layout: &crate::write::Layout<'_>) {
        self.add(
            entity,
            Target::Body {
                index: body,
                solids: layout.solids.len(),
                shells: layout.sheets.len() + layout.pieces.len(),
            },
        );
    }

    /// Map an exact face to its body index and face in that body. For an unchanged body the
    /// entity and face pairs are [`Built::faces`](crate::Built::faces).
    pub fn add_face(&mut self, entity: u64, body: usize, face: FaceId) {
        self.add(entity, Target::Face(body, face));
    }

    /// Map an exact edge to an output body and edge. See [`Built::edges`](crate::Built::edges).
    pub fn add_edge(&mut self, entity: u64, body: usize, edge: EdgeId) {
        self.add(entity, Target::Edge(body, edge));
    }

    /// Map a PLANE to the plane of an output face. This never names the face itself.
    pub fn add_plane(&mut self, entity: u64, body: usize, face: FaceId) {
        self.add(entity, Target::Plane(body, face));
    }

    /// Map a LINE to the line of an output edge. This never names the edge itself.
    pub fn add_line(&mut self, entity: u64, body: usize, edge: EdgeId) {
        self.add(entity, Target::Line(body, edge));
    }

    fn add(&mut self, entity: u64, target: Target) {
        let current = self.targets.entry(entity).or_insert(target);
        if *current != target {
            *current = Target::Ambiguous;
        }
    }
}

/// One relationship the converted mesh could not carry. Both numbers are from the input file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct UnresolvedMeshLink {
    /// The tessellated solid, shell, wire, face or edge.
    pub item: u64,
    /// The exact entity it named.
    pub target: u64,
}

impl Mesh {
    /// For edges or to check the source SELECT, use [`Self::of_import_for_edition`].
    /// Like [`Self::of_import`], with the links the caller can carry to the same edition.
    /// Returns the mesh even with unresolved links, listed outer item first, then in face
    /// order. An absent link stays absent and has no entry in the list.
    ///
    /// A face must belong to the mapped body. An outer link needs a single item of
    /// the right kind in that body's layout, and a solid's needs triangles that close. A
    /// closed solid may still bound no volume (inside out, or crossing itself): only the
    /// writer finds that out, and lists it ([`Omitted::MeshLink`](crate::write::Omitted::MeshLink)).
    /// Without an outer link, as for a face or a set, the caller's face mappings must agree
    /// on one body. The writer checks that the selected body and faces exist in the part.
    ///
    /// Not listed are links that [`ImportedMesh`] does not have (of a solid or shell within a
    /// set) and those of the polylines and points, which are not written themselves.
    #[must_use]
    pub fn of_import_with_links(
        imported: &ImportedMesh,
        part: usize,
        links: &MeshLinks,
    ) -> Option<(Self, Vec<UnresolvedMeshLink>)> {
        let mut mesh = Self::convert(imported, part, links, None)?;
        let lost = core::mem::take(&mut mesh.unresolved);
        Some((mesh, lost.into_iter().map(|issue| issue.link).collect()))
    }

    /// Check the face and edge links of `imported` against its own file `source` and the
    /// requested AP242 edition. The source must declare its edition. Pass the same edition
    /// as `destination` to [`WriteOptions::in_edition`](crate::write::WriteOptions::in_edition).
    ///
    /// Give an explicit [`MeshLinks`] entry even where both editions accept the same arm.
    /// A face or edge maps to an `ADVANCED_FACE` or `EDGE_CURVE`. A PLANE or LINE maps only
    /// to the corresponding geometry, never to its owner. No point is used to infer a link.
    /// The caller vouches for the correspondence, including any choice after a split.
    ///
    /// Returns `None` if the item did not read or has neither triangles nor linear edges.
    /// Wires and sets keep their edges. For edges in solids and shells set
    /// [`ReadOptions::tessellated_edges`](crate::ReadOptions::tessellated_edges) on import.
    /// Point sets, vertices and curve sets are outside this conversion.
    ///
    /// Unresolved links stay with the mesh for planning and writing. To repair them, update
    /// the map and convert again. An absent optional link needs no mapping.
    #[must_use]
    pub fn of_import_for_edition(
        imported: &ImportedMesh,
        part: usize,
        links: &MeshLinks,
        source: &Exchange,
        destination: Ap242Edition,
    ) -> Option<Self> {
        let edition = match of_exchange(source).protocol {
            Protocol::Ap242(known) => known,
            _ => None,
        };
        Self::convert(
            imported,
            part,
            links,
            Some(&Editions {
                source,
                edition,
                destination,
            }),
        )
    }

    /// What [`Self::of_import_for_edition`] could not carry, outer item first, then faces,
    /// edges and links of skipped edges, each group in mesh order.
    #[must_use]
    pub fn unresolved_links(&self) -> &[MeshLinkIssue] {
        &self.unresolved
    }

    fn convert(
        imported: &ImportedMesh,
        part: usize,
        links: &MeshLinks,
        check: Option<&Editions<'_>>,
    ) -> Option<Self> {
        let from = imported.mesh.as_ref().ok()?;
        let edges = from.curves.iter().filter(|c| {
            check.is_some_and(|ed| {
                ed.source.get(c.entity).is_some_and(|e| {
                    e.has("TESSELLATED_EDGE") || e.has("TESSELLATED_CONNECTING_EDGE")
                })
            })
        });
        let mut mesh = Self::from_items(imported, part, edges.clone().next().is_some())?;
        let resolve = |target, face| {
            let mapped = links.targets.get(&target).copied();
            if let Some(ed) = check {
                ed.resolve(target, face, mapped)
            } else {
                match mapped {
                    Some(t @ Target::Face(..)) => Ok(t),
                    _ => Err(MeshLinkProblem::Unmapped),
                }
            }
        };
        let outer = matches!(imported.kind, MeshKind::Solid | MeshKind::Shell);
        if outer && let Some(target) = imported.link {
            if let Some(&Target::Body {
                index,
                solids,
                shells,
            }) = links.targets.get(&target)
            {
                mesh.body = Some(index);
                let fits = match imported.kind {
                    MeshKind::Solid => (solids, shells) == (1, 0) && from.closed.is_ok(),
                    _ => (solids, shells) == (0, 1),
                };
                mesh.outer = if fits {
                    OuterLink::Carried
                } else {
                    OuterLink::FacesOnly
                };
            }
            if mesh.outer != OuterLink::Carried {
                mesh.unresolved.push(links.failure(imported.entity, target));
            }
        } else {
            if check.is_some()
                && imported.kind == MeshKind::Wire
                && let Some(target) = imported.link
            {
                mesh.unresolved.push(MeshLinkIssue::new(
                    imported.entity,
                    target,
                    MeshLinkProblem::Unsupported,
                ));
            }
            // A standalone face, set or wire supplies no solid or shell link. Only
            // mappings that passed the source check may contribute an owner.
            let faces = from
                .faces
                .iter()
                .filter_map(|f| resolve(f.link?, true).ok()?.owner());
            let lines = edges
                .clone()
                .filter_map(|e| resolve(e.link?, false).ok()?.owner());
            let mut owners = faces.chain(lines);
            if let Some(body) = owners.next()
                && owners.all(|other| other == body)
            {
                mesh.body = Some(body);
                mesh.outer = OuterLink::FacesOnly;
            }
        }
        let mut carry = |item, named: Option<u64>, face| {
            let target = named?;
            let problem = match resolve(target, face) {
                Ok(t) if t.owner() == mesh.body => return Some(t),
                Ok(_) => MeshLinkProblem::Owner,
                Err(why) => why,
            };
            mesh.unresolved
                .push(MeshLinkIssue::new(item, target, problem));
            None
        };
        for (src, face) in from.faces.iter().zip(&mut mesh.faces) {
            match carry(src.entity, src.link, true) {
                Some(Target::Face(_, id)) => face.face = Some(id),
                Some(Target::Plane(_, id)) => face.plane = Some(id),
                _ => {}
            }
        }
        for src in edges {
            let (edge, line) = match carry(src.entity, src.link, false) {
                Some(Target::Edge(_, id)) => (Some(id), None),
                Some(Target::Line(_, id)) => (None, Some(id)),
                _ => (None, None),
            };
            mesh.edges.push(MeshEdge {
                points: src.points.clone(),
                edge,
                line,
            });
        }
        if imported.kind == MeshKind::Set && !mesh.edges.is_empty() && !mesh.faces.is_empty() {
            mesh.outer = OuterLink::Set;
        }
        if check.is_some() {
            mesh.unresolved
                .extend(from.skipped_edges.iter().map(|&(item, target)| {
                    MeshLinkIssue::new(item, target, MeshLinkProblem::SkippedEdge)
                }));
        }
        Some(mesh)
    }
}

/// A source relationship left unresolved and the reason it could not be written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MeshLinkIssue {
    /// The input item and the input target.
    pub link: UnresolvedMeshLink,
    /// What stopped the conversion.
    pub problem: MeshLinkProblem,
}

impl MeshLinkIssue {
    fn new(item: u64, target: u64, problem: MeshLinkProblem) -> Self {
        Self {
            link: UnresolvedMeshLink { item, target },
            problem,
        }
    }
}

/// Why an exact mesh link was not carried.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshLinkProblem {
    /// The input does not declare a known AP242 edition.
    UnknownEdition,
    /// The reference names no instance.
    MissingTarget,
    /// The target is not an allowed arm in the source edition.
    InvalidSource,
    /// A plain face or edge needs an explicit successor in the narrower destination.
    Narrowed,
    /// No successor was supplied.
    Unmapped,
    /// Different successors were supplied for the same target.
    Ambiguous,
    /// The given mapping changes the kind of target.
    WrongKind,
    /// The link does not fit the mesh's one body or its layout.
    Owner,
    /// The import passed over the edge with its shell or solid.
    SkippedEdge,
    /// The writer cannot carry this kind of relationship.
    Unsupported,
}

impl MeshLinks {
    fn failure(&self, item: u64, target: u64) -> MeshLinkIssue {
        let why = match self.targets.get(&target) {
            None => MeshLinkProblem::Unmapped,
            Some(Target::Ambiguous) => MeshLinkProblem::Ambiguous,
            Some(Target::Body { .. }) => MeshLinkProblem::Owner,
            _ => MeshLinkProblem::WrongKind,
        };
        MeshLinkIssue::new(item, target, why)
    }
}

struct Editions<'a> {
    source: &'a Exchange,
    edition: Option<Ap242Edition>,
    destination: Ap242Edition,
}

impl Editions<'_> {
    /// The writer's topological targets always have geometry. Even when the selection
    /// widens, a bad source cannot be repaired by offering a valid destination.
    fn resolve(
        &self,
        id: u64,
        face: bool,
        mapped: Option<Target>,
    ) -> Result<Target, MeshLinkProblem> {
        let edition = self.edition.ok_or(MeshLinkProblem::UnknownEdition)?;
        let e = self.source.get(id).ok_or(MeshLinkProblem::MissingTarget)?;
        let (exact, plain, geometry) = if face {
            (
                e.has("FACE_SURFACE") || e.has("ADVANCED_FACE"),
                e.has("FACE") || e.has("ORIENTED_FACE"),
                e.has("PLANE"),
            )
        } else {
            (
                e.has("EDGE_CURVE"),
                e.has("EDGE") || e.has("ORIENTED_EDGE") || e.has("SUBEDGE"),
                e.has("LINE"),
            )
        };
        let bare = plain && !exact;
        if bare && edition >= Ap242Edition::Third {
            return Err(MeshLinkProblem::InvalidSource);
        }
        if !exact && !plain && !geometry {
            let invalid = e.has("CARTESIAN_POINT")
                || if face {
                    e.has("EDGE_CURVE") || e.has("EDGE") || e.has("LINE")
                } else {
                    e.has("FACE_SURFACE")
                        || e.has("ADVANCED_FACE")
                        || e.has("FACE")
                        || e.has("PLANE")
                };
            return Err(if invalid {
                MeshLinkProblem::InvalidSource
            } else {
                MeshLinkProblem::Unsupported
            });
        }
        match (mapped, face, geometry) {
            (None, _, _) if bare && self.destination >= Ap242Edition::Third => {
                Err(MeshLinkProblem::Narrowed)
            }
            (None, _, _) => Err(MeshLinkProblem::Unmapped),
            (Some(Target::Ambiguous), _, _) => Err(MeshLinkProblem::Ambiguous),
            (Some(t @ Target::Face(..)), true, false)
            | (Some(t @ Target::Plane(..)), true, true)
            | (Some(t @ Target::Edge(..)), false, false)
            | (Some(t @ Target::Line(..)), false, true) => Ok(t),
            _ => Err(MeshLinkProblem::WrongKind),
        }
    }
}
