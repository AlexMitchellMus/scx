// Written for solidcorex. Apache-2.0.
//! Test 6, **nested** (PT304): each shell of a region lies on that region's side of every
//! other shell of the region.
//!
//! The pin proves the same two ways (`AssertValid` tests 8 and 12): the infinite region is
//! the one `find_infinite_region` finds, and each inner shell of a bounded region
//! `is_inner_shell_of` that region's outer shell. One rule here covers both, and a region of
//! two skins besides:
//!
//! - in a bounded region, the inner shells (negative, test 5) lie inside the outer shell (the
//!   positive one) and outside each other: a cavity outside its solid's skin, or a cavity
//!   inside another cavity of the same region, is refused;
//! - in the outside region, every shell lies outside every other: a lump's skin recorded in
//!   the outside but lying inside another lump (or inside its cavity's lining) is refused;
//! - a bounded region of two positive shells has each inside the other, which no pair of
//!   closed shells that do not cross can be, so it is refused.
//!
//! **How.** A shell `x` lies wholly on one side of another `y` of its region (shells do not
//! cross: `check`'s faces-cross test owns that), so one point of `x` off `y` tells.
//! `scx_bodyq::shell_side` answers for a point of `x` against `y`'s faces alone, certified
//! by its rays (analytic and NURBS faces alike); a point it cannot decide (within
//! coincidence of `y`, where two shells touch at a vertex) is passed over for the next.
//! The points are `x`'s vertices by id, then its edges' middles, then a point inside each
//! of its faces, at most [`SAMPLES`] of each. `y`'s side `Unbounded` is its
//! region's side when `y` is negative (test 5's certified sign: its region surrounds it)
//! and not when `y` is positive.
//!
//! **Cost.** Only a region of two or more shells is read, so a body of one solid and no
//! cavity reads nothing. Two shells whose boxes do not meet are apart without a ray.
//! [`contract_since`](crate::contract_since) tests only the pairs with a shell an edit
//! touched, unless the shells or regions changed.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, BodyqRefusal, ShellSide, shell_box, shell_side};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, ShellId, VertexId};
use scx_mass::{Sign, SignedVolume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::error::{Breach, ContractError};

/// The most points of each kind (vertices, edge middles, face points) of a shell tried
/// against another before the side is undecided.
pub(crate) const SAMPLES: usize = 8;

/// Test 6 on `body`, `signs` test 5's certified volumes (every shell's); with `touched`,
/// only the pairs with a shell in it.
pub(crate) fn nested(
    body: &Brep,
    signs: &BTreeMap<ShellId, SignedVolume>,
    touched: Option<&BTreeSet<ShellId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), ContractError> {
    for region in body.regions() {
        let shells: Vec<ShellId> = region.shells().map(scx_brep::Shell::id).collect();
        if shells.len() < 2 {
            continue;
        }
        let r = region.id();
        let mut boxes: BTreeMap<ShellId, Option<Extent3d>> = BTreeMap::new();
        for &s in &shells {
            boxes.insert(s, shell_box(body, s).map_err(ContractError::Nest)?);
        }
        for &y in &shells {
            let positive = signs.get(&y).is_some_and(|v| v.sign == Sign::Positive);
            for &x in &shells {
                if x == y || touched.is_some_and(|t| !t.contains(&x) && !t.contains(&y)) {
                    continue;
                }
                let apart = match (
                    boxes.get(&x).copied().flatten(),
                    boxes.get(&y).copied().flatten(),
                ) {
                    (Some(bx), Some(by)) => bx.intersect(by).is_none(),
                    _ => true,
                };
                let side = if apart {
                    ShellSide::Unbounded
                } else {
                    side_of(body, x, y, budget, stop)?
                };
                let on_its_side = match side {
                    ShellSide::Of(s) => s == r,
                    ShellSide::Unbounded => !positive,
                };
                if !on_its_side {
                    return Err(ContractError::Broken(Breach::NotNested {
                        shell: x,
                        other: y,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// What [`shells_placed`] finds of the shells of a body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Placed {
    /// Each lies on its region's side of the region's other shells.
    Well,
    /// This one is proved not to: a closed cavity left standing in a hole that grew past it, or
    /// outside the skin that shrank past it.
    Wrong(ShellId),
    /// None is proved wrong, and this one's side, or its region's skin, is not settled.
    Open(ShellId),
}

/// Whether each shell of `body` lies on its region's side of the region's other shells, as
/// [`contract`](crate::contract) asks. The faces of shells that do not are not beside each
/// other and need not cross, so no search of the pairs of faces finds it.
///
/// A ray that ends on the region's own side of a shell does not tell a skin from a cavity's
/// lining, seen from outside the cavity. So a bounded region's skin is found first ([`skin_of`])
/// and every other shell must be seen from inside it; of two linings a point of one only must
/// not be past the other.
///
/// Reads nothing of a region of one shell, and asks no side of a sheet, which has none.
///
/// # Errors
///
/// The budget spent and the stop flag. Any other failure leaves its pair [`Placed::Open`] and
/// the rest are asked.
pub fn shells_placed(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Placed, ContractError> {
    let mut open = None;
    for region in body.regions() {
        // A shell of wires or a point alone has no side to lie on the wrong one of.
        let shells: Vec<ShellId> = region
            .shells()
            .filter(|s| s.faces().next().is_some())
            .map(scx_brep::Shell::id)
            .collect();
        if shells.len() < 2 {
            continue;
        }
        let skin = if region.is_outside() {
            None
        } else {
            let skin = skin_of(body, &shells, budget, cx)?;
            if skin.is_none() {
                open = open.or_else(|| shells.first().copied());
            }
            skin
        };
        let mut boxes: BTreeMap<ShellId, Option<Extent3d>> = BTreeMap::new();
        for &s in &shells {
            boxes.insert(
                s,
                settled(shell_box(body, s).map_err(ContractError::Nest))?.flatten(),
            );
        }
        for &y in shells.iter().filter(|&&y| parts(body, y)) {
            for &x in shells.iter().filter(|&&x| x != y) {
                let side = match (
                    boxes.get(&x).copied().flatten(),
                    boxes.get(&y).copied().flatten(),
                ) {
                    (Some(bx), Some(by)) if bx.intersect(by).is_none() => {
                        Some(ShellSide::Unbounded)
                    }
                    _ => settled(side_of(body, x, y, budget, cx.stop))?,
                };
                match side {
                    Some(ShellSide::Of(r)) if r != region.id() => return Ok(Placed::Wrong(x)),
                    Some(ShellSide::Unbounded) if skin == Some(y) => return Ok(Placed::Wrong(x)),
                    Some(_) => {}
                    None => open = open.or(Some(x)),
                }
            }
        }
    }
    Ok(open.map_or(Placed::Well, Placed::Open))
}

/// Whether shell `s` parts its region from another, as a sheet's does not.
fn parts(body: &Brep, s: ShellId) -> bool {
    body.shell(s).is_some_and(|s| {
        s.faces()
            .any(|(f, side)| f.shell(side.other()).region().id() != s.region().id())
    })
}

/// The skin of a bounded region of the shells `shells`: the one with the outside across it, as
/// the outside lies in no cavity; else the one whose certified volume is positive. `None` where
/// neither tells.
fn skin_of(
    body: &Brep,
    shells: &[ShellId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<ShellId>, ContractError> {
    let outer = shells.iter().copied().find(|&s| {
        body.shell(s).is_some_and(|s| {
            s.faces()
                .any(|(f, side)| f.shell(side.other()).region().is_outside())
        })
    });
    if outer.is_some() {
        return Ok(outer);
    }
    for &s in shells {
        let sign = scx_mass::net_volume_sign(body, s, cx.scratch, budget, cx.stop);
        if settled(sign.map_err(ContractError::Mass))? == Some(Sign::Positive) {
            return Ok(Some(s));
        }
    }
    Ok(None)
}

/// `read`, `None` where it failed for a reason of its own: the budget and the stop flag end the
/// caller's search too.
fn settled<T>(read: Result<T, ContractError>) -> Result<Option<T>, ContractError> {
    match read {
        Ok(t) => Ok(Some(t)),
        Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The side of `y` that shell `x` lies on, from the first of `x`'s points that decides.
fn side_of(
    body: &Brep,
    x: ShellId,
    y: ShellId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ShellSide, ContractError> {
    // The contract's work is the rays'; the walk over the outlines is not charged to it.
    let read = |s| ShellOutline::read(body, s, &mut Budget::unlimited(), stop);
    let side = read(x).and_then(|x| first_side(body, &x, &read(y)?, 0, budget, stop));
    side.map_err(ContractError::Nest)?
        .ok_or(ContractError::NestUndecided { shell: x, other: y })
}

/// The vertices and edges of a shell, read once for any number of [`shell_side_of`].
#[derive(Debug, Clone)]
pub struct ShellOutline {
    shell: ShellId,
    faces: usize,
    vertices: BTreeSet<VertexId>,
    edges: BTreeSet<EdgeId>,
}

impl ShellOutline {
    /// The outline of `shell`, at a unit for each face and each use of an edge.
    ///
    /// # Errors
    ///
    /// [`BodyqRefusal::NoShell`](scx_bodyq::BodyqRefusal::NoShell) for a shell the body does not
    /// have, the budget and the stop flag, asked before each face.
    pub fn read(
        body: &Brep,
        shell: ShellId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BodyqError> {
        let s = body
            .shell(shell)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoShell { shell }))?;
        let mut out = Self {
            shell,
            faces: 0,
            vertices: BTreeSet::new(),
            edges: BTreeSet::new(),
        };
        for (f, _) in s.faces() {
            stop.check()?;
            budget.charge(1)?;
            out.faces += 1;
            for u in f.uses() {
                budget.charge(1)?;
                let e = u.edge();
                out.edges.insert(e.id());
                out.vertices.extend(e.ends());
            }
        }
        Ok(out)
    }

    /// The shell.
    #[must_use]
    pub const fn shell(&self) -> ShellId {
        self.shell
    }
}

/// The side of the closed shell `y` that the shell `x` lies on, from the first point of `x` that
/// decides ([`scx_bodyq::shell_side`]): some of its vertices, then of its edges' middles, then of
/// its faces' insides. `None` where none does. It is the side of all of `x` only where the two do
/// not cross, which is not asked here ([`crate::faces_touch_pairs`]). Both outlines have to be read
/// from this same `body`, unchanged since.
///
/// Each point costs a unit for each face of `y`, besides what its rays cost, and the search for
/// points of `x` that `y` does not have too a unit for each sixteen of its vertices and edges.
///
/// # Errors
///
/// As [`scx_bodyq::shell_side`].
pub fn shell_side_of(
    body: &Brep,
    x: &ShellOutline,
    y: &ShellOutline,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShellSide>, BodyqError> {
    budget.charge(1 + (x.vertices.len() + x.edges.len()) as u64 / 16)?;
    first_side(body, x, y, y.faces as u64, budget, stop)
}

/// [`shell_side_of`] at `each` units a point besides its rays.
fn first_side(
    body: &Brep,
    x: &ShellOutline,
    y: &ShellOutline,
    each: u64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShellSide>, BodyqError> {
    for p in samples(body, x, y) {
        budget.charge(each)?;
        if let Some(side) = shell_side(body, y.shell, p, budget, stop)? {
            return Ok(Some(side));
        }
    }
    Ok(None)
}

/// Points on shell `x`, at most [`SAMPLES`] of each kind in turn: its vertices by id, the
/// middles of its edges by id, then a point of each face by id ([`scx_brep::Face::inner_point`];
/// any uv of a face with no loop). A shell touching another at a
/// vertex (a sphere cavity at a box's face, `seam-box-minus-sphere`) has its other points.
/// A vertex or edge `y` uses too lies on `y` and is left out: it stands within its own record
/// of `y`'s faces, which may be past the coincidence `shell_side` reads, and a side read
/// there would be the record's slack, not the shell's (PF4244: a block's corner recording
/// `1e-4` and standing `2e-5` inside its faces' planes, a small block's corner merged with it).
fn samples<'a>(
    body: &'a Brep,
    x: &'a ShellOutline,
    y: &'a ShellOutline,
) -> impl Iterator<Item = Point3> + 'a {
    let vertices = x.vertices.difference(&y.vertices);
    let vertices = vertices.filter_map(|&v| body.vertex(v).map(scx_brep::Vertex::point));
    let edges = x.edges.difference(&y.edges);
    let edges = edges.filter_map(|&e| match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    });
    let faces = body
        .shell(x.shell)
        .into_iter()
        .flat_map(scx_brep::Shell::faces);
    let faces = faces.filter_map(|(f, _)| {
        if f.loops().len() == 0 {
            Some(f.surface().point(f.uv_box()?.mid()))
        } else {
            f.inner_point()
        }
    });
    vertices
        .take(SAMPLES)
        .chain(edges.take(SAMPLES))
        .chain(faces.take(SAMPLES))
}
