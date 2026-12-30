// Written for solidcorex. Apache-2.0.
//! Edges a solid keeps though they lie farther off their faces than a thousandth of its size.
//!
//! Some programs write a closed solid whose faces do not quite reach the edges between them. Such
//! a part comes in as a solid ([`Assembler::gaps`]): the gap is the accuracy of the edge it was
//! measured on, a [`Raise`](crate::Raise) and a [`Note::WideGap`](crate::Note::WideGap) name it, and
//! no surface is moved. The volume is then known to about the gap times the area of the faces that
//! lie off.
//!
//! What it may not do is hide a face or join two that do not belong together, so an edge is kept
//! only where
//!
//! - its gap is at most the body's size over [`WIDEST`];
//! - it and every other edge of its faces are longer than the gap (each one's box is, so a small
//!   closed circle is as short as it is wide);
//! - its faces' surfaces come together there ([`come_together`]): by their angle and their bends at
//!   five points along it they meet within the widest gap, as the floor of a pocket and the face
//!   above it do not, and none lies farther off the edge than its own tightest radius. This chooses which edges to keep and proves nothing: the gap itself is
//!   certified over the whole edge, and so is the check below;
//! - the import's check of the whole body is then clean (`blocked` in `build.rs`): the edge, that
//!   wide, runs into nothing else.
//!
//! Any other such edge refuses the body as [`BuildError::GapPastBody`](crate::BuildError::GapPastBody).

use std::collections::BTreeMap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use super::{Assembler, Result, SolidOrSheet, edge_in_box};
use crate::import::{BuildError, GeomCause};

/// The body's size over the widest gap an edge of a solid is kept with.
pub(super) const WIDEST: f64 = 50.0;

/// The most faces round an edge that is kept: two, or four where two lumps touch along it.
const MOST_FACES: usize = 4;

/// Where along an edge its faces' angle and bends are read, as shares of its range: its ends and
/// between them, not evenly, so that no quarter turn of a circle repeats another.
const READ_AT: [f64; 5] = [0.0, 0.23, 0.48, 0.71, 1.0];

impl Assembler<'_> {
    /// Whether the edge `curve` over `over` between the faces `faces` is kept though `gap`, the widest
    /// of its gaps from them, is past a thousandth of the body's `size`. `shortest` keeps each face's
    /// [`Self::shortest_side`], read once however many edges ask. Every edge measured and every face
    /// read at a point is paid for first, and the stop asked.
    pub(super) fn keeps_wide(
        &self,
        faces: &[(usize, Option<f64>)],
        (curve, over): (&Curve, Extent1d),
        [gap, size]: [f64; 2],
        shortest: &mut BTreeMap<usize, f64>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool> {
        let widest = size / WIDEST;
        if self.kind != SolidOrSheet::Solid
            || !(2..=MOST_FACES).contains(&faces.len())
            || gap > widest
        {
            return Ok(false);
        }
        let mut surfaces = Vec::with_capacity(faces.len());
        for &(fi, _) in faces {
            let Some(f) = self.faces.get(fi) else {
                return Ok(false);
            };
            let short = if let Some(&short) = shortest.get(&fi) {
                short
            } else {
                let short = self.shortest_side(fi, budget, stop)?;
                shortest.insert(fi, short);
                short
            };
            if short <= gap {
                return Ok(false);
            }
            surfaces.push((f.entity, &f.surface));
        }
        for share in READ_AT {
            let t = over.min() + share * (over.max() - over.min());
            let side = if share < 1.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let Some(along) = curve.tangent_dir(t, side) else {
                return Ok(false);
            };
            let at = curve.point(t);
            let mut stands: Vec<Stand> = Vec::with_capacity(surfaces.len());
            for &(face, s) in &surfaces {
                stop.check().map_err(|_| BuildError::Cancelled)?;
                budget.charge(1).map_err(BuildError::Exhausted)?;
                let read = Stand::of(s, at, along.as_vec(), budget, stop);
                let Some(b) = read.map_err(|e| BuildError::Geometry {
                    entity: face,
                    cause: GeomCause::Surface(e),
                })?
                else {
                    return Ok(false);
                };
                if !stands.iter().all(|a| come_together(a, &b, widest)) {
                    return Ok(false);
                }
                stands.push(b);
            }
        }
        Ok(true)
    }

    /// The longest side of the box of the face's shortest edge, by that side; 0 where an edge has no
    /// box, or there is no such face.
    fn shortest_side(&self, face: usize, budget: &mut Budget, stop: &Stop) -> Result<f64> {
        let Some(face) = self.faces.get(face) else {
            return Ok(0.0);
        };
        let mut least = f64::INFINITY;
        for &(e, _) in face.loops.iter().flatten() {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let edge = self.edges.by_id(e);
            let poles = match edge.map(|e| &e.curve) {
                Some(Curve::Nurbs(n)) => n.points().len(),
                _ => 0,
            };
            budget
                .charge(1 + poles as u64 / 16)
                .map_err(BuildError::Exhausted)?;
            let side = edge.and_then(edge_in_box).map(|b| {
                let s = b.size();
                s.x.max(s.y).max(s.z)
            });
            least = least.min(side.unwrap_or(0.0));
        }
        Ok(least)
    }
}

/// How a surface stands beside a point of an edge: the point of it nearest that one, its normal
/// there, and how it bends across the edge about that normal.
struct Stand {
    foot: Point3,
    normal: Vec3,
    bend: f64,
}

impl Stand {
    /// `None` where the surface has no normal or bend there, the edge runs along its normal, or it
    /// lies farther off the surface than the radius of the surface's tightest bend: a wall of 0.2 round
    /// a rod whose rims are 1 is not that rod's.
    ///
    /// # Errors
    ///
    /// [`Surface::invert`]'s: the budget, the stop, or a search that fails inside.
    fn of(
        s: &Surface,
        at: Point3,
        along: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> core::result::Result<Option<Self>, SurfaceError> {
        let foot = s.invert(at, None, None, budget, stop)?.into_foot();
        let side = [Approach::Above; 2];
        let Some(normal) = s.normal(foot.at, side).map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        let bend = s
            .normal_curvature(foot.at, side, along.cross(normal))
            .filter(|b| b.largest * foot.distance <= 1.0);
        Ok(bend.map(|b| Self {
            foot: s.point(foot.at),
            normal,
            bend: b.along,
        }))
    }
}

/// Whether `a` and `b` meet within `widest` of the edge they are read beside. A step `t` across the
/// edge brings two surfaces nearer by their angle's sine times `t` and by half the difference of
/// their bends times `t` squared, so that must make up for how far apart they stand. `t` is `widest`,
/// or the radius of the tighter bend where that is less: a surface has no more of its bend to give
/// than that. Two parallel planes never do, nor two surfaces a distance `d` apart all along, such as
/// two pipes or balls about one centre: of radii `r` and `r + d` they gain `r * d / (2 * (r + d))`, less than
/// `d`. A round that runs into a plane smoothly is off it by its gap whether it cuts it or not: its
/// bend is what tells it from a floor below a lid, up to half its radius.
fn come_together(a: &Stand, b: &Stand, widest: f64) -> bool {
    let between = a.foot - b.foot;
    let apart = between.dot(a.normal).abs().max(between.dot(b.normal).abs());
    let sine = a.normal.cross(b.normal).length();
    let turned = if a.normal.dot(b.normal) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let bends = (a.bend - turned * b.bend).abs();
    let tightest = a.bend.abs().max(b.bend.abs());
    let step = if tightest * widest > 1.0 {
        1.0 / tightest
    } else {
        widest
    };
    apart <= step * sine + 0.5 * bends * step * step
}
