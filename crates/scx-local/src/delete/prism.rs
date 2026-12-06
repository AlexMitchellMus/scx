// Written for solidcorex. Apache-2.0.
//! Neighbours that run on along one direction and never enclose the gap (PF1245, the pin's
//! `open_piece_limit` cause [`NoClosure::NotEnclosed`](super::NoClosure::NotEnclosed),
//! `blend/feature_executive.rs`).
//!
//! Say every neighbour of a gap holds the lines along one direction `d`. That means a plane
//! whose normal is square to `d`, a cylinder whose axis is along `d`, or a NURBS surface ruled
//! along `d` (degree 1 with two control rows, each pair apart along `d`, with equal weights).
//! Then each neighbour, however far it runs on, is a ruled surface along `d`. So it projects
//! along `d` onto a curve, and any patch built from the neighbours projects onto curves of
//! no area. A patch spanning the gap's cycle has the cycle as its boundary, so the flux of
//! `d` through the patch is the projected cycle's signed area. That is the same as the flux
//! through the deleted faces, which share the boundary. Here every deleted face is a plane
//! whose outward normal points the same strict side of `d`, so that flux is not zero. Hence
//! no patch on the neighbours exists, run on as far as you like: the pin's patch keeps an
//! open edge off the loop, and it refuses that.
//!
//! Every test is exact on the stored numbers, as in [`super::on_axis`]. A plane's normal and
//! a cylinder's axis are the frame's stored z. A NURBS ruling is the exact difference of its
//! stored homogeneous points. Signs come from [`Expansion`]. Surfaces whose rounded numbers
//! only nearly hold `d` are not judged here. Their gap keeps its other closures and refusals.

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, FaceId, FaceSide};
use scx_num::expansion::Expansion;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::error::LocalError;
use crate::replace::absent;

use super::{Bound, bound_use};

/// An exact vector: each component an [`Expansion`].
type Exact = [Expansion; 3];

fn of(v: [f64; 3]) -> Exact {
    v.map(Expansion::of)
}

/// A frame's stored z, exactly.
fn z_of(f: &scx_num::frame::Frame) -> Exact {
    let z = f.z();
    of([z.x, z.y, z.z])
}

fn dot(a: &Exact, b: &Exact) -> Expansion {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn cross(a: &Exact, b: &Exact) -> Exact {
    [
        a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
        a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
    ]
}

fn is_zero(a: &Exact) -> bool {
    a.iter().all(|x| x.sign() == 0)
}

/// What a neighbour asks of `d`: square to a normal, or along a ruling.
enum Holds {
    Square(Exact),
    Along(Exact),
}

/// The ruling of a NURBS surface of degree 1 and two control rows along one parameter, every
/// pair of rows apart along it (exactly, on the stored homogeneous numbers, the weights
/// equal): the difference of its first pair that is not zero. `None` otherwise.
fn ruling(n: &scx_nurbs_surface::NurbsSurface<3>) -> Option<Exact> {
    let pts = n.weighted_points().unwrap_or_else(|| n.points());
    let w = n.weights();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let count = match axis {
            ParamAxis::U => pts.nrows(),
            ParamAxis::V => pts.ncols(),
        };
        if n.degree(axis) != 1 || count != 2 {
            continue;
        }
        let other = match axis {
            ParamAxis::U => pts.ncols(),
            ParamAxis::V => pts.nrows(),
        };
        let at = |k: usize, j: usize| match axis {
            ParamAxis::U => (k, j),
            ParamAxis::V => (j, k),
        };
        let mut r: Option<Exact> = None;
        let mut all = true;
        for j in 0..other {
            let ((i0, j0), (i1, j1)) = (at(0, j), at(1, j));
            let (Some(p), Some(q)) = (pts.get(i0, j0), pts.get(i1, j1)) else {
                all = false;
                break;
            };
            if let Some(w) = w
                && w.get(i0, j0) != w.get(i1, j1)
            {
                all = false;
                break;
            }
            let [qx, qy, qz] = *q;
            let [px, py, pz] = *p;
            let dj = [
                Expansion::difference(qx, px),
                Expansion::difference(qy, py),
                Expansion::difference(qz, pz),
            ];
            if is_zero(&dj) {
                continue;
            }
            match &r {
                None => r = Some(dj),
                Some(r0) => {
                    if !is_zero(&cross(r0, &dj)) {
                        all = false;
                        break;
                    }
                }
            }
        }
        if all && r.is_some() {
            return r;
        }
    }
    None
}

fn holds(s: &Surface) -> Option<Holds> {
    match s {
        Surface::Plane(p) => Some(Holds::Square(z_of(p.frame()))),
        Surface::Cylinder(c) => Some(Holds::Along(z_of(c.frame()))),
        Surface::Nurbs(n) => ruling(n).map(Holds::Along),
        _ => None,
    }
}

/// The one direction every neighbour in `neighbours` holds, if the stored numbers fix one
/// exactly (module docs).
fn direction(body: &Brep, neighbours: &BTreeSet<FaceId>) -> Result<Option<Exact>, LocalError> {
    let mut square = Vec::new();
    let mut along = Vec::new();
    for &f in neighbours {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        match holds(face.surface()) {
            Some(Holds::Square(n)) => square.push(n),
            Some(Holds::Along(r)) => along.push(r),
            None => return Ok(None),
        }
    }
    let d = if let Some(r0) = along.first() {
        if !along.iter().all(|r| is_zero(&cross(r0, r))) {
            return Ok(None);
        }
        r0.clone()
    } else {
        // two normals that are not parallel fix `d`, square to both
        let Some(d) = square.iter().enumerate().find_map(|(i, a)| {
            square
                .iter()
                .skip(i + 1)
                .map(|b| cross(a, b))
                .find(|c| !is_zero(c))
        }) else {
            return Ok(None);
        };
        d
    };
    Ok(square.iter().all(|n| dot(n, &d).sign() == 0).then_some(d))
}

/// Whether the neighbours of the gap that `faces` leave (`neighbours`) all hold one direction
/// that the gap's cycle winds round. Each deleted face must be a plane with material on one
/// side whose outward normal leans the same strict way along that direction. Then nothing the
/// neighbours run on to closes the gap (module docs).
pub(super) fn never_encloses(
    body: &Brep,
    faces: &[FaceId],
    neighbours: &BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    let Some(d) = direction(body, neighbours)? else {
        return Ok(false);
    };
    let mut side = 0;
    for &g in faces {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        let Surface::Plane(p) = face.surface() else {
            return Ok(false);
        };
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        // the outward normal: the natural one where the material is behind
        let out = match (front, back) {
            (false, true) => 1,
            (true, false) => -1,
            _ => return Ok(false),
        };
        let s = out * dot(&z_of(p.frame()), &d).sign();
        if s == 0 || (side != 0 && s != side) {
            return Ok(false);
        }
        side = s;
    }
    Ok(side != 0)
}

/// Whether gap cycle `c` alone is one no patch on its neighbours closes, where the gap has
/// other cycles too: the pin builds a patch per loop and refuses the whole delete when one
/// loop's patch keeps an open piece (`open_piece_limit`,
/// [`NoClosure::NotEnclosed`](super::NoClosure::NotEnclosed)). The cycle is exactly one loop of one deleted plane
/// face (its edges that loop's), and its neighbours all hold one direction `d`
/// ([`never_encloses`] with that face alone). The flux argument above then holds for the
/// cycle on its own: the loop is simple and planar, so its projection along `d` bounds a
/// signed area of the loop's area times the face normal's part along `d`, not zero, while
/// any patch on the neighbours projects onto curves (PF1228).
pub(super) fn cycle_never_encloses(
    body: &Brep,
    faces: &[FaceId],
    c: &[Bound],
) -> Result<bool, LocalError> {
    let mut edges = BTreeSet::new();
    for b in c {
        edges.insert(bound_use(body, b)?.edge);
    }
    let neighbours: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
    for &g in faces {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        for lp in &face.record().loops {
            let own: BTreeSet<EdgeId> = lp.uses.iter().map(|u| u.edge).collect();
            if lp.uses.len() == c.len() && own == edges {
                return never_encloses(body, &[g], &neighbours);
            }
        }
    }
    Ok(false)
}

/// Whether gap cycle `c` is the whole outer loop of its one neighbour, a plane: the pin's
/// patch for that loop is the plane grown past the face less the face (`ext_surface_rebuild`),
/// one sheet whose grown rim is off the loop and meets no other neighbour's, so it keeps an
/// open piece and refuses [`NoClosure::NotEnclosed`](super::NoClosure::NotEnclosed)
/// (`open_piece_limit`): decided from the topology and the kind alone (PF1228,
/// `single_face_flathead_screw_top_3`: the shank's floor disc).
pub(super) fn lone_plane(body: &Brep, c: &[Bound]) -> Result<bool, LocalError> {
    let Some(first) = c.first() else {
        return Ok(false);
    };
    if c.iter().any(|b| b.face != first.face || b.lp != 0) {
        return Ok(false);
    }
    let face = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(false);
    }
    Ok(face
        .record()
        .loops
        .first()
        .is_some_and(|lp| lp.uses.len() == c.len()))
}

/// Whether gap cycle `c`, whose neighbours are all planes holding one direction `d`, winds
/// round `d`: its projection along `d` bounds an area more than the delete's tolerance `tol`
/// times its length. Each edge lies on a plane square to `d`, so its projection lies on that
/// plane's trace line, and the area it sweeps about any point depends on its two ends alone:
/// the projected cycle's signed area is the polygon's through the cycle's vertices. That is
/// the flux of `d` through any patch the cycle bounds, while a patch on the neighbours
/// projects onto lines, so none exists (module docs). Unlike [`never_encloses`] it asks
/// nothing of the deleted faces: a round, a boss and its top inside four walls
/// (`single_loop_outer_defillet_2`, PF1566).
pub(super) fn walls_never_enclose(body: &Brep, c: &[Bound], tol: f64) -> Result<bool, LocalError> {
    let neighbours: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
    for &f in &neighbours {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        if !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(false);
        }
    }
    let Some(d) = direction(body, &neighbours)? else {
        return Ok(false);
    };
    let one = Expansion::of(1.0);
    let d = scx_num::vector3d::Vec3::new(
        d[0].quotient(&one),
        d[1].quotient(&one),
        d[2].quotient(&one),
    );
    let Some((_, d)) = d.length_and_unit() else {
        return Ok(false);
    };
    let d = d.as_vec();
    let mut points = Vec::with_capacity(c.len());
    for b in c {
        points.push(
            body.vertex(b.from)
                .ok_or_else(|| absent(b.from.into()))?
                .point()
                .to_vec(),
        );
    }
    let (mut area, mut length) = (0.0, 0.0);
    for (p, q) in points.iter().zip(points.iter().cycle().skip(1)) {
        area += 0.5 * p.cross(*q).dot(d);
        length += (*q - *p).length();
    }
    Ok(area.abs() > tol * length)
}
