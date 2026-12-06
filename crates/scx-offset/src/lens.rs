// Written for solidcorex. Apache-2.0.
//! An empty lens (the pin's `offset_executive/empty_lens.rs`, research 88 "offset port slice
//! 14 as built"): a face of two edges whose offset shrinks to nothing, its two neighbours
//! meeting each other directly where it was.
//!
//! **The lens.** A plane face `P` of one loop of two runs of edges, each run between `P` and
//! a neighbour (`N1`, `N2`, two faces), every edge convex along its whole length, whose two
//! corners are where only `P`, `N1` and `N2` meet and any vertex inside a run where only `P`
//! and that run's face meet (on its own seam: research 88 "offset port slice 17 as built"):
//! the cut a plane takes off the rim between two faces (a flat across a cylinder's top
//! edge). The planar winding route drops a lens of planes.
//!
//! **The strip** (research 88 "offset port slice 15 as built"). A plane face `P` of one loop
//! of four edges to four distinct faces, every edge convex: a chamfer across an edge between
//! `N1` and `N2`, its ends on the faces at the edge's ends. Moved in, its offset shrinks to the
//! line `N1' ∩ N2'` and past it to nothing, as a lens's does.
//!
//! **The event.** Moved in, the lens's offset `P'` can shrink to nothing: the offsets of `N1`
//! and `N2` no longer reach `P'`, and the edges `N1 ∩ N2` at the lens's two vertices run on
//! into each other. Its trim then has no corners, and the face-by-face offset would refuse it
//! as a change of topology.
//!
//! **The route, decided up front** ([`empty`]). The face's offset is empty when the moved
//! neighbours' meet `C' = N1' ∩ N2'` lies wholly on `P'`'s inner side, within the resolution
//! (a face moved to a line or a point goes too: the pin's `empty::collapsed`), while the meet
//! before the move lies beyond `P` (the face cuts it off: neighbours that part towards `P` do
//! not qualify). It is decided in closed form:
//! - a lens on a plane and a cylinder or cone across its axis, or a sphere (research 88
//!   "offset port slice 16 as built"): `C'` is a circle in the moved plane, its greatest
//!   height along `P`'s outward normal `n` `n·c + r' |n - (n·m)m|` ([`meet_top`]); for a
//!   cylinder of radius 10 and height 20 cut by `z - x = 29`, all moved in by `d`, empty where
//!   `d >= 1/(2 - √2)`;
//! - a lens on a cylinder or cone and a plane at a slant to its axis (a mitre, research 88
//!   "offset port slices 19 and 20 as built"): `C'` is an ellipse, its greatest height in
//!   closed form ([`section_top`]), for a cylinder `n·c + r' |n - m (n·z)/(m·z)|` for the
//!   axis `z`;
//! - a strip whose opposite neighbours `N1`, `N2` are planes meeting in a line square to `n`:
//!   its height is constant, from a point of the line ([`line_top`]).
//!
//! **A lens on a sphere or a cylinder** (research 88 "offset-exec2 slice 1 as built"), its
//! material inside: the same event, with "below the moved plane" read as "within the moved
//! radius of the centre or axis" ([`round_lens`]). The meet must be a circle (a plane and a
//! cylinder or cone across its axis, or a sphere), whose greatest distance from a centre, or
//! from an axis along or square to its normal, is closed form ([`Ring::far`]); for a cylinder
//! of radius 10 and height 20 whose top rim is cut by the cylinder of radius 100 about the
//! axis along `y` through `(56.2, 0, -56.2)`, all moved in by `d`, empty from `d ≈ 2.341`.
//!
//! **A lens on a sphere, a cylinder or a cone with its material outside** (a notch the round
//! solid cuts in its neighbours' rim, its edges still convex: research 88 "offset-exec4 slice
//! 1 as built"): moved in, the round solid grows and the meet moves away from it, so the lens
//! goes once the moved meet keeps out of the grown solid ([`hollow_lens`], [`Ring::near`]);
//! for a cylinder of radius 10 and height 20 less the cone of radius `10.5 + z/2` about the
//! vertical through `(-30, 0)`, from `d ≈ 1.309`.
//!
//! A face the asked planes close as they pass it, by the pin's offset of faces' reading
//! ([`crate::passes::closes`]: a chamfer beside a block's top lowered past it), is no lens
//! here: the passes squeeze it out with every face closing beside it, where deleting it alone
//! would leave its mitres against chamfers still there. Convexity is read last, on a face that
//! passes. Other faces take the face-by-face offset,
//! as before. Several empty faces go one at a time: the rest, offset, is read again (research
//! 88 "offset port slice 18 as built": two lenses on one rim).
//!
//! **What is built.** An empty face is deleted ([`scx_local::delete_faces`]: a lens's `N1`
//! and `N2` meet along their own rim, a chamfer's close to the sharp edge) and what is left is
//! offset. Near the lens the body is the one
//! without it cut by `P`'s side, every edge there convex, so its sharp offset is the other's
//! offset cut by `P'`'s side; that cut takes nothing when the whole offset lies on `P'`'s
//! inner side, which is checked ([`Lens::inside`]: every face's extent along `n`, planes,
//! cylinders and cones by their edges, a sphere by its ball, a NURBS face by its net, at most
//! `P'`'s height; for a round lens every face's distance from the centre or axis, read the
//! same way, at most the moved radius; for one with its material outside every face's extent
//! along the normal of the grown solid's tangent plane at the meet's nearest point at least
//! the plane's level, [`About::tangent`]). A deletion refused, or an offset not shown inside, is
//! [`OffsetUnsupported::TopologyChanges`] naming the lens.
//!
//! The pin decides the event from its edges' trims (neither curve reaches the third offset at
//! either vertex) and mates the neighbours' offsets across the lens; here the neighbours are
//! mated before the offset, the event decided from the closed-form meet and proved on the
//! result. The pin's `empty::collapsed` removes, after the offset, a plane face whose straight
//! edges' hull is a line within the tolerance; here such a face is a strip or a lens that the
//! up-front test takes. Not built: a lens on a torus or a NURBS face; a round lens whose meet
//! is not a circle, or (material outside) whose axis is not along the circle's; a strip on a
//! curved face; a concave lens (a notch's
//! ceiling: the shell builds the pin's slotted frustum by its own route); other neighbour
//! pairs; and a collapsed face of other shapes.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_local::{Deleted, LocalError};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Alignment, Point3, Vec3};
use scx_surface::Surface;

use crate::consumed::extent;
use crate::error::{OffsetError, OffsetUnsupported};
use crate::thin::{net_hull, outward_plane};

/// `face`'s two neighbours where it is a lens (module docs; its convexity is read by
/// [`convex`]).
fn lens_of(face: Face<'_>) -> Option<[FaceId; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let by: Vec<FaceId> = edges.iter().map(other).collect::<Option<_>>()?;
    let ids: BTreeSet<_> = edges.iter().map(|e| e.id()).collect();
    // Two runs of edges, one on each neighbour, in turn round the loop.
    let turns = (0..by.len())
        .filter(|&i| by.get(i) != by.get((i + 1) % by.len()))
        .count();
    let pair: Vec<FaceId> = by
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let [n1, n2] = pair[..] else {
        return None;
    };
    if ids.len() != edges.len() || turns != 2 {
        return None;
    }
    // Its two corners are where only the three faces meet; a vertex inside a run is where only
    // the lens and that run's face meet (on that face's own seam).
    let three = BTreeSet::from([face.id(), n1, n2]);
    let mut seen = BTreeSet::new();
    let mut corners = 0;
    for v in edges.iter().flat_map(|e| [e.start(), e.end()]) {
        if !seen.insert(v.id()) {
            continue;
        }
        let at: BTreeSet<FaceId> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
        if at == three {
            corners += 1;
        } else if at.len() != 2 || !at.contains(&face.id()) {
            return None;
        }
    }
    (corners == 2).then_some([n1, n2])
}

/// The distance `face` is asked to move by, zero where it is not asked.
fn asked(asks: &[(FaceId, Length)], face: FaceId) -> f64 {
    asks.iter()
        .find(|&&(f, _)| f == face)
        .map_or(0.0, |&(_, d)| d.mm())
}

/// `1` where `face`'s natural normal points out of its material, `-1` where it points in.
fn out_sign(face: Face<'_>) -> f64 {
    if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    }
}

/// The greatest height along `n` of the moved neighbours' meet `C' = N1' ∩ N2'` near the
/// lens, in closed form; `None` for other pairs, or where the moved surface shrinks past
/// its axis or centre or misses the moved plane (normal `m`):
/// - a cylinder or cone and any plane not along its axis: `C'` is an ellipse, its greatest
///   height the larger root of a quadratic ([`section_top`]; research 88 "offset port slices
///   19 and 20 as built"); across the axis the circle's `n·c + r' |n - (n·m)m|`, `c` on the
///   axis and `r'` the radius at that height. A cone's radii are read at two of its points
///   and its move is over `cos α` (`√(1 + k²)` for the slope `k`);
/// - a sphere and any plane: a circle about the centre's foot `c` on the plane,
///   `r' = √(R'² - e²)` for the moved radius `R'` and the centre's distance `e` from the
///   plane.
fn meet_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let Moved { m, level, round } = moved(body, pair, asks)?;
    let tol = body.resolution().xsect().mm();
    match round {
        Round::Axial { o, z, a, k } => section_top(n, m, level, (o, z), (a, k), tol),
        Round::Ball { o, big } => {
            let e = level - m.dot(o.to_vec());
            let r2 = big * big - e * e;
            if r2 <= 0.0 {
                return None;
            }
            let r = r2.sqrt();
            if r <= tol {
                return None;
            }
            // A circle about the centre's foot `c`: `n·c + r |n - (n·m)m|`.
            Some(n.dot(o.to_vec()) + n.dot(m) * e + r * (n - m * n.dot(m)).length())
        }
    }
}

/// A lens's plane and round neighbours moved by `asks` ([`moved`]).
struct Moved {
    /// The plane's outward normal.
    m: Vec3,
    /// The moved plane's level along `m`.
    level: f64,
    /// The moved round neighbour.
    round: Round,
}

/// A round neighbour moved.
#[derive(Clone, Copy)]
enum Round {
    /// A cylinder (`k = 0`) or cone about the axis `z` through `o`, of radius `a + k w` at
    /// height `w` along it.
    Axial { o: Point3, z: Vec3, a: f64, k: f64 },
    /// A sphere about `o` of radius `big`.
    Ball { o: Point3, big: f64 },
}

/// The pair's plane and round neighbour moved by `asks` (see [`meet_top`]); `None` for other
/// pairs, a cylinder along the plane, or a sphere moved to its centre.
fn moved(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Moved> {
    let faces = pair.map(|f| body.face(f));
    let [Some(x), Some(y)] = faces else {
        return None;
    };
    let (round, plane) = match (x.surface(), y.surface()) {
        (_, Surface::Plane(_)) => (x, y),
        (Surface::Plane(_), _) => (y, x),
        _ => return None,
    };
    let (o2, m) = outward_plane(plane)?;
    let level = m.dot(o2.to_vec()) + asked(asks, plane.id());
    let tol = body.resolution().xsect().mm();
    let moved = asked(asks, round.id());
    let round = match round.surface() {
        Surface::Cylinder(c) => {
            // The way out: the natural normal (away from the axis when forward) turned out
            // of the material.
            let r = c.radius().mm() + c.sense().sign() * out_sign(round) * moved;
            let z = c.frame().z().as_vec();
            if m.is_perpendicular_to(z, EFF_ZERO_RAD) {
                return None;
            }
            Round::Axial {
                o: c.frame().origin(),
                z,
                a: r,
                k: 0.0,
            }
        }
        Surface::Cone(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            let read = |v: f64| {
                let p = c.point(Point2::new(0.0, v));
                let w = z.dot(p - o);
                let radial = (p - o) - z * w;
                (w, radial)
            };
            let ((w0, a0), (w1, a1)) = (read(0.0), read(1.0));
            let (rho0, rho1) = (a0.length(), a1.length());
            let k = (rho1 - rho0) / (w1 - w0);
            // The natural normal's side of the axis, at the wider of the two points.
            let (v, radial) = if rho0 >= rho1 { (0.0, a0) } else { (1.0, a1) };
            let natural = c.normal(Point2::new(0.0, v))?.as_vec();
            let away = natural.dot(radial).signum() * out_sign(round);
            let grow = away * moved * (1.0 + k * k).sqrt();
            Round::Axial {
                o,
                z,
                a: rho0 - k * w0 + grow,
                k,
            }
        }
        Surface::Sphere(sp) => {
            let big = sp.radius().mm() + sp.sense().sign() * out_sign(round) * moved;
            if big <= tol {
                return None;
            }
            Round::Ball {
                o: sp.frame().origin(),
                big,
            }
        }
        _ => return None,
    };
    Some(Moved { m, level, round })
}

/// The moved neighbours' meet `C' = N1' ∩ N2'` where it is a circle (a cylinder or cone
/// across its axis, or a sphere, and a plane): its centre, the plane's normal and its radius,
/// above the resolution. `None` otherwise.
fn meet_circle(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Ring> {
    let Moved { m, level, round } = moved(body, pair, asks)?;
    let tol = body.resolution().xsect().mm();
    let (c, r) = match round {
        Round::Axial { o, z, a, k } => {
            if !m.is_parallel_to(z, EFF_ZERO_RAD) {
                return None;
            }
            let w = (level - m.dot(o.to_vec())) / m.dot(z);
            (o + z * w, a + k * w)
        }
        Round::Ball { o, big } => {
            let e = level - m.dot(o.to_vec());
            let r2 = big * big - e * e;
            if r2 <= 0.0 {
                return None;
            }
            (o + m * e, r2.sqrt())
        }
    };
    (r > tol).then_some(Ring { c, m, r })
}

/// The greatest height along `n` of the section of the round surface of radius `a + k w` at
/// height `w` along the axis `z` through `o` (a cylinder where `k = 0`) by the plane
/// `m·p = level`, where that section is an ellipse on the surface's own side of its axis, of
/// radius above `tol` all round; `None` otherwise.
///
/// For `u` square to `z`, the section's point over `u` lies at height
/// `w = (L - a (m·u)) / (m·z + k (m·u))` (`L = level - m·o`) and radius
/// `ρ = R / (m·z + k (m·u))` (`R = a (m·z) + k L`), and its height along `n` less `n·o` is
/// `(A + b·u) / (D + e·u)`, with `A = (n·z) L`, `b = R n⊥ - (n·z) a m⊥`, `D = m·z` and
/// `e = k m⊥` (`⊥` the part square to `z`). With `D > |e|` (taking the signs so that
/// `D > 0`) the section is an ellipse; `R > 0` puts it on the surface's side. A height `λ`
/// is reached where `A - λD + (b - λe)·u = 0` has a unit `u`, that is where
/// `(A - λD)² <= |b - λe|²`, a quadratic in `λ` opening up, so the greatest is its larger
/// root. Across the axis (`m⊥ = 0`) it is the circle's `n·c + ρ |n⊥|`; for a cylinder it is
/// `n·c + a |n - m (n·z)/(m·z)|`.
fn section_top(
    n: Vec3,
    m: Vec3,
    level: f64,
    (o, z): (Point3, Vec3),
    (a, k): (f64, f64),
    tol: f64,
) -> Option<f64> {
    let l = level - m.dot(o.to_vec());
    let (mz, nz) = (m.dot(z), n.dot(z));
    let (m_perp, n_perp) = (m - z * mz, n - z * nz);
    let s = mz.signum();
    let (big_a, b, d, e) = (
        s * nz * l,
        (n_perp * (a * mz + k * l) - m_perp * (nz * a)) * s,
        s * mz,
        m_perp * (k * s),
    );
    let r = s * (a * mz + k * l);
    let reach = e.length();
    // The least radius, where the denominator is greatest.
    if d <= reach || r / (d + reach) <= tol {
        return None;
    }
    let q = d * d - reach * reach;
    let p = big_a * d - b.dot(e);
    let c = big_a * big_a - b.dot(b);
    let disc = p * p - q * c;
    if disc < 0.0 {
        return None;
    }
    Some(n.dot(o.to_vec()) + (p + disc.sqrt()) / q)
}

/// `face`'s two pairs of opposite neighbours where it is a strip (module docs; its convexity
/// is read by [`convex`]).
fn strip_of(face: Face<'_>) -> Option<[[FaceId; 2]; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let [a, b, c, d] = edges.as_slice() else {
        return None;
    };
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let n = [other(a)?, other(b)?, other(c)?, other(d)?];
    if n.iter().collect::<BTreeSet<_>>().len() != 4 {
        return None;
    }
    Some([[n[0], n[2]], [n[1], n[3]]])
}

/// Whether every edge of `face` is convex along its whole length.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] where the context's budget runs
/// out or its stop is set (PF1489); any other refusal of an edge's read is an edge that is not
/// shown convex.
fn convex(body: &Brep, face: Face<'_>, cx: &Cx<'_>) -> Result<bool, OffsetError> {
    let mut budget = cx.budget();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        match convex_along(body, u.edge().id(), EFF_ZERO_RAD, &mut budget, cx.stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// The height along `n` of the moved planes' meet `N1' ∩ N2'`, a line along the strip;
/// `None` where the pair is not two planes meeting in a line square to `n`. With unit normals
/// `m1`, `m2` at levels `c1`, `c2` and `u = m1 × m2`, a point of the line is
/// `(c1 (m2 × u) + c2 (u × m1)) / |u|²`.
fn line_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let [Some(x), Some(y)] = pair.map(|f| body.face(f)) else {
        return None;
    };
    let (o1, m1) = outward_plane(x)?;
    let (o2, m2) = outward_plane(y)?;
    if m1.alignment(m2, EFF_ZERO_RAD) != Alignment::Neither {
        return None;
    }
    let u = m1.cross(m2);
    if !u.is_perpendicular_to(n, EFF_ZERO_RAD) {
        return None;
    }
    let c1 = m1.dot(o1.to_vec()) + asked(asks, x.id());
    let c2 = m2.dot(o2.to_vec()) + asked(asks, y.id());
    let q = (m2.cross(u) * c1 + u.cross(m1) * c2) * (1.0 / u.dot(u));
    Some(n.dot(q))
}

/// The body with its lens deleted, where `body` has a lens whose offset by `asks` is empty
/// (module docs): its moved neighbours' meet lies wholly below its moved plane, by
/// [`meet_top`], or within its moved sphere or cylinder, by [`round_lens`]. `None` where
/// there is no such lens.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the lens where its deletion is refused;
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
pub(crate) fn empty(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Lens>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let mut found = None;
    for f in body.faces() {
        // A face beside moved planes that closes as they pass it is the pin's offset of
        // faces' event: squeezed out on the way with every face that closes beside it
        // (`crate::passes`), never deleted alone here.
        if crate::passes::closes(body, asks, f.id()) {
            continue;
        }
        let side = match outward_plane(f) {
            Some((o, n)) => plane_lens(body, f, asks, (o, n), tol),
            None => round_lens(body, f, asks, tol),
        };
        if let Some(side) = side
            && convex(body, f, cx)?
        {
            found = Some((f.id(), side));
            break;
        }
    }
    let Some((lens, side)) = found else {
        return Ok(None);
    };
    let cut = scx_local::delete_faces(body, &[lens], cx).map_err(|e| match e {
        LocalError::Refused(_) | LocalError::Unsupported(_) => refused(lens),
        LocalError::Stopped => OffsetError::Stopped,
        e => OffsetError::Local(e),
    })?;
    Ok(Some(Lens {
        cut,
        face: lens,
        side,
    }))
}

/// The side of the plane face `f` (point `o`, outward normal `n`) moved by `asks`, where `f`
/// is a lens or a strip whose offset is empty: its neighbours' meet cut off by the face, and
/// below the face's moved plane once moved (within the resolution: a face moved to a line
/// goes too, the pin's `empty::collapsed`).
fn plane_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    (o, n): (Point3, Vec3),
    tol: f64,
) -> Option<Side> {
    let level = n.dot(o.to_vec());
    let height = level + asked(asks, f.id());
    let gone = |before: Option<f64>, after: Option<f64>| {
        before.is_some_and(|t| t > level + tol) && after.is_some_and(|t| t <= height + tol)
    };
    let empty = if let Some(pair) = lens_of(f) {
        gone(meet_top(body, pair, &[], n), meet_top(body, pair, asks, n))
    } else if let Some(pairs) = strip_of(f) {
        pairs
            .into_iter()
            .any(|pair| gone(line_top(body, pair, &[], n), line_top(body, pair, asks, n)))
    } else {
        false
    };
    empty.then_some(Side::Plane { n, height })
}

/// The side of the lens `f` on a sphere, a cylinder or a cone with its material inside, moved
/// by `asks`, where its offset is empty: its neighbours' meet is a circle ([`meet_circle`])
/// reaching farther than the face's radius from its centre or axis, and within the moved
/// radius once moved (within the resolution), each read in closed form ([`Ring::far`]). A
/// cone's reach is its level `ρ - t tan α` (the distance from the axis less the radius's
/// growth along it: the radius at the frame's origin on the cone), and its offset by `δ` is
/// the level `r + δ √(1 + tan² α)`. `None` for other faces, and where the circle's reach is
/// only bounded.
fn round_lens(body: &Brep, f: Face<'_>, asks: &[(FaceId, Length)], tol: f64) -> Option<Side> {
    let (about, radius) = match f.surface() {
        Surface::Sphere(s) => (About::Point(s.frame().origin()), s.radius().mm()),
        Surface::Cylinder(c) => (
            About::Line(c.frame().origin(), c.frame().z().as_vec()),
            c.radius().mm(),
        ),
        Surface::Cone(c) => (
            About::Cone(c.frame().origin(), c.frame().z().as_vec(), c.slope()),
            c.radius().mm(),
        ),
        _ => return None,
    };
    // The outward normal points away from the centre or axis: the material is inside.
    let away = match f.surface() {
        Surface::Sphere(s) => s.sense().sign(),
        Surface::Cylinder(c) => c.sense().sign(),
        Surface::Cone(c) => c.sense().sign(),
        _ => return None,
    } * out_sign(f);
    // A cone's level moves by the offset over the cosine of its half-angle.
    let stretch = match about {
        About::Cone(_, _, k) => (1.0 + k * k).sqrt(),
        About::Point(_) | About::Line(..) => 1.0,
    };
    if away < 0.0 {
        return hollow_lens(body, f, asks, (about, radius, stretch), tol);
    }
    let moved = radius + asked(asks, f.id()) * stretch;
    if away <= 0.0 || moved <= tol {
        return None;
    }
    let pair = lens_of(f)?;
    let (before, true) = meet_circle(body, pair, &[])?.far(about) else {
        return None;
    };
    let (after, true) = meet_circle(body, pair, asks)?.far(about) else {
        return None;
    };
    (before > radius + tol && after <= moved + tol).then_some(Side::Round {
        about,
        radius: moved,
    })
}

/// The side of the concave lens `f` on a sphere, a cylinder or a cone with its material outside
/// (a notch the round solid cuts in its neighbours' rim: research 88 "offset-exec4 slice 1 as
/// built"), moved by `asks`, where its offset is empty. Moved in, the round solid grows (its
/// radius, or a cone's level, by `-δ` over the cosine of its half-angle) and the neighbours'
/// meet moves away from it: the lens goes once the moved meet lies wholly outside the grown
/// solid. So: the meet before the move dips into the round solid (its least distance from the
/// centre or axis, or a cone's least level, less than the face's radius) and once moved keeps
/// out of the grown one, each read in closed form ([`Ring::near`]). `about`, `radius` and
/// `stretch` are the face's centre or axis, radius and level per unit of offset. `None` for
/// other faces, and where the least distance is not closed form.
fn hollow_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    (about, radius, stretch): (About, f64, f64),
    tol: f64,
) -> Option<Side> {
    // The outward normal points to the centre or axis: an offset out (positive) shrinks it.
    let moved = radius - asked(asks, f.id()) * stretch;
    if moved <= tol {
        return None;
    }
    let pair = lens_of(f)?;
    let (before, _) = meet_circle(body, pair, &[])?.near(about)?;
    let (after, u) = meet_circle(body, pair, asks)?.near(about)?;
    (before < radius - tol && after >= moved - tol).then(|| {
        let (n, level) = about.tangent(u, moved);
        Side::Clear { n, level }
    })
}

/// A centre or an axis (a point and a unit direction) that a round lens's surface is about,
/// or a cone's axis with the slope `tan α` of its radius along it.
#[derive(Clone, Copy, Debug)]
enum About {
    Point(Point3),
    Line(Point3, Vec3),
    Cone(Point3, Vec3, f64),
}

impl About {
    /// The distance of `p` from it; for a cone, its level `ρ - k t` (`ρ` the distance from
    /// the axis, `t` the height along it), convex as the distance is, its sublevel sets the
    /// solid cones inside one nappe.
    fn from(self, p: Point3) -> f64 {
        match self {
            About::Point(o) => (p - o).length(),
            About::Line(q, w) => {
                let v = p - q;
                (v - w * w.dot(v)).length()
            }
            About::Cone(q, w, k) => About::Line(q, w).from(p) - k * w.dot(p - q),
        }
    }

    /// The plane tangent to the round solid of radius `radius` about it (a cone's: its level
    /// at most `radius`) facing the unit direction `u` (square to the axis for a cylinder or
    /// cone): its unit normal `n`, pointing away from the solid, and level `n·p`. The solid,
    /// convex, lies wholly at or below that level. For a cone of slope `k` the tangent plane
    /// along the ruling over `u` has the normal `(u - k w)/√(1 + k²)` and the level
    /// `n·q + radius/√(1 + k²)`: at a point `q + ρ e + t w` of the solid
    /// `n·(p - q) = (ρ (e·u) - k t)/√(1 + k²) <= (ρ - k t)/√(1 + k²) <= radius/√(1 + k²)`.
    fn tangent(self, u: Vec3, radius: f64) -> (Vec3, f64) {
        match self {
            About::Point(o) | About::Line(o, _) => (u, u.dot(o.to_vec()) + radius),
            About::Cone(q, w, k) => {
                let s = (1.0 + k * k).sqrt();
                let n = (u - w * k) * (1.0 / s);
                (n, n.dot(q.to_vec()) + radius / s)
            }
        }
    }
}

/// A circle: its centre `c`, unit normal `m` and radius `r`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    c: Point3,
    m: Vec3,
    r: f64,
}

impl Ring {
    /// The greatest distance of the whole circle from `about`, and whether it is exact: for a
    /// centre `o`, `√(h² + (ρ + r)²)` with `h` and `ρ` the parts of `c - o` along and across
    /// `m`; for an axis along `m`, `|(c - q)⊥| + r`; for an axis `w` square to `m`,
    /// `√((|v·e| + r)² + (v·m)²)` for `v = c - q` and `e = m × w`. For any other axis an
    /// upper bound: the distance squared is the sum of the squares along `a = w × m` (unit)
    /// and `b = w × a`, each at most `(|v·u| + r |u⊥m|)²`.
    ///
    /// For a cone, the level's greatest value: along `m` the height is fixed, so it is the
    /// axis's reach less `k t` at the centre; otherwise a bound, the axis's reach plus the
    /// greatest of `-k t` round the circle, `-k t_c + |k| r |w⊥m|`.
    fn far(self, about: About) -> (f64, bool) {
        let Ring { c, m, r } = self;
        match about {
            About::Cone(q, w, k) => {
                let (reach, exact) = self.far(About::Line(q, w));
                let t = w.dot(c - q);
                if w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return (reach - k * t, exact);
                }
                let wm = w.dot(m);
                let across = (1.0 - wm * wm).max(0.0).sqrt();
                (reach - k * t + k.abs() * r * across, false)
            }
            About::Point(o) => {
                let v = c - o;
                let h = v.dot(m);
                let rho = (v - m * h).length();
                ((h * h + (rho + r) * (rho + r)).sqrt(), true)
            }
            About::Line(q, w) => {
                let v = c - q;
                if w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return ((v - w * w.dot(v)).length() + r, true);
                }
                let Some(a) = w.cross(m).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                    return ((v - w * w.dot(v)).length() + r, true);
                };
                if w.is_perpendicular_to(m, EFF_ZERO_RAD) {
                    let across = v.dot(a).abs() + r;
                    let along = v.dot(m);
                    return ((across * across + along * along).sqrt(), true);
                }
                let b = w.cross(a);
                let part = |u: Vec3| {
                    let um = u.dot(m);
                    let t = v.dot(u).abs() + r * (1.0 - um * um).max(0.0).sqrt();
                    t * t
                };
                ((part(a) + part(b)).sqrt(), false)
            }
        }
    }

    /// The least distance of the whole circle from `about` (for a cone, the level's least
    /// value), exact, with the unit direction from the centre, or square to the axis, towards
    /// that nearest point: for a centre `o`, `√(h² + (ρ - r)²)` with `h` and `ρ` the parts of
    /// `c - o` along and across `m`, towards the point of the circle nearest `o`'s foot on its
    /// plane; for an axis along `m` lying outside the circle, `|(c - q)⊥| - r` (less `k t` at
    /// the centre for a cone), towards `(c - q)⊥`. `None` for any other axis, an axis through
    /// or within the circle, or a centre on the circle's own axis (no one nearest point).
    fn near(self, about: About) -> Option<(f64, Vec3)> {
        let Ring { c, m, r } = self;
        match about {
            About::Point(o) => {
                let v = c - o;
                let h = v.dot(m);
                let across = v - m * h;
                let rho = across.length();
                let toward = across.normalized()?.as_vec();
                let u = (c - toward * r - o).normalized()?.as_vec();
                Some(((h * h + (rho - r) * (rho - r)).sqrt(), u))
            }
            About::Line(q, w) | About::Cone(q, w, _) => {
                if !w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return None;
                }
                let v = c - q;
                let across = v - w * w.dot(v);
                let rho = across.length();
                if rho <= r {
                    return None;
                }
                let u = across.normalized()?.as_vec();
                let k = match about {
                    About::Cone(_, _, k) => k,
                    About::Point(_) | About::Line(..) => 0.0,
                };
                Some((rho - r - k * w.dot(v), u))
            }
        }
    }
}

/// The greatest distance from `about` of any point of `face`, bounded from above; `None`
/// where the face or one of its edges is of a kind not read. A plane, cylinder or cone face
/// is read on its edges (the distance squared from a point or a line is convex along each
/// straight line, so it is greatest on the boundary of a plane face and at a ruling's ends
/// on a cylinder or cone), a circle edge as its whole circle ([`Ring::far`]); a sphere face
/// by its ball; a NURBS face by its net's hull.
fn far(face: Face<'_>, about: About) -> Option<f64> {
    let mut most = 0.0_f64;
    match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
            for e in face.uses().map(scx_brep::Use::edge) {
                let reach = match e.shape() {
                    EdgeShape::Collapsed => about.from(e.start().point()),
                    EdgeShape::Curve { curve, .. } => match curve {
                        Curve::Line(_) => about
                            .from(e.start().point())
                            .max(about.from(e.end().point())),
                        Curve::Circle(c) => {
                            Ring {
                                c: c.frame().origin(),
                                m: c.frame().z().as_vec(),
                                r: c.radius().mm(),
                            }
                            .far(about)
                            .0
                        }
                        _ => return None,
                    },
                };
                most = most.max(reach);
            }
        }
        Surface::Sphere(s) => {
            let (o, r) = (s.frame().origin(), s.radius().mm());
            most = match about {
                // The axis's reach plus the greatest of `-k t` over the ball.
                About::Cone(q, w, k) => {
                    About::Line(q, w).from(o) + r - k * w.dot(o - q) + k.abs() * r
                }
                About::Point(_) | About::Line(..) => about.from(o) + r,
            };
        }
        Surface::Nurbs(s) => {
            let positive = s
                .weights()
                .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
            if !positive {
                return None;
            }
            let uv = face.uv_box()?.intersect(s.domain())?;
            for p in net_hull(s, uv, 1)? {
                most = most.max(about.from(p));
            }
        }
        _ => return None,
    }
    Some(most)
}

/// The refusal for a lens whose offset is not shown empty.
fn refused(lens: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces: vec![lens] })
}

/// Where an empty lens's moved surface bounds the offset.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// A plane: its outward normal `n` and its moved height along it.
    Plane { n: Vec3, height: f64 },
    /// A sphere, cylinder or cone with its material inside: within `radius` of `about` (for
    /// a cone, at a level at most `radius`).
    Round { about: About, radius: f64 },
    /// A sphere, cylinder or cone with its material outside (a concave lens): the grown round
    /// solid lies at or below `level` along `n` ([`About::tangent`]), and the offset must lie
    /// at or above it.
    Clear { n: Vec3, level: f64 },
}

/// An empty lens deleted ([`empty`]).
pub(crate) struct Lens {
    /// The body without it.
    pub(crate) cut: Done<Deleted>,
    face: FaceId,
    /// Its moved surface's side.
    side: Side,
}

impl Lens {
    /// Checks that the offset `done` of the body without the lens lies on the inner side of
    /// the lens's moved surface, so the lens's offset cuts nothing from it.
    ///
    /// # Errors
    ///
    /// [`OffsetUnsupported::TopologyChanges`] naming the lens where a face is not shown
    /// inside.
    pub(crate) fn inside(&self, done: &Brep) -> Result<(), OffsetError> {
        let tol = done.resolution().xsect().mm();
        let within = |f: Face<'_>| match self.side {
            Side::Plane { n, height } => extent(f, n).is_some_and(|(_, hi)| hi <= height + tol),
            Side::Round { about, radius } => far(f, about).is_some_and(|r| r <= radius + tol),
            Side::Clear { n, level } => extent(f, n).is_some_and(|(lo, _)| lo >= level - tol),
        };
        if done.faces().all(within) {
            Ok(())
        } else {
            Err(refused(self.face))
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made::block;

    use super::*;

    /// The least level of a circle from a parallel cone's axis and the tangent plane there: the
    /// circle of radius 8 about `(0, 0, 18)` and the cone about the vertical through
    /// `(-30, 0, -1)` of radius `12 + z/2` (slope 0.5) nearest at `(-8, 0, 18)`, level
    /// `22 - 0.5·19 = 12.5`; the plane through the cone's ruling over `+x` holds every point of
    /// that ruling and no point of the cone above it.
    #[test]
    fn a_circles_least_level_from_a_cone_and_its_tangent_plane() {
        let ring = Ring {
            c: Point3::new(0.0, 0.0, 18.0),
            m: Vec3::Z,
            r: 8.0,
        };
        let cone = About::Cone(Point3::new(-30.0, 0.0, -1.0), Vec3::Z, 0.5);
        let (level, u) = ring.near(cone).unwrap();
        assert!((level - 12.5).abs() < 1e-12);
        assert!((u - Vec3::X).length() < 1e-15);
        let (n, top) = cone.tangent(u, 12.0);
        for t in [-1.0, 0.0, 7.0, 30.0] {
            let on = Point3::new(-30.0 + 12.0 + 0.5 * t, 0.0, t - 1.0);
            assert!((n.dot(on.to_vec()) - top).abs() < 1e-12);
            let across = Point3::new(-30.0, 12.0 + 0.5 * t, t - 1.0);
            assert!(n.dot(across.to_vec()) < top);
        }
        // An axis within the circle, or across it, has no one nearest point.
        let inside = About::Line(Point3::new(1.0, 0.0, 0.0), Vec3::Z);
        assert!(ring.near(inside).is_none());
        assert!(ring.near(About::Line(Point3::ORIGIN, Vec3::X)).is_none());
    }

    /// PF1489: a block's faces are convex along every edge, read under the context's own
    /// budget: a spent one ends the read as an error, not as a face that is not convex.
    #[test]
    fn convexity_is_read_under_the_contexts_budget() {
        let doc = Document::default();
        let b = block(&Frame::WORLD, [10.0, 6.0, 4.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let face = b.faces().next().unwrap();
        let mut plain = PlainCx::new();
        assert_eq!(convex(&b, face, &plain.cx(&doc)), Ok(true));
        let mut spent = PlainCx::with_budget(0);
        assert_eq!(
            convex(&b, face, &spent.cx(&doc)),
            Err(OffsetError::Exhausted)
        );
    }
}
