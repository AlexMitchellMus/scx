// Written for solidcorex. Apache-2.0.
//! Features a draft passes whole (the pin's #18252: `offset_faces::passed_features`,
//! `neighbours`, `outward_normal` and `offset_executive::reach::beyond_surface`).
//!
//! A notch through the rim of a side drafted to lean in past it lies wholly in what the draft
//! takes away: the right body is the draft made without it. Its corner with the side has no
//! image (the new surface and the notch's wall share no point there), which the replacement
//! refuses ([`scx_local::DraftRefusal::MissesWall`]). [`passed_features`] finds such features:
//! faces that stay, joined through their edges, one of them sharing an edge with a drafted
//! face, every one of them past that face's new surface on the side away from the material,
//! proved over its box by [`beyond_surface`]. A face of a surface the proof does not cover (a
//! net, a torus), or a feature only partly past the surface, is not taken.

use std::collections::BTreeMap;

use scx_brep::{Brep, FaceId, FaceSide};
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Axis, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::Implicit;
use scx_ssi::general::axial::{self, Axial};
use scx_surface::Surface;

/// The most pieces [`beyond_surface`] proves a quadric over before it gives up (the pin's
/// `BEYOND_PIECES`).
pub(crate) const BEYOND_PIECES: usize = 256;

/// The least cosine between the surface's gradient at the face and the face's outward normal
/// (or its opposite) that decides the side: 60 degrees, the pin's.
const SIDE_COSINE: f64 = 0.5;

type I3 = [Ivl; 3];

/// Whether every point of `extent`, grown by `tolerance` on every side, lies past `surface`
/// on the side away from the material of a face moved onto it (the pin's `beyond_surface`).
/// `surface` must be a plane, cylinder, cone or sphere. Its side is read at `at` from the
/// face's outward normal there, `outward`: the equation's gradient (a plane's normal) at `at`
/// must make less than 60 degrees with it or with its opposite, or nothing is decided. Past a
/// plane, the box's signed height over it has the outward sign throughout; past a quadric, so
/// has the equation's value over the box (its implicit form, whose zero set lies within
/// [`Implicit::shift`] of the surface, the box grown by that too), in rounded interval
/// arithmetic, and where the outward side is the negative one the box is on the quadric's own
/// nappe ([`axial::on_nappe`]), the box halved across its widest side until every piece is
/// proved (at most [`BEYOND_PIECES`]). Any other surface, or a side or sign not decided, is
/// `false`.
pub(crate) fn beyond_surface(
    surface: &Surface,
    at: Vec3,
    outward: Vec3,
    extent: &Extent3d,
    tolerance: f64,
) -> bool {
    let grown = |grow: f64| -> Option<I3> {
        let x = [Axis::X, Axis::Y, Axis::Z]
            .map(|a| Ivl::checked(extent.min_at(a) - grow, extent.max_at(a) + grow));
        x.iter().all(|v| v.is_finite() && v.lo <= v.hi).then_some(x)
    };
    // the sense of the gradient `g` that points out of the material: +1 or -1
    let sense = |g: Vec3| -> Option<f64> {
        let lengths = g.length() * outward.length();
        if lengths.is_nan() || lengths <= f64::MIN_POSITIVE {
            return None;
        }
        let cosine = g.dot(outward) / lengths;
        if cosine >= SIDE_COSINE {
            Some(1.0)
        } else if cosine <= -SIDE_COSINE {
            Some(-1.0)
        } else {
            None
        }
    };
    if let Surface::Plane(p) = surface {
        let f = p.frame();
        let (o, n) = (f.origin().to_vec(), f.z().as_vec());
        let (Some(s), Some(x)) = (sense(n), grown(tolerance)) else {
            return false;
        };
        let mut height = Ivl::from(0.0);
        for (xi, (oi, ni)) in x.iter().zip([(o.x, n.x), (o.y, n.y), (o.z, n.z)]) {
            height = height + (*xi - Ivl::from(oi)) * Ivl::from(ni);
        }
        return if s > 0.0 {
            height.lo > 0.0
        } else {
            height.hi < 0.0
        };
    }
    let Some(form) = Implicit::of(surface) else {
        return false;
    };
    let Some(q) = form.axial() else {
        return false;
    };
    let Some(x) = grown(tolerance + form.shift(form.reach(extent) + tolerance)) else {
        return false;
    };
    let point = [Ivl::from(at.x), Ivl::from(at.y), Ivl::from(at.z)];
    let Some((_, g)) = axial::value_and_gradient(&q, point) else {
        return false;
    };
    let Some(s) = sense(Vec3::new(g[0].mid(), g[1].mid(), g[2].mid())) else {
        return false;
    };
    // A corner or the middle of the box on the material side (or on the surface) can be in
    // no proved piece: not past, without the pieces.
    let ends = |v: Ivl| [v.lo, v.mid(), v.hi];
    for a in ends(x[0]) {
        for b in ends(x[1]) {
            for c in ends(x[2]) {
                let at = [a, b, c].map(Ivl::from);
                match axial::value_and_gradient(&q, at) {
                    Some((v, _)) if (s > 0.0 && v.hi <= 0.0) || (s < 0.0 && v.lo >= 0.0) => {
                        return false;
                    }
                    _ => {}
                }
            }
        }
    }
    pieces_beyond(&q, x, s)
}

/// Whether every point of `x` has `q`'s value of sign `s` (and, for `s` negative, lies on
/// its own nappe), the box halved across its widest side until each piece is proved: the
/// equation's form repeats a coordinate, so its value over a wide box is far wider than its
/// range there.
fn pieces_beyond(q: &Axial, x: I3, s: f64) -> bool {
    let mut pieces = vec![x];
    let mut tried = 0;
    while let Some(piece) = pieces.pop() {
        tried += 1;
        if tried > BEYOND_PIECES {
            return false;
        }
        let Some((value, _)) = axial::value_and_gradient(q, piece) else {
            return false;
        };
        let proved = if s > 0.0 {
            value.lo > 0.0
        } else {
            value.hi < 0.0 && axial::on_nappe(q, piece)
        };
        if proved {
            continue;
        }
        // a point of the piece on the material side: not past
        if (s > 0.0 && value.hi <= 0.0) || (s < 0.0 && value.lo >= 0.0) {
            return false;
        }
        let width = |v: &Ivl| v.hi - v.lo;
        let (low, high) = halved(piece, |a, b| width(a).total_cmp(&width(b)));
        pieces.push(low);
        pieces.push(high);
    }
    true
}

/// `piece` halved across its widest side (the first of equal widths).
fn halved(piece: I3, by: impl Fn(&Ivl, &Ivl) -> core::cmp::Ordering) -> (I3, I3) {
    let [x, y, z] = piece;
    let widest = if by(&x, &y).is_ge() && by(&x, &z).is_ge() {
        0
    } else if by(&y, &z).is_ge() {
        1
    } else {
        2
    };
    let split = |v: Ivl| (Ivl::new(v.lo, v.mid()), Ivl::new(v.mid(), v.hi));
    match widest {
        0 => {
            let (a, b) = split(x);
            ([a, y, z], [b, y, z])
        }
        1 => {
            let (a, b) = split(y);
            ([x, a, z], [x, b, z])
        }
        _ => {
            let (a, b) = split(z);
            ([x, y, a], [x, y, b])
        }
    }
}

/// The faces of `body` that share an edge with face `f` (not `f`), the pin's `neighbours`.
fn neighbours(body: &Brep, f: FaceId) -> Vec<FaceId> {
    let mut out = Vec::new();
    if let Some(face) = body.face(f) {
        for u in face.uses() {
            for fin in u.edge().fins() {
                if fin.face != f && !out.contains(&fin.face) {
                    out.push(fin.face);
                }
            }
        }
    }
    out
}

/// A point of face `f`'s surface at the middle of its uv box, and the face's outward normal
/// there (the pin's `outward_normal`); `None` for a face with solid on both sides or neither,
/// or no normal there.
fn outward_normal(body: &Brep, f: FaceId) -> Option<(Vec3, Vec3)> {
    let face = body.face(f)?;
    let out = match (
        face.shell(FaceSide::Front).region().is_solid(),
        face.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return None,
    };
    let uv = face.uv_box()?.mid();
    let s = face.surface();
    let n = s.normal(uv, [Approach::Above, Approach::Above])?;
    Some((s.point(uv).to_vec(), n.as_vec() * out))
}

/// The features the move of each face onto its surface in `moved` passes whole (module
/// docs), the faces of `excluded` (the blends that follow) never among them; in the order
/// found, each feature's faces from the one beside the moved face outward (the pin's
/// `passed_features`).
pub(crate) fn passed_features(
    body: &Brep,
    moved: &[(FaceId, Surface)],
    excluded: &[FaceId],
) -> Vec<Vec<FaceId>> {
    let tolerance = body.resolution().zone().mm();
    let mut found: Vec<Vec<FaceId>> = Vec::new();
    for (m, surface) in moved {
        let Some((at, outward)) = outward_normal(body, *m) else {
            continue;
        };
        // Each face's proof is made when the walk from the moved face's neighbours reaches
        // it, once: the features are the pin's, which proves every face of the body first.
        let mut proved: BTreeMap<FaceId, bool> = BTreeMap::new();
        let mut beyond = |f: FaceId, found: &[Vec<FaceId>]| -> bool {
            if moved.iter().any(|(g, _)| *g == f)
                || excluded.contains(&f)
                || found.iter().any(|c| c.contains(&f))
            {
                return false;
            }
            // perf: one box proof per face beside a drafted face (and per face joined to one
            // past it), on every draft through scx-offset (PF1748).
            *proved.entry(f).or_insert_with(|| {
                body.face(f)
                    .and_then(scx_brep::Face::bounding_box)
                    .is_some_and(|b| beyond_surface(surface, at, outward, &b, tolerance))
            })
        };
        let beside = neighbours(body, *m);
        // joined through their edges, from those beside the moved face
        let mut seen: Vec<FaceId> = Vec::new();
        for start in body.faces().map(scx_brep::Face::id) {
            if !beside.contains(&start) || seen.contains(&start) || !beyond(start, &found) {
                continue;
            }
            let mut feature = vec![start];
            seen.push(start);
            let mut next = 0;
            while let Some(&f) = feature.get(next) {
                next += 1;
                for g in neighbours(body, f) {
                    if !seen.contains(&g) && beyond(g, &found) {
                        seen.push(g);
                        feature.push(g);
                    }
                }
            }
            found.push(feature);
        }
    }
    found
}
