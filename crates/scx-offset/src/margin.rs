// Written for solidcorex. Apache-2.0.
//! How far past its face a NURBS face's offset net must reach (row `PT80`, the pin's
//! `offset_executive::reach::{extension_reach, extended_by_margin}`).
//!
//! A face offset by `d` along its outward normal `n` and a neighbour offset by `e` along
//! `m` meet on the line where `x . n = d` and `x . m = e`. Its foot on the face's tangent
//! plane, measured from the edge along the face's outward binormal `w` (away from the face,
//! square to the edge), is the signed reach `beta (m . w)` with
//! `beta = (e - c d) / (1 - c^2)`, `c = n . m` (`d / (1 + c)` for equal offsets). Faces
//! folded back on each other (`c` near `-1`, equal offsets) or tangent (`c` near `1`) within
//! the tangency angle add nothing: their offsets do not meet near the edge.
//!
//! At a corner the two edges' reach lines `x . w1 = r1`, `x . w2 = r2` cross at
//! `|a w1 + b w2|` from the vertex, `a = (r1 - g r2) / (1 - g^2)`, `b = (r2 - g r1) /
//! (1 - g^2)`, `g = w1 . w2`; edges that run on within the tangency angle make no corner
//! and the larger reach stands.
//!
//! The face's reach is the largest of these over each edge sampled at [`EDGE_SAMPLES`]
//! intervals and over every corner, and its margin is that plus the offset's own length
//! (the pin's `record_extension_reach`). A face with no neighbour (every edge a seam or a
//! lamina edge) has none: its offset meets no other.
//!
//! **Sampled.** The reach is read at stations, as the pin reads it: a sector angle that
//! peaks between stations is not seen. It sizes the net and nothing else. The net is
//! certified over whatever it covers, and an edge that runs past it is refused by the
//! replacement as a gap, so a short margin costs a refusal, never a wrong body.

use std::collections::BTreeMap;

use scx_brep::{EdgeShape, Face, FaceId, FaceSide, UseGeom};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::{Surface, extend};

/// The intervals each edge is sampled at (the pin's `EDGE_SAMPLES`).
pub(crate) const EDGE_SAMPLES: u32 = 8;

/// The angle within which two faces, or two edges at a corner, are tangent: the pin's
/// executive default, two degrees.
pub(crate) const TANGENT_ANGLE: f64 = 2.0 * core::f64::consts::PI / 180.0;

/// One end of an edge use: its signed reach and outward binormal.
#[derive(Clone, Copy, Debug)]
struct End {
    reach: f64,
    outward: Vec3,
}

/// The signed reach past an edge of a face with outward normal `own_n` offset by `own`,
/// whose neighbour has outward normal `other_n` and is offset by `other`, the face's
/// outward binormal being `outward` (module docs); zero where the offsets do not meet.
fn signed_reach(
    own_n: Vec3,
    other_n: Vec3,
    outward: Vec3,
    own: f64,
    other: f64,
    tangent_sine: f64,
) -> f64 {
    let c = own_n.dot(other_n);
    let sine_squared = (tangent_sine * tangent_sine).max(EFF_ZERO);
    #[allow(clippy::float_cmp)] // the same asked offset, not a computed value
    let beta = if own == other {
        // 1 + c is about the square of the angle off opposite, halved
        let den = 1.0 + c;
        if den <= 0.5 * sine_squared {
            return 0.0;
        }
        own / den
    } else {
        let den = 1.0 - c * c;
        if den <= sine_squared {
            return 0.0;
        }
        (other - c * own) / den
    };
    beta * other_n.dot(outward)
}

/// The distance from a vertex of the crossing of the reach lines of the edges meeting
/// there, `into` ending at it and `out` starting (module docs).
fn corner_reach(into: End, out: End, tangent_sine: f64) -> f64 {
    let g = into.outward.dot(out.outward);
    let det = 1.0 - g * g;
    if det <= (tangent_sine * tangent_sine).max(EFF_ZERO) {
        return into.reach.abs().max(out.reach.abs());
    }
    let a = (into.reach - g * out.reach) / det;
    let b = (out.reach - g * into.reach) / det;
    (a * a + b * b + 2.0 * a * b * g).max(0.0).sqrt()
}

/// The sign that turns `face`'s natural normal outward from its material: `-1` where the
/// front is solid (the executive's `along`, `offsets_by`).
fn outward_sign(face: Face<'_>) -> f64 {
    if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    }
}

/// The unit natural normal of `face` at the image of edge parameter `t` on `geom`.
fn normal_at(face: Face<'_>, geom: &UseGeom, t: f64) -> Option<Vec3> {
    let UseGeom::Pcurve { curve, .. } = geom else {
        return None;
    };
    let n = face
        .surface()
        .normal(curve.point(t), [Approach::Above; 2])?;
    Some(n.as_vec())
}

/// How far past `face` its offset's surface must reach for its neighbours' offsets to meet
/// it (module docs): `None` for a face with no neighbour. `distances` holds each moved
/// face's offset along its outward normal; a face not in it stays where it is.
pub(crate) fn extension_margin(face: Face<'_>, distances: &BTreeMap<FaceId, f64>) -> Option<f64> {
    let own = distances.get(&face.id()).copied().unwrap_or(0.0);
    let tangent_sine = fmath::sin(TANGENT_ANGLE);
    let own_sign = outward_sign(face);
    let mut reach = 0.0_f64;
    let mut met = false;
    for lp in face.loops() {
        let mut ends: Vec<(End, End)> = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            // A seam's other use is on the face itself (its offset runs on across), a lamina
            // edge has none: neither has a neighbour to meet.
            let other = edge.uses().find(|o| o.face().id() != face.id());
            let forward = u.sense() == Sense::Forward;
            let (lo, hi) = (interval.min(), interval.max());
            let mut first = None;
            let mut last = None;
            for i in 0..=EDGE_SAMPLES {
                let t = lo + (hi - lo) * f64::from(i) / f64::from(EDGE_SAMPLES);
                let Some(natural) = normal_at(face, u.geom(), t) else {
                    continue;
                };
                // The face lies to the left of its loop about its natural normal.
                let jet = curve.jet::<1>(t, Approach::Above);
                let run = if forward { jet.d[0] } else { -jet.d[0] };
                let Some(into) = natural.cross(run).normalized() else {
                    continue;
                };
                let outward = -into.as_vec();
                let end = match other {
                    None => End {
                        reach: 0.0,
                        outward,
                    },
                    Some(o) => {
                        met = true;
                        let of = o.face();
                        let Some(m) = normal_at(of, o.geom(), t) else {
                            continue;
                        };
                        let e = distances.get(&of.id()).copied().unwrap_or(0.0);
                        End {
                            reach: signed_reach(
                                natural * own_sign,
                                m * outward_sign(of),
                                outward,
                                own,
                                e,
                                tangent_sine,
                            ),
                            outward,
                        }
                    }
                };
                reach = reach.max(end.reach.abs());
                first.get_or_insert(end);
                last = Some(end);
            }
            if let (Some(a), Some(b)) = (first, last) {
                ends.push(if forward { (a, b) } else { (b, a) });
            }
        }
        // Each use's end meets the next one's start: the loop closes.
        let next = ends.iter().cycle().skip(1);
        for (&(_, into), &(out, _)) in ends.iter().zip(next) {
            reach = reach.max(corner_reach(into, out, tangent_sine));
        }
    }
    met.then_some(reach + own.abs())
}

/// The least distance from the side of `fb` to the same side of `to` on `s`, over stations
/// along each side that `to` moved (the pin's `shortest_across`, read at stations of the
/// box rather than bounded from the control rows); `None` where no side moved or the least
/// is not positive.
fn shortest_across(s: &Surface, fb: Extent2d, to: Extent2d) -> Option<f64> {
    let (u, v, tu, tv) = (
        fb.x_interval(),
        fb.y_interval(),
        to.x_interval(),
        to.y_interval(),
    );
    let stations = |e: Extent1d| {
        (0..=EDGE_SAMPLES)
            .map(move |i| e.min() + e.length() * f64::from(i) / f64::from(EDGE_SAMPLES))
    };
    let mut least = f64::INFINITY;
    let mut side = |near: f64, far: f64, along: Extent1d, swap: bool| {
        if near == far {
            return;
        }
        for t in stations(along) {
            let at = |a: f64| {
                if swap {
                    s.point(Point2::new(t, a))
                } else {
                    s.point(Point2::new(a, t))
                }
            };
            least = least.min(at(near).distance(at(far)));
        }
    };
    side(u.min(), tu.min(), v, false);
    side(u.max(), tu.max(), v, false);
    side(v.min(), tv.min(), u, true);
    side(v.max(), tv.max(), u, true);
    (least.is_finite() && least > 0.0).then_some(least)
}

/// The face's box `fb` grown on every side by `margin` (in model length) at the face's
/// least chord speed across the box in each direction, the same `scale` in both.
fn grown_by(s: &Surface, fb: Extent2d, margin: f64) -> Extent2d {
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
    // The least chord speed across the box in one direction, at the other's ends and middle.
    let speed = |across: Extent1d, along: Extent1d, swap: bool| {
        let at = |a: f64, b: f64| {
            if swap {
                s.point(Point2::new(b, a))
            } else {
                s.point(Point2::new(a, b))
            }
        };
        let w = across.length();
        [along.min(), mid(along), along.max()]
            .iter()
            .map(|&b| at(across.max(), b).distance(at(across.min(), b)) / w)
            .fold(f64::INFINITY, f64::min)
    };
    // A direction with no speed (a box collapsed to a pole) is not grown.
    let by = |sp: f64| {
        if sp.is_finite() && sp > 0.0 {
            margin / sp
        } else {
            0.0
        }
    };
    let (mu, mv) = (by(speed(u, v, false)), by(speed(v, u, true)));
    Extent2d::from_bounds(u.min() - mu, v.min() - mv, u.max() + mu, v.max() + mv).unwrap_or(fb)
}

/// `s` continued past the face's box `fb` by `margin` on every side, and the box it is
/// continued over (the pin's `extended_by_margin`): where the continuation reaches less than
/// `margin` at some station of a side, it is asked again by `margin^2 / shortest`, and a
/// continuation refused that far keeps the first. A margin of 0, or a continuation refused,
/// is `s` over `fb`.
pub(crate) fn extended_by_margin(s: &Surface, fb: Extent2d, margin: f64) -> (Surface, Extent2d) {
    if !(margin.is_finite() && margin > 0.0) {
        return (s.clone(), fb);
    }
    let to = grown_by(s, fb, margin);
    let Ok(made) = extend(s, to) else {
        return (s.clone(), fb);
    };
    let first = (made.surface, to);
    match shortest_across(&first.0, fb, to) {
        Some(shortest) if shortest < margin * (1.0 - 1.0e-9) => {
            let wider = grown_by(s, fb, margin * margin / shortest);
            extend(s, wider).map_or(first, |x| (x.surface, wider))
        }
        _ => first,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(x: f64, y: f64, z: f64) -> Vec3 {
        let v = Vec3::new(x, y, z);
        v * (1.0 / v.length())
    }

    #[test]
    fn a_right_angle_reaches_the_offset() {
        // A floor (normal +z) and a wall (normal +x) at the edge along y; the floor's
        // outward binormal is +x. Each offset by d: the meeting is d past the edge.
        let r = signed_reach(Vec3::Z, Vec3::X, Vec3::X, 2.0, 2.0, 0.0);
        assert!((r - 2.0).abs() < 1e-12);
    }

    #[test]
    fn an_edge_of_interior_angle_a_reaches_d_cot_half_a() {
        // The floor's outward binormal +x; the wall at interior angle a to the floor, its
        // outward normal turned a - 90 degrees from +x towards +z.
        let d = 1.5;
        for deg in [20.0_f64, 45.0, 60.0, 90.0, 135.0] {
            let a = deg.to_radians();
            let m = unit(fmath::sin(a), 0.0, -fmath::cos(a));
            let r = signed_reach(Vec3::Z, m, Vec3::X, d, d, fmath::sin(TANGENT_ANGLE));
            let want = d / fmath::tan(0.5 * a);
            assert!(
                (r - want).abs() < 1e-12 * want.abs().max(1.0),
                "{deg}: {r} {want}"
            );
        }
    }

    #[test]
    fn an_unmoved_neighbour_square_to_the_face_reaches_nothing() {
        // The wall stays: the floor's offset plane meets it on the edge's own line.
        let r = signed_reach(Vec3::Z, Vec3::X, Vec3::X, 2.0, 0.0, 0.0);
        assert!(r.abs() < 1e-12);
    }

    #[test]
    fn folded_and_tangent_faces_reach_nothing() {
        let ts = fmath::sin(TANGENT_ANGLE);
        // a knife edge: normals opposite
        assert_eq!(signed_reach(Vec3::Z, -Vec3::Z, Vec3::X, 1.0, 1.0, ts), 0.0);
        // tangent faces offset apart
        assert_eq!(signed_reach(Vec3::Z, Vec3::Z, Vec3::X, 1.0, 2.0, ts), 0.0);
    }

    #[test]
    fn a_square_corner_reaches_the_diagonal() {
        // Two edges at a right corner, each reaching d: the corner is d sqrt 2 off.
        let into = End {
            reach: 1.0,
            outward: Vec3::X,
        };
        let out = End {
            reach: 1.0,
            outward: Vec3::Y,
        };
        let r = corner_reach(into, out, fmath::sin(TANGENT_ANGLE));
        assert!((r - 2.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn edges_running_on_make_no_corner() {
        let into = End {
            reach: 1.0,
            outward: Vec3::X,
        };
        let out = End {
            reach: 3.0,
            outward: unit(1.0, 1e-4, 0.0),
        };
        assert_eq!(corner_reach(into, out, fmath::sin(TANGENT_ANGLE)), 3.0);
    }
}
