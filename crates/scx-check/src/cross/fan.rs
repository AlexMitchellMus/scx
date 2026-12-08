// Written for solidcorex. Apache-2.0.
//! A fan of faces round a shared vertex (row `PF2206`): faces that leave a vertex `V` with one
//! tangent plane, each between two rims that leave `V` along one line `L` of it or square to
//! it (a torus slid square to its axis: the plane, cylinder and torus pieces round the top
//! circle's point over the slide). Two such faces lie within the coincidence reach of each
//! other near `V` further than [`super::kept`]'s radius, because their rims part only as
//! `s^2`; their contact there is the vertex's, not a touch.
//!
//! **The plane.** `n` the faces' common normal at `V`, `l` along the rims that leave along
//! the plane, `w = n x l`; a point's place is `(s, w)`, its offsets along `l` and `w`. Each
//! face is a graph over the plane near `V` (a plane, a cylinder or a torus whose normal at
//! `V` is `n`, within half its least radius of curvature), so its part near `V` is the part
//! of the disc between its two rims' traces on the plane:
//! - a line along `l`: `w = 0`;
//! - a circle in a plane parallel to the tangent plane, tangent to `l`, radius `R`, centre on
//!   the `w` side `c`: `w = c (R - sqrt(R^2 - s^2)) = c s^2 / (R + sqrt(R^2 - s^2))`, so
//!   `w / s^2` lies in `c [1 / (2R), 1 / ((1 + sqrt(3/4)) R)]` for `|s| <= R / 2`;
//! - a line or circle in a plane holding `n` (a meridian or a section): a segment through
//!   `V` on the plane, along `l` (`w = 0`) or along `w` (`s = 0`);
//! - the touching loop of a torus and a cylinder seen from a node
//!   ([`general::touching_loop`], axis along `l`): `w = -(o . w) s^2 / (4 R)` exactly, `o`
//!   the loop's outward direction, give or take the edge's recorded accuracy.
//!
//! Each rim has a place on the turn round `V` (`t` in `[0, 4)`: `-w` at 0, `+l` at 1, `+w`
//! at 2, `-l` at 3; a rim `w = k s^2` sits at `1 + (2/pi) atan(k rho)` on the `+l` side and
//! `3 - (2/pi) atan(k rho)` on the `-l` side, `rho` a probe radius), and the face is one of
//! the two arcs between them: the one a probe on the wider arc finds it in (or not).
//!
//! **The gap.** Where the two faces' arcs are disjoint, take a side where both are present,
//! `a` above `b`: `a`'s points there have `w >= k_a s^2 - e_a` and `b`'s `w <= k_b s^2 + e_b`,
//! `D = k_a - k_b > 0`. A point of `a` at `s` and one of `b` within `beat` of it (`|ds| <=
//! beat`, so on the same side or `|s| <= beat`) have `w_a - w_b >= D s^2 - e - k (2 |s|
//! beat + beat^2)`, `k` the largest `|k|` of a rim and `e = e_a + e_b`: past `s_h`, where
//! that is `beat`, they are further apart than `beat = 3 r_v`, the coincidence reach the
//! touch scores against. Points of a face nearer `V` along `l` than `s_h` are within
//! `s_h (1 + k s_h) + e` of `V` in the plane, except on a face whose arc holds the `w` axis
//! (`t` = 0 or 2); there the other face's points are bounded by `w <= k s^2 + e` on both
//! sides (its arc misses that half-axis), so a point of the first at `|s| < s_h` and
//! further than `sqrt(s_h^2 + (beat + k (s_h + beat)^2 + e)^2)` from `V` is too. The hold's
//! radius `H` is the larger of the two, lifted to space (`rho (1 + rho / (2 r_min))`, the
//! faces' heights over the plane), plus `r_v` and the `2 allowed` [`super::kept`] adds.
//!
//! **Held only so.** Every rim of both faces at `V` is one of the four kinds, two per face,
//! along `l` or `w`; the surfaces are planes, cylinders or tori with normal `n` at `V`; the
//! arcs are disjoint; nothing else of either face lies within twice the hold's radius (the
//! bounds' boxes), which stays within half of each rim's reach and each face's graph radius;
//! and the item passes within `r_v` of `V`. The item is held below `H` at `V` alone: a
//! second item near `V` keeps [`super::kept`]'s radius and is still found, and any other
//! configuration keeps the bare radius. No tolerance is chosen: `H` follows from the rims'
//! exact forms and the vertex's radius.

use core::f64::consts::FRAC_PI_2;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general;
use scx_surface::Surface;

use super::{Bound, Halt, Item, Pair, box_lower};

/// A rim of a face at the vertex, seen on the tangent plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Rim {
    /// `w = k s^2` give or take `err`, `k` within `[lo, hi]`, on the side of `V` where `s`
    /// has the sign of `side`, for `|s|` up to `reach`.
    Along {
        side: f64,
        lo: f64,
        hi: f64,
        err: f64,
        reach: f64,
    },
    /// `s = 0`, leaving along `side * w`, for `|w|` up to `reach`.
    Across { side: f64, reach: f64 },
}

impl Rim {
    /// Its place on the turn round `V`, at probe radius `rho`, with `k` taken as `k`.
    fn t_at(self, k: f64, rho: f64) -> f64 {
        match self {
            Self::Along { side, .. } if side > 0.0 => {
                1.0 + scx_num::fmath::atan(k * rho) / FRAC_PI_2
            }
            Self::Along { .. } => 3.0 - scx_num::fmath::atan(k * rho) / FRAC_PI_2,
            Self::Across { side, .. } => {
                if side > 0.0 {
                    2.0
                } else {
                    0.0
                }
            }
        }
    }

    /// Its least and greatest place (`k` over `[lo, hi]`).
    fn t_range(self, rho: f64) -> (f64, f64) {
        match self {
            Self::Along { side, lo, hi, .. } => {
                let (x, y) = (self.t_at(lo, rho), self.t_at(hi, rho));
                if side > 0.0 { (x, y) } else { (y, x) }
            }
            Self::Across { .. } => {
                let t = self.t_at(0.0, rho);
                (t, t)
            }
        }
    }

    fn reach(self) -> f64 {
        match self {
            Self::Along { reach, .. } | Self::Across { reach, .. } => reach,
        }
    }

    fn k_most(self) -> f64 {
        match self {
            Self::Along { lo, hi, .. } => lo.abs().max(hi.abs()),
            Self::Across { .. } => 0.0,
        }
    }
}

/// A face's part near `V`: the arc of the turn from rim `from` to rim `to`, counter-clockwise.
#[derive(Clone, Copy, Debug)]
pub(super) struct Arc {
    pub(super) from: Rim,
    pub(super) to: Rim,
}

/// Where `x` lies on the turn counted from `origin`, in `[0, 4)`.
fn on_turn(x: f64, origin: f64) -> f64 {
    (x - origin).rem_euclid(4.0)
}

/// The hold's radius in the tangent plane for two faces' arcs, `rv` the vertex's radius and
/// `beat` the reach scored against (module doc, "The gap"); `None` where the arcs meet or no
/// derivation covers them.
pub(super) fn plane_radius(a: Arc, b: Arc, rho: f64, beat: f64) -> Option<f64> {
    // Outer places: an arc starts at its first rim's least place and ends at its last's
    // greatest.
    let a0 = a.from.t_range(rho).0;
    let a1 = on_turn(a.to.t_range(rho).1, a0);
    let b0 = on_turn(b.from.t_range(rho).0, a0);
    let b1 = on_turn(b.to.t_range(rho).1, a0);
    if !(a1 < b0 && b0 < b1 && b1 < 4.0) {
        return None;
    }
    let k_most = [a.from, a.to, b.from, b.to]
        .iter()
        .map(|r| r.k_most())
        .fold(0.0, f64::max);
    // Each junction: from an arc's last rim to the next arc's first.
    let mut s_h = beat;
    let mut err_most = 0.0_f64;
    for (p, q) in [(a.to, b.from), (b.to, a.from)] {
        if let (
            Rim::Along {
                side: sp,
                lo: lp,
                hi: hp,
                err: ep,
                ..
            },
            Rim::Along {
                side: sq,
                lo: lq,
                hi: hq,
                err: eq,
                ..
            },
        ) = (p, q)
        {
            err_most = err_most.max(ep).max(eq);
            if sp != sq {
                continue;
            }
            // On one side, the junction between them: `q` above `p` on the `+l` side
            // (places grow with `k`), below it on the `-l` side.
            let gap = if sp > 0.0 { lq - hp } else { lp - hq };
            if gap.is_nan() || gap <= 0.0 {
                return None;
            }
            let e = ep + eq;
            // `gap s^2 - 2 beat k s - (e + beat + beat^2 k) >= 0`.
            let c = e + beat + beat * beat * k_most;
            let root = beat * k_most + (beat * beat * k_most * k_most + gap * c).sqrt();
            s_h = s_h.max(root / gap);
        }
    }
    if !s_h.is_finite() {
        return None;
    }
    let e = 2.0 * err_most;
    let cusp = s_h * (1.0 + k_most * s_h) + e;
    let lift = beat + k_most * (s_h + beat) * (s_h + beat) + e;
    let axis = (s_h * s_h + lift * lift).sqrt();
    // Rounded up by a few ulps.
    Some(cusp.max(axis) * (1.0 + 8.0 * f64::EPSILON))
}

/// The tangent plane at the vertex.
#[derive(Clone, Copy, Debug)]
struct Tangent {
    q: Point3,
    n: Vec3,
    l: Vec3,
    w: Vec3,
}

/// A surface's unit normal at `q` (either sense) and its least radius of curvature: a
/// plane, a cylinder or a torus; `None` for any other.
fn normal_at(s: &Surface, q: Point3) -> Option<(Vec3, f64)> {
    match s {
        Surface::Plane(p) => Some((p.frame().z().as_vec(), f64::INFINITY)),
        Surface::Cylinder(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            let d = q - o;
            let n = (d - z * d.dot(z)).normalized()?.as_vec();
            Some((n, c.radius().mm()))
        }
        Surface::Torus(t) => {
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            let d = q - o;
            let radial = (d - z * d.dot(z)).normalized()?.as_vec();
            let (big, small) = (t.major().mm(), t.minor().mm());
            let n = (q - (o + radial * big)).normalized()?.as_vec();
            Some((n, small.min(big - small)))
        }
        _ => None,
    }
}

/// What a rim's curve is near `V`, before the plane's `l` is known.
#[derive(Clone, Copy, Debug)]
enum Shape {
    /// Its trace on the plane is a segment through `V` along `d`, for `reach`.
    Straight { d: Vec3, reach: f64 },
    /// It leaves `V` along `d` (unit, away from `V`) and bends by `k s^2` towards `bend`
    /// (unit, `k` in `[lo, hi]`, `err` its distance from that form), for `reach`.
    Curved {
        d: Vec3,
        bend: Vec3,
        lo: f64,
        hi: f64,
        err: f64,
        reach: f64,
    },
}

impl Pair<'_> {
    /// The holds of a touch item through vertices `V` the faces share, where the faces fan
    /// out of them (module doc): `(V, H + 2 allowed)` for the first two such vertices the
    /// item passes within `r_v` of; none where no derivation covers one.
    pub(super) fn fan_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Option<(Point3, f64)>; 2], Halt> {
        let bx = it.curve.enclose_over(it.s0, it.s1);
        let bx = [bx.x, bx.y, bx.z];
        let mut out = [None; 2];
        let mut slots = out.iter_mut();
        for &(q, r) in &self.kept {
            let rv = r - 2.0 * self.allowed;
            if box_lower(q, &bx) > rv {
                continue;
            }
            if let Some(h) = self.fan_at(q, rv, budget, stop)? {
                let Some(slot) = slots.next() else {
                    break;
                };
                *slot = Some((q, h + 2.0 * self.allowed));
            }
        }
        Ok(out)
    }

    /// The hold's radius at `q` (without the allowance), or `None`.
    fn fan_at(
        &self,
        q: Point3,
        rv: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let [fa, fb] = &self.faces;
        let (Some((na, ra)), Some((nb, rb))) =
            (normal_at(fa.surface(), q), normal_at(fb.surface(), q))
        else {
            return Ok(None);
        };
        let r_min = ra.min(rb);
        // The normals agree within what `V`'s place allows.
        let tilt = rv / ra.min(rb).min(1.0 / f64::EPSILON) * 2.0 + 64.0 * f64::EPSILON;
        if na.cross(nb).length() > tilt {
            return Ok(None);
        }
        let n = na;
        let ends_at = |b: &Bound<'_>| {
            [b.over.min(), b.over.max()]
                .iter()
                .any(|&t| (b.curve.point(t) - q).length() <= rv)
        };
        // Each face's two rims at `V`.
        let mut shapes: Vec<[Shape; 2]> = Vec::with_capacity(2);
        for bounds in &self.bounds {
            let rims: Vec<&Bound<'_>> = bounds.iter().filter(|b| ends_at(b)).collect();
            let [x, y] = rims[..] else {
                return Ok(None);
            };
            let (Some(sx), Some(sy)) = (self.shape(x, q, n, rv), self.shape(y, q, n, rv)) else {
                return Ok(None);
            };
            shapes.push([sx, sy]);
        }
        // `l`: a curved rim's direction, else the first rim's.
        let first = shapes.iter().flatten().find_map(|s| match s {
            Shape::Curved { d, .. } => Some(*d),
            Shape::Straight { .. } => None,
        });
        let l = match (first, shapes.first()) {
            (Some(d), _) => d,
            (None, Some([Shape::Straight { d, .. }, _])) => *d,
            _ => return Ok(None),
        };
        let Some(w) = n.cross(l).normalized().map(scx_num::math::UnitVec3::as_vec) else {
            return Ok(None);
        };
        let tan = Tangent { q, n, l, w };
        let mut rims: Vec<[Rim; 2]> = Vec::with_capacity(2);
        for pair in &shapes {
            let (Some(x), Some(y)) = (rim_of(pair[0], &tan, tilt), rim_of(pair[1], &tan, tilt))
            else {
                return Ok(None);
            };
            rims.push([x, y]);
        }
        // Nothing else of either face within the reach (the bounds' boxes).
        let clear = self
            .bounds
            .iter()
            .flatten()
            .filter(|e| !ends_at(e))
            .map(|e| box_lower(q, &e.bx))
            .fold(f64::INFINITY, f64::min);
        let reach = rims
            .iter()
            .flatten()
            .map(|r| r.reach())
            .fold((r_min / 2.0).min(clear), f64::min);
        // The probe radius: well inside every rim's reach.
        let rho = reach / 2.0;
        let mut arcs = Vec::with_capacity(2);
        for (k, pair) in rims.iter().enumerate() {
            let Some(arc) = self.arc_of(k, *pair, &tan, rho, budget, stop)? else {
                return Ok(None);
            };
            arcs.push(arc);
        }
        let [a, b] = arcs[..] else {
            return Ok(None);
        };
        let beat = 3.0 * rv;
        let Some(in_plane) = plane_radius(a, b, rho, beat) else {
            return Ok(None);
        };
        let lifted = in_plane * (1.0 + in_plane / (2.0 * r_min));
        let h = rv + lifted;
        // Within half the fan's reach.
        Ok((h.is_finite() && 2.0 * h <= reach).then_some(h))
    }

    /// The shape of the rim `b` near `q` ([`Shape`]).
    fn shape(&self, b: &Bound<'_>, q: Point3, n: Vec3, rv: f64) -> Option<Shape> {
        let at_start = (b.curve.point(b.over.min()) - q).length() <= rv;
        let (t, far) = if at_start {
            (b.over.min(), b.over.max())
        } else {
            (b.over.max(), b.over.min())
        };
        let side = if at_start {
            Approach::Above
        } else {
            Approach::Below
        };
        let mut d = b.curve.tangent_dir(t, side)?.as_vec();
        if !at_start {
            d = -d;
        }
        let other = (b.curve.point(far) - q).length();
        match b.curve {
            Curve::Line(_) => Some(Shape::Straight { d, reach: other }),
            Curve::Circle(c) => {
                let (centre, cn, big) =
                    (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
                let reach = other.min(big / 2.0);
                if cn.cross(n).length() <= rv / big {
                    // In a plane parallel to the tangent plane: bends towards its centre.
                    if (centre - q).dot(n).abs() > rv {
                        return None;
                    }
                    let bend = (centre - q).normalized()?.as_vec();
                    let lo = 1.0 / (2.0 * big);
                    let hi = 1.0 / ((1.0 + 0.75_f64.sqrt()) * big);
                    Some(Shape::Curved {
                        d,
                        bend,
                        lo: lo * (1.0 - 8.0 * f64::EPSILON),
                        hi: hi * (1.0 + 8.0 * f64::EPSILON),
                        err: rv,
                        reach,
                    })
                } else if cn.dot(n).abs() <= rv / big {
                    // In a plane holding the normal: a segment on the tangent plane.
                    Some(Shape::Straight { d, reach })
                } else {
                    None
                }
            }
            _ => {
                // The touching loop of the edge's two faces, seen from a node at `V`.
                let e = self.body.edge(b.edge)?;
                let mut surfaces = e.uses().map(|u| u.face().surface().clone());
                let (sx, sy) = (surfaces.next()?, surfaces.next()?);
                let lp = general::touching_loop(&sx, &sy)
                    .or_else(|| general::touching_loop(&sy, &sx))?;
                if !lp.nodes.iter().any(|p| (*p - q).length() <= rv) {
                    return None;
                }
                let zone = self.body.resolution().zone().mm();
                let err = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone)) + rv;
                // `w = coefficient s^2` away from `out` along the branch from the node to the
                // edge's other end.
                let reach = other / 2.0;
                let d = if lp.axis.dot(d) >= 0.0 {
                    lp.axis
                } else {
                    -lp.axis
                };
                Some(Shape::Curved {
                    d,
                    bend: -lp.out,
                    lo: lp.coefficient,
                    hi: lp.coefficient,
                    err,
                    reach,
                })
            }
        }
    }

    /// The arc of face `k` between its two rims (module doc): the one a probe at `rho`
    /// on the wider arc finds the face on; `None` where the probe cannot say.
    fn arc_of(
        &self,
        k: usize,
        [x, y]: [Rim; 2],
        tan: &Tangent,
        rho: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Arc>, Halt> {
        let mid = |r: Rim| match r {
            Rim::Along { lo, hi, .. } => r.t_at(0.5 * (lo + hi), rho),
            Rim::Across { .. } => r.t_at(0.0, rho),
        };
        let (tx, ty) = (mid(x), mid(y));
        // The arc from `x` to `y` and its complement; probe the wider.
        let span = on_turn(ty, tx);
        let (probe, wide) = if span >= 2.0 {
            (tx + span / 2.0, Arc { from: x, to: y })
        } else {
            (ty + (4.0 - span) / 2.0, Arc { from: y, to: x })
        };
        let phi = (probe - 1.0) * FRAC_PI_2;
        let p = tan.q + (tan.l * scx_num::fmath::cos(phi) + tan.w * scx_num::fmath::sin(phi)) * rho;
        let (sd, _, _) = self.sd(k, p, budget, stop)?;
        Ok(if sd.lo > 0.0 {
            Some(wide)
        } else if sd.hi < 0.0 {
            Some(Arc {
                from: wide.to,
                to: wide.from,
            })
        } else {
            None
        })
    }
}

/// The rim a shape is on the tangent plane `tan`: along `l` or across it within `tilt`.
fn rim_of(s: Shape, tan: &Tangent, tilt: f64) -> Option<Rim> {
    let flat = |d: Vec3| d.dot(tan.n).abs() <= tilt;
    match s {
        Shape::Straight { d, reach } => {
            if !flat(d) {
                return None;
            }
            let (dl, dw) = (d.dot(tan.l), d.dot(tan.w));
            if dw.abs() <= tilt {
                Some(Rim::Along {
                    side: dl.signum(),
                    lo: 0.0,
                    hi: 0.0,
                    err: 0.0,
                    reach,
                })
            } else if dl.abs() <= tilt {
                Some(Rim::Across {
                    side: dw.signum(),
                    reach,
                })
            } else {
                None
            }
        }
        Shape::Curved {
            d,
            bend,
            lo,
            hi,
            err,
            reach,
        } => {
            let dl = d.dot(tan.l);
            if !flat(d) || d.dot(tan.w).abs() > tilt || bend.dot(tan.l).abs() > tilt {
                return None;
            }
            // `w = (bend . w) k s^2`.
            let c = bend.dot(tan.w);
            let (lo, hi) = if c >= 0.0 {
                (c * lo, c * hi)
            } else {
                (c * hi, c * lo)
            };
            Some(Rim::Along {
                side: dl.signum(),
                lo,
                hi,
                err,
                reach,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn along(side: f64, k: f64) -> Rim {
        Rim::Along {
            side,
            lo: k,
            hi: k,
            err: 0.0,
            reach: 1.0,
        }
    }

    /// The slice's fan at `(0, 10, 2)` (row `PF2206`): the torus piece above the trace
    /// `w = -s^2 / 40` against the torus piece below the top circle `w ~ -s^2 / 20`, both on
    /// `+l` from the meridian `s = 0` (its upper half for the first, the lower for the
    /// second). They part as `s^2 / 40`: held to about `sqrt(40 beat)` along `l`.
    #[test]
    fn two_pieces_parting_as_s_squared_hold_to_their_parting() {
        let up = Rim::Across {
            side: 1.0,
            reach: 1.0,
        };
        let down = Rim::Across {
            side: -1.0,
            reach: 1.0,
        };
        let a = Arc {
            from: along(1.0, -1.0 / 40.0),
            to: up,
        };
        let b = Arc {
            from: down,
            to: along(1.0, -1.0 / 20.0),
        };
        let beat = 9e-5;
        let Some(h) = plane_radius(a, b, 0.5, beat) else {
            panic!("held")
        };
        let bare = (40.0 * beat).sqrt();
        assert!(h > bare && h < 1.2 * bare, "{h} vs {bare}");
        // The same pieces overlapping (the trace below the circle) are not held.
        let c = Arc {
            from: along(1.0, -1.0 / 10.0),
            to: up,
        };
        assert_eq!(plane_radius(c, b, 0.5, beat), None);
        // Nor where both hold the `+w` half-axis.
        let d = Arc {
            from: along(-1.0, 0.0),
            to: along(1.0, 0.0),
        };
        assert_eq!(plane_radius(a, d, 0.5, beat), None);
    }
}
