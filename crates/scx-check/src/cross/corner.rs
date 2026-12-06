// Written for solidcorex. Apache-2.0.
//! Shared corners (row `PF1213`, ruled 12-05 (b)): inside a ball round a vertex `V` both
//! faces of a pair use, the faces are proved to meet only near `V` from their geometry
//! there, so a traced branch whose certificate claims more than the allowance is decided
//! there without being traced finer. Outside the ball the branch certificates apply as they
//! are.
//!
//! **The ball** has radius `r = BALL (claim + allowed)`, `claim` the pair's largest branch
//! claim, cut to the nearest boundary edge of either face that does not end at `V`: one
//! radius, chosen once per pair from the claim the search has to beat (a piece past `r`
//! whose middle lies outside a face by more than its claim is settled by its own score,
//! which a branch leaving `V` at more than a degree from a face's rim reaches by `r`). It
//! has an inner disc of radius `inner = (allowed - gap) / 4`, `gap` the least distance from
//! `V` of an end of a boundary edge of either face that ends there: a point of both faces in
//! it scores at most its distance from that end (the module doc of `cross`, "Shared
//! corners"), within the allowance. The gap is measured, not the vertex's recorded reach,
//! which is at least the resolution's zone and so takes the whole allowance (#23017).
//!
//! **The plane** is the tangent plane of the first face at `V`'s foot, frame `e1, e2, n`.
//! Over the ball each face is a graph over it: [`general::height_hessian`] proves the plane
//! a chart of the face over a uv box holding the ball ([`general::ball_box`]) and encloses
//! the height's Hessian there. Directions in the plane are kept as [`BINS`] bins round a
//! turn, every set an outward cover.
//!
//! **Each face's sector.** The face's loop passes `V` once, in along one edge and out along
//! another, neither a seam nor collapsed; no other boundary edge of the face comes within
//! `r`. Each of the two edges leaves `V`'s end within the ball over a parameter run whose
//! derivative is enclosed ([`Curve::enclose_derivs_over`]); by the mean value theorem every
//! point of that run lies along a direction of the enclosure's projection from the edge's
//! end (a cone), and the rest of the edge is past `r`. The loop has the face on its left
//! about the surface's own normal `S_u x S_v` (record orientation), so in the plane the face
//! within the ball lies in the sector swept from the out edge's cone to the in edge's,
//! counter-clockwise about `n` where `S_u x S_v` points along `n` and clockwise otherwise,
//! the two cones included.
//!
//! **The meeting cone.** Every point of both surfaces in the ball is a zero of the height
//! difference `D = h_a - h_b` over the plane, and lies along one of a set of directions from
//! an apex near `V`. Each height's gradient over the ball is enclosed from the normals'
//! enclosure there (`grad h = -(N . e1, N . e2) / (N . n)`, `N = S_u x S_v` over the box):
//! - gradient of `D` kept from zero: `D` is monotone along every gradient of the box, so its
//!   zeros in the disc are one curve, and two of them differ by a direction square to a
//!   gradient of the box (mean value theorem). Those directions, both ways, are the cone,
//!   from the zero nearest `V`'s projection, within `|D(0)| / |grad D|` of it (`|D(0)|` at
//!   most `V`'s distances from the two surfaces, each stretched by `sqrt(1 + |grad h|^2)`);
//! - gradient not kept from zero (the faces tangent at `V`): the common tangency `T` nearest
//!   `V`'s feet ([`general::tangency`]) is the apex, and at `T`,
//!   `D(x) = D_0 + g . x + x^T M x / 2` for a matrix `M` in the difference of the two
//!   Hessians' enclosures (Taylor with the mean value form), `|D_0|` within twice the gap at
//!   `T` and `|g|` the normals' turn there. A bin where `q(t) = t^T M t` keeps a sign with
//!   `|q| inner^2 / 2 > |D_0| + |g| inner` has no zero past the inner disc and is left out of
//!   the cone; every other bin is in. A definite difference (`q` of one sign all round)
//!   leaves the cone empty: the faces meet only at `T`.
//!
//! **Smear.** The apexes (the edges' ends, `T` or the curve's nearest point) lie within `e`
//! of `V`; a point at least `inner` from `V` is seen from `V` within `asin(e / inner)` of
//! its direction from its apex, so every set is widened by that angle.
//!
//! **A shared edge decides its own band** (#21215 shelled 2, ruled 12-06). Where the two
//! faces share an edge `E` from `V`, one face's out edge and the other's in edge (opposite
//! senses, as a manifold edge is used), both are graphs over the plane in the ball with
//! their normals the same way along `n`, and their sectors share no bin outside `E`'s cone,
//! then every point of both faces in the ball lies over the band between the two faces'
//! trims of `E`. Each face's domain over the plane ends at its own trim of `E`: within the
//! ball no other edge of it comes near, so it lies on its own side of that trim, the left of
//! its loop, and the two loops run `E` opposite ways, so the sides are opposite. Two domains
//! on opposite sides of two curves meet only between the curves, and each trim lies within
//! `E`'s recorded tolerance `acc` of `E` (read as the body gives it, never widened): a point
//! of both faces off that band would have to lie over both domains, which do not meet there.
//! A point over the band is within `2 acc` of `E`'s projection in the plane, so within
//! `acc + 2 acc g` of `E` in space, `g` the larger slope bound `sqrt(1 + |grad h|^2)`. The
//! slope factor bounds the lift: for a face point `p = x + h(x) n` over the band, take the
//! point `t = x' + h(x') n` of that face's own trim of `E` nearest over the plane, so
//! `|x - x'| <= 2 acc`; the mean value theorem gives `|h(x) - h(x')| <= |grad h| |x - x'|`,
//! so `|p - t| = sqrt(|x - x'|^2 + |h(x) - h(x')|^2) <= 2 acc sqrt(1 + |grad h|^2) <= 2 acc g`,
//! and `t` lies within `acc` of `E`, hence `|p - E| <= acc + 2 acc g`. `E`
//! bounds both faces, so it scores at most that, plus the vertex's edge-end gap. Then the
//! cone is read outside `E`'s cone only (widened by the smear), where the faces have no
//! common point past the inner disc, and the ball's bound is the larger of the inner disc's
//! and the band's; past the allowance, or with the sectors meeting outside `E`'s cone (the
//! faces folded onto one side, or crossing beside `E`), the verdict is as without it.
//!
//! **Verdict.** Where the cone shares no bin with both sectors, no point of both faces lies
//! in the ball past the inner disc: every true crossing point of a piece within the ball
//! scores at most the inner bound. Where it does and the normals are not proved apart, the
//! faces are tangent at `V` and are not separated there: the pair is undecided naming `V`
//! ([`Why::TangentCorner`](crate::Why::TangentCorner)). Otherwise nothing is proved and the
//! search goes on as without the ball.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom, VertexId};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general;

use super::{Bound, box_lower};

/// Bins round a turn the direction sets are kept in.
const BINS: usize = 1440;

/// The ball's radius as a multiple of the claim and the allowance it has to beat (module
/// doc): a branch leaving the vertex at an angle `t` from a face's rim lies outside it by
/// `r sin t` at `r`, past `3 c` of claim for `t` above about a degree.
const BALL: f64 = 64.0;

/// Pieces each edge is cut into to find the run that lies within the ball.
const RUNS: usize = 64;

/// What the geometry at a shared vertex proves (module doc).
#[derive(Clone, Copy, Debug)]
pub(super) enum Local {
    /// The faces meet only within the inner disc inside the ball: a true crossing point
    /// within `r` of `at` scores at most `inner`.
    Ball { at: Point3, r: f64, inner: f64 },
    /// The faces are tangent at `vertex` and the geometry there does not separate them
    /// within `r` of `at`.
    Tangent {
        vertex: VertexId,
        at: Point3,
        r: f64,
    },
    /// Nothing proved.
    Open,
}

/// A set of directions in the plane, as bins round a turn.
#[derive(Clone)]
struct Dirs(Vec<bool>);

impl Dirs {
    fn none() -> Self {
        Self(vec![false; BINS])
    }

    fn bin(angle: f64) -> usize {
        let t = angle.rem_euclid(core::f64::consts::TAU) / core::f64::consts::TAU;
        // `as` saturates; the `min` keeps a turn's rounding to its last bin.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let b = (t * BINS as f64) as usize;
        b.min(BINS - 1)
    }

    /// Adds the arc counter-clockwise from `from` through `len` radians (at most a turn),
    /// every bin it touches.
    fn arc(&mut self, from: f64, len: f64) {
        let step = core::f64::consts::TAU / BINS as f64;
        if len >= core::f64::consts::TAU - step {
            self.0.fill(true);
            return;
        }
        let (b0, b1) = (Self::bin(from), Self::bin(from + len));
        let mut b = b0;
        loop {
            if let Some(x) = self.0.get_mut(b) {
                *x = true;
            }
            if b == b1 {
                break;
            }
            b = (b + 1) % BINS;
        }
    }

    /// Each set bin widened by `by` radians both ways.
    fn widened(&self, by: f64) -> Self {
        let step = core::f64::consts::TAU / BINS as f64;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = ((by / step).ceil() as usize).min(BINS);
        let mut out = Self::none();
        for (i, _) in self.0.iter().enumerate().filter(|(_, x)| **x) {
            for j in 0..=2 * k {
                if let Some(x) = out.0.get_mut((i + BINS + j - k % BINS) % BINS) {
                    *x = true;
                }
            }
        }
        out
    }

    fn meets(&self, a: &Self, b: &Self) -> bool {
        self.0
            .iter()
            .zip(&a.0)
            .zip(&b.0)
            .any(|((x, y), z)| *x && *y && *z)
    }

    /// Whether all three share a bin that `skip` does not hold.
    fn meets_outside(&self, a: &Self, b: &Self, skip: &Self) -> bool {
        self.0
            .iter()
            .zip(&a.0)
            .zip(&b.0)
            .zip(&skip.0)
            .any(|(((x, y), z), w)| *x && *y && *z && !*w)
    }

    fn is_empty(&self) -> bool {
        !self.0.iter().any(|x| *x)
    }
}

/// The arc of directions of the box `x` by `y` seen from the origin, as `(from, len)`
/// counter-clockwise, widened by rounding; `None` when the box holds the origin.
fn cone(x: Ivl, y: Ivl) -> Option<(f64, f64)> {
    if x.lo <= 0.0 && x.hi >= 0.0 && y.lo <= 0.0 && y.hi >= 0.0 {
        return None;
    }
    if !(x.is_finite() && y.is_finite()) {
        return None;
    }
    // The box keeps to one side of a line through the origin, so it subtends less than a
    // half turn: its arc runs between two of its corners, found from the middle direction.
    let mid = fmath::atan2(y.mid(), x.mid());
    let mut lo = 0.0_f64;
    let mut hi = 0.0_f64;
    for (cx, cy) in [(x.lo, y.lo), (x.lo, y.hi), (x.hi, y.lo), (x.hi, y.hi)] {
        let mut d = fmath::atan2(cy, cx) - mid;
        d -= core::f64::consts::TAU * (d / core::f64::consts::TAU).round();
        lo = lo.min(d);
        hi = hi.max(d);
    }
    // atan2 is within an ulp or two; a millionth of a bin covers it.
    let pad = 1e-9;
    Some((mid + lo - pad, hi - lo + 2.0 * pad))
}

/// `v` as an interval vector.
fn iv(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The cosine and sine of every angle of `[t0, t1]` (less than a quarter turn), enclosed.
fn cos_sin(t0: f64, t1: f64) -> (Ivl, Ivl) {
    let hull = |f: fn(f64) -> f64, top: f64, bottom: f64| {
        let (a, b) = (f(t0), f(t1));
        let mut lo = a.min(b);
        let mut hi = a.max(b);
        // An extremum inside the bin.
        let has = |at: f64| {
            let k = ((t0 - at) / core::f64::consts::TAU).ceil();
            at + k * core::f64::consts::TAU <= t1
        };
        if has(top) {
            hi = 1.0;
        }
        if has(bottom) {
            lo = -1.0;
        }
        Ivl::new(lo - 1e-15, hi + 1e-15)
    };
    let pi = core::f64::consts::PI;
    (
        hull(fmath::cos, 0.0, pi),
        hull(fmath::sin, 0.5 * pi, -0.5 * pi),
    )
}

/// One face's passage through the vertex: its foot and the two edges' cones (out, then in
/// reversed: both as directions leaving the vertex) and their ends' distance from it.
struct Passage {
    foot: Point2,
    edges: [(Vec3<Ivl>, f64); 2],
    /// The out edge's id, then the in edge's.
    ids: [EdgeId; 2],
}

/// The parameter run of `curve` over `over` from its end at `t_v` that lies within `r` of
/// `v` ([`RUNS`] pieces; the rest must lie past `r`), and the derivative's enclosure over it
/// as a direction leaving `v`; `None` when the edge comes back within `r` or lies in it whole.
fn leaving(
    curve: &scx_curve::Curve,
    over: scx_num::extent1d::Extent1d,
    at_start: bool,
    v: Point3,
    r: f64,
) -> Option<Vec3<Ivl>> {
    let (t0, t1) = (over.min(), over.max());
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| t0 + (t1 - t0) * i as f64 / RUNS as f64;
    let near: Vec<bool> = (0..RUNS)
        .map(|i| {
            let p = curve.enclose_over(at(i), at(i + 1));
            box_lower(v, &[p.x, p.y, p.z]) <= r
        })
        .collect();
    let order: Vec<usize> = if at_start {
        (0..RUNS).collect()
    } else {
        (0..RUNS).rev().collect()
    };
    let run = order
        .iter()
        .take_while(|&&i| near.get(i) == Some(&true))
        .count();
    if run == 0 || run == RUNS || order.iter().skip(run).any(|&i| near.get(i) == Some(&true)) {
        return None;
    }
    let (a, b) = if at_start {
        (t0, at(run))
    } else {
        (at(RUNS - run), t1)
    };
    let d = curve.enclose_derivs_over::<1>(Ivl::new(a, b)).d[0];
    Some(if at_start {
        d
    } else {
        Vec3::new(
            Ivl::from(0.0) - d.x,
            Ivl::from(0.0) - d.y,
            Ivl::from(0.0) - d.z,
        )
    })
}

/// Face `f`'s passage through `vertex` (at `v`), or `None` where it is not one plain pass
/// (module doc).
fn passage(f: Face<'_>, vertex: VertexId, v: Point3, r: f64) -> Option<Passage> {
    let mut found: Option<Passage> = None;
    for l in f.loops() {
        for u in l.uses() {
            let w = u.next();
            if u.end().id() != vertex || w.start().id() != vertex {
                continue;
            }
            if found.is_some() {
                return None;
            }
            let mut edges = [(iv(Vec3::new(0.0, 0.0, 0.0)), 0.0); 2];
            let ids = [w.edge().id(), u.edge().id()];
            let mut foot = None;
            for (k, x) in [w, u].into_iter().enumerate() {
                let e = x.edge();
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                if super::seam(e, f) || e.start().id() == e.end().id() {
                    return None;
                }
                // The edge's own parameter at the vertex.
                let at_start = e.start().id() == vertex;
                let tv = if at_start {
                    interval.min()
                } else {
                    interval.max()
                };
                if k == 0 {
                    let UseGeom::Pcurve { curve: pc, .. } = x.geom() else {
                        return None;
                    };
                    foot = Some(pc.point(tv));
                }
                let d = leaving(curve, *interval, at_start, v, r)?;
                let end = (curve.point(tv) - v).length();
                if let Some(slot) = edges.get_mut(k) {
                    *slot = (d, end);
                }
            }
            found = Some(Passage {
                foot: foot?,
                edges,
                ids,
            });
        }
    }
    found
}

/// The shared edge of the band (module doc): `E` and its cone in the plane, where the faces share an edge `E` from the vertex, one's out edge and the other's in edge,
/// both turn the same way about `n` (`ccw`), and their sectors share no bin outside `E`'s
/// cone; `None` otherwise.
fn shared_edge(
    [pa, pb]: [&Passage; 2],
    ccw: [bool; 2],
    [e1, e2]: [Vec3<Ivl>; 2],
    [sa, sb]: [&Dirs; 2],
) -> Option<(EdgeId, Dirs)> {
    if ccw[0] != ccw[1] {
        return None;
    }
    let k = (0..2).find(|&k| pa.ids.get(k).is_some() && pa.ids.get(k) == pb.ids.get(1 - k))?;
    let id = *pa.ids.get(k)?;
    let mut own = Dirs::none();
    for d in [pa.edges.get(k)?.0, pb.edges.get(1 - k)?.0] {
        let (from, len) = cone(d.dot(e1), d.dot(e2))?;
        own.arc(from, len);
    }
    (!sa.meets_outside(sb, sb, &own)).then_some((id, own))
}

/// The sector of face `f` in the plane (module doc): swept from the out edge's cone to the
/// in edge's, counter-clockwise when `ccw`; `None` where a cone holds no direction or the
/// two overlap.
fn sector(p: &Passage, ccw: bool, [e1, e2]: [Vec3<Ivl>; 2]) -> Option<Dirs> {
    let [(o, _), (i, _)] = p.edges;
    let (o0, ol) = cone(o.dot(e1), o.dot(e2))?;
    let (i0, il) = cone(i.dot(e1), i.dot(e2))?;
    let tau = core::f64::consts::TAU;
    // The start of each cone measured counter-clockwise from the out cone's start.
    let rel = (i0 - o0).rem_euclid(tau);
    if rel < ol || rel + il > tau {
        return None;
    }
    let mut s = Dirs::none();
    if ccw {
        s.arc(o0, rel + il);
    } else {
        s.arc(i0, (o0 + ol - i0).rem_euclid(tau));
    }
    Some(s)
}

/// What the geometry at `vertex` (at `v`, of edge-end gap `gap`, [`super::corners`]) proves
/// for faces `a` and `b` at allowance `allowed`, against branches of largest claim `claim`
/// (module doc). `bounds` are the two faces' boundary edges.
#[allow(clippy::too_many_lines)]
pub(super) fn local(
    body: &Brep,
    [a, b]: [Face<'_>; 2],
    bounds: [&[Bound<'_>]; 2],
    vertex: VertexId,
    gap: f64,
    allowed: f64,
    claim: f64,
) -> Local {
    let Some(vx) = body.vertex(vertex) else {
        return Local::Open;
    };
    let v = vx.point();
    let inner = (allowed - gap) / 4.0;
    if inner.is_nan() || inner <= 0.0 {
        return Local::Open;
    }
    // The ball: cut to the nearest boundary edge that does not end at the vertex.
    let ends_here = |bd: &Bound<'_>| {
        body.edge(bd.edge)
            .is_some_and(|e| e.start().id() == vertex || e.end().id() == vertex)
    };
    let mut r = BALL * (claim + allowed);
    for bd in bounds.iter().flat_map(|x| x.iter()) {
        if !ends_here(bd) {
            r = r.min(box_lower(v, &bd.bx));
        }
    }
    if r <= 8.0 * inner {
        return Local::Open;
    }
    let (sa, sb) = (a.surface(), b.surface());
    let (Some(pa), Some(pb)) = (passage(a, vertex, v, r), passage(b, vertex, v, r)) else {
        return Local::Open;
    };
    let feet = [pa.foot, pb.foot];
    // The plane: the first face's tangent plane at the vertex's foot.
    let Some(n) = sa
        .normal(feet[0], [Approach::Above; 2])
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return Local::Open;
    };
    let seed = if n.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let Some(e1) = (seed - n * seed.dot(n)).normalized().map(Vec3::from) else {
        return Local::Open;
    };
    let e2 = n.cross(e1);
    let (ie1, ie2, ien) = (iv(e1), iv(e2), iv(n));
    // Each face a graph over the plane over the ball: its orientation there, the height's
    // gradient and Hessian enclosed.
    let mut hmag = 0.0_f64;
    let mut ccw = [true; 2];
    let mut grads = [(Ivl::from(0.0), Ivl::from(0.0)); 2];
    let mut lifts = [0.0_f64; 2];
    let mut slope = 1.0_f64;
    for (k, (s, foot)) in [(sa, feet[0]), (sb, feet[1])].into_iter().enumerate() {
        let reach_k = r + (s.point(foot) - v).length();
        let Some(h) = general::height_hessian(s, foot, reach_k, [e1, e2, n]) else {
            return Local::Open;
        };
        hmag = h.iter().map(|x| x.mag()).fold(hmag, f64::max);
        let Some(j) = general::ball_box(s, foot, reach_k).and_then(|bx| s.jet1_over(bx)) else {
            return Local::Open;
        };
        let nn = j.su.cross(j.sv);
        let along = nn.dot(ien);
        if !(along.lo > 0.0 || along.hi < 0.0) {
            return Local::Open;
        }
        let up = along.lo > 0.0;
        // grad h = -(N . e1, N . e2) / (N . n), whichever way N points.
        let (gx, gy) = (
            Ivl::from(0.0) - nn.dot(ie1) / along,
            Ivl::from(0.0) - nn.dot(ie2) / along,
        );
        // The height over a planar point is within sqrt(1 + |grad h|^2) of the distance
        // along the normal.
        let steep = (gx.mag() * gx.mag() + gy.mag() * gy.mag() + 1.0).sqrt();
        slope = slope.max(steep);
        if let (Some(c), Some(g), Some(l)) = (ccw.get_mut(k), grads.get_mut(k), lifts.get_mut(k)) {
            *c = up;
            *g = (gx, gy);
            *l = steep * (s.point(foot) - v).length();
        }
    }
    let (Some(sec_a), Some(sec_b)) = (
        sector(&pa, ccw[0], [ie1, ie2]),
        sector(&pb, ccw[1], [ie1, ie2]),
    ) else {
        return Local::Open;
    };
    let mut e = pa
        .edges
        .iter()
        .chain(&pb.edges)
        .map(|x| x.1)
        .fold(0.0_f64, f64::max);
    let mut cone_dirs = Dirs::none();
    // The height difference's gradient over the disc.
    let (dx, dy) = (grads[0].0 - grads[1].0, grads[0].1 - grads[1].1);
    let tangent = if let Some((g0, gl)) = cone(dx, dy) {
        // Apart: D is monotone along every gradient of the box, so its zeros in the disc
        // are one curve; two of them differ by a direction square to a gradient of the box
        // (mean value theorem), both ways.
        let half = core::f64::consts::FRAC_PI_2;
        cone_dirs.arc(g0 + half, gl);
        cone_dirs.arc(g0 - half, gl);
        // The curve's point nearest the vertex's projection: within |D(0)| / |grad D|.
        let least = (dx.mig() * dx.mig() + dy.mig() * dy.mig()).sqrt();
        if least.is_nan() || least <= 0.0 {
            return Local::Open;
        }
        e = e.max((lifts[0] + lifts[1]) / least);
        false
    } else {
        // Not apart: the common tangency nearest the feet is the apex.
        let Some((ta, tb)) = general::tangency([sa, sb], feet) else {
            return Local::Tangent { vertex, at: v, r };
        };
        let (pta, ptb) = (sa.point(ta), sb.point(tb));
        let (Some(nta), Some(ntb)) = (
            sa.normal(ta, [Approach::Above; 2]),
            sb.normal(tb, [Approach::Above; 2]),
        ) else {
            return Local::Tangent { vertex, at: v, r };
        };
        let scale = v.x.abs().max(v.y.abs()).max(v.z.abs()).max(1.0);
        let d0 = 2.0 * (pta - ptb).length() + 1024.0 * f64::EPSILON * scale;
        let g = nta.as_vec().cross(ntb.as_vec()).length() + 16.0 * f64::EPSILON;
        let off = (pta - v).length();
        if off > gap.max(inner) {
            return Local::Tangent { vertex, at: v, r };
        }
        e = e.max(off);
        let reach_t = r + off;
        let (Some(ha), Some(hb)) = (
            general::height_hessian(sa, ta, reach_t, [e1, e2, n]),
            general::height_hessian(sb, tb, reach_t, [e1, e2, n]),
        ) else {
            return Local::Tangent { vertex, at: v, r };
        };
        let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
        // A bin keeps no zero past the inner disc where |q| inner^2 / 2 > |D_0| + |g| inner.
        let need = 2.0 * (d0 + g * inner) / (inner * inner);
        #[allow(clippy::cast_precision_loss)]
        let step = core::f64::consts::TAU / BINS as f64;
        for (i, x) in cone_dirs.0.iter_mut().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let t0 = i as f64 * step;
            let (c, s) = cos_sin(t0, t0 + step);
            let q = m[0] * c * c + Ivl::from(2.0) * m[1] * c * s + m[2] * s * s;
            *x = !(q.lo > need || q.hi < -need);
        }
        true
    };
    // The inner disc's bound: a point of both faces whose projection lies within `inner`
    // of the vertex's lies within `inner` plus its height over the plane of the vertex.
    let lift = 0.5 * hmag * inner * inner + e;
    let in_bound = (inner + lift + gap) * (1.0 + 16.0 * f64::EPSILON);
    if e >= inner || in_bound > allowed {
        return if tangent {
            Local::Tangent { vertex, at: v, r }
        } else {
            Local::Open
        };
    }
    let smear = fmath::asin(e / inner) + 1e-9;
    let (ca, sa_, sb_) = (
        cone_dirs.widened(smear),
        sec_a.widened(smear),
        sec_b.widened(smear),
    );
    // A shared edge decides the band beside it (module doc).
    // `E`'s recorded tolerance as the body gives it: none recorded is an exact edge.
    if let Some((id, own)) = shared_edge([&pa, &pb], ccw, [ie1, ie2], [&sec_a, &sec_b])
        && let Some(band) = body
            .edge(id)
            .map(|x| x.accuracy().map_or(0.0, |r| r.acc.length().mm()))
            .filter(|b| b.is_finite())
    {
        let bound = in_bound.max((band * (1.0 + 2.0 * slope) + gap) * (1.0 + 16.0 * f64::EPSILON));
        if bound <= allowed && !ca.meets_outside(&sa_, &sb_, &own.widened(smear)) {
            return Local::Ball {
                at: v,
                r,
                inner: bound,
            };
        }
    }
    if cone_dirs.is_empty() || !ca.meets(&sa_, &sb_) {
        Local::Ball {
            at: v,
            r,
            inner: in_bound,
        }
    } else if tangent {
        Local::Tangent { vertex, at: v, r }
    } else {
        Local::Open
    }
}

/// A uv box of face `f` (of uv box `uv`) about `vertex`'s foot whose image lies within `r`
/// of `at`: half-widths `r / 4` over certified bounds on `|S_u|` and `|S_v|` over `uv`
/// ([`super::band::speeds`]), so by the mean value theorem every point of it lies within
/// `r / 2` of the foot's image, which lies within `r / 2` of `at` (checked). Cut to `uv`.
/// `None` where the face does not pass the vertex plainly, a speed is not finite or the
/// foot lies too far.
pub(super) fn hole(
    f: Face<'_>,
    uv: Extent2d,
    vertex: VertexId,
    at: Point3,
    r: f64,
) -> Option<Extent2d> {
    let p = passage(f, vertex, at, r)?;
    let s = f.surface();
    let off = (s.point(p.foot) - at).length();
    if off.is_nan() || off > 0.5 * r {
        return None;
    }
    let [su, sv] = super::band::speeds(s, uv)?;
    let (hu, hv) = (0.25 * r / su, 0.25 * r / sv);
    let positive = |h: f64| h.is_finite() && h > 0.0;
    if !(positive(hu) && positive(hv)) {
        return None;
    }
    // Rounding of the box's sides moves its image by a few ulps of the parameters times the
    // speeds, far inside the half of `r` left over.
    Extent2d::from_bounds(
        (p.foot.x - hu).max(uv.x_min()),
        (p.foot.y - hv).max(uv.y_min()),
        (p.foot.x + hu).min(uv.x_max()),
        (p.foot.y + hv).min(uv.y_max()),
    )
}

/// `bx` less the box `hole`, as at most four boxes (the sides left and right of the hole,
/// then below and above it between them); `bx` itself when they do not overlap.
pub(super) fn less(bx: Extent2d, hole: Extent2d) -> Vec<Extent2d> {
    let (x0, x1) = (hole.x_min().max(bx.x_min()), hole.x_max().min(bx.x_max()));
    let (y0, y1) = (hole.y_min().max(bx.y_min()), hole.y_max().min(bx.y_max()));
    if x0 >= x1 || y0 >= y1 || x0.is_nan() || y0.is_nan() {
        return vec![bx];
    }
    [
        Extent2d::from_bounds(bx.x_min(), bx.y_min(), x0, bx.y_max()),
        Extent2d::from_bounds(x1, bx.y_min(), bx.x_max(), bx.y_max()),
        Extent2d::from_bounds(x0, bx.y_min(), x1, y0),
        Extent2d::from_bounds(x0, y1, x1, bx.y_max()),
    ]
    .into_iter()
    .flatten()
    .filter(|b| b.x_min() < b.x_max() && b.y_min() < b.y_max())
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const DEG: f64 = core::f64::consts::PI / 180.0;

    /// A box's directions are the arc between its outermost corners; a box over the origin
    /// has none.
    #[test]
    fn a_box_off_the_origin_subtends_the_arc_of_its_corners() {
        let Some((from, len)) = cone(Ivl::new(1.0, 2.0), Ivl::new(-1.0, 1.0)) else {
            panic!("the box keeps off the origin")
        };
        // From atan2(-1, 1) to atan2(1, 1): a quarter turn about the x axis.
        assert!((from + 45.0 * DEG).abs() < 1e-8, "{from}");
        assert!((len - 90.0 * DEG).abs() < 1e-8, "{len}");
        assert!(cone(Ivl::new(-1.0, 1.0), Ivl::new(-1.0, 1.0)).is_none());
    }

    /// The face lies on the left of its loop: a corner leaving along +x and arriving from +y
    /// spans the first quadrant counter-clockwise, the other three quarters clockwise.
    #[test]
    fn a_corners_sector_is_swept_from_its_out_edge_to_its_in_edge() {
        let x = iv(Vec3::new(1.0, 0.0, 0.0));
        let y = iv(Vec3::new(0.0, 1.0, 0.0));
        let p = Passage {
            foot: Point2::new(0.0, 0.0),
            edges: [(x, 0.0), (y, 0.0)],
            ids: [EdgeId::from_raw(0), EdgeId::from_raw(1)],
        };
        let Some(ccw) = sector(&p, true, [x, y]) else {
            panic!("the cones are apart")
        };
        let Some(cw) = sector(&p, false, [x, y]) else {
            panic!("the cones are apart")
        };
        let has = |d: &Dirs, deg: f64| d.0.get(Dirs::bin(deg * DEG)).copied() == Some(true);
        assert!(has(&ccw, 45.0) && !has(&ccw, 135.0) && !has(&ccw, 270.0));
        assert!(!has(&cw, 45.0) && has(&cw, 135.0) && has(&cw, 270.0));
    }

    /// Directions meet only where all three sets share a bin, and widening reaches the
    /// neighbouring bins both ways, across a whole turn.
    #[test]
    fn widened_sets_meet_only_where_all_three_share_a_bin() {
        let mut a = Dirs::none();
        a.arc(-DEG, 2.0 * DEG);
        let mut b = Dirs::none();
        b.arc(10.0 * DEG, 5.0 * DEG);
        assert!(!a.meets(&b, &b));
        let wide = a.widened(10.0 * DEG);
        assert!(wide.meets(&b, &b));
        assert_eq!(wide.0.get(Dirs::bin(-10.5 * DEG)).copied(), Some(true));
        assert!(Dirs::none().is_empty() && !a.is_empty());
    }

    /// The four quads of a block's split face meet at its middle vertex: two that touch
    /// only there lie in opposite quarters, so the geometry proves a ball there (the
    /// apex case, faces meeting at a vertex alone); two that share an edge from it are
    /// coplanar, tangent all along it, so the cone holds every direction, but they lie on
    /// opposite sides of the edge and it decides its band (12-06): a ball too, its bound the
    /// exact edge's (the vertex's gap, zero here, and the inner disc's).
    #[test]
    fn quads_meeting_only_at_a_vertex_or_sharing_an_edge_get_a_ball() {
        use scx_brep::Document;
        use scx_testkit::bodies::{Kind, generate};
        use std::collections::BTreeSet;
        let draft = generate(Kind::Block, 0, 2).map(|g| g.draft);
        let done = draft.ok().and_then(|d| d.finish(&Document::default()).ok());
        let Some((body, _)) = done else {
            panic!("a block is made")
        };
        let normal = |f: Face<'_>| match f.surface() {
            scx_surface::Surface::Plane(p) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
            _ => None,
        };
        let edges = |f: Face<'_>| -> BTreeSet<EdgeId> { f.uses().map(|u| u.edge().id()).collect() };
        // A face's middle vertex: four faces use it, all of one plane's normal.
        let found = body.vertices().find_map(|v| {
            let at: Vec<Face<'_>> = body
                .faces()
                .filter(|f| f.uses().any(|u| u.edge().ends().contains(&v.id())))
                .collect();
            let n0 = at.first().and_then(|&f| normal(f))?;
            let flat = at.len() == 4
                && at
                    .iter()
                    .all(|&f| normal(f).is_some_and(|n| n.dot(n0) > 1.0 - 1e-12));
            flat.then_some((v.id(), at))
        });
        let Some((middle, quads)) = found else {
            panic!("a split face has a middle vertex")
        };
        let ask = |a: Face<'_>, b: Face<'_>| {
            let (Some(ba), Some(bb)) = (crate::cross::bounds(a), crate::cross::bounds(b)) else {
                panic!("both quads have edges")
            };
            local(&body, [a, b], [&ba, &bb], middle, 0.0, 1e-5, 1e-4)
        };
        let Some(&q0) = quads.first() else {
            panic!("four quads")
        };
        let mut balls = 0;
        let mut by_edge = 0;
        for &q in quads.iter().skip(1) {
            let shares_edge = !edges(q0).is_disjoint(&edges(q));
            match ask(q0, q) {
                Local::Ball { inner, .. } => {
                    assert!(inner <= 1e-5, "{inner:e}");
                    if shares_edge {
                        by_edge += 1;
                    } else {
                        balls += 1;
                    }
                }
                Local::Tangent { .. } => panic!("quad {:?} not separated", q.id()),
                Local::Open => panic!("nothing proved for quad {:?}", q.id()),
            }
        }
        assert_eq!((balls, by_edge), (1, 2));
    }

    /// A shared edge decides its band only where the two faces lie on opposite sides of it:
    /// `A` from the shared edge `E` (along +x) round to +y, `B` from -y round to `E`. `B`
    /// folded onto `A`'s side (its sector reaching into the first quadrant), so that the
    /// faces may cross just beside `E`, keeps the cone's verdict; so do faces turning
    /// opposite ways about the plane's normal, or an edge used the same way by both.
    #[test]
    fn a_shared_edge_decides_only_faces_on_opposite_sides_of_it() {
        let d = |x: f64, y: f64| iv(Vec3::new(x, y, 0.0));
        let (ex, ey) = (d(1.0, 0.0), d(0.0, 1.0));
        let e = EdgeId::from_raw(7);
        let pass = |out: (Vec3<Ivl>, EdgeId), inn: (Vec3<Ivl>, EdgeId)| Passage {
            foot: Point2::new(0.0, 0.0),
            edges: [(out.0, 0.0), (inn.0, 0.0)],
            ids: [out.1, inn.1],
        };
        let a = pass((ex, e), (ey, EdgeId::from_raw(1)));
        let b = pass((d(0.0, -1.0), EdgeId::from_raw(2)), (ex, e));
        let secs = |p: &Passage| sector(p, true, [ex, ey]);
        let (Some(sa), Some(sb)) = (secs(&a), secs(&b)) else {
            panic!("the cones are apart")
        };
        let Some((id, own)) = shared_edge([&a, &b], [true; 2], [ex, ey], [&sa, &sb]) else {
            panic!("opposite sides of E")
        };
        assert_eq!(id, e);
        assert_eq!(own.0.get(Dirs::bin(0.0)).copied(), Some(true));
        assert_eq!(own.0.get(Dirs::bin(45.0 * DEG)).copied(), Some(false));
        // Folded: B from a direction in A's quadrant round to E, the faces overlapping
        // beside it.
        let folded = pass((d(1.0, 0.05), EdgeId::from_raw(2)), (ex, e));
        let Some(sf) = sector(&folded, false, [ex, ey]) else {
            panic!("the cones are apart")
        };
        assert!(shared_edge([&a, &folded], [true, false], [ex, ey], [&sa, &sf]).is_none());
        assert!(shared_edge([&a, &folded], [true; 2], [ex, ey], [&sa, &sf]).is_none());
        // Opposite turns about n, and E run the same way by both.
        assert!(shared_edge([&a, &b], [true, false], [ex, ey], [&sa, &sb]).is_none());
        let same = pass((ex, e), (d(0.0, -1.0), EdgeId::from_raw(2)));
        let Some(ss) = sector(&same, false, [ex, ey]) else {
            panic!("the cones are apart")
        };
        assert!(shared_edge([&a, &same], [true; 2], [ex, ey], [&sa, &ss]).is_none());
    }

    /// The cosine and sine over a bin hold every value inside it, an extremum included.
    /// A box less a hole is the hole's sides left and right, then below and above it: their
    /// areas add to the box's less the overlap, and no point inside the hole is kept; a hole
    /// apart from the box leaves it whole, and one over it all leaves nothing.
    #[test]
    fn a_box_less_a_hole_keeps_everything_but_the_hole() {
        let bx = |a: f64, b: f64, c: f64, d: f64| {
            Extent2d::from_bounds(a, b, c, d).unwrap_or_else(|| panic!("a box"))
        };
        let area = |v: &[Extent2d]| -> f64 {
            v.iter()
                .map(|b| (b.x_max() - b.x_min()) * (b.y_max() - b.y_min()))
                .sum()
        };
        let whole = bx(0.0, 0.0, 4.0, 2.0);
        // At a corner of the box, as a vertex's hole sits.
        let parts = less(whole, bx(-1.0, -1.0, 1.0, 0.5));
        assert_eq!(parts.len(), 2);
        assert!((area(&parts) - (8.0 - 0.5)).abs() < 1e-12);
        // Inside it.
        let parts = less(whole, bx(1.0, 0.5, 2.0, 1.5));
        assert_eq!(parts.len(), 4);
        assert!((area(&parts) - 7.0).abs() < 1e-12);
        for p in &parts {
            let inside = p.x_min() < 2.0 && p.x_max() > 1.0 && p.y_min() < 1.5 && p.y_max() > 0.5;
            assert!(!inside, "{p:?} reaches into the hole");
        }
        assert_eq!(less(whole, bx(5.0, 0.0, 6.0, 1.0)).len(), 1);
        assert!(less(whole, bx(-1.0, -1.0, 5.0, 3.0)).is_empty());
    }

    #[test]
    fn a_bins_cosine_and_sine_hold_its_extrema() {
        let (c, s) = cos_sin(-0.01, 0.01);
        assert!(c.hi >= 1.0 && c.lo <= fmath::cos(0.01));
        assert!(s.lo <= fmath::sin(-0.01) && s.hi >= fmath::sin(0.01));
    }
}
