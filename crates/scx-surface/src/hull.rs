// Written for solidcorex. Apache-2.0.
//! Certified convex-hull ranges of a NURBS surface's Bézier pieces (research 73 §20).
//!
//! [`Surface::hulls`] extracts the Bézier net of every knot-span rectangle with the error
//! bounds [`crate::nurbs_invert`] carries (each homogeneous coordinate is the true one to
//! within its bound), divides each point by its weight in interval arithmetic, and keeps the
//! points as boxes. A rational Bézier patch with positive weights lies in the convex hull of
//! its Euclidean control points, so for any direction the least and greatest of the points'
//! interval dot products (rounded outward) bound the surface over the whole rectangle: a
//! range as cheap as the control points, and certified. Nothing is sampled.

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use scx_num::vector2d::Point2;

use crate::nurbs_invert::{Hb, Patch, halved, patch_at, patches, split_at};

use crate::surface::Surface;

/// The Euclidean control points of one Bézier patch as boxes, with the rectangle it covers.
#[derive(Clone, Debug)]
pub struct Hull {
    uv: Extent2d,
    pts: Vec<[Ivl; 3]>,
    axis: Option<Vec3>,
}

impl Hull {
    /// The uv rectangle of the Bézier patch (its knot span).
    #[must_use]
    pub const fn uv(&self) -> Extent2d {
        self.uv
    }

    /// An interval holding `dir . S(u, v)` over the whole rectangle: the least and greatest
    /// of the control points' dot products with `dir`, each rounded outward.
    #[must_use]
    pub fn range_along(&self, dir: Vec3) -> Ivl {
        let d = [Ivl::from(dir.x), Ivl::from(dir.y), Ivl::from(dir.z)];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for p in &self.pts {
            let x = d[0] * p[0] + d[1] * p[1] + d[2] * p[2];
            lo = lo.min(x.lo);
            hi = hi.max(x.hi);
        }
        Ivl::new(lo, hi)
    }

    /// A box holding the surface over the whole rectangle: the control points' box.
    #[must_use]
    pub fn bbox(&self) -> Option<Extent3d> {
        let mut m: Option<[Ivl; 3]> = None;
        for &[x, y, z] in &self.pts {
            m = Some(match m {
                None => [x, y, z],
                Some([a, b, c]) => [a.hull(x), b.hull(y), c.hull(z)],
            });
        }
        let [x, y, z] = m?;
        Extent3d::from_bounds(x.lo, y.lo, z.lo, x.hi, y.hi, z.hi)
    }

    /// A direction for slabs across the piece: the mean of the unit normals of its control
    /// net's quadrilaterals (an estimate, floating-point: any direction proves, a good one
    /// proves more). `None` for a net with no usable normal.
    #[must_use]
    pub const fn axis(&self) -> Option<Vec3> {
        self.axis
    }
}

/// The hulls of a NURBS surface's knot-span rectangles, found by the rectangle.
#[derive(Clone, Debug)]
pub struct Hulls {
    us: Vec<f64>,
    vs: Vec<f64>,
    /// `u` spans outer.
    cells: Vec<Hull>,
}

impl Hulls {
    /// The index and hull of the Bézier patch whose rectangle holds `uv`, if one does.
    #[must_use]
    pub fn containing(&self, uv: &Extent2d) -> Option<(usize, &Hull)> {
        let find = |t: &[f64], lo: f64, hi: f64| {
            let i = t.partition_point(|&x| x <= lo).checked_sub(1)?;
            (hi <= *t.get(i + 1)?).then_some(i)
        };
        let iu = find(&self.us, uv.min().x, uv.max().x)?;
        let iv = find(&self.vs, uv.min().y, uv.max().y)?;
        let k = iu * (self.vs.len() - 1) + iv;
        Some((k, self.cells.get(k)?))
    }

    /// The hull at index `k` (as [`Hulls::containing`] gave it).
    #[must_use]
    pub fn get(&self, k: usize) -> Option<&Hull> {
        self.cells.get(k)
    }
}

impl Surface {
    /// The certified hulls of a NURBS surface's Bézier patches ([`Hulls`]), and of a
    /// procedural surface's net's, each control point widened by the net's bound so they
    /// hold the definition over the net's box; `None` for the analytic kinds (their rational images round their data, so their ranges come from their
    /// own formulas), or where a weight of the extraction is not provably positive or a value
    /// is not finite.
    #[must_use]
    pub fn hulls(&self) -> Option<Hulls> {
        match self {
            Self::Nurbs(n) => net_hulls(n, 0.0),
            Self::Procedural(p) => net_hulls(p.net(), p.bound()),
            _ => None,
        }
    }
}

impl Surface {
    /// The Bézier patches of a NURBS surface's knot spans, or of a procedural surface's
    /// net's with the net's bound carried; `None` for the analytic kinds.
    #[must_use]
    pub fn bezier_patches(&self) -> Option<Vec<BezierPatch>> {
        let (n, pad) = match self {
            Self::Nurbs(n) => (&**n, 0.0),
            Self::Procedural(p) => (p.net(), p.bound()),
            _ => return None,
        };
        Some(
            patches(n)
                .into_iter()
                .map(|patch| BezierPatch { patch, pad })
                .collect(),
        )
    }
}

impl Surface {
    /// [`Surface::hulls`] of the knot-span rectangles that meet `uv` (closed) only, for a
    /// caller that reads the surface over `uv` alone (the general intersector over one ask's
    /// boxes, SD47). Each hull is bit for bit the one [`Surface::hulls`] gives for its span:
    /// a span's window of the net is blossomed alone on the same knots ([`patch_at`]), so
    /// only the work over the rest of the net is saved. [`Hulls::containing`] finds a
    /// rectangle inside `uv` as there; one past it is not found. `None` where `hulls` is
    /// none, where no span meets `uv` (a box on another copy of a closed net, which `hulls`
    /// finds no rectangle for either), or where a patch meeting `uv` has none.
    #[must_use]
    pub fn hulls_over(&self, uv: &Extent2d) -> Option<Hulls> {
        let (n, pad) = net_of(self)?;
        let (us, vs, patches) = patches_over(n, uv)?;
        let cells = patches
            .iter()
            .map(|p| hull_of(p, pad))
            .collect::<Option<Vec<_>>>()?;
        Some(Hulls { us, vs, cells })
    }

    /// [`Surface::bezier_patches`] of the knot-span rectangles that meet `uv` only, in the
    /// order of [`Surface::hulls_over`]'s cells (an index into one is the same patch's in the
    /// other), each the same bits as there.
    #[must_use]
    pub fn bezier_patches_over(&self, uv: &Extent2d) -> Option<Vec<BezierPatch>> {
        let (n, pad) = net_of(self)?;
        let (_, _, patches) = patches_over(n, uv)?;
        Some(
            patches
                .into_iter()
                .map(|patch| BezierPatch { patch, pad })
                .collect(),
        )
    }
}

/// A NURBS surface's net with no pad, a procedural surface's with its bound; `None` for the
/// analytic kinds.
fn net_of(s: &Surface) -> Option<(&NurbsSurface<3>, f64)> {
    match s {
        Surface::Nurbs(n) => Some((&**n, 0.0)),
        Surface::Procedural(p) => Some((p.net(), p.bound())),
        _ => None,
    }
}

/// The spans of `n` along `axis` that [`patches`] lists (each `s` with `t[s] < t[s + 1]`)
/// whose closed interval meets `[lo, hi]`, in order.
fn spans_meeting(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<usize> {
    let (t, p) = (n.knots(axis), n.degree(axis));
    let count = match axis {
        ParamAxis::U => n.points().nrows(),
        ParamAxis::V => n.points().ncols(),
    };
    (p..count)
        .filter(|&s| match (t.get(s), t.get(s + 1)) {
            (Some(&a), Some(&b)) => a < b && a <= hi && b >= lo,
            _ => false,
        })
        .collect()
}

/// The knot lines bounding the spans `ss` along `axis` (each span's start, then the last
/// one's end), the grid [`Hulls::containing`] reads.
fn lines(n: &NurbsSurface<3>, axis: ParamAxis, ss: &[usize]) -> Option<Vec<f64>> {
    let t = n.knots(axis);
    let mut out = ss
        .iter()
        .map(|&s| t.get(s).copied())
        .collect::<Option<Vec<f64>>>()?;
    out.push(*t.get(ss.last()? + 1)?);
    Some(out)
}

/// The patches of `n` over the spans that meet `uv`, `u` spans outer, with their grid; `None`
/// where no span meets it or a patch meeting it is one [`patches`] leaves out.
fn patches_over(n: &NurbsSurface<3>, uv: &Extent2d) -> Option<(Vec<f64>, Vec<f64>, Vec<Patch>)> {
    let su = spans_meeting(n, ParamAxis::U, uv.x_min(), uv.x_max());
    let sv = spans_meeting(n, ParamAxis::V, uv.y_min(), uv.y_max());
    let (us, vs) = (lines(n, ParamAxis::U, &su)?, lines(n, ParamAxis::V, &sv)?);
    let patches = su
        .iter()
        .flat_map(|&a| sv.iter().map(move |&b| patch_at(n, a, b)))
        .collect::<Option<Vec<_>>>()?;
    Some((us, vs, patches))
}

/// The hulls of `n`'s patches, each control point's box widened by `pad` (a procedural
/// surface's net bound, so the hulls hold its definition; zero for a NURBS surface).
fn net_hulls(n: &NurbsSurface<3>, pad: f64) -> Option<Hulls> {
    let patches = patches(n);
    let mut us: Vec<f64> = patches.iter().map(|p| p.lo.x).collect();
    let mut vs: Vec<f64> = patches.iter().map(|p| p.lo.y).collect();
    us.sort_by(f64::total_cmp);
    us.dedup();
    vs.sort_by(f64::total_cmp);
    vs.dedup();
    if us.len() * vs.len() != patches.len() {
        return None;
    }
    us.push(
        patches
            .iter()
            .map(|p| p.hi.x)
            .fold(f64::NEG_INFINITY, f64::max),
    );
    vs.push(
        patches
            .iter()
            .map(|p| p.hi.y)
            .fold(f64::NEG_INFINITY, f64::max),
    );
    let cells = patches
        .iter()
        .map(|p| hull_of(p, pad))
        .collect::<Option<Vec<_>>>()?;
    Some(Hulls { us, vs, cells })
}

/// The hull of one patch, each control point's box widened by `pad`; `None` where a weight
/// is not provably positive or a value is not finite.
fn hull_of(p: &Patch, pad: f64) -> Option<Hull> {
    let mut pts = Vec::with_capacity(p.net.len());
    for (h, e) in &p.net {
        let [hx, hy, hz, hw] = *h;
        let [ex, ey, ez, ew] = *e;
        let w = Ivl::from(hw) + Ivl::new(-ew, ew);
        if !(w.lo > 0.0 && w.hi.is_finite()) {
            return None;
        }
        let mut q =
            [(hx, ex), (hy, ey), (hz, ez)].map(|(x, ex)| (Ivl::from(x) + Ivl::new(-ex, ex)) / w);
        if pad > 0.0 {
            q = q.map(|c| c + Ivl::new(-pad, pad));
        }
        if !q.iter().all(|r| r.is_finite()) {
            return None;
        }
        pts.push(q);
    }
    let uv = Extent2d::from_bounds(p.lo.x, p.lo.y, p.hi.x, p.hi.y)?;
    let axis = mean_normal(&pts, p.degrees);
    Some(Hull { uv, pts, axis })
}

/// One Bézier patch of a NURBS or procedural surface that can be split further: its hull
/// stays certified at every split (de Casteljau with the error bounds carried), so a search
/// can narrow a range over the surface by subdivision.
#[derive(Clone, Debug)]
pub struct BezierPatch {
    patch: Patch,
    pad: f64,
}

impl BezierPatch {
    /// The uv rectangle the patch covers.
    #[must_use]
    pub fn uv(&self) -> Option<Extent2d> {
        let p = &self.patch;
        Extent2d::from_bounds(p.lo.x, p.lo.y, p.hi.x, p.hi.y)
    }

    /// The patch's certified hull; `None` where a weight is not provably positive or a value
    /// is not finite.
    #[must_use]
    pub fn hull(&self) -> Option<Hull> {
        hull_of(&self.patch, self.pad)
    }

    /// The two halves of the patch, split at the middle of its `u` range (`along_u`) or of
    /// its `v` range.
    #[must_use]
    pub fn halves(&self, along_u: bool) -> (Self, Self) {
        let p = &self.patch;
        let (a, b) = halved(&p.net, p.degrees, along_u);
        let m = if along_u {
            Point2::new(0.5 * (p.lo.x + p.hi.x), p.hi.y)
        } else {
            Point2::new(p.hi.x, 0.5 * (p.lo.y + p.hi.y))
        };
        let n = if along_u {
            Point2::new(m.x, p.lo.y)
        } else {
            Point2::new(p.lo.x, m.y)
        };
        (self.part(p.lo, m, a), self.part(n, p.hi, b))
    }

    /// The part of the patch over its rectangle's overlap with `uv`; `None` where they do
    /// not overlap in a rectangle of positive size.
    #[must_use]
    pub fn clipped(&self, uv: &Extent2d) -> Option<Self> {
        let mut out = self.clone();
        for along_u in [true, false] {
            let pick = |q: Point2| if along_u { q.x } else { q.y };
            let (lo, hi) = (pick(uv.min()), pick(uv.max()));
            let (a, b) = (pick(out.patch.lo), pick(out.patch.hi));
            let (lo, hi) = (lo.max(a), hi.min(b));
            (lo < hi).then_some(())?;
            if lo > a {
                out = out.cut(along_u, lo).1;
            }
            let a = pick(out.patch.lo);
            if hi < pick(out.patch.hi) && hi > a {
                out = out.cut(along_u, hi).0;
            }
        }
        Some(out)
    }

    /// The patch's two parts either side of the parameter `t` inside its `u` range
    /// (`along_u`) or `v` range.
    fn cut(&self, along_u: bool, t: f64) -> (Self, Self) {
        let p = &self.patch;
        let (a, b, lower_hi, upper_lo) = if along_u {
            (
                p.lo.x,
                p.hi.x,
                Point2::new(t, p.hi.y),
                Point2::new(t, p.lo.y),
            )
        } else {
            (
                p.lo.y,
                p.hi.y,
                Point2::new(p.hi.x, t),
                Point2::new(p.lo.x, t),
            )
        };
        let (x, y) = split_at(&p.net, p.degrees, along_u, (t - a) / (b - a));
        (self.part(p.lo, lower_hi, x), self.part(upper_lo, p.hi, y))
    }

    fn part(&self, lo: Point2, hi: Point2, net: Vec<Hb>) -> Self {
        Self {
            patch: Patch {
                lo,
                hi,
                degrees: self.patch.degrees,
                net,
            },
            pad: self.pad,
        }
    }
}

/// The mean of the unit normals over the quadrilaterals of the net (index `i (q + 1) + j`),
/// at the points' middles; a unit vector, or `None` when they cancel or none exists.
fn mean_normal(pts: &[[Ivl; 3]], (p, q): (usize, usize)) -> Option<Vec3> {
    let at = |i: usize, j: usize| {
        let c = pts.get(i * (q + 1) + j)?;
        Some(Point3::new(c[0].mid(), c[1].mid(), c[2].mid()))
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..p {
        for j in 0..q {
            let (a, b, c, d) = (at(i, j)?, at(i + 1, j)?, at(i, j + 1)?, at(i + 1, j + 1)?);
            // The diagonals' cross is the quadrilateral's area normal.
            let n = (d - a).cross(c - b);
            let len = n.length();
            if len > 0.0 && len.is_finite() {
                sum += n * (1.0 / len);
            }
        }
    }
    let len = sum.length();
    (len > 1e-9 && len.is_finite()).then(|| sum * (1.0 / len))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.3, -0.2, 0.9),
            Vec3::new(1.0, 0.1, 0.0),
        )
        .unwrap_or_else(|| panic!("frame"))
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap_or_else(|| panic!("box"))
    }

    fn torus_nurbs() -> Surface {
        let t = Torus::new(
            frame(),
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap_or_else(|e| panic!("{e}"));
        Surface::Nurbs(Arc::new(
            t.to_nurbs(&whole()).unwrap_or_else(|e| panic!("{e}")),
        ))
    }

    const DIRS: [[f64; 3]; 4] = [
        [1.0, 0.0, 0.0],
        [0.3, -0.5, 0.8],
        [-2.0, 0.25, 0.1],
        [0.0, 0.0, -1.0],
    ];

    /// Every dense sample of every patch lies in its hull's range along each direction and in
    /// its box; the rectangles are found by `containing`.
    #[test]
    fn hulls_hold_dense_samples() {
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        let ns: Surface = Surface::Nurbs(Arc::new(
            sphere.to_nurbs(&whole()).unwrap_or_else(|e| panic!("{e}")),
        ));
        for s in [torus_nurbs(), ns] {
            let hulls = s.hulls().unwrap_or_else(|| panic!("hulls"));
            let n = 24;
            let mut seen = 0;
            for k in 0.. {
                let Some(h) = hulls.get(k) else { break };
                seen += 1;
                let (lo, hi) = (h.uv().min(), h.uv().max());
                let (found, again) = hulls.containing(&h.uv()).unwrap_or_else(|| panic!("find"));
                assert_eq!(found, k);
                assert_eq!(again.uv(), h.uv());
                let bb = h.bbox().unwrap_or_else(|| panic!("bbox"));
                for i in 0..=n {
                    for j in 0..=n {
                        let t = |a: f64, b: f64, m: usize| a + (b - a) * (m as f64 / n as f64);
                        let p = s.point(Point2::new(t(lo.x, hi.x, i), t(lo.y, hi.y, j)));
                        assert!(
                            bb.expanded(1e-12).unwrap_or(bb).contains_point(p, 0.0),
                            "{p:?} outside {bb:?}"
                        );
                        for d in DIRS {
                            let d = Vec3::new(d[0], d[1], d[2]);
                            let r = h.range_along(d);
                            let x = d.x * p.x + d.y * p.y + d.z * p.z;
                            assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{x} outside {r:?}");
                        }
                    }
                }
            }
            assert!(seen > 1);
        }
    }

    /// A bilinear patch is its own control hull: the range along a direction is exactly the
    /// range of its four corners (to rounding), and a rectangle is found by any inner part.
    #[test]
    fn a_bilinear_patch_has_its_exact_range() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap_or_else(|e| panic!("{e}"));
        let corners = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.25],
            [1.0, 0.0, -0.5],
            [1.0, 1.0, 0.1],
        ];
        let pts = Net::new(2, 2, corners.to_vec()).unwrap_or_else(|e| panic!("{e}"));
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k.clone(), k, pts, None).unwrap_or_else(|e| panic!("{e}")),
        ));
        let hulls = s.hulls().unwrap_or_else(|| panic!("hulls"));
        let inner = Extent2d::from_bounds(0.25, 0.25, 0.5, 0.75).unwrap_or_else(|| panic!("box"));
        let (_, h) = hulls.containing(&inner).unwrap_or_else(|| panic!("find"));
        for d in DIRS {
            let r = h.range_along(Vec3::new(d[0], d[1], d[2]));
            let dots: Vec<f64> = corners
                .iter()
                .map(|c| d[0] * c[0] + d[1] * c[1] + d[2] * c[2])
                .collect();
            let (lo, hi) = (
                dots.iter().copied().fold(f64::INFINITY, f64::min),
                dots.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            );
            assert!(r.lo <= lo && hi <= r.hi, "{r:?} must hold [{lo}, {hi}]");
            assert!(
                lo - r.lo <= 1e-14 && r.hi - hi <= 1e-14,
                "{r:?} tight to [{lo}, {hi}]"
            );
        }
        // Outside the rectangles nothing is found.
        let past = Extent2d::from_bounds(0.5, 0.5, 1.5, 0.75).unwrap_or_else(|| panic!("box"));
        assert!(hulls.containing(&past).is_none());
        // The axis of a planar quadrilateral net is its normal.
        let a = h.axis().unwrap_or_else(|| panic!("axis"));
        assert!((a.length() - 1.0).abs() < 1e-12);
    }

    /// Only a NURBS surface has hulls: the other kinds' rational images round their data.
    #[test]
    fn analytic_kinds_have_none() {
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(Surface::from(sphere).hulls().is_none());
    }

    /// The same bits on every call.
    #[test]
    fn hulls_are_deterministic() {
        let s = torus_nurbs();
        let (a, b) = (
            s.hulls().unwrap_or_else(|| panic!("a")),
            s.hulls().unwrap_or_else(|| panic!("b")),
        );
        for k in 0.. {
            let (Some(x), Some(y)) = (a.get(k), b.get(k)) else {
                break;
            };
            let d = Vec3::new(0.3, -0.5, 0.8);
            assert_eq!(x.range_along(d), y.range_along(d));
            assert_eq!(x.axis(), y.axis());
        }
    }

    /// A rational biquadratic over 6 x 5 spans of unequal length.
    fn many_spans() -> Surface {
        let ku = KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.25, 2.0, 2.25, 3.5, 4.0, 4.0, 4.0],
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.5, 3.0, 3.25, 4.0, 4.0, 4.0])
            .unwrap_or_else(|e| panic!("{e}"));
        let (rows, cols) = (8, 7);
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (i as f64, j as f64);
                pts.push([x, y, 0.1 * x * x - 0.05 * x * y + 0.2 * y]);
                ws.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
            }
        }
        let net = Net::new(rows, cols, pts).unwrap_or_else(|e| panic!("{e}"));
        let w = Net::new(rows, cols, ws).unwrap_or_else(|e| panic!("{e}"));
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, net, Some(w)).unwrap_or_else(|e| panic!("{e}")),
        ))
    }

    fn hull_bits(h: &Hull) -> Vec<u64> {
        h.pts
            .iter()
            .flatten()
            .flat_map(|c| [c.lo.to_bits(), c.hi.to_bits()])
            .collect()
    }

    /// Over a box, the hulls and patches of the spans meeting it are the whole surface's
    /// there, bit for bit, in one order; a rectangle in the box is found, one past it is not,
    /// and a box past the domain has none (SD47).
    #[test]
    fn hulls_over_a_box_are_the_whole_surfaces_there() {
        let s = many_spans();
        let all = s.hulls().unwrap_or_else(|| panic!("hulls"));
        let bx = Extent2d::from_bounds(0.75, 1.2, 2.1, 3.1).unwrap_or_else(|| panic!("box"));
        let some = s.hulls_over(&bx).unwrap_or_else(|| panic!("hulls over"));
        let patches = s
            .bezier_patches_over(&bx)
            .unwrap_or_else(|| panic!("patches"));
        let mut seen = 0;
        for k in 0.. {
            let Some(h) = some.get(k) else { break };
            seen += 1;
            let (_, whole) = all.containing(&h.uv()).unwrap_or_else(|| panic!("in all"));
            assert_eq!(whole.uv(), h.uv());
            assert_eq!(hull_bits(whole), hull_bits(h));
            assert_eq!(whole.axis(), h.axis());
            let (again, _) = some
                .containing(&h.uv())
                .unwrap_or_else(|| panic!("in some"));
            assert_eq!(again, k);
            let p = patches.get(k).unwrap_or_else(|| panic!("patch {k}"));
            assert_eq!(p.uv(), Some(h.uv()));
            let ph = p.hull().unwrap_or_else(|| panic!("patch hull"));
            assert_eq!(hull_bits(&ph), hull_bits(h));
        }
        // u spans [0.5, 1.25], [1.25, 2], [2, 2.25]; v spans [1, 1.5], [1.5, 3], [3, 3.25].
        assert_eq!((seen, patches.len()), (9, 9));
        let inside = Extent2d::from_bounds(0.8, 1.6, 1.2, 2.9).unwrap_or_else(|| panic!("in"));
        assert!(some.containing(&inside).is_some());
        let past = Extent2d::from_bounds(2.5, 1.6, 3.0, 2.9).unwrap_or_else(|| panic!("past"));
        assert!(all.containing(&past).is_some());
        assert!(some.containing(&past).is_none());
        let off = Extent2d::from_bounds(5.0, 5.0, 6.0, 6.0).unwrap_or_else(|| panic!("off"));
        assert!(s.hulls_over(&off).is_none());
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward)
            .unwrap_or_else(|e| panic!("{e}"));
        assert!(Surface::from(sphere).hulls_over(&bx).is_none());
    }
}
