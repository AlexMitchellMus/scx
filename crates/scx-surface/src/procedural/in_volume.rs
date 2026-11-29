// Written for solidcorex. Apache-2.0.
//! [`InVolume`]: a surface carried through a volume map with no exact image by rule, held
//! as its definition `S(u, v) = place(map(base(±u, ±v)))` and a net fitted to it once by
//! [`approximate`] (research 77 PK4, 75 §13.63).
//!
//! The definition is the surface. Its `uv` is the base's (each direction negated where the
//! surface was reversed), so a face's pcurves carry over unchanged from the base. A point,
//! a jet and an enclosure read the base, the map's closed form ([`VolumeMap::map`]) and the
//! placement in one scalar: [`InVolume::eval`] cuts each direction of a box at the base's
//! breaks itself (the quarter arcs of an analytic kind, a procedural base's cuts; a NURBS
//! base cuts at its knots in its own `point_over`), so no caller's cuts are needed, and the
//! partials come from the same code in a truncated Taylor series ([`Ser`]).
//!
//! The net is FT7's certified fit over the box the caller names (the face's uv box): every
//! point of the net over that box is within [`InVolume::bound`] of the definition at the same
//! `uv`, every rounding included. Reversing the surface reverses the net exactly; an affine
//! map applies to the net's control points and grows the bound by the map's norm and the
//! rounding of the mapped points, so neither refits.

use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::series::{MAX, Ser};
use super::{Procedural, ProceduralError};
use crate::approximate::{Ended, SurfaceAim, SurfaceFn, approximate};
use crate::error::SurfaceError;
use crate::volume_map::{Image, NotExact, Uv, VolumeMap};
use crate::{Surface, cone, sphere, torus};

/// A surface carried through a volume map: its definition and the net fitted to it (module
/// docs).
#[derive(Debug, Clone, PartialEq)]
pub struct InVolume {
    base: Surface,
    map: VolumeMap,
    place: Affine,
    flip: [bool; 2],
    over: Extent2d,
    aim: f64,
    net: Arc<NurbsSurface<3>>,
    bound: f64,
}

impl InVolume {
    /// The image of `base` under `map`, its net fitted within `aim` (in the model's units)
    /// over `over`, a box of the base's uv: a cubic B-spline net, its bound certified
    /// ([`approximate`]).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Fit`] over the fit's refusals (an aim not finite and positive, a
    /// box not finite or with no width, a definition not finite on the box), the budget (one
    /// unit per evaluation of the definition) and the stop flag; and
    /// [`ProceduralError::NotWithin`] (`Exhausted`) when the fit's search ends past the aim.
    pub fn new(
        base: Surface,
        map: VolumeMap,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let def = Def {
            base: &base,
            map: &map,
            place: &Affine::IDENTITY,
            flip: [false, false],
        };
        let source = Source {
            def,
            over,
            breaks: [
                breaks(&base, ParamAxis::U, over.x_interval()),
                breaks(&base, ParamAxis::V, over.y_interval()),
            ],
        };
        let fit = approximate(
            &source,
            &SurfaceAim {
                within: aim,
                degrees: (3, 3),
            },
            budget,
            stop,
        )
        .map_err(ProceduralError::Fit)?;
        let bound = fit.bound.value();
        if fit.ended != Ended::Within {
            return Err(ProceduralError::NotWithin {
                bound,
                ended: fit.ended,
            });
        }
        Ok(Self {
            base,
            map,
            place: Affine::IDENTITY,
            flip: [false, false],
            over,
            aim,
            net: Arc::new(fit.surface),
            bound,
        })
    }

    /// The surface the map carries.
    #[must_use]
    pub const fn base(&self) -> &Surface {
        &self.base
    }

    /// The volume map.
    #[must_use]
    pub const fn map(&self) -> &VolumeMap {
        &self.map
    }

    /// The affine map applied after the volume map ([`Affine::IDENTITY`] until the surface
    /// is transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// Whether each direction `[u, v]` runs against the base's: the surface's `u` is the
    /// base's `-u` where `flip[0]`.
    #[must_use]
    pub const fn flip(&self) -> [bool; 2] {
        self.flip
    }

    /// The box the net covers, in this surface's uv.
    #[must_use]
    pub const fn over(&self) -> Extent2d {
        self.over
    }

    /// The aim the net was fitted within.
    #[must_use]
    pub const fn aim(&self) -> f64 {
        self.aim
    }

    /// The fitted net, over [`InVolume::over`].
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// The bound of the net's gap from the definition at the same `uv`, over the net's box:
    /// certified, every rounding included.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    const fn def(&self) -> Def<'_> {
        Def {
            base: &self.base,
            map: &self.map,
            place: &self.place,
            flip: self.flip,
        }
    }

    /// `S(u, v)` in any [`Trig`] scalar: a point in `f64`, an enclosure over a box in
    /// [`Ivl`] (each direction cut at the base's breaks).
    pub(crate) fn eval<T: Trig>(&self, u: T, v: T) -> Point3<T> {
        self.def().eval(u, v, [Approach::Above; 2])
    }

    /// The partials `S^(i,j)`, `i + j <= D`, from the definition, on the pieces `side` picks
    /// at a break; NaN past order [`MAX`].
    pub(crate) fn jet<const D: usize>(
        &self,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        let order = D.min(MAX);
        let u = Ser::<f64>::variable(uv.x, 1.0, 0, order);
        let v = Ser::<f64>::variable(uv.y, 1.0, 1, order);
        let p = self.def().eval(u, v, side);
        SurfaceJet::from_fn(|i, j| {
            if i + j > MAX {
                return Vec3::splat(f64::NAN);
            }
            Vec3::new(p.x.partial(i, j), p.y.partial(i, j), p.z.partial(i, j))
        })
    }

    /// The base's domain, each flipped direction negated.
    pub(crate) fn domain(&self) -> UvDomain {
        let d = self.base.domain();
        let [fu, fv] = self.flip;
        UvDomain::new(
            if fu { negated(d.u) } else { d.u },
            if fv { negated(d.v) } else { d.v },
        )
    }

    /// The same surface run the other way along `axis`, `S'(-u, v) = S(u, v)`: the direction
    /// flipped, the net reversed exactly, its box negated, the bound kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        let mut flip = self.flip;
        let (lo, hi) = (self.over.min(), self.over.max());
        let over = match axis {
            ParamAxis::U => {
                flip[0] = !flip[0];
                Extent2d::from_bounds(-hi.x, lo.y, -lo.x, hi.y)
            }
            ParamAxis::V => {
                flip[1] = !flip[1];
                Extent2d::from_bounds(lo.x, -hi.y, hi.x, -lo.y)
            }
        };
        Self {
            flip,
            over: over.unwrap_or(self.over),
            net: Arc::new(self.net.reversed(axis)),
            ..self.clone()
        }
    }

    /// The image under `a`, on the same uv: the placement composed, the net's control
    /// points mapped, the bound grown to `|A| b + delta` for `|A|` the Frobenius norm of the
    /// linear part and `delta` the largest gap between a mapped control point and its exact
    /// image (outward intervals).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
    /// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where the
    /// grown bound is not finite.
    pub(crate) fn transformed(&self, a: &Affine) -> Result<Self, SurfaceError> {
        let (net, bound) = mapped(&self.net, self.bound, a)?;
        if !bound.is_finite() {
            return Err(SurfaceError::Procedural(ProceduralError::NotFinite));
        }
        Ok(Self {
            place: *a * self.place,
            net: Arc::new(net),
            bound,
            ..self.clone()
        })
    }
}

/// A fitted net under `a`, with no refit: its control points mapped and its bound `b` grown
/// to `|A| b + delta`, for `|A|` the Frobenius norm of the linear part and `delta` the
/// largest gap between a mapped control point and its exact image (outward intervals). The
/// grown bound may be infinite; the caller decides.
///
/// # Errors
///
/// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point overflows.
pub(super) fn mapped(
    old_net: &NurbsSurface<3>,
    old_bound: f64,
    a: &Affine,
) -> Result<(NurbsSurface<3>, f64), SurfaceError> {
    if !a.is_finite() {
        return Err(SurfaceError::MapNotFinite);
    }
    let net = old_net.transformed(a).map_err(SurfaceError::Nurbs)?;
    let lin = [a.x_axis(), a.y_axis(), a.z_axis()];
    let t = a.translation_part();
    let norm = lin
        .iter()
        .flat_map(|c| [c.x, c.y, c.z])
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x).sqr())
        .sqrt();
    let mut delta2 = Ivl::from(0.0);
    let homogeneous = net.weights().zip(net.weighted_points());
    let old = old_net.points().points();
    for (k, (&[px, py, pz], &q)) in old.iter().zip(net.points().points()).enumerate() {
        let (px, py, pz) = (Ivl::from(px), Ivl::from(py), Ivl::from(pz));
        let image = |t: f64, x: f64, y: f64, z: f64| {
            Ivl::from(t) + px * Ivl::from(x) + py * Ivl::from(y) + pz * Ivl::from(z)
        };
        let [x, y, z] = lin;
        let exact = [
            image(t.x, x.x, y.x, z.x),
            image(t.y, x.y, y.y, z.y),
            image(t.z, x.z, y.z, z.z),
        ];
        // A rational net's effective point is its homogeneous point over its weight.
        let eff = match homogeneous {
            Some((w, wp)) => {
                let wk = Ivl::from(w.points().get(k).copied().unwrap_or(f64::NAN));
                let h = wp.points().get(k).copied().unwrap_or([f64::NAN; 3]);
                h.map(|c| Ivl::from(c) / wk)
            }
            None => q.map(Ivl::from),
        };
        let e2 = eff
            .iter()
            .zip(exact)
            .fold(Ivl::from(0.0), |s, (&e, x)| s + (e - x).sqr());
        delta2 = Ivl::new(delta2.lo.max(e2.lo), delta2.hi.max(e2.hi));
    }
    let bound = (norm * Ivl::from(old_bound) + Ivl::from(delta2.hi).sqrt()).hi;
    Ok((net, bound))
}

/// The definition alone, borrowed: what a fit reads before the value is built.
#[derive(Clone, Copy)]
struct Def<'a> {
    base: &'a Surface,
    map: &'a VolumeMap,
    place: &'a Affine,
    flip: [bool; 2],
}

impl Def<'_> {
    /// `place(map(base(±u, ±v)))`, the base read on the pieces `side` picks at a break.
    fn eval<T: Trig>(&self, u: T, v: T, side: [Approach; 2]) -> Point3<T> {
        let [fu, fv] = self.flip;
        let turn = |s: Approach, f: bool| match (s, f) {
            (Approach::Above, true) => Approach::Below,
            (Approach::Below, true) => Approach::Above,
            (s, false) => s,
        };
        let (bu, su) = if fu {
            (-u, turn(side[0], true))
        } else {
            (u, side[0])
        };
        let (bv, sv) = if fv {
            (-v, turn(side[1], true))
        } else {
            (v, side[1])
        };
        let p = self.map.map(base_eval(self.base, bu, bv, [su, sv]));
        if *self.place == Affine::IDENTITY {
            p
        } else {
            placed(self.place, p)
        }
    }
}

/// `a(p)` in any ring, in [`Affine::apply`]'s order.
pub(super) fn placed<T: Ring>(a: &Affine, p: Point3<T>) -> Point3<T> {
    let ([x, y, z], t) = ([a.x_axis(), a.y_axis(), a.z_axis()], a.translation_part());
    let l = T::lift;
    Point3::new(
        l(t.x) + p.x * l(x.x) + p.y * l(y.x) + p.z * l(z.x),
        l(t.y) + p.x * l(x.y) + p.y * l(y.y) + p.z * l(z.y),
        l(t.z) + p.x * l(x.z) + p.y * l(y.z) + p.z * l(z.z),
    )
}

/// The arcs an analytic or procedural base's formulas change at, in `axis`; `None` for a
/// plane's direction and a NURBS base (whose `point_over` cuts at its knots).
fn arcs(base: &Surface, axis: ParamAxis) -> Option<Arcs> {
    let u = axis == ParamAxis::U;
    match base {
        Surface::Cylinder(c) => u.then(|| c.arcs()),
        Surface::Cone(_) => u.then_some(cone::U),
        Surface::Sphere(_) => Some(if u { sphere::U } else { sphere::V }),
        Surface::Torus(_) => Some(torus::TURN),
        Surface::Procedural(p) => {
            let (cu, cv) = p.cuts(1);
            if u { cu.0 } else { cv.0 }
        }
        Surface::Plane(_) | Surface::Nurbs(_) => None,
    }
}

/// `base(u, v)` in any [`Trig`] scalar, each direction cut at the base's breaks
/// ([`arcs`]), each piece read with the formulas of the arc holding its middle, the pieces
/// joined; a point at a break reads the piece `side` picks.
fn base_eval<T: Trig>(base: &Surface, u: T, v: T, side: [Approach; 2]) -> Point3<T> {
    let undefined = Point3::new(T::undefined(), T::undefined(), T::undefined());
    if let Surface::Nurbs(n) = base {
        let [x, y, z] = n.point_over([u, v], side);
        return Point3::new(x, y, z);
    }
    let (Some(us), Some(vs)) = (
        pieces(u, arcs(base, ParamAxis::U), side[0]),
        pieces(v, arcs(base, ParamAxis::V), side[1]),
    ) else {
        return undefined;
    };
    let mut all: Option<Point3<T>> = None;
    for &(pu, nu) in &us {
        for &(pv, nv) in &vs {
            let near = Point2::new(nu, nv);
            let p = match base {
                Surface::Plane(s) => s.eval(pu, pv, near),
                Surface::Cylinder(s) => s.eval(pu, pv, near),
                Surface::Cone(s) => s.eval(pu, pv, near),
                Surface::Sphere(s) => s.eval(pu, pv, near),
                Surface::Torus(s) => s.eval(pu, pv, near),
                Surface::Procedural(s) => s.eval(pu, pv, near),
                Surface::Nurbs(_) => return undefined,
            };
            all = Some(match all {
                None => p,
                Some(a) => Point3::new(a.x.join(p.x), a.y.join(p.y), a.z.join(p.z)),
            });
        }
    }
    all.unwrap_or(undefined)
}

/// `t` cut at the breaks of `arcs` inside it, each piece with the parameter its formulas are
/// picked by (its middle; for a point, the point itself, or just below it where `side` is
/// [`Approach::Below`]). `None` where `t` is not a finite, ordered range.
fn pieces<T: Ranged>(t: T, arcs: Option<Arcs>, side: Approach) -> Option<Vec<(T, f64)>> {
    let (lo, hi) = t.ends();
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    if lo == hi {
        let near = if side == Approach::Below {
            lo.next_down()
        } else {
            lo
        };
        return Some(vec![(t, near)]);
    }
    let mut cuts = vec![lo];
    if let Some(a) = arcs {
        cuts.extend(a.breaks(lo, hi)?);
    }
    cuts.push(hi);
    Some(
        cuts.windows(2)
            .filter_map(|w| match *w {
                [a, b] => Some((t.clip(a, b), a + (b - a) / 2.0)),
                _ => None,
            })
            .collect(),
    )
}

/// The parameters of `axis` inside `over` where the base may fail to be twice
/// differentiable: its arcs' breaks, a NURBS base's knots, a procedural base's net knots.
fn breaks(base: &Surface, axis: ParamAxis, over: Extent1d) -> Vec<f64> {
    let (lo, hi) = (over.min(), over.max());
    let knots = |n: &NurbsSurface<3>| -> Vec<f64> {
        let mut k: Vec<f64> = n
            .knots(axis)
            .iter()
            .copied()
            .filter(|&k| lo < k && k < hi)
            .collect();
        k.dedup();
        k
    };
    let mut out = match base {
        Surface::Nurbs(n) => knots(n),
        Surface::Procedural(p) => knots(p.net()),
        _ => Vec::new(),
    };
    if let Some(b) = arcs(base, axis).and_then(|a| a.breaks(lo, hi)) {
        out.extend(b);
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// `d` run the other way: `t` in it exactly when `-t` is in the result.
fn negated(d: ParamDomain) -> ParamDomain {
    match d {
        ParamDomain::Periodic { period, base, .. } => {
            ParamDomain::periodic(period, -(base + period)).unwrap_or(d)
        }
        ParamDomain::Bounded(e) => {
            Extent1d::new(-e.max(), -e.min()).map_or(d, ParamDomain::Bounded)
        }
        ParamDomain::AtLeast { from, .. } => ParamDomain::at_most(-from).unwrap_or(d),
        ParamDomain::AtMost { to, .. } => ParamDomain::at_least(-to).unwrap_or(d),
        ParamDomain::Unbounded => ParamDomain::Unbounded,
    }
}

/// The definition over the box, for [`approximate`].
struct Source<'a> {
    def: Def<'a>,
    over: Extent2d,
    breaks: [Vec<f64>; 2],
}

impl SurfaceFn<3> for Source<'_> {
    fn domain(&self) -> Extent2d {
        self.over
    }

    fn breaks(&self, axis: ParamAxis) -> &[f64] {
        let [u, v] = &self.breaks;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    fn eval<T: Trig>(&self, u: T, v: T) -> [T; 3] {
        let p = self.def.eval(u, v, [Approach::Above; 2]);
        [p.x, p.y, p.z]
    }

    fn partials_over_tight(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 3>> {
        Some(taylor_over(&self.def, u, v))
    }
}

/// The total order of [`taylor_over`]'s forms.
const TAYLOR: usize = 4;

/// FT7's tighter enclosures over `u x v` ([`SurfaceFn::partials_over_tight`]): each partial
/// to total order 3 as the Taylor form about the box's middle, the terms below order
/// [`TAYLOR`] from the series at the middle in intervals and those of order `TAYLOR` from the
/// series over the box, met with the box series' own enclosure. The series over the box
/// repeats the box in every step of the definition, which the form leaves only in its last
/// terms, `O(h^(TAYLOR - a - b))` for the partial `(a, b)` (research 75 §13.79). Whole where
/// the box is not finite or a series is cut short.
fn taylor_over(def: &Def<'_>, u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; 3], 3> {
    let whole = || SurfaceJet::from_fn(|_, _| [Ivl::whole(); 3]);
    let (cu, cv) = (u.mid(), v.mid());
    if !(u.is_finite() && v.is_finite() && cu.is_finite() && cv.is_finite()) {
        return whole();
    }
    let fact = |i: usize, j: usize| Ivl::from(falling(i, i) * falling(j, j));
    let at = series::<{ TAYLOR }>(def, Ivl::from(cu), Ivl::from(cv));
    let over = series::<{ TAYLOR + 1 }>(def, u, v);
    if at.iter().any(|s| s.order() < TAYLOR - 1) || over.iter().any(|s| s.order() < TAYLOR) {
        return whole();
    }
    let (pu, pv) = (powers(u - Ivl::from(cu)), powers(v - Ivl::from(cv)));
    let pow = |p: &[Ivl; TAYLOR + 1], k: usize| p.get(k).copied().unwrap_or_else(Ivl::whole);
    SurfaceJet::from_fn(|a, b| {
        let mut out = [Ivl::whole(); 3];
        if a + b >= TAYLOR {
            return out;
        }
        for ((o, p), q) in out.iter_mut().zip(&at).zip(&over) {
            let mut s = Ivl::from(0.0);
            for i in a..=TAYLOR {
                for j in b..=TAYLOR - i {
                    let c = if i + j < TAYLOR {
                        p.at(i, j)
                    } else {
                        q.at(i, j)
                    };
                    let k = Ivl::from(falling(i, a) * falling(j, b));
                    s = s + c * k * pow(&pu, i - a) * pow(&pv, j - b);
                }
            }
            let direct = q.at(a, b) * fact(a, b);
            let m = Ivl::new(s.lo.max(direct.lo), s.hi.min(direct.hi));
            *o = if m.lo <= m.hi { m } else { s };
        }
        out
    })
}

/// The definition's series over `u x v` in intervals, to total order `W - 1`.
fn series<const W: usize>(def: &Def<'_>, u: Ivl, v: Ivl) -> [Ser<Ivl, W>; 3] {
    let one = Ivl::from(1.0);
    let p = def.eval(
        Ser::variable(u, one, 0, W - 1),
        Ser::variable(v, one, 1, W - 1),
        [Approach::Above; 2],
    );
    [p.x, p.y, p.z]
}

/// `d^k` for `k <= TAYLOR`, the even powers squares (not below zero).
fn powers(d: Ivl) -> [Ivl; TAYLOR + 1] {
    let mut p = [Ivl::from(1.0); TAYLOR + 1];
    for k in 1..=TAYLOR {
        let next = if k % 2 == 0 {
            p.get(k / 2).map_or_else(Ivl::whole, |h| h.sqr())
        } else {
            p.get(k - 1).map_or_else(Ivl::whole, |&h| h * d)
        };
        if let Some(slot) = p.get_mut(k) {
            *slot = next;
        }
    }
    p
}

/// `i! / (i - a)!`, exact for the small orders here.
fn falling(i: usize, a: usize) -> f64 {
    (i + 1 - a..=i).fold(1.0, |acc, k| acc * k as f64)
}

impl VolumeMap {
    /// The image of `s` over `over` (a box of its uv, the face's): the rule's exact image
    /// where one names it ([`VolumeMap::image`]), and where none does
    /// ([`NotExact::NoRule`]) the in-volume surface ([`InVolume`]), exact by definition and
    /// in the same uv, its net fitted within `aim`. A rule that finds the image broken
    /// ([`NotExact::MeetsAxis`], [`NotExact::OnCut`], [`NotExact::OutsideDomain`]) is
    /// returned as it is: the in-volume kind does not mend a broken image.
    ///
    /// # Errors
    ///
    /// As [`InVolume::new`].
    pub fn image_over(
        &self,
        s: &Surface,
        near: Point3,
        over: Extent2d,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Image, ProceduralError> {
        match self.image(s, near) {
            Image::NotExact(NotExact::NoRule) => {
                let v = InVolume::new(s.clone(), self.clone(), over, aim, budget, stop)?;
                Ok(Image::Exact {
                    surface: Surface::Procedural(Arc::new(Procedural::new(v)?)),
                    uv: Uv::Same,
                })
            }
            image => Ok(image),
        }
    }
}

#[cfg(test)]
mod tests;
