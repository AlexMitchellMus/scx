// Written for solidcorex. Apache-2.0.
//! A piece's own formula and certified enclosures of its point and partials to order 2 over
//! any uv box (research 73 §4.4, row SM5).
//!
//! A piece lies on one Bézier cell of its surface: one arc of an analytic kind (the arc that
//! holds its lower corner, as `Surface::box_over` picks it) or one knot span of a NURBS
//! surface. Its **home** is that cell's formula, continued past the cell where a box pokes
//! out of it (an arc's rational quadratic runs on round its circle; a span's polynomial
//! continues as `NurbsSurface::partials_over_piece` continues it). A proof over a box that
//! leaves the piece is then a proof about one smooth function, and a root on the piece's
//! edge is inside the box it is proved in.
//!
//! The analytic kinds are evaluated in [`Jet2`], a ring of values with their partials to
//! order 2 over intervals (forward-mode differentiation, rounded outward), through each kind's
//! own `eval` in any [`Ring`]; NURBS surfaces through `partials_over_piece::<2>`; a
//! procedural surface's definition in a dual of a dual of intervals (row PF1739: a round
//! on a twisted sweep's walls proves its stations against the walls themselves). A system
//! that needs only the first partials (an edge's or a ray's seed solve) takes [`Jet1`], the
//! same through [`Grad`] or `partials_over_piece::<1>`, at about half the work.

use core::ops::{Add, Div, Mul, Sub};

use crate::approximate::BoxJet;
use crate::procedural::dual::D1;
use crate::{Generator, Procedural, Surface};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    About, EnclosureCause, Expansion, NurbsSurface, NurbsSurfaceError, ParamAxis,
};

/// A surface's point and partials to order 2: over a uv box, each an enclosure
/// (`T = Ivl`, what [`Patch::jet`] gives), or at a point (`T = f64`).
#[derive(Clone, Copy, Debug)]
pub struct Jet<T = Ivl> {
    /// `S`.
    pub p: Vec3<T>,
    /// `S_u`.
    pub su: Vec3<T>,
    /// `S_v`.
    pub sv: Vec3<T>,
    /// `S_uu`.
    pub suu: Vec3<T>,
    /// `S_uv`.
    pub suv: Vec3<T>,
    /// `S_vv`.
    pub svv: Vec3<T>,
}

impl Jet {
    /// `S_u x S_v` over the box.
    pub fn normal(&self) -> Vec3<Ivl> {
        self.su.cross(self.sv)
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    /// The componentwise hull of two enclosures of jets: it holds every jet of the form
    /// `(1 - θ) J_a + θ J_b`, `θ` in `[0, 1]`, of any jets the two hold (each component's
    /// blend lies between its ends). Two pieces that meet along a knot line give a jet
    /// there for each; their hull holds every surface between them.
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
            suu: h(self.suu, b.suu),
            suv: h(self.suv, b.suv),
            svv: h(self.svv, b.svv),
        }
    }

    fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv, self.suu, self.suv, self.svv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// A surface's point and first partials over a uv box, each an enclosure: what a system
/// that needs no curvature (an edge or a ray against a piece) evaluates, at about a third
/// of a [`Jet`]'s cost.
#[derive(Clone, Copy, Debug)]
pub struct Jet1 {
    /// `S`.
    pub p: Vec3<Ivl>,
    /// `S_u`.
    pub su: Vec3<Ivl>,
    /// `S_v`.
    pub sv: Vec3<Ivl>,
}

impl Jet1 {
    /// The componentwise hull of two enclosures, as [`Jet::hull`].
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
        }
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// Which formula a piece is evaluated with.
#[derive(Clone, Copy, Debug)]
enum Home {
    /// An analytic kind: the arc that holds this point (the piece's lower corner).
    Arc(Point2),
    /// A NURBS surface: the knot span that holds the piece.
    Span([usize; 2]),
}

/// A piece of a surface with its home formula (module docs).
#[derive(Clone, Copy, Debug)]
pub struct Patch<'s> {
    surface: &'s Surface,
    home: Home,
}

impl<'s> Patch<'s> {
    /// The patch of `surface` over the piece `uv`; `None` when a NURBS span cannot be found
    /// (a parameter not finite).
    pub fn new(surface: &'s Surface, uv: &Extent2d) -> Option<Self> {
        Self::at(surface, uv.mid())
    }

    /// The patch of `surface` whose home holds the point `m` (the knot span above it, or the
    /// arc there); `None` when a NURBS span cannot be found (a parameter not finite).
    pub fn at(surface: &'s Surface, m: Point2) -> Option<Self> {
        Self::at_from(surface, m, [Approach::Above, Approach::Above])
    }

    /// [`Patch::at`] with the side each direction's knot span is taken from where `m` lies
    /// on a knot line: `sides[0]` in `u`, `sides[1]` in `v` (the span below a knot from
    /// [`Approach::Below`], above it from [`Approach::Above`]). Both pieces that meet along a
    /// knot line are then reachable, as a proof that holds either side of it needs.
    pub fn at_from(surface: &'s Surface, m: Point2, sides: [Approach; 2]) -> Option<Self> {
        let [side_u, side_v] = sides;
        let home = match surface {
            Surface::Nurbs(n) => {
                let su = n.knot_vector(ParamAxis::U).span(m.x, side_u).ok()?;
                let sv = n.knot_vector(ParamAxis::V).span(m.y, side_v).ok()?;
                Home::Span([su, sv])
            }
            _ => Home::Arc(m),
        };
        Some(Self { surface, home })
    }

    /// The jet over `u x v`, `None` where it cannot be enclosed (a value not finite, or a
    /// NURBS box whose weights the form cannot prove positive).
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet(n, span, u, v)?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// The point and first partials over `u x v`, as [`Patch::jet`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet1(n, span, u, v)?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet1(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet1(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// [`Patch::jet`], a NURBS piece's met with its Bernstein form
    /// ([`NurbsSurface::partials_over_piece_tight`]): no wider, and on a wide box of a rational
    /// piece much narrower, at the Bernstein form's cost. An analytic kind's is [`Patch::jet`]'s.
    // perf: the Bernstein form's products, 3.4x to 13x a NURBS jet's Taylor form per call
    // (PF1554, `partials_over_piece_tight`'s module docs); only `Surface::jet_over` pays it.
    pub fn jet_tight(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => {
                jet_of(&n.partials_over_piece_tight::<2>(span, [u, v]).ok()?)?
            }
            _ => return self.jet(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// [`Patch::jet1`] as [`Patch::jet_tight`] tightens [`Patch::jet`].
    // perf: as `jet_tight`, 3.2x to 6.6x for the first partials (PF1554).
    pub fn jet1_tight(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => {
                jet1_of(&n.partials_over_piece_tight::<1>(span, [u, v]).ok()?)?
            }
            _ => return self.jet1(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// The point and partials to total order 4 over `u x v`, as [`Patch::jet`] encloses
    /// them: a NURBS piece through `partials_over_piece::<4>`, an analytic kind's formula in
    /// [`BoxJet`] (each coefficient over the box, scaled back to the partial). For a proof
    /// that needs a function's Taylor series along a path on the surface to order 4 (the
    /// weld feet's series, `scx_weld`).
    pub fn jet4(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => n
                .partials_over_piece::<4>(span, [u, v], About::Middle)
                .ok()?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (s, Home::Arc(near)) => analytic_jet4(s, u, v, near)?,
        };
        let finite = (0..=4).all(|i| {
            (0..=4 - i).all(|k| j.get(i, k).is_some_and(|c| c.iter().all(|x| x.is_finite())))
        });
        finite.then_some(j)
    }

    /// The patch expanded at the middle of `u x v` ([`Near`]), for the jets (`N = 2`) or the
    /// first partials (`N = 1`) over boxes about that point; `None` where a NURBS piece
    /// cannot be expanded (a range not finite). A NURBS expansion taken one point wide in a
    /// direction holds only the orders a point needs there, so a box wider there is enclosed
    /// on its own, as [`Patch::jet`] encloses it.
    pub fn near<const N: usize>(&self, u: Ivl, v: Ivl) -> Option<Near<'s, N>> {
        let expansion = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => {
                Some(n.expansion::<N>(span, [u, v], About::Middle).ok()?)
            }
            _ => None,
        };
        Some(Near {
            patch: *self,
            expansion,
        })
    }

    /// The jet at a point (each part a narrow enclosure).
    #[cfg(test)]
    pub fn jet_at(&self, u: f64, v: f64) -> Option<Jet> {
        self.jet(Ivl::from(u), Ivl::from(v))
    }
}

/// A patch expanded at one point: the jets over the boxes a Krawczyk test asks for about it
/// (a box, the box grown, its middle) share a NURBS piece's expansion there
/// ([`NurbsSurface::expansion`]), so each costs its Taylor sums and quotient alone. The bits
/// are those of [`Patch::jet`] over the box the expansion was taken from, and over another
/// box an enclosure as certified (the Taylor form about a nearby point: rounding apart). An
/// analytic kind shares nothing: its jets are [`Patch::jet`]'s.
#[derive(Clone, Debug)]
pub struct Near<'s, const N: usize> {
    patch: Patch<'s>,
    expansion: Option<Expansion<'s, 3, N>>,
}

impl Near<'_, 2> {
    /// The jet over `u x v`, as [`Patch::jet`] encloses it.
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let Some(e) = &self.expansion else {
            return self.patch.jet(u, v);
        };
        let j = match e.partials_over([u, v]) {
            Ok(j) => jet_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

impl Near<'_, 1> {
    /// The point and first partials over `u x v`, as [`Patch::jet1`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let Some(e) = &self.expansion else {
            return self.patch.jet1(u, v);
        };
        let j = match e.partials_over([u, v]) {
            Ok(j) => jet1_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet1(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

fn nurbs_jet(n: &NurbsSurface<3>, span: [usize; 2], u: Ivl, v: Ivl) -> Option<Jet> {
    jet_of(
        &n.partials_over_piece::<2>(span, [u, v], About::Middle)
            .ok()?,
    )
}

fn jet_of(j: &SurfaceJet<[Ivl; 3], 2>) -> Option<Jet> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
        suu: g(2, 0)?,
        suv: g(1, 1)?,
        svv: g(0, 2)?,
    })
}

fn nurbs_jet1(n: &NurbsSurface<3>, span: [usize; 2], u: Ivl, v: Ivl) -> Option<Jet1> {
    jet1_of(
        &n.partials_over_piece::<1>(span, [u, v], About::Middle)
            .ok()?,
    )
}

fn jet1_of(j: &SurfaceJet<[Ivl; 3], 1>) -> Option<Jet1> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet1 {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
    })
}

/// A procedural surface's point and partials to order 2 over `u x v`: its definition read
/// in a dual of a dual of intervals ([`D1::seed2`]) with the formulas of the arc that holds
/// `near`, as the offset's fold check reads a base. The definition is the surface (the
/// `procedural` module docs), so the enclosure is of the surface itself, not of its net.
fn procedural_jet(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet {
    let [du, dv] = D1::seed2(u, v);
    let s = placed_jet(p, u, v, |g, axis| {
        // the generator's point with its first and second derivatives along its axis
        let [g0, g1, g2] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let lift = |x: Ivl, y: Ivl| D1 {
            v: x,
            du: if on_u { y } else { zero },
            dv: if on_u { zero } else { y },
        };
        let d = |a: Ivl, b: Ivl, c: Ivl| {
            let z = D1::lift(0.0);
            D1 {
                v: lift(a, b),
                du: if on_u { lift(b, c) } else { z },
                dv: if on_u { z } else { lift(b, c) },
            }
        };
        let g = Point3::new(
            d(g0.x, g1.x, g2.x),
            d(g0.y, g1.y, g2.y),
            d(g0.z, g1.z, g2.z),
        );
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<D1<Ivl>>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet {
        p: pick(|x| x.v.v),
        su: pick(|x| x.v.du),
        sv: pick(|x| x.v.dv),
        suu: pick(|x| x.du.du),
        suv: pick(|x| x.du.dv),
        svv: pick(|x| x.dv.dv),
    }
}

/// [`procedural_jet`]'s point and first partials, read in a dual of intervals.
fn procedural_jet1(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet1 {
    let (du, dv) = (D1::u(u), D1::v(v));
    let s = placed_jet(p, u, v, |g, axis| {
        let [g0, g1, _] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let d = |a: Ivl, b: Ivl| D1 {
            v: a,
            du: if on_u { b } else { zero },
            dv: if on_u { zero } else { b },
        };
        let g = Point3::new(d(g0.x, g1.x), d(g0.y, g1.y), d(g0.z, g1.z));
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<Ivl>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet1 {
        p: pick(|x| x.v),
        su: pick(|x| x.du),
        sv: pick(|x| x.dv),
    }
}

/// A procedural surface with a NURBS generator, read through its placing formula
/// ([`Procedural::placed`]) with the generator's point and derivatives `place` is handed
/// (row PF1739). The definition's own evaluation carries the partials through the NURBS
/// basis, where each term's width is the basis function's times the control point's size:
/// a twisted sweep's r 30 rim arc came out 80 times wider than its derivative's change over
/// the box, and its normal's length held zero. Here each derivative is the tighter of that
/// basis form and the centred form `C^(k)(m) + C^(k+1)(t) (t - m)` about the middle `m` (the
/// mean value theorem, on one smooth piece), as [`NurbsCurve::point_over`] already meets its
/// point. `None` (the caller evaluates the definition) for a line or conic generator, which
/// is closed form, a kind with no placing formula, and a box over an inside knot.
///
/// [`NurbsCurve::point_over`]: scx_nurbs::NurbsCurve::point_over
fn placed_jet<T>(
    p: &Procedural,
    u: Ivl,
    v: Ivl,
    place: impl FnOnce([Vec3<Ivl>; 3], ParamAxis) -> Option<Point3<T>>,
) -> Option<Point3<T>> {
    let (Generator::Nurbs(n), axis) = p.generator_along()? else {
        return None;
    };
    let t = if axis == ParamAxis::U { u } else { v };
    let (lo, hi) = (t.lo, t.hi);
    if !(lo <= hi && lo.is_finite() && hi.is_finite())
        || n.knots().iter().any(|&k| lo < k && k < hi)
    {
        return None;
    }
    let (g, [g1, g2, g3]) = n.jet_over::<Ivl, 3>(t, Approach::Above);
    let m = 0.5 * (lo + hi);
    let (_, [m1, m2, _]) = n.jet_over::<Ivl, 3>(Ivl::from(m), Approach::Above);
    let dt = t - Ivl::from(m);
    let meet = |wide: [Ivl; 3], mid: [Ivl; 3], next: [Ivl; 3]| {
        Vec3::from_array(core::array::from_fn(|i| {
            let (w, c) = (at3(wide, i), at3(mid, i) + at3(next, i) * dt);
            if c.lo <= w.hi && c.hi >= w.lo {
                Ivl::new(w.lo.max(c.lo), w.hi.min(c.hi))
            } else {
                w
            }
        }))
    };
    let jets = [Vec3::from_array(g), meet(g1, m1, g2), meet(g2, m2, g3)];
    place(jets, axis)
}

fn at3(x: [Ivl; 3], i: usize) -> Ivl {
    x.get(i).copied().unwrap_or_else(Ivl::whole)
}

fn analytic_jet1(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet1> {
    let (ju, jv) = (Grad::var(u, 0), Grad::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Grad) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet1 {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
    })
}

fn analytic_jet(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet> {
    let (ju, jv) = (Jet2::var(u, 0), Jet2::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Jet2) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
        suu: pick(|j| j.uu),
        suv: pick(|j| j.uv),
        svv: pick(|j| j.vv),
    })
}

fn analytic_jet4(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<SurfaceJet<[Ivl; 3], 4>> {
    let (ju, jv) = (BoxJet::<5>::variable(u, 0), BoxJet::<5>::variable(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    Some(BoxJet::partials(&[p.x, p.y, p.z]))
}

/// A value with its partials in `u` and `v` to order 2, each an interval enclosure over the
/// same box: the ring the analytic kinds' formulas are evaluated in. A quotient by a value
/// that may be 0 is the whole line (as [`Ivl`]'s), so the jet is then not finite.
#[derive(Clone, Copy, Debug)]
struct Jet2 {
    f: Ivl,
    u: Ivl,
    v: Ivl,
    uu: Ivl,
    uv: Ivl,
    vv: Ivl,
}

const Z: Ivl = Ivl::new(0.0, 0.0);

impl Jet2 {
    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (du, dv) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self {
            f: x,
            u: du,
            v: dv,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }

    /// `1 / self`, by the chain rule on `1/x`: `r' = -x' r^2`, `r'' = 2 x'x' r^3 - x'' r^2`.
    fn recip(self) -> Self {
        let r = Ivl::from(1.0) / self.f;
        let r2 = r * r;
        let r3 = r2 * r;
        let two = Ivl::from(2.0);
        Self {
            f: r,
            u: Z - self.u * r2,
            v: Z - self.v * r2,
            uu: two * self.u * self.u * r3 - self.uu * r2,
            uv: two * self.u * self.v * r3 - self.uv * r2,
            vv: two * self.v * self.v * r3 - self.vv * r2,
        }
    }
}

impl Add for Jet2 {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
            uu: self.uu + b.uu,
            uv: self.uv + b.uv,
            vv: self.vv + b.vv,
        }
    }
}

impl Sub for Jet2 {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
            uu: self.uu - b.uu,
            uv: self.uv - b.uv,
            vv: self.vv - b.vv,
        }
    }
}

impl Mul for Jet2 {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let (a, c) = (self, b);
        // Twice a product by a sum, not a second product: one rounding, not four.
        let (uu, vv) = (a.u * c.u, a.v * c.v);
        Self {
            f: a.f * c.f,
            u: a.u * c.f + a.f * c.u,
            v: a.v * c.f + a.f * c.v,
            uu: a.uu * c.f + (uu + uu) + a.f * c.uu,
            uv: a.uv * c.f + a.u * c.v + a.v * c.u + a.f * c.uv,
            vv: a.vv * c.f + (vv + vv) + a.f * c.vv,
        }
    }
}

impl Div for Jet2 {
    type Output = Self;
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient of jets is the product with the reciprocal's jet"
    )]
    fn div(self, b: Self) -> Self {
        self * b.recip()
    }
}

impl Ring for Jet2 {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }
}

/// A value with its first partials in `u` and `v`, each an interval enclosure over the same
/// box: [`Jet2`] without the second order.
#[derive(Clone, Copy, Debug)]
struct Grad {
    f: Ivl,
    u: Ivl,
    v: Ivl,
}

impl Grad {
    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (u, v) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self { f: x, u, v }
    }
}

impl Add for Grad {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
        }
    }
}

impl Sub for Grad {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
        }
    }
}

impl Mul for Grad {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            f: self.f * b.f,
            u: self.u * b.f + self.f * b.u,
            v: self.v * b.f + self.f * b.v,
        }
    }
}

impl Div for Grad {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        // (a / b)' = (a' - q b') / b, with q = a / b.
        let q = self.f / b.f;
        Self {
            f: q,
            u: (self.u - q * b.u) / b.f,
            v: (self.v - q * b.v) / b.f,
        }
    }
}

impl Ring for Grad {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::{Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    fn frame() -> Frame {
        Frame::new(
            Point3::new(0.5, -0.25, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The jet over a box holds the surface's own jet at points in it, and the point jet
    /// is narrow; the first-order jet too; for a sphere, a torus and their NURBS forms.
    #[test]
    fn jets_hold_the_surface_partials() {
        let r = Length::from_mm(2.0);
        let sphere = Surface::Sphere(Sphere::new(frame(), r, Sense::Forward).unwrap());
        let torus = Surface::Torus(
            Torus::new(
                frame(),
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let ex = Extent2d::from_bounds(0.3, 0.2, 0.9, 0.7).unwrap();
        let nurbs = |s: &Surface| Surface::Nurbs(std::sync::Arc::new(s.to_nurbs(&ex).unwrap()));
        for s in [sphere.clone(), nurbs(&sphere), torus.clone(), nurbs(&torus)] {
            let piece = Extent2d::from_bounds(0.4, 0.3, 0.5, 0.4).unwrap();
            let patch = Patch::new(&s, &piece).unwrap();
            let over = patch.jet(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            let first = patch.jet1(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            for (u, v) in [(0.4, 0.3), (0.45, 0.37), (0.5, 0.4)] {
                // The piece's own arcs: from below at its upper ends (the sphere's and torus's
                // quarter arcs join at 0.5, where the second partials jump).
                let side = |x: f64, hi: f64| {
                    if x == hi {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let truth = s.jet::<2>(Point2::new(u, v), [side(u, 0.5), side(v, 0.4)]);
                let at = patch.jet_at(u, v).unwrap();
                let holds = |b: Vec3<Ivl>, t: Vec3, slack: f64| {
                    let h = |i: Ivl, x: f64| i.lo - slack <= x && x <= i.hi + slack;
                    h(b.x, t.x) && h(b.y, t.y) && h(b.z, t.z)
                };
                let get = |i, j| truth.get(i, j).unwrap();
                let pairs = [
                    (over.p, at.p, get(0, 0)),
                    (over.su, at.su, get(1, 0)),
                    (over.sv, at.sv, get(0, 1)),
                    (over.suu, at.suu, get(2, 0)),
                    (over.suv, at.suv, get(1, 1)),
                    (over.svv, at.svv, get(0, 2)),
                    (first.p, at.p, get(0, 0)),
                    (first.su, at.su, get(1, 0)),
                    (first.sv, at.sv, get(0, 1)),
                ];
                for (k, (b, a, t)) in pairs.into_iter().enumerate() {
                    assert!(holds(b, t, 1e-9), "{k} {s:?} {b:?} {t:?}");
                    assert!(holds(a, t, 1e-9), "{k} {a:?} {t:?}");
                }
            }
        }
    }
}
