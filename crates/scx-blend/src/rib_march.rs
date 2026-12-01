// Written for solidcorex. Apache-2.0.
//! A rib traced from one rail end to the other (row `BL7r`, research 80 `BL7r as built`).
//!
//! The pin cuts a round by its end face, where the closed forms and its general
//! intersector decline, by marching the two surfaces' intersection from the rib's start
//! point to its end point (its two-point surface intersection). This is that march in
//! scx's terms: a predictor along `n_A x n_B`, a Newton corrector onto both surfaces in the
//! plane across the step, and the step halved until the chord's middle stays within the
//! tolerance of both surfaces and the tangent turns by less than [`TURN`]. It answers only
//! where the certified cut (closed form, then [`scx_ssi::general::intersect`]) does not,
//! and its rib is sampled, not proved: the caller records it as owed its certificate (the
//! march's enclosure of each span, the step that lands on this path).
//!
//! The march keeps no box of its own beyond the surfaces' bounded domains: a concave
//! round's cut can leave the end face's box (row `BL7q`), and the rail ends fix which
//! piece is meant. It refuses where the surfaces are tangent along the way (no direction),
//! where the corrector does not converge on a step as short as the tolerance, and where it
//! runs past [`LONG`] times the chord without reaching the far end (another piece).

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

/// The largest turn of the tangent over one step, in radians.
const TURN: f64 = 0.1;

/// How many chords long the march may run before it is taken to be on another piece.
const LONG: f64 = 8.0;

/// The most steps one march takes.
const STEPS: u64 = 20_000;

/// Why a march gave no rib.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Miss {
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
    /// No rib between the ends: the caller keeps its own refusal.
    Declined,
}

impl From<Exhausted> for Miss {
    fn from(x: Exhausted) -> Self {
        Self::Exhausted(x)
    }
}

impl From<Stopped> for Miss {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// A marched rib: a polyline through points on both surfaces, its pcurves on the same
/// parameter (chord length), and the largest gap the march sampled.
#[derive(Debug, Clone)]
pub(crate) struct Marched {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on: [Curve2; 2],
    /// The largest sampled distance of the polyline from either surface, in mm.
    pub(crate) gap: f64,
}

/// A point of both surfaces: its parameters on each and its place.
#[derive(Debug, Clone, Copy)]
struct State {
    uv: [Point2; 2],
    p: Point3,
}

/// One surface's point and first partials.
#[derive(Debug, Clone, Copy)]
struct Eval {
    p: Point3,
    su: Vec3,
    sv: Vec3,
}

/// The pair being marched.
struct Pair<'a> {
    s: [&'a Surface; 2],
    /// Bounded domains the march stays inside, with `slack` in parameter.
    dom: [Option<Extent2d>; 2],
    tol: f64,
}

impl Pair<'_> {
    fn eval(&self, k: usize, uv: Point2) -> Option<Eval> {
        let s = self.s.get(k)?;
        let j = s.jet::<1>(uv, [Approach::Above; 2]);
        let e = Eval {
            p: j.point().to_point(),
            su: j.get(1, 0)?,
            sv: j.get(0, 1)?,
        };
        (e.p.is_finite() && e.su.is_finite() && e.sv.is_finite()).then_some(e)
    }

    fn inside(&self, k: usize, uv: Point2) -> bool {
        let Some(Some(d)) = self.dom.get(k) else {
            return true;
        };
        let su = 1e-6 * (d.x_max() - d.x_min());
        let sv = 1e-6 * (d.y_max() - d.y_min());
        uv.x >= d.x_min() - su
            && uv.x <= d.x_max() + su
            && uv.y >= d.y_min() - sv
            && uv.y <= d.y_max() + sv
    }

    fn state(&self, uv: [Point2; 2]) -> Option<State> {
        let [a, b] = [self.eval(0, uv[0])?, self.eval(1, uv[1])?];
        Some(State {
            uv,
            p: a.p.midpoint(b.p),
        })
    }

    /// The point of both surfaces nearest `guess` in the plane through `q` across `t`, by
    /// Newton's method on `A(uv_a) = B(uv_b)`, `(A - q) . t = 0`.
    fn correct(&self, guess: [Point2; 2], q: Point3, t: Vec3) -> Option<State> {
        let mut x = [guess[0].x, guess[0].y, guess[1].x, guess[1].y];
        for _ in 0..24 {
            let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
            let (a, b) = (self.eval(0, uv[0])?, self.eval(1, uv[1])?);
            let d = a.p - b.p;
            let rhs = [-d.x, -d.y, -d.z, -(a.p - q).dot(t)];
            let m = [
                [a.su.x, a.sv.x, -b.su.x, -b.sv.x],
                [a.su.y, a.sv.y, -b.su.y, -b.sv.y],
                [a.su.z, a.sv.z, -b.su.z, -b.sv.z],
                [a.su.dot(t), a.sv.dot(t), 0.0, 0.0],
            ];
            let dx = solve4(m, rhs)?;
            for (xi, di) in x.iter_mut().zip(dx) {
                *xi += di;
            }
            let moved = (a.su * dx[0] + a.sv * dx[1]).length();
            if moved <= 1e-4 * self.tol && d.length() <= 1e-3 * self.tol {
                let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
                let st = self.state(uv)?;
                let (a, b) = (self.eval(0, uv[0])?, self.eval(1, uv[1])?);
                let ok = (a.p - b.p).length() <= 1e-2 * self.tol
                    && self.inside(0, uv[0])
                    && self.inside(1, uv[1]);
                return ok.then_some(st);
            }
        }
        None
    }

    /// The parameters' rates along `t` on surface `k` at `uv` (least squares).
    fn rates(&self, k: usize, uv: Point2, t: Vec3) -> Option<Point2> {
        let e = self.eval(k, uv)?;
        let (g11, g12, g22) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
        let det = g11 * g22 - g12 * g12;
        if det.is_nan() || det.abs() <= 0.0 {
            return None;
        }
        let (r1, r2) = (e.su.dot(t), e.sv.dot(t));
        Some(Point2::new(
            (g22 * r1 - g12 * r2) / det,
            (g11 * r2 - g12 * r1) / det,
        ))
    }

    /// The unit tangent at `st`, along `along`'s side; `None` where the surfaces touch.
    fn tangent(&self, st: &State, along: Vec3) -> Option<Vec3> {
        let a = self.eval(0, st.uv[0])?;
        let b = self.eval(1, st.uv[1])?;
        let (na, nb) = (a.su.cross(a.sv), b.su.cross(b.sv));
        let (la, lb) = (na.length(), nb.length());
        if !(la > 0.0 && lb > 0.0) {
            return None;
        }
        let d = na.cross(nb) * (1.0 / (la * lb));
        let len = d.length();
        // Under a thousandth of a radian between the normals: tangent surfaces.
        if len.is_nan() || len <= 1e-3 {
            return None;
        }
        let d = d * (1.0 / len);
        Some(if d.dot(along) < 0.0 { d * -1.0 } else { d })
    }

    /// Whether the chord from `s0` to `s1` stays within the tolerance of both surfaces at
    /// its middle, returning that distance.
    fn chord_ok(&self, s0: &State, s1: &State, t: Vec3) -> Option<f64> {
        let mid = s0.p.midpoint(s1.p);
        let guess = [s0.uv[0].midpoint(s1.uv[0]), s0.uv[1].midpoint(s1.uv[1])];
        let c = s1.p - s0.p;
        let across = if c.length() > 0.0 { c } else { t };
        let m = self.correct(guess, mid, across)?;
        let dev = (m.p - mid).length();
        (dev <= self.tol).then_some(dev)
    }
}

/// The rib of `a` and `b` from `ends[0]` to `ends[1]`, each given with its parameters on
/// `a` then `b`. `dom` bounds the parameters on each surface (`None`: unbounded); `tol` is
/// the most the polyline may stand from either surface; `reach` is how far a corrected end
/// may stand from its given point. Where `touch`, the surfaces touch at `ends[1]` (a turn
/// mitre's end on the shared support, where both rounds are tangent to it): that end is
/// taken as given, and the march lands on it by a chord that stays on both.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as the budget and `stop` say; else
/// [`Miss::Declined`] where it finds no rib between the ends (see the module docs).
#[allow(clippy::too_many_arguments)]
pub(crate) fn between(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    touch: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return Err(Miss::Declined);
    }
    let start = pair.state(uv0).ok_or(Miss::Declined)?;
    let t0 = pair.tangent(&start, chord).ok_or(Miss::Declined)?;
    let first = pair.correct(uv0, p0, t0).ok_or(Miss::Declined)?;
    let fin = pair.state(uv1).ok_or(Miss::Declined)?;
    // a touching end has no direction of its own: it is the point on both as given
    let last = if touch {
        fin
    } else {
        let t1 = pair.tangent(&fin, chord).ok_or(Miss::Declined)?;
        pair.correct(uv1, p1, t1).ok_or(Miss::Declined)?
    };
    if !((first.p - p0).length() <= reach && (last.p - p1).length() <= reach) {
        return Err(Miss::Declined);
    }
    let hmax = len / 8.0;
    let mut h = len / 32.0;
    let mut cur = first;
    let mut t = pair.tangent(&cur, chord).ok_or(Miss::Declined)?;
    let mut states = vec![cur];
    let mut gap: f64 = 0.0;
    let mut run = 0.0;
    loop {
        budget.charge(1)?;
        stop.check()?;
        if states.len() as u64 > STEPS || run > LONG * len {
            return Err(Miss::Declined);
        }
        let to_end = last.p - cur.p;
        if touch && to_end.length() <= 1.5 * h && to_end.dot(t) > 0.0 {
            if let Some(dev) = pair.chord_ok(&cur, &last, t) {
                gap = gap.max(dev);
                states.push(last);
                break;
            }
        } else if to_end.length() <= 1.5 * h && to_end.dot(t) > 0.0 {
            let tl = pair.tangent(&last, t).ok_or(Miss::Declined)?;
            let d = to_end.length();
            let landed = (|| {
                let ra = pair.rates(0, cur.uv[0], t)?;
                let rb = pair.rates(1, cur.uv[1], t)?;
                let guess = [
                    Point2::new(cur.uv[0].x + ra.x * d, cur.uv[0].y + ra.y * d),
                    Point2::new(cur.uv[1].x + rb.x * d, cur.uv[1].y + rb.y * d),
                ];
                let st = pair.correct(guess, last.p, tl)?;
                ((st.p - last.p).length() <= tol).then_some(st)
            })();
            if t.dot(tl) > fmath::cos(TURN)
                && let Some(end) = landed
                && let Some(dev) = pair.chord_ok(&cur, &end, t)
            {
                gap = gap.max(dev);
                states.push(end);
                break;
            }
        }
        let next = (|| {
            let ra = pair.rates(0, cur.uv[0], t)?;
            let rb = pair.rates(1, cur.uv[1], t)?;
            let guess = [
                Point2::new(cur.uv[0].x + ra.x * h, cur.uv[0].y + ra.y * h),
                Point2::new(cur.uv[1].x + rb.x * h, cur.uv[1].y + rb.y * h),
            ];
            let st = pair.correct(guess, cur.p + t * h, t)?;
            let tn = pair.tangent(&st, t)?;
            let step = (st.p - cur.p).length();
            if !(t.dot(tn) > fmath::cos(TURN) && step <= 2.0 * h && step > 0.25 * h) {
                return None;
            }
            let dev = pair.chord_ok(&cur, &st, t)?;
            Some((st, tn, dev))
        })();
        if let Some((st, tn, dev)) = next {
            gap = gap.max(dev);
            run += (st.p - cur.p).length();
            states.push(st);
            cur = st;
            t = tn;
            h = (h * 1.5).min(hmax);
        } else if touch
            && to_end.dot(t) > 0.0
            && to_end.length() <= hmax
            && let Some(dev) = pair.chord_ok(&cur, &last, t)
        {
            // the surfaces turn tangent toward a touching end, and no step finds its
            // direction: the chord to the end lands where it stays on both
            gap = gap.max(dev);
            states.push(last);
            break;
        } else {
            h *= 0.5;
            if h.is_nan() || h <= tol {
                return Err(Miss::Declined);
            }
        }
    }
    polyline(&states, gap).ok_or(Miss::Declined)
}

/// The degree-1 curve through the states' points, on chord length, and its pcurves.
fn polyline(states: &[State], gap: f64) -> Option<Marched> {
    let mut s = Vec::with_capacity(states.len());
    let mut acc = 0.0;
    let mut prev: Option<Point3> = None;
    for st in states {
        if let Some(q) = prev {
            acc += (st.p - q).length();
        }
        s.push(acc);
        prev = Some(st.p);
    }
    let mut knots = Vec::with_capacity(s.len() + 2);
    knots.push(*s.first()?);
    knots.extend(&s);
    knots.push(*s.last()?);
    let k = KnotVector::new(1, knots).ok()?;
    let p3: Vec<[f64; 3]> = states.iter().map(|st| [st.p.x, st.p.y, st.p.z]).collect();
    let on = |i: usize| -> Option<Curve2> {
        let pts: Vec<[f64; 2]> = states
            .iter()
            .map(|st| st.uv.get(i).map(|uv| [uv.x, uv.y]))
            .collect::<Option<_>>()?;
        let c = NurbsCurve::new(k.clone(), pts, None).ok()?;
        Some(Curve2::Nurbs(Arc::new(c)))
    };
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k.clone(), p3, None).ok()?));
    Some(Marched {
        curve,
        over: Extent1d::new(*s.first()?, *s.last()?)?,
        on: [on(0)?, on(1)?],
        gap,
    })
}

/// `m x = r` by Cramer's rule; `None` when `m` is singular to its rounding.
fn solve4(m: [[f64; 4]; 4], r: [f64; 4]) -> Option<[f64; 4]> {
    let d = det4(m);
    let scale = m.iter().flatten().fold(0.0_f64, |acc, x| acc.max(x.abs()));
    if d.is_nan() || d.abs() <= 1e-12 * fmath::powi(scale, 4) {
        return None;
    }
    let mut x = [0.0; 4];
    for (c, xc) in x.iter_mut().enumerate() {
        let mut mc = m;
        for (row, ri) in mc.iter_mut().zip(r) {
            if let Some(v) = row.get_mut(c) {
                *v = ri;
            }
        }
        *xc = det4(mc) / d;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The determinant of `m`, by its 2 x 2 minors.
fn det4(m: [[f64; 4]; 4]) -> f64 {
    let [
        [a0, a1, a2, a3],
        [b0, b1, b2, b3],
        [c0, c1, c2, c3],
        [d0, d1, d2, d3],
    ] = m;
    let s = [
        a0 * b1 - a1 * b0,
        a0 * b2 - a2 * b0,
        a0 * b3 - a3 * b0,
        a1 * b2 - a2 * b1,
        a1 * b3 - a3 * b1,
        a2 * b3 - a3 * b2,
    ];
    let c = [
        c0 * d1 - c1 * d0,
        c0 * d2 - c2 * d0,
        c0 * d3 - c3 * d0,
        c1 * d2 - c2 * d1,
        c1 * d3 - c3 * d1,
        c2 * d3 - c3 * d2,
    ];
    let [s0, s1, s2, s3, s4, s5] = s;
    let [k0, k1, k2, k3, k4, k5] = c;
    s0 * k5 - s1 * k4 + s2 * k3 + s3 * k2 - s4 * k1 + s5 * k0
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane};

    const TOL: f64 = 5e-7;

    fn cylinder(r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn plane(origin: Point3, z: Vec3) -> Surface {
        let x = if z.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Surface::Plane(Plane::new(Frame::new(origin, z, x).unwrap()))
    }

    fn feet(a: &Surface, b: &Surface, p: Point3) -> (Point3, [Point2; 2]) {
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let on = |s: &Surface, budget: &mut Budget| {
            s.invert(p, None, None, budget, &stop)
                .unwrap()
                .into_foot()
                .at
        };
        let ua = on(a, &mut budget);
        let ub = on(b, &mut budget);
        (p, [ua, ub])
    }

    /// The tilted plane `z = y / 2` cuts the cylinder `x^2 + y^2 = 4` in an ellipse: the
    /// march from the point at -60 degrees to the one at 60 runs through `x > 0`, every
    /// vertex and every chord's middle on both surfaces within the tolerance, its pcurves
    /// on the vertices' parameters, its ends the given points.
    #[test]
    fn tilted_plane_across_a_cylinder_marches_the_ellipse_arc() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -0.5, 1.0));
        let at = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            Point3::new(2.0 * c, 2.0 * s, s)
        };
        let ends = [feet(&a, &b, at(-60.0)), feet(&a, &b, at(60.0))];
        let mut budget = Budget::new(1_000_000);
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            false,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let pts = c.points();
        assert!(pts.len() > 8);
        let on_both = |q: Point3| {
            let r = (q.x * q.x + q.y * q.y).sqrt();
            ((r - 2.0).abs(), (q.z - 0.5 * q.y).abs() / 1.25_f64.sqrt())
        };
        for w in pts.windows(2) {
            let [p, q] = [w[0], w[1]].map(|v| Point3::new(v[0], v[1], v[2]));
            let (dr, dz) = on_both(p);
            assert!(dr <= 1e-9 && dz <= 1e-9, "vertex off: {dr:e} {dz:e}");
            let (dr, dz) = on_both(p.midpoint(q));
            assert!(dr <= TOL && dz <= TOL, "chord off: {dr:e} {dz:e}");
            assert!(p.x > 0.0, "the arc through x > 0");
        }
        let first = pts.first().unwrap();
        let last = pts.last().unwrap();
        assert!((Point3::new(first[0], first[1], first[2]) - at(-60.0)).length() <= 1e-9);
        assert!((Point3::new(last[0], last[1], last[2]) - at(60.0)).length() <= 1e-9);
        assert!(m.gap <= TOL);
        // The pcurve on the cylinder reads the curve's own points.
        let Curve2::Nurbs(pa) = &m.on[0] else {
            panic!("a polyline")
        };
        for (uv, p) in pa.points().iter().zip(pts) {
            let q = a.point(Point2::new(uv[0], uv[1]));
            assert!((q - Point3::new(p[0], p[1], p[2])).length() <= 1e-9);
        }
    }

    /// A plane tangent to the cylinder along a ruling has no direction to march: declined,
    /// not traced.
    #[test]
    fn a_tangent_plane_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(2.0, 0.0, 3.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            false,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// A far end a unit off the cut (the plane across the axis meets the cylinder in one
    /// circle; the end is above it): its corrected place is past `reach`, so no rib.
    #[test]
    fn an_end_off_the_cut_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(0.0, 2.0, 1.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            false,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// Two cylinders of radius 2 standing on the plane `z = 0`, their axes along `x` and
    /// `y` at height 2, the turn mitre of two rounds on one support: they meet in the
    /// ellipses on the planes `y = x` and `y = -x`, and touch, tangent, at the origin where
    /// both meet the support. The march from the top of the `y = x` ellipse lands on the
    /// origin only as a touching end, every vertex on both cylinders and on `y = x`, every
    /// chord's middle within the tolerance; as an ordinary end it is declined.
    #[test]
    fn a_mitre_lands_on_its_touching_end() {
        let frame = |z: Vec3, x: Vec3| Frame::new(Point3::new(0.0, 0.0, 2.0), z, x).unwrap();
        let along = |z: Vec3, x: Vec3| {
            Surface::Cylinder(
                Cylinder::new(frame(z, x), Length::from_mm(2.0), Sense::Forward).unwrap(),
            )
        };
        let a = along(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let b = along(Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 2.0, 2.0)),
            feet(&a, &b, Point3::new(0.0, 0.0, 0.0)),
        ];
        let run = |touch: bool| {
            between(
                &a,
                &b,
                [None, None],
                ends,
                TOL,
                1e-6,
                touch,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
        };
        assert_eq!(run(false).err(), Some(Miss::Declined));
        let m = run(true).unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let pts: Vec<Point3> = c
            .points()
            .iter()
            .map(|v| Point3::new(v[0], v[1], v[2]))
            .collect();
        assert!(pts.len() > 8);
        let off = |q: Point3| {
            let da = (fmath::hypot(q.y, q.z - 2.0) - 2.0).abs();
            let db = (fmath::hypot(q.x, q.z - 2.0) - 2.0).abs();
            da.max(db)
        };
        for w in pts.windows(2) {
            let (p, q) = (w[0], w[1]);
            assert!(off(p) <= 1e-9, "vertex off: {:e}", off(p));
            assert!((p.x - p.y).abs() <= 1e-9, "off the plane y = x");
            assert!(
                off(p.midpoint(q)) <= TOL,
                "chord off: {:e}",
                off(p.midpoint(q))
            );
        }
        assert!((pts[0] - Point3::new(2.0, 2.0, 2.0)).length() <= 1e-9);
        let last = pts[pts.len() - 1];
        assert!(
            (last - Point3::ORIGIN).length() <= 1e-9,
            "lands on the origin"
        );
        assert!(m.gap <= TOL);
    }
}
