// Written for solidcorex. Apache-2.0.
//! Test 14 (and test 13 on a plane) for exact conics, issue #743. Only the
//! part in use counts. All polynomial operations below are exact on the
//! stored doubles, including the cut at an edge end inside a knot span.

use scx_curve::{Circle, Curve, Ellipse, Ellipse2, ShapeTest, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion as E;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;

use crate::{CheckError, ShapeOpen};

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Radius {
    Clear,
    Below { at: f64, value: f64 },
    Open(ShapeOpen),
}

pub(super) fn open() -> Radius {
    Radius::Open(ShapeOpen::Test {
        test: ShapeTest::Radius,
        why: Undecided::AtThreshold,
    })
}

fn square(x: &E) -> E {
    x.mul(x)
}
fn cube(x: &E) -> E {
    square(x).mul(x)
}

fn vector(v: Vec3) -> Vector {
    [v.x, v.y, v.z].map(E::of)
}

fn lift(frame: &Frame, [u, v]: [f64; 2]) -> Vector {
    let (x, y) = (frame.x(), frame.y());
    let map = |a, b| E::of(a).mul(&E::of(u)).add(&E::of(b).mul(&E::of(v)));
    [map(x.x, y.x), map(x.y, y.y), map(x.z, y.z)]
}

pub(crate) fn ellipse(e: &Ellipse, over: Extent1d, zone: f64) -> Radius {
    let u = scale(&vector(*e.frame().x()), &E::of(e.semi_x().mm()));
    let v = scale(
        &vector(*e.frame().y()),
        &E::of(e.semi_y().mm() * e.sense().sign()),
    );
    axes(&u, &v, over, zone)
}

pub(crate) fn on_plane(e: &Ellipse2, plane: &Frame, over: Extent1d, zone: f64) -> Radius {
    let (x, y) = (e.frame().x(), e.frame().y());
    let u = scale(&lift(plane, [x.x, x.y]), &E::of(e.semi_x().mm()));
    let v = scale(
        &lift(plane, [y.x, y.y]),
        &E::of(e.semi_y().mm() * e.sense().sign()),
    );
    axes(&u, &v, over, zone)
}

/// For U cos t + V sin t the squared speed is the quadratic form
/// of the stored axes on (-sin t, cos t), and radius² = speed^6 / det.
/// The smaller eigenvalue of the Gram matrix is (trace - sqrt(disc))/2.
/// Compare its cube with zone² det exactly, even if the frame's stored
/// axes are only approximately unit or perpendicular.
fn axes(u: &Vector, v: &Vector, over: Extent1d, zone: f64) -> Radius {
    let (xx, yy, xy) = (dot(u, u), dot(v, v), dot(u, v));
    // perf: the same comparison in intervals first (twice the smaller eigenvalue below)
    let [x2, y2, both] = [&xx, &yy, &xy].map(E::enclosure);
    let least = x2 + y2 - ((x2 - y2).square() + both.square() * Ivl::from(4.0)).sqrt();
    let turn = (x2 * y2 - both.square()) * Ivl::from(zone).square() * Ivl::from(8.0);
    if least.is_positive() && (least.square() * least).lo >= turn.hi {
        return Radius::Clear;
    }
    let det = xx.mul(&yy).sub(&square(&xy));
    if det.sign() <= 0 {
        return open();
    }
    let threshold = square(&E::of(zone)).mul(&det);
    let (a2, b2, offset) = if xx.sub(&yy).sign() >= 0 {
        (&xx, &yy, 0.0)
    } else {
        (&yy, &xx, 0.5)
    };
    let twice = xy.mul(&E::of(2.));
    let square_axes = xy.sign() == 0;
    let clears = if square_axes {
        cube(b2).sub(&threshold).sign() >= 0
    } else {
        let tr = xx.add(&yy);
        let disc = square(&xx.sub(&yy)).add(&square(&twice));
        let three = E::of(3.);
        let plain = tr
            .mul(&square(&tr).add(&three.mul(&disc)))
            .sub(&E::of(8.).mul(&threshold));
        let factor = three.mul(&square(&tr)).add(&disc);
        plain.sign() >= 0 && square(&plain).sub(&disc.mul(&square(&factor))).sign() >= 0
    };
    if clears {
        return Radius::Clear;
    }
    let (lo, hi) = (over.min(), over.max());
    let pi = core::f64::consts::PI;
    let turns = (lo / pi - offset).ceil() + offset;
    let at = (turns * pi).clamp(lo, hi);
    if lo <= 0.0 && hi >= 0.0 && cube(&yy).sub(&threshold).sign() < 0 {
        return Radius::Below {
            at: 0.,
            value: cube(&yy).quotient(&det).sqrt(),
        };
    }
    // A tip lies at no double but 0. The speed at the double beside it is at most this, exactly.
    if square_axes {
        let (s, c) = Ivl::from(at).sin_cos();
        let q = E::of(if offset == 0.0 { s } else { c }.mag());
        let most = cube(&b2.add(&a2.sub(b2).mul(&square(&q))));
        if most.sub(&threshold).sign() < 0 {
            return Radius::Below {
                at,
                value: most.quotient(&det).sqrt(),
            };
        }
    }
    // Enclose a clipped interval, including across the seam. For axes
    // slightly off square an axis tip is only a candidate witness.
    let radius = |t: Ivl| {
        let (s, c) = t.sin_cos();
        let q = if offset == 0.0 { s } else { c };
        let speed2 =
            b2.enclosure() + a2.sub(b2).enclosure() * q.square() - twice.enclosure() * s * c;
        speed2 * speed2.sqrt() / det.enclosure().sqrt()
    };
    if radius(Ivl::new(lo, hi)).lo >= zone {
        return Radius::Clear;
    }
    for t in [lo, hi, at] {
        let r = radius(Ivl::from(t));
        if r.hi < zone {
            return Radius::Below { at: t, value: r.hi };
        }
    }
    open()
}

type Vector = [E; 3];

fn scale(v: &Vector, k: &E) -> Vector {
    v.each_ref().map(|x| x.mul(k))
}
fn sub([a, b, c]: &Vector, [x, y, z]: &Vector) -> Vector {
    [a.sub(x), b.sub(y), c.sub(z)]
}
fn dot([a, b, c]: &Vector, [x, y, z]: &Vector) -> E {
    a.mul(x).add(&b.mul(y)).add(&c.mul(z))
}
fn cross([a, b, c]: &Vector, [x, y, z]: &Vector) -> Vector {
    [
        b.mul(z).sub(&c.mul(y)),
        c.mul(x).sub(&a.mul(z)),
        a.mul(y).sub(&b.mul(x)),
    ]
}

/// A Bernstein control with its positive weight. The numerator is first
/// H, later D = H'w - Hw'. Midpoint subdivision preserves D/w.
#[derive(Clone)]
struct Control {
    p: Vector,
    w: E,
}

impl Control {
    fn mid(&self, b: &Self) -> Self {
        let mean = |x: &E, y: &E| x.add(y).mul(&E::of(0.5));
        Self {
            p: [
                mean(&self.p[0], &b.p[0]),
                mean(&self.p[1], &b.p[1]),
                mean(&self.p[2], &b.p[2]),
            ],
            w: mean(&self.w, &b.w),
        }
    }
}

/// Blossom on the span [a,b] with adjacent knots l,r. The two outside
/// basis functions are (b-t)²/((b-l)(b-a)) and (t-a)²/((r-a)(b-a)).
/// Clear their common positive denominator, the same at all three controls.
fn piece(
    [p, q, r]: &[Control; 3],
    [left, a, b, right]: [f64; 4],
    lo: f64,
    hi: f64,
) -> [Control; 3] {
    let u = E::difference(b, left);
    let v = E::difference(right, a);
    let total = u.mul(&v).mul(&E::difference(b, a));
    let blossom = |s, t| {
        let x = E::difference(b, s).mul(&E::difference(b, t)).mul(&v);
        let z = E::difference(s, a).mul(&E::difference(t, a)).mul(&u);
        let y = total.sub(&x).sub(&z);
        let sum = |i: &E, j: &E, k: &E| x.mul(i).add(&y.mul(j)).add(&z.mul(k));
        Control {
            p: [
                sum(&p.p[0], &q.p[0], &r.p[0]),
                sum(&p.p[1], &q.p[1], &r.p[1]),
                sum(&p.p[2], &q.p[2], &r.p[2]),
            ],
            w: sum(&p.w, &q.w, &r.w),
        }
    };
    [blossom(lo, lo), blossom(lo, hi), blossom(hi, hi)]
}

/// D x D' = w K for a constant K. K != 0 and positive weights prove
/// regularity everywhere, including at the two ends. With V = D/w,
/// radius² = |V|^6 / |K|². No derivative in the original knot scale
/// or dehomogenisation of a rounded control point is needed.
fn velocity([p, q, r]: [Control; 3]) -> Option<([Control; 3], E)> {
    let leg = |a: &Control, b: &Control| sub(&scale(&b.p, &a.w), &scale(&a.p, &b.w));
    let k = scale(
        &sub(
            &scale(&cross(&q.p, &r.p), &p.w),
            &sub(
                &scale(&cross(&p.p, &r.p), &q.w),
                &scale(&cross(&p.p, &q.p), &r.w),
            ),
        ),
        &E::of(4.0),
    );
    let norm = dot(&k, &k);
    if norm.sign() == 0 {
        return None;
    }
    let d0 = scale(&leg(&p, &q), &E::of(2.0));
    let d1 = leg(&p, &r);
    let d2 = scale(&leg(&q, &r), &E::of(2.0));
    Some((
        [
            Control { p: d0, w: p.w },
            Control { p: d1, w: q.w },
            Control { p: d2, w: r.w },
        ],
        norm,
    ))
}

/// A sharp lower bound for the complete conic. This also decides equality
/// at a minimum inside a span, where subdivision alone need never finish.
///
/// Write dot for w d/dt and delta = w0 w2 - w1². Differentiating gives
/// V x Vdot = K, Vddot = -4 delta V. Thus L = |Vdot|² + 4 delta |V|²
/// is constant (evaluate at 0). For q = |V|² and k = |K|²,
/// k <= q (L - 4 delta q), so q >= 2k/(L + sqrt(L² - 16 delta k)).
/// Cube and compare with zone² k, isolating the radical before squaring.
fn clears_conic([a, b, c]: &[Control; 3], k: &E, z2: &E) -> bool {
    let delta = a.w.mul(&c.w).sub(&square(&b.w));
    let l = dot(&b.p, &b.p).sub(&dot(&a.p, &c.p)).mul(&E::of(4.0));
    let disc = square(&l).sub(&E::of(16.0).mul(&delta).mul(k));
    let three = E::of(3.0);
    let plain = E::of(8.0)
        .mul(&square(k))
        .sub(&z2.mul(&l).mul(&square(&l).add(&three.mul(&disc))));
    let factor = z2.mul(&three.mul(&square(&l)).add(&disc));
    plain.sign() >= 0 && square(&plain).sub(&disc.mul(&square(&factor))).sign() >= 0
}

/// D/w lies in the convex hull of `p_i/w_i`. A common lower bound on
/// all pairwise dot products bounds its squared norm from below.
fn span(
    d: [Control; 3],
    k: &E,
    z2: &E,
    lo: f64,
    hi: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Radius, CheckError> {
    let threshold = z2.mul(k);
    let whole = d.clone();
    let mut stack = vec![(d, lo, hi, 0)];
    let mut result = Radius::Clear;
    while let Some((controls, l, h, depth)) = stack.pop() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        if budget.charge(1).is_err() {
            return Ok(Radius::Open(ShapeOpen::Exhausted));
        }
        let [a, b, c] = &controls;
        for (pt, at) in [(a, l), (c, h)] {
            let n = cube(&dot(&pt.p, &pt.p));
            let w6 = square(&cube(&pt.w));
            if n.sub(&threshold.mul(&w6)).sign() < 0 {
                let value = n.quotient(&k.mul(&w6)).sqrt();
                return Ok(Radius::Below { at, value });
            }
        }
        let clears = |x: &Control, y: &Control| {
            let q = dot(&x.p, &y.p);
            q.sign() > 0 && cube(&q).sub(&threshold.mul(&cube(&x.w.mul(&y.w)))).sign() >= 0
        };
        if (clears(a, b) && clears(a, c) && clears(b, b) && clears(b, c))
            || (depth == 0 && clears_conic(&controls, k, z2))
        {
            continue;
        }
        let m = l.midpoint(h);
        if depth >= 64 || m == l || m == h {
            result = open();
            continue;
        }
        // a control belongs to the parameter it is reported at: halves only where `m` is the
        // exact middle, and else the span's own controls cut at `m`
        if E::difference(m, l).sub(&E::difference(h, m)).sign() == 0 {
            let left = a.mid(b);
            let right = b.mid(c);
            let centre = left.mid(&right);
            stack.push(([centre.clone(), right, c.clone()], m, h, depth + 1));
            stack.push(([a.clone(), left, centre], l, m, depth + 1));
        } else {
            let part = |from, to| piece(&whole, [lo, lo, hi, hi], from, to);
            stack.push((part(m, h), m, h, depth + 1));
            stack.push((part(l, m), l, m, depth + 1));
        }
    }
    Ok(result)
}

/// How often [`surely_clear`] halves a span before it leaves it to the exact proof.
const HALVINGS: u32 = 6;

/// Whether intervals already prove the span regular and its radius at least `zone`: `velocity` and
/// the hull test of [`span`] on enclosures. False says nothing.
///
/// perf: some 20 thousand instructions a span where the exact proof takes 1 to 24 million, which
/// is left to the spans near the limit.
fn surely_clear(
    controls: &[Control; 3],
    [left, a, b, right]: [f64; 4],
    [lo, hi]: [f64; 2],
    zone: f64,
) -> bool {
    let two = Ivl::from(2.0);
    let read = controls.each_ref().map(|c| {
        let [x, y, z] = c.p.each_ref().map(E::enclosure);
        (Vec3::new(x, y, z), c.w.enclosure())
    });
    // moved to the first control, exactly by a double, so that a place far out costs no width
    let (first, weight) = read[0];
    let origin = first.map(|x| Ivl::from(x.mid() / weight.mid()));
    let [p, q, r] = read.map(|(p, w)| (p - origin * w, w));
    let gap = Ivl::difference;
    let (u, v) = (gap(b, left), gap(right, a));
    let total = u * v * gap(b, a);
    let blossom = |s: f64, t: f64| {
        let x = gap(b, s) * gap(b, t) * v / total;
        let z = gap(s, a) * gap(t, a) * u / total;
        let y = Ivl::from(1.0) - x - z;
        (p.0 * x + q.0 * y + r.0 * z, p.1 * x + q.1 * y + r.1 * z)
    };
    let [p, q, r] = if (lo, hi) == (a, b) && (left, right) == (a, b) {
        [p, q, r]
    } else {
        [blossom(lo, lo), blossom(lo, hi), blossom(hi, hi)]
    };
    let k = (q.0.cross(r.0) * p.1 - p.0.cross(r.0) * q.1 + p.0.cross(q.0) * r.1).norm_squared()
        * Ivl::from(16.0);
    if !k.is_positive() || ![p.1, q.1, r.1].iter().all(|w| w.is_positive()) {
        return false;
    }
    let leg = |a: (Vec3<Ivl>, Ivl), b: (Vec3<Ivl>, Ivl)| b.0 * a.1 - a.0 * b.1;
    let limit = (Ivl::from(zone).square() * k).hi;
    let mut stack = vec![(
        [
            (leg(p, q) * two, p.1),
            (leg(p, r), q.1),
            (leg(q, r) * two, r.1),
        ],
        0,
    )];
    let mid = |a: (Vec3<Ivl>, Ivl), b: (Vec3<Ivl>, Ivl)| {
        let half = Ivl::from(0.5);
        ((a.0 + b.0) * half, (a.1 + b.1) * half)
    };
    while let Some(([a, b, c], depth)) = stack.pop() {
        let [x, y, z] = [a, b, c].map(|(d, w)| d / w);
        let clears = |q: Ivl| q.is_positive() && (q.square() * q).lo >= limit;
        // an end below the limit is a point of the curve: no halving clears it
        if !clears(x.norm_squared()) || !clears(z.norm_squared()) {
            return false;
        }
        if [y.norm_squared(), x.dot(y), x.dot(z), y.dot(z)]
            .into_iter()
            .all(clears)
        {
            continue;
        }
        if depth == HALVINGS {
            return false;
        }
        let (left, right) = (mid(a, b), mid(b, c));
        let centre = mid(left, right);
        stack.push(([a, left, centre], depth + 1));
        stack.push(([centre, right, c], depth + 1));
    }
    true
}

/// An active span: its ends, its knots and its homogeneous points and weights as stored
/// ([`controls`] lifts them, [`piece`] cuts them).
type Active<const N: usize> = ([f64; 2], [f64; 4], [[f64; N]; 3], [f64; 3]);

/// The controls of an active span, lifted into space.
fn controls<const N: usize>(
    points: [[f64; N]; 3],
    [p, q, r]: [f64; 3],
    lift: impl Fn([f64; N]) -> Vector,
) -> [Control; 3] {
    let [a, b, c] = points.map(lift);
    [(a, p), (b, q), (c, r)].map(|(p, w)| Control { p, w: E::of(w) })
}

/// Visit exactly the active spans in knot order. Skip the unused prefix
/// by binary search. Interior knots have multiplicity at most two.
/// Nothing is computed of a span here, so that the caller can pay first.
fn pieces<const N: usize>(
    curve: &NurbsCurve<N>,
    over: Extent1d,
) -> Option<impl Iterator<Item = Active<N>>> {
    let (points, weights) = (curve.weighted_points()?, curve.weights()?);
    if curve.degree() != 2 || over.min() < curve.domain().min() || over.max() > curve.domain().max()
    {
        return None;
    }
    let skip = curve
        .knots()
        .partition_point(|&t| t <= over.min())
        .saturating_sub(3);
    Some(
        curve
            .knots()
            .array_windows::<4>()
            .skip(1)
            .zip(points.array_windows::<3>())
            .zip(weights.array_windows::<3>())
            .skip(skip)
            .take_while(move |((k, _), _)| k[1] < over.max())
            .filter_map(move |((knots, points), weights)| {
                let [_, a, b, _] = *knots;
                let (lo, hi) = (a.max(over.min()), b.min(over.max()));
                if lo >= hi {
                    return None;
                }
                Some(([lo, hi], *knots, *points, *weights))
            }),
    )
}

/// Three points suggest a circle. Only the coefficient test over every
/// used span below can accept it.
fn candidate(curve: &Curve, over: Extent1d) -> Option<Circle> {
    let at = |f| curve.point(over.min() + over.length() * f);
    let p = at(0.);
    let (u, v) = (at(1. / 3.) - p, at(2. / 3.) - p);
    let n = u.cross(v);
    let d = 2. * n.dot(n);
    if !(d > 0. && d.is_finite()) {
        return None;
    }
    let to = (v * u.dot(u) - u * v.dot(v)).cross(n) * (1. / d);
    let f = Frame::new(p + to, n, -to)?;
    Circle::new(f, Length::from_mm(to.length()), Sense::Forward).ok()
}

/// With P the homogeneous displacement from the centre and w the
/// weight, bound n.P and P.P - r² w² by their Bernstein coefficients.
/// The middle coefficient of the quartic is (a.c + 2 b.b)/3. Bound
/// height and radial error separately within a quarter of scaled zero.
/// Each span costs one unit and never needs another scan of the knots.
pub(super) fn circular(
    curve: &Curve,
    over: Extent1d,
    zero: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Circle>, CheckError> {
    let Curve::Nurbs(c) = curve else {
        return Ok(None);
    };
    let Some(spans) = pieces(c, over) else {
        return Ok(None);
    };
    let Some(arc) = candidate(curve, over) else {
        return Ok(None);
    };
    let centre = vector(arc.frame().origin().to_vec());
    let normal = vector(*arc.frame().z());
    let r = E::of(arc.radius().mm());
    let eps = E::of(zero * 0.25);
    let within = |a: &E, b: &E| a.sub(b).sign() <= 0 && a.add(b).sign() >= 0;
    let radial = |q: &E, w: &E| within(&q.sub(&square(&r).mul(w)), &r.mul(&eps).mul(w));
    let mut seen = false;
    for ([lo, hi], knots, points, weights) in spans {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(1)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        let stored = controls(points, weights, |p| p.map(E::of));
        let mut controls = piece(&stored, knots, lo, hi);
        for p in &mut controls {
            p.p = sub(&p.p, &scale(&centre, &p.w));
            if !within(&dot(&p.p, &normal), &eps.mul(&p.w)) {
                return Ok(None);
            }
        }
        let [a, b, c] = &controls;
        if ![(a, a), (a, b), (b, c), (c, c)]
            .into_iter()
            .all(|(p, q)| radial(&dot(&p.p, &q.p), &p.w.mul(&q.w)))
            || !radial(
                &dot(&a.p, &c.p).add(&E::of(2.).mul(&dot(&b.p, &b.p))),
                &a.w.mul(&c.w).add(&E::of(2.).mul(&square(&b.w))),
            )
            || ![(a, b), (a, c), (b, c)]
                .into_iter()
                .all(|(p, q)| dot(&cross(&p.p, &q.p), &normal).sign() >= 0)
        {
            return Ok(None);
        }
        seen = true;
    }
    Ok(seen.then_some(arc))
}

/// Only stored rational quadratics are candidates. The NURBS constructors
/// check finite homogeneous coordinates and strictly positive weights.
/// A single span, in particular a polynomial fit, proves nothing by itself.
/// A singular or linear span leaves the original shape checks in charge.
/// Each span pays one unit before its interval reading and one more before
/// its exact setup, and [`span`] one per piece.
fn quadratic<const N: usize>(
    curve: &NurbsCurve<N>,
    over: Extent1d,
    zone: f64,
    lift: impl Fn([f64; N]) -> Vector,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Radius>, CheckError> {
    let Some(spans) = pieces(curve, over) else {
        return Ok(None);
    };
    let mut result = None;
    for ([lo, hi], knots, points, weights) in spans {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        if budget.charge(1).is_err() {
            return Ok(Some(Radius::Open(ShapeOpen::Exhausted)));
        }
        let controls = controls(points, weights, &lift);
        if surely_clear(&controls, knots, [lo, hi], zone) {
            result.get_or_insert(Radius::Clear);
            continue;
        }
        stop.check().map_err(|_| CheckError::Cancelled)?;
        if budget.charge(1).is_err() {
            return Ok(Some(Radius::Open(ShapeOpen::Exhausted)));
        }
        let Some((d, k)) = velocity(piece(&controls, knots, lo, hi)) else {
            return Ok(None);
        };
        let answer = span(d, &k, &square(&E::of(zone)), lo, hi, budget, stop)?;
        match answer {
            Radius::Below { .. } | Radius::Open(ShapeOpen::Exhausted) => return Ok(Some(answer)),
            Radius::Open(_) => result = Some(answer),
            Radius::Clear => {
                result.get_or_insert(answer);
            }
        }
    }
    Ok(result)
}

pub(crate) fn spatial(
    curve: &NurbsCurve<3>,
    over: Extent1d,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Radius>, CheckError> {
    quadratic(curve, over, zone, |p| p.map(E::of), budget, stop)
}

/// Use the actual plane axes in space. Its origin cancels in D. Neither
/// rounded dehomogenisation nor the metric sampled at the middle is needed.
pub(crate) fn planar(
    curve: &NurbsCurve<2>,
    frame: &Frame,
    over: Extent1d,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Radius>, CheckError> {
    quadratic(curve, over, zone, |p| lift(frame, p), budget, stop)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs::KnotVector;

    // x = (1-s²)/(1+s²), y = s/(2(1+s²)), s = (3u-1)/4.
    // The tightest point is at u=1/3, never a dyadic split. The numbers
    // stored in this representation are exact, including the products.
    fn arc(lo: f64, hi: f64) -> NurbsCurve<3> {
        NurbsCurve::from_homogeneous(
            KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap(),
            vec![[15., -2., 0.], [18., 1., 0.], [12., 4., 0.]],
            vec![17., 14., 20.],
        )
        .unwrap()
    }

    #[test]
    fn exact_minimum_inside_a_span_and_outside_the_cut() {
        let z = 1.0_f64 / 16.0;
        for (lo, hi) in [(0., 1.), (16., 24.)] {
            let curve = arc(lo, hi);
            let full = curve.domain();
            let cut = Extent1d::new(lo.midpoint(hi), hi).unwrap();
            let read = |over, zone| {
                spatial(&curve, over, zone, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .unwrap()
            };
            for zone in [z.next_down(), z] {
                assert_eq!(read(full, zone), Radius::Clear);
            }
            assert!(matches!(read(full, z.next_up()), Radius::Below { .. }));
            assert_eq!(read(cut, z.next_up()), Radius::Clear);
            assert!(matches!(read(full, z.next_up()), Radius::Below { .. }));
        }
    }

    /// The interval reading of a quarter ellipse, turned and moved 1 m out, clears it up to a
    /// hundredth short of its least radius over the part in use, and never past it. The least is
    /// `b^2 / a` at the tip, and with the tip cut off `|(a sin t, b cos t)|^3 / (a b)` at the cut.
    #[test]
    fn the_interval_reading_clears_what_is_not_near_the_limit() {
        use scx_num::fmath::hypot;
        use scx_num::vector3d::Point3;
        let f = Frame::new(
            Point3::new(1000., -300., 40.),
            Vec3::new(0.1, 0.2, 1.),
            Vec3::new(1., 0.3, 0.1),
        )
        .unwrap();
        for (a, b) in [(5., 5.), (5., 3.), (100., 0.95), (100., 0.02), (1000., 9.)] {
            let at = |x: f64, y: f64| {
                let p = f.origin() + *f.x() * x + *f.y() * y;
                [p.x, p.y, p.z]
            };
            let w = core::f64::consts::FRAC_1_SQRT_2;
            let curve = NurbsCurve::new(
                KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
                vec![at(a, 0.), at(a, b), at(0., b)],
                Some(vec![1., w, 1.]),
            )
            .unwrap();
            for from in [0., 0.25] {
                // the quarter's angle at the parameter `from`
                let (x, y): (f64, f64) = (
                    (1. - from) * (1. - from) + 2. * w * from * (1. - from),
                    from * from + 2. * w * from * (1. - from),
                );
                let l = hypot(x, y);
                let speed = hypot(a * y / l, b * x / l);
                let least = speed * speed * speed / (a * b);
                let over = Extent1d::new(from, 1.).unwrap();
                for (zone, clears) in [(0.99 * least, true), (1.001 * least, false)] {
                    let mut spans = pieces(&curve, over).unwrap();
                    let (ends, knots, points, weights) = spans.next().unwrap();
                    let controls = controls(points, weights, |p| p.map(E::of));
                    assert_eq!(
                        surely_clear(&controls, knots, ends, zone),
                        clears,
                        "{a} {b} from {from} at {zone}"
                    );
                    let read = spatial(&curve, over, zone, &mut Budget::unlimited(), &Stop::new());
                    assert_eq!(read.unwrap().unwrap() == Radius::Clear, clears);
                }
            }
        }
    }

    #[test]
    fn a_simple_knot_before_the_tip_preserves_the_limit() {
        // Insert u = 1/4 in arc(16, 24) by homogeneous interpolation.
        // The first span clears the limit. The second contains the tip.
        let split = NurbsCurve::from_homogeneous(
            KnotVector::new(2, vec![16., 16., 16., 18., 24., 24., 24.]).unwrap(),
            vec![
                [15., -2., 0.],
                [15.75, -1.25, 0.],
                [16.5, 1.75, 0.],
                [12., 4., 0.],
            ],
            vec![17., 16.25, 15.5, 20.],
        )
        .unwrap();
        let z = 1.0_f64 / 16.0;
        let read = |lo, hi, zone| {
            spatial(
                &split,
                Extent1d::new(lo, hi).unwrap(),
                zone,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap()
        };
        assert_eq!(read(16., 24., z), Radius::Clear);
        assert!(matches!(read(16.,24.,z.next_up()),Radius::Below{at,..} if at > 18. && at < 20.));
        assert_eq!(read(16., 18., z.next_up()), Radius::Clear);
        assert_eq!(read(20., 24., z.next_up()), Radius::Clear);
    }

    #[test]
    fn stored_axes_move_the_radius_across_the_limit() {
        use scx_num::frame::Frame2;
        use scx_num::vector3d::Point3;
        let (a, b) = (Length::from_mm(1.), Length::from_mm(0.25));
        let over = Extent1d::new(0., 1.).unwrap();
        let trim = Ellipse2::new(Frame2::WORLD, a, b, Sense::Forward).unwrap();
        for z in [1.0_f64.next_down(), 1., 1.0_f64.next_up()] {
            let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Z * z).unwrap();
            let e = Ellipse::new(f, a, b, Sense::Forward).unwrap();
            for answer in [ellipse(&e, over, 0.0625), on_plane(&trim, &f, over, 0.0625)] {
                if z < 1. {
                    assert!(matches!(answer, Radius::Below { at: 0., .. }));
                } else {
                    assert_eq!(answer, Radius::Clear);
                }
            }
        }
    }

    #[test]
    fn ellipse_axes_and_tips_across_the_seam() {
        let ellipse = |a, b, over, zone| {
            let e = Ellipse::new(
                Frame::WORLD,
                Length::from_mm(a),
                Length::from_mm(b),
                Sense::Forward,
            )
            .unwrap();
            ellipse(&e, over, zone)
        };
        let z = 1.0_f64 / 16.0;
        for (a, b, t) in [
            (1., 0.25, core::f64::consts::TAU),
            (0.25, 1., core::f64::consts::FRAC_PI_2),
        ] {
            let over = Extent1d::new(t - 0.1, t + 0.1).unwrap();
            assert_eq!(ellipse(a, b, over, z), Radius::Clear);
            assert!(matches!(
                ellipse(a, b, over, z.next_up()),
                Radius::Below { .. }
            ));
            assert_eq!(
                ellipse(a, b, Extent1d::new(t + 0.1, t + 0.2).unwrap(), z + 0.001),
                Radius::Clear
            );
        }
    }

    #[test]
    fn a_rim_is_checked_and_charged_once_per_used_span() {
        use std::sync::Arc;
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 2.]).unwrap(),
            vec![
                [1., 0., 0.],
                [1., 1., 0.],
                [0., 1., 0.],
                [-1., 1., 0.],
                [-1., 0., 0.],
            ],
            Some(vec![1., w, 1., w, 1.]),
        )
        .unwrap();
        let whole = c.domain();
        let curve = Curve::Nurbs(Arc::new(c));
        let stop = Stop::new();
        let mut budget = Budget::new(2);
        let read = |over, budget: &mut Budget| circular(&curve, over, 1e-12, budget, &stop);
        assert!(read(whole, &mut budget).unwrap().is_some());
        assert_eq!(budget.used(), 2);
        assert!(
            read(Extent1d::new(1., 2.).unwrap(), &mut Budget::new(1))
                .unwrap()
                .is_some()
        );
        assert!(matches!(
            read(whole, &mut Budget::new(1)),
            Err(CheckError::Exhausted { .. })
        ));
        stop.set();
        assert!(matches!(
            read(whole, &mut Budget::unlimited()),
            Err(CheckError::Cancelled)
        ));
    }

    #[test]
    fn one_span_is_not_evidence_and_a_stop_is_not_a_pass() {
        let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        for (points, weights) in [
            (vec![[1., 0., 0.], [1., 0.01, 0.], [0., 0.01, 0.]], None),
            (
                vec![[1., 0., 0.], [1., 0., 0.], [0., 0.01, 0.]],
                Some(vec![1., 0.5, 1.]),
            ),
        ] {
            let c = NurbsCurve::new(knots.clone(), points, weights).unwrap();
            assert_eq!(
                spatial(&c, c.domain(), 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap(),
                None
            );
        }
        let c = arc(0., 1.);
        let stop = Stop::new();
        assert_eq!(
            spatial(&c, c.domain(), 1e-5, &mut Budget::new(0), &stop).unwrap(),
            Some(Radius::Open(ShapeOpen::Exhausted))
        );
        stop.set();
        assert!(matches!(
            spatial(&c, c.domain(), 1e-5, &mut Budget::unlimited(), &stop),
            Err(CheckError::Cancelled)
        ));
    }

    /// The radius of [`arc`] at the fraction `u` of its span: its ellipse has the semi-axes 1 and
    /// 1/4.
    fn arc_radius(u: f64) -> f64 {
        let s = 0.25 * (3.0 * u - 1.0);
        let q = 1.0 + s * s;
        let speed = scx_num::fmath::hypot(1.0 - s * s, 8.0 * s);
        speed * speed * speed / (16.0 * q * q * q)
    }

    /// A finding names a parameter, and its radius is the curve's there. On three doubles the
    /// middle rounds off the exact half: a third of the way the arc is below the limit, and at
    /// two thirds, where the rounded middle is, it is not.
    #[test]
    fn a_radius_below_the_limit_is_the_one_at_its_parameter() {
        let (k, d, zone) = (1_099_511_627_776.0_f64, 1.0 / 4096.0, 0.2);
        assert!(arc_radius(2.0 / 3.0) > 0.5);
        for n in [3.0, 4.0, 5.0, 7.0] {
            let curve = arc(k, k + n * d);
            let flat = NurbsCurve::from_homogeneous(
                curve.knot_vector().clone(),
                vec![[15., -2.], [18., 1.], [12., 4.]],
                vec![17., 14., 20.],
            )
            .unwrap();
            let (over, stop) = (curve.domain(), Stop::new());
            let mut free = Budget::unlimited();
            for answer in [
                spatial(&curve, over, zone, &mut free.clone(), &stop),
                planar(&flat, &Frame::WORLD, over, zone, &mut free, &stop),
            ] {
                let Some(Radius::Below { at, value }) = answer.unwrap() else {
                    panic!("{n}: the arc dips below the limit");
                };
                let truth = arc_radius((at - k) / (n * d));
                assert!((value - truth).abs() < 1e-12, "{n}: {value} for {truth}");
                assert!(truth < zone);
            }
        }
    }

    /// Far round its circle an ellipse's tip lies well off the double beside it: what is named is
    /// the radius at that double, or nothing.
    #[test]
    fn an_ellipse_names_a_double_it_is_below_the_limit_at() {
        let (a, b) = (Length::from_mm(1.), Length::from_mm(0.25));
        let e = Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap();
        for turns in [1.0, 1e6, 1e12, 1e15] {
            let mid: f64 = turns * core::f64::consts::PI;
            for zone in [0.0626, 0.07, 0.2] {
                let over = Extent1d::new(mid - 1.0, mid + 1.0).unwrap();
                if let Radius::Below { at, value } = ellipse(&e, over, zone) {
                    let (s, c) = Ivl::from(at).sin_cos();
                    let q = (s.square() + c.square() * Ivl::from(0.0625)).hi;
                    assert!(over.min() <= at && at <= over.max() && value < zone);
                    assert!((q * q.sqrt() * 4.0 - value).abs() < 1e-6, "{turns} {zone}");
                } else {
                    assert!(turns > 1e6, "{turns} {zone}");
                }
            }
        }
    }

    /// Nothing is read of a span that is not paid for, or once the stop is set: `lift` is asked
    /// for the first control only then. So too for a span that turns out to be a line.
    #[test]
    fn a_span_is_paid_before_it_is_read() {
        use core::sync::atomic::{AtomicU32, Ordering::Relaxed};
        let line = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]],
            Some(vec![1., 0.5, 1.]),
        )
        .unwrap();
        for (curve, answer) in [(arc(0., 1.), true), (line, false)] {
            let read = |units, stopped: bool| {
                let lifted = AtomicU32::new(0);
                let stop = Stop::new();
                if stopped {
                    stop.set();
                }
                let lift = |p: [f64; 3]| {
                    lifted.fetch_add(1, Relaxed);
                    p.map(E::of)
                };
                let mut budget = Budget::new(units);
                let got = quadratic(&curve, curve.domain(), 0.0625, lift, &mut budget, &stop);
                (got, lifted.into_inner())
            };
            let spent = Some(Radius::Open(ShapeOpen::Exhausted));
            let (none, one, all) = (read(0, false), read(1, false), read(u64::MAX, false));
            assert_eq!((none.0.unwrap(), none.1), (spent, 0));
            // the interval reading is paid, the exact setup is not
            assert_eq!((one.0.unwrap(), one.1), (spent, 3));
            assert_eq!(all.0.unwrap().is_some(), answer);
            let (got, lifted) = read(u64::MAX, true);
            assert!(matches!(got, Err(CheckError::Cancelled)));
            assert_eq!(lifted, 0);
        }
    }
}
