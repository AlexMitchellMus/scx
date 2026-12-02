// Written for solidcorex. Apache-2.0.
//! A surface of extrusion lying in a plane (row `PT64c`; research 88, `PT64c` as built):
//! the pin's `surface::surf_of_extrusion::plane_patch` in scx's shape.
//!
//! The extrusion `S(u, v) = G(u) + v E` over its extent `[u0, u1] x [v0, v1]` lies in the
//! plane, within the tolerance, when every point `G(u)` of the generator over `[u0, u1]` is
//! within `h` of the plane and `|v| |n . E| <= w` over `[v0, v1]`, with `h + w` and their
//! rounding within the tolerance. `h` is bounded on the generator's own data, so the answer
//! is certified, not sampled: a line's ends, a conic's centre and semi-diameters
//! (`|n . (o - p)| + |n . a| + |n . b|`), a NURBS curve's control points of the spans that
//! meet `[u0, u1]` (with positive weights a rational curve lies in their convex hull). The
//! pin's `certify_in_plane` bounds the same two parts on the same control points, to the
//! working precision; here the bar is the pair's tolerance, as for two planes.
//!
//! The answer is [`Intersection::Coincident`]: the extrusion's extent carried into the
//! plane's uv and cut to the plane's extent. The image of a piece `[a, b] x [v0, v1]` is
//! affine in `(u, v)` along `v` exactly (`E` is a constant vector) and along `u` when the
//! generator's piece runs along its chord: each piece is halved until its plane uv at a
//! quarter, the middle and three quarters of `u` lies within half the tolerance of the
//! chord's (the general field path's rule for its coincident squares,
//! `general::field` `overlap`, which samples the same way). Each piece's quadrilateral is
//! clipped to the plane's extent (Sutherland and Hodgman) and carried back by the inverse
//! of the piece's affine map, so the pieces are convex polygons in both uv, vertex for
//! vertex, as the closed forms' other coincident answers.
//!
//! | pin | here |
//! |---|---|
//! | `certify_in_plane`, `generator_in_plane` (control net within the working precision) | [`in_plane`]'s bound (control data within the tolerance), certified |
//! | `net_points` (the split's rounding of the control net) | not needed: the bound reads the stored control points of the spans that meet the range, not a split |
//! | the region `R = I cut to D` (monotone sweep, slab), its boundary curves, `close_ring`, `merged_corner`, vertex merges | the pieces cut to the plane's extent: the boolean takes a coincident region's boundary from its lying edges (`scx_boolean` stage 4), not from the intersection |
//! | ranges of the generator in the plane, `past_end`, `extended_ranges`, the point solutions beside them | Open: an extrusion only partly in the plane meets it along curves (the directrices where it leaves) as well as over a region, which [`Intersection`] cannot hold together; such a pair stays [`Closed::General`] |

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Extrusion, Generator, Plane, Surface};

use super::{Intersection, Overlap};

/// The relative rounding allowed each bound's terms: well above the rounding of a dot
/// product of a few terms (a few `gamma(8)`), well below any tolerance.
const REL_SLACK: f64 = 1e-12;

/// The most pieces one answer may cut the generator into; past it the pair is
/// [`Closed::General`](scx_surface::Closed::General).
const MAX_PIECES: usize = 4096;

/// The narrowest piece, relative to the range, a halving may make.
const MIN_SPLIT: f64 = 1.0 / 1_048_576.0; // 2^-20

/// The coincidence of the extrusion `s` (whose definition is `e`) over `se` with `plane`
/// over `pe` within `tol` mm (module docs): `Some` answer when `s` lies in the plane over
/// `se` (coincident pieces, or [`Intersection::Empty`] when the extents do not meet);
/// `None` when it is not proved to (the general method answers).
pub(super) fn in_plane(
    s: &Surface,
    e: &Extrusion,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let f = plane.frame();
    let (n, p0) = (*f.z(), f.origin());
    let (u0, u1) = (se.min().x, se.max().x);
    let (v0, v1) = (se.min().y, se.max().y);
    let along = e.along();
    let v_most = v0.abs().max(v1.abs());
    let w = v_most * n.dot(along).abs();
    let w_slack = REL_SLACK * v_most * along.length();
    let (h, h_slack) = generator_bound(&e.generator(), u0, u1, n, p0)?;
    // A NaN anywhere fails the comparison.
    let within = h + h_slack + w + w_slack <= tol;
    if !within {
        return None;
    }
    let uv = |q: Point3| {
        let d = q - p0;
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let ev = Vec2::new(along.dot(*f.x()), along.dot(*f.y()));
    // The plane uv of `G(u)` (the surface at `v = 0`, `E` added per `v` below).
    let base = |u: f64| uv(s.point(Point2::new(u, 0.0)));
    let pieces = pieces(&e.generator(), u0, u1, |a, b| {
        let (qa, qb) = (base(a), base(b));
        [0.25, 0.5, 0.75].into_iter().all(|t| {
            let m = a + (b - a) * t;
            let chord = qa + (qb - qa) * t;
            (base(m) - chord).length() <= 0.5 * tol
        })
    })?;
    let mut out = Vec::new();
    for slack in [0.0, tol] {
        for &[a, b] in &pieces {
            let q0 = base(a) + ev * v0;
            let e1 = base(b) - base(a);
            let e3 = ev * (v1 - v0);
            let det = e1.x * e3.y - e1.y * e3.x;
            if det == 0.0 || !det.is_finite() {
                return None;
            }
            let quad = [q0, q0 + e1, q0 + e1 + e3, q0 + e3];
            let clipped = clip(&quad, pe, slack);
            let area = polygon_area(&clipped);
            let keep = if slack == 0.0 {
                clipped.len() >= 3 && area > 0.0
            } else {
                clipped.len() >= 2
            };
            if !keep {
                continue;
            }
            let on_b: Vec<Point2> = dedup(clipped.iter().map(|&q| clamp(q, pe)).collect());
            let on_a = on_b
                .iter()
                .map(|&q| {
                    let d = q - q0;
                    let x = (d.x * e3.y - d.y * e3.x) / det;
                    let y = (e1.x * d.y - e1.y * d.x) / det;
                    clamp(Point2::new(a + (b - a) * x, v0 + (v1 - v0) * y), se)
                })
                .collect();
            out.push(Overlap { on_a, on_b });
        }
        if !out.is_empty() {
            return Some(Intersection::Coincident(out));
        }
    }
    Some(Intersection::Empty)
}

/// A bound `h` of `|n . (G(u) - p0)|` over `[u0, u1]` and the rounding of its terms; `None`
/// for data that is not finite or a weight that is not positive.
fn generator_bound(g: &Generator, u0: f64, u1: f64, n: Vec3, p0: Point3) -> Option<(f64, f64)> {
    let at = |q: Point3| -> (f64, f64) {
        let d = q - p0;
        (
            n.dot(d).abs(),
            REL_SLACK * (d.length() + q.to_vec().length() + p0.to_vec().length()),
        )
    };
    let (h, slack) = match g {
        Generator::Line { origin, direction } => {
            let (ha, sa) = at(*origin + *direction * u0);
            let (hb, sb) = at(*origin + *direction * u1);
            (ha.max(hb), sa.max(sb))
        }
        // `o + a c + b s` with `|c|, |s| <= 1` over every angle.
        Generator::Conic { origin, a, b } => {
            let (ho, so) = at(*origin);
            (
                ho + n.dot(*a).abs() + n.dot(*b).abs(),
                so + REL_SLACK * (a.length() + b.length()),
            )
        }
        Generator::Nurbs(c) => {
            let p = c.degree();
            let knots = c.knots();
            let weights = c.weights();
            let mut h = 0.0_f64;
            let mut slack = 0.0_f64;
            for (i, q) in c.points().iter().enumerate() {
                // The basis function `N_i` lives on `[t_i, t_(i+p+1)]`.
                let (lo, hi) = (knots.get(i)?, knots.get(i + p + 1)?);
                if *hi < u0 || *lo > u1 {
                    continue;
                }
                if let Some(w) = weights {
                    let w = *w.get(i)?;
                    if !(w > 0.0 && w.is_finite()) {
                        return None;
                    }
                }
                let (hq, sq) = at(Point3::new(q[0], q[1], q[2]));
                h = h.max(hq);
                slack = slack.max(sq);
            }
            (h, slack)
        }
        _ => return None,
    };
    (h.is_finite() && slack.is_finite()).then_some((h, slack))
}

/// The pieces `[a, b]` of `[u0, u1]`: cut at the generator's own joints (a NURBS curve's
/// knots, a conic's quarter arcs) and halved until `flat(a, b)` holds; `None` past
/// [`MAX_PIECES`] or [`MIN_SPLIT`].
fn pieces(
    g: &Generator,
    u0: f64,
    u1: f64,
    flat: impl Fn(f64, f64) -> bool,
) -> Option<Vec<[f64; 2]>> {
    let mut cuts = vec![u0];
    match g {
        Generator::Nurbs(c) => cuts.extend(c.knots().iter().copied().filter(|&k| k > u0 && k < u1)),
        Generator::Conic { .. } => {
            let mut k = (u0 * 4.0).floor() + 1.0;
            while k / 4.0 < u1 {
                cuts.push(k / 4.0);
                k += 1.0;
            }
        }
        _ => {}
    }
    cuts.push(u1);
    cuts.dedup();
    let narrowest = (u1 - u0) * MIN_SPLIT;
    let mut todo: Vec<[f64; 2]> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .rev()
        .map(|(&a, &b)| [a, b])
        .collect();
    let mut out = Vec::new();
    while let Some([a, b]) = todo.pop() {
        if out.len() + todo.len() >= MAX_PIECES {
            return None;
        }
        if flat(a, b) {
            out.push([a, b]);
            continue;
        }
        if b - a <= narrowest {
            return None;
        }
        let m = 0.5 * (a + b);
        todo.push([m, b]);
        todo.push([a, m]);
    }
    Some(out)
}

/// The convex polygon `poly` cut to the rectangle `e` grown by `slack`.
fn clip(poly: &[Point2], e: &Extent2d, slack: f64) -> Vec<Point2> {
    let (lo, hi) = (e.min(), e.max());
    let mut poly = poly.to_vec();
    for (on_y, bound, sign) in [
        (false, lo.x - slack, -1.0),
        (false, hi.x + slack, 1.0),
        (true, lo.y - slack, -1.0),
        (true, hi.y + slack, 1.0),
    ] {
        let side = |p: Point2| sign * (if on_y { p.y } else { p.x } - bound);
        poly = half(&poly, side);
        if poly.is_empty() {
            break;
        }
    }
    poly
}

/// The convex polygon `poly` cut to `side(p) <= 0`.
fn half(poly: &[Point2], side: impl Fn(Point2) -> f64) -> Vec<Point2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (&p, &q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (fp, fq) = (side(p), side(q));
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(p + (q - p) * t);
        }
    }
    out
}

/// The signed area of a polygon (shoelace).
fn polygon_area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

fn clamp(p: Point2, e: &Extent2d) -> Point2 {
    let (lo, hi) = (e.min(), e.max());
    Point2::new(p.x.clamp(lo.x, hi.x), p.y.clamp(lo.y, hi.y))
}

/// `poly` without a vertex equal to the one before it (round the turn).
fn dedup(mut poly: Vec<Point2>) -> Vec<Point2> {
    poly.dedup();
    while poly.len() > 1 && poly.first() == poly.last() {
        poly.pop();
    }
    poly
}

#[cfg(test)]
mod tests;
