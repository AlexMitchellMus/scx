// Written for solidcorex. Apache-2.0.
//! A face's loops read back as plane segments, so a stage can check that they still bound a
//! region (no two of their segments cross or touch): a plane face's in the plane's own
//! coordinates ([`plane_loops`]), a curved face's in its uv ([`uv_loops`]). Shared by
//! [`extend`](crate::extend) and [`replace`](crate::replace).

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;
use scx_surface::Surface;

/// Face `face`'s loops as plane segments, outer first: `None` when the face is not on a plane,
/// or an edge is other than a line or a circle.
pub(crate) fn plane_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let fr = pl.frame();
    let (o, x, y, z) = (
        fr.origin(),
        fr.x().as_vec(),
        fr.y().as_vec(),
        fr.z().as_vec(),
    );
    let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let (s, e) = (u.start().point(), u.end().point());
            let seg = match edge.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Segment::line(at(s), at(e)),
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    let turn = c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let centre = at(c.frame().origin());
                    if u.start().id() == u.end().id() {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, at(s), at(e), sense)
                    }
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    Some(loops)
}

/// A curved face's loops in its uv, outer first, when every pcurve is straight there or a
/// traced (polynomial NURBS) curve of degree at most 3, and each loop closes in uv within
/// `tol` (it crosses no seam). A traced pcurve is read as its Bezier spans, each a cubic,
/// over the use's interval. A pole's point use adds nothing. `None` for any other face: it
/// is not checked (research 78 `LO8n`; task `CO29b`).
pub(crate) fn uv_loops(face: Face<'_>, tol: f64) -> Option<Vec<Vec<Segment>>> {
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs: Vec<Segment> = Vec::new();
        for u in lp.uses() {
            let mut piece: Vec<Segment> = match u.geom() {
                UseGeom::Pcurve {
                    curve: c @ (Curve2::Line(_) | Curve2::AngleLine(_)),
                    interval,
                } => vec![Segment::line(
                    c.point(interval.min()),
                    c.point(interval.max()),
                )],
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(n),
                    interval,
                } => cubic_spans(n, interval.min(), interval.max())?,
                UseGeom::Point(_) => continue,
                UseGeom::Pcurve { .. } => return None,
            };
            if u.sense() == Sense::Reversed {
                piece.reverse();
                for s in &mut piece {
                    *s = s.reversed();
                }
            }
            segs.extend(piece);
        }
        let next = segs.iter().cycle().skip(1);
        if segs.len() < 2
            || segs
                .iter()
                .zip(next)
                .any(|(a, b)| a.end().distance(b.start()) > tol)
        {
            return None;
        }
        loops.push(segs);
    }
    Some(loops)
}

/// The Bezier spans of the polynomial curve `n` of degree 1 to 3 over `[a, b]`, each a cubic
/// (a line for degree 1): `None` for a rational, unclamped or higher-degree curve.
fn cubic_spans(n: &NurbsCurve<2>, a: f64, b: f64) -> Option<Vec<Segment>> {
    let p = n.degree();
    if n.is_rational() || !(1..=3).contains(&p) {
        return None;
    }
    let clamped = |k: &[f64]| {
        let (Some(&lo), Some(&hi)) = (k.first(), k.last()) else {
            return false;
        };
        k.len() > 2 * p + 1
            && k.iter().take(p + 1).all(|&t| t == lo)
            && k.iter().rev().take(p + 1).all(|&t| t == hi)
    };
    if !clamped(n.knots()) {
        return None;
    }
    let d = n.domain();
    let eps = 1e-12 * (d.max() - d.min()).abs().max(1.0);
    let mut c = n.clone();
    if a > d.min() + eps {
        c = c.split(a).ok()?.1;
    }
    if b < c.domain().max() - eps {
        c = c.split(b).ok()?.0;
    }
    // Every inner knot raised to the degree: the points then fall into spans of p + 1.
    let knots = c.knots().to_vec();
    let inner = knots
        .get(p + 1..knots.len().saturating_sub(p + 1))
        .unwrap_or(&[]);
    let mut at = 0;
    while let Some(&t) = inner.get(at) {
        let m = inner.iter().skip(at).take_while(|&&k| k == t).count();
        if m < p {
            c = c.insert_knot(t, p - m).ok()?;
        }
        at += m;
    }
    let q: Vec<Point2> = c.points().iter().map(|x| Point2::new(x[0], x[1])).collect();
    let mut out = Vec::with_capacity(q.len() / p);
    for w in q.windows(p + 1).step_by(p) {
        out.push(match *w {
            [s, e] => Segment::line(s, e),
            [s, m, e] => Segment::cubic(s, s + (m - s) * (2.0 / 3.0), e + (m - e) * (2.0 / 3.0), e),
            [s, c1, c2, e] => Segment::cubic(s, c1, c2, e),
            _ => return None,
        });
    }
    Some(out)
}

/// Points whose hull holds segment `seg`, in its order from start to end: a line's and a
/// cubic's control points; an arc's ends with, for each piece of at most a quarter turn, the
/// meeting of its end tangents and its end (each piece lies in that triangle). `None` for
/// any other kind.
fn hull(seg: &Segment) -> Option<Vec<Point2>> {
    match *seg {
        Segment::Line { start, end } => Some(vec![start, end]),
        Segment::Cubic { start, c1, c2, end } => Some(vec![start, c1, c2, end]),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = start.distance(centre);
            let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
            let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
            let sign = sense.sign();
            let sweep = (sign * (a1 - a0)).rem_euclid(TAU);
            if !r.is_finite() || sweep <= 0.0 {
                return None;
            }
            let pieces: u32 = if sweep <= FRAC_PI_2 {
                1
            } else if sweep <= PI {
                2
            } else if sweep <= 3.0 * FRAC_PI_2 {
                3
            } else {
                4
            };
            let step = sweep / f64::from(pieces);
            let reach = r / fmath::cos(0.5 * step);
            let on = |rad: f64, ang: f64| {
                Point2::new(
                    centre.x + rad * fmath::cos(ang),
                    centre.y + rad * fmath::sin(ang),
                )
            };
            let mut pts = vec![start];
            for k in 0..pieces {
                let a = a0 + sign * step * f64::from(k);
                pts.push(on(reach, a + sign * 0.5 * step));
                pts.push(if k + 1 == pieces {
                    end
                } else {
                    on(r, a + sign * step)
                });
            }
            Some(pts)
        }
        _ => None,
    }
}

/// Whether two segments with hulls `ha` and `hb` (hull points from start to end), the first
/// ending at `p` where the second starts, are shown to meet only there: a line through the
/// joint, square to the mean of their directions at it, has every other hull point of the
/// first strictly on one side and of the second strictly on the other.
fn joint_clear(ha: &[Point2], hb: &[Point2], p: Point2) -> bool {
    let ha = ha.split_last().map_or(ha, |(_, rest)| rest);
    let before = ha.iter().rev().find(|q| q.distance(p) > 0.0);
    let after = hb.iter().skip(1).find(|q| q.distance(p) > 0.0);
    let (Some(&qa), Some(&qb)) = (before, after) else {
        return false;
    };
    let (da, db) = (p - qa, qb - p);
    let t = da * (1.0 / da.length()) + db * (1.0 / db.length());
    if t.length().is_nan() || t.length() <= 1e-9 {
        return false;
    }
    ha.iter().all(|q| (*q - p).dot(t) < 0.0) && hb.iter().skip(1).all(|q| (*q - p).dot(t) > 0.0)
}

/// Whether loop `lp` is shown by boxes and joints not to cross or touch itself: no two
/// segments apart in the loop have boxes (grown by `pad`) that meet, or where two do, a line
/// separates their hulls by `pad` ([`hulls_apart`]); and at each joint the two segments meet
/// only there ([`joint_clear`]). A loop of one segment (a whole circle) is
/// clear; one of two is left to the exact check. `false` says nothing either way.
fn loop_clear(lp: &[Segment], pad: f64) -> bool {
    let n = lp.len();
    if n < 2 {
        return true;
    }
    if n == 2 {
        return false;
    }
    let Some(hulls) = lp.iter().map(hull).collect::<Option<Vec<Vec<Point2>>>>() else {
        return false;
    };
    if !hulls
        .iter()
        .zip(hulls.iter().cycle().skip(1))
        .zip(lp.iter().cycle().skip(1))
        .all(|((a, b), s)| joint_clear(a, b, s.start()))
    {
        return false;
    }
    // Sweep the hulls' boxes along x: each meets only those still open when it starts.
    let apart = |i: usize, j: usize| match (hulls.get(i), hulls.get(j)) {
        (Some(a), Some(b)) => hulls_apart(a, b, pad),
        _ => false,
    };
    let mut boxes: Vec<(usize, [f64; 4])> = hulls
        .iter()
        .map(|h| points_box(h, pad))
        .enumerate()
        .collect();
    boxes.sort_by(|(i, a), (j, b)| a[0].total_cmp(&b[0]).then(i.cmp(j)));
    let mut open: Vec<(usize, [f64; 4])> = Vec::new();
    for (i, bi) in boxes {
        open.retain(|(_, bj)| bj[1] >= bi[0]);
        for (j, bj) in &open {
            let apart_in_loop = (i + 1) % n != *j && (j + 1) % n != i;
            if apart_in_loop && meet(&bi, bj) && !apart(i, *j) {
                return false;
            }
        }
        open.push((i, bi));
    }
    true
}

/// The box `[x_lo, x_hi, y_lo, y_hi]` of points `h`, grown by `pad`.
fn points_box(h: &[Point2], pad: f64) -> [f64; 4] {
    let b = h.iter().fold(
        [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
    );
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether a line separates point sets `a` and `b` (each a hull's points) by more than
/// `pad`, tried square to each side of either polygon as listed. A pair of convex hulls
/// that are apart is not always shown so when its points are not in hull order: `false`
/// says nothing either way.
fn hulls_apart(a: &[Point2], b: &[Point2], pad: f64) -> bool {
    let sides = |h: &[Point2]| {
        h.iter()
            .zip(h.iter().cycle().skip(1))
            .map(|(p, q)| *q - *p)
            .collect::<Vec<_>>()
    };
    let span = |h: &[Point2], n: Vec2| {
        h.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                let d = Vec2::new(q.x, q.y).dot(n);
                (lo.min(d), hi.max(d))
            })
    };
    sides(a).into_iter().chain(sides(b)).any(|d| {
        let len = d.length();
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let n = Vec2::new(-d.y / len, d.x / len);
        let ((alo, ahi), (blo, bhi)) = (span(a, n), span(b, n));
        ahi + pad < blo || bhi + pad < alo
    })
}

/// A box `[x_lo, x_hi, y_lo, y_hi]` holding segment `seg`, grown by `pad`: a line's ends,
/// an arc's [`hull`] (its whole circle if it has none), a circle's circle, an ellipse's
/// circle on its longer semi-axis, a cubic's control points.
fn seg_box(seg: &Segment, pad: f64) -> [f64; 4] {
    let round = |c: Point2, r: f64| [c.x - r, c.x + r, c.y - r, c.y + r];
    let pts = |p: &[Point2]| {
        p.iter().fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
        )
    };
    let b = match *seg {
        Segment::Line { start, end } => pts(&[start, end]),
        Segment::Arc { centre, start, .. } => {
            hull(seg).map_or_else(|| round(centre, start.distance(centre)), |h| pts(&h))
        }
        Segment::Circle { centre, radius, .. } => round(centre, radius),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => round(centre, major.length() * ratio.max(1.0)),
        Segment::Cubic { start, c1, c2, end } => pts(&[start, c1, c2, end]),
        // A kind this box does not know: the whole plane, so nothing is cleared by it.
        _ => [
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ],
    };
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether boxes `a` and `b` share a point.
fn meet(a: &[f64; 4], b: &[f64; 4]) -> bool {
    a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
}

/// Whether a face's loops (`loops`, outer first) are shown apart by boxes alone, so that
/// the exact planar check could find no segment crossing or touching another, in its own
/// loop or another, and no hole outside the outer loop or inside another hole: each loop is
/// clear of itself ([`loop_clear`], task `CO32d`), the holes' boxes, grown by `pad`, meet no
/// other hole's box and no box of an outer segment, and each hole lies inside the outer
/// loop by a ray cast against it. Only an outer loop of lines is cast against. `false`
/// says nothing either way: the exact check decides.
pub(crate) fn loops_apart(loops: &[Vec<Segment>], pad: f64) -> bool {
    if !loops.iter().all(|lp| loop_clear(lp, pad)) {
        return false;
    }
    let Some((outer, holes)) = loops.split_first() else {
        return true;
    };
    if holes.is_empty() {
        return true;
    }
    let outer_boxes: Vec<[f64; 4]> = outer.iter().map(|s| seg_box(s, pad)).collect();
    let mut hole_boxes: Vec<[f64; 4]> = Vec::with_capacity(holes.len());
    for hole in holes {
        let Some(first) = hole.first() else {
            return false;
        };
        let b = hole.iter().map(|s| seg_box(s, pad)).fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| {
                [
                    b[0].min(q[0]),
                    b[1].max(q[1]),
                    b[2].min(q[2]),
                    b[3].max(q[3]),
                ]
            },
        );
        if outer_boxes.iter().any(|o| meet(o, &b)) || hole_boxes.iter().any(|h| meet(h, &b)) {
            return false;
        }
        // The hole meets no outer segment's box, so it lies wholly on one side of the outer
        // loop: one point of it decides which, by the parity of a ray cast along +x. No
        // outer box holds that point, so a segment whose box lies past it in x crosses the
        // ray as often, mod 2, as its ends lie on two sides of it, and any other segment
        // misses the ray.
        let p = first.start();
        let mut inside = false;
        for (seg, o) in outer.iter().zip(&outer_boxes) {
            if o[0] > p.x && (seg.start().y > p.y) != (seg.end().y > p.y) {
                inside = !inside;
            }
        }
        if !inside {
            return false;
        }
        hole_boxes.push(b);
    }
    true
}

/// What [`uv_boxes_apart`] finds of a face's loops.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BoxVerdict {
    /// Every two loops' enclosures stand more than the zone apart.
    Apart,
    /// Two loops come within the zone of each other: enclosures of both no wider than the
    /// zone still overlap.
    Near,
    /// Neither within the piece budget, or a use has no pcurve to enclose.
    Unchecked,
}

/// A piece's box in uv: `x0..x1` by `y0..y1`.
#[derive(Clone, Copy, Debug)]
struct Bx {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}

/// Pieces [`uv_boxes_apart`] may hold before it gives up.
const MAX_BOX_PIECES: usize = 1 << 15;

/// Whether face `face`'s loops stand apart in its uv, read through enclosures of their own
/// pcurves rather than segments ([`Curve2::enclose_over`]), for a face [`uv_loops`] does not
/// read (task `CO29d`): a pcurve read exactly through a chart, or a dense traced curve. Each
/// use's interval is cut in pieces whose boxes, grown by half the zone `zone`, are kept while
/// they meet no box of another loop; pieces that do are halved. `Apart` once no two meet,
/// `Near` once two that meet are both no wider than the zone (the loops come within about
/// two zones: a touch at the resolution), `Unchecked` past [`MAX_BOX_PIECES`]. A loop is not
/// checked against itself.
pub(crate) fn uv_boxes_apart(face: Face<'_>, zone: f64) -> BoxVerdict {
    struct Piece<'c> {
        lp: usize,
        curve: &'c Curve2,
        a: f64,
        b: f64,
        bx: Bx,
    }
    let pad = 0.5 * zone;
    let boxed = |lp: usize, curve, a: f64, b: f64| {
        let p = Curve2::enclose_over(curve, a, b);
        Piece {
            lp,
            curve,
            a,
            b,
            bx: Bx {
                x0: p.x.lo - pad,
                x1: p.x.hi + pad,
                y0: p.y.lo - pad,
                y1: p.y.hi + pad,
            },
        }
    };
    let mut pieces: Vec<Piece> = Vec::new();
    for (lp, l) in face.loops().enumerate() {
        for u in l.uses() {
            match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    let (a, b) = (interval.min(), interval.max());
                    let n = 8;
                    for i in 0..n {
                        let s = a + (b - a) * f64::from(i) / f64::from(n);
                        let e = if i + 1 == n {
                            b
                        } else {
                            a + (b - a) * f64::from(i + 1) / f64::from(n)
                        };
                        pieces.push(boxed(lp, curve, s, e));
                    }
                }
                UseGeom::Point(_) => {}
            }
        }
    }
    if pieces.iter().all(|p| p.lp == 0) {
        return BoxVerdict::Apart;
    }
    loop {
        if pieces.len() > MAX_BOX_PIECES
            || pieces.iter().any(|p| {
                ![p.bx.x0, p.bx.x1, p.bx.y0, p.bx.y1]
                    .iter()
                    .all(|v| v.is_finite())
            })
        {
            return BoxVerdict::Unchecked;
        }
        // Pieces whose boxes meet a box of another loop: a sweep over x.
        let mut order: Vec<(usize, &Piece<'_>)> = pieces.iter().enumerate().collect();
        order.sort_by(|a, b| a.1.bx.x0.total_cmp(&b.1.bx.x0));
        let mut suspect = vec![false; pieces.len()];
        let mut near = false;
        let small =
            |r: &Piece<'_>| r.bx.x1 - r.bx.x0 <= 2.0 * zone && r.bx.y1 - r.bx.y0 <= 2.0 * zone;
        for (k, &(i, p)) in order.iter().enumerate() {
            for &(j, q) in order.iter().skip(k + 1) {
                if q.bx.x0 > p.bx.x1 {
                    break;
                }
                if p.lp != q.lp && q.bx.y0 <= p.bx.y1 && p.bx.y0 <= q.bx.y1 {
                    for m in [i, j] {
                        if let Some(sm) = suspect.get_mut(m) {
                            *sm = true;
                        }
                    }
                    near |= small(p) && small(q);
                }
            }
        }
        if near {
            return BoxVerdict::Near;
        }
        if !suspect.iter().any(|&s| s) {
            return BoxVerdict::Apart;
        }
        let mut next = Vec::with_capacity(pieces.len() + 64);
        for (p, s) in pieces.into_iter().zip(suspect) {
            if !s {
                next.push(p);
                continue;
            }
            let m = 0.5 * (p.a + p.b);
            if !(p.a < m && m < p.b) {
                return BoxVerdict::Unchecked;
            }
            next.push(boxed(p.lp, p.curve, p.a, m));
            next.push(boxed(p.lp, p.curve, m, p.b));
        }
        pieces = next;
    }
}
