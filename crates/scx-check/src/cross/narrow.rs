// Written for solidcorex. Apache-2.0.
//! Narrow ends (row `PF1811`; the `cross` module doc, "Narrow ends").
//!
//! A face whose box has, along one direction, a boundary edge's pcurve on each of its two
//! opposite sides (a chamfer between its two rails) is narrow where those sides come close
//! in space: at an end of the box where the surface collapses (the rails meeting at a
//! vertex), the face across is no wider than twice the allowance. There every point of the
//! face lies within the allowance of a boundary edge, so no crossing reaches into it: no
//! common point whose parameters on this face lie there scores past the allowance, whatever
//! the other face.
//!
//! **The proof.** Let the sides be `c = c0` and `c = c1` of the box in one coordinate, each
//! carrying the pcurve of a curve edge of the face (not a seam), its enclosure within `off`
//! of the side, and running along the other coordinate `a` over a stretch its two ends'
//! enclosures cover (the pcurve is continuous, so it takes every `a` between its ends). Over
//! the end `R = [a*, a1] x [c0, c1]` of the box (or `[a0, a*] x [c0, c1]`), a point
//! `S(a, c)` lies along the iso-line of `a` within `min(c - c0, c1 - c) + off` of a point
//! of a side's pcurve, at the same `a` or within `gap` of it (the side's stretch falling
//! short of the box's end by its rounding). So the point lies within
//! `((c1 - c0) / 2 + off) |S_c| + gap |S_a|` of the pcurve's image, the speeds certified
//! over `R` (the segment in `uv` lies in `R`), and the image lies within the face's
//! accuracy of the edge. Where that bound plus the accuracy is within the allowance, no
//! point of `R` lies deeper into the face than the allowance: its signed distance to the
//! boundary is no more than its distance to an edge.
//!
//! **The end** is found from the geometry before anything is asked: first the strip at the
//! box's end one [`FIRST_SHARE`] of the box long (a speed past the bound there leaves no end
//! to find), then `a*` by bisection toward the far end of the sides' stretches, each step a
//! certified bound over the region. The bound only shrinks as `R` does, so the bisection
//! keeps the widest end proved to its last step. A choice of method (the proof holds for any
//! `a*` it proves), not a tolerance.

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::band::speeds;

/// The share of the box along its sides that the first, shortest end tried spans.
const FIRST_SHARE: f64 = 1.0 / 1024.0;

/// The bisection steps toward the widest end.
const STEPS: usize = 32;

/// The ends of `uv`, the box of `face` on `surface` (as the pair is asked), in which every
/// point of the face lies within `room` (the allowance less the face's accuracy) of a
/// boundary edge (module doc); empty where there is none or the budget runs out.
pub(super) fn ends(
    face: Face<'_>,
    surface: &Surface,
    uv: Extent2d,
    room: f64,
    budget: &mut Budget,
) -> Vec<Extent2d> {
    let mut out = Vec::new();
    if room.is_nan() || room <= 0.0 {
        return out;
    }
    let (x, y) = ((uv.x_min(), uv.x_max()), (uv.y_min(), uv.y_max()));
    // `k` is the coordinate the sides are constant in (`c`), the other the one they run
    // along (`a`).
    for (k, (c0, c1), (a0, a1)) in [(0, x, y), (1, y, x)] {
        if c0 >= c1 || a0 >= a1 {
            continue;
        }
        // Each side's stretches along `a` and offsets across, from the face's curve-edge
        // uses on it.
        let mut on = [Vec::new(), Vec::new()];
        for l in face.loops() {
            for u in l.uses() {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    continue;
                };
                // A seam's pcurve is no boundary in space, nor a collapsed edge's.
                if u.edge().uses().all(|w| w.face().id() == face.id())
                    || !matches!(u.edge().shape(), EdgeShape::Curve { .. })
                {
                    continue;
                }
                let e = curve.enclose_over(interval.min(), interval.max());
                let (ends, across) = {
                    let p = curve.point_over(Ivl::new(interval.min(), interval.min()));
                    let q = curve.point_over(Ivl::new(interval.max(), interval.max()));
                    if k == 0 {
                        ([p.y, q.y], e.x)
                    } else {
                        ([p.x, q.x], e.y)
                    }
                };
                // The stretch every `a` of which the pcurve takes: between its ends.
                let (lo, hi) = if ends[0].mid() <= ends[1].mid() {
                    (ends[0].hi, ends[1].lo)
                } else {
                    (ends[1].hi, ends[0].lo)
                };
                if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
                    continue;
                }
                for (side, c) in on.iter_mut().zip([c0, c1]) {
                    let off = (across.hi - c).abs().max((across.lo - c).abs());
                    if off.is_finite() && off < 0.5 * (c1 - c0) {
                        side.push((lo, hi, off));
                    }
                }
            }
        }
        for high in [false, true] {
            // The stretch of each side reaching this end of the box: the one coming nearest.
            let best = |side: &Vec<(f64, f64, f64)>| {
                side.iter().copied().min_by(|x, y| {
                    let gap = |s: &(f64, f64, f64)| if high { a1 - s.1 } else { s.0 - a0 };
                    gap(x).total_cmp(&gap(y))
                })
            };
            let (Some(s0), Some(s1)) = (best(&on[0]), best(&on[1])) else {
                continue;
            };
            let gap = if high {
                (a1 - s0.1).max(a1 - s1.1)
            } else {
                (s0.0 - a0).max(s1.0 - a0)
            }
            .max(0.0);
            let off = s0.2.max(s1.2);
            // The farthest the end may reach: where both sides' stretches still run.
            let far = if high { s0.0.max(s1.0) } else { s0.1.min(s1.1) };
            let region = |at: f64| {
                if high {
                    region_of(k, (at, a1), (c0, c1))
                } else {
                    region_of(k, (a0, at), (c0, c1))
                }
            };
            let holds = |at: f64, budget: &mut Budget| -> Option<bool> {
                budget.charge(1).ok()?;
                let r = region(at)?;
                let [su, sv] = speeds(surface, r)?;
                let (sc, sa) = if k == 0 { (su, sv) } else { (sv, su) };
                let bound = (Ivl::from(0.5 * (c1 - c0)) + Ivl::from(off)) * Ivl::from(sc)
                    + Ivl::from(gap) * Ivl::from(sa);
                Some(bound.hi <= room)
            };
            let first = if high {
                a1 - FIRST_SHARE * (a1 - a0)
            } else {
                a0 + FIRST_SHARE * (a1 - a0)
            };
            // The first end must lie within the sides' stretches, so that a point past a
            // stretch's end (by `gap`) reaches it inside the end.
            let near = if high { s0.1.min(s1.1) } else { s0.0.max(s1.0) };
            if (high && (first < far || first > near)) || (!high && (first > far || first < near)) {
                continue;
            }
            match holds(first, budget) {
                Some(true) => {}
                Some(false) => continue,
                None => return out,
            }
            // Bisection between the proved `inside` and the farthest `outside`.
            let (mut inside, mut outside) = (first, far);
            match holds(far, budget) {
                Some(true) => inside = far,
                Some(false) => {
                    for _ in 0..STEPS {
                        let mid = 0.5 * (inside + outside);
                        if mid == inside || mid == outside {
                            break;
                        }
                        match holds(mid, budget) {
                            Some(true) => inside = mid,
                            Some(false) => outside = mid,
                            None => return out,
                        }
                    }
                }
                None => return out,
            }
            if let Some(r) = region(inside) {
                out.push(r);
            }
        }
    }
    out
}

/// The box `[a0, a1]` along coordinate `1 - k` and `[c0, c1]` along `k`.
fn region_of(k: usize, (a0, a1): (f64, f64), (c0, c1): (f64, f64)) -> Option<Extent2d> {
    if k == 0 {
        Extent2d::from_bounds(c0, a0, c1, a1)
    } else {
        Extent2d::from_bounds(a0, c0, a1, c1)
    }
}

/// `bx` less every end of `ends` that spans it across: an end runs across the whole face
/// box, so what is left is one box, or none.
pub(super) fn less(bx: Extent2d, ends: &[Extent2d]) -> Option<Extent2d> {
    ends.iter().try_fold(bx, |b, e| {
        // The end spans the box in `u` (it cuts `v`) or in `v` (it cuts `u`).
        if e.x_min() <= b.x_min() && e.x_max() >= b.x_max() {
            if e.y_min() <= b.y_min() {
                Extent2d::from_bounds(b.x_min(), b.y_min().max(e.y_max()), b.x_max(), b.y_max())
            } else if e.y_max() >= b.y_max() {
                Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max(), b.y_max().min(e.y_min()))
            } else {
                Some(b)
            }
        } else if e.y_min() <= b.y_min() && e.y_max() >= b.y_max() {
            if e.x_min() <= b.x_min() {
                Extent2d::from_bounds(b.x_min().max(e.x_max()), b.y_min(), b.x_max(), b.y_max())
            } else if e.x_max() >= b.x_max() {
                Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max().min(e.x_min()), b.y_max())
            } else {
                Some(b)
            }
        } else {
            Some(b)
        }
        .filter(|x| x.x_min() < x.x_max() && x.y_min() < x.y_max())
    })
}

/// Whether the part of `bx` in the face's box `face` (where every point of the face has its
/// parameters) lies wholly in one of `ends`.
pub(super) fn within(bx: Extent2d, (ends, face): (&[Extent2d], Extent2d)) -> bool {
    if ends.is_empty() {
        return false;
    }
    let Some(part) = Extent2d::from_bounds(
        bx.x_min().max(face.x_min()),
        bx.y_min().max(face.y_min()),
        bx.x_max().min(face.x_max()),
        bx.y_max().min(face.y_max()),
    ) else {
        // Nothing of the face in the box (the bounds are finite: an `Extent2d`'s are).
        return true;
    };
    ends.iter().any(|e| part.is_contained_by(e, 0.0))
}

/// How far the narrow end holding the pcurve's point at `t` reaches from `at` (the edge's
/// point there), read at three points of the end's inner side; `None` where no end holds
/// it. A sizing only (`band` module doc), so point readings serve.
pub(super) fn reach(
    surface: &Surface,
    pcurve: &Curve2,
    t: f64,
    at: Point3,
    (ends, face): (&[Extent2d], Extent2d),
) -> Option<f64> {
    let p = pcurve.point(t);
    let p = Point2::new(
        p.x.clamp(face.x_min(), face.x_max()),
        p.y.clamp(face.y_min(), face.y_max()),
    );
    let e = ends.iter().find(|e| e.contains_point(p, 0.0))?;
    // The inner side: the one not on the face box's side.
    let side: [Point2; 2] = if e.x_min() > face.x_min() {
        [
            Point2::new(e.x_min(), e.y_min()),
            Point2::new(e.x_min(), e.y_max()),
        ]
    } else if e.x_max() < face.x_max() {
        [
            Point2::new(e.x_max(), e.y_min()),
            Point2::new(e.x_max(), e.y_max()),
        ]
    } else if e.y_min() > face.y_min() {
        [
            Point2::new(e.x_min(), e.y_min()),
            Point2::new(e.x_max(), e.y_min()),
        ]
    } else {
        [
            Point2::new(e.x_min(), e.y_max()),
            Point2::new(e.x_max(), e.y_max()),
        ]
    };
    let [q0, q1] = side;
    let mid = Point2::new(0.5 * (q0.x + q1.x), 0.5 * (q0.y + q1.y));
    Some(
        [q0, mid, q1]
            .into_iter()
            .map(|q| (surface.point(q) - at).length())
            .fold(f64::INFINITY, f64::min),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bx(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
    }

    #[test]
    fn an_end_spanning_the_box_cuts_it_and_one_inside_does_not() {
        let face = bx(0.0, -1.0, 1.0, 0.0);
        let end = bx(0.9, -1.0, 1.0, 0.0);
        assert_eq!(less(face, &[end]), Some(bx(0.0, -1.0, 0.9, 0.0)));
        // An end not spanning the box across leaves it whole.
        assert_eq!(less(face, &[bx(0.9, -0.5, 1.0, 0.0)]), Some(face));
        // The whole box in an end leaves nothing.
        assert_eq!(less(bx(0.95, -1.0, 1.0, 0.0), &[end]), None);
    }

    #[test]
    fn a_piece_within_an_end_is_read_on_the_face_box() {
        let face = bx(0.0, -1.0, 1.0, 0.0);
        let end = bx(0.9, -1.0, 1.0, 0.0);
        // A piece's box rounded past the face box's side still lies in the end.
        assert!(within(bx(0.95, -0.5, 1.0 + 4e-16, -0.4), (&[end], face)));
        assert!(!within(bx(0.85, -0.5, 0.95, -0.4), (&[end], face)));
        assert!(!within(bx(0.95, -0.5, 1.0, -0.4), (&[], face)));
    }
}
