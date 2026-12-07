// Written for solidcorex. Apache-2.0.
//! Whether one cubic segment is a piece of another (PF1640): the pin's `Seg2::cubic_contains`
//! (`prism/profile.rs`, #21076), which SolidCraft uses to find the sketch spline a trimmed
//! profile span came from.
//!
//! | pin | scx | difference |
//! |---|---|---|
//! | `Seg2::cubic_contains(&self, piece)` | [`Segment::contains_piece`] | none: same candidates (Bernstein roots of one coordinate), same blossom test, same tolerance |

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};

use crate::Segment;

/// The pin's root search for an end of the piece (`cubic_contains` passes depth 48 and a
/// work budget of 128 halvings to `bernstein_roots`).
const END_ROOTS: RootLimits = RootLimits {
    depth: 48,
    subdivisions: 128,
};

impl Segment {
    /// Whether `piece` is the restriction of this [`Segment::Cubic`] to a nonempty interval of
    /// `[0, 1]`, in either direction, within control-point roundoff (at most 1e-9 mm): the
    /// pin's `Seg2::cubic_contains` (#21076). False unless both are cubics.
    ///
    /// A root of one coordinate (the one that changes fastest along the piece at that end)
    /// only proposes a parameter for each end of the piece, the span's ends `0` and `1`
    /// always among them; the piece is accepted only when the four controls of the
    /// restriction to `[u, v]`, read off the cubic's blossom as `B(u,u,u)`, `B(u,u,v)`,
    /// `B(u,v,v)`, `B(v,v,v)`, all lie within the tolerance of the piece's controls. By the
    /// convex hull property that bounds the whole piece against the restriction. A root
    /// search that runs out of halvings only leaves more candidates; each is still checked
    /// by the blossom, so the answer never rests on an unchecked root.
    ///
    /// The tolerance is the pin's: 128 units of roundoff at the span's largest coordinate
    /// (at least 1), capped at 1e-9.
    #[must_use]
    pub fn contains_piece(&self, piece: &Segment) -> bool {
        let (
            Self::Cubic {
                start: p0,
                c1: p1,
                c2: p2,
                end: p3,
            },
            Self::Cubic {
                start: a,
                c1: b,
                c2: c,
                end: d,
            },
        ) = (*self, *piece)
        else {
            return false;
        };
        let controls = [p0, p1, p2, p3];
        let Some(hull) = Extent2d::hull(controls) else {
            return false;
        };
        let scale = hull
            .min()
            .to_vec()
            .length()
            .max(hull.max().to_vec().length())
            .max(1.0);
        // The pin's tolerance (`cubic_contains`): 128 roundoff units of the span, at most 1e-9.
        let tol = (128.0 * f64::EPSILON * scale).min(1e-9);
        if !hull.contains_point(a, tol) || !hull.contains_point(d, tol) {
            return false;
        }
        // The span's parameters where the chosen coordinate meets `p`'s.
        let params = |p: Point2, tangent: Vec2| {
            // Invert the coordinate that changes fastest at this end of the piece: the wider
            // coordinate of the whole span can turn here and lose the parameter to rounding
            // while the other still tells nearby points apart.
            let direction = if tangent.x == 0.0 && tangent.y == 0.0 {
                hull.size()
            } else {
                tangent
            };
            let coord = |q: Point2| {
                if direction.x.abs() >= direction.y.abs() {
                    q.x
                } else {
                    q.y
                }
            };
            // The span's ends are candidates too: a crossing there can differ by roundoff in
            // the chosen coordinate.
            let mut roots = vec![0.0, 1.0];
            roots.extend(
                bernstein_roots(&controls.map(|q| coord(q) - coord(p)), 0.0, 1.0, END_ROOTS).places,
            );
            roots
        };
        let ends = params(d, d - c);
        // The cubic's blossom: restricting to [u, v] gives B(u,u,u), B(u,u,v), B(u,v,v),
        // B(v,v,v), equally for a reversed interval (u > v).
        let blossom = |s: f64, t: f64, u: f64| {
            let ab = p0.lerp(p1, s);
            let bc = p1.lerp(p2, s);
            let cd = p2.lerp(p3, s);
            ab.lerp(bc, t).lerp(bc.lerp(cd, t), u)
        };
        params(a, b - a).into_iter().any(|u| {
            blossom(u, u, u).distance(a) <= tol
                && ends.iter().copied().any(|v| {
                    u != v
                        && blossom(v, v, v).distance(d) <= tol
                        && blossom(u, u, v).distance(b) <= tol
                        && blossom(u, v, v).distance(c) <= tol
                })
        })
    }
}
