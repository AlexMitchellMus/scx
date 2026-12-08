// Written for solidcorex. Apache-2.0.
//! A round ended on a curved end face's surface continued (rows PF1997, PF2014): the pin's
//! `cut_fillet_at_open_end` with a `continued_surface` (`fillet_cliff_overflow.rs`), here for
//! [`crate::crease`]'s regions.
//!
//! **The pin's method**: the end face's surface, continued as itself past the fillet (a
//! cylinder, cone, sphere or torus; any other non-planar face is refused), sections each
//! fillet face; the section nearest the end vertex splits it, and the piece beyond the end
//! (the one not holding the edge's middle) is deleted.
//!
//! **Here** the round's region (the material between the round and its edge) is cut by the
//! solid the end face's surface bounds ([`EndSolid`]): less that solid where the edge runs
//! outside it (the body past the end face is the solid, as at a boss), or kept inside it where
//! the edge runs inside (the body past the end face is outside, as at a bore). The region's
//! end plane square to the edge ([`EndWall::cut`]) is placed so that the surface, not the
//! plane, ends every line of the region along the edge:
//! - **outside** (less the solid): each such line meets the solid in one interval, the solid
//!   being convex; the plane lies inside every interval (past the latest exit and before the
//!   earliest entry), so the region keeps exactly its part before the surface, and nothing of
//!   the solid lies between the surface and the edge (the piece the pin keeps).
//! - **inside** (kept in the solid): the plane lies past the farthest point of the solid any
//!   such line can reach ([`EndSolid::reach`]); a line leaves a convex solid once, so nothing
//!   is kept past the surface. The region's other end must lie inside the solid too
//!   ([`EndWall::holds`]), else the solid would cut the round there as well.
//!
//! Each line's interval is a quadratic's (exact for these surfaces). The region's lines run
//! through the section's convex hull ([`EndWall::cut`]'s `hull`); over a convex hull the
//! entry depth is concave and the exit depth convex in the line's foot (the solid is convex),
//! so the hull's corners bound both: the plane found from the corners holds for every line.
//!
//! Taken: a cylinder, a cone (one nappe, its solid up to the apex) and a sphere. A torus's
//! solid is not convex (a line can meet it twice), and a NURBS face does not continue as
//! itself in the pin either: both are `None` here, and the end stays crowded.

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::MakeError;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// How far past the region along its axis a cylinder's or a cone's solid runs at each end,
/// so that its caps stand clear of the region (the unit [`crate::crease`]'s end walls took
/// before PF2014).
const PAST: f64 = 1.0;

/// The solid one of a curved end face's surfaces bounds, continued as itself.
#[derive(Clone, Copy, Debug)]
pub(crate) enum EndSolid {
    /// The solid cylinder about the axis through `foot` along the unit `axis`.
    Cylinder {
        foot: Point3,
        axis: Vec3,
        radius: f64,
    },
    /// The solid cone from `apex` along the unit `axis` (its nappe holding the face), its
    /// radius `slope` times the length along the axis.
    Cone {
        apex: Point3,
        axis: Vec3,
        slope: f64,
    },
    /// The solid ball.
    Sphere { centre: Point3, radius: f64 },
}

impl EndSolid {
    /// The solid `s` bounds, for the kinds the module takes.
    pub(crate) fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Cylinder(c) => Some(Self::Cylinder {
                foot: c.frame().origin(),
                axis: c.frame().z().into(),
                radius: c.radius().mm(),
            }),
            Surface::Cone(c) => {
                let (apex, axis, slope) = crate::crease::apex_axis(c)?;
                Some(Self::Cone { apex, axis, slope })
            }
            Surface::Sphere(s) => Some(Self::Sphere {
                centre: s.frame().origin(),
                radius: s.radius().mm(),
            }),
            _ => None,
        }
    }

    /// The interval of `t` where `o + t d` lies inside the solid (an end may be infinite for
    /// a cone): the quadratic `A t^2 + B t + C <= 0` of the surface's implicit form, on the
    /// cone's own nappe. `None` where the line misses the solid or only touches it.
    pub(crate) fn chord(&self, o: Point3, d: Vec3) -> Option<[f64; 2]> {
        let perp = |w: Vec3, z: Vec3| w - z * w.dot(z);
        let (a, b, c) = match *self {
            Self::Cylinder { foot, axis, radius } => {
                let (e, pd) = (perp(o - foot, axis), perp(d, axis));
                (pd.dot(pd), 2.0 * e.dot(pd), e.dot(e) - radius * radius)
            }
            Self::Sphere { centre, radius } => {
                let e = o - centre;
                (d.dot(d), 2.0 * e.dot(d), e.dot(e) - radius * radius)
            }
            Self::Cone { apex, axis, slope } => {
                let e = o - apex;
                let (pe, pd) = (perp(e, axis), perp(d, axis));
                let (ez, dz, k2) = (e.dot(axis), d.dot(axis), slope * slope);
                (
                    pd.dot(pd) - k2 * dz * dz,
                    2.0 * (pe.dot(pd) - k2 * ez * dz),
                    pe.dot(pe) - k2 * ez * ez,
                )
            }
        };
        let disc = b * b - 4.0 * a * c;
        if !(disc > 0.0 && a != 0.0) {
            return None;
        }
        // the roots, without cancellation
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        let (r0, r1) = (q / a, c / q);
        let (lo, hi) = (r0.min(r1), r0.max(r1));
        if !(lo.is_finite() && hi.is_finite()) {
            return None;
        }
        if a > 0.0 {
            // inside between the roots: for a cone, on the face's nappe where its middle is
            let mid = o + d * (0.5 * (lo + hi));
            let ours = match *self {
                Self::Cone { apex, axis, .. } => (mid - apex).dot(axis) > 0.0,
                _ => true,
            };
            return ours.then_some([lo, hi]);
        }
        // a cone's line steeper than its sides (only a cone's `a` can be negative): inside
        // before the first root and past the second, one ray in each nappe; the ray running
        // up the axis is the face's nappe's
        let Self::Cone { axis, .. } = *self else {
            return None;
        };
        Some(if d.dot(axis) > 0.0 {
            [hi, f64::INFINITY]
        } else {
            [f64::NEG_INFINITY, lo]
        })
    }

    /// A bound on `|t|` for every point `at + q + t d` inside the solid with `|q| <= w`, where
    /// `at` lies on the surface and `d` is a unit: the solid's farthest reach from `at` along
    /// such lines. Within `2 R` of `at` for a ball; for a cylinder the distance from the axis
    /// grows by `sin` of the line's angle to it per unit `t`, so `t sin <= 2 R + w`; for a cone
    /// that distance must stay within `slope` times the length along the axis, so
    /// `t (sin - slope |cos|) <= 2 R + w (1 + slope)` with `R` the radius at `at`. `None` where
    /// a line may run inside for ever (along a cylinder's axis, or within a cone's opening).
    pub(crate) fn reach(&self, at: Point3, w: f64, d: Vec3) -> Option<f64> {
        let reach = match *self {
            Self::Sphere { radius, .. } => 2.0 * radius + w,
            Self::Cylinder { axis, radius, .. } => {
                let sin = (d - axis * d.dot(axis)).length();
                (2.0 * radius + w) / sin
            }
            Self::Cone { apex, axis, slope } => {
                let (cos, sin) = (d.dot(axis), (d - axis * d.dot(axis)).length());
                let room = sin - slope * cos.abs();
                if room <= 0.0 {
                    return None;
                }
                let rv = slope * (at - apex).dot(axis);
                (2.0 * rv + w * (1.0 + slope)) / room
            }
        };
        reach.is_finite().then_some(reach)
    }

    /// The solid made finite over the box `b`: a cylinder or cone `PAST` beyond `b` along its
    /// axis each way (the cone from its apex at the most), the whole ball. `None` where the
    /// box lies wholly behind a cone's apex.
    ///
    /// # Errors
    ///
    /// The maker's.
    pub(crate) fn made(&self, b: &Extent3d, cx: &mut Cx<'_>) -> Result<Option<Brep>, MakeError> {
        let span = |o: Point3, axis: Vec3| {
            b.corners()
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let t = (*q - o).dot(axis);
                    (lo.min(t), hi.max(t))
                })
        };
        let hints = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
        let made = match *self {
            Self::Cylinder { foot, axis, radius } => {
                let (lo, hi) = span(foot, axis);
                let Some(frame) = Frame::toward_first(foot + axis * (lo - PAST), axis, &hints)
                else {
                    return Ok(None);
                };
                scx_make::cylinder(
                    &frame,
                    Length::from_mm(radius),
                    Length::from_mm(hi - lo + 2.0 * PAST),
                    cx,
                )?
                .body
            }
            Self::Cone { apex, axis, slope } => {
                let (lo, hi) = span(apex, axis);
                let (lo, hi) = ((lo - PAST).max(0.0), hi + PAST);
                if hi <= 0.0 {
                    return Ok(None);
                }
                let Some(frame) = Frame::toward_first(apex + axis * lo, axis, &hints) else {
                    return Ok(None);
                };
                scx_make::cone(
                    &frame,
                    [Length::from_mm(slope * lo), Length::from_mm(slope * hi)],
                    Length::from_mm(hi - lo),
                    cx,
                )?
                .body
            }
            Self::Sphere { centre, radius } => {
                let Some(frame) = Frame::toward_first(centre, hints[1], &hints) else {
                    return Ok(None);
                };
                scx_make::sphere(&frame, Length::from_mm(radius), cx)?.body
            }
        };
        Ok(Some(made))
    }
}

/// A region's end on a curved end face's surface continued ([`crate::crease`]'s
/// `Cut::end_wall`): the solid, whether the region is kept inside it, and the lines through
/// the section's hull's corners, from the end vertex along the edge into it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct EndWall {
    pub(crate) solid: EndSolid,
    /// The edge runs inside the solid: the region is kept inside it (else less it).
    pub(crate) inside: bool,
    /// The end vertex's point and the unit direction from it along the edge.
    at: Point3,
    d: Vec3,
    /// The section's hull's corners, from the edge (a triangle repeats its last).
    hull: [Vec3; 4],
}

impl EndWall {
    /// The end wall at `at` (the end vertex, on the surface `s`) of a round whose edge runs
    /// from it along the unit `d`, its section within the convex hull of `hull` (offsets from
    /// the edge, square to it), and how far along `d` from `at` the region's end plane stands
    /// (negative: past the vertex). `None` for a surface the module does not take, an edge
    /// along the surface, or where the surface does not end every line of the region (the
    /// section reaches past the solid, or the plane cannot lie in every line's interval).
    pub(crate) fn cut(s: &Surface, at: Point3, d: Vec3, hull: [Vec3; 4]) -> Option<(Self, f64)> {
        let solid = EndSolid::of(s)?;
        // which side the edge runs on: its own line meets the surface at `at`, t = 0
        let [lo, hi] = solid.chord(at, d)?;
        let inside = lo + hi > 0.0;
        let w = hull.iter().fold(0.0_f64, |m, q| m.max(q.length()));
        let plane = if inside {
            // past the farthest point of the solid any line reaches
            -(solid.reach(at, w, d)? + w)
        } else {
            // inside every line's interval: past the latest exit, before the earliest entry.
            // As near the entries as their own spread (the corners' entries differ by how far
            // the surface falls away over the section), so the region and the solid run no
            // deeper into each other than the end needs; midway to the exits where that is
            // past them
            let (mut exit, mut entry, mut last) =
                (f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
            for q in hull {
                let [lo, hi] = solid.chord(at + q, d)?;
                exit = exit.max(lo);
                entry = entry.min(hi);
                last = last.max(hi);
            }
            if !(exit < entry && entry < last && last.is_finite()) {
                return None;
            }
            let near = entry - (last - entry);
            if near > exit {
                near
            } else {
                0.5 * (exit + entry)
            }
        };
        Some((
            Self {
                solid,
                inside,
                at,
                d,
                hull,
            },
            plane,
        ))
    }

    /// Whether the region's other end, on the plane through `at` of normal `n`, lies inside
    /// the solid on every line through the hull's corners: always for a region less the
    /// solid; for one kept inside it, each line's interval must run from the end vertex's
    /// side up to that plane (the entry depth being concave over the hull, its corners
    /// decide).
    pub(crate) fn holds(&self, at: Point3, n: Vec3) -> bool {
        if !self.inside {
            return true;
        }
        let den = self.d.dot(n);
        if den == 0.0 {
            return false;
        }
        self.hull.iter().all(|q| {
            let o = self.at + *q;
            let t = (at - o).dot(n) / den;
            self.solid.chord(o, self.d).is_some_and(|[_, hi]| t < hi)
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    /// Each kind's chord against its closed form: a ball's through its centre is its
    /// diameter, a cylinder's square to its axis at offset `h` is `2 sqrt(R^2 - h^2)`, a
    /// cone's along its axis at offset 1 runs from height `1 / k` for ever, and across it at
    /// height `z` spans `2 k z`.
    #[test]
    fn chords_are_the_closed_forms() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let ball = EndSolid::Sphere {
            centre: o,
            radius: 3.0,
        };
        let [lo, hi] = ball.chord(Point3::new(-10.0, 0.0, 0.0), x).unwrap();
        assert!(near(lo, 7.0) && near(hi, 13.0), "{lo} {hi}");
        assert!(ball.chord(Point3::new(-10.0, 3.0, 0.0), x).is_none());
        let cyl = EndSolid::Cylinder {
            foot: o,
            axis: z,
            radius: 5.0,
        };
        let [lo, hi] = cyl.chord(Point3::new(-10.0, 3.0, 7.0), x).unwrap();
        assert!(near(hi - lo, 8.0), "{lo} {hi}");
        let cone = EndSolid::Cone {
            apex: o,
            axis: z,
            slope: 0.5,
        };
        let [lo, hi] = cone.chord(Point3::new(1.0, 0.0, -2.0), z).unwrap();
        assert!(near(lo, 4.0) && hi == f64::INFINITY, "{lo} {hi}");
        // run down the axis: the face's nappe lies behind
        let [lo, hi] = cone.chord(Point3::new(1.0, 0.0, -2.0), -z).unwrap();
        assert!(lo == f64::NEG_INFINITY && near(hi, -4.0), "{lo} {hi}");
        let [lo, hi] = cone.chord(Point3::new(-10.0, 0.0, 4.0), x).unwrap();
        assert!(near(lo, 8.0) && near(hi, 12.0), "{lo} {hi}");
        assert!(cone.chord(Point3::new(-10.0, 0.0, -4.0), x).is_none());
    }

    /// A ball's end wall: an edge running out of the ball is cut less it, the plane within
    /// every hull line's chord; one running in is kept inside it, the plane past its reach.
    #[test]
    fn the_end_plane_lies_where_the_surface_ends_every_line() {
        let s = Surface::Sphere(
            scx_surface::Sphere::new(
                Frame::WORLD,
                Length::from_mm(10.0),
                scx_num::frame::Sense::Forward,
            )
            .unwrap(),
        );
        let at = Point3::new(10.0, 0.0, 0.0);
        let hull = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        let out = Vec3::new(1.0, 0.0, 0.0);
        let (w, t) = EndWall::cut(&s, at, out, hull).unwrap();
        assert!(!w.inside);
        for q in hull {
            let [lo, hi] = w.solid.chord(at + q, out).unwrap();
            assert!(lo < t && t < hi, "{lo} {t} {hi}");
        }
        assert!(w.holds(at + out * 5.0, out));
        let (w, t) = EndWall::cut(&s, at, -out, hull).unwrap();
        assert!(w.inside);
        assert!(t <= -20.0, "{t}");
        assert!(w.holds(at - out * 5.0, out));
        assert!(!w.holds(at - out * 25.0, out));
        // a section wider than the ball: the far corner's line misses it
        let wide = [hull[0], Vec3::new(0.0, 12.0, 0.0), hull[2], hull[2]];
        assert!(EndWall::cut(&s, at, out, wide).is_none());
    }
}
