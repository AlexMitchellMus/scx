// Written for solidcorex. Apache-2.0.
//! The cone, sphere and torus as surfaces of revolution for the distance proof and the
//! triangle sources (research 78 `ME6q`).
//!
//! Every point `x` of space has local coordinates `(a, b, h)` about the surface's axis:
//! `rho = |(a, b)|` its radius and `h` its height. The surface's meridian in the
//! `(rho, h)` half-plane is a line (cone), a circle about the origin (sphere) or a circle
//! about `(major, 0)` (torus), and the distance from `x` to the surface is the distance in
//! that half-plane to the meridian. Four facts follow, each used below.
//!
//! - **Closed forms.** The surface's own `closest` is the distance, and which points have
//!   no single foot (the axis, a sphere's centre, a torus's core circle).
//! - **One interior minimum.** The squared distance from `x` to a surface point at angle
//!   `theta` and meridian point `m` is `|x|² + |m|² - 2 h_x h_m - 2 rho_x rho_m cos(theta -
//!   theta_x)`: at fixed `m` it grows with `|theta - theta_x|` up to a half turn, so its
//!   interior minima lie in `x`'s own meridian plane, where the distance to the meridian
//!   curve has one local minimum (a line, a circle: one foot). A foot outside a face then
//!   puts the face's nearest point on its boundary, as the plane's and cylinder's do.
//! - **The meridian image of a polygon** (the bound's heart). For a convex polygon with
//!   corners `v_k` and any unit direction `u` in the `(a, b)` plane, a point `x = sum l_k
//!   v_k` has `u . x_ab <= rho(x) <= sum l_k rho(v_k)` (a norm is at least a projection and
//!   convex), and `h` is linear. So `(rho(x), h(x))` lies in the hull `H` of the points
//!   `(u . v_k,ab, h_k)` and `(rho(v_k), h_k)`, a sliver of width `O(e² / rho)` for a polygon
//!   of size `e`. The distance to the meridian curve, and the foot's `v`, are bounded over
//!   `H` by their extremes at its corners (a line's distance is affine, an angle about a
//!   point outside `H` is extreme at a corner, a distance to a point is largest at a corner
//!   and smallest at the hull's nearest point).
//! - **The feet's `u`** are extreme at the corners (the polygon's angles about the axis).
//!
//! The foot box in `(u, v)` is then proved inside a face by `side_of_cell`; a box that may
//! meet the face's boundary or its seam gets no bound here and the piece is split.

use scx_brep::Face;
use scx_curve::arcs::Arcs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{hypot, tan};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closest, Surface};

use crate::distance::distance_to_hull;

/// The `u` direction of every kind: a turn over `[0, 1]`, four quarter arcs.
const TURN: Arcs = Arcs::turn(1.0);
/// A sphere's `v`: the latitude over `[0, 1]`, two quarter arcs.
const HALF: Arcs = Arcs::half();

/// Slack on the foot box, in `u` and `v` (a share of a turn or, on a cone, of the height):
/// well above the rounding of the angles, far below any cell.
const GROW: f64 = 1e-9;

/// Which way a cell is halved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dir {
    U,
    V,
}

/// A cone, sphere or torus face's surface.
#[derive(Clone, Copy)]
pub(crate) struct Rev<'s> {
    surface: &'s Surface,
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

/// The foot box of a polygon and the largest distance of its points from their feet.
pub(crate) struct Cover {
    pub(crate) delta: f64,
    /// The uv boxes the feet lie in (more than one across a seam), each of which must be
    /// inside the face.
    pub(crate) boxes: Vec<Extent2d>,
}

/// A cell's curvature offset and the way to halve it.
pub(crate) struct Offset {
    /// Every point of the cell's surface lies within this of the polygon of its corners.
    pub(crate) sigma: f64,
    /// The direction whose halving shrinks the offset most.
    pub(crate) curved: Dir,
    /// The physically longer direction.
    pub(crate) long: Dir,
}

impl<'s> Rev<'s> {
    /// The surface as a surface of revolution; `None` for any other kind.
    pub(crate) fn of(surface: &'s Surface) -> Option<Self> {
        let (frame, sense) = match surface {
            Surface::Cone(c) => (c.frame(), c.sense()),
            Surface::Sphere(s) => (s.frame(), s.sense()),
            Surface::Torus(t) => (t.frame(), t.sense()),
            _ => return None,
        };
        Some(Self {
            surface,
            o: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z() * sense.sign(),
        })
    }

    fn local(&self, p: Point3) -> (f64, f64, f64) {
        let d = p - self.o;
        (d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }

    /// The distance from `p` to the whole surface, whether the foot is a single point (none
    /// at the axis, a sphere's centre, a torus's core circle, a cone's apex), and the
    /// foot's uv in `domain`.
    pub(crate) fn nearest(&self, p: Point3, pad: f64, domain: &Extent2d) -> (f64, bool, Point2) {
        let (a, b, h) = self.local(p);
        let rho = hypot(a, b);
        let (closest, foot) = match self.surface {
            Surface::Cone(c) => (c.closest(p), c.invert(p, Some(domain))),
            Surface::Sphere(s) => (s.closest(p), s.invert(p, Some(domain))),
            Surface::Torus(t) => (t.closest(p), t.invert(p, Some(domain))),
            _ => return (f64::INFINITY, true, Point2::new(0.0, 0.0)),
        };
        let single = matches!(closest, Closest::One(_));
        let near_singular = match self.surface {
            Surface::Sphere(_) => hypot(rho, h) <= pad,
            Surface::Torus(t) => rho <= pad || hypot(rho - t.major().mm(), h) <= pad,
            _ => rho <= pad,
        };
        (closest.distance(), !single || near_singular, foot.foot().at)
    }

    /// The direction of the surface's normal line at the foot of `p` (zero where `p` has no
    /// radial direction): only the line matters to the sources.
    pub(crate) fn normal_line(&self, p: Point3) -> Vec3 {
        let (a, b, h) = self.local(p);
        let rho = hypot(a, b);
        if rho == 0.0 {
            return Vec3::new(0.0, 0.0, 0.0);
        }
        let radial = (self.x * a + self.y * b) * (1.0 / rho);
        match self.surface {
            Surface::Sphere(_) => p - self.o,
            Surface::Torus(t) => radial * (rho - t.major().mm()) + self.z * h,
            Surface::Cone(c) => radial - self.z * tan(c.half_angle()),
            _ => Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// The first cells of a face's uv box `uv`: cut at the quarter turns of `u` (and of
    /// `v` where it is an angle), so that each cell's arcs span at most a quarter turn.
    pub(crate) fn first_cells(&self, uv: Extent2d) -> Vec<Extent2d> {
        let us = cuts(uv.x_min(), uv.x_max(), 0.25);
        let vs = match self.surface {
            Surface::Sphere(_) => cuts(uv.y_min(), uv.y_max(), 0.5),
            Surface::Torus(_) => cuts(uv.y_min(), uv.y_max(), 0.25),
            _ => vec![uv.y_min(), uv.y_max()],
        };
        let mut out = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                if let (&[u0, u1], &[v0, v1]) = (u, v)
                    && let Some(c) = Extent2d::from_bounds(u0, v0, u1, v1)
                {
                    out.push(c);
                }
            }
        }
        out
    }

    /// The corners of `cell` (`u` then `v` fastest), a surface point each.
    pub(crate) fn corners(&self, cell: &Extent2d) -> [Point3; 4] {
        let at = |u: f64, v: f64| self.surface.point(Point2::new(u, v));
        [
            at(cell.x_min(), cell.y_min()),
            at(cell.x_min(), cell.y_max()),
            at(cell.x_max(), cell.y_min()),
            at(cell.x_max(), cell.y_max()),
        ]
    }

    /// The offset of `cell`'s surface from the polygon of its corners (a planar
    /// trapezoid: the two chords of equal `v` are parallel, both square to the middle
    /// azimuth), as the sum of two sagittas bounded by `c² / 4 r`: the arc of each circle
    /// of equal `v` over its chord, at the largest radius the cell reaches, and, on a
    /// sphere or torus, the meridian arc over its chord. Cells are at most a quarter turn
    /// in each (see [`Rev::first_cells`]).
    pub(crate) fn offset(&self, cell: &Extent2d) -> Offset {
        let [c00, c01, c10, c11] = self.corners(cell);
        let rho = |p: Point3| {
            let (a, b, _) = self.local(p);
            hypot(a, b)
        };
        // The u chords at the two ends of v, and the v chords at the two ends of u.
        let (cu0, cu1) = (c00.distance(c10), c01.distance(c11));
        let (cv0, cv1) = (c00.distance(c01), c10.distance(c11));
        let (r0, r1) = (rho(c00), rho(c01));
        // The radius of the circle of equal v, largest over the cell: its ends', or the
        // outer equator's where the cell reaches it.
        let reach = match self.surface {
            Surface::Sphere(s) => {
                if cell.y_min() < 0.5 && cell.y_max() > 0.5 {
                    s.radius().mm()
                } else {
                    r0.max(r1)
                }
            }
            Surface::Torus(t) => {
                let outer = cell.y_min() < 0.0 && cell.y_max() > 0.0
                    || cell.y_min() < 1.0 && cell.y_max() > 1.0;
                if outer {
                    t.major().mm() + t.minor().mm()
                } else {
                    r0.max(r1)
                }
            }
            _ => r0.max(r1),
        };
        // sin² of half the angle of the u chord, from the end with the larger radius.
        let (cu, rr) = if r0 >= r1 { (cu0, r0) } else { (cu1, r1) };
        let sag_u = if rr > 0.0 {
            reach * (cu / (2.0 * rr)) * (cu / (2.0 * rr))
        } else {
            0.0
        };
        let tube = match self.surface {
            Surface::Sphere(s) => s.radius().mm(),
            Surface::Torus(t) => t.minor().mm(),
            _ => f64::INFINITY,
        };
        let cv = cv0.max(cv1);
        let sag_v = cv * cv / (4.0 * tube);
        let sigma = (sag_u + sag_v) * (1.0 + 1e-12);
        Offset {
            sigma,
            curved: if sag_u >= sag_v { Dir::U } else { Dir::V },
            long: if cu0.max(cu1) >= cv { Dir::U } else { Dir::V },
        }
    }

    /// An upper bound of the distance from every point of the convex `polygon` to its feet
    /// on the surface, and the uv boxes the feet lie in; `None` when the polygon reaches
    /// the axis or a singular point of the surface (see the module).
    pub(crate) fn cover(&self, polygon: &[Point3]) -> Option<Cover> {
        let locals: Vec<(f64, f64, f64)> = polygon.iter().map(|&p| self.local(p)).collect();
        let rhos: Vec<f64> = locals.iter().map(|&(a, b, _)| hypot(a, b)).collect();
        let scale = rhos
            .iter()
            .copied()
            .fold(0.0, f64::max)
            .max(locals.iter().map(|l| l.2.abs()).fold(0.0, f64::max));
        let flat: Vec<Point2> = locals.iter().map(|&(a, b, _)| Point2::new(a, b)).collect();
        let near_axis = distance_to_hull(Point2::new(0.0, 0.0), &flat);
        if near_axis.is_nan() || near_axis <= 1e-9 * scale {
            return None;
        }
        // The feet's u: the corners' angles, unwrapped to within half a turn of the first.
        let &(a0, b0, _) = locals.first()?;
        let first = TURN.of_direction(a0, b0);
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for &(a, b, _) in &locals {
            let d = TURN.of_direction(a, b) - first;
            let d = d - d.round();
            lo = lo.min(d);
            hi = hi.max(d);
        }
        let (u_lo, u_hi) = (first + lo - GROW, first + hi + GROW);
        // The meridian image's hull: the corners at their radius and at the projection on
        // the mean direction (a lower bound of it at every point of the polygon).
        let (sa, sb) = flat.iter().fold((0.0, 0.0), |(x, y), q| (x + q.x, y + q.y));
        let m = hypot(sa, sb);
        if m.is_nan() || m <= 1e-9 * scale * flat.len() as f64 {
            return None;
        }
        let (ua, ub) = (sa / m, sb / m);
        let mut image: Vec<Point2> = Vec::with_capacity(2 * locals.len());
        for (&(a, b, h), &rho) in locals.iter().zip(&rhos) {
            image.push(Point2::new(rho, h));
            image.push(Point2::new((a * ua + b * ub).max(0.0), h));
        }
        let (delta, v_lo, v_hi, v_period) = match self.surface {
            Surface::Sphere(s) => {
                let r = s.radius().mm();
                let far = image.iter().map(|q| hypot(q.x, q.y)).fold(0.0, f64::max);
                let near = distance_to_hull(Point2::new(0.0, 0.0), &image);
                if near.is_nan() || near <= 1e-9 * r {
                    return None;
                }
                let vs = image.iter().map(|q| HALF.of_direction(q.x, q.y));
                let (lo, hi) = range(vs);
                ((far - r).max(r - near).max(0.0), lo, hi, None)
            }
            Surface::Torus(t) => {
                let (big, r) = (t.major().mm(), t.minor().mm());
                let far = image
                    .iter()
                    .map(|q| hypot(q.x - big, q.y))
                    .fold(0.0, f64::max);
                let near = distance_to_hull(Point2::new(big, 0.0), &image);
                if near.is_nan() || near <= 1e-9 * r {
                    return None;
                }
                let mut it = image.iter().map(|q| TURN.of_direction(q.x - big, q.y));
                let f = it.next()?;
                let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
                for v in it {
                    let d = v - f;
                    let d = d - d.round();
                    lo = lo.min(d);
                    hi = hi.max(d);
                }
                ((far - r).max(r - near).max(0.0), f + lo, f + hi, Some(()))
            }
            Surface::Cone(c) => {
                let (r0, k) = (c.radius().mm(), tan(c.half_angle()));
                let norm = hypot(1.0, k);
                let side = |q: &Point2| (q.x - r0 - k * q.y).abs() / norm;
                let far = image.iter().map(side).fold(0.0, f64::max);
                let vs = image.iter().map(|q| ((q.x - r0) * k + q.y) / (k * k + 1.0));
                let (lo, hi) = range(vs);
                // A foot past the apex is the apex: no bound there.
                let radius_lo = if k > 0.0 { r0 + k * lo } else { r0 + k * hi };
                if radius_lo.is_nan() || radius_lo <= 1e-9 * scale {
                    return None;
                }
                (far, lo, hi, None)
            }
            _ => return None,
        };
        let (v_lo, v_hi) = (
            v_lo - GROW * (1.0 + v_lo.abs()),
            v_hi + GROW * (1.0 + v_hi.abs()),
        );
        let us = wrapped(u_lo, u_hi);
        let vs = if v_period.is_some() {
            wrapped(v_lo, v_hi)
        } else {
            vec![(v_lo, v_hi)]
        };
        let mut boxes = Vec::with_capacity(us.len() * vs.len());
        for &(u0, u1) in &us {
            for &(v0, v1) in &vs {
                boxes.push(Extent2d::from_bounds(u0, v0, u1, v1)?);
            }
        }
        Some(Cover { delta, boxes })
    }

    /// Whether `face`'s feet boxes of `polygon` are all inside it, and the bound.
    pub(crate) fn covered(&self, face: Face<'_>, polygon: &[Point3]) -> Option<f64> {
        let c = self.cover(polygon)?;
        c.boxes
            .iter()
            .all(|&b| face.side_of_cell(b) == Some(scx_brep::UvSide::Inside))
            .then_some(c.delta)
    }
}

/// The least and greatest of `values`.
fn range(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
        (lo.min(v), hi.max(v))
    })
}

/// `[lo, hi]` of a periodic parameter (period 1) as pieces inside `[0, 1]`.
fn wrapped(lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let shift = lo.floor();
    let (lo, hi) = (lo - shift, hi - shift);
    if hi <= 1.0 {
        vec![(lo, hi)]
    } else {
        vec![(lo, 1.0), (0.0, hi - 1.0)]
    }
}

/// The breaks of `[lo, hi]` at multiples of `step`.
fn cuts(lo: f64, hi: f64, step: f64) -> Vec<f64> {
    let mut out = vec![lo];
    let mut k = (lo / step).floor() + 1.0;
    while k * step < hi {
        out.push(k * step);
        k += 1.0;
    }
    out.push(hi);
    out
}
