// Written for solidcorex. Apache-2.0.
//! The forward truth check of a round closed at a tangent vertex (research 80 `BL52d`,
//! `BL52e`).
//!
//! A closing piece's recorded accuracy is a backward bound (`Claim::BackwardTangent`): the
//! balls stand within it of tangent to both supports. Near an ill-conditioned tangent end
//! that does not bound how far the surface is from the true one. So every built body with
//! such a face is checked forward here, against the exact rolling-ball envelope.
//!
//! **The truth.** For two cylinder supports of radii `a1`, `a2` and a ball of radius `r`,
//! the ball's centre runs on the intersection of the offset cylinders `a1 ± r`, `a2 ± r` (the
//! spine), solved in closed form: one angle on the first offset cylinder, then a quadratic
//! along its axis. A point `p` of the round is off the envelope by `|dist(p, spine) - r|`.
//! Each closing face takes the offset signs its middle agrees with. A rail point (the grid's
//! `v` ends) must also lie on one of the cylinders.
//!
//! **The grid.** `U` rows graded cubically toward both `u` ends, where the tangent end is,
//! by `V` columns. A body with a closing face on supports other than two cylinders has no
//! truth here, and fails.

use scx_brep::Brep;
use scx_num::domain::ParamDomain;
use scx_num::fmath::{cos, sin};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Surface};

/// Rows along `u`, graded toward both ends.
const U: usize = 400;
/// Columns across `v`.
const V: usize = 8;
/// Spine samples on each root before the refinement.
const SPINE: usize = 720;

/// A cylinder: a point of its axis, the unit axis, the radius.
type Cyl = (Point3, Vec3, f64);

/// Checks every closing face of `body`, a round of radius `r`, within `zone` of the exact
/// envelope.
///
/// # Errors
///
/// Which face is off, by how much, or why it has no truth here.
pub(super) fn check(body: &Brep, r: Option<f64>, zone: f64) -> Result<(), String> {
    let closing: Vec<_> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Procedural(p) => {
                matches!(p.definition(), Definition::Blend(b) if b.base().backward().is_some())
            }
            _ => false,
        })
        .collect();
    if closing.is_empty() {
        return Ok(());
    }
    let r = r.ok_or("forward: a closing round of more than one size has no truth here")?;
    let cyls = cylinders(body);
    let [c1, c2] = cyls.as_slice() else {
        return Err("forward: a closing round off two cylinders has no truth here".into());
    };
    for f in closing {
        let dom = f.surface().domain();
        let (ParamDomain::Bounded(u), ParamDomain::Bounded(v)) = (dom.u, dom.v) else {
            return Err(format!("forward: face {:?} is unbounded", f.id()));
        };
        let at = |i: usize, j: usize| {
            let x = i as f64 / U as f64;
            let g = if x < 0.5 {
                {
                    let y = 2.0 * x;
                    0.5 * y * y * y
                }
            } else {
                {
                    let y = 2.0 - 2.0 * x;
                    1.0 - 0.5 * y * y * y
                }
            };
            let uv = Point2::new(
                u.min() + (u.max() - u.min()) * g,
                v.min() + (v.max() - v.min()) * j as f64 / V as f64,
            );
            f.surface().point(uv)
        };
        // the offsets the face's middle agrees with
        let mut spine = None;
        let mut fit = f64::INFINITY;
        for s1 in [-1.0, 1.0] {
            for s2 in [-1.0, 1.0] {
                let Some(s) = Spine::new(c1, c2, c1.2 + s1 * r, c2.2 + s2 * r) else {
                    continue;
                };
                let e = (0..=V).map(|j| s.off(at(U / 2, j), r)).fold(0.0, f64::max);
                if e < fit {
                    fit = e;
                    spine = Some(s);
                }
            }
        }
        let spine = spine.ok_or_else(|| format!("forward: face {:?} has no spine", f.id()))?;
        let (mut off, mut rail) = (0.0f64, 0.0f64);
        for i in 0..=U {
            for j in 0..=V {
                let p = at(i, j);
                off = off.max(spine.off(p, r));
                if j == 0 || j == V {
                    rail = rail.max(on_cylinder(p, c1).min(on_cylinder(p, c2)));
                }
            }
        }
        if !(off <= zone && rail <= zone) {
            return Err(format!(
                "forward: face {:?} is {off:e} off the envelope, its rails {rail:e} off their \
                 supports (zone {zone:e})",
                f.id()
            ));
        }
    }
    Ok(())
}

/// The body's cylinders, one for each axis line.
fn cylinders(body: &Brep) -> Vec<Cyl> {
    let mut out: Vec<Cyl> = Vec::new();
    for f in body.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let c = (
            c.frame().origin(),
            Vec3::from(c.frame().z()),
            c.radius().mm(),
        );
        let same = out
            .iter()
            .any(|d| d.1.cross(c.1).length() < 1e-9 && (c.0 - d.0).cross(d.1).length() < 1e-9);
        if !same {
            out.push(c);
        }
    }
    out
}

/// How far `p` is from cylinder `c`.
fn on_cylinder(p: Point3, c: &Cyl) -> f64 {
    let d = p - c.0;
    ((d - c.1 * d.dot(c.1)).length() - c.2).abs()
}

/// The intersection of two offset cylinders: the rolling ball's centre.
struct Spine<'a> {
    c1: &'a Cyl,
    c2: &'a Cyl,
    r1: f64,
    r2: f64,
    e: [Vec3; 2],
    coarse: Vec<(f64, Point3)>,
}

impl<'a> Spine<'a> {
    fn new(c1: &'a Cyl, c2: &'a Cyl, r1: f64, r2: f64) -> Option<Self> {
        if r1 <= 0.0 || r2 <= 0.0 {
            return None;
        }
        let t = if c1.1.cross(Vec3::new(1.0, 0.0, 0.0)).length() > 0.1 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let x = t - c1.1 * t.dot(c1.1);
        let e1 = x * (1.0 / x.length());
        let mut s = Self {
            c1,
            c2,
            r1,
            r2,
            e: [e1, c1.1.cross(e1)],
            coarse: Vec::new(),
        };
        let h = core::f64::consts::TAU / SPINE as f64;
        for i in 0..SPINE {
            for root in [-1.0, 1.0] {
                let th = h * i as f64;
                if let Some(c) = s.at(th, root) {
                    s.coarse.push((th, c));
                }
            }
        }
        (!s.coarse.is_empty()).then_some(s)
    }

    /// The centre at angle `th` on the first offset cylinder, on `root`'s side.
    fn at(&self, th: f64, root: f64) -> Option<Point3> {
        let [e1, e2] = self.e;
        let q = self.c1.0 + (e1 * cos(th) + e2 * sin(th)) * self.r1;
        let (o2, z2) = (self.c2.0, self.c2.1);
        let w = q - o2;
        let a = self.c1.1 - z2 * self.c1.1.dot(z2);
        let b = w - z2 * w.dot(z2);
        let (qa, qb, qc) = (a.dot(a), 2.0 * a.dot(b), b.dot(b) - self.r2 * self.r2);
        let disc = qb * qb - 4.0 * qa * qc;
        if qa < 1e-12 || disc < 0.0 {
            return None;
        }
        Some(q + self.c1.1 * ((-qb + root * disc.sqrt()) / (2.0 * qa)))
    }

    /// `|dist(p, spine) - r|`: the nearest coarse sample, refined.
    fn off(&self, p: Point3, r: f64) -> f64 {
        let mut best = f64::INFINITY;
        let mut near = 0.0;
        for &(th, c) in &self.coarse {
            let d = (p - c).length();
            if d < best {
                best = d;
                near = th;
            }
        }
        // refined on both roots: near a tangent point the roots cross, and the nearest
        // sample may lie on the other
        let h = core::f64::consts::TAU / SPINE as f64;
        for root in [-1.0, 1.0] {
            let d = |th: f64| {
                self.at(th, root)
                    .map_or(f64::INFINITY, |c| (p - c).length())
            };
            let (mut lo, mut hi) = (near - 2.0 * h, near + 2.0 * h);
            for _ in 0..80 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            best = best.min(d(0.5 * (lo + hi)));
        }
        (best - r).abs()
    }
}
