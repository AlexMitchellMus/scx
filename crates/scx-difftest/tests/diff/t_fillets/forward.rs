// Written for solidcorex. Apache-2.0.
//! The forward truth check of a round closed at a tangent vertex (research 80 `BL52d`,
//! `BL52e`).
//!
//! A closing piece's recorded accuracy is a backward bound (`Claim::BackwardTangent`): the
//! balls stand within it of tangent to both supports. Near an ill-conditioned tangent end
//! that does not bound how far the surface is from the true one. So every built body with
//! such a face is checked forward here, against the exact rolling-ball envelope.
//!
//! **The truth.** For two supports, each a cylinder or a cone, and a ball of radius `r`, the
//! ball's centre runs on the intersection of the supports offset by `± r` (the spine), solved
//! in closed form: one angle on one offset surface, then a quadratic along its ruling. Where
//! the spine turns back on the first one's rulings the angle no longer follows it, so it is
//! solved from the second one's as well.
//! A point `p` of the round is off the envelope by `|dist(p, spine) - r|`. Each closing face
//! takes the pair of the faces around it, and the offset signs, its middle agrees with. A rail
//! point (the grid's `v` ends) must also lie on one of the two supports.
//!
//! **The grid.** `U` rows graded cubically toward both `u` ends, where the tangent end is,
//! by `V` columns. A closing face with no two such supports has no truth here,
//! and fails.

use scx_brep::{Brep, FaceId};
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

/// A cylinder or a cone.
#[derive(Clone, Copy)]
struct Ruled {
    /// A point of the axis.
    o: Point3,
    /// The unit axis.
    z: Vec3,
    /// The radius at `o`.
    r: f64,
    /// The radius gained for each unit along the axis: 0 for a cylinder.
    k: f64,
}

impl Ruled {
    /// The surface `d` outside this one.
    fn offset(self, d: f64) -> Self {
        Self {
            r: self.r + d * (1.0 + self.k * self.k).sqrt(),
            ..self
        }
    }

    /// How far `p` is from it.
    fn off(&self, p: Point3) -> f64 {
        let d = p - self.o;
        let h = d.dot(self.z);
        ((d - self.z * h).length() - self.r - self.k * h).abs() / (1.0 + self.k * self.k).sqrt()
    }
}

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
    for f in closing {
        let around = around(body, f.id());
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
        let mut best: Option<([Spine; 2], [Ruled; 2])> = None;
        let mut fit = f64::INFINITY;
        for (i, c1) in around.iter().enumerate() {
            for c2 in around.iter().skip(i + 1) {
                for (s1, s2) in [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)] {
                    let (a, b) = (c1.offset(s1 * r), c2.offset(s2 * r));
                    let (Some(s), Some(t)) = (Spine::new(a, b), Spine::new(b, a)) else {
                        continue;
                    };
                    let s = [s, t];
                    let e = (0..=V)
                        .map(|j| off(&s, at(U / 2, j), r))
                        .fold(0.0, f64::max);
                    if e < fit {
                        fit = e;
                        best = Some((s, [*c1, *c2]));
                    }
                }
            }
        }
        let (spine, [c1, c2]) = best.ok_or_else(|| {
            format!(
                "forward: face {:?} has no two cylinders or cones around it, so no truth here",
                f.id()
            )
        })?;
        let (mut most, mut rail) = (0.0f64, 0.0f64);
        for i in 0..=U {
            for j in 0..=V {
                let p = at(i, j);
                most = most.max(off(&spine, p, r));
                if j == 0 || j == V {
                    rail = rail.max(c1.off(p).min(c2.off(p)));
                }
            }
        }
        if !(most <= zone && rail <= zone) {
            return Err(format!(
                "forward: face {:?} is {most:e} off the envelope, its rails {rail:e} off their \
                 supports (zone {zone:e})",
                f.id()
            ));
        }
    }
    Ok(())
}

/// The cylinders and cones of the faces across `face`'s edges and at its vertices, one for
/// each surface.
fn around(body: &Brep, face: FaceId) -> Vec<Ruled> {
    let mut out: Vec<Ruled> = Vec::new();
    let Some(f) = body.face(face) else {
        return out;
    };
    let at_ends = f
        .loops()
        .flat_map(|l| l.uses())
        .flat_map(|u| u.edge().ends())
        .filter_map(|v| body.vertex(v))
        .flat_map(|v| {
            v.edges()
                .flat_map(|e| e.fins().map(|x| x.face))
                .collect::<Vec<_>>()
        });
    for id in at_ends {
        let ruled = match body.face(id).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => Ruled {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                k: 0.0,
            },
            Some(Surface::Cone(c)) => Ruled {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                k: c.slope(),
            },
            _ => continue,
        };
        let same = out.iter().any(|d| {
            d.z.cross(ruled.z).length() < 1e-9
                && (ruled.o - d.o).cross(d.z).length() < 1e-9
                && d.off(ruled.o + ruled.z * 1.0 + perp(ruled.z) * (ruled.r + ruled.k)) < 1e-9
                && d.off(ruled.o + perp(ruled.z) * ruled.r) < 1e-9
        });
        if !same {
            out.push(ruled);
        }
    }
    out
}

/// A unit vector square to the unit `z`.
fn perp(z: Vec3) -> Vec3 {
    let t = if z.cross(Vec3::new(1.0, 0.0, 0.0)).length() > 0.1 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x = t - z * t.dot(z);
    x * (1.0 / x.length())
}

/// `|dist(p, spine) - r|`, on the spine solved from either support.
fn off(s: &[Spine; 2], p: Point3, r: f64) -> f64 {
    (s[0].dist(p).min(s[1].dist(p)) - r).abs()
}

/// The intersection of two offset supports: the rolling ball's centre, solved from the first.
struct Spine {
    c1: Ruled,
    c2: Ruled,
    e: [Vec3; 2],
    coarse: Vec<(f64, Point3)>,
}

impl Spine {
    fn new(c1: Ruled, c2: Ruled) -> Option<Self> {
        if c1.r <= 0.0 || c2.r <= 0.0 {
            return None;
        }
        let e1 = perp(c1.z);
        let mut s = Self {
            c1,
            c2,
            e: [e1, c1.z.cross(e1)],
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

    /// The centre on the first offset surface's ruling at angle `th`, on `root`'s side.
    fn at(&self, th: f64, root: f64) -> Option<Point3> {
        let [e1, e2] = self.e;
        let out = e1 * cos(th) + e2 * sin(th);
        let q = self.c1.o + out * self.c1.r;
        let d = self.c1.z + out * self.c1.k;
        let c2 = &self.c2;
        let w = q - c2.o;
        let (h, dh) = (w.dot(c2.z), d.dot(c2.z));
        let (a, b) = (d - c2.z * dh, w - c2.z * h);
        // `|b + a t| = R + S t`, the second offset surface's radius along the ruling
        let (rr, ss) = (c2.r + c2.k * h, c2.k * dh);
        let qa = a.dot(a) - ss * ss;
        let (qb, qc) = (2.0 * (a.dot(b) - rr * ss), b.dot(b) - rr * rr);
        let disc = qb * qb - 4.0 * qa * qc;
        if qa.abs() < 1e-12 || disc < 0.0 {
            return None;
        }
        let t = (-qb + root * disc.sqrt()) / (2.0 * qa);
        // on the nappe of each cone that holds its support
        (self.c1.r + self.c1.k * t > 0.0 && rr + ss * t > 0.0).then_some(q + d * t)
    }

    /// `p`'s distance to the spine: the nearest coarse sample, refined.
    fn dist(&self, p: Point3) -> f64 {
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
        best
    }
}
