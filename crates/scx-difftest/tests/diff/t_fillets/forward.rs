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
//! `v` ends) must also lie on one of the supports.
//!
//! The second support may be a torus of the cylinder's radius whose circle touches the
//! cylinder's axis and lies in a plane along it: the two are tangent all round one circle, and
//! they also cross on a curve that meets it. With `x` from the touching point away from the
//! torus's centre, `y` along its axis and `h` along the cylinder's, the offsets by the same
//! `±r` to `R` cross where `h^2 = -4 M x` (`M` the torus's major radius) on
//! `x^2 + y^2 = R^2`, which is smooth in `a`: `h = sqrt(4 M R) sin a`, `x = -R sin^2 a`,
//! `y = R cos a sqrt(1 + sin^2 a)`.
//!
//! A chamfer of one offset (a chord across the ball's feet) is off by how far `p` is from the
//! nearest such chord, its feet the centre's own on the two supports. Its offset is the
//! definition's, as the ask names a setback; the case's volume is what holds that.
//!
//! **The grid.** `U` rows graded cubically toward both `u` ends, where the tangent end is,
//! by `V` columns. A body with a closing face on other supports has no truth here, and
//! fails.

use scx_brep::Brep;
use scx_num::domain::ParamDomain;
use scx_num::fmath::{cos, sin};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Section, Size};
use scx_surface::{Definition, Surface};

/// Rows along `u`, graded toward both ends.
const U: usize = 400;
/// Columns across `v`.
const V: usize = 8;
/// Spine samples on each root before the refinement.
const SPINE: usize = 720;

/// A cylinder: a point of its axis, the unit axis, the radius.
type Cyl = (Point3, Vec3, f64);

/// The supports read here: a cylinder, or a torus as its centre, unit axis and radii (the
/// circle's, then the tube's).
#[derive(Clone, Copy)]
enum Support {
    Cyl(Cyl),
    Torus(Point3, Vec3, [f64; 2]),
}

impl Support {
    /// The radius the ball's offset adds to.
    const fn radius(&self) -> f64 {
        match self {
            Self::Cyl(c) => c.2,
            Self::Torus(_, _, [_, a]) => *a,
        }
    }

    /// The nearest point of the cylinder's axis or the torus's circle to `p`.
    fn middle(&self, p: Point3) -> Point3 {
        match *self {
            Self::Cyl((o, z, _)) => o + z * (p - o).dot(z),
            Self::Torus(o, z, [major, _]) => {
                let w = p - o;
                let flat = w - z * w.dot(z);
                o + flat * (major / flat.length())
            }
        }
    }

    /// The nearest point of the surface to `p`.
    fn foot(&self, p: Point3) -> Point3 {
        let m = self.middle(p);
        let w = p - m;
        m + w * (self.radius() / w.length())
    }

    /// How far `p` is from the surface.
    fn off(&self, p: Point3) -> f64 {
        ((p - self.middle(p)).length() - self.radius()).abs()
    }
}

/// Checks every closing face of `body`, a round of radius `r` or a chamfer of one offset,
/// within `zone` of the exact envelope.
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
    let found = supports(body);
    let (c1, c2) = match found.as_slice() {
        [Support::Cyl(c1), c2 @ Support::Cyl(_), rest @ ..]
            if rest.iter().all(|s| matches!(s, Support::Torus(..))) =>
        {
            (c1, c2)
        }
        [Support::Cyl(c1), c2 @ Support::Torus(o, z, radii)] if touches(c1, *o, *z, *radii) => {
            (c1, c2)
        }
        _ => return Err("forward: a closing round off these supports has no truth here".into()),
    };
    for f in closing {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let chord = b.base().blend().section() == Section::Chord;
        let r = match b.base().blend().size() {
            Size::Constant(r) if chord => Some(r.mm()),
            _ if chord => None,
            _ => r,
        };
        let r = r.ok_or("forward: a closing round of more than one size has no truth here")?;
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
                let Some(s) = Spine::new(c1, c2, c1.2 + s1 * r, c2.radius() + s2 * r, chord) else {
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
                    rail = rail.max(Support::Cyl(*c1).off(p).min(c2.off(p)));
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

/// Whether the torus has the cylinder's radius and its circle touches the cylinder's axis in a
/// plane along it.
fn touches(c: &Cyl, o: Point3, z: Vec3, [major, minor]: [f64; 2]) -> bool {
    let w = c.0 - o;
    let out = w - c.1 * w.dot(c.1);
    let square = c.1.dot(z).abs() < 1e-12 && out.dot(z).abs() < 1e-9;
    square && (out.length() - major).abs() < 1e-9 && (minor - c.2).abs() < 1e-9
}

/// The body's cylinders, one for each axis line, then its tori.
fn supports(body: &Brep) -> Vec<Support> {
    let mut cyls: Vec<Cyl> = Vec::new();
    let mut tori = Vec::new();
    for f in body.faces() {
        match f.surface() {
            Surface::Cylinder(c) => {
                let c = (
                    c.frame().origin(),
                    Vec3::from(c.frame().z()),
                    c.radius().mm(),
                );
                let same = cyls.iter().any(|d| {
                    d.1.cross(c.1).length() < 1e-9 && (c.0 - d.0).cross(d.1).length() < 1e-9
                });
                if !same {
                    cyls.push(c);
                }
            }
            Surface::Torus(t) => tori.push(Support::Torus(
                t.frame().origin(),
                Vec3::from(t.frame().z()),
                [t.major().mm(), t.minor().mm()],
            )),
            _ => {}
        }
    }
    cyls.into_iter().map(Support::Cyl).chain(tori).collect()
}

/// The intersection of the offset supports: the rolling ball's centre.
struct Spine<'a> {
    c1: &'a Cyl,
    c2: &'a Support,
    r1: f64,
    r2: f64,
    chord: bool,
    e: [Vec3; 2],
    coarse: Vec<(f64, Point3)>,
}

impl<'a> Spine<'a> {
    fn new(c1: &'a Cyl, c2: &'a Support, r1: f64, r2: f64, chord: bool) -> Option<Self> {
        // the crossing with a torus is in closed form for one offset of both
        let apart = matches!(c2, Support::Torus(..)) && (r1 - r2).abs() > 1e-9;
        if r1 <= 0.0 || r2 <= 0.0 || apart {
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
            chord,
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

    /// The centre at angle `th` on the first offset cylinder, on `root`'s side; with a torus
    /// at `th` along the crossing, which has one side.
    fn at(&self, th: f64, root: f64) -> Option<Point3> {
        let (o2, z2) = match *self.c2 {
            Support::Cyl((o, z, _)) => (o, z),
            Support::Torus(o, z, [major, _]) => {
                let w = self.c1.0 - o;
                let out = w - self.c1.1 * w.dot(self.c1.1);
                let (s, r) = (sin(th), self.r1);
                let x = out * (1.0 - r * s * s / major);
                let y = z * (r * cos(th) * (1.0 + s * s).sqrt());
                let h = self.c1.1 * ((4.0 * major * r).sqrt() * s);
                return (root > 0.0).then(|| o + x + y + h);
            }
        };
        let [e1, e2] = self.e;
        let q = self.c1.0 + (e1 * cos(th) + e2 * sin(th)) * self.r1;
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

    /// How far `p` is from the centre `c`, or with a chamfer from the chord of its feet.
    fn gap(&self, p: Point3, c: Point3) -> f64 {
        if !self.chord {
            return (p - c).length();
        }
        let (a, b) = (Support::Cyl(*self.c1).foot(c), self.c2.foot(c));
        let (ab, ap) = (b - a, p - a);
        let along = (ap.dot(ab) / ab.dot(ab).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
        (ap - ab * along).length()
    }

    /// `|dist(p, spine) - r|`, or with a chamfer how far `p` is from the nearest chord: the
    /// nearest coarse sample, refined.
    fn off(&self, p: Point3, r: f64) -> f64 {
        let mut best = f64::INFINITY;
        let mut near = 0.0;
        for &(th, c) in &self.coarse {
            let d = self.gap(p, c);
            if d < best {
                best = d;
                near = th;
            }
        }
        // refined on both roots: near a tangent point the roots cross, and the nearest
        // sample may lie on the other
        let h = core::f64::consts::TAU / SPINE as f64;
        for root in [-1.0, 1.0] {
            let d = |th: f64| self.at(th, root).map_or(f64::INFINITY, |c| self.gap(p, c));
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
        if self.chord { best } else { (best - r).abs() }
    }
}
