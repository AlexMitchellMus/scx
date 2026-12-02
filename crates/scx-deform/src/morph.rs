// Written for solidcorex. Apache-2.0.
//! A body moved by a surface-to-surface morph (the pin's #22231 `deform::surface_map` and
//! `deform::brep`): space is carried from a base surface onto a control surface, and the
//! body's faces and edges are fitted again to the moved points.
//!
//! **The map** ([`SurfaceMorph`]). A point `P` goes to its base parameter `uv_b`, by the
//! base surface's nearest point ([`Projection::Normal`], the certified global inversion,
//! clamped into the base domain) or along a direction ([`Projection::Along`], the pin's grid
//! seed and Newton steps, refused where the line misses). `uv_b`, normalised over the base
//! domain, is swapped and flipped by the [`UvMatch`] and read on the control domain as
//! `uv_c`. With `B = S_b(uv_b)`, `C = S_c(uv_c)` and the reference faces' outward normals
//! `n_b`, `n_c`, [`Carry::NormalToNormal`] sends `P` to `C + n_c h + r`, where `w` is `n_b`
//! (or the direction), `h = (P - B) . w` and `r = (P - B) - w h` (the part a clamp leaves);
//! [`Carry::Translate`] sends it to `C + (P - B)`. The result is `P + scale (M - P)`.
//!
//! **The body** ([`morph`]). The topology and ids are kept. A zero scale is the body itself.
//! Where the map is one rigid motion over the body's box (an identical base and control,
//! or plane to plane inside the domain with matching frames) the body moves by that
//! [`Affine`] and keeps its exact kinds, as the pin's `exact_rigid_matrix`. Otherwise, as
//! the pin's `deform_brep`:
//!
//! - **Vertices** are mapped.
//! - **Faces.** Each chosen face's surface is the cubic interpolant of the moved points of
//!   a uniform grid over the face's uv box, `5 x 5` refined `n -> 2n - 1` to 65 in the
//!   directions whose midpoints miss, until every cell's midpoints lie within a quarter of
//!   the aim. The uv is kept, so `S'(p(t))` stays on `M(S(p(t))) = M(C(t))`: the pcurves
//!   are kept.
//! - **Edges.** Each moved edge's curve is the cubic interpolant at the same parameter of
//!   9 to 65 moved points, its ends the moved vertices, checked at every span's midpoint
//!   the same way.
//! - **Partial selection.** Only the chosen faces move. An edge they share with a face not
//!   chosen must stay within the aim at samples (else [`MorphRefusal::Tears`]) and is
//!   kept, as is every vertex on an edge of a face not chosen.
//! - **Accuracy.** Each kept pcurve's gap on the new surface is read at samples; the use's
//!   bound is the larger of that gap and the sum of the face's and edge's fit misses and
//!   the use's old bound, and the edge's accuracy the largest over its uses: all
//!   [`Basis::Sampled`] owing [`Owed::MorphFit`] (the pin proves these with interval
//!   mean-value forms). A gap past the aim is refused, as the pin's.
//! - **Orientation.** A closed shell that turns inside out or collapses is refused by
//!   [`Draft::finish`](scx_brep::Draft)'s orientation check ([`MorphRefusal::Inverted`]),
//!   the pin's volume sign.

use core::fmt;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId, FaceSide, FinishCause, ShellId, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::End;
use scx_nurbs_surface::Net;
use scx_surface::{Inversion, Surface, SurfaceError};

use crate::NoItems;

/// The largest grid side and curve sample count (the pin's `MAX_SAMPLES`).
const MAX_SAMPLES: usize = 65;
/// Samples per use when reading a pcurve's gap, and per edge when checking it stays.
const GAP_SAMPLES: usize = 17;
/// The grid side of the directional projection's seed (the pin's `N + 1`).
const ALONG_SEED: usize = 10;
/// The directional projection's Newton steps.
const ALONG_STEPS: usize = 24;

/// How a point finds its parameter on the base surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Projection {
    /// The base surface's nearest point, clamped into the base domain.
    Normal,
    /// Along `direction`: the point of the base surface on the line through the point,
    /// found within `within` of the line, else refused ([`MorphRefusal::Miss`]).
    Along {
        /// The direction.
        direction: UnitVec3,
        /// How near the line the found point must be.
        within: Length,
    },
}

/// How the offset from the base surface is carried to the control surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Carry {
    /// The signed distance along the base normal (or the direction) goes along the control
    /// surface's normal.
    NormalToNormal,
    /// The offset `P - B` is kept as a vector.
    Translate,
}

/// How the normalised base parameter is read on the control: swapped first, then each
/// coordinate flipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UvMatch {
    /// Swap `u` and `v`.
    pub swap: bool,
    /// Reverse `u`.
    pub flip_u: bool,
    /// Reverse `v`.
    pub flip_v: bool,
}

impl UvMatch {
    /// The parameters as they are.
    pub const SAME: Self = Self {
        swap: false,
        flip_u: false,
        flip_v: false,
    };
}

/// The unit vector along `d`, scaled first so that a tiny or huge finite vector has one
/// (the pin's `normalize_direction`); `None` for a zero or not finite vector.
#[must_use]
pub fn direction(d: Vec3) -> Option<UnitVec3> {
    if !(d.x.is_finite() && d.y.is_finite() && d.z.is_finite()) {
        return None;
    }
    let m = d.x.abs().max(d.y.abs()).max(d.z.abs());
    if m == 0.0 {
        return None;
    }
    Vec3::new(d.x / m, d.y / m, d.z / m).normalized()
}

/// A reference surface: the surface, the uv domain the morph normalises over, and whether
/// its outward side is its natural normal's.
#[derive(Debug, Clone, PartialEq)]
pub struct Reference {
    surface: Surface,
    domain: Extent2d,
    forward: bool,
}

impl Reference {
    /// `surface` over `domain`, its outward normal the natural one when `forward`.
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::DegenerateDomain`] for a domain not finite or thinner than `1e-12`.
    pub fn new(surface: Surface, domain: Extent2d, forward: bool) -> Result<Self, MorphRefusal> {
        let s = domain.size();
        if !(s.x.is_finite() && s.y.is_finite() && s.x > 1e-12 && s.y > 1e-12) {
            return Err(MorphRefusal::DegenerateDomain);
        }
        Ok(Self {
            surface,
            domain,
            forward,
        })
    }

    /// The face `face` of `body`: its surface over its uv box, forward unless its front is
    /// material and its back is not (the pin's face use orientation).
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::NoFace`], [`MorphRefusal::NoDomain`] where the uv box is unbounded
    /// or cannot be enclosed, and as [`Reference::new`].
    pub fn of_face(body: &Brep, face: FaceId) -> Result<Self, MorphRefusal> {
        let f = body.face(face).ok_or(MorphRefusal::NoFace { face })?;
        let domain = f.uv_box().ok_or(MorphRefusal::NoDomain { face })?;
        let solid = |side| f.shell(side).region().is_solid();
        let forward = !solid(FaceSide::Front) || solid(FaceSide::Back);
        Self::new(f.surface().clone(), domain, forward)
    }

    /// The surface.
    #[must_use]
    pub const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// The uv domain.
    #[must_use]
    pub const fn domain(&self) -> Extent2d {
        self.domain
    }

    /// The outward unit normal at `uv`.
    fn normal(&self, uv: Point2) -> Result<Vec3, MorphError> {
        let n = self
            .surface
            .normal(uv, [Approach::Above; 2])
            .ok_or(MorphError::Refused(MorphRefusal::NoNormal))?
            .as_vec();
        Ok(if self.forward { n } else { -n })
    }
}

/// The surface-to-surface map (module docs).
#[derive(Debug, Clone)]
pub struct SurfaceMorph {
    base: Reference,
    control: Reference,
    projection: Projection,
    carry: Carry,
    uv: UvMatch,
    scale: f64,
}

impl SurfaceMorph {
    /// The map from `base` to `control`, at `scale` (`1` the whole way, `0` the identity).
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::Scale`] for a scale not finite, [`MorphRefusal::Within`] for a
    /// directional projection's `within` not positive and finite.
    pub fn new(
        base: Reference,
        control: Reference,
        projection: Projection,
        carry: Carry,
        uv: UvMatch,
        scale: f64,
    ) -> Result<Self, MorphRefusal> {
        if !scale.is_finite() {
            return Err(MorphRefusal::Scale);
        }
        if let Projection::Along { within, .. } = projection
            && !(within.mm() > 0.0 && within.mm().is_finite())
        {
            return Err(MorphRefusal::Within);
        }
        Ok(Self {
            base,
            control,
            projection,
            carry,
            uv,
            scale,
        })
    }

    /// The scale.
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// The image of `p`.
    ///
    /// # Errors
    ///
    /// [`MorphRefusal::NotFinite`] for a point or image not finite, [`MorphRefusal::Miss`],
    /// [`MorphRefusal::NoNormal`] where a reference has no normal at the parameter, and the
    /// base inversion's budget, stop and defect.
    pub fn map(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Point3, MorphError> {
        self.map_near(p, &mut None, budget, stop)
    }

    /// [`Self::map`], the base inversion warm-started at `near` and `near` left at its foot.
    fn map_near(
        &self,
        p: Point3,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, MorphError> {
        if !finite(p) {
            return Err(MorphError::Refused(MorphRefusal::NotFinite));
        }
        if self.scale == 0.0 {
            return Ok(p);
        }
        budget.charge(1)?;
        let ub = self.base_uv(p, near, budget, stop)?;
        let uc = self.control_uv(ub);
        let b = self.base.surface.point(ub);
        let c = self.control.surface.point(uc);
        let mapped = match self.carry {
            Carry::Translate => c + (p - b),
            Carry::NormalToNormal => {
                let nb = self.base.normal(ub)?;
                let nc = self.control.normal(uc)?;
                let w = match self.projection {
                    Projection::Normal => nb,
                    Projection::Along { direction, .. } => direction.as_vec(),
                };
                let r = p - b;
                let h = r.dot(w);
                c + nc * h + (r - w * h)
            }
        };
        let out = p + (mapped - p) * self.scale;
        if finite(out) {
            Ok(out)
        } else {
            Err(MorphError::Refused(MorphRefusal::NotFinite))
        }
    }

    fn base_uv(
        &self,
        p: Point3,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point2, MorphError> {
        match self.projection {
            Projection::Normal => {
                let dom = &self.base.domain;
                let inv = self
                    .base
                    .surface
                    .invert(p, *near, Some(dom), budget, stop)
                    .map_err(searched)?;
                let (Inversion::Inside(f) | Inversion::Outside(f)) = inv;
                *near = Some(f.at);
                Ok(into_domain(f.at, &self.base.surface, dom))
            }
            Projection::Along { direction, within } => self.along(p, direction, within),
        }
    }

    /// The pin's `project_direction`: the best of a `10 x 10` grid over the base domain by
    /// distance from the line, then Newton steps on the two across-line components, clamped
    /// to the domain; refused where the end is farther than `within` from the line.
    fn along(&self, p: Point3, d: UnitVec3, within: Length) -> Result<Point2, MorphError> {
        let (e1, e2) = across(d.as_vec());
        let s = &self.base.surface;
        let dom = &self.base.domain;
        let (lo, size) = (dom.min(), dom.size());
        let off = |q: Point3| {
            let r = q - p;
            (r.dot(e1), r.dot(e2))
        };
        let steps = (ALONG_SEED - 1) as f64;
        let mut best = dom.mid();
        let mut best_e = f64::INFINITY;
        for iu in 0..ALONG_SEED {
            let u = lo.x + size.x * (iu as f64 / steps);
            for iv in 0..ALONG_SEED {
                let v = lo.y + size.y * (iv as f64 / steps);
                let (a, b) = off(s.point(Point2::new(u, v)));
                let e = a * a + b * b;
                if e < best_e {
                    best_e = e;
                    best = Point2::new(u, v);
                }
            }
        }
        let mut uv = best;
        for _ in 0..ALONG_STEPS {
            let j = s.jet::<1>(uv, [Approach::Above; 2]);
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                break;
            };
            let (f1, f2) = off(s.point(uv));
            if hypot(f1, f2) <= within.mm() * 1e-3 {
                break;
            }
            let (j11, j12, j21, j22) = (su.dot(e1), sv.dot(e1), su.dot(e2), sv.dot(e2));
            let det = j11 * j22 - j12 * j21;
            if !det.is_finite() || det.abs() <= 1e-24 {
                break;
            }
            let du = -(j22 * f1 - j12 * f2) / det;
            let dv = -(-j21 * f1 + j11 * f2) / det;
            let next = clamp(Point2::new(uv.x + du, uv.y + dv), dom);
            let moved = (next.x - uv.x).abs() + (next.y - uv.y).abs();
            uv = next;
            if moved <= 1e-12 * (size.x.abs() + size.y.abs() + 1.0) {
                break;
            }
        }
        let (a, b) = off(s.point(uv));
        let miss = hypot(a, b);
        if miss.is_finite() && miss <= within.mm() {
            Ok(uv)
        } else {
            Err(MorphError::Refused(MorphRefusal::Miss))
        }
    }

    /// The pin's `map_uv`: normalise over the base domain (clamped to `[0, 1]`), swap,
    /// flip, and read on the control domain.
    fn control_uv(&self, uv: Point2) -> Point2 {
        let (b0, bs) = (self.base.domain.min(), self.base.domain.size());
        let mut nu = ((uv.x - b0.x) / bs.x).clamp(0.0, 1.0);
        let mut nv = ((uv.y - b0.y) / bs.y).clamp(0.0, 1.0);
        if self.uv.swap {
            core::mem::swap(&mut nu, &mut nv);
        }
        if self.uv.flip_u {
            nu = 1.0 - nu;
        }
        if self.uv.flip_v {
            nv = 1.0 - nv;
        }
        let (c0, cs) = (self.control.domain.min(), self.control.domain.size());
        Point2::new(c0.x + nu * cs.x, c0.y + nv * cs.y)
    }

    /// The rigid motion the map is over `body` (the pin's `exact_rigid_matrix`): the
    /// identity at zero scale, or for an identical base and control read the same way
    /// under the nearest-point projection; and for two planes whose projection of `body`
    /// stays inside the base domain, a translation where the frames' tangents and the
    /// carried normal agree, or at full scale with the nearest point and the normal carry a
    /// rotation taking the base's frame to the control's where their sizes agree. `None`
    /// otherwise.
    #[must_use]
    pub fn rigid(&self, body: &Extent3d) -> Option<Affine> {
        if self.scale == 0.0 {
            return Some(Affine::IDENTITY);
        }
        let normal = self.projection == Projection::Normal;
        let same_uv = self.base.domain.min() == self.control.domain.min()
            && self.base.domain.max() == self.control.domain.max()
            && self.uv == UvMatch::SAME
            && self.base.forward == self.control.forward;
        if same_uv && normal && self.base.surface == self.control.surface {
            return Some(Affine::IDENTITY);
        }
        let (Surface::Plane(pb), Surface::Plane(pc)) = (&self.base.surface, &self.control.surface)
        else {
            return None;
        };
        let fb = pb.frame();
        let (o, x, y, z) = (
            fb.origin(),
            fb.x().as_vec(),
            fb.y().as_vec(),
            fb.z().as_vec(),
        );
        let dom = &self.base.domain;
        let (lo, hi) = (dom.min(), dom.max());
        for corner in body.corners() {
            let q = match self.projection {
                Projection::Normal => corner,
                Projection::Along { direction, .. } => {
                    let d = direction.as_vec();
                    let dn = d.dot(z);
                    if dn == 0.0 {
                        return None;
                    }
                    corner - d * ((corner - o).dot(z) / dn)
                }
            };
            let r = q - o;
            let (u, v) = (r.dot(x), r.dot(y));
            if !(u >= lo.x && u <= hi.x && v >= lo.y && v <= hi.y) {
                return None;
            }
        }
        let at = |s: &Surface, uv: Point2| s.point(uv);
        let (b00, b10, b01) = (
            at(&self.base.surface, lo),
            at(&self.base.surface, Point2::new(hi.x, lo.y)),
            at(&self.base.surface, Point2::new(lo.x, hi.y)),
        );
        let ctl = |uv: Point2| at(&self.control.surface, self.control_uv(uv));
        let (c00, c10, c01) = (
            ctl(lo),
            ctl(Point2::new(hi.x, lo.y)),
            ctl(Point2::new(lo.x, hi.y)),
        );
        let (du_b, dv_b, du_c, dv_c) = (b10 - b00, b01 - b00, c10 - c00, c01 - c00);
        let sign = |f: bool| if f { 1.0 } else { -1.0 };
        let nb = z * sign(self.base.forward);
        let nc = pc.frame().z().as_vec() * sign(self.control.forward);
        let w = match self.projection {
            Projection::Normal => nb,
            Projection::Along { direction, .. } => direction.as_vec(),
        };
        let size = 1.0 + du_b.length() + dv_b.length();
        let same_tangents =
            (du_c - du_b).length() <= 1e-13 * size && (dv_c - dv_b).length() <= 1e-13 * size;
        let same_normal = match self.carry {
            Carry::Translate => true,
            Carry::NormalToNormal => (nc - w).length() <= 1e-13,
        };
        if same_tangents && same_normal {
            let t = (c00 - b00) * self.scale;
            return t.is_finite().then(|| Affine::translation(t));
        }
        let congruent = (du_c.length() - du_b.length()).abs() <= 1e-13 * size
            && (dv_c.length() - dv_b.length()).abs() <= 1e-13 * size
            && (du_c.dot(dv_c) - du_b.dot(dv_b)).abs() <= 1e-13 * size * size;
        if (self.scale - 1.0).abs() > 1e-15
            || !normal
            || self.carry != Carry::NormalToNormal
            || !congruent
        {
            return None;
        }
        let (eu_b, eu_c) = (du_b.normalized()?.as_vec(), du_c.normalized()?.as_vec());
        let (ev_b, ev_c) = (nb.cross(eu_b), nc.cross(eu_c));
        if (dv_b.dot(ev_b) - dv_c.dot(ev_c)).abs() > 1e-13 * size {
            return None;
        }
        // The axes' images: X = eu_c eu_b.x + ev_c ev_b.x + nc nb.x, and so on.
        let image = |a: f64, b: f64, c: f64| eu_c * a + ev_c * b + nc * c;
        let ax = image(eu_b.x, ev_b.x, nb.x);
        let ay = image(eu_b.y, ev_b.y, nb.y);
        let az = image(eu_b.z, ev_b.z, nb.z);
        let moved = ax * b00.x + ay * b00.y + az * b00.z;
        let t = c00 - moved.to_point();
        let a = Affine::from_axes(ax, ay, az, t.to_point());
        a.is_finite().then_some(a)
    }
}

/// Which faces of the body move.
#[derive(Debug, Clone, Copy)]
pub enum Faces<'a> {
    /// All of them.
    All,
    /// These (an empty list is all of them, as the pin's).
    Only(&'a [FaceId]),
}

/// Why [`morph`] or [`SurfaceMorph::map`] did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MorphError {
    /// The input or the result is refused.
    Refused(MorphRefusal),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on a valid input: a bug.
    Defect(MorphDefect),
}

/// What the morph refuses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MorphRefusal {
    /// A reference domain is not finite or has no width.
    DegenerateDomain,
    /// A reference face is not in its body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// A face's uv box is unbounded or cannot be enclosed.
    NoDomain {
        /// The face.
        face: FaceId,
    },
    /// The scale is not finite.
    Scale,
    /// The directional projection's `within` is not positive and finite.
    Within,
    /// The aim is not positive and finite.
    Aim,
    /// The body has no faces.
    NoFaces,
    /// A chosen face is not in the body.
    NotOnBody {
        /// The face.
        face: FaceId,
    },
    /// A point or its image is not finite.
    NotFinite,
    /// A reference surface has no normal at the parameter a point reads.
    NoNormal,
    /// A directional projection misses the base surface.
    Miss,
    /// An edge between a chosen face and one not chosen moves more than the aim.
    Tears {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface fit does not come within a quarter of the aim on a `65 x 65` grid.
    FaceFit {
        /// The face.
        face: FaceId,
    },
    /// An edge's curve fit does not come within a quarter of the aim at 65 samples.
    EdgeFit {
        /// The edge.
        edge: EdgeId,
    },
    /// A kept pcurve stands farther than the aim from its edge on the new surface.
    Gap {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A closed shell turned inside out or collapsed.
    Inverted {
        /// The shell.
        shell: ShellId,
    },
}

/// A failure inside the method.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MorphDefect {
    /// The base inversion failed inside.
    Search {
        /// What went wrong.
        reason: &'static str,
    },
    /// An interpolation of finite points failed.
    Fit,
    /// The rigid motion was refused by the draft.
    Transform,
    /// The draft did not finish.
    Finish(Box<FinishCause>),
}

impl MorphError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }
}

impl From<Exhausted> for MorphError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Stopped> for MorphError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for MorphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "morph refused: {r:?}"),
            Self::Exhausted { limit } => write!(f, "morph ran out of budget ({limit})"),
            Self::Cancelled => f.write_str("morph cancelled"),
            Self::Defect(d) => write!(f, "morph defect: {d:?}"),
        }
    }
}

impl std::error::Error for MorphError {}

fn searched(e: SurfaceError) -> MorphError {
    match e {
        SurfaceError::Exhausted(x) => x.into(),
        SurfaceError::Stopped => MorphError::Cancelled,
        SurfaceError::Defect { reason } => MorphError::Defect(MorphDefect::Search { reason }),
        _ => MorphError::Defect(MorphDefect::Search {
            reason: "inversion failed",
        }),
    }
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

fn clamp(uv: Point2, d: &Extent2d) -> Point2 {
    let (lo, hi) = (d.min(), d.max());
    Point2::new(uv.x.clamp(lo.x, hi.x), uv.y.clamp(lo.y, hi.y))
}

/// `uv` moved by whole periods of `surface` toward `d` (into it where it fits), then
/// clamped into it: a periodic surface's foot may be read in another period than the
/// domain's.
fn into_domain(uv: Point2, surface: &Surface, d: &Extent2d) -> Point2 {
    let sd = surface.domain();
    let (lo, hi) = (d.min(), d.max());
    let shift = |x: f64, period: Option<f64>, lo: f64, hi: f64| {
        let Some(t) = period.filter(|t| *t > 0.0) else {
            return x;
        };
        let up = x + ((lo - x) / t).ceil() * t;
        if up <= hi {
            return up;
        }
        let (a, b) = (up - t, up);
        if (lo - a).abs() <= (b - hi).abs() {
            a
        } else {
            b
        }
    };
    clamp(
        Point2::new(
            shift(uv.x, sd.u.period(), lo.x, hi.x),
            shift(uv.y, sd.v.period(), lo.y, hi.y),
        ),
        d,
    )
}

/// Two unit vectors across `d` (the pin's `orthonormal_basis`).
fn across(d: Vec3) -> (Vec3, Vec3) {
    let helper = if d.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let e1 = d.cross(helper);
    let e1 = e1 * (1.0 / e1.length());
    (e1, d.cross(e1))
}

/// `count` parameters evenly over `[a, b]`, the ends exact.
fn uniform(a: f64, b: f64, count: usize) -> Vec<f64> {
    let steps = count.saturating_sub(1).max(1);
    (0..=steps)
        .map(|i| match i {
            0 => a,
            _ if i == steps => b,
            _ => a + (b - a) * (i as f64 / steps as f64),
        })
        .collect()
}

/// The midpoints of consecutive parameters.
fn mids(t: &[f64]) -> Vec<f64> {
    t.windows(2)
        .filter_map(|w| Some((*w.first()? + *w.get(1)?) / 2.0))
        .collect()
}

/// The pin's `refit_surface`, checked at the grid's midpoints: the surface and its largest
/// miss, or `None` where 65 samples a side do not come within `aim`.
fn refit_surface(
    src: &Surface,
    dom: Extent2d,
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, MorphError> {
    let (lo, hi) = (dom.min(), dom.max());
    let (mut nu, mut nv) = (5, 5);
    let mut near = None;
    loop {
        stop.check()?;
        let (us, vs) = (uniform(lo.x, hi.x, nu), uniform(lo.y, hi.y, nv));
        let mut pts = Vec::with_capacity(nu * nv);
        for &u in &us {
            for &v in &vs {
                let p = src.point(Point2::new(u, v));
                pts.push(
                    map.map_near(p, &mut near, budget, stop)?
                        .to_vec()
                        .to_array(),
                );
            }
        }
        let net = Net::new(nu, nv, pts).map_err(|_| MorphError::Defect(MorphDefect::Fit))?;
        let fit = scx_nurbs_surface::fit::interpolate(&net, &us, &vs, (3, 3))
            .map_err(|_| MorphError::Defect(MorphDefect::Fit))?;
        let fit = Surface::Nurbs(Arc::new(fit));
        let mut miss = |u: f64, v: f64, worst: &mut f64| -> Result<bool, MorphError> {
            let uv = Point2::new(u, v);
            let want = map.map_near(src.point(uv), &mut near, budget, stop)?;
            let e = fit.point(uv).distance(want);
            *worst = worst.max(e);
            Ok(e > aim)
        };
        let (mu, mv) = (mids(&us), mids(&vs));
        let (mut ru, mut rv, mut worst) = (false, false, 0.0f64);
        for &u in &mu {
            for &v in &vs {
                ru |= miss(u, v, &mut worst)?;
            }
            for &v in &mv {
                if miss(u, v, &mut worst)? {
                    ru = true;
                    rv = true;
                }
            }
        }
        for &u in &us {
            for &v in &mv {
                rv |= miss(u, v, &mut worst)?;
            }
        }
        if !ru && !rv {
            return Ok(Some((fit, worst)));
        }
        let grow = |n: usize, r: bool| {
            if r {
                ((n - 1) * 2 + 1).min(MAX_SAMPLES)
            } else {
                n
            }
        };
        let (gu, gv) = (grow(nu, ru), grow(nv, rv));
        if (gu, gv) == (nu, nv) {
            return Ok(None);
        }
        (nu, nv) = (gu, gv);
    }
}

/// The pin's `refit_curve`, its ends `ends`, checked at the spans' midpoints: the curve
/// and its largest miss, or `None` where 65 samples do not come within `aim`.
fn refit_curve(
    src: &Curve,
    over: Extent1d,
    ends: [Point3; 2],
    map: &SurfaceMorph,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, f64)>, MorphError> {
    let mut n = 9;
    let mut near = None;
    loop {
        stop.check()?;
        let ts = uniform(over.min(), over.max(), n);
        let mut pts = Vec::with_capacity(n);
        for (i, &t) in ts.iter().enumerate() {
            let p = match i {
                0 => ends[0],
                _ if i + 1 == n => ends[1],
                _ => map.map_near(src.point(t), &mut near, budget, stop)?,
            };
            pts.push(p.to_vec().to_array());
        }
        let fit = scx_nurbs::fit::interpolate(&pts, &ts, 3, &End::Point, &End::Point)
            .ok()
            .and_then(|s| s.into_curve().ok())
            .ok_or(MorphError::Defect(MorphDefect::Fit))?;
        let fit = Curve::Nurbs(Arc::new(fit));
        let mut worst = 0.0f64;
        let mut refine = false;
        for t in mids(&ts) {
            let want = map.map_near(src.point(t), &mut near, budget, stop)?;
            let e = fit.point(t).distance(want);
            worst = worst.max(e);
            refine |= e > aim;
        }
        if !refine {
            return Ok(Some((fit, worst)));
        }
        if n >= MAX_SAMPLES {
            return Ok(None);
        }
        n = ((n - 1) * 2 + 1).min(MAX_SAMPLES);
    }
}

/// A Sampled record of `mm` owing [`Owed::MorphFit`].
fn sampled(mm: f64) -> Result<Arc<Recorded>, MorphError> {
    let acc =
        Accuracy::new(Length::from_mm(mm)).ok_or(MorphError::Refused(MorphRefusal::NotFinite))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MorphFit,
        },
    }))
}

fn finished(draft: scx_brep::Draft, cx: &Cx<'_>, used: u64) -> Result<Done<NoItems>, MorphError> {
    let (out, changes) = draft.finish(cx.doc).map_err(|u| match u.cause {
        FinishCause::Orientation(c) => {
            MorphError::Refused(MorphRefusal::Inverted { shell: c.shell() })
        }
        cause => MorphError::Defect(MorphDefect::Finish(Box::new(cause))),
    })?;
    Ok(Done::new(out, changes, Report::empty(used)))
}

/// `body` moved by `map` (module docs), only `faces` where not all, each fit within a
/// quarter of `aim` at its checks, in `body.edit()`; the topology and ids are kept.
///
/// One unit of `cx`'s budget per mapped point, beside the base inversion's own; the stop
/// flag is polled per fit round.
///
/// # Errors
///
/// [`MorphError::Refused`] for an aim not positive and finite, a body with no faces, a
/// chosen face not in the body, a point the map refuses, a shared edge that tears, a fit
/// not within the aim, a pcurve gap past the aim, or a closed shell turned inside out;
/// [`MorphError::Exhausted`], [`MorphError::Cancelled`]; [`MorphError::Defect`].
pub fn morph(
    body: &Brep,
    map: &SurfaceMorph,
    faces: Faces<'_>,
    aim: Length,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, MorphError> {
    let refused = MorphError::Refused;
    let aim = aim.mm();
    if !(aim > 0.0 && aim.is_finite()) {
        return Err(refused(MorphRefusal::Aim));
    }
    let mut budget = cx.budget();
    if body.faces().len() == 0 {
        return Err(refused(MorphRefusal::NoFaces));
    }
    let mut chosen = vec![false; body.face_slots()];
    let list = match faces {
        Faces::Only(list) if !list.is_empty() => list,
        _ => &[][..],
    };
    for &face in list {
        if body.face(face).is_none() {
            return Err(refused(MorphRefusal::NotOnBody { face }));
        }
        if let Some(c) = chosen.get_mut(face.index()) {
            *c = true;
        }
    }
    if list.is_empty() {
        for f in body.faces() {
            if let Some(c) = chosen.get_mut(f.id().index()) {
                *c = true;
            }
        }
    }
    let is_chosen = |f: FaceId| chosen.get(f.index()).copied().unwrap_or(false);
    let partial = body.faces().any(|f| !is_chosen(f.id()));

    if map.scale() == 0.0 {
        return finished(body.edit(), cx, budget.used());
    }
    if let Some(b) = body.bounding_box().and_then(|b| unpadded(body, b))
        && let Some(a) = map.rigid(&b)
        && (!partial || a == Affine::IDENTITY)
    {
        let mut draft = body.edit();
        draft
            .transform(&a, cx.doc)
            .map_err(|_| MorphError::Defect(MorphDefect::Transform))?;
        return finished(draft, cx, budget.used());
    }

    // Edges of chosen faces and of the others; vertices on the others' edges stay.
    let (ne, nv) = (body.edge_slots(), body.vertex_slots());
    let (mut on_chosen, mut on_other) = (vec![false; ne], vec![false; ne]);
    for f in body.faces() {
        let mark = if is_chosen(f.id()) {
            &mut on_chosen
        } else {
            &mut on_other
        };
        for u in f.uses() {
            if let Some(m) = mark.get_mut(u.edge().id().index()) {
                *m = true;
            }
        }
    }
    let at = |v: &[bool], i: usize| v.get(i).copied().unwrap_or(false);
    let mut pinned = vec![false; nv];
    for e in body.edges() {
        if at(&on_other, e.id().index()) {
            for v in e.geometry().ends {
                if let Some(p) = pinned.get_mut(v.index()) {
                    *p = true;
                }
            }
        }
    }

    // A shared edge must stay within the aim; its motion is its miss.
    let mut miss = vec![0.0f64; ne];
    if partial {
        for e in body.edges() {
            let i = e.id().index();
            if !(at(&on_chosen, i) && at(&on_other, i)) {
                continue;
            }
            cx.stop.check()?;
            if let EdgeShape::Curve { curve, interval } = &e.geometry().shape {
                let mut near = None;
                for t in uniform(interval.min(), interval.max(), GAP_SAMPLES) {
                    let p = curve.point(t);
                    let d = map
                        .map_near(p, &mut near, &mut budget, cx.stop)?
                        .distance(p);
                    if d > aim {
                        return Err(refused(MorphRefusal::Tears { edge: e.id() }));
                    }
                    if let Some(m) = miss.get_mut(i) {
                        *m = m.max(d);
                    }
                }
            }
        }
    }
    let moves = |i: usize| !partial || (at(&on_chosen, i) && !at(&on_other, i));
    let fit_aim = aim / 4.0;

    let mut points: Vec<Option<Point3>> = vec![None; nv];
    for v in body.vertices() {
        let i = v.id().index();
        if partial && at(&pinned, i) {
            continue;
        }
        let on_moved = !partial
            || body
                .edges()
                .any(|e| moves(e.id().index()) && e.geometry().ends.contains(&v.id()));
        if !on_moved {
            continue;
        }
        let p = map.map(v.point(), &mut budget, cx.stop)?;
        if let Some(slot) = points.get_mut(i) {
            *slot = Some(p);
        }
    }
    let point_of = |v: VertexId| {
        points
            .get(v.index())
            .copied()
            .flatten()
            .or_else(|| body.vertex(v).map(scx_brep::Vertex::point))
    };

    let mut surfaces: Vec<(FaceId, Surface, f64)> = Vec::new();
    for f in body.faces() {
        let id = f.id();
        if !is_chosen(id) {
            continue;
        }
        let dom = f
            .uv_box()
            .ok_or_else(|| refused(MorphRefusal::NoDomain { face: id }))?;
        let (s, m) = refit_surface(f.surface(), dom, map, fit_aim, &mut budget, cx.stop)?
            .ok_or_else(|| refused(MorphRefusal::FaceFit { face: id }))?;
        surfaces.push((id, s, m));
    }
    let mut curves: Vec<Option<Curve>> = vec![None; ne];
    for e in body.edges() {
        let i = e.id().index();
        if !moves(i) {
            continue;
        }
        let g = e.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            continue;
        };
        let [a, b] = g.ends;
        let ends = [point_of(a), point_of(b)];
        let [Some(a), Some(b)] = ends else {
            return Err(MorphError::Defect(MorphDefect::Fit));
        };
        let (c, m) = refit_curve(curve, *interval, [a, b], map, fit_aim, &mut budget, cx.stop)?
            .ok_or_else(|| refused(MorphRefusal::EdgeFit { edge: e.id() }))?;
        if let (Some(slot), Some(mm)) = (curves.get_mut(i), miss.get_mut(i)) {
            *slot = Some(c);
            *mm = m;
        }
    }

    // The gaps of the chosen faces' kept pcurves on the new surfaces.
    let zone = cx.doc.resolution().zone().mm();
    let mut bounds: Vec<(FaceId, Vec<Option<Arc<Recorded>>>)> = Vec::new();
    let mut reach = vec![0.0f64; ne];
    for (id, s, sm) in &surfaces {
        let Some(f) = body.face(*id) else { continue };
        let mut b = Vec::new();
        for u in f.uses() {
            let edge = u.edge();
            let i = edge.id().index();
            let old = u
                .record()
                .bound
                .as_ref()
                .map_or(zone, |r| r.acc.length().mm());
            let em = miss.get(i).copied().unwrap_or(0.0);
            let curve = curves.get(i).and_then(Option::as_ref);
            let gap = match (&u.record().geom, &edge.geometry().shape) {
                (
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                    EdgeShape::Curve { curve: c0, .. },
                ) => gap(s, pc, curve.unwrap_or(c0), *interval),
                (UseGeom::Point(uv), _) => {
                    point_of(u.start().id()).map_or(f64::INFINITY, |p| s.point(*uv).distance(p))
                }
                _ => 0.0,
            };
            if gap.is_nan() || gap > aim {
                return Err(refused(MorphRefusal::Gap {
                    face: *id,
                    edge: edge.id(),
                }));
            }
            let bound = gap.max(sm + em + old);
            if let Some(r) = reach.get_mut(i) {
                *r = r.max(bound);
            }
            b.push(Some(sampled(bound)?));
        }
        bounds.push((*id, b));
    }

    let mut draft = body.edit();
    for v in body.vertices() {
        if let Some(Some(p)) = points.get(v.id().index())
            && let Some(rec) = draft.vertex_mut(v.id())
        {
            rec.point = *p;
        }
    }
    for e in body.edges() {
        let i = e.id().index();
        let r = reach.get(i).copied().unwrap_or(0.0);
        let curve = curves.get_mut(i).and_then(Option::take);
        if curve.is_none() && r == 0.0 {
            continue;
        }
        let old = e.accuracy().map_or(0.0, |a| a.acc.length().mm());
        let acc = sampled(r.max(old).max(zone))?;
        if let Some(g) = draft.edge_mut(e.id()) {
            if let Some(c) = curve
                && let EdgeShape::Curve { curve, .. } = &mut g.shape
            {
                *curve = c;
            }
            g.accuracy = Some(acc);
        }
    }
    for ((id, s, _), (_, b)) in surfaces.into_iter().zip(bounds) {
        if let Some(rec) = draft.face_mut(id) {
            rec.surface = s;
            let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            for (u, b) in uses.zip(b) {
                u.bound = b;
            }
        }
    }
    finished(draft, cx, budget.used())
}

/// `bx`, the body's box, less the margin [`Brep::bounding_box`] grows it by (the largest
/// face accuracy and the resolution zone): a box the body's points stay within, so a body
/// flush with a reference domain's edge reads as inside it. The box itself where the margin
/// would empty it.
fn unpadded(body: &Brep, bx: Extent3d) -> Option<Extent3d> {
    let acc = body
        .faces()
        .filter_map(scx_brep::Face::accuracy)
        .map(|a| a.length().mm())
        .fold(0.0, f64::max);
    let m = acc + body.resolution().zone().mm();
    let (lo, hi) = (bx.min(), bx.max());
    // Each side less the margin and the few ulps its growth rounded by.
    let shrink = |a: f64, b: f64| {
        let m = m + 8.0 * f64::EPSILON * a.abs().max(b.abs());
        if b - a > 2.0 * m {
            (a + m, b - m)
        } else {
            let c = (a + b) / 2.0;
            (c, c)
        }
    };
    let (x0, x1) = shrink(lo.x, hi.x);
    let (y0, y1) = shrink(lo.y, hi.y);
    let (z0, z1) = shrink(lo.z, hi.z);
    Extent3d::from_corners(Point3::new(x0, y0, z0), Point3::new(x1, y1, z1)).or(Some(bx))
}

/// The largest distance at samples between `pc` lifted onto `s` and `c`, over `over`.
fn gap(s: &Surface, pc: &Curve2, c: &Curve, over: Extent1d) -> f64 {
    uniform(over.min(), over.max(), GAP_SAMPLES)
        .into_iter()
        .map(|t| s.point(pc.point(t)).distance(c.point(t)))
        .fold(0.0, f64::max)
}
