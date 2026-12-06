// Written for solidcorex. Apache-2.0.
//! A face read on its surface and trims for a measure (PF1397): its parameter box, the spans
//! of an iso-u line inside it, its surface's point, outward normal and area scale at a
//! parameter, and points along its trims in uv.
//!
//! From solidcore at 303f928276: `topology::face::p4::TrimmedFace` (`new`, `uv_bounds`,
//! `v_spans`, `sample`, `boundary_samples`) and its ops wrapper `measure::TrimmedFace`
//! with `Body::with_trimmed_face`.
//!
//! | pin | here |
//! |---|---|
//! | `TrimmedFace::new(kernel, brep, face, outward)`: makes missing uv trims under a lock | [`trimmed_face`]: a body's face always has its pcurves, so it is a view of `&Brep` |
//! | `outer_faceuse`: `None` for material on both sides; a sheet takes its upward use | [`trimmed_face`] refuses [`NoMaterialSide`](BodyqRefusal::NoMaterialSide) for both sides solid; a sheet faces along its surface's normal |
//! | the box: the stored uv domain of a rectangular trim, else the hull of the trim curves | [`TrimmedFace::uv_bounds`]: the extent the loops reach ([`Face::uv_extent`]) |
//! | `v_spans`: `face_classify_uv_line` over the box, the `Face`-class intervals | [`TrimmedFace::v_spans`]: the line cut where it meets a pcurve, each piece's middle placed by [`Face::contains_uv`] |
//! | `sample`: refused outside the natural domain; at a pole the limit normal | [`TrimmedFace::sample`]: the same; a NURBS pole's limit normal approached from the box's middle, `None` at a cone's apex |
//! | `boundary_samples(n)`: `n` in `2..=257` per oriented trim curve | [`TrimmedFace::boundary_samples`]: the same per use, along its sense; a collapsed use is its one point |

use scx_brep::{Brep, Face, FaceId, FaceSide, UseGeom, UvSide};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::math::UnitVec3;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::face_chart::rectangular_trim;
use crate::geom::ABOVE;
use crate::reach::finite;
use scx_brep::Entity;

/// The fewest and most samples per trim curve [`TrimmedFace::boundary_samples`] takes, the
/// pin's (`2..=257`).
pub const BOUNDARY_SAMPLES: std::ops::RangeInclusive<u16> = 2..=257;

/// A face's surface at one parameter ([`TrimmedFace::sample`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceSample {
    /// The point.
    pub point: Point3,
    /// The unit normal out of the face's material (along the surface's normal for a sheet);
    /// `None` where the surface has none from any side (a cone's apex).
    pub normal: Option<UnitVec3>,
    /// The area scale `|S_u x S_v|`, in mm² per unit of parameter area: zero at a pole.
    pub jacobian: f64,
}

/// A body face read on its surface and trims ([`trimmed_face`]).
#[derive(Debug, Clone, Copy)]
pub struct TrimmedFace<'a> {
    face: Face<'a>,
    bounds: Extent2d,
    rectangular: bool,
    reversed: bool,
}

/// Face `face` of `body`, ready to measure on its surface and trims.
///
/// # Errors
///
/// Refused for a face the body does not have, or one with material on both sides
/// ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)); a
/// [`Defect`](BodyqDefect::NoUvBox) for a face whose loops reach no finite uv box of some
/// width in both directions.
pub fn trimmed_face(body: &Brep, face: FaceId) -> Result<TrimmedFace<'_>, BodyqError> {
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front && back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    let no_box = BodyqError::Defect(BodyqDefect::NoUvBox { face });
    let bounds = f.uv_extent().ok_or(no_box)?;
    let (lo, hi) = (bounds.min(), bounds.max());
    let widths = [hi.x - lo.x, hi.y - lo.y];
    if !widths.iter().all(|w| w.is_finite() && *w > 0.0) {
        return Err(no_box);
    }
    Ok(TrimmedFace {
        face: f,
        bounds,
        rectangular: rectangular_trim(body, face, bounds),
        reversed: front,
    })
}

impl TrimmedFace<'_> {
    /// The face's parameter box: the extent its loops reach in uv.
    #[must_use]
    pub const fn uv_bounds(&self) -> Extent2d {
        self.bounds
    }

    /// The spans, in ascending `v`, of the iso-u line at `u` inside the face, within the
    /// box's `v` range: empty for a `u` outside the box. The line is cut where it meets a
    /// pcurve (each meeting halved to adjacent floats; a stretch of a pcurve along the line,
    /// or a touch, cut at its ends), and a piece is kept when its middle is proved inside the
    /// face; kept pieces that meet are one span. A piece too short for the boundary's
    /// enclosures to place ([`UvSide::Near`]) is left out, as the pin leaves out its
    /// on-the-boundary intervals. A rectangular trim is its whole box, as the pin's.
    /// One unit of work per piece of a pcurve looked at.
    ///
    /// # Errors
    ///
    /// Refused for a `u` that is not finite; a [`Defect`](BodyqDefect::NoUvSide) where the
    /// boundary cannot place a piece; Exhausted or Cancelled.
    pub fn v_spans(
        &self,
        u: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Extent1d>, BodyqError> {
        finite(u)?;
        let (lo, hi) = (self.bounds.min(), self.bounds.max());
        if !(lo.x..=hi.x).contains(&u) {
            return Ok(Vec::new());
        }
        let whole = Extent1d::new(lo.y, hi.y).into_iter();
        if self.rectangular {
            return Ok(whole.collect());
        }
        let scale = [lo.x, lo.y, hi.x, hi.y]
            .iter()
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        let mut cuts = vec![lo.y, hi.y];
        for l in self.face.loops() {
            for us in l.uses() {
                stop.check()?;
                if let UseGeom::Pcurve { curve, interval } = us.geom() {
                    meetings(curve, *interval, u, scale, budget, stop, &mut cuts)?;
                }
            }
        }
        cuts.retain(|v| (lo.y..=hi.y).contains(v));
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let id = self.face.id();
        let mut spans: Vec<Extent1d> = Vec::new();
        for w in cuts.windows(2) {
            let [a, b] = *w else { continue };
            let side = self
                .face
                .contains_uv(Point2::new(u, 0.5 * a + 0.5 * b))
                .ok_or(BodyqError::Defect(BodyqDefect::NoUvSide { face: id }))?;
            if side != UvSide::Inside {
                continue;
            }
            match spans.last_mut() {
                Some(last) if last.max() == a => {
                    if let Some(joined) = Extent1d::new(last.min(), b) {
                        *last = joined;
                    }
                }
                _ => spans.extend(Extent1d::new(a, b)),
            }
        }
        Ok(spans)
    }

    /// The surface's point, normal out of the face's material and area scale at `uv`.
    /// Where the surface's partials are parallel (a pole), the area scale is zero and a NURBS
    /// surface's normal is its limit approached from the middle of the face's box.
    ///
    /// # Errors
    ///
    /// Refused for a `uv` that is not finite
    /// ([`NotFinite`](BodyqRefusal::NotFinite)) or outside the surface's domain
    /// ([`OutOfRange`](BodyqRefusal::OutOfRange)); a [`Defect`](BodyqDefect::Surface) for
    /// a surface whose partials there are not finite.
    pub fn sample(&self, uv: Point2) -> Result<FaceSample, BodyqError> {
        finite(uv.x)?;
        finite(uv.y)?;
        let surface = self.face.surface();
        let domain = surface.domain();
        if !(in_domain(domain.u, uv.x) && in_domain(domain.v, uv.y)) {
            return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
        }
        let defect = BodyqError::Defect(BodyqDefect::Surface {
            face: self.face.id(),
        });
        let jet = surface.jet::<1>(uv, ABOVE);
        let (su, sv) = (jet.get(1, 0).ok_or(defect)?, jet.get(0, 1).ok_or(defect)?);
        let area = su.cross(sv);
        let jacobian = area.length();
        if !(jet.point().length().is_finite() && jacobian.is_finite()) {
            return Err(defect);
        }
        // A route by the point, not a fallback: where the surface has no normal of its own
        // (a pole), the one asked for is the limit there.
        let normal = match surface.normal(uv, ABOVE) {
            Some(n) => Some(n),
            None => self.pole_normal(surface, uv),
        }
        .map(|n| if self.reversed { -n } else { n });
        Ok(FaceSample {
            point: jet.point().to_point(),
            normal,
            jacobian: if area.normalized().is_some() {
                jacobian
            } else {
                0.0
            },
        })
    }

    /// A NURBS surface's limit normal at a pole `uv`, approached from the middle of the box
    /// (the pin's `evaluate_surface_normal` there). Not a fallback after a failure: a
    /// surface with no normal at a point has none to give, and the limit is the one asked.
    fn pole_normal(&self, surface: &Surface, uv: Point2) -> Option<UnitVec3> {
        let Surface::Nurbs(n) = surface else {
            return None;
        };
        let mid = self.bounds.mid();
        let dir = [mid.x - uv.x, mid.y - uv.y];
        let pole = n.pole_normal(uv.to_array(), dir, 0.0).ok()?;
        let [x, y, z] = pole.normal;
        UnitVec3::checked(Vec3::new(x, y, z))
    }

    /// Points of the face's trims in uv: `per_use` points along each pcurve use in its
    /// sense, evenly in its parameter, both ends included, loop by loop; a collapsed use is
    /// its one point. They help find extremes; they do not enclose them.
    ///
    /// # Errors
    ///
    /// Refused for a count outside [`BOUNDARY_SAMPLES`]
    /// ([`Items`](BodyqRefusal::Items)); Cancelled.
    pub fn boundary_samples(&self, per_use: u16, stop: &Stop) -> Result<Vec<Point2>, BodyqError> {
        if !BOUNDARY_SAMPLES.contains(&per_use) {
            return Err(BodyqError::Refused(BodyqRefusal::Items {
                given: usize::from(per_use),
            }));
        }
        let last = f64::from(per_use - 1);
        let mut out = Vec::new();
        for l in self.face.loops() {
            for us in l.uses() {
                stop.check()?;
                match us.geom() {
                    UseGeom::Pcurve { curve, interval } => {
                        let (a, b) = match us.sense() {
                            Sense::Forward => (interval.min(), interval.max()),
                            Sense::Reversed => (interval.max(), interval.min()),
                        };
                        out.extend((0..per_use).map(|i| {
                            let s = f64::from(i) / last;
                            curve.point(a + s * (b - a))
                        }));
                    }
                    UseGeom::Point(p) => out.push(*p),
                }
            }
        }
        Ok(out)
    }
}

/// Whether `x` lies in the parameter range `d` defines.
fn in_domain(d: ParamDomain, x: f64) -> bool {
    match d {
        ParamDomain::Bounded(e) => (e.min()..=e.max()).contains(&x),
        ParamDomain::AtLeast { from, .. } => x >= from,
        ParamDomain::AtMost { to, .. } => x <= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
    }
}

/// Pushes onto `cuts` the `v` of every place where `curve` over `over` meets the iso-u line
/// at `u`: pieces whose `u` enclosure misses `u` are set aside; a piece whose `u` is
/// monotone (its derivative's enclosure signed) meets it at most once, found by halving to
/// adjacent floats, with an end whose enclosure holds `u` cut too (a meeting at a vertex
/// that rounding puts past the end); a piece whose `u` enclosure is within rounding of
/// `scale` of `u` runs along the line and is cut at both ends; others are halved, and a
/// piece that can no longer be halved is cut at its middle (a touch).
fn meetings(
    curve: &Curve2,
    over: Extent1d,
    u: f64,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
    cuts: &mut Vec<f64>,
) -> Result<(), BodyqError> {
    let rounding = gamma(8) * scale;
    let mut stack = vec![(over.min(), over.max())];
    while let Some((a, b)) = stack.pop() {
        budget.charge(1)?;
        stop.check()?;
        let e = curve.enclose_over(a, b);
        if !(e.x.lo <= u && u <= e.x.hi) {
            continue;
        }
        if e.x.hi - e.x.lo <= gamma(8) * e.x.mag() + rounding {
            cuts.extend([curve.point(a).y, curve.point(b).y]);
            continue;
        }
        let d = curve.enclose_jet_over(a, b).d[0].x;
        if d.lo > 0.0 || d.hi < 0.0 {
            for t in [a, b] {
                let end = curve.enclose_over(t, t);
                if end.x.lo <= u && u <= end.x.hi {
                    cuts.push(curve.point(t).y);
                }
            }
            let f = |t: f64| curve.point(t).x - u;
            let (fa, fb) = (f(a), f(b));
            if fa.signum() != fb.signum() {
                cuts.push(curve.point(halve(a, b, fa < 0.0, &f)).y);
            }
            continue;
        }
        let m = 0.5 * a + 0.5 * b;
        if !(a < m && m < b) {
            cuts.push(curve.point(m).y);
            continue;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    Ok(())
}

/// The one sign change of `f` in `[a, b]` (`f(a)` negative when `low_negative`), halved to
/// adjacent floats; the end whose value is nearer zero.
fn halve(mut a: f64, mut b: f64, low_negative: bool, f: &impl Fn(f64) -> f64) -> f64 {
    loop {
        let m = 0.5 * a + 0.5 * b;
        if !(a < m && m < b) {
            break;
        }
        let v = f(m);
        if v == 0.0 {
            return m;
        }
        if (v < 0.0) == low_negative {
            a = m;
        } else {
            b = m;
        }
    }
    if f(a).abs() <= f(b).abs() { a } else { b }
}
