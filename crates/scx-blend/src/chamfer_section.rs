// Written for solidcorex. Apache-2.0.
//! A chamfer's offsets on faces that bend in the section (row `PF2094`, the pin's #25592,
//! `blend/chamfer_section.rs`): the offsets `r_1`, `r_2` whose point has its feet at the asked
//! setbacks, each the straight line from the edge to its foot on the face's own curve, in the
//! plane square to the edge.
//!
//! [`crate::size`] reads a chamfer's sizes on two straight sections (the supports' tangent
//! lines), so a face that bends in the plane square to the edge (a sphere meeting a cylinder,
//! a cylinder meeting a plane along its axis) puts the feet of those offsets at the wrong
//! distances. Here each support is the circle of its normal curvature at the edge, which is
//! the section itself only where the section is a circle or a line (the caller decides that,
//! `crate::trace`'s chain pass, from the supports' exact class). A setback is the straight
//! distance from the edge to its foot (a chord of the circle: the foot is
//! `2 asin(kappa d / 2) / kappa` of arc round from the edge), as a drawing dimensions it, and
//! an angle is the angle between the chamfer's line and the tangent of the face the distance
//! is on, at that distance's foot. The feet are `F_i = C_i(s_i)` with the offsets' point
//! `P = F_i + r_i m_i(s_i)`, `m_i` the circle's normal towards its centre: two equations for
//! two offsets, solved exactly.
//!
//! Sizes with no chamfer on that section (an angle's line that misses the other face,
//! distances whose feet leave the wedge, offsets whose setbacks on the straight section fold
//! at the wedge) are not refused here: [`Section::NoChamfer`] says so, and the caller measures
//! the size on the straight section instead, as the pin does.
//!
//! The pin's chord size (`ChamferSize::Chord`, reached only from its SMLib records) has no
//! scx size and is not ported.

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::fmath;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section as Profile;

use crate::TraceError;
use crate::chain::{Measured, Reading, curvature_vector};
use crate::closed::Rims;
use crate::size::{Chamfer, Size, SizeError};

/// A support's curvature in the section below which the face counts as straight there (the
/// pin's `chamfer_section::STRAIGHT`).
pub(crate) const STRAIGHT: f64 = 1e-12;

/// Why a distance and angle has no chamfer: its line misses the other face.
pub(crate) const MISSES: &str = "the chamfer's line does not meet the other face";

/// A chamfer's size in the section, the first along support 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Asked {
    /// The straight distances from the edge to the feet on supports 1 and 2.
    Distances([f64; 2]),
    /// The straight distance to the foot on support 1, and the chamfer's angle (radians) to
    /// support 1's tangent there.
    DistanceAngle { distance: f64, angle: f64 },
}

/// What the exact section gives for a chamfer's sizes ([`offsets`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Section {
    /// The offsets `r_1`, `r_2` of the chamfer, the first off support 1, the straight
    /// distances from the edge to the feet on each, and the feet in the section's frame
    /// (`x` into support 1, `y` square to it towards support 2).
    Fits {
        offsets: [f64; 2],
        setbacks: [f64; 2],
        feet: [Vec2; 2],
    },
    /// No chamfer of these sizes on the section, and why.
    NoChamfer(&'static str),
}

/// One support in the section plane: the edge at the origin, `t` the unit direction into the
/// face, `m` the unit direction towards the other face, `kappa` how far the face bends
/// towards `m` (1/length, negative away from it).
#[derive(Clone, Copy)]
struct Support {
    t: Vec2,
    m: Vec2,
    kappa: f64,
}

impl Support {
    /// The point at arc length `s` along the face from the edge.
    fn point(&self, s: f64) -> Vec2 {
        let k = self.kappa;
        let (along, towards) = if k.abs() < STRAIGHT {
            (s, 0.5 * k * s * s)
        } else {
            // 1 - cos(ks) as 2 sin^2(ks / 2): no cancellation for a small bend
            let half = fmath::sin(0.5 * k * s);
            (fmath::sin(k * s) / k, 2.0 * half * half / k)
        };
        self.t * along + self.m * towards
    }

    /// The face's unit tangent at arc length `s`, pointing away from the edge.
    fn tangent(&self, s: f64) -> Vec2 {
        let (sn, c) = fmath::sin_cos(self.kappa * s);
        self.t * c + self.m * sn
    }

    /// The face's unit normal towards its centre of curvature (towards `m` for a straight
    /// face) at arc length `s`.
    fn inward(&self, s: f64) -> Vec2 {
        let (sn, c) = fmath::sin_cos(self.kappa * s);
        self.m * c - self.t * sn
    }

    /// The arc length along the face to the point the straight distance `d` from the edge (a
    /// chord `d` of its circle), or `None` where the circle is not `d` across (`|kappa| d > 2`).
    fn arc_at(&self, d: f64) -> Option<f64> {
        let k = self.kappa;
        if k.abs() < STRAIGHT {
            return Some(d);
        }
        let half = 0.5 * k * d;
        // at the diameter itself `half` may round a few ulps past 1
        (half.abs() <= 1.0 + 4.0 * f64::EPSILON)
            .then(|| 2.0 * fmath::asin(half.clamp(-1.0, 1.0)) / k)
    }

    /// The arc length of the point `p` on the face's circle (from the edge), or `None` where
    /// it falls behind the edge.
    fn arc_of(&self, p: Vec2) -> Option<f64> {
        let k = self.kappa;
        let (x, y) = (p.dot(self.t), p.dot(self.m));
        let s = if k.abs() < STRAIGHT {
            x
        } else {
            fmath::atan2(k * x, 1.0 - k * y) / k
        };
        (s.is_finite() && s > 0.0).then_some(s)
    }
}

/// The two supports of a wedge `wedge` between them, whose faces bend towards the other face
/// by `kappa`.
fn supports(wedge: f64, kappa: [f64; 2]) -> [Support; 2] {
    let (s, c) = fmath::sin_cos(wedge);
    [
        Support {
            t: Vec2::new(1.0, 0.0),
            m: Vec2::new(0.0, 1.0),
            kappa: kappa[0],
        },
        Support {
            t: Vec2::new(c, s),
            m: Vec2::new(s, -c),
            kappa: kappa[1],
        },
    ]
}

/// The offsets of the point that stands off `a` and `b` at the feet `fa`, `fb` (arc lengths),
/// at a wedge whose sine and cosine are `(s, c)`.
fn offsets_at(a: &Support, b: &Support, fa: f64, fb: f64, (s, c): (f64, f64)) -> Section {
    let (ma, mb) = (a.inward(fa), b.inward(fb));
    let (pa, pb) = (a.point(fa), b.point(fb));
    // r_a m_a - r_b m_b = F_b - F_a
    let rhs = pb - pa;
    let det = -ma.cross(mb);
    // the pin's own bound on the 2x2 determinant of two unit normals
    if !(det.is_finite() && det.abs() > 1e-12) {
        return Section::NoChamfer("the chamfer's normals at its feet are parallel");
    }
    let ra = -rhs.cross(mb) / det;
    let rb = ma.cross(rhs) / det;
    if !(ra.is_finite() && rb.is_finite() && ra > 0.0 && rb > 0.0) {
        return Section::NoChamfer(
            "the chamfer's distances fold on the faces' curves: its feet leave the wedge",
        );
    }
    // the offsets are read again as the setbacks on the straight section that give them
    // (`crate::size`): past a right angle one of them can fall to 0 or below, and no chamfer
    // of the edge's kind holds those offsets
    let held = [(rb + ra * c) / s, (ra + rb * c) / s];
    if !held.iter().all(|d| d.is_finite() && *d > 0.0) {
        return Section::NoChamfer(
            "the chamfer's offsets put a setback on the straight section behind the edge",
        );
    }
    Section::Fits {
        offsets: [ra, rb],
        setbacks: [pa.length(), pb.length()],
        feet: [pa, pb],
    }
}

/// The arc length along `b` where the ray from `from` along the unit `dir` meets it first.
fn ray_meets(b: &Support, from: Vec2, dir: Vec2) -> Option<f64> {
    let k = b.kappa;
    // the pin's own bounds on a parallel ray and on a root at the ray's start
    if k.abs() < STRAIGHT {
        let denom = dir.cross(b.t);
        if denom.abs() < 1e-14 {
            return None;
        }
        let lambda = -from.cross(b.t) / denom;
        return (lambda > 0.0)
            .then(|| b.arc_of(from + dir * lambda))
            .flatten();
    }
    let centre = b.m * (1.0 / k);
    let radius = 1.0 / k.abs();
    let w = from - centre;
    let half = dir.dot(w);
    let disc = half * half - (w.dot(w) - radius * radius);
    if disc.is_nan() || disc < 0.0 {
        return None;
    }
    let root = disc.sqrt();
    let (lo, hi) = (-half - root, -half + root);
    [lo, hi]
        .into_iter()
        .filter(|l| *l > 1e-14)
        .find_map(|l| b.arc_of(from + dir * l))
}

/// The offsets of a chamfer of size `asked` between supports of wedge `wedge` (radians, in
/// `(0, pi)`) that bend towards the other face by `kappa` (1/length, per support), the first
/// size along support 1 (module docs). The caller has read the sizes positive and finite.
pub(crate) fn offsets(wedge: f64, kappa: [f64; 2], asked: Asked) -> Section {
    const LONGER_THAN_ACROSS: &str = "a setback is longer than the face's curve is across";
    if !(wedge.is_finite() && wedge > 0.0 && wedge < core::f64::consts::PI) {
        return Section::NoChamfer("the wedge is not between 0 and pi");
    }
    let [a, b] = supports(wedge, kappa);
    let (fa, fb) = match asked {
        Asked::Distances([da, db]) => match (a.arc_at(da), b.arc_at(db)) {
            (Some(fa), Some(fb)) => (fa, fb),
            _ => return Section::NoChamfer(LONGER_THAN_ACROSS),
        },
        Asked::DistanceAngle { distance, angle } => {
            let Some(fa) = a.arc_at(distance) else {
                return Section::NoChamfer(LONGER_THAN_ACROSS);
            };
            let from = a.point(fa);
            let (sa, ca) = fmath::sin_cos(angle);
            let dir = a.inward(fa) * sa - a.tangent(fa) * ca;
            let Some(fb) = ray_meets(&b, from, dir) else {
                return Section::NoChamfer(MISSES);
            };
            (fa, fb)
        }
    };
    if !(fa.is_finite() && fb.is_finite() && fa > 0.0 && fb > 0.0) {
        return Section::NoChamfer("a setback is not positive");
    }
    offsets_at(&a, &b, fa, fb, fmath::sin_cos(wedge))
}

// ---------------------------------------------------------------- a chain's links

/// A link's chamfer measured on its faces' curves ([`on_chain`]), in its reading's face
/// order: the offsets, the straight distances from the edge to the feet, and the feet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Curved {
    pub(crate) offsets: [f64; 2],
    pub(crate) setbacks: [f64; 2],
    pub(crate) feet: [Point3; 2],
    /// The offsets with the first size's face first: the frame links compare in.
    along_first: [f64; 2],
}

/// How far a link's own wedge may be from its chain's for its chamfer to be measured on its
/// faces' curves (the pin's `(own - wedge).abs() <= 1e-5` in `prepare_chamfers_along`).
const OWN_WEDGE: f64 = 1e-5;

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// A link's chamfer on its faces' curves: `Ok(None)` where it is read on the straight section
/// (no chamfer size, a section the faces do not hold exactly, faces that do not bend, a link
/// measured at another wedge than its own), with whether its faces bend at all.
fn link(
    body: &Brep,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    rims: &Rims<'_>,
) -> Result<(Option<Curved>, bool), TraceError> {
    let (Ok(r), Some(wedge)) = (&m.reading, m.wedge) else {
        return Ok((None, false));
    };
    // a side that rolls over is supported by another face than the reading's
    if m.conflicting || r.faces.iter().any(|f| rims.onto(e, *f).is_some()) {
        return Ok((None, false));
    }
    measured(body, e, r, wedge, size, |f| rims.analytic(f).map(|a| &**a))
}

/// The chamfer `size` of edge `e` read at `r`, measured at its chain's wedge `wedge`, on its
/// faces' curves where its section is exact (module docs), each face's surface or the
/// analytic one `stand_in` names for it; with whether its faces bend at all. `Ok(None)` where
/// it is read on the straight section.
///
/// # Errors
///
/// As [`on_chain`], for one edge.
pub(crate) fn measured<'s>(
    body: &'s Brep,
    e: EdgeId,
    r: &Reading,
    wedge: f64,
    size: &Size,
    stand_in: impl Fn(FaceId) -> Option<&'s Surface>,
) -> Result<(Option<Curved>, bool), TraceError> {
    let refuse = |cause| TraceError::Size { edge: e, cause };
    let Size::Chamfer(chamfer) = *size else {
        return Ok((None, false));
    };
    // a chamfer held by its offsets is not measured from the edge
    if matches!(chamfer, Chamfer::Offsets { .. }) {
        return Ok((None, false));
    }
    let Reading {
        p,
        faces,
        uv,
        n: _,
        into,
    } = *r;
    let [b0, b1] = into;
    let towards = [unit(b1 - b0 * b0.dot(b1)), unit(b0 - b1 * b1.dot(b0))];
    let [Some(m0), Some(m1)] = towards else {
        return Ok((None, false));
    };
    let mut bends = [0.0; 2];
    let mut surfaces = Vec::with_capacity(2);
    for (((slot, face), (uv, b)), towards) in bends
        .iter_mut()
        .zip(faces)
        .zip(uv.into_iter().zip(into))
        .zip([m0, m1])
    {
        let s = body
            .face(face)
            .ok_or(TraceError::NotTwoFaces { edge: e })?
            .surface();
        let k = curvature_vector(s, uv, b).ok_or(TraceError::NoFoot { edge: e, face })?;
        *slot = k.dot(towards);
        surfaces.push(stand_in(face).unwrap_or(s));
    }
    let bent = bends.iter().any(|x| x.abs() > STRAIGHT);
    let own = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let exact = match surfaces.as_slice() {
        [s0, s1] => scx_surface::blend::sections_exact([s0, s1], [p, p]),
        _ => false,
    };
    if !(bent && exact && (own - wedge).abs() <= OWN_WEDGE) {
        return Ok((None, bent));
    }
    let positive = |l: scx_num::units::Length| {
        let x = l.mm();
        if x.is_finite() && x > 0.0 {
            Ok(x)
        } else {
            Err(refuse(SizeError::NotPositive { size: l }))
        }
    };
    // the size along its first face, and which of the reading's faces that is
    let along_index = |along| match faces {
        [f, _] if f == along => Ok(0),
        [_, f] if f == along => Ok(1),
        _ => Err(refuse(SizeError::NotAlong {
            edge: e,
            face: along,
        })),
    };
    let (asked, first) = match chamfer {
        Chamfer::Equal(d) => {
            let d = positive(d)?;
            (Asked::Distances([d, d]), 0)
        }
        Chamfer::Distances {
            first,
            second,
            along,
        } => (
            Asked::Distances([positive(first)?, positive(second)?]),
            along_index(along)?,
        ),
        Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        } => {
            if !(angle.is_finite() && angle > 0.0) {
                return Err(refuse(SizeError::AngleOutOfRange { angle }));
            }
            (
                Asked::DistanceAngle {
                    distance: positive(distance)?,
                    angle,
                },
                along_index(along)?,
            )
        }
        Chamfer::Offsets { .. } => return Ok((None, bent)),
    };
    let other = 1 - first;
    let at = |xs: [f64; 2], i: usize| xs.get(i).copied().unwrap_or(0.0);
    // the section's frame: `x` into the first size's face, `y` towards the other
    let (x, y) = if first == 0 { (b0, m0) } else { (b1, m1) };
    let kappa = [at(bends, first), at(bends, other)];
    match offsets(wedge, kappa, asked) {
        Section::Fits {
            offsets: along_first,
            setbacks,
            feet,
        } => {
            let to3 = |f: Vec2| p + x * f.x + y * f.y;
            let swap = |v: [f64; 2]| if first == 0 { v } else { [v[1], v[0]] };
            let [fa, fb] = feet;
            let feet = if first == 0 {
                [to3(fa), to3(fb)]
            } else {
                [to3(fb), to3(fa)]
            };
            Ok((
                Some(Curved {
                    offsets: swap(along_first),
                    setbacks: swap(setbacks),
                    feet,
                    along_first,
                }),
                bent,
            ))
        }
        // no chamfer of the sizes asked on the section: refused (ruled 12-08, PF2094; the
        // pin measures it on the straight section, docs/12
        // `chamfer-section-straight-fallback`)
        Section::NoChamfer(MISSES) => {
            let angle = match chamfer {
                Chamfer::DistanceAngle { angle, .. } => angle,
                _ => f64::NAN,
            };
            Err(refuse(SizeError::AngleMissesFace { edge: e, angle }))
        }
        Section::NoChamfer(why) => Err(refuse(SizeError::NoSectionChamfer { edge: e, why })),
    }
}

/// Each link of a chain with its chamfer measured on its faces' curves where it takes one
/// (module docs; the pin's `chain_takes_curved` in `prepare_chamfers_along`, #25592): one
/// decision for the whole chain, taken only when every link has such offsets and they agree,
/// each within half the tolerance `tol` over the chain, compared with the first size's face
/// first. Otherwise every link keeps its straight section, as the pin's do. `sizes` are the
/// links' own, in order.
///
/// # Errors
///
/// [`SizeError::AngleMissesFace`] and [`SizeError::NoSectionChamfer`] where a link's sizes
/// have no chamfer on its exact section; [`SizeError::AngleNotHeld`] for a distance and angle
/// beside a face that bends in a section that is not exact or not taken by the chain (the
/// straight section would end its line on the tangent plane, row `BL30`).
pub(crate) fn on_chain(
    body: &Brep,
    edges: &[EdgeId],
    sizes: &[Size],
    section: Profile,
    rims: &Rims<'_>,
    measured: &mut [Measured],
    tol: f64,
) -> Result<(), TraceError> {
    if !matches!(section, Profile::Chord | Profile::Conic(_)) {
        return Ok(());
    }
    let mut links = Vec::with_capacity(measured.len());
    for ((m, e), size) in measured.iter().zip(edges).zip(sizes) {
        links.push((link(body, *e, m, size, rims)?, size, *e));
    }
    let whole = chain_takes_curved(
        links
            .iter()
            .map(|((c, _), _, _)| c.as_ref().map(|c| c.along_first)),
        0.5 * tol,
    );
    for (m, ((c, bent), size, e)) in measured.iter_mut().zip(links) {
        if matches!(size, Size::Chamfer(Chamfer::DistanceAngle { .. }))
            && bent
            && !(whole && c.is_some())
        {
            return Err(TraceError::Size {
                edge: e,
                cause: SizeError::AngleNotHeld { edge: e },
            });
        }
        m.curved = if whole { c } else { None };
    }
    Ok(())
}

/// Whether a tangent chain whose edges' offsets on curves are `members` (`None` for an edge
/// that keeps its straight section) takes them: one decision for the whole chain, the same
/// from each of its edges (the pin's `chain_takes_curved`). Every edge has them and each
/// offset's spread over the chain is at most `tol`; an empty chain takes none.
fn chain_takes_curved(members: impl IntoIterator<Item = Option<[f64; 2]>>, tol: f64) -> bool {
    let mut low = [f64::INFINITY; 2];
    let mut high = [f64::NEG_INFINITY; 2];
    let mut any = false;
    for member in members {
        let Some(r) = member else {
            return false;
        };
        any = true;
        for ((lo, hi), x) in low.iter_mut().zip(high.iter_mut()).zip(r) {
            *lo = lo.min(x);
            *hi = hi.max(x);
        }
    }
    any && low.iter().zip(high).all(|(lo, hi)| hi - lo <= tol)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;
    use core::f64::consts::PI;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    fn fits(wedge: f64, kappa: [f64; 2], asked: Asked) -> [f64; 2] {
        match offsets(wedge, kappa, asked) {
            Section::Fits { offsets, .. } => offsets,
            Section::NoChamfer(why) => panic!("no chamfer: {why}"),
        }
    }

    /// The pin's `a_chain_s_offsets_on_curves_are_one_decision_for_all_its_edges`: offsets of
    /// 1, 1 + 2^-16 and 1 + 2 * 2^-16 spread 2^-15, past a 2e-5 tolerance, so no edge takes
    /// them, though the middle one is within it of each of the others; the first two spread
    /// 2^-16, so both take them, whichever comes first. An edge with none keeps the whole
    /// chain straight.
    #[test]
    fn a_chain_s_offsets_on_curves_are_one_decision_for_all_its_edges() {
        let step = 1.0 / 65536.0;
        let r = |x: f64| Some([x, x + 1.0]);
        let three = [r(1.0), r(1.0 + step), r(1.0 + 2.0 * step)];
        for turn in 0..3 {
            let mut order = three;
            order.rotate_left(turn);
            assert!(!chain_takes_curved(order, 2e-5), "{order:?}");
        }
        assert!(chain_takes_curved([r(1.0), r(1.0 + step)], 2e-5));
        assert!(chain_takes_curved([r(1.0 + step), r(1.0)], 2e-5));
        assert!(!chain_takes_curved([r(1.0), None], 2e-5));
    }

    /// The pin's `straight_faces_give_the_planar_offsets`: straight supports give
    /// `crate::size`'s wedge formulas.
    #[test]
    fn straight_faces_give_the_planar_offsets() {
        let w = 0.7 * PI;
        let [r1, r2] = fits(w, [0.0, 0.0], Asked::Distances([1.0, 2.0]));
        let (s, c) = fmath::sin_cos(w);
        assert!(close(r1, (2.0 - c) / s) && close(r2, (1.0 - 2.0 * c) / s));
        let [q1, q2] = fits(
            w,
            [0.0, 0.0],
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.4,
            },
        );
        let d2 = fmath::sin(0.4) / fmath::sin(w + 0.4);
        assert!(close(q1, (d2 - c) / s) && close(q2, (1.0 - d2 * c) / s));
    }

    /// The pin's `a_sphere_s_feet_are_the_asked_distance_from_the_edge`: on the sphere's
    /// circle r 3 the chord 0.3 from the edge is `2 x 3 asin(0.3 / 6)` of arc round it.
    #[test]
    fn a_sphere_s_feet_are_the_asked_distance_from_the_edge() {
        // a cylinder r 2 with a spherical end r 3: they meet at 131.81 degrees inside
        let w = 2.3;
        let kappa = [0.0, 1.0 / 3.0];
        let Section::Fits {
            offsets, setbacks, ..
        } = offsets(w, kappa, Asked::Distances([0.3, 0.3]))
        else {
            panic!("no chamfer");
        };
        let [ra, rb] = offsets;
        let [a, b] = supports(w, kappa);
        let on_sphere = 6.0 * fmath::asin(0.3 / 6.0);
        let foot = b.point(on_sphere);
        assert!(close(foot.length(), 0.3));
        assert!(
            close(setbacks[0], 0.3) && close(setbacks[1], 0.3),
            "{setbacks:?}"
        );
        let pa = a.point(0.3) + a.inward(0.3) * ra;
        let pb = foot + b.inward(on_sphere) * rb;
        assert!(close(pa.x, pb.x) && close(pa.y, pb.y));
    }

    /// The pin's `a_slight_bend_keeps_its_rise`: 10 along a bend of 1e-10 rises
    /// `k s^2 / 2 = 5e-9` (less 2e-28), where `1 - cos(k s)` would cancel to nothing.
    #[test]
    fn a_slight_bend_keeps_its_rise() {
        let [a, _] = supports(1.0, [1e-10, 0.0]);
        let p = a.point(10.0);
        assert!((p.y - 5e-9).abs() <= 1e-12 * 5e-9, "{}", p.y);
        assert!((p.x - 10.0).abs() <= 1e-12, "{}", p.x);
    }

    /// The pin's `sizes_with_no_chamfer_on_the_section_are_not_an_error` (less its chord
    /// size, which scx has not): distances 1 and 0.1 at a wedge of 0.3 pi on straight faces
    /// fold (0.1 < cos(0.3 pi) = 0.59); a chord 3 on a circle of radius 1 is longer than it is
    /// across; a line at 0.5 rad off a face, beside a circle of radius 0.1 bending away (no point of it
    /// higher than 0.1), misses it; a wedge
    /// outside (0, pi) has no section.
    #[test]
    fn sizes_with_no_chamfer_on_the_section_are_not_refused_here() {
        let no = |s: Section| matches!(s, Section::NoChamfer(_));
        assert!(no(offsets(
            0.3 * PI,
            [0.0, 0.0],
            Asked::Distances([1.0, 0.1])
        )));
        assert!(no(offsets(1.0, [0.0, 1.0], Asked::Distances([1.0, 3.0]))));
        assert!(no(offsets(
            0.5 * PI,
            [0.0, -10.0],
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.5,
            }
        )));
        assert!(no(offsets(4.0, [0.0, 0.0], Asked::Distances([1.0, 1.0]))));
    }

    /// A distance and angle on a straight face beside a circle (BL30's case) ends on the
    /// circle: a right wedge, the other face the circle of radius 5 bending towards the first
    /// (centre 5 along its inward normal), distance 1 and angle 45 degrees. The far foot lies
    /// on that circle, the chamfer's line from the first foot makes 45 degrees with support 1,
    /// and the offsets' point stands `r_1` off support 1 and `r_2` inside the circle.
    #[test]
    fn a_distance_and_angle_ends_on_the_curved_face() {
        let w = 0.5 * PI;
        let kappa = [0.0, 0.2];
        let Section::Fits {
            offsets: [ra, rb],
            feet: [fa, fb],
            ..
        } = offsets(
            w,
            kappa,
            Asked::DistanceAngle {
                distance: 1.0,
                angle: 0.25 * PI,
            },
        )
        else {
            panic!("no chamfer");
        };
        let [_, b] = supports(w, kappa);
        let centre = b.m * 5.0;
        let radius = |q: Vec2| (q - centre).length();
        assert!(close(fa.x, 1.0) && fa.y.abs() <= 1e-15, "{fa:?}");
        assert!(close(radius(fb), 5.0), "{fb:?}");
        let g = fb - fa;
        assert!(close(g.y, -g.x), "{g:?}");
        let p = Vec2::new(fa.x, ra);
        assert!(close(radius(p), 5.0 - rb), "{p:?} {rb}");
    }
}
