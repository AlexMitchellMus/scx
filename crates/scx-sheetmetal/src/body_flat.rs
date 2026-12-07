// Written for solidcorex. Apache-2.0.
//! A body's faces laid flat: one face in its chart's frame ([`flatten`]), or several laid edge
//! to edge in one plane ([`flatten_faces`]) (ported from the pin's ops `develop.rs`, PF1902).
//!
//! | pin (`solidcore-ops/src/develop.rs`) | here |
//! |---|---|
//! | `flatten(record, face, depth, target) -> Flat` | [`flatten`]`(&Brep, FaceId, depth, target) -> `[`BodyFlat`] |
//! | `flatten_faces(record, faces, depth, target) -> Vec<Flat>` | [`flatten_faces`] |
//! | `Flat { development, loops, bound }` | [`BodyFlat`]: a [`Laid`] and the [`FlatFace`] (its bound is [`FlatFace::bound`]) |
//! | `Development`, `Placement` | [`Laid`], [`Rigid2`] |
//! | `flat_face`, `pcurves_within` and `kf::along` | `developed`: each use's own pcurve as its NURBS form (`pcurve_form`), run with the loop |
//! | `side` (a shell entry's `forward` against the form's turn) | `sides`: the face's front for a face of a solid with the material behind it, a sheet's first face's front, every other face by the senses of the edge it is reached over |
//! | `Rigid2::onto(from, to, slack)` and its `EdgesDiffer` check | `onto`: the lengths' check, then [`Rigid2::onto`] by the first end and the chord |
//! | `at_face`, `DevelopRefusal { face, why }` | [`FlattenError::At`] with a [`FlattenRefusal`] |
//!
//! The pin read each face's uv box from its stored domain; scx stores none, so a B-spline face
//! is certified flat over the box its pcurves reach ([`Curve2::extent_over`]). The pin's
//! `pcurves_within` rebuilt pcurves from the edges' curves; scx keeps every use's pcurve, so
//! it is read as it stands: a line, a circle, an ellipse or a NURBS pcurve has an exact NURBS
//! form; a helix's angle line (its height moving with its angle) has none in the arcs uv and
//! is laid by its chart, a line on a cylinder (PF1916); any other kind is refused
//! ([`FlattenRefusal::NoExactImage`]). The pin's sheet side came from
//! the shell entry's sense; scx's faces carry none, so `depth` runs along the first face's
//! natural normal on a sheet (a caller wanting the other side passes `-depth`), and along
//! the outward one on a solid.

use core::f64::consts::TAU;
use core::fmt;
use std::collections::VecDeque;

use scx_brep::{Brep, Face, FaceId, FaceSide, Finished};
use scx_curve::Curve2;
use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame2, Sense};
use scx_num::motion2::Rigid2;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::face_chart::{ChartRefusal, FaceChart};
use crate::flat_face::{
    FaceRefusal, FlatFace, UvPiece, develop_certified_face, develop_face, same_image,
};
use crate::laid::Laid;
use crate::spline_flat::{FlatRefusal, certify_flat};
use crate::spline_walk::WalkRefusal;
use crate::uncertainty::{LaidRefusal, Uncertainty};

/// A face laid flat: where its chart lies ([`Laid`]: its surface, depth, placement and
/// mirror) and its loops' edges in the face's order, carried there.
#[derive(Clone, Debug, PartialEq)]
pub struct BodyFlat {
    /// The face.
    pub face: FaceId,
    /// Its development.
    pub laid: Laid,
    /// Its loops' edges laid flat, in the face's order.
    pub flat: FlatFace,
}

/// Why a face is not laid flat.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FlattenRefusal {
    /// A loop that is a lone vertex.
    VertexLoop,
    /// A use whose pcurve has no exact image on its surface's development (a spline pcurve
    /// on a B-spline face that is an angle line or wave), or whose interval is empty.
    NoExactImage,
    /// A use whose pcurve is a curve through a chart (an `OnChart` pcurve): laying it flat
    /// needs a certified bound on its image's fourth derivative, which has no closed form here
    /// (PF1923).
    OnChart,
    /// The surface has no chart at the depth (a sphere or a torus, a depth past an axis).
    Chart(ChartRefusal),
    /// A B-spline surface not certified flat over the face's box.
    NotFlat(FlatRefusal),
    /// The certified walk of a B-spline face's loops refuses.
    Walk(WalkRefusal),
    /// The chart's development of the loops, a move, or two images of a shared edge.
    Face(FaceRefusal),
    /// The placement's uncertainty refuses.
    Laid(LaidRefusal),
    /// The two images of the edge the face is laid along differ in length past `allowed`.
    EdgesDiffer {
        /// The face's own image's length.
        from: f64,
        /// The placed face's image's length.
        to: f64,
        /// The rounding and the ends' bounds allowed.
        allowed: f64,
    },
    /// No face of the list laid before it shares an edge with it.
    Unreached,
}

/// Why faces are not laid flat: a bad argument, or a face's refusal.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FlattenError {
    /// No face given.
    NoFaces,
    /// A face given twice.
    Repeated(FaceId),
    /// A face the body does not have.
    Missing(FaceId),
    /// A depth not finite, or a target not finite and above 0.
    NotFinite,
    /// A face's refusal.
    At {
        /// The face.
        face: FaceId,
        /// Why.
        why: FlattenRefusal,
    },
}

impl fmt::Display for FlattenRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::VertexLoop => f.write_str("a loop is a lone vertex"),
            Self::NoExactImage => f.write_str("a pcurve has no exact NURBS form"),
            Self::OnChart => f.write_str("a pcurve through a chart has no certified flat image"),
            Self::Chart(r) => write!(f, "the surface has no chart: {r}"),
            Self::NotFlat(r) => write!(f, "the surface is not certified flat: {r}"),
            Self::Walk(r) => write!(f, "the certified walk refuses: {r}"),
            Self::Face(r) => write!(f, "{r}"),
            Self::Laid(r) => write!(f, "{r}"),
            Self::EdgesDiffer { from, to, allowed } => write!(
                f,
                "the shared edge's images differ in length ({from} against {to}, past {allowed})"
            ),
            Self::Unreached => f.write_str("no face laid before it shares an edge with it"),
        }
    }
}

impl fmt::Display for FlattenError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face to lay flat"),
            Self::Repeated(_) => f.write_str("a face is given twice"),
            Self::Missing(_) => f.write_str("a face is not in the body"),
            Self::NotFinite => f.write_str("a depth or a target is not finite"),
            Self::At { why, .. } => write!(f, "a face is not laid flat: {why}"),
        }
    }
}

impl core::error::Error for FlattenRefusal {}
impl core::error::Error for FlattenError {}

/// Face `face` of `body` laid flat at `depth` along its surface's natural normal, in its
/// chart's own frame ([`Rigid2::IDENTITY`]); `target` bounds a certified edge. A plane,
/// cylinder or cone lies flat by its chart ([`develop_face`]); a B-spline surface certified
/// flat over the box its pcurves reach by a walk of its loops ([`develop_certified_face`]),
/// the first loop's first edge from the origin along `+x`.
///
/// # Errors
/// [`FlattenError::NotFinite`], [`FlattenError::Missing`]; [`FlattenError::At`] with the face
/// for its refusal.
pub fn flatten(
    body: &Brep,
    face: FaceId,
    depth: f64,
    target: f64,
) -> Result<BodyFlat, FlattenError> {
    numbers(depth, target)?;
    let f = body.face(face).ok_or(FlattenError::Missing(face))?;
    let flat = developed(f, depth, target).map_err(|why| FlattenError::At { face, why })?;
    Ok(BodyFlat {
        face,
        laid: Laid {
            surface: f.surface().clone(),
            depth,
            placement: Rigid2::IDENTITY,
            mirrored: false,
        },
        flat,
    })
}

/// The faces `faces` of `body` laid flat in one plane: `faces[0]` in its chart's frame, every
/// other face against a placed face along an edge they share, reached breadth first. `depth`
/// is along the sheet's side ([module docs](self)); a face the sheet uses against its natural
/// normal is developed at `-depth` and mirrored. One [`BodyFlat`] per entry, in order. Once
/// all are placed every pair of images of a shared edge is proved one curve ([`same_image`]),
/// each face within the uncertainty its placement carries ([`Uncertainty::laid`]).
///
/// # Errors
/// [`FlattenError::NoFaces`], [`FlattenError::Repeated`], [`FlattenError::Missing`],
/// [`FlattenError::NotFinite`]; [`FlattenError::At`] with the face for its refusal:
/// [`FlattenRefusal::Unreached`] for a face no placed face shares an edge with,
/// [`FlattenRefusal::EdgesDiffer`] where the edge it is laid along differs in length,
/// [`FlattenRefusal::Face`] where two images of a shared edge are not proved one (a box's
/// corner: `ImagesApart`), and as [`flatten`].
pub fn flatten_faces(
    body: &Brep,
    faces: &[FaceId],
    depth: f64,
    target: f64,
) -> Result<Vec<BodyFlat>, FlattenError> {
    numbers(depth, target)?;
    if faces.is_empty() {
        return Err(FlattenError::NoFaces);
    }
    let mut views = Vec::with_capacity(faces.len());
    for (i, &id) in faces.iter().enumerate() {
        if faces.iter().take(i).any(|&g| g == id) {
            return Err(FlattenError::Repeated(id));
        }
        views.push(body.face(id).ok_or(FlattenError::Missing(id))?);
    }
    let index = |id: FaceId| faces.iter().position(|&g| g == id);
    let at = |i: usize, why: FlattenRefusal| {
        faces
            .get(i)
            .map_or(FlattenError::NoFaces, |&face| FlattenError::At {
                face,
                why,
            })
    };

    // The sides and the edge each face is reached over, breadth first from the first.
    let sides = sides(&views, &index).map_err(|i| at(i, FlattenRefusal::Unreached))?;
    let mut flats = Vec::with_capacity(faces.len());
    for (i, f) in views.iter().enumerate() {
        let on = *sides.get(i).ok_or(FlattenError::NoFaces)?;
        let made = developed(*f, if on { depth } else { -depth }, target).map_err(|w| at(i, w))?;
        flats.push(if on { made } else { made.mirrored() });
    }

    // Each face's motion and how far that motion may lay it from where it truly lies.
    let mut placed: Vec<Option<(Rigid2, Uncertainty)>> = vec![None; faces.len()];
    if let Some(first) = placed.first_mut() {
        *first = Some((Rigid2::IDENTITY, Uncertainty::NONE));
    }
    let mut queue = VecDeque::from([0usize]);
    while let Some(a) = queue.pop_front() {
        let Some((m_a, u_a)) = placed.get(a).copied().flatten() else {
            continue;
        };
        let (Some(face_a), Some(flat_a)) = (views.get(a), flats.get(a)) else {
            continue;
        };
        for u in face_a.uses() {
            for r in u.edge().uses() {
                let Some(b) = index(r.face().id()) else {
                    continue;
                };
                if b == a || placed.get(b).is_some_and(Option::is_some) {
                    continue;
                }
                let a_img = image(flat_a, u.lp().index(), u.position())
                    .ok_or_else(|| at(a, FlattenRefusal::Face(FaceRefusal::NoExactImage)))?
                    .moved(&m_a)
                    .map_err(|e| at(a, FlattenRefusal::Face(e)))?;
                let b_img = flats
                    .get(b)
                    .and_then(|fl| image(fl, r.lp().index(), r.position()))
                    .ok_or_else(|| at(b, FlattenRefusal::Face(FaceRefusal::NoExactImage)))?;
                let opposite = sides.get(a) == sides.get(b);
                let laid = lay(&a_img, b_img, &u_a, opposite).map_err(|w| at(b, w))?;
                if let Some(slot) = placed.get_mut(b) {
                    *slot = Some(laid);
                }
                queue.push_back(b);
            }
        }
    }
    let motions = placed
        .iter()
        .enumerate()
        .map(|(i, m)| m.ok_or_else(|| at(i, FlattenRefusal::Unreached)))
        .collect::<Result<Vec<_>, _>>()?;

    // Every pair of images of a shared edge, each once.
    for (a, face_a) in views.iter().enumerate() {
        for u in face_a.uses() {
            for r in u.edge().uses() {
                let Some(b) = index(r.face().id()) else {
                    continue;
                };
                if b <= a {
                    continue;
                }
                let placed_image = |i: usize, lp: usize, pos: usize| {
                    let (m, un) = motions.get(i).ok_or(FaceRefusal::NoExactImage)?;
                    let e = flats
                        .get(i)
                        .and_then(|fl| image(fl, lp, pos))
                        .ok_or(FaceRefusal::NoExactImage)?;
                    Ok::<_, FaceRefusal>((e.moved(m)?, *un))
                };
                let (a_img, u_a) = placed_image(a, u.lp().index(), u.position())
                    .map_err(|e| at(a, FlattenRefusal::Face(e)))?;
                let (b_img, u_b) = placed_image(b, r.lp().index(), r.position())
                    .map_err(|e| at(b, FlattenRefusal::Face(e)))?;
                let reversed = sides.get(a) == sides.get(b);
                same_image(&a_img, &u_a, &b_img, &u_b, reversed)
                    .map_err(|e| at(b, FlattenRefusal::Face(e)))?;
            }
        }
    }

    let mut out = Vec::with_capacity(faces.len());
    for (i, ((f, made), (m, _))) in views.iter().zip(&flats).zip(&motions).enumerate() {
        let on = sides.get(i).copied().unwrap_or(true);
        out.push(BodyFlat {
            face: f.id(),
            laid: Laid {
                surface: f.surface().clone(),
                depth: if on { depth } else { -depth },
                placement: *m,
                mirrored: !on,
            },
            flat: made.moved(m).map_err(|e| at(i, FlattenRefusal::Face(e)))?,
        });
    }
    Ok(out)
}

/// Refuses a depth not finite, or a target not finite and above 0.
fn numbers(depth: f64, target: f64) -> Result<(), FlattenError> {
    if depth.is_finite() && target.is_finite() && target > 0.0 {
        Ok(())
    } else {
        Err(FlattenError::NotFinite)
    }
}

/// Edge `pos` of loop `lp` of a flat face.
fn image(flat: &FlatFace, lp: usize, pos: usize) -> Option<&crate::flat_face::FlatEdge> {
    flat.loops.get(lp).and_then(|l| l.get(pos))
}

/// Whether each face is used on its natural normal's side: the first by its material (the
/// front of a face of a solid with the material behind it; a sheet's front), every other the
/// same as the face it is first reached from when the two run their shared edge against each
/// other (their natural normals agree), the other side when they run it the same way. `Err`
/// with the index of a face no face before it reaches.
fn sides(
    views: &[Face<'_, Finished>],
    index: &impl Fn(FaceId) -> Option<usize>,
) -> Result<Vec<bool>, usize> {
    let mut sides: Vec<Option<bool>> = vec![None; views.len()];
    if let (Some(first), Some(slot)) = (views.first(), sides.first_mut()) {
        let back_solid = first.shell(FaceSide::Back).region().is_solid();
        let front_solid = first.shell(FaceSide::Front).region().is_solid();
        *slot = Some(!front_solid || back_solid);
    }
    let mut queue = VecDeque::from([0usize]);
    while let Some(a) = queue.pop_front() {
        let (Some(face_a), Some(Some(on_a))) = (views.get(a), sides.get(a).copied()) else {
            continue;
        };
        for u in face_a.uses() {
            for r in u.edge().uses() {
                let Some(b) = index(r.face().id()) else {
                    continue;
                };
                if b == a || sides.get(b).is_some_and(Option::is_some) {
                    continue;
                }
                if let Some(slot) = sides.get_mut(b) {
                    *slot = Some(if r.sense() == u.sense() { !on_a } else { on_a });
                }
                queue.push_back(b);
            }
        }
    }
    sides.iter().enumerate().map(|(i, s)| s.ok_or(i)).collect()
}

/// The motion laying `b_img` onto `a_img` (placed), the two run against each other when
/// `opposite` (the faces on one side of the sheet), and its uncertainty against `u_a`: the
/// pin's `Rigid2::onto` (the lengths agree within the ends' bounds and the rounding, then the
/// first end onto the first, the chord onto the chord) and `Uncertainty::laid`.
fn lay(
    a_img: &crate::flat_face::FlatEdge,
    b_img: &crate::flat_face::FlatEdge,
    u_a: &Uncertainty,
    opposite: bool,
) -> Result<(Rigid2, Uncertainty), FlattenRefusal> {
    let ([a0, a1], [ea0, ea1]) = a_img.ends().map_err(FlattenRefusal::Face)?;
    let ([b0, b1], eb) = b_img.ends().map_err(FlattenRefusal::Face)?;
    let slack = ea0 + ea1 + eb[0] + eb[1];
    let (to, to_bounds) = if opposite {
        ([a1, a0], [ea1, ea0])
    } else {
        ([a0, a1], [ea0, ea1])
    };
    let m = onto([b0, b1], to, slack)?;
    let u = u_a
        .laid([b0, b1], eb, to, to_bounds)
        .map_err(FlattenRefusal::Laid)?;
    Ok((m, u))
}

/// The pin's `Rigid2::onto`: the lengths of `from` and `to` agree within `slack` and the
/// rounding of the comparison (`γ4 (lf + lt) + γ1 Σ (|x| + |y|)` over the four ends), and the
/// motion takes `from[0]` onto `to[0]` and the chord onto the chord.
fn onto(from: [Point2; 2], to: [Point2; 2], slack: f64) -> Result<Rigid2, FlattenRefusal> {
    let ends = [from[0], from[1], to[0], to[1]];
    if !(ends.iter().all(|p| p.x.is_finite() && p.y.is_finite())
        && slack >= 0.0
        && slack.is_finite())
    {
        return Err(FlattenRefusal::Laid(LaidRefusal::NotFinite));
    }
    let (df, dt) = (from[1] - from[0], to[1] - to[0]);
    let (lf, lt) = (df.length(), dt.length());
    if !(lf.is_finite() && lt.is_finite()) {
        return Err(FlattenRefusal::Laid(LaidRefusal::NotFinite));
    }
    if !(lf > 0.0 && lt > 0.0) {
        return Err(FlattenRefusal::Laid(LaidRefusal::EdgeNoLength));
    }
    let magnitude: f64 = ends.iter().map(|p| p.x.abs() + p.y.abs()).sum();
    let allowed = slack + gamma(4) * (lf + lt) + gamma(1) * magnitude;
    if (lf - lt).abs() > allowed {
        return Err(FlattenRefusal::EdgesDiffer {
            from: lf,
            to: lt,
            allowed,
        });
    }
    Rigid2::onto(from[0], df, to[0], dt).ok_or(FlattenRefusal::Laid(LaidRefusal::NotFinite))
}

/// Face `f` developed at `depth` in its chart's frame: each use's pcurve as its NURBS form,
/// run with its loop; a B-spline surface certified flat over the box they reach and walked,
/// any other surface by its chart.
fn developed(f: Face<'_, Finished>, depth: f64, target: f64) -> Result<FlatFace, FlattenRefusal> {
    // The class is the surface's: a B-spline's is the certified class, any other the chart's,
    // refused before any pcurve is read (the pin's order).
    let chart = match f.surface() {
        Surface::Nurbs(_) => None,
        s => Some(FaceChart::of(s, depth).map_err(FlattenRefusal::Chart)?),
    };
    let mut loops = Vec::new();
    let mut reach: Option<[[f64; 2]; 2]> = None;
    for lp in f.loops() {
        let mut row = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
                return Err(FlattenRefusal::VertexLoop);
            };
            let form = use_form(curve, *interval)?;
            let forward = u.sense() == Sense::Forward;
            if chart.is_none() {
                let b = curve
                    .extent_over(interval.min(), interval.max(), 0.0)
                    .ok_or(FlattenRefusal::NoExactImage)?;
                let (lo, hi) = (b.min(), b.max());
                reach = Some(match reach {
                    None => [[lo.x, hi.x], [lo.y, hi.y]],
                    Some([[u0, u1], [v0, v1]]) => {
                        [[u0.min(lo.x), u1.max(hi.x)], [v0.min(lo.y), v1.max(hi.y)]]
                    }
                });
            }
            row.push(form.along(forward));
        }
        loops.push(row);
    }
    match (chart, f.surface()) {
        (Some(chart), _) => develop_face(&chart, &loops, target).map_err(FlattenRefusal::Face),
        (None, Surface::Nurbs(n)) => {
            // a B-spline face's pcurves are walked as NURBS curves: an angle line is a
            // revolved surface's, never such a face's
            let loops = loops
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .map(|c| match c {
                            UvPiece::Nurbs(c) => Ok(c),
                            UvPiece::Angle { .. } | UvPiece::Wave { .. } => {
                                Err(FlattenRefusal::NoExactImage)
                            }
                        })
                        .collect::<Result<Vec<_>, _>>()
                })
                .collect::<Result<Vec<_>, _>>()?;
            let domain = reach.ok_or(FlattenRefusal::Face(FaceRefusal::NoLoops))?;
            let flat = certify_flat(n, domain).map_err(FlattenRefusal::NotFlat)?;
            develop_certified_face(&flat, depth, &loops, target).map_err(FlattenRefusal::Walk)
        }
        (None, _) => Err(FlattenRefusal::Chart(ChartRefusal::NotExactClass)),
    }
}

/// A use's pcurve as the piece its development reads ([`pcurve_form`]); a pcurve through a
/// chart is refused by name ([`FlattenRefusal::OnChart`], PF1923), any other with no form
/// [`FlattenRefusal::NoExactImage`].
fn use_form(c: &Curve2, interval: Extent1d) -> Result<UvPiece, FlattenRefusal> {
    if matches!(c, Curve2::OnChart(_)) {
        return Err(FlattenRefusal::OnChart);
    }
    pcurve_form(c, interval).ok_or(FlattenRefusal::NoExactImage)
}

/// The NURBS form of a use's pcurve over its interval: a line's degree 1 on its own
/// parameter; an angle line's at a fixed other coordinate (a circle about a cylinder's or a
/// cone's axis, a straight line in uv run once within its arcs' turn) degree 1 between its
/// ends, not on its parameter; a circle's quarter arcs on the arcs parameter of its angle (scx-curve's
/// `nurbs_form`, in the plane), a NURBS pcurve restricted. Its ends are the pcurve's at the
/// interval's; inside, a circle's parameter is not the pcurve's, which the development does
/// not read (it lays the image). `None` for any other kind or an empty interval.
fn pcurve_form(c: &Curve2, interval: Extent1d) -> Option<UvPiece> {
    let (lo, hi) = (interval.min(), interval.max());
    if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    match c {
        // a helix's angle line: no NURBS form in the arcs uv, laid by its chart (PF1916)
        Curve2::AngleLine(l) if l.rate() != 0.0 => Some(UvPiece::Angle {
            line: *l,
            run: [lo, hi],
        }),
        // an oblique section of a cylinder on it: laid by its chart as certified spans
        Curve2::AngleWave(w) => Some(UvPiece::Wave {
            wave: *w,
            run: [lo, hi],
        }),
        _ => nurbs_pcurve(c, lo, hi).map(UvPiece::Nurbs),
    }
}

/// [`pcurve_form`]'s NURBS forms, over `lo < hi`.
fn nurbs_pcurve(c: &Curve2, lo: f64, hi: f64) -> Option<NurbsCurve<2>> {
    let interval = Extent1d::new(lo, hi)?;
    match c {
        Curve2::Line(l) => {
            let k = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
            NurbsCurve::new(
                k,
                vec![l.point(lo).to_array(), l.point(hi).to_array()],
                None,
            )
            .ok()
        }
        Curve2::AngleLine(l) if l.rate() == 0.0 && hi - lo <= TAU => {
            // Each end on the arc inside the interval: a whole turn's end is the turn's.
            let (p, q) = (
                l.jet::<0>(lo, Approach::Above).point,
                l.jet::<0>(hi, Approach::Below).point,
            );
            let k = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
            NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None).ok()
        }
        Curve2::Circle(circle) => {
            let r = circle.radius().mm();
            conic(circle.frame(), [r, r * circle.sense().sign()], lo, hi)
        }
        // an ellipse's quarter arcs on the arcs parameter of its angle, as a circle's (PF1916)
        Curve2::Ellipse(e) => conic(
            e.frame(),
            [e.semi_x().mm(), e.semi_y().mm() * e.sense().sign()],
            lo,
            hi,
        ),
        Curve2::Nurbs(_) => match c.restrict(interval).ok()? {
            Curve2::Nurbs(n) => Some((*n).clone()),
            _ => None,
        },
        _ => None,
    }
}

/// The conic `o + x rx cos t + y ry sin t` of `frame` over the angles `lo..hi` as quarter
/// arcs on the arcs parameter (scx-curve's `nurbs_form`, in the plane); `None` past a turn.
fn conic(frame: &Frame2, [r, ry]: [f64; 2], lo: f64, hi: f64) -> Option<NurbsCurve<2>> {
    let arcs = Arcs::turn(TAU);
    let (a, b) = (arcs.parameter(lo), arcs.parameter(hi));
    if !arcs.fits(a, b) {
        return None;
    }
    let (knots, ctrl) = arcs.bezier(a, b);
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let points = ctrl
        .iter()
        .map(|&(cs, sn, _)| (o + x * (r * cs) + y * (ry * sn)).to_array())
        .collect();
    let weights = ctrl.iter().map(|&(_, _, w)| w).collect();
    NurbsCurve::new(KnotVector::new(2, knots).ok()?, points, Some(weights)).ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Ellipse2;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::Approach;

    // PF1916: an ellipse's pcurve (an oblique section of a cylinder on its cap plane) has an
    // exact NURBS form: its quarter arcs, through the ellipse's own points at the interval's
    // ends, every point of it on the ellipse (truth: `(x/a)^2 + (y/b)^2 = 1` in its frame).
    #[test]
    fn an_ellipse_pcurve_has_its_exact_form() {
        let (a, b) = (3.0, 1.25);
        let frame = Frame2::new(Point2::new(1.0, -2.0), Vec2::new(0.6, 0.8)).unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let e = Ellipse2::new(frame, Length::from_mm(a), Length::from_mm(b), sense).unwrap();
            let c = Curve2::Ellipse(e);
            let (lo, hi) = (0.3, 4.9);
            let Some(UvPiece::Nurbs(n)) = pcurve_form(&c, Extent1d::new(lo, hi).unwrap()) else {
                panic!("no NURBS form");
            };
            let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
            let d = n.domain();
            for i in 0..=64 {
                let t = d.min() + (d.max() - d.min()) * f64::from(i) / 64.0;
                let [px, py] = n.point(t, Approach::Above).unwrap();
                let w = Point2::new(px, py) - o;
                let (ex, ey) = (w.dot(x) / a, w.dot(y) / b);
                assert!((ex * ex + ey * ey - 1.0).abs() <= 1e-14, "{t}: {ex} {ey}");
            }
            for (t, at) in [(d.min(), lo), (d.max(), hi)] {
                let [px, py] = n.point(t, Approach::Above).unwrap();
                assert!((Point2::new(px, py) - c.point(at)).length() <= 1e-14);
            }
        }
    }

    // PF1923: a pcurve through a chart is refused by name, not as a pcurve with no form
    // (its flat image needs a certified fourth-derivative bound through the chart's inverse);
    // an angle wave is kept as itself for its chart (PF1916).
    #[test]
    fn a_pcurve_through_a_chart_is_refused_by_name() {
        use scx_curve::{Chart, ChartKind, Curve, Line, OnChart};
        use scx_num::frame::Frame;
        use scx_num::vector3d::{Point3, Vec3};
        let line =
            Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.6, 0.8)).unwrap());
        let chart = Chart::new(
            Frame::WORLD,
            Sense::Forward,
            ChartKind::Cylinder {
                radius: Length::from_mm(1.0),
            },
        )
        .unwrap();
        let over = Extent1d::new(0.0, 0.5).unwrap();
        let on = OnChart::new(
            line,
            chart,
            over,
            [Point2::new(0.0, 0.0), Point2::new(0.3, 0.4)],
        )
        .unwrap();
        let c = Curve2::OnChart(std::sync::Arc::new(on));
        assert_eq!(use_form(&c, over), Err(FlattenRefusal::OnChart));
        let wave =
            scx_curve::AngleWave2::new(Arcs::turn(TAU), 0.3, Sense::Forward, 1.5, -0.25, 0.75)
                .unwrap();
        assert_eq!(
            use_form(&Curve2::AngleWave(wave), over),
            Ok(UvPiece::Wave {
                wave,
                run: [0.0, 0.5]
            })
        );
    }

    // PF1916: a helix's angle line is kept as itself for its chart; one of no rise is still
    // the degree-1 segment between its ends.
    #[test]
    fn an_angle_line_is_laid_by_its_chart() {
        let arcs = Arcs::turn(TAU);
        let helix = scx_curve::AngleLine2::new(
            arcs,
            scx_curve::AngleAxis::U,
            0.0,
            Sense::Forward,
            0.0,
            2.0,
        )
        .unwrap();
        let over = Extent1d::new(0.5, 1.5).unwrap();
        assert_eq!(
            pcurve_form(&Curve2::AngleLine(helix), over),
            Some(UvPiece::Angle {
                line: helix,
                run: [0.5, 1.5]
            })
        );
        let flat = scx_curve::AngleLine2::new(
            arcs,
            scx_curve::AngleAxis::U,
            0.0,
            Sense::Forward,
            1.0,
            0.0,
        )
        .unwrap();
        assert!(matches!(
            pcurve_form(&Curve2::AngleLine(flat), over),
            Some(UvPiece::Nurbs(_))
        ));
    }
}
