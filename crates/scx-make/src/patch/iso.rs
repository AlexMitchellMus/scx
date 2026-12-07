// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft geom `fill_iso.rs` (`iso_fill`, its one-patch layout), the pin's
// general fill (pin 303f928276), which has no upstream.
// Changes: the four sides are worked as `coons` works them (`looped`: exact forms in
// homogeneous coordinates, standard form, made compatible exactly), the start is the shared
// Coons net, the rows' coefficients are `scx_forms::fill::basis::TensorBasis`'s and the
// normal equations `scx_num::ordered_solve::Normal`, the pin's; stations come from the
// caller's [`MatchedStationsFn`](super::StationsFn) at fractions of each side, each located
// on its side by its point; the result is one face over the whole surface with each side's
// distance certified (`span_bound`), as [`coons`](super::coons) gives. Not here yet: loops
// of three, five or more sides (the pin's pole, centre and ring layouts), orders above G1,
// and the crown.
//! The isoparametric fill of four sides through points (row PF1799), the pin's general fill
//! (`fill_iso::iso_fill`) on a loop of four corners: one tensor patch whose boundary rows are
//! the sides exactly, its inside least squares.
//!
//! - **The start**: the bilinearly blended Coons patch of the sides ([`super::coons`]'s net),
//!   at degree at least two with points (a degree-one patch refined stays bilinear and follows
//!   no point) and at least one more than the continuity asked.
//! - **The inside**: with the boundary rows held, the inner control points minimise, by least
//!   squares, the misfit to the conditions plus a vanishing multiple of the thin-plate energy
//!   `S_uu^2 + 2 S_uv^2 + S_vv^2` (its weight `scx_forms::fill::guide_regularization`, the
//!   pin's). G1 at a station: `n . c' = 0` for the cross derivative `c'` into the patch (`n`
//!   the face's normal there), and the weak rows `w . c' = s`, `t . c' = a` in its tangent
//!   plane (`w` the leave direction, `t = n x w`) holding the Coons start's own cross
//!   derivative turned into that plane, weighed [`HERMITE_WEIGHT`]. Within [`CLASH_SHARE`] of
//!   a corner whose two faces' tangent planes no one surface meets (a box's walls), a station
//!   is not held to the angle tolerance and its rows fade in over the next share by a
//!   smoothstep (the pin's `corner_orders`, `Asked`). Across the patch's own C0 knot lines
//!   (a side's break, a circle's quarter joint) the derivatives either side are held in the
//!   ratio of the crossing sides' speeds. Each point is a position row at its nearest point
//!   of the last solution, fitted again (Hoschek's parameter correction), [`ROUNDS`] rounds.
//! - **Refinement**: the spans along u (or v) are halved while the normals at the stations of
//!   the sides running that way miss the faces' by more than the angle tolerance beyond the
//!   edge's own lean out of the face's tangent plane; both ways while a point is missed or the
//!   patch folds; up to [`MAX_ISO_SPANS`] spans and [`MAX_BANDED_POINTS`] free points. A fill
//!   that then still misses the angle or a point, or folds, is refused
//!   ([`PatchUnsupported::IsoShort`]).
//!
//! The boundary is exact by construction; each side's distance from the patch is certified
//! as the Coons patch's. The station angles decide refinement only: the joins of the face
//! placed are proved on the result by its caller.

use scx_brep::op::Cx;
use scx_forms::fill::basis::{TensorBasis, Term};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::ordered_solve::Normal;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_nurbs_surface::coons::{self as shared, Rows};
use scx_surface::certificate::SpanBound;

use super::coons::pair;
use super::matched::StationsFn;
use super::{
    H, MAX_FILL_POINTS, MatchedAcross, PatchError, PatchRefusal, PatchSide, PatchUnsupported, Side,
    defect, from_net, held, looped, side_bound, target, unit,
};
use crate::Made;
use crate::face::{Bound, face};
use scx_brep::FaceId;

/// Most spans of the fill's space each way (the pin's `MAX_ISO_SPANS`).
pub const MAX_ISO_SPANS: usize = 64;
/// Most free control points one solve takes (the pin's `MAX_BANDED_POINTS`).
pub const MAX_BANDED_POINTS: usize = 6000;
/// Stations per span of a side (the pin's).
const STATIONS_PER_SPAN: usize = 6;
/// Stations per control point of a row (the pin's).
const STATIONS_PER_POINT: usize = 3;
/// Fewest stations on a side (the pin's).
const MIN_STATIONS: usize = 12;
/// The weak rows' weight against the G1 row (the pin's `HERMITE_WEIGHT`).
const HERMITE_WEIGHT: f64 = 0.05;
/// Rounds of solving with points, each relocating them (the pin's `ROUNDS`).
const ROUNDS: usize = 3;
/// The share of a side near a clashing corner whose stations are not held, and over which
/// the rows fade back in (the pin's `CLASH_SHARE`).
const CLASH_SHARE: f64 = 0.15;
/// The fold check's grid (the pin's `FOLD_SAMPLES`).
const FOLD_SAMPLES: usize = 24;
/// The point search's first grid (the pin's `nearest` grid).
const NEAREST_GRID: usize = 24;
/// Six-point Gauss-Legendre nodes and weights on `[-1, 1]` (the pin's `GAUSS6`).
const GAUSS6: [(f64, f64); 6] = [
    (-0.932_469_514_203_152, 0.171_324_492_379_170),
    (-0.661_209_386_466_265, 0.360_761_573_048_139),
    (-0.238_619_186_083_197, 0.467_913_934_572_691),
    (0.238_619_186_083_197, 0.467_913_934_572_691),
    (0.661_209_386_466_265, 0.360_761_573_048_139),
    (0.932_469_514_203_152, 0.171_324_492_379_170),
];

/// What [`iso_fill`] is asked for besides its sides.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IsoSpec<'a> {
    /// How far a point may be from the fill.
    pub tol: f64,
    /// How far (radians) the fill's normal may turn from a G1 face's at a station held.
    pub angle_tol: f64,
    /// Points the fill passes through, at most [`MAX_FILL_POINTS`].
    pub points: &'a [Point3],
}

/// What an isoparametric fill achieved at its stations and points (sampled: the joins are
/// proved by the caller on the face placed; the points' distances are upper bounds, each a
/// point of the surface).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct IsoAchieved {
    /// The largest angle (radians) between the fill's normal and a G1 face's at a station
    /// held to the tolerance.
    pub normal_deviation: f64,
    /// As `normal_deviation`, at every station.
    pub normal_deviation_all: f64,
    /// The largest angle by which a held station misses beyond the edge's own lean out of
    /// the face's tangent plane: what the angle tolerance holds.
    pub normal_excess: f64,
    /// The farthest point from the fill (0 with none).
    pub point_deviation: f64,
}

/// An isoparametric fill's face, its sides' certified distances and what it achieved.
#[derive(Debug, Clone, PartialEq)]
pub struct IsoFaces {
    /// The face.
    pub face: FaceId,
    /// For each side in the order given, the proved bound of the distance between the curve
    /// and the patch's side.
    pub sides: [SpanBound; 4],
    /// What the fill achieved.
    pub achieved: IsoAchieved,
    /// Spans each way.
    pub spans: [usize; 2],
}

/// The pin's general fill of the four `sides` (module docs): one face on them, through
/// `spec.points`, G1 to the face at each station `stations(k, ts)` gives with an `across`
/// (G0 where none). `stations(k, ts)` samples side `k` at the fractions `ts` of it, run the
/// loop's way from where side `k - 1` ends; each station is placed on the side by its point.
///
/// # Errors
///
/// [`PatchRefusal::MatchSpec`] for a tolerance not a positive number;
/// [`PatchRefusal::MatchPoints`] for more than [`MAX_FILL_POINTS`] points or one not finite;
/// [`PatchRefusal::Neighbour`] for a side whose stations are not as many as asked or not
/// finite; [`PatchUnsupported::IsoShort`] where no space up to [`MAX_ISO_SPANS`] spans meets
/// the angle, the points and an unfolded patch; as [`super::coons`] for the sides; what
/// `stations` returns; [`PatchError::Exhausted`] and [`PatchError::Stopped`].
pub fn iso_fill(
    sides: &[PatchSide; 4],
    stations: &mut StationsFn<'_>,
    spec: &IsoSpec<'_>,
    cx: &mut Cx<'_>,
) -> Result<Made<IsoFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = iso_within(sides, stations, spec, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`iso_fill`] under the caller's `budget`.
fn iso_within(
    sides: &[PatchSide; 4],
    stations: &mut StationsFn<'_>,
    spec: &IsoSpec<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<IsoFaces>, PatchError> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !(positive(spec.tol) && positive(spec.angle_tol)) {
        return Err(PatchError::Refused(PatchRefusal::MatchSpec));
    }
    if spec.points.len() > MAX_FILL_POINTS
        || spec
            .points
            .iter()
            .any(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
    {
        return Err(PatchError::Refused(PatchRefusal::MatchPoints {
            given: spec.points.len(),
        }));
    }
    let stop = cx.stop;
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone)?;
    let [s0, s1, s2, s3] = work.as_slice() else {
        return Err(defect("four sides"));
    };
    let rows = [
        s0.work.clone(),
        s1.work.clone(),
        unit(&s2.work.reversed())?,
        unit(&s3.work.reversed())?,
    ];
    // The highest continuity asked, from each side's middle.
    let mut order = 0usize;
    for k in 0..4 {
        if read(stations, k, &[0.5])?
            .first()
            .is_some_and(|s| s.1.is_some())
        {
            order = 1;
        }
    }
    let degree = (order + 1).max(if spec.points.is_empty() { 1 } else { 2 });
    let corners = corner_clash(&work, stations, spec.angle_tol)?;
    let mut extra: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    let mut spans = [1usize; 2];
    loop {
        stop.check().map_err(|_| PatchError::Stopped)?;
        budget.charge(1).map_err(PatchError::Exhausted)?;
        let patch = Patch::start(&rows, &extra, degree)?;
        let at = placed(&work, &patch, stations, corners)?;
        let cramped = patch.counts.map(|c| c < 2 * (order + 1));
        if cramped.iter().any(|c| *c) && refinable(spans, cramped, patch.unknowns()) {
            halve(&mut extra, &mut spans, &patch, cramped);
            continue;
        }
        let (patch, achieved, along) = solve(patch, &at, spec)?;
        let folded = folds(&patch);
        let mut wanted = along.map(|a| a > spec.angle_tol);
        if folded || achieved.point_deviation > spec.tol {
            wanted = [true; 2];
        }
        let must = !folded
            && achieved.point_deviation <= spec.tol
            && along.iter().all(|a| *a <= spec.angle_tol);
        let refine = refinable(spans, wanted, patch.unknowns());
        if !wanted.iter().any(|w| *w) || (must && !refine) {
            return finished(&patch, &work, achieved, spans, cx, budget, stop);
        }
        if !refine {
            return Err(PatchError::Unsupported(PatchUnsupported::IsoShort {
                angle: achieved.normal_excess,
                points: achieved.point_deviation,
                folded,
            }));
        }
        halve(&mut extra, &mut spans, &patch, wanted);
    }
}

/// The face on the finished patch and its sides' certified distances.
fn finished(
    patch: &Patch,
    work: &[Side],
    achieved: IsoAchieved,
    spans: [usize; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<IsoFaces>, PatchError> {
    let surface = patch.surface()?;
    let accuracy = target(*cx.doc)?;
    let corners = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    let mut bounds = Vec::with_capacity(4);
    for (k, side) in work.iter().enumerate() {
        let (Some(&a), Some(&b)) = (corners.get(k), corners.get((k + 1) % 4)) else {
            return Err(defect("a side's corners"));
        };
        bounds.push(side_bound(
            &surface,
            side,
            [0.0, 1.0],
            [a, b],
            accuracy,
            budget,
            stop,
        )?);
    }
    let sides: [_; 4] = bounds.try_into().map_err(|_| defect("four certificates"))?;
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok(Made {
        body: made.body,
        faces: IsoFaces {
            face: made.faces,
            sides,
            achieved,
            spans,
        },
    })
}

/// Side `k`'s stations at `ts`: each one's point and face across, refused where not as many
/// as asked or not finite.
fn read(
    stations: &mut StationsFn<'_>,
    k: usize,
    ts: &[f64],
) -> Result<Vec<(Point3, Option<MatchedAcross>)>, PatchError> {
    let got = stations(k, ts)?;
    let finite = |v: Vec3| v.x.is_finite() && v.y.is_finite() && v.z.is_finite();
    if got.len() != ts.len()
        || got.iter().any(|s| {
            !finite(s.point.to_vec())
                || s.across
                    .is_some_and(|a| !(finite(a.leave) && finite(a.normal)))
        })
    {
        return Err(PatchError::Refused(PatchRefusal::Neighbour(k)));
    }
    Ok(got.into_iter().map(|s| (s.point, s.across)).collect())
}

/// The point and unit tangent of side `side`'s working curve (homogeneous) at `s`.
fn on_work(side: &Side, s: f64) -> Result<(Point3, Vec3), PatchError> {
    let [h, d] = side
        .work
        .derivs::<2>(s, Approach::Above)
        .map_err(PatchError::Compatible)?;
    let w = h[3];
    let p = Vec3::new(h[0] / w, h[1] / w, h[2] / w);
    let dp = (Vec3::new(d[0], d[1], d[2]) - p * d[3]) * (1.0 / w);
    Ok((Point3::new(p.x, p.y, p.z), dp))
}

/// The working parameter of side `side` nearest `p`, from `s` (Newton on the distance).
fn locate(side: &Side, p: Point3, mut s: f64) -> Result<f64, PatchError> {
    for _ in 0..16 {
        let (q, d) = on_work(side, s)?;
        let dd = d.dot(d);
        if dd.is_nan() || dd <= 0.0 {
            break;
        }
        let step = (p - q).dot(d) / dd;
        let next = (s + step).clamp(0.0, 1.0);
        if (next - s).abs() <= 1e-15 {
            s = next;
            break;
        }
        s = next;
    }
    Ok(s)
}

/// Whether the faces at each corner (`[k]`: where side `k` starts) clash: no one surface is
/// within the angle tolerance of both their tangent planes there (the pin's
/// `corner_agreement` at G1: agreement 0). At a corner the fill's normal is the loop's own,
/// `d0 x d1`, so each face's must be within the tolerance of it.
fn corner_clash(
    work: &[Side],
    stations: &mut StationsFn<'_>,
    angle_tol: f64,
) -> Result<[bool; 4], PatchError> {
    let mut out = [false; 4];
    for (k, slot) in out.iter_mut().enumerate() {
        let prev = (k + 3) % 4;
        let before = read(stations, prev, &[1.0])?.first().and_then(|s| s.1);
        let after = read(stations, k, &[0.0])?.first().and_then(|s| s.1);
        let (Some(x), Some(y), Some(a), Some(b)) = (before, after, work.get(prev), work.get(k))
        else {
            continue;
        };
        let (d0, d1) = (on_work(a, 1.0)?.1, on_work(b, 0.0)?.1);
        let unit = |v: Vec3| v.normalized().map(scx_num::math::UnitVec3::as_vec);
        let (Some(d0), Some(d1)) = (unit(d0), unit(d1)) else {
            continue;
        };
        let cos2 = fmath::cos(2.0 * angle_tol);
        let tangent = match unit(d0.cross(d1)) {
            Some(corner) if d0.dot(d1) < cos2 => [x.normal, y.normal]
                .iter()
                .all(|n| n.dot(corner).abs() >= fmath::cos(angle_tol)),
            _ => x.normal.dot(y.normal).abs() >= cos2,
        };
        *slot = !tangent;
    }
    Ok(out)
}

/// A tensor patch on `ku x kv` with fixed weights: control `(i, j)` (i along u) at
/// `i * cv + j`.
#[derive(Clone, Debug)]
struct Patch {
    ku: KnotVector,
    kv: KnotVector,
    basis: TensorBasis,
    weights: Vec<f64>,
    net: Vec<Point3>,
    counts: [usize; 2],
}

/// At fraction `t` of side `s` of the unit square, run the loop's way: (u, v), and the
/// derivative across into the patch (`(du, dv, sign)`).
fn station_on(s: usize, t: f64) -> ([f64; 2], (usize, usize, f64)) {
    match s {
        0 => ([t, 0.0], (0, 1, 1.0)),
        1 => ([1.0, t], (1, 0, -1.0)),
        2 => ([1.0 - t, 1.0], (0, 1, -1.0)),
        _ => ([0.0, 1.0 - t], (1, 0, 1.0)),
    }
}

impl Patch {
    /// The Coons start on the sides `rows` (bottom, right, top, left, the last two run in
    /// u and v), each raised to `degree` at least and refined by `extra` (along u, along v).
    fn start(
        rows: &[NurbsCurve<4>; 4],
        extra: &[Vec<f64>; 2],
        degree: usize,
    ) -> Result<Patch, PatchError> {
        let prep = |c: &NurbsCurve<4>, extra: &[f64]| -> Result<NurbsCurve<4>, PatchError> {
            let mut c = if c.degree() < degree {
                c.elevate(degree - c.degree())
                    .map_err(PatchError::Compatible)?
            } else {
                c.clone()
            };
            for &x in extra {
                c = c.insert_knot(x, 1).map_err(PatchError::Compatible)?;
            }
            Ok(c)
        };
        let [b, r, t, l] = rows;
        let (b, t) = (prep(b, &extra[0])?, prep(t, &extra[0])?);
        let (l, r) = (prep(l, &extra[1])?, prep(r, &extra[1])?);
        let (ku, [bottom, top]) = pair(&b, &t)?;
        let (kv, [left, right]) = pair(&l, &r)?;
        let net = shared::coons_net(
            &ku,
            &kv,
            Rows {
                bottom: &bottom,
                top: &top,
                left: &left,
                right: &right,
            },
        )
        .map_err(|_| defect("the net's rows"))?;
        let counts = [ku.point_count(), kv.point_count()];
        if net.len() != counts[0] * counts[1] || net.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
            return Err(PatchError::Unsupported(PatchUnsupported::Weights));
        }
        let weights: Vec<f64> = net.iter().map(|h| h[3]).collect();
        let points = net
            .iter()
            .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect();
        let wnet = Net::new(counts[0], counts[1], weights.clone())
            .map_err(|_| defect("the weights' net"))?;
        let basis = TensorBasis::new(ku.clone(), kv.clone(), wnet)
            .map_err(|_| PatchError::Unsupported(PatchUnsupported::Weights))?;
        Ok(Patch {
            ku,
            kv,
            basis,
            weights,
            net: points,
            counts,
        })
    }

    /// The free control points: the inside, numbered with the shorter direction fastest
    /// (the normal equations' band narrow).
    fn slot(&self, i: usize, j: usize) -> Option<usize> {
        let [cu, cv] = self.counts;
        let (iu, iv) = (cu.saturating_sub(2), cv.saturating_sub(2));
        if i == 0 || j == 0 || i + 1 >= cu || j + 1 >= cv {
            return None;
        }
        Some(if iu <= iv {
            (i - 1) + iu * (j - 1)
        } else {
            (j - 1) + iv * (i - 1)
        })
    }

    fn unknowns(&self) -> usize {
        self.counts[0].saturating_sub(2) * self.counts[1].saturating_sub(2)
    }

    fn row(&self, uv: [f64; 2], d: [usize; 2], left: [bool; 2]) -> Result<Vec<Term>, PatchError> {
        self.basis
            .row(uv, d, left)
            .map_err(|_| defect("a tensor row"))
    }

    fn eval(&self, uv: [f64; 2], d: [usize; 2]) -> Result<Vec3, PatchError> {
        let row = self.row(uv, d, [false; 2])?;
        self.basis
            .apply(&self.net, &row, |p| *p)
            .map_err(|_| defect("a tensor row's value"))
    }

    fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        self.basis.normal(&self.net, uv, |p| *p)
    }

    fn surface(&self) -> Result<scx_nurbs_surface::NurbsSurface<3>, PatchError> {
        let h: Vec<H> = self
            .net
            .iter()
            .zip(&self.weights)
            .map(|(p, &w)| [p.x * w, p.y * w, p.z * w, w])
            .collect();
        from_net(
            self.ku.clone(),
            self.kv.clone(),
            self.counts[0],
            self.counts[1],
            &h,
        )
    }
}

/// The distinct knots of a knot vector.
fn breaks(kv: &KnotVector) -> Vec<f64> {
    let mut out = kv.knots().to_vec();
    out.dedup();
    out
}

/// The distinct interior knots and how often each is repeated.
fn interior_knots(kv: &KnotVector) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in kv.knots().iter().filter(|k| **k > 0.0 && **k < 1.0) {
        match out.last_mut() {
            Some((x, m)) if *x == k => *m += 1,
            _ => out.push((k, 1)),
        }
    }
    out
}

/// Stations along a side in `kv` (the pin's `station_count`).
fn station_count(kv: &KnotVector) -> usize {
    (breaks(kv).len().saturating_sub(1) * STATIONS_PER_SPAN)
        .max(STATIONS_PER_POINT * kv.point_count())
        .max(MIN_STATIONS)
}

/// Whether the spans may be halved in the `wanted` directions (the pin's `refinable`).
fn refinable(spans: [usize; 2], wanted: [bool; 2], unknowns: usize) -> bool {
    let grows = wanted.iter().filter(|w| **w).count() as u32;
    let spans_ok = spans
        .iter()
        .zip(wanted)
        .all(|(s, w)| !w || s * 2 <= MAX_ISO_SPANS);
    spans_ok && unknowns.saturating_mul(2usize.pow(grows)) <= MAX_BANDED_POINTS
}

/// Halve every span in the `wanted` directions (the pin's `halve`).
fn halve(extra: &mut [Vec<f64>; 2], spans: &mut [usize; 2], patch: &Patch, wanted: [bool; 2]) {
    for (d, kv) in [&patch.ku, &patch.kv].into_iter().enumerate() {
        if wanted.get(d).copied().unwrap_or(false)
            && let (Some(e), Some(n)) = (extra.get_mut(d), spans.get_mut(d))
        {
            e.extend(
                breaks(kv)
                    .windows(2)
                    .filter_map(|w| Some(0.5 * (w.first()? + w.get(1)?))),
            );
            *n *= 2;
        }
    }
}

/// A station of a side with a face across, on the patch (the pin's `Station`, G1).
struct Station {
    side: usize,
    uv: [f64; 2],
    across: (usize, usize, f64),
    normal: Vec3,
    leave: Vec3,
    /// The rows' weight: 1, or the smoothstep fade near a clashing corner.
    fade: f64,
    /// How far (radians) the edge leans out of the face's tangent plane here.
    tilt: f64,
    /// Held to the angle tolerance.
    held: bool,
    /// The weak rows' targets: `w . c' = speed`, `t . c' = slide`.
    speed: f64,
    slide: f64,
}

/// The stations of every side with a face across, placed on `patch` (the Coons start):
/// enough for the side's space (the pin's `stations`).
fn placed(
    work: &[Side],
    patch: &Patch,
    stations: &mut StationsFn<'_>,
    clash: [bool; 4],
) -> Result<Vec<Station>, PatchError> {
    let mut out = Vec::new();
    for (k, side) in work.iter().enumerate() {
        let kv = if k % 2 == 0 { &patch.ku } else { &patch.kv };
        let count = station_count(kv);
        let xs: Vec<f64> = (0..count)
            .map(|i| (i as f64 + 0.5) / count as f64)
            .collect();
        let found = read(stations, k, &xs)?;
        for (&x, (point, across)) in xs.iter().zip(found) {
            let Some(across) = across else { continue };
            let s = locate(side, point, x)?;
            let (uv, (du, dv, sign)) = station_on(k, s);
            // Near a clashing corner: not held within the share, faded in over the next.
            let (mut fade, mut held) = (1.0f64, true);
            for (c, dist) in [
                (clash.get(k).copied().unwrap_or(false), s),
                (clash.get((k + 1) % 4).copied().unwrap_or(false), 1.0 - s),
            ] {
                if !c || dist >= 2.0 * CLASH_SHARE {
                    continue;
                }
                let y = ((dist - CLASH_SHARE) / CLASH_SHARE).clamp(0.0, 1.0);
                fade = fade.min(y * y * (3.0 - 2.0 * y));
                held &= dist >= CLASH_SHARE;
            }
            let (n, w) = (across.normal, across.leave);
            let d = patch.eval(uv, [du, dv])? * sign;
            let slide = d.dot(n.cross(w));
            let speed = (d.dot(d) - slide * slide).max(0.0).sqrt();
            let tangent = on_work(side, s)?.1;
            let tilt = tangent.normalized().map_or(0.0, |t| {
                fmath::asin(t.as_vec().dot(n).abs().clamp(0.0, 1.0))
            });
            out.push(Station {
                side: k,
                uv,
                across: (du, dv, sign),
                normal: n,
                leave: w,
                fade,
                tilt,
                held,
                speed,
                slide,
            });
        }
    }
    Ok(out)
}

/// One condition row: `sum along . P = value` over its terms' control points, weighed.
#[derive(Clone)]
struct Row {
    terms: Vec<(usize, usize, Vec3)>,
    value: f64,
    weight: f64,
}

/// The terms of derivative coefficients taken along `dir`.
fn along(c: &[Term], dir: Vec3) -> Vec<(usize, usize, Vec3)> {
    c.iter().map(|&(i, j, x)| (i, j, dir * x)).collect()
}

/// The three rows `sum terms . P = value` on each coordinate.
fn on_each_axis(rows: &mut Vec<Row>, terms: &[Term], value: Vec3, weight: f64) {
    for (axis, v) in [
        (Vec3::new(1.0, 0.0, 0.0), value.x),
        (Vec3::new(0.0, 1.0, 0.0), value.y),
        (Vec3::new(0.0, 0.0, 1.0), value.z),
    ] {
        rows.push(Row {
            terms: along(terms, axis),
            value: v,
            weight,
        });
    }
}

/// The free points by least squares, rounds of them with points, and what the last achieves
/// with the largest held excess per direction (the pin's `solve`, G1).
fn solve(
    mut patch: Patch,
    stations: &[Station],
    spec: &IsoSpec<'_>,
) -> Result<(Patch, IsoAchieved, [f64; 2]), PatchError> {
    if patch.unknowns() == 0 {
        let located = spec
            .points
            .iter()
            .map(|p| nearest(&patch, *p))
            .collect::<Vec<_>>();
        let (a, along) = measure(&patch, stations, spec.points, &located)?;
        return Ok((patch, a, along));
    }
    if patch.unknowns() > MAX_BANDED_POINTS {
        return Err(defect("more free points than one solve takes"));
    }
    let energy = thin_plate(&patch)?;
    let smooth = knot_line_rows(&patch, spec.angle_tol)?;
    let regularization = scx_forms::fill::guide_regularization(
        patch.net.iter().copied(),
        spec.points.iter().copied(),
        spec.tol,
    );
    let mut located: Vec<[f64; 2]> = Vec::new();
    let mut achieved = IsoAchieved::default();
    let mut most = [0.0; 2];
    for round in 0..ROUNDS {
        let mut rows = smooth.clone();
        // A station faded to nothing asks order 0 there: no rows.
        for s in stations.iter().filter(|s| s.fade > 0.0) {
            let (du, dv, sign) = s.across;
            let first: Vec<Term> = patch
                .row(s.uv, [du, dv], [false; 2])?
                .into_iter()
                .map(|(i, j, c)| (i, j, c * sign))
                .collect();
            let t = s.normal.cross(s.leave);
            rows.push(Row {
                terms: along(&first, s.normal),
                value: 0.0,
                weight: s.fade,
            });
            for (dir, value) in [(s.leave, s.speed), (t, s.slide)] {
                rows.push(Row {
                    terms: along(&first, dir),
                    value,
                    weight: s.fade * HERMITE_WEIGHT,
                });
            }
        }
        for (p, uv) in spec.points.iter().zip(&located) {
            on_each_axis(
                &mut rows,
                &patch.row(*uv, [0, 0], [false; 2])?,
                p.to_vec(),
                1.0,
            );
        }
        let solved = least_squares(&patch, &rows, &energy, regularization)?;
        for i in 0..patch.counts[0] {
            for j in 0..patch.counts[1] {
                if let (Some(id), Some(cell)) =
                    (patch.slot(i, j), patch.net.get_mut(i * patch.counts[1] + j))
                    && let Some(v) = solved.get(id)
                {
                    *cell = *v;
                }
            }
        }
        located = spec.points.iter().map(|p| nearest(&patch, *p)).collect();
        (achieved, most) = measure(&patch, stations, spec.points, &located)?;
        if spec.points.is_empty() && round == 0 {
            break;
        }
    }
    Ok((patch, achieved, most))
}

/// Rows keeping the patch tangent continuous across its own C0 knot lines (the pin's
/// `knot_line_rows`): the derivative across from the right is the one from the left times
/// the ratio the crossing sides have there, blended linearly between them; a line where a
/// crossing side turns a corner is left alone.
fn knot_line_rows(patch: &Patch, angle_tol: f64) -> Result<Vec<Row>, PatchError> {
    let mut rows = Vec::new();
    let cos = fmath::cos(angle_tol);
    for d in 0..2 {
        let (space, other) = if d == 0 {
            (&patch.ku, &patch.kv)
        } else {
            (&patch.kv, &patch.ku)
        };
        let count = station_count(other);
        for (x, m) in interior_knots(space) {
            if m < space.degree() {
                continue;
            }
            let at = |t: f64| if d == 0 { [x, t] } else { [t, x] };
            let order = if d == 0 { [1, 0] } else { [0, 1] };
            let across = |t: f64, left: bool| {
                patch.row(
                    at(t),
                    order,
                    if d == 0 { [left, false] } else { [false, left] },
                )
            };
            let speed = |row: &[Term]| {
                row.iter().fold(Vec3::ZERO, |s, &(i, j, c)| {
                    s + patch
                        .net
                        .get(i * patch.counts[1] + j)
                        .map_or(Vec3::ZERO, |p| p.to_vec() * c)
                })
            };
            let ratio = |t: f64| -> Result<Option<f64>, PatchError> {
                let (a, b) = (speed(&across(t, true)?), speed(&across(t, false)?));
                let (la, lb) = (a.length(), b.length());
                if !(la > 0.0 && lb > 0.0) {
                    return Ok(None);
                }
                Ok((a.dot(b) / (la * lb) >= cos).then_some(lb / la))
            };
            let (Some(r0), Some(r1)) = (ratio(0.0)?, ratio(1.0)?) else {
                continue;
            };
            for i in 0..count {
                let t = (i as f64 + 0.5) / count as f64;
                let r = r0 * (1.0 - t) + r1 * t;
                let mut terms = across(t, false)?;
                terms.extend(across(t, true)?.into_iter().map(|(i, j, c)| (i, j, -r * c)));
                on_each_axis(&mut rows, &terms, Vec3::ZERO, 1.0);
            }
        }
    }
    Ok(rows)
}

/// The thin-plate energy between control points (flat indices `i * cv + j`):
/// `sum_r C(2, r) G_u^(r) x G_v^(2 - r)` of the spaces' Gram matrices (the pin's
/// `energy_of` at order 2).
fn thin_plate(patch: &Patch) -> Result<Vec<(usize, usize, f64)>, PatchError> {
    let (gu, gv) = (gram(&patch.ku)?, gram(&patch.kv)?);
    let at = |g: &[Vec<Vec<f64>>], r: usize, a: usize, b: usize| {
        g.get(r)
            .and_then(|x| x.get(a))
            .and_then(|x| x.get(b))
            .copied()
            .unwrap_or(0.0)
    };
    let [cu, cv] = patch.counts;
    let binom = |r: usize| if r == 1 { 2.0 } else { 1.0 };
    let mut out = Vec::new();
    for i in 0..cu {
        for k in 0..cu {
            for j in 0..cv {
                for l in 0..cv {
                    let e: f64 = (0..=2)
                        .map(|r| binom(r) * at(&gu, r, i, k) * at(&gv, 2 - r, j, l))
                        .sum();
                    if e != 0.0 {
                        out.push((i * cv + j, k * cv + l, e));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The Gram matrices `int N_a^(r) N_b^(r)` for r = 0, 1, 2 (Gauss-Legendre on each span,
/// exact for the degrees used).
fn gram(kv: &KnotVector) -> Result<Vec<Vec<Vec<f64>>>, PatchError> {
    let n = kv.point_count();
    let mut g = vec![vec![vec![0.0; n]; n]; 3];
    for w in breaks(kv).windows(2) {
        let (Some(&lo), Some(&hi)) = (w.first(), w.get(1)) else {
            continue;
        };
        for (x, wt) in GAUSS6 {
            let t = 0.5 * (lo + hi) + 0.5 * (hi - lo) * x;
            let weight = 0.5 * (hi - lo) * wt;
            let jet = kv
                .basis_jet::<2>(t, Approach::Above)
                .map_err(PatchError::Compatible)?;
            let first = jet.first();
            for (r, gr) in g.iter_mut().enumerate() {
                let vals = jet.row(r).ok_or(defect("a basis row"))?;
                for (a, va) in vals.iter().enumerate() {
                    for (c, vc) in vals.iter().enumerate() {
                        if let Some(cell) =
                            gr.get_mut(first + a).and_then(|row| row.get_mut(first + c))
                        {
                            *cell += weight * va * vc;
                        }
                    }
                }
            }
        }
    }
    Ok(g)
}

/// The free points minimising the weighed rows' squares plus a vanishing multiple of the
/// energy, the boundary held: the normal equations by Cholesky (the pin's `least_squares`).
fn least_squares(
    patch: &Patch,
    rows: &[Row],
    energy: &[(usize, usize, f64)],
    regularization: f64,
) -> Result<Vec<Point3>, PatchError> {
    let cv = patch.counts[1];
    let slot = |flat: usize| patch.slot(flat / cv, flat % cv);
    let dim = 3 * patch.unknowns();
    // The widest coupling between two unknowns (the pin's `bandwidth`).
    let mut bw = 0usize;
    for r in rows {
        let ids = r.terms.iter().filter_map(|&(i, j, _)| patch.slot(i, j));
        let (lo, hi) = ids.fold((usize::MAX, 0usize), |(lo, hi), x| (lo.min(x), hi.max(x)));
        if lo <= hi {
            bw = bw.max(3 * (hi - lo) + 2);
        }
    }
    for &(f, g, _) in energy {
        if let (Some(x), Some(y)) = (slot(f), slot(g)) {
            bw = bw.max(3 * x.abs_diff(y) + 2);
        }
    }
    let solve_err = |_| defect("the fill's normal equations");
    let mut a = Normal::new(dim, bw).map_err(solve_err)?;
    let mut b = vec![0.0; dim];
    let value = |flat: usize| patch.net.get(flat).copied().unwrap_or(Point3::ORIGIN);
    let mut condition_trace = 0.0;
    for r in rows {
        let mut unknown: Vec<(usize, f64)> = Vec::new();
        let mut known = 0.0;
        for &(i, j, dir) in &r.terms {
            let v = value(i * cv + j);
            for (k, (f, x)) in [dir.x, dir.y, dir.z]
                .into_iter()
                .zip([v.x, v.y, v.z])
                .enumerate()
            {
                if f == 0.0 {
                    continue;
                }
                match patch.slot(i, j) {
                    Some(id) => unknown.push((3 * id + k, f)),
                    None => known += f * x,
                }
            }
        }
        let rhs = r.value - known;
        let w2 = r.weight * r.weight;
        for &(x, cx) in &unknown {
            for &(y, cy) in &unknown {
                a.add(x, y, w2 * cx * cy);
            }
            if let Some(cell) = b.get_mut(x) {
                *cell += w2 * cx * rhs;
            }
            condition_trace += w2 * cx * cx;
        }
    }
    let energy_trace: f64 = energy
        .iter()
        .filter(|(x, y, _)| x == y && slot(*x).is_some())
        .map(|(_, _, e)| 3.0 * e)
        .sum();
    let lambda = if condition_trace > 0.0 && energy_trace > 0.0 {
        regularization * condition_trace / energy_trace
    } else {
        1.0
    };
    for &(f, g, e) in energy {
        let Some(x) = slot(f) else { continue };
        if let Some(y) = slot(g) {
            for k in 0..3 {
                a.add(3 * x + k, 3 * y + k, lambda * e);
            }
        } else {
            let fixed = value(g);
            for (k, v) in [fixed.x, fixed.y, fixed.z].into_iter().enumerate() {
                if let Some(cell) = b.get_mut(3 * x + k) {
                    *cell -= lambda * e * v;
                }
            }
        }
    }
    let x = a.solve(b).map_err(solve_err)?;
    Ok((0..patch.unknowns())
        .map(|i| {
            Point3::new(
                x.get(3 * i).copied().unwrap_or(0.0),
                x.get(3 * i + 1).copied().unwrap_or(0.0),
                x.get(3 * i + 2).copied().unwrap_or(0.0),
            )
        })
        .collect())
}

/// What the patch achieves at the stations and points, and the largest held excess along
/// u (sides 0 and 2) and along v (the pin's `measure` at G1).
fn measure(
    patch: &Patch,
    stations: &[Station],
    points: &[Point3],
    located: &[[f64; 2]],
) -> Result<(IsoAchieved, [f64; 2]), PatchError> {
    let mut r = IsoAchieved::default();
    let mut most = [0.0f64; 2];
    for s in stations {
        let Some(normal) = patch.normal(s.uv) else {
            continue;
        };
        let a = fmath::acos(normal.dot(s.normal).abs().clamp(0.0, 1.0));
        r.normal_deviation_all = r.normal_deviation_all.max(a);
        if s.held {
            r.normal_deviation = r.normal_deviation.max(a);
            r.normal_excess = r.normal_excess.max(a - s.tilt);
            if let Some(x) = most.get_mut(s.side % 2) {
                *x = x.max(a - s.tilt);
            }
        }
    }
    for (p, uv) in points.iter().zip(located) {
        let q = patch.eval(*uv, [0, 0])?;
        r.point_deviation = r.point_deviation.max((q - p.to_vec()).length());
    }
    Ok((r, most))
}

/// The parameters of the patch's point nearest `p`: the nearest of a grid, then
/// Gauss-Newton inside the square (the pin's `nearest`).
fn nearest(patch: &Patch, p: Point3) -> [f64; 2] {
    let n = NEAREST_GRID;
    let target = p.to_vec();
    let mut best = (f64::INFINITY, [0.5, 0.5]);
    for i in 0..=n {
        for j in 0..=n {
            let uv = [i as f64 / n as f64, j as f64 / n as f64];
            if let Ok(q) = patch.eval(uv, [0, 0]) {
                let d = (q - target).length();
                if d < best.0 {
                    best = (d, uv);
                }
            }
        }
    }
    let [mut u, mut v] = best.1;
    for _ in 0..30 {
        let (Ok(q), Ok(a), Ok(b)) = (
            patch.eval([u, v], [0, 0]),
            patch.eval([u, v], [1, 0]),
            patch.eval([u, v], [0, 1]),
        ) else {
            break;
        };
        let r = q - target;
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        if det.is_nan() || det.abs() <= 1e-300 {
            break;
        }
        let (ga, gb) = (a.dot(r), b.dot(r));
        u = (u - (bb * ga - ab * gb) / det).clamp(0.0, 1.0);
        v = (v - (aa * gb - ab * ga) / det).clamp(0.0, 1.0);
    }
    [u, v]
}

/// Whether the patch folds back on itself: on a grid its normal reverses between
/// neighbours, or vanishes inside (its corners excused) (the pin's `folds`).
fn folds(patch: &Patch) -> bool {
    let n = FOLD_SAMPLES;
    if patch.normal([0.5, 0.5]).is_none() {
        return true;
    }
    let mut grid: Vec<Option<Vec3>> = Vec::with_capacity((n + 1) * (n + 1));
    for i in 0..=n {
        for j in 0..=n {
            let normal = patch.normal([i as f64 / n as f64, j as f64 / n as f64]);
            let excused = (i == 0 || i == n) && (j == 0 || j == n);
            if normal.is_none() && !excused {
                return true;
            }
            grid.push(normal);
        }
    }
    let get = |i: usize, j: usize| grid.get(i * (n + 1) + j).copied().flatten();
    for i in 0..=n {
        for j in 0..=n {
            let Some(a) = get(i, j) else { continue };
            for (k, l) in [(i + 1, j), (i, j + 1)] {
                if k <= n && l <= n && get(k, l).is_some_and(|b| a.dot(b) <= 0.0) {
                    return true;
                }
            }
        }
    }
    false
}
