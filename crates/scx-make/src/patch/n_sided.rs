// Written for solidcorex. Apache-2.0.
//! The n-sided patch: `n` bicubically blended Coons patches round a centre, written as one sheet with its inner
//! sides shared (module docs of `patch`).

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::hermite::{Hermite, add, bezier, end_derivatives, hermite, hermite_net, scale, sub};
use super::join::tangency;
use super::{
    H, InnerJoin, MAX_SIDES, MIN_SIDES, NSidedFaces, PatchError, PatchRefusal, PatchSide,
    PatchUnsupported, defect, held, lift, looped, project, side_bound, target, unit, worse,
};
use crate::Made;
use crate::error::{Defect, MakeError};

/// The n-sided patch bounded by `sides`, which meet end to end round one loop in the order
/// given, each running either way: a sheet of one four-sided face per side round a centre
/// (module docs of the `patch` module), the inner sides shared, and for each curve the
/// proved bound of its distance from the sheet and for each inner side the tangency
/// across it.
///
/// Each curve is halved at the middle of its parameter in standard form; the centre is the
/// mean of the middles, joined to each by a quartic `L_j` that leaves along the line to the
/// centre and arrives along the spoke `-e_j` (straight where the spoke is that line, as for
/// a flat regular boundary). Face `i` is the bicubically blended Coons patch of the second
/// half of side `i`, the first half of side `i + 1` and the curves from their middles to
/// the centre, with derivatives across the inner curves that sum to a multiple of their
/// tangent, so neighbouring faces meet G1 (module docs of the `patch` module) wherever the
/// side is smooth at its middle. Three sides are made so too (three faces): a Coons patch
/// of three would need a collapsed side, which a NURBS face does not take.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for fewer than [`MIN_SIDES`] or more than [`MAX_SIDES`] sides;
/// otherwise as [`super::coons`], and [`PatchUnsupported::Centre`] where a side's middle is
/// within the zone of the centre, [`PatchUnsupported::CentrePlane`] where the middles'
/// first harmonic spans no plane.
pub fn n_sided(
    sides: &[PatchSide],
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<NSidedFaces>, PatchError> {
    let n = sides.len();
    if !(MIN_SIDES..=MAX_SIDES).contains(&n) {
        return Err(PatchError::Refused(PatchRefusal::Count { given: n }));
    }
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone)?;
    // The halves, A from the side's start to its middle and B from the middle on, sharing
    // the middle's homogeneous point.
    let mut halves = Vec::with_capacity(n);
    for side in &work {
        let (a, b) = side.work.split(0.5).map_err(PatchError::Compatible)?;
        let m = *a.points().last().ok_or(defect("a half's points"))?;
        let a = unit(&a)?;
        let b = unit(&b)?;
        let a = set_end(&a, false, m)?;
        let b = set_end(&b, true, m)?;
        halves.push((a, m, b));
    }
    let mut centre = Point3::new(0.0, 0.0, 0.0);
    for (_, m, _) in &halves {
        let p = project(*m);
        centre = Point3::new(centre.x + p.x, centre.y + p.y, centre.z + p.z);
    }
    let k = n as f64;
    let centre = Point3::new(centre.x / k, centre.y / k, centre.z / k);
    let c = lift(centre, 1.0);
    for (_, m, _) in &halves {
        if project(*m).distance(centre) <= zone {
            return Err(PatchError::Unsupported(PatchUnsupported::Centre));
        }
    }
    let spokes = spokes(&halves, centre, zone)?;
    let spoke = |k: usize| spokes.get(k % n).copied().ok_or(defect("a spoke"));
    // beta(t) = beta1 t: the cross derivatives across L_k sum to beta L_k' (module docs).
    let cos = scx_num::fmath::cos(2.0 * core::f64::consts::PI / k);
    let beta1 = -2.0 * cos;
    let lambda = cos / (1.0 + cos);
    let mut inner_curves = Vec::with_capacity(n);
    for (j, (_, m, _)) in halves.iter().enumerate() {
        let e = spoke(j)?;
        inner_curves.push(bezier(vec![
            *m,
            add(*m, scale(0.25, sub(c, *m))),
            add(c, scale(0.5, e)),
            add(c, scale(0.25, e)),
            c,
        ])?);
    }
    // Across L_k: into patch k (`plus`) and into patch k - 1 (`minus`).
    let mut plus = Vec::with_capacity(n);
    let mut minus = Vec::with_capacity(n);
    for (j, ((a, _, b), l)) in halves.iter().zip(&inner_curves).enumerate() {
        let [b0, _] = end_derivatives(b)?;
        let [_, a1] = end_derivatives(a)?;
        let (e, next) = (spoke(j)?, spoke(j + 1)?);
        let d = hermite(b0, sub(next, b0), next, scale(lambda, add(e, next)))?;
        minus.push(across_before(l, &d, beta1, sub(b0, a1))?);
        plus.push(d);
    }
    let mut patches = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let (Some((_, _, b)), Some((a, _, _)), Some(li), Some(lj), Some(dl), Some(mj)) = (
            halves.get(i),
            halves.get(j),
            inner_curves.get(i),
            inner_curves.get(j),
            plus.get(i),
            minus.get(j),
        ) else {
            return Err(defect("a patch's sides"));
        };
        patches.push(patch(b, a, li, lj, dl, mj)?);
    }
    let (body, faces, inner) = sheet(&patches, &halves, centre, *doc)?;
    // The certificates: side k's half A on patch k - 1, its half B on patch k.
    let accuracy = target(*doc)?;
    let mut bounds = Vec::with_capacity(n);
    for (k, side) in work.iter().enumerate() {
        let (Some(before), Some(this)) = (patches.get((k + n - 1) % n), patches.get(k)) else {
            return Err(defect("a side's patches"));
        };
        let a = side_bound(
            before,
            side,
            [0.0, 0.5],
            [Point2::new(1.0, 0.0), Point2::new(1.0, 1.0)],
            accuracy,
            budget,
            stop,
        )?;
        let b = side_bound(
            this,
            side,
            [0.5, 1.0],
            [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
            accuracy,
            budget,
            stop,
        )?;
        bounds.push(worse(a, b));
    }
    let mut joins = Vec::with_capacity(n);
    for (k, &edge) in inner.iter().enumerate() {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's patches"));
        };
        let (Some(&fa), Some(&fb)) = (faces.get(k), faces.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's faces"));
        };
        joins.push(InnerJoin {
            edge,
            faces: [fa, fb],
            tangency: tangency(this, before, budget, stop)?,
        });
    }
    Ok(Made {
        body,
        faces: NSidedFaces {
            faces,
            sides: bounds,
            joins,
        },
    })
}

/// `c` with its first (`start`) or last control point `h`.
fn set_end(c: &NurbsCurve<4>, start: bool, h: H) -> Result<NurbsCurve<4>, PatchError> {
    let mut pts = c.points().to_vec();
    let slot = if start {
        pts.first_mut()
    } else {
        pts.last_mut()
    };
    if let Some(p) = slot {
        *p = h;
    }
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The spokes `e_j = X cos(2 pi j / n) + Y sin(2 pi j / n)` (weight 0): the first harmonic of
/// the middles about the centre, an affine image of the regular n-gon, so
/// `e_(j - 1) + e_(j + 1) = 2 cos(2 pi / n) e_j`. The centre's tangent plane is that of `X`
/// and `Y`; [`PatchUnsupported::CentrePlane`] where it has none (`X x Y` under the zone
/// times the longer).
fn spokes(
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    centre: Point3,
    zone: f64,
) -> Result<Vec<H>, PatchError> {
    let n = halves.len();
    let k = n as f64;
    let angle = |j: usize| 2.0 * core::f64::consts::PI * j as f64 / k;
    let (mut x, mut y) = (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
    for (j, (_, m, _)) in halves.iter().enumerate() {
        let p = project(*m);
        let v = Vec3::new(p.x - centre.x, p.y - centre.y, p.z - centre.z);
        let (c, s) = (scx_num::fmath::cos(angle(j)), scx_num::fmath::sin(angle(j)));
        x += v * (2.0 * c / k);
        y += v * (2.0 * s / k);
    }
    if x.cross(y).length() <= zone * x.length().max(y.length()) {
        return Err(PatchError::Unsupported(PatchUnsupported::CentrePlane));
    }
    Ok((0..n)
        .map(|j| {
            let e = x * scx_num::fmath::cos(angle(j)) + y * scx_num::fmath::sin(angle(j));
            [e.x, e.y, e.z, 0.0]
        })
        .collect())
}

/// The derivative across `l` into the patch before it, `beta1 t l'(t) - plus(t) + g H0(t)`,
/// a quartic: the two cross derivatives sum to `beta l'` (G1), but for `g H0`, which takes
/// the side's derivative at its middle where its halves' differ (`g` their difference, zero
/// where the side is smooth there).
fn across_before(
    l: &NurbsCurve<4>,
    plus: &NurbsCurve<4>,
    beta1: f64,
    g: H,
) -> Result<NurbsCurve<4>, PatchError> {
    let (Ok(q), Ok(p)) = (
        <&[H; 5]>::try_from(l.points()),
        <&[H; 4]>::try_from(plus.points()),
    ) else {
        return Err(defect("an inner side's Bezier points"));
    };
    // beta1 t l'(t): l' has points 4 (q_(i+1) - q_i); t B3_i = (i + 1) / 4 B4_(i+1).
    let mut out = [[0.0; 4]; 5];
    for i in 0..4 {
        let (Some(&a), Some(&b)) = (q.get(i), q.get(i + 1)) else {
            return Err(defect("an inner side's point"));
        };
        if let Some(o) = out.get_mut(i + 1) {
            *o = scale(beta1 * (i + 1) as f64, sub(b, a));
        }
    }
    // less plus, raised to degree 4.
    let raised = [
        p[0],
        add(scale(0.25, p[0]), scale(0.75, p[1])),
        add(scale(0.5, p[1]), scale(0.5, p[2])),
        add(scale(0.75, p[2]), scale(0.25, p[3])),
        p[3],
    ];
    // and g H0, raised: (g, g, g/2, 0, 0).
    let gh = [g, g, scale(0.5, g), [0.0; 4], [0.0; 4]];
    for ((o, r), e) in out.iter_mut().zip(raised).zip(gh) {
        *o = add(sub(*o, r), e);
    }
    bezier(out.to_vec())
}

/// Patch `i`: bottom `B_i`, right `A_(i+1)`, top `L_(i+1)` reversed, left `L_i`, the
/// derivative across the left `dl` (into this patch across `L_i`) and across the top the
/// negated `minus` of `L_(i+1)` reversed, the free sides' cross derivatives cubic between
/// their ends' and the twist at the outer corner 0.
fn patch(
    b: &NurbsCurve<4>,
    a: &NurbsCurve<4>,
    left: &NurbsCurve<4>,
    next: &NurbsCurve<4>,
    dl: &NurbsCurve<4>,
    minus: &NurbsCurve<4>,
) -> Result<NurbsSurface<3>, PatchError> {
    let top = unit(&next.reversed())?;
    let across_top = unit(&minus.reversed())?;
    let negated: Vec<H> = across_top
        .points()
        .iter()
        .map(|q| scale(-1.0, *q))
        .collect();
    let across_top = bezier(negated)?;
    let [_, bd1] = end_derivatives(b)?;
    let [ad0, _] = end_derivatives(a)?;
    let [ld0, _] = end_derivatives(left)?;
    let [_, td1] = end_derivatives(&top)?;
    let [t00, t01] = end_derivatives(dl)?;
    let [_, t11] = end_derivatives(&across_top)?;
    let t10 = [0.0; 4];
    let across_bottom = hermite(ld0, t00, ad0, t10)?;
    let across_right = hermite(bd1, t10, td1, t11)?;
    hermite_net(&Hermite {
        bottom: b,
        top: &top,
        across_bottom: &across_bottom,
        across_top: &across_top,
        left,
        right: a,
        across_left: dl,
        across_right: &across_right,
        twists: [t00, t10, t01, t11],
    })
}

/// An edge of a patch's iso curve over `[0, 1]`.
fn iso_edge(
    draft: &mut Draft,
    patch: &NurbsSurface<3>,
    axis: ParamAxis,
    t: f64,
    ends: [VertexId; 2],
) -> Result<EdgeId, PatchError> {
    let iso = patch.iso(axis, t).map_err(PatchError::Surface)?;
    let interval = unit_interval()?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(iso)),
                interval,
            },
            ends,
        ))
        .map_err(MakeError::from)?)
}

fn unit_interval() -> Result<Extent1d, PatchError> {
    Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))
}

/// A use of `edge` with the pcurve `origin + t dir` over `[0, 1]`.
fn edge_use(
    edge: EdgeId,
    sense: Sense,
    origin: [f64; 2],
    dir: [f64; 2],
) -> Result<EdgeUse, PatchError> {
    let line = Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1]))
        .map_err(|e| PatchError::Make(MakeError::Defect(Defect::Curve(e))))?;
    Ok(EdgeUse::new(
        edge,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: unit_interval()?,
        },
    ))
}

/// The sheet of the patches: its body, the faces, and the inner edges (`L_k` from side
/// `k`'s middle to the centre).
fn sheet(
    patches: &[NurbsSurface<3>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    centre: Point3,
    doc: Document,
) -> Result<(scx_brep::Brep, Vec<FaceId>, Vec<EdgeId>), PatchError> {
    let n = patches.len();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let vertex = |draft: &mut Draft, p| {
        draft
            .add_vertex(VertexRecord::new(p))
            .map_err(MakeError::from)
    };
    let vc = vertex(&mut draft, centre)?;
    let mut corners = Vec::with_capacity(n);
    let mut middles = Vec::with_capacity(n);
    for (a, m, _) in halves {
        let p = project(*a.points().first().ok_or(defect("a half's start"))?);
        corners.push(vertex(&mut draft, p)?);
        middles.push(vertex(&mut draft, project(*m))?);
    }
    let get = |v: &[VertexId], k: usize| v.get(k % n).copied().ok_or(defect("a vertex"));
    let mut half_b = Vec::with_capacity(n);
    let mut half_a = Vec::with_capacity(n);
    let mut inner = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an edge's patch"));
        };
        let (mk, pk, pk1) = (get(&middles, k)?, get(&corners, k)?, get(&corners, k + 1)?);
        half_b.push(iso_edge(&mut draft, this, ParamAxis::V, 0.0, [mk, pk1])?);
        half_a.push(iso_edge(&mut draft, before, ParamAxis::U, 1.0, [pk, mk])?);
        inner.push(iso_edge(&mut draft, this, ParamAxis::U, 0.0, [mk, vc])?);
    }
    let mut faces = Vec::with_capacity(n);
    for (i, patch) in patches.iter().enumerate() {
        let j = (i + 1) % n;
        let edge = |e: &[EdgeId], k: usize| e.get(k).copied().ok_or(defect("an edge"));
        let uses = vec![
            edge_use(edge(&half_b, i)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            edge_use(edge(&half_a, j)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            edge_use(edge(&inner, j)?, Sense::Forward, [1.0, 1.0], [-1.0, 0.0])?,
            edge_use(edge(&inner, i)?, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let record = FaceRecord::new(
            held(patch.clone()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        );
        faces.push(draft.add_face(record).map_err(MakeError::from)?);
    }
    let body = match draft.finish(&doc) {
        Ok((body, _)) => body,
        Err(un) => return Err(MakeError::Defect(Defect::Finish(un.cause)).into()),
    };
    Ok((body, faces, inner))
}
