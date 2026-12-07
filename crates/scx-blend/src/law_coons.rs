// Written for solidcorex. Apache-2.0.
//! Three rolling-ball law rounds at a convex corner whose end balls differ (row `PF1244`,
//! ruled 12-06: each round keeps the law as asked up to its trim; the corner is the pin's
//! Coons patch).
//!
//! Between planes along a line each linear law makes its round a cone
//! ([`scx_surface::blend::law_cone`]), a constant radius beside them a cylinder (the cone of
//! slope 0, [`crate::law_ball::Leg`]), whose rails are lines: the feet of its balls on its two
//! supports, `V + s d + r(s) (w - n)` at the station `s` along its edge (`w` from the
//! supports' inward normals, `n_f . w = n_g . w = 1`). Each two rounds share a support, and
//! their rails cross there at one station of each, solved from the asked laws (one 2 x 2
//! linear solve per face). As the pin's setback corner (`make_convex_nxn_corner_topology`,
//! `is_set_back`), each round ends at its section through the farther of its two crossings,
//! the section being the cone's parallel through its feet there (the touch circle of its
//! ball, square to the cone's axis). Where a round's two crossings are its end on both faces
//! the three end balls are one ([`crate::law_ball`], the sphere). This module takes the next
//! shape, the pin's four-sided corner: one round `K` ends on both its crossings (its feet
//! there are the crossings `fa`, `fb`), the other two, `A` and `B`, end on their crossings
//! with `K`, past their own crossing `X` on their shared support `T`, so on `T` their rails
//! end apart at `ta`, `tb` (the pin's `Mate` and `Setback` vertices) and the pin's
//! rail-rail interpolation closes the gap (`FilletEdgeType::RailRailInterpolation`,
//! `interpolate_endpts_and_tangents`): the parabola from `tb` to `ta` tangent to both rails,
//! its middle control point `X` where they meet. On the two other supports the pin's
//! interpolation degenerates to the crossing (its `Mate` and `Setback` vertices coincide).
//! Other shapes (two supports with a gap, a crossing outside an edge) are not built here and
//! keep the vertex blend's refusal (`SizeNotRadius`).
//!
//! The corner face is the pin's (`create_corner_patch_default` with four edges,
//! `corner_blend_4`, then WR-547): the bicubically blended Coons patch of `K`'s, `A`'s and
//! `B`'s parallel arcs (exact rational quadratics) and the parabola, each side's cross
//! tangent the pin's tangent field, made tangent to the sides by WR-547's row projection
//! ([`crate::mixed::concave_nxn::pin_fill`], [`crate::mixed::tangent_sides`], one
//! implementation with the Mixed corner's). The rounds' curvatures differ where the arcs
//! meet, so no twist makes the patch exactly tangent there: it is G1 to the rounds and `T`
//! only to the fields' fit and WR-547's angle, and its ribs are Sampled
//! ([`Owed::MixedCorner`], the same proof owed: tangency of a Coons corner along sides of
//! different curvature). Its sides are exact: the patch meets every round on its exact arc.
//!
//! Not the pin's: the pin holds each law at its vertex value while it finds the corner and
//! stretches it over the trimmed round (`bug:variable-law-corner-stretched-law`), so its
//! crossings, ends and corner differ; here the laws are as asked and every point is the
//! asked laws' closed form.
//!
//! Work: three 2 x 2 solves and the choice of `T` (a few dozen flops) before any trace; at
//! the solve six rail trims, one Coons patch, WR-547's refinements (at most four), three
//! ribs' and one contact's pcurves.

// `!(gap <= reach)` refuses a NaN gap too
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::{Brep, VertexId};
use scx_curve::Curve;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, pcurve_of};

use crate::BlendAsk;
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, end_on, ends_at, face_at};
use crate::geom::FaceEnd;
use crate::law_ball::{Leg, leg};
use crate::mixed::algebra::{self, Crv};
use crate::mixed::concave_nxn::pin_fill;
use crate::mixed::round::to_curve;
use crate::mixed::tangent_sides::{On, tangent_to_sides};
use crate::plan::{Bend, Corner, CornerKind, Plan};

/// One round's end: the station along its edge, its ball's centre there and its cone's unit
/// axis (the centre line's direction).
#[derive(Debug, Clone, Copy)]
struct End {
    centre: Point3,
    axis: Vec3,
}

/// The four-sided corner's points from the asked laws (module docs): `k`, `a`, `b` index the
/// corner's blended edges; `fa` and `fb` are `K`'s crossings with `A` and `B`, `ta` and `tb`
/// `A`'s and `B`'s rail ends on `T`, `x` their rails' crossing on `T`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Layout {
    k: usize,
    a: usize,
    b: usize,
    fa: Point3,
    fb: Point3,
    ta: Point3,
    tb: Point3,
    x: Point3,
    ends: [End; 3],
}

/// The three legs of a convex corner of linear rolling-ball law rounds (or a constant radius
/// beside them) between planes, read from the asks and the edges: each leg's supports'
/// inward normals, its centre-line offset `w` and its rails' crossings with the others on
/// their shared supports (one 2 x 2 linear solve per support), each crossing inside both
/// edges. One reader for the four-sided corner ([`layout`]) and the law hole
/// ([`crate::law_hole`]).
pub(crate) struct Legs {
    pub(crate) rounds: [Leg; 3],
    /// The inward normal of the support between the other two legs, by the third leg's
    /// index.
    normals: [Vec3; 3],
    w: [Vec3; 3],
    /// Each pair's stations at their crossing: (0, 1), (1, 2), (0, 2).
    pairs: [(f64, f64); 3],
    pub(crate) vertex: Point3,
    pub(crate) tol: f64,
}

impl Legs {
    /// The legs at `corner` (module docs); `None` where it is not a convex meet of three such
    /// rounds, at least one a law, between planes, or a crossing is not inside its edges.
    pub(crate) fn read(
        body: &Brep,
        plan: &Plan,
        asks: &[BlendAsk],
        corner: &Corner,
    ) -> Option<Self> {
        if corner.kind()
            != (CornerKind::Meet {
                bend: Some(Bend::Convex),
            })
            || !corner.others().is_empty()
        {
            return None;
        }
        let v = corner.vertex();
        let [e0, e1, e2] = corner.blended() else {
            return None;
        };
        let legs = [*e0, *e1, *e2].map(|e| leg(body, plan, asks, e, v));
        let [Some(l0), Some(l1), Some(l2)] = legs else {
            return None;
        };
        let legs = [l0, l1, l2];
        // three radii are the constant-radius corner's (the setback route)
        if !legs.iter().any(|l| l.law) {
            return None;
        }
        let vertex = body.vertex(v)?.point();
        let tol = body.resolution().approx().mm();
        // the inward normal of the support through legs i and j, toward the third
        let normal = |i: usize, j: usize| -> Option<Vec3> {
            let (li, lj, lk) = (legs.get(i)?, legs.get(j)?, legs.get(3 - i - j)?);
            let n = li.dir.cross(lj.dir).normalized()?.as_vec();
            let side = n.dot(lk.dir);
            (side.abs() > 1e-9).then(|| if side > 0.0 { n } else { -n })
        };
        let normals = [normal(1, 2)?, normal(0, 2)?, normal(0, 1)?];
        let mut out = Self {
            rounds: legs,
            normals,
            w: [Vec3::new(0.0, 0.0, 0.0); 3],
            pairs: [(0.0, 0.0); 3],
            vertex,
            tol,
        };
        // w_i = (n_f + n_g) / (1 + n_f . n_g) over leg i's two supports
        for i in 0..3 {
            let (nf, ng) = (out.n(i, (i + 1) % 3)?, out.n(i, (i + 2) % 3)?);
            *out.w.get_mut(i)? = (nf + ng) * (1.0 / (1.0 + nf.dot(ng)));
        }
        out.pairs = [out.cross(0, 1)?, out.cross(1, 2)?, out.cross(0, 2)?];
        Some(out)
    }

    /// The inward normal of the support between legs `i` and `j`.
    pub(crate) fn n(&self, i: usize, j: usize) -> Option<Vec3> {
        self.normals.get(3 - i - j).copied()
    }

    /// Leg `i`'s asked radius at station `s`.
    pub(crate) fn radius(&self, i: usize, s: f64) -> Option<f64> {
        let l = self.rounds.get(i)?;
        Some(l.at_vertex + l.slope * s)
    }

    /// Leg `i`'s foot on the support of inward normal `nf` at station `s`.
    pub(crate) fn foot(&self, i: usize, nf: Vec3, s: f64) -> Option<Point3> {
        let l = self.rounds.get(i)?;
        Some(self.vertex + l.dir * s + (*self.w.get(i)? - nf) * self.radius(i, s)?)
    }

    /// Leg `i`'s rail on the support of inward normal `nf`: its direction per unit station,
    /// away from the vertex (the derivative of [`Self::foot`], the same at every station:
    /// a linear law's rail on a plane is a line).
    pub(crate) fn rail(&self, i: usize, nf: Vec3) -> Option<Vec3> {
        let l = self.rounds.get(i)?;
        Some(l.dir + (*self.w.get(i)? - nf) * l.slope)
    }

    /// Leg `i`'s ball centre at station `s` and its cone's unit axis (the centre line's
    /// direction).
    pub(crate) fn centre_line(&self, i: usize, s: f64) -> Option<(Point3, Vec3)> {
        let (l, wi) = (self.rounds.get(i)?, *self.w.get(i)?);
        Some((
            self.vertex + l.dir * s + wi * self.radius(i, s)?,
            (l.dir + wi * l.slope).normalized()?.as_vec(),
        ))
    }

    /// How far leg `i`'s ball centre moves per unit station along its edge: `|d + k w|`.
    pub(crate) fn speed(&self, i: usize) -> Option<f64> {
        let l = self.rounds.get(i)?;
        Some((l.dir + *self.w.get(i)? * l.slope).length())
    }

    /// The stations of legs `i` and `j` where their rails cross on their shared support,
    /// each inside its edge with a radius above the tolerance.
    fn cross(&self, i: usize, j: usize) -> Option<(f64, f64)> {
        let nf = self.n(i, j)?;
        let (li, lj) = (self.rounds.get(i)?, self.rounds.get(j)?);
        let (ui, uj) = (*self.w.get(i)? - nf, *self.w.get(j)? - nf);
        // s (d_i + k_i u_i) - t (d_j + k_j u_j) = a_j u_j - a_i u_i, in the face's plane
        let p = li.dir + ui * li.slope;
        let q = -(lj.dir + uj * lj.slope);
        let rhs = uj * lj.at_vertex - ui * li.at_vertex;
        let det = p.cross(q).dot(nf);
        if !(det.abs() > 1e-12) {
            return None;
        }
        let s = rhs.cross(q).dot(nf) / det;
        let t = p.cross(rhs).dot(nf) / det;
        let tol = self.tol;
        let inside = |l: &Leg, s: f64| s > 0.0 && s < l.length && l.at_vertex + l.slope * s > tol;
        (inside(li, s) && inside(lj, t)).then_some((s, t))
    }

    /// Leg `i`'s station at its crossing with leg `j`.
    pub(crate) fn st(&self, i: usize, j: usize) -> Option<f64> {
        let (slot, first) = match (i, j) {
            (0, 1) => (0, true),
            (1, 0) => (0, false),
            (1, 2) => (1, true),
            (2, 1) => (1, false),
            (0, 2) => (2, true),
            (2, 0) => (2, false),
            _ => return None,
        };
        let (s, t) = *self.pairs.get(slot)?;
        Some(if first { s } else { t })
    }
}

/// The layout of the convex corner `corner` of three linear rolling-ball law rounds between
/// planes, where exactly the four-sided shape holds (module docs); `None` otherwise (also
/// where the three end balls are one, [`crate::law_ball`]'s).
pub(crate) fn layout(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<Layout> {
    let g = Legs::read(body, plan, asks, corner)?;
    let tol = g.tol;
    let n = |i: usize, j: usize| g.n(i, j);
    let foot = |i: usize, nf: Vec3, s: f64| g.foot(i, nf, s);
    let st = |i: usize, j: usize| g.st(i, j);
    let mut found = None;
    for (a, b) in [(0, 1), (1, 2), (0, 2)] {
        let k = 3 - a - b;
        let (n_ak, n_t) = (n(a, k)?, n(a, b)?);
        // K ends on both its crossings (its feet there on one parallel); A and B end on
        // theirs with K, past their own on T
        let k_both = foot(k, n_ak, st(k, a)?)?.distance(foot(k, n_ak, st(k, b)?)?) <= tol;
        let past = |i: usize, j: usize| -> Option<bool> {
            let (end, own) = (st(i, k)?, st(i, j)?);
            Some(end > own && foot(i, n_t, end)?.distance(foot(i, n_t, own)?) > tol)
        };
        if k_both && past(a, b)? && past(b, a)? {
            if found.is_some() {
                return None;
            }
            found = Some((k, a, b));
        }
    }
    let (k, a, b) = found?;
    let (sk, sa, sb) = (0.5 * (st(k, a)? + st(k, b)?), st(a, k)?, st(b, k)?);
    let (n_ak, n_bk, n_t) = (n(a, k)?, n(b, k)?, n(a, b)?);
    let fa = foot(k, n_ak, sk)?;
    let fb = foot(k, n_bk, sk)?;
    // A's and B's feet there are K's (the crossings), to the tolerance
    if !(foot(a, n_ak, sa)?.distance(fa) <= tol) || !(foot(b, n_bk, sb)?.distance(fb) <= tol) {
        return None;
    }
    let ta = foot(a, n_t, sa)?;
    let tb = foot(b, n_t, sb)?;
    let x = foot(a, n_t, st(a, b)?)?;
    let end = |i: usize, s: f64| -> Option<End> {
        let (centre, axis) = g.centre_line(i, s)?;
        Some(End { centre, axis })
    };
    let mut ends = [end(k, sk)?; 3];
    for (i, s) in [(k, sk), (a, sa), (b, sb)] {
        *ends.get_mut(i)? = end(i, s)?;
    }
    Some(Layout {
        k,
        a,
        b,
        fa,
        fb,
        ta,
        tb,
        x,
        ends,
    })
}

/// Whether `corner` is the four-sided law corner ([`layout`]).
pub(crate) fn takes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    layout(body, plan, asks, corner).is_some()
}

/// The exact rational quadratic of the circle arc about `centre` from `p` to `q` (less than
/// a half turn), over `[0, 1]`, in homogeneous coordinates.
pub(crate) fn arc_crv(centre: Point3, p: Point3, q: Point3) -> Result<Crv, CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let rr = wp.dot(wp);
    let cos = wp.dot(wq) / rr;
    // cos of the half angle, the middle weight
    let half = (0.5 * (1.0 + cos)).sqrt();
    if !(half > 1e-6) {
        return Err(CornerError::Wide);
    }
    let mid = (wp + wq) * 0.5;
    let middle = centre + mid * (1.0 / (half * half));
    Ok(Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            algebra::point(p, 1.0),
            algebra::point(middle, half),
            algebra::point(q, 1.0),
        ]],
    })
}

/// Solves the four-sided law corner at `v` ([`layout`]): each round trimmed at its parallel
/// through its end feet and ended on that parallel's arc, the parabola on `T` between `A`'s
/// and `B`'s rail ends a contact, and the pin's Coons patch between the four. `None` where
/// the corner is not such a one.
///
/// # Errors
///
/// [`CornerError::Faces`] for a face end that is not a cone's or rails not on the layout's
/// supports; [`CornerError::Apart`] where a trimmed rail end stands off the layout's point by
/// more than `reach`; [`CornerError::Patch`] where the Coons patch is not made;
/// [`CornerError::Trim`], [`CornerError::Wide`] and [`CornerError::Pcurve`] as the ball
/// corner's.
pub(crate) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<Option<CornerFace>, CornerError> {
    let Some(corner) = plan.corners().iter().find(|c| c.vertex() == v) else {
        return Ok(None);
    };
    let Some(lay) = layout(body, plan, asks, corner) else {
        return Ok(None);
    };
    let blended = corner.blended().to_vec();
    let at: Vec<At> = ends_at(all, v);
    if at.len() != 3 {
        return Err(CornerError::Faces);
    }
    // each round's face end, by its blended edge's index
    let mut xs: [Option<At>; 3] = [None; 3];
    for &x in &at {
        let edge = face_at(all, x)?.edge;
        let i = blended
            .iter()
            .position(|&e| e == edge)
            .ok_or(CornerError::Faces)?;
        let slot = xs.get_mut(i).ok_or(CornerError::Faces)?;
        if slot.is_some() {
            return Err(CornerError::Faces);
        }
        *slot = Some(x);
    }
    let [Some(x0), Some(x1), Some(x2)] = xs else {
        return Err(CornerError::Faces);
    };
    let xs = [x0, x1, x2];
    let (k, a, b) = (lay.k, lay.a, lay.b);
    // each round's two end feet
    let feet = |i: usize| -> [Point3; 2] {
        if i == k {
            [lay.fa, lay.fb]
        } else if i == a {
            [lay.fa, lay.ta]
        } else {
            [lay.fb, lay.tb]
        }
    };
    // each round's parallel's centre and its cone
    let mut arcs: Vec<Option<(Point3, Arc<Surface>)>> = vec![None, None, None];
    let mut top = None;
    for i in 0..3 {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let f = face_at(all, x)?;
        // a cone, or a constant radius's cylinder (slope 0)
        if !matches!(f.surface, Surface::Cone(_) | Surface::Cylinder(_)) {
            return Err(CornerError::Faces);
        }
        let (surface, edge) = (f.surface.clone(), f.edge);
        let end = *lay.ends.get(i).ok_or(CornerError::Faces)?;
        let [p0, p1] = feet(i);
        // the parallel's centre: on the axis, level with the feet
        let h = 0.5 * ((p0 - end.centre).dot(end.axis) + (p1 - end.centre).dot(end.axis));
        let centre = end.centre + end.axis * h;
        let mut trimmed = Vec::with_capacity(2);
        for r in &mut f.rails {
            let p = crate::corner::trim_rail(body, &surface, r, x.2, centre, end.axis, res, edge)?;
            trimmed.push((r.face, p));
        }
        for &want in &[p0, p1] {
            let gap = trimmed
                .iter()
                .map(|(_, p)| p.distance(want))
                .fold(f64::INFINITY, f64::min);
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        // T: the face A's rail ends on at ta (and B's at tb)
        if i == a || i == b {
            let want = if i == a { lay.ta } else { lay.tb };
            let on = trimmed
                .iter()
                .find(|(_, p)| p.distance(want) <= reach)
                .map(|(f, _)| *f)
                .ok_or(CornerError::Faces)?;
            match top {
                None => top = Some(on),
                Some(t) if t == on => {}
                Some(_) => return Err(CornerError::Faces),
            }
        }
        if let Some(slot) = arcs.get_mut(i) {
            *slot = Some((centre, Arc::new(surface)));
        }
    }
    let top = top.ok_or(CornerError::Faces)?;
    let support = body.face(top).ok_or(CornerError::Faces)?.surface().clone();
    if !matches!(support, Surface::Plane(_)) {
        return Err(CornerError::Faces);
    }
    let centre_of = |i: usize| -> Result<(Point3, Arc<Surface>), CornerError> {
        arcs.get(i)
            .and_then(Option::as_ref)
            .map(|(c, s)| (*c, Arc::clone(s)))
            .ok_or(CornerError::Faces)
    };
    let (ck, sk) = centre_of(k)?;
    let (ca, sa) = centre_of(a)?;
    let (cb, sb) = centre_of(b)?;
    // the sides as the Mixed corner orders them: K fb to fa (v = 0), T tb to ta (v = 1),
    // B fb to tb (u = 0), A fa to ta (u = 1)
    let side_k = arc_crv(ck, lay.fb, lay.fa)?;
    let side_a = arc_crv(ca, lay.fa, lay.ta)?;
    let side_b = arc_crv(cb, lay.fb, lay.tb)?;
    let conic = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![vec![
            algebra::point(lay.tb, 1.0),
            algebra::point(lay.x, 1.0),
            algebra::point(lay.ta, 1.0),
        ]],
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(CornerError::Patch)?;
    let nurbs = |c: &Crv| -> Result<Curve, CornerError> {
        Ok(Curve::Nurbs(Arc::new(
            to_curve(c).map_err(|_| CornerError::Patch)?,
        )))
    };
    let (curve_k, curve_t, curve_b, curve_a) = (
        nurbs(&side_k)?,
        nurbs(&conic)?,
        nurbs(&side_b)?,
        nurbs(&side_a)?,
    );
    let support = Arc::new(support);
    let uv = |c: &Curve, s: &Surface| pcurve_of(c, s, unit, res).map_err(CornerError::Pcurve);
    let on: On = [
        Some((Arc::clone(&sk), uv(&curve_k, &sk)?)),
        Some((Arc::clone(&support), uv(&curve_t, &support)?)),
        Some((Arc::clone(&sb), uv(&curve_b, &sb)?)),
        Some((Arc::clone(&sa), uv(&curve_a, &sa)?)),
    ];
    let srf = pin_fill([&side_k, &conic, &side_b, &side_a], on.clone())
        .map_err(|_| CornerError::Patch)?;
    let face = Surface::Nurbs(Arc::new(
        tangent_to_sides(&srf, &on).map_err(|_| CornerError::Patch)?,
    ));
    // tangent to the rounds and T only to the fields' fit and WR-547's angle (module docs)
    let acc = Accuracy::new(Length::from_mm(reach)).ok_or(CornerError::Patch)?;
    let sampled = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::MixedCorner,
        },
    });
    let mut ribs = Vec::with_capacity(3);
    // each rib the side itself over [0, 1] (exact: the arc as a rational quadratic), so its
    // pcurve on the patch is a side of the patch's domain
    let sides = [(k, &curve_k), (a, &curve_a), (b, &curve_b)];
    for (slot, (i, curve)) in sides.into_iter().enumerate() {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        end_on(all, x, v, slot, curve, unit, &face, res, &mut ribs)?;
        if let Some(FaceEnd::Rounded { rib, .. }) = face_at(all, x)?.ends.get_mut(x.2) {
            rib.sampled = Some(Arc::clone(&sampled));
        }
    }
    // the parabola tb to ta on T
    let contact = Contact {
        face: top,
        on_corner: pcurve_of(&curve_t, &face, unit, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve_t, &support, unit, res).map_err(CornerError::Pcurve)?,
        curve: curve_t,
        over: unit,
    };
    let like = *xs.get(a).ok_or(CornerError::Faces)?;
    Ok(Some(CornerFace {
        vertex: v,
        surface: face,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: false,
    }))
}
