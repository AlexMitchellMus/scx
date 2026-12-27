// Written for solidcorex. Apache-2.0.
//! A blend whose end is cut by several faces, two of the cuts meeting on its other end (row
//! `PF10625`).
//!
//! Over two feet the lower edges of a wide blend rise to where they meet, and the wider it is the
//! higher. Where that point comes to stand on the blend's other end, the face is pinched there: its
//! boundary meets itself in the middle of an edge, though the volume is right and no two faces
//! cross. So each such point is held against the other end as it is made: each of its edges'
//! curves over the edge's own span, or a cap's plane. The blend goes on only where the point is
//! shown farther off than the reach that makes two points one, by a distance no greater than the
//! true one. Within the reach, on either side, it is refused, and so it is where no such distance is
//! had: an end with no edges yet and no one plane cap, or a parabola or a net whose nearest place
//! lies outside the edge's span and is itself too near. A curve that can't be inverted at all is
//! that failure, not a pinch.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::invert::Inversion;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::corner::Cap;
use crate::foot::Footless;
use crate::geom::GeomError;
use crate::insert::InsertError;
use crate::{BlendFace, FaceEnd, Rib};

/// The one item of a list that stands for each vertex and edge, `None` where several do.
type ByEnd = BTreeMap<(VertexId, EdgeId), Option<usize>>;

/// Refuses a face two of whose cuts at one end meet within `reach` of its other end.
///
/// # Errors
///
/// [`GeomError::Crossing`] of such a face, naming the edge whose cuts meet, or of one not shown to
/// be none; [`InsertError::Foot`] of a curve that can't be inverted; a spent budget or a stop.
// perf: PF10625: nothing for a face with no end cut by several; else a unit for each such end, each
// cap once, each point where two cuts meet and each edge of the other end, with that edge's inversion
pub(crate) fn none_pinched(
    all: &[Vec<BlendFace>],
    caps: &[Cap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut capped: Option<ByEnd> = None;
    for (chain, faces) in all.iter().enumerate() {
        for face in faces {
            stop.check()?;
            let [a, b] = face.ends();
            for (near, far) in [(a, b), (b, a)] {
                let FaceEnd::Cuts { edges, cuts, .. } = near else {
                    continue;
                };
                budget.charge(1)?;
                if capped.is_none() && matches!(far, FaceEnd::Corner { .. }) {
                    let ends = caps.iter().map(|c| (c.vertex, c.edge));
                    capped = Some(by_end(ends, budget, stop)?);
                }
                let cap = match (far, &capped) {
                    (FaceEnd::Corner { vertex }, Some(capped)) => {
                        one_of(capped, *vertex, face.edges().iter(), budget, stop)?
                            .and_then(|k| caps.get(k))
                    }
                    _ => None,
                };
                for (pair, &other) in cuts.windows(2).zip(edges.iter()) {
                    let [(_, before), (_, after)] = pair else {
                        continue;
                    };
                    stop.check()?;
                    budget.charge(1)?;
                    let p = met(before, after);
                    let clear = match cap {
                        Some(cap) => off_plane(p, &cap.plane, reach),
                        None => off_ribs(p, far, reach, budget, stop)?,
                    };
                    if !clear {
                        return Err(InsertError::Geom {
                            chain,
                            cause: GeomError::Crossing {
                                edge: face.edges().lead(),
                                other,
                            },
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// The items by the vertex and edge each stands at, one look at each.
fn by_end(
    ends: impl Iterator<Item = (VertexId, EdgeId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByEnd, InsertError> {
    let mut by = ByEnd::new();
    for (k, end) in ends.enumerate() {
        stop.check()?;
        budget.charge(1)?;
        by.entry(end)
            .and_modify(|one| *one = None)
            .or_insert(Some(k));
    }
    Ok(by)
}

/// The one item at `v` on any of `edges`, `None` where there is none or more than one.
fn one_of(
    by: &ByEnd,
    v: VertexId,
    edges: impl Iterator<Item = EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let mut one = None;
    for e in edges {
        stop.check()?;
        budget.charge(1)?;
        match (by.get(&(v, e)), one) {
            (None, _) => {}
            (Some(Some(k)), None) => one = Some(*k),
            // the edge named twice, by a closed run
            (Some(Some(k)), Some(had)) if *k == had => {}
            (Some(_), _) => return Ok(None),
        }
    }
    Ok(one)
}

/// Where two cuts that follow each other meet: the end of one nearest an end of the other.
fn met(before: &Rib, after: &Rib) -> Point3 {
    let ends = |r: &Rib| [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
    let ([p, q], next) = (ends(before), ends(after));
    let off = |p: Point3| {
        let [a, b] = next.map(|x| (x - p).length());
        a.min(b)
    };
    if off(p) <= off(q) { p } else { q }
}

/// Whether `p` is shown farther than `reach` from the plane that holds the whole of a capped end.
fn off_plane(p: Point3, cap: &Surface, reach: f64) -> bool {
    let Surface::Plane(cap) = cap else {
        return false;
    };
    let f = cap.frame();
    let off = (p - f.origin()).dot(f.z().as_vec()).abs();
    off.is_finite() && off > reach
}

/// Whether `p` is shown farther than `reach` from every edge of the end `far`; not where it has none.
fn off_ribs(
    p: Point3,
    far: &FaceEnd,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut k = 0;
    while let Some(rib) = rib_at(far, k) {
        if !off_curve(p, rib.curve(), &rib.over(), reach, budget, stop)? {
            return Ok(false);
        }
        k += 1;
    }
    Ok(k > 0)
}

/// Whether `p` is shown farther than `reach` from `curve` over `over`.
///
/// The nearest place of the whole curve is no farther than that of its piece, so it settles every
/// kind where it is far enough. Where it lies outside the piece and is not, the piece's own nearest
/// place is had for a line, a circle and an ellipse; for the others the nearer end only says how near
/// the piece comes at least ([`Curve::foot_within`], row `PF1492`), and nothing is shown.
fn off_curve(
    p: Point3,
    curve: &Curve,
    over: &Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Footless> {
    stop.check().map_err(|_| Footless::Stopped)?;
    budget.charge(1).map_err(Footless::Exhausted)?;
    let nearest = crate::foot::on_curve(curve.invert_within(p, Some(over), budget, stop))?;
    let off = nearest.foot().distance;
    if shown(off, short_by(p, curve, off, budget)?, reach) {
        return Ok(true);
    }
    match (curve, nearest) {
        (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_), Inversion::Outside(_)) => {
            let foot = curve.foot_within_metered(over, p, nearest, budget, stop);
            Ok(shown(crate::foot::on_curve(foot)?.distance, 0.0, reach))
        }
        _ => Ok(false),
    }
}

/// Whether a distance `off`, at most `gap` more than the least, is past `reach`.
fn shown(off: f64, gap: f64, reach: f64) -> bool {
    off.is_finite() && off - gap > reach
}

/// How much farther than the nearest place the foot of `p` on `curve`, `off` away, may be: what
/// [`Curve::invert_within`] states for a net (`1e-12` of its size and the distance, `1e-9` for a
/// polyline's segments, no less than 32 ulps of the largest coordinate), the size read off all its
/// points; none for the closed forms.
fn short_by(p: Point3, curve: &Curve, off: f64, budget: &mut Budget) -> Result<f64, Footless> {
    let Curve::Nurbs(net) = curve else {
        return Ok(0.0);
    };
    budget
        .charge(net.points().len() as u64)
        .map_err(Footless::Exhausted)?;
    let q = [p.x, p.y, p.z];
    let mut scale = q.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for point in net.points() {
        for ((c, lo), hi) in point.iter().zip(&mut lo).zip(&mut hi) {
            (*lo, *hi) = (lo.min(*c), hi.max(*c));
            scale = scale.max(c.abs());
        }
    }
    let across: f64 = lo.iter().zip(&hi).map(|(l, h)| (h - l) * (h - l)).sum();
    let part = if net.degree() == 1 { 1e-9 } else { 1e-12 };
    Ok((part * (across.sqrt() + off)).max(32.0 * f64::EPSILON * scale))
}

/// The `k`th edge the end `end` is closed by, as made; none at a corner.
fn rib_at(end: &FaceEnd, k: usize) -> Option<&Rib> {
    match end {
        FaceEnd::Join { rib, .. }
        | FaceEnd::Cut { rib, .. }
        | FaceEnd::Capped { rib, .. }
        | FaceEnd::Open { rib, .. }
        | FaceEnd::Seam { rib, .. }
        | FaceEnd::Rounded { rib, .. }
        | FaceEnd::Valley { rib, .. } => (k == 0).then_some(rib),
        FaceEnd::Cuts { cuts, .. } => cuts.get(k).map(|(_, rib)| rib),
        FaceEnd::Crest { ribs, .. } | FaceEnd::SideCut { ribs, .. } => ribs.get(k),
        FaceEnd::SideCuts { ribs, .. } => ribs.get(k),
        FaceEnd::Lens { ribs, lens, .. } => ribs
            .get(k)
            .or_else(|| (k == ribs.len()).then_some(&lens.cut)),
        FaceEnd::Mitred { ribs, .. } => ribs.get(k).map(|(_, rib)| rib),
        FaceEnd::Corner { .. } => None,
    }
}

#[cfg(test)]
mod tests {
    use scx_curve::Parabola;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    const REACH: f64 = 1e-5;

    fn parabola() -> Curve {
        let focal = Length::from_mm(1e-10);
        Curve::Parabola(Parabola::new(Frame::WORLD, focal, Sense::Forward).unwrap())
    }

    fn asked(p: Point3, curve: &Curve, over: [f64; 2], limit: u64) -> Result<bool, Footless> {
        let over = Extent1d::new(over[0], over[1]).unwrap();
        off_curve(
            p,
            curve,
            &over,
            REACH,
            &mut Budget::new(limit),
            &Stop::new(),
        )
    }

    /// The nearest place of the whole parabola lies outside the span, 0.0075 from the span's nearer
    /// end and within the reach of its middle: the end's distance shows nothing. Farther off, the
    /// whole curve's distance does.
    #[test]
    fn an_open_conic_s_nearer_end_shows_no_distance() {
        let (c, over) = (parabola(), [5000.0, 15000.0]);
        let p = Point3::new(0.01, -1e-8, 0.0);
        let span = Extent1d::new(over[0], over[1]).unwrap();
        let told = c.foot_within(&span, p, c.invert(p, Some(&span)).unwrap());
        assert!((c.point(1e4) - p).length() < REACH);
        assert!(told.distance > 0.007, "{told:?}");
        assert_eq!(asked(p, &c, over, 100), Ok(false));
        let high = Point3::new(0.01, -1e-8, 1.0);
        assert_eq!(asked(high, &c, over, 100), Ok(true));
    }

    #[test]
    fn only_a_finite_distance_past_the_reach_and_its_gap_shows() {
        for (off, gap, is) in [
            (2e-5, 0.0, true),
            (2e-5, 1.5e-5, false),
            (REACH, 0.0, false),
            (f64::INFINITY, 0.0, false),
            (f64::NAN, 0.0, false),
            (1.0, f64::NAN, false),
        ] {
            assert_eq!(shown(off, gap, REACH), is, "{off} {gap}");
        }
    }

    /// A short grant and a stop end the search as themselves, not as a pinch.
    #[test]
    fn a_short_grant_and_a_stop_are_not_a_pinch() {
        let (c, p) = (parabola(), Point3::new(0.0, 0.0, 1.0));
        assert!(matches!(asked(p, &c, [0.0, 1.0], 0), Err(Footless::Exhausted(x)) if x.limit == 0));
        assert_eq!(asked(p, &c, [0.0, 1.0], 1), Ok(true));
        let stop = Stop::new();
        stop.set();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let stopped = off_curve(p, &c, &over, REACH, &mut Budget::new(9), &stop);
        assert_eq!(stopped, Err(Footless::Stopped));
    }

    /// The caps are looked through once, whichever is the one asked for, the last included.
    #[test]
    fn a_late_cap_is_found_in_one_pass() {
        let (v, e) = (VertexId::from_raw, EdgeId::from_raw);
        let ends = || {
            (0..50)
                .map(|k| (v(k), e(k)))
                .chain([(v(7), e(7)), (v(49), e(60))])
        };
        let go = Stop::new();
        let mut paid = Budget::new(52);
        let by = by_end(ends(), &mut paid, &go).unwrap();
        assert_eq!(paid.used(), 52);
        for (at, edges, is) in [
            (49, vec![49], Some(49)),
            (49, vec![3, 60], Some(51)),
            (49, vec![49, 60], None),
            (7, vec![7], None),
            (8, vec![9], None),
        ] {
            let mut budget = Budget::new(2);
            let one = one_of(&by, v(at), edges.iter().map(|&k| e(k)), &mut budget, &go);
            assert_eq!(one.unwrap(), is, "{at} {edges:?}");
        }
        for limit in [0, 1, 51] {
            let short = by_end(ends(), &mut Budget::new(limit), &go);
            assert!(matches!(short, Err(InsertError::Exhausted(x)) if x.limit == limit));
        }
        let short = one_of(
            &by,
            v(49),
            [e(3), e(60)].into_iter(),
            &mut Budget::new(1),
            &go,
        );
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        // the stop comes with the last cap
        let stop = Stop::new();
        let late = ends().enumerate().map(|(k, end)| {
            if k == 51 {
                stop.set();
            }
            end
        });
        let stopped = by_end(late, &mut Budget::new(99), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }
}
