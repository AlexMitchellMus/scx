// Written for solidcorex. Apache-2.0.
//! The crease trim of a chain whose section changes along it (row `BL63c`): a convex chain
//! off its face from the start (`Overflow::Off`) whose links are not lines between planes,
//! the case [`crate::crease`] refuses as `RollWhy::NotLine`.
//!
//! **The pin's method** (`fillet_executive::session::trim_at_creases`, `trim_sheet_into`):
//! the round's sheet, traced on the supports continued past their faces and across the
//! smooth seams its feet cross, is sectioned by the body's faces (the creases); the pieces
//! in the material are kept, the supports extended to them, the faces between taken off
//! and the sheet sewn in.
//!
//! **Here**, as [`crate::crease`] does for an exact section: one Boolean, `B \ W`, where `W`
//! is the solid between the sheet and the edge. The chain is traced past its face
//! ([`crate::plan::plan_past`]); its sections are sampled at stations of each run, each
//! solved on the face its foot lies on ([`crate::trace::chords_at`]), the stations halved
//! where the sheet strays from its chords. Each section of `W` is
//! the triangle of the chord between the feet, run on a little past both feet, and a point
//! beyond the edge on the line from the ball's centre through the chord's middle; `W` is
//! the loft through them, cut at each end of the chain by its end face's plane. The face
//! `W`'s chord wall leaves in the body is the blend's face, made along the chain's first
//! link.
//!
//! **Sampled** ([`Owed::CreaseTrim`]): the sheet between the stations is the loft's
//! interpolant. Its distance from the ball's chord is read at the middle of every interval
//! between stations (the pin's sampled span test) and recorded as the accuracy of every
//! edge the blend's face has. Owed: a certified bound of the sheet from the exact sections
//! between stations, span by span.
//!
//! **Refused**, leaving the crease's own refusal: more than one chain, a concave chain, a
//! face the chain runs off that is not a face of every link (decided on the topology before
//! the trace past it, row `BL63c-cost`), a chain with no trace past its face, an end vertex
//! with no one plane end face, a section that does not solve, a loft or Boolean that does not finish, or a sheet off its chords
//! by more than the tolerance.

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, FaceId, VertexId};
use scx_make::loft::{Loft, Section, loft};
use scx_make::polyhedron;
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::crease::{oriented, own};
use crate::trace::Chord;
use crate::{Bend, InsertError, MadeFace, MadeFill, Plan};

pub(crate) type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeFill>);

/// The intervals each run's stations start from.
const START: usize = 16;
/// The most rounds of halving the intervals whose middle the sheet misses.
const ROUNDS: usize = 16;
/// The most stations of a chain's sheet.
const MOST: usize = 1200;
/// How far each chord is run on past its feet, as a share of its length.
const PAST_FEET: f64 = 0.1;
/// How far past the chord's middle the section's apex stands, in chord lengths.
const APEX: f64 = 2.0;

/// The crease trim of `plan` (traced past its face, [`crate::plan::plan_past`]) on `body`
/// (the module docs); `None` where it does not take the plan.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn crease_trim(
    body: &Brep,
    plan: &Plan,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    if planned.bend() != Bend::Convex {
        return Ok(None);
    }
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    let chain = planned.chain();
    // the sheet, its stations refined until it keeps within the tolerance of its chords
    let Some(Sheet {
        lofted,
        all,
        middle,
        off,
    }) = sheet(body, chain, trace, tol, budget, cx)?
    else {
        return Ok(None);
    };
    // the chain's end vertices and their end faces' planes, each keeping the chain's side
    let links = chain.links();
    let (Some(first), Some(last)) = (links.first(), links.last()) else {
        return Ok(None);
    };
    let end_of = |e: EdgeId, start: bool, forward: bool| {
        body.edge(e).map(|x| {
            let [a, b] = x.ends();
            if start == forward { a } else { b }
        })
    };
    let (Some(v0), Some(v1)) = (
        end_of(first.edge(), true, first.is_forward()),
        end_of(last.edge(), false, last.is_forward()),
    ) else {
        return Ok(None);
    };
    let mut chain_faces: Vec<FaceId> = Vec::new();
    for l in links {
        if let Some(x) = body.edge(l.edge()) {
            chain_faces.extend(x.fins().map(|f| f.face));
        }
    }
    for r in trace.runs() {
        chain_faces.extend(r.faces());
    }
    let (Some(p0), Some(p1)) = (
        end_plane(body, v0, &chain_faces, middle),
        end_plane(body, v1, &chain_faces, middle),
    ) else {
        return Ok(None);
    };

    // the slab between the end planes, about the loft
    let Some(slab) = slab(&all, p0, p1, cx) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let Ok(w) = boolean(&lofted.body, &slab, BooleanOp::Intersect, cx) else {
        return Ok(None);
    };
    let w = w.body;
    let probe = middle;
    let round = w.faces().find(|f| {
        f.surface()
            .invert(probe, None, None, &mut Budget::unlimited(), cx.stop)
            .is_ok_and(|inv| (f.surface().point(inv.foot().at) - probe).length() <= tol)
            && !matches!(f.surface(), Surface::Plane(_))
    });
    let Some(round) = round.map(scx_brep::Face::id) else {
        return Ok(None);
    };
    budget.charge(1)?;
    cx.stop.check()?;
    let Ok(done) = boolean(body, &w, BooleanOp::Subtract, cx) else {
        return Ok(None);
    };
    let changes = own(done.changes, &[(round, first.edge())]);
    let made_faces: Vec<FaceId> = changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| {
            os.iter()
                .any(|o| matches!(o, scx_brep::Origin::Edge(e) if *e == first.edge()))
        })
        .map(|(f, _)| *f)
        .collect();
    if made_faces.is_empty() {
        return Ok(None);
    }
    // every edge of the blend's faces recorded sampled, owed the sheet's bound
    let Some(acc) = Accuracy::new(Length::from_mm(off.max(f64::EPSILON))) else {
        return Ok(None);
    };
    let record = Arc::new(Recorded {
        acc,
        basis: Basis::Sampled {
            owed: Owed::CreaseTrim,
        },
    });
    let mut edges: Vec<EdgeId> = Vec::new();
    for f in &made_faces {
        if let Some(face) = done.body.face(*f) {
            for lp in face.loops() {
                edges.extend(lp.uses().map(|u| u.record().edge));
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    let mut draft = done.body.edit();
    for e in &edges {
        if let Some(g) = draft.edge_mut(*e) {
            let keep = g
                .accuracy
                .as_deref()
                .is_some_and(|r| r.acc.length().mm() > acc.length().mm());
            g.accuracy = Some(if keep {
                let r = g.accuracy.as_deref().copied().unwrap_or(*record);
                Arc::new(Recorded {
                    acc: r.acc,
                    basis: record.basis,
                })
            } else {
                Arc::clone(&record)
            });
        }
    }
    let Ok((out, _)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    let blend = trace
        .runs()
        .iter()
        .find(|r| r.edge() == first.edge())
        .map(|r| r.blend().clone());
    let Some(blend) = blend else {
        return Ok(None);
    };
    let made = made_faces
        .into_iter()
        .map(|face| MadeFace {
            face,
            edge: first.edge(),
            chain: 0,
            ask: planned.ask(),
            blend: blend.clone(),
        })
        .collect();
    Ok(Some((out, changes, made, Vec::new())))
}

/// The sheet lofted through a chain's sampled sections, and how far it is from them.
struct Sheet {
    lofted: scx_make::Made<scx_make::loft::LoftFaces>,
    /// Every corner of every section.
    all: Vec<Point3>,
    /// The middle section's chord's middle.
    middle: Point3,
    /// The chord wall's largest distance from the chords at the middles between stations.
    off: f64,
}

/// The sheet of `trace` along `chain` (the module docs). Each run starts at [`START`]
/// intervals. Each round solves the middle section of every interval not yet solved (a
/// station's and a middle's section are solved once, and an interval halved keeps its
/// middle as the new station), lofts the sheet, and reads its chord wall against every
/// middle; an interval it misses by more than `tol` is halved, for at most [`ROUNDS`] rounds
/// and [`MOST`] stations. `None` where a section does not solve, the loft does not finish
/// or the sheet does not keep to its chords.
fn sheet(
    body: &Brep,
    chain: &crate::Chain,
    trace: &crate::Trace,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Sheet>, InsertError> {
    let mut runs: Vec<(&crate::trace::Run, bool)> = Vec::new();
    for link in chain.links() {
        let Some(run) = trace.runs().iter().find(|r| r.edge() == link.edge()) else {
            return Ok(None);
        };
        runs.push((run, link.is_forward()));
    }
    // per run: its stations, and per interval its middle section once solved and whether
    // the sheet misses it
    let mut stations: Vec<Vec<(f64, Chord)>> = Vec::with_capacity(runs.len());
    let mut middles: Vec<Vec<Option<(Chord, bool)>>> = Vec::with_capacity(runs.len());
    for (run, _) in &runs {
        let [lo, hi] = crate::trace::station_span(run);
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let Some(at) = solved(body, run, &ts, tol, budget, cx)? else {
            return Ok(None);
        };
        stations.push(ts.into_iter().zip(at).collect());
        middles.push(vec![None; START]);
    }
    for _ in 0..ROUNDS {
        // the middles not yet solved, solved
        for (((run, _), st), mids) in runs.iter().zip(&stations).zip(&mut middles) {
            let ts: Vec<(usize, f64)> = st
                .iter()
                .zip(st.iter().skip(1))
                .zip(mids.iter())
                .enumerate()
                .filter(|(_, (_, m))| m.is_none())
                .map(|(k, ((a, b), _))| (k, 0.5 * (a.0 + b.0)))
                .collect();
            if ts.is_empty() {
                continue;
            }
            let just: Vec<f64> = ts.iter().map(|(_, t)| *t).collect();
            let Some(at) = solved(body, run, &just, tol, budget, cx)? else {
                return Ok(None);
            };
            for ((k, _), c) in ts.iter().zip(at) {
                if let Some(m) = mids.get_mut(*k) {
                    *m = Some((c, false));
                }
            }
        }
        // the sheet, its chord wall read against every middle
        let chords = in_order(&runs, &stations, tol);
        let Some((lofted, all, middle)) = lofted(&chords, budget, cx)? else {
            return Ok(None);
        };
        let Some(&wall) = lofted.faces.walls.first() else {
            return Ok(None);
        };
        let Some(face) = lofted.body.face(wall) else {
            return Ok(None);
        };
        let points: Vec<Point3> = middles
            .iter()
            .flatten()
            .flatten()
            .flat_map(|(c, _)| [c.feet[0], mid(c), c.feet[1]])
            .collect();
        budget.charge(u64::try_from(points.len()).unwrap_or(u64::MAX))?;
        let Ok(offs) = face
            .surface()
            .distances_within(&points, tol, budget, cx.stop)
        else {
            return Ok(None);
        };
        let mut worst = 0.0_f64;
        let mut offs = offs.chunks(3);
        for m in middles.iter_mut().flatten() {
            let Some((c, _)) = *m else {
                continue;
            };
            let Some(off) = offs
                .next()
                .map(|o| o.iter().fold(0.0_f64, |a, &b| a.max(b)))
            else {
                return Ok(None);
            };
            worst = worst.max(off);
            *m = Some((c, off > tol));
        }
        if worst <= tol {
            return Ok(Some(Sheet {
                lofted,
                all,
                middle,
                off: worst,
            }));
        }
        for (st, mids) in stations.iter_mut().zip(&mut middles) {
            halve(st, mids);
        }
        if stations.iter().map(Vec::len).sum::<usize>() > MOST {
            return Ok(None);
        }
    }
    Ok(None)
}

/// Each interval of `st` whose middle in `mids` the sheet misses halved at that middle (its
/// section kept as the new station), its two halves' middles not yet solved.
fn halve(st: &mut Vec<(f64, Chord)>, mids: &mut Vec<Option<(Chord, bool)>>) {
    let mut s2: Vec<(f64, Chord)> = Vec::with_capacity(2 * st.len());
    let mut m2: Vec<Option<(Chord, bool)>> = Vec::with_capacity(2 * mids.len());
    for ((a, b), m) in st.iter().zip(st.iter().skip(1)).zip(mids.iter()) {
        s2.push(*a);
        if let Some((c, true)) = *m {
            s2.push((0.5 * (a.0 + b.0), c));
            m2.extend([None, None]);
        } else {
            m2.push(*m);
        }
    }
    if let Some(last) = st.last() {
        s2.push(*last);
    }
    *st = s2;
    *mids = m2;
}

/// The stations of every run in the chain's order, one kept where two runs meet.
fn in_order(
    runs: &[(&crate::trace::Run, bool)],
    stations: &[Vec<(f64, Chord)>],
    tol: f64,
) -> Vec<Chord> {
    let mut chords: Vec<Chord> = Vec::new();
    for ((_, forward), st) in runs.iter().zip(stations) {
        let mut these: Vec<Chord> = st.iter().map(|(_, c)| *c).collect();
        if !forward {
            these.reverse();
        }
        for c in these {
            if !chords
                .last()
                .is_some_and(|l| (l.centre - c.centre).length() <= tol)
            {
                chords.push(c);
            }
        }
    }
    chords
}

/// The sections of `run` at `ts`; `None` where one does not solve.
fn solved(
    body: &Brep,
    run: &crate::trace::Run,
    ts: &[f64],
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<Chord>>, InsertError> {
    match crate::trace::chords_at(body, run, ts, tol, budget, cx.stop) {
        Ok(c) => Ok(Some(c)),
        Err(crate::TraceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
        Err(crate::TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The loft through the triangles of `chords` (the module docs), every corner of them and
/// the middle chord's middle; `None` where a triangle or the loft is not made.
#[allow(clippy::type_complexity)]
fn lofted(
    chords: &[Chord],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<
    Option<(
        scx_make::Made<scx_make::loft::LoftFaces>,
        Vec<Point3>,
        Point3,
    )>,
    InsertError,
> {
    if chords.len() < 4 {
        return Ok(None);
    }
    let middle = chords.get(chords.len() / 2).map_or(Point3::ORIGIN, mid);
    // the loft's sections, each the triangle of its chord (module docs)
    let dir_of = |i: usize| -> Vec3 {
        let a = chords.get(i.saturating_sub(1)).map_or(middle, mid);
        let b = chords
            .get((i + 1).min(chords.len() - 1))
            .map_or(middle, mid);
        b - a
    };
    let mut sections = Vec::with_capacity(chords.len());
    let mut all: Vec<Point3> = Vec::with_capacity(3 * chords.len());
    for (i, c) in chords.iter().enumerate() {
        let tri = triangle(c);
        let Some(tri) = tri else {
            return Ok(None);
        };
        let [a, b, apex] = tri;
        let m = mid(c);
        let mut normal = (b - a).cross(apex - m);
        if normal.dot(dir_of(i)) < 0.0 {
            normal *= -1.0;
        }
        let Some(frame) = Frame::new(m, normal, b - a) else {
            return Ok(None);
        };
        let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
        let local = |p: Point3| Point2::new((p - m).dot(x), (p - m).dot(y));
        let (la, lb, lc) = (local(a), local(b), local(apex));
        sections.push(Section::new(
            frame,
            vec![
                Segment::line(la, lb),
                Segment::line(lb, lc),
                Segment::line(lc, la),
            ],
        ));
        all.extend([a, b, apex]);
    }
    cx.stop.check()?;
    budget.charge(1)?;
    let Ok(lofted) = loft(&sections, &Loft::new(), cx.doc, budget, cx.stop) else {
        return Ok(None);
    };
    Ok(Some((lofted, all, middle)))
}

/// The chord's middle.
fn mid(c: &Chord) -> Point3 {
    let [a, b] = c.feet;
    a + (b - a) * 0.5
}

/// The section triangle of `c`: its chord run on past both feet, and the apex beyond the
/// edge (module docs).
fn triangle(c: &Chord) -> Option<[Point3; 3]> {
    let [f0, f1] = c.feet;
    let along = f1 - f0;
    let len = along.length();
    let m = mid(c);
    let out = m - c.centre;
    let reach = out.length();
    if !(len > 0.0 && reach > 0.0 && len.is_finite() && reach.is_finite()) {
        return None;
    }
    Some([
        f0 - along * PAST_FEET,
        f1 + along * PAST_FEET,
        m + out * (APEX * len / reach),
    ])
}

/// A plane cut: a point on it and its normal toward the side kept.
#[derive(Debug, Clone, Copy)]
struct Cut {
    at: Point3,
    normal: Vec3,
}

/// The plane of the one face at `v` that is not among `chain_faces`, its normal turned
/// toward `keep`; `None` where there is no such face or it is not a plane.
fn end_plane(body: &Brep, v: VertexId, chain_faces: &[FaceId], keep: Point3) -> Option<Cut> {
    let vx = body.vertex(v)?;
    let mut ends: Vec<FaceId> = Vec::new();
    for e in vx.edges() {
        for f in e.fins() {
            if !chain_faces.contains(&f.face) && !ends.contains(&f.face) {
                ends.push(f.face);
            }
        }
    }
    let [end] = ends.as_slice() else {
        return None;
    };
    let face = body.face(*end)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let frame = p.frame();
    let at = frame.origin();
    let mut normal: Vec3 = frame.z().into();
    if (keep - at).dot(normal) < 0.0 {
        normal *= -1.0;
    }
    Some(Cut { at, normal })
}

/// The slab kept by both cuts about the points `all`: a hexahedron whose four sides run
/// along the line between the cuts' sides, padded past the points.
fn slab(all: &[Point3], c0: Cut, c1: Cut, cx: &Cx<'_>) -> Option<Brep> {
    let n = all.len().max(1) as f64;
    let centre = Point3::ORIGIN
        + all.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, p| {
            acc + (*p - Point3::ORIGIN)
        }) / n;
    // along: from the start cut's side to the end cut's
    let d = c0.normal - c1.normal;
    let frame = Frame::new(centre, d, Vec3::new(1.0, 0.0, 0.0))
        .or_else(|| Frame::new(centre, d, Vec3::new(0.0, 1.0, 0.0)))?;
    let (x, y, z): (Vec3, Vec3, Vec3) = (frame.x().into(), frame.y().into(), frame.z().into());
    let (mut lx, mut hx, mut ly, mut hy) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in all {
        let (qx, qy) = ((*p - centre).dot(x), (*p - centre).dot(y));
        (lx, hx, ly, hy) = (lx.min(qx), hx.max(qx), ly.min(qy), hy.max(qy));
    }
    let pad = 0.5 * (hx - lx).max(hy - ly) + 1.0;
    let quad = [
        x * (lx - pad) + y * (ly - pad),
        x * (hx + pad) + y * (ly - pad),
        x * (hx + pad) + y * (hy + pad),
        x * (lx - pad) + y * (hy + pad),
    ];
    let mut corners = Vec::with_capacity(8);
    for c in [c0, c1] {
        for q in &quad {
            let base = centre + *q;
            let den = z.dot(c.normal);
            let t = (c.at - base).dot(c.normal) / den;
            if !(den.abs() > 1e-9 && t.is_finite()) {
                return None;
            }
            corners.push(base + z * t);
        }
    }
    // the start cut's corners before the end cut's along the slab
    for k in 0..4 {
        let (Some(a), Some(b)) = (corners.get(k), corners.get(k + 4)) else {
            return None;
        };
        if (*b - *a).dot(z) <= 0.0 {
            return None;
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    polyhedron(&corners, &rings, cx.doc).ok().map(|m| m.body)
}
