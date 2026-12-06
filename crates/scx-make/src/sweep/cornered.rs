// Written for solidcorex. Apache-2.0.
//! A plain sweep through a corner next to an arc piece (SolidCraft's `smlib_sweeps::cornered`,
//! with `corner_mitre_lead` and `mitre_cutter`; kernel-crate audit KC-3).
//!
//! At a corner between two lines the walls meet on the mitre in closed form ([`walls`]). Next
//! to an arc piece the mitre plane cuts the arc's walls (a cone, sphere or torus) in curves
//! that are not conics, so the walls cannot be built to meet there. Such a path is decided up
//! front ([`takes`]) and swept as SolidCraft sweeps every cornered path:
//!
//! - **Runs.** The path is cut at each corner next to an arc piece (a closed path also at its
//!   closing corner when an arc piece meets it there). Corners between lines stay inside a run
//!   and keep their closed-form mitres. A closed path not cut where it closes runs its last
//!   run on through its start into its first.
//! - **Leads.** Each run is swept on straight past each of its cut corners, along its tangent
//!   there, far enough that every point of the section reaches the corner's mitre plane (the
//!   plane through the joint halving the corner): a section point standing `a` on the far
//!   side of the plane needs `a / cos(angle / 2)` ([`lead`]).
//! - **Cuts.** Each run loses what lies past its mitre planes near the corner: a box on the far
//!   side of each plane, fitted in the corner's frame (the plane's normal, the corner's axis
//!   and their cross product) round the section swept over the lead and back across to the
//!   plane, and padded by how far the next arc's turn moves the section over that stretch
//!   ([`cutter`], SolidCraft's `mitre_cutter`, #13543 and #23185). The box is local, not a
//!   half-space: a run that curls back past its own mitre plane far from the corner (#13543)
//!   keeps what lies there. Both boxes are subtracted in one Boolean.
//! - **Union.** The cut runs are united neighbours first, in a balanced tree (SolidCraft's
//!   `joined_runs`), each meeting the next across its mitre plane.
//!
//! The walls are named through the cuts and the union ([`SweepFaces::walls`], by given
//! piece); a lead's walls are not a piece's. A wall the cuts take whole is
//! [`Unsupported::CornerWallLost`].
//!
//! The mitre between an arc's run and the next is the Booleans' plane-surface curve, not a
//! closed form: exactly as exact as the Boolean's intersection curve. What is not checked:
//! two mitre planes of one run meeting inside its section (a run shorter than its mitres),
//! which SolidCraft does not check either.

use scx_boolean::{BooleanError, BooleanOp, boolean, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, FaceId};
use scx_num::budget::Stopped;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use super::ends::{kept, taken};
use super::walls::{self, SweepFaces, reach, renamed};
use crate::Made;
use crate::block::block;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Stop, frames};
use crate::revolve::Wall;

/// A cut corner: the joint, the arriving and the leaving unit tangents.
#[derive(Debug, Clone, Copy)]
struct Mitre {
    at: Point3,
    from: UnitVec3,
    to: UnitVec3,
}

impl Mitre {
    /// SolidCraft's `mitre_of`: the unit normal of the plane halving the corner (along the
    /// leaving run), the corner's unit axis `from x to`, the binormal `normal x axis` and
    /// `cos(angle / 2)`.
    fn frame(&self) -> Result<(Vec3, Vec3, Vec3, f64), MakeError> {
        let (t1, t2) = (self.from.as_vec(), self.to.as_vec());
        let normal = (t1 + t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        let axis = t1
            .cross(t2)
            .normalized()
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?
            .as_vec();
        // SolidCraft's floor on the half turn's cosine
        Ok((normal, axis, normal.cross(axis), t1.dot(normal).max(1e-6)))
    }
}

/// Where `path` is cut: by piece, the corner before it when that corner is cut; and the
/// closing corner of a closed path when it is cut.
struct Cuts {
    before: Vec<Option<Mitre>>,
    closing: Option<Mitre>,
    closed: bool,
}

/// A piece's start and end.
fn ends(p: &Piece) -> (Point3, Point3) {
    match *p {
        Piece::Line { from, to } => (from, to),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let rise = match *p {
                Piece::Helix { rise, .. } => axis.as_vec() * (rise * angle),
                _ => Vec3::ZERO,
            };
            let end = centre + Rotation::about(axis, angle).apply(start - centre) + rise;
            (start, end)
        }
    }
}

fn cuts(path: &Path, res: Resolution) -> Option<Cuts> {
    let joints: Vec<(Piece, Option<crate::frames::Corner>)> =
        path.joints().map(|(p, _, c)| (*p, c.copied())).collect();
    if joints.iter().any(|(p, _)| matches!(p, Piece::Helix { .. })) {
        // the walls refuse a helix piece first (`Unsupported::HelixPiece`)
        return None;
    }
    let is_arc = |i: usize| matches!(joints.get(i), Some((Piece::Arc { .. }, _)));
    let before: Vec<Option<Mitre>> = joints
        .iter()
        .enumerate()
        .map(|(i, (_, c))| {
            c.filter(|_| i > 0 && (is_arc(i - 1) || is_arc(i)))
                .map(|c| Mitre {
                    at: c.at,
                    from: c.from,
                    to: c.to,
                })
        })
        .collect();
    let closed = path.is_closed(res);
    let n = joints.len();
    // the closing corner as the walls read it: the tangents at the end and the start apart
    // by more than the G1 rule
    let closing = match (joints.first(), joints.last()) {
        (Some((first, _)), Some((last, _))) if closed && (is_arc(0) || is_arc(n - 1)) => {
            let (t_start, t_end) = (first.tangents()?.0, last.tangents()?.1);
            ((t_end.as_vec() - t_start.as_vec()).length() > G1_TANGENTS).then(|| Mitre {
                at: ends(first).0,
                from: t_end,
                to: t_start,
            })
        }
        _ => None,
    };
    (before.iter().any(Option::is_some) || closing.is_some()).then_some(Cuts {
        before,
        closing,
        closed,
    })
}

/// Whether the plain sweep along `path` goes this way: a corner next to an arc piece, decided
/// from the path alone.
pub(super) fn takes(path: &Path, res: Resolution) -> bool {
    cuts(path, res).is_some()
}

/// The section: the profile's outer loop placed at `origin` with axes `x`, `y`.
#[derive(Clone, Copy)]
struct Section<'a> {
    outer: &'a [Segment],
    origin: Point3,
    x: Vec3,
    y: Vec3,
    zone: f64,
}

impl Section<'_> {
    /// How far the section reaches from `from` along `d` (SolidCraft's `reach_along`):
    /// exactly for lines, arcs and circles ([`reach`]).
    fn reach(&self, from: Point3, d: Vec3) -> f64 {
        (self.origin - from).dot(d) + reach(self.outer, (self.x.dot(d), self.y.dot(d)), self.zone)
    }

    /// How far a run goes on straight past the cut corner `m` (SolidCraft's
    /// `corner_mitre_lead`): `behind / cos(angle / 2)` takes the section's point farthest
    /// short of the mitre plane to it, with SolidCraft's margin, a tenth more and a
    /// thousandth of the section's span in the corner's frame, and the zone (SolidCraft's
    /// 1e-6 mm) so the run's cap lies clear past the plane.
    fn lead(&self, m: &Mitre, exit: bool) -> Result<f64, MakeError> {
        let (normal, axis, binormal, cos_half) = m.frame()?;
        let cut = if exit { normal } else { -normal };
        let behind = self.reach(m.at, -cut).max(0.0);
        let ahead = self.reach(m.at, cut).max(0.0);
        let u_span = (self.reach(m.at, axis) + self.reach(m.at, -axis)).max(0.0);
        let v_span = (self.reach(m.at, binormal) + self.reach(m.at, -binormal)).max(0.0);
        let span = (ahead + behind).max(u_span).max(v_span);
        Ok((behind / cos_half) * 1.1 + span * 1e-3 + self.zone)
    }

    /// What the mitre at `m` cuts from a run (SolidCraft's `mitre_cutter`): a box on the
    /// `cut` side of the mitre plane (`cut` the plane's normal for the arriving run, its
    /// opposite for the leaving one), fitted in the frame `(cut, axis, cut x axis)` round
    /// the section swept along `dir` over the `lead` and back across to the plane. Next to
    /// an arc piece (`arc`: its centre, axis and angle) the box is padded by how far turning
    /// the section about the arc's axis over the stretch back to the plane moves it along
    /// each of the box's axes (#23185: an arc bending along the corner's axis). The pads
    /// are SolidCraft's: a twentieth of each span, the stretch's tenth more turn, and
    /// 1e-3 mm.
    #[allow(clippy::many_single_char_names)]
    fn cutter(
        &self,
        m: &Mitre,
        exit: bool,
        dir: Vec3,
        lead: f64,
        arc: Option<(Point3, UnitVec3, f64)>,
        cx: &mut Cx<'_>,
    ) -> Result<Brep, MakeError> {
        let (normal, axis, _, _) = m.frame()?;
        let at = m.at;
        let n = if exit { normal } else { -normal };
        let u = axis;
        let v = n.cross(u);
        let cos_half = dir.dot(n).max(1e-6);
        let ahead = self.reach(at, n).max(0.0);
        let back = ahead / cos_half;
        let u_min = -self.reach(at, -u);
        let u_max = self.reach(at, u);
        let dv = dir.dot(v);
        let s_v_min = (-back * dv).min(lead * dv);
        let s_v_max = (-back * dv).max(lead * dv);
        let v_min = -self.reach(at, -v) + s_v_min;
        let v_max = self.reach(at, v) + s_v_max;
        let n_max = ahead + lead * cos_half;
        let (pad_u, pad_v, pad_n) = match arc {
            Some((centre, k, angle)) if back > 0.0 => {
                let radius = at.distance(centre);
                let k = k.as_vec();
                if radius > 0.0 {
                    let theta = ((back / radius) * 1.1).min(angle.abs());
                    let one_minus_cos = if theta >= core::f64::consts::PI {
                        2.0
                    } else {
                        1.0 - scx_num::fmath::cos(theta)
                    };
                    let sin_bound = if theta >= core::f64::consts::FRAC_PI_2 {
                        1.0
                    } else {
                        scx_num::fmath::sin(theta)
                    };
                    let tiny = |w: Vec3| w.length() <= 1e-12;
                    let disp = |w: Vec3| {
                        let w_perp = w - k * w.dot(k);
                        let w_cross = w.cross(k);
                        let r_w = if tiny(w_perp) {
                            0.0
                        } else {
                            self.reach(centre, w_perp)
                                .abs()
                                .max(self.reach(centre, -w_perp).abs())
                        };
                        let c_w = if tiny(w_cross) {
                            0.0
                        } else {
                            self.reach(at, w_cross)
                                .abs()
                                .max(self.reach(at, -w_cross).abs())
                        };
                        one_minus_cos * r_w + sin_bound * c_w
                    };
                    (disp(u), disp(v), disp(n))
                } else {
                    (0.0, 0.0, 0.0)
                }
            }
            _ => (0.0, 0.0, 0.0),
        };
        let pad_u = 0.05 * (u_max - u_min).max(0.0) + pad_u + 1e-3;
        let pad_v = 0.05 * (v_max - v_min).max(0.0) + 0.05 * (lead + back) + pad_v + 1e-3;
        let pad_n = 0.05 * n_max.max(0.0) + pad_n + 1e-3;
        let (u0, u1) = (u_min - pad_u, u_max + pad_u);
        let (v0, v1) = (v_min - pad_v, v_max + pad_v);
        let depth = n_max + pad_n;
        let frame =
            Frame::new(at + u * u0 + v * v0, n, u).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let size = [
            Length::from_mm(u1 - u0),
            Length::from_mm(v1 - v0),
            Length::from_mm(depth),
        ];
        Ok(block(&frame, size, cx)?.body)
    }
}

/// One run: its given pieces in order, the corner it leaves and the one it arrives at.
struct Run {
    pieces: Vec<usize>,
    entry: Option<Mitre>,
    exit: Option<Mitre>,
}

fn runs(c: &Cuts) -> Vec<Run> {
    let n = c.before.len();
    let starts: Vec<usize> = (0..n)
        .filter(|&i| c.before.get(i).is_some_and(Option::is_some))
        .collect();
    let at = |i: usize| c.before.get(i).copied().flatten();
    let mut out = Vec::new();
    if c.closed && c.closing.is_none() {
        // runs from cut to cut, the last one on through the start
        for (k, &s) in starts.iter().enumerate() {
            let e = starts
                .get(k + 1)
                .copied()
                .unwrap_or_else(|| starts.first().copied().unwrap_or(0) + n);
            out.push(Run {
                pieces: (s..e).map(|i| i % n).collect(),
                entry: at(s),
                exit: at(e % n),
            });
        }
        return out;
    }
    let mut bounds = vec![0];
    bounds.extend(starts.iter().copied().filter(|&s| s > 0));
    bounds.push(n);
    for w in bounds.windows(2) {
        let &[s, e] = w else { continue };
        out.push(Run {
            pieces: (s..e).collect(),
            entry: if s == 0 { c.closing } else { at(s) },
            exit: if e == n { c.closing } else { at(e) },
        });
    }
    out
}

/// A cut run or a union of them: its body, its walls by given piece and its caps.
pub(super) struct Part {
    pub(super) body: Brep,
    pub(super) walls: Vec<PieceWalls>,
    pub(super) start: Option<FaceId>,
    pub(super) end: Option<FaceId>,
    /// Walls that may be buried in another part (a bend's side, module `bent`): `None`
    /// where the part has no face for the segment or a union buried it.
    pub(super) loose: Vec<LooseWalls>,
}

/// A path piece's index and its walls that may be buried, `[loop][segment]`.
pub(super) type LooseWalls = (usize, Vec<Vec<Option<Wall>>>);

/// `walls` with their faces taken by `map`, a face it loses `None`.
fn loosely(walls: Vec<LooseWalls>, map: &impl Fn(FaceId) -> Option<FaceId>) -> Vec<LooseWalls> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let loops = loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| w.and_then(|w| moved(w, map)))
                        .collect()
                })
                .collect();
            (piece, loops)
        })
        .collect()
}

/// A path piece's index and its walls, `[loop][segment]`.
pub(super) type PieceWalls = (usize, Vec<Vec<Wall>>);

/// `w` with its faces taken by `map`; `None` where one has gone.
fn moved(w: Wall, map: &impl Fn(FaceId) -> Option<FaceId>) -> Option<Wall> {
    Some(match w {
        Wall::OnAxis => Wall::OnAxis,
        Wall::Buried => Wall::Buried,
        Wall::Face(f) => Wall::Face(map(f)?),
        Wall::Split { before, after } => Wall::Split {
            before: map(before)?,
            after: map(after)?,
        },
    })
}

fn carried(
    walls: Vec<PieceWalls>,
    map: &impl Fn(FaceId) -> Option<FaceId>,
) -> Result<Vec<PieceWalls>, MakeError> {
    walls
        .into_iter()
        .map(|(piece, loops)| {
            let lost = || MakeError::Unsupported(Unsupported::CornerWallLost { piece });
            loops
                .into_iter()
                .map(|l| {
                    l.into_iter()
                        .map(|w| moved(w, map).ok_or_else(lost))
                        .collect::<Result<Vec<Wall>, MakeError>>()
                })
                .collect::<Result<Vec<_>, MakeError>>()
                .map(|l| (piece, l))
        })
        .collect()
}

fn joined(e: BooleanError) -> MakeError {
    match e {
        BooleanError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(Unsupported::CornerJoin(e)),
    }
}

/// The plain sweep of `profile`, placed in `plane`, along `path`, a path [`takes`] takes
/// (module docs).
pub(super) fn plain(
    profile: &Region,
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let Some(c) = cuts(path, res) else {
        return walls::build(profile, plane, path, doc);
    };
    let pieces: Vec<(Piece, f64)> = path.joints().map(|(p, f, _)| (*p, f)).collect();
    let n = pieces.len();
    // the stations at each piece's start (a corner's leaving side): the profile's place there
    let stops: Vec<Stop> = pieces.iter().map(|&(_, f)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let first = stations
        .first()
        .ok_or(MakeError::Defect(Defect::Interval))?;
    let offset = plane.origin().distance(first.at);
    let tilt = (plane.z().as_vec() - first.tangent.as_vec()).length();
    if !(offset <= zone && tilt <= G1_TANGENTS) {
        return Err(MakeError::Refused(Refusal::Placement { offset, tilt }));
    }
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let outer = profile.outer().segments();

    let mut parts = Vec::new();
    for run in runs(&c) {
        let Some(&s) = run.pieces.first() else {
            continue;
        };
        let given: Vec<Piece> = run
            .pieces
            .iter()
            .filter_map(|&i| pieces.get(i).map(|p| p.0))
            .collect();
        let (Some(head), Some(tail)) = (given.first(), given.last()) else {
            continue;
        };
        let st = stations.get(s).ok_or(MakeError::Defect(Defect::Interval))?;
        let (px, py) = (st.turn.apply(x), st.turn.apply(y));
        let t0 = head
            .tangents()
            .ok_or(MakeError::Defect(Defect::Interval))?
            .0;
        let t1 = tail
            .tangents()
            .ok_or(MakeError::Defect(Defect::Interval))?
            .1;
        let (a0, b1) = (ends(head).0, ends(tail).1);
        let core = path.alike(&given, res)?;
        // the section at the run's start (on its first given piece) and at its end
        let start = Section {
            outer,
            origin: a0,
            x: px,
            y: py,
            zone,
        };
        let end_turn = match run.exit {
            Some(_) => {
                frames(&core, &[Stop::At(1.0)])
                    .map_err(|e| MakeError::Defect(Defect::Station(e)))?
                    .first()
                    .ok_or(MakeError::Defect(Defect::Interval))?
                    .turn
            }
            None => Rotation::IDENTITY,
        };
        let end = Section {
            outer,
            origin: b1,
            x: end_turn.apply(px),
            y: end_turn.apply(py),
            zone,
        };
        let pre = run.entry.map_or(Ok(0.0), |m| start.lead(&m, false))?;
        let post = run.exit.map_or(Ok(0.0), |m| end.lead(&m, true))?;
        let mut route = Vec::with_capacity(given.len() + 2);
        let lead_in = usize::from(run.entry.is_some());
        if run.entry.is_some() {
            route.push(Piece::Line {
                from: a0 - t0.as_vec() * pre,
                to: a0,
            });
        }
        route.extend_from_slice(&given);
        if run.exit.is_some() {
            route.push(Piece::Line {
                from: b1,
                to: b1 + t1.as_vec() * post,
            });
        }
        let route = path.alike(&route, res)?;
        let frame = if s == 0 && run.entry.is_none() {
            *plane
        } else {
            Frame::new(a0 - t0.as_vec() * pre, t0.as_vec(), px)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?
        };
        let index = |k: usize| {
            k.checked_sub(lead_in)
                .and_then(|k| run.pieces.get(k).copied())
                .unwrap_or(s)
        };
        let made = walls::build(profile, &frame, &route, doc).map_err(|e| renamed(e, index))?;
        let walls: Vec<PieceWalls> = made
            .faces
            .walls
            .into_iter()
            .enumerate()
            .filter_map(|(k, w)| {
                let k = k.checked_sub(lead_in)?;
                run.pieces.get(k).map(|&i| (i, w))
            })
            .collect();
        let arc = |p: &Piece| match *p {
            Piece::Arc {
                centre,
                axis,
                angle,
                ..
            } => Some((centre, axis, angle)),
            Piece::Line { .. } | Piece::Helix { .. } => None,
        };
        let mut blocks = Vec::with_capacity(2);
        if let Some(m) = run.entry {
            blocks.push(start.cutter(&m, false, -t0.as_vec(), pre, arc(head), cx)?);
        }
        if let Some(m) = run.exit {
            blocks.push(end.cutter(&m, true, t1.as_vec(), post, arc(tail), cx)?);
        }
        let rest: Vec<&Brep> = blocks.iter().collect();
        let done = boolean_all(&made.body, &rest, BooleanOp::Subtract, cx).map_err(joined)?;
        let map = |f: FaceId| kept(&done.body, &done.changes, f);
        parts.push(Part {
            loose: Vec::new(),
            walls: carried(walls, &map)?,
            start: if run.entry.is_none() {
                made.faces.start.and_then(map)
            } else {
                None
            },
            end: if run.exit.is_none() {
                made.faces.end.and_then(map)
            } else {
                None
            },
            body: done.body,
        });
    }
    // neighbours first, in a balanced tree
    while parts.len() > 1 {
        let mut next = Vec::with_capacity(parts.len().div_ceil(2));
        let mut it = parts.into_iter();
        while let Some(a) = it.next() {
            match it.next() {
                Some(b) => next.push(unite(a, b, cx)?),
                None => next.push(a),
            }
        }
        parts = next;
    }
    let Some(whole) = parts.pop() else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let mut walls: Vec<Option<Vec<Vec<Wall>>>> = vec![None; n];
    for (i, w) in whole.walls {
        if let Some(slot) = walls.get_mut(i) {
            *slot = Some(w);
        }
    }
    let walls = walls
        .into_iter()
        .enumerate()
        .map(|(piece, w)| {
            w.ok_or(MakeError::Unsupported(Unsupported::CornerWallLost {
                piece,
            }))
        })
        .collect::<Result<Vec<_>, MakeError>>()?;
    Ok(Made {
        body: whole.body,
        faces: SweepFaces {
            start: whole.start,
            end: whole.end,
            walls,
            basis: None,
        },
    })
}

/// `a` and `b` united, their walls and caps carried.
pub(super) fn unite(a: Part, b: Part, cx: &mut Cx<'_>) -> Result<Part, MakeError> {
    let done = boolean(&a.body, &b.body, BooleanOp::Union, cx).map_err(joined)?;
    let (body, changes): (&Brep, &Changes) = (&done.body, &done.changes);
    let left = |f: FaceId| kept(body, changes, f);
    let right = |g: FaceId| taken(changes, g);
    let mut walls = carried(a.walls, &left)?;
    walls.extend(carried(b.walls, &right)?);
    let mut loose = loosely(a.loose, &left);
    loose.extend(loosely(b.loose, &right));
    Ok(Part {
        walls,
        loose,
        // the start cap is the first run's, the end cap the last's: one side holds each
        start: match a.start {
            Some(f) => left(f),
            None => b.start.and_then(right),
        },
        end: match b.end {
            Some(g) => right(g),
            None => a.end.and_then(left),
        },
        body: done.body,
    })
}
