// Written for solidcorex. Apache-2.0.
//! Where a move takes a corner (row `PF10145`): the place its new crossing is looked for from.
//!
//! Three faces moved along their normals keep a corner between them, and the corner runs along
//! a path as they go. Their new surfaces may cross at other places too: the flat end of a
//! thread's groove cuts the flank once a turn. The crossing nearest the *old* corner is then the
//! wrong one as soon as the move carries the corner past half way to the next turn (from a wall of
//! about 0.43 at pitch 1), and each such corner still lies on all its faces.
//!
//! **The path.** With `f_i(x)` the signed gap of `x` from face `i`'s new surface along that
//! surface's normal `n_i`, and `d_i` the face's move along it, the corner after the part `s` of
//! the move is where `f_i(x) = (s - 1) d_i`. It is followed from the old corner, `f_i = -d_i`, to
//! the new surfaces, `f_i = 0`, step by step. Only the new surfaces are read, so a face that must
//! run on past its end to the corner is read where it does.
//!
//! **Each step is proved** ([`proved`]). A crossing can lie on all three surfaces and be another
//! branch's, and the readings at both ends of a step may show no bend between them, so nothing
//! read at places tells the branch. With `x` the last place and `r` a room about it:
//!
//! 1. *One foot* ([`Side::kept`]). A foot `u` of `y` solves `H(u, y) = (y - S) . (S_u, S_v) = 0`.
//!    With `M` near the inverse of `-H_u` at `x`, `u + M H(u, y)` takes a box about the foot of
//!    `x` into itself and brings its points nearer each other, for every `y` within `r`: read from
//!    the surface's jet enclosed over the whole box, over which its first partials do not step.
//!    So each such `y` has one foot in the box, which moves with it without a jump, and there the
//!    gap's slope is the normal at that foot.
//! 2. *One corner.* With `c_i` near the columns of the inverse of the normals `n_i` at `x` and
//!    `t_i` how far normal `i` turns over its box, `y - sum c_i (f_i(y) - target_i)` brings points
//!    of the ball nearer each other by `q = |I - sum c_i n_i^T| + sum |c_i| t_i`, and takes the
//!    ball into itself where `|sum c_i (target_i - f_i(x))| + q r < r`. So for each part of the
//!    move between the step's ends the ball holds one corner of these feet, and the path runs
//!    through them without leaving it.
//! 3. *The same one.* The next place is solved for in `f64`, which proves nothing. The ball about
//!    it holds its corner within a radius that is read too, and the step holds only where that
//!    smaller ball lies in the ball before, and its feet in the boxes before: there each ball has
//!    one corner, so it is the path's. The last place has a ball of its own.
//!
//! Every box is rounded outward, and every sum and residual above is an interval's.
//!
//! **Joints** ([`Mend`]). A thread's flank is a net of arcs, and a net run on past its end continues
//! its end piece. In exact numbers their first partials pass each such knot without a step, but the
//! stored points and weights are rounded, so they step by some `1e-16` of their size, and `H` with
//! them. No contraction holds across that, however small the step. So the path is read on another
//! surface, whose first partials do not step at all: past each such knot `k`, away from the foot the
//! path starts at, it is the stored one less `j(v) (u - k)`, `j` the step along the knot's line. Its
//! points and partials are the stored surface's within bounds on that change ([`Side::jet_over`]).
//! The path is proved for this surface, whose corner at the end is within `|c|` times the change of
//! the stored surfaces' own. A knot where the change is more than rounding ([`MENDED`]) is a crease:
//! the surface is read no farther than there.
//!
//! A step that is not proved is halved; past [`LEAST`] of the move or [`MOST`] steps tried,
//! nothing is told.
//!
//! **What it decides.** Nothing but which of the crossings found is the corner, and only against the
//! one nearest the old corner: where that one is the nearest to the place the moves point to as
//! well, taking the faces as flat, no path is read. A crossing is within the tolerance of its three
//! surfaces, so within `sqrt(3) |c| tol` of the corner they share, `|c|` the inverse's Frobenius norm. The crossings that near the place are kept, where
//! every other is farther by that much again; else, and wherever the path is not read (a face
//! whose move the caller does not give, normals with a triple product under [`SQUARE`], a step not
//! proved, a surface that ends first), the old corner decides as it does without it.
//!
//! The pin takes the crossing nearest the old corner (`trim_extended_edge_ends`), and has this
//! rule for the corners of a rounded thread alone (`thread_land_end_on_original_turn`: "use this
//! end instead of a root on another turn").

use std::collections::BTreeMap;

use scx_brep::{FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::patch::Jet;
use scx_surface::{Surface, SurfaceError};

use super::{SIDES, SQUARE, Work, absent};
use crate::error::LocalError;

/// The most steps of a path that are tried. A bend a tenth of the path long takes about 70.
const MOST: u32 = 256;
/// The least part of the move a step is halved to.
const LEAST: f64 = 1.0 / 1024.0;
/// How much wider than the foot's own way the box is that is to hold it.
const WIDE: f64 = 2.0;
/// The room about a place, in lengths of the step's own solve.
const ROOM: f64 = 1.25;
/// How much longer than a step that held the next one is tried.
const GROW: f64 = 1.25;
/// The most a surface is changed to take its joints' steps out, in tolerances.
const MENDED: f64 = 1.0e-3;
/// The most joints that are taken out each way from the foot: with [`MENDED`] shared evenly among
/// those of the four ways, a joint of rounded arcs stays some 30 times under its part.
const JOINTS: u8 = 32;
/// The most solves that close a step, or find a foot. Each squares the last one's error.
const SOLVES: u32 = 12;

/// How the faces move, as the caller gives it, and the places read from it.
#[derive(Default)]
pub(crate) struct Moves {
    /// Each moved face's distance along its old surface's natural normal; a face not named
    /// here stays. Empty where the caller knows none: no place is read.
    pub(crate) along: BTreeMap<FaceId, f64>,
    places: BTreeMap<(VertexId, [FaceId; 3]), Option<Place>>,
    /// Where the moves point each corner, read once.
    pointed: BTreeMap<(VertexId, [FaceId; 3]), Option<Point3>>,
}

impl Moves {
    /// The moves `along`, no place read yet.
    pub(crate) const fn new(along: BTreeMap<FaceId, f64>) -> Self {
        Self {
            along,
            places: BTreeMap::new(),
            pointed: BTreeMap::new(),
        }
    }
}

/// Where three moved faces take their corner.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    pub(super) at: Point3,
    /// How far a crossing of the three may stand from it.
    pub(super) off: f64,
}

impl Place {
    /// Which of the crossings `far` from the place are the corner: those within reach of it, where
    /// every other is farther than the nearest by the reach again. `None` where that is not told.
    pub(super) fn tells(&self, far: &[f64]) -> Option<Vec<bool>> {
        let near = far.iter().copied().fold(f64::INFINITY, f64::min);
        let kept: Vec<bool> = far.iter().map(|&d| d <= self.off).collect();
        let clear = far
            .iter()
            .zip(&kept)
            .all(|(&d, &kept)| kept || d > near + self.off);
        (kept.contains(&true) && clear).then_some(kept)
    }
}

/// One face of the corner: its new surface, its move along that surface's normal and the foot
/// followed on it.
struct Side {
    surface: Surface,
    move_by: f64,
    uv: Point2,
    /// The net's own joints taken out, where it has any.
    mend: Mend,
}

/// A face at a place: the signed gap from its new surface and the normal there.
#[derive(Clone, Copy)]
struct Stand {
    gap: f64,
    normal: Vec3,
}

/// What is proved of a face's feet for all places in a ball.
struct Kept {
    /// Half the box of parameters that holds them.
    half: [f64; 2],
    /// Half the box that holds the foot of the ball's middle.
    rest: [f64; 2],
    /// The signed gap at that foot.
    gap: Ivl,
    /// The most the normal over the box is from the one at the place.
    turn: f64,
}

/// Every number within `r` of 0.
fn within(r: f64) -> Ivl {
    Ivl::new(-r, r)
}

/// The most a vector enclosed in `v` is long.
fn most(v: Vec3<Ivl>) -> f64 {
    norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()])
}

fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

fn apart(a: Vec3, b: Vec3) -> Vec3<Ivl> {
    let [x, y, z] = [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(a, b)| Ivl::difference(a, b));
    Vec3::new(x, y, z)
}

/// The rectangle `half` about `at`, rounded outward.
fn about(at: Point2, half: [f64; 2]) -> Option<Extent2d> {
    let [u, v] = [(at.x, half[0]), (at.y, half[1])].map(|(q, h)| Ivl::from(q) + within(h));
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The change that takes the steps out of a net's joints (module docs).
#[derive(Default)]
struct Mend {
    /// The part of the net it is made on, no joint stepping inside it; `None` for a surface left as
    /// it is.
    on: Option<Extent2d>,
    /// The most the point and the partials change there: `S`, `S_u`, `S_v`, `S_uu`, `S_uv`, `S_vv`.
    change: [f64; 6],
}

/// An inner knot of a net as often repeated as the degree, or more: the knot, the ones before and
/// after it, and its own row of points.
struct Joint {
    at: f64,
    last: f64,
    next: f64,
    own: usize,
    /// It is repeated more often: the surface itself is cut there.
    cut: bool,
}

/// Sums over the joints of one direction, each times the most its step is along its line, with the
/// line's first and second derivative of it; then the same times the way on to the end of the part.
#[derive(Clone, Copy)]
struct Steps {
    count: Ivl,
    ways: Ivl,
    step: [Ivl; 3],
    grown: [Ivl; 3],
}

impl Mend {
    /// The change of `n` about the foot `from`, no point by more than `room`.
    ///
    /// Along one direction the steps are taken out one by one, each change linear past its knot and
    /// so without a step at the others. With joints in both, the second direction's are those of the
    /// surface already changed: what the first one's change adds to them is linear past each of its
    /// knots by the step of `j'`, so the two together step nowhere, and that part is bounded by twice
    /// `j'`.
    ///
    /// # Errors
    ///
    /// Where `budget` runs out or `stop` is set.
    fn of(
        n: &NurbsSurface<3>,
        from: Point2,
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        let zero = Ivl::from(0.0);
        let mut sums = [Steps {
            count: zero,
            ways: zero,
            step: [zero; 3],
            grown: [zero; 3],
        }; 2];
        charge(
            n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len(),
            budget,
            stop,
        )?;
        let (along_u, rate_u) = joints_of(n, ParamAxis::U);
        let (along_v, rate_v) = joints_of(n, ParamAxis::V);
        if along_u.is_empty() && along_v.is_empty() {
            return Ok(Self::default());
        }
        let each = room / (4.0 * f64::from(JOINTS));
        let mut on = [[0.0; 2]; 2];
        let ways = [
            (ParamAxis::U, along_u, rate_v, from.x),
            (ParamAxis::V, along_v, rate_u, from.y),
        ];
        for ((axis, joints, rate, foot), (on, sum)) in
            ways.into_iter().zip(on.iter_mut().zip(&mut sums))
        {
            let across = match axis {
                ParamAxis::U => n.points().ncols(),
                ParamAxis::V => n.points().nrows(),
            };
            let (start, end) = n.knot_vector(axis).ends();
            let (left, right) = joints.split_at(joints.partition_point(|j| j.at < foot));
            let left: Vec<&Joint> = left.iter().rev().collect();
            let ways = [(left, start), (right.iter().collect(), end)];
            for (out, (joints, last)) in on.iter_mut().zip(ways) {
                // the part's end this way
                let mut to = joints.get(usize::from(JOINTS)).map_or(last, |j| j.at);
                let mut kept = Vec::new();
                for j in joints.iter().take(usize::from(JOINTS)) {
                    charge(3 * across, budget, stop)?;
                    let steps = step_across(n, axis, j, rate);
                    let way = Ivl::from(Ivl::difference(to, j.at).mag());
                    match steps {
                        Some(s) if (s[0] * way).hi <= each => kept.push((j.at, s)),
                        _ => {
                            to = j.at;
                            break;
                        }
                    }
                }
                *out = to;
                for (at, steps) in kept {
                    let way = Ivl::from(Ivl::difference(to, at).mag());
                    sum.count = sum.count + Ivl::from(1.0);
                    sum.ways = sum.ways + way;
                    for ((step, grown), s) in sum.step.iter_mut().zip(&mut sum.grown).zip(steps) {
                        *step = *step + s;
                        *grown = *grown + s * way;
                    }
                }
            }
        }
        let [u, v] = sums;
        let two = Ivl::from(2.0);
        let change = [
            u.grown[0] + v.grown[0] + two * u.grown[1] * v.ways,
            u.step[0] + v.grown[1] + two * u.step[1] * v.ways,
            v.step[0] + u.grown[1] + two * u.grown[1] * v.count,
            v.grown[2],
            u.step[1] + v.step[1] + two * u.step[1] * v.count,
            u.grown[2],
        ]
        .map(|x| x.hi);
        let [[u0, u1], [v0, v1]] = on;
        // too large a change proves nothing
        let change = if change[0] <= room {
            change
        } else {
            [f64::INFINITY; 6]
        };
        Ok(Self {
            on: Extent2d::from_bounds(u0, v0, u1, v1),
            change,
        })
    }

    /// The jet of the changed surface over the box `uv`, `over` the stored one's; `None` where the
    /// box runs out of the part it is made on.
    fn read(&self, uv: Extent2d, over: &Jet) -> Option<Jet> {
        let inside = self.on.is_none_or(|on| {
            on.min().x <= uv.min().x
                && on.min().y <= uv.min().y
                && uv.max().x <= on.max().x
                && uv.max().y <= on.max().y
        });
        let [p, u, v, uu, uv, vv] = self.change.map(|r| {
            let r = within(r);
            Vec3::new(r, r, r)
        });
        inside.then(|| Jet {
            p: over.p + p,
            su: over.su + u,
            sv: over.sv + v,
            suu: over.suu + uu,
            suv: over.suv + uv,
            svv: over.svv + vv,
        })
    }
}

/// The most `j`, the step of the partial along `axis` over the line of `joint`, and its first two
/// derivatives along the line are, `rate` the line's degree over its shortest span. `None` where a
/// row is missing or a weight is not positive.
///
/// With `A = w (S - m)` the homogeneous points from a place `m` of the line, `j = (dA - (S - m) dw)
/// / w`, `dA` and `dw` the steps of their partials: combinations of the differences of the rows
/// beside the line's own, by the line's functions. A common factor `l` of the own row, `dA = l A`
/// and `dw = l w`, falls out of `j` (the joint of two arcs) and is left out of both first. A
/// function whose points are within `r` has a derivative within `2 rate r`.
fn step_across(n: &NurbsSurface<3>, axis: ParamAxis, joint: &Joint, rate: f64) -> Option<[Ivl; 3]> {
    let at = |row: usize, k: usize| match axis {
        ParamAxis::U => (row, k),
        ParamAxis::V => (k, row),
    };
    let (across, degree) = match axis {
        ParamAxis::U => (n.points().ncols(), n.degree(axis)),
        ParamAxis::V => (n.points().nrows(), n.degree(axis)),
    };
    if joint.cut {
        return None;
    }
    let p = Ivl::from(f64::from(u32::try_from(degree).ok()?));
    let (before, after) = (
        Expansion::difference(joint.at, joint.last),
        Expansion::difference(joint.next, joint.at),
    );
    let (below, above) = (p / before.enclosure(), p / after.enclosure());
    let (i, k) = at(joint.own, 0);
    let middle = Vec3::from(*n.points().get(i, k)?);
    let read = |row: usize, k: usize| -> Option<(Vec3<Ivl>, Ivl)> {
        let (i, k) = at(row, k);
        let w = Ivl::from(n.weights().map_or(Some(1.0), |w| w.get(i, k).copied())?);
        Some((apart(Vec3::from(*n.points().get(i, k)?), middle) * w, w))
    };
    // Without weights the step is read exactly, so a joint without one is known to have none.
    let plain = |k: usize| -> Option<Vec3<Ivl>> {
        let point = |row: usize| {
            let (i, k) = at(row, k);
            Some(Vec3::from(*n.points().get(i, k)?))
        };
        let (a, b, c) = (
            point(joint.own.checked_sub(1)?)?,
            point(joint.own)?,
            point(joint.own + 1)?,
        );
        let one = |a: f64, b: f64, c: f64| {
            let past = Expansion::difference(c, b).mul(&before);
            let own = Expansion::difference(b, a).mul(&after);
            past.sub(&own).enclosure()
        };
        let step = Vec3::new(one(a.x, b.x, c.x), one(a.y, b.y, c.y), one(a.z, b.z, c.z));
        Some(step * (p / (before.enclosure() * after.enclosure())))
    };
    let steps = |k: usize| -> Option<(Vec3<Ivl>, Ivl)> {
        if n.weights().is_none() {
            return Some((plain(k)?, Ivl::from(0.0)));
        }
        let (p, wp) = read(joint.own.checked_sub(1)?, k)?;
        let ((q, wq), (s, ws)) = (read(joint.own, k)?, read(joint.own + 1, k)?);
        Some((
            (s - q) * above - (q - p) * below,
            (ws - wq) * above - (wq - wp) * below,
        ))
    };
    let rational = n.weights().is_some();
    // any number will do for the factor, the same all along the line
    let factor = if rational {
        Ivl::from(steps(0)?.1.mid() / read(joint.own, 0)?.1.mid())
    } else {
        Ivl::from(0.0)
    };
    let (mut points, mut weights, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut weight = read(joint.own, 0)?.1;
    for k in 0..across {
        let ((d, dw), (q, w)) = (steps(k)?, read(joint.own, k)?);
        points = points.max(most(d - q * factor));
        if rational {
            weights = weights.max((dw - w * factor).mag());
        }
        reach = reach.max(most(q));
        weight = weight.hull(w);
    }
    if !(weight.is_positive() && points.is_finite() && weights.is_finite()) {
        return None;
    }
    let two = Ivl::from(2.0);
    let (k, least) = (two * Ivl::from(rate), Ivl::from(weight.lo));
    // the weights' derivatives, and those of `s = S - m`: `s w = A`
    let (w1, w2) = if rational {
        (k * Ivl::from(weight.hi), k * k * Ivl::from(weight.hi))
    } else {
        (Ivl::from(0.0), Ivl::from(0.0))
    };
    let a = Ivl::from(reach);
    let s = a / least;
    let s1 = (k * a + s * w1) / least;
    let s2 = (k * k * a + two * s1 * w1 + s * w2) / least;
    let (r, d) = (Ivl::from(points), Ivl::from(weights));
    let j = (r + s * d) / least;
    let j1 = (k * r + s1 * d + s * k * d + j * w1) / least;
    let j2 =
        (k * k * r + s2 * d + two * s1 * k * d + s * k * k * d + two * j1 * w1 + j * w2) / least;
    let j = [j, j1, j2].map(|x| Ivl::from(x.hi));
    j.iter().all(|x| x.is_finite()).then_some(j)
}

/// Work of `units`, and whether to stop.
fn charge(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), SurfaceError> {
    if stop.is_set() {
        return Err(SurfaceError::Stopped);
    }
    budget.charge(units as u64).map_err(SurfaceError::Exhausted)
}

/// The inner knots of `n` along `axis` that are as often repeated as the degree, in order, and the
/// degree over the shortest span. None of a closed net: its lines are met again past its period.
fn joints_of(n: &NurbsSurface<3>, axis: ParamAxis) -> (Vec<Joint>, f64) {
    let mut found = Vec::new();
    let (knots, degree) = (n.knots(axis), n.degree(axis));
    let (_, end) = n.knot_vector(axis).ends();
    let mut shortest = f64::INFINITY;
    let mut own = degree;
    while let (Some(&from), Some(&at)) = (knots.get(own), knots.get(own + 1)) {
        if from >= end {
            break;
        }
        let times = knots.iter().skip(own + 1).take_while(|&&k| k == at).count();
        shortest = shortest.min(Ivl::difference(at, from).lo);
        if at < end
            && times >= degree
            && let Some(&next) = knots.get(own + 1 + times)
        {
            found.push(Joint {
                at,
                last: from,
                next,
                own,
                cut: times > degree,
            });
        }
        own += times;
    }
    if n.period(axis).is_some() {
        found.clear();
    }
    let p = Ivl::from(f64::from(u32::try_from(degree).unwrap_or(u32::MAX)));
    (found, (p / Ivl::from(shortest)).hi)
}

impl Side {
    /// The side of a face on `surface`, a net changed by no more than `room` at its joints.
    ///
    /// # Errors
    ///
    /// Where `budget` runs out or `stop` is set, reading the net.
    fn new(
        surface: Surface,
        (move_by, uv): (f64, Point2),
        room: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SurfaceError> {
        // a surface that is its net exactly is read as that net, joints and all
        let surface = match &surface {
            Surface::Procedural(p) => match p.exact_shared_net() {
                Some(net) => Surface::Nurbs(net.clone()),
                None => surface,
            },
            _ => surface,
        };
        let mend = match &surface {
            Surface::Nurbs(n) => Mend::of(n, uv, room, budget, stop)?,
            _ => Mend::default(),
        };
        Ok(Self {
            surface,
            move_by,
            uv,
            mend,
        })
    }

    /// The jet over the box `uv` of the surface the path is read on (module docs, joints). `None`
    /// where it is not enclosed, and past the part of a net its joints are taken out of.
    fn jet_over(&self, uv: Extent2d) -> Option<Jet> {
        let s = &self.surface;
        let over = match s {
            Surface::Procedural(p) => s.swept_jet_over(uv).or_else(|| p.defining_jet_over(uv)),
            _ => s.jet_over(uv),
        }?;
        self.mend.read(uv, &over)
    }

    /// Whether the first partials are known to go over the box `uv` without a step: a crease, or a
    /// joint its parameters pass at another speed, makes the foot's equation jump. The end of an
    /// open range is no step: the end piece goes on past it.
    fn runs_smooth(&self, uv: Extent2d) -> bool {
        let domain = self.surface.domain();
        let axes = [
            (ParamAxis::U, domain.u, uv.x_interval()),
            (ParamAxis::V, domain.v, uv.y_interval()),
        ];
        let end = |range: ParamDomain, at: f64| matches!(range, ParamDomain::Bounded(e) if at <= e.min() || at >= e.max());
        match &self.surface {
            // the box lies in the part the joints are taken out of (`jet_over`)
            Surface::Nurbs(n) => axes.into_iter().all(|(axis, range, over)| {
                n.period(axis).is_none()
                    || n.knot_lines(axis, over.min(), over.max())
                        .is_some_and(|mut lines| {
                            lines.all(|k| k.times < n.degree(axis) || end(range, k.at))
                        })
            }),
            Surface::Procedural(p) => {
                let steps = p.smoothness(uv).below(1);
                // no line is of the least order, which stands for lines that could not be told
                steps.inside(Ivl::whole(), Ivl::whole()) != Some(i32::MIN)
                    && axes.into_iter().all(|(axis, range, _)| {
                        let mut lines = steps.lines(axis).iter();
                        lines.all(|&(at, _)| end(range, at))
                    })
            }
            _ => true,
        }
    }

    /// The face at `x`, its foot found from the last one; `None` where the surface ends or
    /// folds before it.
    fn stand(&mut self, x: Point3, still: f64) -> Option<Stand> {
        let domain = self.surface.domain();
        for _ in 0..SOLVES {
            let j = self.surface.jet::<2>(self.uv, SIDES);
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let to = x - j.get(0, 0)?.to_point();
            let (e, f, g) = (
                su.dot(su) - to.dot(j.get(2, 0)?),
                su.dot(sv) - to.dot(j.get(1, 1)?),
                sv.dot(sv) - to.dot(j.get(0, 2)?),
            );
            let (a, b) = (to.dot(su), to.dot(sv));
            let det = e * g - f * f;
            if !(e > 0.0 && det > 0.0) {
                return None;
            }
            let (du, dv) = ((a * g - b * f) / det, (b * e - a * f) / det);
            self.uv = Point2::new(self.uv.x + du, self.uv.y + dv);
            if !(domain.u.holds(self.uv.x) && domain.v.holds(self.uv.y)) {
                return None;
            }
            if (su * du + sv * dv).length() <= still {
                let normal = self.surface.normal(self.uv, SIDES)?.as_vec();
                let gap = (x - self.surface.point(self.uv)).dot(normal);
                return Some(Stand { gap, normal });
            }
        }
        None
    }

    /// That every place within `room` of `x`, whose foot is near `self.uv`, has one foot in a box
    /// about that one (module docs, 1), `normal` the normal there. `None` where it is not proved.
    fn kept(&self, x: Point3, normal: Vec3, room: f64) -> Option<Kept> {
        let j = self.surface.jet::<2>(self.uv, SIDES);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let to = x - j.get(0, 0)?.to_point();
        let (e, f, g) = (
            su.dot(su) - to.dot(j.get(2, 0)?),
            su.dot(sv) - to.dot(j.get(1, 1)?),
            sv.dot(sv) - to.dot(j.get(0, 2)?),
        );
        let det = e * g - f * f;
        if !(e > 0.0 && det > 0.0) {
            return None;
        }
        let rows = [[g / det, -f / det], [-f / det, e / det]];
        let place = exact(x.to_vec());
        // how far off zero the foot was left, and the foot's way over the ball
        let there = self.jet_over(about(self.uv, [0.0; 2])?)?;
        let to = place - there.p;
        let ends = [to.dot(there.su), to.dot(there.sv)];
        let late = rows.map(|r| (ends[0].times_point(r[0]) + ends[1].times_point(r[1])).mag());
        let mut half = [0.0; 2];
        for ((h, r), late) in half.iter_mut().zip(rows).zip(late) {
            *h = WIDE * (late + (su * r[0] + sv * r[1]).length() * room);
        }
        let uv = about(self.uv, half)?;
        if !self.runs_smooth(uv) {
            return None;
        }
        let over = self.jet_over(uv)?;
        let r = within(room);
        let off = place + Vec3::new(r, r, r) - over.p;
        let (e, f, g) = (
            over.su.dot(over.su) - off.dot(over.suu),
            over.su.dot(over.sv) - off.dot(over.suv),
            over.sv.dot(over.sv) - off.dot(over.svv),
        );
        // the part of the box that already holds the middle's own foot
        let mut part = 0.0_f64;
        for (((row, one), late), h) in rows
            .into_iter()
            .zip([[1.0, 0.0], [0.0, 1.0]])
            .zip(late)
            .zip(half)
        {
            let ([a, b], [one_u, one_v]) = (row.map(Ivl::from), one.map(Ivl::from));
            let along_u = Ivl::from((one_u - (a * e + b * f)).mag()) * Ivl::from(half[0]);
            let along_v = Ivl::from((one_v - (a * f + b * g)).mag()) * Ivl::from(half[1]);
            let along = along_u + along_v;
            let way = Ivl::from(most(over.su * a + over.sv * b)) * Ivl::from(room);
            // not `>=`: a NaN proves nothing
            let held = (Ivl::from(late) + way + along).hi < h;
            if !held {
                return None;
            }
            part = part.max((Ivl::from(late) / (Ivl::from(h) - along)).hi);
        }
        let rest = half.map(|h| (Ivl::from(part) * Ivl::from(h)).hi);
        let near = self.jet_over(about(self.uv, rest)?)?;
        // the surface's own normal may be the partials' cross product turned round
        let side = if su.cross(sv).dot(normal) < 0.0 {
            -1.0
        } else {
            1.0
        };
        let gap = (place - near.p).dot(near.su.cross(near.sv).unit()?);
        Some(Kept {
            half,
            rest,
            gap: gap.times_point(side),
            turn: turned(
                over.su.cross(over.sv) * Ivl::from(side),
                su / su.length(),
                normal,
            )?,
        })
    }
}

/// The most the unit vectors along those in `n` are from `normal`, `across` a unit vector square to
/// it but for rounding; `None` where they are not all within a right angle of it.
///
/// With `A` the three axes, the frame nearest to them is within `|A^T A - I|` of them. In that
/// frame the tangent of an angle is no less than its chord.
fn turned(n: Vec3<Ivl>, across: Vec3, normal: Vec3) -> Option<f64> {
    let axes = [across, normal.cross(across), normal].map(exact);
    let [a, b, c] = axes;
    let one = Ivl::from(1.0);
    let long = axes.map(|x| (x.dot(x) - one).mag());
    // each of these twice in the matrix
    let square = [a.dot(b), b.dot(c), c.dot(a)].map(|x| (x * Ivl::from(1.5)).mag());
    let lean = norm3_upper([norm3_upper(long), norm3_upper(square), 0.0]);
    let slack = Ivl::from(lean) * Ivl::from(most(n));
    let aside = norm3_upper([n.dot(a).mag(), n.dot(b).mag(), 0.0]);
    let up = Ivl::from(n.dot(c).lo) - slack;
    (up.lo > 0.0).then(|| ((Ivl::from(aside) + slack) / Ivl::from(up.lo) + Ivl::from(lean)).hi)
}

/// The columns of the inverse of three normals; `None` where they are nearly dependent.
fn inverse([a, b, c]: [Vec3; 3]) -> Option<[Vec3; 3]> {
    let det = a.dot(b.cross(c));
    (det.abs() > SQUARE).then(|| [b.cross(c), c.cross(a), a.cross(b)].map(|x| x / det))
}

/// A place of the path: the corner, its three sides there, the inverse of their normals.
struct Step {
    at: Point3,
    stands: [Stand; 3],
    columns: [Vec3; 3],
}

impl Step {
    fn new(sides: &mut [Side; 3], at: Point3, still: f64) -> Option<Self> {
        let [a, b, c] = sides;
        let stands = [
            a.stand(at, still)?,
            b.stand(at, still)?,
            c.stand(at, still)?,
        ];
        Some(Self {
            at,
            stands,
            columns: inverse(stands.map(|s| s.normal))?,
        })
    }

    /// The solve from here toward the corner once the part `done` of the moves is.
    fn toward(&self, moves: [f64; 3], done: f64) -> Vec3 {
        let mut dx = Vec3::ZERO;
        for ((stand, column), by) in self.stands.iter().zip(self.columns).zip(moves) {
            dx += column * ((done - 1.0) * by - stand.gap);
        }
        dx
    }
}

/// What is proved about a place for a part of the move: the ball about it, and the feet's boxes.
struct Proved {
    at: Point3,
    room: f64,
    feet: [Point2; 3],
    kept: [Kept; 3],
    /// How far from the place the corner at the part's start is.
    near: f64,
}

/// The step of the path about `here`, from where the part `from` of the moves is done to the part
/// `to` (module docs, 1 and 2), its corner that of the ball `last` (3). `None` where it is not proved.
fn proved(
    sides: &[Side; 3],
    here: &Step,
    (from, to): (f64, f64),
    tol: f64,
    last: Option<&Proved>,
) -> Option<Proved> {
    let [a, b, c] = sides;
    let (moves, feet) = ([a.move_by, b.move_by, c.move_by], [a.uv, b.uv, c.uv]);
    let far = (here.toward(moves, from).length()).max(here.toward(moves, to).length());
    let room = ROOM * far + tol;
    let [p, q, r] = here.stands.map(|s| s.normal);
    let kept = [
        a.kept(here.at, p, room)?,
        b.kept(here.at, q, room)?,
        c.kept(here.at, r, room)?,
    ];
    let columns = here.columns.map(exact);
    // the rows of `I - sum c_i n_i^T`
    let unit = [Vec3::X, Vec3::Y, Vec3::Z].map(exact);
    let mut lean = unit;
    for (column, normal) in columns.iter().zip([p, q, r]) {
        let n = exact(normal);
        for (row, by) in lean.iter_mut().zip([column.x, column.y, column.z]) {
            *row = *row - n * by;
        }
    }
    let mut pull = Ivl::from(norm3_upper(lean.map(most)));
    for (&column, k) in columns.iter().zip(&kept) {
        pull = pull + Ivl::from(most(column)) * Ivl::from(k.turn);
    }
    let off = |done: f64| {
        let left = Ivl::difference(done, 1.0);
        let o = Ivl::from(0.0);
        let mut dx = Vec3::new(o, o, o);
        for ((&column, k), by) in columns.iter().zip(&kept).zip(moves) {
            dx = dx + column * (left.times_point(by) - k.gap);
        }
        Ivl::from(most(dx))
    };
    let (start, end) = (off(from), off(to));
    let pulled = pull * Ivl::from(room);
    // not `>=`: a NaN proves nothing
    let held = (start + pulled).hi < room && (end + pulled).hi < room;
    if !held {
        return None;
    }
    let near = (start / (Ivl::from(1.0) - pull)).hi;
    if let Some(last) = last {
        let way = most(apart(here.at.to_vec(), last.at.to_vec()));
        let mut same = (Ivl::from(way) + Ivl::from(near)).hi < last.room;
        for (((k, was), foot), from) in kept.iter().zip(&last.kept).zip(feet).zip(last.feet) {
            let ways = [
                Ivl::difference(foot.x, from.x),
                Ivl::difference(foot.y, from.y),
            ];
            for ((d, rest), half) in ways.into_iter().zip(k.rest).zip(was.half) {
                same &= (Ivl::from(d.mag()) + Ivl::from(rest)).hi < half;
            }
        }
        if !same {
            return None;
        }
    }
    Some(Proved {
        at: here.at,
        room,
        feet,
        kept,
        near,
    })
}

/// The place where the part `to` of the moves is done, solved for from `here`.
fn next(sides: &mut [Side; 3], here: &Step, to: f64, still: f64) -> Option<Step> {
    let [a, b, c] = &*sides;
    let moves = [a.move_by, b.move_by, c.move_by];
    let mut x = here.at + here.toward(moves, to);
    for _ in 0..SOLVES {
        let step = Step::new(sides, x, still)?;
        let dx = step.toward(moves, to);
        if dx.length() <= still {
            return Some(step);
        }
        x += dx;
    }
    None
}

/// The corner of `sides` followed from `old`, and how far from it a crossing within `tol` of the
/// three surfaces may be; `None` where a step of the path is not proved.
///
/// # Errors
///
/// Where `budget` runs out or `stop` is set.
fn followed(
    sides: &mut [Side; 3],
    old: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Place>, SurfaceError> {
    let still = 1.0e-3 * tol;
    let knots = |s: &Side| match &s.surface {
        Surface::Nurbs(n) => n.knots(ParamAxis::U).len() + n.knots(ParamAxis::V).len(),
        _ => 1,
    };
    let units: usize = sides.iter().map(knots).sum();
    let Some(mut here) = Step::new(sides, old, still) else {
        return Ok(None);
    };
    let reach = |here: &Step| {
        let norm = here.columns.iter().map(|c| c.dot(*c)).sum::<f64>().sqrt();
        3.0_f64.sqrt() * norm.max(1.0) * tol
    };
    let mut last: Option<Proved> = None;
    let (mut done, mut step) = (0.0_f64, 1.0_f64);
    for _ in 0..MOST {
        charge(units, budget, stop)?;
        let to = (done + step).min(1.0);
        let ball = proved(sides, &here, (done, to), tol, last.as_ref())
            // the path starts at the old corner, which is within the tolerance of its faces
            .filter(|b| last.is_some() || b.near <= 2.0 * reach(&here));
        if done >= 1.0 {
            // the last place's own ball: no shorter part is left to try
            return Ok(ball.map(|b| Place {
                at: here.at,
                off: reach(&here) * (1.0 + MENDED) + b.near,
            }));
        }
        let feet = [sides[0].uv, sides[1].uv, sides[2].uv];
        if let Some(ball) = ball {
            if let Some(there) = next(sides, &here, to, still) {
                (here, done, last) = (there, to, Some(ball));
                step *= GROW;
                continue;
            }
            for (side, was) in sides.iter_mut().zip(feet) {
                side.uv = was;
            }
        }
        step *= 0.5;
        if step < LEAST {
            break;
        }
    }
    Ok(None)
}

impl Work<'_, '_> {
    /// Where the moves of `faces` point their corner `v`, at `old`: where it would go if the faces
    /// were flat. It decides nothing: where the crossing chosen without the path is the nearest to
    /// it too, the path is not asked for.
    ///
    /// # Errors
    ///
    /// Those of the feet of the old corner.
    pub(super) fn pointed_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        mut faces: [FaceId; 3],
    ) -> Result<Option<Point3>, LocalError> {
        faces.sort_unstable();
        if !faces.iter().any(|f| self.moves.along.contains_key(f)) {
            return Ok(None);
        }
        if let Some(&known) = self.moves.pointed.get(&(v, faces)) {
            return Ok(known);
        }
        let body = self.body;
        let (mut normals, mut moves) = (Vec::with_capacity(3), Vec::with_capacity(3));
        for f in faces {
            let s = body.face(f).ok_or_else(|| absent(f.into()))?.surface();
            let (uv, _) = self.foot(s, old)?;
            normals.extend(s.normal(uv, SIDES).map(UnitVec3::as_vec));
            moves.push(self.moves.along.get(&f).copied().unwrap_or(0.0));
        }
        let columns = <[Vec3; 3]>::try_from(normals).ok().and_then(inverse);
        let at = columns.map(|c| {
            let by = c.into_iter().zip(moves).map(|(c, by)| c * by);
            by.fold(old, |x, d| x + d)
        });
        self.moves.pointed.insert((v, faces), at);
        Ok(at)
    }

    /// Where the moves of `faces` take their corner `v`, at `old` (module docs); read once.
    ///
    /// # Errors
    ///
    /// Those of the feet of the old corner and of its images on the new surfaces.
    pub(super) fn moved_corner(
        &mut self,
        v: VertexId,
        old: Point3,
        mut faces: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        faces.sort_unstable();
        if !faces.iter().any(|f| self.moves.along.contains_key(f)) {
            return Ok(None);
        }
        if let Some(&known) = self.moves.places.get(&(v, faces)) {
            return Ok(known);
        }
        let place = self.read_corner(old, faces)?;
        self.moves.places.insert((v, faces), place);
        Ok(place)
    }

    fn read_corner(
        &mut self,
        old: Point3,
        [a, b, c]: [FaceId; 3],
    ) -> Result<Option<Place>, LocalError> {
        let (Some(a), Some(b), Some(c)) = (
            self.corner_side(a, old)?,
            self.corner_side(b, old)?,
            self.corner_side(c, old)?,
        ) else {
            return Ok(None);
        };
        Ok(followed(
            &mut [a, b, c],
            old,
            self.tol,
            self.budget,
            self.stop,
        )?)
    }

    /// Face `f` at its old corner `old`: its new surface, with the foot there of the corner's own
    /// image. `None` where the new surface does not hold that image, so is not the old one moved
    /// by the distance given.
    fn corner_side(&mut self, f: FaceId, old: Point3) -> Result<Option<Side>, LocalError> {
        let by = self.moves.along.get(&f).copied().unwrap_or(0.0);
        let was = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let was = was.surface().clone();
        let (uv, _) = self.foot(&was, old)?;
        let Some(n) = was.normal(uv, SIDES) else {
            return Ok(None);
        };
        let surface = self.surface_of(f)?.clone();
        let (uv, d) = self.foot(&surface, old + n.as_vec() * by)?;
        let Some(m) = surface.normal(uv, SIDES).filter(|_| d <= self.tol) else {
            return Ok(None);
        };
        // The place must be the old corner's own sheet, where the surface comes near itself.
        if m.as_vec().cross(n.as_vec()).length() > SQUARE {
            return Ok(None);
        }
        let move_by = if m.as_vec().dot(n.as_vec()) < 0.0 {
            -by
        } else {
            by
        };
        let room = MENDED * self.tol;
        let side = Side::new(surface, (move_by, uv), room, self.budget, self.stop)?;
        Ok(Some(side))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_surface::SurfaceError;

    use super::{MENDED, Mend, Place, Side, about, followed, inverse};

    const TOL: f64 = 1.0e-5;

    fn two(to: i32) -> f64 {
        scx_num::fmath::powi(2.0, to)
    }

    fn clamped(degree: usize, inner: &[f64], [from, to]: [f64; 2]) -> KnotVector {
        let ends = [from, to].map(|k| vec![k; degree + 1]);
        KnotVector::new(degree, [&ends[0], inner, &ends[1]].concat()).unwrap()
    }

    fn side(surface: Surface, move_by: f64, foot: [f64; 2]) -> Side {
        let foot = (move_by, Point2::new(foot[0], foot[1]));
        Side::new(
            surface,
            foot,
            MENDED * TOL,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn flat(at: Point3, normal: Vec3, across: Vec3) -> Surface {
        Surface::Plane(Plane::new(Frame::new(at, normal, across).unwrap()))
    }

    fn follow(sides: &mut [Side; 3], old: Point3) -> Option<Place> {
        followed(sides, old, TOL, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The part of `n` about the foot `(u, v)` its joints are taken out of, along `u`, and the change.
    fn mended(n: &NurbsSurface<3>, u: f64, v: f64) -> ([f64; 2], f64) {
        let foot = Point2::new(u, v);
        let mend = Mend::of(
            n,
            foot,
            MENDED * TOL,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let on = mend.on.unwrap();
        ([on.min().x, on.max().x], mend.change[0])
    }

    /// The graph `z = x + 32 x^3 (1 - x)^3` over `x` from -0.125 to 1.125, `y` from -1 to 1, as one
    /// piece, with a plane `y = 0` that stays and a plane that goes up from `z = 0` to `top`. At
    /// `x` 0 and 1 the graph's slope is 1 and its curvature 0; it rises to 1.0430 at 0.589, falls,
    /// and rises again from 0.86.
    fn graph(top: f64) -> [Side; 3] {
        let heights = [
            -0.213_989_257_812_5,
            0.488_728_841_145_833_3,
            -1.203_572_591_145_833_3,
            4.108_520_507_812_5,
            -0.786_905_924_479_166_6,
            1.322_062_174_479_166_7,
            1.036_010_742_187_5,
        ];
        let points = heights.iter().zip(0_u8..).flat_map(|(&z, i)| {
            let x = -0.125 + 1.25 * f64::from(i) / 6.0;
            [[x, -1.0, z], [x, 1.0, z]]
        });
        let net = Net::new(7, 2, points.collect()).unwrap();
        let [u, v] = [6, 1].map(|n| clamped(n, &[], [0.0, 1.0]));
        let graph = NurbsSurface::new(u, v, net, None).unwrap();
        [
            side(Surface::Nurbs(Arc::new(graph)), 0.0, [0.1, 0.5]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(
                flat(Point3::new(0.0, 0.0, top), Vec3::Z, Vec3::X),
                top,
                [0.0; 2],
            ),
        ]
    }

    /// The sheet `z = m max(x, 0)` of degree one over `x` and `y` from `-far` to `far`, moved by
    /// `deep` along its normal, with a plane `y = 0` that stays and a plane moved from `x = -0.25`
    /// to 0.25 (t2 1343B).
    fn bent(m: f64, far: f64, deep: f64) -> [Side; 3] {
        let rows = [(-far, 0.0), (0.0, 0.0), (far, m * far)];
        let points = rows.map(|(x, z)| [[x, -far, z], [x, far, z]]);
        let sheet = NurbsSurface::new(
            clamped(1, &[0.0], [-far, far]),
            clamped(1, &[], [-far, far]),
            Net::new(3, 2, points.concat()).unwrap(),
            None,
        );
        let wall = Point3::new(0.25, 0.0, 0.0);
        [
            side(Surface::Nurbs(Arc::new(sheet.unwrap())), deep, [-0.25, 0.0]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(flat(wall, Vec3::X, Vec3::Y), 0.5, [0.0; 2]),
        ]
    }

    /// Where the sheet bends by 2^-31, half way along, a corner 2^18 off it has no foot on either
    /// piece: the two gaps' planes are 1.2e-4 apart there. The bend is more than rounding, so
    /// nothing is told over it. The flat sheet with the same knots is followed.
    #[test]
    fn a_path_does_not_pass_a_crease_however_slight() {
        let deep = two(18);
        let old = Point3::new(-0.25, 0.0, -deep);
        assert!(follow(&mut bent(two(-31), two(20), deep), old).is_none());
        let place = follow(&mut bent(0.0, two(20), deep), old).unwrap();
        assert!(place.at.distance(Point3::new(0.25, 0.0, 0.0)) < 1.0e-8);
    }

    /// A bend of 2^-37 is 2.9e-11 at the end of a sheet 4 long, no more than rounding: the path is
    /// that of the flat sheet that near, whose corner is the bent one's as near.
    #[test]
    fn a_bend_no_more_than_rounding_is_followed_on_the_mended_sheet() {
        let old = Point3::new(-0.25, 0.0, -1.0);
        let place = follow(&mut bent(two(-37), 4.0, 1.0), old).unwrap();
        assert!(place.at.distance(Point3::new(0.25, 0.0, 0.0)) < 1.0e-8);
    }

    /// A curved sheet `z = x^3 / 9`, run on from `x` 1 to 3 by the net's own extension, whose points
    /// are rounded: the corner passes the joint as a plane goes from 0.9 to 2.
    #[test]
    fn a_path_passes_the_joint_of_a_run() {
        // the cubic's blossoms over 0.1 to 1
        let (a, b) = (0.1_f64, 1.0_f64);
        let rows = [[a, a, a], [a, a, b], [a, b, b], [b, b, b]].map(|[p, q, r]| {
            let (x, z) = ((p + q + r) / 3.0, p * q * r / 9.0);
            [[x, -1.0, z], [x, 1.0, z]]
        });
        let sheet = NurbsSurface::<3>::new(
            clamped(3, &[], [a, b]),
            clamped(1, &[], [-1.0, 1.0]),
            Net::new(4, 2, rows.concat()).unwrap(),
            None,
        );
        let to = Extent2d::from_bounds(a, -1.0, 3.0, 1.0).unwrap();
        let long = sheet.unwrap().extended(to).unwrap();
        let (on, change) = mended(&long, 0.9, 0.0);
        assert!(on == [a, 3.0] && change < 1.0e-13, "{on:?} {change}");
        let mut sides = [
            side(Surface::Nurbs(Arc::new(long)), 0.0, [0.9, 0.0]),
            side(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, [0.0; 2]),
            side(
                flat(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y),
                1.1,
                [0.0; 2],
            ),
        ];
        let place = follow(&mut sides, Point3::new(0.9, 0.0, 0.081)).unwrap();
        let want = Point3::new(2.0, 0.0, 8.0 / 9.0);
        assert!(place.at.distance(want) < 1.0e-7, "{:?}", place.at);
    }

    /// A width too small to change the place it is added to still widens the box.
    #[test]
    fn a_box_far_from_the_origin_holds_its_width() {
        let far = two(40);
        let b = about(Point2::new(far, -far), [1.0e-9; 2]).unwrap();
        assert!(b.min().x < far && b.max().x > far);
        assert!(b.min().y < -far && b.max().y > -far);
    }

    #[test]
    fn a_net_is_read_within_the_budget() {
        let (n, go, stop) = (bent(0.0, 4.0, 1.0), Stop::new(), Stop::new());
        let Surface::Nurbs(n) = &n[0].surface else {
            panic!("a net");
        };
        let foot = Point2::new(0.0, 0.0);
        let of = |limit, stop| Mend::of(n, foot, 1.0e-8, &mut Budget::new(limit), stop);
        // 5 and 4 knots, then three rows of two points
        assert!(of(15, &go).is_ok());
        for short in [8, 14] {
            assert!(matches!(of(short, &go), Err(SurfaceError::Exhausted(_))));
        }
        stop.set();
        assert!(matches!(of(15, &stop), Err(SurfaceError::Stopped)));
    }

    /// A cubic sheet run on past its end has a full knot there and no step; with one row beyond it
    /// moved, the partial steps by three times the move over the run's length, and the end is a
    /// crease.
    #[test]
    fn a_run_past_an_end_does_not_step_and_a_crease_does() {
        let sheet = |lift: f64| {
            let rows = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0].map(|x: f64| {
                let z = if x == 4.0 { lift } else { 0.0 };
                [[x, 0.0, z], [x, 1.0, z]]
            });
            let knots = [vec![0.0; 4], vec![0.5; 3], vec![1.0; 4]].concat();
            NurbsSurface::<3>::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(7, 2, rows.concat()).unwrap(),
                None,
            )
            .unwrap()
        };
        let (on, change) = mended(&sheet(0.0), 0.4, 0.5);
        assert!(on == [0.0, 1.0] && change < 1.0e-13, "{on:?} {change}");
        assert_eq!(mended(&sheet(0.25), 0.4, 0.5).0, [0.0, 0.5]);
    }

    /// Two quarter arcs of one circle, swept straight: the weights' rate steps at their joint, the
    /// surface's does not. With the second arc run at half the first's speed it does.
    #[test]
    fn the_joint_of_two_arcs_does_not_step() {
        let c = 0.5_f64.sqrt();
        let half = |joint: f64| {
            let arc = [
                ([1.0, 0.0], 1.0),
                ([1.0, 1.0], c),
                ([0.0, 1.0], 1.0),
                ([-1.0, 1.0], c),
                ([-1.0, 0.0], 1.0),
            ];
            let rows = arc.map(|([x, y], _)| [[x, y, 0.0], [x, y, 1.0]]);
            let knots = [vec![0.0; 3], vec![joint; 2], vec![1.0; 3]].concat();
            NurbsSurface::<3>::new(
                KnotVector::new(2, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, rows.concat()).unwrap(),
                Some(Net::new(5, 2, arc.map(|(_, w)| [w, w]).concat()).unwrap()),
            )
            .unwrap()
        };
        let (on, change) = mended(&half(0.5), 0.6, 0.5);
        assert!(on == [0.0, 1.0] && change < 1.0e-13, "{on:?} {change}");
        assert_eq!(mended(&half(1.0 / 3.0), 0.6, 0.5).0, [1.0 / 3.0, 1.0]);
    }

    /// The plane at 1 cuts the graph at 0.5, 0.6947 and 1, all three on both surfaces. The path from
    /// 0 comes to the first; one straight step along the slope at 0 lands on the last.
    #[test]
    fn a_path_does_not_step_over_a_bend_to_another_crossing() {
        let place = follow(&mut graph(1.0), Point3::ORIGIN).unwrap();
        let want = Point3::new(0.5, 0.0, 1.0);
        assert!(place.at.distance(want) < 1.0e-7, "{:?}", place.at);
        let far = [0.5, 0.694_695_341_667_466_8, 1.0]
            .map(|x| Point3::new(x, 0.0, 1.0).distance(place.at));
        assert_eq!(place.tells(&far), Some(vec![true, false, false]));
    }

    /// The same graph with the rising plane stored from an origin 2^39 away, where its points in `f64`
    /// are 1e-4 apart: a place is read from enclosures, so it is the right one or none is told.
    #[test]
    fn a_plane_stored_from_far_away_tells_the_right_corner_or_none() {
        for far in [0.0, 1.0e3, two(39) + two(-13)] {
            for lean in [0.0, 3.0 / 128.0] {
                let mut sides = graph(1.0);
                // `z - lean x = 1 - lean / 2`, through the corner at 0.5
                let (across, up) = (Vec3::new(1.0, 0.0, lean), Vec3::new(-lean, 0.0, 1.0));
                let by = (1.0 - 0.5 * lean) / up.length();
                let foot = Point3::new(0.0, 0.0, 1.0 - 0.5 * lean);
                let at = foot + across * far;
                sides[2] = side(flat(at, up, across), by, [-far * across.length(), 0.0]);
                let place = follow(&mut sides, Point3::ORIGIN);
                let want = Point3::new(0.5, 0.0, 1.0);
                assert!(far > 1.0e4 || place.is_some(), "{far} {lean}");
                assert!(
                    place.is_none_or(|p| p.at.distance(want) <= p.off),
                    "{far} {lean}: {place:?}"
                );
            }
        }
    }

    /// A start a thousandth off the faces is not their old corner.
    #[test]
    fn a_path_starts_at_the_old_corner() {
        assert!(follow(&mut graph(1.0), Point3::new(0.0, 0.0, 1.0e-3)).is_none());
    }

    /// Past the graph's top at 1.0430 the path has ended: the crossings left, near 1.057 and 1.112,
    /// are not the corner's.
    #[test]
    fn a_path_that_ends_at_a_fold_tells_nothing() {
        assert!(follow(&mut graph(1.05), Point3::ORIGIN).is_none());
    }

    #[test]
    fn a_place_tells_only_where_the_other_crossings_stand_clear() {
        let place = Place {
            at: Point3::new(0.0, 0.0, 0.0),
            off: 0.1,
        };
        assert_eq!(place.tells(&[1.0, 0.05]), Some(vec![false, true]));
        // two at the place: both stay for the old corner to choose from
        assert_eq!(
            place.tells(&[0.05, 0.02, 1.0]),
            Some(vec![true, true, false])
        );
        // one beside it, not clear of the nearest
        assert_eq!(place.tells(&[0.05, 0.12]), None);
        // none of them is the corner
        assert_eq!(place.tells(&[0.5, 1.0]), None);
    }

    #[test]
    fn three_nearly_dependent_normals_have_no_inverse() {
        let lean = |t: f64| Vec3::new(1.0, t, 0.0);
        assert!(inverse([Vec3::X, lean(1.0e-4), Vec3::Z]).is_none());
        let [a, b, c] = inverse([Vec3::X, lean(1.0), Vec3::Z]).unwrap_or([Vec3::ZERO; 3]);
        // x = 2, x + y = 5, z = 7
        let x = a * 2.0 + b * 5.0 + c * 7.0;
        assert!((x - Vec3::new(2.0, 3.0, 7.0)).length() < 1.0e-15);
    }
}
