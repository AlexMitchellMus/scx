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
//! **Each step is proved** ([`stride`]). A crossing can lie on all three surfaces and be another
//! branch's, and the readings at both ends of a step may show no bend between them, so nothing
//! read at places tells the branch. With `x` the last place and `r` a room about it:
//!
//! 1. *One foot* ([`Side::kept`]). A foot `u` of `y` solves `H(u, y) = (y - S) . (S_u, S_v) = 0`.
//!    With `M` the inverse of `-H_u` at `x`, `u + M H(u, y)` takes a box about the foot of `x` into
//!    itself and brings its points nearer each other, for every `y` within `r`: read from the
//!    surface's jet enclosed over the whole box, where its first partials do not step. So each such `y` has one foot in the box, which
//!    moves with it without a jump, and there the gap's slope is the normal at that foot.
//! 2. *One corner.* With `c_i` the columns of the inverse of the normals at `x` and `t_i` how far
//!    normal `i` turns over its box, `y - sum c_i (f_i(y) - target_i)` brings points of the ball
//!    nearer each other by `q = sum |c_i| t_i`, and takes the ball into itself where
//!    `|sum c_i (target_i - f_i(x))| + q r < r`. So for each part of the move between the step's
//!    ends the ball holds one corner of these feet, and the path runs through them without
//!    leaving it.
//!
//! The next place is solved for from `x` and taken only inside the ball and the boxes, so it is
//! the path's. A step that is not proved is halved; past [`LEAST`] of the move or [`MOST`] steps
//! tried, nothing is told. The enclosures are rounded outward, the few sums of them are given a
//! thousandth of room.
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
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::patch::Jet;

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
/// What of a room the proof's sums may fill: the rest is for their rounding.
const FILL: f64 = 0.999;
/// The part of a partial that is its rounding: no more of it moves a foot past [`FILL`]'s room.
const ROUNDED: f64 = 1.0e-9;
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
    /// A net's inner knot lines where a crease could be, each with how far the partial across it
    /// steps there. A run past a face's end begins at one, with no step but its rounding.
    joints: Vec<(ParamAxis, f64, f64)>,
}

/// A face at a place: the signed gap from its new surface and the normal there.
#[derive(Clone, Copy)]
struct Stand {
    gap: f64,
    normal: Vec3,
}

/// What is proved of a face's feet for all places in a ball: half the box of parameters that holds
/// them, and the most the normal turns over it (a chord of the unit sphere, or more).
struct Kept {
    half: [f64; 2],
    turn: f64,
}

/// The most the partial along `axis` steps across the inner knot line `at` of `n`, at any place of
/// it: the line's two end rates are combinations of the differences of the rows beside its own, by
/// the same functions. Of a rational net's rows the points `w P` and the weights `w` step, and as far
/// as they step by one factor of the line's own row the surface does not (the joint of two arcs):
/// that factor, read at the first place of the line, is left out. `None` where the knot is not as often repeated as the degree.
fn step_across(n: &NurbsSurface<3>, axis: ParamAxis, at: f64) -> Option<f64> {
    let (knots, degree) = (n.knots(axis), n.degree(axis));
    let first = knots.partition_point(|&k| k < at);
    let own = first.checked_sub(1)?;
    let (before, after) = (knots.get(own)?, knots.get(first + degree)?);
    let times = knots.iter().skip(first).take_while(|&&k| k == at).count();
    if times != degree || own == 0 {
        return None;
    }
    let rate = f64::from(u32::try_from(degree).ok()?);
    let (below, above) = (rate / (at - before), rate / (after - at));
    let across = match axis {
        ParamAxis::U => n.points().ncols(),
        ParamAxis::V => n.points().nrows(),
    };
    let on = |row: usize, k: usize| match axis {
        ParamAxis::U => (row, k),
        ParamAxis::V => (k, row),
    };
    let (i, j) = on(own, 0);
    let middle = Vec3::from(*n.points().get(i, j)?);
    // a point from the line's first one, times its weight, and the weight
    let read = |row: usize, k: usize| -> Option<(Vec3, f64)> {
        let (i, j) = on(row, k);
        let w = n.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
        Some(((Vec3::from(*n.points().get(i, j)?) - middle) * w, w))
    };
    let steps = |k: usize| -> Option<(Vec3, f64)> {
        let ((p, wp), (q, wq), (s, ws)) = (read(own - 1, k)?, read(own, k)?, read(own + 1, k)?);
        Some((
            (s - q) * above - (q - p) * below,
            (ws - wq) * above - (wq - wp) * below,
        ))
    };
    let factor = steps(0)?.1 / read(own, 0)?.1;
    let (mut most, mut most_w, mut least, mut reach) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
    for k in 0..across {
        let ((d, dw), (q, w)) = (steps(k)?, read(own, k)?);
        most = most.max((d - q * factor).length());
        most_w = most_w.max((dw - w * factor).abs());
        least = least.min(w);
        reach = reach.max(q.length() / w);
    }
    let step = (most + reach * most_w) / least;
    (least > 0.0 && step.is_finite()).then_some(step)
}

/// The jet of `s` over the box `uv`: a net's or an analytic kind's own, a procedural surface's from
/// the net it is or its definition. `None` where it is not enclosed.
fn jet_over(s: &Surface, uv: Extent2d) -> Option<Jet> {
    let Surface::Procedural(p) = s else {
        return s.jet_over(uv);
    };
    if let Some(net) = p.exact_shared_net() {
        return Surface::Nurbs(net.clone()).jet_over(uv);
    }
    s.swept_jet_over(uv).or_else(|| p.defining_jet_over(uv))
}

impl Side {
    fn new(surface: Surface, move_by: f64, uv: Point2) -> Self {
        let mut joints = Vec::new();
        if let Surface::Nurbs(n) = &surface {
            for axis in [ParamAxis::U, ParamAxis::V] {
                // a closed net's lines are met again past its period, and are not read there
                if n.period(axis).is_none() {
                    let lines = n.knot_vector(axis).breakpoints();
                    let full = lines.filter(|&(_, times)| times == n.degree(axis));
                    joints.extend(
                        full.filter_map(|(k, _)| Some((axis, k, step_across(n, axis, k)?))),
                    );
                }
            }
        }
        Self {
            surface,
            move_by,
            uv,
            joints,
        }
    }

    /// Whether the first partials, `su` and `sv` at the foot, are known to go over the box `uv`
    /// without a step: a crease, or a joint its parameters pass at another speed, makes the foot's
    /// equation jump. The end of an open range is no step: the end piece goes on past it.
    fn runs_smooth(&self, uv: Extent2d, (su, sv): (Vec3, Vec3)) -> bool {
        let domain = self.surface.domain();
        let axes = [
            (ParamAxis::U, domain.u, uv.x_interval(), su.length()),
            (ParamAxis::V, domain.v, uv.y_interval(), sv.length()),
        ];
        let end = |range: ParamDomain, at: f64| matches!(range, ParamDomain::Bounded(e) if at <= e.min() || at >= e.max());
        match &self.surface {
            Surface::Nurbs(n) => axes.into_iter().all(|(axis, range, over, speed)| {
                let joined = |at: f64| {
                    let mut joints = self.joints.iter();
                    joints.any(|&(a, k, step)| a == axis && k == at && step <= ROUNDED * speed)
                };
                n.knot_lines(axis, over.min(), over.max())
                    .is_some_and(|mut lines| {
                        lines.all(|k| k.times < n.degree(axis) || end(range, k.at) || joined(k.at))
                    })
            }),
            Surface::Procedural(p) => {
                let steps = p.smoothness(uv).below(1);
                // no line is of the least order, which stands for lines that could not be told
                steps.inside(Ivl::whole(), Ivl::whole()) != Some(i32::MIN)
                    && axes.into_iter().all(|(axis, range, _, _)| {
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

    /// That every place within `room` of `x`, whose foot is `self.uv`, has one foot in a box about
    /// that one (module docs, 1). `None` where it is not proved.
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
        // how far off zero the foot was left, and the foot's way over the ball
        let late = |[a, b]: [f64; 2]| (a * to.dot(su) + b * to.dot(sv)).abs();
        let [hu, hv] = rows.map(|r| WIDE * (late(r) + (su * r[0] + sv * r[1]).length() * room));
        let (u, v) = (self.uv.x, self.uv.y);
        let uv = Extent2d::from_bounds(u - hu, v - hv, u + hu, v + hv)?;
        if !self.runs_smooth(uv, (su, sv)) {
            return None;
        }
        let over = jet_over(&self.surface, uv)?;
        let about = |q: f64| Ivl::checked(q - room, q + room);
        let off = Vec3::new(about(x.x), about(x.y), about(x.z)) - over.p;
        let (e, f, g) = (
            over.su.dot(over.su) - off.dot(over.suu),
            over.su.dot(over.sv) - off.dot(over.suv),
            over.sv.dot(over.sv) - off.dot(over.svv),
        );
        let exact = |q: f64| Ivl::new(q, q);
        let [row_u, row_v] = rows;
        for (row, one, half) in [(row_u, [1.0, 0.0], hu), (row_v, [0.0, 1.0], hv)] {
            let ([a, b], [one_u, one_v]) = (row.map(exact), one.map(exact));
            let along_u = (one_u - (a * e + b * f)).mag() * hu;
            let along_v = (one_v - (a * f + b * g)).mag() * hv;
            let way = most(over.su * a + over.sv * b) * room;
            // not `>=`: a NaN proves nothing
            let held = late(row) + way + along_u + along_v < FILL * half;
            if !held {
                return None;
            }
        }
        // The tangent of the normal's angle from the one at `x` is no less than their chord.
        let across = su / su.length();
        let n = over.su.cross(over.sv);
        let along = |d: Vec3| n.dot(Vec3::new(exact(d.x), exact(d.y), exact(d.z)));
        let up = along(su.cross(sv));
        let aside = [across, normal.cross(across)].map(|d| along(d).mag());
        let least = up.lo / su.cross(sv).length();
        (least > 0.0).then(|| Kept {
            half: [hu, hv],
            turn: norm3_upper([aside[0], aside[1], 0.0]) / least,
        })
    }
}

/// The most a vector enclosed in `v` is long.
fn most(v: Vec3<Ivl>) -> f64 {
    norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()])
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

/// One step of the path, from `here`, where the part `from` of the moves is done, to the part `to`
/// (module docs). `None`, the sides' feet left as they were, where it is not proved.
fn stride(
    sides: &mut [Side; 3],
    here: &Step,
    (from, to): (f64, f64),
    (still, tol): (f64, f64),
) -> Option<Step> {
    let [a, b, c] = &*sides;
    let (moves, feet) = ([a.move_by, b.move_by, c.move_by], [a.uv, b.uv, c.uv]);
    let far = (here.toward(moves, from).length()).max(here.toward(moves, to).length());
    let room = ROOM * far + tol;
    let mut kept = Vec::with_capacity(3);
    let mut pull = 0.0;
    for ((side, stand), column) in sides.iter().zip(here.stands).zip(here.columns) {
        let k = side.kept(here.at, stand.normal, room)?;
        pull += column.length() * k.turn;
        kept.push(k);
    }
    // not `>=`: a NaN proves nothing
    let held = far + pull * room < FILL * room;
    if !held {
        return None;
    }
    let mut next = || -> Option<Step> {
        let mut x = here.at + here.toward(moves, to);
        for _ in 0..SOLVES {
            let step = Step::new(sides, x, still)?;
            let dx = step.toward(moves, to);
            if dx.length() <= still {
                let inside = sides.iter().zip(feet).zip(&kept).all(|((s, was), k)| {
                    (s.uv.x - was.x).abs() < k.half[0] && (s.uv.y - was.y).abs() < k.half[1]
                });
                return (inside && x.distance(here.at) < room).then_some(step);
            }
            x += dx;
        }
        None
    };
    let next = next();
    if next.is_none() {
        for (side, was) in sides.iter_mut().zip(feet) {
            side.uv = was;
        }
    }
    next
}

/// The corner of `sides` followed from `old`, and the Frobenius norm of the inverse there; `None`
/// where a step of the path is not proved.
fn followed(sides: &mut [Side; 3], old: Point3, still: f64, tol: f64) -> Option<(Point3, f64)> {
    let mut here = Step::new(sides, old, still)?;
    let (mut done, mut step) = (0.0_f64, 1.0_f64);
    for _ in 0..MOST {
        let to = (done + step).min(1.0);
        if let Some(next) = stride(sides, &here, (done, to), (still, tol)) {
            here = next;
            if to >= 1.0 {
                let norm = here.columns.iter().map(|c| c.dot(*c)).sum::<f64>().sqrt();
                return Some((here.at, norm));
            }
            done = to;
            step *= GROW;
        } else {
            step *= 0.5;
            if step < LEAST {
                return None;
            }
        }
    }
    None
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
        let still = 1.0e-3 * self.tol;
        Ok(
            followed(&mut [a, b, c], old, still, self.tol).map(|(at, norm)| Place {
                at,
                off: 3.0_f64.sqrt() * norm.max(1.0) * self.tol,
            }),
        )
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
        Ok(Some(Side::new(surface, move_by, uv)))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Plane, Surface};

    use super::{Place, Side, followed, inverse, step_across};

    const TOL: f64 = 1.0e-5;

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
        let clamped = |n: usize| {
            let ends = [0.0, 1.0].map(|k| vec![k; n + 1]);
            KnotVector::new(n, ends.concat()).unwrap()
        };
        let net = Net::new(7, 2, points.collect()).unwrap();
        let graph = NurbsSurface::new(clamped(6), clamped(1), net, None).unwrap();
        let flat = |at, n, x| Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()));
        let o = Point2::new(0.0, 0.0);
        [
            Side::new(Surface::Nurbs(Arc::new(graph)), 0.0, Point2::new(0.1, 0.5)),
            Side::new(flat(Point3::ORIGIN, Vec3::Y, Vec3::X), 0.0, o),
            Side::new(flat(Point3::new(0.0, 0.0, top), Vec3::Z, Vec3::X), top, o),
        ]
    }

    /// A cubic sheet run on past its end has a full knot there and no step; with one row beyond it
    /// moved, the partial steps by three times the move over the run's length.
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
        let step = |lift| step_across(&sheet(lift), ParamAxis::U, 0.5).unwrap();
        assert!(step(0.0) < 1.0e-14);
        assert!((step(0.25) - 1.5).abs() < 1.0e-14);
        assert_eq!(step_across(&sheet(0.0), ParamAxis::U, 0.25), None);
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
        assert!(step_across(&half(0.5), ParamAxis::U, 0.5).unwrap() < 1.0e-14);
        // the rates at the joint: 2 c / (1/3) and 2 c / (2/3)
        let step = step_across(&half(1.0 / 3.0), ParamAxis::U, 1.0 / 3.0).unwrap();
        assert!((step - 3.0 * c).abs() < 1.0e-14, "{step}");
    }

    /// The plane at 1 cuts the graph at 0.5, 0.6947 and 1, all three on both surfaces. The path from
    /// 0 comes to the first; one straight step along the slope at 0 lands on the last.
    #[test]
    fn a_path_does_not_step_over_a_bend_to_another_crossing() {
        let (at, norm) = followed(&mut graph(1.0), Point3::ORIGIN, 1.0e-8, TOL).unwrap();
        assert!(at.distance(Point3::new(0.5, 0.0, 1.0)) < 1.0e-7, "{at:?}");
        let place = Place {
            at,
            off: 3.0_f64.sqrt() * norm.max(1.0) * TOL,
        };
        let far = [0.5, 0.694_695_341_667_466_8, 1.0]
            .map(|x| Point3::new(x, 0.0, 1.0).distance(place.at));
        assert_eq!(place.tells(&far), Some(vec![true, false, false]));
    }

    /// Past the graph's top at 1.0430 the path has ended: the crossings left, near 1.057 and 1.112,
    /// are not the corner's.
    #[test]
    fn a_path_that_ends_at_a_fold_tells_nothing() {
        assert!(followed(&mut graph(1.05), Point3::ORIGIN, 1.0e-8, TOL).is_none());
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
