// Written for solidcorex. Apache-2.0.
//! #2401: a constant ball between two extruded nets, on a straight spine parallel to
//! their rulings. Translating one section along the spine preserves both support normals,
//! the offset equations and the section plane. Each foot therefore runs on a fixed ruling.
//! It can lie along a smooth division of the wall, but cannot cross it. The two rims still
//! cut the rail, even when both feet lie on divisions.
//!
//! A wall turned with its body is an extrusion but for the rounding of its control points. So
//! nothing here asks for exact rulings: how far a foot can stray from its ruling over the whole run
//! is bounded ([`Walls::strays`]), and a division is told only where that, the division's own lean
//! and the foot's distance from it leave no doubt that the foot stays on it, or on one side of it.
//! Any other keeps the usual crossing tests.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section, Size, Station};
use scx_surface::patch::Jet;

use crate::TraceError;
use crate::leave::iso;
use crate::wedge::length;

/// How many pairs of weights are read for one unit of the budget and one look at the stop.
const BLOCK: usize = 64;

/// The most parts a wall is read in about a foot: three along its rulings, the net's and a margin
/// past each end, by three across them, with one knot and the ruled part past the net's end.
const PARTS: usize = 9;

/// How much farther than asked each side of a box goes, of the net's domain ([`Wall::jet`]).
const PAD: f64 = 1e-4;

/// How many zones from a division a foot is read at all ([`divisions`]). Farther off, the usual
/// crossing test finds no crossing where there is none. On the corner of #2401 that failed under
/// exact proofs up to 5 zones off and held from 8 on, so this leaves room for other walls.
// perf: reading the walls about every foot made a round well clear of the division up to 3.6 times
// dearer (58 ms for 16). A round this near pays about 0.4 G instructions.
const NEAR: f64 = 64.0;

/// What a frame's three directions are off square and unit length by, and more.
const FRAME: f64 = 1e-14;

/// The parameter held fixed on each ruling along `direction`, where the net is ruled as
/// [`NurbsSurface::ruling_pairs`] says: read from its degrees, its rows and its first corner. A net
/// of two by two is ruled both ways, and the one more along `direction` is taken.
fn held(net: &NurbsSurface<3>, direction: Vec3) -> Option<usize> {
    let points = net.points();
    let in_u = net.degree(ParamAxis::U) == 1 && points.nrows() == 2;
    let in_v = net.degree(ParamAxis::V) == 1 && points.ncols() == 2;
    if in_u && in_v {
        let at = |i, j| points.get(i, j).map(|p| Vec3::from_array(*p));
        let o = at(0, 0)?;
        let along = |v: Vec3| {
            let v = v - o;
            v.dot(direction).abs() / v.length()
        };
        return Some(usize::from(along(at(1, 0)?) > along(at(0, 1)?)));
    }
    if in_u { Some(1) } else { in_v.then_some(0) }
}

/// Whether the two control points of every ruling have one positive weight: each ruling is then
/// straight and evenly run, `C(t) + h D(t)`. Each [`BLOCK`] pairs are paid for by `pay` before they
/// are read, in a net that fails at its last pair as in one that passes.
fn evenly_run(
    net: &NurbsSurface<3>,
    axis: usize,
    mut pay: impl FnMut() -> Result<(), TraceError>,
) -> Result<bool, TraceError> {
    let Some(w) = net.weights() else {
        return Ok(true);
    };
    let n = if axis == 1 { w.ncols() } else { w.nrows() };
    for k in 0..n {
        if k % BLOCK == 0 {
            pay()?;
        }
        let [a, b] = if axis == 1 {
            [w.get(0, k), w.get(1, k)]
        } else {
            [w.get(k, 0), w.get(k, 1)]
        };
        if a != b || !a.is_some_and(|w| *w > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// One support of the run, a ruled net, with the parameter correspondence required to read its
/// face's trims. A ruled extension retains the parameters of the face.
#[derive(Clone, Copy)]
struct Wall<'a> {
    surface: &'a Surface,
    ruled: bool,
    axis: usize,
}

impl<'a> Wall<'a> {
    fn of(surface: &'a Surface, ruled: bool, direction: Vec3) -> Option<Self> {
        let Surface::Nurbs(net) = surface else {
            return None;
        };
        let axis = held(net, direction)?;
        Some(Self {
            surface,
            ruled,
            axis,
        })
    }

    /// The box `x` across the rulings by `h` along them, as `(u, v)`.
    fn cell(&self, x: Ivl, h: Ivl) -> Option<Extent2d> {
        let (x, h) = (Extent1d::new(x.lo, x.hi)?, Extent1d::new(h.lo, h.hi)?);
        Some(if self.axis == 0 {
            Extent2d::from_intervals(x, h)
        } else {
            Extent2d::from_intervals(h, x)
        })
    }

    /// The jet over a box that holds `x` by `h`, along `frame`; `None` in more than [`PARTS`] parts.
    /// The box goes on by [`PAD`] of the domain each way: a partial's enclosure is as wide as the
    /// places' rounding over the box's width, and none is told of a box with no width.
    fn jet(&self, x: Ivl, h: Ivl, frame: &[Vec3; 3]) -> Option<Jet> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let d = net.domain();
        let size = Vec2::new(d.max().x - d.min().x, d.max().y - d.min().y);
        let (across, along) = if self.axis == 0 {
            (size.x, size.y)
        } else {
            (size.y, size.x)
        };
        let wide = |t: Ivl, size: f64| Ivl::new(t.lo - PAD * size, t.hi + PAD * size);
        let over = self.cell(wide(x, across), wide(h, along))?;
        self.surface.jet_parts(over, PARTS)?;
        self.surface
            .jet_over_mapped(over, &frame.map(Vec3::to_array))
    }

    /// `S_th` where the rulings' places are in `x`: how the ruling itself changes across the wall.
    /// The rulings run evenly ([`evenly_run`]), so it is the same all along one, and it is read over
    /// the whole height and the whole knot spans that `x` meets, those on both sides of a knot. That
    /// is as sharp as it can be told, as its enclosure is the places' rounding over both widths of the
    /// box: over 1e-4 of the domain it let a foot on an exact extrusion stray by more than the zone.
    fn skew(&self, x: Ivl, frame: &[Vec3; 3]) -> Option<Vec3<Ivl>> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let axis = if self.axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let knots = net.knot_vector(axis).knots();
        let (&first, &last) = (knots.first()?, knots.last()?);
        // past an end the net goes on by its end span
        let past = 0.1 * (last - first);
        let below = knots.get(..knots.partition_point(|&k| k < x.lo))?;
        let above = knots.get(knots.partition_point(|&k| k <= x.hi)..)?;
        let lo = below
            .last()
            .copied()
            .unwrap_or_else(|| x.lo.min(first - past));
        let hi = above
            .first()
            .copied()
            .unwrap_or_else(|| x.hi.max(last + past));
        let over = self.cell(Ivl::new(lo, hi), self.along()?)?;
        self.surface.jet_parts(over, PARTS)?;
        self.surface
            .jet_over_mapped(over, &frame.map(Vec3::to_array))
            .map(|j| j.suv)
    }

    /// The jet's partials across the rulings and along them.
    const fn partials(&self, j: &Jet) -> [Vec3<Ivl>; 2] {
        if self.axis == 0 {
            [j.su, j.sv]
        } else {
            [j.sv, j.su]
        }
    }

    /// `h` over its whole domain.
    fn along(&self) -> Option<Ivl> {
        let Surface::Nurbs(net) = self.surface else {
            return None;
        };
        let d = net.domain();
        let (lo, hi) = (d.min(), d.max());
        Some(if self.axis == 0 {
            Ivl::new(lo.y, hi.y)
        } else {
            Ivl::new(lo.x, hi.x)
        })
    }
}

/// Both supports of a constant ball on a straight spine.
#[derive(Clone, Copy)]
pub(crate) struct Walls<'a> {
    of: [Wall<'a>; 2],
    direction: Vec3,
    radius: f64,
}

/// Both nets must carry the section. Told from the spine, the size and the nets' degrees and rows:
/// whether they do is read about the feet ([`Walls::strays`]).
pub(crate) fn sections(blend: &Blend, ruled: [bool; 2]) -> Option<Walls<'_>> {
    let (Section::Circle, Size::Constant(r), Some(Curve::Line(line))) =
        (blend.section(), blend.size(), blend.spine().single())
    else {
        return None;
    };
    let [a, b] = blend.supports();
    let [ra, rb] = ruled;
    Some(Walls {
        of: [
            Wall::of(a.surface(), ra, line.direction())?,
            Wall::of(b.surface(), rb, line.direction())?,
        ],
        direction: line.direction(),
        radius: r.mm(),
    })
}

fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.x * b.x + a.y * b.y + a.z * b.z
}

/// What a wall does over a box about a foot, seen in a frame with the spine's direction third.
struct Lean {
    /// The normal toward the ball's centre, seen along the spine.
    normal: [Ivl; 2],
    /// At most the normal's part along the spine.
    rise: f64,
    /// At most a ruling's part square to the spine.
    slant: f64,
    /// The partial across the rulings, its part square to them.
    width: Ivl,
    /// At most how fast the normal turns along a ruling, per length ([`twist`]).
    twist: f64,
    /// The curvature across the rulings, toward the ball.
    bend: Ivl,
}

/// How fast the normal turns along a ruling, per length: `II(s, t)`, `s` the ruling's direction and
/// `t` square to it in the wall. With `n = S_t x S_h` that is `n . S_th / |n|^2`, `skew` being `S_th`
/// ([`Wall::skew`]), since a straight ruling has no curvature of its own.
fn twist(across: Vec3<Ivl>, along: Vec3<Ivl>, skew: Vec3<Ivl>) -> Option<Ivl> {
    let n = across.cross(along);
    let size = length(n);
    (size.lo > 0.0).then(|| dot(n, skew) / (size * size))
}

/// [`Lean`] of the wall whose jet in the frame is `j` and whose rulings change by `skew`, `to` the way
/// from the foot to the centre.
fn lean(wall: &Wall<'_>, j: &Jet, skew: Vec3<Ivl>, to: Vec3<Ivl>) -> Option<Lean> {
    let [st, sh] = wall.partials(j);
    let stt = if wall.axis == 0 { j.suu } else { j.svv };
    let n = st.cross(sh);
    let toward = dot(n, to);
    let side = if toward.lo > 0.0 {
        Ivl::from(1.0)
    } else if toward.hi < 0.0 {
        Ivl::from(-1.0)
    } else {
        return None;
    };
    let turn = twist(st, sh, skew)?;
    let (size, long) = (length(n), length(sh));
    let width = size / long;
    // II(S_t, S_t) = width^2 bend + 2 a width turn, a = S_t's part along the ruling
    let own = Ivl::from(2.0) * dot(st, sh) / long * width * turn;
    let out = Lean {
        normal: [side * n.x / size, side * n.y / size],
        rise: (n.z / size).mag(),
        slant: (length(Vec3::new(sh.x, sh.y, Ivl::from(0.0))) / long).mag(),
        width,
        twist: turn.mag(),
        bend: side * (dot(n, stt) / size - own) / (width * width),
    };
    (out.width.lo > 0.0 && out.bend.is_finite() && out.twist.is_finite()).then_some(out)
}

/// How far each foot may stray from its ruling over a run.
struct Strays {
    by: [f64; 2],
    /// Two directions square to the spine, and the spine's.
    frame: [Vec3; 3],
    /// The most the run goes either way along the spine.
    far: f64,
}

impl Walls<'_> {
    /// At most how far each foot strays from the line along the spine through its place at `st`,
    /// while the ball stands within `heights` of there along the spine and its feet are on their
    /// nets' domains. `None` where none is proved within a few of `zone`.
    ///
    /// Let `d` be the spine's direction, `n_k` the wall's normal at foot `k`, toward the centre,
    /// and `x` the velocity of the centre square to `d`, per length of the spine. The centre stays `r` from both walls, so
    /// `n_k . x = -n_k . d`: the normals' rise along `d` over the sine between them bounds
    /// `|x|`. A foot's velocity is `a t + b s`, `s` along the ruling and `t` square to it in the
    /// wall. The normal's change with it, with `bend` across the ruling, `twist` between the two and none
    /// along it, gives
    ///
    /// `a (1 - r bend) - r twist b = (d + x) . t`, `b - r twist a = (d + x) . s`,
    ///
    /// and `|d . t|` is at most the ruling's lean from `d`. Each is enclosed over a box about the
    /// foot, as high as the run, which holds the foot all along: at the most `a` found there it does
    /// not reach the box's sides before the run ends. An exact extrusion gives the rounding of the
    /// enclosures.
    fn strays(&self, st: &Station, heights: Ivl, zone: f64) -> Option<Strays> {
        let d = self.direction.normalized()?.as_vec();
        let e = d.any_perp().as_vec();
        let frame = [e, d.cross(e), d];
        let seen = |v: Vec3<Ivl>| {
            let [x, y, z] = frame.map(|f| dot(Vec3::new(f.x.into(), f.y.into(), f.z.into()), v));
            Vec3::new(x, y, z)
        };
        let far = heights.mag();
        let mut read = Vec::with_capacity(2);
        for (k, wall) in self.of.iter().enumerate() {
            let x = *st.proved().get(2 * k + wall.axis)?;
            let h = *st.proved().get(2 * k + 1 - wall.axis)?;
            let near = wall.jet(x, h, &frame)?;
            let [st_, sh] = wall.partials(&near);
            // a box some zones wide, and more where the ball is large, as high as the run goes
            let across = length(Vec3::new(st_.x, st_.y, Ivl::from(0.0))).lo;
            let room = (4.0 * zone).max(1e-3 * self.radius) / across;
            let goes = |sh: Vec3<Ivl>| h + heights / sh.z;
            let run = goes(sh).narrowed(wall.along()?);
            let more = 1e-9 * (run.hi - run.lo);
            let run = Ivl::new(run.lo - more, run.hi + more);
            let about = Ivl::new(x.lo - room, x.hi + room);
            let j = wall.jet(about, run, &frame)?;
            let need = goes(wall.partials(&j)[1]).narrowed(wall.along()?);
            if !(run.lo <= need.lo && need.hi <= run.hi) {
                return None;
            }
            let foot = lift(*st.feet().get(k)?);
            let to = seen(lift(st.centre()) - foot);
            let skew = wall.skew(about, &frame)?;
            read.push((lean(wall, &j, skew, to)?, room));
        }
        let [(a, ra), (b, rb)] = read.as_slice() else {
            return None;
        };
        let up = |x: f64| Ivl::from(x) + Ivl::from(FRAME);
        let ([ax, ay], [bx, by]) = (a.normal, b.normal);
        let sine = (ax * by - ay * bx).mig();
        if sine <= 0.0 {
            return None;
        }
        let drift = (up(a.rise) + up(b.rise)) / Ivl::from(sine);
        let r = Ivl::from(self.radius);
        let stray = |l: &Lean, room: f64| -> Option<f64> {
            let one = Ivl::from(1.0);
            let turn = r * Ivl::from(l.twist);
            let stiff = one - r * l.bend - turn * turn;
            if stiff.lo.is_nan() || stiff.lo <= 0.0 {
                return None;
            }
            let t = (drift + up(l.slant) + turn * (one + drift)) / Ivl::from(stiff.lo);
            let s = one + drift + turn * t;
            let far = Ivl::from(far);
            let across = far * t / Ivl::from(l.width.lo);
            let by = far * (t + s * up(l.slant));
            (across.hi <= room && by.hi.is_finite()).then_some(by.hi)
        };
        Some(Strays {
            by: [stray(a, *ra)?, stray(b, *rb)?],
            frame,
            far,
        })
    }
}

fn lift(p: Point3) -> Vec3<Ivl> {
    Vec3::from_array(p.to_vec().to_array().map(Ivl::from))
}

/// One smooth upright of a rectangular wall in parameter space, which the run's foot on the wall
/// does not cross.
pub(crate) struct Division {
    pub(crate) edge: EdgeId,
    /// The way into the face in its parameters, where the foot lies along the division all the
    /// run long. Used only to ask the region about the other parameter, never to move a station.
    pub(crate) inward: Option<Vec2>,
}

/// A whole rectangular patch in parameter space.
struct Rectangle {
    sides: [(EdgeId, f64); 2],
    rims: [f64; 2],
}

/// Only a whole rectangular patch: no holes, partial divider or oblique trim whose
/// crossing could be changed by reading the region towards the middle of the profile.
fn rectangle(body: &Brep, face: FaceId, wall: &Wall<'_>) -> Option<Rectangle> {
    let f = body.face(face)?;
    if f.loops().len() != 1
        || f.uses().take(5).count() != 4
        || f.record().is_bounded_region() != Some(true)
    {
        return None;
    }
    let mut sides = Vec::new();
    let mut rims = Vec::new();
    for u in f.uses() {
        let e = u.record().edge;
        let (held, at) = iso::edge_iso_on(body, face, (wall.surface, wall.ruled), e)?;
        if held == wall.axis {
            sides.push((e, at));
        } else {
            rims.push(at);
        }
    }
    let (&[a, b], &[lo, hi]) = (sides.as_slice(), rims.as_slice()) else {
        return None;
    };
    (a.1 != b.1 && lo != hi).then_some(Rectangle {
        sides: [a, b],
        rims: [lo.min(hi), lo.max(hi)],
    })
}

/// The straight, smooth divisions of the wall `k` that the foot at `st` cannot leave by, over all
/// the heights of its face, of those within [`NEAR`] zones of it there. Sharp edges and the two rims
/// keep the usual crossing tests, and so does every division farther off or where that is not proved.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn divisions(
    body: &Brep,
    face: FaceId,
    walls: &Walls<'_>,
    k: usize,
    st: &Station,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Division>, TraceError> {
    budget.charge(1)?;
    let mut out = Vec::new();
    let Some(wall) = walls.of.get(k) else {
        return Ok(out);
    };
    let Some(patch) = rectangle(body, face, wall) else {
        return Ok(out);
    };
    let zone = body.resolution().zone().mm();
    let upright = |edge: EdgeId| match body.edge(edge)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        } => Some(line),
        _ => None,
    };
    let near = |line: &Line| apart(st, k, line).is_some_and(|gap| gap.lo <= NEAR * zone);
    if !patch.sides.iter().any(|s| upright(s.0).is_some_and(near)) {
        return Ok(out);
    }
    for w in &walls.of {
        let Surface::Nurbs(net) = w.surface else {
            return Ok(out);
        };
        let pay = || {
            stop.check()?;
            Ok(budget.charge(1)?)
        };
        if !evenly_run(net, w.axis, pay)? {
            return Ok(out);
        }
    }
    let [(_, x), (_, y)] = patch.sides;
    let rims = Ivl::new(patch.rims[0], patch.rims[1]);
    // both walls about the foot and over the run
    budget.charge(6 * PARTS as u64)?;
    let heights = || {
        let over = wall.cell(Ivl::new(x.min(y), x.max(y)), rims)?;
        let foot = lift(*st.feet().get(k)?);
        let d = walls.direction;
        let own = wall.surface.range_along(d, over)?;
        let d = Vec3::from_array(d.to_array().map(Ivl::from));
        Some((own - dot(d, foot)) / length(d))
    };
    let Some(strays) = heights().and_then(|h| walls.strays(st, h, zone)) else {
        return Ok(out);
    };
    for (i, (edge, at)) in patch.sides.into_iter().enumerate() {
        let Some(line) = upright(edge).filter(|line| near(line)) else {
            continue;
        };
        let Some(keeps) = strays.keeps(st, k, line, zone) else {
            continue;
        };
        let Some(other) = body
            .edge(edge)
            .and_then(|e| e.fins().find(|f| f.face != face))
            .and_then(|fin| body.face(fin.face))
        else {
            continue;
        };
        let turned = turns(&strays, wall, (at, rims))
            .zip(turns_beyond(body, &strays, other, edge, budget, stop)?);
        // the middle's smoothness test applies all along this edge only when both walls keep their
        // normals along it: a crease that opens by the angle `t` moves a foot by `r t`
        let level = |(a, b): (f64, f64)| {
            (Ivl::from(walls.radius) * (Ivl::from(a) + Ivl::from(b))).hi <= zone
        };
        if !turned.is_some_and(level) {
            continue;
        }
        match crate::sides(body, edge, walls.radius, budget, stop) {
            Err(TraceError::Smooth { .. }) => {}
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            _ => continue,
        }
        let inward = match keeps {
            Keeps::Beside => None,
            Keeps::On => {
                // Halfway across the patch, strictly between this side and its opposite.
                let opposite = patch.sides.get(1 - i).map_or(at, |s| s.1);
                let by = (opposite - at) * 0.5;
                let near = (st.proved().get(2 * k + wall.axis))
                    .is_some_and(|x| (*x - Ivl::from(at)).mag() < by.abs());
                if !near {
                    continue;
                }
                Some(if wall.axis == 0 {
                    Vec2::new(by, 0.0)
                } else {
                    Vec2::new(0.0, by)
                })
            }
        };
        out.push(Division { edge, inward });
    }
    Ok(out)
}

/// How far foot `k` of `st` is from `line`, `|(p - o) x l| / |l|`.
fn apart(st: &Station, k: usize, line: &Line) -> Option<Ivl> {
    let l = Vec3::from_array(line.direction().to_array().map(Ivl::from));
    Some(length((lift(*st.feet().get(k)?) - lift(line.origin())).cross(l)) / length(l))
}

/// Where a foot is from a division over the whole run.
enum Keeps {
    /// Within the body's zone, the most that counts as on the boundary, as in the trace's grazing
    /// test.
    On,
    /// Clear of it, on one side.
    Beside,
}

impl Strays {
    /// Where foot `k` stays from the division along `line`, `None` where neither is proved.
    /// Along the run the distance ([`apart`]) changes by no more than the foot strays and the line
    /// leans from the spine.
    fn keeps(&self, st: &Station, k: usize, line: &Line, zone: f64) -> Option<Keeps> {
        let l = Vec3::from_array(line.direction().to_array().map(Ivl::from));
        let [_, _, d] = self
            .frame
            .map(|f| Vec3::from_array(f.to_array().map(Ivl::from)));
        let gap = apart(st, k, line)?;
        let leans = length(d.cross(l)) / length(l) + Ivl::from(FRAME);
        let off = Ivl::from(self.by.get(k).copied()?)
            + Ivl::from(self.far) * leans
            + Ivl::from(st.bound());
        if (gap + off).hi <= zone {
            Some(Keeps::On)
        } else if gap.lo > off.hi {
            Some(Keeps::Beside)
        } else {
            None
        }
    }
}

/// At most how far the wall's normal turns along its ruling at `at`, over `h`.
fn turns(strays: &Strays, wall: &Wall<'_>, (at, h): (f64, Ivl)) -> Option<f64> {
    let j = wall.jet(Ivl::from(at), h, &strays.frame)?;
    let [st, sh] = wall.partials(&j);
    let over = length(sh) * (Ivl::from(h.hi) - Ivl::from(h.lo));
    let skew = wall.skew(Ivl::from(at), &strays.frame)?;
    let by = (twist(st, sh, skew)? * over).mag();
    by.is_finite().then_some(by)
}

/// [`turns`] of the wall `other` across `edge`, which must run along a ruling of it too.
fn turns_beyond(
    body: &Brep,
    strays: &Strays,
    other: Face<'_>,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Surface::Nurbs(net) = other.surface() else {
        return Ok(None);
    };
    let [_, _, spine] = strays.frame;
    let Some(axis) = held(net, spine) else {
        return Ok(None);
    };
    let Some((_, at)) =
        iso::edge_iso(body, other.id(), other.surface(), edge).filter(|p| p.0 == axis)
    else {
        return Ok(None);
    };
    let pay = || {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    if !evenly_run(net, axis, pay)? {
        return Ok(None);
    }
    budget.charge(4 * PARTS as u64)?;
    let wall = Wall {
        surface: other.surface(),
        ruled: false,
        axis,
    };
    Ok(wall.along().and_then(|h| turns(strays, &wall, (at, h))))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line2};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::blend::{Side, Support};

    use super::*;

    /// The end rulings alone cannot distinguish these patches. Change only the
    /// interior control pair of the rational quadratic, or its second weight.
    fn patch(tip: [f64; 3], weight: f64, transpose: bool) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (p, q, r, s, t) = (
            [0., 0., 0.],
            [0., 0., 10.],
            [1., 1., 0.],
            [2., 0., 0.],
            [2., 0., 10.],
        );
        let (a, b, rows, cols, points, w) = if transpose {
            (
                v,
                u,
                2,
                3,
                vec![p, r, s, q, tip, t],
                vec![1., 0.8, 1., 1., weight, 1.],
            )
        } else {
            (
                u,
                v,
                3,
                2,
                vec![p, q, r, tip, s, t],
                vec![1., 1., 0.8, weight, 1., 1.],
            )
        };
        let net = NurbsSurface::new(
            a,
            b,
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, w).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// A ball of 0.3 rolled along Z on the arch of [`patch`], at its top, and against the extruded
    /// wall `x = 1.3`, all of it moved by `far` along X.
    fn between(tip: [f64; 3], transpose: bool, far: f64) -> Blend {
        let arch = patch(tip, 0.8, transpose);
        let Surface::Nurbs(n) = &arch else {
            unreachable!()
        };
        let points = n.points();
        let moved = (0..points.nrows())
            .flat_map(|i| (0..points.ncols()).map(move |j| (i, j)))
            .map(|(i, j)| points.get(i, j).map(|p| [p[0] + far, p[1], p[2]]).unwrap())
            .collect();
        let arch = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            Net::new(points.nrows(), points.ncols(), moved).unwrap(),
            n.weights().cloned(),
        )
        .unwrap();
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let x = far + 1.3;
        let wall = vec![[x, -1., 0.], [x, -1., 10.], [x, 3., 0.], [x, 3., 10.]];
        let wall = Net::new(2, 2, wall).unwrap();
        let wall = NurbsSurface::new(line(), line(), wall, None).unwrap();
        let support = |net, side, at: [f64; 2], way: [f64; 2]| {
            let rail = Line2::new(at.into(), Vec2::new(way[0], way[1])).unwrap();
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(net))),
                side,
                Curve2::Line(rail),
            )
        };
        let arch = if transpose {
            support(arch, Side::Front, [0.0, 0.5], [0.1, 0.0])
        } else {
            support(arch, Side::Back, [0.5, 0.0], [0.0, 0.1])
        };
        let wall = support(wall, Side::Back, [0.45, 0.0], [0.0, 0.1]);
        let spine = Line::new(Point3::new(far + 1.0, 0.75, 0.0), Vec3::Z).unwrap();
        let size = Size::Constant(Length::from_mm(0.3));
        Blend::new([arch, wall], Curve::Line(spine), size, Section::Circle).unwrap()
    }

    const ZONE: f64 = 1e-5;

    /// How far the foot on the arch is told to stray over the walls' height, and how far it does,
    /// from its first and last stations.
    fn told_and_true(blend: &Blend) -> (Option<f64>, Option<f64>) {
        let walls = sections(blend, [false; 2]).unwrap();
        let at = |t: f64| {
            let seed = blend.supports().each_ref().map(|s| s.rail().point(t));
            blend.station_from(t, seed).ok()
        };
        let Some(a) = at(0.0) else {
            return (None, None);
        };
        let told = walls.strays(&a, Ivl::new(0.0, 10.0), ZONE).map(|s| s.by[0]);
        let moved = at(10.0).map(|b| {
            let [p, q] = [a.feet()[0], b.feet()[0]];
            scx_num::fmath::hypot(p.x - q.x, p.y - q.y)
        });
        (told, moved)
    }

    #[test]
    fn a_foot_strays_no_farther_than_it_is_told() {
        for transpose in [false, true] {
            // an extrusion, its rulings of one length and of two, the second no crossing's reason
            for tip in [[1., 1., 10.], [1., 1., 9.]] {
                let (told, moved) = told_and_true(&between(tip, transpose, 0.0));
                assert!(told.unwrap() < 1e-3 * ZONE, "{tip:?}: {told:?}");
                assert!(
                    moved.unwrap() <= told.unwrap(),
                    "{tip:?}: {moved:?} {told:?}"
                );
            }
            // only the arch's middle ruling leans, both its end ones are upright: its top rises by
            // 0.8 / 1.8 of that
            for lean in [1e-9, 1e-7, 3e-6, 3e-5, 1e-3] {
                let blend = between([1., 1. + lean, 10.], transpose, 0.0);
                let (told, moved) = told_and_true(&blend);
                let (moved, rise) = (moved.unwrap(), lean * 0.8 / 1.8);
                assert!(
                    (moved - rise).abs() < 1e-2 * rise + 1e-12,
                    "{lean}: {moved}"
                );
                assert!(
                    told.is_none_or(|by| by >= moved),
                    "{lean}: {told:?} {moved}"
                );
                if rise < 0.2 * ZONE {
                    assert!(told.unwrap() < 5.0 * rise + 1e-3 * ZONE, "{lean}: {told:?}");
                }
            }
        }
    }

    /// 2^33 mm out a coordinate rounds by up to 1e-6 mm, but Y keeps every digit there: the lean is
    /// the same, and no place far out may excuse it.
    #[test]
    fn a_lean_is_no_rounding_however_far_out_the_wall_stands() {
        for far in [0.0, 1e3, 1e6, 8_589_934_592.0] {
            for transpose in [false, true] {
                let (told, _) = told_and_true(&between([1., 1. + 3e-5, 10.], transpose, far));
                assert!(told.is_none_or(|by| by > ZONE), "{far}: {told:?}");
            }
        }
        // and a wall that does not lean is still told where the digits allow it
        let (told, _) = told_and_true(&between([1., 1., 10.], false, 1e3));
        assert!(told.unwrap() < 0.1 * ZONE, "{told:?}");
    }

    /// The weights are paid for by the block, a net that differs in its last pair in full, and a
    /// stop inside the row is seen.
    #[test]
    fn a_long_row_of_weights_is_paid_and_stopped() {
        let n = 1000;
        let mut knots = vec![0.0];
        knots.extend((0..n).map(f64::from));
        knots.push(f64::from(n - 1));
        let points = [0.0, 10.0].map(|z| (0..n).map(move |i| [f64::from(i), 0.0, z]));
        let points: Vec<_> = points.into_iter().flatten().collect();
        let row = points.len() / 2;
        let mut w = vec![1.0; 2 * row];
        w[2 * row - 1] = 1.5;
        let net = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, knots).unwrap(),
            Net::new(2, row, points).unwrap(),
            Some(Net::new(2, row, w).unwrap()),
        )
        .unwrap();
        assert_eq!(held(&net, Vec3::Z), Some(1));
        let blocks = row.div_ceil(BLOCK) as u64;
        let read = |grant: u64, stop_after: u64| {
            let (mut budget, stop, mut paid) = (Budget::new(grant), Stop::new(), 0);
            let read = evenly_run(&net, 1, || {
                if paid == stop_after {
                    stop.set();
                }
                paid += 1;
                stop.check()?;
                Ok(budget.charge(1)?)
            });
            (read, paid)
        };
        assert!(matches!(read(blocks, u64::MAX), (Ok(false), p) if p == blocks));
        let short = read(blocks - 1, u64::MAX);
        assert!(matches!(short, (Err(TraceError::Exhausted(_)), _)));
        assert!(matches!(read(blocks, 3), (Err(TraceError::Stopped), 4)));
    }
}
