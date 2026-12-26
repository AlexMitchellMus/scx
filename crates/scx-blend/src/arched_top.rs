// Written for solidcorex. Apache-2.0.
//! How much a blend all round a plane face leaves of it where the face's loop holds arcs (issue
//! #636): the lens two round posts have in common, a D, a plate with bowed ends. The polygon's
//! rule ([`crate::taken_whole`]) for the shapes its linear programme does not read.
//!
//! Read is a face of one loop, each edge a line or a circle's arc bowed out of it, the face
//! within every one of their half planes and discs, so it is what these have in common; and each
//! edge's wall a plane or a cylinder square to the face. Beside such a wall a round of `r` and a
//! chamfer of setback `r` both stand `r` in from the edge, so what a blend of `s` all round leaves
//! is where every edge is at least `s` away, and the largest size that leaves some of it is the
//! radius of the largest circle in the face:
//!
//! `best = max over q of min over i of g_i(q)`, `g_i = R_i - |q - c_i|`, or `a_i . q + b_i`.
//!
//! Each `g_i` is concave. Two edges alone hold the circle where it touches them at the two ends of
//! a diameter: on the line of two centres, on the perpendicular to a line through a centre, half
//! way between two parallel lines. That is the largest for these two, so it is the face's once no
//! other edge is nearer. Otherwise three hold it, and Newton's steps on the programme of the lines
//! tangent there find it.
//!
//! At the bound the blends are built each alone and intersected, as a polygon's
//! ([`crate::taken_whole`]). The two that hold the circle touch there along one tangent; between two
//! arcs' rounds `scx_ssi` has the section in closed form.
//!
//! A circle or a line split into several edges is one side, so the search is over the few that differ;
//! it and the reads of the face are charged and stop when asked.
//!
//! Of what a size `best - left` leaves, `left` is the largest circle's radius, and the area of a
//! convex region is no more than that radius times its length round.

use std::f64::consts::PI;

use scx_brep::{Brep, EdgeShape, FaceId, Use};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::InsertError;
use crate::flat::line_of;

/// An edge as it bounds the face, in the face's own axes.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `a . q + b >= 0`, `a` a unit.
    Line([f64; 3]),
    /// Within `radius` of the centre.
    Arc([f64; 2], f64),
}

impl Side {
    /// How far within the side `q` is.
    fn within(&self, q: [f64; 2]) -> f64 {
        match *self {
            Self::Line([ax, ay, b]) => ax * q[0] + ay * q[1] + b,
            Self::Arc(c, r) => r - fmath::hypot(q[0] - c[0], q[1] - c[1]),
        }
    }

    /// Whether the two are one line or one circle, to the rounding.
    fn same(&self, o: &Self) -> bool {
        let alike = |a: f64, b: f64, size: f64| (a - b).abs() <= gamma(256) * size;
        match (*self, *o) {
            (Self::Line([ax, ay, b]), Self::Line([cx, cy, d])) => {
                alike(ax, cx, 1.0) && alike(ay, cy, 1.0) && alike(b, d, 1.0 + b.abs())
            }
            (Self::Arc(c, r), Self::Arc(d, q)) => {
                let size = r + c[0].abs() + c[1].abs();
                alike(c[0], d[0], size) && alike(c[1], d[1], size) && alike(r, q, size)
            }
            _ => false,
        }
    }

    /// The line tangent to it on `q`'s side of its centre, as [`Side::Line`]'s; `None` at the
    /// centre.
    fn tangent(&self, q: [f64; 2]) -> Option<[f64; 3]> {
        match *self {
            Self::Line(l) => Some(l),
            Self::Arc(c, r) => {
                let [x, y] = [c[0] - q[0], c[1] - q[1]];
                let far = fmath::hypot(x, y);
                (far > 0.0).then(|| {
                    let (ax, ay) = (x / far, y / far);
                    [ax, ay, r - (ax * c[0] + ay * c[1])]
                })
            }
        }
    }
}

/// The largest circle in the face.
#[derive(Debug, Clone, Copy)]
struct Deepest {
    /// Its radius.
    best: f64,
    /// The two edges at the ends of its diameter where they alone hold it.
    pair: Option<[Side; 2]>,
}

/// A face read (module docs).
#[derive(Debug, Clone)]
pub(crate) struct Top {
    /// The largest size that leaves some of the face.
    pub(crate) best: f64,
    /// The largest accuracy of its edges.
    pub(crate) accuracy: f64,
    /// The least.
    least: f64,
    deepest: Deepest,
    /// The way round the face.
    round: f64,
    /// The least radius of its arcs.
    bow: f64,
    /// Whether two lines that run along one another hold its largest circle.
    pub(crate) strip: bool,
}

/// Where a size stands against the face's bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Fit {
    /// Some of the face is left.
    Short,
    /// Nothing of it but what is narrower than its edges' accuracy; with the width and the area
    /// of that, upper bounds.
    At {
        /// The width.
        width: f64,
        /// The area.
        area: f64,
    },
    /// Past the bound.
    Past,
}

impl Top {
    /// The face `f` of `body` on `plane` with the loop `uses`; `None` for any face the module does
    /// not read, a polygon and a disc with a split rim among them.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn of<'b>(
        body: &'b Brep,
        f: FaceId,
        plane: &Plane,
        uses: &[Use<'b>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let round_edge = |u: &Use<'b>| {
            let shape = u.edge().shape();
            matches!(
                shape,
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        };
        if uses.len() < 2 || !uses.iter().any(round_edge) {
            return Ok(None);
        }
        let frame = plane.frame();
        let (x, y, up) = (*frame.x(), *frame.y(), Vec3::from(frame.z()));
        let Some(first) = uses.first() else {
            return Ok(None);
        };
        let origin = first.start().point();
        let local = |p: Point3| [(p - origin).dot(x), (p - origin).dot(y)];
        let (mut sides, mut seen, mut round) = (Vec::new(), Vec::new(), 0.0);
        // each arc's middle and half its turn
        let mut bows: Vec<([f64; 2], [f64; 2], f64, f64)> = Vec::new();
        let (mut accuracy, mut least) = (0.0_f64, f64::INFINITY);
        for u in uses {
            stop.check()?;
            budget.charge(1)?;
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            let own = crate::chain::accuracy(body, edge);
            (accuracy, least) = (accuracy.max(own), least.min(own));
            let half = local(curve.point(interval.mid()));
            seen.extend([local(u.start().point()), half]);
            let wall = edge.fins().map(|x| x.face).find(|&g| g != f);
            let Some(wall) = wall.and_then(|g| body.face(g)) else {
                return Ok(None);
            };
            let wall = wall.surface();
            let length = curve
                .point(interval.min())
                .distance(curve.point(interval.max()));
            if let Curve::Circle(c) = curve {
                let Surface::Cylinder(w) = wall else {
                    return Ok(None);
                };
                let (o, r) = (c.frame().origin(), c.radius().mm());
                let z = Vec3::from(w.frame().z());
                let off = w.frame().origin() - o;
                let beside = (off - z * off.dot(z)).length() + (w.radius().mm() - r).abs();
                if !square(z, up, r, own) || beside > own {
                    return Ok(None);
                }
                let turn = (interval.max() - interval.min()).abs();
                bows.push((local(o), half, r, 0.5 * turn));
                sides.push(Side::Arc(local(o), r));
                round += r * turn;
            } else {
                let Some((at, along)) = line_of(curve, *interval, own) else {
                    return Ok(None);
                };
                let Surface::Plane(w) = wall else {
                    return Ok(None);
                };
                // the wall holds the line, so it is square where its normal lies in the face
                if !(length > own && w.frame().z().as_vec().dot(up).abs() * length <= own) {
                    return Ok(None);
                }
                let Some(inward) = up.cross(along).normalized() else {
                    return Ok(None);
                };
                let inward = Vec3::from(inward);
                let (ax, ay) = (inward.dot(x), inward.dot(y));
                let [px, py] = local(at);
                sides.push(Side::Line([ax, ay, -(ax * px + ay * py)]));
                round += length;
            }
        }
        // each line's normal toward the face
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = seen.len() as f64;
        let middle = seen
            .iter()
            .fold([0.0, 0.0], |m, c| [m[0] + c[0] / n, m[1] + c[1] / n]);
        for s in &mut sides {
            if let Side::Line(l) = s
                && Side::Line(*l).within(middle) < 0.0
            {
                *l = l.map(|v| -v);
            }
        }
        let sides = distinct(sides, budget, stop)?;
        let arcs = |s: &Side| match *s {
            Side::Arc(c, r) => Some((c, r)),
            Side::Line(_) => None,
        };
        let Some(first) = sides.iter().find_map(arcs) else {
            return Ok(None);
        };
        // the rim of one disc, however it is split, is a ball's or a dome's top
        let one = sides.iter().all(|s| {
            arcs(s).is_some_and(|(c, r)| {
                fmath::hypot(c[0] - first.0[0], c[1] - first.0[1]) + (r - first.1).abs() <= accuracy
            })
        });
        if one {
            return Ok(None);
        }
        // the face within every side: its corners, its edges' middles and each arc's place farthest
        // out of the side
        for s in &sides {
            stop.check()?;
            budget.charge((seen.len() + bows.len()) as u64)?;
            let holds = |q: [f64; 2]| s.within(q) >= -accuracy;
            if !(seen.iter().all(|&q| holds(q))
                && bows.iter().filter_map(|b| farthest(b, s)).all(holds))
            {
                return Ok(None);
            }
        }
        let bow = sides
            .iter()
            .filter_map(arcs)
            .fold(f64::INFINITY, |m, (_, r)| m.min(r));
        let Some(deepest) = deepest(&sides, middle, budget, stop)? else {
            return Ok(None);
        };
        let lines = |s: &Side| match *s {
            Side::Line(l) => Some(l),
            Side::Arc(..) => None,
        };
        budget.charge((sides.len() * sides.len()) as u64)?;
        let strip = sides.iter().filter_map(lines).enumerate().any(|(i, l)| {
            sides.iter().filter_map(lines).skip(i + 1).any(|m| {
                strip(l, m).is_some_and(|(half, ..)| half <= deepest.best * (1.0 + gamma(1024)))
            })
        });
        Ok(Some(Self {
            best: deepest.best,
            accuracy,
            least,
            deepest,
            round,
            bow,
            strip,
        }))
    }

    /// Whether the blends build at the bound itself: a chamfer's cones do, and a round's tubes
    /// where every one is a ring. A tube wider than its centre circle folds over at its middle,
    /// where the section at the bound is not found.
    pub(crate) fn builds(&self, rounds: bool) -> bool {
        !rounds || self.bow > 2.0 * self.best * (1.0 + gamma(1024))
    }

    /// Where `size` all round stands against the bound (as `taken_whole`'s `judged`).
    pub(crate) fn fit(&self, size: f64) -> Fit {
        let left = self.best - size;
        if (left.abs() - gamma(1024) * self.best).max(0.0) > self.least {
            return if left < 0.0 { Fit::Past } else { Fit::Short };
        }
        let left = left.max(0.0);
        let (width, round) = match self.deepest.pair {
            Some(pair) => (2.0 * left, self.across(pair, size, left)),
            None => (3.0 * left, self.round),
        };
        let area = left * round * (1.0 + gamma(1024)) + gamma(1024) * self.round * self.best;
        Fit::At { width, area }
    }

    /// The way round what `pair` leaves at `size`, `left` short of the bound: within a box over the
    /// chord where the two inner arcs cross.
    fn across(&self, pair: [Side; 2], size: f64, left: f64) -> f64 {
        let half = match pair {
            [Side::Arc(c, r), Side::Arc(o, q)] => {
                let d = fmath::hypot(o[0] - c[0], o[1] - c[1]);
                let (r, q) = (r - size, q - size);
                let x = 0.5 * (d + (r - q) * (r + q) / d);
                (r - x) * (r + x)
            }
            [Side::Arc(c, r), l @ Side::Line(_)] | [l @ Side::Line(_), Side::Arc(c, r)] => {
                let (r, x) = (r - size, l.within(c) - size);
                (r - x) * (r + x)
            }
            [Side::Line(_), Side::Line(_)] => return self.round,
        };
        (4.0 * (half.max(0.0).sqrt() + left)).min(self.round)
    }

    /// An upper bound on the volume between the blends of `size` and of the bound, on a body whose
    /// box is `extent` on its sides: each edge's own section between the two, square walls'
    /// (`taken_whole`'s `between`), all along the longest way a convex line goes in that box.
    pub(crate) fn between(&self, size: f64, rounds: bool, edges: usize, extent: Vec3) -> f64 {
        let (way, most) = ((self.best - size).abs(), self.best.max(size));
        let section = if rounds {
            2.0 * way * most * (1.0 - 0.25 * PI)
        } else {
            2.0 * way * (most + way)
        };
        #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
        let n = edges as f64;
        n * section * PI * extent.length() * (1.0 + gamma(1024))
    }
}

/// The place of an arc (its centre, its middle, its radius and half its turn) farthest out of `side`
/// where that is not one of its ends.
fn farthest(&(c, half, r, turn): &([f64; 2], [f64; 2], f64, f64), side: &Side) -> Option<[f64; 2]> {
    let [x, y] = match *side {
        Side::Line([ax, ay, _]) => [-ax, -ay],
        Side::Arc(o, _) => [c[0] - o[0], c[1] - o[1]],
    };
    let far = fmath::hypot(x, y);
    let [mx, my] = [half[0] - c[0], half[1] - c[1]];
    let off = fmath::atan2((x * my - y * mx).abs(), x * mx + y * my);
    (far > 0.0 && off < turn).then(|| [c[0] + x / far * r, c[1] + y / far * r])
}

/// Whether the axis `z` of a wall of radius `r` stands square to a face of normal `up`: over the
/// radius it leans by no more than `near`.
fn square(z: Vec3, up: Vec3, r: f64, near: f64) -> bool {
    z.cross(up).length() * r <= near
}

/// How often [`along`] takes a third off.
const THIRDS: u32 = 200;

/// The sides compared between two looks at the stop.
const POLL: usize = 1024;

/// The sides that differ: the parts of one circle or one line are one.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each two compared.
fn distinct(sides: Vec<Side>, budget: &mut Budget, stop: &Stop) -> Result<Vec<Side>, InsertError> {
    let mut own: Vec<Side> = Vec::new();
    for s in sides {
        stop.check()?;
        budget.charge(own.len() as u64)?;
        let mut known = false;
        for some in own.chunks(POLL) {
            stop.check()?;
            if some.iter().any(|o| o.same(&s)) {
                known = true;
                break;
            }
        }
        if !known {
            own.push(s);
        }
    }
    Ok(own)
}

/// The highest vertex `[x, y, rho]` over three of `lines` that all of them allow; none over zero is
/// `[0, 0, 0]`.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each three, and one for each line where all are asked.
fn highest(lines: &[[f64; 4]], budget: &mut Budget, stop: &Stop) -> Result<[f64; 3], InsertError> {
    let mut top = [0.0; 3];
    crate::taken_whole::each_vertex(lines, |v| {
        stop.check()?;
        budget.charge(1)?;
        if v[2] > top[2] {
            budget.charge(lines.len() as u64)?;
            if crate::taken_whole::feasible(lines, v) {
                top = v;
            }
        }
        Ok::<(), InsertError>(())
    })?;
    Ok(top)
}

/// Newton's steps on the three edges that hold the circle: each doubles the digits.
const TANGENTS: usize = 12;

/// The largest circle within all the `sides` (module docs), sought from `middle`.
///
/// # Errors
///
/// A spent budget or a stop: a unit for each side and each three asked.
fn deepest(
    sides: &[Side],
    middle: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Deepest>, InsertError> {
    let all = sides.len() as u64;
    let held = |best: f64, q: [f64; 2]| {
        let near = gamma(4096) * (best + fmath::hypot(q[0], q[1]));
        best > 0.0 && sides.iter().all(|s| s.within(q) >= best - near)
    };
    for (i, a) in sides.iter().enumerate() {
        for b in sides.iter().skip(i + 1) {
            stop.check()?;
            budget.charge(1)?;
            let found = match [*a, *b] {
                [Side::Line(l), Side::Line(m)] => match strip(l, m) {
                    Some((best, at, run)) => {
                        budget.charge(all * u64::from(THIRDS))?;
                        along(sides, at, run).map(|q| (best, q))
                    }
                    None => None,
                },
                pair => diameter(pair),
            };
            let Some((best, q)) = found else { continue };
            budget.charge(all)?;
            if held(best, q) {
                return Ok(Some(Deepest {
                    best,
                    pair: Some([*a, *b]),
                }));
            }
        }
    }
    let (mut q, mut last) = (middle, f64::INFINITY);
    for _ in 0..TANGENTS {
        budget.charge(all)?;
        let lines: Option<Vec<[f64; 4]>> = sides
            .iter()
            .map(|s| s.tangent(q).map(|[ax, ay, b]| [ax, ay, b, 1.0]))
            .collect();
        let Some(lines) = lines else { return Ok(None) };
        let [x, y, best] = highest(&lines, budget, stop)?;
        if best.is_nan() || best <= 0.0 {
            return Ok(None);
        }
        q = [x, y];
        budget.charge(all)?;
        if (best - last).abs() <= gamma(1024) * best && held(best, q) {
            return Ok(Some(Deepest { best, pair: None }));
        }
        last = best;
    }
    Ok(None)
}

/// The largest circle between two sides, one an arc, and its centre: on the line of the two
/// centres, or on the perpendicular through the one. `None` where one side holds it alone.
fn diameter(pair: [Side; 2]) -> Option<(f64, [f64; 2])> {
    match pair {
        [Side::Arc(c, r), Side::Arc(o, s)] => {
            let (x, y) = (o[0] - c[0], o[1] - c[1]);
            let d = fmath::hypot(x, y);
            let (best, on) = (0.5 * (r + s - d), 0.5 * (d + r - s));
            (d > 0.0 && on >= 0.0 && on <= d)
                .then(|| (best, [c[0] + x / d * on, c[1] + y / d * on]))
        }
        [Side::Arc(c, r), l @ Side::Line([ax, ay, _])]
        | [l @ Side::Line([ax, ay, _]), Side::Arc(c, r)] => {
            let best = 0.5 * (r + l.within(c));
            (best <= r).then(|| (best, [c[0] + ax * (r - best), c[1] + ay * (r - best)]))
        }
        [Side::Line(_), Side::Line(_)] => None,
    }
}

/// Half the way between two lines that run along one another, facing, with a place on the line
/// half way and its direction.
fn strip(l: [f64; 3], m: [f64; 3]) -> Option<(f64, [f64; 2], [f64; 2])> {
    let turn = l[0] * m[1] - l[1] * m[0];
    let facing = l[0] * m[0] + l[1] * m[1] < 0.0;
    (facing && turn.abs() <= gamma(1024)).then(|| {
        let best = 0.5 * (l[2] + m[2]);
        let to = best - l[2];
        (best, [l[0] * to, l[1] * to], [-l[1], l[0]])
    })
}

/// The place on the line through `at` along `run` where the nearest of the `sides` is farthest: the
/// least of concave functions, so halved to it by thirds from the ends of all the sides.
fn along(sides: &[Side], at: [f64; 2], run: [f64; 2]) -> Option<[f64; 2]> {
    let on = |t: f64| [at[0] + run[0] * t, at[1] + run[1] * t];
    let nearest = |t: f64| {
        sides
            .iter()
            .map(|s| s.within(on(t)))
            .fold(f64::INFINITY, f64::min)
    };
    // an arc bounds the line on both sides
    let (mut lo, mut hi) = sides.iter().find_map(|s| match *s {
        Side::Arc(c, r) => {
            let t = (c[0] - at[0]) * run[0] + (c[1] - at[1]) * run[1];
            Some((t - r, t + r))
        }
        Side::Line(_) => None,
    })?;
    for _ in 0..THIRDS {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if nearest(a) < nearest(b) {
            lo = a;
        } else {
            hi = b;
        }
    }
    Some(on(0.5 * (lo + hi)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// The arcs `[centre, from, turn]` of radius ten, each in `n` parts, 5 high.
    fn prism(arcs: &[([f64; 2], f64, f64)], n: u32) -> Brep {
        let ways: Vec<([f64; 2], f64, f64)> = arcs
            .iter()
            .flat_map(|&(c, from, turn)| {
                (0..n).map(move |i| {
                    let at = |k: u32| from + turn * f64::from(k) / f64::from(n);
                    (c, at(i), at(i + 1))
                })
            })
            .collect();
        let start = |&(c, a, _): &([f64; 2], f64, f64)| {
            Point2::new(c[0] + 10.0 * fmath::cos(a), c[1] + 10.0 * fmath::sin(a))
        };
        let count = ways.len();
        let segments = (0..count)
            .map(|i| {
                let (p, q) = (start(&ways[i]), start(&ways[(i + 1) % count]));
                let [x, y] = ways[i].0;
                Segment::arc(Point2::new(x, y), p, q, Sense::Forward)
            })
            .collect();
        let doc = scx_brep::Document::default();
        let region = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body
    }

    /// The top face read within `limit`, with the work it took.
    fn read(b: &Brep, limit: u64, stop: &Stop) -> (Result<Option<Top>, InsertError>, u64) {
        let top = b.faces().find_map(|f| {
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            (p.frame().origin().z > 4.0).then_some((f, p))
        });
        let (f, plane) = top.unwrap();
        let uses: Vec<Use<'_>> = f.loops().next().unwrap().uses().collect();
        let mut budget = Budget::new(limit);
        let read = Top::of(b, f.id(), plane, &uses, &mut budget, stop);
        (read, budget.used())
    }

    /// A disc's rim in 1,000 arcs is told from a top in a few units an arc, and a lens of as many
    /// has the bound of its two circles in as few; a tight allowance and a stop end either.
    #[test]
    fn a_split_outline_is_read_in_a_few_units_an_arc() {
        let half = fmath::acos(0.9);
        let disc = prism(&[([0.0; 2], 0.0, 2.0 * PI)], 1000);
        let lens = prism(
            &[
                ([0.0; 2], -half, 2.0 * half),
                ([18.0, 0.0], PI - half, 2.0 * half),
            ],
            500,
        );
        for (b, best) in [(&disc, None), (&lens, Some(1.0))] {
            let (top, work) = read(b, u64::MAX, &Stop::new());
            let top = top.unwrap();
            assert_eq!(top.is_some(), best.is_some());
            if let (Some(top), Some(best)) = (&top, best) {
                assert!((top.best - best).abs() < 1e-12, "{}", top.best);
            }
            assert!((1000..10_000).contains(&work), "{work}");
            for limit in [0, 1, 500, work - 1] {
                let (short, used) = read(b, limit, &Stop::new());
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
                assert!(used <= work, "{used} of {limit}");
            }
            let stop = Stop::new();
            stop.set();
            let (stopped, used) = read(b, u64::MAX, &stop);
            assert!(matches!(stopped, Err(InsertError::Stopped)));
            assert_eq!(used, 0);
        }
    }
    /// The two searches over the sides look at the stop themselves, whatever they find: sides that
    /// all differ, and lines of which no three meet in one place.
    #[test]
    fn the_searches_over_the_sides_stop_when_asked() {
        let sides: Vec<Side> = (0..50_u32)
            .map(|i| Side::Arc([f64::from(i), 0.0], 100.0))
            .collect();
        let lines: Vec<[f64; 4]> = (0..50_u32).map(|i| [1.0, 0.0, f64::from(i), 1.0]).collect();
        let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
        let own = distinct(sides.clone(), &mut budget, &stop).unwrap();
        assert_eq!((own.len(), budget.used()), (50, 1225));
        assert_eq!(highest(&lines, &mut budget, &stop).unwrap(), [0.0; 3]);
        assert_eq!(budget.used(), 1225 + 19_600);
        stop.set();
        let told = distinct(sides, &mut budget, &stop);
        assert!(matches!(told, Err(InsertError::Stopped)));
        let told = highest(&lines, &mut budget, &stop);
        assert!(matches!(told, Err(InsertError::Stopped)));
        assert_eq!(budget.used(), 1225 + 19_600);
    }
}
