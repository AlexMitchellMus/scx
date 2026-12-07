// Written for solidcorex. Apache-2.0.
//! Whether a spline sheet thickened does not meet itself (research 88 rows `PF655`, `PF509`).
//!
//! The thickened solid of a sheet on one surface `S` is the image of the sheet's uv region
//! and its heights under `P(u, v, s) = S(u, v) + s N(u, v)`, `N` the unit normal. Where `P`
//! is one to one on a box that holds them, the two layers and every wall between them, the
//! boundary of that image, meet only in their shared edges: no pair of faces is left to ask,
//! nor a face against itself. The faces share whole edges, some at a small angle, which a
//! search for crossings of two surfaces has to follow from end to end.
//!
//! **The proof** is by cells of the uv box, each with every height, over every pair of cells
//! (a cell with itself too). A pair is done when
//!
//! - the images lie apart along the line of the cells' middles, or along its part square to
//!   the cells' normals; or
//! - `P`'s derivative over the box round both, interval by interval, is regular
//!   ([`scx_algo::krawczyk::contraction`] below 1): the difference of two images is a matrix
//!   of that box times the difference of the two arguments.
//!
//! Otherwise both cells are halved. In a closed direction the box round both may also run
//! across the seam. The derivative is regular up to the least radius of curvature, so a sheet
//! is refused there and not at a fraction of it. A cell whose middle is past it, the
//! derivative's determinant of the other sign, ends the search. So does a second point found
//! with the image of one over the sheet's middle or a side's, asked first.
//!
//! The solid's own faces are within the resolution's approximation tolerance of that
//! boundary (`crate::spline_rim`), not on it.

use scx_algo::krawczyk::{contraction, inverse3};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::patch::Jet;

use crate::error::OffsetError;

/// The most times a cell is halved, about a thousandth of a sheet each way, and the most
/// pairs asked: a parabolic trough thickened to 0.975 of its least radius takes 30 000, to
/// 0.75 of it 200.
const HALVINGS: u32 = 20;
const PAIRS: u32 = 1 << 15;

/// A second point with the same image ([`Sweep::meets`]), in parts of the box: the last step
/// to it, how far inside it is, and how far from the first. The step's square, the error left,
/// and the rounding are far below the other two.
const SETTLED: f64 = 1e-6;
const INSIDE: f64 = 1e-6;
const AWAY: f64 = 1e-2;
const NEWTON: u32 = 8;

/// What a proof is made of (module docs).
struct Sweep<'s> {
    surface: &'s Surface,
    domain: [Ivl; 2],
    closed: [bool; 2],
    /// The heights along the surface's natural normal.
    heights: Ivl,
    knots: [Vec<f64>; 2],
    cells: Vec<Cell>,
}

/// A part of the uv box.
struct Cell {
    uv: [Ivl; 2],
    halvings: u32,
    halves: Option<[usize; 2]>,
    /// The middle's point.
    at: Vec3<Ivl>,
    /// How much the derivatives change across the box in each parameter, relative.
    bends: [f64; 2],
    /// The middle's [`Frame::room`]; infinite where its normal is not known to be.
    room: f64,
    /// `None` where the normal is not known to be.
    over: Option<Frame>,
    /// The unit normal at the middle; `None` where it is not known to be.
    up: Option<Vec3<Ivl>>,
}

/// The sheet's derivatives over a box: `S_u`, `S_v`, the unit normal and its derivatives.
#[derive(Clone, Copy)]
struct Frame {
    tangents: [Vec3<Ivl>; 2],
    normal: Vec3<Ivl>,
    turns: [Vec3<Ivl>; 2],
}

fn mid(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}

fn mag(v: Vec3<Ivl>) -> f64 {
    v.x.mag().max(v.y.mag()).max(v.z.mag())
}

fn times(v: Vec3<Ivl>, s: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * s)
}

fn along(d: Vec3, v: Vec3<Ivl>) -> Ivl {
    v.x.times_point(d.x) + v.y.times_point(d.y) + v.z.times_point(d.z)
}

fn half(x: Ivl) -> f64 {
    (x.hi - x.lo) / 2.0
}

/// The meet of two enclosures of one quantity (the first where rounding leaves them apart).
fn meet(a: Ivl, b: Ivl) -> Ivl {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { Ivl::new(lo, hi) } else { a }
}

fn apart(a: Ivl, b: Ivl) -> bool {
    a.hi < b.lo || b.hi < a.lo
}

impl Frame {
    /// `None` where the normal is not known to be.
    fn of(j: &Jet) -> Option<Self> {
        let n = j.normal();
        let len = n.norm();
        let normal = n.unit()?;
        let turn = |d: Vec3<Ivl>| {
            let lean = normal.dot(d);
            (d - times(normal, lean)).map(|x| x / len)
        };
        let turns = [
            turn(j.suu.cross(j.sv) + j.su.cross(j.suv)),
            turn(j.suv.cross(j.sv) + j.su.cross(j.svv)),
        ];
        Some(Self {
            tangents: [j.su, j.sv],
            normal,
            turns,
        })
    }

    /// The frame with its normal narrowed to the meet of the box's and `centre`'s (the normal
    /// at the box's middle) moved by the turns over the box, `half` each way from it: each
    /// an enclosure of the normal over the box (the mean value theorem), so their meet is
    /// one too (row `PF1951`).
    fn narrowed(self, centre: Vec3<Ivl>, half: [Ivl; 2]) -> Self {
        let [tu, tv] = self.turns;
        let [du, dv] = half;
        let moved = centre + times(tu, du) + times(tv, dv);
        Self {
            normal: Vec3::new(
                meet(self.normal.x, moved.x),
                meet(self.normal.y, moved.y),
                meet(self.normal.z, moved.z),
            ),
            ..self
        }
    }

    /// The derivative of `P` over the box and `heights`, its columns the parameters'.
    fn columns(&self, heights: Ivl) -> [Vec3<Ivl>; 3] {
        let [a, b] = self.tangents;
        let [p, q] = self.turns;
        [a + times(p, heights), b + times(q, heights), self.normal]
    }

    /// Whether every matrix of the box is regular, so that `P` is one to one on it.
    fn is_regular(&self, heights: Ivl) -> bool {
        let columns = self.columns(heights);
        // each unknown in the unit that moves the image by one
        let units = columns.map(|c| 1.0 / mid(c).length());
        if !units.iter().all(|u| u.is_finite()) {
            return false;
        }
        let [a, b, n] = columns;
        let [p, q, r] = units;
        let scaled = [(a, p), (b, q), (n, r)].map(|(c, u)| c.map(|x| x.times_point(u)));
        let Some(y) = inverse3(scaled.map(mid)) else {
            return false;
        };
        let rows = [
            scaled.map(|c| c.x),
            scaled.map(|c| c.y),
            scaled.map(|c| c.z),
        ];
        contraction(&y, &rows).1 < 1.0
    }

    /// No less than the least determinant of `P`'s derivative at an end of `heights`, over
    /// the sheet's own, at some point of the box: below 0, `P` is turned inside out there.
    fn room(&self, heights: Ivl) -> f64 {
        let [a, b] = self.tangents;
        let own = a.cross(b).dot(self.normal);
        let at = |s| {
            let [a, b, n] = self.columns(Ivl::from(s));
            (a.cross(b).dot(n) / own).hi
        };
        at(heights.lo).min(at(heights.hi))
    }
}

impl Sweep<'_> {
    fn box_over(&self, uv: [Ivl; 2]) -> Option<Jet> {
        let [u, v] = uv;
        self.surface
            .jet_over(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?)
    }

    fn cell(&mut self, uv: [Ivl; 2], halvings: u32) -> Option<usize> {
        let j = self.box_over(uv)?;
        let (a, b) = (mag(j.su), mag(j.sv));
        let bends = [
            half(uv[0]) * (mag(j.suu) / a + mag(j.suv) / b),
            half(uv[1]) * (mag(j.suv) / a + mag(j.svv) / b),
        ];
        let middle = self.box_over(uv.map(|x| Ivl::from(x.mid())))?;
        let centre = Frame::of(&middle);
        let room = centre.map_or(f64::INFINITY, |f| f.room(self.heights));
        self.cells.push(Cell {
            uv,
            halvings,
            halves: None,
            at: middle.p,
            bends,
            room,
            over: Frame::of(&j).map(|f| {
                centre.map_or(f, |c| {
                    f.narrowed(c.normal, uv.map(|x| x - Ivl::from(x.mid())))
                })
            }),
            up: centre.map(|f| f.normal),
        });
        Some(self.cells.len() - 1)
    }

    /// The two halves of a cell, across the parameter its derivatives change most in, at the
    /// knot nearest its middle if it holds one.
    fn halves(&mut self, at: usize) -> Option<[usize; 2]> {
        let cell = self.cells.get(at)?;
        if let Some(h) = cell.halves {
            return Some(h);
        }
        let halvings = cell.halvings + 1;
        if halvings > HALVINGS {
            return None;
        }
        let [u, v] = cell.uv;
        let [p, q] = cell.bends;
        let across_u = p >= q;
        let (x, knots) = if across_u {
            (u, &self.knots[0])
        } else {
            (v, &self.knots[1])
        };
        let m = x.mid();
        let cut = knots
            .iter()
            .copied()
            .filter(|k| x.lo < *k && *k < x.hi)
            .min_by(|a, b| (a - m).abs().total_cmp(&(b - m).abs()))
            .unwrap_or(m);
        let (low, high) = (Ivl::new(x.lo, cut), Ivl::new(cut, x.hi));
        let parts = if across_u {
            [[low, v], [high, v]]
        } else {
            [[u, low], [u, high]]
        };
        let halves = [
            self.cell(parts[0], halvings)?,
            self.cell(parts[1], halvings)?,
        ];
        self.cells.get_mut(at)?.halves = Some(halves);
        Some(halves)
    }

    /// The ranges of one parameter round two: the range round both, and in a closed parameter
    /// the two that run from them to its ends.
    fn round(&self, axis: usize, a: Ivl, b: Ivl) -> [Option<[Ivl; 2]>; 2] {
        let d = self.domain.get(axis).copied().unwrap_or(a);
        let (low, high) = if a.lo <= b.lo { (a, b) } else { (b, a) };
        let closed = self.closed.get(axis) == Some(&true);
        [
            Some([a.hull(b); 2]),
            closed.then(|| [Ivl::new(d.lo, low.hi), Ivl::new(high.lo, d.hi)]),
        ]
    }

    /// Whether `P` is one to one over a box round both cells.
    fn joined(&self, a: &Cell, b: &Cell) -> bool {
        let us = self.round(0, a.uv[0], b.uv[0]);
        let vs = self.round(1, a.uv[1], b.uv[1]);
        us.iter().flatten().any(|u| {
            vs.iter().flatten().any(|v| {
                let parts = distinct(u)
                    .iter()
                    .flat_map(|x| distinct(v).iter().map(|y| self.box_over([*x, *y])));
                parts
                    .reduce(|a, b| Some(a?.hull(&b?)))
                    .flatten()
                    .and_then(|j| Frame::of(&j))
                    .is_some_and(|f| f.is_regular(self.heights))
            })
        })
    }

    /// Whether the cells' images lie apart along a direction (module docs).
    fn parted(&self, a: &Cell, b: &Cell) -> bool {
        let (Some(f), Some(g)) = (a.over, b.over) else {
            return false;
        };
        let line = mid(b.at) - mid(a.at);
        let up = mid(f.normal) + mid(g.normal);
        let lean = line.dot(up) / up.dot(up);
        [line - up * lean, line].into_iter().any(|d| {
            // The normal over the cell: the box's narrowed by the middle's ([`Frame::narrowed`]),
            // met again with the middle's moved along `d` alone, which keeps the dependence.
            let reach = |c: &Cell, f: &Frame| {
                let [u, v] = c.uv.map(|x| x - Ivl::from(x.mid()));
                let [p, q] = f.tangents;
                let boxed = along(d, f.normal);
                let leans = c.up.map_or(boxed, |n| {
                    let [tu, tv] = f.turns;
                    meet(boxed, along(d, n) + along(d, tu) * u + along(d, tv) * v)
                });
                along(d, c.at) + along(d, p) * u + along(d, q) * v + leans * self.heights
            };
            apart(reach(a, &f), reach(b, &g))
        })
    }

    /// The sheet's derivatives at a uv and its point.
    fn at(&self, uv: [f64; 2]) -> Option<(Vec3, Frame)> {
        let within = |x: f64, d: Ivl| d.lo <= x && x <= d.hi;
        if !(within(uv[0], self.domain[0]) && within(uv[1], self.domain[1])) {
            return None;
        }
        let j = self.box_over(uv.map(Ivl::from))?;
        Some((mid(j.p), Frame::of(&j)?))
    }

    /// Whether the ends of the heights over the middle of the sheet or of one of its sides are
    /// also the image of another point, found by Newton's method from each of the other four:
    /// a sheet open by too little, or passing through itself.
    fn meets(&self) -> bool {
        let [u, v] = self.domain;
        let (a, b) = (u.mid(), v.mid());
        let from = [[u.lo, b], [u.hi, b], [a, v.lo], [a, v.hi], [a, b]]
            .map(|uv| self.at(uv).map(|(p, f)| (uv, p, f)));
        from.iter().enumerate().any(|(i, x)| {
            let Some((uv, p, f)) = x else { return false };
            [self.heights.lo, self.heights.hi].into_iter().any(|s| {
                let to = *p + mid(f.normal) * s;
                let mut others = from.iter().enumerate().filter(|(j, _)| *j != i);
                s != 0.0
                    && others.any(|(_, y)| y.as_ref().is_some_and(|y| self.hits(to, *uv, y, s)))
            })
        })
    }

    /// Whether `P` takes a point well inside the box, and not the one over `own`, to `to`:
    /// Newton's method from the height `s` over a uv.
    fn hits(&self, to: Vec3, own: [f64; 2], from: &([f64; 2], Vec3, Frame), mut s: f64) -> bool {
        let (mut uv, mut p, mut f) = *from;
        let [w, h] = self.domain.map(|d| d.hi - d.lo);
        let tall = self.heights.hi - self.heights.lo;
        for _ in 0..NEWTON {
            let [a, b, n] = f.columns(Ivl::from(s)).map(mid);
            let miss = to - (p + n * s);
            let det = a.cross(b).dot(n);
            let step = [
                miss.cross(b).dot(n) / det,
                a.cross(miss).dot(n) / det,
                a.cross(b).dot(miss) / det,
            ];
            uv = [uv[0] + step[0], uv[1] + step[1]];
            s += step[2];
            let Some((q, g)) = self.at(uv) else {
                return false;
            };
            (p, f) = (q, g);
            if step[0].abs() <= SETTLED * w
                && step[1].abs() <= SETTLED * h
                && step[2].abs() <= SETTLED * tall
            {
                let inside = |x: f64, d: Ivl| {
                    let edge = INSIDE * (d.hi - d.lo);
                    d.lo + edge < x && x < d.hi - edge
                };
                // a closed parameter's ends are one point
                let away = |k: usize, x: f64, own: f64, len: f64| {
                    let d = (x - own).abs();
                    let d = if self.closed.get(k) == Some(&true) {
                        d.min(len - d)
                    } else {
                        d
                    };
                    d > AWAY * len
                };
                return inside(uv[0], self.domain[0])
                    && inside(uv[1], self.domain[1])
                    && inside(s, self.heights)
                    && (away(0, uv[0], own[0], w) || away(1, uv[1], own[1], h));
            }
        }
        false
    }

    /// Whether `P` is proved one to one (module docs).
    fn proved(&mut self, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
        let Some(root) = self.cell(self.domain, 0) else {
            return Ok(false);
        };
        if self.cells.get(root).is_some_and(|c| c.room >= 0.0) && self.meets() {
            return Ok(false);
        }
        // Every cell with itself first: a sheet that folds is refused before a pair is asked,
        // and the half with the less room first, so a fold is come upon soon.
        let mut alone = vec![root];
        let mut left = Vec::new();
        while let Some(i) = alone.pop() {
            step(budget, stop)?;
            let Some(cell) = self.cells.get(i) else {
                return Ok(false);
            };
            if cell.room < 0.0 {
                return Ok(false);
            }
            if cell.over.is_some_and(|f| f.is_regular(self.heights)) {
                continue;
            }
            let Some([p, q]) = self.halves(i) else {
                return Ok(false);
            };
            let room = |i: usize| self.cells.get(i).map(|c| c.room);
            alone.extend(if room(p) <= room(q) { [q, p] } else { [p, q] });
            left.push((p, q));
        }
        let mut asked = 0;
        while let Some((i, j)) = left.pop() {
            asked += 1;
            if asked > PAIRS {
                eprintln!("LO26 pairs out");
                return Ok(false);
            }
            step(budget, stop)?;
            let (Some(a), Some(b)) = (self.cells.get(i), self.cells.get(j)) else {
                return Ok(false);
            };
            if self.parted(a, b) || self.joined(a, b) {
                continue;
            }
            let (Some(p), Some(q)) = (self.halves(i), self.halves(j)) else {
                return Ok(false);
            };
            left.extend(p.into_iter().flat_map(|x| q.map(|y| (x, y))));
        }
        eprintln!("LO26 proved in {asked} pairs, {} cells", self.cells.len());
        Ok(true)
    }
}

fn step(budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// One of two equal boxes, or both.
fn distinct(x: &[Ivl; 2]) -> &[Ivl] {
    let [a, b] = x;
    if a == b { core::slice::from_ref(a) } else { x }
}

/// Whether the sheet on `net`, over its whole domain and closed in the parameters `closed`,
/// is proved not to meet itself thickened over `heights` along its natural normal (module
/// docs). `false` where it does and where the proof is not found.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
pub(crate) fn one_to_one(
    net: NurbsSurface<3>,
    closed: [bool; 2],
    heights: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let d = net.domain();
    let knots = [ParamAxis::U, ParamAxis::V].map(|a| net.knots(a).to_vec());
    let surface = Surface::Nurbs(std::sync::Arc::new(net));
    Sweep {
        surface: &surface,
        domain: [
            Ivl::new(d.min().x, d.max().x),
            Ivl::new(d.min().y, d.max().y),
        ],
        closed,
        heights: Ivl::new(heights[0], heights[1]),
        knots,
        cells: Vec::new(),
    }
    .proved(budget, stop)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// The parabolic trough `z = x^2 / 8 - 2` over `y` in `[0, 10]` (least radius 4).
    fn trough() -> Surface {
        let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
        let pts: Vec<[f64; 3]> = [row(-4.0, 2.0), row(0.0, -2.0), row(4.0, 2.0)]
            .iter()
            .flatten()
            .copied()
            .collect();
        let s = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(s))
    }

    fn jet(s: &Surface, [u0, v0, u1, v1]: [f64; 4]) -> Jet {
        s.jet_over(Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
            .unwrap()
    }

    #[test]
    fn meet_of_enclosures_is_their_overlap() {
        let m = meet(Ivl::new(0.0, 2.0), Ivl::new(1.0, 3.0));
        assert_eq!((m.lo, m.hi), (1.0, 2.0));
        // apart by rounding only: the first is kept
        let m = meet(Ivl::new(0.0, 1.0), Ivl::new(1.5, 2.0));
        assert_eq!((m.lo, m.hi), (0.0, 1.0));
    }

    /// The narrowed normal of a box (row `PF1951`) holds the normal at every sampled point of
    /// it and lies inside the box's own enclosure, narrower across the bend.
    #[test]
    fn a_narrowed_normal_encloses_the_box_and_is_tighter() {
        let s = trough();
        let b = [0.3, 0.2, 0.45, 0.6];
        let boxed = Frame::of(&jet(&s, b)).unwrap();
        let (um, vm) = ((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0);
        let centre = Frame::of(&jet(&s, [um, vm, um, vm])).unwrap().normal;
        let half = [
            Ivl::new(b[0], b[2]) - Ivl::from(um),
            Ivl::new(b[1], b[3]) - Ivl::from(vm),
        ];
        let n = boxed.narrowed(centre, half).normal;
        for i in 0..=10 {
            for k in 0..=10 {
                let u = b[0] + (b[2] - b[0]) * f64::from(i) / 10.0;
                let v = b[1] + (b[3] - b[1]) * f64::from(k) / 10.0;
                let at = mid(Frame::of(&jet(&s, [u, v, u, v])).unwrap().normal);
                for (x, c) in [(at.x, n.x), (at.y, n.y), (at.z, n.z)] {
                    assert!(c.lo <= x && x <= c.hi, "{x} outside {c:?} at {u}, {v}");
                }
            }
        }
        let width = |x: Ivl| x.hi - x.lo;
        for (a, o) in [
            (n.x, boxed.normal.x),
            (n.y, boxed.normal.y),
            (n.z, boxed.normal.z),
        ] {
            assert!(o.lo <= a.lo && a.hi <= o.hi);
        }
        let pairs = [
            (n.x, boxed.normal.x),
            (n.y, boxed.normal.y),
            (n.z, boxed.normal.z),
        ];
        assert!(
            pairs.iter().any(|&(a, o)| width(a) < width(o)),
            "{n:?} {:?}",
            boxed.normal
        );
    }
}
