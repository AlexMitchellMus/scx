// Written for solidcorex. Apache-2.0.
//! A written file's own records, read without this crate's reader: its loops close, its edges
//! have two uses that run opposite ways, and each loop of a face on a surface of revolution is
//! narrower than a turn, comes back to its angle, and runs about the face the right way in the
//! plane of the angle and the height.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_p21::exchange::{Instance, Param};
use scx_p21::{Exchange, parse};

type V = [f64; 3];

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn rid(p: &Param) -> u64 {
    p.as_ref_id().unwrap()
}
fn ids(p: &Param) -> Vec<u64> {
    p.as_list().unwrap().iter().map(rid).collect()
}
fn numbers(p: &Param) -> Vec<f64> {
    let l = p.as_list().unwrap().iter();
    l.map(|x| x.as_f64().unwrap()).collect()
}

/// The uncertainty the files state, mm.
const NEAR: f64 = 1.0e-5;

/// What the check counted.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Seen {
    /// The faces, and those on a cylinder, cone, ball or ring, with no point in a loop.
    pub faces: usize,
    pub round: usize,
    pub edges: usize,
    /// The widest loop of the round faces, in turns, of those that come back to their angle;
    /// but for the faces with a seam, a whole turn wide as they are.
    pub widest: f64,
    /// The round faces' loops that go round.
    pub rings: usize,
    /// The faces that use an edge twice.
    pub slit: usize,
    /// The width of the widest loop of each round face with no seam, by its entity, in turns: that
    /// of its angle, but for a ring the lesser of the two angles' ones.
    pub widths: BTreeMap<u64, f64>,
}

struct File {
    ex: Exchange,
    /// Each curve at the ends of many short stretches of it, once worked out.
    drawn: BTreeMap<u64, Vec<V>>,
}

impl File {
    fn get(&self, id: u64) -> &Instance {
        self.ex.get(id).unwrap()
    }
    fn coords(&self, id: u64) -> V {
        numbers(&self.get(id).params()[1]).try_into().unwrap()
    }
    fn vertex(&self, id: u64) -> V {
        self.coords(rid(&self.get(id).params()[1]))
    }
    fn placement(&self, id: u64) -> [V; 4] {
        let p = self.get(id).params();
        let (o, z, x) = (
            self.coords(rid(&p[1])),
            self.coords(rid(&p[2])),
            self.coords(rid(&p[3])),
        );
        [o, x, cross(z, x), z]
    }

    /// The point and the direction of a `LINE`, by its records and not its vertices.
    fn line(&self, id: u64) -> [V; 2] {
        let l = self.get(id).params();
        let way = self.coords(rid(&self.get(rid(&l[2])).params()[1]));
        let length = dot(way, way).sqrt();
        [self.coords(rid(&l[1])), way.map(|x| x / length)]
    }

    /// The points of the `EDGE_CURVE` `edge` from its first vertex to its second.
    fn edge(&mut self, edge: u64) -> Vec<V> {
        let e = self.get(edge).params().to_vec();
        assert!(e[4].as_bool().unwrap());
        let (a, z) = (self.vertex(rid(&e[1])), self.vertex(rid(&e[2])));
        let c = rid(&e[3]);
        match self.get(c).name() {
            "LINE" => {
                let [o, way] = self.line(c);
                for p in [a, z] {
                    let off = cross(sub(p, o), way);
                    let off = dot(off, off).sqrt();
                    assert!(off < NEAR, "#{edge}: a vertex {off} off its line");
                }
                vec![a, z]
            }
            "CIRCLE" => {
                let p = self.get(c).params().to_vec();
                let [o, x, y, _] = self.placement(rid(&p[1]));
                let r = p[2].as_f64().unwrap();
                for p in [a, z] {
                    let d = sub(p, o);
                    let h = dot(d, cross(x, y));
                    let off = fmath::hypot(h, fmath::hypot(dot(d, x), dot(d, y)) - r);
                    assert!(off < NEAR, "#{edge}: a vertex {off} off its circle");
                }
                let angle = |q: V| fmath::atan2(dot(sub(q, o), y), dot(sub(q, o), x));
                let from = angle(a);
                let mut by = (angle(z) - from).rem_euclid(TAU);
                if e[1] == e[2] {
                    by = TAU;
                }
                let at = |k: usize| {
                    let (s, c) = fmath::sin_cos(from + by * k as f64 / 64.0);
                    [0, 1, 2].map(|i| o[i] + r * (c * x[i] + s * y[i]))
                };
                let mut out: Vec<V> = (0..=64).map(at).collect();
                (out[0], out[64]) = (a, z);
                out
            }
            _ => {
                if !self.drawn.contains_key(&c) {
                    let drawn = spline(&self.ex, c);
                    self.drawn.insert(c, drawn);
                }
                let on = &self.drawn[&c];
                let near = |q: V| {
                    let d = |p: &V| dot(sub(*p, q), sub(*p, q));
                    let all = on.iter().enumerate();
                    all.min_by(|a, b| d(a.1).total_cmp(&d(b.1))).unwrap().0
                };
                let whole = |q: V| dot(sub(q, on[0]), sub(q, on[0])) < 1e-12;
                let from = if whole(a) { 0 } else { near(a) };
                let mut to = near(z);
                if to <= from && whole(z) {
                    to = on.len() - 1;
                }
                assert!(from <= to, "#{edge} runs against its curve");
                let mut out = vec![a];
                out.extend(on.get(from + 2..to.saturating_sub(1)).unwrap_or(&[]));
                out.push(z);
                out
            }
        }
    }
}

/// The points of a B-spline at many places on each span, by de Boor's recurrence.
fn spline(ex: &Exchange, id: u64) -> Vec<V> {
    let e = ex.get(id).unwrap();
    let (degree, points, counts, knots, weights) = if e.is_complex() {
        let b = e.record("B_SPLINE_CURVE").unwrap();
        let k = e.record("B_SPLINE_CURVE_WITH_KNOTS").unwrap();
        let w = e.record("RATIONAL_B_SPLINE_CURVE").map(|w| numbers(&w[0]));
        (&b[0], &b[1], &k[0], &k[1], w)
    } else {
        assert_eq!(e.name(), "B_SPLINE_CURVE_WITH_KNOTS");
        let p = e.params();
        (&p[1], &p[2], &p[6], &p[7], None)
    };
    let p = degree.as_i64().unwrap() as usize;
    let points: Vec<V> = ids(points)
        .into_iter()
        .map(|c| {
            let at = numbers(&ex.get(c).unwrap().params()[1]);
            [at[0], at[1], at[2]]
        })
        .collect();
    let weights = weights.unwrap_or_else(|| vec![1.0; points.len()]);
    let mut u = Vec::new();
    for (n, k) in counts.as_list().unwrap().iter().zip(numbers(knots)) {
        u.extend(std::iter::repeat_n(k, n.as_i64().unwrap() as usize));
    }
    let mut out = Vec::new();
    for s in p..points.len() {
        if u[s + 1] <= u[s] {
            continue;
        }
        for k in 0..32 {
            let t = u[s] + (u[s + 1] - u[s]) * k as f64 / 32.0;
            out.push(de_boor(p, s, t, &u, &points, &weights));
        }
    }
    let end = points.len();
    let last = (p..end).rev().find(|s| u[s + 1] > u[*s]).unwrap();
    out.push(de_boor(p, last, u[end], &u, &points, &weights));
    out
}

fn de_boor(p: usize, s: usize, t: f64, u: &[f64], points: &[V], w: &[f64]) -> V {
    let mut d: Vec<[f64; 4]> = (s - p..=s)
        .map(|i| {
            [
                points[i][0] * w[i],
                points[i][1] * w[i],
                points[i][2] * w[i],
                w[i],
            ]
        })
        .collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = s - p + j;
            let a = (t - u[i]) / (u[i + p + 1 - r] - u[i]);
            for c in 0..4 {
                d[j][c] = (1.0 - a) * d[j - 1][c] + a * d[j][c];
            }
        }
    }
    [d[p][0] / d[p][3], d[p][1] / d[p][3], d[p][2] / d[p][3]]
}

/// Checks the file `text` (see above) and counts what it has.
pub fn check(text: &str) -> Seen {
    let mut file = File {
        ex: parse(text).unwrap().exchange,
        drawn: BTreeMap::new(),
    };
    let mut seen = Seen::default();
    let mut uses: BTreeMap<u64, Vec<bool>> = BTreeMap::new();
    let faces: Vec<u64> = file
        .ex
        .instances()
        .filter(|(_, e)| e.name() == "ADVANCED_FACE")
        .map(|(id, _)| id)
        .collect();
    for f in faces {
        seen.faces += 1;
        let face = file.get(f).params().to_vec();
        let surface = file.get(rid(&face[2])).clone();
        let round = [
            "CYLINDRICAL_SURFACE",
            "CONICAL_SURFACE",
            "SPHERICAL_SURFACE",
            "TOROIDAL_SURFACE",
        ];
        let kind = round.iter().position(|k| surface.name() == *k);
        let mut plane = Vec::new();
        let mut mine: BTreeMap<u64, usize> = BTreeMap::new();
        for bound in ids(&face[1]) {
            let bound = file.get(bound).clone();
            assert!(bound.params()[2].as_bool().unwrap());
            let lp = file.get(rid(&bound.params()[1])).clone();
            if lp.name() == "VERTEX_LOOP" {
                plane.clear();
                break;
            }
            let mut points: Vec<V> = Vec::new();
            let mut ends = Vec::new();
            for o in ids(&lp.params()[1]) {
                let o = file.get(o).params().to_vec();
                let (edge, along) = (rid(&o[3]), o[4].as_bool().unwrap());
                uses.entry(edge).or_default().push(along);
                *mine.entry(edge).or_default() += 1;
                let e = file.get(edge).params();
                let (a, z) = (rid(&e[1]), rid(&e[2]));
                ends.push(if along { (a, z) } else { (z, a) });
                if kind == Some(0) {
                    let c = rid(&file.get(edge).params()[3]);
                    if file.get(c).name() == "LINE" {
                        let axis = file.placement(rid(&surface.params()[1]))[3];
                        let lean = cross(file.line(c)[1], axis);
                        let lean = dot(lean, lean).sqrt();
                        assert!(lean < 1e-12, "#{edge} leans {lean} from the axis");
                    }
                }
                if kind.is_some() {
                    let mut run = file.edge(edge);
                    if !along {
                        run.reverse();
                    }
                    points.extend(run);
                }
            }
            for (k, end) in ends.iter().enumerate() {
                assert_eq!(end.1, ends[(k + 1) % ends.len()].0, "#{f}: an open loop");
            }
            plane.push((bound.name().to_owned(), points));
        }
        let seamed = mine.values().any(|n| *n > 1);
        seen.slit += usize::from(seamed);
        let Some(kind) = kind.filter(|_| !plane.is_empty()) else {
            continue;
        };
        seen.round += 1;
        let [o, x, y, z] = file.placement(rid(&surface.params()[1]));
        let major = surface.params()[2].as_f64().unwrap();
        let same = face[3].as_bool().unwrap();
        for (bound, points) in plane {
            // the angle, and the height or the angle round the tube, each carried on
            let mut at: Vec<[f64; 2]> = Vec::with_capacity(points.len());
            // on a pole the angle is any: it stays, and then moves on with the face on its left
            let mut pole: Option<f64> = None;
            for p in points.iter().chain(points.first()) {
                let d = sub(*p, o);
                let (a, b, h) = (dot(d, x), dot(d, y), dot(d, z));
                let r = fmath::hypot(a, b);
                let mut q = [
                    fmath::atan2(b, a),
                    match kind {
                        2 => fmath::atan2(h, r),
                        3 => fmath::atan2(h, r - major),
                        _ => h,
                    },
                ];
                if let Some(&last) = at.last() {
                    if r < 1e-7 {
                        q[0] = last[0];
                        pole = Some(h);
                    } else if let Some(h) = pole.take() {
                        // left at the top, right at the bottom, for a face along the normal
                        let left = (h > 0.0) == same;
                        q[0] += ((last[0] - q[0]) / TAU).round() * TAU;
                        if left && q[0] > last[0] + 1e-6 {
                            q[0] -= TAU;
                        } else if !left && q[0] < last[0] - 1e-6 {
                            q[0] += TAU;
                        }
                        at.push([q[0], last[1]]);
                    } else {
                        q[0] += ((last[0] - q[0]) / TAU).round() * TAU;
                        assert!((q[0] - last[0]).abs() < PI / 2.0, "#{f}: too coarse");
                    }
                    if kind == 3 {
                        q[1] += ((last[1] - q[1]) / TAU).round() * TAU;
                    }
                }
                at.push(q);
            }
            let (first, last) = (at[0], at[at.len() - 1]);
            let turns = ((last[0] - first[0]) / TAU).round()
                + if kind == 3 {
                    ((last[1] - first[1]) / TAU).round().abs() * 1e3
                } else {
                    0.0
                };
            if turns != 0.0 {
                seen.rings += 1;
                continue;
            }
            let width = |k: usize| {
                let all = at.iter().map(|q| q[k]);
                let lo = all.clone().fold(f64::INFINITY, f64::min);
                all.fold(f64::NEG_INFINITY, f64::max) - lo
            };
            let wide = if kind == 3 {
                width(0).max(width(1))
            } else {
                width(0)
            };
            // a loop that takes in the seam may be wider, by a hole across it
            assert!(seamed || wide < TAU * (1.0 + 1e-9), "#{f}: {wide} wide");
            if !seamed {
                seen.widest = seen.widest.max(wide / TAU);
                let least = if kind == 3 {
                    wide.min(width(0)).min(width(1))
                } else {
                    wide
                };
                let of = seen.widths.entry(f).or_default();
                *of = of.max(least / TAU);
            }
            let twice: f64 = at
                .windows(2)
                .map(|w| w[0][0] * w[1][1] - w[1][0] * w[0][1])
                .sum();
            // counter-clockwise about the surface's own normal, out of the axis or the tube
            let outer = bound == "FACE_OUTER_BOUND";
            assert_eq!(
                (twice > 0.0) == same,
                outer,
                "#{f}: a {bound} that runs the wrong way, {twice}"
            );
        }
    }
    for (edge, uses) in &uses {
        assert!(
            uses.len() == 2 && uses[0] != uses[1],
            "#{edge} is used {uses:?}"
        );
    }
    seen.edges = uses.len();
    seen
}
