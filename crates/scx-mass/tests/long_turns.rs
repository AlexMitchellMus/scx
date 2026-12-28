// Written for solidcorex. Apache-2.0.
//! A face over more than 64 periods of a closed net (issue #953): its lines are not told one by
//! one there, so a long cell was read by one patch, and no slit was counted. The body is a screw
//! strip round a square tube, 0.6 wide and 1 thick: its outside is one face on a net of the half
//! width 3, its inside one on a net of the half width 2, and the four faces between are ruled. The
//! outside stays in the tube's planes, so the exact volume is 12 for each turn.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Curve2};
use scx_mass::{Settle, VolumeEnclosure, enclose_volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};
use std::sync::Arc;

/// The knots of a turn, and the square of the half width 1 at each: it starts inside a side.
const ROWS: [(f64, [f64; 2]); 6] = [
    (0.0, [0.0, 1.0]),
    (0.125, [-1.0, 1.0]),
    (0.375, [-1.0, -1.0]),
    (0.625, [1.0, -1.0]),
    (0.875, [1.0, 1.0]),
    (1.0, [0.0, 1.0]),
];

fn knots(k: &[f64]) -> KnotVector {
    KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat()).unwrap()
}

/// The tube turned, so that each side leans to each axis.
fn place(x: f64, z: f64, y: f64) -> [f64; 3] {
    let e = [[2.0, -1.0, 2.0], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]];
    [0, 1, 2].map(|i| (e[0][i] * x + e[1][i] * z + e[2][i] * y) / 3.0)
}

/// The tube of the half width `r`, its last row `g` short, over `v` up to `top`, or down where
/// `down`; its height has a knot at every `1 / spans` of it. Where `turned`, `v` runs round the
/// tube and `u` along it.
fn tube(r: f64, g: f64, top: f64, down: bool, (spans, turned): (u32, bool)) -> Surface {
    let from = if down { -top } else { 0.0 };
    let vs: Vec<f64> = (0..=spans)
        .map(|i| from + top * f64::from(i) / f64::from(spans))
        .collect();
    let at = |(u, [x, z]): (f64, [f64; 2]), v: f64| {
        let x = if u == 1.0 { g } else { r * x };
        place(x, r * z, if down { -v } else { v })
    };
    let (round, along) = (knots(&ROWS.map(|r| r.0)), knots(&vs));
    let net = if turned {
        let points = vs.iter().flat_map(|&v| ROWS.map(|row| at(row, v)));
        let net = Net::new(vs.len(), 6, points.collect()).unwrap();
        NurbsSurface::new(along, round, net, None)
            .unwrap()
            .with_stated_period(ParamAxis::V)
    } else {
        let points = ROWS
            .iter()
            .flat_map(|&row| vs.iter().map(move |&v| at(row, v)));
        let net = Net::new(6, vs.len(), points.collect()).unwrap();
        NurbsSurface::new(round, along, net, None)
            .unwrap()
            .with_stated_period(ParamAxis::U)
    };
    Surface::Nurbs(Arc::new(net.unwrap()))
}

/// A tent on a side of the outside, which ends in a wall over a short span of `u`.
#[derive(Clone, Copy)]
struct Wall {
    /// The short span ends at the cut, and does not start at the knot 0.625.
    cut: bool,
    long: f64,
    high: f64,
}

impl Wall {
    /// The net of [`tube`] with the wall, the tent over the turn `m`.
    fn tube(self, r: f64, top: f64, down: bool, m: f64) -> Surface {
        let m = m + if self.cut { 0.4 } else { 0.0 };
        let mut vs = [
            (0.0, 0.0),
            (m + 0.65, 0.0),
            (m + 0.8, self.high),
            (m + 0.95, 0.0),
            (top, 0.0),
        ];
        if down {
            vs.reverse();
        }
        // Each row, and whether it is the tent's.
        let mut rows: Vec<_> = ROWS.iter().map(|&(u, p)| (u, p, false)).collect();
        if self.cut {
            rows.insert(5, (1.0 - self.long, ROWS[5].1, true));
        } else {
            rows[3].2 = true;
            rows.insert(4, (0.625 + self.long, ROWS[3].1, false));
        }
        let mut points = Vec::new();
        for &(_, [x, z], up) in &rows {
            let out = |h| if up { z * h } else { 0.0 };
            points.extend(vs.iter().map(|&(v, h)| place(r * x, r * z + out(h), v)));
        }
        let net = Net::new(rows.len(), vs.len(), points).unwrap();
        let us: Vec<f64> = rows.iter().map(|r| r.0).collect();
        let vs: Vec<f64> = vs.iter().map(|v| if down { -v.0 } else { v.0 }).collect();
        let net = NurbsSurface::new(knots(&us), knots(&vs), net, None).unwrap();
        Surface::Nurbs(Arc::new(net.with_stated_period(ParamAxis::U).unwrap()))
    }

    /// The strip with the wall on the copy `m`, and its volume.
    fn strip(self, m: f64) -> (Brep, f64) {
        let (turns, tent) = if self.cut { (1.0, 0.225) } else { (0.65, 0.45) };
        let b = strip_from(m + 0.3, turns, 0.0, (1, false), Some(self));
        (b, 12.0 * turns + tent * self.high)
    }
}

/// The point of the tube of the half width `r` at `u` turns and the height `v`.
fn on_tube(u: f64, v: f64, r: f64) -> [f64; 3] {
    let u = u - u.floor();
    let k = ROWS.iter().rposition(|r| r.0 <= u).unwrap().min(4);
    let (a, b) = (ROWS[k], ROWS[k + 1]);
    let s = (u - a.0) / (b.0 - a.0);
    let at = |i: usize| r * (a.1[i] + (b.1[i] - a.1[i]) * s);
    place(at(0), at(1), v)
}

/// The ends of `(u0, u1)` and the tube's lines between.
fn lines(u0: f64, u1: f64) -> Vec<f64> {
    let turns = u0.floor() as i32..=u1.floor() as i32;
    let all = turns.flat_map(|m| [0, 1, 2, 3, 4].map(|k| f64::from(m) + ROWS[k].0));
    let inside = all.filter(|&x| u0 < x && x < u1);
    [vec![u0], inside.collect(), vec![u1]].concat()
}

/// The strip of `turns`, the outside's net open by `g`: the unit block bent round the tube, whose
/// nets are laid as `net` says ([`tube`]).
fn strip(turns: f64, g: f64, net: (u32, bool)) -> Brep {
    strip_from(0.3, turns, g, net, None)
}

/// [`strip`] from the turn `from`, with a wall on the outside.
fn strip_from(from: f64, turns: f64, g: f64, net: (u32, bool), wall: Option<Wall>) -> Brep {
    let doc = Document::default();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let b = generate(Kind::Block, 0, 1).unwrap().draft;
    let b = b.finish(&doc).unwrap().0;
    let to = from + turns;
    // The turn, the height over the screw, and the half width of a point of the block.
    let of = |p: Point3| [from + turns * p.x, 0.6 * p.y, 2.0 + p.z];
    let there = |[u, w, r]: [f64; 3]| on_tube(u, u + w, r);
    let point = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
    for v in b.vertices() {
        d.vertex_mut(v.id()).unwrap().point = point(there(of(v.point())));
    }
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a block's edge is a curve")
        };
        let (a, z) = (interval.min(), interval.max());
        let (p, q) = (of(curve.point(a)), of(curve.point(z)));
        let mut us = vec![p[0], q[0]];
        if (p[0] - q[0]).abs() > 0.5 * turns {
            us = lines(from, to);
            if p[0] > q[0] {
                us.reverse();
            }
        }
        let n = us.len();
        let ps = (0..n).map(|k| there(if k + 1 == n { q } else { [us[k], p[1], p[2]] }));
        let ts = (0..n).map(|k| match k {
            0 => a,
            k if k + 1 == n => z,
            k => a + (z - a) * (us[k] - p[0]) / (q[0] - p[0]),
        });
        let ts: Vec<f64> = ts.collect();
        let c = NurbsCurve::new(knots(&ts), ps.collect(), None).unwrap();
        d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: *interval,
        };
    }
    for f in b.faces() {
        let uses = f.loops().flat_map(|l| l.uses());
        let corners: Vec<[f64; 3]> = uses.map(|u| of(u.start().point())).collect();
        let c0 = corners[0];
        let still = [0, 1, 2].map(|i| corners.iter().all(|c| (c[i] - c0[i]).abs() < 1e-9));
        // The face's parameters, before the second is turned for the side it shows.
        let chart = |c: [f64; 3]| match still {
            [_, _, true] => [c[0], c[0] + c[1]],
            [_, true, _] => [c[0], c[2]],
            _ => [c[1], c[2]],
        };
        let uv: Vec<[f64; 2]> = corners.iter().map(|&c| chart(c)).collect();
        let cross = |i: usize| {
            let (p, q) = (uv[i], uv[(i + 1) % 4]);
            p[0] * q[1] - q[0] * p[1]
        };
        let turned = net.1 && still[2];
        let turn = (0..4).map(cross).sum::<f64>().signum() * if turned { -1.0 } else { 1.0 };
        let r = d.face_mut(f.id()).unwrap();
        r.surface = if still[2] {
            let (r, top, down) = (c0[2], to + 1.7, turn < 0.0);
            match wall {
                Some(w) if r > 2.5 => w.tube(r, top, down, from.floor()),
                _ => tube(r, if r > 2.5 { g } else { 0.0 }, top, down, net),
            }
        } else {
            let us = if still[1] {
                lines(from, to)
            } else {
                vec![0.0, 0.6]
            };
            let vs = if turn > 0.0 { [2.0, 3.0] } else { [-3.0, -2.0] };
            let points = us.iter().flat_map(|&x| {
                let on = |v| {
                    if still[1] {
                        [x, c0[1], v]
                    } else {
                        [c0[0], x, v]
                    }
                };
                vs.map(|v| there(on(turn * v)))
            });
            let net = Net::new(us.len(), 2, points.collect()).unwrap();
            let net = NurbsSurface::new(knots(&us), knots(&vs), net, None).unwrap();
            Surface::Nurbs(Arc::new(net))
        };
        for (lp, rl) in f.loops().zip(&mut r.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!("a block's edge is a curve")
                };
                let (a, z) = (interval.min(), interval.max());
                let ps = [a, z].map(|t| {
                    let [x, y] = chart(of(curve.point(t)));
                    if turned { [turn * y, x] } else { [x, turn * y] }
                });
                let c = NurbsCurve::new(knots(&[a, z]), ps.to_vec(), None).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: Extent1d::new(a, z).unwrap(),
                };
            }
        }
    }
    d.finish(&doc).unwrap().0
}

/// The enclosure of the strip's volume at `ask`, which holds it.
fn held(turns: f64, g: f64, ask: f64) -> VolumeEnclosure {
    let b = strip(turns, g, (1, false));
    let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let exact = 12.0 * turns;
    assert!(v.lo <= exact && exact <= v.hi, "{v:?} misses {exact}");
    v
}

/// The first cell of a long trim passed 65 periods and none of the net's own knots, and was read by
/// one patch: the range was 133 off 796.8.
#[test]
fn a_cell_of_many_turns_is_not_read_by_one_patch() {
    assert_eq!(held(66.4, 0.0, 10.0).settle, Settle::Reached);
}

/// Turns that run along `v`, on a tube with knot lines across its height: a cell beside such a line
/// passes many turns by its `s` alone, and none of the net's own knots. It was split along `t` for
/// ever, and the range stayed the whole line.
#[test]
fn a_cell_of_many_turns_along_v_is_split_along_them() {
    let (turns, ask) = (80.4, 4e6);
    let b = strip(turns, 0.0, (7, true));
    let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(v.settle, Settle::Reached, "{v:?}");
    assert!(v.holds(12.0 * turns), "{v:?}");
}

/// The slit of a face over 64 turns counts as that of one just under them does: it was in no range
/// there, and one asked 1e-5 wide missed the volume.
#[test]
fn a_slit_of_many_turns_is_in_the_volume_s_enclosure() {
    let [under, over] = [63.4, 64.4].map(|turns| held(turns, 4e-7, 5e-2));
    assert_eq!([under.settle, over.settle], [Settle::Floor; 2]);
    let ratio = over.width() / under.width();
    assert!(1.0 < ratio && ratio < 1.1, "{under:?} {over:?}");
}

const FLOAT: f64 = f64::EPSILON / 2.0;

/// On a moved copy the two knots of a short span can be one float, or a knot and the cut, so no
/// cell read the span. A wall stood over it, and the range missed the volume by up to 0.12.
#[test]
fn a_wall_over_a_span_with_no_float_is_in_the_volume_s_enclosure() {
    for (m, floats) in [(0.0, 1.0), (1.0, 1.0), (2.0, 1.0), (100.0, 64.0)] {
        for cut in [false, true] {
            let long = floats * FLOAT;
            let (b, exact) = Wall {
                cut,
                long,
                high: 0.5,
            }
            .strip(m);
            let v = enclose_volume(&b, 1e-3, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(
                v.lo <= exact && exact <= v.hi,
                "{m} {cut}: {v:?} misses {exact}"
            );
            // No split narrows what the span adds, so it stops there. On copy 0 the span has cells.
            if m > 0.0 {
                assert!(v.settle == Settle::Floor && v.cells < 1000, "{v:?}");
            }
        }
    }
}

/// Where the surface moves by a rounding over such a span, the range is as narrow as without it.
#[test]
fn a_span_with_no_float_and_no_wall_keeps_the_width() {
    for m in [1.0, 2.0] {
        for cut in [false, true] {
            // The second span has floats on each copy.
            let [with, without] = [1.0, 8_388_608.0].map(|floats| {
                let long = floats * FLOAT;
                let (b, exact) = Wall {
                    cut,
                    long,
                    high: 1e-15,
                }
                .strip(m);
                let v = enclose_volume(&b, 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert!(
                    v.lo <= exact && exact <= v.hi,
                    "{m} {cut}: {v:?} misses {exact}"
                );
                assert_eq!(v.settle, Settle::Reached, "{m} {cut}: {v:?}");
                v
            });
            assert!(
                with.cells < 2 * without.cells,
                "{m} {cut}: {with:?} {without:?}"
            );
        }
    }
}
