// Written for solidcorex. Apache-2.0.
//! Trims that pass a knot line of their surface by a hair, or the cut of a closed net, where the
//! surface goes on with another slope (issue #953): the volume's enclosure holds the exact volume,
//! and the sign is right. Each body is a box `[-w, 0] x [0, l] x [0, t]` with a net of degree
//! (1, 1) for its top; the net stays in the top's plane, so its trim's error does not change the
//! volume.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document, Draft};
use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart, ParamShift};
use scx_mass::{Settle, Sign, enclose_volume, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::made::cylinder;
use scx_testkit::bodies::{Kind, generate};
use std::sync::Arc;

/// A box with a net for its top, and for its bottom too where `both`.
struct Body {
    size: [f64; 3],
    /// The net's rows `(u, x, z)`; `x = 0` and `-w` are at the parameters `u0` and `u0 - w`.
    rows: Vec<[f64; 3]>,
    closed: bool,
    u0: f64,
    /// The trim of the edge `x = 0`: `(part of the edge, u - u0)`, a polyline.
    trim: Vec<(f64, f64)>,
    both: bool,
    /// The net closed along `v` too: from the face's middle up, back over all of it, and up again
    /// to this much short of the middle.
    fold: Option<f64>,
    /// Whether that slit has its width at the net's last row alone and none at the rows before, its
    /// place then where a trim's spike is ([`spikes`]).
    late: bool,
    /// How far the body leans along `x` per unit of `y`, its net and trims with it.
    lean: f64,
}

/// A trim that passes `u0` by `d` between each two of 17 even samples, and is `2.5 d` short there.
fn spikes(d: f64) -> Vec<(f64, f64)> {
    let mut v = vec![(0.0, -2.5 * d)];
    for i in 0..16 {
        v.push(((f64::from(i) + 0.5) / 16.0, 0.9 * d));
        v.push((f64::from(i + 1) / 16.0, -2.5 * d));
    }
    v
}

fn polyline(ts: &[f64], ps: Vec<[f64; 2]>) -> Curve2 {
    let ends = [ts[0], ts[ts.len() - 1]];
    let knots = [&ends[..1], ts, &ends[1..]].concat();
    let k = KnotVector::new(1, knots).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(k, ps, None).unwrap()))
}

fn block(size: [f64; 3], lean: f64) -> Draft {
    let [w, l, t] = size;
    let map = Affine::from_axes(
        Vec3::new(w, 0.0, 0.0),
        Vec3::new(lean * l, l, 0.0),
        Vec3::new(0.0, 0.0, t),
        Point3::new(-w, 0.0, 0.0),
    );
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    d.transform(&map, &Document::default()).unwrap();
    d
}

impl Body {
    fn build(&self) -> Brep {
        self.draft().finish(&Document::default()).unwrap().0
    }

    fn draft(&self) -> Draft {
        let (doc, l) = (Document::default(), self.size[1]);
        let mut d = block(self.size, self.lean);
        let b = block(self.size, self.lean).finish(&doc).unwrap().0;
        for f in b.faces() {
            let Surface::Plane(p) = f.surface() else {
                panic!("a block's face is a plane")
            };
            let at = |u, v| p.point(Point2::new(u, v));
            let n = (at(1.0, 0.0) - at(0.0, 0.0)).cross(at(0.0, 1.0) - at(0.0, 0.0));
            let z = at(0.0, 0.0).z;
            if n.z.abs() < 0.5 || !(z > 0.0 || self.both) {
                continue;
            }
            // `v` along `+y` or `-y`, so that the net's normal is the plane's.
            let q = n.z.signum();
            let vs = if q > 0.0 { [0.0, l] } else { [-l, 0.0] };
            // The lines in `v`, and the `v` of the face at each.
            let (kv, on) = match self.fold {
                Some(g) => {
                    let mid = vs[0] + if self.late { l * 17.0 / 32.0 } else { l / 2.0 };
                    let lines = vec![mid, vs[1], vs[1] + l, vs[1] + l + (mid - vs[0])];
                    (lines, vec![mid, vs[1], vs[0], mid - g])
                }
                None => (vs.to_vec(), vs.to_vec()),
            };
            let row = |i: usize, [_, x, dz]: [f64; 3]| {
                let mut on = on.clone();
                if let (true, Some(end)) =
                    (self.late && i + 1 < self.rows.len(), on.first().copied())
                {
                    *on.last_mut().unwrap() = end;
                }
                on.into_iter()
                    .map(move |v| [x + self.lean * (q * v), q * v, z + dz])
            };
            let pts = (self.rows.iter().enumerate())
                .flat_map(|(i, &r)| row(i, r))
                .collect();
            let us: Vec<f64> = self.rows.iter().map(|r| r[0]).collect();
            let ku = [&us[..1], &us[..], &us[us.len() - 1..]].concat();
            let ends = [kv[0], kv[kv.len() - 1]];
            let mut net = NurbsSurface::new(
                KnotVector::new(1, ku).unwrap(),
                KnotVector::new(1, [&ends[..1], &kv, &ends[1..]].concat()).unwrap(),
                Net::new(us.len(), kv.len(), pts).unwrap(),
                None,
            )
            .unwrap();
            if self.closed {
                net = net.with_period(ParamAxis::U).unwrap();
            }
            if self.fold.is_some() {
                net = net.with_period(ParamAxis::V).unwrap();
            }
            let r = d.face_mut(f.id()).unwrap();
            r.surface = Surface::Nurbs(Arc::new(net));
            for (lp, rl) in f.loops().zip(&mut r.loops) {
                for (u, ru) in lp.uses().zip(&mut rl.uses) {
                    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                        panic!("a block's edge is a curve")
                    };
                    let (a, b) = (interval.min(), interval.max());
                    let up = |p: Point3| Point3::new(p.x - self.lean * p.y, p.y, p.z);
                    let (pa, pb) = (up(curve.point(a)), up(curve.point(b)));
                    let on = |x: f64, du: f64| self.u0 + if x == 0.0 { du } else { x };
                    let whole = [(0.0, self.trim[0].1), (1.0, self.trim[0].1)];
                    let trim = if pa.x == 0.0 && pb.x == 0.0 {
                        &self.trim[..]
                    } else {
                        &whole[..]
                    };
                    let ts: Vec<f64> = (trim.iter())
                        .map(|&(s, _)| if s == 1.0 { b } else { a + (b - a) * s })
                        .collect();
                    let ps = (trim.iter())
                        .map(|&(s, du)| {
                            let x = if s == 1.0 { pb.x } else { pa.x };
                            [on(x, du), q * (pa.y + (pb.y - pa.y) * s)]
                        })
                        .collect();
                    ru.geom = UseGeom::Pcurve {
                        curve: polyline(&ts, ps),
                        interval: Extent1d::new(a, b).unwrap(),
                    };
                }
            }
        }
        d
    }

    /// The enclosure at `ask` reaches it and holds the exact volume, and each shell's sign is
    /// its region's.
    fn holds(&self, ask: f64) {
        let (b, stop) = (self.build(), Stop::new());
        let exact: f64 = self.size.iter().product();
        let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &stop).unwrap();
        assert_eq!(v.settle, Settle::Reached, "{v:?}");
        assert!(v.lo <= exact && exact <= v.hi, "{v:?} misses {exact}");
        for s in b.shells() {
            let want = if s.region().is_solid() {
                Sign::Positive
            } else {
                Sign::Negative
            };
            let mut scratch = Scratch::new();
            let sign = volume_sign(&b, s.id(), &mut scratch, &mut Budget::unlimited(), &stop);
            assert_eq!(sign.unwrap(), want);
        }
    }
}

/// An open net with a knot line at `u = 0`, `x = u` before it, and past it `x` steps by `step`
/// over a span as short as eight units in the last place of 1.
fn past_a_line(size: [f64; 3], step: f64, both: bool) -> Body {
    let e = 8.0 * f64::EPSILON;
    Body {
        size,
        rows: vec![[-size[0], -size[0], 0.0], [0.0, 0.0, 0.0], [e, step, 0.0]],
        closed: false,
        u0: 0.0,
        trim: spikes(e),
        both,
        fold: None,
        late: false,
        lean: 0.0,
    }
}

/// A net closed round the box, its cut on the edge `x = 0`: past it `x` grows by `step` over `d`.
fn past_a_cut(d: f64, step: f64, copy: f64) -> Body {
    let [w, l, t] = [4.0, 5.0, 6.0];
    let p = d + 2.0 * (t + w) + step;
    Body {
        size: [w, l, t],
        rows: vec![
            [0.0, 0.0, 0.0],
            [d, step, 0.0],
            [d + t, step, -t],
            [d + t + w + step, -w, -t],
            [p - w, -w, 0.0],
            [p, 0.0, 0.0],
        ],
        closed: true,
        u0: p + copy * p,
        trim: spikes(d),
        both: false,
        fold: None,
        late: false,
        lean: 0.0,
    }
}

/// Case 1a: the step is below the zone a trim may miss its edge by, so nothing refuses the body.
#[test]
fn a_trim_past_a_knot_line_by_a_rounding_holds_its_volume() {
    past_a_line([4.0, 5.0, 6.0], 5e-6, false).holds(1e-6);
}

/// Case 1c: the strip's part that was not seen was larger than the body, and turned its sign.
#[test]
fn a_steep_step_past_a_knot_line_does_not_turn_the_sign() {
    past_a_line([4.0, 5.0, 1.0], -120.0, true).holds(1e-3);
}

/// The same step with the trim on the knot line itself: its control points are the line's float,
/// so it passes nothing, though the series' range is rounded out over the line.
#[test]
fn a_trim_on_a_steep_knot_line_is_not_past_it() {
    let mut body = past_a_line([4.0, 5.0, 6.0], -120.0, false);
    body.trim = vec![(0.0, 0.0), (0.3, 0.0), (1.0, 0.0)];
    body.holds(1e-6);
}

/// The same on a closed net's cut, which its copies' floats meet exactly: the trim's `u` is
/// constant, and a rounding of its derivative beside the steep span would hold the range wider
/// than is asked.
#[test]
fn a_trim_on_a_steep_cut_is_not_past_it() {
    let mut body = past_a_cut(9.5367431640625e-7, 1.0, 1.0);
    body.trim = vec![(0.0, 0.0), (1.0, 0.0)];
    body.holds(3e-7);
    // The net's own rounding, `4e-9` of `x` there, is wider than this: told soon.
    let v = enclose_volume(&body.build(), 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.holds(120.0) && v.cells < 4000, "{v:?}");
}

/// Mirrored and leaning; `|det| = 1.3125`.
fn lean(d: &mut Draft, far: f64) {
    let map = Affine::from_axes(
        Vec3::new(0.75, 0.5, 0.5),
        Vec3::new(-0.25, 1.0, -0.5),
        Vec3::new(0.5, -0.25, -1.0),
        Point3::new(far, far, -far),
    );
    d.transform(&map, &Document::default()).unwrap();
}

/// Far out, trims that wiggle across the creases on all four sides of a face keep its cells'
/// widths for some splits, until each crossing is alone in one. That is not a width out of reach.
#[test]
fn trims_that_wiggle_across_creases_far_out_are_not_given_up() {
    // The top's lines, `(u, x)` and `(v, y)`.
    let us = [
        (1000.3, -4.125),
        (1000.55, -4.0),
        (1004.45, -1.0),
        (1005.75, 0.0),
    ];
    let (v0, v1) = (1_048_576.5, 1_048_776.5);
    let vs = [(v0 - 0.5, -0.5), (v0, 0.0), (v1, 5.0), (v1 + 0.5, 5.5)];
    // Each side's trim: its place on the edge, and how far it passes the lines there.
    let near = [(0.0, 0.0), (0.5, 8.6e-8), (0.75, -9.8e-8), (1.0, 0.0)];
    let away = [
        (0.0, 8.7e-8),
        (0.5, -7.5e-8),
        (0.75, -3.3e-8),
        (1.0, -1.6e-9),
    ];
    let (right, left) = ([1005.75; 3], [1_000.550_000_096, 1_000.549_999_92, 1000.55]);
    let doc = Document::default();
    let mut d = block([4.0, 5.0, 6.0], 0.0);
    let b = block([4.0, 5.0, 6.0], 0.0).finish(&doc).unwrap().0;
    for f in b.faces() {
        let Surface::Plane(p) = f.surface() else {
            panic!("a block's face is a plane")
        };
        let at = |u, v| p.point(Point2::new(u, v));
        if at(0.0, 0.0).z != 6.0 || at(1.0, 1.0).z != 6.0 {
            continue;
        }
        let knots = |l: [(f64, f64); 4]| {
            let k = l.map(|x| x.0);
            KnotVector::new(1, [&k[..1], &k[..], &k[3..]].concat()).unwrap()
        };
        let pts = (us.iter())
            .flat_map(|u| vs.map(|v| [u.1, v.1, 6.0]))
            .collect();
        let net = Net::new(4, 4, pts).unwrap();
        let r = d.face_mut(f.id()).unwrap();
        r.surface = Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(us), knots(vs), net, None).unwrap(),
        ));
        for (lp, rl) in f.loops().zip(&mut r.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!("a block's edge is a curve")
                };
                let (a, b) = (interval.min(), interval.max());
                let (pa, pb) = (curve.point(a), curve.point(b));
                let (ts, ps): (Vec<f64>, Vec<[f64; 2]>) = if pa.y == pb.y {
                    assert!(pa.x < pb.x);
                    let (v, side) = if pa.y == 0.0 { (v0, near) } else { (v1, away) };
                    let start = if pa.y == 0.0 { 1000.55 } else { left[0] };
                    let u = [start, 1003.15, 1004.45, 1005.75];
                    (side.iter().zip(u))
                        .map(|(&(s, dv), u)| (a + (b - a) * s, [u, v + dv]))
                        .unzip()
                } else {
                    assert!(pb.y < pa.y);
                    let (u, corner) = if pa.x == 0.0 {
                        (right, -1.6e-9)
                    } else {
                        (left, 8.7e-8)
                    };
                    let v = [v1 + corner, 0.5 * (v0 + v1) - 4.9e-8, v0];
                    let ts = [a, 0.5 * (a + b), b];
                    (ts.iter().zip(u.iter().zip(v)))
                        .map(|(&t, (&u, v))| (t, [u, v]))
                        .unzip()
                };
                ru.geom = UseGeom::Pcurve {
                    curve: polyline(&ts, ps),
                    interval: Extent1d::new(a, b).unwrap(),
                };
            }
        }
    }
    lean(&mut d, 1_048_576.0);
    let b = d.finish(&doc).unwrap().0;
    let v = enclose_volume(&b, 1e-3, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(v.settle, Settle::Reached, "{v:?}");
    assert!(v.holds(157.5) && v.cells < 2000, "{v:?}");
}

/// A trim on a crease costs no more for the control points it has there.
#[test]
fn a_trim_of_many_points_on_a_crease_takes_few_cells() {
    let body = Body {
        size: [4.0, 5.0, 6.0],
        rows: vec![
            [1000.0, -4.0, 0.0],
            [1004.0, 0.0, 0.0],
            [1004.25, 0.125, 0.0],
        ],
        closed: false,
        u0: 1004.0,
        trim: (0..15).map(|i| (f64::from(i) / 14.0, 0.0)).collect(),
        both: false,
        lean: 0.0,
        fold: None,
        late: false,
    };
    let mut d = body.draft();
    lean(&mut d, 0.0);
    let b = d.finish(&Document::default()).unwrap().0;
    let v = enclose_volume(&b, 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(v.settle, Settle::Reached, "{v:?}");
    assert!(v.holds(157.5) && v.cells < 200, "{v:?}");
}

/// Case 3: past the cut a strip was read by the last span's formula continued.
#[test]
fn a_trim_past_a_closed_net_s_cut_holds_its_volume() {
    past_a_cut(5e-9, 5e-6, 0.0).holds(1e-6);
}

/// Case 3 with the cut passed far enough that most cells about it are the next copy's: a range
/// across the cut was not moved onto that copy, and read by the last span of this one.
#[test]
fn a_range_across_the_cut_is_read_on_the_copy_it_is_asked_on() {
    past_a_cut(1e-5, 1.0, 0.0).holds(1e-2);
    past_a_cut(5e-9, 5e-6, -1.0).holds(1e-7);
}

const BOX: [f64; 3] = [4.0, 5.0, 6.0];

/// A net round the box whose end rows are `g` apart, its cut in the middle of the top.
fn slit_inside(g: f64) -> Body {
    let [w, _, t] = BOX;
    let p = 2.0 * (w + t);
    Body {
        size: BOX,
        rows: vec![
            [0.0, -w / 2.0, 0.0],
            [w / 2.0, 0.0, 0.0],
            [w / 2.0 + t, 0.0, -t],
            [w / 2.0 + t + w, -w, -t],
            [p - w / 2.0, -w, 0.0],
            [p, -w / 2.0 - g, 0.0],
        ],
        closed: true,
        u0: p + w / 2.0,
        trim: vec![(0.0, 0.0), (1.0, 0.0)],
        both: false,
        fold: None,
        late: false,
        lean: 0.0,
    }
}

/// The same with the cut on the edge `x = 0`, where the first row is: the top ends on the last one.
fn slit_on_the_edge(g: f64, u0: f64) -> Body {
    let [w, _, t] = BOX;
    let p = 2.0 * (w + t);
    Body {
        rows: vec![
            [0.0, 0.0, 0.0],
            [t, 0.0, -t],
            [t + w, -w, -t],
            [2.0 * t + w, -w, 0.0],
            [p, -g, 0.0],
        ],
        u0: u0 * p,
        ..slit_inside(g)
    }
}

/// Case 2: a net is taken as closed whose end rows are 5e-9 apart, and that slit lay in the face
/// and was counted nowhere.
#[test]
fn the_slit_of_a_closed_net_is_in_its_volume_s_enclosure() {
    let body = slit_inside(5e-9);
    body.holds(1e-6);
    // Asked narrower than the slit's own bound, it stops there, in few cells.
    let v = enclose_volume(&body.build(), 1e-10, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.lo <= 120.0 && 120.0 <= v.hi, "{v:?}");
    assert!(v.settle == Settle::Floor && v.cells < 1000, "{v:?}");
}

/// Case 2 on an edge: the face is all on one side of the cut, so no slit is in it, but its trim
/// could be read on the cut's other side. Read on the face's side, it costs no width, no cells.
#[test]
fn a_face_on_one_side_of_a_slit_keeps_its_width() {
    for u0 in [1.0, 2.0] {
        for g in [0.0, 5e-9] {
            let body = slit_on_the_edge(g, u0);
            body.holds(1e-10);
            let b = body.build();
            let v = enclose_volume(&b, 1e-10, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(v.cells < 100, "{v:?}");
        }
    }
}

/// Case 2 on an ordinary body: a cylinder whose wall is a closed net, its seam an edge on the cut,
/// the net's last row 5e-9 short of it. The seam's trim at the net's end was read on its start.
#[test]
fn a_wall_whose_seam_is_on_a_slit_keeps_its_width() {
    let (doc, (r, h, g)) = (Document::default(), (2.0, 5.0, 5e-9));
    let frame = Frame::from_axes(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = cylinder(&frame, Length::from_mm(r), Length::from_mm(h), &doc).unwrap();
    let wall = made.body.face(made.faces.wall).unwrap().surface().clone();
    let turn = wall.domain().u.period().unwrap();
    let Surface::Cylinder(c) = wall else {
        panic!("a cylinder's wall is a cylinder")
    };
    let net = c.to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, h).unwrap());
    let net = net.unwrap();
    let (rows, cols) = (net.points().nrows(), net.points().ncols());
    let at = |i: usize, j: usize| match (*net.points().get(i, j).unwrap(), i) {
        ([x, ..], 0) => [x, 0.0, r],
        ([x, ..], i) if i + 1 == rows => [x, g, r],
        (p, _) => p,
    };
    let places = || (0..rows).flat_map(|i| (0..cols).map(move |j| (i, j)));
    let points = places().map(|(i, j)| at(i, j)).collect();
    let weights = places().map(|(i, j)| *net.weights().unwrap().get(i, j).unwrap());
    let wall = NurbsSurface::new(
        net.knot_vector(ParamAxis::U).clone(),
        net.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, points).unwrap(),
        Some(Net::new(rows, cols, weights.collect()).unwrap()),
    );
    let wall = wall.unwrap().with_period(ParamAxis::U).unwrap();
    let mut d = made.body.into_draft();
    d.face_mut(made.faces.wall).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    let b = d.finish(&doc).unwrap().0;
    // Moving the last point of a quarter arc back by `g` along its tangent adds `(1 - pi / 4) r g`
    // to its sector, to the first order.
    let pi = std::f64::consts::PI;
    let exact = (pi * r * r + (1.0 - pi / 4.0) * r * g) * h;
    let v = enclose_volume(&b, 1e-9, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.lo <= exact && exact <= v.hi, "{v:?} misses {exact}");
    assert!(v.settle == Settle::Reached && v.cells < 300, "{v:?}");
    for shell in b.shells() {
        let mut scratch = Scratch::new();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let sign = volume_sign(&b, shell.id(), &mut scratch, &mut budget, &stop).unwrap();
        assert_eq!(sign == Sign::Positive, shell.region().is_solid());
    }
}

/// What a trim's reach is read from: a box that ends on a slit holds one of its two sides at least,
/// and not always the one that the trim is read on, so the reach has the gap too.
#[test]
fn a_box_that_ends_on_a_slit_is_within_the_gap_of_both_sides() {
    let g = 1e-9;
    let points = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0], [0.0, -g]];
    let points = points
        .iter()
        .flat_map(|p| [0.0, 1.0].map(|y| [p[0], y, p[1]]));
    let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
    let net = NurbsSurface::new(
        knots(&[0.0, 0.0, 0.7, 1.5, 2.2, 2.2]),
        knots(&[0.0, 0.0, 1.0, 1.0]),
        Net::new(4, 2, points.collect()).unwrap(),
        None,
    );
    let s = Surface::Nurbs(Arc::new(net.unwrap().with_period(ParamAxis::U).unwrap()));
    for cut in [2.2, 3.0 * 2.2] {
        for (a, b) in [(cut - 0.1, cut), (cut, cut), (cut, cut + 0.1)] {
            let uv = Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap();
            let z = s.box_over(uv).unwrap();
            let (lo, hi) = (z.min().z, z.max().z);
            assert!(lo <= 0.0 && hi >= -g, "{a} {b}: {z:?}");
        }
    }
}

/// Case 2 with a trim that runs to and fro over the cut by a rounding: the slit is in the face.
#[test]
fn a_trim_that_wavers_over_a_slit_holds_its_volume() {
    let body = Body {
        trim: spikes(40.0 * f64::EPSILON),
        ..slit_on_the_edge(5e-9, 1.0)
    };
    body.holds(1e-6);
}

/// Case 2 with a net closed both ways and folded flat, so that its two cuts cross in the face:
/// open by 5e-9 each, both slits count; shut, the cells that end on a cut are read by one formula.
#[test]
fn two_cuts_that_cross_in_a_face_hold_its_volume_in_few_cells() {
    let w = BOX[0];
    for (g, asks) in [(5e-9, [1e-4, 1e-6]), (0.0, [1e-6, 1e-10])] {
        let body = Body {
            rows: vec![
                [0.0, -w / 2.0, 0.0],
                [w / 2.0, 0.0, 0.0],
                [1.5 * w, -w, 0.0],
                [2.0 * w, -w / 2.0 - g, 0.0],
            ],
            u0: 2.5 * w,
            fold: Some(g),
            late: false,
            ..slit_inside(g)
        };
        let b = body.build();
        for ask in asks {
            body.holds(ask);
            let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(v.cells < 200, "{v:?}");
        }
    }
}

/// A cut of a moved copy is written in one float, and `x` grows there `8e9` as fast as `u`: how far
/// the net's two sides are apart is wider than what is asked. It is told in a few cells, not at the
/// cell cap, and the range holds the volume.
#[test]
fn a_width_the_cut_s_rounding_keeps_out_of_reach_is_given_up_early() {
    let b = past_a_cut(2.5e-10, 2.0, -4.0).build();
    let v = enclose_volume(&b, 1e-6, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(v.settle, Settle::Floor, "{v:?}");
    assert!(v.holds(120.0) && v.width() < 1.5, "{v:?}");
    assert!(v.cells < 8000, "{v:?}");
}

/// A face trimmed along its own crease, which leans: `u` does not move there, so the cells between
/// the crease and the base hold nothing, and never showed it (34 wide at the cell cap).
#[test]
fn a_face_trimmed_along_a_leaning_crease_is_enclosed_in_few_cells() {
    let body = Body {
        rows: vec![[-4.0, -4.0, 0.0], [0.0, 0.0, 0.0], [0.5, 0.7, 0.2]],
        trim: vec![(0.0, 0.0), (1.0, 0.0)],
        lean: 0.25,
        ..past_a_line([4.0, 5.0, 6.0], 0.0, false)
    };
    body.holds(1e-10);
    let v = enclose_volume(&body.build(), 1e-10, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.cells < 200, "{v:?}");
}

/// Beside a crease with a very steep span past it the first cells are huge, and the rounding they
/// leave in the running sums hid that the enclosure was as narrow as asked.
#[test]
fn a_huge_first_cell_does_not_hide_a_narrow_enclosure() {
    let e = 8.0 * f64::EPSILON;
    let body = Body {
        trim: vec![(0.0, -2.5 * e), (1.0, -2.5 * e)],
        ..past_a_line([4.0, 5.0, 6.0], 5e-6, false)
    };
    let v = enclose_volume(&body.build(), 1e-10, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(v.settle == Settle::Reached && v.cells < 200, "{v:?}");
}

/// Each spline trim of `d` on another parameter, `shift`'s: the joins of the same path then lie
/// between floats.
fn on_another_parameter(d: &mut Draft, b: &Brep, shift: ParamShift) {
    for f in b.faces() {
        for l in &mut d.face_mut(f.id()).unwrap().loops {
            for u in &mut l.uses {
                let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                    continue;
                };
                let Curve2::Nurbs(n) = &*curve else { continue };
                let mut knots: Vec<f64> = n.knots().iter().map(|&t| shift.unapply(t)).collect();
                // Held a little past either end: the moved ends round.
                let last = knots.len() - 1;
                knots[0] -= 1e-6;
                knots[last] += 1e-6;
                let over = Extent1d::new(knots[0], knots[last]).unwrap();
                let knots = [&knots[..1], &knots[..], &knots[last..]].concat();
                let uv = n.points();
                let held = [&uv[..1], uv, &uv[uv.len() - 1..]].concat();
                let ends = [held[0], held[held.len() - 1]].map(|[u, v]| Point2::new(u, v));
                let points = held.iter().map(|&[u, v]| [u, v, 0.0]).collect();
                let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
                let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
                let on = OnChart::new(Curve::Nurbs(Arc::new(c)), chart, over, ends).unwrap();
                *curve = Curve2::OnChart(Arc::new(on.reparametrized(shift).unwrap()));
            }
        }
    }
}

/// A trim that turns about a crease, inside cells that one formula reads: at knots, and at joins
/// that no float tells. It passes the line by less than its place is told to, onto a steep span.
#[test]
fn a_trim_that_turns_on_a_crease_holds_its_volume() {
    let short = 1e-10;
    for lean in [0.0, 0.25] {
        for d in [0.0, 1e-15, 3e-12] {
            // To and fro over the line, by unlike slopes on the two sides of each join.
            let turns = [0.0, 0.07, 0.31, 0.3125, 0.5, 0.77, 1.0];
            let trim = (turns.iter().enumerate())
                .map(|(i, &s)| (s, if i % 2 == 0 { -d } else { d }))
                .collect();
            let body = Body {
                rows: vec![[-4.0, -4.0, 0.0], [0.0, 0.0, 0.0], [short, 1e-4, 0.0]],
                trim,
                lean,
                ..past_a_line([4.0, 5.0, 6.0], 0.0, false)
            };
            for (by, stretch) in [(0.0, 1.0), (0.7, 1.0), (0.1, 1.0 / 3.0), (-0.3, 1.9)] {
                let (mut draft, plain) = (body.draft(), body.build());
                let shift = ParamShift::try_affine(by, stretch).unwrap();
                if shift != ParamShift::NONE {
                    on_another_parameter(&mut draft, &plain, shift);
                }
                let b = draft.finish(&Document::default()).unwrap().0;
                let mut budget = Budget::unlimited();
                let v = enclose_volume(&b, 1e-7, &mut budget, &Stop::new()).unwrap();
                let told = v.settle == Settle::Reached && v.cells < 200;
                assert!(v.holds(120.0) && told, "{lean} {d:e} {by} {stretch}: {v:?}");
            }
        }
    }
}

/// A body with no line passed keeps its cells, and its range to the bit.
#[test]
fn a_body_with_no_line_passed_keeps_its_range() {
    let b = generate(Kind::Cone, 1, 1).unwrap().draft;
    let b = b.finish(&Document::default()).unwrap().0;
    let v = enclose_volume(&b, 1e-4, &mut Budget::unlimited(), &Stop::new()).unwrap();
    // The cells as before a line passed by a rounding was counted. The range was then rounded once
    // a cell, some 90 floats wider at either end; now their sum is rounded once.
    let once_a_cell = (0x4023_88a3_2782_4b85, 0x4023_88b0_2040_fce7);
    let kept = (0x4023_88a3_2782_4be2, 0x4023_88b0_2040_fc8b, 116);
    assert_eq!((v.lo.to_bits(), v.hi.to_bits(), v.cells), kept);
    assert!(once_a_cell.0 < kept.0 && kept.1 < once_a_cell.1);
}

/// A cubic piece of a path, in units of the path's size.
type Span = [[f64; 2]; 4];

fn straight(a: [f64; 2], b: [f64; 2]) -> Span {
    let at = |k: f64| [0, 1].map(|i| a[i] + (b[i] - a[i]) * k / 3.0);
    [a, at(1.0), at(2.0), b]
}

/// A box `[-4, 0] x [0, 5] x [0, 6]` whose top is a net closed both ways, folded flat in the
/// top's plane. Its two cuts cross at the middle of the edge `x = 0`, `(0, 0)` of `path`, which
/// the edge's trim follows there, a millionth in size. The face is on the net's third copy along
/// `u`, where a line's float is off its place.
fn about_a_corner(path: &[Span]) -> Brep {
    let ([w, l, t], size) = ([4.0, 5.0, 6.0], 1e-6);
    let doc = Document::default();
    let mut d = block([w, l, t], 0.0);
    let b = block([w, l, t], 0.0).finish(&doc).unwrap().0;
    let us = [0.0, 1.1, 2.2 + w + 1.0, 2.0 * (1.1 + w + 1.0)];
    let u0 = 3.0 * us[3];
    for f in b.faces() {
        let Surface::Plane(p) = f.surface() else {
            panic!("a block's face is a plane")
        };
        let at = |u, v| p.point(Point2::new(u, v));
        let n = (at(1.0, 0.0) - at(0.0, 0.0)).cross(at(0.0, 1.0) - at(0.0, 0.0));
        let z = at(0.0, 0.0).z;
        if n.z.abs() < 0.5 || z < 0.5 * t {
            continue;
        }
        let q = n.z.signum();
        let lo = if q > 0.0 { 0.0 } else { -l };
        let vs = [lo + 0.5 * l, lo + l, lo + 2.0 * l, lo + 2.5 * l];
        let ys = [vs[0], vs[1], lo, vs[0]];
        let pts = ([0.0, 1.1, -w - 1.0, 0.0].iter())
            .flat_map(|&x| ys.map(|y| [x, q * y, z]))
            .collect();
        let knots = |k: &[f64]| KnotVector::new(1, [&k[..1], k, &k[k.len() - 1..]].concat());
        let net = Net::new(4, 4, pts).unwrap();
        let net = NurbsSurface::new(knots(&us).unwrap(), knots(&vs).unwrap(), net, None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        let net = net.with_period(ParamAxis::V).unwrap();
        let r = d.face_mut(f.id()).unwrap();
        r.surface = Surface::Nurbs(Arc::new(net));
        for (lp, rl) in f.loops().zip(&mut r.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!("a block's edge is a curve")
                };
                let (a, b) = (interval.min(), interval.max());
                let (pa, pb) = (curve.point(a), curve.point(b));
                let ends = [pa, pb].map(|p| {
                    let x = if p.x == 0.0 { -2.0 * size } else { p.x };
                    [u0 + x, q * p.y]
                });
                let (mut ts, mut spans) = (vec![a], vec![]);
                if pa.x == 0.0 && pb.x == 0.0 {
                    let way = (ends[1][1] - ends[0][1]).signum();
                    let place = |c: [f64; 2]| [u0 + size * c[0], vs[0] + way * size * c[1]];
                    let path: Vec<Span> = path.iter().map(|s| s.map(place)).collect();
                    let (n, m) = (path.len(), a + 0.5 * (b - a));
                    let half = 2.0 * size / l * (b - a);
                    ts.extend((0..=n).map(|k| m - half + 2.0 * half * k as f64 / n as f64));
                    spans.push(straight(ends[0], path[0][0]));
                    spans.extend(&path);
                    spans.push(straight(path[n - 1][3], ends[1]));
                } else {
                    spans.push(straight(ends[0], ends[1]));
                }
                ts.push(b);
                let mut k = vec![a];
                k.extend(ts.iter().flat_map(|&t| [t; 3]));
                k.push(b);
                let mut ps = vec![ends[0]];
                ps.extend(spans.iter().flat_map(|s| [s[1], s[2], s[3]]));
                let c = NurbsCurve::new(KnotVector::new(3, k).unwrap(), ps, None).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: Extent1d::new(a, b).unwrap(),
                };
            }
        }
    }
    d.finish(&doc).unwrap().0
}

/// The enclosure of `about_a_corner(path)` reaches `ask` and holds the box's volume.
fn corner_holds(path: &[Span], ask: f64) {
    let b = about_a_corner(path);
    let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(v.settle, Settle::Reached, "{v:?}");
    assert!(v.lo <= 120.0 && 120.0 <= v.hi, "{v:?} misses 120");
}

/// A trim that winds round the crossing of two cuts passes each line the same way at each turn.
#[test]
fn a_trim_that_winds_round_a_net_s_corner_holds_its_volume() {
    for turns in [1, 3] {
        let mut path = vec![straight([-2.0, -2.0], [0.0, -1.0])];
        let turn = [[0.0, -1.0], [3.0, 1.5], [-3.0, 1.5], [0.0, -1.0]];
        path.extend(vec![turn; turns]);
        path.push(straight([0.0, -1.0], [-2.0, -2.0]));
        corner_holds(&path, 1e-8);
    }
}

/// `(t^2, t^3)`: however short a piece about the cusp is, both of its speeds have a zero in it.
#[test]
fn a_trim_with_a_cusp_on_a_net_s_corner_keeps_a_bound() {
    let third = 1.0 / 3.0;
    let path = [
        straight([-2.0, -2.0], [1.0, -1.0]),
        [[1.0, -1.0], [-third, 1.0], [-third, -1.0], [1.0, 1.0]],
        straight([1.0, 1.0], [-2.0, 2.0]),
    ];
    corner_holds(&path, 1e-6);
}

/// A double control point on the crossing: the trim's speed is zero there.
#[test]
fn a_trim_that_stops_on_a_net_s_corner_keeps_a_bound() {
    let path = [
        [[-2.0, -2.0], [-1.0, -1.0], [0.0, 0.0], [0.0, 0.0]],
        [[0.0, 0.0], [0.0, 0.0], [-1.0, 1.0], [-2.0, 2.0]],
    ];
    corner_holds(&path, 1e-6);
}

/// A net closed along `v` whose two ends meet up to `x = 0` and are `g` apart at its open end, a last
/// span as short as [`past_a_line`]'s, `step` long: a trim that passes that end between two samples by
/// `k` such spans has the slit `k + 1` times as wide there.
fn slit_past_an_end(step: f64, g: f64, k: f64) -> Body {
    let e = 8.0 * f64::EPSILON;
    let trim = spikes(e)
        .into_iter()
        .map(|(s, u)| (s, if u > 0.0 { (k + 1.0) * e } else { u }));
    Body {
        trim: trim.collect(),
        fold: Some(g),
        late: true,
        ..past_a_line(BOX, step, false)
    }
}

/// Case 2 past an open end: a trim that runs past it between two samples is read there, and the slit
/// beside it is as wide as the net's end span goes on to make it. Read at the end itself, the last of
/// these finished bodies of 120 had the range 127.0 to 128.0, told as reached; with end rows that
/// meet, the control, it held.
#[test]
fn a_trim_past_the_open_end_of_a_slit_net_holds_its_volume() {
    let exact: f64 = BOX.iter().product();
    for g in [0.0, 5e-9] {
        for k in [0.0, 1.0, 10.0, 1000.0] {
            let b = slit_past_an_end(1e-3, g, k).build();
            for ask in [1e2, 1.0] {
                let v = enclose_volume(&b, ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(v.settle, Settle::Reached, "{g} {k} {ask}: {v:?}");
                assert!(v.lo <= exact && exact <= v.hi, "{g} {k} {ask}: {v:?}");
            }
        }
    }
}
