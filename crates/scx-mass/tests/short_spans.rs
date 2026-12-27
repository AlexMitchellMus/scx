// Written for solidcorex. Apache-2.0.
//! Corners a few floats from another column end. A box's edges along `x`, and their pcurves,
//! are splines that go over a large part of the edge on a span a few floats long. The start
//! lays no column that thin, so the span lies inside a wider cell, and the enclosure must
//! still take the cell apart at the span's ends. It held 90 and not 120.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document, Draft, EdgeId};
use scx_curve::{Curve, Curve2};
use scx_mass::{Settle, Sign, enclose_volume, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::{Kind, generate};

/// The box's volume.
const TRUTH: f64 = 120.0;

/// A spline along an edge over `[lo, hi]`: its degree, its inner knots, and at each control
/// point the part of the edge it lies at and its step off the edge, out of the box along `y`.
#[derive(Clone)]
struct Along {
    degree: usize,
    range: (f64, f64),
    knots: Vec<f64>,
    at: Vec<(f64, f64)>,
}

impl Along {
    fn new(degree: usize, range: (f64, f64), knots: &[f64], at: &[f64]) -> Self {
        Self {
            degree,
            range,
            knots: knots.to_vec(),
            at: at.iter().map(|&x| (x, 0.0)).collect(),
        }
    }

    fn knots(&self) -> KnotVector {
        let mut k = vec![self.range.0; self.degree + 1];
        k.extend(&self.knots);
        k.extend(vec![self.range.1; self.degree + 1]);
        KnotVector::new(self.degree, k).unwrap()
    }

    fn interval(&self) -> Extent1d {
        Extent1d::new(self.range.0, self.range.1).unwrap()
    }
}

/// The box `[0, 4] x [0, 5] x [0, 6]`.
fn block() -> Draft {
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let map = Affine::from_axes(
        Vec3::new(4.0, 0.0, 0.0),
        Vec3::new(0.0, 5.0, 0.0),
        Vec3::new(0.0, 0.0, 6.0),
        Point3::ORIGIN,
    );
    d.transform(&map, &Document::default()).unwrap();
    d
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The box with each edge along `x` the spline `edge`, its pcurve on the face across `z`
/// the spline `flat` and on the face across `y` the spline `side`.
fn splined(edge: &Along, flat: &Along, side: &Along) -> Brep {
    let (plain, mut d) = (finish(block()), block());
    let out = |y: f64| (y - 2.5).signum();
    // An edge along `x`: its ends and its own range.
    let ends = |id: EdgeId| {
        let e = plain.edges().find(|e| e.id() == id).unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a box's edge is a curve");
        };
        let (a, b) = (interval.min(), interval.max());
        let (p, q) = (curve.point(a), curve.point(b));
        ((p.x - q.x).abs() > 1.0).then_some((p, q, a, b))
    };
    for e in plain.edges() {
        let Some((p, q, _, _)) = ends(e.id()) else {
            continue;
        };
        let points = edge.at.iter().map(|&(part, step)| {
            let x = p + (q - p) * part;
            [x.x, x.y + step * out(x.y), x.z]
        });
        let c = NurbsCurve::new(edge.knots(), points.collect(), None).unwrap();
        d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: edge.interval(),
        };
    }
    for f in plain.faces() {
        let s = f.surface();
        let at = |u, v| s.point(Point2::new(u, v));
        let (o, du, dv) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
        let trim = if (du - o).cross(dv - o).z.abs() > 0.5 {
            flat
        } else {
            side
        };
        let rec = d.face_mut(f.id()).unwrap();
        for (lp, rl) in f.loops().zip(&mut rec.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let Some((_, _, a, b)) = ends(u.edge().id()) else {
                    continue;
                };
                let UseGeom::Pcurve { curve, .. } = ru.geom.clone() else {
                    panic!("a box's use has a pcurve");
                };
                let points = trim.at.iter().map(|&(part, step)| {
                    let q = curve.point(a + (b - a) * part);
                    let step = step * out(s.point(q).y);
                    [q.x + step * (du - o).y, q.y + step * (dv - o).y]
                });
                let c = NurbsCurve::new(trim.knots(), points.collect(), None).unwrap();
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::Nurbs(Arc::new(c)),
                    interval: trim.interval(),
                };
            }
        }
    }
    finish(d)
}

/// The enclosure of `b` reaches each width asked and holds the box's volume.
fn holds(b: &Brep, name: &str) {
    for width in [1e-3, 1e-9] {
        let mut budget = Budget::new(1_000_000);
        let v = enclose_volume(b, width, &mut budget, &Stop::new()).unwrap();
        assert!(
            v.holds(TRUTH) && v.settle == Settle::Reached && v.width() <= width,
            "{name}, width {width:e}: {v:?}"
        );
    }
}

/// `x` moved up by `n` floats.
fn up(x: f64, n: u64) -> f64 {
    f64::from_bits(x.to_bits() + n)
}

const UNIT: (f64, f64) = (0.0, 1.0);

/// The edges and all their pcurves the polyline of the inner knots `knots` that comes to the
/// parts `at` there.
fn polyline(range: (f64, f64), knots: &[f64], at: &[f64]) -> Brep {
    let c = Along::new(1, range, knots, at);
    splined(&c, &c, &c)
}

#[test]
fn a_short_first_span_is_held() {
    for d in [1e-30, 2e-16, 1.5e-15, 1.7e-15, 1.8e-15, 1e-13] {
        holds(&polyline(UNIT, &[d], &[0.0, 0.25, 1.0]), &format!("{d:e}"));
    }
}

#[test]
fn a_short_last_span_is_held() {
    for n in [1, 2, 15, 16, 17, 100] {
        let k = f64::from_bits(1.0_f64.to_bits() - n);
        let b = polyline(UNIT, &[k], &[0.0, 0.75, 1.0]);
        holds(&b, &format!("{n} floats"));
    }
}

/// From an even and from an odd float: the middle of a span one float wide rounds onto one
/// end or the other, and at its far end a curve is read on the next span.
#[test]
fn a_short_span_inside_an_edge_is_held() {
    for k in [0.4, up(0.4, 1)] {
        for n in [1, 2, 3, 32, 33] {
            let b = polyline(UNIT, &[k, up(k, n)], &[0.0, 0.3, 0.55, 1.0]);
            holds(&b, &format!("{k:?}, {n} floats"));
        }
    }
}

#[test]
fn two_short_spans_together_are_held() {
    for (knots, at) in [
        (vec![7e-16, 1.4e-15], vec![0.0, 0.2, 0.3, 1.0]),
        (vec![1.5e-15, 3e-15], vec![0.0, 0.2, 0.3, 1.0]),
        (vec![1.5e-15, 1.0 - 1e-15], vec![0.0, 0.2, 0.8, 1.0]),
        (
            vec![0.4, up(0.4, 5), up(0.4, 9)],
            vec![0.0, 0.3, 0.4, 0.5, 1.0],
        ),
    ] {
        holds(&polyline(UNIT, &knots, &at), &format!("{knots:?}"));
    }
}

/// How close is too close grows with the parameter: far out a longer span is dropped.
#[test]
fn a_short_span_far_out_is_held() {
    for n in [1, 4, 15, 17] {
        let b = polyline((1e3, 1e3 + 1.0), &[up(1e3, n)], &[0.0, 0.25, 1.0]);
        holds(&b, &format!("1e3, {n} floats"));
        let k = 1e6 + 0.5;
        let b = polyline((1e6, 1e6 + 1.0), &[k, up(k, n)], &[0.0, 0.3, 0.55, 1.0]);
        holds(&b, &format!("1e6, {n} floats"));
    }
}

/// Quadratics: a double knot is a corner, a simple one a jump of the second derivative.
#[test]
fn a_short_span_of_a_quadratic_is_held() {
    let (d, k, l) = (1.5e-15, 0.4, up(0.4, 7));
    for (knots, at) in [
        (vec![d, d], vec![0.0, 0.1, 0.25, 0.7, 1.0]),
        (vec![d], vec![0.0, 0.1, 0.6, 1.0]),
        (vec![k, k, l, l], vec![0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 1.0]),
        (vec![k, l, l], vec![0.0, 0.1, 0.25, 0.5, 0.7, 1.0]),
    ] {
        let c = Along::new(2, UNIT, &knots, &at);
        holds(&splined(&c, &c, &c), &format!("{knots:?}"));
    }
}

/// The sign's coarse columns over such a span are laid as span cells when they refine.
#[test]
fn a_body_with_short_spans_has_a_positive_sign() {
    let b = polyline(UNIT, &[1.5e-15], &[0.0, 0.25, 1.0]);
    for s in b.shells().filter(|s| s.region().is_solid()) {
        let (mut scratch, mut budget) = (Scratch::new(), Budget::new(1_000_000));
        let sign = volume_sign(&b, s.id(), &mut scratch, &mut budget, &Stop::new());
        assert_eq!(sign.unwrap(), Sign::Positive);
    }
}
