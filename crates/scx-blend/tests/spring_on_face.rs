// Written for solidcorex. Apache-2.0.
//! A setback corner's spring curve kept on its face beside curved faces (#2343 (d),
//! condition 1; the pin's `issue_2343_curved_setback.rs`
//! `bored_d_prism_spring_curve_leaving_the_top_names_the_setback_that_keeps_it`), against
//! the closed form.
//!
//! **The bored D prism**: the disc of radius 10 less `x > 8`, 20 high, bored about its axis
//! with radius 6.9 (the top a strip 1.1 wide beside the chord). Its top corner
//! `V = (8, 6, 20)`: the chord, the upright and the arc rounded 1, 1.5 and 2, all set back
//! the same along each edge at `V`. The top is a plane, so its spring curve is the parabola
//! `(P, X, Q)`: `P` on the chord's rail `x = 7`, `s` along the chord from `V`; `Q` on the
//! arc's rail `rho = 8`, `s` along the arc; `X` where the rails' tangents there cross. From
//! `s = 7.8068` the parabola dips into the bore.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, CurvedFillWhy, FillError, InsertError, SetBack, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The D prism of flat 8, bored about its axis with radius `bore`.
fn bored_prism(bore: f64) -> Brep {
    let disc = with_cx(|cx| scx_make::cylinder(&up(p(0.0, 0.0, 0.0)), mm(10.0), mm(20.0), cx))
        .unwrap()
        .body;
    let cut = with_cx(|cx| {
        scx_make::block(
            &up(p(8.0, -50.0, -50.0)),
            [mm(50.0), mm(100.0), mm(100.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let prism = with_cx(|cx| boolean(&disc, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let hole = with_cx(|cx| scx_make::cylinder(&up(p(0.0, 0.0, -1.0)), mm(bore), mm(22.0), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&prism, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {q:?}");
    best.1.unwrap()
}

/// The bored prism's corner at `V` rounded 1, 1.5 and 2, set back `asked` along each edge.
fn rounded(asked: f64) -> Result<Brep, InsertError> {
    let body = bored_prism(6.9);
    let edges =
        [p(8.0, 0.0, 20.0), p(8.0, 6.0, 5.0), p(-10.0, 0.0, 20.0)].map(|q| edge_at(&body, q));
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip([1.0, 1.5, 2.0])
        .map(|(&e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let v = body
        .vertices()
        .find(|x| (x.point() - p(8.0, 6.0, 20.0)).length() < 1e-9)
        .unwrap()
        .id();
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&e| SetBack {
                edge: e,
                vertex: Some(v),
                distance: mm(asked),
            })
            .collect(),
        ..BlendOptions::default()
    };
    with_cx(|cx| scx_blend::blend_with(&body, &asks, &opts, cx)).map(|b| b.done.body)
}

/// The least distance from the axis of the top's spring curve when every setback is `s`, by
/// its closed form (module docs), over 20000 even steps of the parabola's parameter.
fn top_spring_least_rho(s: f64) -> f64 {
    let p = (7.0, 6.0 - s);
    let psi = fmath::atan2(6.0, 8.0) + s / 10.0;
    let q = (8.0 * fmath::cos(psi), 8.0 * fmath::sin(psi));
    let along = (7.0 - q.0) / fmath::sin(psi);
    let x = (7.0, q.1 - along * fmath::cos(psi));
    (0..=20000)
        .map(|i| {
            let t = f64::from(i) / 20000.0;
            let (a, b, c) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
            fmath::hypot(a * p.0 + b * x.0 + c * q.0, a * p.1 + b * x.1 + c * q.1)
        })
        .fold(f64::INFINITY, f64::min)
}

/// Asked 8.5 at `V`, the top's spring curve dips into the bore: refused, naming the largest
/// common scale of the setbacks that keeps every spring curve on its face. Named, the setback
/// lies within 1e-3 below the closed form's limit 7.8068 (the pin's bound): the spring is
/// proved clear of the bore along the direction between their hull points
/// (`Curve::proved_apart`, the pin's `on_face::apart`), where the axis boxes alone stopped
/// 6.3e-3 short. Asked the named setback, the corner builds a solid.
#[test]
fn bored_d_prism_spring_curve_leaving_the_top_names_the_setback_that_keeps_it() {
    let (bore, asked) = (6.9, 8.5);
    let (mut clear, mut into) = (7.0, 8.0);
    for _ in 0..50 {
        let mid = 0.5 * (clear + into);
        if top_spring_least_rho(mid) > bore {
            clear = mid;
        } else {
            into = mid;
        }
    }
    let limit = clear;
    assert!((limit - 7.8068).abs() < 1e-4, "{limit}");
    let Err(InsertError::Fill {
        cause: FillError::Curved(CurvedFillWhy::SpringLeaves { clear: Some(k), .. }),
        ..
    }) = rounded(asked)
    else {
        panic!("asked {asked}: not refused as the spring leaving the top")
    };
    let named = k * asked;
    assert!(top_spring_least_rho(named) > bore, "{named}");
    assert!(
        named < limit && named > limit - 1e-3,
        "{named} against the limit {limit}"
    );
    let out = rounded(named).unwrap();
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}
