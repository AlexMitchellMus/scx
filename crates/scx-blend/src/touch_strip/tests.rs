// Written for solidcorex. Apache-2.0.
//! What reads as the point a shelf's side closes to, and what only looks like it.

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{SewEdge, SewFace, SewSurface, sew};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::plan::{BlendAsk, Character, character};

/// A block under a floor `z = 0` for `x < 0` and, over `0 <= x <= 1`, two roofs that meet along
/// `y = 0` in the floor carried on: `z = y^2` for `y > 0`, `z = y^2 - turn y (1/2 - x)` for `y < 0`.
/// Two sides at `x = 0` stand between the floor and the roofs, both of no height at the origin. The
/// roofs run smoothly into each other at the middle of the line, `x = 1/2`, whatever `turn` is; at
/// the origin the second rises from the floor by `turn / 2`, and only with `turn` 0 are the three
/// tangent there. (Polynomial, and linear in `x` to be a ruled face.)
fn roofs(turn: f64) -> Brep {
    let p = Point3::new;
    let line = |a, b| SewEdge::Line { a, b };
    // the roofs' ends at `x`, out from the line: `z = t^2 + s t` over `y = t` or `-t`
    let rib = |x: f64, y: f64| {
        let s = if y < 0.0 { turn * (0.5 - x) } else { 0.0 };
        SewEdge::Chain {
            degree: 2,
            ctrl: vec![p(x, 0.0, 0.0), p(x, 0.5 * y, 0.5 * s), p(x, y, 1.0 + s)].into(),
        }
    };
    let flat = |edges: Vec<SewEdge>| SewFace {
        loops: vec![edges],
        surface: SewSurface::Plane,
        probe: None,
    };
    let o = p(0.0, 0.0, 0.0);
    let far = p(1.0, 0.0, 0.0);
    let top = |x: f64, y: f64| rib(x, y).ends().unwrap().1;
    let roof = |y: f64| {
        let [a, b] = [rib(0.0, y), rib(1.0, y)];
        let mut edges = vec![
            line(o, far),
            b.clone(),
            line(top(1.0, y), top(0.0, y)),
            a.reversed(),
        ];
        if y < 0.0 {
            edges = edges.iter().rev().map(SewEdge::reversed).collect();
        }
        let (q, slope) = (p(0.5, 0.5 * y, 0.25), Vec3::new(0.0, -y, 1.0));
        SewFace {
            loops: vec![edges],
            surface: SewSurface::Ruled { a, b },
            probe: Some((q, slope)),
        }
    };
    let (sw, se) = (p(-1.0, -1.0, 0.0), p(0.0, -1.0, 0.0));
    let (nw, ne) = (p(-1.0, 1.0, 0.0), p(0.0, 1.0, 0.0));
    let foot = |x: f64, y: f64| p(x, y, -1.0);
    let faces = [
        flat(vec![
            line(sw, se),
            line(se, o),
            line(o, ne),
            line(ne, nw),
            line(nw, sw),
        ]),
        flat(vec![rib(0.0, 1.0), line(top(0.0, 1.0), ne), line(ne, o)]),
        flat(vec![
            line(o, se),
            line(se, top(0.0, -1.0)),
            rib(0.0, -1.0).reversed(),
        ]),
        roof(1.0),
        roof(-1.0),
        flat(vec![
            line(foot(-1.0, -1.0), foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), foot(1.0, 1.0)),
            line(foot(1.0, 1.0), foot(1.0, -1.0)),
            line(foot(1.0, -1.0), foot(-1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(-1.0, -1.0), sw),
            line(sw, nw),
            line(nw, foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), foot(-1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(1.0, -1.0), foot(1.0, 1.0)),
            line(foot(1.0, 1.0), top(1.0, 1.0)),
            rib(1.0, 1.0).reversed(),
            rib(1.0, -1.0),
            line(top(1.0, -1.0), foot(1.0, -1.0)),
        ]),
        flat(vec![
            line(foot(1.0, 1.0), foot(-1.0, 1.0)),
            line(foot(-1.0, 1.0), nw),
            line(nw, ne),
            line(ne, top(0.0, 1.0)),
            line(top(0.0, 1.0), top(1.0, 1.0)),
            line(top(1.0, 1.0), foot(1.0, 1.0)),
        ]),
        flat(vec![
            line(foot(-1.0, -1.0), foot(1.0, -1.0)),
            line(foot(1.0, -1.0), top(1.0, -1.0)),
            line(top(1.0, -1.0), top(0.0, -1.0)),
            line(top(0.0, -1.0), se),
            line(se, sw),
            line(sw, foot(-1.0, -1.0)),
        ]),
    ];
    let doc = Document::default();
    sew(&faces, Length::from_mm(1e-6), &PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge between two points.
fn between(b: &Brep, ends: [Point3; 2]) -> EdgeId {
    let at = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    let [p, q] = ends;
    b.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            (at(s, p) && at(t, q)) || (at(s, q) && at(t, p))
        })
        .unwrap()
        .id()
}

/// Two roofs that run into each other at the middle of their line and stand up off the floor at
/// its end leave the second rim no cusp there, however the edges read at their middles.
#[test]
fn a_rim_that_leaves_its_upright_at_an_angle_is_no_cusp() {
    let o = Point3::new(0.0, 0.0, 0.0);
    // the second rim leaves at a quarter, at one in two thousand, and along its upright
    for (turn, wanted) in [(0.5, false), (1e-3, false), (0.0, true)] {
        let b = roofs(turn);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let touch = between(&b, [o, Point3::new(1.0, 0.0, 0.0)]);
        assert_eq!(
            character(&b, touch, 0.1, &mut budget, &stop),
            Ok(Character::Smooth),
            "{turn}: at its middle"
        );
        let rims = [
            between(&b, [o, Point3::new(0.0, 1.0, 1.0)]),
            between(&b, [o, Point3::new(0.0, -1.0, 1.0 + 0.5 * turn)]),
        ];
        for rim in rims {
            let ask = BlendAsk {
                edges: vec![rim],
                size: crate::Size::Radius(Length::from_mm(0.1)),
                section: Section::Circle,
            };
            let found = super::line(&b, &[ask], &mut budget, &stop).unwrap();
            assert_eq!(found.is_some(), wanted, "{turn}: {found:?}");
        }
    }
}
