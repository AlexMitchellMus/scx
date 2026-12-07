// Written for solidcorex. Apache-2.0.
//! Two extrusions of one closed spline outline whose walls coincide over part of each (the
//! pin's `Surface::base_coincidence_check` for a partial overlap, ledger-surface-11): the
//! first from z = 0 to 2, the second from z = 1 to 3, so their procedural walls are one
//! surface between z = 1 and 2 but their records differ (each generator stands at its own
//! height), which `scx_ssi::analytic::twin` does not take as one record. The Boolean reads
//! each wall through its net (`scx_surface::read_as`), and the two nets' shared region is the
//! general intersector's (`scx_ssi::general::region`, PF694). Also with the outline drawn from
//! the opposite point, so the second wall's seam is half way round from the first's, and with
//! the outline in eight walls (one per spline piece) as well as one joined wall.
//!
//! Truth by Cavalieri: every section is the outline, of area `A` (Green's theorem over its
//! cubic pieces, exact by three-point Gauss), so the union is `3 A`, the intersection and
//! the difference each `A`. Each result passes the full check.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Span;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};

/// The outline's points, closed, from (2, 0); `opposite` starts it at (-2, 0) instead.
fn outline(opposite: bool) -> Vec<[Point2; 4]> {
    let mut p = vec![
        (2.0, 0.0),
        (1.51, 1.14),
        (0.0, 1.35),
        (-1.51, 1.14),
        (-2.0, 0.0),
        (-1.31, -0.986),
        (0.0, -1.65),
        (1.31, -0.986),
    ];
    if opposite {
        p.rotate_left(4);
    }
    p.push(p[0]);
    let p: Vec<Point2> = p.into_iter().map(|(x, y)| Point2::new(x, y)).collect();
    fit_beziers(&p, Closure::Closed).unwrap()
}

/// The area inside the cubic pieces, by Green's theorem: `x y'` is of degree 5 on each, so
/// three-point Gauss integrates it exactly.
fn area(pieces: &[[Point2; 4]]) -> f64 {
    let g = 0.6_f64.sqrt();
    let mut a = 0.0;
    for b in pieces {
        for (t, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
            let t = 0.5 * (t + 1.0);
            let s = 1.0 - t;
            let bw = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            let dw = [
                -3.0 * s * s,
                3.0 * s * (s - 2.0 * t),
                3.0 * t * (2.0 * s - t),
                3.0 * t * t,
            ];
            let x: f64 = (0..4).map(|i| bw[i] * b[i].x).sum();
            let dy: f64 = (0..4).map(|i| dw[i] * b[i].y).sum();
            a += 0.5 * w * x * dy;
        }
    }
    a.abs()
}

/// The outline extruded from `z0` to `z1`, its pieces one wall when `joined`.
fn part(pieces: &[[Point2; 4]], z0: f64, z1: f64, joined: bool, doc: Document) -> Brep {
    let segs: Vec<Segment> = pieces
        .iter()
        .map(|b| Segment::cubic(b[0], b[1], b[2], b[3]))
        .collect();
    let joins = if joined {
        vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()]
    } else {
        Vec::new()
    };
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    scx_make::extrude_joined(
        &r,
        &joins,
        &f,
        Span::new(Length::from_mm(z0), Length::from_mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[test]
fn spline_extrusions_stacked_along_their_direction_share_their_walls() {
    let doc = Document::default();
    let mut failed = Vec::new();
    for joined in [true, false] {
        for opposite in [false, true] {
            let first = outline(false);
            let a_area = area(&first);
            let a = part(&first, 0.0, 2.0, joined, doc);
            let b = part(&outline(opposite), 1.0, 3.0, joined, doc);
            for (op, want) in [
                (BooleanOp::Union, 3.0 * a_area),
                (BooleanOp::Intersect, a_area),
                (BooleanOp::Subtract, a_area),
            ] {
                let case = format!("joined {joined}, opposite {opposite}, {op:?}");
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = match boolean(&a, &b, op, &mut cx) {
                    Ok(d) => d.body,
                    Err(e) => {
                        failed.push(format!("{case}: {e:?}"));
                        continue;
                    }
                };
                let found =
                    scx_check::check(&got, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full)
                        .unwrap();
                if !found.is_clean() {
                    failed.push(format!("{case}: {:?}", found.list));
                }
                if got.regions().filter(|r| r.is_solid()).count() != 1 {
                    failed.push(format!("{case}: not one solid"));
                }
                let v = volume(&got);
                if (v - want).abs() > 1e-9 * want {
                    failed.push(format!("{case}: volume {v} want {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
