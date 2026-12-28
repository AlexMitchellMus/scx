// Written for solidcorex. Apache-2.0.
//! Faces of a boss moved, built here before the pin built them and held to closed forms: a side
//! whose corners lie on the rim of the disc below (solidcore #37776), and a round about a round
//! boss together with both faces it touches (#41693).

#![allow(clippy::unwrap_used)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::repin_c34::{holds, mm, on_edge, op, region, rod, slab, up};

/// The one face all of whose edges lie where `on` holds.
fn face_on(b: &Brep, on: impl Fn(Point3) -> bool) -> FaceId {
    let mut found = b.faces().map(scx_brep::Face::id).filter(|&f| {
        b.edges()
            .filter(|e| e.fins().any(|x| x.face == f))
            .all(|e| on_edge(b, e.id(), &on))
    });
    let one = found.next().unwrap();
    assert_eq!(found.next(), None);
    one
}

fn moved(b: &Brep, faces: &[FaceId], by: f64) -> Brep {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(by))).collect();
    let doc = Document::default();
    offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A disc of radius 36 and height 2 with a regular post of `n` sides on it, 5 high, its corners on
/// the disc's rim. A side moved in by `d` takes off a strip `d` wide; its neighbours turn by
/// `2 pi / n` from it, so the strip's far side is longer by `2 d / tan(2 pi / n)`. The disc's top
/// is `n` pieces outside the post, and three of them run together where the side leaves the rim.
#[test]
fn a_side_of_a_post_with_its_corners_on_the_rim_moves_in() {
    let (r, low, high) = (36.0, 2.0, 5.0);
    for (n, turn) in [(4_u32, 0.2), (5, 0.0), (7, 1.1)] {
        let step = TAU / f64::from(n);
        let corner = |k: u32| {
            let a = turn + step * f64::from(k);
            [r * fmath::cos(a), r * fmath::sin(a)]
        };
        let corners: Vec<[f64; 2]> = (0..n).map(corner).collect();
        let doc = Document::default();
        let post = extrude(
            &region(&corners),
            &up([0.0, 0.0, low]),
            Span::new(mm(0.0), mm(high)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let part = op(&rod(&up([0.0; 3]), r, low), &post, BooleanOp::Union);
        let (apothem, side) = (r * fmath::cos(0.5 * step), 2.0 * r * fmath::sin(0.5 * step));
        let mid = turn + 0.5 * step;
        let out = [fmath::cos(mid), fmath::sin(mid)];
        let wall = face_on(&part, |p| {
            (p.x * out[0] + p.y * out[1] - apothem).abs() < 1e-7
        });
        let whole = PI * r * r * low + f64::from(n) * 0.5 * apothem * side * high;
        for d in [0.4, 2.5, 5.0] {
            let strip = d * (side + d / fmath::tan(step));
            holds(
                &format!("{n} sides, in by {d}"),
                &moved(&part, &[wall], -d),
                2 * n as usize + 1,
                whole - strip * high,
                1e-6,
            );
        }
    }
}

/// What a square corner of side `r` keeps outside its quarter round, turned about an axis: the
/// corner stands `reach` from it, and `way` (1 or -1) says whether the square lies past the corner
/// or before it. Pappus: the square's turn less the quarter disc's.
fn turned_corner(r: f64, reach: f64, way: f64) -> f64 {
    let square = r * r * (reach + way * 0.5 * r);
    let quarter = 0.25 * PI * r * r * (reach + way * (r - 4.0 * r / (3.0 * PI)));
    TAU * (square - quarter)
}

/// A block 50 x 50 x 12 with a boss of radius 14 and height 9 on it, its rim or its foot rounded
/// 3. The round and both faces it touches move out by `d`: the rim's round grows by it, the foot's
/// shrinks by it.
#[test]
fn a_round_about_a_boss_moves_with_both_faces_it_touches() {
    let (wide, thick, reach, tall, round) = (50.0, 12.0, 14.0, 9.0, 3.0);
    let block = slab([-25.0, -25.0, 0.0], [wide, wide, thick]);
    let boss = op(
        &block,
        &rod(&up([0.0, 0.0, thick]), reach, tall),
        BooleanOp::Union,
    );
    let far = |p: Point3| fmath::hypot(p.x, p.y);
    for rim in [true, false] {
        let level = if rim { thick + tall } else { thick };
        let edges: Vec<EdgeId> = boss
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| {
                on_edge(&boss, e, |p| {
                    (far(p) - reach).abs() < 1e-9 && (p.z - level).abs() < 1e-9
                })
            })
            .collect();
        assert_eq!(edges.len(), 1);
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(round)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let part = blend(&boss, &[ask], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body;
        let of_kind = |is: fn(&Surface) -> bool| {
            let mut found = part.faces().filter(|f| is(f.surface()));
            let one = found.next().unwrap().id();
            assert!(found.next().is_none());
            one
        };
        let faces = [
            of_kind(|s| matches!(s, Surface::Torus(_))),
            of_kind(|s| matches!(s, Surface::Cylinder(_))),
            face_on(&part, |p| (p.z - level).abs() < 1e-7),
        ];
        for d in [-1.0, -0.2, 0.7] {
            let (r, block, post) = (
                reach + d,
                wide * wide * if rim { thick } else { thick + d },
                if rim { tall + d } else { tall - d },
            );
            let want = if rim {
                block + PI * r * r * post - turned_corner(round + d, r, -1.0)
            } else {
                block + PI * r * r * post + turned_corner(round - d, r, 1.0)
            };
            let name = format!("rim {rim}, by {d}");
            holds(&name, &moved(&part, &faces, d), 9, want, 1e-6);
        }
    }
}
