// Written for solidcorex. Apache-2.0.
//! A blend that reaches past the end of the blend beside it (row PF9585). A block with a corner cut
//! out, the cut turned any way about its corner on the flat top: the top edges of its two walls
//! are blended one after the other, and the second reaches further down the hollow edge between
//! the walls than the first.
//!
//! The volumes are integrals over level slices, made apart from the kernel. At the depth `d` under
//! the top the cut is open where a point lies in front of both walls, each wall's front moved back
//! by its own blend: the half-planes `h_i . p >= at_i(d)`. Both stand alike in it, so the body does not
//! depend on which blend is made first, and every row here is built both ways.
//!
//! What stands beside the blend need not be a blend: two plain walls that meet so end it too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndStyle, Size, WallFoot, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// Half the block's width, and the height of its top.
const W: f64 = 5.0;

/// A blend: its size, and whether it is a chamfer.
pub(crate) type Cut = (f64, bool);

/// The cut's own axes: turned about x, then y, then z, by degrees.
pub(crate) fn axes([tx, ty, tz]: [f64; 3]) -> [Vec3; 3] {
    let turn = |v: Vec3, u: Vec3, a: f64| {
        let t = a.to_radians();
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c))
    };
    [Vec3::X, Vec3::Y, Vec3::Z].map(|v| turn(turn(turn(v, Vec3::X, tx), Vec3::Y, ty), Vec3::Z, tz))
}

/// The block less the cut whose corner on the top is `(0, 0, W)` and whose axes are `e`.
pub(crate) fn block(e: [Vec3; 3]) -> Brep {
    let doc = Document::default();
    let make = |frame: Frame, size: [f64; 3]| {
        let size = size.map(Length::from_mm);
        let mut plain = PlainCx::new();
        scx_make::block(&frame, size, &mut plain.cx(&doc))
            .unwrap()
            .body
    };
    let base = Frame::new(Point3::new(-W, -W, -W), Vec3::Z, Vec3::X).unwrap();
    let cut = Frame::new(Point3::new(0.0, 0.0, W) + e[2] * -W, e[2], e[0]).unwrap();
    let (a, b) = (make(base, [2.0 * W; 3]), make(cut, [14.0; 3]));
    let mut plain = PlainCx::new();
    boolean(&a, &b, BooleanOp::Subtract, &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// The top edge of the wall square to `n`: from anywhere on the top, on that wall's line.
pub(crate) fn top_edge(b: &Brep, n: Vec3) -> EdgeId {
    let at = |v| b.vertex(v).unwrap().point();
    let on =
        |p: Point3| (p.z - W).abs() < 1e-6 && (p - Point3::new(0.0, 0.0, W)).dot(n).abs() < 1e-6;
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.ends().into_iter().all(|v| on(at(v))))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// `b` with one edge blended, checked in full with nothing found; or the refusal's text.
fn blended(b: &Brep, e: EdgeId, cut: Cut, proofs: Proofs) -> Result<Brep, String> {
    blended_as(b, e, cut, (proofs, EndStyle::AsBefore, WallFoot::Stop)).map(|(body, _)| body)
}

/// The same under an end style, with the ends it says it stopped at though the opening widens there.
pub(crate) fn blended_as(
    b: &Brep,
    e: EdgeId,
    (size, flat): Cut,
    (proofs, ends, wall_foot): (Proofs, EndStyle, WallFoot),
) -> Result<(Brep, usize), String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let size = Length::from_mm(size);
    let ask = BlendAsk {
        edges: vec![e],
        size: if flat {
            Size::Chamfer(Chamfer::Equal(size))
        } else {
            Size::Radius(size)
        },
        section: if flat {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let opts = BlendOptions {
        ends,
        wall_foot,
        ..BlendOptions::default()
    };
    let made = blend_with(b, &[ask], &opts, &mut cx).map_err(|e| e.to_string())?;
    let stopped = |w: &&Warning| matches!(w.kind, WarningKind::BlendStoppedAtEnd { .. });
    let said = made.done.report.warnings.iter().filter(stopped).count();
    let done = made.done.body;
    let checked = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    assert_eq!(checked.class, Class::Solid, "{checked:?}");
    assert!(checked.is_clean(), "{checked:?}");
    Ok((done, said))
}

pub(crate) fn volume_of(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// How deep the blend reaches down its wall, whose normal is `n`.
pub(crate) fn depth(n: Vec3, (size, flat): Cut) -> f64 {
    if flat {
        size * fmath::hypot(n.x, n.y)
    } else {
        size * (1.0 - n.z)
    }
}

/// Where the wall's front stands along its level normal at the depth `d`.
fn front(n: Vec3, cut @ (size, flat): Cut, d: f64) -> f64 {
    let level = fmath::hypot(n.x, n.y);
    let (wall, deep) = (d * n.z / level, depth(n, cut));
    if d >= deep {
        wall
    } else if flat {
        -size + (deep * n.z / level + size) * d / deep
    } else {
        size * (n.z - 1.0) / level + (d * (2.0 * size - d)).sqrt()
    }
}

/// The part of `poly` where `h . p >= at`.
fn clipped(poly: &[Point2], h: Vec2, at: f64) -> Vec<Point2> {
    let over = |p: Point2| h.x * p.x + h.y * p.y - at;
    let mut out = Vec::new();
    for (i, &p) in poly.iter().enumerate() {
        let q = poly[(i + 1) % poly.len()];
        let (a, b) = (over(p), over(q));
        if a >= 0.0 {
            out.push(p);
        }
        if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
            out.push(p + (q - p) * (a / (a - b)));
        }
    }
    out
}

/// What the two blends take off the block: the integral of the slices they open.
fn taken(e: [Vec3; 3], cuts: [Cut; 2]) -> f64 {
    taken_by(e, cuts, None)
}

/// The same; with `first`, one of the two, a chamfer, made before the other, which stops on its plane.
pub(crate) fn taken_by(e: [Vec3; 3], cuts: [Cut; 2], first: Option<usize>) -> f64 {
    let level = |n: Vec3| Vec2::new(n.x, n.y) * (1.0 / fmath::hypot(n.x, n.y));
    let within = |at: [f64; 2]| {
        let mut poly = vec![
            Point2::new(-W, -W),
            Point2::new(W, -W),
            Point2::new(W, W),
            Point2::new(-W, W),
        ];
        for (n, at) in [e[0], e[1]].into_iter().zip(at) {
            poly = clipped(&poly, level(n), at);
        }
        let twice: f64 = (0..poly.len())
            .map(|i| {
                let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
                p.x * q.y - q.x * p.y
            })
            .sum();
        0.5 * twice
    };
    let open = |d: f64, cuts: [Cut; 2]| {
        let at = [0, 1].map(|i| front(e[i], cuts[i], d));
        let Some(i) = first.filter(|&i| cuts[i].0 > 0.0 && d > depth(e[i], cuts[i])) else {
            return within(at);
        };
        // below the first one's foot the second takes only what lies in front of its plane
        let (n, (size, _)) = (e[i], cuts[i]);
        let (tilt, deep) = (n.z / fmath::hypot(n.x, n.y), depth(n, cuts[i]));
        let plane = -size + (deep * tilt + size) * d / deep;
        let other = 1 - i;
        let wall = d * e[other].z / fmath::hypot(e[other].x, e[other].y);
        let of = |a: f64, b: f64| within(if i == 0 { [a, b] } else { [b, a] });
        of(at[i], wall) + of(plane.max(at[i]), at[other]) - of(plane.max(at[i]), wall)
    };
    let gained = |d: f64| open(d, cuts) - open(d, [(0.0, true); 2]);
    let mut at = [0.0, depth(e[0], cuts[0]), depth(e[1], cuts[1])];
    at.sort_by(f64::total_cmp);
    // Simpson's rule between the depths a blend ends at, the steps closing up at both, where an arc
    // stands upright or level
    let n = 2000_u32;
    at.windows(2)
        .map(|s| {
            let turn = core::f64::consts::PI / f64::from(n);
            let half = 0.5 * (s[1] - s[0]);
            (0..=n)
                .map(|i| {
                    let t = turn * f64::from(i);
                    let w = match i {
                        0 => 1.0,
                        _ if i == n => 1.0,
                        _ if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    };
                    w * gained(s[0] + half * (1.0 - fmath::cos(t))) * fmath::sin(t)
                })
                .sum::<f64>()
                * half
                * turn
                / 3.0
        })
        .sum()
}

/// Both blends made one after the other, `first` of the two walls first, and what they take off.
fn one_by_one(
    b: &Brep,
    e: [Vec3; 3],
    cuts: [Cut; 2],
    first: usize,
    proofs: Proofs,
) -> Result<(Brep, f64), String> {
    let mut body = b.clone();
    for k in [first, 1 - first] {
        let edge = top_edge(&body, e[k]);
        body = blended(&body, edge, cuts[k], proofs)?;
    }
    let off = volume_of(b) - volume_of(&body);
    Ok((body, off))
}

/// The table: every way of leaning with every pair, both ways round.
fn table(leans: &[[f64; 3]], pairs: &[[Cut; 2]], proofs: Proofs) {
    let mut wrong = Vec::new();
    for &lean in leans {
        let e = axes(lean);
        let b = block(e);
        for &cuts in pairs {
            let want = taken(e, cuts);
            for first in [0, 1] {
                match one_by_one(&b, e, cuts, first, proofs) {
                    // the volumes are made to 1e-11 of 875 each, the integral to less
                    Ok((body, got)) => {
                        let counts = [body.faces().count(), body.edges().count()];
                        if (got - want).abs() > 3e-8 || counts != [11, 27] {
                            wrong.push(format!(
                                "{lean:?} {cuts:?} {first}: {got} {want} {counts:?}"
                            ));
                        }
                    }
                    Err(e) => wrong.push(format!("{lean:?} {cuts:?} {first}: {e}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

pub(crate) const LEANS: [[f64; 3]; 7] = [
    [0.0, 0.0, 9.0],
    [8.0, 0.0, 0.0],
    [-8.0, 0.0, 0.0],
    [0.0, 8.0, 0.0],
    [-8.0, -13.5, 2.0],
    [-9.0, 1.0, 2.0],
    [15.0, 10.0, -20.0],
];

const ROUNDS: [[Cut; 2]; 3] = [
    [(1.0, false), (2.0, false)],
    [(1.0, false), (0.7, false)],
    [(0.5, false), (1.0, false)],
];

/// Rounds of unlike radii, the deeper one second and first.
#[test]
fn the_deeper_round_ends_on_the_first_and_on_the_wall_below_it() {
    table(&LEANS, &ROUNDS, Proofs::Sample);
}

/// The same, a chamfer beside a round and beside a chamfer.
#[test]
fn a_chamfer_ends_on_the_blend_beside_it_as_a_round_does() {
    let pairs = [
        [(1.0, true), (2.0, false)],
        [(1.0, false), (2.0, true)],
        [(1.0, true), (2.0, true)],
        [(1.0, true), (0.5, true)],
    ];
    table(&LEANS, &pairs, Proofs::Sample);
}

/// Under Prove as in Sample.
#[test]
fn the_deeper_blend_is_built_under_prove_too() {
    let pairs = [ROUNDS[0], [(1.0, true), (2.0, true)]];
    table(&LEANS[4..], &pairs, Proofs::Prove);
}

/// About the size where the two blends reach the hollow edge at one point: beside it, a hair off it,
/// and at it, where one face cuts the second blend and the body has one vertex and one edge less.
#[test]
fn two_blends_that_reach_the_hollow_edge_at_one_point_are_built() {
    let e = axes([-8.0, -13.5, 2.0]);
    let b = block(e);
    let alike = (1.0 - e[0].z) / (1.0 - e[1].z);
    for off in [-1e-2, -1e-4, 0.0, 1e-4, 1e-2] {
        let cuts = [(1.0, false), (alike + off, false)];
        let want = taken(e, cuts);
        for first in [0, 1] {
            let (body, got) = one_by_one(&b, e, cuts, first, Proofs::Sample).unwrap();
            assert!((got - want).abs() < 3e-8, "{off} {first}: {got} {want}");
            let edges = if off == 0.0 { 26 } else { 27 };
            assert_eq!(body.edges().count(), edges, "{off} {first}");
        }
    }
}

/// Every face on a net, the first blend's too.
#[test]
fn the_deeper_round_ends_so_on_nets_too() {
    for lean in LEANS {
        let e = axes(lean);
        let b = block(e);
        for cuts in [ROUNDS[0], ROUNDS[2]] {
            let first = blended(&b, top_edge(&b, e[0]), cuts[0], Proofs::Sample).unwrap();
            let nets = scx_bodyq::nurbs_twin(&first, &[]).unwrap().body;
            let both = blended(&nets, top_edge(&nets, e[1]), cuts[1], Proofs::Sample).unwrap();
            let (got, want) = (volume_of(&b) - volume_of(&both), taken(e, cuts));
            assert!((got - want).abs() < 3e-8, "{lean:?} {cuts:?}: {got} {want}");
        }
    }
}

/// A window through a wall 3 thick, its sides leaning out to `x = 2.6` and in again past it: the round
/// 2.8 of its top edge passes both walls of each side, and stops on each carried on up. Taken off:
/// `int_0^2.8 (2.8 - sqrt(2.8^2 - (2.8 - x)^2)) w(x) dx`, `w` the window's width at `x`. The pin refuses
/// it as too large past 2.59, where a chamfer of 2.8 there stops on the walls too (row PF5612).
#[test]
fn a_round_past_two_plain_walls_ends_on_both() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let prism = |p: &[[f64; 2]], z: [f64; 2]| {
        let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
        let sides = (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        made::extrude(&region, &Frame::WORLD, Span::new(mm(z[0]), mm(z[1])), &doc)
            .unwrap()
            .body
    };
    let wall = prism(
        &[[0.0, -30.0], [3.0, -30.0], [3.0, 30.0], [0.0, 30.0]],
        [0.0, 60.0],
    );
    let window = [
        [-1.0, -14.8],
        [2.6, -15.52],
        [3.5, -14.575],
        [3.5, 14.575],
        [2.6, 15.52],
        [-1.0, 14.8],
    ];
    let mut plain = PlainCx::new();
    let b = boolean(
        &wall,
        &prism(&window, [15.0, 45.0]),
        BooleanOp::Subtract,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let at = |v| b.vertex(v).unwrap().point();
    let on = |p: Point3| p.x.abs() < 1e-6 && (p.z - 45.0).abs() < 1e-6;
    let top = b
        .edges()
        .find(|e| e.ends().into_iter().all(|v| on(at(v))))
        .unwrap()
        .id();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = blended(&b, top, (2.8, false), proofs).unwrap();
        let off = volume_of(&b) - volume_of(&done);
        assert!((off - 50.895_201_555).abs() < 1e-7, "{off}");
        assert_eq!(done.faces().count(), b.faces().count() + 1);
    }
}
