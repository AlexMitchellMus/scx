// Written for solidcorex. Apache-2.0.
//! The pin's kernel `untouched_faces` cases (TP-kernel-c, 81 §46): a cut or a join never splits
//! a face it does not touch, and never leaves a straight edge cut in pieces by a vertex nothing
//! else uses. The truths are counts the geometry fixes:
//!
//! - an open case (a 95 x 66 box shelled 2 mm, top open) with openings cut through its walls
//!   and bosses joined on them, each on its own patch of a side: every outer side stays one
//!   face, an opening adds exactly its four faces, a boss its five;
//! - notches, a pocket and a slot cut in a block, then a boss joined and another cut: the
//!   block's own straight edges stay one edge each and no vertex joins just two collinear
//!   lines.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::EdgeShape;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, size, &Document::default()).unwrap().body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx)
        .unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
        .body
}

fn cut(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    op(b, &cuboid(lo, hi), BooleanOp::Subtract)
}

/// The planar faces of `b` lying wholly in the plane `coord[axis] = at`.
fn faces_in(b: &Brep, axis: usize, at: f64) -> usize {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops().all(|l| {
                    l.uses().all(|u| {
                        let p = u.start().point();
                        ([p.x, p.y, p.z][axis] - at).abs() < 1e-9
                    })
                })
        })
        .count()
}

fn assert_sides(b: &Brep, h: f64, what: &str) {
    let _ = h;
    // The two long sides, the two ends and the bottom.
    for (axis, at) in [(1, -33.0), (1, 33.0), (0, -47.5), (0, 47.5), (2, 0.0)] {
        assert_eq!(
            faces_in(b, axis, at),
            1,
            "{what}: the outer side {axis} = {at} is split"
        );
    }
}

/// The open case: a 95 x 66 box of height `h`, a 2 mm wall, the top open.
fn case(h: f64) -> Brep {
    let outer = cuboid([-47.5, -33.0, 0.0], [47.5, 33.0, h]);
    let inner = cuboid([-45.5, -31.0, 2.0], [45.5, 31.0, h + 1.0]);
    op(&outer, &inner, BooleanOp::Subtract)
}

/// A small deterministic generator.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

#[test]
fn random_cuts_and_joins_never_split_other_faces() {
    for seed in 1..=6u64 {
        let mut rng = Lcg(seed);
        let h = 24.0 + 8.0 * (seed % 2) as f64;
        let mut b = case(h);
        let mut faces = b.faces().count();
        assert_sides(&b, h, "the shelled case");
        // Free patches: on the long sides x in [-40, 40] in four, on the ends y in [-26, 26]
        // in two, on the floor x in [-40, 40] by y in [-26, 26] in four.
        let mut patches: Vec<(usize, usize)> = (0..4)
            .flat_map(|k| [(0, k), (1, k)])
            .chain((0..2).flat_map(|k| [(2, k), (3, k)]))
            .chain((0..4).map(|k| (4, k)))
            .collect();
        for step in 0..8 {
            let pick = (rng.next() * patches.len() as f64) as usize % patches.len();
            let (side, k) = patches.swap_remove(pick);
            let join = side < 4 && rng.next() < 0.4;
            let (lo, hi) = match side {
                0 | 1 => {
                    let x0 = -40.0 + 20.0 * k as f64;
                    let (a, c) = (
                        rng.range(x0 + 1.0, x0 + 8.0),
                        rng.range(x0 + 11.0, x0 + 19.0),
                    );
                    let (z0, z1) = (
                        rng.range(4.0, h / 2.0 - 1.0),
                        rng.range(h / 2.0 + 1.0, h - 4.0),
                    );
                    let y: f64 = if side == 0 { -33.0 } else { 33.0 };
                    let (inside, outside) = if join {
                        (y - y.signum(), y + 3.0 * y.signum())
                    } else {
                        (y - 2.0 * y.signum(), y)
                    };
                    ([a, inside.min(outside), z0], [c, inside.max(outside), z1])
                }
                2 | 3 => {
                    let y0 = -26.0 + 26.0 * k as f64;
                    let (a, c) = (
                        rng.range(y0 + 1.0, y0 + 10.0),
                        rng.range(y0 + 15.0, y0 + 25.0),
                    );
                    let (z0, z1) = (
                        rng.range(4.0, h / 2.0 - 1.0),
                        rng.range(h / 2.0 + 1.0, h - 4.0),
                    );
                    let x: f64 = if side == 2 { -47.5 } else { 47.5 };
                    let (inside, outside) = if join {
                        (x - x.signum(), x + 3.0 * x.signum())
                    } else {
                        (x - 2.0 * x.signum(), x)
                    };
                    ([inside.min(outside), a, z0], [inside.max(outside), c, z1])
                }
                _ => {
                    let (x0, y0) = (-40.0 + 40.0 * (k % 2) as f64, -26.0 + 26.0 * (k / 2) as f64);
                    let (a, c) = (
                        rng.range(x0 + 2.0, x0 + 15.0),
                        rng.range(x0 + 25.0, x0 + 38.0),
                    );
                    let (e, f) = (
                        rng.range(y0 + 2.0, y0 + 10.0),
                        rng.range(y0 + 15.0, y0 + 24.0),
                    );
                    ([a, e, 0.0], [c, f, 2.0])
                }
            };
            let tool = cuboid(lo, hi);
            b = op(
                &b,
                &tool,
                if join {
                    BooleanOp::Union
                } else {
                    BooleanOp::Subtract
                },
            );
            faces += if join { 5 } else { 4 };
            let what = format!(
                "seed {seed} step {step}: {} on side {side}",
                if join { "boss" } else { "opening" }
            );
            assert_sides(&b, h, &what);
            assert_eq!(b.faces().count(), faces, "{what} (height {h})");
        }
    }
}

/// The edges of `b` lying along the segment `a`..`z` (both ends on it).
fn edges_along(b: &Brep, a: [f64; 3], z: [f64; 3]) -> usize {
    let (a, z) = (Vec3::new(a[0], a[1], a[2]), Vec3::new(z[0], z[1], z[2]));
    let d = z - a;
    let on = |p: Point3| {
        let v = Vec3::new(p.x, p.y, p.z) - a;
        let t = (v.dot(d) / d.dot(d)).clamp(0.0, 1.0);
        (v - d * t).length() < 1e-6
    };
    b.edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()))
        .count()
}

/// Vertices where just two straight edges meet in line (a straight edge split in two).
fn stations(b: &Brep) -> usize {
    b.vertices()
        .filter(|v| {
            let ends: Vec<_> = b
                .edges()
                .filter(|e| e.start().id() == v.id() || e.end().id() == v.id())
                .collect();
            if ends.len() != 2 {
                return false;
            }
            let dir = |e: &scx_brep::Edge<'_>| {
                let (s, t) = (e.start().point(), e.end().point());
                let d = Vec3::new(t.x - s.x, t.y - s.y, t.z - s.z);
                d * (1.0 / d.length())
            };
            let line = |e: &scx_brep::Edge<'_>| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            };
            line(&ends[0]) && line(&ends[1]) && dir(&ends[0]).dot(dir(&ends[1])).abs() > 1.0 - 1e-9
        })
        .count()
}

#[test]
fn cuts_leave_straight_edges_whole() {
    let mut b = cuboid([0.0; 3], [40.0, 20.0, 10.0]);
    // Notches through the front wall at different heights, a pocket in the top and a slot
    // through the end: each cut is sliced at its own heights.
    b = cut(&b, [5.0, -1.0, 2.0], [10.0, 3.0, 4.0]);
    b = cut(&b, [15.0, -1.0, 5.0], [20.0, 3.0, 8.0]);
    b = cut(&b, [25.0, 8.0, 6.0], [30.0, 12.0, 11.0]);
    b = cut(&b, [37.0, 5.0, 3.0], [41.0, 15.0, 7.0]);
    assert_eq!(
        stations(&b),
        0,
        "a straight edge is split at a vertex nothing else uses"
    );
    for (x, y) in [(0.0, 0.0), (40.0, 0.0), (0.0, 20.0), (40.0, 20.0)] {
        assert_eq!(
            edges_along(&b, [x, y, 0.0], [x, y, 10.0]),
            1,
            "upright edge at ({x}, {y})"
        );
    }
    assert_eq!(
        edges_along(&b, [0.0, 20.0, 10.0], [40.0, 20.0, 10.0]),
        1,
        "the top's back edge"
    );
    assert_eq!(
        edges_along(&b, [0.0, 0.0, 0.0], [0.0, 20.0, 0.0]),
        1,
        "the bottom's left edge"
    );
    // A boss joined on the top beside its back edge, then another cut: still one edge.
    b = op(
        &b,
        &cuboid([2.0, 15.0, 10.0], [8.0, 20.0, 14.0]),
        BooleanOp::Union,
    );
    b = cut(&b, [12.0, 4.0, 1.0], [14.0, 21.0, 9.0]);
    assert_eq!(stations(&b), 0, "after a join and another cut");
    assert_eq!(
        edges_along(&b, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]),
        1,
        "upright edge after a join and a cut"
    );
}
