// Written for solidcorex. Apache-2.0.
//! A sloped basin whose flat walls are written as NURBS patches, as a loft writes them, its
//! rim blended (row `PF835`; the pin's fillets cases `1080-*-sloped-basin-1-mm-rim-*` and
//! `5835-chamfer-sloped-basin-4-mm-rim-2-2-edges`). Each wall the blend ends on is proved its
//! plane and put on it, with the walls beside it.
//!
//! **Truth.** The slab 100 x 60 x 30 less the prismatoid from (20, y0)-(80, 50) at z = 30 to
//! (30, 20)-(70, 40) at z = 10; a blend of one rim edge is cut by the end walls
//! `x = 20 + (30 - z)/2` and `x = 80 - (30 - z)/2` continued, so it takes
//! `∫∫ (30 + z) dy dz` over its section. Areas are the pin's, measured on its own result.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)] // test

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The hexahedron between a lower and an upper ring, each counterclockwise from above.
fn prismatoid(lo: [Point3; 4], hi: [Point3; 4]) -> Brep {
    let corners: Vec<Point3> = lo.into_iter().chain(hi).collect();
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    cx_run(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

fn rect(x: [f64; 2], y: [f64; 2], z: f64) -> [Point3; 4] {
    [
        p(x[0], y[0], z),
        p(x[1], y[0], z),
        p(x[1], y[1], z),
        p(x[0], y[1], z),
    ]
}

/// A basin: its rectangle (x0, x1, y0, y1) at z = 30 and at z = 10.
#[derive(Clone, Copy)]
struct Basin {
    top: [f64; 4],
    floor: [f64; 4],
}

impl Basin {
    /// The corpus's, its front rim `y0` wide.
    const fn rim(y0: f64) -> Self {
        Self {
            top: [20.0, 80.0, y0, 50.0],
            floor: [30.0, 70.0, 20.0, 40.0],
        }
    }

    /// The four corners at height `z`: front left, front right, back right, back left.
    fn ring(&self, z: f64) -> [Point3; 4] {
        let t = (30.0 - z) / 20.0;
        let at = |k: usize| self.top[k] + (self.floor[k] - self.top[k]) * t;
        rect([at(0), at(1)], [at(2), at(3)], z)
    }
}

/// The slab less the basin, its walls planes.
fn basin(b: Basin) -> Brep {
    let slab = prismatoid(
        rect([0.0, 100.0], [0.0, 60.0], 0.0),
        rect([0.0, 100.0], [0.0, 60.0], 30.0),
    );
    let tool = prismatoid(b.ring(10.0), b.ring(31.0));
    cx_run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx).unwrap().body)
}

/// The wall `k` of the basin: front, right, back, left.
fn wall(body: &Brep, b: Basin, k: usize) -> FaceId {
    let (lo, hi) = (b.ring(10.0), b.ring(30.0));
    let c = [lo[k], lo[(k + 1) % 4], hi[(k + 1) % 4], hi[k]];
    let mut found = body.faces().filter(|f| {
        c.iter().all(|q| {
            f.uses().any(|u| {
                let e = body.edge(u.record().edge).unwrap();
                [e.start(), e.end()]
                    .iter()
                    .any(|v| (v.point() - *q).length() < 1e-9)
            })
        })
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// The basin with each wall the bilinear patch on its four corners, wall `k` bulged by
/// `bulge[k]` at its middle (its edges stay where they are).
fn lofted(b: Basin, bulge: [f64; 4]) -> Brep {
    let body = basin(b);
    let mut draft = body.clone().into_draft();
    let (lo, hi) = (b.ring(10.0), b.ring(30.0));
    let mut walls = Vec::new();
    for (k, bulge) in bulge.into_iter().enumerate() {
        let f = wall(&body, b, k);
        let a = |q: Point3| [q.x, q.y, q.z];
        let (a0, a1, b0, b1) = (lo[k], lo[(k + 1) % 4], hi[k], hi[(k + 1) % 4]);
        let net = Net::new(2, 2, vec![a(a0), a(b0), a(a1), a(b1)]).unwrap();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        if bulge > 0.0 {
            patch = patch
                .elevate(ParamAxis::U, 1)
                .unwrap()
                .elevate(ParamAxis::V, 1)
                .unwrap();
            let n = (a1 - a0).cross(b0 - a0);
            let n = n * (1.0 / n.length());
            // the middle control point of 3 x 3 weighs a quarter at the middle
            let mut pts = patch.points().clone().into_points();
            let d = n * (4.0 * bulge);
            pts[4] = [pts[4][0] + d.x, pts[4][1] + d.y, pts[4][2] + d.z];
            patch = patch.with_points(Net::new(3, 3, pts).unwrap()).unwrap();
        }
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(patch));
        walls.push(f);
    }
    let doc = Document::default();
    for f in walls {
        draft
            .write_pcurves_fitting(f, &doc, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The rim's edge on wall `k`.
fn rim(body: &Brep, b: Basin, k: usize) -> EdgeId {
    let hi = b.ring(30.0);
    let q = hi[k] + (hi[(k + 1) % 4] - hi[k]) * 0.5;
    let mut found = body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - q).length() < 1e-9)
    });
    found.next().unwrap().id()
}

fn run(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: f64,
    section: Section,
) -> Result<Blended, InsertError> {
    let l = Length::from_mm(size);
    let size = if section == Section::Circle {
        Size::Radius(l)
    } else {
        Size::Chamfer(Chamfer::Equal(l))
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    cx_run(|cx| blend(body, &[ask], cx))
}

fn measures(b: &Brep) -> (f64, f64) {
    let acc = || RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(b, acc(), &mut s, &mut u, &stop).unwrap().value;
    (v, area(b, acc(), &mut s, &mut u, &stop).unwrap().value)
}

/// A solid the checker finds nothing against, with no strip of no width in a face: the checker
/// does not see two edges of a face that lie on each other (PF906), so the straight ones are
/// looked at here.
fn sound(b: &Brep) {
    cx_run(|cx| {
        let report = scx_check::check(b, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(b, cx, Contacts::Refused).unwrap();
    });
    let zone = b.resolution().zone().mm();
    for f in b.faces() {
        let ends: Vec<_> = (f.uses().map(|u| u.record().edge))
            .filter_map(|x| {
                let EdgeShape::Curve { curve, interval } = b.edge(x).unwrap().shape() else {
                    return None;
                };
                let [p, m, q] =
                    [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                let off = (m - p).cross(q - p).length() / (q - p).length();
                (off <= zone).then_some((x, p, q))
            })
            .collect();
        for (i, &(x, p, q)) in ends.iter().enumerate() {
            let (d, len) = ((q - p) * (1.0 / (q - p).length()), (q - p).length());
            for &(y, r, s) in ends.iter().skip(i + 1).filter(|e| e.0 != x) {
                let (a, c) = ((r - p).dot(d), (s - p).dot(d));
                let (lo, hi) = (a.min(c).max(0.0), a.max(c).min(len));
                let at = |t: f64| r + (s - r) * ((t - a) / (c - a));
                let off = |t: f64| (at(t) - (p + d * t)).length();
                assert!(
                    hi - lo <= 10.0 * zone || off(lo).max(off(hi)) > zone,
                    "{:?}: {x:?} and {y:?} lie on each other over {}",
                    f.id(),
                    hi - lo
                );
            }
        }
    }
}

/// A case of the pin's corpus: front rim at `y0`, the rim edges blended, the size, the
/// section, the closed-form volume and the pin's area.
type Case = (f64, &'static [usize], f64, Section, f64, f64);

const CASES: [Case; 4] = [
    (
        1.0,
        &[0],
        1.0,
        Section::Chord,
        144_511.670_953_673_7,
        23_491.007_027_036_903,
    ),
    (
        1.0,
        &[0],
        0.5,
        Section::Chord,
        144_527.906_788_085_1,
        23_495.492_952_900_764,
    ),
    (
        1.0,
        &[0],
        0.5,
        Section::Circle,
        144_532.976_604_295,
        23_498.813_137_481_757,
    ),
    (
        4.0,
        &[0, 1],
        2.0,
        Section::Chord,
        145_957.326_944_909_7,
        23_467.228_438_604_852,
    ),
];

fn blended(body: &Brep, (y0, walls, size, section, ..): Case) -> Result<Blended, InsertError> {
    let edges = walls
        .iter()
        .map(|&k| rim(body, Basin::rim(y0), k))
        .collect();
    run(body, edges, size, section)
}

#[test]
fn a_rim_between_nurbs_walls_is_blended_on_their_planes() {
    for case in CASES {
        let (y0, _, _, _, vol, area) = case;
        let b = Basin::rim(y0);
        let body = lofted(b, [0.0; 4]);
        let got = blended(&body, case).unwrap();
        let out = &got.done.body;
        sound(out);
        let (v, a) = measures(out);
        assert!((v - vol).abs() <= 1e-9 * vol, "{v} != {vol}");
        assert!((a - area).abs() <= 1e-7 * area, "{a} != {area}");
        // what moved is told, and by how much at most
        let zone = out.resolution().zone().mm();
        for k in 0..4 {
            let f = wall(&body, b, k);
            let flat = matches!(out.face(f).unwrap().surface(), Surface::Plane(_));
            let told = got.done.changes.faces.touch(f).is_some();
            assert!(!flat || told, "wall {k}");
        }
        for v in body.vertices() {
            if let Some(w) = out.vertex(v.id()) {
                assert!((w.point() - v.point()).length() <= zone);
                let told = got.done.changes.vertices.touch(v.id()).is_some();
                assert!(told || w.point() == v.point(), "{:?}", v.id());
            }
        }
        for e in body.edges() {
            if let Some(x) = out.edge(e.id()) {
                let told = got.done.changes.edges.touch(e.id()).is_some();
                assert!(told || x.shape() == e.shape(), "{:?}", e.id());
                // an edge of a wall put on its plane is not traced again, but in the crease
                // trim, which the chamfer that reaches the slab's front takes
                let trimmed = case.2 == case.0;
                let line = |s: &EdgeShape| {
                    matches!(
                        s,
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                };
                assert!(
                    trimmed || line(x.shape()) || !line(e.shape()),
                    "{:?}",
                    e.id()
                );
            }
        }
    }
}

/// The faces, and how many more edges than vertices: an edge left in pieces on one line adds
/// to both, a strip between two edges on one line does not.
fn shape(b: &Brep) -> [usize; 2] {
    [b.faces().count(), b.edges().count() - b.vertices().count()]
}

#[test]
fn a_rim_between_nurbs_walls_turned_about_an_oblique_axis() {
    for case in CASES {
        let b = Basin::rim(case.0);
        let body = lofted(b, [0.0; 4]);
        let edges: Vec<EdgeId> = case.1.iter().map(|&k| rim(&body, b, k)).collect();
        let straight = run(&body, edges.clone(), case.2, case.3).unwrap().done.body;
        for map in [relations::turned(), relations::mirrored()] {
            let body = relations::moved(&body, &map).unwrap();
            let got = run(&body, edges.clone(), case.2, case.3).unwrap();
            sound(&got.done.body);
            assert_eq!(shape(&got.done.body), shape(&straight));
            let (v, a) = measures(&got.done.body);
            assert!((v - case.4).abs() <= 1e-9 * case.4, "{v} != {}", case.4);
            assert!((a - case.5).abs() <= 1e-7 * case.5, "{a} != {}", case.5);
        }
    }
}

/// The left wall bulged 1e-4, twenty times the bound a wall is proved a plane within: it is
/// never put on a plane, so the blend ends on its own net or is refused.
#[test]
fn a_curved_wall_at_the_end_is_not_flattened() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0, 0.0, 0.0, 1e-4]);
    let left = wall(&body, b, 3);
    for case in CASES.into_iter().filter(|c| c.0 == 1.0) {
        match blended(&body, case) {
            Ok(got) => {
                sound(&got.done.body);
                let wall = got.done.body.face(left).unwrap();
                assert!(matches!(wall.surface(), Surface::Nurbs(_)));
                // the bulge moves 4/9 of 1e-4 over the wall at most
                let v = measures(&got.done.body).0;
                assert!((v - case.4).abs() <= 0.1, "{v} != {}", case.4);
            }
            Err(e) => assert!(
                ["geom_run_out", "geom_rib_trace", "blend_unrolled"].contains(&e.name()),
                "{e:?}"
            ),
        }
    }
}

/// The volume of `b` with its front rim edge chamfered by a leg `s` on each face, the part
/// off the slab (y < 0) left out: the section at `z` is a rectangle between the end walls, so
/// its area is quadratic between the breakpoints and Simpson's rule is exact.
fn chamfered_volume(b: Basin, s: f64) -> f64 {
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, c: f64| {
        (c - a) / 6.0 * (f(a) + 4.0 * f(f64::midpoint(a, c)) + f(c))
    };
    let at = |z: f64| b.ring(z);
    let pocket = |z: f64| {
        let r = at(z);
        (r[1].x - r[0].x) * (r[2].y - r[1].y)
    };
    let lean = (b.floor[2] - b.top[2]) / 20.0;
    let l = (1.0 + lean * lean).sqrt();
    let (ty, wy, wz) = (b.top[2] - s, b.top[2] + s * lean / l, 30.0 - s / l);
    let chamfer = |z: f64| ty + (wy - ty) * (30.0 - z) / (30.0 - wz);
    let removed = |z: f64| {
        let r = at(z);
        (r[1].x - r[0].x) * (r[0].y - chamfer(z).max(0.0))
    };
    let z0 = 30.0 + ty / (wy - ty) * (30.0 - wz);
    let cut = if ty < 0.0 && z0 > wz {
        simpson(&removed, wz, z0) + simpson(&removed, z0, 30.0)
    } else {
        simpson(&removed, wz, 30.0)
    };
    180_000.0 - simpson(&pocket, 10.0, 30.0) - cut
}

/// The pin's `a_sloped_basin_rim_chamfer_past_the_slab_front_is_trimmed` and
/// `a_small_sloped_basin_rim_chamfer_is_unchanged` (WR-635): the front wall leans 1 in 2, the
/// others by `lean`, the rim `rim` wide, chamfered to a ball of radius `d`'s contacts.
#[test]
fn a_rim_chamfer_past_the_slab_front_is_trimmed() {
    for (rim_y, lean, d) in [
        (1.0, 0.0, 2.0),
        (1.0, 0.25, 2.0),
        (1.0, 0.25, 3.0),
        (0.5, 0.5, 4.0),
        (1.0, 0.25, 0.5),
    ] {
        let b = Basin {
            top: [20.0, 80.0, rim_y, 50.0],
            floor: [
                20.0 + 20.0 * lean,
                80.0 - 20.0 * lean,
                rim_y + 10.0,
                50.0 - 20.0 * lean,
            ],
        };
        // the contact is d / tan(alpha / 2) from the edge, alpha the material's angle
        let cos = -1.0 / 5.0_f64.sqrt();
        let s = d * ((1.0 + cos) / (1.0 - cos)).sqrt();
        let body = lofted(b, [0.0; 4]);
        let got = run(&body, vec![rim(&body, b, 0)], s, Section::Chord);
        let out = got.unwrap_or_else(|e| panic!("{rim_y} {lean} {d}: {e:?}"));
        sound(&out.done.body);
        let (v, want) = (measures(&out.done.body).0, chamfered_volume(b, s));
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{rim_y} {lean} {d}: {v} != {want}"
        );
    }
}

/// The pin's `sloped_basin_rim_rounds_fill_the_mitre_gap` (WR-644): rounds of 0.5 along two
/// and four rim edges, walls that lean differently at each corner, against the pin's closed
/// forms.
#[test]
fn rounds_on_walls_that_lean_differently_fill_the_gap_at_the_corner() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    for (walls, faces, vol) in [(2, 13, 144_532.187_336), (4, 15, 144_530.427_909)] {
        let edges = (0..walls).map(|k| rim(&body, b, k)).collect();
        let got = run(&body, edges, 0.5, Section::Circle).unwrap().done.body;
        sound(&got);
        assert_eq!(got.faces().count(), faces);
        let v = measures(&got).0;
        assert!((v - vol).abs() < 2e-6, "{walls} edges: {v} != {vol}");
    }
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// A chamfer whose rail comes within the zone of the slab's front edge ends on that edge,
/// whichever side of it the rounding puts the rail: the front face reaches the chamfer, and
/// no strip of the rim is left between them. A rim left wider than the zone is kept, and a
/// rail a little more than the zone past the edge is trimmed or refused by name.
#[test]
fn a_rail_resting_on_another_edge_ends_there() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    let e = rim(&body, b, 0);
    let zone = body.resolution().zone().mm();
    for (s, map, mirrored) in [
        (1.0, None, false),
        (0.31, Some(relations::scaled("scaled", 0.31)), false),
        (1.0, Some(relations::turned()), false),
        (1.0, Some(relations::mirrored()), true),
    ] {
        let body = map.map_or_else(|| body.clone(), |m| relations::moved(&body, &m).unwrap());
        for (zones, want) in [
            (-2.0, [12, 27, 18]),
            (-1.01, [12, 27, 18]),
            (-0.99, [12, 28, 18]),
            (0.0, [12, 28, 18]),
            (0.99, [12, 28, 18]),
            (2.0, [12, 28, 18]),
        ] {
            let leg = s + zones * zone;
            let out = match run(&body, vec![e], leg, Section::Chord) {
                Ok(got) => got.done.body,
                Err(InsertError::Crease { .. }) if zones > 1.0 => continue,
                Err(e) => panic!("{s} {zones}: {e:?}"),
            };
            sound(&out);
            if mirrored {
                // two pairs of pieces on one line stay apart there (PF904)
                assert_eq!(
                    shape(&out),
                    [want[0], want[1] - want[2]],
                    "mirrored {zones}"
                );
            } else {
                assert_eq!(counts(&out), want, "{s} {zones}");
            }
            // the front edge stays where it was, and the chamfer meets the front's plane off
            // it by at most this, along 60: what the faces' integral then lacks
            let gap = if zones > -1.0 {
                zones.abs() * zone
            } else {
                0.0
            };
            let left_out = 60.0 * s * gap * 10.0 * s;
            let (v, vol) = (measures(&out).0, s * s * s * chamfered_volume(b, leg / s));
            assert!(
                (v - vol).abs() <= 1e-9 * vol + left_out,
                "{s} {zones}: {v} != {vol}"
            );
        }
    }
}

/// The slab's front carries a block over part of its length, so the front edge is there only
/// beside the block. Where none of the rail runs beside it, its line alone does not stop the
/// rail; where a part does, that part leaves no strip.
#[test]
fn a_rail_beside_an_edge_that_is_not_there_is_not_resting() {
    let b = Basin::rim(1.0);
    let slab = lofted(b, [0.0; 4]);
    for (x, zones, want) in [
        ([10.0, 90.0], 0.0, [16, 39, 26]),
        ([10.0, 90.0], -0.5, [16, 39, 26]),
        ([10.0, 50.0], 0.0, [16, 40, 26]),
        ([30.0, 60.0], 0.0, [17, 41, 26]),
    ] {
        let block = prismatoid(rect(x, [-5.0, 0.0], 0.0), rect(x, [-5.0, 0.0], 30.0));
        let body = cx_run(|cx| boolean(&slab, &block, BooleanOp::Union, cx).unwrap().body);
        let leg = 1.0 + zones * body.resolution().zone().mm();
        let got = run(&body, vec![rim(&body, b, 0)], leg, Section::Chord).unwrap();
        let out = got.done.body;
        sound(&out);
        assert_eq!(counts(&out), want, "{x:?} {zones}");
        let (v, vol) = (
            measures(&out).0,
            chamfered_volume(b, leg) + (x[1] - x[0]) * 150.0,
        );
        assert!((v - vol).abs() <= 1e-9 * vol, "{x:?} {zones}: {v} != {vol}");
    }
}

/// With a second rim edge the chamfer as wide as the rim is refused, by the same name whichever
/// edge is asked first.
#[test]
fn a_rail_resting_beside_a_second_blended_edge_is_refused_in_either_order() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    for (k, want) in [
        (1, "blend_corner"),
        (3, "blend_corner"),
        (2, "blend_unrolled"),
    ] {
        for edges in [[0, k], [k, 0]] {
            let asked = edges.map(|k| rim(&body, b, k)).to_vec();
            let got = run(&body, asked, 1.0, Section::Chord);
            assert_eq!(got.err().map(|e| e.name()), Some(want), "{edges:?}");
        }
    }
}

/// The inside bend of an L-bracket rounded as wide as its two inside faces uses both up (the
/// pin's case `every-l-bracket-inside-bend-r35-uses-both-faces`, its volume by hand): that is
/// no rail resting on an edge. With two zones of each face left over it is refused by name,
/// with or without the reading of resting rails.
#[test]
fn a_round_that_uses_both_faces_up_takes_them_whole() {
    let foot = prismatoid(
        rect([0.0, 40.0], [0.0, 20.0], 0.0),
        rect([0.0, 40.0], [0.0, 20.0], 5.0),
    );
    let upright = prismatoid(
        rect([0.0, 5.0], [0.0, 20.0], 0.0),
        rect([0.0, 5.0], [0.0, 20.0], 40.0),
    );
    let body = cx_run(|cx| boolean(&foot, &upright, BooleanOp::Union, cx).unwrap().body);
    let bend = edge_at(&body, p(5.0, 10.0, 5.0));
    let zone = body.resolution().zone().mm();
    for zones in [-0.5, 0.0] {
        let r = 35.0 + zones * zone;
        let out = run(&body, vec![bend], r, Section::Circle)
            .unwrap()
            .done
            .body;
        sound(&out);
        assert_eq!(counts(&out), [7, 15, 10], "{zones}");
        let vol = 7500.0 + 20.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
        let v = measures(&out).0;
        assert!((v - vol).abs() <= 1e-9 * vol, "{zones}: {v} != {vol}");
    }
    let got = run(&body, vec![bend], 35.0 - 2.0 * zone, Section::Circle);
    assert_eq!(got.err().map(|e| e.name()), Some("blend_too_large"));
}

/// A face whose vertices all lie between the edge and the rail is not used up where an arc
/// between two of them runs past the rail: the block's back edge stops at a half cylinder, and
/// the blend as wide as the block leaves the half disc beyond it.
#[test]
fn a_face_that_bulges_past_the_rail_is_not_used_up() {
    let block = prismatoid(
        rect([0.0, 100.0], [0.0, 10.0], 0.0),
        rect([0.0, 100.0], [0.0, 10.0], 30.0),
    );
    let post = cx_run(|cx| {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let f = Frame::new(p(50.0, 10.0, 0.0), z, x).unwrap();
        let [r, h] = [8.0, 30.0].map(Length::from_mm);
        scx_make::cylinder(&f, r, h, cx).unwrap().body
    });
    let body = cx_run(|cx| boolean(&block, &post, BooleanOp::Union, cx).unwrap().body);
    let front = edge_at(&body, p(50.0, 0.0, 30.0));
    let pi = std::f64::consts::PI;
    for (section, cut) in [(Section::Chord, 0.5), (Section::Circle, 1.0 - pi / 4.0)] {
        for (size, want) in [(9.0, [9, 21, 14]), (10.0, [9, 19, 12])] {
            let out = run(&body, vec![front], size, section).unwrap().done.body;
            sound(&out);
            assert_eq!(counts(&out), want, "{section:?} {size}");
            let vol = 30.0 * (1000.0 + 32.0 * pi) - 100.0 * cut * size * size;
            let v = measures(&out).0;
            assert!(
                (v - vol).abs() <= 1e-9 * vol,
                "{section:?} {size}: {v} != {vol}"
            );
        }
    }
}

/// The edge whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let found = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - at).length() < 1e-9)
    });
    found.unwrap().id()
}
