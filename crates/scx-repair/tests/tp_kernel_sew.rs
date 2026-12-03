// Written for solidcorex. Apache-2.0.
//! The pin's kernel `sew` cases (TP-kernel-c, 81 §46) that the stitch answers (in scx-repair's tests: scx-stitch may not depend on scx-make, even for tests), judged against
//! closed forms:
//!
//! - a frustum shell revolved 100, 200 and 359 degrees, exploded to its six faces and stitched
//!   in either order, closes with Pappus's volume (area x centroid radius x sweep);
//! - a slab far from the origin whose one side bows by a hair stitches back to six faces and
//!   has the volume of the slab plus the circular segment (the mass of a flat arc wall once
//!   failed with `StepControl` there; fixed in 81 §49);
//! - two blocks that touch at one corner stay two regions that share the vertex.
#![allow(
    dead_code,
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::PlainCx;
use scx_make::{Span, Turn, extrude, revolve};
use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeUse, FaceId, LoopRecord, RegionId, ShellRecord, UseGeom,
    VertexId,
};
use scx_mass::{RelAccuracy, outward, volume};
use scx_num::budget::{Budget, Stop};
use scx_stitch::{StitchError, Stitched, Want, stitch};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{Kind, generate};

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

#[test]
fn a_revolved_frustum_shell_sews_closed_at_any_sweep_in_either_order() {
    // The section: a 1 mm thick strip (60,0)-(30,40) by (59.2,-0.6)-(29.2,39.4); the sides
    // are 50 and 1 long and square to each other, so the area is 50; the centroid radius is
    // the mean of the four corners' radii, 44.6 (the section is a rectangle).
    let doc = Document::default();
    let outer = vec![
        Segment::line(p2(60.0, 0.0), p2(30.0, 40.0)),
        Segment::line(p2(30.0, 40.0), p2(29.2, 39.4)),
        Segment::line(p2(29.2, 39.4), p2(59.2, -0.6)),
        Segment::line(p2(59.2, -0.6), p2(60.0, 0.0)),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for deg in [100.0_f64, 200.0, 359.0] {
        let angle = deg.to_radians();
        let body = revolve(
            &region,
            &frame,
            Turn::Partial {
                from: 0.0,
                to: angle,
            },
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let want = 50.0 * 44.6 * angle;
        assert_solid(&body, want);
        let sheets = explode(&body, |_| false);
        assert_eq!(sheets.len(), 6);
        for reverse in [false, true] {
            let mut order: Vec<&Brep> = sheets.iter().collect();
            if reverse {
                order.reverse();
            }
            let out =
                run(&order).unwrap_or_else(|e| panic!("{deg} degrees, reversed {reverse}: {e:?}"));
            assert_eq!(out.done.body.faces().count(), 6, "{deg} {reverse}");
            assert_solid(&out.done.body, want);
        }
    }
}

/// The slab 12 x 30 x 2 at `o` whose y = 0 side bows out by `bow`, and its closed-form volume.
fn bowed_slab(o: Vec3, bow: f64) -> (Brep, f64) {
    let doc = Document::default();
    let r = (36.0 + bow * bow) / (2.0 * bow);
    let centre = p2(6.0, r - bow);
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(0.0, 30.0)),
        Segment::line(p2(0.0, 30.0), p2(12.0, 30.0)),
        Segment::line(p2(12.0, 30.0), p2(12.0, 0.0)),
        Segment::arc(centre, p2(12.0, 0.0), p2(0.0, 0.0), Sense::Reversed),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(o.x, o.y, o.z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let slab = extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The slab plus the circular segment, area r^2 (half - sin half cos half) x 2. For a
    // flat arc the difference of two nearly equal terms loses its digits; the parabola's
    // two thirds of chord x sag is exact to (sag / chord)^2.
    let half = (6.0 / r).asin();
    let segment = if bow < 1e-3 {
        2.0 / 3.0 * 12.0 * bow
    } else {
        r * r * (half - half.sin() * half.cos())
    };
    (slab, (360.0 + segment) * 2.0)
}

const BOWS: [([f64; 3], f64); 4] = [
    ([1000.0, 500.0, 0.0], 8e-5),
    ([-1238.4, 4.0, 14.0], 8e-5),
    ([0.0, 0.0, 0.0], 0.5),
    ([0.0, 0.0, 0.0], 8e-5),
];

#[test]
fn a_hair_of_bow_far_from_the_origin_stitches_to_the_same_six_faces() {
    // A 12 x 30 x 2 slab whose y = 0 side bows out by `bow` (an arc through (6, -bow)): its
    // six faces, each its own sheet, stitch back to a body of six faces, twelve edges and
    // eight vertices with nothing left open. The bow of 8e-5 mm is a 225 m radius.
    for (o, bow) in BOWS {
        let (slab, _) = bowed_slab(Vec3::new(o[0], o[1], o[2]), bow);
        let sheets = explode(&slab, |_| false);
        let out = run(&refs(&sheets)).unwrap_or_else(|e| panic!("{o:?} {bow}: {e:?}"));
        let b = &out.done.body;
        assert_eq!(
            (b.faces().count(), b.edges().count(), b.vertices().count()),
            (6, 12, 8),
            "{o:?} {bow}"
        );
        assert!(out.report.left.is_empty(), "{o:?} {bow}");
        assert_eq!(regions(b), (1, 0), "{o:?} {bow}");
    }
}

#[test]
fn a_hair_of_bow_far_from_the_origin_has_the_slab_plus_segment_volume() {
    for (o, bow) in BOWS {
        let (slab, want) = bowed_slab(Vec3::new(o[0], o[1], o[2]), bow);
        let sheets = explode(&slab, |_| false);
        let out = run(&refs(&sheets)).unwrap();
        let got = vol(&out.done.body);
        assert!(
            (got - want).abs() <= 1e-9 * want + 1e-12,
            "{o:?} {bow}: {got} vs {want}"
        );
        assert!(got > 720.0, "the bow is in the volume: {got}");
    }
}

#[test]
fn two_blocks_touching_at_one_corner_are_two_regions_sharing_the_vertex() {
    // The pin refuses two shells that meet at a vertex (its message names "vertex"). Here
    // the contact is built (BO7 D5, a vertex of two regions): the faces of two cubes sharing
    // only (2, 2, 2) are twelve faces on fifteen vertices, two solid regions of volume 8.
    let a = cube(0.0, 2.0);
    let b = cube(2.0, 2.0);
    let mut sheets = explode(&a, |_| false);
    sheets.extend(explode(&b, |_| false));
    let out = run(&refs(&sheets)).unwrap();
    let body = &out.done.body;
    assert_eq!(body.faces().count(), 12);
    assert_eq!(body.vertices().count(), 15, "8 + 8 corners, one shared");
    assert_eq!(regions(body), (2, 0));
    assert_solid(body, 16.0);
}

// ---- helpers (the stitch's own tests' shapes) ----

pub fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

pub fn solid(kind: Kind, seed: u64, size: usize) -> Brep {
    finish(generate(kind, seed, size).unwrap().draft)
}

/// The unit block scaled to `side` and moved to `lo` on each axis.
pub fn cube(lo: f64, side: f64) -> Brep {
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let doc = Document::default();
    d.transform(
        &scx_num::math::Affine::uniform_scaling(Point3::ORIGIN, side).unwrap(),
        &doc,
    )
    .unwrap();
    d.transform(
        &scx_num::math::Affine::translation(Vec3::new(lo, lo, lo)),
        &doc,
    )
    .unwrap();
    finish(d)
}

pub fn run(sheets: &[&Brep]) -> Result<Stitched, StitchError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(sheets, Want::Solid, &mut cx)
}

/// `body`'s faces, each its own sheet (one shell in the outside on both sides), in face
/// order; a face `flip` names, if planar, has its plane's normal reversed and its loops run
/// the other way, so its front is the other side.
pub fn explode(body: &Brep, flip: impl Fn(FaceId) -> bool) -> Vec<Brep> {
    let doc = Document::default();
    body.faces()
        .map(|f| {
            let mut d = Draft::new();
            let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
            let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
            let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
            let mut rec = f.record().clone();
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                let e = u.edge;
                if let Some(&x) = es.get(&e) {
                    u.edge = x;
                    continue;
                }
                let mut g = body.edge(e).unwrap().geometry().clone();
                for end in &mut g.ends {
                    let v = *end;
                    *end = *vs.entry(v).or_insert_with(|| {
                        d.add_vertex(body.vertex(v).unwrap().record().clone())
                            .unwrap()
                    });
                }
                let x = d.add_edge(g).unwrap();
                es.insert(e, x);
                u.edge = x;
            }
            rec.sides = [shell, shell];
            let flipped = match &rec.surface {
                Surface::Plane(p) if flip(f.id()) => {
                    let fr = p.frame();
                    Some(Surface::Plane(Plane::new(
                        Frame::new(fr.origin(), -Vec3::from(fr.z()), Vec3::from(fr.x())).unwrap(),
                    )))
                }
                _ => None,
            };
            if let Some(s) = flipped {
                rec.surface = s;
                rec.loops = rec
                    .loops
                    .iter()
                    .map(|l| {
                        LoopRecord::new(
                            l.uses
                                .iter()
                                .rev()
                                .map(|u| {
                                    EdgeUse::new(
                                        u.edge,
                                        u.sense.reversed(),
                                        UseGeom::Point(Point2::ORIGIN),
                                    )
                                })
                                .collect(),
                        )
                    })
                    .collect();
                let x = d.add_face(rec).unwrap();
                d.write_pcurves(x, &doc).unwrap();
            } else {
                d.add_face(rec).unwrap();
            }
            finish(d)
        })
        .collect()
}

pub fn refs(sheets: &[Brep]) -> Vec<&Brep> {
    sheets.iter().collect()
}

pub fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body is outward (MA4's certificate: each region's shells' signs agree with it) and
/// its volume is `want` to 1e-9 relative.
pub fn assert_solid(b: &Brep, want: f64) {
    outward(
        b,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let v = vol(b);
    assert!(
        (v - want).abs() <= 1e-9 * want.abs().max(1.0),
        "volume {v}, want {want}"
    );
}

/// The solid regions and the voids (not outside, not solid).
pub fn regions(b: &Brep) -> (usize, usize) {
    let solid = b.regions().filter(|r| r.is_solid()).count();
    let void = b
        .regions()
        .filter(|r| !r.is_solid() && !r.is_outside())
        .count();
    (solid, void)
}
