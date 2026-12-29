// Written for solidcorex. Apache-2.0.
//! A tube's end cut by two planes that meet in a line across it: a round rim of two or four arcs
//! that turns out of its plane at two corners (rows PF11841 and PF12183).
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, Patched, patch_loop};
use scx_stitch::open_edges;

/// The height of the rim's two corners.
const TOP: f64 = 20.0;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn prism(outline: Vec<Segment>, on: &Frame, high: f64) -> Brep {
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(high));
    under(Proofs::Prove, |cx| scx_make::extrude(&region, on, span, cx))
        .unwrap()
        .body
}

/// The upright tube of radius `r`, closed below, whose open rim is at the height
/// `TOP + rise |y| / r`, in the arcs that start at `from` (radians).
fn tube(r: f64, rise: f64, from: &[f64]) -> Brep {
    let at = |a: f64| Point2::new(r * a.cos(), r * a.sin());
    let arcs = (0..from.len())
        .map(|i| {
            let ends = [at(from[i]), at(from[(i + 1) % from.len()])];
            Segment::arc(Point2::new(0.0, 0.0), ends[0], ends[1], Sense::Forward)
        })
        .collect();
    let post = prism(arcs, &Frame::WORLD, TOP + rise + r);
    // What stands over the two planes, across the tube.
    let (w, high) = (1.5 * r, TOP + 2.0 * (rise + r));
    let mut outline = vec![(-w, TOP + 1.5 * rise), (w, TOP + 1.5 * rise), (w, high)];
    outline.push((-w, high));
    if rise > 0.0 {
        outline.insert(1, (0.0, TOP));
    }
    let p: Vec<Point2> = outline.iter().map(|x| Point2::new(x.0, x.1)).collect();
    let lines = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let across = Frame::new(Point3::new(-w, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let over = prism(lines, &across, 2.0 * w);
    let cut = under(Proofs::Prove, |cx| {
        boolean(&post, &over, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    // The cut's own flat faces: every edge of one is up at the rim.
    let top: Vec<FaceId> = cut
        .faces()
        .filter(|f| {
            matches!(f.surface(), scx_surface::Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = cut.edge(u.record().edge).unwrap();
                    matches!(e.shape(), EdgeShape::Curve { curve, interval }
                        if curve.point(0.5 * (interval.min() + interval.max())).z > 0.5 * TOP)
                })
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(top.len(), if rise > 0.0 { 2 } else { 1 });
    cut.without_faces(&top, &Document::default()).unwrap()
}

/// The rim in two arcs, corner to corner, and in four.
const ARCS: [&[f64]; 2] = [&[0.0, PI], &[0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2]];

/// The edges the patch says are creased, by the corner each starts from (the sign of its x), with
/// how steeply the joint climbs from it and the angle read.
fn creases(p: &Patched) -> Vec<(f64, f64, f64)> {
    let mut out = Vec::new();
    for w in &p.done.report.warnings {
        let (Entity::Edge(e), WarningKind::PatchCreased { angle }) = (w.entity, w.kind) else {
            continue;
        };
        assert!(p.holes[0].inner.iter().any(|j| j.edge == e));
        let edge = p.done.body.edge(e).unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            panic!("a joint is a curve");
        };
        let at = |t: f64, side| (curve.point(t), curve.jet::<1>(t, side).d[0]);
        let ends = [
            at(interval.min(), Approach::Above),
            at(interval.max(), Approach::Below),
        ];
        let foot = ends
            .into_iter()
            .max_by(|a, b| a.0.x.abs().total_cmp(&b.0.x.abs()));
        let (foot, way) = foot.unwrap();
        out.push((foot.x.signum(), (way.z / way.x).abs(), angle.rad()));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

fn sound(name: &str, p: &Patched) {
    let full = under(Proofs::Prove, |cx| {
        scx_check::check(&p.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(full.is_clean(), "{name}: {full:?}");
    assert_eq!(full.class, Class::Solid, "{name}");
}

/// A fill through a point is creased at a corner of its rim: each half's normal there is square to
/// its own arc, climbing by `k = rise / r`, and to the joint, climbing by `s`, so they part by
/// `2 atan(k / sqrt(1 + s^2))`. Each of the two joints says so; a level rim's fill has nothing to
/// say.
#[test]
fn a_fill_creased_at_its_rim_s_corners_says_so() {
    let r = 12.0;
    for from in ARCS {
        for rise in [0.0, 0.06, 0.6, 3.6] {
            let name = format!("{} arcs rising {rise}", from.len());
            let open = tube(r, rise, from);
            let through = [Point3::new(0.0, 0.0, TOP + 0.5 * rise)];
            let p = under(Proofs::Sample, |cx| {
                patch_loop(&open, &open_edges(&open), Continuity::G0, &through, 0.0, cx)
            })
            .unwrap();
            sound(&name, &p);
            let said = creases(&p);
            eprintln!("{name}: {said:?}");
            if rise == 0.0 {
                assert!(said.is_empty(), "{name}: {said:?}");
                continue;
            }
            assert_eq!(said.len(), 2, "{name}: {said:?}");
            assert_eq!((said[0].0, said[1].0), (-1.0, 1.0), "{name}");
            for (_, climb, angle) in said {
                let part = 2.0 * (rise / r / 1f64.hypot(climb)).atan();
                assert!((angle - part).abs() <= 1e-6, "{name}: {angle} for {part}");
            }
        }
    }
}
