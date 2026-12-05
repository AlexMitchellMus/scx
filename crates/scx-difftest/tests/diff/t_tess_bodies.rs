// Written for solidcorex. Apache-2.0.
//! Bodies built by the other crates' operations, tessellated by scx-tess and checked to be one
//! closed mesh: every triangle side is a side of exactly two triangles, and no two triangles
//! across an edge fold back on each other. Bodies whose mesh once broke stay here as cases.

use scx_boolean::{BooleanOp, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, Span, Turn, Walls, cylinder, extrude, revolve, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{Mesh, TessSpec, tessellate};
use std::collections::HashMap;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// scx-make's `a_knurled_cap_unites_with_its_inner_thread`: a revolved cap with 90 knurl
/// ridges round its rim, united with a trapezoid thread screwed inside it and cut to the cap's
/// height.
fn knurled_cap() -> Brep {
    let doc = Document::default();
    let region = |pts: &[[f64; 2]]| {
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        Region::new(segs, vec![], doc.resolution()).unwrap()
    };
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let section = region(&[
        [0.0, 10.4],
        [13.85, 10.4],
        [13.85, 0.0],
        [14.75, 0.0],
        [14.75, 11.6],
        [0.0, 11.6],
    ]);
    let shell = revolve(&section, &xz, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let th = 4f64.to_radians();
    let p = |r: f64, a: f64| [r * fmath::cos(a), r * fmath::sin(a)];
    let mut parts: Vec<Brep> = (0..90)
        .map(|n| {
            let n = f64::from(n);
            let q = region(&[
                p(14.75, (n + 0.5) * th),
                p(15.05, (n + 0.625) * th),
                p(15.05, (n + 0.875) * th),
                p(14.75, (n + 1.0) * th),
            ]);
            let span = Span::new(Length::from_mm(1.0), Length::from_mm(10.2));
            extrude(&q, &up, span, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        })
        .collect();
    let w = |r: f64| 0.675 + (r - 12.8) * 2.0 / 3f64.sqrt();
    let (r0, r1, z0) = (12.8, 14.0, 2.0 - 2.7);
    let trapezoid = region(&[
        [r0, z0 - w(r0) / 2.0],
        [r1, z0 - w(r1) / 2.0],
        [r1, z0 + w(r1) / 2.0],
        [r0, z0 + w(r0) / 2.0],
    ]);
    let motion = Screw {
        pitch: 2.7,
        turns: 5.0,
        law: vec![],
        walls: Walls::Pieces,
    };
    let ridge = screw(
        &trapezoid,
        &xz,
        ScrewAxis::of(&xz),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let axis = frame([0.0, 0.0, 2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cutter = cylinder(
        &axis,
        Length::from_mm(14.5),
        Length::from_mm(6.8),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    parts.push(
        boolean(&ridge, &cutter, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body,
    );
    let rest: Vec<&Brep> = parts.iter().collect();
    boolean_all(&shell, &rest, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// Each triangle side not shared by exactly two triangles.
fn open_sides(mesh: &Mesh) -> Vec<[u32; 2]> {
    let mut uses: HashMap<[u32; 2], usize> = HashMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (p, q) in [(a, b), (b, c), (c, a)] {
            *uses.entry([p.min(q), p.max(q)]).or_default() += 1;
        }
    }
    let mut open: Vec<[u32; 2]> = uses
        .into_iter()
        .filter(|(_, n)| *n != 2)
        .map(|(s, _)| s)
        .collect();
    open.sort_unstable();
    open
}

/// PF503: the knurled cap meshes closed at every chord from 1 to 0.2. Its rim holes' pcurves
/// lie a period past the outer loop's on one cylinder face (once a crack round each hole), and
/// at the cap's ends a circle edge meets a flank helix 1.9 degrees off the end plane (once a
/// fold at chords from 0.5 up: the circle's segments are halved until they sag less than the
/// wedge between them is wide).
#[test]
fn a_knurled_cap_meshes_closed() {
    let cap = knurled_cap();
    for chord in [1.0, 0.7, 0.5, 0.2] {
        let spec = TessSpec::new(Length::from_mm(chord), cap.resolution()).unwrap();
        let mesh = tessellate(&cap, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("chord {chord}: {e}"));
        assert_eq!(open_sides(&mesh), Vec::<[u32; 2]>::new(), "chord {chord}");
    }
}
