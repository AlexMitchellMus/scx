// Written for solidcorex. Apache-2.0.
//! The pin's #25319 and #25564 (`an_unequal_chamfer_of_a_sharp_lip_cuts_the_triangle_of_its_feet`):
//! an unequal chamfer of a revolved 35 degree lip cuts the triangle of its feet from the
//! meridian. #25564 added the rows where the chamfer's centre lies on one support while its
//! feet stay apart (the pin's `torus_fillet_geom_parts_of` no longer refuses a vanishing
//! offset radius for a sized chamfer's line section).
//!
//! The lip's meridian is the triangle `a = (4, 0)`, `b = (4, -8)`, `c = (4 + 8 tan 35, -8)` in
//! `(rho, z)`, turned about the z axis: the bore (rho = 4), the floor and the cone, meeting at
//! the rim through `a` at 35 degrees. The chamfer's feet lie `along_cone` back along the cone
//! and `along_bore` back along the bore; the triangle they cut has area
//! `along_cone along_bore sin(35) / 2` and its centroid at `rho = 4 + along_cone sin(35) / 3`,
//! so Pappus gives the volume removed.
//!
//! scx does not build most rows yet (PF1864): its chamfer size refuses a non-positive offset
//! radius (`SizeError::Folds`) though the chord's feet stay apart on their faces.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BORE: f64 = 4.0;
const HEIGHT: f64 = 8.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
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

fn lip(width: f64) -> Brep {
    let (a, b, c) = (
        Point2::new(BORE, 0.0),
        Point2::new(BORE, -HEIGHT),
        Point2::new(BORE + width, -HEIGHT),
    );
    let doc = Document::default();
    let region = Region::new(
        [(a, b), (b, c), (c, a)]
            .map(|(p, q)| Segment::line(p, q))
            .to_vec(),
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let on = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(&region, &on, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The rim: the edge on the circle rho = 4 at z = 0.
fn rim(b: &Brep) -> EdgeId {
    let on = |p: Point3| p.z.abs() < 1e-9 && (fmath::hypot(p.x, p.y) - BORE).abs() < 1e-9;
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                on(curve.point(interval.min())) && on(curve.point(interval.mid()))
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    match found[..] {
        [e] => e,
        _ => panic!("{found:?}"),
    }
}

fn cone_of(b: &Brep, e: EdgeId) -> FaceId {
    b.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(b.face(*f).unwrap().surface(), Surface::Cone(_)))
        .unwrap()
}

/// Each row's chamfer builds one solid that has lost the closed form's volume to 1e-9. The
/// pin's angle rows (60, 55, 45, 30 and 15 degrees off the cone, 0.5 along it) are asked here
/// by the distance along the bore their angle gives, `0.5 sin(theta) / sin(35 + theta)`.
#[test]
#[ignore = "PF1864"]
fn an_unequal_chamfer_of_a_sharp_lip_cuts_the_triangle_of_its_feet() {
    let wedge = 35_f64.to_radians();
    let width = HEIGHT * fmath::tan(wedge);
    let uncut = PI * HEIGHT * width * (BORE + width / 3.0);
    let by_angle = |theta: f64| {
        let theta = theta.to_radians();
        0.5 * fmath::sin(theta) / fmath::sin(wedge + theta)
    };
    let rows = [
        (0.5, by_angle(60.0)),
        (0.5, by_angle(55.0)),
        (0.5, by_angle(45.0)),
        (0.5, by_angle(30.0)),
        (0.5, by_angle(15.0)),
        (0.5, 0.5),
        // the centre on one support, the feet apart (#25564)
        (0.5, 0.5 * fmath::cos(wedge)),
        (0.5 * fmath::cos(wedge), 0.5),
        (0.5, 0.2),
        (0.2, 0.5),
    ];
    let mut failed = Vec::new();
    for (along_cone, along_bore) in rows {
        let at = format!("{along_cone} along the cone, {along_bore} along the bore");
        let b = lip(width);
        assert!((vol(&b) - uncut).abs() < 1e-9, "{}", vol(&b));
        let e = rim(&b);
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(along_cone),
                second: Length::from_mm(along_bore),
                along: cone_of(&b, e),
            }),
            section: Section::Chord,
        };
        let got = match with_cx(|cx| blend(&b, &[ask], cx)) {
            Ok(got) => got.done.body,
            Err(e) => {
                failed.push(format!("{at}: {e:?}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
        let cut = 0.5 * along_cone * along_bore * fmath::sin(wedge);
        let centroid = BORE + along_cone * fmath::sin(wedge) / 3.0;
        let want = uncut - 2.0 * PI * centroid * cut;
        let v = vol(&got);
        if class != Class::Solid || v.is_nan() || (v - want).abs() >= 1e-9 {
            failed.push(format!("{at}: {class:?} {v} vs {want}"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
