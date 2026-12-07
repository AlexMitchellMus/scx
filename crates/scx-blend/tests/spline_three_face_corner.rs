// Written for solidcorex. Apache-2.0.
//! A corner of three spline faces: the peak prism of `spline_peak_prism` (two lines and two
//! cubics meeting at `(10, 16)`, 10 high) cut by a prism along y whose top is a cubic in x
//! and z, from `(-1, 7)` over `(6, 10.5)` and `(14, 10.5)` to `(21, 7)`. The top is a NURBS
//! face, so at the peak's top the corner touches three free faces (`corner::quadric_ball`,
//! among three free faces), at `(20, 10)` and `(0, 10)` two, at the line walls' corners one.
//!
//! **Answers.** The body is convex, but its eroded body has no closed form here, so the volume
//! is the pin's (2482.6925208877306, its 3x3 corners, 32 faces; the sharp body 2508.8777948778006,
//! which scx matches to 1e-14 relative). Each corner is checked on its own: its sphere's
//! centre is 1 from exactly three of the sharp body's faces' surfaces (each by inversion).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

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

fn prism(segs: Vec<Segment>, at: Frame, len: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at,
            Span::new(Length::from_mm(0.0), Length::from_mm(len)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The peak prism cut by the spline-topped prism (module docs).
fn tri() -> Brep {
    let p = Point2::new;
    let a = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
            Segment::Cubic {
                start: p(20.0, 10.0),
                c1: p(18.0, 13.0),
                c2: p(14.0, 15.5),
                end: p(10.0, 16.0),
            },
            Segment::Cubic {
                start: p(10.0, 16.0),
                c1: p(6.0, 15.5),
                c2: p(2.0, 13.0),
                end: p(0.0, 10.0),
            },
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        10.0,
    );
    // in the plane y = -1, local (x, -z)
    let q = |x: f64, z: f64| Point2::new(x, -z);
    let b = prism(
        vec![
            Segment::line(q(-1.0, -1.0), q(21.0, -1.0)),
            Segment::line(q(21.0, -1.0), q(21.0, 7.0)),
            Segment::Cubic {
                start: q(21.0, 7.0),
                c1: q(14.0, 10.5),
                c2: q(6.0, 10.5),
                end: q(-1.0, 7.0),
            },
            Segment::line(q(-1.0, 7.0), q(-1.0, -1.0)),
        ],
        Frame::new(Point3::new(0.0, -1.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        18.0,
    );
    with_cx(|cx| boolean(&a, &b, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// Every edge rounded by 1: a solid of the pin's 32 faces and volume (to 1e-9 relative; scx is
/// 7e-11 off it), with a sphere at each of the ten corners, each 1 from three faces. Before
/// this the peak's top corner was refused (`ViaSetback` `NotPlanar`).
#[test]
fn a_corner_of_three_spline_faces_rounded_is_the_ball_touching_all_three() {
    let sharp = tri();
    let v0 = vol(&sharp);
    assert!(
        (v0 - 2_508.877_794_877_800_6).abs() < 1e-9,
        "the sharp body {v0}"
    );
    let ask = BlendAsk {
        edges: sharp.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let (v, pin) = (vol(&got), 2_482.692_520_887_730_6);
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} vs the pin's {pin}");
    assert_eq!(got.faces().count(), 32, "as the pin");
    let centres: Vec<Point3> = got
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(s.frame().origin()),
            _ => None,
        })
        .collect();
    assert_eq!(centres.len(), 10, "a sphere at each of the ten corners");
    for c in centres {
        let touching = sharp
            .faces()
            .filter(|f| {
                let s = f.surface();
                let foot = s
                    .invert(c, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot()
                    .at;
                ((s.point(foot) - c).length() - 1.0).abs() < 1e-9
            })
            .count();
        assert_eq!(touching, 3, "the ball about {c:?}");
    }
}
