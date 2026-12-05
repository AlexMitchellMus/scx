// Written for solidcorex. Apache-2.0.
//! The pin's WR-531 drilled box (`wr_531_shell_drilled_hole_tip`): a 40 x 40 x 20 block with a
//! blind hole of radius 3 drilled 10 deep from the top at (20, 20), its tip a 118 degree cone,
//! shelled 2 inward, open at the top and, separately, at x = 0. The hole's tip is a cone's apex
//! whose seam is its only edge; its offset is the sphere of radius 2 about the tip (the pin's
//! `do_extended_offset` vertex caps, `build_offset_of_vertex`), tangent to the moved cone along
//! a circle. Closed-form volume, one sphere face about the tip, the checker's `Solid`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The tip's half angle (59 degrees) and the tip's height, `10 - 3 / tan 59`.
fn tip() -> (f64, f64) {
    let a = 59.0_f64.to_radians();
    (a, 10.0 - 3.0 / fmath::tan(a))
}

/// The drill: the profile (0, tip) - (3, 10) - (3, 21) - (0, 21) turned about the vertical
/// through (20, 20).
fn drill() -> Brep {
    let d = Document::default();
    let (_, zt) = tip();
    let pts = [[0.0, zt], [3.0, 10.0], [3.0, 21.0], [0.0, 21.0]];
    let profile: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    // The frame's y axis is the world's z: the turn's axis is the vertical through (20, 20).
    let frame = Frame::new(
        Point3::new(20.0, 20.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], d.resolution()).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// The block less the drill.
fn drilled() -> Brep {
    let d = Document::default();
    let block = scx_make::block(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [40.0, 40.0, 20.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&block, &drill(), BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The plane face whose points all have coordinate `axis` at `at`.
fn plane_at(b: &Brep, axis: usize, at: f64) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let o = p.frame().origin();
                let n = p.frame().z();
                let c = [n.x, n.y, n.z];
                c[axis].abs() > 0.5 && ([o.x, o.y, o.z][axis] - at).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

/// The hole grown by 2 up to `top`: the cylinder of radius 5, the moved cone (half angle
/// `a`, apex `2 / sin a` below the tip) down to its tangent circle with the ball about the
/// tip (radius `2 cos a`, `2 sin a` below the tip), and the ball's cap below that circle.
fn grown_hole(top: f64) -> f64 {
    let (a, zt) = tip();
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let apex = zt - 2.0 / s;
    let edge = apex + 5.0 / fmath::tan(a);
    let (rt, zc) = (2.0 * c, zt - 2.0 * s);
    let h = 2.0 - 2.0 * s;
    PI * 25.0 * (top - edge)
        + PI * (edge - zc) * (rt * rt + rt * 5.0 + 25.0) / 3.0
        + PI * h * h * (6.0 - h) / 3.0
}

/// The shell's volume: the drilled block less the cavity, the block's inside less the grown
/// hole.
fn truth(open_top: bool) -> f64 {
    let (_, zt) = tip();
    let body = 32000.0 - PI * 9.0 * 10.0 - PI * 9.0 * (10.0 - zt) / 3.0;
    let cavity = if open_top {
        36.0 * 36.0 * 18.0 - grown_hole(20.0)
    } else {
        38.0 * 36.0 * 16.0 - grown_hole(18.0)
    };
    body - cavity
}

#[test]
fn a_drilled_holes_tip_shells_with_a_ball_cap() {
    let b = drilled();
    let (_, zt) = tip();
    for open_top in [true, false] {
        let open = if open_top {
            plane_at(&b, 2, 20.0)
        } else {
            plane_at(&b, 0, 0.0)
        };
        let made = with_cx(|cx| shell(&b, &[open], Length::from_mm(-2.0), Join::Extend, cx))
            .unwrap()
            .body;
        let want = truth(open_top);
        let v = vol(&made);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "open_top {open_top}: {v} != {want}"
        );
        let balls: Vec<(f64, Point3)> = made
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Sphere(s) => Some((s.radius().mm(), s.frame().origin())),
                _ => None,
            })
            .collect();
        assert_eq!(balls.len(), 1, "open_top {open_top}: {balls:?}");
        let (r, c) = balls[0];
        assert!((r - 2.0).abs() <= 1e-12, "{r}");
        assert!(c.distance(Point3::new(20.0, 20.0, zt)) <= 1e-9, "{c:?}");
        let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "open_top {open_top}");
    }
}

/// The cone of radius 3 and height 4 (half angle `a`, `sin a = 3/5`) on its base, apex up.
fn pointed() -> Brep {
    let d = Document::default();
    let pts = [[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]];
    let profile: Vec<Segment> = (0..3)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 3]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(profile, vec![], d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

#[test]
fn a_pointed_cone_grown_whole_caps_its_apex_with_a_ball() {
    // Grown by 1 with the extended join: the base 1 lower, the side's moved cone (apex 5/3
    // above the old one) down to the base, radius 5 there, up to the circle where it touches
    // the ball of radius 1 about the old apex (radius 4/5, 3/5 above the apex), and the ball's
    // cap above it (height 2/5): a frustum of height 5.6 and the cap.
    let b = pointed();
    let made = with_cx(|cx| scx_offset::offset_sheet(&b, Length::from_mm(1.0), Join::Extend, cx))
        .unwrap()
        .body;
    let frustum = PI * 5.6 * (25.0 + 4.0 + 0.64) / 3.0;
    let cap = PI * 0.16 * 2.6 / 3.0;
    let want = frustum + cap;
    let v = vol(&made);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let balls = made
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!(balls, 1);
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

#[test]
fn a_pointed_cone_shrunk_or_its_faces_moved_keeps_a_sharp_apex() {
    let b = pointed();
    // Shrunk by 1/2: the moved apex lies inside the ball about the old one, so there is no
    // cap. The side moved in has its apex 5/6 lower; cut 1/2 above the base, the cone is
    // 4 - 5/6 - 1/2 = 8/3 high, of radius 2.
    let made = with_cx(|cx| scx_offset::offset_sheet(&b, Length::from_mm(-0.5), Join::Extend, cx))
        .unwrap()
        .body;
    let want = PI * 4.0 * (8.0 / 3.0) / 3.0;
    let v = vol(&made);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert!(
        made.faces()
            .all(|f| !matches!(f.surface(), Surface::Sphere(_)))
    );
    // Moving every face (the pin's local operation) builds no offset of a point: the moved
    // cone runs to its own apex, 5/3 above the old one, radius 5 at the moved base.
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), Length::from_mm(1.0))).collect();
    let moved = with_cx(|cx| scx_offset::offset_faces(&b, &asks, Join::Extend, cx))
        .unwrap()
        .body;
    let want = PI * 25.0 * (20.0 / 3.0) / 3.0;
    let v = vol(&moved);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert!(
        moved
            .faces()
            .all(|f| !matches!(f.surface(), Surface::Sphere(_)))
    );
}

// The caps on the shell's other routes (offset-exec3 slice 1). The pin's extended offset caps
// every apex whatever else the offset does (`do_extended_offset`'s vertex caps run after its
// collapsed-face mating), so a drilled tip takes its ball on the routes that leave a round or
// a thin pin out of the cavity's source too.

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bx(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = Document::default();
    scx_make::block(&at(o), s.map(Length::from_mm), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn cyl(f: &Frame, r: f64, h: f64) -> Brep {
    let d = Document::default();
    scx_make::cylinder(
        f,
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// `b` shelled 2 inward open at `open`, [`held`] to `want` about `tip`.
fn capped_shell(b: &Brep, open: FaceId, want: f64, tip: Point3) {
    let made = with_cx(|cx| shell(b, &[open], Length::from_mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    held(&made, want, tip);
}

/// `made` held to `want`, with one ball of radius 2 about `tip` and the checker's `Solid`.
fn held(made: &Brep, want: f64, tip: Point3) {
    let v = vol(made);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let balls: Vec<(f64, Point3)> = made
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some((s.radius().mm(), s.frame().origin())),
            _ => None,
        })
        .collect();
    assert_eq!(balls.len(), 1, "{balls:?}");
    let (r, c) = balls[0];
    assert!((r - 2.0).abs() <= 1e-12, "{r}");
    assert!(c.distance(tip) <= 1e-9, "{c:?}");
    let class = with_cx(|cx| scx_check::check(made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// A drill of radius 3 about the vertical through `(x, y)` with the 118 degree tip, its
/// cylinder's end at `edge` and its tip pointing up (drilled from below, out past z = 0).
fn drill_up(x: f64, y: f64, edge: f64) -> Brep {
    let d = Document::default();
    let (a, _) = tip();
    let apex = edge + 3.0 / fmath::tan(a);
    let pts = [[0.0, apex], [0.0, -1.0], [3.0, -1.0], [3.0, edge]];
    let profile: Vec<Segment> = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let frame = Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], d.resolution()).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// `offset_drop`'s boss (a block 40 x 30 x 10, a boss of radius 5 and height 10 at (20, 15),
/// its top rim rounded by 1) drilled 3 deep from below at (8, 8), shelled closed: the wall
/// passes the rim's round, which the cavity's source drops (`drop`). The cavity is the sharp
/// boss's, a block 36 x 26 x 6 and a boss of radius 3 and height 10, less the hole grown by 2
/// above the floor (the WR-531 hole turned over: its edge 1 above the floor, as 10 is 1 below
/// 11). The pin builds the same (`do_extended_offset` caps the tip after mating the rim's
/// neighbours across it).
#[test]
fn a_drilled_boss_whose_rim_round_the_wall_passes_caps_the_tip() {
    let rim = op(
        &bx([0.0; 3], [40.0, 30.0, 10.0]),
        &cyl(&at([20.0, 15.0, 10.0]), 5.0, 10.0),
        BooleanOp::Union,
    );
    let edges = rim
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let boss = with_cx(|cx| blend(&rim, &[ask], cx)).unwrap().done.body;
    let b = op(&boss, &drill_up(8.0, 8.0, 3.0), BooleanOp::Subtract);
    let (a, _) = tip();
    let h = 3.0 / fmath::tan(a);
    let body = 40.0 * 30.0 * 10.0 + PI * 25.0 * 10.0
        - 2.0 * PI * (25.0 / 6.0 - PI)
        - PI * 9.0 * 3.0
        - PI * 9.0 * h / 3.0;
    let cavity = 36.0 * 26.0 * 6.0 + PI * 9.0 * 10.0 - grown_hole(11.0);
    let made = with_cx(|cx| shell(&b, &[], Length::from_mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    held(&made, body - cavity, Point3::new(8.0, 8.0, 3.0 + h));
}

/// The drilled block with a pin of radius 1.5 and height 5 on its top at (8, 8), shelled
/// open at x = 0: the pin is thinner than the wall and stays solid (`thin`), so the shell is
/// the pin's WR-531 shell and the pin.
#[test]
fn a_drilled_block_with_a_thin_pin_caps_the_tip() {
    let b = op(
        &drilled(),
        &cyl(&at([8.0, 8.0, 20.0]), 1.5, 5.0),
        BooleanOp::Union,
    );
    let (_, zt) = tip();
    let want = truth(false) + PI * 2.25 * 5.0;
    capped_shell(&b, plane_at(&b, 0, 0.0), want, Point3::new(20.0, 20.0, zt));
}
