// Written for solidcorex. Apache-2.0.
//! The clearance of a cut from a mitre, against sections worked out by hand (row PF9819).
#![allow(clippy::unwrap_used)]
use super::{
    Circle, Claim, Flat, Near, OffsetError, Read, Relied, Surface, Wedge, arc, axis_between, hole,
    near_crossing, on_rail, way_out,
};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_num::{
    fmath,
    frame::{Frame, Sense},
    units::Length,
};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Cylinder;

const ZONE: f64 = 1e-5;

fn unit(v: Vec3) -> Vec3 {
    v * (1.0 / v.length())
}

fn flat(at: Point3, n: Vec3) -> Flat {
    Flat { at, n, off: 0.0 }
}

fn round(r: f64) -> Cylinder {
    Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap()
}

fn exact(at: Point3) -> Near {
    Near { at, off: 0.0 }
}

/// The wedge of radius 100 about an axis through `a`, across X and a normal 0.12 off -Y.
fn wedge(a: Point3) -> Wedge {
    let (shared, own) = (Vec3::X, Vec3::new(0.0, -0.992_773_891_679_268_5, 0.12));
    let axis = axis_between([shared, own].map(|n| flat(a + n * 100.0, n)), 100.0).unwrap();
    assert!((axis.at - a).length() <= axis.off && axis.off < 1e-10);
    Wedge {
        axis,
        shared,
        own,
        radius: 100.0,
        clear: 2.0 * ZONE,
    }
}

/// An arc that turns by 0.006 and passes 4.2e-5 beyond the round part between two ends 6.5e-5 inside
/// it. The point its hull took for the tangents' crossing lay off the cutting plane, 4.7e-4 inside,
/// and the arc was told clear. Drawn in by a thousandth it is.
#[test]
fn a_flat_arc_that_crosses_the_mitre_twice_is_not_clear() {
    let slope = 18.606_449_097_327_24;
    let wall = flat(Point3::ORIGIN, unit(Vec3::new(-2.0, -slope, 1.0)));
    let on = |t: f64| {
        let (x, y) = (100.0 * fmath::cos(t), 100.0 * fmath::sin(t));
        Point3::new(x, y, 2.0 * x + slope * y)
    };
    let middle = core::f64::consts::FRAC_PI_4;
    let a = Point3::new(0.0, 0.0, 282.842_212_474_619_1);
    let tight = wedge(a);
    let wide = wedge(a + (tight.shared + tight.own) * 1e-3);
    let ends = [on(middle - 0.003), on(middle + 0.003)].map(exact);
    for ends in [ends, [ends[1], ends[0]]] {
        let hull = arc(&round(100.0), wall, ends).unwrap();
        let tip = hull[2];
        assert!(wall.high(tip.at).abs() <= tip.off && tip.off < 1e-9);
        assert!(ends.iter().all(|&p| tight.clears(&[p])));
        assert!(!tight.clears(&[exact(on(middle))]));
        assert!(!tight.clears(&hull));
        assert!(wide.clears(&hull));
    }
}

/// A point on the plane both rounds touch does not make up for one near the round part: between the
/// two the hull crosses it.
#[test]
fn a_point_on_the_shared_plane_gives_no_room_on_the_round() {
    let w = Wedge {
        axis: exact(Point3::ORIGIN),
        shared: Vec3::X,
        own: Vec3::Y,
        radius: 1.0,
        clear: 2.0 * ZONE,
    };
    let at = |x: f64, y: f64| exact(Point3::new(x, y, 0.0));
    // each clear by itself; the line between them passes (1, 0) at 0.73 of a zone
    let (rail, beside) = (at(1.0, -1e-3), at(0.99992, 0.01));
    assert!(w.clears(&[rail]) && w.clears(&[beside]));
    assert!(!w.clears(&[rail, beside]) && !w.clears(&[beside, rail]));
    assert!(w.clears(&[rail, at(0.9, 0.1)]));
    // round the corner of the two planes
    assert!(!w.clears(&[at(0.9, 0.9)]) && !w.clears(&[at(1.0, 0.0)]));
}

/// The shorter way from one end to the other leaves an end the other way than the longer does.
#[test]
fn the_way_an_edge_leaves_its_corner_tells_its_arc() {
    let r = round(10.0);
    let on = |t: f64| exact(Point3::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t), 0.0));
    let across = flat(Point3::ORIGIN, Vec3::Z);
    let (p, q) = (on(0.2), on(1.0));
    let way = way_out(&r, across, [p, q]);
    assert!(way.is_some() && way != way_out(&r, across, [q, p]));
    assert_eq!(way_out(&r, across, [p, p]), None);
    let along = flat(Point3::new(0.0, 6.0, 0.0), Vec3::Y);
    let (p, q) = (Point3::new(8.0, 6.0, 1.0), Point3::new(8.0, 6.0, 4.0));
    let way = way_out(&r, along, [exact(p), exact(q)]);
    assert!(way.is_some() && way != way_out(&r, along, [exact(q), exact(p)]));
    assert_eq!(arc(&r, along, [exact(p), exact(q)]).unwrap().len(), 2);
    // to the other line of the plane
    let other = exact(Point3::new(-8.0, 6.0, 4.0));
    assert!(arc(&r, along, [exact(p), other]).is_none());
}

/// Two planes that miss by a zone each, one up and one down, move their crossing by twice that over
/// the sine between them: 36 zones at 0.055. Every point found is as near as it says, and what lies
/// clear of the unmoved mitre by less than that is not told clear.
#[test]
fn the_misses_of_two_planes_at_a_shallow_angle_add_up() {
    let (s, c) = (0.055, (1.0_f64 - 0.055 * 0.055).sqrt());
    let normals = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(c, s, 0.0)];
    let corner = Point3::new(3.0, 4.0, 5.0);
    let planes = |by: [f64; 2], off: f64| {
        [0, 1].map(|i| Flat {
            off,
            ..flat(corner + normals[i] * by[i], normals[i])
        })
    };
    let found = axis_between(planes([0.0; 2], ZONE), 1.0).unwrap();
    let moved = axis_between(planes([ZONE, -ZONE], 0.0), 1.0).unwrap();
    let far = (found.at - moved.at).length();
    assert!(
        far > 30.0 * ZONE && far <= found.off && found.off < 2.0 * far,
        "{far}"
    );

    // the same line through a round of 10 about X, at a corner found before
    let r = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let through = |by: [f64; 2]| {
        let [a, b] = planes(by, 0.0);
        let at = corner + super::between([a, b], [-a.high(corner), -b.high(corner)]);
        Point3::new(at.x, at.y, (100.0 - at.y * at.y).sqrt())
    };
    let here = near_crossing(&r, planes([0.0; 2], ZONE), through([0.0; 2])).unwrap();
    for by in [[ZONE, -ZONE], [-ZONE, ZONE], [ZONE, ZONE]] {
        let far = (through(by) - here.at).length();
        assert!(far <= here.off, "{by:?}: {far} {}", here.off);
    }

    let w = |off: f64| Wedge {
        axis: exact(Point3::ORIGIN).wider(off),
        shared: Vec3::X,
        own: Vec3::Y,
        radius: 1.0,
        clear: 2.0 * ZONE,
    };
    let p = Vec3::new(0.6, 0.8, 0.0) * (1.0 - 10.0 * ZONE);
    let p = exact(Point3::ORIGIN + p);
    assert!(w(0.0).clears(&[p]) && !w(found.off).clears(&[p]));
    assert!(!w(0.0).clears(&[p.wider(found.off)]));
}

/// The origins of the planes, 1e9 away in them, take the rounding with them: the point found moves
/// by less than it says.
#[test]
fn a_far_origin_of_a_plane_is_counted() {
    let normals = [
        unit(Vec3::new(1.0, 0.3, 0.1)),
        unit(Vec3::new(0.2, 1.0, -0.3)),
    ];
    let near = normals.map(|n| flat(Point3::new(1.0, 2.0, 3.0), n));
    let far = near.map(|f| {
        let along = unit(f.n.cross(Vec3::Z));
        flat(f.at + along * 1e9, f.n)
    });
    let [here, there] = [near, far].map(|f| axis_between(f, 2.5).unwrap());
    // in the section of the two, for an axis is found up to a step along itself
    let z = unit(normals[0].cross(normals[1]));
    let d = here.at - there.at;
    let d = (d - z * d.dot(z)).length();
    assert!(d <= here.off + there.off, "{d} {}", there.off);
    assert!(here.off < 1e-12 && there.off > 1e-7);
}

/// A round 1e-9 into its side meets it 7e-5 beside the line it is said to touch it along.
#[test]
fn a_rail_is_as_uncertain_as_two_surfaces_that_touch() {
    let wall = flat(Point3::new(0.0, 0.0, 4.0), Vec3::Z);
    let side = |d: f64| flat(Point3::new(0.0, 2.5 + d, 0.0), Vec3::Y);
    let touching = on_rail(&round(2.5), wall, side(0.0)).unwrap();
    assert!((touching.at - Point3::new(0.0, 2.5, 4.0)).length() <= touching.off);
    assert!(touching.off < 1e-6);
    let cut = on_rail(&round(2.5), wall, side(-1e-9)).unwrap();
    let y = 2.5 - 1e-9;
    let meets = Point3::new((6.25_f64 - y * y).sqrt(), y, 4.0);
    assert!((cut.at - meets).length() <= cut.off, "{}", cut.off);
}

/// A bore of 0.02 square to the axis but for 1e-10. Its origin may lie anywhere along it: from 1e9
/// away it was taken to pass the round at 0.1.
#[test]
fn a_hole_is_measured_where_it_passes_the_round() {
    let along = unit(Vec3::new(1.0, 0.0, 1e-10));
    let on = [Vec3::X, Vec3::Y].map(|n| flat(Point3::ORIGIN + n * 100.0, n));
    for far in [0.0, 1e9, -1e9] {
        let at = Frame::new(Point3::new(100.0, 0.0, 0.0) + along * far, along, Vec3::Y).unwrap();
        let bore = Cylinder::new(at, Length::from_mm(0.02), Sense::Forward).unwrap();
        let hull = hole(&round(100.0), &bore, on).unwrap();
        let (mut lo, mut hi, mut off) = (f64::MAX, f64::MIN, 0.0_f64);
        for p in &hull {
            lo = lo.min(p.at.z);
            hi = hi.max(p.at.z);
            off = off.max(p.off);
        }
        assert!(
            lo - off <= -0.02 && hi + off >= 0.02,
            "{far}: {lo} {hi} {off}"
        );
        assert!((lo + 0.02).abs() < 1e-4 && (hi - 0.02).abs() < 1e-4 && off < 1e-3);
    }
}

/// A bore of 0.0202 through a quarter round, at home and 2^41 along the round's axis, where a height
/// is stored to 4.9e-4. The cut reaches 0.0202 to both sides of the bore: the heights are compared
/// after the way out is taken off, for off it the rounding is gone.
#[test]
fn both_ends_of_a_hole_are_held_far_from_the_origin() {
    for h in [0.0, 2_199_023_255_552.0] {
        let o = Point3::new(0.0, 0.0, h);
        let at = |o: Point3, z: Vec3, x: Vec3, r: f64| {
            let frame = Frame::new(o, z, x).unwrap();
            Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let quarter = at(o, Vec3::Z, Vec3::X, 1.0);
        let bore = at(o + Vec3::Y * 0.5, Vec3::X, Vec3::Y, 0.0202);
        let on = [Vec3::X, Vec3::Y].map(|n| flat(o + n, n));
        let hull = hole(&quarter, &bore, on).unwrap();
        let up = |p: &Near| p.at.z - h;
        let lo = hull.iter().map(|p| up(p) - p.off).fold(f64::MAX, f64::min);
        let hi = hull.iter().map(|p| up(p) + p.off).fold(f64::MIN, f64::max);
        assert!(lo <= -0.0202 && hi >= 0.0202, "{h}: {lo} {hi}");
        // each end by itself, by every point there
        for p in &hull {
            assert!(up(p).abs() + p.off >= 0.0202, "{h}: {} {}", up(p), p.off);
        }
    }
}

/// The tangents at (3, 4) and (4, 3) of a circle of 5 meet at (25/7, 25/7), at 25/14 in the plane
/// `z = x / 2`: at home, and with all of it 2^41 up, where the ends are stored without rounding and
/// the point where they meet is not.
#[test]
fn the_tip_of_an_arc_is_held_far_from_the_origin() {
    for h in [0.0, 2_199_023_255_552.0, -2_199_023_255_552.0] {
        let o = Point3::new(0.0, 0.0, h);
        let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let r = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let wall = flat(o, unit(Vec3::new(-0.5, 0.0, 1.0)));
        let ends = [o + Vec3::new(3.0, 4.0, 1.5), o + Vec3::new(4.0, 3.0, 2.0)].map(exact);
        for ends in [ends, [ends[1], ends[0]]] {
            let tip = arc(&r, wall, ends).unwrap()[2];
            let d = Vec3::new(
                tip.at.x - 25.0 / 7.0,
                tip.at.y - 25.0 / 7.0,
                (tip.at.z - h) - 25.0 / 14.0,
            );
            assert!(d.length() <= tip.off, "{h}: {} {}", d.length(), tip.off);
        }
    }
}

/// A net of two spans over x 0 to 7.002 at y -0.001, whose last span, 0.002 long, stays level or
/// turns up to be level again at x 7.5 and y 0. It is a plane to 5e-8 over its own domain. As far as
/// it goes on, only the level one is: the other is read as the plane where nothing past its end is
/// asked for.
#[test]
fn a_net_is_a_plane_no_further_than_its_end_span_goes_on_as_one() {
    let h = 0.002;
    let f = h / 0.5;
    let knots = vec![
        0.0,
        0.0,
        0.0,
        0.0,
        7.0,
        7.0,
        7.0 + h,
        7.0 + h,
        7.0 + h,
        7.0 + h,
    ];
    let x = [
        0.0,
        7.0 / 3.0,
        14.0 / 3.0,
        7.0 + h / 3.0,
        7.0 + 2.0 * h / 3.0,
        7.0 + h,
    ];
    let up = [
        0.0,
        0.0,
        0.0,
        0.0,
        1e-3 * f * f,
        1e-3 * f * f * (3.0 - 2.0 * f),
    ];
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let side = [Length::from_mm(1.0); 3];
    let body = scx_make::block(&Frame::WORLD, side, &mut cx.cx(&doc)).unwrap();
    for turns in [true, false] {
        let points = (x.iter().zip(up))
            .flat_map(|(&x, up)| [0.0, 20.0].map(|z| [x, if turns { up } else { 0.0 } - 1e-3, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(3, knots.clone()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(6, 2, points).unwrap(),
            None,
        );
        let net = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
        let off = |x: f64, r: f64| {
            let mut read = Read {
                body: &body.body,
                target: &|_| None,
                zone: ZONE,
                net: false,
                about: Some((Point3::new(x, 0.0, 10.0), r)),
                relied: Vec::new(),
                budget: &mut Budget::unlimited(),
                stop: &Stop::new(),
            };
            let flat = read.plane(&net).unwrap().unwrap();
            read.gone_on(&net, flat).unwrap().map(|f| f.off)
        };
        assert!(off(3.0, 1.0).unwrap() < 1e-7);
        let past = off(7.0, 1.0);
        assert_eq!(past.is_none(), turns, "{past:?}");
        assert!(past.is_none_or(|off| off < 1e-9));
    }
}

/// A net whose end span dips out of reach and comes back to its plane at x 7.5 is not read there as
/// the plane, and the same net kept level is.
#[test]
fn a_net_that_comes_back_is_no_plane_where_it_does() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let side = [Length::from_mm(1.0); 3];
    let body = scx_make::block(&Frame::WORLD, side, &mut cx.cx(&doc)).unwrap();
    for (k, dip) in [
        (9, None),
        (9, Some(1.25)),
        (12, Some(48.0)),
        (13, Some(48.0)),
    ] {
        let (knots, points) = super::onward::returning::section(fmath::powi(0.5, k), dip);
        let points = (points.iter())
            .flat_map(|[x, y]| [0.0, 20.0].map(|z| [*x, *y, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(4, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(8, 2, points).unwrap(),
            None,
        );
        let net = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
        let mut read = Read {
            body: &body.body,
            target: &|_| None,
            zone: ZONE,
            net: false,
            about: Some((Point3::new(7.5, 0.0, 10.0), 0.5)),
            relied: Vec::new(),
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let flat = read.plane(&net).unwrap().unwrap();
        let on = read.gone_on(&net, flat).unwrap();
        assert_eq!(on.is_none(), dip.is_some(), "{k}: {:?}", on.map(|f| f.off));
    }
}

/// What a clearance rests on is held to the faces built: a lid moved from 1 to 2 lies on the plane it
/// was read on, and one said to be a hundredth of the resolution off it is refused by the round.
#[test]
fn a_built_face_is_held_to_the_plane_it_was_read_on() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let side = [Length::from_mm(1.0); 3];
    let made = scx_make::block(&Frame::WORLD, side, &mut cx.cx(&doc)).unwrap();
    let lid = made.body.faces().find(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        p.frame().z().as_vec().dot(Vec3::Z).abs() > 0.5 && p.frame().origin().z > 0.4
    });
    let lid = lid.unwrap().id();
    let from = made.body.face(lid).unwrap().surface().clone();
    let Surface::Plane(from) = from else {
        panic!("no plane")
    };
    for (slip, holds) in [(0.0, true), (1e-7, false)] {
        let by = scx_local::Motion::Translate(Vec3::Z);
        let done = scx_local::move_faces(&made.body, &[lid], by, &mut cx.cx(&doc)).unwrap();
        let relied = Relied {
            round: lid,
            on: lid,
            claim: Claim::Flat(
                [
                    from.frame().origin().to_vec() + Vec3::Z * (1.0 + slip),
                    Vec3::Z,
                ],
                1e-9,
            ),
        };
        let held = Relied::hold(&[relied], done, &mut cx.cx(&doc));
        assert_eq!(held.is_ok(), holds, "slip {slip}");
        assert!(holds || !matches!(held, Err(OffsetError::Stopped | OffsetError::Exhausted)));
    }
    // the lid, a unit up now, beside a round of a tenth whose ball it touches, and one it does not:
    // both were clear of it where it was
    let top = from.frame().origin();
    for (high, holds) in [(1.1, false), (1.2, true)] {
        let by = scx_local::Motion::Translate(Vec3::Z);
        let done = scx_local::move_faces(&made.body, &[lid], by, &mut cx.cx(&doc)).unwrap();
        let frame = Frame::new(top + Vec3::Z * high, Vec3::X, Vec3::Y).unwrap();
        let ball = Cylinder::new(frame, Length::from_mm(0.1), Sense::Reversed).unwrap();
        let circle = Circle::of(&Surface::Cylinder(ball), top + Vec3::Z * high).unwrap();
        let relied = Relied {
            round: lid,
            on: lid,
            claim: Claim::Apart(circle, ZONE),
        };
        let held = Relied::hold(&[relied], done, &mut cx.cx(&doc));
        assert_eq!(held.is_ok(), holds, "high {high}");
    }
}
