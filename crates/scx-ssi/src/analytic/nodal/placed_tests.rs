// Written for solidcorex. Apache-2.0.
//! The nodal pairs turned in space and far out (row PF9843): what each curve states is
//! held against both surfaces, and a pair a real distance off its class is not read as nodal.

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Sphere, Surface};

use crate::analytic::{
    Beyond, Intersection, IntersectionCurve, Places, Rims, ThinLens, intersect, intersect_lens,
};

type Face = (Surface, Extent2d);

/// A place turned by a 3-4-5 and a 5-12-13 angle, `far` along each axis.
fn place(far: f64) -> Frame {
    Frame::from_axes(
        Point3::new(far, -0.7 * far, 0.3 * far),
        Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0),
        Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0),
    )
    .unwrap()
}

/// The frame at `o` with the axis `z` and reference `x` of `at`.
fn frame(at: &Frame, [ox, oy, oz]: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    let o = at.to_world(Point3::new(ox, oy, oz));
    Frame::new(o, at.dir_to_world(z), at.dir_to_world(x)).unwrap()
}

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn over(lo: Point2, hi: Point2) -> Extent2d {
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap()
}

fn ball(f: Frame, r: f64) -> Face {
    let s = Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let at = |u, v| s.from_step(Point2::new(u, v));
    let e = over(at(0.0, -0.25 * TAU), at(TAU, 0.25 * TAU));
    (Surface::Sphere(s), e)
}

fn post(f: Frame, r: f64, h: f64) -> Face {
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let at = |u, v| c.from_step(Point2::new(u, v));
    let e = over(at(0.0, -h), at(TAU, h));
    (Surface::Cylinder(c), e)
}

fn solve(a: &Face, b: &Face) -> Closed<Intersection> {
    asked(a, b, Places::Rounded, 0.0)
}

/// The pair asked for with `places`, each face recorded as `acc` near its surface.
fn asked(a: &Face, b: &Face, places: Places, acc: f64) -> Closed<Intersection> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (rims, beyond) = (Rims::default(), Beyond::default());
    let lens = ThinLens::Touch;
    intersect_lens(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        [Accuracy::new(Length::from_mm(acc)).unwrap(); 2],
        res,
        rims,
        lens,
        places,
        beyond,
    )
}

/// How far `p` stands from the wall or the ball.
fn off(s: &Surface, p: Point3) -> f64 {
    match s {
        Surface::Sphere(b) => (p.distance(b.frame().origin()) - b.radius().mm()).abs(),
        Surface::Cylinder(c) => {
            let across = (p - c.frame().origin()).cross(*c.frame().z());
            (across.length() - c.radius().mm()).abs()
        }
        _ => panic!("neither"),
    }
}

/// The curves through one node or two of a pair read as its class, each within what it states of
/// both surfaces (`slack` is this test's own rounding).
fn held(got: &Closed<Intersection>, [a, b]: [&Face; 2], nodes: usize, slack: f64, what: &str) {
    let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
        panic!("{what}: {got:?}");
    };
    assert_eq!(points.len(), nodes, "{what}: {points:?}");
    for c in curves {
        let IntersectionCurve {
            near, on_surfaces, ..
        } = c;
        let stated = on_surfaces.map_or(near.mm(), |d| d.mm().min(near.mm()));
        for i in 0..=500 {
            let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 500.0;
            let p = c.curve.point(t);
            let d = off(&a.0, p).max(off(&b.0, p));
            assert!(d <= stated + slack, "{what}: {d} past {stated} at {t}");
        }
    }
}

/// A ball and a post that touches it inside, built on the class and stored where it stands: one
/// node and two lobes at every place, both orders, and so for one off the class by a gap its walls
/// are proved to touch at, wherever it stands. Past that the pair is the general path's.
#[test]
fn a_ball_and_its_post_turned_and_far_out_meet_in_the_node() {
    for (big, r) in [
        (10.0, 5.0),
        (10.0, 9.0),
        (10.0, 2.0),
        (100.0, 50.0),
        (1.0, 0.5),
    ] {
        for far in [0.0, 1e3, 1e5] {
            let at = place(far);
            let sphere = ball(frame(&at, [0.0; 3], Z, X), big);
            let slack = 2.0 * rounding_of_copies(far + big).mm();
            let post_at = |gap: f64| {
                let axis = frame(&at, [big - r + gap, 0.0, 0.0], Z, X);
                post(axis, r, 1.5 * big)
            };
            let on = post_at(0.0);
            let what = format!("{big} {r} at {far}");
            held(&solve(&sphere, &on), [&sphere, &on], 1, slack, &what);
            held(&solve(&on, &sphere), [&on, &sphere], 1, slack, &what);
            for gap in [2e-10, -2e-10] {
                let near = post_at(gap);
                let what = format!("{what}, {gap} off");
                held(&solve(&sphere, &near), [&sphere, &near], 1, slack, &what);
            }
            for gap in [1e-8, -1e-8, 1e-6, -1e-6, 1e-3, -1e-3] {
                let beside = post_at(gap);
                let got = solve(&sphere, &beside);
                assert!(matches!(got, Closed::General), "{what}, {gap} off: {got:?}");
            }
        }
    }
}

/// A patch of a ball and one of a post `1e5` up z, `3e-10` off their touch either way, both from
/// `2e-4` to `8e-4` above it: the walls cross all along both, and nowhere farther than the tolerance from each
/// other. A cut gets that crossing, along the lobe, and not only the touch, which neither patch
/// holds. Truth: at the height `z` over the touch the walls cross at `y^2 = u (10 - u)`, `u = (z^2 + g (20 + g)) /
/// (2 (5 + g))`.
#[test]
fn a_crossing_beside_the_touch_is_given_where_neither_patch_holds_it() {
    let (lo, hi, up) = (2e-4, 8e-4, 1e5);
    for gap in [3e-10, -3e-10] {
        let q = 5.0 + gap;
        let truth = |z: f64| {
            let u = (z * z + gap * (20.0 + gap)) / (2.0 * q);
            (u * (10.0 - u)).sqrt()
        };
        let y = truth(lo);
        let world = Frame::new(Point3::new(0.0, 0.0, up), Z, X).unwrap();
        let s = Sphere::new(world, Length::from_mm(10.0), Sense::Forward).unwrap();
        let axis = Frame::new(Point3::new(q, 0.0, up), Z, X).unwrap();
        let c = Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap();
        let lat = |z: f64| fmath::asin(z / 10.0);
        let ball = over(
            s.from_step(Point2::new(fmath::asin(y / 10.0), lat(lo))),
            s.from_step(Point2::new(0.01, lat(hi))),
        );
        let wall = over(
            c.from_step(Point2::new(fmath::asin(y / 5.0), lo)),
            c.from_step(Point2::new(0.01, hi)),
        );
        let (ball, wall) = ((Surface::Sphere(s), ball), (Surface::Cylinder(c), wall));
        for (a, b) in [(&ball, &wall), (&wall, &ball)] {
            let got = solve(a, b);
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{gap}: {got:?}");
            };
            assert_eq!(curves.len(), 1, "{gap}: {curves:?}");
            let c = &curves[0];
            let [p, q] = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
            // From the patches' lower corner, but for what the lobe is off the crossing there.
            let (low, high) = (p.z.min(q.z) - up, p.z.max(q.z) - up);
            assert!(low <= lo + 3e-5 && high >= hi - 1e-8, "{gap}: {low} {high}");
            let m = c.curve.point(0.5 * (c.span.min() + c.span.max()));
            assert!((m.y - truth(m.z - up)).abs() <= 2e-5, "{gap}: {m:?}");
        }
    }
}

/// Pairs off their class, the ball's by `2e-10` and the cylinders' by `1.5e-11`, a gap along x that
/// the stored numbers hold: `1e5` up z it is within the coordinates' rounding, and the curves
/// state their distance from the two surfaces ALONE (`on_surfaces` as large as `near`, which a
/// Boolean records as `Claim::CurveOnSurfaces`), no less than the gap. At the origin the ball and
/// the post are read so still, as their walls are proved to touch; the cylinders are not. No
/// answer changes where a cylinder's stored origin is `1e5` along its own axis.
#[test]
fn a_gap_within_the_rounding_of_the_place_states_the_surfaces_alone() {
    let (gap, slight) = (2e-10, 1.5e-11);
    let up = |x: f64, high: f64, z: Vec3, r: f64| {
        post(
            Frame::new(Point3::new(x, 0.0, high), z, X).unwrap(),
            r,
            20.0,
        )
    };
    let pairs = |high: f64| {
        let sphere = ball(Frame::new(Point3::new(0.0, 0.0, high), Z, X).unwrap(), 10.0);
        [
            ("ball and post", sphere, up(5.0 + gap, high, Z, 5.0), 1),
            (
                "tee",
                up(0.0, high, Z, 5.0),
                up(2.0 + slight, high, Y, 3.0),
                1,
            ),
        ]
    };
    let rounded = rounding_of_copies(1e5 + 40.0).mm();
    // What the gap opens the branches by, at least, which is not what is stated: the gap is, with
    // the rounding of the curve's construction.
    for (what, a, b, nodes) in pairs(1e5) {
        let gap = if what == "ball and post" { gap } else { slight };
        let opening = (2.0 * 5.0 * gap).sqrt();
        for (a, b) in [(&a, &b), (&b, &a)] {
            let got = solve(a, b);
            held(&got, [a, b], nodes, 2.0 * rounded, what);
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{what}: {got:?}");
            };
            assert!(!curves.is_empty(), "{what}");
            for c in curves {
                assert_eq!(c.on_surfaces, Some(c.near), "{what}");
                assert!(
                    c.near.mm() >= 0.99 * gap && c.near.mm() <= 0.01 * opening,
                    "{what}: {:?}",
                    c.near
                );
            }
        }
    }
    // A caller that asks where the walls meet is not given the touch.
    for (what, a, b, _) in pairs(1e5) {
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let got = intersect(&a.0, &a.1, &b.0, &b.1, [Accuracy::ZERO; 2], res);
        if let Some(Intersection::Pieces { curves, points }) = got.as_solved() {
            assert!(points.is_empty(), "{what} as stored: {points:?}");
            assert!(
                curves.iter().all(|c| c.on_surfaces.is_none()),
                "{what} as stored"
            );
        }
    }
    for (what, a, b, _) in pairs(0.0) {
        let got = solve(&a, &b);
        let nodes = match got.as_solved() {
            Some(Intersection::Pieces { points, .. }) => points.len(),
            _ => 0,
        };
        let want = usize::from(what == "ball and post");
        assert_eq!(nodes, want, "{what} at the origin: {got:?}");
    }
    let slid = |f: &Face| match &f.0 {
        Surface::Cylinder(c) => {
            let (at, z) = (c.frame(), c.frame().z().as_vec());
            let moved = Frame::new(at.origin() + z * 1e5, z, at.x().as_vec()).unwrap();
            let moved = Cylinder::new(moved, c.radius(), Sense::Forward).unwrap();
            let on = |u, v| moved.from_step(Point2::new(u, v - 1e5));
            (
                Surface::Cylinder(moved),
                over(on(0.0, -20.0), on(TAU, 20.0)),
            )
        }
        _ => f.clone(),
    };
    let nodes = |a: &Face, b: &Face| match solve(a, b).as_solved() {
        Some(Intersection::Pieces { points, .. }) => points.len(),
        _ => 0,
    };
    for high in [0.0, 1e5] {
        for (what, a, b, touch) in pairs(high) {
            let read = high > 0.0 || what == "ball and post";
            let want = if read { touch } else { 0 };
            for (a1, b1) in [
                (slid(&a), b.clone()),
                (a.clone(), slid(&b)),
                (slid(&a), slid(&b)),
            ] {
                assert_eq!(nodes(&a1, &b1), want, "{what} at {high}, an origin moved");
            }
        }
    }
}

/// The tangent tee: a rod of 3 inside a bar of 5, touching it.
#[test]
fn a_tee_turned_and_far_out_meets_in_the_node() {
    for far in [0.0, 1e3, 1e5] {
        let at = place(far);
        let slack = 2.0 * rounding_of_copies(far + 20.0).mm();
        let bar = post(frame(&at, [0.0; 3], Z, X), 5.0, 20.0);
        for axis in [Y, Vec3::new(0.0, 0.8, 0.6)] {
            let rod = |gap: f64| post(frame(&at, [2.0 + gap, 0.0, 0.0], axis, X), 3.0, 20.0);
            let on = rod(0.0);
            let what = format!("at {far}, {axis:?}");
            held(&solve(&bar, &on), [&bar, &on], 1, slack, &what);
            held(&solve(&on, &bar), [&on, &bar], 1, slack, &what);
            for gap in [1e-8, -1e-8, 1e-5, -1e-5] {
                let got = solve(&bar, &rod(gap));
                assert!(matches!(got, Closed::General), "{what}, {gap} off: {got:?}");
            }
        }
    }
}

/// A ball of 100 and a post of 50, a gap within the rounding of the ball's radius: no caller but one
/// that asks for the touch is told a section farther off than half the document's tolerance, the
/// check and a cut alike, however coarse the faces are recorded. At `3e-13` the true section opens by
/// `sqrt(2 R g - g^2)`, 7.7e-6 and more; about `1.25e-13` it passes 5e-6.
#[test]
fn the_faces_accuracy_does_not_raise_what_is_stated_of_a_near_touch() {
    let at = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
    let one = ball(frame(&at, [0.0; 3], Z, X), 100.0);
    let (mut told, mut not) = (0, 0);
    // Places near 50 are 2^-47, 7.1e-15, apart.
    let steps = (1..=24).map(|k| f64::from(k) * f64::EPSILON * 32.0);
    for gap in steps.chain([3e-13]).flat_map(|g| [g, -g]) {
        let two = post(frame(&at, [50.0 + gap, 0.0, 0.0], Z, X), 50.0, 150.0);
        let g = (50.0 + gap) - 50.0;
        let opening = (200.0 * g.abs() - g * g).sqrt();
        for places in [Places::Stated, Places::AsStored] {
            let mut first = None;
            for acc in [0.0, 1e-6, 2e-5] {
                let what = format!("{gap} {places:?} {acc}");
                let got = asked(&one, &two, places, acc);
                let near = match got.as_solved() {
                    Some(Intersection::Pieces { curves, .. }) => {
                        Some(curves.iter().map(|k| k.near.mm()).fold(0.0, f64::max))
                    }
                    Some(_) => panic!("{what}: {got:?}"),
                    None => None,
                };
                assert!(
                    near.is_none_or(|d| opening <= d && d <= 0.5e-5),
                    "{what}: {near:?} for {opening}"
                );
                assert!(near.is_none() || opening <= 0.5e-5, "{what}");
                let told_first = *first.get_or_insert_with(|| near.is_some());
                assert_eq!(told_first, near.is_some(), "{what}");
                if near.is_some() {
                    told += 1;
                } else {
                    not += 1;
                }
            }
        }
    }
    assert!(told > 60 && not > 60, "{told} {not}");
}

/// What the check is told ([`Places::Stated`]): the touch's curves with a distance that holds the
/// whole section, only where that is within half the document's tolerance (1e-5 here). Past it, a gap past the
/// tolerance among them, nothing is said. A cut, which asks as stored, gets nothing at any of these
/// gaps. Truth: at the angle `psi` about the post the walls meet at `y = r sin psi`, `x = d + r cos psi`
/// and `z^2 = R^2 - x^2 - y^2`, `d` the axis's distance.
#[test]
fn a_caller_that_only_asks_is_told_a_section_proved_near_the_touch() {
    let at = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), X, Z).unwrap();
    for (big, gap, told) in [
        (10.0_f64, 1e-13, true),
        (10.0, -1e-13, true),
        (10.0, 1e-12, true),
        (10.0, -1e-12, true),
        (1.0, 1e-11, true),
        (10.0, 2e-12, false),
        (10.0, -2e-12, false),
        (10.0, 8e-12, false),
        (10.0, -8e-12, false),
        (10.0, 2e-5, false),
        (10.0, -2e-5, false),
    ] {
        let (r, what) = (big / 2.0, format!("{big} {gap}"));
        let d = r + gap;
        let one = ball(frame(&at, [0.0; 3], Z, X), big);
        let two = post(frame(&at, [d, 0.0, 0.0], Z, X), r, 1.5 * big);
        let stored = asked(&one, &two, Places::AsStored, 0.0);
        assert!(matches!(stored, Closed::General), "{what}: {stored:?}");
        // Faces recorded coarser than the document's tolerance get no more.
        let coarse = asked(&one, &two, Places::Stated, 2e-5);
        assert!(
            told || matches!(coarse, Closed::General),
            "{what}: {coarse:?}"
        );
        let got = asked(&one, &two, Places::Stated, 0.0);
        if !told {
            assert!(matches!(got, Closed::General), "{what}: {got:?}");
            continue;
        }
        let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
            panic!("{what}: {got:?}");
        };
        let near = curves.iter().map(|k| k.near.mm()).fold(0.0, f64::max);
        assert!(near <= 0.5e-5, "{what}: {near}");
        assert!(curves.iter().all(|k| k.on_surfaces.is_none()), "{what}");
        let n = 40_000;
        let line: Vec<Point3> = curves
            .iter()
            .flat_map(|k| {
                let (t0, t1) = (k.span.min(), k.span.max());
                (0..=n).map(move |i| k.curve.point(t0 + (t1 - t0) * f64::from(i) / f64::from(n)))
            })
            .collect();
        // Half the samples' spacing along the curve, and the chord's sag in it.
        let step = line
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .filter(|&l| l < 0.01 * big)
            .fold(0.0, f64::max);
        for psi in [0.0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-3, 0.3, 1.0, 2.0, 3.0] {
            let (sin, cos) = fmath::sin_cos(psi);
            let (x, y) = (d + r * cos, r * sin);
            let z2 = big * big - y * y - x * x;
            if z2 < 0.0 {
                continue;
            }
            let p = Point3::new(x, y, z2.sqrt());
            let off = line
                .windows(2)
                .filter(|w| w[0].distance(w[1]) <= step)
                .map(|w| {
                    let ab = w[1] - w[0];
                    let t = ((p - w[0]).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
                    p.distance(w[0] + ab * if t.is_finite() { t } else { 0.0 })
                })
                .fold(f64::INFINITY, f64::min);
            assert!(
                off <= near + step * step / r,
                "{what}: {off} past {near} at {psi}"
            );
        }
    }
}
