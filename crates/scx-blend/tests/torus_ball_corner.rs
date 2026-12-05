// Written for solidcorex. Apache-2.0.
//! Three rounds at a corner of the unit box cut by a torus (row `PF1144`; the pin's #20314
//! test `two_overflowing_rounds_meeting_at_a_corner_are_refused_naming_where_the_corner_leaves_the_face`,
//! its builds at 0.09 and 0.095). The box intersected with the torus about z through
//! (0, 0, 0.5), radii 1 and 0.6, has corners at (1, 1, 0.0659) and (1, 1, 0.934) where the +x
//! and +y faces meet the torus. All three edges there rounded by r: the ball touching both
//! planes and the torus, centre `(1 - r, 1 - r, z_c)`, is the corner, the sphere between its
//! three feet (`corner::quadric_ball` with a torus). The pin fills an N-sided hole there (its
//! `classify_ball` takes no torus); the sphere is the exact rolling-ball corner.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const LOW: Point3 = Point3::new(1.0, 1.0, 0.0659);
const HIGH: Point3 = Point3::new(1.0, 1.0, 0.934);

fn sq(x: f64) -> f64 {
    x * x
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The unit box intersected with the torus.
fn box_in_torus() -> Brep {
    let doc = Document::default();
    let bx = scx_make::block(
        &frame([0.0; 3]),
        [1.0, 1.0, 1.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let t = scx_make::torus(
        &frame([0.0, 0.0, 0.5]),
        mm(1.0),
        mm(0.6),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    boolean(&bx, &t, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The three edges at the corner nearest `near`.
fn corner_edges(body: &Brep, near: Point3) -> Vec<EdgeId> {
    let corner = body
        .vertices()
        .min_by(|a, b| {
            (a.point() - near)
                .length()
                .total_cmp(&(b.point() - near).length())
        })
        .unwrap();
    assert!(
        (corner.point() - near).length() < 1e-3,
        "{:?}",
        corner.point()
    );
    let edges: Vec<EdgeId> = corner.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 3);
    edges
}

fn round(body: &Brep, near: Point3, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: corner_edges(body, near),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&Document::default()))
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new(),
        Scratch::new(),
        scx_num::budget::Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}

/// The ball's centre for radius `r` at the low (`-1`) or high (`1`) corner: `r` from both
/// planes and inside the tube by `r` (the pin test's closed form).
fn centre(r: f64, high: f64) -> Point3 {
    let rho = 2.0_f64.sqrt() * (1.0 - r);
    let d = (sq(0.6 - r) - sq(rho - 1.0)).sqrt();
    Point3::new(1.0 - r, 1.0 - r, 0.5 + high * d)
}

/// All three edges at either corner rounded by 0.09, 0.095 and 0.0958 (refused `ViaSetback NotPlanar`
/// before; the torus rounds stopped at `Geom RunOut` until they ran on past the fitted edges'
/// open ends): a sound solid whose corner is the sphere of radius r about the ball's centre in
/// closed form, and whose volume is the body's less [`taken_off`], at both corners (the box
/// and the torus are symmetric about z = 0.5).
#[test]
fn three_rounds_beside_a_torus_meet_on_the_ball() {
    let body = box_in_torus();
    let rs = [0.09, 0.095, 0.0958];
    let truth = rs.map(|r| taken_off(r, 300, 600));
    for (near, high) in [(LOW, -1.0), (HIGH, 1.0)] {
        for (r, want) in rs.into_iter().zip(truth) {
            let got = round(&body, near, r).unwrap_or_else(|e| panic!("{near:?} r {r}: {e:?}"));
            let out = &got.done.body;
            sound(out);
            let c = centre(r, high);
            let ball = out.faces().any(|f| match f.surface() {
                Surface::Sphere(s) => {
                    (s.frame().origin() - c).length() < 1e-9 && (s.radius().mm() - r).abs() < 1e-12
                }
                _ => false,
            });
            assert!(ball, "{near:?} r {r}: no ball about {c:?}");
            let taken = vol(&body) - vol(out);
            assert!(
                (taken - want).abs() < 1e-3 * want,
                "{near:?} r {r}: took {taken}, truth {want}"
            );
        }
    }
}

/// The pin test's r*: from this radius up the ball touching both planes and the torus has its
/// foot on the torus past the face's rim (z = 0 at the low corner, z = 1 at the high one).
const R_STAR: f64 = 0.095_828_866_164_137_94;

/// Past r* (0.0959 and 0.1) the corner's ball has no foot on the torus face, so the two torus
/// rounds have no length on it between where they leave it and the corner: refused as too
/// large on a torus round, naming r* less the pin's fit margin (1000 edge accuracies, the
/// edges' 1e-5), at both corners, as the pin's `RailLeavesFace`. At 0.0959 scx refused
/// `CornerSolve Apart` before (the ball's feet 1.1e-4 apart); the pin names r* there too.
/// At 0.0958, within r*, the corner builds (above); the pin refuses it, naming the same size
/// (its fit margin, not the geometry).
#[test]
fn three_rounds_past_r_star_are_too_large_naming_r_star() {
    let body = box_in_torus();
    for near in [LOW, HIGH] {
        for r in [0.0959, 0.1] {
            match round(&body, near, r) {
                Err(InsertError::TooLarge { fits, .. }) => assert!(
                    (fits - (R_STAR - 1000.0 * 1e-5)).abs() < 1e-9,
                    "{near:?} r {r}: fits {fits}"
                ),
                other => panic!("{near:?} r {r}: {:?}", other.map(|_| ())),
            }
        }
    }
}

// ---- the truth: the material the three rounds take off ----

/// The tube radius and the radius of its centre circle (about z, at z = 0.5).
const TUBE: f64 = 0.6;

/// The distance from `p` to the ball centres of radius `r` at the low corner: the set `E` of
/// points `r` inside both planes `x = 1`, `y = 1` and the torus, near the corner (convex
/// there, the outer side of the tube): the least distance to its feasible candidates (`p`
/// itself, its projection on each bounding surface, on each pair's curve, and the corner's
/// ball centre).
fn to_centres(p: Point3, r: f64) -> f64 {
    let (k, s) = (1.0 - r, TUBE - r);
    let in_tube =
        |c: Point3| sq(fmath::hypot(c.x, c.y) - 1.0) + sq(c.z - 0.5) <= sq(s) * (1.0 + 1e-14);
    let feasible = |c: Point3| c.x <= k + 1e-15 && c.y <= k + 1e-15 && in_tube(c);
    if feasible(p) {
        return 0.0;
    }
    let mut best = f64::INFINITY;
    let mut take = |c: Point3| {
        if feasible(c) {
            best = best.min((c - p).length());
        }
    };
    take(Point3::new(k, p.y, p.z));
    take(Point3::new(p.x, k, p.z));
    // the tube's surface, along its cross-section's normal
    let rho = fmath::hypot(p.x, p.y);
    let (u, w) = (rho - 1.0, p.z - 0.5);
    let n = fmath::hypot(u, w);
    let to = 1.0 + s * u / n;
    take(Point3::new(p.x * to / rho, p.y * to / rho, 0.5 + s * w / n));
    take(Point3::new(k, k, p.z));
    // the curves where a plane at k meets the offset tube: rho = 1 + s cos f, z = 0.5 + s sin f,
    // the other coordinate sqrt(rho^2 - k^2); nearest by a coarse scan and golden section
    for swap in [false, true] {
        let at = |f: f64| {
            let rho = 1.0 + s * fmath::cos(f);
            let o = (sq(rho) - sq(k)).max(0.0).sqrt();
            let z = 0.5 + s * fmath::sin(f);
            if swap {
                Point3::new(o, k, z)
            } else {
                Point3::new(k, o, z)
            }
        };
        let d = |f: f64| (at(f) - p).length();
        let steps = 48;
        let h = core::f64::consts::TAU / f64::from(steps);
        let mut f0 = 0.0;
        for i in 0..steps {
            let f = f64::from(i) * h;
            if d(f) < d(f0) {
                f0 = f;
            }
        }
        let (mut a, mut b) = (f0 - h, f0 + h);
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..60 {
            let (c1, c2) = (b - g * (b - a), a + g * (b - a));
            if d(c1) < d(c2) {
                b = c2;
            } else {
                a = c1;
            }
        }
        take(at(0.5 * (a + b)));
    }
    take(centre(r, -1.0));
    best
}

/// The material the three rounds of `r` at the low corner take off the box in the torus: the
/// points of the body no ball of radius `r` inside the two planes and the torus reaches,
/// below z = 0.5 (the corner, the torus rounds run on and cut by the bottom), and above it the
/// region between the upright round and its edge (that round run on and cut by the torus at the
/// high corner). Integrated as the length cut off each line along x, over a midpoint grid in y
/// and z; the cut along a line is found by bisection (the distance to the centres grows along
/// x towards the faces).
fn taken_off(r: f64, ny: u32, nz: u32) -> f64 {
    let k = 1.0 - r;
    let y0 = 0.7;
    let (hy, hz) = ((1.0 - y0) / f64::from(ny), 1.0 / f64::from(nz));
    let mut sum = 0.0;
    for j in 0..nz {
        let z = (f64::from(j) + 0.5) * hz;
        let reach = sq(TUBE) - sq(z - 0.5);
        if reach <= 0.0 {
            continue;
        }
        let rho_max = 1.0 + reach.sqrt();
        for i in 0..ny {
            let y = y0 + (f64::from(i) + 0.5) * hy;
            let x_max = (sq(rho_max) - sq(y)).max(0.0).sqrt().min(1.0);
            let x0 = if z >= 0.5 {
                if y <= k {
                    continue;
                }
                k + (sq(r) - sq(y - k)).max(0.0).sqrt()
            } else {
                let cut = |x: f64| to_centres(Point3::new(x, y, z), r) > r;
                if !cut(x_max) {
                    continue;
                }
                let (mut a, mut b) = (y0, x_max);
                for _ in 0..50 {
                    let m = 0.5 * (a + b);
                    if cut(m) { b = m } else { a = m }
                }
                0.5 * (a + b)
            };
            sum += (x_max - x0).max(0.0) * hy * hz;
        }
    }
    sum
}
