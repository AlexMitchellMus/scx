// Written for solidcorex. Apache-2.0.
//! The pin's End at a smooth vertex at a crease (tangency-labs/solidcraft#15437, the pin's
//! `issue_2656_blend_regressions.rs` `crease_end` tests): a round on one piece of an edge that
//! ends where one of its faces changes plane by a few degrees, its edge running on nearly in
//! line into the piece left sharp. The End caps the round on the plane through the vertex
//! where its first rail reaches its face's end (the pin's `end_smooth::end_cap`, scx
//! `corner::smooth_cap`): square to the edge where no face ends across it, else holding that
//! face's end. Each result passes the check and matches the pin test's closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend, plan};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn tan(deg: f64) -> f64 {
    fmath::tan(deg.to_radians())
}

/// The polygon `pts` (counter-clockwise in `frame`'s x, y) extruded from level `lo` to `hi`
/// along the frame's normal.
fn prism(frame: &Frame, pts: &[[f64; 2]], lo: f64, hi: f64) -> Brep {
    let doc = Document::default();
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(lo), mm(hi)), &doc)
        .unwrap()
        .body
}

/// A box over `frame`'s first octant, `size` along its x, y and normal.
fn boxed(frame: &Frame, size: [f64; 3]) -> Brep {
    made::block(frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn boolean(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(a, b, op, &mut cx).unwrap().body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn round(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn rel(a: f64, b: f64, tol: f64, what: &str) {
    assert!(
        (a - b).abs() <= tol * b.abs().max(1.0),
        "{what}: {a} against {b}"
    );
}

// #15437's block: a section in y = 0 (x 0..LENGTH, z from the bottom to HEIGHT) extruded
// DEPTH + 2 along y, the side y = DEPTH cut by a plane turned `draft` degrees about z through
// the crease vertex (CREASE, DEPTH, 0). The bottom is flat to x = CREASE and rises TILT
// degrees beyond: the crease is the line x = CREASE, z = 0.
const LENGTH: f64 = 6.0;
const CREASE: f64 = 0.8;
const HEIGHT: f64 = 8.0;
const DEPTH: f64 = 10.0;
const TILT: f64 = 3.0;
const RADIUS: f64 = 2.6;

fn bottom(x: f64) -> f64 {
    if x <= CREASE {
        0.0
    } else {
        (x - CREASE) * tan(TILT)
    }
}

fn side(x: f64, draft: f64) -> f64 {
    DEPTH - (x - CREASE) * tan(draft)
}

fn block(draft: f64) -> Brep {
    // x along x, z along the frame's y: its normal is -y, so level h is at y = -h
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let section = [
        [0.0, 0.0],
        [CREASE, 0.0],
        [LENGTH, bottom(LENGTH)],
        [LENGTH, HEIGHT],
        [0.0, HEIGHT],
    ];
    let b = prism(&frame, &section, -(DEPTH + 2.0), 0.0);
    // everything past the side plane through the crease vertex, its normal turned `draft`
    // degrees about z from y
    let (c, s) = (
        fmath::cos(draft.to_radians()),
        fmath::sin(draft.to_radians()),
    );
    let n = Vec3::new(s, c, 0.0);
    let x = Vec3::new(c, -s, 0.0);
    // the frame's y is n x x = -z
    let origin = p(CREASE, DEPTH, 0.0) - x * 20.0 + Vec3::new(0.0, 0.0, 20.0);
    let cut = boxed(&Frame::new(origin, n, x).unwrap(), [40.0, 40.0, 20.0]);
    boolean(&b, &cut, BooleanOp::Subtract)
}

/// The block's volume: the section's height over x times its depth to the side plane,
/// integrated (a polynomial in x on each side of the crease).
fn block_volume(draft: f64) -> f64 {
    let (tt, td) = (tan(TILT), tan(draft));
    let w = LENGTH - CREASE;
    let flat = HEIGHT * (DEPTH * CREASE + td * CREASE * CREASE / 2.0);
    let rising =
        HEIGHT * DEPTH * w - (HEIGHT * td + DEPTH * tt) * w * w / 2.0 + tt * td * w * w * w / 3.0;
    flat + rising
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

fn unit(v: Vec3) -> Vec3 {
    *v.normalized().unwrap()
}

/// The volume the round removes (the pin's `capped_prism`): a straight prism of the corner's
/// spandrel, cut by the end face x = LENGTH and by the cap, the plane through the crease
/// vertex that holds the crease (along y) and is otherwise square to the edge: the
/// spandrel's area times the length of its centroid's line between the two planes.
fn capped_prism(draft: f64) -> f64 {
    let (r, tilt, draft) = (RADIUS, TILT.to_radians(), draft.to_radians());
    let vertex = Vec3::new(CREASE, DEPTH, 0.0);
    let into = |a: Vec3, away: Vec3| if a.dot(away) > 0.0 { -a } else { a };
    let side = unit(Vec3::new(fmath::tan(draft), 1.0, 0.0));
    let base = unit(Vec3::new(fmath::tan(tilt), 0.0, -1.0));
    let mut t = unit(side.cross(base));
    if t.x < 0.0 {
        t = -t;
    }
    let along_side = into(unit(t.cross(side)), base);
    let along_base = into(unit(t.cross(base)), side);
    let phi = angle(along_side, along_base);
    let bisector = unit(along_side + along_base);
    let d = r / fmath::tan(phi / 2.0);
    let to_centre = r / fmath::sin(phi / 2.0);
    let half_arc = (PI - phi) / 2.0;
    let area = d * r - half_arc * r * r;
    let kite = d * r * (d * fmath::cos(phi / 2.0) + to_centre) / 3.0;
    let sector = half_arc * r * r * (to_centre - 2.0 * r * fmath::sin(half_arc) / (3.0 * half_arc));
    let c = vertex + bisector * ((kite - sector) / area);
    let cap = unit(Vec3::new(t.x, 0.0, t.z));
    let at_cap = -(c - vertex).dot(cap) / t.dot(cap);
    let at_end = (LENGTH - c.x) / t.x;
    area * (at_end - at_cap)
}

/// The long piece of the side face's bottom edge rounded alone: the body's volume.
fn rounded_block(draft: f64) -> f64 {
    let b = block(draft);
    rel(vol(&b), block_volume(draft), 1e-9, "the block");
    let e = edge_at(&b, p(3.4, side(3.4, draft), bottom(3.4)));
    let got = round(&b, e, RADIUS).unwrap_or_else(|e| panic!("draft {draft}: refused {e:?}"));
    sound(&got.done.body);
    vol(&got.done.body)
}

/// The side face square to the bottom: the cap square to the edge holds the crease.
#[test]
fn a_round_ending_at_a_shallow_crease_is_capped_through_it() {
    let want = block_volume(0.0) - capped_prism(0.0);
    rel(rounded_block(0.0), want, 1e-9, "square side");
}

/// The side face drafted 3 degrees: the cap holds the crease, and the round builds.
#[test]
fn a_round_ending_at_a_crease_beside_a_drafted_side_is_capped_through_the_crease() {
    let want = block_volume(3.0) - capped_prism(3.0);
    rel(rounded_block(3.0), want, 1e-9, "drafted side");
}

// The crease in the other face: a boss 22 long in x and 16 high, its wall y = 10 for
// x >= PIECE and leaning WALL degrees out (about z) for x < PIECE, so the crease is the
// upright x = PIECE. An arm 12 x 6 joined against the wall, its top drafted DRAFT degrees
// (rising with x from z = 8 at x = 0). The arm top meets the wall in the long piece,
// rounded, and the short piece across the crease, left sharp.
const WALL: f64 = 4.0;
const DRAFT: f64 = 2.5;
const PIECE: f64 = 2.2;
const ARM_RADIUS: f64 = 0.87;

fn arm_top(x: f64) -> f64 {
    8.0 + x * tan(DRAFT)
}

fn boss_and_arm() -> Brep {
    let t = tan(WALL);
    let boss = [
        [-10.0, 0.0],
        [12.0, 0.0],
        [12.0, 10.0],
        [PIECE, 10.0],
        [-10.0, 10.0 + (PIECE + 10.0) * t],
    ];
    let boss = prism(&Frame::WORLD, &boss, 0.0, 16.0);
    // the arm's section in y = 9 (inside the boss), extruded to y = 16: level h at y = 9 - h
    let side = Frame::new(
        p(0.0, 9.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let arm = [
        [0.0, 0.0],
        [12.0, 0.0],
        [12.0, arm_top(12.0)],
        [0.0, arm_top(0.0)],
    ];
    let arm = prism(&side, &arm, -7.0, 0.0);
    boolean(&boss, &arm, BooleanOp::Union)
}

/// The cap is the plane x = PIECE through the crease. The round reaches the end face
/// x = 12, and its faces meet square (the top is drafted about y, the wall is upright), so
/// it adds the corner's spandrel `(1 - pi/4) R^2` times the length between the two planes
/// along the edge, `(12 - PIECE) / cos(DRAFT)`.
#[test]
fn a_round_ending_at_a_wall_crease_under_a_drafted_top_is_capped_through_it() {
    let b = boss_and_arm();
    let before = vol(&b);
    let e = edge_at(&b, p(7.1, 10.0, arm_top(7.1)));
    let got = round(&b, e, ARM_RADIUS).unwrap_or_else(|e| panic!("refused {e:?}"));
    sound(&got.done.body);
    let added = vol(&got.done.body) - before;
    let r = ARM_RADIUS;
    let want = (1.0 - FRAC_PI_4) * r * r * (12.0 - PIECE) / fmath::cos(DRAFT.to_radians());
    rel(added, want, 1e-6, "the round added");
}

// A crease skewed in plan beside a tilted side: the round's edge is the x axis, where the
// bottom z = 0 meets a side through the x axis turned `side` degrees about it (outward
// normal (0, cos side, -sin side), the material on its -y side), so the faces meet at
// 90 + `side` degrees. The bottom is flat on the round's side of the crease, the line through
// the origin along (sin SKEW, -cos SKEW, 0), and rises TILT degrees about it beyond, so the
// round on the edge's piece x > 0 ends at the origin, where its edge runs on, a few degrees
// off, into the piece x < 0 left sharp. The block's far end is the plane square to the
// crease 6 from it. The cap holds the crease, the upright plane through it turned SKEW from
// square to the edge; it and the far end are parallel, so the round is its spandrel's prism
// over the length between them along the edge, 6 / cos SKEW.
const SKEW: f64 = 30.0;
const SKEW_RADIUS: f64 = 1.0;

fn skewed_crease(side: f64) -> Brep {
    let sk = SKEW.to_radians();
    // the section square to the crease, x along (cos SKEW, sin SKEW, 0) (onto the round's
    // side), y along z: its normal is the crease's direction
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(fmath::sin(sk), -fmath::cos(sk), 0.0),
        Vec3::new(fmath::cos(sk), fmath::sin(sk), 0.0),
    )
    .unwrap();
    let section = [
        [-6.0, 6.0 * tan(TILT)],
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 8.0],
        [-6.0, 8.0],
    ];
    let b = prism(&frame, &section, -4.0, 12.0);
    // everything on the side's outward side: the half-space along (0, cos side, -sin side)
    let (c, s) = (fmath::cos(side.to_radians()), fmath::sin(side.to_radians()));
    let n = Vec3::new(0.0, c, -s);
    let x = Vec3::new(1.0, 0.0, 0.0);
    // the frame's y is n x x = -(0, s, c)
    let origin = p(-20.0, 0.0, 0.0) + Vec3::new(0.0, s, c) * 20.0;
    let cut = boxed(&Frame::new(origin, n, x).unwrap(), [40.0, 40.0, 20.0]);
    boolean(&b, &cut, BooleanOp::Subtract)
}

/// The round on the skewed crease's block beside a side turned `side`: the volume removed
/// against the spandrel's prism.
fn skewed_round_is_the_prism(side: f64) {
    let b = skewed_crease(side);
    let before = vol(&b);
    // the piece x > 0, from the vertex to the far end 6 / cos SKEW along x
    let e = edge_at(&b, p(3.0 / fmath::cos(SKEW.to_radians()), 0.0, 0.0));
    let got = round(&b, e, SKEW_RADIUS).unwrap_or_else(|e| panic!("side {side}: refused {e:?}"));
    sound(&got.done.body);
    let removed = before - vol(&got.done.body);
    let (r, phi) = (SKEW_RADIUS, (90.0 + side).to_radians());
    let d = r / fmath::tan(phi / 2.0);
    let a = (PI - phi) / 2.0;
    let want = (d * r - a * r * r) * 6.0 / fmath::cos(SKEW.to_radians());
    rel(removed, want, 1e-7, "the round removed");
}

/// The side leaning over the round's end: the cap through the crease, turned 30 degrees
/// from square, runs the side's rail past the vertex, onto the side where it runs on.
#[test]
fn a_cap_turned_through_a_skewed_crease_beside_a_leaning_side_is_the_prism() {
    skewed_round_is_the_prism(15.0);
}

/// The side leaning away: the side's rail ends short of the vertex.
#[test]
fn a_cap_turned_through_a_skewed_crease_beside_a_side_leaning_away_is_the_prism() {
    skewed_round_is_the_prism(-15.0);
}

/// The ring and the wedge of tangency-labs/solidcraft#17715 (the pin's `ring_and_wedge`): a
/// ring about x, its outer side a band of the torus of radii 40 and 5 (the generating
/// circle's arc from 175 to 210 degrees in the meridian half-plane, x = 5 cos t,
/// rho = 40 + 5 sin t), and a wedge revolved 16 degrees about x, between the half-planes at 12
/// and 28 degrees from the ring's seam, the half-plane at angle theta running along
/// (0, sin theta, -cos theta). The wedge's profile is the arc from 180 to 210 degrees, the cone
/// line to (x, rho) = (-1, 34), the cylinder line to (-5, 34) and the plane line x = -5 up to
/// the arc's leftmost point, where it is tangent to the arc.
fn ring_and_wedge() -> Brep {
    let doc = Document::default();
    // the meridian half-plane at 0: rho along -z, the axis x along the frame's y
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    // a point of the meridian as (rho, x)
    let q = |x: f64, rho: f64| Point2::new(rho, x);
    let on_circle = |deg: f64| {
        let r = deg.to_radians();
        q(5.0 * fmath::cos(r), 40.0 + 5.0 * fmath::sin(r))
    };
    let centre = q(0.0, 40.0);
    let made = |segs: Vec<Segment>, turn: Turn| {
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        scx_make::revolve(&region, &frame, turn, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    // t increasing turns the meridian point from x towards rho: clockwise in (rho, x)
    let (a175, a210) = (on_circle(175.0), on_circle(210.0));
    let ring = made(
        vec![
            Segment::arc(centre, a175, a210, Sense::Reversed),
            Segment::line(a210, q(0.0, 32.0)),
            Segment::line(q(0.0, 32.0), q(0.0, 48.0)),
            Segment::line(q(0.0, 48.0), a175),
        ],
        Turn::Full,
    );
    let a180 = on_circle(180.0);
    let wedge = made(
        vec![
            Segment::arc(centre, a180, a210, Sense::Reversed),
            Segment::line(a210, q(-1.0, 34.0)),
            Segment::line(q(-1.0, 34.0), q(-5.0, 34.0)),
            Segment::line(q(-5.0, 34.0), a180),
        ],
        Turn::Partial {
            from: 12.0_f64.to_radians(),
            to: 28.0_f64.to_radians(),
        },
    );
    boolean(&ring, &wedge, BooleanOp::Union)
}

/// A round on the short edge where the wedge's end cap meets the ring's torus band, the arc
/// from 180 to 210 degrees of the generating circle in the cap's half-plane at 28 degrees,
/// builds (tangency-labs/solidcraft#17715, the pin's
/// `a_round_on_a_revolved_end_cap_that_closes_to_a_cusp_builds`, row PF1160). The cap lies
/// between that arc and the plane line x = -5, which leaves the arc's 180 degree end along
/// it: the cap closes to a cusp there, and the round's rail on it lies past x = -5 within
/// acos(5 / 5.3) (19.4 degrees) of that end, so the chain is traced with the cap's plane
/// continued. The band's rail ends on the band's tangent seam with the plane x = -5 continued
/// past the cusp (the pin's `run_tangent_seam_on_in_its_surface`), and the round is cut
/// flush with that plane continued. At the 210 degree end the cap is the pin's `end_cap`
/// exemption, `corner::held`: the ring's rim circle there leans over the round only by
/// rounding; its spoke on the torus is the cap plane's section of it. The pin's test bounds
/// the added volume by 0.0360 to 0.0381 (Monte Carlo); its commit reports 0.03695 built
/// against 0.0367 to 0.0374 integrated independently, the bounds held here (scx adds
/// 0.036962).
#[test]
fn a_round_on_a_revolved_end_cap_that_closes_to_a_cusp_builds() {
    let b = ring_and_wedge();
    let theta = 28.0_f64.to_radians();
    let on_cap = |x: f64, rho: f64| p(x, rho * fmath::sin(theta), -rho * fmath::cos(theta));
    let want = [on_cap(-2.5 * 3.0_f64.sqrt(), 37.5), on_cap(-5.0, 40.0)];
    let e = b
        .edges()
        .find(|e| {
            let ends = [e.start().point(), e.end().point()];
            want.iter()
                .all(|w| ends.iter().any(|q| (*q - *w).length() < 1e-6))
        })
        .map(scx_brep::Edge::id)
        .expect("the cap's arc");
    let made = round(&b, e, 0.3).unwrap_or_else(|e| panic!("{e:?}"));
    let body = made.done.body;
    sound(&body);
    let added = vol(&body) - vol(&b);
    assert!((0.0367..=0.0374).contains(&added), "{added}");
}

/// Row PF1266: the tangent seam's test past the revolved cap's cusp
/// (`a_round_on_a_revolved_end_cap_that_closes_to_a_cusp_builds`) runs on the plan's own budget,
/// and a budget that runs out anywhere in the plan is that, never a "no" that plans the round
/// another way: every limit below the work the whole plan takes refuses Exhausted.
#[test]
fn a_seam_test_that_runs_out_refuses_the_plan_as_exhausted() {
    let b = ring_and_wedge();
    let theta = 28.0_f64.to_radians();
    let on_cap = |x: f64, rho: f64| p(x, rho * fmath::sin(theta), -rho * fmath::cos(theta));
    let want = [on_cap(-2.5 * 3.0_f64.sqrt(), 37.5), on_cap(-5.0, 40.0)];
    let e = b
        .edges()
        .find(|e| {
            let ends = [e.start().point(), e.end().point()];
            want.iter()
                .all(|w| ends.iter().any(|q| (*q - *w).length() < 1e-6))
        })
        .map(scx_brep::Edge::id)
        .expect("the cap's arc");
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(0.3)),
        section: Section::Circle,
    }];
    let tolerance = Document::default().resolution().approx();
    let mut budget = Budget::unlimited();
    plan(&b, &asks, tolerance, &mut budget, &Stop::new()).unwrap_or_else(|e| panic!("{e:?}"));
    let used = budget.used();
    assert!(used > 64, "{used}");
    for k in 1..=64 {
        let limit = used * (64 - k) / 64;
        let got = plan(&b, &asks, tolerance, &mut Budget::new(limit), &Stop::new());
        // a read's spent budget comes up inside it (`PlanError::Read`), of the same kind
        assert!(
            got.as_ref()
                .is_err_and(|e| e.kind() == ErrorKind::Exhausted),
            "limit {limit} of {used}: {got:?}"
        );
    }
}
