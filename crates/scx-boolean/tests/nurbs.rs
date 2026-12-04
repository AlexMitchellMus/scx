// Written for solidcorex. Apache-2.0.
//! BO23: the Boolean on NURBS faces. Operands are the analytic bodies with some or every
//! face rewritten as the NURBS image of its surface over the face's uv box (the same uv, so
//! the pcurves still hold), and each result's volume is judged against the closed form of
//! 73 §9 (SM0's truths).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, ParamAxis};
use scx_surface::Surface;
use scx_testkit::bodies::made;
use scx_testkit::ssi_truth::{bicylinder_volume, sphere_lens_volume, t_union_volume};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

fn ball(c: [f64; 3], r: f64, doc: Document) -> Brep {
    made::sphere(&frame(c, Z, X), mm(r), &doc).unwrap().body
}

fn cyl(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    made::cylinder(&frame(o, z, x), mm(r), mm(h), &doc)
        .unwrap()
        .body
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame(lo, Z, X), size, &doc).unwrap().body
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face whose surface `pick` takes rewritten as the NURBS image of its
/// surface over the face's uv box, in the same uv (RY3's twin, `scx-bodyq`'s `nurbs_cast`).
fn twin(body: &Brep, pick: impl Fn(&Surface) -> bool) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| pick(f.surface()))
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            // The box is rounded out a few ulps past the domain: snap its ends to the turn
            // (`u`, and a sphere's `v` from pole to pole), so the image is over the domain.
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .expect("a box");
            let image = f
                .surface()
                .to_nurbs(&over)
                .unwrap_or_else(|e| panic!("a NURBS image of {:?}: {e:?}", f.surface()));
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn all(body: &Brep) -> Brep {
    twin(body, |_| true)
}

fn curved(body: &Brep) -> Brep {
    twin(body, |s| !matches!(s, Surface::Plane(_)))
}

fn run(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

/// Holds `body` to the full contract.
fn checked(body: &Brep) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
}

fn volume(body: &Brep) -> Result<f64, String> {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| format!("{e:?}"))
}

struct Case {
    name: &'static str,
    a: Brep,
    b: Brep,
    which: BooleanOp,
    want: f64,
    /// What the Boolean answers today: `None` a body of the closed form's volume, else the
    /// error ([`BooleanError::name`]) of the stage that stops it.
    now: Option<&'static str>,
}

fn cases(doc: Document) -> Vec<Case> {
    let mut out = Vec::new();
    // Unit spheres at 0 and (1, 0, 0): the circle x = 1/2, radius sqrt(3)/2.
    let lens = sphere_lens_volume(1.0, 1.0, 1.0);
    let unit = 4.0 / 3.0 * PI;
    let (s0, s1) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    for (tag, a, b, now) in [
        ("nurbs/analytic", all(&s0), s1.clone(), None),
        ("analytic/nurbs", s0.clone(), all(&s1), None),
        ("nurbs/nurbs", all(&s0), all(&s1), None),
    ] {
        for (which, want) in [
            (BooleanOp::Intersect, lens),
            (BooleanOp::Union, 2.0 * unit - lens),
            (BooleanOp::Subtract, unit - lens),
        ] {
            out.push(Case {
                name: Box::leak(format!("spheres {tag} {which:?}").into_boxed_str()),
                a: a.clone(),
                b: b.clone(),
                which,
                want,
                now,
            });
        }
    }
    // The same with the NURBS sphere's seam turned to -x, away from the circle.
    let turned = made::sphere(&frame([0.0; 3], Z, [-1.0, 0.0, 0.0]), mm(1.0), &doc)
        .unwrap()
        .body;
    out.push(Case {
        name: "turned nurbs/analytic Intersect",
        a: all(&turned),
        b: s1.clone(),
        which: BooleanOp::Intersect,
        want: lens,
        now: None,
    });
    // A unit NURBS sphere cut by a block's face x = 1/2: a cap of height 1/2.
    let cap = PI * 0.25 * (3.0 - 0.5) / 3.0;
    out.push(Case {
        name: "sphere cap",
        a: all(&s0),
        b: cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc),
        which: BooleanOp::Intersect,
        want: cap,
        now: None,
    });
    out.push(Case {
        name: "sphere cap, nurbs block",
        a: s0.clone(),
        b: all(&cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc)),
        which: BooleanOp::Intersect,
        want: cap,
        now: None,
    });
    // Perpendicular cylinders of radii 1.5 and 2 (the tpipe radii), long enough that the
    // ends are clear: their common volume is the bicylinder's.
    let bi = bicylinder_volume(1.5, 2.0).unwrap();
    let pipe = cyl([0.0, 0.0, -6.0], Z, X, 2.0, 12.0, doc);
    let branch = cyl([-6.0, 0.0, 0.0], X, [0.0, 0.0, 1.0], 1.5, 12.0, doc);
    out.push(Case {
        name: "bicylinder nurbs pipe",
        a: curved(&pipe),
        b: branch.clone(),
        which: BooleanOp::Intersect,
        want: bi,
        now: None,
    });
    out.push(Case {
        name: "bicylinder nurbs both",
        a: curved(&pipe),
        b: curved(&branch),
        which: BooleanOp::Intersect,
        want: bi,
        now: Some("ssi_pair"),
    });
    // tpipe: pipe radius 2 length 20, branch radius 1.5 length 10 from the axis.
    let tp = t_union_volume(2.0, 20.0, 1.5, 10.0).unwrap();
    let pipe = cyl([0.0, 0.0, -10.0], Z, X, 2.0, 20.0, doc);
    let branch = cyl([0.0; 3], X, [0.0, 0.0, 1.0], 1.5, 10.0, doc);
    out.push(Case {
        name: "tpipe nurbs pipe",
        a: curved(&pipe),
        b: branch,
        which: BooleanOp::Union,
        want: tp,
        now: None,
    });
    out
}

/// Each case runs all three operations and either closes on the closed-form volume (`now` is
/// `None`, within 1e-6 relative) or stops at the named stage. A NURBS face against an analytic
/// one takes the general intersector's certified branch pcurves as given (75 §13.85c), not
/// fitted, and a bounded-`u` NURBS face keeps its seam when its pieces are spliced. A kept
/// piece of a closed NURBS face crossed by that seam is two faces, one at each end of the
/// `u` range (75 §13.85d; before, its draft did not close, `build`). Two NURBS faces still
/// stop in the general intersector at a seam (`ssi_pair`). Before BO23 every case
/// was refused at stage 4 as `nurbs`; before 75 §13.85c the mixed cases failed at stage 5.
/// Before `BO32b` the sphere cap against the NURBS block stopped at `ssi_pair`: its curves
/// met the bar once the chord bend was bounded over halves of the run.
#[test]
fn nurbs_faces_reach_their_stage() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for c in cases(doc) {
        match (run(&c.a, &c.b, c.which, doc), c.now) {
            (Err(e), Some(now)) if e.name() == now => {}
            (Err(e), _) => wrong.push(format!("{}: {e:?}", c.name)),
            (Ok(body), None) => match volume(&body) {
                Ok(v) if (v - c.want).abs() <= 1e-6 * c.want => {}
                v => wrong.push(format!("{}: volume {v:?} want {}", c.name, c.want)),
            },
            (Ok(body), Some(_)) => {
                wrong.push(format!("{}: a body of volume {:?}", c.name, volume(&body)));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A kept piece of a closed NURBS face crossed by its seam is two faces, one at each end of
/// the `u` range (`build::merge` does not join them through the seam), and a hole inside the
/// piece stays with the end that holds it (PR1j-e). The unit NURBS sphere's seam is
/// the meridian through `+x`; the cap `x >= 1/2` straddles it, and two small balls centred
/// just inside the sphere, one each side of the seam, each leave a hole in the cap's sphere
/// face (one in each of its two pieces). The common part is the cap
/// less the two balls' lenses with the unit ball.
#[test]
fn holes_in_a_seam_split_piece_go_with_their_end() {
    let doc = Document::default();
    let cap = PI * 0.25 * (3.0 - 0.5) / 3.0;
    // Ball centres 0.95 from the origin (a ball centred on the sphere meets it where the
    // general intersector does not yet certify the NURBS twin's curve).
    let (r, d, y, z) = (0.1_f64, 0.95_f64, 0.3_f64, 0.1_f64);
    let lens = sphere_lens_volume(1.0, r, d);
    let n = (d * d - y * y - z * z).sqrt();
    let mut tool = cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc);
    for c in [[n, y, z], [n, -y, -z]] {
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        tool = boolean(&tool, &ball(c, r, doc), BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let s0 = all(&ball([0.0; 3], 1.0, doc));
    let body = run(&s0, &tool, BooleanOp::Intersect, doc).unwrap();
    let v = volume(&body).unwrap();
    let want = cap - 2.0 * lens;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v} want {want}");
}

/// A rim that lies on a NURBS wall over part of its turn and ends there at the wall's corner
/// edges (88 `PF694`): a frustum stands with its base rim in the wall of a rod cut flat along
/// one side, and flares outwards from it. Every operation both ways round, in place and
/// turned, against the closed forms, with the frustum's seam inside the stretch and outside
/// it.
#[test]
fn a_rim_lying_on_part_of_a_nurbs_wall() {
    let doc = Document::default();
    let (r, flat) = (2.0_f64, 0.5_f64);
    let segment = r * r * fmath::acos(flat / r) - flat * (r * r - flat * flat).sqrt();
    let frustum = PI * 23.25;
    let shared = 2.0 * segment;
    let mut wrong = Vec::new();
    for (place, o, z, x) in [
        ("in place", [0.0; 3], Z, X),
        (
            "turned",
            [3.0, -1.0, 2.0],
            [2.0, -1.0, 2.0],
            [1.0, 2.0, 0.0],
        ),
    ] {
        let at = frame(o, z, x);
        let on = |p: [f64; 3]| {
            let q = at.origin()
                + at.x().as_vec() * p[0]
                + at.y().as_vec() * p[1]
                + at.z().as_vec() * p[2];
            [q.x, q.y, q.z]
        };
        let slab = made::block(
            &frame(on([-5.0, flat - 10.0, -5.0]), z, x),
            [10.0, 10.0, 20.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        let rod = run(&cyl(o, z, x, r, 4.0, doc), &slab, BooleanOp::Subtract, doc).unwrap();
        let rod = curved(&rod);
        for (seam, sx) in [("seam on the wall", 1.1_f64), ("seam off it", -1.3)] {
            let x = at.x().as_vec() * fmath::cos(sx) + at.y().as_vec() * fmath::sin(sx);
            let base = frame(on([0.0, 0.0, 2.0]), z, [x.x, x.y, x.z]);
            let flared = made::cone(&base, [mm(r), mm(3.5)], mm(3.0), &doc)
                .unwrap()
                .body;
            for (op, swap, want) in [
                (BooleanOp::Intersect, false, shared),
                (BooleanOp::Intersect, true, shared),
                (BooleanOp::Union, false, 4.0 * segment + frustum - shared),
                (BooleanOp::Union, true, 4.0 * segment + frustum - shared),
                (BooleanOp::Subtract, false, 4.0 * segment - shared),
                (BooleanOp::Subtract, true, frustum - shared),
            ] {
                let (a, b) = if swap {
                    (&flared, &rod)
                } else {
                    (&rod, &flared)
                };
                let got = run(a, b, op, doc)
                    .map_err(|e| format!("{e:?}"))
                    .and_then(|body| volume(&body));
                if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want) {
                    wrong.push(format!(
                        "{place}, {seam}, {op:?}, swapped {swap}: {got:?} want {want}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// How many edges `f` uses twice.
fn slits(f: &scx_brep::Face<'_>) -> usize {
    let mut seen = std::collections::BTreeSet::new();
    f.uses().filter(|u| !seen.insert(u.record().edge)).count()
}

/// `PF872b`: a closed net with no period is one surface on both sides of its seam, and the seam
/// is no edge inside a merged face. Two bodies on a pipe of radius 5, its wall one such net with
/// its seam along `+x` or turned off every axis, each united with a block standing in its top:
/// - the half about the seam, whose wall is two faces that meet only there, stays two;
/// - the whole pipe with its wall split by two planes, a closed ring of pieces all on the net,
///   becomes one wall again with the seam in its loop once each way.
///
/// The pin keeps a ring of wall pieces apart, at the seam and at the plain cuts alike. The pipe
/// cut in two bodies and united again is refused before this (`PF935`).
#[test]
fn a_closed_nets_seam_stays_where_its_faces_are_joined() {
    let doc = Document::default();
    for turn in [0.0_f64, 0.6131] {
        let (s, c) = fmath::sin_cos(turn);
        let pipe = curved(&cyl([0.0; 3], Z, [c, s, 0.0], 5.0, 10.0, doc));
        let half = made::block(
            &frame([8.0 * s, -8.0 * c, -1.0], Z, [c, s, 0.0]),
            [8.0, 16.0, 12.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        let half = run(&pipe, &half, BooleanOp::Intersect, doc).unwrap();
        // One plane after the other: they cross on the axis, inside the caps.
        let mut scratch = Scratch::new();
        let (stop, settings) = (Stop::new(), Settings::new());
        let mut ring = pipe.clone();
        for t in [turn + 0.7, turn + 2.0] {
            let plane =
                scx_surface::Plane::new(frame([0.0; 3], [fmath::cos(t), fmath::sin(t), 0.0], Z));
            let plane = Surface::Plane(plane);
            let walls: Vec<FaceId> = ring
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .map(scx_brep::Face::id)
                .collect();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let tool = [scx_boolean::Tool::Surface(&plane)];
            ring = scx_boolean::split_faces(&ring, &walls, &tool, &mut cx)
                .unwrap()
                .body;
        }
        let on_net = |b: &Brep| {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .map(|f| slits(&f))
                .collect::<Vec<_>>()
        };
        assert_eq!(on_net(&half), [0, 0], "{turn}");
        assert_eq!(on_net(&ring).len(), 5, "{turn}");
        let boss = made::block(
            &frame([2.0 * c + s, 2.0 * s - c, 9.0], Z, [c, s, 0.0]),
            [1.0, 2.0, 3.0].map(mm),
            &doc,
        )
        .unwrap()
        .body;
        for (name, body, want, wall, faces) in [
            ("half", &half, 125.0 * PI + 4.0, vec![0, 0], 10),
            ("ring", &ring, 250.0 * PI + 4.0, vec![1], 8),
        ] {
            for (a, b) in [(body, &boss), (&boss, body)] {
                let label = format!("{name} turned {turn}");
                let got =
                    run(a, b, BooleanOp::Union, doc).unwrap_or_else(|e| panic!("{label}: {e:?}"));
                assert_eq!(on_net(&got), wall, "{label}");
                assert_eq!(got.faces().count(), faces, "{label}");
                let v = volume(&got).unwrap();
                assert!((v - want).abs() <= 1e-8 * want, "{label}: {v} want {want}");
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{label}: {:?}", found.list);
                scx_check::contract(&got, &mut cx, Contacts::Radial)
                    .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            }
        }
    }
}

/// `PF693`: a drum in two halves, each half's wall a net of its own, so the two walls meet
/// along two whole sides and run on into each other there. No proof answers that pair, the
/// pin's boundary-curve step does, and the union owes that step's proof where it can be seen,
/// though no section of the pair is left to carry it.
#[test]
fn walls_that_share_their_sides_are_united_and_owe_the_boundary_curve() {
    let doc = Document::default();
    for turn in [0.0_f64, 0.6131] {
        let (s, c) = fmath::sin_cos(turn);
        let drum = cyl([0.0; 3], Z, [-s, c, 0.0], 5.0, 10.0, doc);
        let half = |sign: f64| {
            let x = [sign * c, sign * s, 0.0];
            let o = [8.0 * sign * s, -8.0 * sign * c, -1.0];
            let block = made::block(&frame(o, Z, x), [8.0, 16.0, 12.0].map(mm), &doc)
                .unwrap()
                .body;
            curved(&run(&drum, &block, BooleanOp::Intersect, doc).unwrap())
        };
        let (p, q) = (half(1.0), half(-1.0));
        for (a, b) in [(&p, &q), (&q, &p)] {
            let got = run(a, b, BooleanOp::Union, doc).unwrap_or_else(|e| panic!("{turn}: {e:?}"));
            let v = volume(&got).unwrap();
            let want = 250.0 * PI;
            assert!((v - want).abs() <= 1e-8 * want, "{turn}: {v} want {want}");
            let owed: Vec<_> = scx_brep::op::sampled_warnings(&got)
                .iter()
                .map(|w| w.kind)
                .collect();
            let boundary = WarningKind::Sampled {
                owed: Owed::BoundaryCurve,
            };
            assert!(owed.contains(&boundary), "{turn}: {owed:?}");
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{turn}: {:?}", found.list);
        }
    }
}

/// The wall of `body` (its one cylinder, as a NURBS) pushed out by `d` at one point halfway
/// up, opposite its seam: its rims and its seam are where they were.
fn dented(body: &Brep, d: f64) -> Brep {
    let body = curved(body);
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    let dom = wall.domain();
    let wall = wall
        .insert_knot(ParamAxis::V, 0.5 * (dom.y_min() + dom.y_max()), 1)
        .unwrap();
    let net = wall.points();
    let rows = net.rows().len();
    let cols = net.points().len() / rows;
    let mut points = net.points().to_vec();
    let axis = {
        let (p, q) = (points[0], points[(rows / 2) * cols]);
        [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]
    };
    let p = &mut points[(rows / 2) * cols + 1];
    let (x, y) = (p[0] - axis[0], p[1] - axis[1]);
    let r = (x * x + y * y).sqrt();
    p[0] += d * x / r;
    p[1] += d * y / r;
    let wall = wall
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Two equal tubes crossing at right angles, their walls written as NURBS (PF907; the pin's
/// `crossed_lofted_tubes`, #1615): each is read as the cylinder it is, and the closed form
/// gives the ellipses, whichever of the two is a net. Against the closed forms of the
/// analytic pair: `16 r^3 / 3` in common.
#[test]
fn equal_tubes_written_as_nurbs_cross_in_ellipses() {
    let doc = Document::default();
    // A cylinder's u is an arc's length, so a radius other than 1 is not its angle.
    for r in [1.0, 10.0] {
        let h = 6.0 * r;
        let a = cyl([0.0, 0.0, -2.0 * r], Z, X, r, h, doc);
        let b = cyl([-4.0 * r, 0.0, 0.0], X, Z, r, h, doc);
        let (can, both) = (PI * r * r * h, 16.0 * r * r * r / 3.0);
        for (what, a, b) in [
            ("both", curved(&a), curved(&b)),
            ("the first", curved(&a), b.clone()),
            ("the second", a.clone(), curved(&b)),
            ("turned about", curved(&b), curved(&a)),
        ] {
            for (op, want) in [
                (BooleanOp::Union, 2.0 * can - both),
                (BooleanOp::Subtract, can - both),
                (BooleanOp::Intersect, both),
            ] {
                let body = run(&a, &b, op, doc).unwrap_or_else(|e| panic!("{what} {op:?}: {e:?}"));
                checked(&body);
                let v = volume(&body).unwrap();
                assert!(
                    (v - want).abs() <= 1e-6 * want,
                    "{what} {op:?}: {v} want {want}"
                );
            }
        }
    }
}

/// A wall is read as a cylinder only where the whole of it is proved within half the
/// resolution's zone of one: an equal tube whose wall is pushed out by a little more than
/// that at one point, so that a cylinder between still is, crosses in ellipses as before, and
/// each edge made on it records the wall's distance from the cylinder; pushed out further,
/// the pair is the general intersector's, as before, and it stops at the tangency.
#[test]
fn a_tube_is_read_as_a_cylinder_up_to_half_the_zone() {
    let doc = Document::default();
    let (r, h) = (1.0, 8.0);
    let a = cyl([0.0, 0.0, -2.0], Z, X, r, h, doc);
    let b = curved(&cyl([-4.0, 0.0, 0.0], X, Z, r, h, doc));
    let (can, both) = (PI * r * r * h, 16.0 * r * r * r / 3.0);
    let half = 0.5 * doc.resolution().zone().mm();
    for inside in [true, false] {
        let d = half * if inside { 1.2 } else { 1.5 };
        let a = dented(&a, d);
        for (a, b) in [(&a, &b), (&b, &a)] {
            match run(a, b, BooleanOp::Union, doc) {
                Ok(body) if inside => {
                    checked(&body);
                    let (v, want) = (volume(&body).unwrap(), 2.0 * can - both);
                    assert!((v - want).abs() <= 1e-6 * want, "{v} want {want}");
                    let worst = body
                        .edges()
                        .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()))
                        .fold(0.0, f64::max);
                    assert!(
                        worst > 0.25 * d && worst <= 2.0 * half,
                        "an edge records {worst} for a wall {d} out"
                    );
                }
                Err(e) if !inside => assert_eq!(e.name(), "ssi_pair", "{e:?}"),
                other => panic!("{d}: {other:?}"),
            }
        }
    }
}

/// `body` with its wall whose outward normal is `z` written as a NURBS, pushed out by `d`
/// at its middle: its rim is where it was.
fn bulged(body: &Brep, d: f64) -> Brep {
    let top = |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z > 0.5);
    let body = twin(body, top);
    let (id, wall) = body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), Arc::clone(n))),
            _ => None,
        })
        .unwrap();
    if d == 0.0 {
        return body;
    }
    let dom = wall.domain();
    let wall = wall
        .insert_knot(ParamAxis::U, 0.5 * (dom.x_min() + dom.x_max()), 1)
        .unwrap()
        .insert_knot(ParamAxis::V, 0.5 * (dom.y_min() + dom.y_max()), 1)
        .unwrap();
    let mut points = wall.points().points().to_vec();
    assert_eq!(points.len(), 9, "a bilinear wall cut once each way");
    points[4][2] += d;
    let wall = wall.with_points(Net::new(3, 3, points).unwrap()).unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A block's top written as a NURBS is read as the plane it is (PF907; the pin's
/// `sweep_wall_round_rounded_rectangle_rim`, #5037): a block sunk flush with it, whose top is
/// in the same plane and faces the same way, and one standing on it, whose foot is in the
/// plane and faces it. Either order, with the volumes in closed form.
#[test]
fn blocks_flush_with_a_flat_nurbs_top_are_built() {
    let doc = Document::default();
    let half = 0.5 * doc.resolution().zone().mm();
    let block = cuboid([0.0; 3], [4.0; 3], doc);
    let flush = cuboid([2.0, 1.0, 1.0], [6.0, 3.0, 4.0], doc);
    let on = cuboid([1.0, 1.0, 4.0], [3.0, 3.0, 6.0], doc);
    // A bulge is read while the plane nearest the wall stays within half the zone of it, so
    // up to the whole zone; a block standing on the bulge's top stops a little sooner.
    for (what, b, volumes, inside, outside) in [
        ("flush", &flush, [76.0, 52.0, 12.0], 1.98, 2.02),
        ("on", &on, [72.0, 64.0, 0.0], 1.3, 1.4),
    ] {
        for d in [0.0, inside * half] {
            let a = bulged(&block, d);
            for (op, want) in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
                .into_iter()
                .zip(volumes)
            {
                for (x, y) in [(&a, b), (b, &a)] {
                    let want = match op {
                        BooleanOp::Subtract if core::ptr::eq(x, b) => {
                            volume(b).unwrap() - volumes[2]
                        }
                        _ => want,
                    };
                    let body = match run(x, y, op, doc) {
                        Ok(body) => body,
                        // In common the two have the bulge alone, which is thinner than the
                        // resolution and says so.
                        Err(e) if want == 0.0 && d > 0.0 => {
                            assert_eq!(e.name(), "thinner_than_resolution", "{what} {d}: {e:?}");
                            continue;
                        }
                        Err(e) => panic!("{what} {d} {op:?}: {e:?}"),
                    };
                    if want == 0.0 {
                        assert_eq!(body.faces().count(), 0, "{what} {d} {op:?}");
                        continue;
                    }
                    checked(&body);
                    let v = volume(&body).unwrap();
                    assert!(
                        (v - want).abs() <= 1e-9 + 16.0 * d,
                        "{what} {d} {op:?}: {v} want {want}"
                    );
                }
            }
        }
        let a = bulged(&block, outside * half);
        for (x, y) in [(&a, b), (b, &a)] {
            let e = run(x, y, BooleanOp::Union, doc).map(|_| ()).unwrap_err();
            assert_eq!(e.name(), "ssi_pair", "{what}: {e:?}");
        }
    }
}

/// A quarter round, its wall written as NURBS, cut across by a block (PF907): the cylinder
/// its wall is read as runs on round, so the circle the block's foot cuts on it leaves the
/// wall at its rim, and what is past that is no part of the face.
#[test]
fn a_quarter_rounds_wall_ends_at_its_rim() {
    let doc = Document::default();
    let r = 5.0;
    let can = cyl([0.0, 0.0, 0.0], Z, X, r, 4.0, doc);
    let corner = cuboid([0.0, 0.0, -1.0], [9.0, 9.0, 5.0], doc);
    let a = curved(&run(&can, &corner, BooleanOp::Intersect, doc).unwrap());
    let b = cuboid([-7.0, -7.0, 1.0], [7.0, 7.0, 9.0], doc);
    let (whole, both) = (PI * r * r, 0.75 * PI * r * r);
    for (what, a, b, op, want) in [
        ("cut", &a, &b, BooleanOp::Subtract, whole - both),
        ("common", &a, &b, BooleanOp::Intersect, both),
        ("turned", &b, &a, BooleanOp::Intersect, both),
        ("joined", &b, &a, BooleanOp::Union, 1568.0 + whole - both),
        ("sunk", &b, &a, BooleanOp::Subtract, 1568.0 - both),
    ] {
        let body = run(a, b, op, doc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        checked(&body);
        let v = volume(&body).unwrap();
        assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} want {want}");
    }
}
