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
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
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
/// one side, and flares outwards from it. Every operation both ways round against the closed
/// forms, with the frustum's seam inside the stretch, in place. The seam outside the stretch,
/// and the bodies turned, are asked with one operation each: where the rim lies is found before
/// the operation is read.
#[test]
fn a_rim_lying_on_part_of_a_nurbs_wall() {
    use BooleanOp::{Intersect, Subtract, Union};
    let doc = Document::default();
    let (r, flat) = (2.0_f64, 0.5_f64);
    let segment = r * r * fmath::acos(flat / r) - flat * (r * r - flat * flat).sqrt();
    let frustum = PI * 23.25;
    let shared = 2.0 * segment;
    let both = 4.0 * segment + frustum - shared;
    // the rod and the frustum, its seam `seam` from `x`
    let bodies = |o: [f64; 3], z: [f64; 3], x: [f64; 3], seam: f64| {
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
        let rod = run(&cyl(o, z, x, r, 4.0, doc), &slab, Subtract, doc).unwrap();
        let x = at.x().as_vec() * fmath::cos(seam) + at.y().as_vec() * fmath::sin(seam);
        let base = frame(on([0.0, 0.0, 2.0]), z, [x.x, x.y, x.z]);
        let flared = made::cone(&base, [mm(r), mm(3.5)], mm(3.0), &doc)
            .unwrap()
            .body;
        (curved(&rod), flared)
    };
    let on_the_wall = bodies([0.0; 3], Z, X, 1.1);
    let off_it = bodies([0.0; 3], Z, X, -1.3);
    let turned = bodies([3.0, -1.0, 2.0], [2.0, -1.0, 2.0], [1.0, 2.0, 0.0], 1.1);
    let mut wrong = Vec::new();
    for (name, (rod, flared), op, swap, want) in [
        ("seam on the wall", &on_the_wall, Intersect, false, shared),
        ("seam on the wall", &on_the_wall, Intersect, true, shared),
        ("seam on the wall", &on_the_wall, Union, false, both),
        ("seam on the wall", &on_the_wall, Union, true, both),
        (
            "seam on the wall",
            &on_the_wall,
            Subtract,
            false,
            4.0 * segment - shared,
        ),
        (
            "seam on the wall",
            &on_the_wall,
            Subtract,
            true,
            frustum - shared,
        ),
        ("seam off it", &off_it, Subtract, true, frustum - shared),
        ("turned", &turned, Subtract, true, frustum - shared),
    ] {
        let (a, b) = if swap { (flared, rod) } else { (rod, flared) };
        let got = run(a, b, op, doc)
            .map_err(|e| format!("{e:?}"))
            .and_then(|body| volume(&body));
        if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want) {
            wrong.push(format!(
                "{name}, {op:?}, swapped {swap}: {got:?} want {want}"
            ));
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
                scx_check::contract(&got, &mut cx, scx_check::Contacts::Radial)
                    .unwrap_or_else(|e| panic!("{label}: {e:?}"));
            }
        }
    }
}

/// Two bodies whose curved NURBS walls coincide over part of each (88 `PF694`): pieces of
/// coaxial rods of radius 2, each wall on its own net. What they share is bounded by both walls'
/// own edges. Same normals: two segments of the rod. Opposite: the second body stands outside
/// the rod and its hollow wall lies against the first. Walls of more than half the way round
/// that face each other share two regions. Every operation against the closed forms, the
/// contract and the full check; one case turned and one mirrored. The two unions of the hollow
/// body within the height stop at the contract: the full check takes about ten seconds on each.
#[test]
fn curved_walls_that_coincide_over_part_of_each() {
    let doc = Document::default();
    let r = 2.0_f64;
    let dir = |t: f64| [fmath::cos(t), fmath::sin(t), 0.0];
    // the segment of the rod past `d` in the direction `t`, from `z` up by `h`
    let piece = |d: f64, t: f64, z: f64, h: f64| {
        let c = dir(t);
        let rod = cyl([0.0, 0.0, z], Z, dir(t + 2.7), r, h, doc);
        let o = [d * c[0] + 4.0 * c[1], d * c[1] - 4.0 * c[0], z - 1.0];
        let slab = made::block(&frame(o, Z, c), [8.0, 8.0, h + 2.0].map(mm), &doc)
            .unwrap()
            .body;
        curved(&run(&rod, &slab, BooleanOp::Intersect, doc).unwrap())
    };
    // the block past `d` in the direction `t` outside the rod, its sides `w` each way
    let hollow = |d: f64, w: f64, t: f64, z: f64, h: f64| {
        let c = dir(t);
        let rod = cyl([0.0, 0.0, z - 1.0], Z, dir(t + 2.2), r, h + 2.0, doc);
        let o = [d * c[0] + w * c[1], d * c[1] - w * c[0], z];
        let block = made::block(&frame(o, Z, c), [3.0, 2.0 * w, h].map(mm), &doc)
            .unwrap()
            .body;
        curved(&run(&block, &rod, BooleanOp::Subtract, doc).unwrap())
    };
    // twice the area under the circle from the middle to `x`
    let strip = |x: f64| x * (r * r - x * x).sqrt() + r * r * fmath::asin(x / r);
    let segment = |d: f64| 0.5 * PI * r * r - strip(d);
    // what two segments turned by `turn` have in common: the arc's own, less or plus the
    // triangle to where the chords cross on the bisector
    let wedge = |d: f64, turn: f64| {
        let half = fmath::acos(d / r) - 0.5 * turn;
        let p = d / fmath::cos(0.5 * turn);
        r * r * half - p * r * fmath::sin(half)
    };
    let turned = Affine::translation(Vec3::new(3.0, -4.0, 5.0))
        * Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mirrored =
        Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mut wrong = Vec::new();
    for (name, map, d, w, turn, z, h) in [
        (
            "part of each",
            None,
            1.2_f64,
            1.1_f64,
            0.5_f64,
            1.3_f64,
            4.0_f64,
        ),
        ("within the height", None, 1.2, 1.1, 0.5, 1.0, 2.0),
        ("two regions", None, -0.5, 2.5, PI, 1.0, 2.0),
        ("turned", Some(&turned), 1.2, 1.1, 0.5, 1.3, 4.0),
        ("mirrored", Some(&mirrored), 1.2, 1.1, 0.5, 1.3, 4.0),
    ] {
        let shared_h = h.min(4.0 - z);
        let common = if d < 0.0 {
            2.0 * strip(-d)
        } else {
            wedge(d, turn)
        };
        let outside = if w > r {
            6.0 * w - segment(d)
        } else {
            2.0 * w * (3.0 + d) - strip(w)
        };
        let placed = |b: Brep| {
            map.map_or_else(
                || b.clone(),
                |m| {
                    let mut d = b.edit();
                    d.transform(m, &doc).unwrap();
                    d.finish(&doc).unwrap().0
                },
            )
        };
        let a = placed(piece(d, 0.3, 0.0, 4.0));
        for same in [true, false] {
            let b = placed(if same {
                piece(d, 0.3 + turn, z, h)
            } else {
                hollow(d, w, 0.3 + turn, z, h)
            });
            let va = 4.0 * segment(d);
            let vb = h * if same { segment(d) } else { outside };
            let both = if same { shared_h * common } else { 0.0 };
            for (v, x) in [(va, &a), (vb, &b)] {
                let got = volume(x).unwrap();
                assert!((got - v).abs() <= 1e-6 * v, "{name} {same}: {got} want {v}");
            }
            for (op, swap, want) in [
                (BooleanOp::Intersect, false, both),
                (BooleanOp::Intersect, true, both),
                (BooleanOp::Union, false, va + vb - both),
                (BooleanOp::Union, true, va + vb - both),
                (BooleanOp::Subtract, false, va - both),
                (BooleanOp::Subtract, true, vb - both),
            ] {
                let (p, q) = if swap { (&b, &a) } else { (&a, &b) };
                let got = run(p, q, op, doc)
                    .map_err(|e| format!("{e:?}"))
                    .and_then(|x| {
                        // nothing to check, and nothing that could owe
                        if x.faces().next().is_none() {
                            return Ok(0.0);
                        }
                        let (settings, stop) = (Settings::new(), Stop::new());
                        let mut scratch = Scratch::new();
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let owed = scx_brep::op::sampled_warnings(&x);
                        let region = WarningKind::Sampled {
                            owed: Owed::CoincidentPatches,
                        };
                        if !owed.iter().any(|w| w.kind == region) {
                            return Err(format!("owes {owed:?}"));
                        }
                        scx_check::contract(&x, &mut cx, scx_check::Contacts::Refused)
                            .map_err(|e| format!("contract: {e:?}"))?;
                        if name == "within the height" && !same && op == BooleanOp::Union {
                            return volume(&x);
                        }
                        let found = scx_check::check(&x, &mut cx, scx_check::Scope::Full)
                            .map_err(|e| format!("check: {e:?}"))?;
                        if !found.list.is_empty() {
                            return Err(format!("check: {:?}", found.list));
                        }
                        volume(&x)
                    });
                if !matches!(got, Ok(v) if (v - want).abs() <= 1e-6 * want.max(1.0)) {
                    wrong.push(format!(
                        "{name}, same {same}, {op:?}, swapped {swap}: {got:?} want {want}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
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
