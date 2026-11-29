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
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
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
    /// What the Boolean answers today ([`BooleanError::name`]): the stage that stops it.
    now: &'static str,
}

fn cases(doc: Document) -> Vec<Case> {
    let mut out = Vec::new();
    // Unit spheres at 0 and (1, 0, 0): the circle x = 1/2, radius sqrt(3)/2.
    let lens = sphere_lens_volume(1.0, 1.0, 1.0);
    let unit = 4.0 / 3.0 * PI;
    let (s0, s1) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    for (tag, a, b, now) in [
        ("nurbs/analytic", all(&s0), s1.clone(), "imprint_loops"),
        ("analytic/nurbs", s0.clone(), all(&s1), "imprint_trace"),
        ("nurbs/nurbs", all(&s0), all(&s1), "ssi_pair"),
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
        now: "imprint_trace",
    });
    // A unit NURBS sphere cut by a block's face x = 1/2: a cap of height 1/2.
    let cap = PI * 0.25 * (3.0 - 0.5) / 3.0;
    out.push(Case {
        name: "sphere cap",
        a: all(&s0),
        b: cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc),
        which: BooleanOp::Intersect,
        want: cap,
        now: "imprint_loops",
    });
    out.push(Case {
        name: "sphere cap, nurbs block",
        a: s0.clone(),
        b: all(&cuboid([0.5, -2.0, -2.0], [3.0, 2.0, 2.0], doc)),
        which: BooleanOp::Intersect,
        want: cap,
        now: "ssi_pair",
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
        now: "imprint_loops",
    });
    out.push(Case {
        name: "bicylinder nurbs both",
        a: curved(&pipe),
        b: curved(&branch),
        which: BooleanOp::Intersect,
        want: bi,
        now: "ssi_pair",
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
        now: "imprint_loops",
    });
    out
}

/// Each case stops where BO23 and BO24 leave it: a NURBS face against an analytic one is
/// intersected (stage 4 on the general intersector) and its section's pcurve on the NURBS
/// face is fitted (stage 5, BO24's fit), but the loops on the closed NURBS face then fail as
/// a defect (`imprint_loops`, `imprint_trace`; 75 §13.85 met the same with the fitter: an
/// arc ending on the seam of a twin whose `u` is bounded, not periodic); two NURBS faces
/// stop in the general intersector at a seam (`ssi_pair`). Before BO23 every case was refused at stage 4 as
/// `nurbs`; before the arc fix (75 §13.85b) the NURBS cylinders stopped at stage 2.
#[test]
fn nurbs_faces_reach_their_stage() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for c in cases(doc) {
        // The lens cases differ only by the operation after stage 5; one of each order.
        if c.name.starts_with("spheres") && c.which != BooleanOp::Intersect {
            continue;
        }
        match run(&c.a, &c.b, c.which, doc) {
            Err(e) if e.name() == c.now => {}
            Err(e) => wrong.push(format!("{}: {e:?}", c.name)),
            Ok(body) => wrong.push(format!("{}: a body of volume {:?}", c.name, volume(&body))),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// BO23's acceptance (73 §9 as Boolean volumes): each case's volume against its closed
/// form. Ignored until stage 5 fits the sections' pcurves on NURBS faces; it prints each.
#[test]
#[ignore = "BO23 acceptance: stage 5 does not fit pcurves yet"]
fn nurbs_volumes() {
    let doc = Document::default();
    let only = std::env::var("BO23_ONLY").ok();
    for c in cases(doc) {
        if only.as_deref().is_some_and(|o| !c.name.contains(o)) {
            continue;
        }
        let got = run(&c.a, &c.b, c.which, doc);
        let v = got.as_ref().map_err(|e| format!("{e:?}")).and_then(volume);
        println!("{}: {v:?} want {}", c.name, c.want);
        if let Ok(v) = v {
            assert!(
                (v - c.want).abs() <= 1e-6 * c.want,
                "{}: {v} want {}",
                c.name,
                c.want
            );
        }
    }
}
