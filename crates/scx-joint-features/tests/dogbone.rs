// Written for solidcorex. Apache-2.0.
//! [`dogbone`] judged against closed-form volumes. The part is a 40 x 30 x 20 block with a
//! 20 x 10 pocket 5 deep cut from its top. Each corner relief is a cylinder from the floor
//! up through the open top. Across the corner, the material it takes is the part of its
//! circle outside the pocket's quadrant:
//! - Normal (centre a radius along the bisector): `r^2 (pi/2 - 1)`.
//! - Minimal (`gap` further): two segments at `d = (r + gap) / sqrt 2` from the centre.
//! - T-bone (centred on a wall): half the circle.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::outward_plane;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_features::{Canonical, FeatureError, Stage};
use scx_joint_features::{Dogbone, DogboneCause, DogboneError, DogboneSkip, Side, Style, dogbone};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

type Out = Result<scx_features::Featured<DogboneSkip>, DogboneError>;

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

const SLAB: f64 = 40.0 * 30.0 * 20.0;
const POCKET: f64 = 20.0 * 10.0 * 5.0;
const DEPTH: f64 = 5.0;

/// The block with the pocket [10, 30] x [10, 20] x [15, 20].
fn pocketed() -> Brep {
    let doc = Document::default();
    let slab = block(
        &frame([0.0; 3]),
        [40.0, 30.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let tool = block(
        &frame([10.0, 10.0, 15.0]),
        [20.0, 10.0, 10.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The pocket's floor: outward +z at z = 15.
fn floor(b: &Brep) -> FaceId {
    b.faces()
        .map(scx_brep::Face::id)
        .find(|&f| {
            let p = outward_plane(b, f).unwrap();
            p.outward.z > 0.5 && (p.point.z - 15.0).abs() < 1e-9
        })
        .unwrap()
}

/// The vertical edges whose ends lie in `xs` x `ys`, between `z0` and `z1`.
fn vertical(b: &Brep, xs: [f64; 2], ys: [f64; 2], z: [f64; 2]) -> Vec<EdgeId> {
    let on = |v: f64, set: [f64; 2]| set.iter().any(|s| (v - s).abs() < 1e-9);
    b.edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x - q.x).abs() < 1e-9
                && (p.y - q.y).abs() < 1e-9
                && on(p.x, xs)
                && on(p.y, ys)
                && on(p.z.min(q.z), [z[0]; 2])
                && on(p.z.max(q.z), [z[1]; 2])
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn params(edges: Vec<EdgeId>, faces: Vec<FaceId>, r: f64, style: Style) -> Dogbone {
    Dogbone {
        edges,
        faces,
        radius: r,
        style,
        max_angle: PI / 2.0,
        along: None,
    }
}

/// The dogbone run twice: the same result, the input unchanged.
fn twice(body: &Brep, p: &Dogbone) -> Out {
    let before = body.clone();
    let a = run(|cx| dogbone(body, p, cx));
    let b = run(|cx| dogbone(body, p, cx));
    assert!(body.same_content(&before), "input unchanged");
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(a.body.body().same_content(b.body.body()), "same twice");
            assert_eq!(a.changes, b.changes);
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

fn relieved(p: &Dogbone, b: &Brep) -> f64 {
    volume(twice(b, p).unwrap().body.body())
}

fn segments(r: f64, d: f64) -> f64 {
    2.0 * (r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt())
}

#[test]
fn normal_relief_from_the_floor() {
    let b = pocketed();
    near(volume(&b), SLAB - POCKET, "pocket");
    let r = 1.5;
    let got = relieved(&params(vec![], vec![floor(&b)], r, Style::Normal), &b);
    near(
        got,
        SLAB - POCKET - 4.0 * DEPTH * r * r * (PI / 2.0 - 1.0),
        "normal",
    );
}

#[test]
fn normal_relief_from_the_edges() {
    let b = pocketed();
    let edges = vertical(&b, [10.0, 30.0], [10.0, 20.0], [15.0, 20.0]);
    assert_eq!(edges.len(), 4);
    let r = 1.5;
    let got = relieved(&params(edges, vec![], r, Style::Normal), &b);
    near(
        got,
        SLAB - POCKET - 4.0 * DEPTH * r * r * (PI / 2.0 - 1.0),
        "normal",
    );
}

#[test]
fn minimal_relief() {
    let b = pocketed();
    let (r, gap) = (1.5, 0.3);
    let style = Style::Minimal { gap };
    let got = relieved(&params(vec![], vec![floor(&b)], r, style), &b);
    let d = (r + gap) / 2.0_f64.sqrt();
    near(got, SLAB - POCKET - 4.0 * DEPTH * segments(r, d), "minimal");
}

#[test]
fn t_bone_relief() {
    let b = pocketed();
    let r = 1.5;
    for side in [Side::Longer, Side::Shorter] {
        let style = Style::TBone { side };
        let got = relieved(&params(vec![], vec![floor(&b)], r, style), &b);
        near(
            got,
            SLAB - POCKET - 4.0 * DEPTH * PI * r * r / 2.0,
            "t-bone",
        );
    }
}

#[test]
fn convex_edges_relieve_nothing() {
    let b = pocketed();
    let edges = vertical(&b, [0.0, 40.0], [0.0, 30.0], [0.0, 20.0]);
    assert_eq!(edges.len(), 4);
    let err = twice(&b, &params(edges, vec![], 1.0, Style::Normal)).unwrap_err();
    match err {
        FeatureError::Op {
            cause: DogboneCause::NoRelief(skips),
            ..
        } => assert_eq!(skips.len(), 4),
        e => panic!("{e}"),
    }
}

fn refused(p: &Dogbone, want: &str) {
    let b = pocketed();
    let err = twice(&b, p).unwrap_err();
    let FeatureError::Op { step, cause } = &err else {
        panic!("{err}");
    };
    assert_eq!(step.stage, Stage::Params, "{err}");
    assert_eq!(scx_features::Caused::name(cause), want, "{err}");
    assert_eq!(scx_features::Caused::kind(cause), ErrorKind::Refused);
}

#[test]
fn bad_parameters_are_refused() {
    let b = pocketed();
    let f = floor(&b);
    refused(&params(vec![], vec![f], 0.0, Style::Normal), "radius");
    refused(&params(vec![], vec![f], f64::NAN, Style::Normal), "radius");
    refused(
        &params(vec![], vec![f], 1.0, Style::Minimal { gap: -1.0 }),
        "gap",
    );
    let mut wide = params(vec![], vec![f], 1.0, Style::Normal);
    wide.max_angle = 4.0;
    refused(&wide, "max_angle");
    refused(
        &params(vec![EdgeId::from_raw(100_000)], vec![], 1.0, Style::Normal),
        "no_edge",
    );
    refused(
        &params(vec![], vec![FaceId::from_raw(100_000)], 1.0, Style::Normal),
        "no_face",
    );
}

#[test]
fn parameters_are_canonical() {
    let b = pocketed();
    let p = Dogbone {
        along: Some(Vec3::new(0.0, 0.0, 1.0)),
        ..params(
            vec![],
            vec![floor(&b)],
            1.0,
            Style::TBone {
                side: Side::Shorter,
            },
        )
    };
    let c = Canonical::of(&p).unwrap();
    assert_eq!(Canonical::decode::<Dogbone>(c.bytes()).unwrap(), p);
}
