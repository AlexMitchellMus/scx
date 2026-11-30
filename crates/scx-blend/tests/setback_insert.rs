// Written for solidcorex. Apache-2.0.
//! The Setback's fill in the body (row `BL14d`'s truth). On the block `[0, 10]³` at the
//! corner `(10, 10, 10)`, with rounds `rᵢ` set back `sᵢ` along their edges, the blended body
//! is a solid that passes the check, the fill's sides are proved, and a second run is bit
//! equal. Its volume is bounded in closed form: each round takes its corner section
//! `rᵢ² (1 − π/4)` off its straight run `10 − sᵢ`, those runs are disjoint and outside the
//! setback box `Π [10 − sᵢ, 10]`, and inside the box the fill takes some of the block's
//! corner and leaves some, so
//!
//! `1000 − Σ rᵢ² (1 − π/4)(10 − sᵢ) − Π sᵢ < V < 1000 − Σ rᵢ² (1 − π/4)(10 − sᵢ)`.
//!
//! The fill itself has no closed form, so nothing tighter is claimed (research 80 R16).
//! What the fill does not take stays refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerEvent, FillError, InsertError, SetBack, SetbackWhy,
    Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Rho, Section};
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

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

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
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

/// Blends the corner with radii `r` along x, y and z under `opts`, and checks it against
/// the bounds above for setbacks `s`; twice, bit equal.
fn filled(r: [f64; 3], s: [f64; 3], opts: &BlendOptions) {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = if r[0] == r[1] && r[1] == r[2] {
        vec![ask(vec![x, y, z], r[0])]
    } else {
        vec![ask(vec![x], r[0]), ask(vec![y], r[1]), ask(vec![z], r[2])]
    };
    let a = run(&body, &asks, opts).unwrap();
    let out = &a.done.body;
    sound(out);
    // the block's six faces, the three rounds and the fill's six faces
    assert_eq!(out.faces().len(), 15, "{r:?}");
    assert_eq!(a.made.len(), 3);
    let [fill] = a.fills.as_slice() else {
        panic!("{:?}", a.fills);
    };
    assert_eq!(fill.faces().len(), 6);
    for f in fill.faces() {
        assert!(out.face(*f).is_some());
    }
    assert_eq!(fill.sides().len(), 6);
    for b in fill.sides() {
        match b {
            SpanBound::Bounded(l) => assert!(l.mm() < 1e-9, "{r:?}: {b:?}"),
            SpanBound::Unbounded => panic!("{r:?}: unbounded"),
        }
    }
    let straight: f64 = r
        .iter()
        .zip(s)
        .map(|(r, s)| r * r * (1.0 - FRAC_PI_4) * (10.0 - s))
        .sum();
    let upper = 1000.0 - straight;
    let lower = upper - s[0] * s[1] * s[2];
    let v = vol(out);
    assert!(lower < v && v < upper, "{r:?}: {lower} < {v} < {upper}");
    let b = run(&body, &asks, opts).unwrap();
    assert_eq!(
        scx_record::encode(out).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
    assert_eq!(a.fills, b.fills);
}

#[test]
fn unequal_rounds_at_a_block_corner_are_filled() {
    // the least along an edge is the larger of its neighbours' radii, the default
    // max(1.5 r, least + r/4) (corner.rs reads them off by hand)
    filled([1.0, 2.0, 3.0], [3.25, 3.5, 4.5], &BlendOptions::default());
    filled(
        [1.0, 1.5, 2.0],
        [2.25, 2.375, 3.0],
        &BlendOptions::default(),
    );
}

#[test]
fn an_asked_setback_on_equal_rounds_is_filled() {
    let body = block();
    let [x, _, _] = corner_edges(&body);
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.0),
        }],
        ..BlendOptions::default()
    };
    filled([1.0; 3], [2.0, 1.5, 1.5], &opts);
}

#[test]
fn what_the_fill_does_not_take_stays_refused_by_name() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    // a conic round's section is no circle: the vertex blend's later row
    let conic = BlendAsk {
        edges: vec![x, y, z],
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(Rho::new(0.5).unwrap()),
    };
    let err = run(&body, &[conic], &BlendOptions::default()).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::ViaSetback {
                event: CornerEvent::Ball,
                why: SetbackWhy::Section,
                ..
            }
        ),
        "{err:?}"
    );
    assert_eq!(err.row(), Some("BL14f"));
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    // two unequal rounds turning at a sharp edge: the hole has a side no round makes
    let turn = [ask(vec![x], 1.0), ask(vec![y], 2.0)];
    let err = run(&body, &turn, &BlendOptions::default()).unwrap_err();
    assert!(matches!(err, InsertError::ViaSetback { .. }), "{err:?}");
    assert_eq!(err.row(), Some("BL14f"));
    // a setback asked under the least is the caller's to fix
    let short = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.5),
        }],
        ..BlendOptions::default()
    };
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let err = run(&body, &asks, &short).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::Fill {
                cause: FillError::Hole(_),
                ..
            }
        ),
        "{err:?}"
    );
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.row(), None);
}
