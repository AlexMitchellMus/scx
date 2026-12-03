// Written for solidcorex. Apache-2.0.
//! `fair_faces` (research 88 PT31) on a block whose top is a bumpy bicubic patch: the
//! fairness energy never rises and is the body's own, the edges and the other faces stay bit
//! for bit, and the volume is the closed form of the faired net (`∫∫ z dx dy` over a top
//! whose `x` and `y` are linear in its parameters). Each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_curve::{Curve, Curve2, Line2};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::sin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::fair::{FairOptions, fairness_energy};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surfacing::fair::{FairCause, Hold, fair_faces};
use scx_surfacing::{FeatureError, Stage};

const N: usize = 7;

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

/// Clamped uniform cubic knots for `N` points on `[0, 1]`.
fn knots() -> KnotVector {
    let inner = N - 3;
    let mut k = vec![0.0; 4];
    for i in 1..inner {
        k.push(i as f64 / inner as f64);
    }
    k.extend([1.0; 4]);
    KnotVector::new(3, k).unwrap()
}

/// The Greville abscissae: control points at `10 g` make `x`, `y` exactly `10 u`, `10 v`.
fn greville(kv: &KnotVector) -> Vec<f64> {
    let k = kv.knots();
    (0..N)
        .map(|i| k[i + 1..=i + 3].iter().sum::<f64>() / 3.0)
        .collect()
}

/// `∫ N_i` over the knots, `(t_{i+4} - t_i) / 4`.
fn basis_integrals(kv: &KnotVector) -> Vec<f64> {
    let k = kv.knots();
    (0..N).map(|i| (k[i + 4] - k[i]) / 4.0).collect()
}

/// The top of the 10 mm block: flat (`z = 10`) along its border, bumped and noisy inside.
fn bumpy_top() -> NurbsSurface<3> {
    let kv = knots();
    let g = greville(&kv);
    let mut pts = Vec::new();
    for i in 0..N {
        for j in 0..N {
            let border = i == 0 || j == 0 || i == N - 1 || j == N - 1;
            let z = if border {
                10.0
            } else {
                11.0 + 0.6 * sin((3 * i + 5 * j) as f64)
            };
            pts.push([10.0 * g[i], 10.0 * g[j], z]);
        }
    }
    NurbsSurface::new(kv.clone(), kv, Net::new(N, N, pts).unwrap(), None).unwrap()
}

/// The 10 x 10 x 10 block with its top the bumpy patch, and the top's id. The top's
/// pcurves are its edges' lines in the patch's uv, `(x / 10, y / 10)`: exact axis lines, as
/// a control-net edit reads a whole box.
fn block() -> (Brep, FaceId) {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::block(
        &frame,
        [Length::from_mm(10.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let top = m.faces.top;
    let mut draft = m.body.edit();
    let mut lines = Vec::new();
    for u in m.body.face(top).unwrap().uses() {
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = u.edge().shape()
        else {
            panic!("a block edge is a line");
        };
        let (o, d) = (l.origin(), l.direction());
        lines.push(
            Line2::new(
                Point2::new(o.x / 10.0, o.y / 10.0),
                Vec2::new(d.x / 10.0, d.y / 10.0),
            )
            .unwrap(),
        );
    }
    let rec = draft.face_mut(top).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(bumpy_top()));
    for (use_, line) in rec.loops[0].uses.iter_mut().zip(lines) {
        let UseGeom::Pcurve { curve, .. } = &mut use_.geom else {
            panic!("a block use has a pcurve");
        };
        *curve = Curve2::Line(line);
    }
    (draft.finish(&doc).unwrap().0, top)
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

/// The closed-form volume under the top: `100 Σ z_ij a_i a_j`, `a` the basis integrals.
fn closed_volume(top: &NurbsSurface<3>) -> f64 {
    let a = basis_integrals(top.knot_vector(scx_nurbs_surface::ParamAxis::U));
    let net = top.points();
    let mut v = 0.0;
    for i in 0..N {
        for j in 0..N {
            v += net.get(i, j).unwrap()[2] * a[i] * a[j];
        }
    }
    100.0 * v
}

#[test]
fn a_faired_top_lowers_its_energy_under_fixed_edges() {
    let (body, top) = block();
    let before = nurbs_of(&body, top);
    assert!((vol(&body) - closed_volume(&before)).abs() <= 1e-9 * vol(&body));
    for hold in [Hold::Boundary, Hold::Tangent] {
        let tol = 0.8;
        let opts = FairOptions::new(1.0, 10, hold, tol).unwrap();
        let out = with_cx(|cx| fair_faces(&body, &[top], &opts, cx)).unwrap();
        let faired = out.featured.body.body();
        let after = nurbs_of(faired, top);
        let r = &out.fairing;
        // The energy never rises and is the body's surface's own.
        let mut last = r.energy_before;
        for &e in &r.energy_trace {
            assert!(e <= last);
            last = e;
        }
        assert!(r.energy_after < r.energy_before);
        assert_eq!(r.energy_before, fairness_energy(&before).unwrap());
        assert_eq!(r.energy_after, fairness_energy(&after).unwrap());
        assert!(r.movement <= tol);
        // The held rows bit for bit, so the edges and the walls are the same.
        let keep = hold.layers();
        for i in 0..N {
            for j in 0..N {
                if i < keep || j < keep || i >= N - keep || j >= N - keep {
                    assert_eq!(before.points().get(i, j), after.points().get(i, j));
                }
            }
        }
        for (a, b) in body.edges().zip(faired.edges()) {
            assert_eq!(a.id(), b.id());
            assert_eq!(a.shape(), b.shape());
        }
        for f in body.faces().filter(|f| f.id() != top) {
            assert_eq!(f.surface(), faired.face(f.id()).unwrap().surface());
        }
        // The body's volume is the faired net's closed form.
        let v = vol(faired);
        assert!((v - closed_volume(&after)).abs() <= 1e-9 * v, "{v}");
        // Picking the face twice is picking it once.
        let twice = with_cx(|cx| fair_faces(&body, &[top, top], &opts, cx)).unwrap();
        assert_eq!(twice.fairing, out.fairing);
    }
}

#[test]
fn refusals_name_their_cause() {
    let (body, top) = block();
    let opts = FairOptions::default();
    let e = with_cx(|cx| fair_faces(&body, &[], &opts, cx)).unwrap_err();
    assert!(matches!(
        e,
        FeatureError::Op {
            cause: FairCause::NoFaces,
            ..
        }
    ));
    assert_eq!(e.step().stage, Stage::Params);
    // A planar wall has no net: unsupported, by the net's own cause.
    let wall = body.faces().find(|f| f.id() != top).unwrap().id();
    let e = with_cx(|cx| fair_faces(&body, &[top, wall], &opts, cx)).unwrap_err();
    assert!(
        matches!(&e, FeatureError::Op { cause: FairCause::Net { face, .. }, .. } if *face == wall)
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert!(
        std::error::Error::source(match &e {
            FeatureError::Op { cause, .. } => cause,
            _ => unreachable!(),
        })
        .is_some()
    );
}
