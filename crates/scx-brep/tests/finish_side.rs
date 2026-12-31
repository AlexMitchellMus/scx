// Written for solidcorex. Apache-2.0.
//! Which side of a closed shell is outside, for a solid far from the origin with a lip thinner
//! than a billionth of its distance: the wall under the lip is a plane with the lip's metal in
//! front of it and the rest of the solid behind, and so no plane the solid lies to one side of.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::{Document, Draft, FaceId, FinishCause, ShellId};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::bowed_prism;

const SIZES: [f64; 7] = [1e-5, 5e-5, 5e-4, 9.9e-4, 1e-3, 1.01e-3, 0.2];

/// An upright prism 1 high and 10 deep, its walls spline faces but for the one under a lip `w`
/// thick that hangs over a notch at the end of `x`; moved by `far`, all its weights `weight`.
fn lipped(w: f64, far: Vec3, weight: Option<f64>, doc: Document) -> (Draft, [ShellId; 2]) {
    let outline = [
        [1.0, 0.0],
        [2.0, 0.0],
        [2.0, w],
        [-8.0, w],
        [-8.0, -10.0],
        [2.0, -10.0],
        [2.0, -2.0],
        [1.0, -2.0],
    ]
    .map(|[x, y]| [x + far.x, y + far.y]);
    let mut d = bowed_prism(&outline, 1.0, (0.0, [0.0, 1.0]), &doc).unwrap();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for &id in &faces {
        let rec = d.face_mut(id).unwrap();
        let Surface::Nurbs(net) = &rec.surface else {
            continue;
        };
        if let Some(weight) = weight {
            let [u, v] = [ParamAxis::U, ParamAxis::V]
                .map(|a| KnotVector::new(net.degree(a), net.knots(a).to_vec()).unwrap());
            let weights = Net::new(2, 5, vec![weight; 10]).unwrap();
            let net = NurbsSurface::new(u, v, net.points().clone(), Some(weights)).unwrap();
            rec.surface = Surface::Nurbs(Arc::new(net));
        }
    }
    let under = Point3::new(1.0 + far.x, far.y, 0.0);
    let frame = Frame::new(under, -Vec3::Y, Vec3::X).unwrap();
    let first = d.face_mut(faces[0]).unwrap();
    first.surface = Surface::Plane(Plane::new(frame));
    let sides = first.sides;
    d.transform(&Affine::translation(Vec3::new(0.0, 0.0, far.z)), &doc)
        .unwrap();
    (d, sides)
}

fn swapped(mut d: Draft) -> Draft {
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for id in faces {
        d.face_mut(id).unwrap().sides.reverse();
    }
    d
}

#[test]
fn a_thin_lip_far_out_does_not_turn_the_solid_inside_out() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for y in [0.0, 1e5, 1e6, -1e6, 1e7] {
        for w in SIZES {
            for far in [Vec3::new(0.0, y, 0.0), Vec3::new(y, y, y)] {
                for turn in [0.0, 0.6, std::f64::consts::PI, -2.0] {
                    for weight in [None, Some(2.0)] {
                        let (mut d, sides) = lipped(w, far, weight, doc);
                        let turn_z = Affine::rotation(Point3::ORIGIN, Vec3::Z, turn).unwrap();
                        d.transform(&turn_z, &doc).unwrap();
                        let what = format!("{far:?} w {w} turn {turn} weights {weight:?}");
                        let told = d.shells_enclose(&sides);
                        if told != [Some(false), Some(true)] {
                            wrong.push(format!("{what}: {told:?}"));
                        }
                        let back = swapped(d.clone());
                        let told = back.shells_enclose(&sides);
                        if told != [Some(true), Some(false)] {
                            wrong.push(format!("{what}, sides swapped: {told:?}"));
                        }
                        match d.finish_checking_all(&doc) {
                            Ok(_) => {}
                            Err(e) => wrong.push(format!("{what}: refused, {:?}", e.cause)),
                        }
                        match back.finish_checking_all(&doc) {
                            Err(e) if matches!(e.cause, FinishCause::Orientation(_)) => {}
                            Err(e) => wrong.push(format!("{what}, swapped: {:?}", e.cause)),
                            Ok(_) => wrong.push(format!("{what}, sides swapped: accepted")),
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong[..wrong.len().min(60)].join("\n")
    );
}
