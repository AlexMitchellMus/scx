// Written for solidcorex. Apache-2.0.
//! A post whose upright edges are cubics that are its corners' lines as far as the post goes, and turn
//! away above its top (PF11936), as a trim fitted to its own run does. Its top moved up meets such a
//! curve where it has left both walls: the corner is where the three faces meet, not there.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{Motion, move_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The post 6 x 4 x 10 on the origin and its top. The first `turned` of its uprights run on 10 past
/// both ends of the post, and go off by `by` from there on; `held` is what they record, if anything.
fn post(turned: usize, by: Vec3, held: Option<f64>) -> (Brep, FaceId) {
    let made = block(
        &Frame::WORLD,
        [mm(6.0), mm(4.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let mut d = made.edit();
    let mut left = turned;
    for e in made.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a block's edge is a line");
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        if (p.z - q.z).abs() < 1.0 || left == 0 {
            continue;
        }
        left -= 1;
        // knots at the ends of the post and halfway up it and past it
        let knots = [
            -10.0_f64, -10.0, -10.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 20.0, 20.0, 20.0,
        ];
        let way = (q - p) * 0.1;
        let points = (0..9)
            .map(|i| {
                let at = p + way * ((knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0);
                let past = knots[i] >= 10.0 || knots[i + 4] <= 0.0;
                (if past { at + by } else { at }).to_array()
            })
            .collect();
        let along = |t: &f64| interval.min() + t * 0.1 * (interval.max() - interval.min());
        let knots = knots.iter().map(along).collect();
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let geom = d.edge_mut(e.id()).unwrap();
        geom.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(c)),
            interval: *interval,
        };
        geom.accuracy = held.map(|h| {
            Arc::new(Recorded {
                acc: Accuracy::new(mm(h)).unwrap(),
                basis: Basis::Measured,
            })
        });
    }
    let body = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let top = body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let f = p.frame();
                f.z().as_vec().z.abs() > 0.5 && (f.origin().z - 10.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    (body, top)
}

/// The top moved by 2 and by -2: a block 6 x 4 as high as that, Full clean.
fn moves(turned: usize, by: Vec3, held: Option<f64>) {
    let (body, top) = post(turned, by, held);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [2.0, -2.0] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let what = format!("{turned} turned, {held:?} held, by {d}, {proofs:?}");
            let made = move_faces(&body, &[top], Motion::Translate(Vec3::Z * d), &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let full = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                full.list.is_empty() && full.undecided.is_empty(),
                "{what}: {:?} open {:?}",
                full.list,
                full.undecided
            );
            let v = scx_mass::volume(
                &made,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((v - 24.0 * (10.0 + d)).abs() <= 1e-8, "{what}: {v}");
        }
    }
}

#[test]
fn a_top_moved_past_where_a_trim_was_fitted_meets_the_walls() {
    for turned in [1, 4] {
        moves(turned, Vec3::new(0.3, 0.2, 0.0), Some(1e-7));
    }
}

#[test]
fn so_does_one_whose_trim_records_nothing() {
    for turned in [1, 4] {
        moves(turned, Vec3::new(0.3, 0.2, 0.0), None);
    }
}

/// Uprights that drift off by less than the resolution above the post: the new corners are where the
/// walls and the top meet, not on the drifting curves, and the uprights run on along the walls.
#[test]
fn a_trim_that_drifts_past_its_run_is_not_followed() {
    let (body, top) = post(4, Vec3::new(6e-6, 5e-6, 0.0), None);
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = move_faces(&body, &[top], Motion::Translate(Vec3::Z * 8.0), &mut cx)
            .unwrap()
            .body;
        let off = |p: Point3| (p.x.min(6.0 - p.x).abs()).max(p.y.min(4.0 - p.y).abs());
        for e in made.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("an edge has a curve");
            };
            let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
            if (p.z - q.z).abs() < 1.0 {
                continue;
            }
            for i in 0..=20 {
                let t = f64::from(i) / 20.0;
                let at = curve.point(interval.min() + t * (interval.max() - interval.min()));
                assert!(off(at) <= 1e-6, "{proofs:?}: {at:?}");
            }
        }
    }
}
