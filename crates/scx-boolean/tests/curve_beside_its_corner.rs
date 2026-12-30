// Written for solidcorex. Apache-2.0.
//! Issue 1088: a curved edge that starts at a corner on an edge of the other body, runs along that
//! edge and crosses it before it leaves, where another edge leaves the corner along the same edge.
//!
//! A fin stands on a plate, one side of its foot on the plate's edge. The next side is an arc that
//! leaves the corner between the two at 1e-3 to the edge, over the plate's rim by up to 5e-6, and
//! comes back over the edge 0.02 from the corner. A fitted line that touches the edge at its end
//! starts the same way. The arc has not left the edge there: read as a place of its own, the crossing
//! cut the plate's edge and the arc, and not the fin's side along the edge. Volumes are in closed
//! form.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The angle at which the arc leaves the edge.
const LEAN: f64 = 1e-3;

fn prism(outline: Vec<Segment>, z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let [z0, z1] = z.map(Length::from_mm);
    extrude(&region, &Frame::WORLD, Span::new(z0, z1), &doc)
        .unwrap()
        .body
}

/// The union of `a` and `b` is one solid, clean under the full check, of volume `want`: in either
/// order, as they are and as NURBS, in both proofs modes. `faces` counts its faces as they are, then
/// as NURBS.
fn joins(what: &str, [a, b]: [&Brep; 2], want: f64, faces: [usize; 2]) {
    let doc = Document::default();
    let twins = [a, b].map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (kind, p, q, faces) in [
            ("plate, fin", a, b, faces[0]),
            ("fin, plate", b, a, faces[0]),
            ("twins", &twins[0], &twins[1], faces[1]),
        ] {
            let what = format!("{what}, {kind}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(p, q, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Solid,
                "{what}: {report:?}"
            );
            assert_eq!(got.faces().count(), faces, "{what}");
            let accuracy = RelAccuracy::new(1e-11).unwrap();
            let mut budget = Budget::unlimited();
            let v = volume(&got, accuracy, &mut Scratch::new(), &mut budget, &stop).unwrap();
            // the arc's strip over the rim is 5e-6 by 0.02
            assert!(
                (v.value - want).abs() <= 1e-9 * want + v.error,
                "{what}: {v:?}, want {want}"
            );
        }
    }
}

/// The plate is a block, its edge the line `y = 0`. The fin's corner stands in the middle of it.
#[test]
fn an_arc_that_crosses_a_straight_edge_beside_its_corner_on_it_joins() {
    let at = Point2::new;
    let block = [at(-5.0, -5.0), at(5.0, -5.0), at(5.0, 0.0), at(-5.0, 0.0)];
    let block = (0..4)
        .map(|i| Segment::line(block[i], block[(i + 1) % 4]))
        .collect();
    let block = prism(block, [-1.0, 0.0]);
    let (radius, end) = (10.0_f64, 3.0);
    let (sin, cos) = LEAN.sin_cos();
    let centre = at(radius * sin, -radius * cos);
    let half = (radius * radius - (end - centre.x) * (end - centre.x)).sqrt();
    let (corner, far, low) = (at(0.0, 0.0), at(end, 0.0), at(end, centre.y + half));
    let fin = prism(
        vec![
            Segment::line(corner, far),
            Segment::line(far, low),
            Segment::arc(centre, low, corner, Sense::Forward),
        ],
        [0.0, 1.0],
    );
    // the triangle of the three corners, and between its long side and the arc the arc's sector less
    // the triangle about the centre
    let turn = LEAN + ((end - centre.x) / radius).asin();
    let segment = radius * radius * (turn - turn.sin()) / 2.0;
    let area = -end * low.y / 2.0 - segment;
    joins("block", [&block, &fin], 50.0 + area, [9; 2]);
}

/// The plate is a disc, its edge the rim, its seam before, at, beside and past the corner and the
/// crossing. The corner is at the angle 0, the crossing at 2e-3.
#[test]
fn an_arc_that_crosses_a_rim_beside_its_corner_on_it_joins_wherever_the_seam_is() {
    let at = Point2::new;
    let (rim, radius, sweep) = (10.0_f64, 5.0, 0.6_f64);
    let (sin, cos) = LEAN.sin_cos();
    let centre = at(rim - radius * cos, radius * sin);
    let corner = at(rim, 0.0);
    let near = at(
        centre.x + radius * sweep.cos(),
        centre.y + radius * sweep.sin(),
    );
    let beta = near.y.atan2(near.x);
    let far = at(rim * beta.cos(), rim * beta.sin());
    let fin = prism(
        vec![
            Segment::arc(at(0.0, 0.0), corner, far, Sense::Forward),
            Segment::line(far, near),
            Segment::arc(centre, near, corner, Sense::Reversed),
        ],
        [0.0, 1.0],
    );
    let across = centre.x * near.y - centre.y * (near.x - rim);
    let area = (rim * rim * beta - across - radius * radius * (sweep + LEAN)) / 2.0;
    let want = core::f64::consts::PI * rim * rim + area;
    for seam in [-0.5_f64, 0.0, 5e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 0.1, 3.0] {
        let x = Vec3::new(seam.cos(), seam.sin(), 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, x).unwrap();
        let (r, h) = (Length::from_mm(rim), Length::from_mm(1.0));
        let disc = cylinder(&frame, r, h, &Document::default()).unwrap().body;
        // the two walls on the rim's cylinder are one face, and as NURBS two
        joins(&format!("seam at {seam}"), [&disc, &fin], want, [6, 7]);
    }
}
