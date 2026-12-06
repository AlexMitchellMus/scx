// Written for solidcorex. Apache-2.0.
//! A plain sweep round an arc piece whose profile arc lies on a circle that crosses the
//! piece's axis outside the arc (a spindle torus's circle; the pin's #22569 `cusp_block` cut
//! 3, row PF1604): the arc's wall is the exact revolution of the arc, no torus. Judged by
//! Pappus (the section square to the path: the volume is the turn times the section's first
//! moment about the axis), the full check, and the wall's surface.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_6};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The path's radius: the profile's origin is `PATH_R` from the axis.
const PATH_R: f64 = 18.0;
/// The profile circle's centre, `(-6, 0)`: 12 from the axis, as the pin's cut 3.
const CX: f64 = -6.0;
/// The profile circle's radius, above its centre's distance from the axis.
const R: f64 = 30.0;
/// The profile's far side, past the arc.
const FAR: f64 = 40.0;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The arc's ends, at `+-30` degrees about the circle's centre: `(c0, -+15)`.
fn c0() -> f64 {
    CX + R * fmath::cos(FRAC_PI_6)
}

/// The circular segment past the chord `x = c0`: its area and its centroid's `x`.
fn segment() -> (f64, f64) {
    let a = FRAC_PI_6;
    let k = 2.0 * a - fmath::sin(2.0 * a);
    let area = 0.5 * R * R * k;
    let s = fmath::sin(a);
    (area, CX + 4.0 * R * s * s * s / (3.0 * k))
}

/// The plain sweep of `outer` (in the plane through the axis, `x` away from it) a quarter
/// turn about z from `(PATH_R, 0, 0)`.
fn swept(outer: Vec<Segment>, doc: Document) -> Brep {
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(PATH_R, 0.0, 0.0),
            angle: FRAC_PI_2,
        }],
        doc.resolution(),
    )
    .unwrap();
    let start = Frame::new(Point3::new(PATH_R, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    sweep(
        &region,
        &start,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Checked clean as a solid, one procedural face (the arc's wall) and its volume `want`.
fn assert_body(b: &Brep, doc: Document, want: f64) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    // Undecided only about the revolution: its rims' angle pcurves (the gap bound reads
    // iso lines of a NURBS edge only) and its crossings, which the general intersector
    // refuses for a procedural face (PF1620).
    let spindle = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap();
    let rims: Vec<_> = spindle.uses().map(|u| u.edge().id()).collect();
    for u in &found.undecided {
        match u {
            Undecided::PcurveOffEdge { edge, .. } => assert!(rims.contains(edge), "{u:?}"),
            Undecided::SsiRefused { a, b: o, cause } if cause.name() == "ssi_procedural" => {
                assert!(*a == spindle.id() || *o == spindle.id(), "{u:?}");
            }
            _ => panic!("{u:?}"),
        }
    }
    assert_eq!(found.class, Class::Solid);
    assert_eq!(b.faces().len(), 6);
    let procedural = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(procedural, 1);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        (m.volume - want).abs() <= 1e-9 * want,
        "volume {} vs {want}",
        m.volume
    );
}

/// The rectangle `[0, c0] x [-15, 15]` and the segment beyond it: the arc bulges away from
/// the axis.
#[test]
fn a_spindle_arc_bulging_out_sweeps_its_revolution() {
    let doc = Document::default();
    let c = c0();
    let outer = vec![
        Segment::line(q(0.0, -15.0), q(c, -15.0)),
        Segment::arc(q(CX, 0.0), q(c, -15.0), q(c, 15.0), Sense::Forward),
        Segment::line(q(c, 15.0), q(0.0, 15.0)),
        Segment::line(q(0.0, 15.0), q(0.0, -15.0)),
    ];
    let (sa, sx) = segment();
    let moment = 30.0 * c * (PATH_R + 0.5 * c) + sa * (PATH_R + sx);
    assert_body(&swept(outer, doc), doc, FRAC_PI_2 * moment);
}

/// The rectangle `[c0, 40] x [-15, 15]` less the segment: the arc runs clockwise, the
/// profile outside its circle.
#[test]
fn a_spindle_arc_hollowed_in_sweeps_its_revolution() {
    let doc = Document::default();
    let c = c0();
    let outer = vec![
        Segment::line(q(c, -15.0), q(FAR, -15.0)),
        Segment::line(q(FAR, -15.0), q(FAR, 15.0)),
        Segment::line(q(FAR, 15.0), q(c, 15.0)),
        Segment::arc(q(CX, 0.0), q(c, 15.0), q(c, -15.0), Sense::Reversed),
    ];
    let (sa, sx) = segment();
    let moment = 30.0 * (FAR - c) * (PATH_R + 0.5 * (c + FAR)) - sa * (PATH_R + sx);
    assert_body(&swept(outer, doc), doc, FRAC_PI_2 * moment);
}

/// An arc that ends on the axis would pass the revolution's pole, which the wall's loop
/// does not reach: still refused as a spindle torus.
#[test]
fn a_spindle_arc_ending_on_the_axis_is_refused() {
    let doc = Document::default();
    let c = c0();
    let h = (R * R - (PATH_R + CX) * (PATH_R + CX)).sqrt();
    let on_axis = q(-PATH_R, -h);
    let outer = vec![
        Segment::arc(q(CX, 0.0), on_axis, q(c, -15.0), Sense::Forward),
        Segment::line(q(c, -15.0), q(c, 15.0)),
        Segment::line(q(c, 15.0), on_axis),
    ];
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(PATH_R, 0.0, 0.0),
            angle: FRAC_PI_2,
        }],
        doc.resolution(),
    )
    .unwrap();
    let start = Frame::new(Point3::new(PATH_R, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let e = sweep(
        &region,
        &start,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err();
    assert_eq!(e.name(), "spindle_torus", "{e}");
}
