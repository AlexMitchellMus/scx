// Written for solidcorex. Apache-2.0.
//! [`loops_hold`] on a sheet of one plane face bounded by whole circles and ellipses: a face
//! proved to have lost its outer loop is refused, one whose loops' sign does not show is not.

use super::*;
use scx_brep::{Document, Draft, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord};
use scx_brep::{UseGeom, VertexRecord};
use scx_curve::{Ellipse, Ellipse2};
use scx_num::frame::Frame2;

/// The world plane bounded by an ellipse a loop about the origin, each of semi-axes `[a, b]`,
/// run counter-clockwise where its flag says so.
fn sheet(loops: &[([f64; 2], bool)]) -> Brep {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut records = Vec::new();
    for &([a, b], ccw) in loops {
        let radii = [a, b].map(Length::from_mm);
        let curve = Ellipse::new(Frame::WORLD, radii[0], radii[1], Sense::Forward).unwrap();
        let interval = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let v = d
            .add_vertex(VertexRecord::new(Point3::new(a, 0.0, 0.0)))
            .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Ellipse(curve),
            interval,
        };
        let e = d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
        let flat = Ellipse2::new(Frame2::WORLD, radii[0], radii[1], Sense::Forward);
        let geom = UseGeom::Pcurve {
            curve: Curve2::Ellipse(flat.unwrap()),
            interval,
        };
        let sense = if ccw { Sense::Forward } else { Sense::Reversed };
        records.push(LoopRecord::new(vec![EdgeUse::new(e, sense, geom)]));
    }
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    d.add_face(FaceRecord::new(plane, [shell, shell], records))
        .unwrap();
    d.finish_unoriented(&Document::default()).unwrap().0
}

/// What [`loops_hold`] says of the one face of `made`, which was `was`.
fn asked(was: &Brep, made: &Brep) -> Result<(), LocalError> {
    let faces = made.faces().map(Face::id).collect();
    loops_hold(was, made, &faces, &Stop::new())
}

fn region(b: &Brep) -> Option<bool> {
    b.faces().next().unwrap().record().is_bounded_region()
}

/// Two ellipses a micrometre apart: from a semi-axis of 1e6 mm the sign of the area between
/// them does not show, though neither has moved through its ends. Doubt refuses nothing.
#[test]
fn a_thin_ring_whose_sign_does_not_show_is_left() {
    for a in [1e5, 1e6, 1e7, 1e8] {
        let i = a - 0.001;
        let ring = sheet(&[([a, 0.8 * a], true), ([i, 0.8 * i], false)]);
        assert_eq!(region(&ring), (a < 1e6).then_some(true), "{a}");
        assert_eq!(asked(&ring, &ring), Ok(()), "{a}");
    }
}

/// A ring whose outer loop is wound the other way round, and a disc turned so, name the face,
/// never one of its curves. A plane with a hole in it was unbounded before: it stays as it was.
#[test]
fn a_face_that_lost_its_outer_loop_is_named() {
    let ring = sheet(&[([5.0, 4.0], true), ([2.0, 1.0], false)]);
    let over = sheet(&[([5.0, 4.0], false), ([2.0, 1.0], false)]);
    let (disc, hole) = (sheet(&[([5.0, 4.0], true)]), sheet(&[([5.0, 4.0], false)]));
    let face = ring.faces().next().unwrap().id();
    let named = Err(LocalError::from(ReplaceRefusal::TurnedOver { face }));
    for (was, made) in [(&ring, &over), (&disc, &hole)] {
        assert_eq!(region(made), Some(false));
        assert_eq!(asked(was, was), Ok(()));
        assert_eq!(asked(was, made), named);
    }
    assert_eq!(asked(&hole, &hole), Ok(()));
}
