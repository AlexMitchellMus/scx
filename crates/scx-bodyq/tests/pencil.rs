// Written for solidcorex. Apache-2.0.
//! Row KC-6: [`scx_bodyq::faces_clear_of_cylinder`] on a plate with a round hole, whose
//! answers are known in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{BodyqError, BodyqRefusal, Clearance, faces_clear_of_cylinder};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{ExtrudeFaces, Hole, Made, plate};

/// The plate `[0, 40] x [0, 30] x [0, 5]` with a hole of radius 5 about `(20, 15)`.
fn holed() -> Made<ExtrudeFaces> {
    plate(
        &Frame::WORLD,
        [40.0, 30.0],
        Length::from_mm(5.0),
        &[Hole {
            centre: [20.0, 15.0],
            radius: 5.0,
        }],
        &Document::default(),
    )
    .unwrap()
}

fn clear(b: &Brep, x: f64, y: f64, radius: f64, margin: f64) -> Result<Clearance, BodyqError> {
    faces_clear_of_cylinder(
        b,
        Point3::new(x, y, 10.0),
        Point3::new(x, y, -5.0),
        radius,
        margin,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

#[test]
fn a_pencil_down_the_hole_is_clear_and_one_that_grazes_its_wall_is_not() {
    let made = holed();
    let b = &made.body;
    assert_eq!(clear(b, 20.0, 15.0, 4.0, 0.5), Ok(Clearance::Clear));
    // Within the margin of the wall: the wall (one face) is not proved clear.
    let wall = made.faces.walls[1][0];
    assert_eq!(
        clear(b, 20.0, 15.0, 4.8, 0.5),
        Ok(Clearance::Unproved { face: wall })
    );
}

#[test]
fn a_pencil_through_the_material_is_not_clear() {
    let made = holed();
    let b = &made.body;
    let got = clear(b, 5.0, 5.0, 1.0, 0.5).unwrap();
    let Clearance::Unproved { face } = got else {
        panic!("{got:?}")
    };
    assert!(
        face == made.faces.start || face == made.faces.end,
        "{face:?}"
    );
}

#[test]
fn a_margin_below_four_times_the_accuracy_is_coarse_and_bad_sizes_are_refused() {
    let made = holed();
    let b = &made.body;
    assert_eq!(clear(b, 20.0, 15.0, 4.0, 1e-12), Ok(Clearance::Coarse));
    assert_eq!(
        clear(b, 20.0, 15.0, 0.0, 0.5),
        Err(BodyqError::Refused(BodyqRefusal::NotPositive))
    );
    assert_eq!(
        faces_clear_of_cylinder(
            b,
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(1.0, 1.0, 1.0),
            1.0,
            0.5,
            &mut Budget::unlimited(),
            &Stop::new(),
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}
