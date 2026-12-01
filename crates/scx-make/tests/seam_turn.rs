// Written for solidcorex. Apache-2.0.
//! A seam turned about its axis (research 80 `SE1a`, `scx_brep::seam`) changes only the
//! parameterisation: the turned body is valid and measures the same volume, area and
//! centroid as the input, within the measures' stated errors, with the same counts.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::seam::{Region, SeamError, SeamRoom, seam_frame, seam_room, turn_seam};
use scx_brep::{Brep, Document};
use scx_num::vector3d::Point3;
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::relations::{agree, measure, valid};

fn doc() -> Document {
    Document::default()
}

/// The turned body, per kind and size: the loops' room where it turns, else a footprint
/// beside the axis (the wrapping faces).
#[test]
fn a_turned_body_is_valid_and_measures_the_same() {
    let mut judged = 0;
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus] {
        for size in 1..=3 {
            let b: Brep = generate(kind, 1, size)
                .unwrap()
                .draft
                .finish(&doc())
                .unwrap()
                .0;
            let before = measure(&b).unwrap();
            for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
                let Ok(frame) = seam_frame(b.face(f).unwrap().surface(), f) else {
                    continue;
                };
                let what = format!("{} n{size} {f:?}", kind.name());
                let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
                let near: Vec<Point3> = [(0.5, -0.2), (2.0, -0.2), (0.5, 0.2), (2.0, 0.2)]
                    .map(|(a, c)| frame.origin() + x * a + y * c)
                    .to_vec();
                let room = match seam_room(&b, f, &Region::Loops) {
                    Ok(r @ SeamRoom::Turn { .. }) => r,
                    _ => match seam_room(&b, f, &Region::Footprint(near)) {
                        Ok(r) => r,
                        Err(SeamError::NoGap { .. }) => continue,
                        Err(e) => panic!("{what}: {e}"),
                    },
                };
                let mut d = b.edit();
                match turn_seam(&mut d, f, &room, &doc()) {
                    Ok(_) => {}
                    Err(SeamError::Crossing { .. } | SeamError::SeamShape { .. }) => continue,
                    Err(e) => panic!("{what}: {e}"),
                }
                let turned = d
                    .finish_checking_all(&doc())
                    .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                    .0;
                valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
                let after = measure(&turned).unwrap();
                agree(&before, &after, 0.0, true).unwrap_or_else(|e| panic!("{what}: {e}"));
                judged += 1;
            }
        }
    }
    assert!(judged >= 8, "{judged}");
}
