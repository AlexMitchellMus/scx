// Written for solidcorex. Apache-2.0.
//! A seam turned about its axis (research 80 `SE1a`, `scx_brep::seam`) changes only the
//! parameterisation: the turned body is valid and measures the same volume, area and
//! centroid as the input, within the measures' stated errors, with the same counts.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::seam::{
    Kept, Region, SeamError, SeamRoom, seam_frame, seam_room, turn_back, turn_seam,
};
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

/// The plate 40 x 40 x 10 joined to a pin r 3 along -Y from (20, 0, 5), its seam at
/// `seam` degrees from +X toward +Z, with a vertical hole r 1 at (20.5, -10) cut through
/// both; the pin face's id.
fn cross_hole(seam: f64) -> (Brep, scx_brep::FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let plate = scx_make::block(
        &Frame::WORLD,
        [mm(40.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let (s, c) = scx_num::fmath::sin_cos(seam.to_radians());
    let pin_frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = scx_make::cylinder(&pin_frame, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let hole_frame = Frame::new(
        Point3::new(20.5, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&hole_frame, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joined = boolean(&plate, &pin, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let b = boolean(&joined, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let face = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Cylinder(c)
                if (c.radius().mm() - 3.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (b, face)
}

use scx_num::budget::Stop;

/// #24554 (the pin's `seam_pieces`): a hole that crosses the pin's seam splits it into
/// pieces of one line, the hole's edges between them. The turn carries the seam whole
/// past the hole, the hole's edges become a loop of their own, and they are joined where
/// the seam split them: at 60.001 degrees the seam's vertices cut the hole's top edge
/// into three, joined into one closed edge; at 60.0001 the hole's top is already one
/// closed edge at the seam's vertex, and nothing joins. The body stays valid with the
/// same measures, one seam edge fewer.
#[test]
fn a_split_seam_is_carried_whole_and_the_hole_joined() {
    for (seam, joins) in [(60.001, 2), (60.0001, 0), (99.5938, 2)] {
        let what = format!("seam {seam}");
        let (b, face) = cross_hole(seam);
        let before = measure(&b).unwrap();
        // The face's seam meets edges no rotation carries, but the split seam is carried.
        let room = seam_room(&b, face, &Region::Loops).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(matches!(room, SeamRoom::Turn { .. }), "{what}");
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.carried_whole(), "{what}");
        assert_eq!(t.joins().len(), joins, "{what}: {:?}", t.joins());
        let turned = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
            .0;
        valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
        let after = measure(&turned).unwrap();
        agree(&before, &after, 0.0, false).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(turned.faces().len(), b.faces().len(), "{what}");
        assert_eq!(turned.edges().len(), b.edges().len() - 1 - joins, "{what}");
        // The pin face: one seam edge, used twice.
        let rec = turned.face(face).unwrap().record();
        let seams = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter(|u| {
                rec.loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .filter(|w| w.edge == u.edge)
                    .count()
                    == 2
            })
            .count();
        assert_eq!(seams, 2, "{what}");
    }
}

/// The r 10 x 50 cylinder about +Z, its seam at +X, less a notch r 1.2 x 10 in its top rim
/// at each of `at` degrees; the cylinder face's id.
fn notched(at: &[f64]) -> (Brep, scx_brep::FaceId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(50.0), &mut cx)
        .unwrap()
        .body;
    for a in at {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        let frame = Frame::new(
            Point3::new(10.0 * c, 10.0 * s, 40.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let notch = scx_make::cylinder(&frame, mm(1.2), mm(10.0), &mut cx)
            .unwrap()
            .body;
        b = boolean(&b, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let face = b
        .faces()
        .find(|f| {
            matches!(f.surface(), scx_surface::Surface::Cylinder(c)
                if (c.radius().mm() - 10.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (b, face)
}

/// PF610: a seam that ends between two arcs of a notched rim slides along them, either way
/// round. Every id stays, the body stays valid with the same measures, and the turn back
/// leaves no change. [`Region::Loops`] still refuses such a face.
#[test]
fn a_seam_on_a_notched_rim_slides_clear_of_the_notch_and_back() {
    for at in [
        vec![10.0],
        vec![-10.0],
        vec![10.0, -25.0],
        vec![10.0, 180.0],
    ] {
        let what = format!("notches at {at:?}");
        let (b, face) = notched(&at);
        assert!(
            matches!(
                seam_room(&b, face, &Region::Loops),
                Err(SeamError::SeamShape { .. })
            ),
            "{what}"
        );
        let room = seam_room(&b, face, &Region::Features).unwrap_or_else(|e| panic!("{what}: {e}"));
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.slid() && !t.carried_whole(), "{what}");
        let (turned, changes) = d
            .finish_checking_all(&doc())
            .unwrap_or_else(|u| panic!("{what}: {}", u.cause));
        valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
        agree(&measure(&b).unwrap(), &measure(&turned).unwrap(), 0.0, true)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let ids = |b: &Brep| {
            let edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
            let vertices: Vec<_> = b.vertices().map(scx_brep::Vertex::id).collect();
            (edges, vertices)
        };
        assert_eq!(ids(&b), ids(&turned), "{what}");
        // The seam, its two ends' arcs and the closed bottom circle.
        assert_eq!(t.edges().len(), 4, "{what}");
        for (id, ..) in t.edges() {
            assert!(changes.edges.touch(*id).is_some(), "{what}: {id:?}");
        }
        assert!(
            matches!(
                seam_room(&turned, face, &Region::Features),
                Ok(SeamRoom::Clear { .. })
            ),
            "{what}"
        );
        let mut d = b.edit();
        let t = turn_seam(&mut d, face, &room, &doc()).unwrap();
        assert_eq!(turn_back(&mut d, &[t], &doc()).unwrap().back, vec![face]);
        let (_, changes) = d.finish_checking_all(&doc()).unwrap();
        assert!(changes.is_empty(), "{what}: {changes:?}");
    }
}

/// PF610: a turn that would carry the seam's end past its two arcs is refused, and the
/// draft is left as it was. The arcs run from the notch at 10 to the one at -25 degrees;
/// the room, read from a footprint round that stretch, lies on the far side, where the rim's
/// other arc is.
#[test]
fn a_seam_is_not_slid_past_the_arcs_it_ends_between() {
    let (b, face) = notched(&[10.0, -25.0]);
    let near = vec![
        Point3::new(12.0, -8.0, 0.0),
        Point3::new(12.0, 8.0, 0.0),
        Point3::new(5.0, -8.0, 0.0),
        Point3::new(5.0, 8.0, 0.0),
    ];
    let room = seam_room(&b, face, &Region::Footprint(near)).unwrap();
    assert!(matches!(room, SeamRoom::Turn { .. }), "{room:?}");
    let mut d = b.edit();
    let refused = turn_seam(&mut d, face, &room, &doc()).unwrap_err();
    assert!(matches!(refused, SeamError::Crossing { .. }), "{refused}");
    assert!(d.finish_checking_all(&doc()).unwrap().1.is_empty());
}

/// #24728's frustum, r 25 at z = 0 to r 10 at z = 50, its seam at +X, less a notch r 1.2
/// from z = 40 up in its top rim at each of `at` degrees, each notch's seam at +X too; the
/// frustum's side and the notches' walls.
fn notched_frustum(at: &[f64]) -> (Brep, Vec<scx_brep::FaceId>) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    let mm = Length::from_mm;
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = scx_make::cone(&Frame::WORLD, [mm(25.0), mm(10.0)], mm(50.0), &mut cx)
        .unwrap()
        .body;
    for a in at {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        let frame = Frame::new(
            Point3::new(10.0 * c, 10.0 * s, 40.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let notch = scx_make::cylinder(&frame, mm(1.2), mm(10.0), &mut cx)
            .unwrap()
            .body;
        b = boolean(&b, &notch, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let faces = b
        .faces()
        .filter(|f| seam_frame(f.surface(), f.id()).is_ok())
        .map(scx_brep::Face::id)
        .collect();
    (b, faces)
}

/// #24728: a seam that ends on the dip where a notch's wall and a frustum's side meet moves
/// off it, onto the arc of the rim at its new place: the notch wall's seam (the notch at 0
/// and at 30 degrees) and the frustum's own (the notch at 0). The seam's faces stay valid
/// with the same measures and their seams clear. The turn back carries the end back to the
/// vertex it left and joins the rim's arc where it landed, as the pin's `seams_back` turns
/// the seam back to its input ruling (row PF994): the body has the input's faces, edges and
/// vertices again, valid with the same measures. [`Region::Loops`] still refuses such a
/// face.
#[test]
fn a_seam_on_a_dip_moves_off_it_onto_the_rim() {
    for (at, lifts) in [(0.0, 2), (30.0, 1)] {
        let (b, faces) = notched_frustum(&[at]);
        let before = measure(&b).unwrap();
        let mut lifted = 0;
        for face in faces {
            let what = format!("notch at {at}, {face:?}");
            let Ok(room @ SeamRoom::Turn { .. }) = seam_room(&b, face, &Region::Features) else {
                continue;
            };
            let mut d = b.edit();
            let t =
                turn_seam(&mut d, face, &room, &doc()).unwrap_or_else(|e| panic!("{what}: {e}"));
            if !t.lifted() {
                continue;
            }
            assert!(t.slid() && !t.carried_whole(), "{what}");
            lifted += 1;
            assert!(
                matches!(
                    seam_room(&b, face, &Region::Loops),
                    Err(SeamError::SeamShape { .. })
                ),
                "{what}"
            );
            let turned = d
                .finish_checking_all(&doc())
                .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                .0;
            valid(&turned).unwrap_or_else(|e| panic!("{what}: {e}"));
            agree(&before, &measure(&turned).unwrap(), 0.0, false)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(
                matches!(
                    seam_room(&turned, face, &Region::Features),
                    Ok(SeamRoom::Clear { .. })
                ),
                "{what}"
            );
            // An operation that cut a moved edge leaves the turned seam, decided before
            // anything is written (PF1024).
            let mut cut = turned.edit();
            let (id, _, after) = &t.edges()[0];
            let scx_brep::EdgeShape::Curve { interval, .. } = after else {
                panic!("{what}: {after:?}");
            };
            cut.split_edge(*id, 0.5 * (interval.min() + interval.max()))
                .unwrap();
            let kept = turn_back(&mut cut, core::slice::from_ref(&t), &doc()).unwrap();
            assert!(kept.back.is_empty(), "{what}");
            assert_eq!(kept.kept, vec![(face, Kept::Moved)], "{what}");
            let mut d = turned.edit();
            assert_eq!(
                turn_back(&mut d, &[t], &doc()).unwrap().back,
                vec![face],
                "{what}"
            );
            let back = d
                .finish_checking_all(&doc())
                .unwrap_or_else(|u| panic!("{what}: {}", u.cause))
                .0;
            valid(&back).unwrap_or_else(|e| panic!("{what}: {e}"));
            agree(&before, &measure(&back).unwrap(), 0.0, false)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
            assert_eq!(counts(&back), counts(&b), "{what}");
            assert!(
                matches!(
                    seam_room(&back, face, &Region::Loops),
                    Err(SeamError::SeamShape { .. })
                ),
                "{what}: the seam is back on the dip"
            );
        }
        assert_eq!(lifted, lifts, "notch at {at}");
    }
}

/// #24728: a seam that ends on a dip is not moved to an angle another notch covers: the turn
/// is refused and the draft is left as it was.
#[test]
fn a_seam_on_a_dip_is_not_moved_onto_another_notch() {
    let (b, faces) = notched_frustum(&[0.0, 180.0]);
    let side = faces
        .into_iter()
        .find(|f| matches!(b.face(*f).unwrap().surface(), scx_surface::Surface::Cone(_)))
        .unwrap();
    // A box on the near side: its room is the far side's middle, the other notch's angle.
    let near = [(5.0, -8.0), (30.0, -8.0), (5.0, 8.0), (30.0, 8.0)]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
    let room = seam_room(&b, side, &Region::Footprint(near)).unwrap();
    assert!(matches!(room, SeamRoom::Turn { .. }), "{room:?}");
    let mut d = b.edit();
    let refused = turn_seam(&mut d, side, &room, &doc()).unwrap_err();
    assert!(
        matches!(
            refused,
            SeamError::Crossing { .. } | SeamError::SeamShape { .. }
        ),
        "{refused}"
    );
    assert!(d.finish_checking_all(&doc()).unwrap().1.is_empty());
}
