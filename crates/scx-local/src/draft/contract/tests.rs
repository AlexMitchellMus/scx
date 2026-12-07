// Written for solidcorex. Apache-2.0.
//! The recess proof of a contracting wall (the pin's `local_operation` tests
//! `a_frustum_drafted_in_past_a_notch_through_its_rim_contracts_by_the_sweep` and
//! `a_frustum_with_a_boss_or_a_ball_pocket_through_its_rim_is_left_to_the_local_operation`).

use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Sense;
use scx_num::units::Length;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// What is at the frustum's top rim.
#[derive(Clone, Copy, Debug)]
enum AtTheRim {
    /// A cylinder r 1.2 from z 40 up through the rim, taken out, its axis 10 from the
    /// frustum's at `turn` from +y.
    Notch(f64),
    /// The same cylinder added.
    Boss,
    /// A ball r 1.2 about (0, 10, 50) taken out.
    Pocket,
}

/// The frustum r 25 to 10 over z 0 to 50 with `feature` at its top rim, its side, and the
/// side's cuts: its edges other than circles.
fn notched_frustum(feature: AtTheRim) -> (Brep, FaceId, Vec<EdgeId>) {
    let d = Document::default();
    let cx = || PlainCx::new();
    let frustum = scx_make::cone(
        &Frame::WORLD,
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut cx().cx(&d),
    )
    .unwrap()
    .body;
    let rod = |turn: f64| {
        let at = Point3::new(
            10.0 * scx_num::fmath::sin(turn),
            10.0 * scx_num::fmath::cos(turn),
            40.0,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&f, mm(1.2), mm(10.0), &mut cx().cx(&d))
            .unwrap()
            .body
    };
    let (tool, op) = match feature {
        AtTheRim::Notch(turn) => (rod(turn), BooleanOp::Subtract),
        AtTheRim::Boss => (rod(0.0), BooleanOp::Union),
        AtTheRim::Pocket => {
            let f = Frame::new(Point3::new(0.0, 10.0, 50.0), Vec3::Z, Vec3::X).unwrap();
            let ball = scx_make::sphere(&f, mm(1.2), &mut cx().cx(&d))
                .unwrap()
                .body;
            (ball, BooleanOp::Subtract)
        }
    };
    let body = scx_boolean::boolean(&frustum, &tool, op, &mut cx().cx(&d))
        .unwrap()
        .body;
    let side = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap();
    let cuts = side
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| {
            !matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .map(scx_brep::Edge::id)
        .collect();
    let id = side.id();
    (body, id, cuts)
}

fn proved(feature: AtTheRim) -> bool {
    let (body, side, cuts) = notched_frustum(feature);
    assert!(!cuts.is_empty(), "{feature:?} cuts across the side");
    let was = Round::of(body.face(side).unwrap().surface()).unwrap();
    let tol = body.resolution().xsect().mm();
    recesses_inside(&body, side, was, [0.0, 50.0], &cuts, tol)
}

/// The notch r 1.2 about a point 10 from the axis lies inside the old cone (r 13 at its floor,
/// 10 at the top, where the notch reaches 8.8 from the axis): proved at any turn. Turned off
/// the axes, the arc where the notch's wall meets the top plane has a box whose far corner
/// stands past the old cone, and the arc is proved from its ends (the pin's
/// `arc_peaks_at_its_ends`).
#[test]
fn a_notch_through_the_rim_is_proved_inside_at_any_turn() {
    for turn in [0.0_f64, 30.0, 45.0, 135.0] {
        assert!(proved(AtTheRim::Notch(turn.to_radians())), "turn {turn}");
    }
}

/// What is not proved is left to `replace_faces`: a boss through the rim stands outside the
/// old cone (its edge on the top plane runs out to 11.2 from the axis where the cone's rim is
/// at 10, through the point of its circle farthest from the axis, inside the arc), and a ball
/// pocket at the rim is a face of a kind whose peak is not proved on its boundary.
#[test]
fn a_boss_or_a_ball_pocket_through_the_rim_is_not_proved() {
    assert!(!proved(AtTheRim::Boss));
    assert!(!proved(AtTheRim::Pocket));
}

/// The arc proof alone: a circle r 1 in the plane z = 5 about (0, 9, 5), inside the cylinder
/// r 10 about z. Its half nearer the axis peaks at its ends (the circle's point farthest from
/// the axis is on the chord's other side): proved. Its half farther out holds that point, so
/// the ends say nothing of its peak: not proved. Ends whose value is past the band: not
/// proved.
#[test]
fn an_arc_peaks_at_its_ends_unless_it_holds_the_far_point() {
    let wall = OldWall {
        axis: Round {
            o: Point3::new(0.0, 0.0, 0.0),
            z: Vec3::Z,
            r0: 10.0,
            k: 0.0,
        },
        heights: [0.0, 10.0],
        tol: 1e-6,
        vertices: Vec::new(),
    };
    let f = Frame::new(Point3::new(0.0, 9.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let arc = scx_curve::Circle::new(f, mm(1.0), Sense::Forward).unwrap();
    let (east, west) = (Point3::new(1.0, 9.0, 5.0), Point3::new(-1.0, 9.0, 5.0));
    let ends_g2 = |p: Point3| wall.equation_at(ivl_point(p)).unwrap().0.hi;
    let highest = ends_g2(east).max(ends_g2(west));
    assert!(highest < 0.0);
    let near = Point3::new(0.0, 8.0, 5.0);
    let far = Point3::new(0.0, 10.0, 5.0);
    assert!(wall.arc_peaks_at_its_ends(&arc, [east, west], near, highest, 1e-6));
    assert!(!wall.arc_peaks_at_its_ends(&arc, [east, west], far, highest, 1e-6));
    // ends past the band: refused whatever the side
    assert!(!wall.arc_peaks_at_its_ends(&arc, [east, west], near, 1.0, 1e-6));
}
