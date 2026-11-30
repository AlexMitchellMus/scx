// Written for solidcorex. Apache-2.0.
//! FR2 (research 86 §4): end trims and mitres, judged against closed forms.
//!
//! The pin's `frame_trim` tests (the inventory's four FR2 rows, in `solidcore-ops`'
//! `tests/frame_trim.rs`) are ported as:
//!
//! - `a_rail_butted_to_a_post_and_cut_to_a_plane_moves_each_end_once`:
//!   [`a_rail_butted_to_a_post_and_cut_to_a_plane_moves_each_end_once`], and the body built from
//!   its ends (volume `A × 227.5`);
//! - `two_targets_on_one_end_or_none_meeting_the_member_are_refused`:
//!   [`two_targets_on_one_end_or_none_meeting_the_member_are_refused`];
//! - `the_kernels_refusal_names_the_target_it_is_about`:
//!   [`a_refusal_names_the_target_it_is_about`];
//! - `a_members_data_makes_it_again_and_other_data_is_refused`: ported in FR1
//!   (`back_to_front_picks_are_reversed_and_a_path_rebuilds_from_its_own_pieces`): a member is
//!   its path, section, turn and ends, all plain data, so "makes it again" is a rebuild from
//!   the parts; `rebuilding_a_member_from_its_parts_gives_it_back` adds the member's ends.
//!
//! Bodies are checked by volume (the prism between two planes is the section's area times the
//! axial distance between the planes at its centroid), by where their cut faces lie, and by
//! `scx_check::contract`.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_2;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_frames::{
    Cut, End, Ends, FramesError, Member, Moves, Side, Target, Turn, Which, axis, extent, member,
    trim,
};
use scx_make::{Path, Piece};
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn rect(w: f64, h: f64) -> Region {
    let p = Point2::new;
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [p(-a, -b), p(a, -b), p(a, b), p(-a, b)];
    Region::new(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn tube(r: f64, wall: f64) -> Region {
    let o = Point2::new(0.0, 0.0);
    Region::new(
        vec![Segment::circle(o, r, Sense::Forward)],
        vec![vec![Segment::circle(o, r - wall, Sense::Reversed)]],
        doc().resolution(),
    )
    .unwrap()
}

const SQUARE: Ends<End> = Ends {
    start: End::Square,
    end: End::Square,
};

fn laid(pieces: &[Piece], section: Region, ends: Ends<End>) -> Result<Member, FramesError> {
    let path = Path::new(pieces, doc().resolution()).unwrap();
    Member::new(path, section, Turn::NONE, ends)
}

/// The pin's rail: a 45 x 45 bar centred on the line from `a` to `b` along +x.
fn rail(a: f64, b: f64) -> Member {
    laid(
        &[line(p3(a, 0.0, 0.0), p3(b, 0.0, 0.0))],
        rect(45.0, 45.0),
        SQUARE,
    )
    .unwrap()
}

/// The pin's post: a 45 x 45 bar along +y at x = 0 from y = -100 to 100.
fn post() -> Member {
    laid(
        &[line(p3(0.0, -100.0, 0.0), p3(0.0, 100.0, 0.0))],
        rect(45.0, 45.0),
        SQUARE,
    )
    .unwrap()
}

fn across_x(x: f64) -> Cut {
    Cut {
        at: p3(x, 0.0, 0.0),
        normal: UnitVec3::X,
    }
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(m.error.volume <= 1e-10 * m.volume.abs());
    m.volume
}

fn area_of(b: &Brep, f: scx_brep::FaceId) -> f64 {
    let e = face_area(
        b.face(f).unwrap(),
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    e.value
}

/// The member's body after the result contract.
fn made(m: &Member) -> (Brep, Ends<Vec<scx_brep::FaceId>>) {
    with_cx(|cx| {
        let framed = member(m, cx).unwrap();
        scx_check::contract(&framed.done.body, cx, Contacts::Refused).unwrap();
        (framed.done.body, framed.ends)
    })
}

fn assert_rel(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn a_rail_butted_to_a_post_and_cut_to_a_plane_moves_each_end_once() {
    let (rail, post) = (rail(100.0, 300.0), post());
    let targets = [
        Target::Member {
            member: &post,
            side: None,
        },
        Target::Plane(across_x(250.0)),
    ];
    let ends = trim(&rail, Moves::Nearer, &targets, 0.0).unwrap();
    // The start against the post's side at x = 22.5, facing back along the rail; the end at 250.
    let (End::Plane(start), End::Plane(end)) = (&ends.start, &ends.end) else {
        panic!("{ends:?}")
    };
    assert!((start.at.x - 22.5).abs() < 1e-9 && (start.normal.as_vec().x + 1.0).abs() < 1e-9);
    assert!((end.at.x - 250.0).abs() < 1e-9 && (end.normal.as_vec().x - 1.0).abs() < 1e-9);

    let cut = Member::new(
        rail.path().clone(),
        rail.section().clone(),
        Turn::NONE,
        ends,
    )
    .unwrap();
    let a = axis(&cut).unwrap();
    assert!((a.length() - 227.5).abs() < 1e-9, "{a:?}");
    let e = extent(&cut).unwrap();
    assert!(
        !e.cut.start
            && !e.cut.end
            && (e.from - (22.5 - 100.0)).abs() < 1e-9
            && (e.to - 150.0).abs() < 1e-9,
        "{e:?}"
    );
    // The body: square to the rail, so both ends are moved, not cut (no Boolean), and the
    // volume is the section's area times the length between the planes.
    let (body, faces) = made(&cut);
    assert_rel(volume(&body), 45.0 * 45.0 * 227.5, "rail");
    assert_eq!((faces.start.len(), faces.end.len()), (1, 1));
    assert_rel(area_of(&body, faces.start[0]), 45.0 * 45.0, "start face");
}

#[test]
fn two_targets_on_one_end_or_none_meeting_the_member_are_refused() {
    let (rail, post) = (rail(100.0, 300.0), post());
    let targets = [
        Target::Member {
            member: &post,
            side: None,
        },
        Target::Plane(across_x(0.0)),
    ];
    assert_eq!(
        trim(&rail, Moves::Nearer, &targets, 0.0).unwrap_err(),
        FramesError::SameEnd {
            first: 0,
            second: 1,
            end: Which::Start
        }
    );
    // A plane the rail runs along meets nothing.
    let beside = Cut {
        at: p3(0.0, 50.0, 0.0),
        normal: -UnitVec3::Y,
    };
    assert_eq!(
        trim(&rail, Moves::Nearer, &[Target::Plane(beside)], 0.0).unwrap_err(),
        FramesError::MeetsNone
    );
}

#[test]
fn a_refusal_names_the_target_it_is_about() {
    let (rail, post) = (rail(100.0, 300.0), post());
    let away = [Target::Member {
        member: &post,
        side: Some(Side::Right),
    }];
    assert_eq!(
        trim(&rail, Moves::Nearer, &away, 0.0).unwrap_err(),
        FramesError::FacesAway { target: 0 }
    );
    // A plane along the member is refused where the member is laid out, naming the end.
    let along = Cut {
        at: Point3::ORIGIN,
        normal: UnitVec3::Y,
    };
    let path = rail.path().clone();
    let ends = Ends {
        start: End::Square,
        end: End::Plane(along),
    };
    assert_eq!(
        Member::new(path, rail.section().clone(), Turn::NONE, ends),
        Err(FramesError::CutAlong { end: Which::End })
    );
    // A bent member is not a straight one, as a trimmed member or a target.
    let bent = laid(
        &[
            line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
            Piece::Arc {
                centre: p3(5.0, 0.0, 10.0),
                axis: UnitVec3::Y,
                start: p3(0.0, 0.0, 10.0),
                angle: FRAC_PI_2,
            },
        ],
        rect(2.0, 2.0),
        SQUARE,
    )
    .unwrap();
    assert_eq!(
        trim(&bent, Moves::Nearer, &[Target::Plane(across_x(1.0))], 0.0).unwrap_err(),
        FramesError::NotStraight { target: None }
    );
    let as_target = [Target::Member {
        member: &bent,
        side: None,
    }];
    assert_eq!(
        trim(&rail, Moves::Nearer, &as_target, 0.0).unwrap_err(),
        FramesError::NotStraight { target: Some(0) }
    );
}

#[test]
fn rebuilding_a_member_from_its_parts_gives_it_back() {
    let ends = Ends {
        start: End::Plane(across_x(5.0)),
        end: End::Mitre { other: UnitVec3::Y },
    };
    let m = laid(
        &[line(Point3::ORIGIN, p3(10.0, 0.0, 0.0))],
        rect(2.0, 2.0),
        ends,
    )
    .unwrap();
    let again = Member::new(
        m.path().clone(),
        m.section().clone(),
        m.turn(),
        m.ends().clone(),
    )
    .unwrap();
    assert_eq!(again, m);
    assert_eq!(again.end_planes(), m.end_planes());
}

/// Bounds the volume of a straight 4 x 2 member from `(0,0,0)` to `(10,0,0)` between two
/// planes: the section's area times the axial distance at its centroid (the axis).
#[test]
fn a_trimmed_straight_member_is_the_area_times_the_axial_distance_between_its_planes() {
    let line10 = [line(Point3::ORIGIN, p3(10.0, 0.0, 0.0))];
    let a = 8.0;
    // Square planes move the ends: an extension, a trim and both.
    for (s, e) in [(0.0, 13.0), (0.0, 7.0), (-2.0, 6.5), (3.0, 10.0)] {
        let m = laid(
            &line10,
            rect(4.0, 2.0),
            Ends {
                start: End::Plane(across_x(s)),
                end: End::Plane(across_x(e)),
            },
        )
        .unwrap();
        let (body, _) = made(&m);
        assert_rel(volume(&body), a * (e - s), "square planes");
    }
    // Slanted planes, in the section's y (world z) and x (world y): the line meets the plane
    // through `q` with normal `n` at `q.x + (n_perp . q_perp) / n.x`.
    for deg in [10.0_f64, 30.0, 55.0] {
        let th = deg.to_radians();
        let (c, s) = (fmath::cos(th), fmath::sin(th));
        let cases = [
            // normal in the x-z plane, tilted about world y, through (9, 0, 1).
            (unit(c, 0.0, s), p3(9.0, 0.0, 1.0), 9.0 + s / c),
            // normal in the x-y plane, tilted about world z, through (9, 0.5, 0).
            (unit(c, s, 0.0), p3(9.0, 0.5, 0.0), 9.0 + 0.5 * s / c),
        ];
        for (n, q, at) in cases {
            for both in [false, true] {
                let start = if both {
                    // The start plane tilted the other way, through (1, 0, 0): meets the line at 1.
                    End::Plane(Cut {
                        at: p3(1.0, 0.0, 0.0),
                        normal: unit(c, -s, s),
                    })
                } else {
                    End::Square
                };
                let m = laid(
                    &line10,
                    rect(4.0, 2.0),
                    Ends {
                        start,
                        end: End::Plane(Cut { at: q, normal: n }),
                    },
                )
                .unwrap();
                let (body, faces) = made(&m);
                let from = if both { 1.0 } else { 0.0 };
                assert_rel(volume(&body), a * (at - from), "slanted");
                // The end face lies in its plane: a single planar face of the right area. The
                // section's area over the cosine between the plane and the section.
                assert_eq!(faces.end.len(), 1);
                let cos = n.as_vec().dot(Vec3::X);
                assert_rel(area_of(&body, faces.end[0]), a / cos, "cut face");
            }
        }
    }
}

#[test]
fn a_mitre_pair_meets_on_its_bisector_with_equal_cut_faces() {
    // A runs along +x to the joint at the origin; B runs on along +y from it. Each is told the
    // direction the other runs away from the joint.
    let section = rect(2.0, 2.0);
    let a = laid(
        &[line(p3(-10.0, 0.0, 0.0), Point3::ORIGIN)],
        section.clone(),
        Ends {
            start: End::Square,
            end: End::Mitre { other: UnitVec3::Y },
        },
    )
    .unwrap();
    let b = laid(
        &[line(Point3::ORIGIN, p3(0.0, 10.0, 0.0))],
        section,
        Ends {
            start: End::Mitre {
                other: -UnitVec3::X,
            },
            end: End::Square,
        },
    )
    .unwrap();
    let bisector = unit(1.0, 1.0, 0.0);
    assert_eq!(a.end_planes().end.normal, bisector);
    assert_eq!(b.end_planes().start.normal, bisector);
    let ((ba, fa), (bb, fb)) = (made(&a), made(&b));
    // Each is `A × 10`: the mitre plane passes through the axis at the joint.
    assert_rel(volume(&ba), 40.0, "A");
    assert_rel(volume(&bb), 40.0, "B");
    // The cut faces: one planar face each, in the bisecting plane x + y = 0, of the same
    // area, 2 x 2 over the cosine of 45 degrees.
    let (fa, fb) = (fa.end[0], fb.start[0]);
    assert_eq!((fa_count(&fa, 1), fa_count(&fb, 1)), (1, 1));
    let want = 4.0 * 2.0_f64.sqrt();
    assert_rel(area_of(&ba, fa), want, "A's cut face");
    assert_rel(area_of(&bb, fb), want, "B's cut face");
    for (body, f) in [(&ba, fa), (&bb, fb)] {
        let face = body.face(f).unwrap();
        let bb = face.bounding_box().unwrap();
        // The face's box straddles the bisector: x + y = 0 at both of its extreme corners
        // (min x with max y, and max x with min y), as a plane's box does.
        assert!((bb.min().x + bb.max().y).abs() < 1e-9, "{bb:?}");
        assert!((bb.max().x + bb.min().y).abs() < 1e-9, "{bb:?}");
    }
    // The two meet face to face: united they are one solid of the sum of the volumes.
    with_cx(|cx| {
        let u = boolean_all(&ba, &[&bb], BooleanOp::Union, cx).unwrap();
        scx_check::contract(&u.body, cx, Contacts::Refused).unwrap();
        assert_rel(volume(&u.body), 80.0, "joined");
    });
}

fn fa_count<T>(_: &T, n: usize) -> usize {
    n
}

#[test]
fn a_bent_member_cut_at_its_end_is_the_axis_length_times_the_area() {
    let (l, r, l2) = (10.0, 5.0, 7.0);
    let pieces = [
        line(Point3::ORIGIN, p3(0.0, 0.0, l)),
        Piece::Arc {
            centre: p3(r, 0.0, l),
            axis: UnitVec3::Y,
            start: p3(0.0, 0.0, l),
            angle: FRAC_PI_2,
        },
        line(p3(r, 0.0, l + r), p3(r + l2, 0.0, l + r)),
    ];
    let along = l + r * FRAC_PI_2 + l2;
    let end_at = p3(r + l2, 0.0, l + r);
    for (name, section, area) in [
        ("rect", rect(2.0, 2.0), 4.0),
        (
            "tube",
            tube(1.0, 0.25),
            core::f64::consts::PI * (1.0 - 0.5625),
        ),
    ] {
        // A plane square to the last piece, 3 inside the end: a trim of 3.
        let trimmed = laid(
            &pieces,
            section.clone(),
            Ends {
                start: End::Square,
                end: End::Plane(across_x(end_at.x - 3.0)),
            },
        )
        .unwrap();
        assert_rel(volume(&made(&trimmed).0), area * (along - 3.0), name);
        // A mitre at the end, with a mate running away upward and the start mitred with one
        // running away backwards-and-down: the planes pass through the axis ends.
        let mitred = laid(
            &pieces,
            section.clone(),
            Ends {
                start: End::Mitre {
                    other: unit(0.0, 0.0, 1.0)
                        .as_vec()
                        .cross(Vec3::X)
                        .normalized()
                        .unwrap(),
                },
                end: End::Mitre { other: UnitVec3::Z },
            },
        )
        .unwrap();
        assert_rel(volume(&made(&mitred).0), area * along, name);
        // Extended past the end by a square plane: the path is run on.
        let longer = laid(
            &pieces,
            section,
            Ends {
                start: End::Square,
                end: End::Plane(across_x(end_at.x + 2.0)),
            },
        )
        .unwrap();
        assert_rel(volume(&made(&longer).0), area * (along + 2.0), name);
    }
}

#[test]
fn ends_that_cross_or_planes_too_far_or_along_the_member_are_refused() {
    let line10 = [line(Point3::ORIGIN, p3(10.0, 0.0, 0.0))];
    let with = |start, end| laid(&line10, rect(2.0, 2.0), Ends { start, end });
    // The start plane at x = 7 and the end plane at x = 3: nothing is left.
    let crossed = with(End::Plane(across_x(7.0)), End::Plane(across_x(3.0))).unwrap();
    assert_eq!(
        with_cx(|cx| member(&crossed, cx)).unwrap_err(),
        FramesError::EndsCross
    );
    assert_eq!(extent(&crossed).unwrap_err(), FramesError::EndsCross);
    // A plane 1e7 away.
    let far = with(End::Square, End::Plane(across_x(1e7))).unwrap();
    assert_eq!(
        with_cx(|cx| member(&far, cx)).unwrap_err(),
        FramesError::TooFar { end: Which::End }
    );
    // A normal 1e-7 from square to the member crosses it only far away: refused as along.
    let grazing = Cut {
        at: p3(5.0, 0.0, 0.0),
        normal: unit(1e-7, 1.0, 0.0),
    };
    assert_eq!(
        with(End::Square, End::Plane(grazing)).unwrap_err(),
        FramesError::CutAlong { end: Which::End }
    );
}

#[test]
fn the_cuts_are_one_boolean_and_square_ends_cost_none() {
    // A body with two slanted ends is one subtraction: its work is the sweep's charge plus one
    // Boolean's. A moved square end adds no Boolean work at all.
    let line10 = [line(Point3::ORIGIN, p3(10.0, 0.0, 0.0))];
    let work = |ends| {
        let m = laid(&line10, rect(4.0, 2.0), ends).unwrap();
        with_cx(|cx| member(&m, cx).unwrap().done.report.work)
    };
    let plain = work(SQUARE);
    let moved = work(Ends {
        start: End::Plane(across_x(1.0)),
        end: End::Plane(across_x(12.0)),
    });
    assert_eq!(plain, moved);
    let slanted = Cut {
        at: p3(9.0, 0.0, 1.0),
        normal: unit(1.0, 0.0, 1.0),
    };
    let one = work(Ends {
        start: End::Square,
        end: End::Plane(slanted),
    });
    assert!(one > plain);
}
