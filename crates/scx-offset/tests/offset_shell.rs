// Written for solidcorex. Apache-2.0.
//! `shell`, `thicken` and `offset_sheet` (research 80 `OF5`): shelled blocks, cylinders and a
//! stepped turned part, and thickened plates, discs and holed plates, each held to its
//! closed-form volume, the check (`Solid`) and equal record bytes on a second run; a wall
//! that does not fit is `WallTooThin` with its room; the lineage of a shell and a thicken.
//!
//! Ported from the pin's `offset/tests.rs` (the block and cylinder shells, the wall with no
//! room, the thin pin, the plate thickened each way and with round corners) and
//! `offset_history.rs` (the shelled cube's and the thickened sheet's lineage), every
//! expectation derived here in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, FaceId, Origin, Touch};
use scx_check::{Class, Scope};
use scx_make::{Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    Join, JoinWhy, OffsetError, OffsetFacesError, OffsetUnsupported, SheetWhy, Thicken,
    offset_sheet, shell, thicken,
};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn bytes(b: &Brep) -> Vec<u8> {
    scx_record::encode(b).unwrap()
}

/// Holds a result to its volume, the check and a second run's bytes.
fn held(run: impl Fn() -> Brep, want: f64) -> Brep {
    let b = run();
    close(vol(&b), want);
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(bytes(&b), bytes(&run()));
    b
}

fn shelled(
    b: &Brep,
    open: &[FaceId],
    t: f64,
) -> Result<scx_brep::op::Done<scx_offset::Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(t), Join::Extend, cx))
}

fn thick(b: &Brep, how: Thicken) -> Result<scx_brep::op::Done<scx_offset::Thickened>, OffsetError> {
    with_cx(|cx| thicken(b, how, Join::Extend, cx))
}

fn block(a: f64, b: f64, c: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(&plain(), [mm(a), mm(b), mm(c)], &doc()).unwrap()
}

fn cylinder(r: f64, h: f64) -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&plain(), mm(r), mm(h), &doc()).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn sheet_of(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    scx_make::sheet(&[region], &plain(), &doc()).unwrap().body
}

fn plate(a: f64, b: f64) -> Brep {
    sheet_of(polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]]), vec![])
}

/// The rounded rectangle `l x h` with corners of radius `r`, counter-clockwise.
fn rounded(l: f64, h: f64, r: f64) -> Vec<Segment> {
    let ccw = Sense::Forward;
    vec![
        Segment::line(p(r, 0.0), p(l - r, 0.0)),
        Segment::arc(p(l - r, r), p(l - r, 0.0), p(l, r), ccw),
        Segment::line(p(l, r), p(l, h - r)),
        Segment::arc(p(l - r, h - r), p(l, h - r), p(l - r, h), ccw),
        Segment::line(p(l - r, h), p(r, h)),
        Segment::arc(p(r, h - r), p(r, h), p(0.0, h - r), ccw),
        Segment::line(p(0.0, h - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), ccw),
    ]
}

/// The least and greatest height of a body's vertices.
fn heights(b: &Brep) -> [f64; 2] {
    b.vertices()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], v| {
            let z = v.point().z;
            [lo.min(z), hi.max(z)]
        })
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

// ---- shell ----

#[test]
fn a_block_shells_to_its_closed_forms() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let top = [m.faces.top];
    for t in [2.0, 1.0, 3.5] {
        // Inward, open at the top: the cavity loses t on the four sides and the bottom.
        held(
            || shelled(&m.body, &top, -t).unwrap().body,
            a * b * c - (a - 2.0 * t) * (b - 2.0 * t) * (c - t),
        );
        // Inward and closed: a void t in from every face.
        held(
            || shelled(&m.body, &[], -t).unwrap().body,
            a * b * c - (a - 2.0 * t) * (b - 2.0 * t) * (c - 2.0 * t),
        );
        // Outward, open at the top: the block is the cavity.
        held(
            || shelled(&m.body, &top, t).unwrap().body,
            (a + 2.0 * t) * (b + 2.0 * t) * (c + t) - a * b * c,
        );
        // Outward and closed.
        held(
            || shelled(&m.body, &[], t).unwrap().body,
            (a + 2.0 * t) * (b + 2.0 * t) * (c + 2.0 * t) - a * b * c,
        );
    }
}

#[test]
fn a_closed_shell_has_a_void_region() {
    let m = block(30.0, 20.0, 10.0);
    let b = shelled(&m.body, &[], -2.0).unwrap().body;
    assert_eq!(b.regions().filter(|r| !r.is_solid()).count(), 2);
    assert_eq!(counts(&b), [12, 24, 16]);
    let open = shelled(&m.body, &[m.faces.top], -2.0).unwrap().body;
    // The open top is the rim: a hole in it, one face fewer than the closed shell.
    assert_eq!(counts(&open), [11, 24, 16]);
    assert_eq!(open.face(m.faces.top).unwrap().loops().len(), 2);
}

#[test]
fn a_block_open_at_two_opposite_faces_is_a_tube() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let open = [m.faces.top, m.faces.bottom];
    held(
        || shelled(&m.body, &open, -2.0).unwrap().body,
        a * b * c - (a - 4.0) * (b - 4.0) * c,
    );
}

/// The L of arms 10 wide in a 20 x 20 square, `h` tall.
fn ell(h: f64) -> Brep {
    let outer = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        scx_make::Span::new(mm(0.0), mm(h)),
        &doc(),
    )
    .unwrap()
    .body
}

fn top_of(b: &Brep, h: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - h).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
fn an_ell_shells_round_its_inside_corner() {
    let b = ell(10.0);
    let top = top_of(&b, 10.0);
    // The cavity is the L inset by 2: 16 x 6 and 6 x 10, 8 deep.
    held(
        || shelled(&b, &[top], -2.0).unwrap().body,
        300.0 * 10.0 - (16.0 * 6.0 + 6.0 * 10.0) * 8.0,
    );
    // Nearer the limit, the inset L of `t` is the square [t, 20 - t]^2 less the part beyond
    // (10 - t, 10 - t): area (20 - 2t)^2 - 10^2, depth 10 - t.
    let (t, w) = (4.5, 20.0 - 2.0 * 4.5);
    held(
        || shelled(&b, &[top], -t).unwrap().body,
        300.0 * 10.0 - (w * w - 100.0) * (10.0 - t),
    );
    // The faces extend (no round), so the inset L is empty from half an arm (5) on: the
    // cavity vanishes rather than changing topology, a typed refusal with no body.
    let e = shelled(&b, &[top], -6.0).unwrap_err();
    assert!(matches!(e, OffsetError::NoSolid), "{e:?}");
}

#[test]
fn a_cylinder_shells_open_at_its_top() {
    let (r, h) = (5.0, 10.0);
    let m = cylinder(r, h);
    let top = [m.faces.top];
    for t in [1.0, 2.5] {
        held(
            || shelled(&m.body, &top, -t).unwrap().body,
            PI * r * r * h - PI * (r - t) * (r - t) * (h - t),
        );
        held(
            || shelled(&m.body, &[], -t).unwrap().body,
            PI * r * r * h - PI * (r - t) * (r - t) * (h - 2.0 * t),
        );
        held(
            || shelled(&m.body, &top, t).unwrap().body,
            PI * (r + t) * (r + t) * (h + t) - PI * r * r * h,
        );
    }
}

/// The turned pin of the pin's thin-feature case: a base of radius 1.5 and height 1 under a
/// pin of radius `pin` and height 2, about the frame's y axis; its bottom disc and pin wall.
fn turned(pin: f64) -> (Brep, FaceId, FaceId) {
    let outer = polygon(&[
        [0.0, 0.0],
        [1.5, 0.0],
        [1.5, 1.0],
        [pin, 1.0],
        [pin, 3.0],
        [0.0, 3.0],
    ]);
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = scx_make::revolve(&region, &plain(), Turn::Full, &doc()).unwrap();
    let face = |i: usize| match m.faces.walls[0][i] {
        Wall::Face(f) => f,
        ref w => panic!("{w:?}"),
    };
    (m.body, face(0), face(3))
}

#[test]
fn a_turned_pin_shells_while_the_wall_fits() {
    let (b, bottom, _) = turned(0.15);
    let t = 0.1;
    // The cavity: the base t in from its wall and its top, the pin t in from its wall and
    // its top, open at the bottom.
    let cavity = PI * (1.5 - t) * (1.5 - t) * (1.0 - t) + PI * (0.15 - t) * (0.15 - t) * 2.0;
    held(
        || shelled(&b, &[bottom], -t).unwrap().body,
        PI * 1.5 * 1.5 + PI * 0.15 * 0.15 * 2.0 - cavity,
    );
}

#[test]
fn a_pin_thinner_than_the_wall_is_wall_too_thin() {
    // The pin's thin-feature case: a wall of 0.18 on a pin of radius 0.15. Taking the pin off,
    // shelling and putting it back is not built: the refusal names the pin and its room.
    let (b, bottom, pin) = turned(0.15);
    let e = shelled(&b, &[bottom], -0.18).unwrap_err();
    let OffsetError::WallTooThin { face, room, asked } = e else {
        panic!("{e:?}")
    };
    assert_eq!(face, Some(pin));
    close(room.mm(), 0.15);
    close(asked.mm(), 0.18);
}

#[test]
fn a_wall_with_no_room() {
    // A 30 x 20 x 10 block open at the top holds walls up to 10 (half its least width, and
    // its height from the bottom alone): 15 does not fit.
    let m = block(30.0, 20.0, 10.0);
    let e = shelled(&m.body, &[m.faces.top], -15.0).unwrap_err();
    let OffsetError::WallTooThin { face, room, asked } = e else {
        panic!("{e:?}")
    };
    assert_eq!(face, None);
    close(room.mm(), 10.0);
    close(asked.mm(), 15.0);
    // A cylinder's wall names the wall face and its radius.
    let c = cylinder(5.0, 30.0);
    let e = shelled(&c.body, &[c.faces.top], -6.0).unwrap_err();
    let OffsetError::WallTooThin { face, room, .. } = e else {
        panic!("{e:?}")
    };
    assert_eq!(face, Some(c.faces.wall));
    close(room.mm(), 5.0);
}

#[test]
fn shell_refusals_are_typed() {
    let m = block(30.0, 20.0, 10.0);
    let all: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    assert!(matches!(
        shelled(&m.body, &all, -1.0),
        Err(OffsetError::AllOpen)
    ));
    for t in [0.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            shelled(&m.body, &[], t),
            Err(OffsetError::Thickness { .. })
        ));
    }
    assert!(matches!(
        shelled(&plate(3.0, 2.0), &[], -1.0),
        Err(OffsetError::NotSolid)
    ));
    assert!(matches!(
        shelled(&m.body, &[m.faces.top, m.faces.top], -1.0),
        Err(OffsetError::Faces(OffsetFacesError::Repeated { .. }))
    ));
    assert!(matches!(
        with_cx(|cx| shell(&m.body, &[], mm(-1.0), Join::Round, cx)),
        Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            why: JoinWhy::Round,
            ..
        }))
    ));
}

#[test]
fn a_shelled_cube_carries_its_lineage() {
    // The pin's `offset_history.rs` case: a 10 cube shelled 1 in, open at the top.
    let m = block(10.0, 10.0, 10.0);
    let done = shelled(&m.body, &[m.faces.top], -1.0).unwrap();
    close(vol(&done.body), 1000.0 - 8.0 * 8.0 * 9.0);
    let closed: Vec<FaceId> = m
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != m.faces.top)
        .collect();
    // Every face of the cube is kept; the open top's boundary changed.
    for f in m.body.faces() {
        assert!(done.body.face(f.id()).is_some());
    }
    assert_eq!(done.changes.faces.touch(m.faces.top), Some(Touch::Boundary));
    // Each new face is the offset of one closed face, each closed face offset once.
    let mut of: Vec<FaceId> = done
        .changes
        .faces
        .created
        .iter()
        .map(|(_, o)| match o.as_slice() {
            [Origin::Offset(Entity::Face(f))] => *f,
            other => panic!("{other:?}"),
        })
        .collect();
    of.sort_unstable();
    assert_eq!(of, closed);
    // All 12 edges of the cube are kept; each new edge offsets one of them.
    for e in m.body.edges() {
        assert!(done.body.edge(e.id()).is_some());
    }
    assert_eq!(done.changes.edges.created.len(), 12);
    assert!(
        done.changes
            .edges
            .created
            .iter()
            .all(|(_, o)| matches!(o.as_slice(), [Origin::Offset(Entity::Edge(_))]))
    );
}

// ---- thicken ----

#[test]
fn a_plate_thickens_each_way() {
    let s = plate(30.0, 20.0);
    let area = 600.0;
    for (how, want, span) in [
        (Thicken::Out(mm(2.0)), 2.0, [0.0, 2.0]),
        (Thicken::In(mm(2.0)), 2.0, [-2.0, 0.0]),
        (
            Thicken::Both {
                out: mm(1.0),
                inside: mm(1.0),
            },
            2.0,
            [-1.0, 1.0],
        ),
        (
            Thicken::Both {
                out: mm(3.0),
                inside: mm(0.5),
            },
            3.5,
            [-0.5, 3.0],
        ),
    ] {
        let b = held(|| thick(&s, how).unwrap().body, area * want);
        assert_eq!(counts(&b), [6, 12, 8]);
        let [lo, hi] = heights(&b);
        close(lo, span[0]);
        close(hi, span[1]);
    }
}

#[test]
fn a_thicken_toward_a_point_takes_that_side() {
    let s = plate(30.0, 20.0);
    for (z, span) in [(4.0, [0.0, 2.0]), (-4.0, [-2.0, 0.0])] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 1.0, z),
            thickness: mm(2.0),
        };
        let b = held(|| thick(&s, how).unwrap().body, 600.0 * 2.0);
        let [lo, hi] = heights(&b);
        close(lo, span[0]);
        close(hi, span[1]);
    }
    let on = Thicken::Toward {
        point: Point3::new(1.0, 1.0, 0.0),
        thickness: mm(2.0),
    };
    assert!(matches!(
        thick(&s, on),
        Err(OffsetError::SideOnPlane { .. })
    ));
}

#[test]
fn a_rounded_plate_thickens_to_its_prism() {
    let (l, h) = (30.0, 40.0);
    for r in [2.0, 6.0, 14.0] {
        let s = sheet_of(rounded(l, h, r), vec![]);
        let area = l * h - (4.0 - PI) * r * r;
        for t in [2.0, 104.0] {
            let b = held(|| thick(&s, Thicken::Out(mm(t))).unwrap().body, area * t);
            assert_eq!(counts(&b), [10, 24, 16]);
        }
    }
}

#[test]
fn a_disc_and_a_holed_plate_thicken() {
    let disc = sheet_of(
        vec![Segment::circle(p(0.0, 0.0), 4.0, Sense::Forward)],
        vec![],
    );
    let b = held(
        || thick(&disc, Thicken::In(mm(3.0))).unwrap().body,
        PI * 16.0 * 3.0,
    );
    assert_eq!(counts(&b), [3, 3, 2]);
    let holed = sheet_of(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]]),
        vec![vec![Segment::circle(p(10.0, 5.0), 3.0, Sense::Reversed)]],
    );
    held(
        || {
            thick(
                &holed,
                Thicken::Both {
                    out: mm(1.5),
                    inside: mm(1.5),
                },
            )
            .unwrap()
            .body
        },
        (200.0 - PI * 9.0) * 3.0,
    );
}

#[test]
fn a_thickened_sheet_carries_its_lineage() {
    // The pin's `offset_history.rs` case: a 10 x 10 sheet thickened 1.
    let s = plate(10.0, 10.0);
    let f = s.faces().next().unwrap().id();
    let done = thick(&s, Thicken::Out(mm(1.0))).unwrap();
    close(vol(&done.body), 100.0);
    assert!(done.body.face(f).is_some());
    let created = &done.changes.faces.created;
    assert_eq!(created.len(), 5);
    let copies = created
        .iter()
        .filter(|(_, o)| o.as_slice() == [Origin::Offset(Entity::Face(f))])
        .count();
    assert_eq!(copies, 1);
    let mut walls: Vec<_> = created
        .iter()
        .filter_map(|(_, o)| match o.as_slice() {
            [Origin::Edge(e)] => Some(*e),
            _ => None,
        })
        .collect();
    walls.sort_unstable();
    let edges: Vec<_> = s.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(walls, edges);
    // Both ways: the sheet's face moves back and is kept.
    let both = thick(
        &s,
        Thicken::Both {
            out: mm(0.5),
            inside: mm(0.5),
        },
    )
    .unwrap();
    assert_eq!(both.changes.faces.touch(f), Some(Touch::Geometry));
}

#[test]
fn thicken_refusals_are_typed() {
    let s = plate(3.0, 2.0);
    for how in [
        Thicken::Out(mm(0.0)),
        Thicken::In(mm(-1.0)),
        Thicken::Out(mm(f64::NAN)),
        Thicken::Both {
            out: mm(1.0),
            inside: mm(-0.5),
        },
    ] {
        assert!(matches!(thick(&s, how), Err(OffsetError::Thickness { .. })));
    }
    let m = block(3.0, 2.0, 1.0);
    assert!(matches!(
        thick(&m.body, Thicken::Out(mm(1.0))),
        Err(OffsetError::NotSheet)
    ));
    let two = {
        let a = Region::new(
            polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap();
        let b = Region::new(
            polygon(&[[2.0, 0.0], [3.0, 0.0], [3.0, 1.0], [2.0, 1.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap();
        scx_make::sheet(&[a, b], &plain(), &doc()).unwrap().body
    };
    assert!(matches!(
        thick(&two, Thicken::Out(mm(1.0))),
        Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
            SheetWhy::Pieces { count: 2 }
        )))
    ));
}

// ---- offset_sheet ----

#[test]
fn offset_sheet_grows_a_solid_and_moves_a_sheet() {
    let m = block(30.0, 20.0, 10.0);
    held(
        || {
            with_cx(|cx| offset_sheet(&m.body, mm(1.5), Join::Extend, cx))
                .unwrap()
                .body
        },
        33.0 * 23.0 * 13.0,
    );
    let s = plate(30.0, 20.0);
    let moved = with_cx(|cx| offset_sheet(&s, mm(-1.5), Join::Extend, cx)).unwrap();
    let [lo, hi] = heights(&moved.body);
    close(lo, -1.5);
    close(hi, -1.5);
    assert_eq!(counts(&moved.body), counts(&s));
}

// ---- open faces whose rim is not one face gaining one hole (research 74 §93, CO14) ----

#[test]
fn a_cube_open_at_two_faces_that_meet() {
    // Replaces the `OpenFacesMeet` refusal this file asserted before CO14 (on purpose): the
    // cavity runs 9 through each open face and 8 across: 1000 - 9 * 8 * 9.
    let m = block(10.0, 10.0, 10.0);
    held(
        || {
            shelled(&m.body, &[m.faces.top, m.faces.sides[0]], -1.0)
                .unwrap()
                .body
        },
        352.0,
    );
}

#[test]
fn a_cylinder_open_at_its_side() {
    // The open side is a closed face with a seam: the cavity is the whole disc between the
    // moved ends, pi 25 (10 - 2); the shell is the two end walls.
    let m = cylinder(5.0, 10.0);
    held(
        || shelled(&m.body, &[m.faces.wall], -1.0).unwrap().body,
        50.0 * PI,
    );
}

#[test]
fn a_rounded_tray_shells_round_its_corners() {
    // 20 x 14 x 10 with corners of radius 2, open at the top, wall 1: the outside
    // 10 (280 - 16 + 4 pi) less the cavity 9 (216 - 4 + pi), corners of radius 1.
    let region = Region::new(rounded(20.0, 14.0, 2.0), vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let m = scx_make::extrude(&region, &plain(), span, &doc()).unwrap();
    held(
        || shelled(&m.body, &[m.faces.end], -1.0).unwrap().body,
        732.0 + 31.0 * PI,
    );
}

/// A full turn of `profile` about the frame's y axis.
fn revolved(profile: Vec<Segment>) -> Brep {
    let region = Region::new(profile, vec![], doc().resolution()).unwrap();
    scx_make::revolve(&region, &plain(), Turn::Full, &doc())
        .unwrap()
        .body
}

#[test]
fn a_cone_open_at_its_base_runs_to_its_moved_apex() {
    // Radius 6, height 8 (sin of the half angle 3/5): the side moved 1 in is the cone whose
    // apex is 5/3 lower, radius 19/4 at the base, 19/3 high; 96 pi less 6859 pi / 144.
    let b = revolved(polygon(&[[0.0, 0.0], [6.0, 0.0], [0.0, 8.0]]));
    let base: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(base.len(), 1);
    held(
        || shelled(&b, &base, -1.0).unwrap().body,
        6965.0 * PI / 144.0,
    );
}

#[test]
fn a_capsule_open_at_its_dome() {
    // A cylinder of radius 5 and height 10 under a half ball: the dome open, wall 1. The
    // cavity is radius 4 from 1 up to 10 and the dome's ball, radius 5, above it, which the
    // cylinder of radius 4 meets at 13: 250 pi + 250 pi / 3 less the cavity.
    let ccw = Sense::Forward;
    let b = revolved(vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::line(p(5.0, 0.0), p(5.0, 10.0)),
        Segment::arc(p(0.0, 10.0), p(5.0, 10.0), p(0.0, 15.0), ccw),
        Segment::line(p(0.0, 15.0), p(0.0, 0.0)),
    ]);
    let dome: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    held(|| shelled(&b, &dome, -1.0).unwrap().body, 124.0 * PI);
}

#[test]
fn walls_that_just_meet_leave_the_body() {
    // 10 x 8 x 6 open at the top, wall 4: the walls at y = 0 and 8 meet in y = 4, the cavity
    // is flat and the body less it is the body.
    let m = block(10.0, 8.0, 6.0);
    let b = held(
        || shelled(&m.body, &[m.faces.top], -4.0).unwrap().body,
        480.0,
    );
    assert_eq!(counts(&b), [6, 12, 8]);
}
