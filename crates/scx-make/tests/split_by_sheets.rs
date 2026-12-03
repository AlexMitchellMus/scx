// Written for solidcorex. Apache-2.0.
//! `split_faces` with revolved sheets for tools (81 §12): two cylinder walls cut a block's
//! top in circles and arcs, which neither tool's plane crosses in closed form, so the
//! planar crossings place their meets. Judged against the closed-form areas at every 5
//! degrees of the block's turn, and the cut body against the contract.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanError, BooleanUnsupported, NoItems, SplitUnsupported, Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Turn, revolve_sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::block;

/// The block's turn about z: its own axes `u` and `v`.
struct Turned {
    c: f64,
    s: f64,
}

impl Turned {
    fn new(deg: u32) -> Self {
        let t = f64::from(deg).to_radians();
        Self {
            c: fmath::cos(t),
            s: fmath::sin(t),
        }
    }

    fn at(&self, u: f64, v: f64) -> Point3 {
        Point3::new(self.c * u - self.s * v, self.s * u + self.c * v, 0.0)
    }

    /// The 10 by 10 by 1 block and its top face.
    fn block(&self) -> (Brep, FaceId) {
        let axes = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(self.c, self.s, 0.0),
        )
        .unwrap();
        let made = block(
            &axes,
            [10.0, 10.0, 1.0].map(Length::from_mm),
            &Document::default(),
        )
        .unwrap();
        (made.body, made.faces.top)
    }

    /// The wall of radius `r` about the vertical through `(u, v)`, as a sheet: a strip
    /// revolved by `turn`, its far wall and ends clear of the block. Angles run from `u`
    /// towards `v`.
    fn wall(&self, (u, v): (f64, f64), r: f64, turn: Turn) -> Brep {
        let o = self.at(u, v);
        // y is the revolve axis (z); x is the block's u.
        let axes = Frame::new(
            o,
            Vec3::new(self.s, -self.c, 0.0),
            Vec3::new(self.c, self.s, 0.0),
        )
        .unwrap();
        let p = [[r, -1.0], [r + 30.0, -1.0], [r + 30.0, 3.0], [r, 3.0]];
        let segs = (0..4)
            .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
            .collect();
        let region = Region::new(segs, Vec::new(), Document::default().resolution()).unwrap();
        revolve_sheet(
            &region,
            &axes,
            turn,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    }
}

fn area(body: &Brep, face: FaceId) -> f64 {
    scx_mass::face_area(
        body.face(face).unwrap(),
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The top cut by the walls.
fn cut(
    body: &Brep,
    top: FaceId,
    walls: &[Brep],
) -> Result<scx_brep::op::Done<NoItems>, BooleanError> {
    let tools: Vec<Tool<'_>> = walls
        .iter()
        .map(|w| Tool::Sheet {
            sheet: w,
            facing: w.faces().next().unwrap().id(),
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(body, &[top], &tools, &mut cx)
}

/// The top cut by the walls: its pieces' areas against `want`, and the body checked.
fn assert_cut(what: &str, body: &Brep, top: FaceId, walls: &[Brep], want: &[f64]) {
    let tools: Vec<Tool<'_>> = walls
        .iter()
        .map(|w| Tool::Sheet {
            sheet: w,
            facing: w.faces().next().unwrap().id(),
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done =
        split_faces(body, &[top], &tools, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let pieces = done
        .changes
        .faces
        .split_of(top)
        .map_or_else(|| vec![top], |s| s.pieces.clone());
    let mut got: Vec<f64> = pieces.iter().map(|&p| area(&done.body, p)).collect();
    got.sort_by(f64::total_cmp);
    let mut want = want.to_vec();
    want.sort_by(f64::total_cmp);
    assert_eq!(got.len(), want.len(), "{what}: {got:?} against {want:?}");
    for (g, w) in got.iter().zip(&want) {
        assert!(
            (g - w).abs() <= 1e-6 * w.max(1.0),
            "{what}: {got:?} against {want:?}"
        );
    }
}

#[test]
fn an_arc_ending_on_a_circle_cuts_it_at_any_turn() {
    // The circle of radius 3 about (5, 5), and the arc of radius 3 about a point 3 from it
    // over the third of a turn facing it: the arc's ends lie on the circle, a rounding off
    // it once turned, and are where it cuts the circle. Before, an end a rounding short cut
    // nothing and the arc was dropped as stopping short.
    let lens = 18.0 * fmath::acos(0.5) - 1.5 * 27.0_f64.sqrt();
    for deg in (0..360).step_by(5) {
        let t = Turned::new(deg);
        let (body, top) = t.block();
        for facing in [0.0_f64, 100.0] {
            let a = facing.to_radians();
            let walls = [
                t.wall((5.0, 5.0), 3.0, Turn::Full),
                t.wall(
                    (5.0 + 3.0 * fmath::cos(a), 5.0 + 3.0 * fmath::sin(a)),
                    3.0,
                    Turn::Partial {
                        from: a + 2.0 * PI / 3.0,
                        to: a + 4.0 * PI / 3.0,
                    },
                ),
            ];
            let what = format!("facing {facing} at {deg}");
            assert_cut(
                &what,
                &body,
                top,
                &walls,
                &[lens, 9.0 * PI - lens, 100.0 - 9.0 * PI],
            );
        }
    }
}

#[test]
fn two_crossing_circles_cut_four_pieces_at_any_turn() {
    // Circles of radius 2 two apart. A whole wall's circle has its seam's point on it, the
    // cut's two ends a rounding apart once turned: it is still the whole circle, not the
    // hairline arc between, whose crossings were lost.
    let lens = 8.0 * PI / 3.0 - 12.0_f64.sqrt();
    for deg in (0..360).step_by(5) {
        let t = Turned::new(deg);
        let (body, top) = t.block();
        let a = 17.0_f64.to_radians();
        let (ca, sa) = (fmath::cos(a), fmath::sin(a));
        let walls = [
            t.wall((5.0 - ca, 5.0 - sa), 2.0, Turn::Full),
            t.wall((5.0 + ca, 5.0 + sa), 2.0, Turn::Full),
        ];
        let rest = 4.0 * PI - lens;
        assert_cut(
            &format!("at {deg}"),
            &body,
            top,
            &walls,
            &[lens, rest, rest, 100.0 - 8.0 * PI + lens],
        );
    }
}

#[test]
fn touching_circles_are_not_answered_yet() {
    // Two walls whose circles touch, outside or inside: stage 5 traced them wrong or not at
    // all at most turns of a 17 degree touch (81 §12), so the split is refused rather than
    // answered wrong, at every turn and direction.
    for deg in (0..360).step_by(5) {
        let t = Turned::new(deg);
        let (body, top) = t.block();
        for dir in [0.0_f64, 17.0, 45.0] {
            let (c, s) = (fmath::cos(dir.to_radians()), fmath::sin(dir.to_radians()));
            let outside = [
                t.wall((5.0 - 1.5 * c, 5.0 - 1.5 * s), 1.5, Turn::Full),
                t.wall((5.0 + 2.0 * c, 5.0 + 2.0 * s), 2.0, Turn::Full),
            ];
            let inside = [
                t.wall((5.0, 5.0), 4.0, Turn::Full),
                t.wall((5.0 + 3.0 * c, 5.0 + 3.0 * s), 1.0, Turn::Full),
            ];
            for walls in [outside, inside] {
                assert_eq!(
                    cut(&body, top, &walls).err(),
                    Some(BooleanError::Unsupported(BooleanUnsupported::Split(
                        SplitUnsupported::Touching {
                            tools: [0, 1],
                            face: top
                        }
                    ))),
                    "{dir} at {deg}"
                );
            }
        }
    }
}
