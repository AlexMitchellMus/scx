// Written for solidcorex. Apache-2.0.
//! A modelled M100 thread (research 80, PF34): a pitch-6 trapezoid, 0.8 to 5 mm across,
//! swept `turns` turns about a 47.5 shaft by `sweep_helix` and united with it, then checked
//! at import scope. The union and the check grew faster than the turns (a face's joins each
//! rewrote all its uses; each edge read its whole helix curve; a reversed iso row went to the
//! search): the check's work is held here, since it is counted in units, not time.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};

/// The thread of `turns` turns and the shaft, united, and the import check's findings.
fn thread(turns: f64) -> (Brep, scx_check::Findings) {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [p(47.0, -2.5), p(50.0, -0.4), p(50.0, 0.4), p(47.0, 2.5)];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let o = Point3::new(0.0, 0.0, 0.0);
    let plane = Frame::new(o, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let h = Helix {
        pitch: 6.0,
        turns,
        law: &[],
        continuous_flanks: true,
    };
    let z = Vec3::new(0.0, 0.0, 1.0);
    let thread = sweep_helix(&region, &plane, o, z, &h, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let base = Frame::new(Point3::new(0.0, 0.0, -6.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let height = Length::from_mm(6.0 * turns + 12.0);
    let shaft = scx_make::cylinder(
        &base,
        Length::from_mm(47.5),
        height,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let u = boolean(&shaft, &thread, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let f = scx_check::check(&u, &mut cx, Scope::Import).unwrap();
    (u, f)
}

#[test]
fn a_two_turn_thread_on_its_shaft_is_one_clean_solid_checked_in_little_work() {
    let (u, f) = thread(2.0);
    assert_eq!(u.faces().count(), 8);
    assert_eq!(f.class, Class::Solid);
    assert!(f.list.is_empty(), "{:?}", f.list);
    // PF523: every radial order at the fins' meeting edges is decided (the screw walls'
    // interval normals); main left 8 undecided at 2 turns.
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    // 2512 units here; main before PF34 spent 11922 (each wall's intersection edge searched).
    assert!(f.spent.work <= 3000, "{:?}", f.spent);
}

#[test]
#[ignore = "slow tier: a 16-turn thread; cargo test -p scx-paths -- --ignored"]
fn a_sixteen_turn_thread_is_checked_in_work_linear_in_the_turns() {
    let (u, f) = thread(16.0);
    assert_eq!(u.faces().count(), 8);
    assert_eq!(f.class, Class::Solid);
    assert!(f.list.is_empty(), "{:?}", f.list);
    // PF523: every radial order at the fins' meeting edges is decided (the screw walls'
    // interval normals); main left 8 undecided at 2 turns. Since the thread's helices run all
    // 16 turns as one edge each (`PF1713`), two orders are left undecided (`Why::Enclosure`)
    // until the radial certificate's pieces follow the edge's turning (`PF1727`).
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    // 18296 units here (about 1150 a turn, as at 2 turns); main before PF34 spent 93596.
    assert!(f.spent.work <= 21_000, "{:?}", f.spent);
}
