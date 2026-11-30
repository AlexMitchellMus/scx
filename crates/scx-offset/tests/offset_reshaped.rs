// Written for solidcorex. Apache-2.0.
//! Offsets whose topology changes (research 80 `OF9`): a boss on a block the wall reaches
//! through, a holed plate offset whole whose hole opens into a notch, held to closed forms,
//! the check and equal record bytes on a second run; the curved cases that stay refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_sheet, shell};
use scx_offset::{OffsetError, OffsetUnsupported};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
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
fn bx(lo: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(&at(lo), s.map(mm), &Document::default())
        .unwrap()
        .body
}
fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&at(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}
fn cone(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    scx_make::cone(&at(o), [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}
fn plane(b: &Brep, n: [f64; 3], d: f64) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (z.cross(n)).length() < 1e-9
                    && ((p.frame().origin() - Point3::ORIGIN).dot(n) - d).abs() < 1e-7
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn held(run: impl Fn() -> Brep, want: f64) {
    let a = run();
    let v = vol(&a);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&a, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&run()).unwrap()
    );
}

fn block_with_boss(w: f64) -> Brep {
    let block = bx([0.0; 3], [30.0, 20.0, 10.0]);
    op(
        &block,
        &bx([14.0, 9.0, 10.0], [w, w, 3.0]),
        BooleanOp::Union,
    )
}

#[test]
fn a_boss_the_wall_reaches_through_stays_solid() {
    // The 2 x 2 boss is within 1.2 of its sides everywhere: the cavity is the block's.
    let b = block_with_boss(2.0);
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-1.2), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, 6000.0 + 12.0 - 27.6 * 17.6 * 7.6);
}

#[test]
fn a_boss_wider_than_the_wall_keeps_its_cavity() {
    // The 3 x 3 boss holds a 0.6 x 0.6 x 3 cavity over the block's: no boss is taken off.
    let b = block_with_boss(3.0);
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-1.2), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, 6000.0 + 27.0 - 27.6 * 17.6 * 7.6 - 0.36 * 3.0);
}

fn holed_plate() -> Brep {
    op(
        &bx([0.0; 3], [30.0, 20.0, 6.0]),
        &cyl([15.0, 2.5, -1.0], 1.5, 8.0),
        BooleanOp::Subtract,
    )
}

/// The 27 x 17 x 3 plate less the hole's offset disc r 3, its centre 1 behind the moved front.
fn notched() -> f64 {
    let (r, d) = (3.0_f64, 1.0_f64);
    let segment = r * r * scx_num::fmath::acos(d / r) - d * (r * r - d * d).sqrt();
    (27.0 * 17.0 - (std::f64::consts::PI * r * r - segment)) * 3.0
}

#[test]
fn a_hole_offset_through_the_plates_front_opens_a_notch() {
    let p = holed_plate();
    let run = || {
        with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, notched());
    // Every face of the result is the offset of a face of the plate.
    let done = with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx)).unwrap();
    for f in done.body.faces() {
        assert!(
            done.changes
                .faces
                .origins(f.id())
                .is_some_and(|o| !o.as_slice().is_empty()),
            "{:?}",
            f.id()
        );
    }
}

#[test]
fn a_second_hole_offset_whole_stays_a_hole() {
    let p = op(
        &holed_plate(),
        &cyl([15.0, 12.0, -1.0], 1.0, 8.0),
        BooleanOp::Subtract,
    );
    let run = || {
        with_cx(|cx| offset_sheet(&p, mm(-1.5), Join::Extend, cx))
            .unwrap()
            .body
    };
    held(run, notched() - std::f64::consts::PI * 2.5 * 2.5 * 3.0);
}

fn changes_topology(r: &Result<scx_brep::op::Done<scx_offset::Shelled>, OffsetError>) -> bool {
    matches!(
        r,
        Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges { .. }
        ))
    )
}

#[test]
fn curved_topology_changes_stay_refused() {
    // The slotted frustum's lens face vanishes at t = 1; the ledge frustum's walls are tangent
    // to its cone. Neither is built yet (research 80 `OF9 as built`, Open): a refusal by name.
    let slotted = op(
        &cone([0.0; 3], 10.0, 4.0, 20.0),
        &bx([-20.0, 6.8, -1.0], [40.0, 20.0, 11.0]),
        BooleanOp::Subtract,
    );
    assert!(changes_topology(&with_cx(|cx| shell(
        &slotted,
        &[],
        mm(-1.0),
        Join::Extend,
        cx
    ))));
    let (tan, r0, h, len) = (0.017_455_064_928_217_585_f64, 27.5, 30.0, 69.94);
    let ledge = op(
        &op(
            &cone([0.0; 3], r0, r0 + h * tan, h),
            &cyl([0.0, 0.0, -h], r0, h),
            BooleanOp::Union,
        ),
        &bx([-r0, 0.0, -h], [2.0 * r0, len, h]),
        BooleanOp::Union,
    );
    let open = [
        plane(&ledge, [0.0, 1.0, 0.0], len),
        plane(&ledge, [0.0, 0.0, 1.0], h),
    ];
    assert!(changes_topology(&with_cx(|cx| shell(
        &ledge,
        &open,
        mm(-1.0),
        Join::Extend,
        cx
    ))));
}
