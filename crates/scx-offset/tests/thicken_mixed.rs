// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet of spline faces on several surfaces, or beside a face of another kind
//! (research 88 row `PF715`; the pin's shell executive thickens any sheet): the roof of two
//! flat B-spline patches meeting at a right-angled ridge, against its closed-form volume.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::SQRT_2;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

type P3 = [f64; 3];

fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let class = scx_check::check(
        b,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Import,
    )
    .unwrap()
    .class;
    assert_eq!(class, Class::Solid);
}

/// A flat bilinear B-spline patch on its four corners (`u` from the first pair to the second).
fn flat(corners: [P3; 4]) -> Brep {
    let s = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 2, corners.to_vec()).unwrap(),
        None,
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn stitched(parts: &[&Brep]) -> Brep {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    stitch(parts, Want::Sheets, &mut cx).unwrap().done.body
}

/// The ridge runs along x at height 5; each slope falls 5 to an eave 5 off it, so the two
/// faces meet at a right angle.
const LONG: f64 = 10.0;

fn roof_of(a: &Brep) -> Brep {
    let b = flat([
        [0.0, 5.0, 0.0],
        [0.0, 0.0, 5.0],
        [LONG, 5.0, 0.0],
        [LONG, 0.0, 5.0],
    ]);
    let s = stitched(&[a, &b]);
    assert_eq!((s.faces().len(), s.edges().len()), (2, 7));
    s
}

/// Both slopes flat B-spline patches, on two surfaces.
fn roof() -> Brep {
    roof_of(&flat([
        [0.0, 0.0, 5.0],
        [0.0, -5.0, 0.0],
        [LONG, 0.0, 5.0],
        [LONG, -5.0, 0.0],
    ]))
}

/// The first slope a plane face, the second a flat B-spline patch.
fn plane_and_spline_roof() -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(0.0, 1.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Bound::Box(Extent2d::from_bounds(0.0, 0.0, LONG, 5.0 * SQRT_2).unwrap());
    let a = face(
        &Surface::Plane(Plane::new(f)),
        &b,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    roof_of(&a)
}

/// The roof thickened `d` toward `side`: two slabs of the slopes' width, square to them
/// (their walls are square to the faces), with the right-angled kite `d^2` added on the
/// ridge's outer side (the offsets extended to their meet) or taken off its inner side.
fn roof_volume(d: f64, outer: bool) -> f64 {
    let slab = 2.0 * 5.0 * SQRT_2 * d;
    let kite = d * d;
    LONG * if outer { slab + kite } else { slab - kite }
}

fn toward(z: f64, d: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(5.0, 0.0, z),
        thickness: Length::from_mm(d),
    }
}

/// Thickened under the ridge, the slabs' offsets meet inside both faces: a solid of eight
/// faces (the walls at each end are one plane across the crease) of the closed-form volume.
fn inward_holds(sheet: &Brep) {
    let d = 0.5;
    let b = thick(sheet, toward(-100.0, d)).unwrap();
    sound(&b);
    assert_eq!(b.faces().len(), 8);
    let (got, want) = (vol(&b), roof_volume(d, false));
    assert!((got - want).abs() <= 1e-8 * want, "{got} vs {want}");
}

#[test]
fn roof_of_two_spline_surfaces_thickened_inward_has_its_volume() {
    inward_holds(&roof());
}

#[test]
fn roof_of_a_plane_and_a_spline_thickened_inward_has_its_volume() {
    inward_holds(&plane_and_spline_roof());
}

/// Thickened over the ridge, the offsets meet past the faces' nets, which are not extended
/// yet: the crease is refused (the pin extends them, `shell_options`' extended convex edges).
#[test]
fn roof_of_two_spline_surfaces_thickened_outward_is_refused_at_its_crease() {
    let e = thick(&roof(), toward(100.0, 0.5)).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Crease { .. }))
        ),
        "{e:?}"
    );
}
