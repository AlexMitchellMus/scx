// Written for solidcorex. Apache-2.0.
//! brep-bench nurbs/drum-in-a-nurbs-sleeve (row `BB8`): a drum united with a sleeve round its
//! middle whose bore is the drum's own cylinder written as a rational NURBS net, its seam a
//! quarter turn from the drum's. The bore goes all the way round, so its reading as the
//! cylinder is not open: the band where the two walls are one is walked into the net's uv and
//! cut at the net's seam (`scx-boolean`'s `reading`). Closed forms: the union is the drum with
//! a ring round it, `pi (25 * 10 + (49 - 25) * 6)`; the area is the drum's less the band plus
//! the ring's outer wall and two annuli.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Bound;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The upright cylinder of radius `r` from `z0` to `z1`.
fn drum(r: f64, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    scx_make::cylinder(
        &at(z0),
        Length::from_mm(r),
        Length::from_mm(z1 - z0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The slug the sleeve's bore is cut by: the radius-5 cylinder from z = 2 to 8 as a rational
/// quadratic net, sewn from its two halves and the discs at its rims.
fn slug() -> Brep {
    let doc = Document::default();
    let c: [[f64; 2]; 9] = [
        [0.0, 5.0],
        [-5.0, 5.0],
        [-5.0, 0.0],
        [-5.0, -5.0],
        [0.0, -5.0],
        [5.0, -5.0],
        [5.0, 0.0],
        [5.0, 5.0],
        [0.0, 5.0],
    ];
    let wt = |i: usize| if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
    let pts: Vec<[f64; 3]> = c
        .iter()
        .flat_map(|p| [[p[0], p[1], 2.0], [p[0], p[1], 8.0]])
        .collect();
    let w: Vec<f64> = (0..9).flat_map(|i| [wt(i), wt(i)]).collect();
    let ku = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let bore = NurbsSurface::new(
        ku,
        kv,
        Net::new(9, 2, pts).unwrap(),
        Some(Net::new(9, 2, w).unwrap()),
    )
    .unwrap();
    let half = |u0: f64, u1: f64| {
        let b = Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap();
        scx_make::nurbs_sheet(
            bore.clone(),
            Some(&Bound::Box(b)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let disc = |z: f64| {
        let (top, bottom) = (Point2::new(0.0, 5.0), Point2::new(0.0, -5.0));
        let o = Point2::new(0.0, 0.0);
        let region = Region::new(
            vec![
                Segment::arc(o, top, bottom, Sense::Forward),
                Segment::arc(o, bottom, top, Sense::Forward),
            ],
            Vec::new(),
            doc.resolution(),
        )
        .unwrap();
        scx_make::sheet(&[region], &at(z), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let sheets = [half(0.0, 0.5), half(0.5, 1.0), disc(2.0), disc(8.0)];
    let refs: Vec<&Brep> = sheets.iter().collect();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_stitch::stitch(&refs, scx_stitch::Want::Solid, &mut cx)
        .unwrap()
        .done
        .body
}

#[test]
fn a_drum_in_a_sleeve_whose_bore_is_its_cylinder_as_a_net_is_united() {
    let sleeve = run(&drum(7.0, 2.0, 8.0), &slug(), BooleanOp::Subtract);
    let body = run(&drum(5.0, 0.0, 10.0), &sleeve, BooleanOp::Union);
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let v = PI * (25.0 * 10.0 + 24.0 * 6.0);
    // drum: 2 caps + wall outside the band; ring: outer wall + two annuli
    let a = PI * (2.0 * 25.0 + 10.0 * 4.0 + 14.0 * 6.0 + 2.0 * 24.0);
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} want {v}",
        m.volume
    );
    assert!((m.area - a).abs() <= 1e-9 * a, "area {} want {a}", m.area);
}
