// Written for solidcorex. Apache-2.0.
//! Row PF1093: the 17118 cylinder-cylinder wedges.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::{CurveBound, End, Ends, Rim};
use scx_surface::{Cylinder, Surface};

fn w1() -> [(Surface, Extent2d); 2] {
    let fa = Frame::from_axes(
        Point3::new(
            15.896836292505446,
            -2.886579864025407e-15,
            3.198560129546154,
        ),
        Vec3::new(0.6724985119639525, -0.21850801222441063, 0.7071067811865522),
        Vec3::new(
            -0.7246170400674514,
            2.0122792321330962e-15,
            0.6891517577746472,
        ),
    )
    .unwrap();
    let fb = Frame::from_axes(
        Point3::new(17.414335107522703, 3.6221115476085397, 6.292893218813445),
        Vec3::new(0.6724985119639573, 0.21850801222441057, 0.7071067811865475),
        Vec3::new(
            -0.6724985119639573,
            -0.21850801222441057,
            0.7071067811865475,
        ),
    )
    .unwrap();
    let a = Cylinder::new(fa, Length::from_mm(5.000000000000027), Sense::Forward).unwrap();
    let b = Cylinder::new(fb, Length::from_mm(1.0000000000000013), Sense::Forward).unwrap();
    let ea = Extent2d::from_corners(
        Point2::new(-3.996802888650564e-15, 4.3640364758540695),
        Point2::new(2.276013638731952, 13.44537811880757),
    )
    .unwrap();
    let eb = Extent2d::from_corners(
        Point2::new(6.194497490286142, 4.319798997512813),
        Point2::new(6.838698367412073, 12.62779313464477),
    )
    .unwrap();
    [(Surface::Cylinder(a), ea), (Surface::Cylinder(b), eb)]
}

/// The common perpendicular's foot between the axes, where the cylinders touch inside
/// one another (axis distance `5 - 1` within 1e-13): the wedge's u-max rim passes through it.
const P: Point3 = Point3::new(9.629114587455655, 1.0925400611221887, 15.89297206540153);

fn traced(swap: bool) -> scx_ssi::general::Traced {
    let [(a, ea), (b, eb)] = w1();
    let acc = [
        Accuracy::new(Length::from_mm(4e-5)).unwrap(),
        Accuracy::new(Length::from_mm(4.000000008307318e-5)).unwrap(),
    ];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let mut budget = Budget::new(10_000_000);
    let within = Length::from_mm(5e-6);
    let stop = Stop::new();
    let (t, owed) = if swap {
        scx_ssi::general::intersect_sampled(&b, &eb, &a, &ea, acc, res, within, &mut budget, &stop)
    } else {
        scx_ssi::general::intersect_sampled(&a, &ea, &b, &eb, acc, res, within, &mut budget, &stop)
    }
    .unwrap();
    assert_eq!(owed, None, "the field path answers it, certified");
    t
}

/// Row PF1093: the 17118 wedge w1 (r5 wedge face against r1 groove face, axes 12.9 degrees
/// apart, touching inside at `P` on the wedge's rim). The two surfaces stay within the
/// coincidence over a sliver from `P` to the groove's v-max rim, 0.0126 mm wide there; its
/// two curves are one curve, as the pin answers it: rim to rim, from `P` on the wedge's rim
/// to the groove's rim, certified to the intersection. With the wedge first, the wedge is the
/// field side; the other order (the groove the field side, the node on the net side's rim)
/// is still refused (see `coord/test-gaps.md`).
#[test]
fn w1_is_one_certified_curve() {
    {
        let swap = false;
        let t = traced(swap);
        assert!(t.nodes.is_empty() && t.touches.is_empty(), "{swap}: {t:?}");
        let [b] = &t.branches[..] else {
            panic!("{swap}: {} branches", t.branches.len());
        };
        let (wedge, groove) = if swap {
            (Rim::B, Rim::A)
        } else {
            (Rim::A, Rim::B)
        };
        let (lo, hi) = b.curve.knot_vector().ends();
        let [x, y, z] = b.curve.point(lo, Approach::Above).unwrap();
        let start = Point3::new(x, y, z);
        let [x, y, z] = b.curve.point(hi, Approach::Below).unwrap();
        let end = Point3::new(x, y, z);
        let ends = |s: End, e: End, p: Point3, q: Point3| {
            s == End::Rim(wedge)
                && e == End::Rim(groove)
                && (p - P).length() < 1e-5
                && (q - P).length() > 0.04
        };
        assert!(
            match b.ends {
                Ends::Open { start: s, end: e } => ends(s, e, start, end) || ends(e, s, end, start),
                Ends::Closed => false,
            },
            "{swap}: {:?} {start:?} {end:?}",
            b.ends
        );
        assert!(
            matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 4e-5),
            "{swap}: {:?}",
            b.certificate
        );
    }
}
