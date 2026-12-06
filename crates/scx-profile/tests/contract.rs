// Written for solidcorex. Apache-2.0.
//! PF1593 contract: every shape of the pin's `cad_values::Seg2` is held losslessly in
//! scx-profile and read back as the same plain numbers, to the bit.

use core::f64::consts::TAU;

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_profile::{Bezier, Loop2, Region2, Seg2, SketchPlane};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The numbers a segment holds, in the pin's field order.
fn numbers(s: &Seg2) -> Vec<u64> {
    let pt = |q: Point2| [q.x.to_bits(), q.y.to_bits()];
    match *s {
        Seg2::Line { a, b } => [pt(a), pt(b)].concat(),
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => [
            pt(centre).to_vec(),
            vec![radius.to_bits(), start.to_bits(), sweep.to_bits()],
        ]
        .concat(),
        Seg2::Cubic { p0, p1, p2, p3 } => [pt(p0), pt(p1), pt(p2), pt(p3)].concat(),
        Seg2::Conic { a, apex, b, w } => [
            pt(a).to_vec(),
            pt(apex).to_vec(),
            pt(b).to_vec(),
            vec![w.to_bits()],
        ]
        .concat(),
        Seg2::Bezier(ref b) => b.controls().iter().flat_map(|&q| pt(q)).collect(),
    }
}

#[test]
fn every_pin_segment_shape_is_held_to_the_bit() {
    // awkward numbers: -0, subnormal, huge, an inexact decimal
    let odd = [-0.0, 5e-324, 1e300, 0.1 + 0.2];
    let given: Vec<(Seg2, Vec<u64>)> = vec![
        (
            Seg2::Line {
                a: p(odd[0], odd[1]),
                b: p(odd[2], odd[3]),
            },
            [odd[0], odd[1], odd[2], odd[3]].map(f64::to_bits).to_vec(),
        ),
        (
            // a whole circle keeps its seam angle and its sweep as given
            Seg2::Arc {
                centre: p(1.0, -2.0),
                radius: 3.0,
                start: 2.5,
                sweep: -TAU,
            },
            [1.0, -2.0, 3.0, 2.5, -TAU].map(f64::to_bits).to_vec(),
        ),
        (
            Seg2::Arc {
                centre: p(0.0, 0.0),
                radius: 0.1,
                start: -0.0,
                sweep: 1e-17,
            },
            [0.0, 0.0, 0.1, -0.0, 1e-17].map(f64::to_bits).to_vec(),
        ),
        (
            Seg2::Cubic {
                p0: p(0.0, 0.0),
                p1: p(1.0, 2.0),
                p2: p(3.0, 2.0),
                p3: p(4.0, odd[3]),
            },
            [0.0, 0.0, 1.0, 2.0, 3.0, 2.0, 4.0, odd[3]]
                .map(f64::to_bits)
                .to_vec(),
        ),
    ];
    for (s, want) in &given {
        assert_eq!(&numbers(s), want, "{s:?}");
    }
    // a conic of any weight: ellipse, parabola, hyperbola, extremes and any value
    for w in [1e-9, 0.5, 1.0, 2.0, 1e9, 0.0, -1.0, f64::NAN] {
        let s = Seg2::Conic {
            a: p(1.0, 0.0),
            apex: p(1.0, 1.0),
            b: p(0.0, 1.0),
            w,
        };
        let Seg2::Conic { w: kept, .. } = s else {
            panic!("a conic");
        };
        assert_eq!(kept.to_bits(), w.to_bits());
        assert_eq!(numbers(&s).len(), 7);
    }
    // a Bezier of degree 4 to 9 keeps its degree and controls
    for n in 4_u32..=9 {
        let pts: Vec<Point2> = (0..=n)
            .map(|i| p(f64::from(i) * 0.1, f64::from((i * 7) % 5)))
            .collect();
        let b = Bezier::new(&pts).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(b.degree(), n as usize);
        let want: Vec<u64> = pts
            .iter()
            .flat_map(|q| [q.x.to_bits(), q.y.to_bits()])
            .collect();
        assert_eq!(numbers(&Seg2::Bezier(b)), want, "degree {n}");
    }
}

#[test]
fn regions_and_planes_are_held_to_the_bit() {
    let lp = Loop2 {
        segs: vec![Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: 1.0,
            start: 0.75,
            sweep: TAU,
        }],
    };
    let r = Region2::new(lp.clone(), vec![lp.reversed(), Loop2::default()]);
    assert_eq!(r.outer, lp);
    assert_eq!(r.holes.len(), 2);
    let plane = SketchPlane::new(
        Point3::new(-0.0, 1e300, 5e-324),
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.8, 0.6, 0.0),
    );
    let bits = |v: [f64; 3]| v.map(f64::to_bits);
    assert_eq!(
        bits([plane.origin.x, plane.origin.y, plane.origin.z]),
        bits([-0.0, 1e300, 5e-324])
    );
    assert_eq!(
        bits([plane.x.x, plane.x.y, plane.x.z]),
        bits([0.6, 0.8, 0.0])
    );
    assert_eq!(
        bits([plane.y.x, plane.y.y, plane.y.z]),
        bits([-0.8, 0.6, 0.0])
    );
}
