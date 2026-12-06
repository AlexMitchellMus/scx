// Written for solidcorex. Apache-2.0.
//! A hole in a roll flattens to an exact ellipse (the pin's
//! `a_hole_in_a_roll_flattens_to_an_exact_ellipse`, `develop/tests.rs`), through `develop`: a
//! circle of radius `rho` in a roll's parameters (length, angle), on a roll of neutral radius
//! `rn`, lies on `((x - cx) / rho)^2 + ((y - cy rn) / (rho rn))^2 = 1` in the flat, in conic
//! pieces, and the flat panel's area is the rectangle's less the ellipse's `pi rho (rho rn)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_sheetmetal::{
    Aim, BendRule, Material, Outline, Panel, PanelId, Rigid2, RollNeutral, SegMeasure, Sheet,
    SheetParts, Surface, develop,
};

const T: f64 = 2.0;
const K: f64 = 0.5;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::Line {
        start: p(a.0, a.1),
        end: p(b.0, b.1),
    }
}

#[test]
fn a_hole_in_a_roll_is_the_ellipse_of_its_circle_in_conic_pieces() {
    let (r, length, angle) = (40.0, 100.0, 1.5);
    let (centre, rho) = (p(50.0, 0.75), 0.5);
    let outer = vec![
        line((0.0, 0.0), (length, 0.0)),
        line((length, 0.0), (length, angle)),
        line((length, angle), (0.0, angle)),
        line((0.0, angle), (0.0, 0.0)),
    ];
    let east = p(centre.x + rho, centre.y);
    let west = p(centre.x - rho, centre.y);
    let hole = vec![
        Segment::Arc {
            centre,
            start: east,
            end: west,
            sense: Sense::Reversed,
        },
        Segment::Arc {
            centre,
            start: west,
            end: east,
            sense: Sense::Reversed,
        },
    ];
    let panel = Panel {
        name: "roll".into(),
        surface: Surface::Cylinder {
            radius: Length::from_mm(r),
            material: Material::Outside,
        },
        region: Some(Outline::of_segments(outer, vec![hole]).unwrap()),
    };
    let sheet = Sheet::new(
        Length::from_mm(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        SheetParts {
            panels: vec![panel],
            ..SheetParts::default()
        },
    )
    .unwrap();
    let dev = develop(
        &sheet,
        &[(PanelId::new(0), Rigid2::IDENTITY)],
        Aim::default(),
    )
    .unwrap();
    let flat = dev.panel(PanelId::new(0)).unwrap();
    let rn = r + K * T;
    let [ellipse] = flat.outline.holes() else {
        panic!("one hole: {:?}", flat.outline.holes())
    };
    assert_eq!(ellipse.len(), 4, "a quarter turn each: {ellipse:?}");
    for s in ellipse {
        assert!(matches!(s, Segment::Ellipse { .. }), "{s:?}");
        for i in 0..=8 {
            let q = s.at(f64::from(i) / 8.0);
            let e = fmath::powi((q.x - centre.x) / rho, 2)
                + fmath::powi((q.y - centre.y * rn) / (rho * rn), 2);
            assert!((e - 1.0).abs() < 1e-12, "{q:?}: {e}");
        }
    }
    let a = flat.outline.area();
    let want = length * angle * rn - PI * rho * (rho * rn);
    assert!((a.value - want).abs() <= a.within + 1e-9, "{a:?} vs {want}");
}
