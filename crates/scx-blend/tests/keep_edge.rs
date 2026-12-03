// Written for solidcorex. Apache-2.0.
//! The keep-edge round's measurements (row `LP1-NG6`), each against a hand-worked value.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use scx_blend::keep_edge::{
    KeepEdgeError, Lean, PrismEnd, Section, TopEdge, cylinder_is_upright, plane_end, prism_span,
    unit_between,
};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3};

fn u(x: f64, y: f64, z: f64) -> UnitVec3 {
    scx_num::vector3d::Vec3::new(x, y, z).normalized().unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn a_square_wall_gives_the_closed_form_section() {
    // A square wall of height 1 on a floor, radius 2: c = sqrt(4 - 1) = sqrt(3), and the arc
    // sweeps atan2(sqrt 3, 1) = pi/3 (the centre is at height 2, the top edge at 1).
    let lean = Lean { wx: 0.0, wy: 1.0 };
    let s = Section::new(1.0, lean, 2.0).unwrap();
    assert!((s.h - 1.0).abs() < 1e-15 && s.tx == 0.0);
    assert!((s.c - 3f64.sqrt()).abs() < 1e-12);
    assert!((s.cx - 3f64.sqrt()).abs() < 1e-12);
    assert!((s.theta - FRAC_PI_3).abs() < 1e-12);
    assert!(s.clears_wall(lean, 2.0, 1e-9));
}

#[test]
fn a_leaning_wall_puts_the_top_edge_off_the_foot() {
    // wx, wy = 0.6, 0.8 and the top edge 1 up the wall: (tx, h) = (0.6, 0.8); with r = 1,
    // c^2 = 1 - 0.2^2 = 0.96 and the angle is atan2(c, 0.2).
    let lean = Lean { wx: 0.6, wy: 0.8 };
    let s = Section::new(1.0, lean, 1.0).unwrap();
    assert!((s.h - 0.8).abs() < 1e-15 && (s.tx - 0.6).abs() < 1e-15);
    assert!((s.c - 0.96f64.sqrt()).abs() < 1e-12);
    assert!((s.cx - (0.6 + 0.96f64.sqrt())).abs() < 1e-12);
    assert!((s.theta - fmath::atan2(0.96f64.sqrt(), 0.2)).abs() < 1e-12);
    assert!(s.clears_wall(lean, 1.0, 1e-9));
}

#[test]
fn the_wall_as_high_as_the_diameter_is_the_half_circle_and_a_higher_one_has_none() {
    let lean = Lean { wx: 0.0, wy: 1.0 };
    // h = 2r: c = 0, the arc runs half way round.
    let s = Section::new(4.0, lean, 2.0).unwrap();
    assert!(s.c == 0.0 && (s.theta - PI).abs() < 1e-15);
    for (length, r) in [
        (5.0, 2.0),
        (-0.5, 2.0),
        (1.0, 0.0),
        (1.0, -2.0),
        (f64::NAN, 2.0),
    ] {
        assert_eq!(Section::new(length, lean, r), Err(KeepEdgeError::NoCircle));
    }
}

#[test]
fn the_arc_clears_the_wall_exactly_where_its_least_distance_is_not_below_the_tolerance() {
    // The least signed distance over the arc, by dense sampling (a truth independent of the
    // closed form); the check flips between a tolerance just under it and just over.
    // Leans: upright, away, and overhanging (the arc's least is then inside it).
    for (length, wx, wy, r) in [
        (1.0, 0.0, 1.0, 2.0),
        (1.0, 0.8, 0.6, 1.0),
        (1.4, -0.6, 0.8, 1.0),
        (1.9, -0.6, 0.8, 1.0),
        (1.0, -0.28, 0.96, 0.7),
        (0.9, 0.28, 0.96, 0.7),
    ] {
        let lean = Lean { wx, wy };
        let s = Section::new(length, lean, r).unwrap();
        let n = 200_000;
        let least = (0..=n)
            .map(|i| {
                let a = -FRAC_PI_2 - s.theta * f64::from(i) / f64::from(n);
                (s.cx + r * fmath::cos(a)) * wy - (r + r * fmath::sin(a)) * wx
            })
            .fold(f64::INFINITY, f64::min);
        assert!(
            s.clears_wall(lean, r, -least + 1e-6),
            "{length} {wx} {wy}: {least}"
        );
        assert!(
            !s.clears_wall(lean, r, -least - 1e-6),
            "{length} {wx} {wy}: {least}"
        );
    }
    // The overhanging arc crosses the wall: its least is negative at 1.9 up the wall.
    let lean = Lean { wx: -0.6, wy: 0.8 };
    let s = Section::new(1.9, lean, 1.0).unwrap();
    assert!(!s.clears_wall(lean, 1.0, 1e-9));
}

#[test]
fn the_wall_is_concave_only_when_it_rises_off_the_floor() {
    let (f, nf) = (u(1.0, 0.0, 0.0), u(0.0, 0.0, 1.0));
    let lean = Lean::new(f, u(0.0, 0.0, 1.0), nf, u(1.0, 0.0, 0.0)).unwrap();
    assert_eq!(lean, Lean { wx: 0.0, wy: 1.0 });
    // Falling away from the floor, or the floor running into the wall's outer side.
    assert_eq!(
        Lean::new(f, u(0.0, 0.0, -1.0), nf, u(1.0, 0.0, 0.0)),
        Err(KeepEdgeError::NotConcave)
    );
    assert_eq!(
        Lean::new(f, u(0.0, 0.0, 1.0), nf, u(-1.0, 0.0, 0.0)),
        Err(KeepEdgeError::NotConcave)
    );
    // A wall leaning 3-4-5 over the floor reads (0.6, 0.8).
    let lean = Lean::new(f, u(0.6, 0.0, 0.8), nf, u(1.0, 0.0, 0.0)).unwrap();
    assert!((lean.wx - 0.6).abs() < 1e-15 && (lean.wy - 0.8).abs() < 1e-15);
}

#[test]
fn heights_and_the_top_edge_are_read_up_the_wall() {
    let (a, w) = (p(0.0, 0.0, 0.0), u(0.0, 0.0, 1.0));
    assert!((Lean { wx: 0.0, wy: 1.0 }.height(a, p(0.0, 7.0, 2.5), w) - 2.5).abs() < 1e-15);
    assert!((Lean { wx: 0.6, wy: 0.8 }.height(a, p(0.0, 7.0, 2.5), w) - 2.0).abs() < 1e-15);

    let along = u(0.0, 1.0, 0.0);
    let t = TopEdge::new(a, p(1.0, 0.0, 2.0), p(1.0, 5.0, 2.0), w, along).unwrap();
    assert_eq!((t.length, t.level, t.parallel), (2.0, 2.0, true));
    let t = TopEdge::new(a, p(1.0, 0.0, 2.0), p(1.0, 5.0, 3.0), w, along).unwrap();
    assert_eq!((t.length, t.level, t.parallel), (2.0, 3.0, false));
    assert_eq!(
        TopEdge::new(a, p(1.0, 0.0, 2.0), p(1.0, 0.0, 2.0), w, along),
        Err(KeepEdgeError::NoDirection)
    );
}

#[test]
fn a_direction_between_points_is_unit_or_refused() {
    let d = unit_between(p(1.0, 1.0, 1.0), p(1.0, 4.0, 5.0)).unwrap();
    assert!(d.x.abs() < 1e-15 && (d.y - 0.6).abs() < 1e-15 && (d.z - 0.8).abs() < 1e-15);
    assert_eq!(
        unit_between(p(1.0, 1.0, 1.0), p(1.0, 1.0, 1.0)),
        Err(KeepEdgeError::NoDirection)
    );
    assert_eq!(
        unit_between(p(0.0, 0.0, 0.0), p(f64::NAN, 0.0, 1.0)),
        Err(KeepEdgeError::NoDirection)
    );
}

#[test]
fn ends_are_classified_by_their_normal() {
    let (nf, along) = (u(0.0, 0.0, 1.0), u(0.0, 1.0, 0.0));
    assert_eq!(plane_end(u(0.0, 1.0, 0.0), nf, along), PrismEnd::Square);
    assert_eq!(plane_end(u(1.0, 0.0, 0.0), nf, along), PrismEnd::Upright);
    assert_eq!(plane_end(u(0.0, 0.6, 0.8), nf, along), PrismEnd::Tilted);
    let (x, y, z) = (u(1.0, 0.0, 0.0), u(0.0, 1.0, 0.0), u(0.0, 0.0, 1.0));
    assert!(cylinder_is_upright(x, y, nf));
    assert!(!cylinder_is_upright(x, z, nf));
}

#[test]
fn the_prism_span_widens_past_each_end() {
    let (a, b) = (p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0));
    let (f, nf, along) = (u(1.0, 0.0, 0.0), u(0.0, 0.0, 1.0), u(0.0, 1.0, 0.0));
    // f x nf = -y, so the edge runs against the normal: the far end is at -10, widened by 3
    // to -13, and the near end by 2 to +2.
    let s = prism_span(a, b, f, nf, along, 2.0, 3.0).unwrap();
    assert_eq!((s.min(), s.max()), (-13.0, 2.0));
    // The edge running the other way (to y = -10, along -y) runs with the normal: 0 - 2 up
    // to 10 + 3.
    let s = prism_span(a, p(0.0, -10.0, 0.0), f, nf, u(0.0, -1.0, 0.0), 2.0, 3.0).unwrap();
    assert_eq!((s.min(), s.max()), (-2.0, 13.0));
    // The edge in the section plane has no extent along it.
    assert_eq!(
        prism_span(a, b, f, nf, u(1.0, 0.0, 0.0), 2.0, 3.0),
        Err(KeepEdgeError::EdgeInSectionPlane)
    );
}
