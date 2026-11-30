// Written for solidcorex. Apache-2.0.
//! The cell-grid planner difftest (research 86 IN11): `scx_planar::cell_grid::plan` and the
//! pin's `cell_grid::plan` on the same fields and lattices, compared by cell counts (whole,
//! partial, fallback) and open area.
//!
//! **Truth decides.** The two sides may differ only where the pin is known wrong: a polygon
//! cell with an odd number of sides sits on the pin's pitch `width + web`, wider than the
//! exact one-web gap here (`scx_planar`'s tests prove the nearest neighbour is exactly one web
//! away), so its cells differ in place and number. Those cases are only listed. Every other
//! case must agree on the counts exactly and on the area to 1e-6 relative. The pin's
//! `partial` counts fallback cells too; here `partial()` does not, so the pin's is compared
//! with `partial() + fallback()`.
//!
//! **Run twice.** scx's plan is run twice per case and must be equal.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::cell_grid::{self as cg, CellShape, Clip, Clips, DotGrid, Lattice};
use scx_planar::{Region, Segment};

use solidcore::cell_grid as pin;
use solidcore::math::Vec2;
use solidcore::prism::profile::{Loop2, Seg2};

const S: f64 = 5.0;
const W: f64 = 1.2;
const P: f64 = S + W;
const SQRT3: f64 = 1.732_050_807_568_877_2;
const H: f64 = P * SQRT3 / 2.0;
const R: f64 = S / SQRT3;

/// A field: an outer polygon, polygon holes and circle holes.
struct Field {
    name: &'static str,
    outer: Vec<(f64, f64)>,
    holes: Vec<Vec<(f64, f64)>>,
    circles: Vec<(f64, f64, f64)>,
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<(f64, f64)> {
    vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
}

fn fields() -> Vec<Field> {
    let a = rect(-3.37, 1.91, 47.13, 38.29);
    let mut hole = rect(10.0, 10.0, 14.0, 13.0);
    hole.reverse();
    vec![
        Field {
            name: "rect",
            outer: a.clone(),
            holes: vec![],
            circles: vec![],
        },
        Field {
            name: "aligned",
            outer: rect(-R / 2.0, 0.0, 4.0 * H + R / 2.0, 4.0 * P),
            holes: vec![],
            circles: vec![],
        },
        Field {
            name: "square_hole",
            outer: a.clone(),
            holes: vec![hole],
            circles: vec![],
        },
        Field {
            name: "round_hole",
            outer: a,
            holes: vec![],
            circles: vec![(20.3, 17.9, 7.7)],
        },
        Field {
            name: "triangle",
            outer: vec![(0.0, 0.0), (60.0, 0.0), (10.0, 45.0)],
            holes: vec![],
            circles: vec![],
        },
    ]
}

fn scx_field(f: &Field) -> Vec<Region> {
    let res = Resolution::new(Length::from_mm(1e-7)).expect("resolution");
    let poly = |pts: &[(f64, f64)]| -> Vec<Segment> {
        let n = pts.len();
        (0..n)
            .map(|k| {
                let (a, b) = (pts[k], pts[(k + 1) % n]);
                Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
            })
            .collect()
    };
    let mut holes: Vec<Vec<Segment>> = f.holes.iter().map(|h| poly(h)).collect();
    holes.extend(
        f.circles
            .iter()
            .map(|&(x, y, r)| vec![Segment::circle(Point2::new(x, y), r, Sense::Reversed)]),
    );
    vec![Region::new(poly(&f.outer), holes, res).expect("field")]
}

fn pin_field(f: &Field) -> Vec<Loop2> {
    let poly = |pts: &[(f64, f64)]| {
        let n = pts.len();
        Loop2 {
            segs: (0..n)
                .map(|k| Seg2::Line {
                    a: Vec2::new(pts[k].0, pts[k].1),
                    b: Vec2::new(pts[(k + 1) % n].0, pts[(k + 1) % n].1),
                })
                .collect(),
        }
    };
    let mut out = vec![poly(&f.outer)];
    out.extend(f.holes.iter().map(|h| poly(h)));
    out.extend(f.circles.iter().map(|&(x, y, r)| Loop2 {
        segs: vec![
            Seg2::Arc {
                center: Vec2::new(x, y),
                radius: r,
                start: 0.0,
                sweep: -PI,
            },
            Seg2::Arc {
                center: Vec2::new(x, y),
                radius: r,
                start: -PI,
                sweep: -PI,
            },
        ],
    }));
    out
}

#[derive(Clone, Copy, Debug)]
enum Shape {
    Hexagon,
    Square,
    Triangle,
    Circle(DotGrid),
    Polygon(u32, DotGrid),
}

fn shapes() -> Vec<Shape> {
    vec![
        Shape::Hexagon,
        Shape::Square,
        Shape::Triangle,
        Shape::Circle(DotGrid::Hexagonal),
        Shape::Circle(DotGrid::Square),
        Shape::Polygon(6, DotGrid::Hexagonal),
        Shape::Polygon(8, DotGrid::Square),
        Shape::Polygon(5, DotGrid::Hexagonal),
    ]
}

fn pin_grid(g: DotGrid) -> pin::DotGrid {
    match g {
        DotGrid::Hexagonal => pin::DotGrid::Hexagonal,
        DotGrid::Square => pin::DotGrid::Square,
    }
}

fn scx_shape(s: Shape) -> CellShape {
    match s {
        Shape::Hexagon => CellShape::Hexagon,
        Shape::Square => CellShape::Square,
        Shape::Triangle => CellShape::Triangle,
        Shape::Circle(grid) => CellShape::Circle { grid },
        Shape::Polygon(sides, grid) => CellShape::Polygon { sides, grid },
    }
}

fn pin_spec(s: Shape, clip: pin::Clip, angle: f64) -> pin::CellGridSpec {
    let (shape, sides, dot_grid) = match s {
        Shape::Hexagon => (pin::CellShape::Hexagon, 8, pin::DotGrid::Hexagonal),
        Shape::Square => (pin::CellShape::Square, 8, pin::DotGrid::Hexagonal),
        Shape::Triangle => (pin::CellShape::Triangle, 8, pin::DotGrid::Hexagonal),
        Shape::Circle(g) => (pin::CellShape::Circle, 8, pin_grid(g)),
        Shape::Polygon(n, g) => (pin::CellShape::Polygon, n, pin_grid(g)),
    };
    pin::CellGridSpec {
        shape,
        sides,
        dot_grid,
        size: S,
        web: W,
        angle,
        clip,
        ..pin::CellGridSpec::default()
    }
}

/// (whole, partial with fallback, fallback, open area).
type Counts = (usize, usize, usize, f64);

#[test]
fn t_cell_grid() {
    let res = Resolution::new(Length::from_mm(1e-7)).expect("resolution");
    let (mut n, mut exact, mut known, mut bad) = (0, 0, 0, Vec::new());
    for f in fields() {
        for s in shapes() {
            for (clip, pclip) in [
                (Clip::WHOLE, pin::Clip::Whole),
                (Clip::Free, pin::Clip::Free),
                (Clip::Snap { inset: 0 }, pin::Clip::Snap),
            ] {
                for angle in [0.0, 0.37] {
                    let lattice = Lattice::new(scx_shape(s), S, W, angle, Point2::new(0.0, 0.0))
                        .expect("lattice");
                    let run = || {
                        cg::plan(
                            &scx_field(&f),
                            &lattice,
                            Clips {
                                field: clip,
                                keepout: clip,
                            },
                            res,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                    };
                    let x = run().expect("scx plan");
                    assert_eq!(x, run().expect("scx plan"), "not deterministic");
                    let xs: Counts = (
                        x.whole(),
                        x.partial() + x.fallback(),
                        x.fallback(),
                        x.open_area(),
                    );
                    let p =
                        pin::plan(&pin_field(&f), &pin_spec(s, pclip, angle)).expect("pin plan");
                    let ps: Counts = (p.whole, p.partial, p.fallback, p.open_area);
                    n += 1;
                    let same = xs.0 == ps.0
                        && xs.1 == ps.1
                        && xs.2 == ps.2
                        && (xs.3 - ps.3).abs() <= 1e-6 * xs.3.abs().max(1.0);
                    let excused = matches!(s, Shape::Polygon(5, _));
                    let line = format!("{} {s:?} {clip:?} {angle}: scx {xs:?} pin {ps:?}", f.name);
                    eprintln!(
                        "{}{line}",
                        if same {
                            "  "
                        } else if excused {
                            "~ "
                        } else {
                            "! "
                        }
                    );
                    if same {
                        exact += 1;
                    } else if excused {
                        known += 1;
                    } else {
                        bad.push(line);
                    }
                }
            }
        }
    }
    eprintln!(
        "difftest cell_grid: {n} inputs, {exact} exact, {known} pin defects (odd polygon pitch), {} mismatches",
        bad.len()
    );
    assert!(bad.is_empty(), "{bad:#?}");
}
