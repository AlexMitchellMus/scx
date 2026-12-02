// Written for solidcorex. Apache-2.0.
//! The line-family difftest (research 88 PT23): `scx_drawing::line_family::clip` and the pin's
//! `line_family::clip` on the same regions and families, compared by whether each refuses,
//! by line and dot counts, and by total stroke length and endpoint sums.
//!
//! **Truth decides.** Both sides port one certified method, so the counts must agree exactly.
//! The family frame here comes from `scx_num::fmath::sin_cos`, which may differ from the
//! pin's `f64::sin_cos` by an ulp, so the length and the sums agree to 1e-9 relative, not
//! bit for bit.
//!
//! **Run twice.** scx's clip is run twice per case and must be equal.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use scx_drawing::line_family::{self as lf, Caps, Dash, LineFamily, Mark};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::pin_cache::{self, Dec, Pins};

/// A field: an outer polygon and polygon holes, or a circle and concentric hole radii.
#[derive(Debug)]
enum Field {
    Polygon {
        name: &'static str,
        outer: Vec<(f64, f64)>,
        holes: Vec<Vec<(f64, f64)>>,
    },
    Circle {
        name: &'static str,
        centre: (f64, f64),
        radius: f64,
        hole: Option<f64>,
    },
}

impl Field {
    const fn name(&self) -> &'static str {
        match self {
            Self::Polygon { name, .. } | Self::Circle { name, .. } => name,
        }
    }
}

/// A family: angle, origin, along, across and the pin's signed dashes.
type Family = (f64, (f64, f64), f64, f64, &'static [f64]);

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<(f64, f64)> {
    vec![(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
}

fn fields() -> Vec<Field> {
    let plate = rect(-3.37, 1.91, 47.13, 38.29);
    vec![
        Field::Polygon {
            name: "plate",
            outer: plate.clone(),
            holes: vec![],
        },
        Field::Polygon {
            name: "holed",
            outer: plate,
            holes: vec![rect(10.0, 10.0, 14.0, 13.0), rect(30.0, 20.0, 41.5, 33.25)],
        },
        Field::Polygon {
            name: "shelf",
            outer: vec![
                (0.0, 0.0),
                (36.0, 0.0),
                (36.0, 24.0),
                (24.0, 24.0),
                (24.0, 12.0),
                (12.0, 12.0),
                (12.0, 24.0),
                (0.0, 24.0),
            ],
            holes: vec![rect(3.0, 6.0, 9.0, 12.0)],
        },
        Field::Polygon {
            name: "triangle",
            outer: vec![(0.0, 0.0), (60.0, 0.0), (10.0, 45.0)],
            holes: vec![],
        },
        Field::Circle {
            name: "disk",
            centre: (20.3, 17.9),
            radius: 15.7,
            hole: None,
        },
        Field::Circle {
            name: "annulus",
            centre: (20.3, 17.9),
            radius: 15.7,
            hole: Some(6.1),
        },
    ]
}

/// Family sets: continuous, dashed, dashed with dots, dots only, and a crosshatch.
const SETS: [&[Family]; 5] = [
    &[(0.0, (0.0, 0.0), 0.0, 2.5, &[])],
    &[(0.37, (1.3, -0.7), 1.1, 3.3, &[4.0, -1.5])],
    &[(
        core::f64::consts::FRAC_PI_4,
        (0.0, 0.0),
        0.0,
        2.0,
        &[3.0, -1.0, 0.0, -1.0],
    )],
    &[(1.2, (5.0, 5.0), -0.6, -1.7, &[0.0, -0.9])],
    &[
        (0.0, (0.0, 0.0), 0.0, 2.5, &[]),
        (-2.1, (2.0, 1.0), 0.5, 1.9, &[2.0, -0.5]),
    ],
];

fn scx_field(f: &Field) -> Region {
    let res = Resolution::new(Length::from_mm(1e-9)).expect("resolution");
    let poly = |pts: &[(f64, f64)]| -> Vec<Segment> {
        let n = pts.len();
        (0..n)
            .map(|k| {
                let (a, b) = (pts[k], pts[(k + 1) % n]);
                Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
            })
            .collect()
    };
    match f {
        Field::Polygon { outer, holes, .. } => {
            Region::new(poly(outer), holes.iter().map(|h| poly(h)).collect(), res)
        }
        Field::Circle {
            centre,
            radius,
            hole,
            ..
        } => {
            let c = Point2::new(centre.0, centre.1);
            Region::new(
                vec![Segment::circle(c, *radius, Sense::Forward)],
                hole.iter()
                    .map(|&r| vec![Segment::circle(c, r, Sense::Reversed)])
                    .collect(),
                res,
            )
        }
    }
    .expect("field")
}

fn scx_families(set: &[Family]) -> Vec<LineFamily> {
    set.iter()
        .map(|&(angle, (x, y), along, across, dashes)| {
            let dashes: Vec<Dash> = dashes.iter().map(|&l| Dash::from_signed(l)).collect();
            LineFamily::new(angle, Point2::new(x, y), along, across, &dashes).expect("family")
        })
        .collect()
}

/// `None` when refused, else (lines, dots, stroke length, endpoint x sum, endpoint y sum).
type Summary = Option<(u64, u64, f64, f64, f64)>;

fn summary(marks: &[Mark]) -> Summary {
    let (mut lines, mut dots, mut length, mut sx, mut sy) = (0, 0, 0.0, 0.0, 0.0);
    for m in marks {
        match *m {
            Mark::Line { a, b } => {
                lines += 1;
                length += (b.x - a.x).hypot(b.y - a.y);
                sx += a.x + b.x;
                sy += a.y + b.y;
            }
            Mark::Dot { at } => {
                dots += 1;
                sx += at.x;
                sy += at.y;
            }
        }
    }
    Some((lines, dots, length, sx, sy))
}

fn cases() -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for f in 0..fields().len() {
        for s in 0..SETS.len() {
            out.push((f, s));
        }
    }
    out
}

const PIN_RECORD: &str = "line_family_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_line_family.rs"];

fn row(fs: &[Field], (f, s): (usize, usize)) -> (String, u64) {
    let name = format!("{} set{s}", fs[f].name());
    let inputs = pin_cache::hash(&format!("{:?} {:?}", fs[f], SETS[s]));
    (name, inputs)
}

fn dec_summary(d: &mut Dec<'_>) -> Result<Summary, String> {
    if d.u()? == 0 {
        return Ok(None);
    }
    Ok(Some((d.u()?, d.u()?, d.f()?, d.f()?, d.f()?)))
}

// pin driver: begin
/// The pin's side (the recorder's only): its clip on the same field and families.
#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::{Family, Field, Summary};
    use core::f64::consts::PI;
    use solidcore::math::Vec2;
    use solidcore::prism::profile::line_family::{self as pin, LineFamily, Mark};
    use solidcore::prism::profile::{Loop2, Region2, Seg2};

    fn circle(c: Vec2, radius: f64) -> Loop2 {
        Loop2 {
            segs: vec![
                Seg2::Arc {
                    center: c,
                    radius,
                    start: 0.0,
                    sweep: PI,
                },
                Seg2::Arc {
                    center: c,
                    radius,
                    start: PI,
                    sweep: PI,
                },
            ],
        }
    }

    fn pin_field(f: &Field) -> Region2 {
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
        match f {
            Field::Polygon { outer, holes, .. } => Region2 {
                outer: poly(outer),
                holes: holes.iter().map(|h| poly(h).reversed()).collect(),
            },
            Field::Circle {
                centre,
                radius,
                hole,
                ..
            } => {
                let c = Vec2::new(centre.0, centre.1);
                Region2 {
                    outer: circle(c, *radius),
                    holes: hole.iter().map(|&r| circle(c, r)).collect(),
                }
            }
        }
    }

    pub fn summary(f: &Field, set: &[Family]) -> Summary {
        let families: Vec<LineFamily> = set
            .iter()
            .map(|&(angle, (x, y), dx, dy, dashes)| LineFamily {
                angle,
                origin: Vec2::new(x, y),
                delta_x: dx,
                delta_y: dy,
                dashes: dashes.to_vec(),
            })
            .collect();
        let marks = pin::clip(&families, &pin_field(f)).ok()?;
        let (mut lines, mut dots, mut length, mut sx, mut sy) = (0, 0, 0.0, 0.0, 0.0);
        for m in &marks {
            match *m {
                Mark::Line { a, b } => {
                    lines += 1;
                    length += (b.x - a.x).hypot(b.y - a.y);
                    sx += a.x + b.x;
                    sy += a.y + b.y;
                }
                Mark::Dot { at } => {
                    dots += 1;
                    sx += at.x;
                    sy += at.y;
                }
            }
        }
        Some((lines, dots, length, sx, sy))
    }
}

/// Records the pin's summaries on every case (the recorder's `line_family`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("line_family", PIN_RECORD, &PIN_DRIVERS);
    let fs = fields();
    for c in cases() {
        let (name, inputs) = row(&fs, c);
        pins.record(
            &name,
            inputs,
            || pin_side::summary(&fs[c.0], SETS[c.1]),
            |s| {
                let mut e = pin_cache::Enc::default();
                match *s {
                    None => e.u(0),
                    Some((l, d, len, sx, sy)) => {
                        e.u(1);
                        e.u(l);
                        e.u(d);
                        e.f(len);
                        e.f(sx);
                        e.f(sy);
                    }
                }
                e.0
            },
        );
    }
    pins.finish();
}
// pin driver: end

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0)
}

#[test]
fn t_line_family() {
    let pins = Pins::open("line_family", PIN_RECORD, &PIN_DRIVERS);
    let fs = fields();
    let (mut n, mut marks_total, mut bad) = (0, 0, Vec::new());
    for c in cases() {
        let region = scx_field(&fs[c.0]);
        let families = scx_families(SETS[c.1]);
        let run = || {
            lf::clip(
                &families,
                &region,
                &Caps::default(),
                &mut Budget::new(lf::PIN_WORK),
                &Stop::new(),
            )
        };
        let x = run();
        assert_eq!(x, run(), "not deterministic");
        let xs = x.as_deref().ok().and_then(summary);
        if let Ok(m) = &x {
            marks_total += m.len();
        }
        let (name, inputs) = row(&fs, c);
        let ps: Summary = pins.answer(&name, inputs, dec_summary);
        n += 1;
        let same = match (xs, ps) {
            (None, None) => true,
            (Some(a), Some(b)) => {
                a.0 == b.0 && a.1 == b.1 && close(a.2, b.2) && close(a.3, b.3) && close(a.4, b.4)
            }
            _ => false,
        };
        let line = format!("{name}: scx {xs:?} ({:?}) pin {ps:?}", x.as_ref().err());
        eprintln!("{}{line}", if same { "  " } else { "! " });
        if !same {
            bad.push(line);
        }
    }
    eprintln!(
        "difftest line_family: {n} inputs, {} agree, {marks_total} scx marks, {} mismatches",
        n - bad.len(),
        bad.len()
    );
    assert!(bad.is_empty(), "{bad:#?}");
}
