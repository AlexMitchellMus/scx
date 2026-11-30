// Written for solidcorex. Apache-2.0.
//! The constructors' and sweeps' result relations (research 74 MR1, docs/02-testing.md §5).
//!
//! - **A sweep of a moved body is the moved sweep.** `sweep_solid` by a translation or a
//!   turn, its vector, origin and axis carried by the map; a mirror reverses a turn's sense
//!   (`M R(a, θ) M⁻¹ = R(M a, −θ)`), so the angle is negated there.
//! - **A construction at a moved frame is the moved construction.** `revolve` and
//!   `extrude` of a region at a frame carried by a turn or a scaling (the region's
//!   coordinates scaled with it); a mirror has no right-handed frame, so it is not judged.
//!
//! The wide sweep (`wide_*`, ignored; CI's slow tier) adds the far map.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Motion, Span, Turn, extrude, revolve, sweep_solid};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::relations::{self as rel, Known, Map, NO_IMAGE, Sweep};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn swept(body: &Brep, motion: &Motion) -> Result<Brep, String> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, motion, &mut cx)
        .map(|s| s.body)
        .map_err(|e| format!("{e:?}"))
}

/// `motion` carried by `map`.
fn carried(motion: &Motion, map: &Map) -> Motion {
    let turn = if map.mirrors() { -1.0 } else { 1.0 };
    match *motion {
        Motion::Translate(v) => Motion::Translate(map.vector(v)),
        Motion::Turn {
            origin,
            axis,
            angle,
        } => Motion::Turn {
            origin: map.point(origin),
            axis: map.vector(axis),
            angle: turn * angle,
        },
        Motion::Screw {
            origin,
            axis,
            angle,
            pitch,
        } => Motion::Screw {
            origin: map.point(origin),
            axis: map.vector(axis),
            angle: turn * angle,
            pitch: map.length(pitch),
        },
        other => other,
    }
}

/// The motions: across and along the stock solids' frame axis `z` (research 74 MR1's
/// `shapes`), and a turn about an axis parallel to it (the turn sweeps by slabs stacked
/// along its axis).
fn motions() -> Vec<(&'static str, Motion)> {
    let z = Vec3::new(0.2, -0.3, 1.0);
    vec![
        ("across", Motion::Translate(Vec3::new(3.0, -1.0, 2.0))),
        ("along", Motion::Translate(z * 3.0)),
        (
            "turn",
            Motion::Turn {
                origin: Point3::new(21.0, -2.0, 0.5),
                axis: z,
                angle: 0.8,
            },
        ),
    ]
}

/// Known failures of the relations, each with its cause and the row proposed to fix it
/// (research 74 MR1).
const KNOWN: &[Known] = &[
    Known {
        case: "block along scaled x3",
        cause: "the sweep of the block along its axis keeps each long side edge split \
                where the body met the prism of its leading face (16 edges, 12 vertices, \
                Euler-consistent, for a prism's 12 and 8; the same faces, volume and area); \
                the copy scaled by 3 merges them, so the counts depend on scale: the union \
                leaves a vertex between collinear edges unmerged",
        row: "MR1d",
    },
    Known {
        case: "cylinder along scaled x3",
        cause: "as `block along scaled x3`: split side edges left unmerged",
        row: "MR1d",
    },
    Known {
        case: "slot along scaled x3",
        cause: "as `block along scaled x3`: split side edges left unmerged",
        row: "MR1d",
    },
    Known {
        case: "frustum along turned",
        cause: "the sweep's union (`boolean_all`) refuses with a defect, `LooseSpan`, on the \
                turned frustum, the same sweep at the base placement building",
        row: "MR1e",
    },
    Known {
        case: "frustum along scaled x0.3",
        cause: "as `frustum along turned`: `LooseSpan` in the union",
        row: "MR1e",
    },
    Known {
        case: "slot along far",
        cause: "as `frustum along turned`: `LooseSpan` in the union, the slot a million \
                millimetres out",
        row: "MR1e",
    },
];

fn sweeps(maps: &[Map], sweep: &mut Sweep) {
    for (name, body) in rel::shapes(&doc()).unwrap() {
        for (how, motion) in motions() {
            for m in maps {
                let label = format!("{name} {how} {}", m.name);
                sweep.case(KNOWN, &label, || {
                    rel::equivariant(&body, m, |b, m| swept(b, &carried(&motion, m)))
                });
            }
        }
    }
}

/// A frame for the constructions, and its image under `map` (a scaled map keeps the
/// frame's axes unit, so the sizes carry the scale).
fn frame_under(map: &Map) -> Result<Frame, String> {
    let f = Frame::new(
        Point3::new(2.0, 1.0, -1.0),
        Vec3::new(0.3, 0.1, 1.0),
        Vec3::new(1.0, -0.2, 0.0),
    )
    .unwrap();
    match f.transformed(&map.affine) {
        Some((g, Sense::Forward)) => Ok(g),
        _ => Err(format!("{NO_IMAGE}: {}", map.name)),
    }
}

/// A slot with a round hole, scaled by `s` in its plane, `x` from `x0`.
fn region(s: f64, x0: f64) -> Region {
    let p = |x: f64, y: f64| Point2::new(s * (x0 + x), s * y);
    Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(6.0, 0.0)),
            Segment::arc(p(6.0, 2.0), p(6.0, 0.0), p(6.0, 4.0), Sense::Forward),
            Segment::line(p(6.0, 4.0), p(0.0, 4.0)),
            Segment::arc(p(0.0, 2.0), p(0.0, 4.0), p(0.0, 0.0), Sense::Forward),
        ],
        vec![vec![Segment::Circle {
            centre: p(3.0, 2.0),
            radius: s,
            sense: Sense::Reversed,
        }]],
        doc().resolution(),
    )
    .unwrap()
}

fn constructions(maps: &[Map], sweep: &mut Sweep) {
    type Build = fn(&Map) -> Result<Brep, String>;
    let builds: [(&str, Build); 3] = [
        ("extrude", |m| {
            let s = m.scale;
            extrude(
                &region(s, 0.0),
                &frame_under(m)?,
                Span::new(mm(-s), mm(4.0 * s)),
                &doc(),
            )
            .map(|x| x.body)
            .map_err(|e| format!("{e:?}"))
        }),
        ("revolve", |m| {
            revolve(&region(m.scale, 3.0), &frame_under(m)?, Turn::Full, &doc())
                .map(|x| x.body)
                .map_err(|e| format!("{e:?}"))
        }),
        ("revolve part", |m| {
            let turn = Turn::Partial { from: 0.3, to: 2.5 };
            revolve(&region(m.scale, 3.0), &frame_under(m)?, turn, &doc())
                .map(|x| x.body)
                .map_err(|e| format!("{e:?}"))
        }),
    ];
    for (name, build) in builds {
        for m in maps {
            let label = format!("{name} {}", m.name);
            sweep.case(KNOWN, &label, || rel::placed(m, build));
        }
    }
}

#[test]
fn a_sweep_of_a_moved_body_is_the_moved_sweep() {
    let mut sweep = Sweep::default();
    sweeps(&rel::maps(), &mut sweep);
    let report = sweep.report("sweep equivariance");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn a_construction_at_a_moved_frame_is_the_moved_construction() {
    let mut sweep = Sweep::default();
    constructions(&rel::maps(), &mut sweep);
    let report = sweep.report("construction equivariance");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_sweeps_and_constructions_far_out() {
    let mut sweep = Sweep::default();
    sweeps(&[rel::far()], &mut sweep);
    constructions(&[rel::far()], &mut sweep);
    let report = sweep.report("sweep and construction equivariance, far");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
