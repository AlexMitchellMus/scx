// Written for solidcorex. Apache-2.0.
//! BO31b: a flat end touching a curved face along a line, with material on both sides of the
//! line, at four places round the curved face's seam (phases 0, 22.5, 90 and 180 degrees
//! from it), through `scx_boolean` beside the pin's `solidcore_ops::boolean`.
//!
//! The scenes are BO31's drum siblings (a bored drum less a hole whose flat end lies on the
//! bore's tangent plane, through or blind; the drum joined to a boss whose flat end lies on
//! its tangent plane) and the shape of corpus case
//! `3665-join-extrude-column-on-floor-and-curved-walls#6` (a 60 × 60 × 20 housing less an
//! annular channel r 16..24, 10 deep, joined to a column r 4 on the channel's mid circle,
//! 6 tall, tangent to both walls). Each truth is closed form: the annulus less (or plus) one
//! hole's share, by the drum's periodic integral at 256 trapezoid nodes; `72000 - 3104 pi`.
//!
//! **Gate (scx, against truth).** Every scene builds wherever the line lies: its solid
//! regions (one, or two for the boss, which meets the drum only along the line), its touching
//! lines edges of four fins that `Contacts::Radial` proves, and the
//! closed-form volume to 1e-9. **Pin (reported).** Its outcome, volume against the truth,
//! solid count, and how its record holds each touching line: edges of four uses, or of two
//! (the contact not in the topology: the curved face runs on through the line).
//! `difftest t_line_touch: ...` gives the counts.

use core::f64::consts::{PI, TAU};
use std::fmt::Write as _;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

use solidcore_ops as ops;

const PHASES: [f64; 4] = [0.0, 22.5, 90.0, 180.0];
/// The drum: outer radius, height, bore and hole (boss) radius.
const R: f64 = 30.0;
const H: f64 = 20.0;
const BORE: f64 = 8.0;
const HOLE: f64 = 3.0;

/// A cylinder of `radius` and `height` from `base` along `axis`, its seam towards `x`.
#[derive(Clone, Copy)]
struct Cyl {
    base: [f64; 3],
    axis: [f64; 3],
    x: [f64; 3],
    radius: f64,
    height: f64,
}

/// An operand, built by each side.
#[derive(Clone, Copy)]
enum Part {
    Cyl(Cyl),
    /// A box from its low corner, axis-aligned.
    Block([f64; 3], [f64; 3]),
}

/// One Boolean step: the left operand (itself a chain of steps) op a part.
enum Body {
    Part(Part),
    Op(Box<Body>, BooleanOp, Part),
}

struct Scene {
    name: String,
    body: Body,
    truth: f64,
    /// The touching lines: edges of four fins the result has.
    lines: usize,
    /// Solid regions: a boss touching the drum only along a line is a second solid.
    solids: usize,
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn scx_part(p: Part, doc: &Document) -> Brep {
    match p {
        Part::Cyl(c) => {
            cylinder(
                &frame(c.base, c.axis, c.x),
                Length::from_mm(c.radius),
                Length::from_mm(c.height),
                doc,
            )
            .unwrap()
            .body
        }
        Part::Block(lo, size) => {
            block(
                &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                size.map(Length::from_mm),
                doc,
            )
            .unwrap()
            .body
        }
    }
}

fn scx_body(b: &Body, doc: &Document) -> Result<Brep, String> {
    match b {
        Body::Part(p) => Ok(scx_part(*p, doc)),
        Body::Op(a, op, p) => {
            let a = scx_body(a, doc)?;
            let p = scx_part(*p, doc);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let settings = Settings::new();
            let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_boolean::boolean(&a, &p, *op, &mut cx)
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"))
        }
    }
}

fn pin_part(p: Part) -> ops::Body {
    match p {
        Part::Cyl(c) => {
            let b = ops::make_cylinder([0.0; 3], c.radius, c.height).unwrap();
            // Rows are the images of x, y, z and the origin (row vectors).
            let (z, x) = (c.axis, c.x);
            let y = [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ];
            b.transform(&[
                [x[0], x[1], x[2], 0.0],
                [y[0], y[1], y[2], 0.0],
                [z[0], z[1], z[2], 0.0],
                [c.base[0], c.base[1], c.base[2], 1.0],
            ])
            .unwrap();
            b
        }
        Part::Block(lo, size) => ops::make_box(lo, size).unwrap(),
    }
}

fn pin_body(b: &Body) -> Result<ops::Body, String> {
    match b {
        Body::Part(p) => Ok(pin_part(*p)),
        Body::Op(a, op, p) => {
            let a = pin_body(a)?;
            let op = match op {
                BooleanOp::Union => ops::BooleanOp::Union,
                BooleanOp::Subtract => ops::BooleanOp::Subtract,
                _ => ops::BooleanOp::Intersect,
            };
            ops::boolean::boolean(a, pin_part(*p), op)
                .map_err(|e| format!("{e:?}"))?
                .ok_or_else(|| "empty".to_owned())
        }
    }
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const EX: [f64; 3] = [1.0, 0.0, 0.0];

fn bored() -> Body {
    Body::Op(
        Box::new(Body::Part(Part::Cyl(Cyl {
            base: [0.0; 3],
            axis: UP,
            x: EX,
            radius: R,
            height: H,
        }))),
        BooleanOp::Subtract,
        Part::Cyl(Cyl {
            base: [0.0, 0.0, -1.0],
            axis: UP,
            x: EX,
            radius: BORE,
            height: H + 2.0,
        }),
    )
}

fn annulus() -> f64 {
    PI * (R * R - BORE * BORE) * H
}

/// A hole's share of the annulus from the bore's tangent plane out (the module note).
fn share() -> f64 {
    let n = 256_u32;
    (0..n)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(n);
            let y = HOLE * sin(t);
            2.0 * HOLE * HOLE * cos(t) * cos(t) * ((R * R - y * y).sqrt() - BORE)
        })
        .sum::<f64>()
        * PI
        / f64::from(n)
}

fn scenes() -> Vec<Scene> {
    let mut out = Vec::new();
    for phase in PHASES {
        let (s, c) = (sin(phase.to_radians()), cos(phase.to_radians()));
        let far = R + 5.0;
        let holes = [
            (
                "through",
                [BORE * c, BORE * s, 10.0],
                [c, s, 0.0],
                far - BORE,
            ),
            ("blind", [far * c, far * s, 10.0], [-c, -s, 0.0], far - BORE),
        ];
        for (what, base, axis, height) in holes {
            out.push(Scene {
                name: format!("drum {what} hole, phase {phase}"),
                body: Body::Op(
                    Box::new(bored()),
                    BooleanOp::Subtract,
                    Part::Cyl(Cyl {
                        base,
                        axis,
                        x: UP,
                        radius: HOLE,
                        height,
                    }),
                ),
                truth: annulus() - share(),
                lines: 1,
                solids: 1,
            });
        }
        out.push(Scene {
            name: format!("drum boss, phase {phase}"),
            body: Body::Op(
                Box::new(bored()),
                BooleanOp::Union,
                Part::Cyl(Cyl {
                    base: [R * c, R * s, 10.0],
                    axis: [c, s, 0.0],
                    x: UP,
                    radius: HOLE,
                    height: 5.0,
                }),
            ),
            truth: annulus() + PI * HOLE * HOLE * 5.0,
            lines: 1,
            solids: 2,
        });
        // 3665's shape: the channel's walls have their seams at +x.
        let wall = |radius: f64| {
            Part::Cyl(Cyl {
                base: [0.0, 0.0, 10.0],
                axis: UP,
                x: EX,
                radius,
                height: 11.0,
            })
        };
        let housing = Body::Op(
            Box::new(Body::Op(
                Box::new(Body::Part(Part::Block(
                    [-30.0, -30.0, 0.0],
                    [60.0, 60.0, 20.0],
                ))),
                BooleanOp::Subtract,
                wall(24.0),
            )),
            BooleanOp::Union,
            Part::Cyl(Cyl {
                base: [0.0, 0.0, 10.0],
                axis: UP,
                x: EX,
                radius: 16.0,
                height: 10.0,
            }),
        );
        out.push(Scene {
            name: format!("3665 column, phase {phase}"),
            body: Body::Op(
                Box::new(housing),
                BooleanOp::Union,
                Part::Cyl(Cyl {
                    base: [20.0 * c, 20.0 * s, 10.0],
                    axis: UP,
                    x: [c, s, 0.0],
                    radius: 4.0,
                    height: 6.0,
                }),
            ),
            truth: 72000.0 - 3104.0 * PI,
            lines: 2,
            solids: 1,
        });
    }
    out
}

fn scx_volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// scx's line for a scene, or its failure against the gate.
fn scx_side(sc: &Scene) -> Result<String, String> {
    let doc = Document::default();
    let body = scx_body(&sc.body, &doc)?;
    let four = body.edges().filter(|e| e.fins().len() == 4).count();
    if four != sc.lines || body.edges().any(|e| e.fins().len() > 4) {
        return Err(format!("{four} edges of four fins, {} wanted", sc.lines));
    }
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != sc.solids {
        return Err(format!("{solids} solids, {} wanted", sc.solids));
    }
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(&body, &mut cx, Contacts::Radial).map_err(|e| format!("contract {e:?}"))?;
    let v = scx_volume(&body);
    let rel = (v - sc.truth).abs() / sc.truth;
    if rel > 1e-9 {
        return Err(format!("volume {v} against {} (rel {rel:.1e})", sc.truth));
    }
    Ok(format!("built, {four} x 4 fins, radial ok, rel {rel:.0e}"))
}

/// The pin's line for a scene: outcome, volume against truth, solids, and its record's
/// edges by use count (two-use edges are not told apart from ordinary ones).
fn pin_side(sc: &Scene) -> (String, bool) {
    ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
        .unwrap();
    let body = match pin_body(&sc.body) {
        Ok(b) => b,
        Err(e) => return (format!("refused {e}"), false),
    };
    let v = body.volume(1e-8);
    let solids = body.solid_count();
    let four = body
        .to_record()
        .map(|(r, _)| r.edges.iter().filter(|e| e.uses.len() == 4).count());
    let rel = v.as_ref().map(|v| (v - sc.truth).abs() / sc.truth);
    let right = matches!(rel, Ok(r) if r <= 1e-6) && matches!(solids, Ok(n) if n == sc.solids);
    let rel = rel.map_or_else(|e| format!("{e:?}"), |r| format!("{r:.0e}"));
    (
        format!("built, rel {rel}, solids {solids:?}, four-use edges {four:?}"),
        right,
    )
}

#[test]
fn a_flat_end_touching_a_curved_face_along_a_line_builds_wherever_the_seam_lies() {
    let mut table = String::new();
    let (mut ok, mut pin_ok, mut bad) = (0, 0, Vec::new());
    let all = scenes();
    for sc in &all {
        let scx = scx_side(sc);
        let (pin, right) = pin_side(sc);
        pin_ok += usize::from(right);
        match &scx {
            Ok(_) => ok += 1,
            Err(e) => bad.push(format!("{}: {e}", sc.name)),
        }
        let _ = writeln!(
            table,
            "{:<32} scx {:<48} pin {pin}",
            sc.name,
            match &scx {
                Ok(s) | Err(s) => s.as_str(),
            }
        );
    }
    println!("{table}");
    println!(
        "difftest t_line_touch: {} scenes, scx {ok} built to truth, pin {pin_ok} to truth",
        all.len()
    );
    assert!(bad.is_empty(), "{bad:#?}");
}
