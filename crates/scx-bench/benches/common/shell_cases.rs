// Written for solidcorex. Apache-2.0.
//! `CO10b` (research 74): the shell and thicken groups of brep-bench as recipes, each a
//! mechanical translation of the case's own description (its solid or sheet, the faces it
//! opens named by a point on each, the thickness and the side it gives), run through
//! `scx_offset::{shell, thicken}` and through the pin's `solidcore-ops` `shell` and `thicken`.
//! Truth is the manifest's, never a kernel's output.
//!
//! Solids of revolution are a closed profile in (rho, z) turned about the z axis. Sheets are
//! built the way each side builds them: scx as faces on analytic surfaces joined by
//! `scx_stitch`, the pin as an open profile swept or turned with no caps. The pin does not
//! document which side of a sheet its normal is on, so the pin's side is chosen by the point
//! the description names inside the thickened solid (the sign whose result holds it).
//!
//! A refusal while building the sheet or the base is named with a `base:` or `sheet:` prefix, so
//! it is never read as the operation's own.

#![allow(clippy::needless_pass_by_value)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use scx_brep::op::PlainCx;
use std::panic::{AssertUnwindSafe, catch_unwind};

use scx_brep::{Entity, EntityKind, FaceId};
use scx_make::{Bound, Turn, face, nurbs_sheet, revolve, sheet};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame as NFrame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3 as XP3, Vec3 as XV3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, shell, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};
use solidcore_ops as ops;
use solidcore_ops::sweep::{Curve, DraftCorner};

use super::blend_cases::{
    Pc, Solid, arc, ball, blk, cyl, ln, perr, pin_one, pin_solid, poly, prism, rounded, rz, scx_at,
    scx_pc, scx_solid,
};
use super::{
    Brep, Cx, Document, NoTrace, Op, Scratch, Settings, Stop, mm, scx_op, scx_part, torus_at,
};

type Pt = [f64; 3];
type Pt2 = [f64; 2];

/// What a shell recipe starts from.
pub enum Base {
    S(Solid),
    /// A closed profile in (rho, z) turned about the z axis, a whole turn or `Some(angle)`.
    Rev {
        profile: Vec<Pc>,
        turn: Option<f64>,
    },
    Torus(f64, f64),
    /// The base after a Boolean step with a tool.
    Cut(Box<Base>, Op, Solid),
    /// The block at `at` of `size` with a closed cavity inside it: the closed profile in
    /// (rho, z) turned about the world z axis through the origin. scx builds it with no Boolean
    /// (`block_with_cavity`); the pin subtracts the turned solid from the block.
    Hollowed {
        at: Pt,
        size: Pt,
        cavity: Vec<Pc>,
    },
    /// The standard biquadratic NURBS ball of that radius about the origin: one closed face
    /// with a pole at each end (`nurbs_solid`); the pin turns the NURBS half circle.
    NurbsBall(f64),
    /// A polyhedron by its corners and the rings of corners of its faces, counter-clockwise
    /// seen from outside (`polyhedron`); the pin reconstructs it from the faces' triangles.
    Poly {
        corners: Vec<Pt>,
        rings: Vec<Vec<usize>>,
    },
}

/// A shell: the base, the faces opened (a point on each), the
/// thickness (negative inward) and whether the walls join by rounding.
pub struct Shell {
    base: Base,
    open: Vec<Pt>,
    t: f64,
    round: bool,
}

/// Which side a sheet is thickened to, for scx.
#[derive(Clone, Copy)]
pub enum Hw {
    Toward(Pt),
    Out,
    In,
    Both,
}

type ScxSheet = fn(Document) -> Result<Brep, String>;
type PinSheet = fn() -> Result<ops::Body, String>;

pub struct Thick {
    scx: ScxSheet,
    pin: PinSheet,
    hw: Hw,
    /// The thickness on one side (a symmetric thicken is twice this in all).
    t: f64,
    /// A point inside the thickened solid, which names the side for the pin.
    inside: Pt,
    round: bool,
}

pub enum Case {
    Shell(Shell),
    Thick(Thick),
}

pub enum Lookup {
    Case(Case),
    No(&'static str),
}

// ---------------------------------------------------------------------------------------
// Names

/// The variants of a Debug value, outermost first: `Unsupported/Shell/OpenFacesMeet`.
pub fn deep_name(e: &dyn core::fmt::Debug) -> String {
    let s = format!("{e:?}");
    let mut rest = s.as_str();
    let mut out: Vec<&str> = Vec::new();
    loop {
        let end = rest
            .find(|c: char| !c.is_alphanumeric() && c != '_')
            .unwrap_or(rest.len());
        if end == 0 {
            break;
        }
        out.push(&rest[..end]);
        match rest[end..].strip_prefix('(') {
            Some(r) => rest = r,
            None => break,
        }
    }
    out.join("/")
}

// ---------------------------------------------------------------------------------------
// The shell cases

fn shell_of(base: Base, open: &[Pt], t: f64) -> Lookup {
    Lookup::Case(Case::Shell(Shell {
        base,
        open: open.to_vec(),
        t,
        round: false,
    }))
}

pub fn rev(profile: Vec<Pc>) -> Base {
    Base::Rev {
        profile,
        turn: None,
    }
}

pub fn solid(s: Solid) -> Base {
    Base::S(s)
}

fn box_base() -> Base {
    solid(blk([0.0; 3], [10.0, 8.0, 6.0]))
}

const TOP: Pt = [5.0, 4.0, 6.0];
const BOTTOM: Pt = [5.0, 4.0, 0.0];
const FRONT: Pt = [5.0, 0.0, 3.0];
const BACK: Pt = [5.0, 8.0, 3.0];
const LEFT: Pt = [0.0, 4.0, 3.0];
const RIGHT: Pt = [10.0, 4.0, 3.0];

/// The frustum (rho 6 at z 0 to rho 3 at z 4) bored by `bore` (zero: solid), every length
/// times `s`.
fn frustum(bore: f64, s: f64) -> Base {
    rev(poly(&[
        [bore * s, 0.0],
        [6.0 * s, 0.0],
        [3.0 * s, 4.0 * s],
        [bore * s, 4.0 * s],
    ]))
}

pub fn ball_tipped_cone() -> Base {
    let s5 = 5.0_f64.sqrt();
    let tangent = [2.0 / s5, 12.0 - 4.0 / s5];
    let top = [0.0, 13.0 - s5];
    rev(vec![
        ln([0.0, 0.0], [6.0, 0.0]),
        ln([6.0, 0.0], tangent),
        arc([0.0, 12.0 - s5], tangent, top, true),
        ln(top, [0.0, 0.0]),
    ])
}

fn capsule() -> Base {
    rev(vec![
        ln([0.0, 0.0], [5.0, 0.0]),
        ln([5.0, 0.0], [5.0, 10.0]),
        arc([0.0, 10.0], [5.0, 10.0], [0.0, 15.0], true),
        ln([0.0, 15.0], [0.0, 0.0]),
    ])
}

/// The lower half ball of radius 5 (z <= 0).
fn lower_half_ball() -> Base {
    rev(vec![
        arc([0.0, 0.0], [0.0, -5.0], [5.0, 0.0], true),
        ln([5.0, 0.0], [0.0, 0.0]),
        ln([0.0, 0.0], [0.0, -5.0]),
    ])
}

fn upper_half_ball() -> Base {
    rev(vec![
        arc([0.0, 0.0], [5.0, 0.0], [0.0, 5.0], true),
        ln([0.0, 5.0], [0.0, 0.0]),
        ln([0.0, 0.0], [5.0, 0.0]),
    ])
}

/// The part of the ball of radius 5 below the plane z = `z0`.
fn ball_below(z0: f64) -> (Base, Pt) {
    let x = (25.0 - z0 * z0).sqrt();
    (
        rev(vec![
            arc([0.0, 0.0], [0.0, -5.0], [x, z0], true),
            ln([x, z0], [0.0, z0]),
            ln([0.0, z0], [0.0, -5.0]),
        ]),
        rz(x / 2.0, z0),
    )
}

pub fn spheroid(a: f64, c: f64) -> Base {
    rev(spheroid_profile(a, c))
}

/// The right half of the spheroid's section in (rho, z): two quarter ellipses and the axis.
pub fn spheroid_profile(a: f64, c: f64) -> Vec<Pc> {
    let q = |s: Pt2, e: Pt2| Pc::Quarter {
        c: [0.0, 0.0],
        a,
        b: c,
        s,
        e,
        ccw: true,
    };
    vec![
        q([0.0, -c], [a, 0.0]),
        q([a, 0.0], [0.0, c]),
        ln([0.0, c], [0.0, -c]),
    ]
}

/// The brep-bench `geometry/nurbs-sphere` net: nine control points round the axis (u) times
/// five along the meridian (v) with their weights, the first and last meridian points the
/// poles, of radius `r` about the origin.
fn nurbs_ball_scx(r: f64) -> Result<NurbsSurface<3>, String> {
    nurbs_ellipsoid_scx([r; 3])
}

/// The biquadratic NURBS ellipsoid with semi-axes `r` along x, y and z about the origin: the
/// ball with each coordinate scaled, which is exact for a rational surface.
pub fn nurbs_ellipsoid_scx(r: [f64; 3]) -> Result<NurbsSurface<3>, String> {
    let h = FRAC_1_SQRT_2;
    let circle: [([f64; 2], f64); 9] = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], h),
        ([-1.0, 0.0], 1.0),
        ([-1.0, -1.0], h),
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (c, w) in circle {
        for (m, v) in NURBS_MERIDIAN {
            points.push([r[0] * m[0] * c[0], r[1] * m[0] * c[1], r[2] * m[1]]);
            weights.push(w * v);
        }
    }
    let err = |e: &dyn core::fmt::Debug| format!("base:nurbs_ball:{}", deep_name(e));
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .map_err(|e| err(&e))?;
    let v =
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).map_err(|e| err(&e))?;
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 5, points).map_err(|e| err(&e))?,
        Some(Net::new(9, 5, weights).map_err(|e| err(&e))?),
    )
    .map_err(|e| err(&e))
}

/// The meridian's (rho, z) control points of the unit NURBS ball and their weights: a half
/// circle from the south pole to the north.
const NURBS_MERIDIAN: [([f64; 2], f64); 5] = [
    ([0.0, -1.0], 1.0),
    ([1.0, -1.0], FRAC_1_SQRT_2),
    ([1.0, 0.0], 1.0),
    ([1.0, 1.0], FRAC_1_SQRT_2),
    ([0.0, 1.0], 1.0),
];

/// The pin's NURBS ball: the half circle as a rational quadratic, with the axis, turned.
fn nurbs_ball_pin(r: f64) -> Result<ops::Body, String> {
    let points = NURBS_MERIDIAN
        .iter()
        .map(|&([rho, z], w)| [r * rho, 0.0, r * z, w])
        .collect();
    let half = Curve::Nurbs {
        degree: 2,
        points,
        knots: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
    };
    let axis = Curve::Line {
        start: [0.0, 0.0, r],
        end: [0.0, 0.0, -r],
    };
    ops::sweep::revolve(&[half, axis], [0.0; 3], [0.0, 0.0, 1.0], TAU, true).map_err(perr)
}

/// The pin's polyhedron: each ring a planar face of its own, the faces sewn into one solid.
/// (Until the restructure the pin reconstructed it from the faces' triangles; that mesh
/// reconstruction is the app's now.)
fn poly_pin(corners: &[Pt], rings: &[Vec<usize>]) -> Result<ops::Body, String> {
    let faces = rings
        .iter()
        .map(|ring| {
            let edges: Vec<Curve> = (0..ring.len())
                .map(|k| Curve::Line {
                    start: corners[ring[k]],
                    end: corners[ring[(k + 1) % ring.len()]],
                })
                .collect();
            ops::sweep::planar_faces(&edges).map_err(perr)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let refs: Vec<&ops::Body> = faces.iter().collect();
    let sewn = ops::stitch::sew(&refs, 1e-5).map_err(perr)?;
    if sewn.closed {
        Ok(sewn.body)
    } else {
        Err("the pin's polyhedron did not close".to_string())
    }
}

fn l_step() -> Solid {
    prism(
        poly(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [15.0, 20.0],
            [15.0, 5.0],
            [0.0, 5.0],
        ]),
        0.0,
        20.0,
    )
}

fn l_plate() -> Solid {
    prism(
        poly(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [0.0, 15.0],
        ]),
        0.0,
        8.0,
    )
}

fn rounded_plate() -> Solid {
    prism(
        rounded(&[
            ([0.0, 0.0], 2.0),
            ([20.0, 0.0], 2.0),
            ([20.0, 14.0], 2.0),
            ([0.0, 14.0], 2.0),
        ]),
        0.0,
        10.0,
    )
}

/// The 20 by 20 by 10 block bored through along z by a hole of radius 3 at (`x`, 10).
fn drilled(x: f64) -> Base {
    Base::S(blk([0.0; 3], [20.0, 20.0, 10.0]))
        .with_cut(Op::Difference, cyl([x, 10.0, -1.0], 3.0, 12.0))
}

impl Base {
    /// The base with a Boolean step.
    pub fn with_cut(self, op: Op, tool: Solid) -> Self {
        Base::Cut(Box::new(self), op, tool)
    }
}

pub fn lookup(id: &str) -> Option<Lookup> {
    let name = id.split_once('/')?;
    match name.0 {
        "shell" => Some(shell_lookup(name.1)),
        "thicken" => Some(thicken_lookup(name.1)),
        _ => None,
    }
}

fn shell_lookup(id: &str) -> Lookup {
    let ang = 135.0_f64.to_radians();
    let on_bore = |x: f64| [x + 3.0 * ang.cos(), 10.0 + 3.0 * ang.sin(), 5.0];
    match id {
        "ball-tipped-cone-hollowed-past-its-tip" => shell_of(ball_tipped_cone(), &[], -1.5),
        "ball-tipped-cone-shelled-open-past-its-tip" => {
            shell_of(ball_tipped_cone(), &[rz(3.0, 0.0)], -1.5)
        }
        "bored-frustum-sealed-below-its-opening" => {
            shell_of(frustum(1.0, 1.0), &[rz(2.0, 4.0)], -1.0)
        }
        "bored-frustum-sealed-below-its-opening-at-three-point-one-times-the-size" => {
            shell_of(frustum(1.0, 3.1), &[rz(6.2, 12.4)], -3.1)
        }
        "box-five-faces-open" => shell_of(box_base(), &[TOP, FRONT, BACK, LEFT, RIGHT], -1.0),
        "box-hairline-cavity" => shell_of(box_base(), &[TOP], -3.99),
        "box-hollowed" => shell_of(box_base(), &[], -1.0),
        "box-open-top" => shell_of(box_base(), &[TOP], -1.0),
        "box-open-top-and-bottom" => shell_of(box_base(), &[TOP, BOTTOM], -1.0),
        "box-open-top-and-front" => shell_of(box_base(), &[TOP, FRONT], -1.0),
        "box-open-top-outward" => round_shell(box_base(), &[TOP], 1.0),
        "box-open-top-outward-sharp" => shell_of(box_base(), &[TOP], 1.0),
        "box-paper-thin" => shell_of(box_base(), &[TOP], -0.001),
        "box-walls-meeting" => shell_of(box_base(), &[TOP], -4.0),
        "capsule-open-at-its-dome" => shell_of(capsule(), &[rz(3.0, 14.0)], -1.0),
        "capsule-open-base" => shell_of(capsule(), &[rz(2.0, 0.0)], -1.0),
        "cone-open-base" => shell_of(
            rev(poly(&[[0.0, 0.0], [6.0, 0.0], [0.0, 8.0]])),
            &[rz(3.0, 0.0)],
            -1.0,
        ),
        "cylinder-open-top" => shell_of(
            rev(poly(&[[0.0, 0.0], [5.0, 0.0], [5.0, 10.0], [0.0, 10.0]])),
            &[rz(2.0, 10.0)],
            -1.0,
        ),
        "cylinder-side-open" => shell_of(
            rev(poly(&[[0.0, 0.0], [5.0, 0.0], [5.0, 10.0], [0.0, 10.0]])),
            &[rz(5.0, 5.0)],
            -1.0,
        ),
        "drilled-block-open-at-its-bore" => shell_of(drilled(10.0), &[on_bore(10.0)], -1.0),
        "drilled-block-open-top" => shell_of(drilled(10.0), &[[2.0, 2.0, 10.0]], -1.0),
        // The truth is the set within the thickness of the walls: arcs about the neck's
        // corners, the rounded join's wall, not the extended join's mitred one.
        "dumbbell-neck-filled" => round_shell(
            solid(prism(
                poly(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 4.0],
                    [14.0, 4.0],
                    [14.0, 0.0],
                    [24.0, 0.0],
                    [24.0, 10.0],
                    [14.0, 10.0],
                    [14.0, 6.0],
                    [10.0, 6.0],
                    [10.0, 10.0],
                    [0.0, 10.0],
                ]),
                0.0,
                6.0,
            )),
            &[[5.0, 5.0, 6.0]],
            -1.5,
        ),
        "frustum-bottom-rounded-shelled-open-past-its-round" => shell_of(
            rev(rounded(&[
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 1.5),
                ([3.0, 6.0], 0.0),
                ([0.0, 6.0], 0.0),
            ])),
            &[rz(1.0, 6.0)],
            -2.0,
        ),
        "frustum-open-at-both-ends-closing-below-its-top" => {
            shell_of(frustum(0.0, 1.0), &[rz(3.0, 0.0), rz(1.5, 4.0)], -2.7)
        }
        "frustum-sealed-below-its-opening" => shell_of(frustum(0.0, 1.0), &[rz(1.5, 4.0)], -2.7),
        "frustum-too-thick-to-hollow" => shell_of(frustum(0.0, 1.0), &[rz(1.5, 4.0)], -3.5),
        "half-torus-open-ends" => shell_of(
            Base::Rev {
                profile: vec![
                    arc([6.0, 0.0], [8.0, 0.0], [4.0, 0.0], true),
                    arc([6.0, 0.0], [4.0, 0.0], [8.0, 0.0], true),
                ],
                turn: Some(PI),
            },
            &[[6.0, 0.0, 1.0], [-6.0, 0.0, 1.0]],
            -0.5,
        ),
        "hemisphere-open" => shell_of(lower_half_ball(), &[rz(2.0, 0.0)], -1.0),
        "hemisphere-shelled-outward-open-at-its-dome" => {
            shell_of(upper_half_ball(), &[dome()], 1.0)
        }
        "hemisphere-shelled-outward-open-at-its-dome-by-a-half" => {
            shell_of(upper_half_ball(), &[dome()], 0.5)
        }
        "hemisphere-shelled-outward-open-at-its-dome-by-two" => {
            shell_of(upper_half_ball(), &[dome()], 2.0)
        }
        "hole-skin-merging-wall" => shell_of(drilled(15.5), &[[2.0, 2.0, 10.0]], -1.0),
        "l-block-open-at-its-step-outward-sharp" => {
            shell_of(solid(l_step()), &[[7.0, 5.0, 10.0]], 1.0)
        }
        "l-block-open-at-its-step-sharp" => shell_of(solid(l_step()), &[[7.0, 5.0, 10.0]], -1.0),
        "l-block-open-top" => round_shell(solid(l_plate()), &[[2.0, 2.0, 8.0]], -1.0),
        "l-block-open-top-sharp" => shell_of(solid(l_plate()), &[[2.0, 2.0, 8.0]], -1.0),
        "oblate-spheroid-hollowed" => shell_of(spheroid(6.0, 3.0), &[], -1.0),
        "prolate-spheroid-hollowed" => shell_of(spheroid(3.0, 6.0), &[], -1.0),
        "puck-bottom-rounded-shelled-open-past-its-round" => shell_of(
            rev(rounded(&[
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 2.0),
                ([6.0, 10.0], 0.0),
                ([0.0, 10.0], 0.0),
            ])),
            &[rz(2.0, 10.0)],
            -3.0,
        ),
        "round-consumed" => shell_of(solid(rounded_plate()), &[[10.0, 7.0, 10.0]], -3.0),
        "round-shrunk-to-an-edge" => shell_of(solid(rounded_plate()), &[[10.0, 7.0, 10.0]], -2.0),
        "rounded-frustum-hollowed-past-its-rounds" => shell_of(
            rev(rounded(&[
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 1.5),
                ([3.0, 6.0], 1.5),
                ([0.0, 6.0], 0.0),
            ])),
            &[],
            -2.0,
        ),
        "rounded-hemisphere-hollowed-past-its-round" => {
            let s = 15.0_f64.sqrt();
            shell_of(
                rev(vec![
                    ln([0.0, 0.0], [s, 0.0]),
                    arc([s, 1.0], [s, 0.0], [5.0 * s / 4.0, 1.25], true),
                    arc([0.0, 0.0], [5.0 * s / 4.0, 1.25], [0.0, 5.0], true),
                    ln([0.0, 5.0], [0.0, 0.0]),
                ]),
                &[],
                -2.0,
            )
        }
        "rounded-puck-hollowed-past-its-rounds" => shell_of(
            rev(rounded(&[
                ([0.0, 0.0], 0.0),
                ([6.0, 0.0], 2.0),
                ([6.0, 10.0], 2.0),
                ([0.0, 10.0], 0.0),
            ])),
            &[],
            -3.0,
        ),
        "rounded-tray" => shell_of(solid(rounded_plate()), &[[10.0, 7.0, 10.0]], -1.0),
        "sphere-hollowed" => shell_of(solid(ball([0.0; 3], 5.0)), &[], -1.0),
        "sphere-open-at-a-cap" => {
            let (b, open) = ball_below(3.0);
            shell_of(b, &[open], -1.0)
        }
        "sphere-opening-sealed" => {
            let (b, open) = ball_below(4.5);
            shell_of(b, &[open], -1.0)
        }
        "sphere-pinhole-opening" => {
            let (b, open) = ball_below(3.9999);
            shell_of(b, &[open], -1.0)
        }
        "tall-frustum-sealed-below-its-opening" => shell_of(
            rev(poly(&[[0.0, 0.0], [7.0, 0.0], [1.0, 8.0], [0.0, 8.0]])),
            &[rz(0.5, 8.0)],
            -2.0,
        ),
        "torus-hollowed" => shell_of(Base::Torus(6.0, 2.0), &[], -0.5),
        _ => Lookup::No("a shell case with no recipe"),
    }
}

/// A point on the dome of the upper half ball (radius 5, 45 degrees up).
fn dome() -> Pt {
    let r = 5.0 * FRAC_1_SQRT_2;
    rz(r, r)
}

fn round_shell(base: Base, open: &[Pt], t: f64) -> Lookup {
    Lookup::Case(Case::Shell(Shell {
        base,
        open: open.to_vec(),
        t,
        round: true,
    }))
}

// ---------------------------------------------------------------------------------------
// scx: shell

fn scx_frame_of(o: Pt, z: Pt, x: Pt) -> Result<NFrame, String> {
    NFrame::new(
        XP3::new(o[0], o[1], o[2]),
        XV3::new(z[0], z[1], z[2]),
        XV3::new(x[0], x[1], x[2]),
    )
    .ok_or_else(|| "frame".to_string())
}

fn world_frame() -> Result<NFrame, String> {
    scx_frame_of([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

pub fn scx_base(b: &Base, doc: Document) -> Result<Brep, String> {
    match b {
        Base::S(s) => scx_solid(s, doc).map_err(|e| format!("base:{e}")),
        Base::Torus(major, minor) => {
            scx_part(&torus_at(*major, *minor), doc).map_err(|e| format!("base:{e}"))
        }
        Base::Rev { profile, turn } => {
            // frame x = world x, frame y = world z, so the axis is the world z axis
            let f = scx_frame_of([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
            let segs: Vec<_> = profile.iter().map(scx_pc).collect();
            let region = scx_planar::Region::new(segs, Vec::new(), doc.resolution())
                .map_err(|_| "base:region".to_string())?;
            let turn = match turn {
                None => Turn::Full,
                Some(a) => Turn::Partial { from: 0.0, to: *a },
            };
            revolve(&region, &f, turn, &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(|e| format!("base:{}", e.name()))
        }
        Base::Cut(inner, op, tool) => {
            let body = scx_base(inner, doc)?;
            let tool = scx_solid(tool, doc).map_err(|e| format!("base:{e}"))?;
            scx_cut(&body, &tool, *op, doc)
        }
        Base::Hollowed { at, size, cavity } => {
            let block = scx_frame_of(*at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?;
            let turned = scx_frame_of([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])?;
            let segs: Vec<_> = cavity.iter().map(scx_pc).collect();
            let region = scx_planar::Region::new(segs, Vec::new(), doc.resolution())
                .map_err(|_| "base:region".to_string())?;
            let size = [mm(size[0]), mm(size[1]), mm(size[2])];
            scx_make::block_with_cavity(
                &block,
                size,
                &region,
                &turned,
                &mut PlainCx::new().cx(&doc),
            )
            .map(|m| m.body)
            .map_err(|e| format!("base:{}", e.name()))
        }
        Base::NurbsBall(r) => {
            scx_make::nurbs_solid(nurbs_ball_scx(*r)?, &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(|e| format!("base:{}", e.name()))
        }
        Base::Poly { corners, rings } => {
            let corners: Vec<_> = corners.iter().map(|c| XP3::new(c[0], c[1], c[2])).collect();
            scx_make::polyhedron(&corners, rings, &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(|e| format!("base:{}", e.name()))
        }
    }
}

pub fn scx_cut(body: &Brep, tool: &Brep, op: Op, doc: Document) -> Result<Brep, String> {
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(body, tool, scx_op(op), &mut cx)
        .map(|d| d.body)
        .map_err(|e| format!("base:{}", e.name()))
}

fn scx_shell(sp: &Shell) -> Result<Brep, String> {
    let doc = Document::default();
    let body = scx_base(&sp.base, doc)?;
    let mut open: Vec<FaceId> = Vec::new();
    for p in &sp.open {
        match scx_at(&body, &[*p], EntityKind::Face)?.first() {
            Some(Entity::Face(f)) => open.push(*f),
            _ => return Err("pick:face".to_string()),
        }
    }
    let join = if sp.round { Join::Round } else { Join::Extend };
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(&body, &open, mm(sp.t), join, &mut cx)
        .map(|d| d.body)
        .map_err(|e| deep_name(&e))
}

// ---------------------------------------------------------------------------------------
// The pin: shell

pub fn pin_fixes() -> Result<(), String> {
    ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
        .map_err(perr)
}

fn pin_curves(profile: &[Pc]) -> Vec<Curve> {
    profile
        .iter()
        .map(|p| match *p {
            Pc::Line(a, b) => Curve::Line {
                start: [a[0], 0.0, a[1]],
                end: [b[0], 0.0, b[1]],
            },
            Pc::Arc { c, s, e, ccw } => {
                // turning counter-clockwise about -y runs from +x toward +z
                let (axis, sg) = if ccw {
                    ([0.0, -1.0, 0.0], 1.0)
                } else {
                    ([0.0, 1.0, 0.0], -1.0)
                };
                let th = |q: Pt2| (sg * (q[1] - c[1])).atan2(q[0] - c[0]);
                let start = th(s);
                let mut sweep = th(e) - start;
                while sweep <= 1e-12 {
                    sweep += TAU;
                }
                while sweep > TAU {
                    sweep -= TAU;
                }
                Curve::Arc {
                    center: [c[0], 0.0, c[1]],
                    axis,
                    reference: [1.0, 0.0, 0.0],
                    radius: (s[0] - c[0]).hypot(s[1] - c[1]),
                    start,
                    end: start + sweep,
                }
            }
            Pc::Quarter { c, s, e, .. } => Curve::Nurbs {
                degree: 2,
                points: vec![
                    [s[0], 0.0, s[1], 1.0],
                    [s[0] + e[0] - c[0], 0.0, s[1] + e[1] - c[1], FRAC_1_SQRT_2],
                    [e[0], 0.0, e[1], 1.0],
                ],
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            },
        })
        .collect()
}

pub fn pin_base(b: &Base) -> Result<ops::Body, String> {
    match b {
        Base::S(s) => pin_solid(s),
        Base::Torus(major, minor) => ops::make_torus([0.0; 3], *major, *minor).map_err(perr),
        Base::Rev { profile, turn } => ops::sweep::revolve(
            &pin_curves(profile),
            [0.0; 3],
            [0.0, 0.0, 1.0],
            turn.unwrap_or(TAU),
            true,
        )
        .map_err(perr),
        Base::Cut(inner, op, tool) => {
            let body = pin_base(inner)?;
            let tool = pin_solid(tool)?;
            pin_cut(body, tool, *op)
        }
        Base::Hollowed { at, size, cavity } => {
            let block = pin_solid(&blk(*at, *size))?;
            pin_cut(block, pin_base(&rev(cavity.clone()))?, Op::Difference)
        }
        Base::NurbsBall(r) => nurbs_ball_pin(*r),
        Base::Poly { corners, rings } => poly_pin(corners, rings),
    }
}

pub fn pin_cut(body: ops::Body, tool: ops::Body, op: Op) -> Result<ops::Body, String> {
    let o = match op {
        Op::Union => ops::BooleanOp::Union,
        Op::Intersection => ops::BooleanOp::Intersect,
        Op::Difference => ops::BooleanOp::Subtract,
    };
    ops::boolean::boolean(body, tool, o)
        .map_err(perr)?
        .ok_or_else(|| "Empty".to_string())
}

fn pin_shell(sp: &Shell) -> Result<(f64, f64), String> {
    pin_fixes()?;
    let body = pin_base(&sp.base)?;
    let mut open = Vec::new();
    for p in &sp.open {
        open.push(pin_one(&body, *p, true)?);
    }
    let order = body.own_order();
    ops::shell(&body, &order, &open, sp.t).map_err(perr)?;
    pin_measure(&body)
}

pub fn pin_measure(body: &ops::Body) -> Result<(f64, f64), String> {
    let v = body.volume(super::ACCURACY).map_err(perr)?;
    let a = body.area(super::ACCURACY).map_err(perr)?;
    Ok((v, a))
}

// ---------------------------------------------------------------------------------------
// The thicken cases

const S3: f64 = 1.732_050_807_568_877_2;

fn thick(scx: ScxSheet, pin: PinSheet, hw: Hw, t: f64, inside: Pt) -> Lookup {
    Lookup::Case(Case::Thick(Thick {
        scx,
        pin,
        hw,
        t,
        inside,
        round: false,
    }))
}

fn thick_round(scx: ScxSheet, pin: PinSheet, hw: Hw, t: f64, inside: Pt) -> Lookup {
    Lookup::Case(Case::Thick(Thick {
        scx,
        pin,
        hw,
        t,
        inside,
        round: true,
    }))
}

fn thicken_lookup(id: &str) -> Lookup {
    match id {
        "rectangle" => thick(
            |d| {
                plane_sheet(
                    d,
                    [0.0; 3],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                    &rect(10.0, 8.0),
                    &[],
                )
            },
            || pin_extrude(&[pl([0.0; 3], [10.0, 0.0, 0.0])], [0.0, 1.0, 0.0], 8.0),
            Hw::Toward([5.0, 4.0, 1.0]),
            2.0,
            [5.0, 4.0, 1.0],
        ),
        "plate-with-holes" => thick(
            |d| {
                plane_sheet(
                    d,
                    [0.0; 3],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                    &poly(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]),
                    &[circle([-5.0, 0.0], 3.0), circle([5.0, 0.0], 3.0)],
                )
            },
            || {
                let mut loops = vec![
                    pl([-10.0, -10.0, 0.0], [10.0, -10.0, 0.0]),
                    pl([10.0, -10.0, 0.0], [10.0, 10.0, 0.0]),
                    pl([10.0, 10.0, 0.0], [-10.0, 10.0, 0.0]),
                    pl([-10.0, 10.0, 0.0], [-10.0, -10.0, 0.0]),
                ];
                for x in [-5.0, 5.0] {
                    loops.push(Curve::Arc {
                        center: [x, 0.0, 0.0],
                        axis: [0.0, 0.0, 1.0],
                        reference: [1.0, 0.0, 0.0],
                        radius: 3.0,
                        start: 0.0,
                        end: TAU,
                    });
                }
                ops::sweep::planar_faces(&loops).map_err(perr)
            },
            Hw::Both,
            1.0,
            [0.0, 6.0, 0.5],
        ),
        "angle-bracket-inward" => thick(
            angle_scx,
            angle_pin,
            Hw::Toward([5.0, 4.0, 0.5]),
            1.0,
            [5.0, 4.0, 0.5],
        ),
        "angle-bracket-sharp" => thick(
            angle_scx,
            angle_pin,
            Hw::Toward([5.0, 4.0, -0.5]),
            1.0,
            [5.0, 4.0, -0.5],
        ),
        "angle-bracket-rounded" => thick_round(
            angle_scx,
            angle_pin,
            Hw::Toward([5.0, 4.0, -0.5]),
            1.0,
            [5.0, 4.0, -0.5],
        ),
        "v-bracket-sharp" => thick(
            v_scx,
            v_pin,
            Hw::Toward([5.0, 4.0, -0.5]),
            1.0,
            [5.0, 4.0, -0.5],
        ),
        // A sheet of several faces has no one natural normal (its faces' are turned to agree
        // with the lowest face's, whichever that is), so the side is named by the inside point.
        "bent-flange" => thick(
            bent_scx,
            bent_pin,
            Hw::Toward([-5.0, 4.0, -0.5]),
            1.0,
            [-5.0, 4.0, -0.5],
        ),
        "bent-flange-past-its-bend" => thick(
            bent_scx,
            bent_pin,
            Hw::Toward([-5.0, 4.0, 1.5]),
            3.0,
            [-5.0, 4.0, 1.5],
        ),
        "cone-frustum" => thick(cone_scx, cone_pin, Hw::Out, 1.0, rz(4.9, 2.3)),
        "cup-past-its-bend" => thick(
            |d| cup_scx(d, 4.0, 2.0, 10.0),
            || cup_pin(4.0, 2.0, 10.0),
            Hw::Toward(rz(5.0, 9.0)),
            3.0,
            rz(5.0, 9.0),
        ),
        "narrow-cup-thickened-twice-its-bend" => thick(
            |d| cup_scx(d, 3.0, 2.0, 10.0),
            || cup_pin(3.0, 2.0, 10.0),
            Hw::Toward(rz(3.0, 9.0)),
            4.0,
            rz(3.0, 9.0),
        ),
        "pan-thickened-three-times-its-bend" => thick(
            |d| cup_scx(d, 5.0, 1.0, 8.0),
            || cup_pin(5.0, 1.0, 8.0),
            Hw::Toward(rz(4.5, 6.0)),
            3.0,
            rz(4.5, 6.0),
        ),
        "half-pipe-inward" => thick(half_pipe_scx, half_pipe_pin, Hw::In, 2.0, [0.0, 4.0, 5.0]),
        "half-pipe-outward" => thick(half_pipe_scx, half_pipe_pin, Hw::Out, 1.0, [0.0, 5.5, 5.0]),
        "tube" => thick(tube_scx, tube_pin, Hw::Out, 1.0, rz(5.5, 5.0)),
        "hemisphere-both-sides" => thick(
            |d| sphere_part_scx(d, 5.0, 0.5, 1.0),
            || pin_turn(&[parc([0.0, 0.0], 5.0, 0.0, PI / 2.0)]),
            Hw::Both,
            1.0,
            polar(4.5, 45.0),
        ),
        "hemisphere-to-its-center" => thick(
            |d| sphere_part_scx(d, 5.0, 0.5, 1.0),
            || pin_turn(&[parc([0.0, 0.0], 5.0, 0.0, PI / 2.0)]),
            Hw::In,
            5.0,
            polar(2.5, 45.0),
        ),
        "sphere-skin" => thick(
            |d| sphere_part_scx(d, 5.0, 0.0, 1.0),
            || pin_turn(&[parc([0.0, 0.0], 5.0, -PI / 2.0, PI / 2.0)]),
            Hw::Out,
            1.0,
            polar(5.5, 30.0),
        ),
        "spherical-cap" => thick(
            |d| {
                let lat = 0.6_f64.asin();
                let s = Sphere::new(world_frame()?, Length::from_mm(10.0), Sense::Forward)
                    .map_err(|e| format!("sheet:{}", deep_name(&e)))?;
                let v0 = s.from_step(Point2::new(0.0, lat)).y;
                on_face(d, Surface::Sphere(s), bound(0.0, v0, 1.0, 1.0)?)
            },
            || pin_turn(&[parc([0.0, 0.0], 10.0, 0.6_f64.asin(), PI / 2.0)]),
            Hw::Out,
            2.0,
            polar(11.0, 70.0),
        ),
        "torus-inner-half" => thick(
            |d| {
                let t = Torus::new(
                    world_frame()?,
                    Length::from_mm(6.0),
                    Length::from_mm(2.0),
                    Sense::Forward,
                )
                .map_err(|e| format!("sheet:{}", deep_name(&e)))?;
                on_face(d, Surface::Torus(t), bound(0.0, 0.25, 1.0, 0.75)?)
            },
            || pin_turn(&[parc([6.0, 0.0], 2.0, PI / 2.0, 3.0 * PI / 2.0)]),
            Hw::Out,
            1.0,
            rz(3.5, 0.0),
        ),
        "open-box-inward" => thick(
            open_box_scx,
            || Err("nosheet".to_string()),
            Hw::Toward([0.5, 5.0, 5.0]),
            1.0,
            [0.5, 5.0, 5.0],
        ),
        "open-box-outward-sharp" => thick(
            open_box_scx,
            || Err("nosheet".to_string()),
            Hw::Toward([-0.5, 5.0, 5.0]),
            1.0,
            [-0.5, 5.0, 5.0],
        ),
        "open-box-outward-rounded" => thick_round(
            open_box_scx,
            || Err("nosheet".to_string()),
            Hw::Toward([-0.5, 5.0, 5.0]),
            1.0,
            [-0.5, 5.0, 5.0],
        ),
        // The sheet is thickened to its concave side (up, toward the focus), so the point
        // inside the result is 0.5 above the vertex.
        "parabolic-trough" => thick(
            trough_scx,
            trough_pin,
            Hw::Toward([0.0, 5.0, -1.5]),
            1.0,
            [0.0, 5.0, -1.5],
        ),
        _ => Lookup::No("a thicken case with no recipe"),
    }
}

/// A point at 135 degrees round the z axis, `radius` from the origin, `elev` degrees up.
fn polar(radius: f64, elev: f64) -> Pt {
    let e = elev.to_radians();
    rz(radius * e.cos(), radius * e.sin())
}

fn rect(w: f64, h: f64) -> Vec<Pc> {
    poly(&[[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]])
}

fn circle(c: Pt2, r: f64) -> Vec<Pc> {
    vec![
        arc(c, [c[0] + r, c[1]], [c[0] - r, c[1]], true),
        arc(c, [c[0] - r, c[1]], [c[0] + r, c[1]], true),
    ]
}

// ---- scx sheets

fn plane_sheet(
    doc: Document,
    o: Pt,
    z: Pt,
    x: Pt,
    outer: &[Pc],
    holes: &[Vec<Pc>],
) -> Result<Brep, String> {
    let f = scx_frame_of(o, z, x)?;
    let segs = |v: &[Pc]| v.iter().map(scx_pc).collect::<Vec<_>>();
    let region = scx_planar::Region::new(
        segs(outer),
        holes.iter().map(|h| segs(h)).collect(),
        doc.resolution(),
    )
    .map_err(|_| "sheet:region".to_string())?;
    sheet(&[region], &f, &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|e| format!("sheet:{}", e.name()))
}

fn bound(u0: f64, v0: f64, u1: f64, v1: f64) -> Result<Bound, String> {
    Extent2d::from_bounds(u0, v0, u1, v1)
        .map(Bound::Box)
        .ok_or_else(|| "sheet:box".to_string())
}

fn on_face(doc: Document, s: Surface, b: Bound) -> Result<Brep, String> {
    face(&s, &b, &mut PlainCx::new().cx(&doc))
        .map(|m| m.body)
        .map_err(|e| format!("sheet:{}", e.name()))
}

fn cylinder_at(o: Pt, z: Pt, x: Pt, r: f64) -> Result<Surface, String> {
    Cylinder::new(scx_frame_of(o, z, x)?, Length::from_mm(r), Sense::Forward)
        .map(Surface::Cylinder)
        .map_err(|e| format!("sheet:{}", deep_name(&e)))
}

fn joined(parts: Vec<Brep>, doc: Document) -> Result<Brep, String> {
    let refs: Vec<&Brep> = parts.iter().collect();
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&refs, Want::Sheets, &mut cx)
        .map(|s| s.done.body)
        .map_err(|e| format!("sheet:stitch:{}", deep_name(&e)))
}

/// The floor (0..10 by 0..8 in z = 0) and the wall (y 0..8, z 0..10 in x = 0).
fn angle_scx(d: Document) -> Result<Brep, String> {
    let floor = plane_sheet(
        d,
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        &rect(10.0, 8.0),
        &[],
    )?;
    let wall = plane_sheet(
        d,
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        &rect(8.0, 10.0),
        &[],
    )?;
    joined(vec![floor, wall], d)
}

fn v_scx(d: Document) -> Result<Brep, String> {
    let floor = plane_sheet(
        d,
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        &rect(10.0, 8.0),
        &[],
    )?;
    let wall = plane_sheet(
        d,
        [0.0; 3],
        [-S3 / 2.0, 0.0, 0.5],
        [0.5, 0.0, S3 / 2.0],
        &rect(10.0, 8.0),
        &[],
    )?;
    joined(vec![floor, wall], d)
}

fn bent_scx(d: Document) -> Result<Brep, String> {
    let floor = plane_sheet(
        d,
        [-10.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        &rect(10.0, 8.0),
        &[],
    )?;
    // the bend about the line through (0, ., 2) along y; u = 0 on +x, turning toward -z
    let bend = on_face(
        d,
        cylinder_at([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], 2.0)?,
        bound(0.0, 0.0, PI, 8.0)?,
    )?;
    let wall = plane_sheet(
        d,
        [2.0, 0.0, 2.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        &rect(8.0, 10.0),
        &[],
    )?;
    joined(vec![floor, bend, wall], d)
}

fn cone_scx(d: Document) -> Result<Brep, String> {
    let c = Cone::new(
        world_frame()?,
        Length::from_mm(6.0),
        -(0.75_f64).atan(),
        Sense::Forward,
    )
    .map_err(|e| format!("sheet:{}", deep_name(&e)))?;
    on_face(d, Surface::Cone(c), bound(0.0, 0.0, 1.0, 4.0)?)
}

/// A cup: the floor disk of radius `a`, the quarter torus of tube radius `r` about the circle
/// of radius `a` at z = `r`, and the wall of radius `a + r` up to z = `top`.
fn cup_scx(d: Document, a: f64, r: f64, top: f64) -> Result<Brep, String> {
    let floor = plane_sheet(
        d,
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        &circle([0.0, 0.0], a),
        &[],
    )?;
    let frame = scx_frame_of([0.0, 0.0, r], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?;
    let t = Torus::new(
        frame,
        Length::from_mm(a),
        Length::from_mm(r),
        Sense::Forward,
    )
    .map_err(|e| format!("sheet:{}", deep_name(&e)))?;
    let bend = on_face(d, Surface::Torus(t), bound(0.0, 0.75, 1.0, 1.0)?)?;
    let wall = on_face(
        d,
        cylinder_at([0.0, 0.0, r], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], a + r)?,
        bound(0.0, 0.0, TAU * (a + r), top - r)?,
    )?;
    joined(vec![floor, bend, wall], d)
}

fn half_pipe_scx(d: Document) -> Result<Brep, String> {
    on_face(
        d,
        cylinder_at([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0)?,
        bound(0.0, 0.0, 5.0 * PI, 10.0)?,
    )
}

fn tube_scx(d: Document) -> Result<Brep, String> {
    on_face(
        d,
        cylinder_at([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 5.0)?,
        bound(0.0, 0.0, TAU * 5.0, 10.0)?,
    )
}

/// The sphere of radius `r` about the origin from v = `v0` to `v1`, all the way round.
fn sphere_part_scx(d: Document, r: f64, v0: f64, v1: f64) -> Result<Brep, String> {
    let s = Sphere::new(world_frame()?, Length::from_mm(r), Sense::Forward)
        .map_err(|e| format!("sheet:{}", deep_name(&e)))?;
    on_face(d, Surface::Sphere(s), bound(0.0, v0, 1.0, v1)?)
}

fn open_box_scx(d: Document) -> Result<Brep, String> {
    let sq = rect(10.0, 10.0);
    let faces = vec![
        plane_sheet(d, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], &sq, &[])?,
        plane_sheet(d, [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], &sq, &[])?,
        plane_sheet(
            d,
            [10.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            &sq,
            &[],
        )?,
        plane_sheet(d, [0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], &sq, &[])?,
        plane_sheet(
            d,
            [0.0, 10.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            &sq,
            &[],
        )?,
    ];
    joined(faces, d)
}

// ---- pin sheets

fn pl(a: Pt, b: Pt) -> Curve {
    Curve::Line { start: a, end: b }
}

/// An arc in the xz plane about `c`, counter-clockwise (from +x toward +z), from angle `a0` to `a1`.
fn parc(c: Pt2, r: f64, a0: f64, a1: f64) -> Curve {
    Curve::Arc {
        center: [c[0], 0.0, c[1]],
        axis: [0.0, -1.0, 0.0],
        reference: [1.0, 0.0, 0.0],
        radius: r,
        start: a0,
        end: a1,
    }
}

fn pin_extrude(profile: &[Curve], dir: Pt, dist: f64) -> Result<ops::Body, String> {
    ops::sweep::extrude(profile, dir, dist, 0.0, DraftCorner::default(), false).map_err(perr)
}

/// The profile turned a whole turn about the z axis, no caps: a sheet.
fn pin_turn(profile: &[Curve]) -> Result<ops::Body, String> {
    ops::sweep::revolve(profile, [0.0; 3], [0.0, 0.0, 1.0], TAU, false).map_err(perr)
}

/// The parabolic trough `z = x^2 / 8`, `x` in `[-4, 4]`, `y` in `[0, 10]`: the B-spline
/// surface of degree 2 by 1 with no interior knots, weights 1 and control points
/// `(-4, y, 2)`, `(0, y, -2)`, `(4, y, 2)` at `y = 0` and `y = 10` (the case's own).
fn trough_scx(d: Document) -> Result<Brep, String> {
    let sheet_err = |e: &dyn core::fmt::Debug| format!("sheet:{}", deep_name(e));
    let net = Net::new(
        3,
        2,
        vec![
            [-4.0, 0.0, 2.0],
            [-4.0, 10.0, 2.0],
            [0.0, 0.0, -2.0],
            [0.0, 10.0, -2.0],
            [4.0, 0.0, 2.0],
            [4.0, 10.0, 2.0],
        ],
    )
    .map_err(|e| sheet_err(&e))?;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).map_err(|e| sheet_err(&e))?;
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|e| sheet_err(&e))?;
    let surface = NurbsSurface::new(ku, kv, net, None).map_err(|e| sheet_err(&e))?;
    nurbs_sheet(surface, None, &mut PlainCx::new().cx(&d))
        .map(|m| m.body)
        .map_err(|e| format!("sheet:{}", e.name()))
}

/// The trough's profile (the same parabola as a quadratic Bezier) extruded along y, no caps.
fn trough_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[Curve::Nurbs {
            degree: 2,
            points: vec![
                [-4.0, 0.0, 2.0, 1.0],
                [0.0, 0.0, -2.0, 1.0],
                [4.0, 0.0, 2.0, 1.0],
            ],
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        }],
        [0.0, 1.0, 0.0],
        10.0,
    )
}

fn angle_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[
            pl([10.0, 0.0, 0.0], [0.0; 3]),
            pl([0.0; 3], [0.0, 0.0, 10.0]),
        ],
        [0.0, 1.0, 0.0],
        8.0,
    )
}

fn v_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[
            pl([10.0, 0.0, 0.0], [0.0; 3]),
            pl([0.0; 3], [5.0, 0.0, 5.0 * S3]),
        ],
        [0.0, 1.0, 0.0],
        8.0,
    )
}

fn bent_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[
            pl([-10.0, 0.0, 0.0], [0.0; 3]),
            parc([0.0, 2.0], 2.0, -PI / 2.0, 0.0),
            pl([2.0, 0.0, 2.0], [2.0, 0.0, 12.0]),
        ],
        [0.0, 1.0, 0.0],
        8.0,
    )
}

fn cone_pin() -> Result<ops::Body, String> {
    pin_turn(&[pl([6.0, 0.0, 0.0], [3.0, 0.0, 4.0])])
}

fn cup_pin(a: f64, r: f64, top: f64) -> Result<ops::Body, String> {
    pin_turn(&[
        pl([0.0; 3], [a, 0.0, 0.0]),
        parc([a, r], r, -PI / 2.0, 0.0),
        pl([a + r, 0.0, r], [a + r, 0.0, top]),
    ])
}

fn half_pipe_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[Curve::Arc {
            center: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            reference: [1.0, 0.0, 0.0],
            radius: 5.0,
            start: 0.0,
            end: PI,
        }],
        [0.0, 0.0, 1.0],
        10.0,
    )
}

fn tube_pin() -> Result<ops::Body, String> {
    pin_extrude(
        &[Curve::Arc {
            center: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            reference: [1.0, 0.0, 0.0],
            radius: 5.0,
            start: 0.0,
            end: TAU,
        }],
        [0.0, 0.0, 1.0],
        10.0,
    )
}

// ---------------------------------------------------------------------------------------
// Running

fn scx_thicken(c: &Thick) -> Result<Brep, String> {
    let doc = Document::default();
    let sheet = (c.scx)(doc)?;
    let len = Length::from_mm(c.t);
    let how = match c.hw {
        Hw::Toward(p) => Thicken::Toward {
            point: XP3::new(p[0], p[1], p[2]),
            thickness: len,
        },
        Hw::Out => Thicken::Out(len),
        Hw::In => Thicken::In(len),
        Hw::Both => Thicken::Both {
            out: len,
            inside: len,
        },
    };
    let join = if c.round { Join::Round } else { Join::Extend };
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_budget(1_000_000_000);
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(&sheet, how, join, &mut cx)
        .map(|d| d.body)
        .map_err(|e| deep_name(&e))
}

fn pin_thicken(c: &Thick) -> Result<(f64, f64), String> {
    pin_fixes()?;
    let sheet = (c.pin)()?;
    let sym = matches!(c.hw, Hw::Both);
    let total = if sym { 2.0 * c.t } else { c.t };
    let mut first: Option<ops::Body> = None;
    let mut last = String::from("side");
    let mut refused_one = false;
    for sign in [1.0, -1.0] {
        let b = match sheet.copy() {
            Ok(b) => b,
            Err(e) => return Err(perr(e)),
        };
        if let Err(e) = ops::thicken(&b, sign * total, sym) {
            last = perr(e);
            refused_one = true;
            continue;
        }
        let on_side = b
            .classify_point(c.inside)
            .is_ok_and(|k| format!("{k:?}") == "Inside");
        if on_side {
            return pin_measure(&b);
        }
        if first.is_none() {
            first = Some(b);
        }
    }
    // One sign refused: the other side's solid is the wrong side, not the pin's answer.
    match first {
        Some(b) if !refused_one => pin_measure(&b),
        _ => Err(last),
    }
}

pub fn scx_run(c: &Case) -> Result<Brep, String> {
    catch_unwind(AssertUnwindSafe(|| match c {
        Case::Shell(s) => scx_shell(s),
        Case::Thick(t) => scx_thicken(t),
    }))
    .unwrap_or_else(|_| Err("panic".to_string()))
}

pub fn pin_run(c: &Case) -> Result<(f64, f64), String> {
    catch_unwind(AssertUnwindSafe(|| match c {
        Case::Shell(s) => pin_shell(s),
        Case::Thick(t) => pin_thicken(t),
    }))
    .unwrap_or_else(|_| Err("panic".to_string()))
}
