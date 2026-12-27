// Written for solidcorex. Apache-2.0.
//! Row `PF10347`: a prism's upright edge rounded in one call with the rims above and below it,
//! one rim of the upright's radius and the other of another. The corner of unlike radii was
//! filled by the setback, which is another solid, because the upright ended on asked edges at
//! its other end; now the upright goes first with the rim it closes on, and the other rim
//! rolls round it.
//!
//! What the upright takes off the prism with its rims rounded (`2 t` the wedge, `r` the
//! upright's radius, `K = cot t - (pi / 2 - t)`, a level section's loss for a unit radius):
//!
//! - between the rims `K r^2` a unit of height;
//! - beside a rim of `R <= r`, whose walls at a height stand in by `d`, `K (r - d)^2`: the
//!   rim rolls round the upright's cylinder;
//! - beside a rim of `R > r`, what lies between the two rims' cylinders and the ball of `r`
//!   that rolls on along their mitre, an ellipse for its centre: a quadrature in the
//!   ball's own normal planes ([`along_mitre`]).
//!
//! No figure is taken from a build.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::print_stdout,
    clippy::struct_excessive_bools
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_bodyq::{closest_to_point, nurbs_twin};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The prism's height, but for the short ones.
const H: f64 = 20.0;

/// `f` over `[a, b]` by Simpson's rule.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 128;
    let h = (b - a) / f64::from(N);
    let sum: f64 = (0..=N)
        .map(|i| {
            let w = if i == 0 || i == N {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// What lies outside the ball of `r` rolled along the mitre of two rims of `big > r`, from
/// their axes' height up (module docs).
///
/// From the axes' meeting point, the plan's bisector along `x`: the ball's centre runs on
/// `(-a cos s, 0, b sin s)`, `b = big - r`, `a = b / sin t`. In its normal plane the ball and
/// the rim's cylinder bound the region from the outward normal to the contact direction.
fn along_mitre(big: f64, r: f64, t: f64) -> f64 {
    let b = big - r;
    let a = b / fmath::sin(t);
    // the horizontal normal of the leg on `y > 0`
    let wall = [-fmath::sin(t), fmath::cos(t)];
    2.0 * simpson(0.0, FRAC_PI_2, |s| {
        let (sin, cos) = (fmath::sin(s), fmath::cos(s));
        let (cx, cz) = (-a * cos, b * sin);
        let speed = ((a * sin) * (a * sin) + (b * cos) * (b * cos)).sqrt();
        let n = [-b * cos / speed, a * sin / speed];
        let bend = a * b / (speed * speed * speed);
        let q = cx * wall[0];
        let u = [q * wall[0] / b, q * wall[1] / b, cz / b];
        let to = fmath::atan2(u[1], u[0] * n[0] + u[2] * n[1]);
        speed
            * simpson(0.0, to, |f| {
                let (sf, cf) = (fmath::sin(f), fmath::cos(f));
                let (dq, dz) = (cf * n[0] * wall[0] + sf * wall[1], cf * n[1]);
                let (l, m) = (dq * dq + dz * dz, q * dq + cz * dz);
                let c = b * b - big * big;
                let out = (-m + (m * m - l * c).sqrt()) / l;
                (out * out - r * r) / 2.0 + bend * cf * (out * out * out - r * r * r) / 3.0
            })
    })
}

/// What an upright round of `r` takes off a prism of height `h`, wedge `wedge` degrees, with
/// rims of `rims` (module docs; 0: a sharp rim).
fn taken(h: f64, wedge: f64, r: f64, rims: [f64; 2]) -> f64 {
    let t = (0.5 * wedge).to_radians();
    let k = fmath::cos(t) / fmath::sin(t) - (FRAC_PI_2 - t);
    let beside = |big: f64| {
        if big > r {
            along_mitre(big, r, t)
        } else {
            // the wall stands in by `big (1 - sin s)` at `big (1 - cos s)` short of the rim's
            // plane
            simpson(0.0, FRAC_PI_2, |s| {
                let left = r - big * (1.0 - fmath::sin(s));
                k * left * left * big * fmath::sin(s)
            })
        }
    };
    k * r * r * (h - rims[0] - rims[1]) + beside(rims[0]) + beside(rims[1])
}

/// How a prism stands and what it is stored as.
#[derive(Debug, Clone, Copy)]
struct Stand {
    mirrored: bool,
    /// Turned about two axes and moved this far out.
    out: Option<f64>,
    /// A cavity in a block: the rounds are concave.
    cavity: bool,
    nets: bool,
    proofs: Proofs,
    promotes: bool,
}

const PLAIN: Stand = Stand {
    mirrored: false,
    out: None,
    cavity: false,
    nets: false,
    proofs: Proofs::Prove,
    promotes: true,
};

impl Stand {
    fn at(self, p: [f64; 3]) -> Point3 {
        let y = if self.mirrored { -p[1] } else { p[1] };
        let [x, z] = [p[0], p[2]];
        let Some(out) = self.out else {
            return Point3::new(x, y, z);
        };
        let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
        let (x, y) = (x * c - y * s, x * s + y * c);
        let (y, z) = (y * c - z * s, y * s + z * c);
        Point3::new(x + out, y - out, z + 0.5 * out)
    }

    fn cx<T>(self, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(self.proofs)
            .with_geometry_promotion_disabled(!self.promotes);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// The prism over `plan` from `z` to `z + h`.
    fn prism(self, plan: &[[f64; 2]; 4], [z, h]: [f64; 2]) -> Brep {
        let c: Vec<Point3> = [z, z + h]
            .iter()
            .flat_map(|&z| plan.iter().map(move |q| self.at([q[0], q[1], z])))
            .collect();
        let mut rings: Vec<Vec<usize>> = vec![
            vec![0, 3, 2, 1],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ];
        if self.mirrored {
            for ring in &mut rings {
                ring.reverse();
            }
        }
        let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
        scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
            .unwrap()
            .body
    }

    fn body(self, plan: &[[f64; 2]; 4], h: f64) -> Brep {
        let mut b = self.prism(plan, [0.0, h]);
        if self.cavity {
            let around = [[-30.0, -60.0], [90.0, -60.0], [90.0, 60.0], [-30.0, 60.0]];
            let block = self.prism(&around, [-20.0, h + 40.0]);
            b = PLAIN
                .cx(|cx| boolean(&block, &b, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
        }
        if self.nets {
            b = nurbs_twin(&b, &[]).unwrap().body;
        }
        b
    }
}

fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-3, "{at:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{at:?}: {other:?}"),
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A blend's refusal: its cause's stable name and what it says. A body it returns is never one.
#[derive(Debug, Clone)]
struct Refusal {
    name: &'static str,
    #[allow(dead_code, reason = "read by its Debug text")]
    said: String,
}

impl From<InsertError> for Refusal {
    fn from(e: InsertError) -> Self {
        Self {
            name: e.name(),
            said: format!("{e:?}").chars().take(200).collect(),
        }
    }
}

/// `asks` on `b` as `stand` has them built: a refusal, or a body that is a solid by the full check.
///
/// # Panics
///
/// Where the body returned is no solid.
fn blended(b: &Brep, asks: &[BlendAsk], stand: Stand) -> Result<Brep, Refusal> {
    if asks.is_empty() {
        return Ok(b.clone());
    }
    let out = stand
        .cx(|cx| blend_with(b, asks, &BlendOptions::default(), cx))?
        .done
        .body;
    let class = stand.cx(|cx| scx_check::check(&out, cx, Scope::Full).map(|c| c.class));
    assert!(
        matches!(class, Ok(Class::Solid)),
        "a body that is no solid was returned: {class:?}, {asks:?}, {stand:?}"
    );
    Ok(out)
}

/// A prism, its rims (each edge's radius, edge `i` leaving corner `i`; 0: not asked) and its
/// uprights, all rounded in one call.
#[derive(Debug, Clone)]
struct Case {
    h: f64,
    wedge: f64,
    top: [f64; 4],
    bottom: [f64; 4],
    /// Each upright's corner and radius.
    ups: Vec<(usize, f64)>,
    stand: Stand,
}

impl Case {
    fn new(wedge: f64, [top, bottom]: [f64; 2], ups: &[(usize, f64)]) -> Self {
        Self {
            h: H,
            wedge,
            top: [top; 4],
            bottom: [bottom; 4],
            ups: ups.to_vec(),
            stand: PLAIN,
        }
    }

    /// The plan: the wedge at the origin between legs of 40 and 50, each square to the side at
    /// its far end. At 90 degrees a rectangle.
    fn plan(&self) -> [[f64; 2]; 4] {
        let t = (0.5 * self.wedge).to_radians();
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        [
            [0.0, 0.0],
            [40.0 * c, -40.0 * s],
            [45.0 / c, 5.0 / s],
            [50.0 * c, 50.0 * s],
        ]
    }

    /// The volume the uprights take, or the blend's refusal.
    ///
    /// # Panics
    ///
    /// Where a body returned is no solid or has no finite volume.
    fn run(&self) -> Result<f64, Refusal> {
        let plan = self.plan();
        let b = self.stand.body(&plan, self.h);
        let mut asks = Vec::new();
        let mut ask = |p: [f64; 3], r: f64| {
            if r > 0.0 {
                asks.push(BlendAsk {
                    edges: vec![edge_at(&b, self.stand.at(p))],
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                });
            }
        };
        for (z, radii) in [(self.h, self.top), (0.0, self.bottom)] {
            for (i, &r) in radii.iter().enumerate() {
                let (p, q) = (plan[i], plan[(i + 1) % 4]);
                ask([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), z], r);
            }
        }
        for &(i, r) in &self.ups {
            ask([plan[i][0], plan[i][1], 0.5 * self.h], r);
        }
        let rims = asks.len() - self.ups.len();
        let before = blended(&b, &asks[..rims], self.stand)?;
        let out = blended(&b, &asks, self.stand)?;
        let sign = if self.stand.cavity { -1.0 } else { 1.0 };
        let took = sign * (vol(&before) - vol(&out));
        assert!(took.is_finite(), "{self:?}: {took}");
        Ok(took)
    }
}

/// Runs each case against its true loss and says every one that is off it by more than its bar.
fn compare(cases: &[(Case, f64, f64)]) {
    let mut failed = Vec::new();
    for (case, want, tol) in cases {
        let got = case.run();
        let ok = got.as_ref().is_ok_and(|v| (v - want).abs() <= *tol);
        let row = format!("{case:?}: {got:?}, true {want:.6}");
        println!("{} {row}", if ok { "ok " } else { "OFF" });
        if !ok {
            failed.push(row);
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The bar on a prism of about 4e4 mm3, whose volumes are asked to 1e-11 of themselves.
const TOL: f64 = 1e-5;

fn one(wedge: f64, rims: [f64; 2]) -> (Case, f64, f64) {
    let case = Case::new(wedge, rims, &[(0, 1.5)]);
    (case, taken(H, wedge, 1.5, rims), TOL)
}

/// The quadrature against its limit's closed form: a rim just over the upright's radius loses
/// what an equal one does, `2 K r^3 / 3` (the ball's corner).
#[test]
fn the_loss_beside_a_rim_is_one_law_through_equal_radii() {
    for wedge in [45.0_f64, 70.0, 90.0, 110.0] {
        let t = (0.5 * wedge).to_radians();
        let k = fmath::cos(t) / fmath::sin(t) - (FRAC_PI_2 - t);
        let ball = 2.0 / 3.0 * k * 1.5 * 1.5 * 1.5;
        let rest = k * 1.5 * 1.5 * (H - 1.5);
        assert!((taken(H, wedge, 1.5, [1.5, 0.0]) - ball - rest).abs() < 1e-7);
        assert!((taken(H, wedge, 1.5, [1.5 + 1e-6, 0.0]) - ball - rest).abs() < 1e-4);
    }
    assert!((simpson(0.0, PI, fmath::sin) - 2.0).abs() < 1e-7);
}

/// Every pair of rims larger than, equal to and smaller than the upright, both ways up.
#[test]
fn an_upright_between_unlike_rims_loses_its_own_round() {
    let mut cases = Vec::new();
    for wedge in [45.0, 70.0, 90.0, 110.0] {
        for top in [3.0, 1.5, 1.0] {
            for bottom in [3.0, 1.5, 1.0] {
                cases.push(one(wedge, [top, bottom]));
            }
        }
    }
    compare(&cases);
}

/// The same corner mirrored, turned and moved out, a cavity's, stored as nets, with promotion
/// off and sampled. Nets with promotion off are proved only beside a smaller rim; a larger one is
/// refused there ([`an_upright_with_no_room_or_no_order_is_never_wrong_without_a_word`]).
#[test]
fn an_upright_between_unlike_rims_is_one_solid_however_it_stands() {
    let nets = Stand {
        nets: true,
        ..PLAIN
    };
    let stands = [
        Stand {
            mirrored: true,
            ..PLAIN
        },
        Stand {
            out: Some(300.0),
            ..PLAIN
        },
        Stand {
            cavity: true,
            ..PLAIN
        },
        Stand {
            proofs: Proofs::Sample,
            ..PLAIN
        },
        Stand {
            promotes: false,
            ..PLAIN
        },
        nets,
        Stand {
            promotes: false,
            proofs: Proofs::Sample,
            ..nets
        },
    ];
    let mut cases = Vec::new();
    for stand in stands {
        for rims in [[3.0, 1.5], [1.5, 3.0], [1.0, 1.5]] {
            let (case, want, tol) = one(70.0, rims);
            let wide = stand.out.is_some() || stand.nets || stand.cavity;
            let tol = if wide { 1e-4 } else { tol };
            cases.push((Case { stand, ..case }, want, tol));
        }
    }
    compare(&cases);
}

/// More uprights than one.
#[test]
fn an_upright_goes_first_with_whatever_it_closes_on() {
    let rims = [3.0, 1.5];
    let all: Vec<(usize, f64)> = (0..4).map(|i| (i, 1.5)).collect();
    let mut cases = vec![(
        Case::new(90.0, rims, &all),
        4.0 * taken(H, 90.0, 1.5, rims),
        TOL,
    )];
    // the upright of 2 goes first alone, the other with the bottom rim in the next pass
    for other in [1, 2] {
        cases.push((
            Case::new(90.0, rims, &[(0, 1.5), (other, 2.0)]),
            taken(H, 90.0, 1.5, rims) + taken(H, 90.0, 2.0, rims),
            TOL,
        ));
    }
    compare(&cases);
}

/// An upright whose other end is a turn of two rounds or a corner of three sizes. **No
/// independent figure**: that end's loss is read off another build, the same prism with its top
/// rim sharp; only the top corner's is the quadrature's.
#[test]
fn an_upright_goes_first_with_a_turn_as_with_the_top_rim_sharp() {
    let mut cases = Vec::new();
    for bottom in [[1.5, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 2.0]] {
        let case = Case {
            bottom,
            ..Case::new(70.0, [3.0, 0.0], &[(0, 1.5)])
        };
        let sharp = Case {
            top: [0.0; 4],
            ..case.clone()
        };
        let top = taken(H, 70.0, 1.5, [3.0, 0.0]) - taken(H, 70.0, 1.5, [0.0; 2]);
        cases.push((case, sharp.run().unwrap() + top, TOL));
    }
    compare(&cases);
}

/// No silent wrong solid: a prism too short for its rounds, two uprights each of which waits for
/// the other's rims, and nets with promotion off are built right or refused, each by the cause
/// known for it and no other.
#[test]
fn an_upright_with_no_room_or_no_order_is_never_wrong_without_a_word() {
    // each with the refusal it may have; without one it is built
    let mut cases: Vec<(Case, f64, f64, Option<&str>)> = Vec::new();
    for h in [4.4, 4.51, 4.6, 5.0, 6.0] {
        for rims in [[3.0, 1.5], [1.5, 3.0]] {
            let (case, _, tol) = one(70.0, rims);
            // the rims' own bands cross on 4.4
            let refused = (h < 4.5).then_some("blend_bands_cross");
            let want = taken(h, 70.0, 1.5, rims);
            cases.push((Case { h, ..case }, want, tol, refused));
        }
    }
    for other in [1, 2] {
        let rims = [3.0, 1.5];
        cases.push((
            Case::new(90.0, rims, &[(0, 1.5), (other, 3.0)]),
            taken(H, 90.0, 1.5, rims) + taken(H, 90.0, 3.0, rims),
            TOL,
            Some("blend_mixed_order"),
        ));
    }
    // on nets, promotion off, the second pass's rail along the larger rims' mitre is not proved
    // past a knot line of their nets
    let stand = Stand {
        nets: true,
        promotes: false,
        ..PLAIN
    };
    for (rims, refused) in [
        ([3.0, 1.5], Some("trace_rail")),
        ([1.5, 3.0], Some("trace_rail")),
        ([1.0, 1.5], None),
        ([3.0, 0.0], Some("trace_rail")),
    ] {
        let (case, want, _) = one(70.0, rims);
        cases.push((Case { stand, ..case }, want, 1e-4, refused));
    }
    let mut wrong = Vec::new();
    for (case, want, tol, refused) in &cases {
        let got = case.run();
        let row = format!("{case:?}: {got:?}, true {want:.6}, may refuse {refused:?}");
        println!("{row}");
        let ok = match &got {
            Ok(v) => (v - want).abs() <= *tol,
            Err(e) => *refused == Some(e.name),
        };
        if !ok {
            wrong.push(row);
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A block of 20 less a step, its convex upright `a` and the front edge over it rounded 2, the step's
/// own top edge 1 and the step's foot, concave, 0.8. As nets the larger pair would go first, and `a`
/// ends on the foot, which bends the other way: that corner is built by passes of its own, so
/// the blend is refused by name, as main refused it. Between stored planes the smaller round goes
/// first and it is built.
#[test]
fn a_larger_pair_that_reaches_the_other_bend_beside_nets_is_refused() {
    let square = |a: f64, b: f64, c: f64, d: f64| [[a, b], [c, b], [c, d], [a, d]];
    let block = PLAIN.prism(&square(-10.0, -10.0, 10.0, 10.0), [-10.0, 20.0]);
    let notch = PLAIN.prism(&square(0.0, 1.0, 30.0, 30.0), [0.0, 30.0]);
    let step = PLAIN
        .cx(|cx| boolean(&block, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let twin = nurbs_twin(&step, &[]).unwrap().body;
    let picks = [
        ([10.0, 1.0, 5.0], 2.0),
        ([10.0, -5.0, 10.0], 2.0),
        ([5.0, 1.0, 10.0], 1.0),
        ([5.0, 1.0, 0.0], 0.8),
    ];
    let asks = |b: &Brep| -> Vec<BlendAsk> {
        picks
            .iter()
            .map(|&(p, r)| BlendAsk {
                edges: vec![edge_at(b, Point3::new(p[0], p[1], p[2]))],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect()
    };
    let planes = blended(&step, &asks(&step), PLAIN).map(|out| vol(&out) - vol(&step));
    println!("planes {planes:?}");
    let mut bad = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for promotes in [true, false] {
            let stand = Stand {
                proofs,
                promotes,
                ..PLAIN
            };
            let got = blended(&twin, &asks(&twin), stand).map(|out| vol(&out) - vol(&twin));
            let row = format!("{proofs:?} {promotes}: {got:?}");
            println!("{row}");
            if !got.is_err_and(|e| e.name == "blend_via_setback") {
                bad.push(row);
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    assert!(planes.is_ok(), "{planes:?}");
}
