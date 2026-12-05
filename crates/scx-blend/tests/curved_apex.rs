// Written for solidcorex. Apache-2.0.
//! Three chamfers mitred at a corner with a curved support (the pin's bevel N x N corner,
//! `fillet_geom::p4` `calc_fillet_int_2_fillets`; [`scx_blend`]'s `turn::curved_apex`).
//!
//! The part is a prism `0 <= z <= H` whose profile has a straight front `y = 0` meeting a
//! circular wall `rho = R` square at `(R, 0)`: material outside the wall (`hollow`) or inside it
//! (`crown`). The top's front edge, the top's arc and the upright at `(R, 0)` are chamfered
//! equally. The three chamfers are two planes and a cone; they meet at the corner `(R, 0, H)`
//! where each support's two rails cross, and run on to the point all three meet.
//!
//! The truth: each chamfer takes off what lies past its surface, so the chamfered part is the
//! part cut by the three surfaces, and its volume is the integral over the profile, less what
//! lies past the upright's chamfer plane, of the height left under the top's two chamfers,
//! summed here in polar coordinates about the wall's axis by adaptive Simpson rules. Each
//! chamfer's surface is read from where its rails end on the part's other faces (the bottom,
//! the far end and the wall's other end), not from the corner, so the corner is checked by the
//! integral: its volume and a vertex on all three surfaces. The ridges are closed forms (a
//! line and two conics), so no record is Sampled.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, FRAC_PI_8};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerEvent, CornerRoute, Size, blend_with, classify, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 10.0;
const H: f64 = 10.0;
/// The crown's inner side `x = IN`, the hollow's outer side `x = OUT`.
const IN: f64 = 3.0;
const OUT: f64 = 20.0;

fn part(crown: bool) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let start = p(R, 0.0);
    let end = p(R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2);
    let o = p(0.0, 0.0);
    let segs = if crown {
        vec![
            Segment::line(p(IN, 0.0), start),
            Segment::arc(o, start, end, Sense::Forward),
            Segment::line(end, p(IN, IN)),
            Segment::line(p(IN, IN), p(IN, 0.0)),
        ]
    } else {
        vec![
            Segment::line(start, p(OUT, 0.0)),
            Segment::line(p(OUT, 0.0), p(OUT, OUT)),
            Segment::line(p(OUT, OUT), end),
            Segment::arc(o, end, start, Sense::Reversed),
        ]
    };
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn asks(body: &Brep, crown: bool, d: f64) -> [BlendAsk; 1] {
    let arc = edge_at(
        body,
        Point3::new(R * fmath::cos(FRAC_PI_8), R * fmath::sin(FRAC_PI_8), H),
    );
    let up = edge_at(body, Point3::new(R, 0.0, 0.5 * H));
    let x = if crown {
        0.5 * (IN + R)
    } else {
        0.5 * (R + OUT)
    };
    let front = edge_at(body, Point3::new(x, 0.0, H));
    [BlendAsk {
        edges: vec![arc, up, front],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }]
}

fn chamfered(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    // the ridges are the chamfers' closed-form sections: nothing sampled
    assert!(sampled_warnings(&out).is_empty());
    out
}

fn mass(b: &Brep) -> f64 {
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

/// The one vertex of `b` that `keep` holds.
fn vertex(b: &Brep, keep: impl Fn(Point3) -> bool) -> Point3 {
    let found: Vec<Point3> = b
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|&p| keep(p))
        .collect();
    let [one] = found.as_slice() else {
        panic!("{found:?}")
    };
    *one
}

/// Adaptive Simpson's rule of `f` over `[a, b]` to `tol`.
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    fn step(
        f: &dyn Fn(f64) -> f64,
        [a, b]: [f64; 2],
        [fa, fm, fb]: [f64; 3],
        whole: f64,
        tol: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
        let err = left + right - whole;
        if depth == 0 || err.abs() <= 15.0 * tol {
            return left + right + err / 15.0;
        }
        step(f, [a, m], [fa, flm, fm], left, 0.5 * tol, depth - 1)
            + step(f, [m, b], [fm, frm, fb], right, 0.5 * tol, depth - 1)
    }
    let (fa, fm, fb) = (f(a), f(0.5 * (a + b)), f(b));
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    step(f, [a, b], [fa, fm, fb], whole, tol, 40)
}

/// The chamfers' surfaces, read from where their rails end away from the corner.
struct Cut {
    /// The top front chamfer: its rails `y = top_y` on the top, `z = front_z` on the front.
    top_y: f64,
    front_z: f64,
    /// The arc's chamfer (a cone): `rho = top_rho` on the top, `z = wall_z` on the wall.
    top_rho: f64,
    wall_z: f64,
    /// The upright's chamfer plane `n . (x, y) = c`, `n = (cos phi, sin phi)`, `c > 0`.
    phi: f64,
    c: f64,
}

impl Cut {
    fn read(out: &Brep, crown: bool) -> Self {
        let (lo, hi) = if crown { (IN, R) } else { (R, OUT) };
        let far = if crown { IN } else { OUT };
        let tiny = 1e-9;
        // the top front chamfer's rails at the far end `x = far`
        let a = vertex(out, |p| {
            (p.x - far).abs() < tiny && (p.z - H).abs() < tiny && p.y > tiny && p.y < 3.0
        });
        let b = vertex(out, |p| {
            (p.x - far).abs() < tiny && p.y.abs() < tiny && p.z < H - tiny && p.z > H - 3.0
        });
        // the arc's chamfer's rails at the wall's other end, the half-plane `y = x`
        let on_end = |p: Point3| (p.x - p.y).abs() < tiny && p.x > 0.0;
        let rho = |p: Point3| fmath::hypot(p.x, p.y);
        let e = vertex(out, |p| {
            on_end(p)
                && (p.z - H).abs() < tiny
                && (rho(p) - R).abs() > tiny
                && (rho(p) - R).abs() < 3.0
        });
        let w = vertex(out, |p| {
            on_end(p) && (rho(p) - R).abs() < tiny && p.z < H - tiny && p.z > H - 3.0
        });
        // the upright's chamfer's rails at the bottom
        let f = vertex(out, |p| {
            p.z.abs() < tiny
                && p.y.abs() < tiny
                && p.x > lo + tiny
                && p.x < hi - tiny
                && (p.x - R).abs() < 3.0
        });
        let g = vertex(out, |p| {
            p.z.abs() < tiny && (rho(p) - R).abs() < tiny && p.y > tiny && p.y < 3.0
        });
        // the line through `f` and `g`, its normal away from the axis
        let (dx, dy) = (g.x - f.x, g.y - f.y);
        let mut phi = fmath::atan2(-dx, dy);
        let mut c = f.x * fmath::cos(phi) + f.y * fmath::sin(phi);
        if c < 0.0 {
            phi += core::f64::consts::PI;
            c = -c;
        }
        Self {
            top_y: a.y,
            front_z: b.z,
            top_rho: rho(e),
            wall_z: w.z,
            phi,
            c,
        }
    }

    /// The height left at `(x, y)` under the two top chamfers.
    fn height(&self, x: f64, y: f64) -> f64 {
        let front = H - (H - self.front_z) * (1.0 - y / self.top_y).max(0.0);
        let rho = fmath::hypot(x, y);
        let arc =
            H - (H - self.wall_z) * (1.0 - (rho - R).abs() / (self.top_rho - R).abs()).max(0.0);
        H.min(front).min(arc)
    }

    /// The distance from the axis of the upright's chamfer plane along the direction `t`.
    fn plane_at(&self, t: f64) -> f64 {
        let k = fmath::cos(t - self.phi);
        if k > 0.0 { self.c / k } else { f64::INFINITY }
    }

    /// The independent volume of the chamfered part.
    fn volume(&self, crown: bool) -> f64 {
        let column = |t: f64| {
            let (c, s) = (fmath::cos(t), fmath::sin(t));
            let (lo, hi) = if crown {
                (IN / c, R.min(self.plane_at(t)))
            } else {
                (R.max(self.plane_at(t)), OUT / c)
            };
            if hi <= lo {
                return 0.0;
            }
            let f = |r: f64| self.height(r * c, r * s) * r;
            simpson(&f, lo, hi, 1e-12)
        };
        simpson(&column, 0.0, FRAC_PI_4, 1e-11)
    }

    /// Whether `p` lies on all three chamfers' surfaces.
    fn on_all(&self, p: Point3) -> bool {
        let rho = fmath::hypot(p.x, p.y);
        let front = H - (H - self.front_z) * (1.0 - p.y / self.top_y);
        let arc = H - (H - self.wall_z) * (1.0 - (rho - R).abs() / (self.top_rho - R).abs());
        let plane = p.x * fmath::cos(self.phi) + p.y * fmath::sin(self.phi) - self.c;
        (p.z - front).abs() < 1e-9 && (p.z - arc).abs() < 1e-9 && plane.abs() < 1e-9
    }
}

#[test]
fn three_chamfers_beside_a_curved_wall_mitre_where_their_surfaces_meet() {
    for crown in [false, true] {
        for d in [0.5, 1.0, 1.5] {
            let body = part(crown);
            let asks = asks(&body, crown, d);
            let doc = Document::default();
            let pl = plan(
                &body,
                &asks,
                doc.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let corner = pl
                .corners()
                .iter()
                .find(|c| {
                    (body.vertex(c.vertex()).unwrap().point() - Point3::new(R, 0.0, H)).length()
                        < 1e-12
                })
                .unwrap();
            assert_eq!(
                classify(&body, &pl, &asks, corner, &BlendOptions::default()),
                CornerRoute::Built(CornerEvent::Apex)
            );
            let out = chamfered(&body, &asks);
            let again = chamfered(&body, &asks);
            assert_eq!(
                scx_record::encode(&out).unwrap(),
                scx_record::encode(&again).unwrap()
            );
            let cut = Cut::read(&out, crown);
            let apex = vertex(&out, |p| cut.on_all(p));
            assert!(
                (apex - Point3::new(R, 0.0, H)).length() < 3.0 * d,
                "{apex:?}"
            );
            let (got, want) = (mass(&out), cut.volume(crown));
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "crown {crown} d {d}: {got} != {want}"
            );
        }
    }
}
