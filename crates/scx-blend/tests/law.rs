// Written for solidcorex. Apache-2.0.
//! Size laws and the Smooth and Conic sections against closed forms (the 80 `BL17b` truth).
//!
//! On the block's top front edge (a right angle between the planes `z = 10` and `y = 0`, 10
//! long) every section lies in the plane square to the edge, so the blend takes from each
//! cross-section the region between the section and the corner, and from the block that
//! area swept along the edge:
//!
//! - a ball of radius `r` takes `r^2 (1 - π/4)` from each cross-section, so a linear radius
//!   law `r0 → r1` over the length `L` takes `(1 - π/4) L (r0^2 + r0 r1 + r1^2) / 3`;
//! - a chord-width law `w` is the radius law `w / √2` at the right angle;
//! - a Smooth section of `EqualArea` fullness takes the circle's area (its definition);
//! - the parabola (`rho = 1/2`) takes a third of its control triangle `r^2 / 2`, and
//!   `rho = √2 - 1` is the circle;
//! - near its feet a Gⁿ section meets its plane with contact of order `n + 1`: its distance
//!   to the plane falls as the `n + 1`th power of the distance along the plane.
//!
//! The areas are read off the made face itself: its sections (the net's rows across the
//! edge) sampled and closed at the corner, each held to its closed form within the net's
//! certified bound times the section's length; the volume is their three-point Gauss sum
//! along the edge (exact for the quadratic area of a linear law). Each blended body checks
//! as a solid and under the contract, and its volume is read through `scx_mass`: the
//! estimate, and the certified enclosure, both held to the block's volume less the closed
//! form (the net's gap to the definition is inside the enclosure's allowance).
//!
//! A rolling ball whose radius grows linearly is the cone through the balls' characteristic
//! circles (row `BL56c`), its volume the conic sections' area swept along the edge; a curved
//! rolling-ball law is refused by name.
//!
//! A law that falls to zero on the run the trace marches, and a law whose vertex is off the
//! edge, are refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};

use scx_blend::{
    BlendAsk, Blended, EdgeLaw, InsertError, PlanError, Size, SizeError, TraceError, blend,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{
    MassError, MassUnsupported, RelAccuracy, enclose_net_volume, enclose_volume, volume,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Fullness, LawRound, Measure, Rho, Section, SmoothOrder};
use scx_surface::{NetProof, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The block's top front edge, from `(0, 0, 10)` to `(10, 0, 10)`, and its vertex at
/// `x = 0`.
fn top_front(body: &Brep) -> (EdgeId, VertexId) {
    let q = Point3::new(5.0, 0.0, 10.0);
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let v = e
        .ends()
        .into_iter()
        .find(|v| {
            body.vertex(*v)
                .is_some_and(|x| (x.point() - Point3::new(0.0, 0.0, 10.0)).length() < 1e-9)
        })
        .unwrap();
    (e.id(), v)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

/// The made face of an ask on the block's top front edge: its surface, its uv box, and
/// the net's certified bound.
struct Made {
    body: Brep,
    surface: Surface,
    u: [f64; 2],
    v: [f64; 2],
    bound: f64,
}

/// The block blended by `ask`, checked as a solid, and its one made face.
fn made_face(ask: BlendAsk) -> Made {
    let body = block();
    let got = run(&body, &[ask]).unwrap();
    let out = got.done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.made.len(), 1);
    let face = out.face(got.made[0].face()).unwrap();
    let uv = face.uv_box().unwrap();
    let surface = face.surface().clone();
    let bound = match &surface {
        Surface::Procedural(p) => match p.proof() {
            NetProof::Certified { bound } => bound,
            other @ NetProof::Unproven { .. } => panic!("the net is certified: {other:?}"),
        },
        _ => 0.0,
    };
    Made {
        body: out.clone(),
        surface,
        u: [uv.x_interval().min(), uv.x_interval().max()],
        v: [uv.y_interval().min(), uv.y_interval().max()],
        bound,
    }
}

const SAMPLES: usize = 4000;

/// The samples' chord error on the area: well under `r^2 (π / SAMPLES)^2`.
const CHORD: f64 = 1e-6;

impl Made {
    /// The parameter `u` whose section lies in the plane `x`, by bisection (the net's rows
    /// across the edge run with `x`).
    fn u_at(&self, x: f64) -> f64 {
        let vm = 0.5 * (self.v[0] + self.v[1]);
        let at = |u: f64| self.surface.point(Point2::new(u, vm)).x;
        let [mut a, mut b] = self.u;
        let rising = at(b) > at(a);
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if (at(m) < x) == rising {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    }

    /// The area between the section in the plane `x` and the corner `(y, z) = (0, 10)`, and
    /// the section's length; every sample in that plane.
    fn area_at(&self, x: f64) -> (f64, f64) {
        let u = self.u_at(x);
        let pts: Vec<Point3> = (0..=SAMPLES)
            .map(|k| {
                let t = k as f64 / SAMPLES as f64;
                let v = self.v[0] + (self.v[1] - self.v[0]) * t;
                self.surface.point(Point2::new(u, v))
            })
            .collect();
        let mut ring = vec![(0.0, 10.0)];
        let mut length = 0.0;
        for (k, q) in pts.iter().enumerate() {
            assert!(
                (q.x - x).abs() < 1e-6,
                "a section off its plane: {q:?} at {x}"
            );
            ring.push((q.y, q.z));
            if k > 0 {
                length += (*q - pts[k - 1]).length();
            }
        }
        let mut twice = 0.0;
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            twice += a.0 * b.1 - b.0 * a.1;
        }
        (0.5 * twice.abs(), length)
    }

    /// Each section's area at `x = 0.5 .. 9.5` against `want(x)`, within the net's bound
    /// times the section's length and the samples' chord error; the three-point Gauss
    /// volume over the edge against `volume`.
    fn holds(&self, want: impl Fn(f64) -> f64, volume: f64) {
        for k in 0..10 {
            let x = 0.5 + f64::from(k);
            let (a, len) = self.area_at(x);
            let room = self.bound * len + CHORD;
            assert!(
                (a - want(x)).abs() <= room,
                "area {a} at x = {x}, want {} within {room}",
                want(x)
            );
        }
        let g = 0.6_f64.sqrt();
        let (mut got, mut room) = (0.0, 0.0);
        for (s, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
            let (a, len) = self.area_at(5.0 + 5.0 * s);
            got += 5.0 * w * a;
            room += 5.0 * w * (self.bound * len + CHORD);
        }
        assert!(
            (got - volume).abs() <= room,
            "volume {got}, want {volume} within {room}"
        );
        self.mass(volume);
    }

    /// The enclosure of the body with the face as its net, at `width`, holds the block less
    /// the `removed` closed form; the enclosure of the definition is refused by name (the
    /// net's slope is not certified against it).
    fn enclosure(&self, removed: f64, width: f64) {
        let truth = 1000.0 - removed;
        let enc =
            enclose_net_volume(&self.body, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            enc.holds(truth),
            "enclosure [{}, {}] misses {truth}",
            enc.lo,
            enc.hi
        );
        let refused = enclose_volume(&self.body, width, &mut Budget::unlimited(), &Stop::new());
        assert!(
            matches!(
                refused,
                Err(MassError::Unsupported(
                    MassUnsupported::ProceduralGap { .. }
                ))
            ),
            "{refused:?}"
        );
    }

    /// The body's volume through `scx_mass`, against the block less the `removed` closed
    /// form: the estimate within its stated error.
    fn mass(&self, removed: f64) {
        let truth = 1000.0 - removed;
        let est = volume(
            &self.body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (est.value - truth).abs() <= est.error + 1e-6,
            "volume {} +- {}, want {truth}",
            est.value,
            est.error
        );
    }
}

const CIRCLE: f64 = 1.0 - FRAC_PI_4;

fn law(measure: Measure, values: &[f64], from: VertexId) -> Size {
    let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
    Size::Law(EdgeLaw::new(measure, LawRound::CrossSection, &v, from).unwrap())
}

fn ask(size: Size, section: Section) -> BlendAsk {
    let (e, _) = top_front(&block());
    BlendAsk {
        edges: vec![e],
        size,
        section,
    }
}

#[test]
fn a_linear_radius_law_removes_its_closed_form() {
    let v0 = top_front(&block()).1;
    for (r0, r1) in [(1.0, 2.0), (2.0, 1.0), (1.5, 1.5)] {
        let m = made_face(ask(law(Measure::Radius, &[r0, r1], v0), Section::Circle));
        let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
        m.holds(
            |x| CIRCLE * r(x) * r(x),
            CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
        );
    }
}

#[test]
fn a_cubic_law_runs_its_bernstein_values() {
    // each section's area reads the law back: r(x)^2 (1 - π/4)
    let v0 = top_front(&block()).1;
    let b = [1.0, 2.0, 0.8, 1.5];
    let m = made_face(ask(law(Measure::Radius, &b, v0), Section::Circle));
    let r = |x: f64| {
        let s = x / 10.0;
        let t = 1.0 - s;
        b[0] * t * t * t + 3.0 * b[1] * s * t * t + 3.0 * b[2] * s * s * t + b[3] * s * s * s
    };
    for k in 0..10 {
        let x = 0.5 + f64::from(k);
        let (a, len) = m.area_at(x);
        let want = CIRCLE * r(x) * r(x);
        assert!(
            (a - want).abs() <= m.bound * len + CHORD,
            "{a} at {x}, want {want}"
        );
    }
}

#[test]
fn a_chord_width_law_is_the_radius_law_over_root_two() {
    let v0 = top_front(&block()).1;
    let (w0, w1) = (2.0, 3.0);
    let m = made_face(ask(
        law(Measure::ChordWidth, &[w0, w1], v0),
        Section::Circle,
    ));
    let (r0, r1) = (w0 / SQRT_2, w1 / SQRT_2);
    let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
    m.holds(
        |x| CIRCLE * r(x) * r(x),
        CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
    );
}

fn size_cause(err: InsertError) -> SizeError {
    match err {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Size { cause, .. },
            ..
        }) => cause,
        other => panic!("not a size refusal: {other:?}"),
    }
}

#[test]
fn a_law_that_falls_to_zero_past_the_edge_is_marched_only_where_it_holds() {
    // positive along the edge, but the line runs below zero within the reach past x = 0: the
    // march stops short of that, and the sections still read the law back
    let v0 = top_front(&block()).1;
    let (r0, r1) = (0.2, 3.0);
    let m = made_face(ask(law(Measure::Radius, &[r0, r1], v0), Section::Circle));
    let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
    m.holds(
        |x| CIRCLE * r(x) * r(x),
        CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
    );
}

/// The area a rolling ball's envelope takes from the plane square to a right-angled edge
/// where its radius is `1` and grows at `k` per unit along the edge (row `BL56c`).
///
/// The envelope is the cone about the centres' line with its apex on the edge where the
/// radius reaches zero; with `w = 1 / k` the apex's distance, `s` and `t` the depths into
/// the two planes and `u = (s + t) / √2`, `v = (t - s) / √2`, it cuts the plane in the
/// conic `(1 + k^2) v^2 = (k^2 - 1) u^2 + 2 √2 k w u - k^2 w^2`. The area between the corner
/// (`u = |v|`) and the conic's branch nearer it, out to the rails at `v = ±1/√2`, by
/// Simpson's rule on its smooth half. At `k = 0` it is the circle's `1 - π/4`; it is
/// homogeneous of degree two in the radius.
fn envelope_area(k: f64) -> f64 {
    let w = 1.0 / k;
    let a = k * k - 1.0;
    let b = 2.0 * SQRT_2 * k * w;
    let u = |v: f64| {
        let c = -k * k * w * w - (1.0 + k * k) * v * v;
        let d = (b * b - 4.0 * a * c).sqrt();
        let (p, q) = ((-b + d) / (2.0 * a), (-b - d) / (2.0 * a));
        [p, q]
            .into_iter()
            .filter(|x| *x > 0.0)
            .fold(f64::INFINITY, f64::min)
    };
    let n = 4000;
    let h = 1.0 / SQRT_2 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let v = h * f64::from(i);
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * (u(v) - v);
    }
    2.0 * sum * h / 3.0
}

#[test]
fn a_linear_rolling_ball_law_is_its_cone_and_a_curved_one_is_refused_by_name() {
    // the envelope of the balls is built where it is a cone, a linear radius law between
    // two planes (row BL56c), and refused elsewhere; with equal values it is the same body as
    // the cross-section round
    let v0 = top_front(&block()).1;
    let ball = |values: &[f64]| {
        let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
        Size::Law(EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &v, v0).unwrap())
    };
    assert!((envelope_area(1e-6) - CIRCLE).abs() < 1e-9);
    for (r0, r1) in [(1.0, 2.0), (2.0, 1.0)] {
        let k = (r1 - r0) / 10.0;
        let m = made_face(ask(ball(&[r0, r1]), Section::Circle));
        let Surface::Cone(cone) = &m.surface else {
            panic!("not a cone: {:?}", m.surface);
        };
        // sin φ = r' / |c'|, the centres running at (1, k, -k) per unit along the edge
        let sin = k.abs() / (1.0 + 2.0 * k * k).sqrt();
        assert!(
            (cone.half_angle().abs() - fmath::asin(sin)).abs() < 1e-12,
            "{cone:?}"
        );
        let removed =
            envelope_area(k.abs()) * (r1 * r1 * r1 - r0 * r0 * r0).abs() / (3.0 * k.abs());
        m.mass(removed);
    }
    let err = run(&block(), &[ask(ball(&[1.0, 3.0, 2.0]), Section::Circle)]).unwrap_err();
    assert!(format!("{err:?}").contains("RollingBallLaw"), "{err:?}");
    let r = 1.5;
    let m = made_face(ask(ball(&[r, r]), Section::Circle));
    m.holds(|_| CIRCLE * r * r, CIRCLE * 10.0 * r * r);
}

#[test]
fn a_law_off_the_edge_is_refused_by_name() {
    let body = block();
    let far = body
        .vertices()
        .find(|v| (v.point() - Point3::new(10.0, 10.0, 0.0)).length() < 1e-9)
        .unwrap()
        .id();
    let err = run(
        &body,
        &[ask(law(Measure::Radius, &[1.0, 2.0], far), Section::Circle)],
    )
    .unwrap_err();
    assert_eq!(size_cause(err).name(), "size_law_not_on_edge");
}

#[test]
fn an_equal_area_smooth_section_removes_the_circles_area() {
    let r = 1.5;
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let section = Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        };
        let m = made_face(ask(Size::Radius(mm(r)), section));
        m.holds(|_| CIRCLE * r * r, CIRCLE * r * r * 10.0);
    }
}

#[test]
fn a_parabola_removes_a_third_of_its_triangle_and_rho_root_two_less_one_the_circle() {
    let r = 1.5;
    for (rho, area) in [(0.5, r * r / 6.0), (SQRT_2 - 1.0, CIRCLE * r * r)] {
        let m = made_face(ask(
            Size::Radius(mm(r)),
            Section::Conic(Rho::new(rho).unwrap()),
        ));
        m.holds(|_| area, area * 10.0);
    }
}

/// A Gⁿ section meets each support with contact of order n + 1 at least; between two planes
/// the section's own curvature terms vanish at the foot too, and the contact is n + 2 (as the
/// section's own test in scx-surface measures on the bare section).
#[test]
fn a_smooth_section_meets_its_planes_with_contact_of_order_n_plus_two() {
    let r = 2.0;
    for (order, n) in [
        (SmoothOrder::G2, 2),
        (SmoothOrder::G3, 3),
        (SmoothOrder::G4, 4),
    ] {
        let section = Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        };
        let m = made_face(ask(Size::Radius(mm(r)), section));
        let u = m.u_at(5.0);
        let at = |v: f64| m.surface.point(Point2::new(u, v));
        for (end, other) in [(m.v[0], m.v[1]), (m.v[1], m.v[0])] {
            let foot = at(end);
            // (along the plane, off the plane) from the foot
            let split = |q: Point3| {
                if (foot.z - 10.0).abs() < 1e-7 {
                    ((q.y - foot.y).abs(), (q.z - 10.0).abs())
                } else {
                    assert!(foot.y.abs() < 1e-7, "a foot off both planes: {foot:?}");
                    ((q.z - foot.z).abs(), q.y.abs())
                }
            };
            // the slope of log(off) against log(along) between two points near the foot
            let pt = |tau: f64| split(at(end + (other - end) * tau));
            let (s1, d1) = pt(0.01);
            let (s2, d2) = pt(0.02);
            let slope = fmath::ln(d2 / d1) / fmath::ln(s2 / s1);
            let want = f64::from(n + 2);
            assert!(
                (slope - want).abs() < 0.15,
                "{order:?}: off ~ along^{slope}, want {want} ({s1}, {d1}; {s2}, {d2})"
            );
        }
    }
}

/// The net body's enclosure on the smallest case (a constant radius, a wide target).
#[test]
fn the_net_bodys_enclosure_holds_the_closed_form_and_the_definitions_is_refused() {
    let v0 = top_front(&block()).1;
    let m = made_face(ask(law(Measure::Radius, &[1.0, 1.0], v0), Section::Circle));
    m.enclosure(CIRCLE * 10.0, 50.0);
}

/// The same body to a width of one: about 2 800 cells over the net's 32 spans, about 2 s
/// in debug, since the patches and trims are each span's power form about the cell's middle.
#[test]
fn the_net_bodys_enclosure_is_tight_on_a_many_span_net() {
    let v0 = top_front(&block()).1;
    let (r0, r1) = (1.0, 2.0);
    let m = made_face(ask(law(Measure::Radius, &[r0, r1], v0), Section::Circle));
    m.enclosure(CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0, 1.0);
}
