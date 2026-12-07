// Written for solidcorex. Apache-2.0.
//! Row `PF1959` (from PR #1 by `@AlexMitchellMus`): a mitred turn of two rounds at a convex
//! corner whose walls lean differently, so no plane mirrors one section onto the other. Each
//! round's region is cut on the other's wall plane ([`scx_blend`]'s crease trim), and the
//! two rounds run on to where their sheets cross, as the pin's `Turn::Mitre` does.
//!
//! The body is the cube `[-20, 20]^3` intersected with the same cube turned by `Rz(0) Ry(23.72°)
//! Rx(25.13°)` about the origin: 12 planar faces, 30 straight edges, every corner convex.
//! Every two edges meeting at a turn (one plane shared, one vertex shared, the third edge at
//! the vertex left sharp) are rounded together, `r = 2` on both and `r = 2, 1.5`.
//!
//! Truth, case by case:
//! - where the pin builds both rounds (14 faces), the removed volume is the pin's to 1e-6
//!   mm^3 (the body is about 50477 mm^3);
//! - where the pin returns 13 faces it has dropped one asked round: its removed volume is
//!   exactly one edge's rounded alone (docs/12 `pin-mitre-drops-a-round`). There scx keeps
//!   both rounds (14 faces), and the volume the two take lies strictly between the larger
//!   of the two rounds alone and their sum (their regions overlap at the corner only). The
//!   singles are the pin's, which scx matches to the digit;
//! - where the pin refuses (`TrimLeaks`), the same bracket.
//!
//! No closed form covers these bodies: every one of the rounds runs off a sloped face at
//! its far end (`Overflow::Leaves`). The mirrored turn has its closed form in `edge_turns.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn along(p: V, d: V, t: f64) -> V {
    [p[0] + d[0] * t, p[1] + d[1] * t, p[2] + d[2] * t]
}

/// `Rz(0) Ry(23.72°) Rx(25.13°)`, rows.
fn turn() -> [V; 3] {
    let (a, b) = (25.13_f64.to_radians(), 23.72_f64.to_radians());
    let (ca, sa, cb, sb) = (fmath::cos(a), fmath::sin(a), fmath::cos(b), fmath::sin(b));
    [
        [cb, sb * sa, sb * ca],
        [0.0, ca, -sa],
        [-sb, cb * sa, cb * ca],
    ]
}

fn apply(m: &[V; 3], v: V) -> V {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

/// The twelve face planes `(n, 20)`, `n . p <= 20` inside: the cube's `+-x, +-y, +-z`, then
/// the turned cube's.
fn planes() -> Vec<V> {
    let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut out = Vec::new();
    for m in [id, turn()] {
        for i in 0..3 {
            let mut e = [0.0; 3];
            e[i] = 1.0;
            let n = apply(&m, e);
            out.push(n);
            out.push(n.map(|x| -x));
        }
    }
    out
}

/// The middle of the edge where planes `i` and `j` meet, clipped by the others.
fn middle(ps: &[V], i: usize, j: usize) -> V {
    let (n1, n2) = (ps[i], ps[j]);
    let d = cross(n1, n2);
    let l = dot(d, d);
    let p0 = along(cross(n2, d), cross(d, n1), 1.0).map(|x| x * 20.0 / l);
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for (k, &n) in ps.iter().enumerate() {
        let a = dot(n, d);
        if k == i || k == j || a.abs() < 1e-12 {
            continue;
        }
        let t = (20.0 - dot(n, p0)) / a;
        if a > 0.0 {
            hi = hi.min(t);
        } else {
            lo = lo.max(t);
        }
    }
    along(p0, d, 0.5 * (lo + hi))
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn cube(m: &[V; 3]) -> Brep {
    let p = |v: V| apply(m, v);
    let (o, z, x) = (p([-20.0; 3]), p([0.0, 0.0, 1.0]), p([1.0, 0.0, 0.0]));
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    let doc = Document::default();
    let mut cx = PlainCx::new();
    scx_make::block(&frame, [Length::from_mm(40.0); 3], &mut cx.cx(&doc))
        .unwrap()
        .body
}

fn body() -> Brep {
    let id = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    with_cx(|cx| boolean(&cube(&id), &cube(&turn()), BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

fn edge_at(b: &Brep, p: V) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}");
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What the pin returns for a pair.
enum Pin {
    /// Both rounds, this removed volume.
    Same(f64),
    /// One round only, this removed volume: one edge's rounded alone.
    OneRound(f64),
    /// Refused (`TrimLeaks`).
    Refused,
}

type Case = (((usize, usize), (usize, usize)), Pin);

/// The pin's removed volume of each edge rounded alone: `(planes, r = 2, r = 1.5)`.
const ALONE: &[((usize, usize), f64, f64)] = &[
    ((0, 2), 2.175780853, 0.951875705),
    ((0, 3), 9.216329573, 5.010127907),
    ((0, 4), 1.860508846, 0.861701813),
    ((0, 6), 0.481272881, 0.270717806),
    ((0, 8), 14.984993611, 8.413041149),
    ((0, 10), 11.037197563, 6.202406325),
    ((1, 2), 9.216329573, 5.010127907),
    ((1, 3), 2.175780853, 0.951875705),
    ((1, 5), 1.860508846, 0.861701813),
    ((1, 7), 0.481272881, 0.270717806),
    ((1, 9), 14.984993611, 8.413041149),
    ((1, 11), 11.037197563, 6.202406325),
    ((2, 6), 15.121879470, 8.438512889),
    ((2, 7), 9.122203029, 4.893541120),
    ((2, 8), 0.571949222, 0.321719934),
    ((2, 11), 10.081225530, 5.668400689),
    ((3, 6), 9.122203029, 4.893541120),
    ((3, 7), 15.121879470, 8.438512889),
    ((3, 9), 0.571949222, 0.321719934),
    ((3, 10), 10.081225530, 5.668400689),
    ((4, 7), 10.584544531, 5.947715094),
    ((4, 8), 10.482797326, 5.893168560),
    ((4, 10), 1.576028376, 0.886316777),
    ((5, 6), 10.584544531, 5.947715094),
    ((5, 9), 10.482797326, 5.893168560),
    ((5, 11), 1.576028376, 0.886316777),
    ((6, 9), 9.337677711, 5.086010713),
    ((6, 11), 2.098028552, 0.984084828),
    ((7, 8), 9.337677711, 5.086010713),
    ((7, 10), 2.098028552, 0.984084828),
];

const EQUAL: &[Case] = &[
    (((0, 2), (0, 6)), Pin::OneRound(0.481272881)),
    (((0, 2), (0, 8)), Pin::OneRound(14.984993611)),
    (((0, 2), (2, 6)), Pin::OneRound(15.121879470)),
    (((0, 2), (2, 8)), Pin::Same(2.721859201)),
    (((0, 3), (0, 6)), Pin::Same(9.677487958)),
    (((0, 3), (0, 10)), Pin::Same(19.835921243)),
    (((0, 3), (3, 6)), Pin::Same(16.431933261)),
    (((0, 3), (3, 10)), Pin::Same(18.948167440)),
    (((0, 4), (0, 8)), Pin::OneRound(14.984993611)),
    (((0, 4), (0, 10)), Pin::Same(12.138979318)),
    (((0, 4), (4, 8)), Pin::OneRound(10.482797326)),
    (((0, 4), (4, 10)), Pin::OneRound(1.576028376)),
    (((0, 6), (2, 6)), Pin::Same(15.583041100)),
    (((0, 6), (3, 6)), Pin::Same(9.583361414)),
    (((0, 8), (2, 8)), Pin::Same(15.536240756)),
    (((0, 8), (4, 8)), Pin::Same(25.203749512)),
    (((0, 10), (3, 10)), Pin::Same(20.945311338)),
    (((0, 10), (4, 10)), Pin::Same(12.572146248)),
    (((1, 2), (1, 7)), Pin::Same(9.677487958)),
    (((1, 2), (1, 11)), Pin::Same(19.835921243)),
    (((1, 2), (2, 7)), Pin::Same(16.431933261)),
    (((1, 2), (2, 11)), Pin::Same(18.948167440)),
    (((1, 3), (1, 7)), Pin::OneRound(0.481272881)),
    (((1, 3), (1, 9)), Pin::OneRound(14.984993611)),
    (((1, 3), (3, 7)), Pin::OneRound(15.121879470)),
    (((1, 3), (3, 9)), Pin::Same(2.721859201)),
    (((1, 5), (1, 9)), Pin::OneRound(14.984993611)),
    (((1, 5), (1, 11)), Pin::Same(12.138979318)),
    (((1, 5), (5, 9)), Pin::OneRound(10.482797326)),
    (((1, 5), (5, 11)), Pin::OneRound(1.576028376)),
    (((1, 7), (2, 7)), Pin::Same(9.583361414)),
    (((1, 7), (3, 7)), Pin::Same(15.583041100)),
    (((1, 9), (3, 9)), Pin::Same(15.536240756)),
    (((1, 9), (5, 9)), Pin::Same(25.203749512)),
    (((1, 11), (2, 11)), Pin::Same(20.945311338)),
    (((1, 11), (5, 11)), Pin::Same(12.572146248)),
    (((2, 6), (2, 11)), Pin::Same(24.883868637)),
    (((2, 6), (6, 11)), Pin::OneRound(15.121879470)),
    (((2, 7), (2, 8)), Pin::Same(9.670456379)),
    (((2, 7), (7, 8)), Pin::Same(16.653875223)),
    (((2, 8), (7, 8)), Pin::Same(9.885931061)),
    (((2, 11), (6, 11)), Pin::OneRound(10.081225530)),
    (((3, 6), (3, 9)), Pin::Same(9.670456379)),
    (((3, 6), (6, 9)), Pin::Same(16.653875223)),
    (((3, 7), (3, 10)), Pin::Same(24.883868637)),
    (((3, 7), (7, 10)), Pin::OneRound(15.121879470)),
    (((3, 9), (6, 9)), Pin::Same(9.885931061)),
    (((3, 10), (7, 10)), Pin::OneRound(10.081225530)),
    (((4, 7), (4, 8)), Pin::Same(20.894364947)),
    (((4, 7), (4, 10)), Pin::Same(12.119133401)),
    (((4, 7), (7, 8)), Pin::Same(19.548140734)),
    (((4, 7), (7, 10)), Pin::Same(11.923336853)),
    (((4, 8), (7, 8)), Pin::Same(19.431219539)),
    (((4, 10), (7, 10)), Pin::OneRound(1.576028376)),
    (((5, 6), (5, 9)), Pin::Same(20.894364947)),
    (((5, 6), (5, 11)), Pin::Same(12.119133401)),
    (((5, 6), (6, 9)), Pin::Same(19.548140734)),
    (((5, 6), (6, 11)), Pin::Same(11.923336853)),
    (((5, 9), (6, 9)), Pin::Same(19.431219539)),
    (((5, 11), (6, 11)), Pin::OneRound(1.576028376)),
];

const UNEQUAL: &[Case] = &[
    (((0, 2), (0, 6)), Pin::OneRound(0.270717806)),
    (((0, 2), (0, 8)), Pin::OneRound(8.413041149)),
    (((0, 2), (2, 6)), Pin::OneRound(8.438512889)),
    (((0, 2), (2, 8)), Pin::Same(2.482536985)),
    (((0, 3), (0, 6)), Pin::Same(9.475438311)),
    (((0, 3), (3, 6)), Pin::Same(12.886630433)),
    (((0, 3), (0, 10)), Pin::Same(15.160796140)),
    (((0, 3), (3, 10)), Pin::Same(14.670328502)),
    (((0, 4), (0, 8)), Pin::OneRound(8.413041149)),
    (((0, 4), (0, 10)), Pin::Same(7.575737751)),
    (((0, 4), (4, 8)), Pin::OneRound(5.893168560)),
    (((0, 4), (4, 10)), Pin::Same(2.704094503)),
    (((0, 6), (2, 6)), Pin::Same(8.905154332)),
    (((0, 6), (3, 6)), Pin::Same(5.360179317)),
    (((0, 8), (2, 8)), Pin::Same(15.294677513)),
    (((0, 8), (4, 8)), Pin::Same(20.711858714)),
    (((0, 10), (3, 10)), Pin::Same(16.595358129)),
    (((0, 10), (4, 10)), Pin::Refused),
    (((1, 2), (1, 7)), Pin::Same(9.475438311)),
    (((1, 2), (2, 7)), Pin::Same(12.886630433)),
    (((1, 2), (1, 11)), Pin::Same(15.160796140)),
    (((1, 2), (2, 11)), Pin::Same(14.670328502)),
    (((1, 3), (1, 7)), Pin::OneRound(0.270717806)),
    (((1, 3), (1, 9)), Pin::OneRound(8.413041149)),
    (((1, 3), (3, 7)), Pin::OneRound(8.438512889)),
    (((1, 3), (3, 9)), Pin::Same(2.482536985)),
    (((1, 5), (1, 9)), Pin::OneRound(8.413041149)),
    (((1, 5), (1, 11)), Pin::Same(7.575737751)),
    (((1, 5), (5, 9)), Pin::OneRound(5.893168560)),
    (((1, 5), (5, 11)), Pin::Same(2.704094503)),
    (((1, 7), (2, 7)), Pin::Same(5.360179317)),
    (((1, 7), (3, 7)), Pin::Same(8.905154332)),
    (((1, 9), (3, 9)), Pin::Same(15.294677513)),
    (((1, 9), (5, 9)), Pin::Same(20.711858714)),
    (((1, 11), (2, 11)), Pin::Same(16.595358129)),
    (((1, 11), (5, 11)), Pin::Refused),
    (((2, 6), (2, 11)), Pin::Same(20.593998220)),
    (((2, 6), (6, 11)), Pin::OneRound(15.121879470)),
    (((2, 7), (2, 8)), Pin::Same(9.430222882)),
    (((2, 7), (7, 8)), Pin::Same(13.049512692)),
    (((2, 8), (7, 8)), Pin::Same(5.640755948)),
    (((2, 11), (6, 11)), Pin::OneRound(10.081225530)),
    (((3, 6), (3, 9)), Pin::Same(9.430222882)),
    (((3, 6), (6, 9)), Pin::Same(13.049512692)),
    (((3, 7), (3, 10)), Pin::Same(20.593998220)),
    (((3, 7), (7, 10)), Pin::OneRound(15.121879470)),
    (((3, 9), (6, 9)), Pin::Same(5.640755948)),
    (((3, 10), (7, 10)), Pin::OneRound(10.081225530)),
    (((4, 7), (4, 8)), Pin::Same(16.366407946)),
    (((4, 7), (4, 10)), Pin::Refused),
    (((4, 7), (7, 8)), Pin::Same(15.418789809)),
    (((4, 7), (7, 10)), Pin::Same(11.070154472)),
    (((4, 8), (7, 8)), Pin::Same(15.307289438)),
    (((4, 10), (7, 10)), Pin::OneRound(1.576028376)),
    (((5, 6), (5, 9)), Pin::Same(16.366407946)),
    (((5, 6), (5, 11)), Pin::Refused),
    (((5, 6), (6, 9)), Pin::Same(15.418789809)),
    (((5, 6), (6, 11)), Pin::Same(11.070154472)),
    (((5, 9), (6, 9)), Pin::Same(15.307289438)),
    (((5, 11), (6, 11)), Pin::OneRound(1.576028376)),
];

fn alone(e: (usize, usize), r: f64) -> f64 {
    let (_, r2, r15) = ALONE.iter().find(|(k, _, _)| *k == e).unwrap();
    if r == 2.0 { *r2 } else { *r15 }
}

/// Every pair of `cases` built with radii `r` (first edge) and `r2` (second) checked against
/// the pin as the module docs say.
fn check(cases: &[Case], r: f64, r2: f64) {
    let ps = planes();
    let base = body();
    assert_eq!(base.faces().count(), 12);
    let before = vol(&base);
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    for ((a, b), pin) in cases {
        let asks = [(*a, r), (*b, r2)].map(|((i, j), size)| BlendAsk {
            edges: vec![edge_at(&base, middle(&ps, i, j))],
            size: Size::Radius(Length::from_mm(size)),
            section: Section::Circle,
        });
        let got = with_cx(|cx| blend_with(&base, &asks, &opts, cx))
            .unwrap_or_else(|e| panic!("{a:?} + {b:?} at r {r}, {r2}: {e:?}"));
        let out = &got.done.body;
        let class = with_cx(|cx| scx_check::check(out, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{a:?} + {b:?}");
        assert_eq!(out.faces().count(), 14, "{a:?} + {b:?}: both rounds");
        let removed = before - vol(out);
        match *pin {
            Pin::Same(v) => assert!(
                (removed - v).abs() <= 1e-6,
                "{a:?} + {b:?}: removed {removed}, the pin {v}"
            ),
            Pin::OneRound(_) | Pin::Refused => {
                let (x, y) = (alone(*a, r), alone(*b, r2));
                assert!(
                    x.max(y) < removed && removed < x + y,
                    "{a:?} + {b:?}: removed {removed}, alone {x} and {y}"
                );
            }
        }
    }
}

/// Equal radii: all 60 turns build, 42 as the pin's, 18 with both rounds where the pin
/// drops one (main refused 52 of the 60, `NotMirror`).
#[test]
fn a_convex_turn_that_does_not_mirror_is_cut_on_the_walls() {
    assert_eq!(EQUAL.len(), 60);
    check(EQUAL, 2.0, 2.0);
}

/// Radii 2 and 1.5: all 60 turns build. Seven of them meet two rounds on one wall whose
/// cylinders are the oblique tee (row `PF1966`, `scx_ssi`'s nodal closed form; refused
/// `SsiPair` `Unresolved` before). Two of those, `(0, 3) + (0, 10)` and `(1, 2) + (1, 11)`
/// (row `PF1965`), met the tee in the Boolean of the second round's region run on past its
/// far end face, which named the refusal `Cap` at that end.
#[test]
fn a_convex_turn_of_unequal_radii_is_cut_on_the_walls() {
    assert_eq!(UNEQUAL.len(), 60);
    check(UNEQUAL, 2.0, 1.5);
}

/// Row `PF1965`: the two turns whose run-on region meets the oblique tee, at the pin's
/// volume (in [`UNEQUAL`]) and sound under the full check.
#[test]
fn the_run_on_turns_through_the_oblique_tee_pass_the_full_check() {
    let ps = planes();
    let base = body();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    for (a, b) in [((0, 3), (0, 10)), ((1, 2), (1, 11))] {
        let asks = [(a, 2.0), (b, 1.5)].map(|((i, j), size)| BlendAsk {
            edges: vec![edge_at(&base, middle(&ps, i, j))],
            size: Size::Radius(Length::from_mm(size)),
            section: Section::Circle,
        });
        let got = with_cx(|cx| blend_with(&base, &asks, &opts, cx)).unwrap();
        let class = with_cx(|cx| {
            scx_check::check(&got.done.body, cx, Scope::Full)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "{a:?} + {b:?}");
    }
}

/// The pin's 13-face answers are one of the two edges rounded alone, to the digit: the
/// other asked round is dropped (docs/12 `pin-mitre-drops-a-round`).
#[test]
fn the_pins_one_round_answers_are_one_edge_alone() {
    for ((a, b), pin) in EQUAL.iter().chain(UNEQUAL) {
        if let Pin::OneRound(v) = *pin {
            let one = ALONE
                .iter()
                .filter(|(k, _, _)| k == a || k == b)
                .any(|(_, x, y)| *x == v || *y == v);
            assert!(one, "{a:?} + {b:?}: {v}");
        }
    }
}
