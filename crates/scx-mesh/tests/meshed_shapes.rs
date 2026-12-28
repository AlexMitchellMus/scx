// Written for solidcorex. Apache-2.0.
//! Meshes of turned, flat-sided and joined shapes come back as those shapes and not as a rounder or
//! smaller one near their corners: the bodies of the pin's #38437, #39392, #38359, #37394, #38968 and
//! #38559. Volumes by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::sphere;
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{Fit, MeshError, Reconstructed, TriMesh, Weld, reconstruct, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{TessSpec, tessellate};

type Soup = Vec<[Point3; 3]>;

fn run(mesh: &TriMesh, fit: f64) -> Result<Reconstructed, MeshError> {
    let deviation = Length::from_mm(fit);
    reconstruct(
        mesh,
        Fit { deviation },
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn volume_of(body: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = plain.cx(&doc);
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    volume(body, accuracy, cx.scratch, budget, &stop)
        .unwrap()
        .value
}

/// How many planes, cylinders, cones, spheres and tori bound `body`, and other faces.
fn kinds(body: &Brep) -> [usize; 6] {
    let mut n = [0; 6];
    for f in body.faces() {
        n[match f.surface() {
            Surface::Plane(_) => 0,
            Surface::Cylinder(_) => 1,
            Surface::Cone(_) => 2,
            Surface::Sphere(_) => 3,
            Surface::Torus(_) => 4,
            _ => 5,
        }] += 1;
    }
    n
}

/// `n` points round z at `radius` and height `z`, the first along x.
fn ring(n: usize, radius: f64, z: f64) -> Vec<Point3> {
    let at = |i: usize| {
        let a = TAU * i as f64 / n as f64;
        Point3::new(radius * cos(a), radius * sin(a), z)
    };
    (0..n).map(at).collect()
}

/// The side between two rings of as many points, facing out, or in for a hole.
fn side(low: &[Point3], high: &[Point3], hole: bool) -> Soup {
    let n = low.len();
    let quads = (0..n).map(|i| (i, (i + 1) % n));
    let facets = quads.flat_map(|(i, j)| [[low[i], low[j], high[j]], [low[i], high[j], high[i]]]);
    let turned = |[a, b, c]: [Point3; 3]| if hole { [a, c, b] } else { [a, b, c] };
    facets.map(turned).collect()
}

/// The flat face between two rings at one height, or inside `outer` alone, facing up or down.
fn flat(outer: &[Point3], inner: &[Point3], up: bool) -> Soup {
    let (n, m) = (outer.len(), inner.len());
    let (mut i, mut j) = (0, 0);
    let mut facets = Soup::new();
    while i < n || j < m {
        // On to the next inner corner while it is nearer round to this outer one than to the next.
        if j < m && (i == n || (2 * j + 1) * n <= (2 * i + 1) * m) {
            facets.push([outer[i % n], inner[(j + 1) % m], inner[j]]);
            j += 1;
        } else {
            let middle = Point3::new(0.0, 0.0, outer[0].z);
            let from = inner.get(j % m.max(1)).copied().unwrap_or(middle);
            facets.push([outer[i], outer[(i + 1) % n], from]);
            i += 1;
        }
    }
    let turned = |[a, b, c]: [Point3; 3]| if up { [a, b, c] } else { [a, c, b] };
    facets.into_iter().map(turned).collect()
}

/// The turned solid through `rings`, each a height and a radius, `n` steps round; a last ring of
/// radius 0 is the pole.
fn turned(n: usize, rings: &[(f64, f64)]) -> Soup {
    let round: Vec<Vec<Point3>> = rings
        .iter()
        .filter(|r| r.1 > 0.0)
        .map(|&(z, r)| ring(n, r, z))
        .collect();
    let mut soup = flat(&round[0], &[], false);
    for w in round.windows(2) {
        soup.extend(side(&w[0], &w[1], false));
    }
    let (last, &(z, r)) = (&round[round.len() - 1], &rings[rings.len() - 1]);
    if r > 0.0 {
        soup.extend(flat(last, &[], true));
    } else {
        let pole = Point3::new(0.0, 0.0, z);
        soup.extend((0..n).map(|i| [last[i], last[(i + 1) % n], pole]));
    }
    soup
}

fn frustum(h: f64, r: f64, q: f64) -> f64 {
    PI * h * (r * r + r * q + q * q) / 3.0
}

fn frusta(rings: &[(f64, f64)]) -> f64 {
    let bands = rings.windows(2);
    bands
        .map(|w| frustum(w[1].0 - w[0].0, w[0].1, w[1].1))
        .sum()
}

fn clean(body: &Brep) -> bool {
    let doc = Document::default();
    scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .is_clean()
}

/// The volume the triangles enclose.
fn enclosed(soup: &Soup) -> f64 {
    let six = soup.iter().map(|t| t.map(Point3::to_vec));
    six.map(|[a, b, c]| a.dot(b.cross(c))).sum::<f64>() / 6.0
}

/// The mesh's body has the faces `want` ([`kinds`]) and the volume `size`, and passes the full check.
fn comes_back(name: &str, soup: &Soup, fit: f64, want: [usize; 6], size: f64) {
    let mesh = weld(soup, Weld::Exact, &Document::default()).unwrap();
    let made = run(&mesh, fit).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let got = volume_of(&made.body);
    assert_eq!(kinds(&made.body), want, "{name}: {got}");
    assert!((got - size).abs() < 1e-6 * size, "{name}: {got} of {size}");
    assert!(clean(&made.body), "{name}");
}

/// The upright box between two corners of its outline and two heights.
fn block([x, y]: [f64; 2], [u, v]: [f64; 2], z: [f64; 2]) -> Soup {
    let at = |z: f64| [(x, y), (u, y), (u, v), (x, v)].map(|(x, y)| Point3::new(x, y, z));
    let (low, high) = (at(z[0]), at(z[1]));
    let cap = |q: [Point3; 4], up: bool| {
        let two = [[q[0], q[1], q[2]], [q[0], q[2], q[3]]];
        two.map(|[a, b, c]| if up { [a, b, c] } else { [a, c, b] })
    };
    let mut soup = side(&low, &high, false);
    soup.extend(cap(low, false));
    soup.extend(cap(high, true));
    soup
}

fn post(n: usize, r: f64, z: [f64; 2]) -> Soup {
    let (low, high) = (ring(n, r, z[0]), ring(n, r, z[1]));
    [
        side(&low, &high, false),
        flat(&low, &[], false),
        flat(&high, &[], true),
    ]
    .concat()
}

/// A 30 x 20 x 10 box whose edge `y = 0, z = 10` is split at `top` by the top face and at `front`
/// by the front face, joined by the triangles of `strip`, each by the `x` of its corners.
fn split_box(top: &[f64], front: &[f64], strip: &[[f64; 3]], raise: f64) -> Soup {
    let on = |x: f64| Point3::new(x, 0.0, if x == 12.0 { 10.0 + raise } else { 10.0 });
    let c = |i: usize| {
        let (x, y) = [(0.0, 0.0), (30.0, 0.0), (30.0, 20.0), (0.0, 20.0)][i % 4];
        Point3::new(x, y, if i < 4 { 0.0 } else { 10.0 })
    };
    let rest = [
        [0, 3, 2],
        [0, 2, 1],
        [4, 6, 7],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
        [0, 1, 5],
    ];
    let mut soup: Soup = rest.iter().map(|t| t.map(c)).collect();
    let all = |mid: &[f64]| [&[0.0], mid, &[30.0]].concat();
    soup.extend(all(top).windows(2).map(|w| [c(6), on(w[0]), on(w[1])]));
    soup.extend(all(front).windows(2).map(|w| [c(0), on(w[1]), on(w[0])]));
    soup.extend(strip.iter().map(|t| t.map(on)));
    soup
}

fn balls(big: f64, small: f64, apart: f64, way: [f64; 3], op: BooleanOp, chord: f64) -> Soup {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut ball = |at: Point3, r: f64| {
        let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        sphere(&f, Length::from_mm(r), &mut plain.cx(&doc))
            .unwrap()
            .body
    };
    let a = ball(Point3::ORIGIN, big);
    let b = ball(
        Point3::new(way[0] * apart, way[1] * apart, way[2] * apart),
        small,
    );
    let body = boolean(&a, &b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let spec = TessSpec::new(Length::from_mm(chord), doc.resolution()).unwrap();
    let t = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let tri = t.triangles.iter();
    tri.map(|c| c.map(|i| t.positions[i as usize])).collect()
}

/// Three cones of a turned part, and arcs of a ball and of a rounded shoulder too coarse for the fit, which
/// stay the facets given and are not taken for cones of another size (#38437).
#[test]
fn turned_parts_keep_their_profiles() {
    let cones = [
        (0.0, 7.557_565),
        (3.147_357, 6.945_479),
        (5.792_896, 9.775_9),
        (13.546_573, 12.202_003),
    ];
    let soup = turned(72, &cones);
    comes_back("cones", &soup, 0.05, [2, 0, 3, 0, 0, 0], frusta(&cones));
    let cap = [(9.4275, 3.335), (9.6593, 2.5882), (10.0, 0.0)];
    let shaft = [
        (0.0, 19.4294),
        (10.1488, 19.4294),
        (15.185, 17.3434),
        (17.271, 12.3072),
    ];
    for (name, n, rings, planes) in [("cap", 24, &cap[..], 49), ("shaft", 64, &shaft[..], 194)] {
        let soup = turned(n, rings);
        comes_back(name, &soup, 1.0, [planes, 0, 0, 0, 0, 0], enclosed(&soup));
    }
}

/// Nuts, a shaft standing on a flat-sided plate and a socket keep their flats beside a round of the
/// same height (#39392).
#[test]
fn flats_beside_a_round_stay_flat() {
    let prism = |k: usize, r: f64| 0.5 * k as f64 * r * r * sin(TAU / k as f64);
    let circle = |r: f64| PI * r * r;
    let both = |n: usize, r: f64| (ring(n, r, 0.0), ring(n, r, 8.0));
    let pierced = |(low, high): (Vec<_>, Vec<_>), (bore, top): (Vec<_>, Vec<_>)| {
        [
            side(&low, &high, false),
            side(&bore, &top, true),
            flat(&low, &bore, false),
            flat(&high, &top, true),
        ]
        .concat()
    };
    for k in [3, 6] {
        let nut = pierced(both(k, 10.0), both(24, 4.0));
        let size = (prism(k, 10.0) - circle(4.0)) * 8.0;
        comes_back("nut", &nut, 0.05, [k + 2, 1, 0, 0, 0, 0], size);
    }
    let socket = pierced(both(48, 10.0), both(6, 4.0));
    let size = (circle(10.0) - prism(6, 4.0)) * 8.0;
    comes_back("socket", &socket, 0.05, [8, 1, 0, 0, 0, 0], size);
    let q = 18.76 * 2f64.sqrt();
    let (low, high) = (ring(4, q, 0.0), ring(4, q, 10.0));
    let [foot, rim, end] =
        [(14.4317, 10.0), (14.4317, 69.2775), (12.5507, 71.1585)].map(|(r, z)| ring(32, r, z));
    let part = [
        side(&low, &high, false),
        side(&foot, &rim, false),
        side(&rim, &end, false),
        flat(&low, &[], false),
        flat(&high, &foot, true),
        flat(&end, &[], true),
    ]
    .concat();
    let size =
        4.0 * 18.76 * 18.76 * 10.0 + circle(14.4317) * 59.2775 + frustum(1.881, 14.4317, 12.5507);
    comes_back("chamfered shaft", &part, 0.2, [7, 1, 1, 0, 0, 0], size);
}

/// A post of twelve sides through a plate, flush with its foot, past it, and standing on it; boxes that
/// touch along an upright edge and along the plate's rim. One body each, the shared part counted once
/// (#37394, #38968).
#[test]
fn parts_that_run_through_or_touch_are_joined() {
    let plate = block([-10.0, -10.0], [10.0, 10.0], [0.0, 2.0]);
    let size = |soup: &Soup| {
        let mesh = weld(soup, Weld::Exact, &Document::default()).unwrap();
        let made = run(&mesh, 0.05).unwrap();
        assert!(clean(&made.body));
        volume_of(&made.body)
    };
    for (lift, shared) in [(0.0, 2.0), (-1.0, 2.0), (2.0, 0.0)] {
        let got = size(&[plate.clone(), post(12, 6.0, [lift, lift + 8.0])].concat());
        let want = 800.0 + 108.0 * (8.0 - shared);
        assert!((got - want).abs() < 1e-6, "post at {lift}: {got} of {want}");
    }
    let first = block([-6.0, -6.0], [0.0, 0.0], [1.0, 6.0]);
    for (more, want) in [
        (
            block([0.0, 0.0], [6.0, 6.0], [0.5, 5.0]),
            800.0 + 144.0 + 108.0,
        ),
        (
            block([10.0, -3.0], [13.0, 3.0], [-3.0, 0.0]),
            800.0 + 144.0 + 54.0,
        ),
    ] {
        let got = size(&[plate.clone(), first.clone(), more].concat());
        assert!((got - want).abs() < 1e-6, "{got} of {want}");
    }
}

/// A box whose edge the two faces split at other places, joined by triangles without area, is the box;
/// with one place raised it has the sliver's volume more, and without the strip it is open (#38559).
#[test]
fn a_strip_without_area_along_an_edge_is_no_face() {
    let (top, front) = ([6.0, 12.0], [18.0, 24.0]);
    let strip = [
        [0.0, 18.0, 6.0],
        [6.0, 18.0, 24.0],
        [6.0, 24.0, 12.0],
        [12.0, 24.0, 30.0],
    ];
    let soup = split_box(&top, &front, &strip, 0.0);
    comes_back("strip", &soup, 0.05, [6, 0, 0, 0, 0, 0], 6000.0);
    let raised = split_box(&top, &front, &strip, 1.0);
    let mesh = weld(&raised, Weld::Exact, &Document::default()).unwrap();
    let got = volume_of(&run(&mesh, 0.05).unwrap().body);
    assert!((got - 6080.0).abs() < 1e-6, "{got}");
    let open = weld(
        &split_box(&top, &front, &[], 0.0),
        Weld::Exact,
        &Document::default(),
    );
    let refused = open.and_then(|m| run(&m, 0.05));
    assert!(refused.is_err());
}

/// Two balls joined, and one cut by the other, are the two balls; joined on a slant they stay the facets
/// given (#38359).
#[test]
fn two_balls_meeting_are_two_balls() {
    let cap = |r: f64, h: f64| PI * h * h * (3.0 * r - h) / 3.0;
    let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    // The balls' common part: a cap of each, cut off at `x` from the first's middle.
    let common = |a: f64, b: f64, d: f64| {
        let x = (d * d + a * a - b * b) / (2.0 * d);
        cap(a, a - x) + cap(b, b - (d - x))
    };
    let joined = balls(8.0, 7.0, 8.5, [0.0, 0.0, 1.0], BooleanOp::Union, 0.1);
    let size = ball(8.0) + ball(7.0) - common(8.0, 7.0, 8.5);
    comes_back("joined", &joined, 0.1, [0, 0, 0, 2, 0, 0], size);
    let cut = balls(10.0, 6.0, 12.0, [1.0, 0.0, 0.0], BooleanOp::Subtract, 0.1);
    let size = ball(10.0) - common(10.0, 6.0, 12.0);
    comes_back("cut", &cut, 0.1, [0, 0, 0, 2, 0, 0], size);
    let h = FRAC_1_SQRT_2;
    let slant = balls(10.0, 6.0, 12.0, [h, 0.0, h], BooleanOp::Union, 0.1);
    comes_back(
        "slant",
        &slant,
        0.1,
        [1154, 0, 0, 0, 0, 0],
        enclosed(&slant),
    );
}
