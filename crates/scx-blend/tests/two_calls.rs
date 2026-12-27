// Written for solidcorex. Apache-2.0.
//! Row `PF9562`: two chamfers beside one flat, asked in two calls, where the second is as wide as
//! what the first left of the flat, or a hair wider.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{edge_at, mm, vol};

/// Where a body stands: its frame's origin and axes.
#[derive(Clone, Copy)]
struct Place {
    at: [f64; 3],
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Place {
    fn new(at: [f64; 3], turn: f64, tilt: f64) -> Self {
        let ((s, c), (t, u)) = (fmath::sin_cos(turn), fmath::sin_cos(tilt));
        Self {
            at,
            x: Vec3::new(c, s, 0.0),
            y: Vec3::new(-s * u, c * u, t),
            z: Vec3::new(s * t, -c * t, u),
        }
    }

    fn put(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let v = self.x * x + self.y * y + self.z * z;
        [self.at[0] + v.x, self.at[1] + v.y, self.at[2] + v.z]
    }
}

fn places() -> [(&'static str, Place); 3] {
    [
        ("plain", Place::new([0.0; 3], 0.0, 0.0)),
        ("tilted", Place::new([0.0; 3], 0.5, 0.3)),
        (
            "far tilted",
            Place::new([4096.0, -8192.1, 1000.3], 0.5, 0.3),
        ),
    ]
}

/// The prism of `ring` in (y, z) (counter-clockwise seen from +x) over x 0 to 10, at `p`.
fn prism(ring: &[[f64; 2]], p: &Place) -> Brep {
    let n = ring.len();
    let corners: Vec<Point3> = [0.0, 10.0]
        .iter()
        .flat_map(|&x| {
            ring.iter().map(move |&[y, z]| {
                let [x, y, z] = p.put([x, y, z]);
                Point3::new(x, y, z)
            })
        })
        .collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
    crate::sc::with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// `calls` made one after the other on `b`: the edge at a point and its chamfer's size, one each.
fn blends(b: &Brep, calls: &[([f64; 3], f64)], u: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(u);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut body = b.clone();
    for &(at, d) in calls {
        let edge = edge_at(&body, at);
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        };
        let made = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)?;
        assert!(made.made.iter().any(|m| m.edge() == edge));
        body = made.done.body;
    }
    Ok(body)
}

/// The section in (y, z): 10 wide at the top, 20 high, its walls leaning out by the slopes.
fn section([l, r]: [f64; 2]) -> Vec<[f64; 2]> {
    vec![
        [-20.0 * l, -20.0],
        [10.0 + 20.0 * r, -20.0],
        [10.0, 0.0],
        [0.0, 0.0],
    ]
}

fn shoelace(p: &[[f64; 2]]) -> f64 {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            0.5 * (a[0] * b[1] - a[1] * b[0])
        })
        .sum()
}

/// The area chamfers of `d` (at y 0 and y 10) take off the top of [`section`], by clipping it.
fn taken(d: [f64; 2], lean: [f64; 2]) -> f64 {
    let ring = section(lean);
    let mut left = ring.clone();
    for (k, a) in lean.into_iter().enumerate() {
        // the rails: d in along the top, d down along the wall
        let (h, d) = (fmath::hypot(1.0, a), d[k]);
        let (q, top) = if k == 0 {
            ([-a * d / h, -d / h], [d, 0.0])
        } else {
            ([10.0 + a * d / h, -d / h], [10.0 - d, 0.0])
        };
        let side = |p: [f64; 2]| {
            let s = (top[0] - q[0]) * (p[1] - q[1]) - (top[1] - q[1]) * (p[0] - q[0]);
            if k == 0 { -s } else { s }
        };
        let mut out = vec![];
        for i in 0..left.len() {
            let (p, n) = (left[i], left[(i + 1) % left.len()]);
            let (a, b) = (side(p), side(n));
            if a >= 0.0 {
                out.push(p);
            }
            if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
                let t = a / (a - b);
                out.push([p[0] + t * (n[0] - p[0]), p[1] + t * (n[1] - p[1])]);
            }
        }
        left = out;
    }
    shoelace(&ring) - shoelace(&left)
}

const UNDER: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The chamfer at y 0 and the one at y 10 made on `b` in two calls, in either order, change its
/// volume by `want` and leave a clean body of `faces` faces.
fn both_orders(case: &str, b: &Brep, p: &Place, d: [f64; 2], (want, faces): (f64, usize)) {
    let mut calls = [
        (p.put([5.0, 0.0, 0.0]), d[0]),
        (p.put([5.0, 10.0, 0.0]), d[1]),
    ];
    for order in ["left first", "right first"] {
        for u in UNDER {
            let case = format!("{case} {d:?} {order} {u:?}");
            let o = blends(b, &calls, u).unwrap_or_else(|e| panic!("{case}: {e}"));
            let by = vol(&o) - vol(b);
            assert!((by - want).abs() < 1e-8, "{case}: {by} for {want}");
            assert_eq!(o.faces().count(), faces, "{case}");
            crate::sc::sound(&case, &o);
        }
        calls.reverse();
    }
}

/// The sizes looked at: `first`, and what it leaves of 10 with a hair more.
fn sizes() -> impl Iterator<Item = [f64; 2]> {
    let hairs = [
        0.0, 1e-6, 5e-6, 6e-6, 7e-6, 8.5e-6, 1e-5, 1.2e-5, 1.4e-5, 2e-5, 1e-4, 0.01, 1.0,
    ];
    [5.0, 3.0, 6.5]
        .into_iter()
        .flat_map(move |first| hairs.map(|h| [first + h, 10.0 - first]))
}

/// A box 10 wide and ones whose walls lean, both long edges of the top chamfered in two calls: the
/// second is as wide as the flat the first left, or wider by a hair, by which the two rails on that
/// flat stand a resolution or two apart. Both planes run on until they cross under the old top,
/// the same body whichever is made first.
#[test]
fn a_second_chamfer_a_hair_wider_than_the_flat_left_meets_the_first_in_a_ridge() {
    let a = fmath::tan(20f64.to_radians());
    for lean in [[0.0; 2], [a, 0.0], [a, a], [a, -a / 2.0]] {
        for (at, p) in places() {
            let b = prism(&section(lean), &p);
            for d in sizes() {
                let want = (-10.0 * taken(d, lean), 7);
                both_orders(&format!("{lean:?} {at}"), &b, &p, d, want);
            }
        }
    }
}

/// A groove 10 wide, both edges of its floor filled in two calls: the same section, added.
#[test]
fn a_second_filling_chamfer_a_hair_wider_than_the_floor_left_meets_the_first_in_a_valley() {
    let ring = [
        [-10.0, -20.0],
        [20.0, -20.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ];
    let p = places()[0].1;
    let b = prism(&ring, &p);
    for d in sizes() {
        both_orders("groove", &b, &p, d, (10.0 * taken(d, [0.0; 2]), 11));
    }
}

/// A rib on the wall just under the second chamfer's rail, where a tool passed over the wall would
/// clip it, stays whole.
#[test]
fn a_rib_just_under_the_rail_is_left_alone() {
    let p = places()[0].1;
    let b = prism(&section([0.0; 2]), &p);
    for d in [5.5, 6.0] {
        let top = -d - 0.05;
        let rib = crate::sc::block([3.0, 9.0, top - 1.0], [4.0, 1.5, 1.0]);
        let b = crate::sc::union(&b, &rib);
        let calls = [([5.0, 0.0, 0.0], 5.0), ([5.0, 10.0, 0.0], d)];
        for u in UNDER {
            let o = blends(&b, &calls, u).unwrap_or_else(|e| panic!("{d} {u:?}: {e}"));
            let off = vol(&b) - vol(&o);
            let want = 10.0 * taken([5.0, d], [0.0; 2]);
            assert!((off - want).abs() < 1e-8, "{d} {u:?}: {off} for {want}");
            crate::sc::sound(&format!("{d} {u:?}"), &o);
        }
    }
}
