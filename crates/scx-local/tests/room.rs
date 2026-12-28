// Written for solidcorex. Apache-2.0.
//! What the lookup of a body's faces pays for before it reads.
#![allow(clippy::unwrap_used, clippy::panic)] // a test's body

use std::sync::Arc;

use crate::common::{doc, mm, round_blend};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_local::room::{Faces, pay};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::blend::{BlendNet, NetParts, SpanClaim, Undecided};
use scx_surface::{
    BlendSurface, Definition, InVolume, MapChain, Plane, Procedural, Surface, Twist, VolumeMap,
};

/// A blend's flat net of `spans` spans over the unit square at `z = 1`.
fn dense(spans: u32) -> Procedural {
    let (surface, _) = round_blend(1.0, 1.0);
    let Surface::Procedural(p) = &surface else {
        panic!("not procedural")
    };
    let Definition::Blend(round) = p.definition() else {
        panic!("not a blend")
    };
    let base = round.base();
    let at = |k: u32| f64::from(k) / f64::from(spans);
    let inner = (1..spans).flat_map(|k| [at(k); 3]);
    let knots = [vec![0.0; 4], inner.collect(), vec![1.0; 4]].concat();
    let rows = 3 * spans + 1;
    let points = (0..rows).flat_map(|i| (0..3_u32).map(move |j| (i, j)));
    let points = points.map(|(i, j)| [f64::from(i) / f64::from(rows - 1), f64::from(j) / 2.0, 1.0]);
    let size = rows as usize;
    let net = NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(size, 3, points.collect()).unwrap(),
        Some(Net::new(size, 3, vec![1.0; 3 * size]).unwrap()),
    )
    .unwrap();
    let claim = SpanClaim::Unproven {
        sampled: 0.0,
        why: Undecided::Sampled,
    };
    let net = BlendNet::from_parts(NetParts {
        blend: base.blend().clone(),
        tolerance: 1e-6,
        fit: base.fit(),
        joints: Vec::new(),
        claims: vec![claim; spans as usize],
        net,
        revolved: None,
        reserve: None,
    })
    .unwrap();
    Procedural::new(BlendSurface::from(net)).unwrap()
}

/// The plane `z = 1` under a chain of `maps` small twists about z, the last half of them a chain
/// in the chain: the same plane again, turned in itself, but only a fit says so.
fn chained(maps: usize) -> Procedural {
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let twist = VolumeMap::Twist(Twist::new(at(0.0), mm(1e6)).unwrap());
    let half = vec![twist.clone(); maps / 2];
    let mut all = half.clone();
    all.push(VolumeMap::Chain(MapChain::new(half)));
    let map = VolumeMap::Chain(MapChain::new(all));
    let (mut budget, go) = (Budget::unlimited(), Stop::new());
    let base = Surface::Plane(Plane::new(at(1.0)));
    let made = InVolume::new(base, map, wide(), 1e-7, &mut budget, &go).unwrap();
    Procedural::new(Definition::InVolume(made)).unwrap()
}

/// The plane `z = 1` under `levels` small twists about z, each an in-volume surface on the one
/// before: the outermost fitted over `over` alone, the others over more than the cube's top.
fn stacked(levels: usize, over: Extent2d) -> Procedural {
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let twist = VolumeMap::Twist(Twist::new(at(0.0), mm(1e6)).unwrap());
    let mut base = Surface::Plane(Plane::new(at(1.0)));
    let mut top = None;
    for level in 1..=levels {
        let over = if level == levels { over } else { wide() };
        let (mut budget, go) = (Budget::unlimited(), Stop::new());
        let made = InVolume::new(base, twist.clone(), over, 1e-7, &mut budget, &go).unwrap();
        let made = Procedural::new(Definition::InVolume(made)).unwrap();
        base = Surface::Procedural(Arc::new(made.clone()));
        top = Some(made);
    }
    top.unwrap()
}

/// More than a unit square, on every side.
fn wide() -> Extent2d {
    Extent2d::from_bounds(-0.5, -0.5, 1.5, 1.5).unwrap()
}

/// A unit cube with its top on `top`, trimmed by four straight edges, with no box read yet.
fn cube(top: Procedural) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mut pc = PlainCx::new();
    let cube = scx_make::block(&frame, [mm(1.0); 3], &mut pc.cx(&doc()));
    let cube = cube.unwrap().body;
    let up = |f: &scx_brep::Face<'_>| f.outward_flat().is_some_and(|(_, n)| n.z > 0.9);
    let id = cube.faces().find(up).unwrap().id();
    let mut d = cube.edit();
    d.face_mut(id).unwrap().surface = Surface::Procedural(Arc::new(top));
    let (mut budget, go) = (Budget::unlimited(), Stop::new());
    d.write_pcurves_fitting(id, &doc(), scx_num::Proofs::Prove, &mut budget, &go)
        .unwrap();
    let mut b = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    b.shed_cells();
    b
}

/// What is asked for, in order, up to the first request over `limit`, which is refused.
fn read(b: &Brep, limit: usize) -> (bool, Vec<usize>) {
    let mut asked = Vec::new();
    let got = Faces::of(b, &mut |n| {
        asked.push(n);
        if n > limit { Err(()) } else { Ok(()) }
    });
    (got.is_ok(), asked)
}

/// `b`'s one large request, `large`, is made before the box it is for: a refusal, a grant one
/// short and a stop there end the reading, and nothing depends on whether a box is at hand.
fn paid_first(mut b: Brep, large: usize) -> usize {
    for f in b.faces() {
        assert_eq!(f.uses().count(), 4);
    }
    let (done, asked) = read(&b, 1000);
    assert!(!done && asked.last() == Some(&large), "{asked:?}");
    let (done, all) = read(&b, usize::MAX);
    assert!(done && all.starts_with(&asked));
    assert_eq!(all.iter().filter(|&&n| n > 1000).count(), 1);
    assert_eq!(read(&b, usize::MAX), (true, all.clone()));
    let (before, total) = (
        asked.iter().sum::<usize>() - large,
        all.iter().sum::<usize>(),
    );
    for grant in [before + large - 1, total - 1] {
        b.shed_cells();
        let (mut budget, go) = (Budget::new(grant as u64), Stop::new());
        let got = Faces::of(&b, &mut |n| pay(n, &mut budget, &go));
        let end = got.err().map(|e| e.kind());
        assert_eq!(end, Some(ErrorKind::Exhausted), "{grant}");
    }
    b.shed_cells();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let got = Faces::of(&b, &mut |n| {
        if n == large {
            stop.set();
        }
        pay(n, &mut budget, &stop)
    });
    assert_eq!(got.err().map(|e| e.kind()), Some(ErrorKind::Cancelled));
    assert_eq!(budget.used(), before as u64);
    total
}

/// A blend's net with a thousand spans inside and four straight edges round it.
#[test]
fn a_dense_net_under_a_blend_is_paid_for_before_its_box() {
    const SPANS: u32 = 1000;
    // 3 n + 1 rows of 3, and the knots
    const NET: usize = 3 * (3 * SPANS as usize + 1) + 3 * SPANS as usize + 5 + 6;
    let total = paid_first(cube(dense(SPANS)), NET);
    let (_, few) = read(&cube(dense(1)), usize::MAX);
    let least = few.iter().sum::<usize>();
    assert_eq!(total, least + 12 * (SPANS as usize - 1));
}

/// A plane under a chain of a thousand maps, four straight edges round it: each of the box's 16
/// evaluations applies them all.
#[test]
fn a_long_chain_of_maps_is_paid_for_before_the_box() {
    const MAPS: usize = 1000;
    let top = chained(MAPS);
    assert!(top.bound() > 0.0);
    let n = top.net();
    let knots = |axis| n.knot_vector(axis).knots().len();
    let net = knots(ParamAxis::U) + knots(ParamAxis::V) + n.points().points().len();
    // The maps, the two chains and the plane.
    paid_first(cube(top), net + 16 * (MAPS + 2 + 1));
}

/// A face past the fit of its surface, which stands on 80 others: the box reads the definition
/// alone, a point of it going through them all.
#[test]
fn a_stack_of_bases_past_its_fit_is_paid_for_before_the_box() {
    const LEVELS: usize = 80;
    let mut b = cube(stacked(LEVELS, wide()));
    let id = (b.faces())
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap()
        .id();
    // The same surface at the same parameters, its net over the middle of the face only.
    let middle = Extent2d::from_bounds(0.25, 0.25, 0.75, 0.75).unwrap();
    let narrow = stacked(LEVELS, middle);
    let mut d = b.edit();
    d.face_mut(id).unwrap().surface = Surface::Procedural(Arc::new(narrow));
    b = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    let uv = b.face(id).unwrap().uv_box().unwrap();
    assert!(uv.min().x < 0.25 && uv.max().x > 0.75);
    b.shed_cells();
    // The twists and the plane.
    paid_first(b, 16 * (LEVELS + 1));
}
