// Written for solidcorex. Apache-2.0.
//! The deform's volumes against the Jacobian's closed forms (DF3, research 75 §13.73).
//!
//! A bend's Jacobian determinant is `u / d`, so the volume of a bent body is `integral of
//! (u / d) dV` over the body before it, in closed form for a block (`(u1^2 - u0^2) / 2d *
//! dv * dw`) and by Pappus for a rod (`u_centre / d` times its volume). Each is read three
//! ways: the closed form, a Gauss quadrature of the map's own `jacobian` determinant over the
//! block (a polynomial in `u`, so exact), and `scx-mass` over the deformed body, whose faces
//! the deform wrote from the exact surface images. The deform's planes are exact by
//! construction: the bent block's end faces are planes through the axis, its walls coaxial
//! cylinders of radius `u0` and `u1`.
//!
//! Bend then unbend returns every vertex to a stated bound, and the volume and area to the
//! mass kernel's accuracy.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings, decided, owing};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Contacts, contract};
use scx_deform::deform;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bend, MapChain, Surface, VolumeMap};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The map's frame: leaning off every world axis.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

fn local(c: [f64; 3]) -> Point3 {
    let f = skew();
    f.origin() + *f.x() * c[0] + *f.y() * c[1] + *f.z() * c[2]
}

fn at(c: [f64; 3]) -> Frame {
    let f = skew();
    Frame::new(local(c), *f.z(), *f.x()).unwrap()
}

fn along_y(c: [f64; 3]) -> Frame {
    let f = skew();
    Frame::new(local(c), *f.y(), *f.x()).unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(skew(), mm(d)).unwrap())
}

fn unbend(d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(skew(), mm(d)).unwrap())
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&at(lo), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn rod(centre: [f64; 3], radius: f64, length: f64) -> Brep {
    made::cylinder(
        &along_y(centre),
        mm(radius),
        mm(length),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(body: &Brep, map: &VolumeMap) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = deform(body, map, &mut cx).unwrap();
    contract(&done.body, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("contract: {e:?}"));
    done.body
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

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn close(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got}, want {want}"
    );
}

/// `integral of det J` over a local block by 3-point Gauss-Legendre per axis: exact for the
/// bend's determinant `u / d`, linear in `u` and constant in `v` and `w`.
fn quadrature(map: &VolumeMap, lo: [f64; 3], size: [f64; 3]) -> f64 {
    let nodes = [-(0.6f64).sqrt(), 0.0, (0.6f64).sqrt()];
    let weights = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];
    let mut sum = 0.0;
    for (a, wa) in nodes.iter().zip(weights) {
        for (b, wb) in nodes.iter().zip(weights) {
            for (c, wc) in nodes.iter().zip(weights) {
                let p = local([
                    lo[0] + size[0] * (0.5 + 0.5 * a),
                    lo[1] + size[1] * (0.5 + 0.5 * b),
                    lo[2] + size[2] * (0.5 + 0.5 * c),
                ]);
                let j = map.jacobian(p);
                sum += wa * wb * wc * j[0].dot(j[1].cross(j[2]));
            }
        }
    }
    sum * size[0] * size[1] * size[2] / 8.0
}

#[test]
fn a_bent_blocks_volume_is_the_integral_of_u_over_d() {
    // (lo, size, d): centred and off-centre in v, thin and thick, narrow and wide, up to 5
    // rad of sweep (under the bend's range pi d on each side).
    let cases = [
        ([8.0, -6.0, 0.0], [4.0, 12.0, 3.0], 10.0),
        ([8.0, 1.0, -1.0], [4.0, 5.0, 3.0], 10.0),
        ([0.5, -0.3, 0.0], [0.25, 0.6, 2.0], 0.4),
        ([30.0, -5.0, 1.0], [2.0, 10.0, 2.0], 7.0),
        ([3.0, -10.0, 0.0], [2.0, 20.0, 1.0], 4.0),
        ([1.0, -3.0, -3.0], [6.0, 6.0, 6.0], 2.0),
    ];
    for (lo, size, d) in cases {
        let body = block(lo, size);
        let bent = run(&body, &bend(d));
        let (u0, u1) = (lo[0], lo[0] + size[0]);
        let closed = (u1 * u1 - u0 * u0) / (2.0 * d) * size[1] * size[2];
        close(quadrature(&bend(d), lo, size), closed, 1e-13, "quadrature");
        close(
            vol(&bent),
            closed,
            1e-9,
            &format!("mass of {lo:?} {size:?} d={d}"),
        );
        // The undeformed volume is the determinant 1 of the identity, and the ratio the
        // centroid's u over d.
        let ratio = vol(&bent) / vol(&body);
        close(ratio, (u0 + u1) / (2.0 * d), 1e-9, "centroid ratio");
    }
}

#[test]
fn a_bent_rods_volume_is_pappus() {
    // A rod along v, its axis at u = c: volume pi r^2 L times c / d, the centroid's u over d.
    for (c, radius, length, d, v0) in [
        (10.0, 1.0, 10.0, 8.0, -5.0),
        (6.0, 0.5, 4.0, 3.0, 0.2),
        (25.0, 2.0, 20.0, 30.0, -4.0),
        (3.0, 0.25, 4.0, 1.5, -2.0),
    ] {
        let body = rod([c, v0, 1.0], radius, length);
        let bent = run(&body, &bend(d));
        let want = PI * radius * radius * length * c / d;
        close(
            vol(&bent),
            want,
            1e-9,
            &format!("rod c={c} r={radius} d={d}"),
        );
        // The side wall's area is 2 pi r times the axis' bent length (Pappus again), the two
        // caps stay discs.
        close(
            surface_area(&bent),
            2.0 * PI * radius * length * c / d + 2.0 * PI * radius * radius,
            1e-9,
            "rod area",
        );
    }
}

#[test]
fn the_unbend_takes_the_volume_back_by_d_over_r() {
    // The unbend's determinant is d / r: unbending a bent block gives volume
    // integral of d / r over the sector = d * dtheta * h * (r1 - r0), with dtheta = dv / d.
    let (lo, size, d) = ([8.0, -6.0, 0.0], [4.0, 12.0, 3.0], 10.0);
    let bent = run(&block(lo, size), &bend(d));
    let back = run(&bent, &unbend(d));
    close(
        vol(&back),
        size[0] * size[1] * size[2],
        1e-9,
        "unbent volume",
    );
    // The determinant at the bent block's points, from the map itself.
    for c in [[8.5, -3.0, 1.0], [11.0, 5.0, 2.0]] {
        let q = bend(d).map(local(c));
        let j = unbend(d).jacobian(q);
        let det = j[0].dot(j[1].cross(j[2]));
        close(det, d / c[0], 1e-12, "d / r");
    }
}

#[test]
fn the_bent_blocks_faces_are_exact_planes_and_coaxial_cylinders() {
    let (lo, size, d) = ([8.0, -6.0, 0.0], [4.0, 12.0, 3.0], 10.0);
    let bent = run(&block(lo, size), &bend(d));
    let axis_origin = skew().origin();
    let axis = *skew().z();
    let (mut planes, mut radii) = (0, Vec::new());
    for f in bent.faces() {
        match f.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(c) => {
                // On the bend's axis: the cylinder's frame passes through the axis line.
                let o = c.frame().origin();
                let off = (o - axis_origin) - axis * (o - axis_origin).dot(axis);
                assert!(
                    off.length() <= 1e-12,
                    "cylinder axis off the bend axis by {off:?}"
                );
                assert!(c.frame().z().cross(axis).length() <= 1e-12);
                radii.push(c.radius().mm());
            }
            other => panic!("unexpected {other:?}"),
        }
    }
    assert_eq!(planes, 4, "two cut ends and the two w faces");
    radii.sort_by(f64::total_cmp);
    assert!((radii[0] - lo[0]).abs() <= 1e-12 && (radii[1] - (lo[0] + size[0])).abs() <= 1e-12);
    // The bent block's end faces hold the half-planes at v = -+6 / 10 rad: every vertex of
    // each end lies on one plane through the axis (the plane's own point and normal).
    for f in bent.faces() {
        if let Surface::Plane(p) = f.surface() {
            let n = *p.frame().z();
            for u in f.uses() {
                let v = u.edge().start().point();
                let h = (v - p.frame().origin()).dot(n);
                assert!(h.abs() <= 1e-12, "vertex {h} off its plane");
            }
        }
    }
}

/// The identity bound of a vertex through bend then unbend: the angle `v / d` rounds to
/// `eps * pi`, scaled back by `d`, and the local frame rounds each coordinate by
/// `eps * (|origin| + |p|)`, which the angle sees at `1 / u`: a few `eps` times the sum.
fn identity_bound(p: Point3, u: f64, d: f64) -> f64 {
    let scale = 1.0 + p.to_vec().length() + 3.0;
    64.0 * f64::EPSILON * (scale + (PI + 2.0) * d + scale * d / u)
}

#[test]
fn bend_then_unbend_is_the_identity_to_the_stated_bound() {
    let cases = [
        ([8.0, -6.0, 0.0], [4.0, 12.0, 3.0], 10.0),
        ([8.0, 1.0, -1.0], [4.0, 5.0, 3.0], 10.0),
        ([5.0, -2.0, 0.0], [3.0, 4.0, 1.0], 4.0),
        ([6.0, -4.0, 0.0], [3.0, 8.0, 1.0], 8.0),
    ];
    for (lo, size, d) in cases {
        let body = block(lo, size);
        let chain = VolumeMap::Chain(MapChain::new([bend(d), unbend(d)]));
        let bent = run(&body, &bend(d));
        let back = run(&bent, &unbend(d));
        let chained = run(&body, &chain);
        for out in [&back, &chained] {
            for (v, w) in body.vertices().zip(out.vertices()) {
                let u = lo[0].min(lo[0] + size[0]);
                let bound = identity_bound(v.point(), u, d);
                let err = w.point().distance(v.point());
                assert!(err <= bound, "{err:e} over {bound:e} at {:?}", v.point());
            }
            close(vol(out), vol(&body), 1e-9, "volume");
            close(surface_area(out), surface_area(&body), 1e-9, "area");
        }
    }
}

/// The deform without the contract check, for bodies the checks above already cover.
fn deforms(body: &Brep, map: &VolumeMap) -> Result<Brep, scx_deform::DeformError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    deform(body, map, &mut cx).map(|d| d.body)
}

// Two cases DF3 found refused though valid (75 §13.73), fixed by DF3b (75 §13.75).
#[test]
fn a_thin_block_far_from_the_axis_is_bent() {
    // Short edges at u = 30: their lines lean off the axes by `eps |p| / length`.
    let (lo, size, d) = ([30.0, -5.0, 1.0], [0.5, 10.0, 0.25], 7.0);
    let bent = deforms(&block(lo, size), &bend(d)).unwrap();
    let closed = (30.5f64 * 30.5 - 30.0 * 30.0) / (2.0 * d) * size[1] * size[2];
    close(vol(&bent), closed, 1e-9, "volume");
}

#[test]
fn a_small_bent_block_is_unbent() {
    let (lo, size) = ([2.0, -0.3, 0.0], [0.25, 0.6, 2.0]);
    let body = block(lo, size);
    let bent = run(&body, &bend(0.4));
    let back = deforms(&bent, &unbend(0.4)).unwrap();
    close(vol(&back), vol(&body), 1e-9, "unbent volume");
    // The same as a chain: the world box of the long thin block's edges, turned back into
    // the frame, reached the unbend's axis.
    let chain = VolumeMap::Chain(MapChain::new([bend(0.4), unbend(0.4)]));
    let chained = deforms(&body, &chain).unwrap();
    close(vol(&chained), vol(&body), 1e-9, "chain volume");
    // And a block of 2 rad at u 3 to 4, d = 1, unbent in two calls.
    let wide = run(&block([3.0, -1.0, 0.0], [1.0, 2.0, 1.0]), &bend(1.0));
    let back = deforms(&wide, &unbend(1.0)).unwrap();
    close(vol(&back), 2.0, 1e-9, "wide unbent volume");
}

/// Row PF3475: a sampled decision's mark (`Basis::Decided`) on an edge and a vertex survives
/// the bend, which stretches every record it keeps: the deform's record rule (`scaled`) keeps
/// any record that owes something (`Basis::owes` counts Decided), so the mark is never
/// silently dropped.
#[test]
fn a_bent_block_keeps_its_decided_marks() {
    let body = block([8.0, 1.0, -1.0], [4.0, 5.0, 3.0]);
    let mark = Basis::Decided {
        owed: Owed::MarchCert,
    };
    let e = body.edges().next().unwrap().id();
    let v = body.vertices().next().unwrap().id();
    let mut d = body.edit();
    let g = d.edge_mut(e).unwrap();
    g.accuracy = Some(owing(mark, g.accuracy.as_deref()));
    let r = d.vertex_mut(v).unwrap();
    r.accuracy = Some(owing(mark, r.accuracy.as_deref()));
    let marked = d.finish(&Document::default()).unwrap().0;
    let mut want = vec![
        (Entity::Edge(e), Owed::MarchCert),
        (Entity::Vertex(v), Owed::MarchCert),
    ];
    want.sort();
    assert_eq!(decided(&marked), want);
    let bent = run(&marked, &bend(10.0));
    assert_eq!(decided(&bent), want, "the bend keeps both marks");
}
