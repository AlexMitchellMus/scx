// Written for solidcorex. Apache-2.0.
//! Row PF10176 (#773): a block 60 x 40 x 25 with its upright edges rounded 8 and its top rim
//! rounded 5, hollowed to a wall of 2 with the bottom open, at 0.6 mm and at 60 m.
//! Each corner of the rim is a ball of 5 rolled round the upright of 8, a spindle (its centre
//! turns at 3, less than 5); moved in by the wall it is the same section turned about the same
//! axis at 3. It was fitted to 1e-6 mm instead, on a net that grew with the size: 35 x 33 points at
//! 60 mm, 257 x 133 at 60 m.
//!
//! The volumes are closed forms. A rounded block of `[w, l, h]`, uprights `a`, rim `r`: at depth
//! `t` into the rim the section is the outline moved in by `s = r - sqrt(r^2 - t^2)`, of area
//! `w l - 2 (w + l) s + 4 s^2 - (4 - pi) (a - s)^2`; over the rim `s` integrates to
//! `r^2 (1 - pi / 4)` and `s^2` to `r^3 (5 / 3 - pi / 2)`. The hollow is the block of
//! `[56, 36, 23]`, uprights 6, rim 3.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_sheets, shell, thicken};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc_b11::{block, face_at, mm, sound, vol};

/// `f`'s answer under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn rounded_block([w, l, h]: [f64; 3], a: f64, r: f64) -> f64 {
    let s = r * r * (1.0 - PI / 4.0);
    let ss = r * r * r * (5.0 / 3.0 - PI / 2.0);
    let k = 4.0 - PI;
    (w * l - k * a * a) * h - (2.0 * (w + l) - 2.0 * k * a) * s + PI * ss
}

fn wall() -> f64 {
    rounded_block([60.0, 40.0, 25.0], 8.0, 5.0) - rounded_block([56.0, 36.0, 23.0], 6.0, 3.0)
}

/// The crown `k` times its size, the block's corner at the origin.
fn crown(k: f64, proofs: Proofs) -> Brep {
    let edges = |b: &Brep, keep: &dyn Fn(Point3, Point3) -> bool| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| keep(e.start().point(), e.end().point()))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let round = |b: &Brep, edges: Vec<EdgeId>, r: f64| {
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(r * k)),
            section: Section::Circle,
        };
        under(proofs, |cx| blend(b, &[ask], cx).unwrap().done.body)
    };
    let b = block([0.0; 3], [60.0, 40.0, 25.0].map(|x| x * k));
    let near = 1e-6 * k;
    let up = edges(&b, &|p, q| {
        (p.x - q.x).abs() < near && (p.y - q.y).abs() < near
    });
    let b = round(&b, up, 8.0);
    let top = |p: Point3| (p.z - 25.0 * k).abs() < near;
    let rim = edges(&b, &|p, q| top(p) && top(q));
    assert_eq!(rim.len(), 8);
    round(&b, rim, 5.0)
}

/// `b`, the crown at size `k` with its open bottom at `open`, hollowed: 35 faces, of the closed
/// form's volume, every moved corner on a net of a few spans.
fn hollowed(case: &str, b: &Brep, k: f64, open: [f64; 3], proofs: Proofs) -> Brep {
    let bottom = face_at(b, open);
    let made = under(proofs, |cx| {
        shell(b, &[bottom], mm(-2.0 * k), Join::Extend, cx)
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .body
    });
    assert_eq!(made.faces().count(), 35, "{case}");
    let (got, want) = (vol(&made), wall() * k * k * k);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{case}: {got}, want {want}"
    );
    for f in made.faces() {
        if let Surface::Nurbs(n) = f.surface() {
            assert!(n.points().points().len() <= 64, "{case}");
        }
    }
    made
}

/// The full check of the 60 m body takes minutes (its cost grows with the size, the shell's does
/// not), so it is asked at 0.6 mm; at 60 m the faces, the nets and the volume tell.
#[test]
fn a_crown_is_hollowed_on_small_nets_at_both_ends_of_the_sizes() {
    for (proofs, k) in [
        (Proofs::Sample, 0.01),
        (Proofs::Sample, 1000.0),
        (Proofs::Prove, 1000.0),
    ] {
        let case = format!("{proofs:?}, {k}");
        let open = [30.0 * k, 20.0 * k, 0.0];
        let made = hollowed(&case, &crown(k, proofs), k, open, proofs);
        if k < 1.0 {
            sound(&case, &made);
        }
    }
}

/// Turned about a slanted axis and 3 m out, and mirrored.
#[test]
fn a_crown_is_hollowed_wherever_it_stands() {
    let turn =
        Affine::rotation(Point3::new(30.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.51).unwrap();
    let far = Affine::translation(Vec3::new(3000.0, -2000.0, 1000.0));
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (name, maps) in [("turned, far", vec![turn, far]), ("mirrored", vec![mirror])] {
            let doc = Document::default();
            let mut body = crown(1.0, proofs);
            let mut open = Point3::new(30.0, 20.0, 0.0);
            for map in &maps {
                let mut draft = body.edit();
                draft.transform(map, &doc).unwrap();
                body = draft.finish(&doc).unwrap().0;
                open = map.apply(open);
            }
            let case = format!("{name}, {proofs:?}");
            let made = hollowed(&case, &body, 1.0, [open.x, open.y, open.z], proofs);
            sound(&case, &made);
        }
    }
}

/// The sheet 0.5 off a corner's round thickens by 2 as it did before the round had an exact net:
/// between the balls of 5.5 and 7.5 about the quarter circle of 3, a quarter section each,
/// `pi / 2 (3 pi r^2 / 4 + r^3 / 3)` less the same.
#[test]
fn a_corners_offset_sheet_thickens() {
    let b = crown(1.0, Proofs::Sample);
    let corner = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap();
    let ball = |r: f64| 0.5 * PI * (0.75 * PI * r * r + r * r * r / 3.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let made = under(proofs, |cx| {
            let sheet = offset_sheets(&b, &[(corner.id(), mm(0.5))], 1e-6, cx).unwrap();
            thicken(&sheet.done.body, Thicken::Out(mm(2.0)), Join::Extend, cx)
                .unwrap()
                .body
        });
        let (got, want) = (vol(&made), ball(7.5) - ball(5.5));
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{proofs:?}: {got}, {want}"
        );
    }
}
