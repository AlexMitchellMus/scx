// Written for solidcorex. Apache-2.0.
//! Two edges of a leaning-walled block rounded, the short arc between them not picked. The
//! rounds take what they reach of the arc and the rest of it stays sharp: a round is of the
//! edges asked, in either order (Brett D166, D167). The pin rounds the arc as well (its #35687),
//! a deliberate difference (docs/12, `short-arc-between-rounds-rounded-unasked`).
//!
//! **Truth**, from no kernel. The block is cut level by level. At the height `z` its outline is a
//! square whose sides stand `t = z tan 30` in, one corner an arc of radius `6 - t`; a ball that
//! rests on the top and on a side takes the strip of the outline within `d(z)` of that side.
//! Two picks take the union of two strips; with the arc picked as well the outline moves in by
//! `d` on both sides and round the arc. The volumes are those areas summed over the height.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, FRAC_PI_6};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc::b3::{fillet, full_clean, mm, p2, p3, vol};

const SIDE: f64 = 60.0;
const TALL: f64 = 5.0;
const CORNER: f64 = 6.0;
const ROUND: f64 = 1.0;

/// How far a side has leant in at the height `z`.
fn lean(z: f64) -> f64 {
    z * fmath::tan(FRAC_PI_6)
}

/// The block, its side `SIDE` at the foot, one upright edge an arc of radius `CORNER` there.
fn block() -> Brep {
    let doc = Document::default();
    let centre = p2(CORNER, CORNER);
    let at = [
        p2(CORNER, 0.0),
        p2(SIDE, 0.0),
        p2(SIDE, SIDE),
        p2(0.0, SIDE),
        p2(0.0, CORNER),
    ];
    let mut outline: Vec<Segment> = at.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
    outline.push(Segment::arc(centre, at[4], at[0], Sense::Forward));
    extrude(
        &Region::new(outline, vec![], doc.resolution()).unwrap(),
        &Frame::WORLD,
        Span::new(mm(0.0), mm(TALL)),
        Taper::new(FRAC_PI_6, Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// What the corner's arc of radius `rho` leaves out of the strip within `d` of one side.
fn left_out(d: f64, rho: f64) -> f64 {
    let under = |q: f64| 0.5 * (q * (rho * rho - q * q).sqrt() + rho * rho * fmath::asin(q / rho));
    rho * d - (under(rho) - under(rho - d))
}

/// What the arc leaves out of the square of side `d` in the corner, `d` under `rho`.
fn left_out_of_square(d: f64, rho: f64) -> f64 {
    let depth = |u: f64| rho - (rho * rho - (rho - u) * (rho - u)).sqrt();
    let u = depth(d);
    if u >= d {
        return d * d; // the square lies outside the arc
    }
    u * d + left_out(d, rho) - left_out(u, rho)
}

/// The volume of the block less what the rounds take from it, the arc picked or not.
fn truth(arc_too: bool) -> f64 {
    let area = |z: f64| {
        let (s, rho) = (SIDE - 2.0 * lean(z), CORNER - lean(z));
        s * s - (1.0 - FRAC_PI_4) * rho * rho
    };
    let taken = |z: f64| {
        // the ball rests on the top, tan 30 of its radius in from the edge
        let from_axis = z - (TALL - ROUND);
        let reach = (ROUND * ROUND - from_axis * from_axis).max(0.0).sqrt();
        let d = (lean(TALL) + ROUND * fmath::tan(FRAC_PI_6) - reach - lean(z)).max(0.0);
        let (s, rho) = (SIDE - 2.0 * lean(z), CORNER - lean(z));
        if arc_too {
            let inner = (s - d) * (s - d) - (1.0 - FRAC_PI_4) * (rho - d) * (rho - d);
            area(z) - inner
        } else {
            2.0 * (s * d - left_out(d, rho)) - (d * d - left_out_of_square(d, rho))
        }
    };
    // z = TALL - u^2 takes the root at the top out of the sum; the ball leaves the wall
    // half its radius under the top
    let end = (0.5 * ROUND).sqrt();
    simpson(area, TALL) - simpson(|u| 2.0 * u * taken(TALL - u * u), end)
}

/// Simpson's rule on `0..to`.
fn simpson(f: impl Fn(f64) -> f64, to: f64) -> f64 {
    let n = 2000_u32;
    let h = to / f64::from(n);
    let weight = |i: u32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// The turn, in degrees, of the sharp arc left on the top, `None` where there is none.
fn sharp_arc(b: &Brep) -> Option<f64> {
    let rho = CORNER - lean(TALL);
    let mut arcs = b.edges().filter_map(|e| {
        let (a, z) = (e.start().point(), e.end().point());
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            return None;
        };
        let on_top = (a.z - TALL).abs() < 1e-6 && (z.z - TALL).abs() < 1e-6;
        ((c.radius().mm() - rho).abs() < 1e-6 && on_top)
            .then(|| 2.0 * fmath::asin(0.5 * (z - a).length() / rho).to_degrees())
    });
    let one = arcs.next();
    assert!(arcs.next().is_none(), "one arc at most");
    one
}

/// The two picked rounds are cylinders of the radius asked, each on its own line: the ball's
/// centre stands `ROUND` under the top and `ROUND` off its leaning side.
fn rounds_as_asked(b: &Brep, what: &str) {
    let inn = lean(TALL) + ROUND * fmath::tan(FRAC_PI_6);
    let mut seen = [0; 2];
    for f in b.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let (o, along) = (c.frame().origin(), c.frame().z().as_vec());
        assert!((c.radius().mm() - ROUND).abs() < 1e-9, "{what}");
        assert!((o.z - (TALL - ROUND)).abs() < 1e-9, "{what}: {o:?}");
        let (side, off) = if along.x.abs() > 0.5 {
            (0, o.y)
        } else {
            (1, o.x)
        };
        assert!((off - inn).abs() < 1e-9, "{what}: {o:?}");
        seen[side] += 1;
    }
    assert_eq!(seen, [1, 1], "{what}");
}

#[test]
fn a_short_arc_between_two_rounded_edges_stays_sharp_unless_picked() {
    let body = block();
    let inn = lean(TALL);
    let mid = inn + (CORNER - inn) * (1.0 - fmath::cos(FRAC_PI_4));
    let (one, two) = (p3(30.0, inn, TALL), p3(inn, 30.0, TALL));
    let arc = p3(mid, mid, TALL);
    // each round reaches this far in on the top, and so far round the arc
    let (rho, reach) = (CORNER - inn, ROUND * fmath::tan(FRAC_PI_6));
    let left = 90.0 - 2.0 * fmath::acos(1.0 - reach / rho).to_degrees();
    assert!((left - 19.09).abs() < 0.01, "{left}");
    for (picks, faces, what) in [
        (vec![one, two], 9, "two edges"),
        (vec![two, one], 9, "two edges, the other first"),
        (vec![one, arc, two], 10, "the arc as well"),
    ] {
        let got = fillet(&body, &picks, ROUND).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(&got, what);
        assert_eq!(got.faces().count(), faces, "{what}");
        rounds_as_asked(&got, what);
        let (v, want) = (vol(&got), truth(faces == 10));
        assert!((v - want).abs() < 1e-5, "{what}: {v}, want {want}");
        match sharp_arc(&got) {
            Some(turn) if faces == 9 => {
                assert!((turn - left).abs() < 1e-4, "{what}: {turn}, want {left}");
            }
            None if faces == 10 => {}
            other => panic!("{what}: sharp arc {other:?}"),
        }
    }
}
