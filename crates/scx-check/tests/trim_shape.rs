// Written for solidcorex. Apache-2.0.
//! The trim pass of `check` (row `R10K1`, the pin's `assert_valid` tests 11 and 13 on each
//! use's UV trim) on a testkit block: a use whose pcurve turns sharply in a small bump is found
//! under `Scope::Full` only, and a block's own pcurves are clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, UseGeom};
use scx_check::{Finding, Findings, Scope, TrimFault};
use scx_curve::Curve2;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::{Kind, generate};

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

fn trims(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::TrimShape { .. }))
        .collect()
}

/// A block's first use, its line pcurve replaced by a quadratic that keeps the line's
/// parameter (control points at the line's Greville abscissae) but for one control point
/// moved `H` aside, among knots `W` apart: a bump below the edge's allowance in height whose
/// radius in (u, v), about `W^2 / 2H`, is below the tolerance. Under `Full` it is `Sharp`
/// there, Sampled and owing `TrimShape`; under `Import` there is no trim finding. The
/// unchanged block has none.
#[test]
fn a_sharp_bump_in_a_pcurve_is_found_under_full_only() {
    const W: f64 = 2e-5;
    const H: f64 = 4e-6;
    let clean = finish(generate(Kind::Block, 0, 1).unwrap().draft);
    assert_eq!(trims(&found(&clean, Scope::Full)), Vec::<&Finding>::new());

    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let f = d.faces().next().unwrap().id();
    let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
    let UseGeom::Pcurve {
        curve: Curve2::Line(l),
        interval,
    } = &u.geom
    else {
        panic!("a block's use is a line");
    };
    let (a, b) = (interval.min(), interval.max());
    let m = 0.5 * (a + b);
    let knots = vec![a, a, a, m - 2.0 * W, m - W, m, m + W, m + 2.0 * W, b, b, b];
    let dir = l.direction();
    let pts = (0..knots.len() - 3)
        .map(|i| {
            let g = 0.5 * (knots[i + 1] + knots[i + 2]);
            let q = l.point(g);
            let off = if g == m - 0.5 * W { H } else { 0.0 };
            [q.x - dir.y * off, q.y + dir.x * off]
        })
        .collect();
    let bumped = NurbsCurve::<2>::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap();
    u.geom = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(bumped)),
        interval: *interval,
    };
    let edge = u.edge;
    let body = finish(d);

    assert_eq!(trims(&found(&body, Scope::Import)), Vec::<&Finding>::new());
    let full = found(&body, Scope::Full);
    let got = trims(&full);
    assert!(!got.is_empty(), "{:?}", full.list);
    for x in got {
        let Finding::TrimShape {
            face,
            edge: e,
            fault,
            at,
            value,
            tol,
            basis,
        } = x
        else {
            unreachable!()
        };
        assert_eq!((*face, *e, *fault), (f, edge, TrimFault::Sharp), "{x:?}");
        assert!((m - 2.0 * W..=m + 2.0 * W).contains(at), "{x:?}");
        assert!(value < tol, "{x:?}");
        assert_eq!(
            *basis,
            Basis::Sampled {
                owed: Owed::TrimShape
            }
        );
    }
}
