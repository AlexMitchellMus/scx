// Written for solidcorex. Apache-2.0.
//! [`Clear::holds_nothing`] against what stands near a chamfer's rail (row `PF9562`, t2 1321E): a
//! net whose points are not its surface, a bent edge, a record, and how the walk stops.

#![allow(clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_curve::{Curve2, Line2};
use scx_mass::RelAccuracy;
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, closed_region};
use crate::{BlendOptions, Chamfer, blend_with};

/// How far over the support the region of a chamfer of 4.9 passes, a tenth.
const OVER: f64 = 0.49;

/// The part under test, 10 by 10 and 20 deep, its top on z = 0.
fn part() -> Brep {
    cuboid([0.0, 0.0, -20.0], [10.0, 10.0, 20.0])
}

/// The chamfer of 4.9 along the part's edge y = z = 0.
fn round(body: &Brep) -> (Round, [Cut; 2]) {
    let (mut r, cuts) = chamfer(body, 0.0, 0.0, 1.0);
    r.feet = r.feet.map(|f| f * 4.9);
    (r, cuts)
}

/// A biquadratic net over x 3 to 7 and y 1 to 5 whose nine points lie at `z` but for the middle
/// row, `bow` lower, and whose middle weight is `middle` and all others `rest`.
fn net(z: f64, bow: f64, weights: Option<[f64; 2]>) -> NurbsSurface<3> {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..9)
        .map(|k| {
            let (i, j) = (k / 3, k % 3);
            let z = if i == 1 { z - bow } else { z };
            [3.0 + 2.0 * f64::from(i), 1.0 + 2.0 * f64::from(j), z]
        })
        .collect();
    let weights = weights.map(|[middle, rest]| {
        let w = (0..9).map(|k| if k == 4 { middle } else { rest });
        Net::new(3, 3, w.collect()).unwrap()
    });
    NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), weights).unwrap()
}

/// t2's patch: every one of its nine points says z = 0.5, and with the weights the smallest numbers
/// there are the middle's height times its weight rounded to 2 of 2.5, so the surface is 5 / 11 high
/// in its middle. Its weights scaled up are 5 and 2.
fn rounded_net() -> NurbsSurface<3> {
    let least = [5, 2].map(f64::from_bits);
    let n = net(0.5, 0.0, Some(least))
        .with_weights_scaled(1074)
        .unwrap();
    assert!(n.points().points().iter().all(|p| p[2] == 0.5));
    assert_eq!(n.weights().unwrap().points()[4], 5.0);
    let mid = n.point([0.5; 2], [Approach::Above; 2]).unwrap();
    assert!((mid[2] - 5.0 / 11.0).abs() < 1e-15, "{mid:?}");
    n
}

/// A block over the part's top, up to z = 2, its under side on `under`, whose edges along x are
/// the net's own where `bent` and else, like the rest, lines; each edge with the record `rec`.
fn lump(under: &NurbsSurface<3>, bent: bool, rec: Option<f64>) -> Brep {
    let z = under.points().points()[0][2];
    let corners: Vec<Point3> = [z, 2.0]
        .iter()
        .flat_map(|&z| [[3.0, 1.0], [7.0, 1.0], [7.0, 5.0], [3.0, 5.0]].map(|[x, y]| (x, y, z)))
        .map(|(x, y, z)| Point3::new(x, y, z))
        .collect();
    let ends = [
        [0, 1],
        [1, 2],
        [3, 2],
        [0, 3],
        [4, 5],
        [5, 6],
        [7, 6],
        [4, 7],
        [0, 4],
        [1, 5],
        [2, 6],
        [3, 7],
    ];
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let accuracy = rec.map(|mm| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    });
    let edges = ends
        .iter()
        .enumerate()
        .map(|(k, &[a, b])| {
            let curve = match k {
                0 | 2 if bent => {
                    let v = if k == 0 { 0.0 } else { 1.0 };
                    Curve::Nurbs(Arc::new(under.iso(ParamAxis::V, v).unwrap()))
                }
                _ => Curve::Line(Line::new(corners[a], corners[b] - corners[a]).unwrap()),
            };
            RegionEdge {
                curve,
                over: unit,
                ends: [a, b],
                accuracy: accuracy.clone(),
            }
        })
        .collect();
    let flat = |a: usize, b: usize, c: usize| {
        let (o, x) = (corners[a], corners[b] - corners[a]);
        let z = x.cross(corners[c] - o);
        Surface::Plane(scx_surface::Plane::new(Frame::new(o, z, x).unwrap()))
    };
    let on = |surface: Surface, uses: [(usize, bool); 4]| RegionFace {
        uses: uses
            .iter()
            .map(|&(edge, forward)| {
                let uv = |o: [f64; 2], d: [f64; 2]| {
                    let (o, d) = (Point2::new(o[0], o[1]), Point2::new(d[0], d[1]));
                    Curve2::Line(Line2::new(o, d - Point2::ORIGIN).unwrap())
                };
                let pcurve = matches!(surface, Surface::Nurbs(_)).then(|| match edge {
                    0 => uv([0.0, 0.0], [1.0, 0.0]),
                    1 => uv([1.0, 0.0], [0.0, 1.0]),
                    2 => uv([0.0, 1.0], [1.0, 0.0]),
                    _ => uv([0.0, 0.0], [0.0, 1.0]),
                });
                RegionUse {
                    edge,
                    sense: if forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    pcurve,
                    bound: None,
                }
            })
            .collect(),
        surface,
    };
    let (f, r) = (true, false);
    let faces = vec![
        on(
            Surface::Nurbs(Arc::new(under.clone())),
            [(0, f), (1, f), (2, r), (3, r)],
        ),
        on(flat(4, 5, 6), [(4, f), (5, f), (6, r), (7, r)]),
        on(flat(0, 1, 5), [(0, f), (9, f), (4, r), (8, r)]),
        on(flat(1, 2, 6), [(1, f), (10, f), (5, r), (9, r)]),
        on(flat(3, 2, 6), [(2, f), (10, f), (6, r), (11, r)]),
        on(flat(0, 3, 7), [(3, f), (11, f), (7, r), (8, r)]),
    ];
    let inside = Point3::new(5.0, 3.0, 1.5);
    closed_region(&corners, edges, faces, inside, Document::default())
        .unwrap()
        .0
}

/// `a` and `b` as one body.
fn both(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// Whether nothing of `body` is in the way of the chamfer.
fn free(body: &Brep) -> bool {
    let (r, cuts) = round(body);
    let c = Clear::of(&r, &cuts).unwrap();
    c.holds_nothing(body, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// Whether the face of `body` flat at y = 1 is shown outside.
fn front_is_outside(body: &Brep) -> bool {
    let (r, cuts) = round(body);
    let c = Clear::of(&r, &cuts).unwrap();
    let f = body.face(flat_at(body, 1, 1.0)).unwrap();
    let gap = f.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let reach = c.reach_of(f, &mut Budget::unlimited(), &Stop::new());
    c.is_outside(&reach.unwrap().unwrap(), gap, body.resolution())
}

/// Row PF9562 (t2 1321E): the patch passes 0.035 into what the region passes over, and its points
/// do not say so. The same block on a net that is flat is out of the way.
#[test]
fn a_net_is_read_by_its_surface_and_not_by_its_points() {
    let part = part();
    assert!(free(&part));
    assert!(free(&both(&part, &lump(&net(0.5, 0.0, None), false, None))));
    assert!(!free(&both(&part, &lump(&rounded_net(), false, None))));
}

/// A net written as a piece of another is read by that one's formula, so its own points show
/// nothing where its box, which reads that formula, does not.
#[test]
fn a_piece_read_by_another_net_s_formula_shows_nothing() {
    let part = part();
    // clear by its points, not by its box, which the zone widens
    let own = net(OVER + 1.1 * part.resolution().zone().mm(), 0.0, None);
    let piece = own.clone().as_piece_of(Arc::new(own.clone()));
    assert!(free(&both(&part, &lump(&own, false, None))));
    assert!(!free(&both(&part, &lump(&piece, false, None))));
}

/// A plane face is as far as its edges are: a bow of 0.4 of the tolerance counts, and so does what
/// an edge's record allows it.
#[test]
fn a_bent_edge_and_a_record_count() {
    let res = part().resolution();
    let tol = res.approx().mm();
    let at = OVER + res.zone().mm() + 0.2 * tol;
    assert!(front_is_outside(&lump(&net(at, 0.0, None), false, None)));
    let bowed = lump(&net(at, 0.8 * tol, None), true, None);
    assert!(!front_is_outside(&bowed));
    let noted = lump(&net(at, 0.0, None), false, Some(0.5 * tol));
    assert!(!front_is_outside(&noted));
}

/// The walk is charged and asks whether it is stopped; a halt is no answer about the body.
#[test]
fn the_walk_is_charged_and_stops() {
    let body = both(&part(), &lump(&net(0.5, 0.0, None), false, None));
    let (r, cuts) = round(&body);
    let c = Clear::of(&r, &cuts).unwrap();
    let mut budget = Budget::unlimited();
    assert_eq!(c.holds_nothing(&body, &mut budget, &Stop::new()), Ok(true));
    let spent = budget.used();
    assert!(spent > body.faces().count() as u64);
    for limit in 0..spent {
        let halted = c.holds_nothing(&body, &mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(halted, Err(CreaseError::Exhausted(_))),
            "{limit}: {halted:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        c.holds_nothing(&body, &mut Budget::unlimited(), &stop),
        Err(CreaseError::Stopped)
    );
}

/// The whole chamfer beside t2's patch and beside a flat one: 6 off the edge y = 10, then, in its
/// own call, 4.9 off the edge y = 0. The block over the top is left whole. The two planes cross
/// at 0.45 under the top, so they take what one takes and the other but once.
#[test]
fn a_block_over_the_rail_is_left_whole_on_either_net() {
    let doc = Document::default();
    let volume = |b: &Brep| {
        scx_mass::volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let want = 10.0 * (0.5 * 6.0 * 6.0 + 0.5 * 4.9 * 4.9 - 0.5 * 0.9 * 0.45);
    for (name, under) in [("flat", net(0.5, 0.0, None)), ("rounded", rounded_net())] {
        let body = both(&part(), &lump(&under, false, None));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut at = body.clone();
            for (y, d) in [(10.0, 6.0), (0.0, 4.9)] {
                let edge = straight_at(&at, Point3::new(5.0, y, 0.0));
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                    section: Section::Chord,
                };
                at = blend_with(&at, &[ask], &BlendOptions::default(), &mut cx)
                    .unwrap_or_else(|e| panic!("{name} {proofs:?} {d}: {e}"))
                    .done
                    .body;
            }
            let off = volume(&body) - volume(&at);
            assert!((off - want).abs() < 1e-8, "{name} {proofs:?}: {off} {want}");
            let report = scx_check::check(&at, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(report.is_clean(), "{name} {proofs:?}: {report:?}");
        }
    }
}

/// The edge of `body` whose middle is at `p`.
fn straight_at(body: &Brep, p: Point3) -> EdgeId {
    let near = |q: Point3| (q - p).length() < 1e-9;
    body.edges()
        .find(|e| e.middle().is_some_and(near))
        .unwrap()
        .id()
}
