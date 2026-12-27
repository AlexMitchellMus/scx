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

/// What stands over the part's top: x 3 to 7 and up to z = 2, on a flat surface along x, 0 to 1, and
/// then y.
struct Lump {
    under: Surface,
    /// How high the corners of `under` are.
    z: f64,
    /// Where it stands along y, and the net's second parameters there.
    y: [f64; 2],
    v: [f64; 2],
    /// The curves of its lower edges along x, at the first y and at the second; else lines.
    along: [Option<Curve>; 2],
    /// The record of each edge.
    rec: Option<f64>,
    /// The first edge's pcurve on `under`, else a line.
    trim: Option<Curve2>,
}

impl Lump {
    /// On the net `under` over y 1 to 5, each edge a line.
    fn on(under: &NurbsSurface<3>) -> Self {
        Self {
            z: under.points().points()[0][2],
            under: Surface::Nurbs(Arc::new(under.clone())),
            y: [1.0, 5.0],
            v: [0.0, 1.0],
            along: [None, None],
            rec: None,
            trim: None,
        }
    }
}

/// A block over y 1 to 5, its under side on `under`, whose edges along x are the net's own where
/// `bent` and else, like the rest, lines; each edge with the record `rec`.
fn lump(under: &NurbsSurface<3>, bent: bool, rec: Option<f64>) -> Brep {
    let own = |v| bent.then(|| Curve::Nurbs(Arc::new(under.iso(ParamAxis::V, v).unwrap())));
    standing(&Lump {
        along: [own(0.0), own(1.0)],
        rec,
        ..Lump::on(under)
    })
}

fn standing(l: &Lump) -> Brep {
    let ([y0, y1], [v0, v1]) = (l.y, l.v);
    let corners: Vec<Point3> = [l.z, 2.0]
        .iter()
        .flat_map(|&z| [[3.0, y0], [7.0, y0], [7.0, y1], [3.0, y1]].map(|[x, y]| (x, y, z)))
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
    let accuracy = l.rec.map(|mm| {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    });
    let edges = ends
        .iter()
        .enumerate()
        .map(|(k, &[a, b])| {
            let own = match k {
                0 => l.along[0].clone(),
                2 => l.along[1].clone(),
                _ => None,
            };
            let line = || Curve::Line(Line::new(corners[a], corners[b] - corners[a]).unwrap());
            let curve = own.unwrap_or_else(line);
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
                let pcurve = matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_)).then(
                    || match edge {
                        0 if l.trim.is_some() => l.trim.clone().unwrap(),
                        0 => uv([0.0, v0], [1.0, 0.0]),
                        1 => uv([1.0, v0], [0.0, v1 - v0]),
                        2 => uv([0.0, v1], [1.0, 0.0]),
                        _ => uv([0.0, v0], [0.0, v1 - v0]),
                    },
                );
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
        on(l.under.clone(), [(0, f), (1, f), (2, r), (3, r)]),
        on(flat(4, 5, 6), [(4, f), (5, f), (6, r), (7, r)]),
        on(flat(0, 1, 5), [(0, f), (9, f), (4, r), (8, r)]),
        on(flat(1, 2, 6), [(1, f), (10, f), (5, r), (9, r)]),
        on(flat(3, 2, 6), [(2, f), (10, f), (6, r), (11, r)]),
        on(flat(0, 3, 7), [(3, f), (11, f), (7, r), (8, r)]),
    ];
    let inside = Point3::new(5.0, 0.5 * (y0 + y1), 1.5);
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
    let reach = c.reach_of(f, f.uv_box(), &mut Budget::unlimited(), &Stop::new());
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

/// After t2's net of 1324M: straight between its points, closed along y with period 1 from `h`, and
/// flat at 33 / 64 but for a row on its far side and one point, at x = 5 and two steps before the
/// cut, `low`.
fn closed_net(h: f64, step: f64, low: f64) -> NurbsSurface<3> {
    let at = |steps: f64| 1.0 - steps * step;
    let rows = [
        (0.0, 1.0),
        (0.25, 1.25),
        (0.5, 3.0),
        (0.75, 0.75),
        (at(3.0), at(3.0)),
        (at(2.0), at(2.0)),
        (at(1.0), at(1.0)),
        (1.0, 1.0),
    ];
    let knots = |at: Vec<f64>| {
        let (first, last) = (at[0], at[at.len() - 1]);
        KnotVector::new(1, [vec![first], at, vec![last]].concat()).unwrap()
    };
    let points = [3.0, 5.0, 7.0]
        .iter()
        .flat_map(|&x| {
            rows.iter().map(move |&(v, y)| {
                let z = match (v, x) {
                    (0.5, _) => 3.0,
                    (_, 5.0) if v == at(2.0) => low,
                    _ => 33.0 / 64.0,
                };
                [x, y, z]
            })
        })
        .collect();
    NurbsSurface::new(
        knots(vec![0.0, 0.5, 1.0]),
        knots(rows.iter().map(|(v, _)| h + v).collect()),
        Net::new(3, rows.len(), points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::V)
    .unwrap()
}

/// Row PF9562 (t2 1324M): a face that runs past the cut of its closed net, where one point hangs
/// into what the region passes over. The face's own box, and so every node's over it, is cut back by
/// up to four roundings there ([`scx_num::domain::cut_rounding`]), so far out it does not hold the
/// point of a strip of three.
#[test]
fn a_face_past_the_cut_of_its_net_is_read_whatever_its_box_says() {
    let (part, far) = (part(), 17_179_869_184.0_f64);
    let steps = [0.0, far, -far].map(|h| [(h, 1.0 / 256.0), (h, f64::EPSILON * far)]);
    for (h, step) in steps.concat() {
        let strip = 3.0 * step;
        for (low, clear) in [(33.0 / 64.0, true), (29.0 / 64.0, false)] {
            let body = standing(&Lump {
                y: [1.0 - strip, 1.125],
                v: [h - strip, h + 0.125],
                ..Lump::on(&closed_net(h, step, low))
            });
            assert_eq!(free(&both(&part, &body)), clear, "{h} {step} {low}");
        }
    }
}

/// What a face past an open end of its net does there no span holds, and its box is cut to the end:
/// the region stays on its supports, though all that can be read is clear.
#[test]
fn a_face_past_an_open_end_of_its_net_is_not_cleared_by_its_box() {
    let (part, under) = (part(), net(1.0, 0.0, None));
    for (past, clear) in [(0.0, true), (f64::EPSILON * 4096.0, false)] {
        let body = standing(&Lump {
            y: [1.0 - 4.0 * past, 5.0],
            v: [-past, 1.0],
            ..Lump::on(&under)
        });
        assert_eq!(free(&both(&part, &body)), clear, "{past}");
    }
}

/// An edge of a thousand spans is read and charged span by span: the walk can end within it, and
/// one point of it that hangs too low is seen.
#[test]
fn a_long_spline_edge_is_charged_by_its_spans() {
    let part = part();
    // clear by its edges, not by its box, which the zone widens
    let (zone, tol) = (part.resolution().zone(), part.resolution().approx());
    let z = OVER + zone.mm() + 0.2 * tol.mm();
    let under = net(z, 0.0, None);
    let with = |spans: u32, dip: f64| {
        let at = |k: u32| f64::from(k) / f64::from(spans);
        let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
        let points = (0..=spans)
            .map(|k| {
                [
                    3.0 + 4.0 * at(k),
                    1.0,
                    if 2 * k == spans { z - dip } else { z },
                ]
            })
            .collect();
        let knots = KnotVector::new(1, knots).unwrap();
        let curve = NurbsCurve::new(knots, points, None).unwrap();
        standing(&Lump {
            along: [Some(Curve::Nurbs(Arc::new(curve))), None],
            ..Lump::on(&under)
        })
    };
    let walk = |body: &Brep, budget: &mut Budget| {
        let (r, cuts) = round(&part);
        let c = Clear::of(&r, &cuts).unwrap();
        c.holds_nothing(body, budget, &Stop::new())
    };
    let spent = |body: &Brep| {
        let mut budget = Budget::unlimited();
        assert_eq!(walk(body, &mut budget), Ok(true));
        budget.used()
    };
    let (one, long) = (with(1, 0.0), with(1000, 0.0));
    let (few, many) = (spent(&one), spent(&long));
    assert_eq!(many - few, 999);
    for limit in [few, few + 500, many - 1] {
        let halted = walk(&long, &mut Budget::new(limit));
        assert!(
            matches!(halted, Err(CreaseError::Exhausted(_))),
            "{limit}: {halted:?}"
        );
    }
    assert!(front_is_outside(&long));
    assert!(!front_is_outside(&with(1000, 0.5 * tol.mm())));
}

/// The straight pcurve of a lump's first edge as a rational spline of `spans` spans.
fn long_trim(spans: u32) -> Curve2 {
    let at = |k: u32| f64::from(k) / f64::from(spans);
    let knots = [vec![0.0], (0..=spans).map(at).collect(), vec![1.0]].concat();
    let points: Vec<_> = (0..=spans).map(|k| [at(k), 0.0]).collect();
    let weights = vec![1.0; points.len()];
    let knots = KnotVector::new(1, knots).unwrap();
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

/// Row PF9562 (t2 1337D): whether a face goes past its box is read off its pcurves, and that work is
/// charged and can be stopped, also for a face far clear of the chamfer: on a surface kept as its
/// definition and on a net, the same edges in space with a trim of 1 span and of 65,536.
#[test]
fn a_long_pcurve_is_charged_by_what_is_read_of_it() {
    const SPANS: u32 = 65_536;
    let (part, z) = (part(), 1.0);
    let extrusion = scx_surface::Extrusion::new(
        &Curve::Line(Line::new(Point3::new(3.0, 1.0, z), Vec3::new(4.0, 0.0, 0.0)).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        Vec3::new(0.0, 4.0, 0.0),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    let kept = scx_surface::Procedural::new(extrusion).unwrap();
    let on = net(z, 0.0, None);
    let (r, cuts) = round(&part);
    let clear = Clear::of(&r, &cuts).unwrap();
    for under in [Surface::Procedural(Arc::new(kept)), Lump::on(&on).under] {
        let [short, long] = [1, SPANS].map(|spans| {
            standing(&Lump {
                under: under.clone(),
                trim: Some(long_trim(spans)),
                ..Lump::on(&on)
            })
        });
        let spent = |body: &Brep| {
            let _ = body.face_tree();
            let mut budget = Budget::unlimited();
            assert_eq!(
                clear.holds_nothing(body, &mut budget, &Stop::new()),
                Ok(true)
            );
            budget.used()
        };
        let (few, many) = (spent(&short), spent(&long));
        // its weights and its points, for each of the four sides: the face fills its domain, and every
        // side of its loops' enclosure passes that by a rounding
        assert_eq!(many - few, 8 * u64::from(SPANS - 1));
        for limit in [few, few + 1000, many - 1] {
            let halted = clear.holds_nothing(&long, &mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(halted, Err(CreaseError::Exhausted(_))),
                "{limit}: {halted:?}"
            );
        }
        // stopped on the way, it ends within some hundreds more
        let face = long.faces().find(|f| f.surface() == &under).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut told = 0;
        let halted = face.uv_reach_by(|n| {
            told += n;
            if told > 1000 {
                stop.set();
            }
            steps(n, &mut budget, &stop)
        });
        assert_eq!(halted, Err(CreaseError::Stopped));
        assert!(told < 2000 && budget.used() <= 1000, "{told}");
    }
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
