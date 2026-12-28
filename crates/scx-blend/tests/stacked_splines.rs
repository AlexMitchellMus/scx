// Written for solidcorex. Apache-2.0.
//! PF9615: the rounds between spline shelves and the spline column they stand out of, one level
//! or two. The shelves are 10 apart, so rounds of 5 on both sides of a gap touch.
//!
//! What one round adds is the integral over the shelf outside the column of `r - sqrt(2 r d - d^2)`,
//! `d` the distance to the column's wall, worked out apart from the kernel (in `s` along the wall and
//! `d` out of it, `(1 + k d) ds dd`, clipped by the shelf's outline).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, Located, Locus};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` with a context of its own under `proofs`.
fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

type Cubic = [Point2; 4];

/// The column's outline and the shelf's, each a closed cubic spline through its points.
const COLUMN: [[f64; 2]; 4] = [[0.0, 21.0], [-14.0, 9.0], [-5.0, -16.0], [19.0, -4.0]];
const SHELF: [[f64; 2]; 5] = [
    [11.0, 18.0],
    [1.0, 15.0],
    [8.0, -2.0],
    [9.0, -8.0],
    [33.0, 3.0],
];

fn outline(points: &[[f64; 2]]) -> Vec<Cubic> {
    let mut p: Vec<Point2> = points.iter().map(|q| Point2::new(q[0], q[1])).collect();
    p.push(p[0]);
    fit_beziers(&p, Closure::Closed).unwrap()
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    a + (b - a) * t
}

/// `c` cut at `t`, and the point there with the curve's derivative.
fn cut(c: &Cubic, t: f64) -> [Cubic; 2] {
    let [a, b, d, e] = *c;
    let (ab, bd, de) = (lerp(a, b, t), lerp(b, d, t), lerp(d, e, t));
    let (abd, bde) = (lerp(ab, bd, t), lerp(bd, de, t));
    let m = lerp(abd, bde, t);
    [[a, ab, abd, m], [m, bde, de, e]]
}

fn at(c: &Cubic, t: f64) -> (Point2, scx_num::vector2d::Vec2) {
    let [l, r] = cut(c, t);
    (l[3], (r[1] - l[2]) * 3.0)
}

/// Where `a` and `b` cross, as (span, parameter) on each.
fn crossings(a: &[Cubic], b: &[Cubic]) -> Vec<[(usize, f64); 2]> {
    let mut out: Vec<[(usize, f64); 2]> = Vec::new();
    for (i, ca) in a.iter().enumerate() {
        for (j, cb) in b.iter().enumerate() {
            for k in 0..64 {
                let (mut s, mut t) = (f64::from(k % 8) / 7.0, f64::from(k / 8) / 7.0);
                for _ in 0..40 {
                    let ((p, dp), (q, dq)) = (at(ca, s), at(cb, t));
                    let (r, det) = (q - p, dp.x * dq.y - dp.y * dq.x);
                    if det == 0.0 {
                        break;
                    }
                    s += (r.x * dq.y - r.y * dq.x) / det;
                    t += (r.x * dp.y - r.y * dp.x) / det;
                    if !(-0.5..=1.5).contains(&s) || !(-0.5..=1.5).contains(&t) {
                        break;
                    }
                }
                let inside = (0.0..1.0).contains(&s) && (0.0..1.0).contains(&t);
                if inside
                    && (at(ca, s).0 - at(cb, t).0).length() < 1e-12
                    && out
                        .iter()
                        .all(|o| o[0].0 != i || o[1].0 != j || (o[0].1 - s).abs() > 1e-6)
                {
                    out.push([(i, s), (j, t)]);
                }
            }
        }
    }
    out
}

/// The outline `c` from `from` round to `to`, both (span, parameter).
fn run(c: &[Cubic], from: (usize, f64), to: (usize, f64)) -> Vec<Cubic> {
    if from.0 == to.0 && from.1 < to.1 {
        let head = cut(&c[from.0], to.1)[0];
        return vec![cut(&head, from.1 / to.1)[1]];
    }
    let mut out = vec![cut(&c[from.0], from.1)[1]];
    let mut i = (from.0 + 1) % c.len();
    while i != to.0 {
        out.push(c[i]);
        i = (i + 1) % c.len();
    }
    out.push(cut(&c[to.0], to.1)[0]);
    out
}

fn back(c: &[Cubic]) -> Vec<Cubic> {
    c.iter().rev().map(|&[a, b, d, e]| [e, d, b, a]).collect()
}

/// The prism of the loop of `runs`, each run's pieces one wall, between two heights over `foot`.
fn prism(runs: &[Vec<Cubic>], foot: f64, z: [f64; 2]) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, foot),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let whole = runs.len() == 1;
    let segs = runs
        .iter()
        .flatten()
        .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
        .collect();
    let joins = runs
        .iter()
        .flat_map(|r| (0..r.len()).map(move |i| whole || i > 0))
        .collect();
    with_cx(Proofs::Prove, |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude_arcs_joined(&region, &[joins], &frame, Span::new(mm(z[0]), mm(z[1])), cx)
            .unwrap()
            .body
    })
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        boolean(a, b, BooleanOp::Union, cx).unwrap().body
    })
}

/// How a level's prisms are drawn: each outline whole, or the parts the crossing outlines cut.
#[derive(Clone, Copy, PartialEq)]
enum Drawn {
    Whole,
    /// The column's wall whole, the shelf the part of its outline outside the column.
    Parts,
}

fn level(drawn: Drawn, z: f64) -> Brep {
    let (a, b) = (outline(&COLUMN), outline(&SHELF));
    let area = |c: &[Cubic]| {
        c.iter()
            .map(|c| (c[0].x * c[3].y - c[0].y * c[3].x) / 2.0)
            .sum::<f64>()
    };
    let a = if area(&a) < 0.0 { back(&a) } else { a };
    let b = if area(&b) < 0.0 { back(&b) } else { b };
    let (tall, low) = ([0.0, 20.0], [5.0, 15.0]);
    if drawn == Drawn::Whole {
        return union(&prism(&[a], z, tall), &prism(&[b], z, low));
    }
    let x = crossings(&a, &b);
    assert_eq!(x.len(), 2, "{x:?}");
    // the shelf enters the column where its outline turns to the inside of the column's
    let [p, q] = [x[0], x[1]];
    let turn = |[s, t]: [(usize, f64); 2]| {
        let (da, db) = (at(&a[s.0], s.1).1, at(&b[t.0], t.1).1);
        da.x * db.y - da.y * db.x
    };
    let (enter, leave) = if turn(p) > 0.0 { (p, q) } else { (q, p) };
    // the column's outline inside the shelf's runs from where the shelf leaves it to
    // where it enters
    let b_out = run(&b, leave[1], enter[1]);
    let a_in = run(&a, leave[0], enter[0]);
    let a_out = run(&a, enter[0], leave[0]);
    let mut whole = [a_out, a_in.clone()].concat();
    // the wall's seam at the outline's first point, not at a crossing
    let first = whole.iter().position(|c| c[0] == a[0][0]).unwrap();
    whole.rotate_left(first);
    let column = prism(&[whole], z, tall);
    union(&column, &prism(&[b_out, back(&a_in)], z, low))
}

fn stacked(drawn: Drawn, levels: usize) -> Brep {
    let mut out = level(drawn, 0.0);
    for i in 1..levels {
        out = union(&out, &level(drawn, 20.0 * i as f64));
    }
    out
}

/// The edge between a shelf's flat at height `z` and the column's wall.
fn inner_edge(b: &Brep, z: f64) -> EdgeId {
    let p = Point3::new(18.655405, 4.620141, z);
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=400)
                    .map(|i| {
                        let t = interval.min() + f64::from(i) / 400.0 * interval.length();
                        (curve.point(t) - p).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(b: &Brep, at: &[f64], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|&z| inner_edge(b, z)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx).map(|m| m.done.body)
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What a round of 4 and of 5 along one edge adds, integrated apart from the kernel (file docs).
const ONE_OF_4: f64 = 107.445_982;
const ONE_OF_5: f64 = 166.485_677;

/// The faces of `b` rounded `r` at `at`, its volume held to `more` past `b`'s, and the body clean.
/// The tolerance: every round's face within the zone (5e-6) of the ball's over at most 32 x 8, and
/// the integral's own 1e-6.
fn builds(b: &Brep, at: &[f64], r: f64, more: f64, proofs: Proofs) -> usize {
    let out = rounded(b, at, r, proofs).unwrap();
    let (got, tol) = (
        vol(&out) - vol(b),
        at.len() as f64 * (5e-6 * 32.0 * 8.0 + 1e-6),
    );
    assert!((got - more).abs() < tol, "{proofs:?}: {got} for {more}");
    let found = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert!(found.is_clean(), "{proofs:?}: {found:?}");
    out.faces().count()
}

/// The column's wall is carried on far past the shelf; the bound stated for that is of the part the
/// round uses, not of the whole net (it was past the kernel's accuracy: `blend_unbounded`).
#[test]
fn a_shelfs_edge_on_a_spline_column_is_rounded() {
    let b = stacked(Drawn::Parts, 1);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        // the column's wall and two ends, the shelf's wall and two flats, the round
        assert_eq!(builds(&b, &[5.0], 4.0, ONE_OF_4, proofs), 7, "{proofs:?}");
    }
}

/// The two rounds of a shelf reach the column's two rims: the rail and the rim are in two loops of
/// the wall, which become one (`blend_strip` before).
#[test]
fn rounds_that_reach_the_columns_rims_part_its_wall() {
    let b = stacked(Drawn::Whole, 1);
    builds(&b, &[5.0, 15.0], 5.0, 2.0 * ONE_OF_5, Proofs::Sample);
}

/// The rounds of 5 above and below the gap between two shelves touch along the smooth line between
/// the two levels, where the rail runs onto the closed wall's end (`trace_undecided` before).
fn rounds_that_touch(proofs: Proofs) {
    let b = stacked(Drawn::Parts, 2);
    builds(&b, &[15.0, 25.0], 5.0, 2.0 * ONE_OF_5, proofs);
}

#[test]
fn rounds_of_stacked_shelves_touch_between_the_levels() {
    rounds_that_touch(Proofs::Sample);
}

#[test]
fn rounds_of_stacked_shelves_touch_between_the_levels_in_prove() {
    rounds_that_touch(Proofs::Prove);
}

/// Rounds of the shelves' rims where the inner rounds touch (row `PF10807`): each shelf's side
/// narrows to nothing halfway up the gap, at a point at either end of the line they touch along.
///
/// What a rim's round takes is the ball's volume swept along the rim and the inner round's edge and
/// cut by the column's wall where the shelf's side is too narrow for it, integrated apart from the
/// kernel for the parts either side of `y = 0`, to 2e-4.
mod rims {
    use super::*;
    use scx_boolean::BooleanOp::Intersect;
    use scx_brep::{Changes, FaceId};

    /// The size, and what one rim takes over `y > 0` and under it, the inner rounds 5.
    const TAKEN: [(f64, [f64; 2]); 4] = [
        (0.5, [1.652_441, 0.727_970]),
        (1.0, [6.527_305, 2.837_808]),
        (2.0, [25.466_763, 10.793_949]),
        (3.0, [55.900_286, 23.134_181]),
    ];
    const TWO: [f64; 2] = TAKEN[2].1;
    /// And of 2 where the inner rounds are 4.9 and stay 0.2 apart.
    const APART: [f64; 2] = [25.543_209, 10.864_051];
    /// For one part of one rim: its faces within the zone (5e-6) of the ball's over at most
    /// 32 x 8, and the integral's own error.
    const ONE: f64 = 5e-6 * 32.0 * 8.0 + 2e-4;

    /// Two levels, the inner edges at the gap rounded; the half over `y = 0` where `half`.
    fn body(inner: f64, half: bool) -> Brep {
        let b = stacked(Drawn::Parts, 2);
        let b = rounded(&b, &[15.0, 25.0], inner, Proofs::Sample).unwrap();
        if !half {
            return b;
        }
        with_cx(Proofs::Sample, |cx| {
            let corner = Frame::new(
                Point3::new(-50.0, 0.0, -10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let over = scx_make::block(&corner, [100.0, 60.0, 60.0].map(mm), cx).unwrap();
            boolean(&b, &over.body, Intersect, cx).unwrap().body
        })
    }

    fn nearest(b: &Brep, p: Point3) -> EdgeId {
        let far = |e: scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4000)
                .map(|i| {
                    let t = interval.min() + f64::from(i) / 4000.0 * interval.length();
                    (curve.point(t) - p).length()
                })
                .fold(f64::INFINITY, f64::min),
            EdgeShape::Collapsed => f64::INFINITY,
        };
        b.edges()
            .map(|e| (far(e), e.id()))
            .min_by(|x, y| x.0.total_cmp(&y.0))
            .unwrap()
            .1
    }

    /// A shelf's rim at the gap: its edge on the flat, and the inner round's on its side, found
    /// 0.1 off the column's wall.
    fn rim(b: &Brep, inner: f64, low: bool) -> Vec<EdgeId> {
        let up = |d: f64| if low { 15.0 + d } else { 25.0 - d };
        let rise = inner - (0.2 * inner - 0.01).sqrt();
        let mut out: Vec<EdgeId> = [
            Point3::new(33.0, 3.0, up(0.0)),
            Point3::new(9.059_579, 17.946_055, up(rise)),
            Point3::new(15.898_909, -9.739_675, up(rise)),
        ]
        .into_iter()
        // the half has no second end
        .filter(|p| p.y > 0.0 || b.bounding_box().unwrap().min().y < -1.0)
        .map(|p| nearest(b, p))
        .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    fn both(b: &Brep, inner: f64) -> Vec<EdgeId> {
        [rim(b, inner, true), rim(b, inner, false)].concat()
    }

    fn blended(
        b: &Brep,
        asks: &[(&[EdgeId], f64)],
        proofs: Proofs,
    ) -> Result<(Brep, Changes), InsertError> {
        let asks: Vec<BlendAsk> = asks
            .iter()
            .map(|(edges, r)| BlendAsk {
                edges: edges.to_vec(),
                size: Size::Radius(mm(*r)),
                section: Section::Circle,
            })
            .collect();
        with_cx(proofs, |cx| {
            blend_with(b, &asks, &BlendOptions::default(), cx)
                .map(|m| (m.done.body, m.done.changes))
        })
    }

    /// `b` with `edges` rounded `r`, clean under the full check, `taken` less, `parts` parts of
    /// rims rounded.
    fn takes(b: &Brep, edges: &[EdgeId], r: f64, taken: f64, parts: f64, proofs: Proofs) -> Brep {
        let (out, _) = blended(b, &[(edges, r)], proofs).unwrap();
        let got = vol(b) - vol(&out);
        assert!(
            (got - taken).abs() < parts * ONE,
            "{r} {proofs:?}: {got} for {taken}"
        );
        clean(&out, proofs);
        out
    }

    /// Under `Prove` a pair the check cannot decide is let by here: the part has such pairs before
    /// its rims are rounded, beside the wall and the inner rounds that run out of it.
    fn clean(b: &Brep, proofs: Proofs) {
        let found = with_cx(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(
            found.list.is_empty() && (proofs == Proofs::Prove || found.is_clean()),
            "{proofs:?}: {found:?}"
        );
    }

    fn counts(b: &Brep) -> [usize; 3] {
        [b.faces().count(), b.edges().count(), b.vertices().count()]
    }

    #[test]
    fn rims_round_past_the_point_the_side_narrows_to() {
        let b = body(5.0, true);
        let edges = both(&b, 5.0);
        for (r, [up, _]) in TAKEN {
            takes(&b, &edges, r, 2.0 * up, 2.0, Proofs::Sample);
        }
    }

    #[test]
    fn rims_round_past_the_point_the_side_narrows_to_in_prove() {
        let b = body(5.0, true);
        let out = takes(&b, &both(&b, 5.0), 2.0, 2.0 * TWO[0], 2.0, Proofs::Prove);
        let undecided = |b: &Brep| {
            with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full))
                .unwrap()
                .undecided
                .len()
        };
        assert!(undecided(&out) <= undecided(&b));
    }

    /// The whole rims, the line the inner rounds touch along ending in such a point at both ends.
    #[test]
    fn whole_rims_round_past_both_points() {
        let b = body(5.0, false);
        takes(
            &b,
            &both(&b, 5.0),
            2.0,
            2.0 * (TWO[0] + TWO[1]),
            4.0,
            Proofs::Sample,
        );
    }

    /// One shelf's rim alone, either's.
    #[test]
    fn one_shelfs_rim_alone_is_rounded() {
        for half in [true, false] {
            let b = body(5.0, half);
            let (taken, parts) = if half {
                (TWO[0], 1.0)
            } else {
                (TWO[0] + TWO[1], 2.0)
            };
            let [low, high] = [true, false]
                .map(|low| takes(&b, &rim(&b, 5.0, low), 2.0, taken, parts, Proofs::Sample));
            assert_eq!(counts(&low), counts(&high));
        }
    }

    /// Two sizes, one a shelf: each takes what it takes alone.
    #[test]
    fn the_shelves_take_rounds_of_two_sizes() {
        let b = body(5.0, true);
        let (low, high) = (rim(&b, 5.0, true), rim(&b, 5.0, false));
        let (out, _) = blended(&b, &[(&low, 1.0), (&high, 2.0)], Proofs::Sample).unwrap();
        let (got, want) = (vol(&b) - vol(&out), TAKEN[1].1[0] + TWO[0]);
        assert!((got - want).abs() < 2.0 * ONE, "{got} for {want}");
        clean(&out, Proofs::Sample);
    }

    #[test]
    fn the_order_of_the_picks_does_not_matter() {
        let b = body(5.0, true);
        let mut edges = both(&b, 5.0);
        let one = blended(&b, &[(&edges, 2.0)], Proofs::Sample).unwrap().0;
        edges.reverse();
        let two = blended(&b, &[(&edges, 2.0)], Proofs::Sample).unwrap().0;
        assert_eq!(counts(&one), counts(&two));
        assert!((vol(&one) - vol(&two)).abs() < 1e-9);
    }

    /// From rounds that stay apart to rounds that touch without a jump: a tenth less of the inner
    /// radius moves what a rim takes by 0.077, so a thousandth moves it by no more than 0.001.
    #[test]
    fn rounds_that_all_but_touch_run_into_those_that_do() {
        let taken = |inner: f64| {
            let b = body(inner, true);
            let (out, _) = blended(&b, &[(&both(&b, inner), 2.0)], Proofs::Sample)
                .unwrap_or_else(|e| panic!("{inner}: {e:?}"));
            clean(&out, Proofs::Sample);
            vol(&b) - vol(&out)
        };
        assert!((taken(4.9) - 2.0 * APART[0]).abs() < 2.0 * ONE);
        for short in [1e-3, 1e-4] {
            let got = taken(5.0 - short);
            assert!(
                (got - 2.0 * TWO[0]).abs() < 2.0 * (ONE + 1e-3),
                "{short}: {got}"
            );
        }
    }

    /// The line the inner rounds touch along goes on, shorter, as the one edge between them, and
    /// a vertex between the column's two levels stays at its end.
    #[test]
    fn the_line_the_rounds_touch_along_keeps_its_name() {
        let b = body(5.0, true);
        let on = Point3::new(18.655_405, 4.620_141, 20.0);
        let line = nearest(&b, on);
        let faces = |b: &Brep, e: EdgeId| -> Vec<FaceId> {
            let mut on: Vec<_> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
            on.sort_unstable();
            on
        };
        let narrow = |b: &Brep| {
            b.vertices()
                .find(|v| v.edges().count() == 6)
                .map(scx_brep::Vertex::id)
        };
        let (out, changes) = blended(&b, &[(&both(&b, 5.0), 2.0)], Proofs::Sample).unwrap();
        assert_eq!(nearest(&out, on), line);
        assert!(changes.edges.kept(line).contains(&line));
        assert_eq!(faces(&out, line), faces(&b, line));
        // the end is on the wall alone, between its two faces' edge and the piece the line left
        let at = b.vertex(narrow(&b).unwrap()).unwrap();
        let mut left = (changes.vertices.kept(at.id()).into_iter())
            .filter_map(|v| out.vertex(v))
            .filter(|v| v.point() == at.point());
        assert_eq!(left.next().unwrap().edges().count(), 2);
        assert!(left.next().is_none());
        // the bands and the wall meet in one such point again, where the line now ends
        assert!(narrow(&out).is_some_and(|v| out.vertex(v).unwrap().point() != at.point()));
    }

    /// Turned, moved, a little and far, and picked the other way about, the part takes the same rounds.
    #[test]
    fn a_turned_part_takes_the_same_rounds() {
        let b = body(5.0, false);
        let mut edges = both(&b, 5.0);
        let plain = blended(&b, &[(&edges, 2.0)], Proofs::Sample).unwrap().0;
        edges.reverse();
        let doc = Document::default();
        let axis = Vec3::new(0.3, -0.5, 0.8);
        let turn = Affine::rotation(Point3::new(3.0, 1.0, -7.0), axis, 2.5).unwrap();
        for to in [
            Vec3::new(410.0, -270.0, 95.0),
            Vec3::new(5e3, -3.5e3, 1.5e3),
        ] {
            let mut d = b.edit();
            d.transform(&turn, &doc).unwrap();
            d.transform(&Affine::translation(to), &doc).unwrap();
            let moved = d.finish(&doc).unwrap().0;
            let taken = 2.0 * (TWO[0] + TWO[1]);
            let out = takes(&moved, &edges, 2.0, taken, 4.0, Proofs::Sample);
            assert_eq!(counts(&out), counts(&plain));
        }
    }

    /// The surfaces kept as they are, none made a simpler kind.
    #[test]
    fn rims_round_with_geometry_promotion_off() {
        let b = body(5.0, true);
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: both(&b, 5.0),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let out = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body;
        let got = vol(&b) - vol(&out);
        assert!((got - 2.0 * TWO[0]).abs() < 2.0 * ONE, "{got}");
        clean(&out, Proofs::Sample);
    }

    /// A stop and a spent budget are passed on as such, and a refusal names nothing the part
    /// does not have.
    #[test]
    fn what_is_refused_is_said_of_the_part_as_given() {
        let b = body(5.0, true);
        let edges = both(&b, 5.0);
        let run = |r: f64, limit: Option<u64>, stopped: bool| {
            let doc = Document::default();
            let mut settings = Settings::new().with_proofs(Proofs::Sample);
            if let Some(l) = limit {
                settings = settings.with_budget(l);
            }
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if stopped {
                stop.set();
            }
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            blend_with(&b, &[ask], &BlendOptions::default(), &mut cx).map(|m| m.done.report.work)
        };
        assert!(matches!(run(2.0, None, true), Err(InsertError::Stopped)));
        let work = run(2.0, None, false).unwrap();
        for part in [1000, 10, 2] {
            let got = run(2.0, Some(work / part), false);
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "1/{part}: {got:?}"
            );
        }
        let refused = run(30.0, None, false).unwrap_err();
        for l in refused.loci() {
            let has = match l {
                Locus::Entity(Entity::Edge(e)) => b.edge(e).is_some(),
                Locus::Entity(Entity::Vertex(v)) => b.vertex(v).is_some(),
                Locus::Entity(Entity::Face(f)) => b.face(f).is_some(),
                _ => true,
            };
            assert!(has, "{refused:?}");
        }
    }

    /// A round column, radius 20, whose levels are rounded each up to the column's end and then
    /// joined, a strip of `gap` between the rounds: its wall is one face, so five edges meet where
    /// a shelf's side narrows to nothing. The rounds are of 4 and of 6 (equal ones are one torus,
    /// with no line between them). The shelves' sides are planes, 16 apart at height 10 and
    /// `lean` a side further with every 1 up, the upper level's moved up with it by `gap`. With
    /// it the rims' edges: on the flat, and the inner round's on the shelf's side 1 off the wall.
    fn round_column(lean: f64, gap: f64) -> (Brep, Vec<EdgeId>) {
        let half = |z: f64| 8.0 + lean * (z - 10.0);
        let level = |from: f64, to: f64, shelf: f64, at: f64, r: f64, up: f64| {
            let b = with_cx(Proofs::Prove, |cx| {
                let frame = |z: Vec3, o: f64| {
                    Frame::new(Point3::new(0.0, 0.0, o), z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
                };
                let foot = frame(Vec3::new(0.0, 0.0, 1.0), from);
                let column = scx_make::cylinder(&foot, mm(20.0), mm(to - from), cx);
                // drawn in x and -z, pulled along y
                let q = [
                    Point2::new(-half(shelf + 10.0), -shelf - 10.0),
                    Point2::new(half(shelf + 10.0), -shelf - 10.0),
                    Point2::new(half(shelf), -shelf),
                    Point2::new(-half(shelf), -shelf),
                ];
                let sides = (0..4)
                    .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                    .collect();
                let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
                let shelf = scx_make::extrude_arcs_joined(
                    &region,
                    &[vec![false; 4]],
                    &frame(Vec3::new(0.0, 1.0, 0.0), up),
                    Span::new(mm(-40.0), mm(0.0)),
                    cx,
                );
                union(&column.unwrap().body, &shelf.unwrap().body)
            });
            let inner = nearest(&b, Point3::new(0.0, -20.0, at + up));
            blended(&b, &[(&[inner], r)], Proofs::Sample).unwrap().0
        };
        let b = union(
            &level(0.0, 19.0, 5.0, 15.0, 4.0, 0.0),
            &level(19.0, 40.0 + gap, 25.0, 25.0, 6.0, gap),
        );
        let rise = |r: f64| r - (2.0 * r - 1.0).sqrt();
        let mut edges = Vec::new();
        for (y, z, up) in [
            (Some(-30.0), 15.0, 0.0),
            (None, 15.0 + rise(4.0), 0.0),
            (None, 25.0 - rise(6.0), gap),
            (Some(-30.0), 25.0, gap),
        ] {
            let x = half(z);
            let y = y.unwrap_or_else(|| -(21.0 * 21.0 - x * x).sqrt());
            for x in [-x, x] {
                edges.push(nearest(&b, Point3::new(x, y, z + up)));
            }
        }
        (b, edges)
    }

    fn narrow(b: &Brep) -> usize {
        b.vertices().filter(|v| v.edges().count() == 5).count()
    }

    /// What a rim takes on one side is the same integral on these outlines, to 2e-5.
    #[test]
    fn rims_on_a_wall_of_one_face_are_rounded() {
        // a size, and what it takes beside the round of 4 and of 6
        const SIDE: [(f64, [f64; 2]); 2] = [
            (1.0, [4.483_297, 4.439_331]),
            (2.0, [17.908_433, 17.767_841]),
        ];
        let (b, edges) = round_column(0.0, 0.0);
        assert_eq!(narrow(&b), 2);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (r, [four, six]) in SIDE {
                takes(&b, &edges, r, 2.0 * (four + six), 4.0, proofs);
            }
        }
    }

    /// The shelves' sides leaning: the rims take what they take with the levels a little apart,
    /// where nothing touches.
    #[test]
    fn rims_of_leaning_sides_are_rounded() {
        for lean in [0.02, -0.05] {
            let (apart, edges) = round_column(lean, 0.05);
            assert_eq!(narrow(&apart), 0);
            let out = blended(&apart, &[(&edges, 2.0)], Proofs::Sample).unwrap().0;
            let taken = vol(&apart) - vol(&out);
            let (b, edges) = round_column(lean, 0.0);
            assert_eq!(narrow(&b), 2);
            takes(&b, &edges, 2.0, taken, 4.0, Proofs::Sample);
        }
    }

    /// `edges` rounded 2 under `limit`: the body and the work its report says, what the scratch was
    /// charged, and what it was told no report has.
    fn costed(
        b: &Brep,
        edges: &[EdgeId],
        limit: u64,
    ) -> (Result<(Brep, u64), InsertError>, [u64; 2]) {
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
            .map(|m| (m.done.body, m.done.report.work));
        (made, [scratch.charged(), scratch.unreported()])
    }

    /// Two columns side by side, a touch line on each: both are opened before the one blend and sewn
    /// after it, and each takes what it takes alone. The report says what the scratch was charged, with
    /// one line and with two, and no grant short of it is passed.
    #[test]
    fn two_lines_are_opened_for_one_blend() {
        let (one, edges) = round_column(0.0, 0.0);
        let doc = Document::default();
        let by = Vec3::new(100.0, 0.0, 0.0);
        let mut d = one.edit();
        d.transform(&Affine::translation(by), &doc).unwrap();
        let two = union(&one, &d.finish(&doc).unwrap().0);
        let on = |e: EdgeId| {
            let edge = one.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("an edge with a curve")
            };
            curve.point(interval.mid())
        };
        let both: Vec<EdgeId> = [Vec3::new(0.0, 0.0, 0.0), by]
            .into_iter()
            .flat_map(|v| edges.iter().map(move |&e| on(e) + v))
            .map(|p| nearest(&two, p))
            .collect();
        for (b, edges, lines) in [(&one, &edges, 1.0), (&two, &both, 2.0)] {
            let (made, [charged, _]) = costed(b, edges, u64::MAX);
            let (out, work) = made.unwrap();
            assert_eq!(work, charged, "{lines} lines");
            let got = vol(b) - vol(&out);
            let taken = lines * 2.0 * (17.908_433 + 17.767_841);
            assert!((got - taken).abs() < lines * 4.0 * ONE, "{got} for {taken}");
            clean(&out, Proofs::Sample);
            // a step of the blend may do without what it cannot pay for: never past the grant
            let (made, _) = costed(b, edges, work - 1);
            assert!(match made {
                Ok((_, spent)) => spent < work,
                Err(e) => matches!(e, InsertError::Exhausted(_)),
            });
            for limit in [work / 2, 100] {
                let (made, [charged, unreported]) = costed(b, edges, limit);
                assert!(
                    matches!(made, Err(InsertError::Exhausted(_))) && charged + unreported > 0,
                    "{limit} of {work}: {:?}",
                    made.map(|m| m.1)
                );
            }
        }
    }

    /// Two shelves' rims of all but one size: where the line between the two rounds' ends is thinner
    /// than the resolution it goes, and the body is that of one size; past it an edge stays there.
    /// Either way the rims take what they take, and no edge is thinner than the resolution.
    #[test]
    fn shelves_of_nearly_one_size_are_rounded() {
        let b = body(5.0, true);
        let (low, high) = (rim(&b, 5.0, true), rim(&b, 5.0, false));
        // a round's end moves 0.425 along the line for each mm of its size: 0.98 and 1.02 of the
        // resolution at 2.3e-5 and 2.4e-5 more
        let mut one = None;
        for (more, stays) in [
            ([0.0, 0.0], false),
            ([1e-7, 0.0], false),
            ([0.0, 2.3e-5], false),
            ([0.0, 2.4e-5], true),
            ([2.4e-5, 0.0], true),
            ([0.0, 1e-3], true),
        ] {
            let asks = [(&low[..], 2.0 + more[0]), (&high[..], 2.0 + more[1])];
            let (out, _) =
                blended(&b, &asks, Proofs::Sample).unwrap_or_else(|e| panic!("{more:?}: {e:?}"));
            let got = vol(&b) - vol(&out);
            // a mm more takes about 25 more
            let room = 2.0 * ONE + 40.0 * (more[0] + more[1]);
            assert!((got - 2.0 * TWO[0]).abs() < room, "{more:?}: {got}");
            clean(&out, Proofs::Sample);
            let thin = out
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        Some(curve.length_bracket(*interval, 1e-8).unwrap().upper)
                    }
                    EdgeShape::Collapsed => None,
                })
                .fold(f64::INFINITY, f64::min);
            assert!(thin >= 1e-5, "{more:?}: an edge {thin} long");
            let one = *one.get_or_insert_with(|| counts(&out));
            let step = usize::from(stays);
            assert_eq!(
                counts(&out),
                [one[0], one[1] + step, one[2] + step],
                "{more:?}"
            );
        }
    }

    /// The touch line's rims and, in the same request, the rim of the column's top, whose flat is a
    /// ring round a boss as wide as the round: the ring goes, the strip is sewn, and both take what
    /// they take apart.
    #[test]
    fn a_ring_elsewhere_goes_in_the_same_request() {
        use std::f64::consts::PI;
        let (b, edges) = round_column(0.0, 0.0);
        let boss = with_cx(Proofs::Prove, |cx| {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let foot = Frame::new(Point3::new(0.0, 0.0, 35.0), up, Vec3::new(1.0, 0.0, 0.0));
            scx_make::cylinder(&foot.unwrap(), mm(18.0), mm(10.0), cx)
                .unwrap()
                .body
        });
        let on = |e: EdgeId| {
            let edge = b.edge(e).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("an edge with a curve")
            };
            curve.point(interval.mid())
        };
        let at: Vec<Point3> = edges.iter().map(|&e| on(e)).collect();
        let b = union(&b, &boss);
        let edges: Vec<EdgeId> = at.iter().map(|&p| nearest(&b, p)).collect();
        assert_eq!(narrow(&b), 2);
        let top = [nearest(&b, Point3::new(0.0, 20.0, 40.0))];
        // the corner's square less its quarter disc, turned about the axis
        let ring = 2.0 * PI * 4.0 * (18.0 * (1.0 - PI / 4.0) + 2.0 / 6.0);
        let taken = 2.0 * (17.908_433 + 17.767_841) + ring;
        let mut faces = Vec::new();
        for asks in [
            [(&edges[..], 2.0), (&top[..], 2.0)],
            [(&top[..], 2.0), (&edges[..], 2.0)],
        ] {
            let (out, _) = blended(&b, &asks, Proofs::Sample).unwrap();
            let got = vol(&b) - vol(&out);
            assert!((got - taken).abs() < 5.0 * ONE, "{got} for {taken}");
            clean(&out, Proofs::Sample);
            faces.push(counts(&out));
        }
        assert_eq!(faces[0], faces[1]);
        // the ring's round alone: one face for the ring
        let (alone, _) = blended(&b, &[(&top, 2.0)], Proofs::Sample).unwrap();
        assert_eq!(counts(&alone)[0], counts(&b)[0]);
    }
}
