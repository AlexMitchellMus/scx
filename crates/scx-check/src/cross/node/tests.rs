// Written for solidcorex. Apache-2.0.
//! Sheets on a ball of 10 about the origin and a rod of 5 a rounding off touching inside it at
//! `(10, 0, 0)`: what the count of layers may be asked, and what it costs.

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve2, Line};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_ssi::analytic;
use scx_surface::{Cylinder, Sphere};

use super::*;
use crate::{Finding, Undecided, faces_cross_pairs, faces_touch_pairs};

const O: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// The ball, its poles along `pole` and the touch half way round them.
fn ball(pole: Vec3) -> Surface {
    Surface::Sphere(Sphere::new(frame(O, pole, -X), mm(10.0), Sense::Forward).unwrap())
}

/// The rod, its axis at `5 + g` and the touch half way round it.
fn rod(g: f64) -> Surface {
    let at = Point3::new(5.0 + g, 0.0, 0.0);
    Surface::Cylinder(Cylinder::new(frame(at, Z, -X), mm(5.0), Sense::Forward).unwrap())
}

struct Sheet {
    d: Draft,
    shell: scx_brep::ShellId,
}

type Run = (EdgeId, Sense);

impl Sheet {
    fn new() -> Self {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        Self { d, shell }
    }

    fn vertex(&mut self, p: Point3) -> VertexId {
        self.d.add_vertex(VertexRecord::new(p)).unwrap()
    }

    fn at(&self, v: VertexId) -> Point3 {
        self.d.vertex(v).unwrap().point()
    }

    fn edge(&mut self, curve: Curve, interval: Extent1d, ends: [VertexId; 2]) -> EdgeId {
        let shape = EdgeShape::Curve { curve, interval };
        self.d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    }

    /// The shorter arc from `a` to `b` of a circle about `o`, square to `n`.
    fn arc(&mut self, o: Point3, n: Vec3, [a, b]: [VertexId; 2]) -> Run {
        let [p, q] = [a, b].map(|v| self.at(v) - o);
        let n = if p.cross(q).dot(n) > 0.0 { n } else { -n };
        let c = Circle::new(frame(o, n, p), mm(p.length()), Sense::Forward).unwrap();
        let angle = fmath::atan2(p.cross(q).length(), p.dot(q));
        (
            self.edge(Curve::Circle(c), span(0.0, angle), [a, b]),
            Sense::Forward,
        )
    }

    /// The great circle's arc on the ball.
    fn great(&mut self, ends: [VertexId; 2]) -> Run {
        let [p, q] = ends.map(|v| self.at(v) - O);
        self.arc(O, p.cross(q), ends)
    }

    fn line(&mut self, ends: [VertexId; 2]) -> Run {
        let [p, q] = ends.map(|v| self.at(v));
        let line = Curve::Line(Line::new(p, q - p).unwrap());
        (self.edge(line, span(0.0, 1.0), ends), Sense::Forward)
    }

    fn loops(&self, on: &Surface, uses: &[Run]) -> Vec<LoopRecord> {
        let doc = Document::default();
        self.d.exact_loops(on, &[uses.to_vec()], &doc).unwrap()
    }

    fn face(&mut self, on: Surface, loops: Vec<LoopRecord>) -> FaceId {
        let shells = [self.shell, self.shell];
        self.d.add_face(FaceRecord::new(on, shells, loops)).unwrap()
    }

    fn body(self) -> Brep {
        let made = self.d.finish(&Document::default());
        made.map_err(|e| e.cause).unwrap().0
    }
}

const fn back((e, _): Run) -> Run {
    (e, Sense::Reversed)
}

fn recorded(by: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(mm(by)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: mm(by),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })
}

/// The cubic through the ends of `f` over `[0, 1]` with its slopes there.
fn cubic<const N: usize>(f: impl Fn(f64) -> [[f64; N]; 2]) -> NurbsCurve<N> {
    let [[p, dp], [q, dq]] = [f(0.0), f(1.0)];
    let step = |a: [f64; N], d: [f64; N], by: f64| std::array::from_fn(|i| a[i] + d[i] * by);
    let third = 1.0 / 3.0;
    let points = vec![p, step(p, dp, third), step(q, dq, -third), q];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

/// How far about the rod the arms run.
const ARM: f64 = 0.05;

/// The arm of the crossing of the pair that touches, from the touch up to the azimuth `ARM * way`
/// about the rod's axis.
fn arm(way: f64) -> Curve {
    let d = ARM * way;
    let place = |t: f64| {
        let (s, c) = (fmath::sin(d * t), fmath::cos(d * t));
        let (hs, hc) = (fmath::sin(0.5 * d * t), fmath::cos(0.5 * d * t));
        [
            [5.0 + 5.0 * c, 5.0 * s, 10.0 * way * hs],
            [-5.0 * s * d, 5.0 * c * d, 5.0 * way * hc * d],
        ]
    };
    Curve::Nurbs(Arc::new(cubic(place)))
}

/// The cut that comes back, with its slope: `0.0014 t` along the left arm and beside it by
/// `0.006 t (t - 0.6)^2` and a little more, on the ball.
fn pinch(t: f64) -> [[f64; 3]; 2] {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let (off, rest) = (t - 0.6, 4e-6 / 0.6);
    let (s, ds) = (1.4e-3 * t, 1.4e-3);
    let w = 6e-3 * t * off * off + rest * t;
    let dw = 6e-3 * (off * off + 2.0 * t * off) + rest;
    let (y, z) = ((w - s) * half, (w + s) * half);
    let (dy, dz) = ((dw - ds) * half, (dw + ds) * half);
    let x = (100.0 - y * y - z * z).sqrt();
    [[x, y, z], [-(y * dy + z * dz) / x, dy, dz]]
}

/// Four sheets round the touch, one layer: the ball's between the crossing's two upper arms, cut in
/// two half way between them, and the rod's below them, cut in two too. The ball's far part and the
/// rod's part past the one arm come first: they share the touch alone. With `pinched`, the cut first
/// comes back to 4e-6 from that arm, 8.4e-4 from the touch. The low rim of the rod's part that comes
/// first, 0.25 from the touch, is cut into `parts` edges.
fn sectors(pinched: bool, parts: u32) -> (Brep, [FaceId; 2]) {
    let mut s = Sheet::new();
    let touch = s.vertex(Point3::new(10.0, 0.0, 0.0));
    let arms = [1.0, -1.0].map(|way| {
        let curve = arm(way);
        let far = s.vertex(curve.point(1.0));
        (
            (s.edge(curve, span(0.0, 1.0), [touch, far]), Sense::Forward),
            far,
        )
    });
    let [(right, right_end), (left, left_end)] = arms;
    // On the ball: from the right arm round to the cut, and on to the left arm.
    let cut_end = s.vertex(O + (X * fmath::cos(0.03) + Z * fmath::sin(0.03)) * 10.0);
    let cuts = if pinched {
        let curve = Curve::Nurbs(Arc::new(cubic(pinch)));
        let past = s.vertex(curve.point(1.0));
        let first = s.edge(curve, span(0.0, 1.0), [touch, past]);
        vec![(first, Sense::Forward), s.great([past, cut_end])]
    } else {
        vec![s.great([touch, cut_end])]
    };
    let tops = [s.great([right_end, cut_end]), s.great([cut_end, left_end])];
    // On the rod: from the left arm round below the touch to the right one.
    let low = |s: &mut Sheet, v: VertexId| {
        let p = s.at(v);
        let foot = s.vertex(Point3::new(p.x, p.y, -0.25));
        (s.line([v, foot]), foot)
    };
    let (left_down, left_foot) = low(&mut s, left_end);
    let (right_down, right_foot) = low(&mut s, right_end);
    let under = s.vertex(Point3::new(10.0, 0.0, -0.25));
    let mid = s.line([touch, under]);
    let about = Point3::new(5.0, 0.0, -0.25);
    let mut low_rim = vec![left_down];
    let mut from = left_foot;
    for k in 1..=parts {
        let a = -ARM * (1.0 - f64::from(k) / f64::from(parts));
        let to = if k == parts {
            under
        } else {
            s.vertex(about + (X * fmath::cos(a) + Y * fmath::sin(a)) * 5.0)
        };
        low_rim.push(s.arc(about, Z, [from, to]));
        from = to;
    }
    let far_foot = s.arc(about, Z, [under, right_foot]);

    let mut faces = Vec::new();
    for (on, uses) in [
        (
            0,
            [right, tops[0]]
                .into_iter()
                .chain(cuts.iter().rev().map(|&c| back(c)))
                .collect(),
        ),
        (1, [&[left], &low_rim[..], &[back(mid)]].concat()),
        (0, [&cuts[..], &[tops[1], back(left)]].concat()),
        (1, vec![mid, far_foot, back(right_down), back(right)]),
    ] {
        let surface = if on == 0 { ball(Z) } else { rod(OFF) };
        let out = uses
            .iter()
            .map(|&run| near_use(&s, &surface, run))
            .collect();
        faces.push(s.face(surface, vec![LoopRecord::new(out)]));
    }
    (s.body(), [faces[0], faces[1]])
}

/// The use of an edge beside the touch: a chain of 64 lines of `uv` through the feet of its curve's
/// points, within 1e-6 of it.
fn near_use(s: &Sheet, on: &Surface, (e, sense): Run) -> EdgeUse {
    let Some(EdgeShape::Curve { curve, interval }) = s.d.edge(e).unwrap().shape() else {
        panic!("a curve")
    };
    let uv = |t: f64| {
        let p = curve.point(t);
        let at = match on {
            Surface::Sphere(b) => b.invert(p, None).foot().at,
            Surface::Cylinder(r) => r.invert(p, None).foot().at,
            _ => panic!("a ball or a rod"),
        };
        [at.x, at.y]
    };
    let n = 64u32;
    let (a, b) = (interval.min(), interval.max());
    let ts: Vec<f64> = (0..=n)
        .map(|i| a + (b - a) * f64::from(i) / f64::from(n))
        .collect();
    let points = ts.iter().map(|&t| uv(t)).collect();
    let mut knots = vec![a];
    knots.extend(&ts);
    knots.push(b);
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let geom = UseGeom::Pcurve {
        curve: Curve2::Nurbs(Arc::new(line)),
        interval: *interval,
    };
    EdgeUse::new(e, sense, geom)
}

/// What the pair's closed form leaves out about the touch.
fn near(body: &Brep, pair: [FaceId; 2]) -> NearNode {
    let [a, b] = pair.map(|f| body.face(f).unwrap());
    let reach = [Accuracy::new(mm(1e-5)).unwrap(); 2];
    analytic::near_node(
        a.surface(),
        &a.uv_box().unwrap(),
        b.surface(),
        &b.uv_box().unwrap(),
        reach,
        body.resolution(),
    )
    .unwrap()
}

fn count(body: &Brep, pair: [FaceId; 2], budget: &mut Budget, stop: &Stop) -> Result<bool, Halt> {
    let faces = pair.map(|f| body.face(f).unwrap());
    side_by_side(body, faces, &near(body, pair), (1e-5, 1e-5), budget, stop)
}

type Answer = (Vec<Finding>, Vec<Undecided>);

/// The pair asked for crossings, and for contact.
fn asked(body: &Brep, [a, b]: [FaceId; 2]) -> [Answer; 2] {
    let budget = || Budget::new(2_000_000);
    [
        faces_cross_pairs(body, &[(a, b)], &mut budget(), &Stop::new()).unwrap(),
        faces_touch_pairs(body, &[(a, b)], &mut budget(), &Stop::new()).unwrap(),
    ]
}

/// Two sheets that share the touch alone, a sector between them. They don't cross: one layer lies
/// about the touch, and the count says so. But where the sector narrows to 4e-6 past the corner they
/// come within the tolerance of each other, and that is found where contact is asked. Where it is 45
/// degrees wide throughout they part at the corner, and nothing is found.
#[test]
fn a_narrow_gap_past_the_touch_is_no_clear_contact() {
    for pinched in [true, false] {
        let (body, pair) = sectors(pinched, 1);
        let one_layer = count(&body, pair, &mut Budget::new(2_000_000), &Stop::new());
        assert!(matches!(one_layer, Ok(true)), "{pinched}: {one_layer:?}");
        let [cross, touch] = asked(&body, pair);
        assert!(cross.0.is_empty() && cross.1.is_empty(), "{cross:?}");
        if pinched {
            assert!(
                matches!(&touch.0[..], [Finding::ShellsTouch { .. }]),
                "{touch:?}"
            );
        } else {
            assert!(touch.0.is_empty() && touch.1.is_empty(), "{touch:?}");
        }
    }
}

/// The count at every limit about its first and last units, and some between: it is made with the
/// units it takes, and with one fewer it has run out, never found nothing.
#[test]
fn the_count_of_layers_runs_out_and_stops() {
    let (body, pair) = sectors(true, 1);
    let mut all = Budget::new(2_000_000);
    assert!(matches!(
        count(&body, pair, &mut all, &Stop::new()),
        Ok(true)
    ));
    let all = all.used();
    let some = (0..40).map(|k| all * k / 40);
    for limit in (0..40).chain(some).chain(all.saturating_sub(40)..all) {
        let short = count(
            &body,
            pair,
            &mut Budget::new(limit.min(all - 1)),
            &Stop::new(),
        );
        assert!(matches!(short, Err(Halt::Exhausted)), "{limit}: {short:?}");
    }
    let enough = count(&body, pair, &mut Budget::new(all), &Stop::new());
    assert!(matches!(enough, Ok(true)), "{enough:?}");
    let stop = Stop::new();
    stop.set();
    let stopped = count(&body, pair, &mut Budget::new(all), &stop);
    assert!(matches!(stopped, Err(Halt::Cancelled)), "{stopped:?}");
}

/// A rim far from the touch, cut into many edges: the uses of its face are read once, not once for
/// each edge, and every use read is a unit. So asking for all the edges of the two faces takes a unit
/// for each of their fins and for each use of each face that has one of them, and the whole count
/// grows as the rim does.
#[test]
fn a_rim_of_many_edges_is_read_once() {
    let mut whole = Vec::new();
    for parts in [200, 800] {
        let (body, pair) = sectors(false, parts);
        let mut budget = Budget::new(2_000_000);
        let mut fins = Fins::new(&body);
        let (mut asked, mut faces) = (0, BTreeSet::new());
        for u in pair.iter().flat_map(|&f| body.face(f).unwrap().uses()) {
            let uses = fins.uses(u.edge(), &mut budget, &Stop::new()).unwrap();
            // The very uses the edge itself gives, in their order.
            let place = |u: Use<'_>| (u.face().id(), u.lp().index(), u.position());
            assert!(
                uses.iter()
                    .map(|&u| place(u))
                    .eq(u.edge().uses().map(place))
            );
            asked += uses.len();
            faces.extend(u.edge().fins().map(|f| f.face));
        }
        let read: usize = (faces.iter())
            .map(|&f| body.face(f).unwrap().uses().count())
            .sum();
        assert!(read > parts as usize);
        assert_eq!(budget.used(), (asked + read) as u64);

        let mut budget = Budget::new(2_000_000);
        let counted = count(&body, pair, &mut budget, &Stop::new());
        assert!(matches!(counted, Ok(true)), "{parts}: {counted:?}");
        whole.push(budget.used());
    }
    // A walk, a fin, a box and a read for each edge more, and a read at each point counted at.
    let more = whole[1] - whole[0];
    assert!(more <= 600 * 20, "{whole:?}");
}

/// Asked for an edge of a face not read yet, the look through the face's uses ends where the budget
/// does, and at once where `stop` is set.
#[test]
fn the_look_through_a_long_rim_runs_out_and_stops() {
    let (body, [_, rod]) = sectors(false, 200);
    let mut uses = body.face(rod).unwrap().uses();
    let (first, last) = (uses.next().unwrap(), uses.next_back().unwrap());
    let edge = last.edge();
    for limit in [0, 1, 50, 200] {
        let mut budget = Budget::new(limit);
        let short = Fins::new(&body).uses(edge, &mut budget, &Stop::new());
        assert!(matches!(short, Err(Halt::Exhausted)), "{limit}");
        assert_eq!(budget.used(), limit + 1);
    }
    let (stop, mut budget) = (Stop::new(), Budget::new(2_000_000));
    let mut fins = Fins::new(&body);
    assert!(fins.uses(first.edge(), &mut budget, &stop).is_ok());
    let before = budget.used();
    stop.set();
    let stopped = fins.uses(edge, &mut budget, &stop);
    assert!(matches!(stopped, Err(Halt::Cancelled)));
    assert_eq!(budget.used(), before);
}

/// About the radius the closed form leaves out for a rod [`OFF`] from touching.
const RHO: f64 = 1e-3;

/// The rod's sheet over the whole of the touch, and a strip of the ball's across it, between two
/// meridians from the poles along `pole`, that the crossing's arms run through beside the touch.
/// The strip goes on in a sheet of the ball's on either side. The outer edge of each stands well
/// clear of the touch, but its trim runs in to just past the strip, with a bound that says so.
fn strips(pole: Vec3) -> (Brep, [FaceId; 2]) {
    let mut s = Sheet::new();
    let high = RHO;
    let across = pole.cross(X);
    let place = |lon: f64, lat: f64| {
        let out = X * fmath::cos(lon) + across * fmath::sin(lon);
        O + (out * fmath::cos(lat) + pole * fmath::sin(lat)) * 10.0
    };
    // Longitudes from the touch: the strip's sides, the trims' reach and the outer edges.
    let (side, trim, outer) = (0.02 * RHO, 0.03 * RHO, 0.3 * RHO);
    let lons = [-outer, -side, side, outer];
    let corners = lons.map(|l| [-high, high].map(|h| s.vertex(place(l, h))));
    let ups = corners.map(|ends| s.great(ends));
    let rows = [0, 1, 2].map(|i| {
        [0, 1].map(|k| {
            let o = O + pole * (10.0 * fmath::sin([-high, high][k]));
            s.arc(o, pole, [corners[i][k], corners[i + 1][k]])
        })
    });
    let mut strip = None;
    for i in 0..3 {
        let [low, top] = rows[i];
        let mut loops = s.loops(&ball(pole), &[low, ups[i + 1], back(top), back(ups[i])]);
        if i == 1 {
            strip = Some(s.face(ball(pole), loops));
            continue;
        }
        let (edge, to) = if i == 0 {
            (ups[0], -trim)
        } else {
            (ups[3], trim)
        };
        let given = loops[0].uses.iter_mut().find(|u| u.edge == edge.0).unwrap();
        let UseGeom::Pcurve { curve, interval } = &given.geom else {
            panic!("a curve")
        };
        let (a, b) = (interval.min(), interval.max());
        let (p, q) = (curve.point(a), curve.point(b));
        let Surface::Sphere(round) = ball(pole) else {
            panic!("a ball")
        };
        let u = round.invert(place(to, 0.0), None).foot().at.x;
        let points = vec![
            [p.x, p.y],
            [u, 0.75 * p.y + 0.25 * q.y],
            [u, 0.25 * p.y + 0.75 * q.y],
            [q.x, q.y],
        ];
        let (c, d) = (a + 0.25 * (b - a), b - 0.25 * (b - a));
        let knots = KnotVector::new(1, vec![a, a, c, d, b, b]).unwrap();
        given.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
            interval: span(a, b),
        };
        given.bound = Some(recorded(10.1 * (outer - trim)));
        s.face(ball(pole), loops);
    }

    let about = |z: f64| Point3::new(5.0 + OFF, 0.0, z);
    let half = 4.0 * RHO;
    let at = |a: f64, z: f64| about(z) + (X * fmath::cos(a) + Y * fmath::sin(a)) * 5.0;
    let v = [(-half, -1.0), (half, -1.0), (half, 1.0), (-half, 1.0)]
        .map(|(a, h)| s.vertex(at(a, 20.0 * RHO * h)));
    let round = [
        s.arc(about(-20.0 * RHO), Z, [v[0], v[1]]),
        s.line([v[1], v[2]]),
        s.arc(about(20.0 * RHO), Z, [v[2], v[3]]),
        s.line([v[3], v[0]]),
    ];
    let loops = s.loops(&rod(OFF), &round);
    s.shell = s.d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let wall = s.face(rod(OFF), loops);
    (s.body(), [wall, strip.unwrap()])
}

/// How far the rod stands from touching.
const OFF: f64 = 5e-10;

/// A strip of the ball that the rod's sheet crosses beside the touch, all of the crossing in the
/// ball about it. A point past the strip's neighbours' trims has one layer, the strip two: the count
/// is refused for those trims, which no edge's curve near the touch tells of, and the crossing is
/// found.
#[test]
fn a_neighbour_trimmed_short_of_its_edge_is_not_counted() {
    for pole in [Z, Y] {
        let (body, pair) = strips(pole);
        let counted = count(&body, pair, &mut Budget::new(2_000_000), &Stop::new());
        assert!(matches!(counted, Ok(false)), "{pole:?}: {counted:?}");
        for (list, open) in asked(&body, pair) {
            assert!(
                matches!(&list[..], [Finding::FacesCross { .. }]),
                "{pole:?}: {list:?} {open:?}"
            );
        }
    }
}
