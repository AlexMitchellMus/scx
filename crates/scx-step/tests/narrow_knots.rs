// Written for solidcorex.
//! A block two of whose edges dip into it on knot spans a few floats long (public issue 1376):
//! 20 x 27.25 x 10 less the dip, 5200, was measured as 5270.83 where the knots are 3 floats
//! apart. Such a span holds a large part of the edge and too few floats to read it at, so the
//! rules' places on it rounded onto its ends, the last one onto the next span.
//!
//! The file is written here entity by entity. The truth is the block less the area under the
//! dip, summed span by span with the knots counted from the short ones, where a float is as
//! short as it needs to be.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{MassError, MassUnsupported, RelAccuracy, area, edge_length, volume};
use scx_num::budget::{Budget, Stop};
use scx_p21::{Exchange, parse};
use scx_step::{BuildError, Built, ReadOptions, build, read};

type V = [f64; 3];

/// Writes a STEP data section one entity at a time, each point moved by `by` and its axes
/// turned round `turn` times.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
    by: V,
    turn: usize,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = writeln!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn turned(&self, p: V) -> V {
        std::array::from_fn(|i| p[(i + self.turn) % 3])
    }
    fn point(&mut self, p: V) -> u64 {
        let q = self.turned(p);
        let q: V = std::array::from_fn(|i| q[i] + self.by[i]);
        self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            q[0], q[1], q[2]
        ))
    }
    fn direction(&mut self, p: V) -> u64 {
        let q = self.turned(p);
        self.add(format!("DIRECTION('',({:?},{:?},{:?}))", q[0], q[1], q[2]))
    }
    fn plane(&mut self, o: V, z: V, x: V) -> u64 {
        let (o, z, x) = (self.point(o), self.direction(z), self.direction(x));
        let a = self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format!("PLANE('',#{a})"))
    }
    fn line(&mut self, a: V, b: V) -> u64 {
        let d = std::array::from_fn(|i| b[i] - a[i]);
        let (o, d) = (self.point(a), self.direction(d));
        let v = self.add(format!("VECTOR('',#{d},1.)"));
        self.add(format!("LINE('',#{o},#{v})"))
    }
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// The dipped edge in the block's `xy`: its degree, its knots (clamped) and its points.
#[derive(Clone, Debug)]
struct Dip {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 2]>,
}

impl Dip {
    fn new(degree: usize, range: (f64, f64), inner: &[f64], points: &[[f64; 2]]) -> Self {
        let mut knots = vec![range.0; degree + 1];
        knots.extend(inner);
        knots.extend(vec![range.1; degree + 1]);
        assert_eq!(knots.len(), points.len() + degree + 1);
        Self {
            degree,
            knots,
            points: points.to_vec(),
        }
    }

    /// The knots without their repeats, and how often each stands.
    fn told(&self) -> (Vec<f64>, Vec<usize>) {
        let (mut at, mut times): (Vec<f64>, Vec<usize>) = (vec![], vec![]);
        for &k in &self.knots {
            if at.last() == Some(&k) {
                *times.last_mut().unwrap() += 1;
            } else {
                at.push(k);
                times.push(1);
            }
        }
        (at, times)
    }

    /// The point and the derivative on the span `i`, at the part `s` of it.
    fn at(&self, i: usize, s: f64) -> ([f64; 2], [f64; 2]) {
        let (p, from) = (self.degree, self.knots[i]);
        // counted from the span's own start: exact beside it
        let k: Vec<f64> = self.knots.iter().map(|k| k - from).collect();
        let t = s * k[i + 1];
        let mut d = self.points[i - p..=i].to_vec();
        let mut slope = [0.0; 2];
        for r in 1..=p {
            for j in (r..=p).rev() {
                let (a, b) = (k[i - p + j], k[i + 1 + j - r]);
                if r == p {
                    slope = [0, 1].map(|c| p as f64 * (d[j][c] - d[j - 1][c]) / (b - a));
                }
                let w = (t - a) / (b - a);
                d[j] = [0, 1].map(|c| (1.0 - w) * d[j - 1][c] + w * d[j][c]);
            }
        }
        (d[p], slope)
    }

    /// The area between the dip and `y = 0`, and the dip's length.
    fn measures(&self) -> (f64, f64) {
        let (mut under, mut length) = (0.0, 0.0);
        for i in self.degree..self.points.len() {
            let w = self.knots[i + 1] - self.knots[i];
            if w <= 0.0 {
                continue;
            }
            let parts = 64;
            for part in 0..parts {
                for (x, g) in [
                    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
                    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
                    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
                    (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
                ] {
                    let s = (f64::from(part) + 0.5 * (1.0 + x)) / f64::from(parts);
                    let (q, d) = self.at(i, s);
                    let g = g * 0.5 * w / f64::from(parts);
                    under += g * q[1] * d[0];
                    length += g * scx_num::fmath::hypot(d[0], d[1]);
                }
            }
        }
        (under, length)
    }
}

const X: f64 = 20.0;
const Y: f64 = 27.25;

/// The block of height `h` whose front edges are `dip`.
fn block(dip: &Dip, h: f64, by: V, turn: usize) -> Exchange {
    let mut w = W {
        by,
        turn,
        ..W::default()
    };
    let corner = |i: usize| -> V {
        [
            if matches!(i % 4, 1 | 2) { X } else { 0.0 },
            if i % 4 > 1 { Y } else { 0.0 },
            if i > 3 { h } else { 0.0 },
        ]
    };
    let vertices: Vec<u64> = (0..8)
        .map(|i| {
            let p = w.point(corner(i));
            w.add(format!("VERTEX_POINT('',#{p})"))
        })
        .collect();
    let (at, times) = dip.told();
    let times = times.iter().map(|m| format!("{m}")).collect::<Vec<_>>();
    let knots = at.iter().map(|k| format!("{k:?}")).collect::<Vec<_>>();
    let (times, knots) = (times.join(","), knots.join(","));
    let mut edge = std::collections::BTreeMap::new();
    let ends = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (a, b) in ends {
        let curve = if matches!((a, b), (0, 1) | (4, 5)) {
            let z = corner(a)[2];
            let points: Vec<u64> = dip
                .points
                .iter()
                .map(|q| w.point([q[0], q[1], z]))
                .collect();
            w.add(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{},({}),.UNSPECIFIED.,.F.,.F.,({times}),({knots}),.UNSPECIFIED.)",
                dip.degree,
                list(&points)
            ))
        } else {
            w.line(corner(a), corner(b))
        };
        let e = w.add(format!(
            "EDGE_CURVE('',#{},#{},#{curve},.T.)",
            vertices[a], vertices[b]
        ));
        edge.insert((a, b), e);
    }
    let rows: Vec<String> = dip
        .points
        .iter()
        .map(|q| list(&[0.0, h].map(|z| w.point([q[0], q[1], z]))))
        .map(|r| format!("({r})"))
        .collect();
    let front = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',{},1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({times}),(2,2),({knots}),(0.,1.),.UNSPECIFIED.)",
        dip.degree,
        rows.join(",")
    ));
    let up = [0.0, 0.0, 1.0];
    let sides = [
        (
            [3, 2, 1, 0],
            w.plane(corner(0), [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        ),
        ([4, 5, 6, 7], w.plane(corner(4), up, [1.0, 0.0, 0.0])),
        ([0, 1, 5, 4], front),
        ([1, 2, 6, 5], w.plane(corner(1), [1.0, 0.0, 0.0], up)),
        ([2, 3, 7, 6], w.plane(corner(2), [0.0, 1.0, 0.0], up)),
        ([3, 0, 4, 7], w.plane(corner(3), [-1.0, 0.0, 0.0], up)),
    ];
    let mut faces = Vec::new();
    for (ring, surface) in sides {
        let uses: Vec<u64> = (0..4)
            .map(|k| {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                let (e, along) = match edge.get(&(p, q)) {
                    Some(e) => (*e, ".T."),
                    None => (edge[&(q, p)], ".F."),
                };
                w.add(format!("ORIENTED_EDGE('',*,*,#{e},{along})"))
            })
            .collect();
        let l = w.add(format!("EDGE_LOOP('',({}))", list(&uses)));
        let bound = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        faces.push(w.add(format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)")));
    }
    let shell = w.add(format!("CLOSED_SHELL('',({}))", list(&faces)));
    let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
    let mm = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let rad = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let within = w.add(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-5),#{mm},'distance_accuracy_value','')"
    ));
    let context = w.add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{within}))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
    ));
    w.add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    let t = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        w.s
    );
    parse(&t)
        .unwrap_or_else(|e| panic!("{}\n{t}", e.one_line()))
        .exchange
}

/// The file's one body, built in a document at the default resolution.
fn built(ex: &Exchange) -> Result<Built, BuildError> {
    let r = read(ex, &ReadOptions::default()).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(ex, &r.bodies[0], &mut cx)
}

/// The parameter `n` floats above `t`.
fn up(t: f64, n: i64) -> f64 {
    let step = t.next_up() - t;
    let r = t + n as f64 * step;
    assert_eq!((r - t) / step, n as f64);
    r
}

/// The knots `t`, and `n` and `2 n` floats above it, at the start of a range of one, inside it or
/// at its end.
fn group(t: f64, n: i64, place: usize) -> ((f64, f64), Vec<f64>) {
    let (b, c) = (up(t, n), up(t, 2 * n));
    match place {
        0 => ((t, t + 1.0), vec![b, c]),
        1 => ((t - 0.4, t + 0.6), vec![t, b, c]),
        _ => ((t - 1.0, c), vec![t, b]),
    }
}

/// The issue's dip and two of straight pieces, and each run from the other end: the edge falls
/// into the block and comes out of it on the short spans.
fn dips(range: (f64, f64), inner: &[f64]) -> Vec<Dip> {
    let round = [
        [0.0, 0.0],
        [4.0, 0.0],
        [9.0, 3.0],
        [11.0, 3.0],
        [16.0, 0.0],
        [20.0, 0.0],
    ];
    let step = [[0.0, 0.0], [5.0, 0.0], [9.0, 3.0], [11.0, 3.0], [20.0, 0.0]];
    let hill = [[0.0, 0.0], [5.0, 3.0], [9.0, 3.0], [13.0, 1.0], [20.0, 0.0]];
    let mut out = Vec::new();
    for (degree, points) in [(2, &round[..]), (1, &step[..]), (1, &hill[..])] {
        // a short group at an end of the range has one knot less, so a point less
        let mut points = points.to_vec();
        if inner.len() < 3 {
            points.remove(1);
        }
        let back = points
            .iter()
            .rev()
            .map(|p| [X - p[0], p[1]])
            .collect::<Vec<_>>();
        out.push(Dip::new(degree, range, inner, &points));
        out.push(Dip::new(degree, range, inner, &back));
    }
    out
}

struct Read {
    b: Built,
    what: String,
    /// The short spans lie inside the range. At its ends some of these dips leave their face with
    /// no box, and a measure refuses that by name.
    inside: bool,
    volume: f64,
    area: f64,
    length: f64,
}

/// Each block of the grid that the import builds, what it is and its true measures. The import
/// refuses by name some dips on a few floats, whose edge or whose shell's sign it cannot read (at
/// one float and two, nearly all: `scx-mass`'s `short_spans` has those).
fn grid(counts: &[i64], turns: &[usize], mut each: impl FnMut(i64, Read)) {
    let (h, mut built_some) = (10.0, [0, 0]);
    for &n in counts {
        for t in [0.4, -0.4, 1000.3] {
            // at the ends of the range once
            for place in (0..3).filter(|&p| p == 1 || t == 0.4) {
                let (range, inner) = group(t, n, place);
                // from the other end once
                let every = if t == 0.4 { 1 } else { 2 };
                for (i, dip) in dips(range, &inner).iter().enumerate().step_by(every) {
                    let (under, length) = dip.measures();
                    // on its side the walls between the knots cost a cell for each float
                    for &turn in turns.iter().filter(|&&turn| turn != 1 || n < 100) {
                        let far = (place == 1 && t == 0.4 && turn == 0)
                            .then_some([1500.0, -2000.0, 300.0]);
                        for by in [Some([0.0; 3]), far].into_iter().flatten() {
                            let what =
                                format!("{n} floats at {t}, {place}, dip {i}, {turn}, {by:?}");
                            let b = match built(&block(dip, h, by, turn)) {
                                Ok(b) => b,
                                Err(_) if n < 100 => continue,
                                Err(e) => panic!("{what}: {e}"),
                            };
                            built_some[usize::from(n < 100)] += 1;
                            let flat = X * Y - under;
                            let read = Read {
                                b,
                                what,
                                inside: place == 1,
                                volume: flat * h,
                                area: 2.0 * flat + h * (X + 2.0 * Y + length),
                                length,
                            };
                            each(n, read);
                        }
                    }
                }
            }
        }
    }
    println!("built {built_some:?}");
    assert!(built_some.iter().all(|&b| b > 0));
}

const COUNTS: [i64; 5] = [3, 10, 13, 1000, 10_000_001];

/// Upright the block's volume is read on the dipped edges alone: right to the
/// accuracy asked, whatever the floats of the short spans. Before, 5270.83 for 5200 at 3 floats, and
/// 212.5 over the floats too little at every odd number of them.
#[test]
fn a_dip_on_short_spans_has_its_volume() {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let mut read = 0;
    grid(&COUNTS, &[0], |_, r| {
        let mut all = Budget::unlimited();
        let v = volume(
            &r.b.body,
            accuracy,
            &mut Scratch::default(),
            &mut all,
            &Stop::new(),
        );
        let boxless =
            |e: &MassError| matches!(e, MassError::Unsupported(MassUnsupported::NoBox { .. }));
        if !r.inside && v.as_ref().is_err_and(boxless) {
            return;
        }
        read += 1;
        let v = v.unwrap_or_else(|e| panic!("{}: {e:?}", r.what));
        let off = (v.value - r.volume).abs();
        assert!(off <= 1e-9 * r.volume, "{}: {v:?} for {}", r.what, r.volume);
        for e in r.b.body.edges() {
            let l = edge_length(e, accuracy, &mut all, &Stop::new()).unwrap();
            let want = [r.length, X, Y, 10.0]
                .into_iter()
                .map(|w| (l.value - w).abs());
            let off = want.fold(f64::INFINITY, f64::min);
            assert!(off <= 1e-9 * l.value, "{}: {l:?}", r.what);
        }
    });
    println!("read {read}");
    assert!(read > 30, "{read}");
}

/// The dipped face itself is a net with a wall between knots a few floats apart: its area, and the
/// volume where the flux runs through it. On these blocks the stated error, mostly far over the
/// accuracy asked, holds the truth; that is no promise for every net. The one miss known here is
/// [`a_net_s_wall_at_the_parameter_1000_is_missed`]'s and left out.
#[test]
fn a_dipped_face_on_short_spans_is_in_the_error() {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut told, mut missed) = (0, Vec::new());
    grid(&COUNTS, &[0, 1, 2], |_, r| {
        let (mut s, mut all, stop) = (Scratch::default(), Budget::unlimited(), Stop::new());
        let v = volume(&r.b.body, accuracy, &mut s, &mut all, &stop);
        let a = area(&r.b.body, accuracy, &mut s, &mut all, &stop);
        for (i, (got, want)) in [(v, r.volume), (a, r.area)].into_iter().enumerate() {
            let known = r.what.starts_with(KNOWN_MISS) && i == 1;
            match got {
                Ok(e) => {
                    told += usize::from(!e.reached);
                    assert_eq!(e.reached, e.error <= 1e-9 * e.value.abs());
                    // (the truth's own sums round)
                    let off = (e.value - want).abs() - 8.0 * f64::EPSILON * want;
                    if off > e.error && !known {
                        missed.push(format!("{}: {} for {want}, {}", r.what, e.value, e.error));
                    }
                }
                Err(MassError::Unsupported(MassUnsupported::NoBox { .. })) if !r.inside => {}
                Err(e) => panic!("{}: {e:?}", r.what),
            }
        }
    });
    assert!(told > 0);
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The blocks whose nets have their wall over 1.1e-6 of the parameter at 1000.
const KNOWN_MISS: &str = "10000001 floats at 1000.3, 1,";

/// A known fault, not wanted (PF11244): there the places' rounding is a part 1e-7 of a wall wider
/// than `passed_by` looks at. The area is 3.0e-6 of 1998.87 off, 2.2e-10 is stated and it counts as
/// reached. When this fails because the error holds the truth, take it and [`KNOWN_MISS`] out.
#[test]
fn a_net_s_wall_at_the_parameter_1000_is_missed() {
    let (range, inner) = group(1000.3, 10_000_001, 1);
    let dip = dips(range, &inner).swap_remove(2);
    let (under, length) = dip.measures();
    let flat = X * Y - under;
    let want = 2.0 * flat + 10.0 * (X + 2.0 * Y + length);
    let b = built(&block(&dip, 10.0, [0.0; 3], 0)).unwrap();
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut s, mut all, stop) = (Scratch::default(), Budget::unlimited(), Stop::new());
    let a = area(&b.body, accuracy, &mut s, &mut all, &stop).unwrap();
    let off = (a.value - want).abs();
    assert!(off < 5e-6, "{a:?} for {want}");
    assert!(off > a.error && a.reached, "mended: {a:?} for {want}");
}

/// The table of the issue, asked 1e-9: a dip of degree 2, and two of degree 1, whose knots are `n`
/// floats apart from 0.4 on. It was off by up to 212.5 / `n` for the odd `n` from 13 on, still by
/// 2.1e-5 at the last.
#[test]
fn the_issues_block_is_5200_at_every_odd_count() {
    for n in [3, 5, 7, 9, 11, 13, 101, 1001, 100_001, 10_000_001] {
        let (range, inner) = ((0.0, 1.0), [0.4, up(0.4, n), up(0.4, 2 * n)]);
        for dip in dips(range, &inner) {
            let (under, _) = dip.measures();
            let want = (X * Y - under) * 10.0;
            let b = match built(&block(&dip, 10.0, [0.0; 3], 0)) {
                Ok(b) => b,
                Err(e) => panic!("{n} degree {}: {e}", dip.degree),
            };
            let (mut s, mut all, stop) = (Scratch::default(), Budget::unlimited(), Stop::new());
            let v = volume(
                &b.body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut s,
                &mut all,
                &stop,
            );
            match v {
                Ok(v) => assert!(
                    (v.value - want).abs() <= 1e-9 * want,
                    "{n}: {v:?} for {want}"
                ),
                Err(e) => panic!("{n} degree {}: {e:?}", dip.degree),
            }
        }
    }
}
