// Written for solidcorex. Apache-2.0.
//! The offset's result relations (research 74 MR1, docs/02-testing.md §5): where the Steiner
//! closed forms of `offset_round.rs` and `offset_executive.rs` say what one body is, these
//! say how bodies relate, on bodies no closed form reaches.
//!
//! - **First order.** Every boundary point moves `d` along its normal, so the volume grows
//!   by `∫₀^d A(t) dt`, between `d A(0)` and `d A(d)`; this holds for the extended join
//!   (faces at unit normal speed, edges and corners following) and the rounded one alike.
//! - **Composition.** A rounded offset by `a` then `b` is the rounded offset by `a + b`
//!   (Minkowski sums with balls add), faces included.
//! - **Equivariance.** An offset, shell or thickening of a moved, mirrored or scaled body is
//!   the moved result (distances scaled with the body). A mirror swaps every face's sides,
//!   so an outward normal read from the surface rather than the side shows here.
//! - **Order.** The asks' order gives one body.
//! - **Round trip.** The record's save and load gives the body back.
//!
//! The wide sweeps (`wide_*`, ignored; CI's slow tier) add distances and the far map.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_faces, shell, thicken};
use scx_planar::{Region, Segment};
use scx_testkit::relations::{self as rel, Known, Map, Outcome, Sweep};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    scx_make::block(&plain(), [mm(30.0), mm(20.0), mm(10.0)], &doc())
        .unwrap()
        .body
}

fn cylinder() -> Brep {
    scx_make::cylinder(&plain(), mm(5.0), mm(8.0), &doc())
        .unwrap()
        .body
}

fn sphere() -> Brep {
    scx_make::sphere(&plain(), mm(4.0), &doc()).unwrap().body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn prism(segs: Vec<Segment>, h: f64) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::extrude(&region, &plain(), Span::new(mm(0.0), mm(h)), &doc())
        .unwrap()
        .body
}

/// The L of 20 x 20 with a 10 x 10 notch, 10 high: one reflex edge.
fn ell() -> Brep {
    prism(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        10.0,
    )
}

/// A slot: two lines and two half circles, 6 high.
fn slot() -> Brep {
    let p = Point2::new;
    prism(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10.0, 3.0), p(10.0, 0.0), p(10.0, 6.0), Sense::Forward),
            Segment::line(p(10.0, 6.0), p(0.0, 6.0)),
            Segment::arc(p(0.0, 3.0), p(0.0, 6.0), p(0.0, 0.0), Sense::Forward),
        ],
        6.0,
    )
}

fn plate() -> Brep {
    let region = Region::new(
        polygon(&[[0.0, 0.0], [12.0, 0.0], [12.0, 8.0], [0.0, 8.0]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    scx_make::sheet(&[region], &plain(), &doc()).unwrap().body
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Every face of `b` offset by `d` with `join`.
fn grown(b: &Brep, d: f64, join: Join) -> Result<Brep, String> {
    let asks: Vec<(FaceId, Length)> = faces(b).into_iter().map(|f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, join, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The face of `b` whose box's middle is nearest `q` (ids survive a transform, so a case
/// picks its faces once on the base body).
fn face_at(b: &Brep, q: Point3) -> FaceId {
    b.faces()
        .filter_map(|f| f.bounding_box().map(|e| (f.id(), (e.mid() - q).length())))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
        .0
}

/// An operation of the equivariance sweep, distances carried by the map.
type Op = Box<dyn Fn(&Brep, &Map) -> Result<Brep, String>>;

struct Case {
    label: &'static str,
    body: Brep,
    op: Op,
}

fn cases(d: f64) -> Vec<Case> {
    let b = block();
    let top = face_at(&b, Point3::new(15.0, 10.0, 10.0));
    let side = face_at(&b, Point3::new(30.0, 10.0, 5.0));
    let asked = [(top, d), (side, -0.5 * d)];
    let e = ell();
    let e_top = face_at(&e, Point3::new(10.0, 10.0, 10.0));
    vec![
        Case {
            label: "block round",
            body: block(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "block extend",
            body: block(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "block two faces",
            body: b,
            op: Box::new(move |b, m| {
                let asks: Vec<_> = asked.iter().map(|&(f, x)| (f, mm(m.length(x)))).collect();
                with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
        Case {
            label: "ell round",
            body: ell(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "slot extend",
            body: slot(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "cylinder round",
            body: cylinder(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Round)),
        },
        Case {
            label: "sphere",
            body: sphere(),
            op: Box::new(move |b, m| grown(b, m.length(d), Join::Extend)),
        },
        Case {
            label: "ell shell",
            body: e,
            op: Box::new(move |b, m| {
                with_cx(|cx| shell(b, &[e_top], mm(m.length(0.25 * d)), Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
        Case {
            label: "plate thicken",
            body: plate(),
            op: Box::new(move |b, m| {
                // a negative distance thickens the other side
                let how = if d < 0.0 {
                    Thicken::In(mm(m.length(-d)))
                } else {
                    Thicken::Out(mm(m.length(d)))
                };
                with_cx(|cx| thicken(b, how, Join::Extend, cx))
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            }),
        },
    ]
}

/// Known failures of the relations, each with its cause and the row proposed to fix it
/// (research 74 MR1).
const KNOWN: &[Known] = &[
    Known {
        case: "plate thicken*mirrored",
        cause: "a mirror turns a surface's natural normal to the image of the old back side \
                (scx-brep's transform, by design), and a sheet records no side of its own, so \
                `Thicken::Out` on the mirrored sheet is `In` of the mirrored result",
        row: "MR1a",
    },
    Known {
        case: "ell 1 + 2",
        cause: "the L rounded by 1 has a concave crease where its two rim tubes cross (a \
                Steinmetz ellipse, the tubes tangent at its ends); `Join::Round` reads that \
                edge's convexity as undecided and refuses, though the offset by 3 builds",
        row: "MR1b",
    },
    Known {
        case: "sphere d* far",
        cause: "a sphere a million millimetres out: its offset's pcurve check finds the \
                seam crossing a pole (`Pcurves(CrossesPole)`), a defect the same sphere at \
                the origin does not have",
        row: "MR1c",
    },
];

fn equivariance(cases: &[Case], maps: &[Map], sweep: &mut Sweep, tag: &str) {
    for c in cases {
        for m in maps {
            let label = format!("{}{tag} {}", c.label, m.name);
            sweep.case(KNOWN, &label, || rel::equivariant(&c.body, m, &c.op));
        }
    }
}

#[test]
fn an_offset_of_a_moved_body_is_the_moved_offset() {
    let mut sweep = Sweep::default();
    equivariance(&cases(1.5), &rel::maps(), &mut sweep, "");
    let report = sweep.report("offset equivariance");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn an_offset_grows_the_volume_by_its_area_to_first_order() {
    let mut sweep = Sweep::default();
    let bodies = [
        ("block", block()),
        ("ell", ell()),
        ("slot", slot()),
        ("cylinder", cylinder()),
        ("sphere", sphere()),
    ];
    for (name, b) in &bodies {
        for join in [Join::Round, Join::Extend] {
            for d in [0.01, 0.5, -0.01, -0.5] {
                let label = format!("{name} {join:?} {d}");
                sweep.case(KNOWN, &label, || {
                    rel::offset_first_order(b, d, |x, d| grown(x, d, join))
                });
            }
        }
    }
    let report = sweep.report("offset first order");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn two_rounded_offsets_are_one_of_their_sum() {
    let mut sweep = Sweep::default();
    for (name, b) in [("block", block()), ("ell", ell()), ("cylinder", cylinder())] {
        let label = format!("{name} 1 + 2");
        sweep.case(KNOWN, &label, || {
            let twice = grown(&b, 1.0, Join::Round).and_then(|x| grown(&x, 2.0, Join::Round));
            rel::all_same(&[
                ("once by 3", grown(&b, 3.0, Join::Round)),
                ("by 1 then 2", twice),
            ])
        });
    }
    let report = sweep.report("offset composition");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}

#[test]
fn the_order_of_the_asks_gives_one_body() {
    let b = block();
    let fs = faces(&b);
    let run = |order: &[FaceId]| {
        let asks: Vec<_> = order.iter().map(|&f| (f, mm(1.0))).collect();
        with_cx(|cx| offset_faces(&b, &asks, Join::Round, cx))
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    };
    let rev: Vec<FaceId> = fs.iter().rev().copied().collect();
    let out = rel::all_same(&[("in order", run(&fs)), ("reversed", run(&rev))]);
    assert_eq!(out, Outcome::Holds, "{out}");
}

#[test]
fn an_offset_body_saves_and_loads_unchanged() {
    for c in cases(1.5) {
        let Ok(b) = (c.op)(&c.body, &Map::IDENTITY) else {
            continue;
        };
        let out = rel::round_trip(&b, |x| {
            let bytes = scx_record::encode(x).map_err(|e| format!("{e:?}"))?;
            scx_record::decode(&bytes, &doc(), scx_record::Limits::default())
                .map_err(|e| format!("{e:?}"))
        });
        assert_eq!(out, Outcome::Holds, "{}: {out}", c.label);
    }
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_offsets_of_moved_bodies() {
    let mut sweep = Sweep::default();
    for d in [0.1, 1.5, 4.0, -0.5, -1.5] {
        equivariance(&cases(d), &rel::wide_maps(), &mut sweep, &format!(" d{d}"));
    }
    let report = sweep.report("offset equivariance, wide");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
