// Written for solidcorex. Apache-2.0.
//! Rails that lie on each other part of the way (row `PF833`, tangency-labs/solidcraft#19502):
//! a wall 1 thick on a plate, both long edges of its end blended by half its thickness. The
//! lower blend ends on the plate and the upper runs on over it, so its rail is two edges: one
//! both blends share, and one of its own on the plate's front.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::relations::{self as rel, Outcome};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made(segments: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), cx))
        .unwrap()
        .body
}

/// The box `x0..x1` by `0..20`.
fn slab(x0: f64, x1: f64, z0: f64, z1: f64) -> Brep {
    let p = [[x0, 0.0], [x1, 0.0], [x1, 20.0], [x0, 20.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    made(sides, z0, z1)
}

const INNER: f64 = 20.0;
const OUTER: f64 = 30.0;

/// The ring sector between radii 20 and 30, from angle `a` to `b`.
fn sector(a: f64, b: f64, z0: f64, z1: f64) -> Brep {
    let at = |r: f64, t: f64| Point2::new(r * fmath::cos(t), r * fmath::sin(t));
    let arc = |r, s, e, sense| Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: at(r, s),
        end: at(r, e),
        sense,
    };
    made(
        vec![
            arc(OUTER, a, b, Sense::Forward),
            Segment::line(at(OUTER, b), at(INNER, b)),
            arc(INNER, b, a, Sense::Reversed),
            Segment::line(at(INNER, a), at(OUTER, a)),
        ],
        z0,
        z1,
    )
}

fn joined(wall: Brep, plates: Vec<Brep>) -> Brep {
    plates.into_iter().fold(wall, |b, p| {
        with_cx(|cx| boolean(&b, &p, BooleanOp::Union, cx))
            .unwrap()
            .body
    })
}

/// The edges at height 10 and at 9 all of whose points `on` takes.
fn picks(b: &Brep, on: impl Fn(Point3) -> bool) -> [EdgeId; 2] {
    [10.0, 9.0].map(|z| {
        let got: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=8).all(|i| {
                    let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                    (p.z - z).abs() < 1e-9 && on(p)
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(got.len(), 1, "at {z}");
        got[0]
    })
}

fn ask(edges: &[EdgeId], size: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(size)),
        section,
    }
}

fn blended(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, String> {
    with_cx(|cx| blend(b, asks, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `b` has `want`, nothing wrong with it and nothing sampled.
fn sound(case: &str, b: &Brep, want: f64) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{case}: {report:?}");
    assert!(report.undecided.is_empty(), "{case}: {report:?}");
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
    assert!(sampled_warnings(b).is_empty(), "{case}");
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{case}: {got}, not {want}"
    );
}

/// The lengths of the edges at height 9.5 whose ends are both there, in increasing order.
fn along(b: &Brep) -> Vec<f64> {
    let mut got: Vec<f64> = b
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|v| (b.vertex(*v).unwrap().point().z - 9.5).abs() < 1e-9)
        })
        .map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge");
            };
            let p = |i: i32| curve.point(interval.min() + interval.length() * f64::from(i) / 1e3);
            (0..1000).map(|i| (p(i + 1) - p(i)).length()).sum()
        })
        .collect();
    got.sort_by(f64::total_cmp);
    got
}

fn assert_lengths(case: &str, b: &Brep, want: [f64; 2]) {
    let got = along(b);
    assert_eq!(got.len(), 2, "{case}: {got:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-5, "{case}: {got:?}");
    }
}

/// What a section takes: the area of the corner between a quarter circle of radius `r` and its
/// tangents, or of the chamfer's triangle, and its moment about one of the sides.
fn corner(section: Section, r: f64) -> (f64, f64) {
    match section {
        Section::Chord => (0.5 * r * r, r * r * r / 6.0),
        _ => ((1.0 - PI / 4.0) * r * r, (5.0 / 6.0 - PI / 4.0) * r * r * r),
    }
}

#[test]
fn the_longer_of_two_straight_rails_is_split_where_the_shorter_ends() {
    let body = joined(slab(0.0, 50.0, 9.0, 10.0), vec![slab(-1.0, 0.0, 0.0, 10.0)]);
    let mut edges = picks(&body, |p| p.y.abs() < 1e-9);
    for section in [Section::Circle, Section::Chord] {
        let want = 1200.0 - corner(section, 0.5).0 * 101.0;
        for order in ["upper first", "lower first"] {
            let case = format!("{section:?}, {order}");
            let b = blended(&body, &[ask(&edges, 0.5, section)]).unwrap();
            sound(&case, &b, want);
            assert_lengths(&case, &b, [1.0, 50.0]);
            edges.reverse();
        }
        for map in [rel::turned(), rel::mirrored()] {
            let out = rel::equivariant(&body, &map, |b, m| {
                blended(b, &[ask(&edges, 0.5 * m.scale, section)])
            });
            assert!(matches!(out, Outcome::Holds), "{}: {out:?}", map.name);
        }
    }
}

/// The wall bent round: the blends' rails are arcs of one circle on its outer cylinder. A
/// section of area `A` and moment `M` takes `A R - M` for each radian.
#[test]
fn the_longer_of_two_arcs_is_split_where_the_shorter_ends() {
    let (plate, wall) = (0.1, 1.2);
    let body = joined(
        sector(0.0, wall, 9.0, 10.0),
        vec![sector(-plate, 0.0, 0.0, 10.0)],
    );
    let mut edges = picks(&body, |p| (fmath::hypot(p.x, p.y) - OUTER).abs() < 1e-9);
    let flat = 0.5 * (OUTER * OUTER - INNER * INNER);
    for section in [Section::Circle, Section::Chord] {
        let (a, m) = corner(section, 0.5);
        let want = flat * (wall + 10.0 * plate) - (a * OUTER - m) * (2.0 * wall + plate);
        for order in ["upper first", "lower first"] {
            let case = format!("{section:?}, {order}");
            let b = blended(&body, &[ask(&edges, 0.5, section)]).unwrap();
            sound(&case, &b, want);
            assert_lengths(&case, &b, [OUTER * plate, OUTER * wall]);
            edges.reverse();
        }
    }
}

/// A plate at each end: the rails run together in the middle of the front, which is two faces
/// without the stretch. Never a body that lies on itself there.
#[test]
fn rails_that_run_together_in_the_middle_build_right_or_not_at_all() {
    for section in [Section::Circle, Section::Chord] {
        let body = joined(
            slab(0.0, 50.0, 9.0, 10.0),
            vec![slab(-1.0, 0.0, 0.0, 10.0), slab(50.0, 51.0, 0.0, 10.0)],
        );
        let edges = picks(&body, |p| p.y.abs() < 1e-9);
        let got = blended(&body, &[ask(&edges, 0.5, section)]);
        println!(
            "straight {section:?}: {:?}",
            got.as_ref().map(|b| (b.faces().count(), along(b)))
        );
        if let Ok(b) = got {
            sound("straight", &b, 1400.0 - corner(section, 0.5).0 * 102.0);
        }
        let body = joined(
            sector(0.0, 1.2, 9.0, 10.0),
            vec![sector(-0.1, 0.0, 0.0, 10.0), sector(1.2, 1.3, 0.0, 10.0)],
        );
        let edges = picks(&body, |p| (fmath::hypot(p.x, p.y) - OUTER).abs() < 1e-9);
        let got = blended(&body, &[ask(&edges, 0.5, section)]);
        println!(
            "arcs {section:?}: {:?}",
            got.as_ref().map(|b| (b.faces().count(), along(b)))
        );
        if let Ok(b) = got {
            let (a, m) = corner(section, 0.5);
            let flat = 0.5 * (OUTER * OUTER - INNER * INNER);
            sound("arcs", &b, flat * 3.2 - (a * OUTER - m) * 2.6);
        }
    }
}
