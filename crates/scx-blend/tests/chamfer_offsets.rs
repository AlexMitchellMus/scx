// Written for solidcorex. Apache-2.0.
//! Chamfers by their two offsets (row `PF1289`, [`Chamfer::Offsets`]): the pin's constant
//! round with a second radius (the fork's `pOptSecondRadii`, tangency-labs/smlib f653ac9),
//! whose sound pairing is the chord. The pin's tests are its #2088 ones
//! (`issue_2088_chamfer_second_offsets.rs`).
//!
//! The part is WR-665's up-down joined squares: the cube `[-10, 10]^3` less the octants
//! `[0, 10]^3` and `[-10, 0]^3` (V = 6000). The two concave edges on the line `x = y = 0`
//! (`z` from -10 to 0 and from 0 to 10) meet at the origin, a vertex of two fans of faces. A
//! chord whose point stands `a` off one face and `b` off the other of a right-angled concave
//! edge of length 10 adds a triangular prism of legs `b` and `a`: `a b / 2 * 10`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The box `[lo, hi]^3` with the same bounds on each axis.
fn cube(lo: f64, hi: f64) -> Brep {
    let doc = Document::default();
    let c = [(lo, lo), (hi, lo), (hi, hi), (lo, hi)].map(|(x, y)| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(lo), mm(hi)), &doc)
        .unwrap()
        .body
}

/// The L-shaped block: the outline (0,0) (20,0) (20,10) (10,10) (10,20) (0,20) over
/// `z` in `[0, 10]` (V = 3000), whose one concave edge stands on `x = y = 10`.
fn l_block() -> Brep {
    let doc = Document::default();
    let c = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 20.0),
        (0.0, 20.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let segs = (0..6)
        .map(|i| Segment::line(c[i], c[(i + 1) % 6]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The cube `[-10, 10]^3` less the octants `[0, 10]^3` and `[-10, 0]^3`.
fn up_down_squares() -> Brep {
    cut(
        &cut(&cube(-10.0, 10.0), &cube(0.0, 10.0)),
        &cube(-10.0, 0.0),
    )
}

/// The edges on the line `x = y = at`, the lowest first.
fn edges_on(body: &Brep, at: f64) -> Vec<EdgeId> {
    let mut on: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
                let on_axis = |p: scx_num::vector3d::Point3| {
                    (p.x - at).abs() < 1e-9 && (p.y - at).abs() < 1e-9
                };
                (on_axis(m) && ends.iter().all(|&p| on_axis(p))).then_some((m.z, e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    on.sort_by(|a, b| a.0.total_cmp(&b.0));
    on.into_iter().map(|(_, e)| e).collect()
}

/// The two edges on the line `x = y = 0`, the lower first.
fn axis_edges(body: &Brep) -> [EdgeId; 2] {
    let on = edges_on(body, 0.0);
    let [a, b] = on.as_slice() else {
        panic!("axis edges: {on:?}")
    };
    [*a, *b]
}

fn faces(body: &Brep, e: EdgeId) -> [FaceId; 2] {
    let f: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
    [f[0], f[1]]
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Each edge of `which` chamfered with offsets 1 (from its first face, or its second with
/// `other`) and `second`, in one ask per edge.
fn chamfer(
    body: &Brep,
    which: &[EdgeId],
    second: f64,
    other: bool,
    section: Section,
) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = which
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(Chamfer::Offsets {
                first: mm(1.0),
                second: mm(second),
                along: faces(body, e)[usize::from(other)],
            }),
            section,
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
}

fn assert_close(v: f64, want: f64) {
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// One concave edge of a block, ended square on its end faces: offsets 1 x 1 add 5 and
/// 1 x 2 add 10, whichever face the first offset is from (the pin's #2088 volumes on a
/// vertex of one fan; its up-down squares are below).
#[test]
fn a_concave_edge_chamfered_by_two_offsets_adds_its_prism() {
    let body = l_block();
    assert_close(vol(&body), 3000.0);
    let on = edges_on(&body, 10.0);
    let [e] = on.as_slice() else {
        panic!("concave edge: {on:?}")
    };
    for other in [false, true] {
        for (second, want) in [(1.0, 3005.0), (2.0, 3010.0), (0.5, 3002.5)] {
            let out = chamfer(&body, &[*e], second, other, Section::Chord).unwrap();
            assert_close(vol(&out.done.body), want);
        }
    }
}

/// An offset that is not a positive length is refused.
#[test]
fn a_zero_offset_is_refused() {
    let body = l_block();
    let e = edges_on(&body, 10.0)[0];
    assert!(chamfer(&body, &[e], 0.0, false, Section::Chord).is_err());
}

/// The pin's `issue_2088_one_axis_edge_chamfer`: one axis edge, one fan blended, 1 x 1 adds
/// 5 and 1 x 2 adds 10, whichever face the first offset is from.
#[test]
fn one_axis_edge_chamfered_by_two_offsets_adds_its_prism() {
    let body = up_down_squares();
    assert_close(vol(&body), 6000.0);
    for e in axis_edges(&body) {
        for other in [false, true] {
            for (second, want) in [(1.0, 6005.0), (2.0, 6010.0)] {
                let out = chamfer(&body, &[e], second, other, Section::Chord).unwrap();
                assert_close(vol(&out.done.body), want);
            }
        }
    }
}

/// The pin's `issue_2088_joined_squares_chamfer_1x1` and `_1x2`: both axis edges, meeting at
/// the origin's two fans, 6010 and 6020.
#[test]
fn both_axis_edges_chamfered_by_two_offsets_meet_at_the_two_fans() {
    let body = up_down_squares();
    let both = axis_edges(&body);
    for (second, want) in [(1.0, 6010.0), (2.0, 6020.0)] {
        let out = chamfer(&body, &both, second, false, Section::Chord).unwrap();
        assert_close(vol(&out.done.body), want);
    }
}

/// Two offsets take only a chord: the pin's circular section with two radii moves an arc's
/// ends onto the feet (docs/12 `constant-round-second-radius-arc-patched`) and its conic is
/// refused, so a circle, a conic or a smooth section is refused by name.
#[test]
fn two_offsets_with_another_section_are_refused_by_name() {
    let body = l_block();
    let e = edges_on(&body, 10.0)[0];
    for section in [Section::Circle, Section::Conic(Rho::new(0.5).unwrap())] {
        let err = chamfer(&body, &[e], 2.0, false, section).unwrap_err();
        assert!(
            format!("{err:?}").contains("OffsetsNeedChord"),
            "{section:?}: {err:?}"
        );
    }
}

/// The vertices of `body` at the origin.
fn at_origin(body: &Brep) -> usize {
    body.vertices()
        .filter(|v| {
            v.point()
                .distance(scx_num::vector3d::Point3::new(0.0, 0.0, 0.0))
                < 1e-9
        })
        .count()
}

/// Each of `which` chamfered equally by `leg`, in one ask.
fn equal_chamfer(body: &Brep, which: &[EdgeId], leg: f64) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges: which.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(leg))),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
}

/// The pin's WR-665 `fork_e418750_each_fan_is_its_own_corner` and `_one_fan_blended` (row
/// `PF1564`, `SplitBlendedVertexFans`): the origin's two fans are split before the blend, so
/// each chamfer ends on its own fan's end face: 6010 for both axis edges, 6005 for one, and
/// the fans left at the origin are joined again into at most one vertex.
#[test]
fn each_fan_of_the_origin_is_its_own_corner() {
    let body = up_down_squares();
    assert_eq!(at_origin(&body), 1);
    let both = axis_edges(&body);
    let out = equal_chamfer(&body, &both, 1.0).unwrap();
    assert_close(vol(&out.done.body), 6010.0);
    assert!(at_origin(&out.done.body) <= 1);
    for e in both {
        let out = equal_chamfer(&body, &[e], 1.0).unwrap();
        assert_close(vol(&out.done.body), 6005.0);
        assert_eq!(
            at_origin(&out.done.body),
            1,
            "the other fan's vertex, joined"
        );
    }
}

/// The pin's `fork_e418750_failed_blend_joins_the_fans_again`: a blend refused after the
/// split (leg 30 on edges 10 long) leaves the body as given, the origin one vertex.
#[test]
fn a_refused_blend_leaves_the_origin_one_vertex() {
    let body = up_down_squares();
    assert!(equal_chamfer(&body, &axis_edges(&body), 30.0).is_err());
    assert_eq!(at_origin(&body), 1);
}
