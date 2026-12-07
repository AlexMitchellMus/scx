// Written for solidcorex. Apache-2.0.
//! Ported from the pin's `blend_corner::join_gap` tests and `blend_corner`'s
//! `blends_join_only_below_the_intersection_tolerance` (#16627, #13911): they check that the
//! code computes the module docs' formulas, rounded up; the bound itself is proved there.

use scx_num::fmath;

use super::*;

fn exact(value: f64) -> Bounded {
    Bounded { value, bound: 0.0 }
}

fn straight(arc: f64) -> EdgeBend {
    EdgeBend {
        curvature: 0.0,
        arc,
    }
}

fn close(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-14 * want.abs()
}

#[test]
fn the_overlap_gap_computes_its_formula() {
    let beta = 5.9e-5_f64;
    let (c, s) = (exact(fmath::cos(beta)), exact(fmath::sin(beta)));
    // equal reaches, straight edges: R (sec beta - 1)
    let gap = overlap_gap([exact(1.0); 2], c, s, [straight(1.0); 2]).unwrap();
    let want = 1.0 / fmath::cos(beta) - 1.0;
    assert!(gap.value >= want && gap.value <= want + 1e-15, "{gap:?}");
    assert!(gap.bound < 1e-14, "{gap:?}");
    // a rail of an edge of curvature 0.625 at reach 1: kr = 0.625 / 0.375, the sagitta over
    // X = 2 tan beta, times sec beta
    let bent = EdgeBend {
        curvature: 0.625,
        arc: 1.0,
    };
    let gap = overlap_gap([exact(1.0); 2], c, s, [bent, straight(1.0)]).unwrap();
    let kr = 0.625 / 0.375;
    let x = 2.0 * fmath::tan(beta);
    let sag = kr * x * x / (1.0 + (1.0 - kr * kr * x * x).sqrt());
    let want = 1.0 / fmath::cos(beta) - 1.0 + sag / fmath::cos(beta);
    assert!(
        gap.value >= want && close(gap.value, want),
        "{gap:?} {want}"
    );
    // unequal reaches stand apart by their difference: first order
    let gap = overlap_gap(
        [exact(1.0), exact(0.9)],
        exact(1.0),
        exact(0.0),
        [straight(1.0); 2],
    )
    .unwrap();
    assert!((gap.value - 0.1).abs() < 1e-15);
    // the inputs' bounds carry through
    let wide = Bounded {
        value: 1.0,
        bound: 1e-12,
    };
    let gap = overlap_gap([wide, exact(1.0)], c, s, [straight(1.0); 2]).unwrap();
    assert!(gap.bound >= 1e-12, "{gap:?}");
}

#[test]
fn the_sagitta_exceeds_the_quadratic_term() {
    // k x^2 / (1 + sqrt(1 - k^2 x^2)) > k x^2 / 2, by 7% near k x = 1/2
    let sag = sagitta(1.0, 0.499).unwrap();
    assert!(
        close(
            sag,
            0.499 * 0.499 / (1.0 + (1.0 - 0.499_f64 * 0.499).sqrt())
        ),
        "{sag}"
    );
    assert!(sag > 0.5 * 0.499 * 0.499 * 1.07);
    assert_eq!(sagitta(1.0, 0.51), None);
    assert_eq!(sagitta(f64::NAN, 0.1), None);
    assert_eq!(sagitta(-1.0, 0.1), None);
    assert_eq!(sagitta(0.0, 1e6), Some(0.0));
}

#[test]
fn the_overlap_gap_refuses_what_it_cannot_bound() {
    let one = [exact(1.0); 2];
    let flat = [straight(1.0); 2];
    assert_eq!(overlap_gap(one, exact(0.0), exact(1.0), flat), None);
    assert_eq!(overlap_gap(one, exact(-0.5), exact(0.8), flat), None);
    assert_eq!(
        overlap_gap([exact(f64::NAN), exact(1.0)], exact(1.0), exact(0.0), flat),
        None
    );
    assert_eq!(
        overlap_gap([exact(1.0), exact(-1.0)], exact(1.0), exact(0.0), flat),
        None
    );
    // a zero reach, or one not proved positive: the crossing argument needs `R2 > 0`
    assert_eq!(
        overlap_gap([exact(1.0), exact(0.0)], exact(1.0), exact(0.0), flat),
        None
    );
    let unsure_reach = Bounded {
        value: 1e-12,
        bound: 2e-12,
    };
    assert_eq!(
        overlap_gap([exact(1.0), unsure_reach], exact(1.0), exact(0.0), flat),
        None
    );
    assert_eq!(overlap_gap(one, exact(f64::NAN), exact(0.0), flat), None);
    // a cosine not proved positive
    let unsure = Bounded {
        value: 1e-20,
        bound: 1e-19,
    };
    assert_eq!(overlap_gap(one, unsure, exact(0.0), flat), None);
    // tan beta past 1/2
    assert_eq!(overlap_gap(one, exact(0.8), exact(0.6), flat), None);
    // a rail that may fold at its reach, or bent too much over its run
    let folded = EdgeBend {
        curvature: 1.0,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(1.0), exact(0.0), [folded, straight(1.0)]),
        None
    );
    let tight = EdgeBend {
        curvature: 0.9,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(0.9), exact(0.4), [tight, straight(1.0)]),
        None
    );
    // a curvature bound over less edge than the rail runs: 1.05 X
    let beta = 1e-3_f64;
    let x = 2.0 * fmath::tan(beta);
    let (c, s) = (exact(fmath::cos(beta)), exact(fmath::sin(beta)));
    assert_eq!(
        overlap_gap(one, c, s, [straight(1.04 * x), straight(1.0)]),
        None
    );
    assert!(overlap_gap(one, c, s, [straight(1.06 * x), straight(1.0)]).is_some());
    let infinite = EdgeBend {
        curvature: f64::INFINITY,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(1.0), exact(0.0), [infinite, straight(1.0)]),
        None
    );
}

#[test]
fn a_rail_s_curvature_bound_follows_its_offset() {
    assert_eq!(rail_curvature(0.0, 1.0), Some(0.0));
    assert!(close(rail_curvature(0.25, 1.0).unwrap(), 0.25 / 0.75));
    assert!(rail_curvature(0.25, 1.0).unwrap() >= 0.25 / 0.75);
    assert!(close(rail_curvature(0.5, 1.0).unwrap(), 1.0));
    assert_eq!(rail_curvature(1.0, 1.0), None);
    assert_eq!(rail_curvature(f64::NAN, 1.0), None);
    assert_eq!(rail_curvature(0.1, -1.0), None);
    assert_eq!(rail_curvature(-0.1, 1.0), None);
}

/// #16627: in a body of intersection tolerance 2e-5 blends of size 1 join only below
/// `2 atan(1e-5)`, less the rounding margin, and never at that angle itself; no budget admits
/// no Join; no size keeps the tangency tolerance.
#[test]
fn blends_join_only_below_the_intersection_tolerance() {
    let deg = behind_deg(1.0, 2e-5, 10.0);
    let bound = (2.0 * fmath::atan(1e-5_f64)).to_degrees();
    assert!(deg < bound, "{deg} not below {bound}");
    let a = deg.to_radians();
    assert!(
        2.0 * fmath::tan(a / 2.0) < 2e-5,
        "{a}: the gap reaches the tolerance"
    );
    assert!(deg > bound * (1.0 - 1e-9), "{deg} far below {bound}");
    assert_eq!(behind_deg(1e12, 1e-5, 10.0), 0.0);
    assert_eq!(behind_deg(1.0, 0.0, 10.0), 0.0);
    assert_eq!(behind_deg(1.0, f64::NAN, 10.0), 0.0);
    assert_eq!(behind_deg(f64::NAN, 2e-5, 10.0), 0.0);
    assert_eq!(behind_deg(f64::INFINITY, 2e-5, 10.0), 0.0);
    assert!(close(behind_deg(0.0, 2e-5, 10.0), 10.0));
    // small blends: capped at the tangency tolerance
    assert!(close(behind_deg(1e-9, 2e-5, 2.0), 2.0));
}

/// An equal chamfer's offset `d tan(a / 2)` over a wedge span: the middle of the two ends'
/// offsets, bounded by half their spread and the rounding, so both ends lie within it; one
/// wedge gives the offset there. A chamfer of two distances takes no span (it keeps the
/// first-order bound).
#[test]
fn an_equal_chamfer_s_offset_covers_its_wedge_span() {
    use crate::size::Chamfer;
    use scx_num::units::Length;
    use scx_surface::blend::Section;
    let faces = [FaceId::from_raw(0), FaceId::from_raw(1)];
    let e = EdgeId::from_raw(0);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    };
    let (lo, hi) = (80f64.to_radians(), 100f64.to_radians());
    let r = chamfer_offsets(&ask, e, faces, [lo, hi]).unwrap();
    for w in [lo, hi] {
        let want = fmath::tan(0.5 * w);
        assert!(
            (r.value - want).abs() <= r.bound,
            "{w}: {r:?} against {want}"
        );
    }
    assert!(r.bound < 0.5 * (fmath::tan(0.5 * hi) - fmath::tan(0.5 * lo)) * (1.0 + 1e-12));
    let one = chamfer_offsets(&ask, e, faces, [lo, lo]).unwrap();
    assert!(close(one.value, fmath::tan(0.5 * lo)) && one.bound <= 1e-14);
    assert_eq!(
        offsets(&ask, e, faces, lo, Some([lo, hi])),
        Some(([r.value; 2], r.bound))
    );
    assert_eq!(offsets(&ask, e, faces, lo, None), None);
    let distances = BlendAsk {
        size: Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(1.0),
            second: Length::from_mm(1.0),
            along: faces[0],
        }),
        ..ask
    };
    assert_eq!(offsets(&distances, e, faces, lo, Some([lo, hi])), None);
}

/// #13911's corners: a plate 2 thick whose top outline is an arc of radius 50 into the
/// corner, then one of radius 40 turning 3.4e-3 degrees further towards the plate, and two
/// equal chamfers 1 on the arcs whose walls are cylinders, turning past #16627's first-order
/// angle (1.15e-3 degrees at the size) but with the shared section over the other chamfer.
/// Their wedges are all square, so the span is a right angle to its rounding, and the
/// over-side bound joins them (the pin's `join_tolerance_deg` with the chamfers' prepared
/// offsets); a chamfer of two distances still turns there.
#[test]
fn equal_chamfers_join_over_past_the_first_order_angle() {
    use crate::size::Chamfer;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::Span;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;
    use std::f64::consts::PI;

    let k = 3.4e-3_f64.to_radians();
    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let a = c1 + (v - c1).rotate(-PI / 3.0);
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let doc = Document::default();
    let segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |q: Point3| {
        body.edges()
            .find(|x| match x.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let top = |c: Point2, turn: f64| {
        let m = c + (v - c).rotate(turn);
        near(Point3::new(m.x, m.y, 2.0))
    };
    let edges = [top(c1, -PI / 6.0), top(c2, PI / 6.0)];
    let side = near(Point3::new(0.0, 0.0, 1.0));
    let corner = body
        .vertices()
        .find(|x| (x.point() - Point3::new(0.0, 0.0, 2.0)).length() < 1e-9)
        .unwrap()
        .id();
    let join = |size: Size| {
        let asks = [BlendAsk {
            edges: edges.to_vec(),
            size,
            section: Section::Chord,
        }];
        let ask_of: BTreeMap<EdgeId, usize> = edges.iter().map(|&x| (x, 0)).collect();
        let mut spans = Spans::new(&asks, &ask_of);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let blended = [(edges[0], &asks[0]), (edges[1], &asks[0])];
        let got = joins_across(&body, corner, blended, side, &mut spans, &mut budget, &stop);
        (got.unwrap(), spans.found)
    };
    let (got, found) = join(Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))));
    assert_eq!(got, Some(Across::Over));
    let [(_, Some([lo, hi]))] = found.as_slice() else {
        panic!("{found:?}")
    };
    assert!(
        (lo - 0.5 * PI).abs() < 1e-12 && (hi - 0.5 * PI).abs() < 1e-12,
        "{lo} {hi}"
    );
    let (got, _) = join(Size::Chamfer(Chamfer::Distances {
        first: Length::from_mm(1.0),
        second: Length::from_mm(1.0),
        along: body.edge(edges[0]).unwrap().fins().next().unwrap().face,
    }));
    assert_eq!(got, None);
}
