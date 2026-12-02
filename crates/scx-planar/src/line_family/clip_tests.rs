// Written for solidcorex. Apache-2.0.
//! The pin's clip tests (research 81, N class) on one member at a time. Expectations are
//! hand-derived geometry (3-4-5 triangles, axis-aligned edges, exact binary neighbours), not
//! recorded output.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;

use super::bound::{self, Bound};
use super::clip::{Clipped, Frame, Prepared};
use super::phase::{Dyadic, Param};
use super::{Cap, Caps, HatchError, Tally};
use crate::region::Region;
use crate::segment::Segment;

const TOL: f64 = 1e-9;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-15)).unwrap()
}

fn ring(points: &[(f64, f64)]) -> Vec<Segment> {
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    ring(&[(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn plate() -> Region {
    region(rectangle(0.0, 0.0, 40.0, 20.0), vec![])
}

fn interval_contact_region() -> Region {
    region(
        rectangle(0.0, -1.0, 12.0, 1.0),
        vec![rectangle(4.0, -0.5, 6.0, 0.5)],
    )
}

fn circles(centre: Point2, outer: f64, inner: Option<f64>) -> Region {
    region(
        vec![Segment::circle(centre, outer, Sense::Forward)],
        inner
            .into_iter()
            .map(|r| vec![Segment::circle(centre, r, Sense::Reversed)])
            .collect(),
    )
}

fn run<R>(f: impl FnOnce(&mut Tally<'_>) -> R) -> R {
    with(u64::MAX, Caps::default(), f)
}

fn with<R>(limit: u64, caps: Caps, f: impl FnOnce(&mut Tally<'_>) -> R) -> R {
    let mut budget = Budget::new(limit);
    let stop = Stop::new();
    let mut t = Tally::new(caps, &mut budget, &stop);
    f(&mut t)
}

fn x_axis(origin: Point2) -> Frame {
    Frame::new(origin, [1.0, 0.0]).unwrap()
}

fn at(region: &Region, frame: &Frame, offset: f64) -> Clipped {
    run(|t| {
        let prepared = Prepared::new(region, t).unwrap();
        prepared.clip_at(frame, offset, t).unwrap()
    })
}

fn horizontal(region: &Region, y: f64) -> Clipped {
    at(region, &x_axis(p(0.0, 0.0)), y)
}

fn spans(line: &Clipped) -> Vec<(f64, f64)> {
    line.spans().iter().map(|s| (s.start, s.end)).collect()
}

fn assert_spans(line: &Clipped, expected: &[(f64, f64)]) {
    let actual = spans(line);
    assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
    for (&(a, b), &(c, d)) in actual.iter().zip(expected) {
        assert!(a < b);
        assert!(
            (a - c).abs() <= TOL && (b - d).abs() <= TOL,
            "{actual:?} vs {expected:?}"
        );
    }
}

fn inside(line: &Clipped, x: f64) -> bool {
    run(|t| line.contains_strict(x, t)).unwrap()
}

fn param(coefficient: i128, exponent: i32) -> Param {
    run(|t| {
        Dyadic::from_parts(coefficient, exponent, t)
            .unwrap()
            .param(t)
            .unwrap()
    })
}

fn dot(line: &Clipped, i: usize, x: Param) -> Result<Option<f64>, HatchError> {
    run(|t| line.dot(i, x, t))
}

fn dash(line: &Clipped, i: usize, a: Param, b: Param) -> Result<Option<(f64, f64)>, HatchError> {
    run(|t| line.dash(i, a, b, t)).map(|s| s.map(|s| (s.start, s.end)))
}

#[test]
fn frame_uses_a_global_origin_and_normalizes_the_tangent_once() {
    let frame = Frame::new(p(11.0, -7.0), [6.0, 8.0]).unwrap();
    let [ux, uy] = frame.tangent();
    assert!((ux - 0.6).abs() <= TOL && (uy - 0.8).abs() <= TOL);
    let [nx, ny] = frame.normal();
    assert!((nx + 0.8).abs() <= TOL && (ny - 0.6).abs() <= TOL);
    // O + 5 (-0.8, 0.6) + 10 (0.6, 0.8) = (13, 4).
    let a = frame.point(5.0, 10.0).unwrap();
    assert!((a.x - 13.0).abs() <= TOL && (a.y - 4.0).abs() <= TOL);
    let b = frame.point(-5.0, -10.0).unwrap();
    assert!((b.x - 9.0).abs() <= TOL && (b.y + 18.0).abs() <= TOL);
    for bad in [[0.0, 0.0], [f64::NAN, 1.0], [f64::INFINITY, 0.0]] {
        assert!(Frame::new(p(0.0, 0.0), bad).is_err());
    }
}

#[test]
fn conservative_normal_bounds_cover_the_original_vertices_without_rotating_the_origin() {
    let plate = plate();
    run(|t| {
        let prepared = Prepared::new(&plate, t).unwrap();
        let frame = Frame::new(p(11.0, -7.0), [1.0, 1.0]).unwrap();
        let (lo, hi) = prepared.normal_bounds(&frame, t).unwrap();
        // (P - O) . n = (y - x + 18) / sqrt 2 over the four corners.
        let r = core::f64::consts::SQRT_2;
        for h in [18.0 / r, -22.0 / r, -2.0 / r, 38.0 / r] {
            assert!(lo <= h + TOL && hi >= h - TOL);
        }
        // Along the x axis the extremes are exactly 7 and 27: an inward bound is wrong.
        let (lo, hi) = prepared.normal_bounds(&x_axis(p(11.0, -7.0)), t).unwrap();
        assert!(lo <= 7.0 && hi >= 27.0);
    });
}

#[test]
fn outer_boundary_runs_and_vertex_only_tangencies_have_no_ink_or_dots() {
    for y in [0.0, 20.0, -1.0, 21.0] {
        let line = horizontal(&plate(), y);
        assert_spans(&line, &[]);
        for x in [0.0, 10.0, 40.0] {
            assert!(!inside(&line, x));
        }
    }
    let interior = horizontal(&plate(), 10.0);
    assert_eq!(spans(&interior), [(0.0, 40.0)]);
    assert!(!inside(&interior, 0.0) && inside(&interior, 20.0) && !inside(&interior, 40.0));
    let triangle = region(ring(&[(0.0, 0.0), (8.0, 0.0), (4.0, 4.0)]), vec![]);
    let tangent = horizontal(&triangle, 4.0);
    assert_spans(&tangent, &[]);
    assert!(!inside(&tangent, 4.0));
}

#[test]
fn concave_collinear_shelf_and_hole_edge_are_subtracted_from_interior_spans() {
    let outer = [
        (0.0, 0.0),
        (12.0, 0.0),
        (12.0, 8.0),
        (8.0, 8.0),
        (8.0, 4.0),
        (4.0, 4.0),
        (4.0, 8.0),
        (0.0, 8.0),
    ];
    for reverse in [false, true] {
        for shift in [0, 3] {
            let mut pts = outer.to_vec();
            if reverse {
                pts.reverse();
            }
            pts.rotate_left(shift);
            let r = region(ring(&pts), vec![rectangle(1.0, 2.0, 3.0, 4.0)]);
            let line = horizontal(&r, 4.0);
            assert_eq!(spans(&line), [(0.0, 1.0), (3.0, 4.0), (8.0, 12.0)]);
            for x in [0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0] {
                assert!(!inside(&line, x), "boundary or exterior at {x}");
            }
            for x in [0.5, 3.5, 10.0] {
                assert!(inside(&line, x));
            }
        }
    }
}

fn notch() -> Region {
    region(
        ring(&[
            (0.0, 0.0),
            (2.0, 0.0),
            (4.0, 4.0),
            (6.0, 0.0),
            (8.0, 0.0),
            (8.0, 6.0),
            (0.0, 6.0),
        ]),
        vec![],
    )
}

#[test]
fn reflex_tangent_contact_splits_spans_without_a_parity_change() {
    let line = horizontal(&notch(), 4.0);
    assert_eq!(spans(&line), [(0.0, 4.0), (4.0, 8.0)]);
    assert!(inside(&line, 3.0) && !inside(&line, 4.0) && inside(&line, 5.0));
}

#[test]
fn a_representable_skinny_hole_is_not_joined_by_a_geometric_epsilon() {
    // 2^-40 is exact and far above the resolution here; the edges are axis-aligned.
    let width = 1.0 / 1_099_511_627_776.0;
    let r = region(
        rectangle(0.0, 0.0, 8.0, 6.0),
        vec![rectangle(4.0, 2.0, 4.0 + width, 4.0)],
    );
    let line = horizontal(&r, 3.0);
    assert_eq!(spans(&line), [(0.0, 4.0), (4.0 + width, 8.0)]);
    assert!(!inside(&line, 4.0));
    assert!(!inside(&line, 4.0 + width / 2.0));
    assert!(!inside(&line, 4.0 + width));
    assert!(inside(&line, 4.0 - width));
    assert!(inside(&line, 4.0 + 2.0 * width));
}

#[test]
fn a_strictly_negative_rounded_corner_is_not_an_uncertain_contact() {
    // The corner (5, next_down(-5) negated): on this stored tangent its exact normal
    // numerator is negative, though separately enclosed products give [-2^-51, 0]. The
    // nonzero residual excludes the upper zero.
    let top = -(-5.0_f64).next_up();
    let r = region(rectangle(0.0, -5.0, 5.0, top), vec![]);
    let frame = Frame::new(
        p(0.0, 0.0),
        [
            f64::from_bits(0x3fe6_a09e_667f_3bcd),
            f64::from_bits(0x3fe6_a09e_667f_3bcc),
        ],
    )
    .unwrap();
    let line = at(&r, &frame, 0.0);
    assert_spans(&line, &[(0.0, 5.0 * core::f64::consts::SQRT_2)]);
}

#[test]
fn underflowed_product_residual_is_not_an_exact_boundary_contact() {
    // a = (2 - u) 2^-485, b = a / 2, v = 2^-969 - 2^-1021: a b = v + 2^-1075 exactly, and
    // the product's residual rounds to zero, so the vertex (b, v) lies below the line.
    let a = f64::from_bits(0x21af_ffff_ffff_ffff);
    let b = f64::from_bits(0x219f_ffff_ffff_ffff);
    let v = f64::from_bits(0x035f_ffff_ffff_fffe);
    assert_eq!(a, 2.0 * b);
    assert_eq!(a * b, v);
    assert_eq!(scx_num::eft::fma(a, b, -v), 0.0);
    // The product's enclosure stays closed, so v - a b is undecided, not an exact zero.
    let ab = bound::product(a, b).unwrap();
    assert!(!ab.lo_open && !ab.hi_open && ab.lo < v && v < ab.hi);
    let numerator = Bound::point(v).unwrap().sub(ab).unwrap();
    assert_eq!(numerator.sign(), Err(HatchError::Undecided));
    // The pin met this through a rectangle (b, v)..(a, 1); a region that small is below any
    // resolution, so here it never reaches the clip.
    let tiny = Resolution::new(Length::from_mm(1e-300));
    let made = tiny.map(|res| Region::new(rectangle(b, v, a, 1.0), vec![], res));
    assert!(!matches!(made, Some(Ok(_))));
}

#[test]
fn strict_membership_queries_charge_work_even_for_an_empty_clipped_line() {
    let r = region(rectangle(0.0, 0.0, 1.0, 1.0), vec![]);
    let line = horizontal(&r, 2.0);
    assert_spans(&line, &[]);
    let exhausted = Err(HatchError::Exhausted(Exhausted { limit: 0 }));
    assert_eq!(
        with(0, Caps::default(), |t| line.contains_strict(0.0, t)),
        exhausted
    );
}

#[test]
fn non_line_boundaries_are_refused_instead_of_flattened() {
    let arc_top = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(2.0, 0.0), p(4.0, 0.0), p(0.0, 0.0), Sense::Forward),
    ];
    let cubic = vec![
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::cubic(p(8.0, 0.0), p(6.0, 4.0), p(2.0, 4.0), p(0.0, 0.0)),
    ];
    for outer in [arc_top, cubic] {
        let r = region(outer, vec![]);
        let result = run(|t| Prepared::new(&r, t).map(|_| ()));
        assert!(
            matches!(result, Err(HatchError::Boundary { .. })),
            "{result:?}"
        );
    }
    // A circle hole in a polygon is mixed, and refused too.
    let r = region(
        rectangle(-4.0, -4.0, 4.0, 4.0),
        vec![vec![Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed)]],
    );
    let result = run(|t| Prepared::new(&r, t).map(|_| ()));
    assert!(matches!(result, Err(HatchError::Boundary { .. })));
}

#[test]
fn boundary_points_beyond_the_coordinate_limit_are_refused() {
    let r = region(rectangle(0.0, 0.0, 2e5, 1.0), vec![]);
    let result = run(|t| Prepared::new(&r, t).map(|_| ()));
    assert!(matches!(result, Err(HatchError::OutOfRange { .. })));
    let r = circles(p(99_999.0, 0.0), 2.0, None);
    let result = run(|t| Prepared::new(&r, t).map(|_| ()));
    assert!(matches!(result, Err(HatchError::OutOfRange { .. })));
}

#[test]
fn exhausted_input_work_and_event_caps_refuse_instead_of_returning_a_prefix() {
    let plate = plate();
    let input = Caps {
        input_pieces: 3,
        ..Caps::default()
    };
    assert_eq!(
        with(u64::MAX, input, |t| Prepared::new(&plate, t).map(|_| ())),
        Err(HatchError::Cap(Cap::InputPieces))
    );
    assert!(matches!(
        with(0, Caps::default(), |t| Prepared::new(&plate, t).map(|_| ())),
        Err(HatchError::Exhausted(_))
    ));
    let events = Caps {
        events: 1,
        ..Caps::default()
    };
    let result = with(u64::MAX, events, |t| {
        Prepared::new(&plate, t)
            .unwrap()
            .clip_at(&x_axis(p(0.0, 0.0)), 10.0, t)
            .map(|_| ())
    });
    assert_eq!(result, Err(HatchError::Cap(Cap::Events)));
    assert_eq!(spans(&horizontal(&plate, 10.0)), [(0.0, 40.0)]);
}

#[test]
fn tight_dyadic_dot_enclosures_have_one_owner_only_when_wholly_inside() {
    let line = horizontal(&interval_contact_region(), 0.0);
    assert_eq!(spans(&line), [(0.0, 4.0), (6.0, 12.0)]);
    // Each value lies halfway between adjacent doubles; ties go to even.
    for (coefficient, exponent, base, owner) in [
        ((1_i128 << 53) + 1, -53, 1.0, Some(0)),
        ((7_i128 << 51) + 1, -51, 7.0, Some(1)),
        ((5_i128 << 51) + 1, -51, 5.0, None),
    ] {
        let x = param(coefficient, exponent);
        assert_eq!(
            (x.lo(), x.hi(), x.nearest()),
            (base, f64::next_up(base), base)
        );
        for i in 0..2 {
            let expected = (owner == Some(i)).then_some(base);
            assert_eq!(dot(&line, i, x).unwrap(), expected);
        }
    }
    let x = param(-((1_i128 << 53) + 1), -53);
    assert_eq!(
        (x.lo(), x.hi(), x.nearest()),
        (f64::next_down(-1.0), -1.0, -1.0)
    );
    for i in 0..2 {
        assert_eq!(dot(&line, i, x).unwrap(), None);
    }
}

#[test]
fn singleton_dyadic_dots_on_outer_and_hole_contacts_are_excluded() {
    let line = horizontal(&interval_contact_region(), 0.0);
    for c in [0, 4, 6, 12] {
        let x = param(c, 0);
        assert_eq!(x.lo(), x.hi());
        for i in 0..2 {
            assert_eq!(dot(&line, i, x).unwrap(), None);
        }
    }
}

#[test]
fn tight_dot_enclosures_touching_material_and_a_contact_refuse_membership() {
    let r = region(
        rectangle(1.0, -1.0, 12.0, 1.0),
        vec![rectangle(4.0, -0.5, 6.0, 0.5)],
    );
    let line = horizontal(&r, 0.0);
    assert_eq!(spans(&line), [(1.0, 4.0), (6.0, 12.0)]);
    // Exact values just inside material whose tight enclosures reach a contact.
    for (coefficient, exponent, i) in [
        ((1_i128 << 53) + 1, -53, 0),
        ((4_i128 << 52) - 1, -52, 0),
        ((6_i128 << 51) + 1, -51, 1),
        ((12_i128 << 50) - 1, -50, 1),
    ] {
        let x = param(coefficient, exponent);
        assert!(dot(&line, i, x).is_err());
        assert_eq!(dot(&line, 1 - i, x).unwrap(), None);
    }
}

#[test]
fn fractional_contacts_keep_their_enclosure_for_dot_dash_and_window_queries() {
    let r = region(
        ring(&[(0.0, 0.0), (2.0, 0.0), (2.0, 3.0), (1.0, 3.0)]),
        vec![],
    );
    let line = horizontal(&r, 1.0);
    assert_eq!(line.spans().len(), 1);
    // The left edge is y = 3x, so its contact at y = 1 is exactly 1/3.
    let below_third = f64::from_bits(0x3fd5_5555_5555_5555);
    let window = run(|t| line.window(0, t)).unwrap();
    assert!(window.0 <= below_third && window.1 >= 2.0);
    // This value is a tie rounding up to the even neighbour; its enclosure straddles 1/3.
    let contact = param(12_009_599_006_321_323, -55);
    assert_eq!(contact.lo(), below_third);
    assert_eq!(contact.hi(), below_third.next_up());
    assert!(dot(&line, 0, contact).is_err());
    let one = param(1, 0);
    assert_eq!(dot(&line, 0, one).unwrap(), Some(1.0));
    assert!(dash(&line, 0, contact, one).is_err());
    // A covering dash takes the span's own ends.
    let s = dash(&line, 0, param(-1, 0), param(3, 0)).unwrap().unwrap();
    assert_eq!(s, spans(&line)[0]);
}

#[test]
fn positive_dashes_touch_boundaries_without_zero_length_marks_or_hole_bridges() {
    let line = horizontal(&interval_contact_region(), 0.0);
    for (start, end, expected) in [
        (-2, 0, vec![]),
        (4, 6, vec![]),
        (12, 14, vec![]),
        (2, 4, vec![(2.0, 4.0)]),
        (6, 8, vec![(6.0, 8.0)]),
        (3, 7, vec![(3.0, 4.0), (6.0, 7.0)]),
    ] {
        let (a, b) = (param(start, 0), param(end, 0));
        let actual: Vec<_> = (0..2)
            .filter_map(|i| dash(&line, i, a, b).unwrap())
            .collect();
        assert_eq!(actual, expected);
    }
}

#[test]
fn a_positive_exact_dash_with_overlapping_endpoint_enclosures_is_refused() {
    let line = horizontal(&interval_contact_region(), 0.0);
    let a = param(1, 0);
    let b = param((1_i128 << 53) + 1, -53);
    assert_eq!(a.hi(), b.lo());
    assert!(dash(&line, 0, a, b).is_err());
}

#[test]
fn reflex_contact_splits_dashes_and_owns_each_dot_once() {
    let line = horizontal(&notch(), 4.0);
    let (a, b, contact) = (param(3, 0), param(5, 0), param(4, 0));
    for (i, expected) in [(0, (3.0, 4.0)), (1, (4.0, 5.0))] {
        assert_eq!(dash(&line, i, a, b).unwrap(), Some(expected));
        assert_eq!(dot(&line, i, contact).unwrap(), None);
        assert_eq!(dot(&line, i, a).unwrap(), (i == 0).then_some(3.0));
        assert_eq!(dot(&line, i, b).unwrap(), (i == 1).then_some(5.0));
    }
}

#[test]
fn queries_charge_entry_before_invalid_or_empty_span_access() {
    let line = horizontal(&interval_contact_region(), 0.0);
    let empty = horizontal(&interval_contact_region(), 2.0);
    let (a, b) = (param(1, 0), param(2, 0));
    let exhausted = Err(HatchError::Exhausted(Exhausted { limit: 0 }));
    for clipped in [&line, &empty] {
        for i in [0, usize::MAX] {
            assert_eq!(
                with(0, Caps::default(), |t| clipped.window(i, t).map(|_| ())),
                exhausted
            );
            assert_eq!(
                with(0, Caps::default(), |t| clipped.dot(i, a, t).map(|_| ())),
                exhausted
            );
            assert_eq!(
                with(0, Caps::default(), |t| clipped.dash(i, a, b, t).map(|_| ())),
                exhausted
            );
        }
    }
}

fn integer_dots(line: &Clipped) -> Vec<f64> {
    let mut dots = Vec::new();
    for c in -6..=6 {
        for i in 0..line.spans().len() {
            if let Some(x) = dot(line, i, param(c, 0)).unwrap() {
                dots.push(x);
            }
        }
    }
    dots
}

#[test]
fn canonical_disk_has_exact_secants_outer_tangencies_and_misses() {
    let centre = p(2.0, -1.0);
    let disk = circles(centre, 5.0, None);
    let frame = x_axis(centre);
    run(|t| {
        let (lo, hi) = Prepared::new(&disk, t)
            .unwrap()
            .normal_bounds(&frame, t)
            .unwrap();
        assert!(lo <= -5.0 && hi >= 5.0);
    });
    // x^2 + q^2 = 25 about the centre: 3-4-5 triangles.
    for (q, expected, dots) in [
        (
            0.0,
            vec![(-5.0, 5.0)],
            (-4..=4).map(f64::from).collect::<Vec<_>>(),
        ),
        (3.0, vec![(-4.0, 4.0)], (-3..=3).map(f64::from).collect()),
        (-3.0, vec![(-4.0, 4.0)], (-3..=3).map(f64::from).collect()),
        (5.0, vec![], vec![]),
        (-5.0, vec![], vec![]),
        (6.0, vec![], vec![]),
        (-6.0, vec![], vec![]),
    ] {
        let line = at(&disk, &frame, q);
        assert_eq!(spans(&line), expected);
        assert_eq!(integer_dots(&line), dots);
        for (s, &(a, b)) in line.spans().iter().zip(&expected) {
            assert_eq!(frame.point(q, s.start).unwrap(), p(2.0 + a, -1.0 + q));
            assert_eq!(frame.point(q, s.end).unwrap(), p(2.0 + b, -1.0 + q));
        }
    }
}

#[test]
fn canonical_annulus_inner_tangencies_split_strokes_without_a_material_gap() {
    let centre = p(2.0, -1.0);
    let annulus = circles(centre, 5.0, Some(3.0));
    let frame = x_axis(centre);
    for (q, expected, dots) in [
        (0.0, vec![(-5.0, -3.0), (3.0, 5.0)], vec![-4.0, 4.0]),
        (
            3.0,
            vec![(-4.0, 0.0), (0.0, 4.0)],
            vec![-3.0, -2.0, -1.0, 1.0, 2.0, 3.0],
        ),
        (
            -3.0,
            vec![(-4.0, 0.0), (0.0, 4.0)],
            vec![-3.0, -2.0, -1.0, 1.0, 2.0, 3.0],
        ),
        (4.0, vec![(-3.0, 3.0)], vec![-2.0, -1.0, 0.0, 1.0, 2.0]),
        (-4.0, vec![(-3.0, 3.0)], vec![-2.0, -1.0, 0.0, 1.0, 2.0]),
        (5.0, vec![], vec![]),
        (-5.0, vec![], vec![]),
    ] {
        let line = at(&annulus, &frame, q);
        assert_eq!(spans(&line), expected);
        assert_eq!(integer_dots(&line), dots);
        if q.abs() == 3.0 {
            let (a, b, zero) = (param(-1, 0), param(1, 0), param(0, 0));
            for (i, ends) in [(0, (-1.0, 0.0)), (1, (0.0, 1.0))] {
                assert_eq!(dash(&line, i, a, b).unwrap(), Some(ends));
                assert_eq!(dot(&line, i, zero).unwrap(), None);
            }
        }
    }
}

#[test]
fn canonical_circle_sense_and_translation_preserve_all_contacts() {
    for shift in [p(0.0, 0.0), p(11.0, -7.0)] {
        let centre = p(2.0 + shift.x, -1.0 + shift.y);
        for outer_sense in [Sense::Forward, Sense::Reversed] {
            for hole_sense in [Sense::Forward, Sense::Reversed] {
                let r = region(
                    vec![Segment::circle(centre, 5.0, outer_sense)],
                    vec![vec![Segment::circle(centre, 3.0, hole_sense)]],
                );
                let frame = x_axis(centre);
                for (q, expected) in [
                    (0.0, vec![(-5.0, -3.0), (3.0, 5.0)]),
                    (3.0, vec![(-4.0, 0.0), (0.0, 4.0)]),
                    (4.0, vec![(-3.0, 3.0)]),
                    (5.0, vec![]),
                ] {
                    assert_eq!(spans(&at(&r, &frame, q)), expected);
                }
            }
        }
    }
}

#[test]
fn canonical_annulus_near_tangencies_keep_the_gap_contact_and_integer_dots_distinct() {
    let centre = p(2.0, -1.0);
    let annulus = circles(centre, 5.0, Some(3.0));
    let frame = x_axis(centre);
    let delta = 1.0 / 1_073_741_824.0; // 2^-30
    let below_outer = (16.0_f64 + 6.0 * delta - delta * delta).sqrt();
    let below_inner = (6.0_f64 * delta - delta * delta).sqrt();
    let above_outer = (16.0_f64 - 6.0 * delta - delta * delta).sqrt();
    for sign in [-1.0, 1.0] {
        let below = at(&annulus, &frame, sign * (3.0 - delta));
        assert_spans(
            &below,
            &[(-below_outer, -below_inner), (below_inner, below_outer)],
        );
        assert_eq!(
            integer_dots(&below),
            [-4.0, -3.0, -2.0, -1.0, 1.0, 2.0, 3.0, 4.0]
        );
        let tangent = at(&annulus, &frame, sign * 3.0);
        assert_eq!(spans(&tangent), [(-4.0, 0.0), (0.0, 4.0)]);
        let above = at(&annulus, &frame, sign * (3.0 + delta));
        assert_spans(&above, &[(-above_outer, above_outer)]);
        assert_eq!(integer_dots(&above), [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]);
    }
}

#[test]
fn canonical_annulus_uses_the_actual_oblique_frame_and_its_represented_norm() {
    let centre = p(2.0, -1.0);
    let origin = p(-3.0, 4.0);
    let annulus = circles(centre, 5.0, Some(3.0));
    let frame = Frame::new(origin, [3.0, 4.0]).unwrap();
    // The stored tangent's squared norm, from its exact significands, exceeds one.
    let ux_n = 5_404_319_552_844_595_i128;
    let uy_n = 7_205_759_403_792_794_i128;
    assert_eq!(
        frame.tangent(),
        [
            ux_n as f64 / (1_u64 << 53) as f64,
            uy_n as f64 / (1_u64 << 53) as f64
        ]
    );
    let norm_n = ux_n * ux_n + uy_n * uy_n;
    assert!(norm_n > (1_i128 << 106));
    // Independent circle equations, compared within the tolerance only.
    let norm = norm_n as f64 / (1_i128 << 106) as f64;
    let tc = (5.0 * 0.6 - 5.0 * 0.8) / norm;
    let hc = (-5.0 * 0.8 - 5.0 * 0.6) / norm;
    let offset = -5.0;
    let d = offset - hc;
    let outer = (25.0 / norm - d * d).sqrt();
    let inner = (9.0 / norm - d * d).sqrt();
    let line = at(&annulus, &frame, offset);
    assert_spans(&line, &[(tc - outer, tc - inner), (tc + inner, tc + outer)]);
}

#[test]
fn circular_regions_refuse_eccentric_holes_without_radius_snapping() {
    let r = region(
        vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)],
        vec![vec![Segment::circle(p(0.5, 0.0), 1.0, Sense::Reversed)]],
    );
    assert_eq!(
        run(|t| Prepared::new(&r, t).map(|_| ())).unwrap_err(),
        HatchError::EccentricHole
    );
    let r = region(
        vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)],
        vec![
            vec![Segment::circle(p(-2.0, 0.0), 1.0, Sense::Reversed)],
            vec![Segment::circle(p(2.0, 0.0), 1.0, Sense::Reversed)],
        ],
    );
    assert!(matches!(
        run(|t| Prepared::new(&r, t).map(|_| ())),
        Err(HatchError::Boundary { .. })
    ));
    let r = region(
        vec![Segment::circle(p(0.0, 0.0), 5.0, Sense::Forward)],
        vec![rectangle(-1.0, -1.0, 1.0, 1.0)],
    );
    assert!(matches!(
        run(|t| Prepared::new(&r, t).map(|_| ())),
        Err(HatchError::Boundary { .. })
    ));
}
