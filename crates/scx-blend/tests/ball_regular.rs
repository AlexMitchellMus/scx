// Written for solidcorex. Apache-2.0.
//! The rolling ball judged along its whole edge before the trace (row `PF1292`; the pin's
//! `ball_is_regular`, asked of every blend by `refuse_irregular_balls`): a face that curves
//! tighter than the ball, or a ball that folds over itself, anywhere along the edge refuses
//! the round, naming the largest size that is regular along it.
//!
//! - The pin's `wr696_ball_regular.rs`: a ball wider than the pin it rounds (the side's radius
//!   named), and a pin standing on a plate sloped 60 degrees, its foot rounded: the touch arc
//!   is progressive while `(R + r)^2 - r (R + r) / cos a > 0`, zero at
//!   `r = R cos a / (1 - cos a) = 2`; r 2.2 folds (scx built it before PF1292), r 1.8 builds
//!   the fork's volume.
//! - scx's own: one quarter of an elliptic prism's top rim (`a` 10, `b` 6), whose side curves
//!   tightest at the quarter's end, radius `b^2 / a = 3.6`, and loosest at its other end
//!   (`a^2 / b`): a ball of 3.7 to 5 fits the face at the edge's middle and not at its end.
//!   Before PF1292 scx judged the first station only and refused deep in the trace with no
//!   size named (`Rail { NoBox }`); now it names 3.59 as the pin does (3.6 less the fit
//!   margin, by the pin's #2652 cap).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The edge of `b` passing within `1e-2` of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let n = 2000;
                (0..=n).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                    (curve.point(t) - p).length() < 1e-2
                })
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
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

/// Built, a solid.
fn solid(got: Result<Blended, InsertError>) -> Brep {
    let body = got.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    body
}

/// The refusal's offset and the size it names, for a face tighter than the ball.
fn too_tight(got: Result<Blended, InsertError>) -> (f64, f64) {
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::TooTight { offset, fits, .. },
            ..
        })) => (offset, fits),
        Err(e) => panic!("{e:?}"),
        Ok(_) => panic!("built"),
    }
}

/// The pin's `a_ball_wider_than_its_pin_is_refused_naming_the_pin`: a round of 2 on the top
/// rim of a pin of radius `R < 2`. The side curves toward the ball by `1 / R`: refused naming
/// `R` (the pin's comment: "a radius below R fits", its fit R itself).
#[test]
fn a_ball_wider_than_its_pin_is_refused_naming_the_pin() {
    for pin in [1.99, 1.5, 1.0] {
        let c = scx_make::cylinder(
            &frame([0.0; 3]),
            mm(pin),
            mm(10.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let e = edge_at(&c, [0.0, pin, 10.0]);
        let (offset, fits) = too_tight(round(&c, vec![e], 2.0));
        assert!((offset - 2.0).abs() <= 1e-12, "{pin}: {offset}");
        assert!((fits - pin).abs() <= 1e-9 * pin, "{pin}: {fits}");
    }
}

/// The pin's `pin_on_a_slope`: a 40 x 40 x 20 slab rotated 60 degrees about y (its top the
/// plane through the origin square to `(sin a, 0, cos a)`), a pin of radius 2 through it
/// along z.
fn pin_on_a_slope() -> Brep {
    pin_on_a_slope_seamed(0.0)
}

/// [`pin_on_a_slope`] with the pin's seam turned `seam` radians about z from +X.
fn pin_on_a_slope_seamed(seam: f64) -> Brep {
    let doc = Document::default();
    let (sa, ca) = fmath::sin_cos(PI / 3.0);
    let rot = |p: [f64; 3]| Point3::new(ca * p[0] + sa * p[2], p[1], -sa * p[0] + ca * p[2]);
    let f = Frame::new(
        rot([-20.0, -20.0, -20.0]),
        Vec3::new(sa, 0.0, ca),
        Vec3::new(ca, 0.0, -sa),
    )
    .unwrap();
    let slab = scx_make::block(&f, [40.0, 40.0, 20.0].map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (ss, cs) = fmath::sin_cos(seam);
    let pin = scx_make::cylinder(
        &Frame::new(
            Point3::new(0.0, 0.0, -30.0),
            Vec3::Z,
            Vec3::new(cs, ss, 0.0),
        )
        .unwrap(),
        mm(2.0),
        mm(60.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&slab, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The pin's `a_round_at_a_pin_on_a_slope_folds_past_two`: r 2.2 folds, naming the closed
/// form 2 (the pin names 1.99, 2 less its fit margin); r 1.8 builds the fork's volume
/// 32500.37689795169.
#[test]
fn a_round_at_a_pin_on_a_slope_folds_past_two() {
    let b = pin_on_a_slope();
    let e = edge_at(&b, [0.0, 2.0, 0.0]);
    match round(&b, vec![e], 2.2) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::BallFolds { radius, fits, .. },
            ..
        })) => {
            assert!((radius - 2.2).abs() <= 1e-12, "{radius}");
            let fits = fits.unwrap();
            assert!((fits - 2.0).abs() <= 1e-6, "{fits} vs closed form 2");
        }
        got => panic!("{:?}", got.map(|_| ())),
    }
    let v = vol(&solid(round(&b, vec![e], 1.8)));
    assert!((v - 32_500.376_897_951_69).abs() <= 1e-7 * v, "{v}");
}

const A: f64 = 10.0;
const B: f64 = 6.0;
const H: f64 = 8.0;

/// The elliptic prism `x²/A² + y²/B² <= 1`, `0 <= z <= H`, its outline four quarters, and
/// its top rim's first quarter, from `(A, 0)` to `(0, B)`.
fn quarter() -> (Brep, EdgeId) {
    let doc = Document::default();
    let c = Point2::new(0.0, 0.0);
    let ends = [
        Point2::new(A, 0.0),
        Point2::new(0.0, B),
        Point2::new(-A, 0.0),
        Point2::new(0.0, -B),
    ];
    let segs = (0..4)
        .map(|i| {
            Segment::ellipse(
                c,
                Vec2::new(A, 0.0),
                B / A,
                [ends[i], ends[(i + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(H)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let e = edge_at(&body, [A * w, B * w, H]);
    (body, e)
}

/// A ball that fits the side at the quarter's middle but not at its end is refused naming the
/// side's least radius of curvature, `B² / A`, less the fit margin: the side is a NURBS face as
/// wide as the ball along part of the edge only, whose least radius there caps the size named
/// (the pin's #2652 cap in `refuse_irregular_balls`; the pin names 3.59 at r 3.7, and
/// 3.58999999999998 at r 4 and 5); one under it builds the pin's volume.
#[test]
fn a_ball_tighter_than_the_side_toward_the_quarter_s_end_names_its_least_radius() {
    let (body, e) = quarter();
    let least = B * B / A;
    for r in [3.7, 4.0, 5.0] {
        let (offset, fits) = too_tight(round(&body, vec![e], r));
        assert!((offset - r).abs() <= 1e-12, "{r}: {offset}");
        assert!(
            (fits - (least - FIT_MARGIN)).abs() <= 1e-6,
            "{r}: {fits} vs {least} less the fit margin"
        );
    }
    let v = vol(&solid(round(&body, vec![e], 3.5)));
    assert!((v - 1_477.639_193_756_356).abs() <= 1e-7 * v, "{v}");
}

/// The pin's X-pin (#3459, `blend_seam_band.rs`): a 20 x 30 x 30 block at (-20, -15, -15), a
/// pin r 2.5 along +X from (-5, 0, 0), 20 long, joined, and a vertical through hole r 1 at
/// (10, `y`) cut. Half the pin's wall beside the hole at its thinnest is 0.75 at `y` 0 (on both
/// sides) and 0.35 at `y` 0.8 (on one). The opening's top edge, through (11, `y`, z) on the pin.
fn x_pin(y: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let block = scx_make::block(
        &frame([-20.0, -15.0, -15.0]),
        [20.0, 30.0, 30.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let along_x = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let pin = scx_make::cylinder(&along_x, mm(2.5), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let joined = with_cx(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // the hole's seam turned to -X, away from the probe point (the pin turns it there too)
    let hole_frame = Frame::new(Point3::new(10.0, y, -5.0), Vec3::Z, -Vec3::X).unwrap();
    let hole = scx_make::cylinder(&hole_frame, mm(1.0), mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&joined, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let z = (6.25 - y * y).sqrt();
    let e = edge_at(&b, [11.0, y, z]);
    (b, e)
}

/// The X-pin's opening edges: the top one, through (11, `y`, z) on the pin, and the bottom one
/// through (11, `y`, -z).
fn openings(b: &Brep, y: f64, top: bool, bottom: bool) -> Vec<EdgeId> {
    let z = (6.25 - y * y).sqrt();
    [(top, z), (bottom, -z)]
        .into_iter()
        .filter(|(on, _)| *on)
        .map(|(_, z)| edge_at(b, [11.0, y, z]))
        .collect()
}

/// The refusal of a round on the X-pin's openings as a fold: the size it names.
fn folds_naming(b: &Brep, edges: Vec<EdgeId>, r: f64) -> f64 {
    match round(b, edges, r) {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::BallFolds { radius, fits, .. },
            ..
        })) => {
            assert!((radius - r).abs() <= 1e-12, "{r}: {radius}");
            fits.unwrap_or_else(|| panic!("{r}: no size named"))
        }
        got => panic!("{r}: {:?}", got.map(|_| ())),
    }
}

/// The pin's fit margin, which it takes off the size it names (scx names the limit itself).
const FIT_MARGIN: f64 = 0.01;

/// The pin's `rounds_past_an_off_centre_cross_holes_fold_name_the_fold` (#3459): rounds past
/// the off-centre X-pin's fold (its thin wall 0.35 half-thick) are refused as folding, naming
/// the fold (the pin: 0.308, the same less its fit margin), one size at every size asked; the
/// pin's named size and 0.3 build solids. Before the dip pass the scan's stations missed the
/// fold, narrower than their spacing: 0.36 to 1 were refused deep in the trace with no size
/// named (`Rail { Order }`), as on the pin's main (a bare 1001).
#[test]
fn rounds_past_an_off_centre_cross_holes_fold_name_the_fold() {
    let (b, _) = x_pin(0.8);
    let edges = openings(&b, 0.8, true, false);
    let named: Vec<f64> = [0.34, 0.36, 0.5, 1.0]
        .into_iter()
        .map(|r| folds_naming(&b, edges.clone(), r))
        .collect();
    assert!(
        (named[0] - FIT_MARGIN - 0.308).abs() < 5e-3,
        "{named:?} vs the pin's 0.308"
    );
    assert!(
        named.iter().all(|got| (got - named[0]).abs() < 1e-6),
        "one size at every size asked: {named:?}"
    );
    solid(round(&b, edges.clone(), named[0] - FIT_MARGIN));
    solid(round(&b, edges, 0.3));
}

/// The pin's `rounds_past_a_centred_cross_holes_fold_name_the_fold` (#3459): at 0.7 the scan
/// finds the fold at the centred X-pin's thin walls; past the radius where the ball's contacts'
/// offsets touch (0.75) no section is found there and the scan saw nothing (scx's main: `Rail
/// { Order }`, `Stalled`). Every size names what 0.7 names (the pin's 0.6628437646717337 and
/// its fit margin), and the pin's size and 0.6 build solids.
#[test]
fn rounds_past_a_centred_cross_holes_fold_name_the_fold() {
    let (b, _) = x_pin(0.0);
    let edges = openings(&b, 0.0, true, false);
    let at_07 = folds_naming(&b, edges.clone(), 0.7);
    assert!(
        (at_07 - FIT_MARGIN - 0.662_843_764_671_733_7).abs() < 1e-9,
        "{at_07}"
    );
    for r in [0.76, 1.0, 1.2] {
        let got = folds_naming(&b, edges.clone(), r);
        assert!((got - at_07).abs() < 1e-6, "{r}: {got} against {at_07}");
    }
    solid(round(&b, edges.clone(), at_07 - FIT_MARGIN));
    solid(round(&b, edges, 0.6));
}

/// The pin's `both_openings_of_a_cross_hole_name_the_fold`: both openings together are sized
/// as one alone.
#[test]
fn both_openings_of_a_cross_hole_name_the_fold() {
    let (b, _) = x_pin(0.0);
    let centred = folds_naming(&b, openings(&b, 0.0, true, true), 1.0);
    assert!((centred - FIT_MARGIN - 0.6628).abs() < 5e-3, "{centred}");
    let (b, _) = x_pin(0.8);
    let off = folds_naming(&b, openings(&b, 0.8, true, true), 0.5);
    assert!((off - FIT_MARGIN - 0.308).abs() < 5e-3, "{off}");
}

/// `e` of `b` chamfered by `size`, the chord section.
fn chamfer(b: &Brep, e: EdgeId, size: Chamfer) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The two faces of `e` in `b`, in its fins' order.
fn faces_of(b: &Brep, e: EdgeId) -> [FaceId; 2] {
    let f: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
    [f[0], f[1]]
}

/// Unequal offsets roll no ball and are judged by their offsets alone (the pin's
/// constant-radius solver of two radii, check 1; coord test-gaps PF1292): on the top rim of a
/// pin of radius 1.5 at a right angle, an offset of 2 from the side is refused naming the
/// side's radius 1.5, whichever face the first offset is from, and the same offsets the other
/// way round (1 from the side) build; so does an equal chamfer of 1.4, while one of 2 is
/// refused naming 1.5.
#[test]
fn unequal_offsets_tighter_than_the_side_name_its_radius() {
    let c = scx_make::cylinder(
        &frame([0.0; 3]),
        mm(1.5),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let e = edge_at(&c, [0.0, 1.5, 10.0]);
    let side = c
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let [f0, f1] = faces_of(&c, e);
    let top = if f0 == side { f1 } else { f0 };
    let offsets = |from_side: f64, from_top: f64, along: FaceId| {
        let (first, second) = if along == side {
            (from_side, from_top)
        } else {
            (from_top, from_side)
        };
        Chamfer::Offsets {
            first: mm(first),
            second: mm(second),
            along,
        }
    };
    for along in [side, top] {
        let (offset, fits) = too_tight(chamfer(&c, e, offsets(2.0, 1.0, along)));
        assert!((offset - 2.0).abs() <= 1e-12, "{offset}");
        assert!((fits - 1.5).abs() <= 1e-9, "{fits}");
        let v = vol(&solid(chamfer(&c, e, offsets(1.0, 2.0, along))));
        assert!((v - 63.355_451_847_394_16).abs() <= 1e-9 * v, "{v}");
    }
    let v = vol(&solid(chamfer(&c, e, Chamfer::Equal(mm(1.4)))));
    assert!((v - 64.323_062_384_699_84).abs() <= 1e-9 * v, "{v}");
    let (_, fits) = too_tight(chamfer(&c, e, Chamfer::Equal(mm(2.0))));
    assert!((fits - 1.5).abs() <= 1e-9, "{fits}");
}

/// The fold of a round at the pin on a slope lies where the rim crosses -X; with the pin's
/// seam turned just past it either way, the scan's least station sits by the seam and the
/// largest size that works is refined across it, round the closed rim (coord test-gaps
/// PF1292): the same 2 as with the seam away from the fold.
#[test]
fn a_fold_across_a_closed_rim_s_seam_is_refined_round_it() {
    for seam in [0.0, PI + 0.03, PI - 0.03] {
        let b = pin_on_a_slope_seamed(seam);
        let e = edge_at(&b, [0.0, 2.0, 0.0]);
        match round(&b, vec![e], 2.2) {
            Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::BallFolds { radius, fits, .. },
                ..
            })) => {
                assert!((radius - 2.2).abs() <= 1e-12, "{seam}: {radius}");
                let fits = fits.unwrap();
                assert!(
                    (fits - 2.0).abs() <= 1e-6,
                    "{seam}: {fits} vs closed form 2"
                );
            }
            got => panic!("{seam}: {:?}", got.map(|_| ())),
        }
    }
}
