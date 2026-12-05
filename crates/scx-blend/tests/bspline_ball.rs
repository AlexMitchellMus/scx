// Written for solidcorex. Apache-2.0.

//! A round whose ball is as wide as a NURBS face it rolls on, where that face is not a
//! cylinder or torus (pin #2652, `issue_2652_ball_on_a_bspline_round.rs`).
//!
//! The part is a 10 x 10 x 6 block (z from -6 to 0) whose upright edge at (10, 10) is a
//! quarter round of radius 2 about (8, 8), its face made a NURBS surface.
//! - **Along the whole edge.** The wall's control point at z = -4 in the middle of its turn
//!   is pushed out 0.5 along the diagonal. The wall is then no cylinder, but its top span
//!   (z from -3 to 0) still is exactly. The top outline rounded 2 is the ball's piece about
//!   (8, 8, -2), and the part is the same as on the exact cylinder.
//! - **Along part of the edge.** A control point just under the top edge, in the first half
//!   of the turn, is pushed out: the wall's radius across the top edge is 2 over part of it
//!   only. Refused (`OffsetCollapses`), naming the face's least radius across the edge less
//!   the fit margin: just under 2, as the push twists the wall a little there.
//! - **Nowhere.** The bulged wall at 1.5 rounds as the exact cylinder's block does.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_8};
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, InsertError, PlanError, Size, TraceError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The block with its upright quarter round about (8, 8).
fn block() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
        Segment::arc(p(8.0, 8.0), p(10.0, 8.0), p(8.0, 10.0), Sense::Forward),
        Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-6.0), Length::from_mm(0.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The block with its round wall a NURBS surface: `turn` knots inserted across its turn and
/// `height` knots up its height (each a share of the face's box), then the control point
/// nearest `at` moved by `by`.
fn bulged(turn: &[f64], height: &[f64], at: Point3, by: [f64; 3]) -> Brep {
    let body = block();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let b = wall.uv_box().unwrap();
    let mut image: NurbsSurface<3> = wall.surface().to_nurbs(&b).unwrap();
    // which parameter runs up the wall
    let s = Surface::Nurbs(Arc::new(image.clone()));
    let up = (s.point(Point2::new(b.x_max(), b.y_min())).z
        - s.point(Point2::new(b.x_min(), b.y_min())).z)
        .abs()
        > 1.0;
    let (axis_up, axis_turn) = if up {
        (ParamAxis::U, ParamAxis::V)
    } else {
        (ParamAxis::V, ParamAxis::U)
    };
    let share = |axis: ParamAxis, f: f64| match axis {
        ParamAxis::U => b.x_min() + (b.x_max() - b.x_min()) * f,
        ParamAxis::V => b.y_min() + (b.y_max() - b.y_min()) * f,
    };
    for &f in turn {
        image = image
            .insert_knot(axis_turn, share(axis_turn, f), 1)
            .unwrap();
    }
    for &f in height {
        image = image.insert_knot(axis_up, share(axis_up, f), 1).unwrap();
    }
    let net = image.points();
    let (rows, cols) = (net.rows().len(), net.rows().next().unwrap().len());
    let mut points = net.points().to_vec();
    // the nearest control point off the net's boundary, so the face keeps its edges
    let pick = (0..points.len())
        .filter(|i| {
            let (r, c) = (i / cols, i % cols);
            r > 0 && r + 1 < rows && c > 0 && c + 1 < cols
        })
        .min_by(|&i, &j| {
            let d = |k: usize| {
                let q = points[k];
                (Point3::new(q[0], q[1], q[2]) - at).length()
            };
            d(i).total_cmp(&d(j))
        })
        .unwrap();
    for (q, d) in points[pick].iter_mut().zip(by) {
        *q += d;
    }
    let image = image
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let id = wall.id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The block whose wall bulges at its bottom, its top span the exact quarter round.
fn bulged_below() -> Brep {
    let d = 0.5 * FRAC_1_SQRT_2;
    bulged(
        &[],
        &[1.0 / 6.0, 1.0 / 3.0, 0.5],
        Point3::new(10.0, 10.0, -4.0),
        [d, d, 0.0],
    )
}

/// The edges of the top outline.
fn top_outline(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z.abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// One call rounding `edges` at `r`.
fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
    let body = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    Ok(body)
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume removed from `part` by rounding its top outline at `r`, against the same on the
/// exact block.
fn removed(part: &Brep, r: f64) -> (f64, f64) {
    let exact = block();
    let want = mass(&exact) - mass(&round(&exact, top_outline(&exact), r).unwrap());
    let got = round(part, top_outline(part), r).unwrap_or_else(|e| panic!("{e:?}"));
    (mass(part) - mass(&got), want)
}

/// Along the whole top edge the wall is as wide as the ball: its round is the ball's piece,
/// and the volume removed is the exact block's.
#[test]
fn the_round_over_a_nurbs_round_of_its_radius_is_the_ball_s_piece() {
    let part = bulged_below();
    let (got, want) = removed(&part, 2.0);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// Along part of the top edge only: refused, naming the least radius less the fit margin.
#[test]
fn a_ball_as_wide_as_the_nurbs_along_part_of_the_edge_is_refused_with_its_fit() {
    // a point a quarter of the way round, clear of the columns that keep the wall tangent
    // to its neighbours at the turn's ends, pushed out along its radius
    let (c, s) = (fmath::cos(FRAC_PI_8), fmath::sin(FRAC_PI_8));
    let turn: Vec<f64> = (1..8).map(|i| f64::from(i) / 8.0).collect();
    let part = bulged(
        &turn,
        &[11.0 / 12.0],
        Point3::new(8.0 + 2.0 * c, 8.0 + 2.0 * s, -0.5),
        [1e-3 * c, 1e-3 * s, 0.0],
    );
    let got = round(&part, top_outline(&part), 2.0);
    match got {
        Err(InsertError::Plan(PlanError::Trace {
            cause: TraceError::OffsetCollapses { fits, .. },
            ..
        })) => assert!(fits < 2.0 && fits > 1.98, "{fits}"),
        got => panic!("{got:?}"),
    }
}

/// Narrower than the wall everywhere: the round is the exact block's.
#[test]
fn a_ball_narrower_than_the_nurbs_round_rolls_as_on_the_cylinder() {
    let part = bulged_below();
    let (got, want) = removed(&part, 1.5);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}
