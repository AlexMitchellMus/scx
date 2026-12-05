// Written for solidcorex. Apache-2.0.
//! Two rounds meeting at a corner past the face they share (row `PF1144`; the pin's #20359
//! and #20314, `FilletExecutive::refuse_corner_past_its_face` and
//! `fit_size::corner_leaves_face`).
//!
//! The unit box intersected with the torus about z through (0, 0, 0.5), radii 1 and 0.6: its
//! corners where the +x and +y faces meet the torus are at (1, 1, 0.0659) and (1, 1, 0.934),
//! and the torus face ends on the box's bottom and top. At such a corner the ball touching
//! the +x and +y faces and the torus has its contact on the torus at
//! `z = 0.5 - d 0.6 / (0.6 - r)` (`d = sqrt((0.6 - r)^2 - (rho - 1)^2)`,
//! `rho = sqrt(2) (1 - r)`), past the torus face's rim from `r* = 0.0958289` up: the rounds
//! on the x|torus and y|torus edges then have no length on the torus between where their
//! rails leave it and their corner. The pair is refused as too large there, naming `r*` less
//! the fit margin (1000 of the edge's accuracy); the pin names it less 1000 of its edge
//! tolerance.
//!
//! Open (row `PF1144`, ignored test below): the pin builds the pair, the three edges with the
//! upright edge x|y, and a single round, at 0.09 and 0.095, and a single round with or
//! without x|y at 0.1. scx refuses them: the trace past a fitted edge's open end runs on the
//! fit's own continuation (`Geom RunOut`), and the three-edge corner beside the torus is no
//! closed form (`ViaSetback NotPlanar`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// The radius from which the corner's contact with the torus lies past its rim (the pin's
/// closed form, #20314).
const R_STAR: f64 = 0.095_828_866_164_137_94;

/// The low and the high corner.
const LOW: Point3 = Point3::new(1.0, 1.0, 0.0659);
const HIGH: Point3 = Point3::new(1.0, 1.0, 0.934);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The unit box intersected with the torus.
fn box_in_torus() -> Brep {
    let doc = Document::default();
    let bx = scx_make::block(
        &frame([0.0; 3]),
        [1.0, 1.0, 1.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let t = scx_make::torus(
        &frame([0.0, 0.0, 0.5]),
        mm(1.0),
        mm(0.6),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    boolean(&bx, &t, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edges at a corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Which {
    /// The upright edge between the +x and +y faces.
    Xy,
    /// The +x face's edge on the torus.
    XTorus,
    /// The +y face's edge on the torus.
    YTorus,
}

/// The edges `which` at the corner of `body` nearest `near`, each with its accuracy (its
/// recorded accuracy, never less than the body's zone).
fn corner_edges(body: &Brep, near: Point3, which: &[Which]) -> Vec<(EdgeId, f64)> {
    let corner = body
        .vertices()
        .min_by(|a, b| {
            (a.point() - near)
                .length()
                .total_cmp(&(b.point() - near).length())
        })
        .unwrap();
    assert!(
        (corner.point() - near).length() < 1e-3,
        "{:?}",
        corner.point()
    );
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    for e in corner.edges() {
        let other = if e.start().id() == corner.id() {
            e.end()
        } else {
            e.start()
        };
        let o = other.point();
        let kind = if (o.x - 1.0).abs() < 1e-9 && (o.y - 1.0).abs() < 1e-9 {
            Which::Xy
        } else if (o.x - 1.0).abs() < 1e-9 {
            Which::XTorus
        } else {
            Which::YTorus
        };
        if which.contains(&kind) {
            let accuracy = e.accuracy().map_or(zone, |r| r.acc.length().mm().max(zone));
            out.push((e.id(), accuracy));
        }
    }
    assert_eq!(out.len(), which.len(), "{which:?} at {near:?}");
    out
}

/// `which` at the corner nearest `near` rounded by `r`: the blend, or its refusal.
fn round(body: &Brep, near: Point3, which: &[Which], r: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: corner_edges(body, near, which)
            .into_iter()
            .map(|(e, _)| e)
            .collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut PlainCx::new().cx(&Document::default()))
}

/// The fit named by a refusal of `which` at `near` rounded by `r`, checked to be `r*` less
/// the fit margin of one of the corner's rounds (to the bisection's and the balls' solve
/// accuracy, as the pin's test), its site on the torus's rim.
fn refused_fit(body: &Brep, near: Point3, which: &[Which], r: f64) -> f64 {
    let refused = round(body, near, which, r);
    let Err(InsertError::TooLarge { fits, site, .. }) = refused else {
        panic!("{which:?} at {near:?} r {r}: {refused:?}");
    };
    let margins = corner_edges(body, near, which);
    assert!(
        margins
            .iter()
            .any(|(_, acc)| (fits - (R_STAR - 1000.0 * acc)).abs() < 1e-6),
        "{which:?} at {near:?} r {r}: fit {fits}, r* {R_STAR}, margins {margins:?}"
    );
    // where the corner's contact meets the torus face's rim: the box's bottom or top
    let at = site.and_then(|s| s.at).expect("a site");
    let rim = if near.z < 0.5 { 0.0 } else { 1.0 };
    assert!((at.z - rim).abs() < 1e-9, "{at:?}");
    assert!((at.x - at.y).abs() < 1e-6, "{at:?}");
    fits
}

/// #20359: the x|torus and y|torus pair (the upright edge left sharp) past `r*` is refused
/// as too large, naming `r*` less the fit margin, at both corners; below `r*` it is not.
#[test]
fn two_rounds_meeting_past_their_shared_face_s_rim_are_refused_naming_where_the_corner_leaves_it() {
    let body = box_in_torus();
    let which = [Which::XTorus, Which::YTorus];
    for near in [LOW, HIGH] {
        for r in [0.1, 0.0959] {
            refused_fit(&body, near, &which, r);
        }
        // below r* the corner lies on the face: whatever else the blend meets, it is not
        // this refusal
        for r in [0.09, 0.095] {
            let got = round(&body, near, &which, r);
            assert!(
                !matches!(got, Err(InsertError::TooLarge { .. })),
                "{near:?} r {r}: {got:?}"
            );
        }
    }
}

/// The blend of `which` at `near` by `r`, built and a solid.
fn builds(body: &Brep, near: Point3, which: &[Which], r: f64) {
    let done = round(body, near, which, r)
        .unwrap_or_else(|e| panic!("{which:?} at {near:?} r {r}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(
        &done,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert_eq!(report.class, Class::Solid, "{which:?} at {near:?} r {r}");
}

/// #20314 and #20359, the sizes the pin builds: the pair at its named fit, at 0.09 and 0.095;
/// the three edges at 0.09 and 0.095, and refused at 0.0958 and 0.0959 as the pair is; one
/// round, alone or with the upright edge, at 0.1.
#[test]
#[ignore = "Open (row PF1144): the trace past a fitted edge's open end (Geom RunOut) and the three-edge corner beside the torus (ViaSetback NotPlanar)"]
fn the_rounds_below_the_bound_build() {
    use Which::{XTorus, Xy, YTorus};
    let body = box_in_torus();
    for near in [LOW, HIGH] {
        let fit = refused_fit(&body, near, &[XTorus, YTorus], 0.1);
        builds(&body, near, &[XTorus, YTorus], fit);
        for r in [0.09, 0.095] {
            builds(&body, near, &[XTorus, YTorus], r);
            builds(&body, near, &[Xy, XTorus, YTorus], r);
        }
        for r in [0.0958, 0.0959] {
            refused_fit(&body, near, &[Xy, XTorus, YTorus], r);
        }
        for which in [&[XTorus][..], &[XTorus, Xy][..]] {
            builds(&body, near, which, 0.1);
        }
    }
}
