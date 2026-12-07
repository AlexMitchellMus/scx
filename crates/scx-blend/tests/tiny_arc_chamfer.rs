// Written for solidcorex. Apache-2.0.
//! A chamfer a micron wide on a concave quarter arc (row `PF1710`, SolidCraft's issue 851
//! part): the extrude 0..10 of a plate whose corner is cut by a quarter circle of radius 21,
//! its top arc edge chamfered `Equal(d)`. The arc runs from a square corner (the plate's
//! long side) into a wall it is tangent to, so the closed-form chord does not take it and the
//! general trace does, from the edge's middle. Its first span there was kept at the least
//! step with a bound of 2.2e-3, which the vertex reach took in, so at `d` of a micron the
//! rib's two ends at the square corner were read as one vertex and the blend refused
//! `Rib { vertex }`. The first span of a leg is now cut to the tolerance (row `PF1613`), and
//! the chamfer builds at every size.
//!
//! The chamfer is the cone about the arc's axis, and its rails are exact: on the top at
//! radius `R + d`, on the wall at `d` down. Its ends: at the square corner the rib from
//! `d` back along the plate's side to `d` down the corner; at the tangent end the top rail
//! leaves through the plate's long top edge, `sqrt(2 R d + d^2)` short of the tangent point.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 21.0;
const TIP: f64 = 62.0 + 1.0 / 6.0;
const H: f64 = 10.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The issue 851 part: a plate `TIP` by `R` whose far top corner is a quarter of the circle
/// of radius `R` about `(TIP, -R)`, extruded `H`.
fn part() -> Brep {
    let x0 = TIP - R;
    let doc = Document::default();
    let sides = vec![
        Segment::line(q(0.0, -R), q(x0, -R)),
        Segment::arc(q(TIP, -R), q(x0, -R), q(TIP, 0.0), Sense::Reversed),
        Segment::line(q(TIP, 0.0), q(0.0, 0.0)),
        Segment::line(q(0.0, 0.0), q(0.0, -R)),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn arc_top(body: &Brep) -> EdgeId {
    let at = Point3::new(TIP - R * FRAC_1_SQRT_2, -R + R * FRAC_1_SQRT_2, H);
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - at).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

#[test]
fn a_micron_chamfer_on_a_concave_arc_builds() {
    let body = part();
    let edge = arc_top(&body);
    for d in [0.0005, 0.001, 0.002, 0.01] {
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let made =
            with_cx(|cx| blend(&body, &[ask], cx)).unwrap_or_else(|e| panic!("chamfer {d}: {e:?}"));
        let b = &made.done.body;
        assert_eq!(b.faces().len(), 7, "chamfer {d}");
        let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "chamfer {d}");
        assert!(
            b.faces().any(|f| matches!(f.surface(), Surface::Cone(_))),
            "chamfer {d}: no cone"
        );
        let x0 = TIP - R;
        let want = [
            Point3::new(x0 - d, -R, H),
            Point3::new(x0, -R, H - d),
            Point3::new(TIP - (2.0 * R * d + d * d).sqrt(), 0.0, H),
            Point3::new(TIP, 0.0, H - d),
        ];
        for w in want {
            let off = b
                .vertices()
                .map(|v| (v.point() - w).length())
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-7, "chamfer {d}: no vertex at {w:?} ({off:e})");
        }
    }
}
