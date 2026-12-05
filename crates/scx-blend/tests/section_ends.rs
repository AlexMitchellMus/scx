// Written for solidcorex. Apache-2.0.
//! The pin's section ends (WR-674, WR-706; `fillet_cliff_overflow::section_end`,
//! `section_edge`, `section_end_face`), on its tabbed plate (#2223, #2314): an R25 disc with a
//! tab (sides `x = +-4`, R2 corners, top `y = 280/9 + 2`), extruded 2, its top edges rounded
//! r 0.5. Each R2 corner arc runs on tangentially into a straight top edge that is not asked,
//! so its round ends at its section through each smooth vertex, closed by a flat face from
//! the round's section to the vertex. In scx that end is the End at a smooth vertex
//! ([`scx_blend::EndKind::AtSmooth`]), which the pin's files say ends each corner arc's round
//! on the same planes before the section ends are reached (smlib#124): the same wedges.
//!
//! **Truth (Pappus, the pin's file header).** In each half-plane through a corner's vertical
//! axis (radius `R = 2`) the round removes the corner of the `r x r` square outside the
//! ball's circle, area `A = (1 - pi/4) r^2`, its centroid `c = r (10 - 3 pi) / (3 (4 - pi))`
//! in from each wall, so at `rho = R - c`; the two section planes hold the axis, so the
//! wedge is `A (pi/2) (R - c) = 0.159135839721916`. The two corners' wedges are disjoint.
//! The rim's round ends on the tab's sides at `y = sqrt(609) < 280/9`, clear of them.
//!
//! Ported from the pin's `issue_2223_section_end_trim_at_creases.rs` and
//! `issue_2314_tab_corner_arcs.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const RADIUS: f64 = 0.5;
/// A point on the top rim arc.
const RIM: [f64; 3] = [0.0, -25.0, 2.0];
/// A point on the R2 corner arc at `x > 0`.
const CORNER: [f64; 3] = [3.414_213_56, 32.525_324_7, 2.0];
/// A point on the R2 corner arc at `x < 0`.
const CORNER_L: [f64; 3] = [-3.414_213_56, 32.525_324_7, 2.0];
/// What the rim's round removes alone: the pin's (#2176, the fork's value), not a closed
/// form; the pin's own body measures 1.5e-8 less (its integrator), so it is compared to 1e-7
/// as the pin compares its pairs.
const RIM_REMOVED: f64 = 7.958_672_926_831_696;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The R25 disc with its tab, 2 thick.
fn plate() -> Brep {
    let y = (625.0_f64 - 16.0).sqrt();
    let cy = 280.0 / 9.0;
    let p = Point2::new;
    let segs = vec![
        Segment::arc(p(0.0, 0.0), p(-4.0, y), p(4.0, y), Sense::Forward),
        Segment::line(p(4.0, y), p(4.0, cy)),
        Segment::arc(p(2.0, cy), p(4.0, cy), p(2.0, cy + 2.0), Sense::Forward),
        Segment::line(p(2.0, cy + 2.0), p(-2.0, cy + 2.0)),
        Segment::arc(p(-2.0, cy), p(-2.0, cy + 2.0), p(-4.0, cy), Sense::Forward),
        Segment::line(p(-4.0, cy), p(-4.0, y)),
    ];
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(2.0));
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` with a curve sample nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 256.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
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

/// The wedge one corner arc's round removes (the module docs).
fn pappus() -> f64 {
    let c = RADIUS * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    (1.0 - PI / 4.0) * RADIUS * RADIUS * (PI / 2.0) * (2.0 - c)
}

/// The volume the round of the edges nearest `picks` removes and the result's face count,
/// the result checked a solid.
fn removed(picks: &[[f64; 3]]) -> Result<(f64, usize), InsertError> {
    let b = plate();
    let before = vol(&b);
    let ask = BlendAsk {
        edges: picks.iter().map(|p| edge_near(&b, *p)).collect(),
        size: Size::Radius(Length::from_mm(RADIUS)),
        section: Section::Circle,
    };
    let after = with_cx(|cx| blend(&b, &[ask], cx))?.done.body;
    let report = with_cx(|cx| scx_check::check(&after, cx, Scope::Import).unwrap());
    assert_eq!(report.class, Class::Solid, "{picks:?}: {report:?}");
    Ok((before - vol(&after), after.faces().count()))
}

#[test]
fn the_pappus_wedge_is_the_closed_form() {
    assert!(
        (pappus() - 0.159_135_839_721_916).abs() <= 1e-15,
        "{}",
        pappus()
    );
}

/// Each corner arc alone removes its wedge; its round has a flat end at each section.
#[test]
fn a_corner_arc_alone_removes_its_wedge() {
    for corner in [CORNER, CORNER_L] {
        let (v, faces) = removed(&[corner]).unwrap();
        assert!(
            (v - pappus()).abs() <= 1e-9,
            "{corner:?}: {v} vs {}",
            pappus()
        );
        // the plate's 8 faces, the round and its two flat ends
        assert_eq!(faces, 11, "{corner:?}");
    }
}

/// The rim alone (the pin's value, to its integrator's leak).
#[test]
fn the_rim_alone_removes_the_pins_volume() {
    let (v, faces) = removed(&[RIM]).unwrap();
    assert!((v - RIM_REMOVED).abs() <= 1e-7, "rim {v}");
    assert_eq!(faces, 9);
}

/// #2223: the rim and one corner arc together, either order: the rim's volume and the wedge.
#[test]
fn rim_and_corner_arc_round_together() {
    for picks in [[RIM, CORNER], [CORNER, RIM]] {
        let (v, faces) = removed(&picks).unwrap();
        assert!((v - RIM_REMOVED - pappus()).abs() <= 1e-7, "{picks:?}: {v}");
        assert_eq!(faces, 12, "{picks:?}");
    }
}

/// #2314: both corner arcs, which end on the same section plane `y = 280/9`, each closed by
/// its own round's section; either order, and with the rim.
#[test]
fn both_corner_arcs_round_together() {
    for picks in [[CORNER, CORNER_L], [CORNER_L, CORNER]] {
        let (v, faces) = removed(&picks).unwrap();
        assert!((v - 2.0 * pappus()).abs() <= 1e-9, "{picks:?}: {v}");
        assert_eq!(faces, 14, "{picks:?}");
    }
    let (v, faces) = removed(&[RIM, CORNER, CORNER_L]).unwrap();
    assert!((v - RIM_REMOVED - 2.0 * pappus()).abs() <= 1e-7, "{v}");
    assert_eq!(faces, 15);
}
