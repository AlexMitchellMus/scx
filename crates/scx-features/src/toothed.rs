// Written for solidcorex. Apache-2.0.
//! [`gear`]: a toothed wheel as the extrusion of a tooth outline (research
//! 86 §3.1, task `FE6c`; the pin has no gears and its spline body is a profile of chords).
//!
//! The construction is shared with FE4's `spline_body` (`solid`): [`scx_make::extrude`] of a [`Region`] bounded by the outline's
//! whole loop ([`scx_teeth::section::outline_loop`]), then the contract:
//!
//! - an outline's lines and arcs (tips, roots, straight flanks, rounds) are extruded exactly,
//!   each to its own plane or cylinder;
//! - an involute flank or a root fillet is not a conic: it is drawn as the cubic spans of a
//!   certified fit within `within` ([`scx_teeth::Piece::draw`]), whose walls `scx_make::extrude`
//!   does not yet make (MK18). Until it does, an outline with such a piece is refused by name,
//!   [`ToothedCause::CurvedPieces`], before anything is drawn; nothing is approximated by
//!   other means.
//!
//! What fills the outline is the caller's [`Fill`]: the part inside it (a gear, a shaft, with
//! an optional bore) or the part outside it (an internal gear, a hub, out to a circle). The
//! outline says which way the teeth point, not which side is material.

use scx_boolean::NoItems;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes};
use scx_check::Contacts;
use scx_make::{MakeError, Span, extrude};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_teeth::gear::InternalGear;
use scx_teeth::section::outline_loop;
use scx_teeth::{Outline, Piece, RackCut, TeethError, ViewError};

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::exit::{Featured, exit};
use crate::params::Feature;

/// What fills a tooth outline.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Fill {
    /// The part inside the outline, with a round bore of this radius through it if given
    /// (a gear, a shaft). The bore lies inside the outline's smallest circle.
    Within {
        /// The bore's radius, in mm.
        bore: Option<f64>,
    },
    /// The part outside the outline, out to a circle of this radius about the axis (an
    /// internal gear, a hub). The circle lies outside the outline's largest circle.
    Around {
        /// The outer radius, in mm.
        outer: f64,
    },
}

/// The teeth of a gear: which wheel's outline.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub enum Teeth<'a> {
    /// An external gear a rack cut ([`scx_teeth::InvoluteRack::cut`]).
    External(&'a RackCut),
    /// An internal gear ([`scx_teeth::InvoluteRack::internal`]); its outline is its spaces'
    /// opening, so its [`Fill`] is usually [`Fill::Around`].
    Internal(&'a InternalGear),
}

/// A gear body: the wheel's outline extruded along `frame`'s z axis from `0` to `width`.
#[derive(Debug, Clone, Copy)]
pub struct Gear<'a> {
    /// The wheel.
    pub teeth: Teeth<'a>,
    /// What fills it.
    pub fill: Fill,
    /// The frame whose x, y plane the outline lies in, its origin on the axis.
    pub frame: Frame,
    /// The face width along the axis, in mm (above the document's resolution).
    pub width: f64,
    /// How closely the curved flanks are drawn, in mm: the distance bound of each cubic span
    /// from the exact curve.
    pub within: f64,
}

/// A number the feature was given, for the causes that name it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Measure {
    /// The width of the body.
    Width,
    /// The aim of the curve drawing.
    Within,
    /// The bore's radius.
    Bore,
    /// The outer radius.
    Outer,
}

impl Measure {
    const fn name(self) -> &'static str {
        match self {
            Self::Width => "width",
            Self::Within => "within",
            Self::Bore => "bore",
            Self::Outer => "outer",
        }
    }
}

/// Why a toothed body was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ToothedCause {
    /// A number that is not finite and above the bound it must pass (the document's
    /// resolution zone for a length, 0 for the aim). [`ErrorKind::Refused`].
    Size {
        /// Which number.
        what: Measure,
        /// What was given.
        value: f64,
    },
    /// The gear's own numbers have no outline (a refusal of [`scx_teeth`]).
    Teeth(TeethError),
    /// The outline has involute or fillet pieces, whose cubic walls `extrude` does not make
    /// yet (MK18). [`ErrorKind::Unsupported`].
    CurvedPieces {
        /// How many pieces of one tooth are curves.
        count: usize,
    },
    /// The outline could not be drawn as profile segments within the aim.
    View(ViewError),
    /// The profile or the extrusion was refused, with the constructor's own cause (a bore or
    /// an outer circle that meets the outline is the planar layer's `Region` refusal).
    Make(MakeError),
}

impl Caused for ToothedCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Size { .. } => ErrorKind::Refused,
            Self::CurvedPieces { .. } => ErrorKind::Unsupported,
            Self::Teeth(e) => e.kind(),
            Self::View(e) => e.kind(),
            Self::Make(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Size { what, .. } => what.name(),
            Self::CurvedPieces { .. } => "curved_pieces",
            Self::Teeth(_) => "teeth",
            Self::View(_) => "view",
            Self::Make(e) => e.name(),
        }
    }
}

type ToothedError = FeatureError<ToothedCause>;

/// A toothed body and what is known of how close it is to the exact outline.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ToothedBody {
    /// The body, proved by the contract.
    pub body: Featured<NoItems>,
    /// An upper bound of the distance, at the same parameter, between the body's outline and
    /// the exact one turned the same way: 0 while only outlines of lines and arcs are made.
    pub bound: f64,
    /// The count of teeth.
    pub teeth: u32,
    /// The segments of one tooth's profile (each a line or an arc).
    /// The body has `teeth * segments` walls and two caps (and one more wall for a bore, or
    /// the outer circle).
    pub segments: usize,
}

/// The body of `gear`, then the contract: the gear's outline extruded, `width` long.
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`ToothedCause`]: a size that is not a size
/// (`Stage::Params`); the wheel's outline refused ([`ToothedCause::Teeth`]), the outline not
/// drawn within the aim ([`ToothedCause::View`]) or the profile or extrusion refused
/// ([`ToothedCause::Make`]) at `Stage::Make`. [`FeatureError::Contract`] when the result
/// fails the contract.
pub fn gear(gear: &Gear<'_>, cx: &mut Cx<'_>) -> Result<ToothedBody, ToothedError> {
    let outline = match gear.teeth {
        Teeth::External(cut) => cut.outline(),
        Teeth::Internal(internal) => internal.outline(),
    }
    .map_err(|e| fail(Feature::Gear, Stage::Make, ToothedCause::Teeth(e)))?;
    toothed(
        Feature::Gear,
        &outline,
        gear.fill,
        &gear.frame,
        [gear.width, gear.within],
        cx,
    )
}

fn fail(feature: Feature, stage: Stage, cause: ToothedCause) -> ToothedError {
    FeatureError::Op {
        step: StepName::new(feature, stage),
        cause,
    }
}

/// `value` as a number above `floor`.
fn above(feature: Feature, what: Measure, value: f64, floor: f64) -> Result<f64, ToothedError> {
    if value.is_finite() && value > floor {
        Ok(value)
    } else {
        Err(fail(
            feature,
            Stage::Params,
            ToothedCause::Size { what, value },
        ))
    }
}

/// The one construction: the outline's loop with its fill, extruded.
pub(crate) fn toothed(
    feature: Feature,
    outline: &Outline,
    fill: Fill,
    frame: &Frame,
    [width, within]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<ToothedBody, ToothedError> {
    let floor = cx.doc.resolution().zone().mm();
    let width = above(feature, Measure::Width, width, floor)?;
    let within = above(feature, Measure::Within, within, 0.0)?;
    let fill = match fill {
        Fill::Within { bore } => Fill::Within {
            bore: bore
                .map(|r| above(feature, Measure::Bore, r, floor))
                .transpose()?,
        },
        Fill::Around { outer } => Fill::Around {
            outer: above(feature, Measure::Outer, outer, floor)?,
        },
    };
    let curved = outline
        .tooth()
        .iter()
        .filter(|p| !matches!(p, Piece::Segment(_)))
        .count();
    if curved > 0 {
        return Err(fail(
            feature,
            Stage::Params,
            ToothedCause::CurvedPieces { count: curved },
        ));
    }
    let make = |cause: ToothedCause| fail(feature, Stage::Make, cause);
    let (body, bound, segments, work) =
        solid(outline, fill, frame, [width, within], cx).map_err(|e| match e {
            SolidError::View(e) => make(ToothedCause::View(e)),
            SolidError::Make(e) => make(ToothedCause::Make(e)),
        })?;
    let changes = Changes::made(&body);
    let done = Done::new(body, changes, Report::empty(work));
    let body = exit(feature, done, cx, Contacts::Refused)?;
    Ok(ToothedBody {
        body,
        bound,
        teeth: outline.teeth(),
        segments,
    })
}

/// Why [`solid`] made no body.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SolidError {
    View(ViewError),
    Make(MakeError),
}

/// The one builder of a toothed solid, shared by [`gear`] and FE4's `spline_body`: the
/// outline's whole loop (each tooth turned by the exact turn) with the fill, extruded along
/// `frame`'s z axis from 0 to `width`. Sizes are the caller's to have checked. Returns the body,
/// the outline's bound, the segments of one tooth and the work counted.
pub(crate) fn solid(
    outline: &Outline,
    fill: Fill,
    frame: &Frame,
    [width, within]: [f64; 2],
    cx: &Cx<'_>,
) -> Result<(Brep, f64, usize, u64), SolidError> {
    let mut budget = cx.budget();
    let ring =
        outline_loop(outline, 0.0, within, &mut budget, cx.stop).map_err(SolidError::View)?;
    let segments = ring.segments.len() / outline.teeth() as usize;
    let circle = |radius: f64| Segment::circle(Point2::new(0.0, 0.0), radius, Sense::Forward);
    let region = match fill {
        Fill::Within { bore } => Region::new(
            ring.segments,
            bore.map_or_default(|r| vec![vec![circle(r)]]),
            cx.doc.resolution(),
        ),
        Fill::Around { outer } => Region::new(
            vec![circle(outer)],
            vec![ring.segments],
            cx.doc.resolution(),
        ),
    }
    .map_err(|e| SolidError::Make(e.into()))?;
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(width));
    let body = extrude(&region, frame, span, cx.doc)
        .map_err(SolidError::Make)?
        .body;
    Ok((body, ring.bound, segments, budget.used()))
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::cast_precision_loss
)]
mod tests {
    use core::f64::consts::PI;

    use crate::error::{FeatureError, Stage};
    use crate::params::Feature;
    use crate::toothed::{Fill, Measure, ToothedBody, ToothedCause, toothed};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_mass::{MassSpec, RelAccuracy, mass};
    use scx_num::budget::{Budget, Stop};
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::Segment;
    use scx_surface::Surface;
    use scx_teeth::straight::{Serration, StraightHub, StraightSpline, TipCorner};
    use scx_teeth::{Outline, Piece};

    /// A straight outline's body through the shared builder, as FE4 and `gear` reach it.
    #[derive(Clone, Copy)]
    struct SplineBody<'a> {
        outline: &'a Outline,
        fill: Fill,
        frame: Frame,
        width: f64,
        within: f64,
    }

    fn spline_body(s: &SplineBody<'_>, cx: &mut Cx<'_>) -> Out {
        toothed(
            Feature::SplineBody,
            s.outline,
            s.fill,
            &s.frame,
            [s.width, s.within],
            cx,
        )
    }

    type Out = Result<ToothedBody, FeatureError<ToothedCause>>;

    fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        f(&mut cx)
    }

    fn plain() -> Frame {
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    fn tilted() -> Frame {
        Frame::new(
            Point3::new(125.0, -212.0, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap()
    }

    /// The result run twice, the same body both times.
    fn twice(f: impl Fn(&mut Cx<'_>) -> Out) -> Out {
        let (a, b) = (run(&f), run(&f));
        if let (Ok(a), Ok(b)) = (&a, &b) {
            assert!(a.body.body.body().same_content(b.body.body.body()));
            assert_eq!(a.bound, b.bound);
        }
        a
    }

    fn volume(b: &Brep, about: Point3) -> (f64, f64) {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(about);
        let m = mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        (m.volume, m.error.volume)
    }

    /// `1/2 integral (x dy - y dx)` along an exact line or arc, counter-clockwise positive.
    fn green(s: &Segment) -> f64 {
        match *s {
            Segment::Line { start, end } => 0.5 * (start.x * end.y - start.y * end.x),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, w) = (
                    (start.x - centre.x, start.y - centre.y),
                    (end.x - centre.x, end.y - centre.y),
                );
                let r = 0.5 * (fmath::hypot(u.0, u.1) + fmath::hypot(w.0, w.1));
                let (ta, tb) = (fmath::atan2(u.1, u.0), fmath::atan2(w.1, w.0));
                let mut sweep = sense.sign() * (tb - ta);
                if sweep < 0.0 {
                    sweep += 2.0 * PI;
                }
                let sweep = sense.sign() * sweep;
                0.5 * (r * r * sweep
                    + r * (centre.x * (fmath::sin(ta + sweep) - fmath::sin(ta))
                        - centre.y * (fmath::cos(ta + sweep) - fmath::cos(ta))))
            }
            _ => panic!("not a line or an arc"),
        }
    }

    /// The exact area of an outline of lines and arcs: the tooth's Green integral, turned `z`
    /// times (the integral is invariant under the turn).
    fn exact_area(o: &Outline) -> f64 {
        let tooth: f64 = o
            .tooth()
            .iter()
            .map(|p| match p {
                Piece::Segment(s) => green(s),
                _ => panic!("a curved piece"),
            })
            .sum();
        f64::from(o.teeth()) * tooth
    }

    fn circle_area(r: f64) -> f64 {
        PI * r * r
    }

    /// Counts of the body's faces by what they are on, and the total.
    fn faces_by(b: &Brep) -> (usize, usize, usize, usize) {
        let (mut plane, mut cyl, mut other, mut all) = (0, 0, 0, 0);
        for f in b.faces() {
            all += 1;
            match f.surface() {
                Surface::Plane(_) => plane += 1,
                Surface::Cylinder(_) => cyl += 1,
                _ => other += 1,
            }
        }
        (plane, cyl, other, all)
    }

    fn straight() -> StraightSpline {
        StraightSpline {
            teeth: 6,
            major_diameter: 20.0,
            minor_diameter: 16.0,
            tooth_width: 3.0,
            root_round: 0.5,
            tip: TipCorner::Round { radius: 0.4 },
        }
    }

    /// A straight spline's body: its area is the exact Green integral, so the volume is that
    /// times the width; the tooth count is the faces over the walls of a tooth.
    #[test]
    fn a_straight_spline_body_has_the_exact_area_and_its_teeth_in_its_faces() {
        let outline = straight().outline().unwrap();
        let area = exact_area(&outline);
        let per_tooth = outline.tooth().len();
        for (frame, bore) in [(plain(), None), (tilted(), Some(3.0))] {
            let width = 7.5;
            let made = twice(|cx| {
                spline_body(
                    &SplineBody {
                        outline: &outline,
                        fill: Fill::Within { bore },
                        frame,
                        width,
                        within: 1e-6,
                    },
                    cx,
                )
            })
            .unwrap();
            assert!(
                made.bound < 1e-12,
                "lines and arcs are exact: {}",
                made.bound
            );
            let truth = (area - bore.map_or(0.0, circle_area)) * width;
            let (v, err) = volume(made.body.body.body(), frame.origin());
            let far = 8.0 * f64::EPSILON * (frame.origin() - Point3::ORIGIN).length() * area;
            assert!(
                (v - truth).abs() <= 1e-9 * truth + err + far,
                "{v} against {truth}"
            );
            assert_eq!(made.teeth, 6);
            assert_eq!(made.segments, per_tooth);
            let (plane, cyl, other, all) = faces_by(made.body.body.body());
            assert_eq!(other, 0, "no curved flank: lines and arcs only");
            let bored = usize::from(bore.is_some());
            assert_eq!(all, 2 + 6 * per_tooth + bored);
            assert_eq!(
                (all - 2 - bored) / made.segments,
                6,
                "the teeth, from the faces"
            );
            let lines = outline
                .tooth()
                .iter()
                .filter(|p| matches!(p, Piece::Segment(Segment::Line { .. })))
                .count();
            assert_eq!(plane, 2 + 6 * lines);
            assert_eq!(cyl, 6 * (per_tooth - lines) + bored);
        }
    }

    /// A serration, and a hub: the part outside its opening, out to a circle, is the circle's
    /// area less the opening's.
    #[test]
    fn a_serration_and_a_hub_fill_either_side() {
        let shaft = Serration {
            teeth: 12,
            major_diameter: 30.0,
            minor_diameter: 26.0,
            flank_angle: 40.0,
            tip: TipCorner::Chamfer { size: 0.4 },
            root_round: 0.0,
        }
        .outline()
        .unwrap();
        let a = exact_area(&shaft);
        let made = twice(|cx| {
            spline_body(
                &SplineBody {
                    outline: &shaft,
                    fill: Fill::Within { bore: None },
                    frame: plain(),
                    width: 4.0,
                    within: 1e-6,
                },
                cx,
            )
        })
        .unwrap();
        let (v, e) = volume(made.body.body.body(), Point3::ORIGIN);
        assert!((v - 4.0 * a).abs() <= 1e-9 * v + e);
        assert_eq!((faces_by(made.body.body.body()).3 - 2) / made.segments, 12);

        let hub = StraightHub {
            teeth: 6,
            major_diameter: 20.2,
            minor_diameter: 16.0,
            space_width: 3.2,
            root_round: 0.3,
            tip_round: 0.2,
        }
        .outline()
        .unwrap();
        let opening = exact_area(&hub);
        let made = twice(|cx| {
            spline_body(
                &SplineBody {
                    outline: &hub,
                    fill: Fill::Around { outer: 15.0 },
                    frame: tilted(),
                    width: 12.0,
                    within: 1e-6,
                },
                cx,
            )
        })
        .unwrap();
        let (v, e) = volume(made.body.body.body(), tilted().origin());
        let truth = 12.0 * (circle_area(15.0) - opening);
        assert!(
            (v - truth).abs() <= 1e-9 * truth + e + 1e-9,
            "{v} against {truth}"
        );
        let (_, _, other, all) = faces_by(made.body.body.body());
        assert_eq!(other, 0);
        assert_eq!(
            all,
            2 + 6 * made.segments + 1,
            "the outer circle is one wall"
        );
    }

    /// Every refusal by its cause and its stage.
    #[test]
    fn refusals_name_their_cause() {
        let outline = straight().outline().unwrap();
        let go = |fill, width: f64, within: f64| {
            run(|cx| {
                spline_body(
                    &SplineBody {
                        outline: &outline,
                        fill,
                        frame: plain(),
                        width,
                        within,
                    },
                    cx,
                )
            })
        };
        let size = |r: Out, what: Measure| match r {
            Err(FeatureError::Op {
                step,
                cause: ToothedCause::Size { what: w, .. },
            }) => {
                assert_eq!(w, what);
                assert_eq!(step.stage, Stage::Params);
            }
            other => panic!("{other:?}"),
        };
        let ok = Fill::Within { bore: None };
        size(go(ok, 0.0, 1e-6), Measure::Width);
        size(go(ok, f64::NAN, 1e-6), Measure::Width);
        size(go(ok, -1.0, 1e-6), Measure::Width);
        size(go(ok, 1.0, 0.0), Measure::Within);
        size(go(ok, 1.0, f64::INFINITY), Measure::Within);
        size(
            go(Fill::Within { bore: Some(0.0) }, 1.0, 1e-6),
            Measure::Bore,
        );
        size(
            go(Fill::Around { outer: f64::NAN }, 1.0, 1e-6),
            Measure::Outer,
        );
        // A bore wider than the roots, and a rim inside the tips: the planar layer's refusal.
        for fill in [
            Fill::Within { bore: Some(9.0) },
            Fill::Around { outer: 9.0 },
        ] {
            match go(fill, 1.0, 1e-6) {
                Err(FeatureError::Op {
                    step,
                    cause: ToothedCause::Make(e),
                }) => {
                    assert_eq!(step.stage, Stage::Make);
                    assert_eq!(e.kind(), ErrorKind::Refused);
                }
                other => panic!("{other:?}"),
            }
        }
    }
}
