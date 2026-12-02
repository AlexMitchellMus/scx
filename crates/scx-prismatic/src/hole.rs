// Written for solidcorex. Apache-2.0.
//! [`hole`]: a simple, counterbored or countersunk hole, by one revolved tool and one
//! subtraction (research 86 §3.1, task `FE6a`; the pin has no hole feature).
//!
//! The hole is measured from a datum plane: `at`'s origin, its `z` axis pointing into the
//! material along the hole's axis. Diameters and depths are measured from that plane. The
//! tool is the hole's profile (radius, height along the axis) revolved about the axis. It is
//! carried back behind the datum plane to start outside the body (as far as the body's box
//! reaches along the axis) by continuing its first wall, the counterbore's cylinder or the
//! countersink's cone. So the hole meets the entry surface wherever that is, a face tilted
//! to the axis or a curved one included, and the diameters are those on the datum plane. A
//! datum plane inside the body therefore gives that wall continued up to the surface.

use scx_boolean::NoItems;
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::{Turn, revolve};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_record::{ReadError, Record, Sink, Source, WriteError, tags};

use crate::cut::{CutCause, CutError, Order, Quantity, fail, size, span_along, subtract};
use crate::error::Stage;
use crate::exit::Featured;
use crate::params::{Feature, Params};

tags! {
    /// A hole shape's kind, for the parameter record.
    enum ShapeKind: "hole_shape" {
        Simple = 0, "simple";
        Counterbore = 1, "counterbore";
        Countersink = 2, "countersink";
    }
}

tags! {
    /// A hole depth's kind, for the parameter record.
    enum DepthKind: "hole_depth" {
        Blind = 0, "blind";
        Through = 1, "through";
    }
}

/// The hole's walls (lengths in mm, the angle in radians).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Shape {
    /// A cylinder of `diameter`.
    Simple {
        /// The hole's diameter.
        diameter: f64,
    },
    /// A cylinder of `diameter` with a wider cylinder from the datum plane down to
    /// `bore_depth`, whose floor is a flat annulus.
    Counterbore {
        /// The hole's diameter.
        diameter: f64,
        /// The counterbore's diameter, wider than the hole's.
        bore_diameter: f64,
        /// How deep the counterbore goes, shallower than a blind hole's depth.
        bore_depth: f64,
    },
    /// A cylinder of `diameter` with a cone widening to `sink_diameter` at the datum plane.
    Countersink {
        /// The hole's diameter.
        diameter: f64,
        /// The cone's diameter at the datum plane, wider than the hole's.
        sink_diameter: f64,
        /// The cone's included angle, in `(0, pi)`.
        angle: f64,
    },
}

/// How far the hole goes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Depth {
    /// To a flat floor this far below the datum plane (the full depth, counterbore or
    /// countersink included).
    Blind(f64),
    /// Out of the body's far side.
    Through,
}

/// A hole: where, what shape, how deep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hole {
    /// The datum plane's frame: origin on the hole's axis, `z` along the axis into the
    /// material. The frame's `x` axis places the tool's seam.
    pub at: Frame,
    /// The walls.
    pub shape: Shape,
    /// How far.
    pub depth: Depth,
}

impl Record for Hole {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.at.put(w)?;
        let (kind, sizes) = match self.shape {
            Shape::Simple { diameter } => (ShapeKind::Simple, [diameter, 0.0, 0.0]),
            Shape::Counterbore {
                diameter,
                bore_diameter,
                bore_depth,
            } => (
                ShapeKind::Counterbore,
                [diameter, bore_diameter, bore_depth],
            ),
            Shape::Countersink {
                diameter,
                sink_diameter,
                angle,
            } => (ShapeKind::Countersink, [diameter, sink_diameter, angle]),
        };
        w.tag(kind);
        for v in sizes {
            w.f64(v)?;
        }
        match self.depth {
            Depth::Blind(d) => {
                w.tag(DepthKind::Blind);
                w.f64(d)
            }
            Depth::Through => {
                w.tag(DepthKind::Through);
                w.f64(0.0)
            }
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let at = Frame::take(r)?;
        let kind = r.tag::<ShapeKind>()?;
        let (a, b, c) = (r.f64()?, r.f64()?, r.f64()?);
        let shape = match kind {
            ShapeKind::Simple => Shape::Simple { diameter: a },
            ShapeKind::Counterbore => Shape::Counterbore {
                diameter: a,
                bore_diameter: b,
                bore_depth: c,
            },
            ShapeKind::Countersink => Shape::Countersink {
                diameter: a,
                sink_diameter: b,
                angle: c,
            },
        };
        let depth = match r.tag::<DepthKind>()? {
            DepthKind::Blind => Depth::Blind(r.f64()?),
            DepthKind::Through => {
                r.f64()?;
                Depth::Through
            }
        };
        Ok(Self { at, shape, depth })
    }
}

impl Params for Hole {
    const FEATURE: Feature = Feature::Hole;
}

/// The profile (radius, height) of the tool from `-lead` to `end`.
fn profile(
    shape: Shape,
    lead: f64,
    end: f64,
    blind: bool,
    floor: f64,
) -> Result<Vec<(f64, f64)>, CutError> {
    let f = Feature::Hole;
    let bad = |c| fail(f, Stage::Params, c);
    match shape {
        Shape::Simple { diameter } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            Ok(vec![(0.0, -lead), (r, -lead), (r, end), (0.0, end)])
        }
        Shape::Counterbore {
            diameter,
            bore_diameter,
            bore_depth,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rb = 0.5 * size(f, Quantity::BoreDiameter, bore_diameter, floor)?;
            let cb = size(f, Quantity::BoreDepth, bore_depth, floor)?;
            if rb <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            if blind && cb >= end - floor {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![
                (0.0, -lead),
                (rb, -lead),
                (rb, cb),
                (r, cb),
                (r, end),
                (0.0, end),
            ])
        }
        Shape::Countersink {
            diameter,
            sink_diameter,
            angle,
        } => {
            let r = 0.5 * size(f, Quantity::Diameter, diameter, floor)?;
            let rc = 0.5 * size(f, Quantity::SinkDiameter, sink_diameter, floor)?;
            if !(angle.is_finite() && angle > 0.0 && angle < core::f64::consts::PI) {
                return Err(bad(CutCause::Size {
                    what: Quantity::SinkAngle,
                    value: angle,
                }));
            }
            if rc <= r + floor {
                return Err(bad(CutCause::Order(Order::NotWider)));
            }
            let t = scx_num::fmath::tan(0.5 * angle);
            let cone = (rc - r) / t;
            if !(cone.is_finite() && cone > floor) || (blind && cone >= end - floor) {
                return Err(bad(CutCause::Order(Order::NotShallower)));
            }
            Ok(vec![(0.0, 0.0), (rc, 0.0), (r, cone), (r, end), (0.0, end)])
        }
    }
}

/// `body` with the hole cut: one revolved tool, one subtraction, then the contract.
/// The input is unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`](crate::FeatureError::Op) with a [`CutCause`]: a size that is not
/// finite and above the resolution, a counterbore or countersink not wider than the hole or
/// not shallower than a blind depth, and an angle outside `(0, pi)` at [`Stage::Params`]; an
/// unbounded body at [`Stage::Params`]; the tool's refusal at [`Stage::Make`]; the
/// subtraction's at [`Stage::Boolean`], where a hole that removes nothing is
/// [`CutCause::Misses`]. [`FeatureError::Contract`](crate::FeatureError::Contract) when the
/// result fails the contract.
pub fn hole(body: &Brep, hole: &Hole, cx: &mut Cx<'_>) -> Result<Featured<NoItems>, CutError> {
    let t = tool(body, hole, cx)?;
    subtract(Feature::Hole, body, &t, cx)
}

/// The hole's tool against `body`: the revolved profile, reaching across `body`'s box along
/// the axis. [`hole`] subtracts it; a pattern unites many.
pub(crate) fn tool(body: &Brep, hole: &Hole, cx: &Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Hole;
    let floor = cx.doc.resolution().zone().mm();
    let (lead, ahead) = span_along(f, body, hole.at.origin(), hole.at.z(), floor)?;
    let (end, blind) = match hole.depth {
        Depth::Blind(d) => (size(f, Quantity::Depth, d, floor)?, true),
        Depth::Through => (ahead, false),
    };
    let points = profile(hole.shape, lead, end, blind, floor)?;
    let segments = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e.into())))?;
    // The revolve turns about its frame's y axis in its x, y plane: y is the hole's axis and
    // x the seam, so z is x cross y, the hole's y axis reversed.
    let (x, y) = (*hole.at.x(), hole.at.y());
    let place = Frame::new(hole.at.origin(), Vec3::from(-y), x)
        .ok_or_else(|| fail(f, Stage::Params, CutCause::Frame))?;
    revolve(&region, &place, Turn::Full, cx.doc)
        .map(|made| made.body)
        .map_err(|e| fail(f, Stage::Make, CutCause::Make(e)))
}
