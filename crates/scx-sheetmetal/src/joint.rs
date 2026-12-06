// Written for solidcorex. Apache-2.0.
//! Where a sheet's panels meet: joints (bends, seams, rips), the reliefs cut where bends meet,
//! and the cuts that cross a joint. Plain data; [`Sheet::new`](crate::Sheet::new) checks it.

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;

use crate::outline::Outline;

use crate::sheet::{JointId, PanelId};
use scx_planar::Segment;

/// Where a joint lies on one of its panels: a straight line in the panel's parameters, through
/// `origin` along the unit `dir`. The two anchors of a joint are the same line on the sheet,
/// and the `a` panel's material lies on the left of it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Anchor {
    /// The panel.
    pub panel: PanelId,
    /// The line's origin, in the panel's parameters.
    pub origin: Point2,
    /// The line's direction: unit, within 1e-9 of length 1.
    pub dir: Vec2,
}

/// Two panels meeting along a line.
#[derive(Debug, Clone, PartialEq)]
pub struct Joint {
    /// Where it lies on its first panel, whose material is on the left.
    pub a: Anchor,
    /// Where it lies on its second panel.
    pub b: Anchor,
    /// What it is.
    pub kind: JointKind,
}

/// What a joint is.
#[derive(Debug, Clone, PartialEq)]
pub enum JointKind {
    /// The sheet runs on from one panel to the other round a bend.
    Bend(Bend),
    /// The sheet runs on from one panel into the next with no bend between: where a roll
    /// meets a flat panel or another roll tangent to it.
    Seam,
    /// The panels are cut apart along their shared edge (see [`Rip`]).
    Rip(Rip),
}

/// Which way a bend turns. Replaces the pin's `toward_material: bool`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BendSide {
    /// The bend turns toward the material side of the sheet, so the sheet runs round the
    /// outside of the bend.
    TowardMaterial,
    /// The bend turns away from the material side: the sheet runs round the inside.
    AwayFromMaterial,
}

/// A bend between two panels.
#[derive(Debug, Clone, PartialEq)]
pub struct Bend {
    /// How far the sheet turns, in radians: more than 0 and at most a half turn.
    pub angle: f64,
    /// The inside radius: 0 or more.
    pub radius: Length,
    /// Which way it turns.
    pub side: BendSide,
    /// What the anchors mark on the panels.
    pub datum: Datum,
    /// The bend zone along the joint.
    pub ends: ZoneEnds,
    /// What each panel keeps beyond the zone's ends, between its anchor and where the bend
    /// would start: `(a, b)`.
    pub tails: (Tail, Tail),
    /// What is cut at each of the zone's ends, `(start, end)` along the joint.
    pub relief: (Relief, Relief),
}

impl Bend {
    /// How far each anchor lies from its panel's tangent line, toward the other panel: 0 at a
    /// tangent line, `(R + T) tan(θ / 2)` at the virtual sharp of a bend toward the material
    /// and `R tan(θ / 2)` of one away from it. Infinite for a half turn at the sharp, which
    /// [`Sheet::new`](crate::Sheet::new) refuses.
    #[must_use]
    pub fn setback(&self, thickness: Length) -> Length {
        match self.datum {
            Datum::Tangent => Length::ZERO,
            Datum::Sharp => {
                let surface_radius = match self.side {
                    BendSide::TowardMaterial => self.radius + thickness,
                    BendSide::AwayFromMaterial => self.radius,
                };
                surface_radius * fmath::tan(self.angle / 2.0)
            }
        }
    }
}

/// The line the anchors mark.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Datum {
    /// The virtual sharp, where the two panels' surfaces would meet if the bend had no radius.
    /// A half turn has no sharp.
    Sharp,
    /// The tangent line, where each panel's flat material ends and the bend starts. A hem,
    /// whose panels never meet, is anchored here.
    Tangent,
}

/// The bend zone along its joint, in lengths along the anchors from their origin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZoneEnds {
    /// How long the edge is where the two panels meet: the zone's ends lie within it.
    pub length: Length,
    /// The zone's edge on the `a` side: where it starts and ends.
    pub near: (f64, f64),
    /// The zone's edge on the `b` side: where it starts and ends. A square end has the same
    /// length in both; a torn end does not.
    pub far: (f64, f64),
}

/// What a panel keeps beyond the bend zone's ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tail {
    /// The panel's own outline.
    Keep,
    /// Nothing: past the zone's ends the panel starts where the bend would.
    Trim,
}

/// What is cut at one end of a bend's zone, from both its panels alike. Reliefs are the bend's,
/// never drawn on its panels.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Relief {
    /// Nothing: a kept tail is torn from the bend along the end.
    #[default]
    None,
    /// Past the end both panels stop at their tangent lines; the zone's end runs straight
    /// between its given ends.
    Notch,
    /// A free end: the zone's end is what the panels' outlines make of it under the bend, each
    /// outline carried into the zone square through the sheet.
    Outline,
    /// A slot `width` along past the end, cut from `depth` inside each panel's tangent line.
    Slot {
        /// How wide the slot is, along the joint.
        width: Length,
        /// How far inside the tangent line it starts.
        depth: Length,
    },
    /// The slot with a round inner end, reaching `depth` inside the tangent line at its deepest.
    Obround {
        /// How wide the slot is, along the joint.
        width: Length,
        /// How far inside the tangent line its round end reaches.
        depth: Length,
    },
    /// Torn tight against the plane of the points `p` with `p · normal = offset` in the bend's
    /// frame at its `a` anchor (`x` along the joint, `y` toward the material, `z` toward the
    /// `b` panel).
    Tear {
        /// The plane's unit normal.
        normal: Vec3,
        /// The plane's offset along its normal.
        offset: Length,
    },
}

/// How a rip parts two panels along the edge they share: every panel is cut back from it,
/// square to it on its own surface, by as much as its lap asks.
#[derive(Debug, Clone, PartialEq)]
pub struct Rip {
    /// The edge on each panel `(a, b)`, in its parameters: the same points of it, in order from
    /// the joint's start to its end. Two make a straight edge.
    pub edges: (Vec<Point2>, Vec<Point2>),
    /// The edge on each panel `(a, b)` exactly, where its source knows it: segments in the
    /// panel's parameters, end to end from the joint's start to its end. Empty where only the
    /// points are known.
    pub curves: (Vec<Segment>, Vec<Segment>),
    /// How far the sheet turns across the edge at each of those points (radians, from the `a`
    /// panel to the `b` one, positive toward the material): 0 where it would run straight on.
    pub turns: Vec<f64>,
    /// What each panel is cut back.
    pub lap: Lap,
}

/// How a rip parts its panels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Lap {
    /// Each panel's metal kept `gap / 2` off the surface halfway between the two, through its
    /// whole thickness: a mitered corner, or a slit `gap` wide through a flat panel.
    Miter {
        /// The gap between the two panels' metal: 0 or more.
        gap: Length,
    },
    /// One panel covers the other's thickness, with `gap` between their facing surfaces: a
    /// lapped corner (the pin's `Lap::Overlap`, #18650). `None` as the amount covers the whole
    /// thickness, and so follows the sheet's.
    Overlap {
        /// Whether the joint's `a` panel is the one that covers.
        covering_a: bool,
        /// How much of the other panel's thickness is covered, or all of it.
        amount: Option<Length>,
        /// The gap between the two panels' facing surfaces.
        gap: Length,
    },
    /// Each panel cut back the given distance from the edge, `(a, b)`, whatever the turn.
    Cut(Length, Length),
}

/// How far the way into a panel must lean off the plane halfway between a mitre's panels before
/// its cut is found by dividing by that lean: a half turn, whose panels lie back to back, cuts
/// nothing.
pub const LAP_ALONG_TOL: f64 = 1e-9;

impl Lap {
    /// What each panel `(a, b)` is cut back from the edge, square to it on its own surface,
    /// where the sheet turns `turn` across it (radians, toward the material where above 0) and
    /// is `thickness` thick.
    ///
    /// A [`Lap::Cut`] is its own. A [`Lap::Overlap`]'s cut below 0 runs its panel on past the
    /// edge; it has one only where the sheet turns more than 0 and less than a half turn, which
    /// [`Sheet::new`](crate::Sheet::new) checks before any cut is read (see [`Lap::cuts`]'s
    /// overlap arm for the geometry). A [`Lap::Miter`] keeps each panel's metal `gap / 2` off the
    /// plane halfway between the panels: in the `a` panel's frame at the edge (`y` toward its
    /// material, `z` on toward `b`) that plane's normal toward `a` is `m = -σ (0, sin(t/2),
    /// cos(t/2))`, `σ` the sign of `cos(t/2)`. Into `a` is `-z` and into `b`, turned by `t`, is
    /// `(0, sin t, cos t)`; each leans `|cos(t/2)|` onto the plane's normal, and each panel's
    /// material face lies `σ T sin(t/2)` further toward the plane, so both cut
    /// `(gap / 2 + max(σ T sin(t/2), 0)) / |cos(t/2)|`: `T + gap / √2` round a square corner
    /// toward the material, `gap / √2` away, `gap / 2` through a flat panel. Nothing where the
    /// lean is [`LAP_ALONG_TOL`] or less.
    #[must_use]
    pub fn cuts(&self, turn: f64, thickness: Length) -> (Length, Length) {
        match *self {
            Self::Cut(a, b) => (a, b),
            Self::Overlap {
                covering_a,
                amount,
                gap,
            } => {
                // In the `a` panel's frame at the edge, the covering panel is cut back to
                // where the covered one's chosen `amount` of thickness begins, the covered
                // one to the covering one's face plus `gap` (a quarter-circle of reach where
                // the gap is wider than what the covered panel leans over).
                let thickness = thickness.mm();
                let gap = gap.mm();
                let (sin, cos) = fmath::sin_cos(turn);
                let face = if turn > 0.0 { thickness } else { 0.0 };
                let slope = (turn.signum() * thickness * cos).min(0.0);
                let amount = amount.map_or(thickness, Length::mm);
                let across = sin.abs();
                let covering = (face - slope - amount) / across;
                let covered = if cos > LAP_ALONG_TOL && across > LAP_ALONG_TOL {
                    let beyond = (thickness * cos - amount).max(0.0);
                    let offset = beyond.min(gap * across);
                    let inward = (beyond - offset) / cos;
                    let depth = if turn > 0.0 {
                        thickness - inward
                    } else {
                        inward
                    };
                    let reach = gap * (1.0 - fmath::powi(offset / gap, 2)).max(0.0).sqrt();
                    -covering * cos + depth * sin + reach
                } else {
                    (face - slope + gap) / across
                };
                let (covering, covered) = (Length::from_mm(covering), Length::from_mm(covered));
                if covering_a {
                    (covering, covered)
                } else {
                    (covered, covering)
                }
            }
            Self::Miter { gap } => {
                let (sin, cos) = fmath::sin_cos(turn / 2.0);
                let sigma = if cos < 0.0 { -1.0 } else { 1.0 };
                let along = cos.abs();
                let cut = if along > LAP_ALONG_TOL {
                    ((gap.mm() / 2.0 + (sigma * thickness.mm() * sin).max(0.0)) / along).max(0.0)
                } else {
                    0.0
                };
                (Length::from_mm(cut), Length::from_mm(cut))
            }
        }
    }
}

/// What is cut where two bends meet at a corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Corner {
    /// The two bend joints.
    pub joints: [JointId; 2],
    /// Its shape.
    pub relief: CornerRelief,
    /// How far across it is.
    pub size: Length,
}

/// The shape of a corner's relief.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CornerRelief {
    /// The bends' ends notched.
    Notch,
    /// The bends' ends torn.
    Tear,
    /// A round hole.
    Round,
    /// A four-sided hole whose sides run along the bends.
    Square,
}

/// A cut through the sheet that crosses a joint, so that no one panel's region can hold it: a
/// hole across a bend's tangent line, or across a seam.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// The panel whose flat chart the region is drawn in.
    pub panel: PanelId,
    /// What is cut.
    pub region: Outline,
}
