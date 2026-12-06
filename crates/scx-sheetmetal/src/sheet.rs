// Written for solidcorex. Apache-2.0.
//! The sheet: a checked set of panels and joints under one thickness and rule.

use core::f64::consts::{FRAC_PI_2, PI};
use core::fmt;

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;

use crate::chart::Chart;
use crate::joint::{Anchor, Corner, Cut, Datum, Joint, JointKind, Lap};
use crate::refusal::{JointRefusal, PanelRefusal, Refusal, RuleRefusal};
use crate::rule::{BendRule, RollNeutral};
use crate::seg::SegFault;
use crate::surface::{Panel, Surface};
use scx_planar::Segment;

/// Most panels one development takes: a work limit, refused past it, never truncated.
pub const MAX_PANELS: usize = 10_000;
/// Most joints one development takes.
pub const MAX_JOINTS: usize = 20_000;

/// How far an anchor's direction may be from length 1.
const UNIT_TOL: f64 = 1e-9;

macro_rules! id {
    ($(#[$m:meta])* $name:ident) => {
        $(#[$m])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(u32);

        impl $name {
            /// The id of the `index`th one, from 0, in the order the sheet was given them.
            #[must_use]
            pub const fn new(index: u32) -> Self {
                Self(index)
            }

            /// Its place in the sheet's list.
            #[must_use]
            pub const fn index(self) -> usize {
                self.0 as usize
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                self.0.fmt(f)
            }
        }
    };
}

id!(
    /// A panel of a [`Sheet`]: its place in the panels given to [`Sheet::new`].
    PanelId
);
id!(
    /// A joint of a [`Sheet`]: its place in the joints given to [`Sheet::new`].
    JointId
);

/// What a sheet is made of, in the order its ids are given.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SheetParts {
    /// Its faces: `PanelId::new(i)` is `panels[i]`.
    pub panels: Vec<Panel>,
    /// Where its faces meet: `JointId::new(i)` is `joints[i]`.
    pub joints: Vec<Joint>,
    /// The reliefs cut where bends meet.
    pub corners: Vec<Corner>,
    /// The cuts that cross a joint.
    pub cuts: Vec<Cut>,
}

/// A sheet metal part's surfaces: the panels and the joints between them, checked.
///
/// The material lies on the side of the sheet that a chart's `u × v` points to, `thickness`
/// deep. A `Sheet` that exists has passed every check of [`Sheet::new`]; it is not changed
/// afterwards.
#[derive(Debug, Clone, PartialEq)]
pub struct Sheet {
    thickness: Length,
    rule: BendRule,
    roll: RollNeutral,
    parts: SheetParts,
}

impl Sheet {
    /// The sheet of `thickness` with bend rule `rule`, rolls and cones developed at `roll`, and
    /// `parts`.
    ///
    /// The checks run in this order and the first that fails is the one returned:
    ///
    /// 1. work limits: [`Refusal::TooLarge`] past [`MAX_PANELS`] or [`MAX_JOINTS`];
    /// 2. the thickness: [`RuleRefusal::Thickness`] unless above 0 and finite (the K values are
    ///    checked where [`BendRule`] and [`RollNeutral`] are made);
    /// 3. each panel in order: [`PanelRefusal::RollRadius`] for a roll whose radius, or whose
    ///    neutral radius at `roll`'s K, is not above 0 and finite, [`PanelRefusal::ConeHalfAngle`]
    ///    for a cone outside 0 to a quarter turn (exclusive);
    /// 4. each joint in order, its anchors `a` then `b` first ([`Refusal::NoPanel`],
    ///    [`JointRefusal::NotUnit`], [`JointRefusal::NoDirection`]), then its panels
    ///    ([`JointRefusal::OnePanel`], except a rip), then its kind: a bend's
    ///    [`BendRange`](JointRefusal::BendRange), [`HalfTurnSharp`](JointRefusal::HalfTurnSharp),
    ///    [`ZoneEnds`](JointRefusal::ZoneEnds), [`BendOnRoll`](JointRefusal::BendOnRoll); a rip's
    ///    [`RipPoints`](JointRefusal::RipPoints), [`RipNotFinite`](JointRefusal::RipNotFinite)
    ///    (its curves too), [`RipCurve`](JointRefusal::RipCurve), an overlap's [`OverlapRange`](JointRefusal::OverlapRange) and [`OverlapTurn`](JointRefusal::OverlapTurn), [`RipLap`](JointRefusal::RipLap);
    /// 5. each corner's joints, then each cut's panel ([`Refusal::NoJoint`], [`Refusal::NoPanel`]).
    ///
    /// # Errors
    /// The one [`Refusal`] found.
    pub fn new(
        thickness: Length,
        rule: BendRule,
        roll: RollNeutral,
        parts: SheetParts,
    ) -> Result<Self, Refusal> {
        if parts.panels.len() > MAX_PANELS || parts.joints.len() > MAX_JOINTS {
            return Err(Refusal::TooLarge);
        }
        let t = thickness.mm();
        if !(t > 0.0 && t.is_finite()) {
            return Err(Refusal::Rule(RuleRefusal::Thickness));
        }
        let sheet = Self {
            thickness,
            rule,
            roll,
            parts,
        };
        sheet.check_panels()?;
        sheet.check_joints()?;
        sheet.check_corners_and_cuts()?;
        Ok(sheet)
    }

    /// How thick the sheet is: above 0 and finite.
    #[must_use]
    pub const fn thickness(&self) -> Length {
        self.thickness
    }

    /// The bend rule.
    #[must_use]
    pub const fn rule(&self) -> BendRule {
        self.rule
    }

    /// Where rolls and cones have their neutral surface.
    #[must_use]
    pub const fn roll(&self) -> RollNeutral {
        self.roll
    }

    /// Its faces, in id order.
    #[must_use]
    pub fn panels(&self) -> &[Panel] {
        &self.parts.panels
    }

    /// Its joints, in id order.
    #[must_use]
    pub fn joints(&self) -> &[Joint] {
        &self.parts.joints
    }

    /// The reliefs cut where bends meet.
    #[must_use]
    pub fn corners(&self) -> &[Corner] {
        &self.parts.corners
    }

    /// The cuts that cross a joint.
    #[must_use]
    pub fn cuts(&self) -> &[Cut] {
        &self.parts.cuts
    }

    /// The panel `id`, if the sheet has one.
    #[must_use]
    pub fn panel(&self, id: PanelId) -> Option<&Panel> {
        self.parts.panels.get(id.index())
    }

    /// The chart of panel `id`: how its parameters flatten.
    ///
    /// # Errors
    /// [`Refusal::NoPanel`] for a panel the sheet does not have. Its surface was checked by
    /// [`Sheet::new`], so no other.
    pub fn chart(&self, id: PanelId) -> Result<Chart, Refusal> {
        let panel = self.panel(id).ok_or(Refusal::NoPanel(id))?;
        Chart::of(&panel.surface, self.thickness, self.roll)
            .map_err(|why| Refusal::Panel { panel: id, why })
    }

    /// The joint `id`, if the sheet has one.
    #[must_use]
    pub fn joint(&self, id: JointId) -> Option<&Joint> {
        self.parts.joints.get(id.index())
    }

    /// Every panel's id, in order.
    pub fn panel_ids(&self) -> impl ExactSizeIterator<Item = PanelId> + use<> {
        // The count is within MAX_PANELS, so it fits.
        (0..self.parts.panels.len()).map(|i| PanelId(i as u32))
    }

    /// Every joint's id, in order.
    pub fn joint_ids(&self) -> impl ExactSizeIterator<Item = JointId> + use<> {
        (0..self.parts.joints.len()).map(|i| JointId(i as u32))
    }

    fn check_panels(&self) -> Result<(), Refusal> {
        for (id, panel) in self.panel_ids().zip(&self.parts.panels) {
            let why = match panel.surface {
                Surface::Plane => continue,
                Surface::Cylinder { radius, material } => {
                    let neutral = radius + self.roll.neutral_offset(material, self.thickness);
                    let (r, n) = (radius.mm(), neutral.mm());
                    if r > 0.0 && n > 0.0 && n.is_finite() {
                        continue;
                    }
                    PanelRefusal::RollRadius
                }
                Surface::Cone { half_angle, .. } => {
                    if half_angle > 0.0 && half_angle < FRAC_PI_2 {
                        continue;
                    }
                    PanelRefusal::ConeHalfAngle
                }
            };
            return Err(Refusal::Panel { panel: id, why });
        }
        Ok(())
    }

    fn check_anchor(&self, id: JointId, anchor: &Anchor) -> Result<(), Refusal> {
        if self.panel(anchor.panel).is_none() {
            return Err(Refusal::NoPanel(anchor.panel));
        }
        let (o, d): (_, Vec2) = (anchor.origin, anchor.dir);
        let finite = o.x.is_finite() && o.y.is_finite() && d.x.is_finite() && d.y.is_finite();
        let why = if !finite {
            JointRefusal::NotUnit
        } else if d.x == 0.0 && d.y == 0.0 {
            JointRefusal::NoDirection
        } else if (fmath::hypot(d.x, d.y) - 1.0).abs() <= UNIT_TOL {
            return Ok(());
        } else {
            JointRefusal::NotUnit
        };
        Err(Refusal::Joint { joint: id, why })
    }

    fn check_joints(&self) -> Result<(), Refusal> {
        let thickness = self.thickness;
        for (id, joint) in self.joint_ids().zip(&self.parts.joints) {
            let refuse = |why| Err(Refusal::Joint { joint: id, why });
            self.check_anchor(id, &joint.a)?;
            self.check_anchor(id, &joint.b)?;
            // A rip may part a panel from itself: a tube cut open along its own seam.
            if joint.a.panel == joint.b.panel && !matches!(joint.kind, JointKind::Rip(_)) {
                return refuse(JointRefusal::OnePanel);
            }
            match &joint.kind {
                JointKind::Bend(bend) => {
                    let radius = bend.radius.mm();
                    if !(bend.angle > 0.0
                        && bend.angle <= PI
                        && radius >= 0.0
                        && radius.is_finite())
                    {
                        return refuse(JointRefusal::BendRange);
                    }
                    if bend.datum == Datum::Sharp
                        && !(bend.setback(thickness).mm().is_finite() && bend.angle < PI)
                    {
                        return refuse(JointRefusal::HalfTurnSharp);
                    }
                    let e = bend.ends;
                    let ends = [e.near.0, e.near.1, e.far.0, e.far.1, e.length.mm()];
                    if !ends.iter().all(|v| v.is_finite())
                        || e.near.1 < e.near.0
                        || e.far.1 < e.far.0
                    {
                        return refuse(JointRefusal::ZoneEnds);
                    }
                    let flat = |a: &Anchor| {
                        self.panel(a.panel)
                            .is_some_and(|p| p.surface == Surface::Plane)
                    };
                    if !(flat(&joint.a) && flat(&joint.b)) {
                        return refuse(JointRefusal::BendOnRoll);
                    }
                }
                JointKind::Seam => {}
                JointKind::Rip(rip) => {
                    let n = rip.turns.len();
                    if n < 2 || rip.edges.0.len() != n || rip.edges.1.len() != n {
                        return refuse(JointRefusal::RipPoints);
                    }
                    let points = rip.edges.0.iter().chain(&rip.edges.1);
                    let curves = rip.curves.0.iter().chain(&rip.curves.1);
                    if !points.clone().all(|p| p.x.is_finite() && p.y.is_finite())
                        || !rip.turns.iter().all(|t| t.is_finite())
                        || curves
                            .clone()
                            .any(|s| crate::seg::check_segment(s) == Err(SegFault::NotFinite))
                    {
                        return refuse(JointRefusal::RipNotFinite);
                    }
                    let chained = |segs: &[Segment]| {
                        segs.iter().all(|s| crate::seg::check_segment(s).is_ok())
                            && segs.windows(2).all(|w| match w {
                                [a, b] => a.end() == b.start(),
                                _ => true,
                            })
                    };
                    if !(chained(&rip.curves.0) && chained(&rip.curves.1)) {
                        return refuse(JointRefusal::RipCurve);
                    }
                    let fine = |l: Length| l.mm() >= 0.0 && l.mm().is_finite();
                    let ok = match rip.lap {
                        Lap::Miter { gap } => fine(gap),
                        Lap::Overlap { amount, gap, .. } => {
                            let overlap = amount.map_or_else(|| thickness.mm(), Length::mm);
                            let gap = gap.mm();
                            if !(gap > 0.0
                                && gap.is_finite()
                                && overlap > 0.0
                                && overlap <= thickness.mm()
                                && overlap.is_finite())
                            {
                                return refuse(JointRefusal::OverlapRange);
                            }
                            let signs = |pair: &[f64]| match pair {
                                [first, second] => {
                                    first.is_sign_positive() != second.is_sign_positive()
                                }
                                _ => false,
                            };
                            if !rip
                                .turns
                                .iter()
                                .all(|turn| turn.abs() > UNIT_TOL && turn.abs() < PI - UNIT_TOL)
                                || rip.turns.windows(2).any(signs)
                            {
                                return refuse(JointRefusal::OverlapTurn);
                            }
                            // A cut below 0 runs its panel on past the edge, so only its being
                            // a number is asked here.
                            rip.turns.iter().all(|turn| {
                                let (a, b) = rip.lap.cuts(*turn, thickness);
                                a.mm().is_finite() && b.mm().is_finite()
                            })
                        }
                        Lap::Cut(a, b) => fine(a) && fine(b),
                    };
                    if !ok {
                        return refuse(JointRefusal::RipLap);
                    }
                }
            }
        }
        Ok(())
    }

    fn check_corners_and_cuts(&self) -> Result<(), Refusal> {
        for corner in &self.parts.corners {
            for j in corner.joints {
                if self.joint(j).is_none() {
                    return Err(Refusal::NoJoint(j));
                }
            }
        }
        for cut in &self.parts.cuts {
            if self.panel(cut.panel).is_none() {
                return Err(Refusal::NoPanel(cut.panel));
            }
        }
        Ok(())
    }
}
