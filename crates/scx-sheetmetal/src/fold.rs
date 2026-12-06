// Written for solidcorex. Apache-2.0.
//! Folding a developed sheet (research 78 §4, row SH5): where each panel and bend lies in space,
//! and where each point of the flat goes on the folded sheet at any depth through its thickness,
//! and back.
//!
//! A panel's surface has a frame of its own ([`Surface::embed`]): a plane is its `z = 0`; a
//! cylinder's or a cone's axis is its `z` axis, a cone's apex at its origin, and the angle round
//! it runs from `x` toward `y` with the material inside, toward `−y` with it outside, so that the
//! two parameter ways cross toward the material either way. A bend's metal is the ring sector
//! round its axis between its inside and outside radii; its flat zone wraps onto it by the
//! neutral arc.
//!
//! | pin (`develop/fold.rs`) | here |
//! |---|---|
//! | `roots: &[Rigid3]`, one per piece in the order of `Development::pieces`, each placing the piece's first panel | `roots: &[(PanelId, Rigid3)]`, each naming the panel it places: [`Refusal::NoPanel`], [`Refusal::RootedTwice`], [`Refusal::Unrooted`] |
//! | `places: Vec<Option<Rigid3>>`; `unplace` and `middle` read with `unwrap_or(0.0)` (`:205`, `:229`) | one [`FoldedPanel`] for every panel, every one placed |
//! | `Wrap::of` reading `toward_material: bool` | [`BendSide`](crate::BendSide), one `Wrap` shared with the torn end |
//! | `Bent::wrapped` answering a turn of 0 where the neutral radius is 0 | `None`: a zone of no width names no turn |
//! | `embed` an `Option` "to keep the callers' `?` chains" | total |
//! | `Rigid3::angle_to` by `acos` of the trace, about 1e-8 off at a turn of 0 | `atan2` of the turn's sine and cosine |
//! | `fold` checking the sheet's rule again | checked once by [`Sheet::new`] |
//!
//! No recursion: the panels are reached by a breadth-first walk over the joints from each root,
//! each joint followed once.

use std::collections::VecDeque;

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};

use crate::bend::{Wrap, right_of};
use crate::chart::Chart;
use crate::develop::{Development, Mismatch};
use crate::joint::{Anchor, JointKind};
use crate::refusal::{JointRefusal, Refusal, SheetError};
use crate::rigid::{Rigid2, Rigid3};
use crate::sheet::{JointId, PanelId, Sheet};
use crate::surface::Surface;

/// How far apart (mm) two points of a zone may lie along the joint and still be straight across
/// the bend from each other ([`Bent::straight_across`]).
pub const ACROSS_TOL: f64 = 1e-9;

/// A developed sheet folded ([`fold`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Fold {
    panels: Vec<FoldedPanel>,
    bends: Vec<Option<Bent>>,
    loops: Vec<Mismatch>,
}

impl Fold {
    /// Panel `id` folded. `None` only for a panel the sheet does not have.
    #[must_use]
    pub fn panel(&self, id: PanelId) -> Option<&FoldedPanel> {
        self.panels.get(id.index())
    }

    /// Every panel folded, in the order of [`Sheet::panel_ids`].
    #[must_use]
    pub fn panels(&self) -> &[FoldedPanel] {
        &self.panels
    }

    /// Joint `id`'s bend in space. `None` for a seam, a rip or a joint the sheet does not have.
    #[must_use]
    pub fn bend(&self, id: JointId) -> Option<&Bent> {
        self.bends.get(id.index()).and_then(Option::as_ref)
    }

    /// The bends and seams that close a ring, where the fold reached both panels another way:
    /// how far the joint itself would put its `b` panel from where the ring put it, in space.
    #[must_use]
    pub fn loops(&self) -> &[Mismatch] {
        &self.loops
    }
}

/// A panel folded: where its surface's frame lies in space, and its flat material's way there
/// and back.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FoldedPanel {
    place: Rigid3,
    surface: Surface,
    chart: Chart,
    /// From the flat frame back to the panel's neutral chart.
    unplace: Rigid2,
    /// The angle halfway round a roll's or a cone's region (0 where it has none): the turn
    /// [`FoldedPanel::param`] and [`FoldedPanel::flat_point`] keep their angles nearest.
    middle: f64,
}

impl FoldedPanel {
    /// Where its surface's frame lies in space.
    #[must_use]
    pub const fn place(&self) -> Rigid3 {
        self.place
    }

    /// The surface it lies on.
    #[must_use]
    pub const fn surface(&self) -> Surface {
        self.surface
    }

    /// Where the point `p` of its flat material goes, `depth` into the material.
    #[must_use]
    pub fn point(&self, p: Point2, depth: f64) -> Point3 {
        self.surface_point(self.param(p), depth)
    }

    /// The point of its surface at the parameters `q`, `depth` into the material.
    #[must_use]
    pub fn surface_point(&self, q: Point2, depth: f64) -> Point3 {
        self.place.point(self.surface.embed(q, depth).0)
    }

    /// The parameters of its surface at the point `p` of its flat material: a cone's angle is
    /// the one within half its sector's turn of its region's middle.
    #[must_use]
    pub fn param(&self, p: Point2) -> Point2 {
        self.chart.param(self.unplace.point(p), self.middle)
    }

    /// Where the point of its surface at the parameters `q` lies in the flat: the inverse of
    /// [`FoldedPanel::param`]. A roll's or a cone's angle is first taken within half a turn of its
    /// region's middle, a whole turn being one point of the surface.
    #[must_use]
    pub fn flat_point(&self, q: Point2) -> Point2 {
        let q = match self.surface {
            Surface::Plane => q,
            Surface::Cylinder { .. } | Surface::Cone { .. } => {
                Point2::new(q.x, q.y + ((self.middle - q.y) / TAU).round() * TAU)
            }
        };
        self.unplace.inverse().point(self.chart.point(q))
    }

    /// A roll's or a cone's axis in space: a point of it (a cone's apex) and its direction,
    /// round which the surface's angle turns positively (right-handed). `None` for a plane.
    #[must_use]
    pub fn axis(&self) -> Option<(Point3, Vec3)> {
        let sign = self.surface.turn_sign()?;
        Some((self.place.origin(), self.place.z() * sign))
    }
}

/// A bend in space, and its flat zone wrapped onto it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bent {
    /// The `a` anchor's frame in space: `x` along the joint, `y` toward the material and `z`
    /// toward the `b` panel.
    frame: Rigid3,
    wrap: Wrap,
    angle: f64,
    /// The joint in the flat, from the `a` panel's side: its anchor's origin and direction.
    flat: (Point2, UnitVec2),
}

/// Where a point of space lies in a bend ([`Bent::unwrapped`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Unwrapped {
    /// The point of the flat zone whose fibre through the thickness runs through it.
    pub flat: Point2,
    /// How deep (mm) it lies into the material.
    pub depth: f64,
    /// The way deeper: a unit vector, square to the bend's axis.
    pub deeper: Vec3,
}

impl Bent {
    /// Where the point `p` of the bend's flat zone goes, `depth` into the material. `None` where
    /// the zone has no width (a radius of 0 at a K-factor of 0), so its flat names no turn.
    #[must_use]
    pub fn point(&self, p: Point2, depth: f64) -> Option<Point3> {
        let (along, phi) = self.wrapped(p)?;
        Some(self.at(along, phi, depth))
    }

    /// The point `along` the joint, turned `phi` round the bend from the `a` panel's tangent
    /// line, `depth` into the material.
    #[must_use]
    pub fn at(&self, along: f64, phi: f64, depth: f64) -> Point3 {
        self.frame.point(self.wrap.at(along, phi, depth).to_point())
    }

    /// How far along the joint (mm) the point `p` of the flat lies from the `a` anchor's origin.
    #[must_use]
    pub fn along(&self, p: Point2) -> f64 {
        (p - self.flat.0).dot(*self.flat.1)
    }

    /// Whether the flat line from `a` to `b` runs straight across the bend: both at one length
    /// along the joint (within [`ACROSS_TOL`]), so that it folds to an arc round the axis.
    #[must_use]
    pub fn straight_across(&self, a: Point2, b: Point2) -> bool {
        (self.along(a) - self.along(b)).abs() <= ACROSS_TOL
    }

    /// A point of the flat zone as its length along the joint and the angle it lies round the
    /// bend from the `a` panel's tangent line. `None` where the zone has no width.
    #[must_use]
    pub fn wrapped(&self, p: Point2) -> Option<(f64, f64)> {
        let (o, d) = self.flat;
        let across = (p - o).dot(*right_of(d)) + self.wrap.setback;
        (self.wrap.neutral > 0.0).then(|| (self.along(p), across / self.wrap.neutral))
    }

    /// Where the point `p` of space lies in the bend ([`Unwrapped`]): the inverse of
    /// [`Bent::point`]. `None` on the bend's axis, which no fibre crosses but at a radius of 0.
    #[must_use]
    pub fn unwrapped(&self, p: Point3) -> Option<Unwrapped> {
        let q = self.frame.inverse().point(p);
        let w = &self.wrap;
        // In the frame, a point turned `phi` at radius `rho` lies at (along, sign (sheet − rho
        // cos phi), rho sin phi − setback); deeper, `rho` falls (sign 1) or grows.
        let (c, s) = (w.sheet - w.sign * q.y, q.z + w.setback);
        let rho = fmath::hypot(c, s);
        if rho.is_nan() || rho <= 0.0 {
            return None;
        }
        let phi = fmath::atan2(s, c);
        let (o, d) = self.flat;
        let flat = o + *d * q.x + *right_of(d) * (phi * w.neutral - w.setback);
        let (sin, cos) = fmath::sin_cos(phi);
        Some(Unwrapped {
            flat,
            depth: (w.sheet - rho) * w.sign,
            deeper: self.frame.vector(Vec3::new(0.0, cos, -w.sign * sin)),
        })
    }

    /// A point of the bend's axis and its direction (unit), round which the sheet turns
    /// positively (right-handed) from the `a` panel to the `b` one.
    #[must_use]
    pub fn axis(&self) -> (Point3, Vec3) {
        let w = &self.wrap;
        (
            self.frame
                .point(Point3::new(0.0, w.sign * w.sheet, -w.setback)),
            self.frame.x() * -w.sign,
        )
    }

    /// How far the bend turns (radians).
    #[must_use]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// The joint's way in the flat, from the `a` panel's side.
    #[must_use]
    pub const fn flat_way(&self) -> UnitVec2 {
        self.flat.1
    }
}

/// Each held joint's anchors as frames in their panels' frames, and where the joint puts the
/// `b` anchor's frame in the `a` one's.
#[derive(Debug, Clone, Copy)]
struct Held {
    a: Rigid3,
    b: Rigid3,
    across: Rigid3,
}

impl Held {
    /// Where the joint puts its `b` panel's frame, its `a` panel's at `at`.
    fn b_from_a(&self, at: &Rigid3) -> Rigid3 {
        self.b.inverse().then(&self.across).then(&self.a).then(at)
    }

    /// Where the joint puts its `a` panel's frame, its `b` panel's at `at`.
    fn a_from_b(&self, at: &Rigid3) -> Rigid3 {
        self.a
            .inverse()
            .then(&self.across.inverse())
            .then(&self.b)
            .then(at)
    }
}

/// Folds a developed sheet. Each of `roots` places one panel's frame in space; every other panel
/// goes where the bends and seams that join it to a root's panel put it, so each piece of the
/// flat ([`Development::pieces`]) takes exactly one root, on whichever of its panels. A rip holds
/// nothing. A joint that closes a ring is followed once, the other way round it, and reported in
/// [`Fold::loops`].
///
/// # Errors
/// - [`Refusal::OtherDevelopment`] for a development with a placement for other than each of
///   the sheet's panels;
/// - [`Refusal::NoPanel`] for a root on a panel the sheet does not have,
///   [`Refusal::RootedTwice`] for a root on a panel whose piece another root already places,
///   and [`Refusal::Unrooted`] for the first panel no root reaches;
/// - [`JointRefusal::NoFrame`] for a bend or a seam whose anchor has no frame on its surface (a
///   cone's apex), [`JointRefusal::NoDirection`] for a bend whose anchor's direction has no
///   length in the flat.
pub fn fold(
    sheet: &Sheet,
    dev: &Development,
    roots: &[(PanelId, Rigid3)],
) -> Result<Fold, SheetError> {
    let n_panels = sheet.panels().len();
    if dev.placements().len() != n_panels {
        return Err(Refusal::OtherDevelopment.into());
    }
    let (thickness, rule) = (sheet.thickness(), sheet.rule());
    let mut held: Vec<Option<Held>> = Vec::with_capacity(sheet.joints().len());
    let mut touching: Vec<Vec<usize>> = vec![Vec::new(); n_panels];
    for (j, (id, joint)) in sheet.joint_ids().zip(sheet.joints()).enumerate() {
        let across = match joint.kind {
            JointKind::Rip(_) => {
                held.push(None);
                continue;
            }
            JointKind::Seam => Rigid3::IDENTITY,
            JointKind::Bend(ref bend) => Wrap::of(bend, thickness, rule).across(bend.angle),
        };
        let frame = |a: &Anchor| {
            let panel = sheet.panel(a.panel).ok_or(Refusal::NoPanel(a.panel))?;
            anchor_frame(&panel.surface, a).ok_or(Refusal::Joint {
                joint: id,
                why: JointRefusal::NoFrame,
            })
        };
        held.push(Some(Held {
            a: frame(&joint.a)?,
            b: frame(&joint.b)?,
            across,
        }));
        for p in [joint.a.panel, joint.b.panel] {
            touching
                .get_mut(p.index())
                .ok_or(Refusal::NoPanel(p))?
                .push(j);
        }
    }

    let mut places: Vec<Option<Rigid3>> = vec![None; n_panels];
    let mut followed = vec![false; held.len()];
    let mut queue = VecDeque::new();
    for &(root, at) in roots {
        match places.get_mut(root.index()) {
            None => return Err(Refusal::NoPanel(root).into()),
            Some(Some(_)) => return Err(Refusal::RootedTwice(root).into()),
            Some(slot) => *slot = Some(at),
        }
        queue.push_back(root.index());
        while let Some(panel) = queue.pop_front() {
            let Some(at) = places.get(panel).copied().flatten() else {
                continue;
            };
            for &j in touching.get(panel).map_or(&[][..], Vec::as_slice) {
                let (Some(joint), Some(Some(h)), Some(false)) =
                    (sheet.joints().get(j), held.get(j), followed.get(j).copied())
                else {
                    continue;
                };
                let from_a = joint.a.panel.index() == panel;
                let other = if from_a { joint.b.panel } else { joint.a.panel }.index();
                let Some(slot @ None) = places.get_mut(other) else {
                    continue;
                };
                *slot = Some(if from_a {
                    h.b_from_a(&at)
                } else {
                    h.a_from_b(&at)
                });
                if let Some(f) = followed.get_mut(j) {
                    *f = true;
                }
                queue.push_back(other);
            }
        }
    }
    let places = sheet
        .panel_ids()
        .zip(places)
        .map(|(id, place)| place.ok_or(Refusal::Unrooted(id)))
        .collect::<Result<Vec<_>, _>>()?;

    let place = |p: PanelId| places.get(p.index()).copied().ok_or(Refusal::NoPanel(p));
    let mut loops = Vec::new();
    let mut bends = Vec::with_capacity(held.len());
    for (((id, joint), h), &done) in sheet
        .joint_ids()
        .zip(sheet.joints())
        .zip(&held)
        .zip(&followed)
    {
        let Some(h) = h else {
            bends.push(None);
            continue;
        };
        let (a, b) = (place(joint.a.panel)?, place(joint.b.panel)?);
        if !done {
            let fits = h.b_from_a(&a);
            let at = h.b.origin();
            loops.push(Mismatch {
                joint: id,
                distance: b.point(at).distance(fits.point(at)),
                angle: b.angle_to(&fits),
            });
        }
        bends.push(match joint.kind {
            JointKind::Bend(ref bend) => {
                // Bends join planar panels only (`Sheet::new`), whose neutral charts are their
                // charts.
                let flat = dev
                    .placement(joint.a.panel)
                    .ok_or(Refusal::NoPanel(joint.a.panel))?;
                let dir = flat
                    .vector(joint.a.dir)
                    .normalized()
                    .ok_or(Refusal::Joint {
                        joint: id,
                        why: JointRefusal::NoDirection,
                    })?;
                Some(Bent {
                    frame: h.a.then(&a),
                    wrap: Wrap::of(bend, thickness, rule),
                    angle: bend.angle,
                    flat: (flat.point(joint.a.origin), dir),
                })
            }
            JointKind::Seam | JointKind::Rip(_) => None,
        });
    }

    let mut panels = Vec::with_capacity(n_panels);
    for ((id, panel), &place) in sheet.panel_ids().zip(sheet.panels()).zip(&places) {
        let unplace = dev.placement(id).ok_or(Refusal::NoPanel(id))?.inverse();
        panels.push(FoldedPanel {
            place,
            surface: panel.surface,
            chart: sheet.chart(id)?,
            unplace,
            middle: panel.region.as_ref().map_or(0.0, |region| {
                // Every segment of a checked outline is finite, so has a box.
                region
                    .outer()
                    .iter()
                    .filter_map(scx_planar::Segment::bounds)
                    .reduce(Extent2d::union)
                    .map_or(0.0, |b| (b.y_min() + b.y_max()) / 2.0)
            }),
        });
    }
    Ok(Fold {
        panels,
        bends,
        loops,
    })
}

/// An anchor's frame in its panel's frame: at its origin, `x` along it, `y` toward the material
/// and `z` across it, toward the other panel from the `a` anchor (into its own panel from the
/// `b` one). `None` where the anchor's direction has no length on the surface (a cone's apex).
fn anchor_frame(surface: &Surface, a: &Anchor) -> Option<Rigid3> {
    let (p, normal) = surface.embed(a.origin, 0.0);
    Rigid3::frame(p, *surface.tangent(a.origin, a.dir)?, normal)
}
