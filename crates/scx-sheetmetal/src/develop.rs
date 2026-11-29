// Written for solidcorex. Apache-2.0.
//! Laying a sheet out flat (research 78 §4.1, row SH3): each panel on its neutral surface, the
//! pieces that bends and seams hold together laid out from their anchors, each bend's zone and
//! what its panels give up to it, and the joints that close a loop.
//!
//! | pin (`develop/layout.rs`, `flat.rs`) | here |
//! |---|---|
//! | `develop(sheet, anchors) -> Result<Development, Refusal>` | [`develop`] takes the charts' [`Aim`] and returns [`SheetError`] |
//! | `most_material` in each pick, its areas worked out again each time, `O(P²)` | each area once, the panels ranked once, `O(P log P)` |
//! | `lay_out(.., &mut placements, &mut followed)` | a walk that owns them and returns each piece |
//! | `add_zone(out: &mut Development, ..)` | returns its zone and trims |
//! | `placements: Vec<Option<Rigid2>>` | every panel is placed: [`Development::placement`] |
//! | a duplicate anchor read from its first entry | [`Refusal::AnchoredTwice`] |
//! | a closing joint with no frame skipped | [`JointRefusal::NoDirection`] |
//! | rips, corners, slot, obround, torn and outline reliefs | [`SheetCause`] until SH4 builds them |

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::bend::JointFrame;
use crate::chart::{Aim, Flat};
use crate::joint::{Anchor, Bend, Joint, JointKind, Relief, Tail};
use crate::outline::Outline;
use crate::refusal::{JointRefusal, Refusal, SheetCause, SheetDefect, SheetError};
use crate::rigid::Rigid2;
use crate::seg::{Seg, arc_angles};
use crate::sheet::{JointId, PanelId, Sheet};

/// How far a trim's band runs past its panel's anchor at the least, so that an edge lying on
/// the anchor leaves no sliver (mm).
pub const REACH_TOL: f64 = 1e-3;

/// How far past a band's lines a panel's outline still counts as in the band (mm).
pub const EDGE_TOL: f64 = 1e-6;

/// Below this width (mm) a zone's ends are read as square across it: no slant to carry on.
const ZONE_WIDTH_TOL: f64 = 1e-12;

/// The least gap between pieces laid side by side (mm); ten thicknesses where that is more.
pub const PIECE_GAP: f64 = 5.0;

/// A sheet laid out flat.
#[derive(Debug, Clone, PartialEq)]
pub struct Development {
    placements: Vec<Rigid2>,
    panels: Vec<Option<FlatPanel>>,
    pieces: Vec<Vec<PanelId>>,
    anchored: usize,
    zones: Vec<Zone>,
    trims: Vec<Trim>,
    loops: Vec<Mismatch>,
    cuts: Vec<Outline>,
    deviation: f64,
}

impl Development {
    /// Where panel `id`'s neutral chart lies in the flat frame (a planar panel's neutral chart is
    /// its chart). Every panel of the sheet has one.
    #[must_use]
    pub fn placement(&self, id: PanelId) -> Option<Rigid2> {
        self.placements.get(id.index()).copied()
    }

    /// Every panel's placement, in the order of [`Sheet::panel_ids`].
    #[must_use]
    pub fn placements(&self) -> &[Rigid2] {
        &self.placements
    }

    /// Panel `id` in the flat frame. `None` for a panel with no material.
    #[must_use]
    pub fn panel(&self, id: PanelId) -> Option<&FlatPanel> {
        self.panels.get(id.index()).and_then(Option::as_ref)
    }

    /// The pieces of the flat pattern: the panels that bends and seams hold together, each from
    /// the panel it is laid out from. The anchored pieces come first ([`Development::anchored`])
    /// and lie where their anchors put them; the others are laid beside them, left to right.
    #[must_use]
    pub fn pieces(&self) -> &[Vec<PanelId>] {
        &self.pieces
    }

    /// How many of the first [`Development::pieces`] an anchor holds where it put them: with no
    /// anchors at all, the first piece keeps the flat frame and counts as held.
    #[must_use]
    pub const fn anchored(&self) -> usize {
        self.anchored
    }

    /// Each bend's zone in the flat frame, in the order of its joints.
    #[must_use]
    pub fn zones(&self) -> &[Zone] {
        &self.zones
    }

    /// What to take out of each panel before the pieces are joined: its material between its
    /// tangent line and a bend's anchor, along the zone and, where its tail is trimmed, beyond it.
    #[must_use]
    pub fn trims(&self) -> &[Trim] {
        &self.trims
    }

    /// The bends and seams that close a loop, where the layout reached both panels another way.
    #[must_use]
    pub fn loops(&self) -> &[Mismatch] {
        &self.loops
    }

    /// What is cut from the flat, from every piece it reaches: the sheet's cuts.
    #[must_use]
    pub fn cuts(&self) -> &[Outline] {
        &self.cuts
    }

    /// The furthest any panel's flat outline lies from its neutral surface's image: 0 where
    /// every chart is exact (planes and rolls), the cones' proved bound otherwise.
    #[must_use]
    pub const fn deviation(&self) -> f64 {
        self.deviation
    }
}

/// A panel laid flat. For each loop of its outline, `from` gives what each segment is in the
/// sheet.
#[derive(Debug, Clone, PartialEq)]
pub struct FlatPanel {
    /// Its material, in the flat frame.
    pub outline: Outline,
    /// What each segment of each of its loops is in the sheet, loop by loop as
    /// [`Outline::loops`].
    pub from: Vec<Vec<EdgeFrom>>,
}

/// What an edge of a flat panel is in its sheet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EdgeFrom {
    /// Segment `k` of the same loop of the panel's own region, or a piece of it.
    Own(usize),
}

/// A bend's zone in the flat frame: its region, its edge on the `a` panel's side (`near`) and on
/// the `b` panel's side (`far`), each from the end at the anchors' origin to the other, and the
/// panels on those sides. Its ends join `near[k]` to `far[k]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Zone {
    /// The bend's joint.
    pub joint: JointId,
    /// Its material, in the flat frame.
    pub region: Outline,
    /// Its edge on the `a` panel's side.
    pub near: [Point2; 2],
    /// Its edge on the `b` panel's side.
    pub far: [Point2; 2],
    /// The `a` and `b` panels.
    pub panels: [PanelId; 2],
}

/// What a joint takes from a panel: the region to cut, and the line along which the panel's
/// material ends once it is cut (its tangent line at a bend).
#[derive(Debug, Clone, PartialEq)]
pub struct Trim {
    /// The panel it cuts.
    pub panel: PanelId,
    /// The joint it is for.
    pub joint: JointId,
    /// What it cuts.
    pub region: Outline,
    /// Where the panel's material ends once cut.
    pub line: [Point2; 2],
}

/// How far a joint that closes a loop is from fitting: laid out through the rest of the loop,
/// its second panel lands `distance` (mm) and `angle` (radians) from where the joint itself
/// would put it. A ring of bends and seams never fits; it needs a rip.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mismatch {
    /// The joint that closes the loop.
    pub joint: JointId,
    /// How far (mm) its second panel lands from where the joint would put it.
    pub distance: f64,
    /// How far (radians) it is turned from there, from 0 to π.
    pub angle: f64,
}

/// Lays `sheet` out flat.
///
/// Each panel is first put on its neutral surface by its [`Chart`](crate::Chart), within `aim`
/// where the chart follows curves (a cone). The flat frame is the caller's, given by `anchors`:
/// where some panels' neutral charts lie in it. A piece of the flat (the panels a chain of bends
/// and seams holds together) with an anchored panel is laid out from it, where its anchor puts
/// it: every panel the chain reaches is turned and shifted so that each bend's zone fits between
/// its two panels, `θ (R + K T)` wide ([`BendRule::allowance`](crate::BendRule::allowance)) with
/// each anchor its [`Bend::setback`] inside it, and each seam's panels meet edge to edge. Of
/// several anchored panels in one piece, the one with the most material starts it (then the
/// first by name, then by id); a panel whose material is all cut away anchors it as well. A
/// piece with no anchored panel is laid out from its panel with the most material and beside
/// the anchored ones, left to right, their lowest edges level, [`PIECE_GAP`] or ten thicknesses
/// apart; with no anchors at all, the first such piece keeps the flat frame. Nothing depends on
/// the panels' order but the last tie. A joint that closes a loop is laid out once, through the
/// rest of the loop, and reported in [`Development::loops`].
///
/// # Errors
/// - [`Refusal::NoPanel`] for an anchor on a panel the sheet does not have, and
///   [`Refusal::AnchoredTwice`] for a panel anchored twice;
/// - [`SheetCause::Rip`], [`SheetCause::Corner`] and [`SheetCause::Relief`] for the parts SH4
///   builds;
/// - a panel's chart refusal ([`Refusal::Panel`]); [`JointRefusal::NoDirection`] where an
///   anchor's direction has no length on the neutral surface or in the flat;
/// - [`SheetCause::CurveInBand`] where a curve other than a line or an arc reaches into a kept
///   tail's band, whose crossings SH4 builds;
/// - [`SheetError::Defect`] where a zone or a trim the layout builds fails its own check.
pub fn develop(
    sheet: &Sheet,
    anchors: &[(PanelId, Rigid2)],
    aim: Aim,
) -> Result<Development, SheetError> {
    let n_panels = sheet.panels().len();
    let mut anchor_of: Vec<Option<Rigid2>> = vec![None; n_panels];
    for &(panel, at) in anchors {
        match anchor_of.get_mut(panel.index()) {
            None => return Err(Refusal::NoPanel(panel).into()),
            Some(Some(_)) => return Err(Refusal::AnchoredTwice(panel).into()),
            Some(slot) => *slot = Some(at),
        }
    }
    not_yet(sheet)?;

    // Every panel on its neutral surface, and the joints' anchors with it: from here on the
    // layout works on planar charts.
    let mut flats: Vec<Option<Flat>> = Vec::with_capacity(n_panels);
    let mut deviation = 0.0_f64;
    for (id, panel) in sheet.panel_ids().zip(sheet.panels()) {
        let chart = sheet.chart(id)?;
        let flat = match &panel.region {
            Some(region) => {
                let flat = chart
                    .flatten(region, aim)
                    .map_err(|why| Refusal::Panel { panel: id, why })?;
                deviation = deviation.max(flat.deviation);
                Some(flat)
            }
            None => None,
        };
        flats.push(flat);
    }
    let mut joints = Vec::with_capacity(sheet.joints().len());
    for (id, joint) in sheet.joint_ids().zip(sheet.joints()) {
        let moved = |a: &Anchor| -> Result<Anchor, Refusal> {
            let chart = sheet.chart(a.panel)?;
            let dir = chart
                .push(a.origin, a.dir)
                .normalized()
                .ok_or(Refusal::Joint {
                    joint: id,
                    why: JointRefusal::NoDirection,
                })?;
            Ok(Anchor {
                panel: a.panel,
                origin: chart.point(a.origin),
                dir: *dir,
            })
        };
        joints.push(Joint {
            a: moved(&joint.a)?,
            b: moved(&joint.b)?,
            kind: joint.kind.clone(),
        });
    }

    let thickness = sheet.thickness();
    let offsets: Vec<Option<f64>> = joints
        .iter()
        .map(|j| match &j.kind {
            JointKind::Bend(bend) => {
                Some((sheet.rule().allowance(bend, thickness) - bend.setback(thickness) * 2.0).mm())
            }
            JointKind::Seam => Some(0.0),
            JointKind::Rip(_) => None,
        })
        .collect();
    let mut touching: Vec<Vec<JointId>> = vec![Vec::new(); n_panels];
    for ((id, joint), offset) in sheet.joint_ids().zip(&joints).zip(&offsets) {
        if offset.is_some() {
            for p in [joint.a.panel, joint.b.panel] {
                touching
                    .get_mut(p.index())
                    .ok_or(Refusal::NoPanel(p))?
                    .push(id);
            }
        }
    }

    // Each panel's area once, and the panels ranked by it once: most material first, then by
    // name, then by id.
    let areas: Vec<f64> = flats
        .iter()
        .map(|f| f.as_ref().map_or(0.0, |f| f.outline.area().value))
        .collect();
    let mut ranked: Vec<PanelId> = sheet.panel_ids().collect();
    ranked.sort_by(|&p, &q| {
        let area = |i: PanelId| areas.get(i.index()).copied().unwrap_or(0.0);
        let name = |i: PanelId| sheet.panel(i).map_or("", |x| x.name.as_str());
        area(q)
            .total_cmp(&area(p))
            .then_with(|| name(p).cmp(name(q)))
            .then_with(|| p.cmp(&q))
    });

    let mut walk = Walk {
        joints: &joints,
        offsets: &offsets,
        touching: &touching,
        placements: vec![None; n_panels],
        followed: vec![false; joints.len()],
    };
    let mut pieces = Vec::new();
    for &start in &ranked {
        if let Some(Some(at)) = anchor_of.get(start.index())
            && walk.unplaced(start)
        {
            pieces.push(walk.lay_out(start, *at)?);
        }
    }
    let held = pieces.len().max(1);
    for &start in &ranked {
        if walk.unplaced(start) {
            pieces.push(walk.lay_out(start, Rigid2::IDENTITY)?);
        }
    }
    let Walk {
        placements,
        followed,
        ..
    } = walk;
    let mut placements: Vec<Rigid2> = placements
        .into_iter()
        .zip(sheet.panel_ids())
        .map(|(p, id)| p.ok_or(Refusal::NoPanel(id)))
        .collect::<Result<_, _>>()?;

    let mut panels: Vec<Option<FlatPanel>> = flats
        .into_iter()
        .zip(&placements)
        .map(|(flat, place)| {
            flat.map(|f| FlatPanel {
                outline: place.outline(&f.outline),
                from: f
                    .from
                    .into_iter()
                    .map(|l| l.into_iter().map(EdgeFrom::Own).collect())
                    .collect(),
            })
        })
        .collect();

    // The pieces no anchor holds beside those it does, left to right, their lowest edges level.
    let gap = (thickness.mm() * 10.0).max(PIECE_GAP);
    let bounds: Vec<Option<Extent2d>> = pieces
        .iter()
        .map(|piece| piece_bounds(&panels, piece))
        .collect();
    let fixed = bounds
        .iter()
        .take(held)
        .flatten()
        .copied()
        .reduce(Extent2d::union);
    if let Some(first) = fixed {
        let mut x = first.x_max() + gap;
        for (piece, b) in pieces.iter().zip(&bounds).skip(held) {
            let Some(b) = b else { continue };
            let shift = Vec2::new(x - b.x_min(), first.y_min() - b.y_min());
            let by = Rigid2::IDENTITY.shifted(shift);
            for p in piece {
                if let Some(place) = placements.get_mut(p.index()) {
                    *place = place.shifted(shift);
                }
                if let Some(Some(flat)) = panels.get_mut(p.index()) {
                    flat.outline = by.outline(&flat.outline);
                }
            }
            x += b.size().x + gap;
        }
    }

    let mut out = Development {
        placements,
        panels,
        pieces,
        anchored: held,
        zones: Vec::new(),
        trims: Vec::new(),
        loops: Vec::new(),
        cuts: Vec::new(),
        deviation,
    };
    for (((id, joint), offset), &followed) in
        sheet.joint_ids().zip(&joints).zip(&offsets).zip(&followed)
    {
        let no_direction = Refusal::Joint {
            joint: id,
            why: JointRefusal::NoDirection,
        };
        let (Some(a), Some(b)) = (out.placement(joint.a.panel), out.placement(joint.b.panel))
        else {
            return Err(Refusal::NoPanel(joint.a.panel).into());
        };
        let frame = JointFrame::from_a(joint, &a).ok_or(no_direction)?;
        if let Some(offset) = offset
            && !followed
        {
            let fits = frame.place_b(joint, *offset).ok_or(no_direction)?;
            out.loops.push(Mismatch {
                joint: id,
                distance: b.point(joint.b.origin).distance(fits.point(joint.b.origin)),
                angle: fits.inverse().then(&b).angle().abs(),
            });
        }
        if let JointKind::Bend(bend) = &joint.kind {
            let (zone, trims) = bend_zone(sheet, &out, id, joint, bend, &frame)?;
            out.zones.extend(zone);
            out.trims.extend(trims);
        }
    }
    for cut in sheet.cuts() {
        let place = out
            .placement(cut.panel)
            .ok_or(Refusal::NoPanel(cut.panel))?;
        out.cuts.push(place.outline(&cut.region));
    }
    Ok(out)
}

/// The first part of `sheet` that SH4 builds: a rip, a corner, or a bend relief other than none
/// or a notch.
fn not_yet(sheet: &Sheet) -> Result<(), SheetError> {
    for (id, joint) in sheet.joint_ids().zip(sheet.joints()) {
        let cause = match &joint.kind {
            JointKind::Rip(_) => SheetCause::Rip(id),
            JointKind::Bend(bend) if !(plain(bend.relief.0) && plain(bend.relief.1)) => {
                SheetCause::Relief(id)
            }
            JointKind::Bend(_) | JointKind::Seam => continue,
        };
        return Err(SheetError::Unsupported(cause));
    }
    if sheet.corners().is_empty() {
        Ok(())
    } else {
        Err(SheetError::Unsupported(SheetCause::Corner(0)))
    }
}

/// A relief SH3 lays out: none, or a notch.
const fn plain(relief: Relief) -> bool {
    matches!(relief, Relief::None | Relief::Notch)
}

/// The layout's walk over bends and seams: where each panel is placed, and which joints placed
/// one.
struct Walk<'a> {
    joints: &'a [Joint],
    offsets: &'a [Option<f64>],
    touching: &'a [Vec<JointId>],
    placements: Vec<Option<Rigid2>>,
    followed: Vec<bool>,
}

impl Walk<'_> {
    /// Whether `panel` is not laid out yet.
    fn unplaced(&self, panel: PanelId) -> bool {
        self.placements
            .get(panel.index())
            .is_some_and(Option::is_none)
    }

    /// Lays out the piece that bends and seams hold together with `start`, put at `at`: a
    /// breadth-first walk that places each panel from the first joint that reaches it. Returns
    /// the piece's panels, `start` first.
    fn lay_out(&mut self, start: PanelId, at: Rigid2) -> Result<Vec<PanelId>, Refusal> {
        if let Some(slot) = self.placements.get_mut(start.index()) {
            *slot = Some(at);
        }
        let mut piece = vec![start];
        let mut next = 0;
        while let Some(&panel) = piece.get(next) {
            next += 1;
            let Some(Some(at)) = self.placements.get(panel.index()).copied() else {
                continue;
            };
            let touching = self
                .touching
                .get(panel.index())
                .map_or(&[][..], Vec::as_slice);
            for &j in touching {
                let (Some(joint), Some(Some(offset)), Some(false)) = (
                    self.joints.get(j.index()),
                    self.offsets.get(j.index()).copied(),
                    self.followed.get(j.index()).copied(),
                ) else {
                    continue;
                };
                let (other, placed) = if joint.a.panel == panel {
                    (
                        joint.b.panel,
                        JointFrame::from_a(joint, &at).and_then(|f| f.place_b(joint, offset)),
                    )
                } else {
                    (
                        joint.a.panel,
                        JointFrame::from_b(joint, &at, offset).and_then(|f| f.place_a(joint)),
                    )
                };
                if !self.unplaced(other) {
                    continue;
                }
                let placed = placed.ok_or(Refusal::Joint {
                    joint: j,
                    why: JointRefusal::NoDirection,
                })?;
                if let Some(slot) = self.placements.get_mut(other.index()) {
                    *slot = Some(placed);
                }
                if let Some(f) = self.followed.get_mut(j.index()) {
                    *f = true;
                }
                piece.push(other);
            }
        }
        Ok(piece)
    }
}

/// The box of a piece's material in the flat: its panels' outer loops.
fn piece_bounds(panels: &[Option<FlatPanel>], piece: &[PanelId]) -> Option<Extent2d> {
    piece
        .iter()
        .filter_map(|p| panels.get(p.index())?.as_ref())
        .flat_map(|f| f.outline.outer().iter().filter_map(Seg::hull))
        .reduce(Extent2d::union)
}

/// A bend's zone, and what it takes from its panels: each panel's band from its tangent line
/// across its anchor and a thickness past it, along the zone and, where the panel's tail is
/// trimmed or nothing of it lies beyond an end in the band, past that end.
fn bend_zone(
    sheet: &Sheet,
    dev: &Development,
    id: JointId,
    joint: &Joint,
    bend: &Bend,
    frame: &JointFrame,
) -> Result<(Option<Zone>, Vec<Trim>), SheetError> {
    let thickness = sheet.thickness();
    let width = sheet.rule().allowance(bend, thickness).mm();
    let setback = bend.setback(thickness).mm();
    // Across the joint, from the `a` anchor: the `a` panel's tangent line, then the zone, then
    // the `b` panel's tangent line.
    let (near_line, far_line) = (-setback, width - setback);
    let (near, far) = (bend.ends.near, bend.ends.far);
    let zone = if width > 0.0 && (near.1 > near.0 || far.1 > far.0) {
        let (n0, n1, f0, f1) = (
            frame.at(near.0, near_line),
            frame.at(near.1, near_line),
            frame.at(far.0, far_line),
            frame.at(far.1, far_line),
        );
        // Along the `a` side, up the end, back along the `b` side and down the start; an edge
        // of no length (a torn end's) left out.
        let segs: Vec<Seg> = [(n0, n1), (n1, f1), (f1, f0), (f0, n0)]
            .into_iter()
            .filter(|(s, e)| s != e)
            .map(|(start, end)| Seg::Line { start, end })
            .collect();
        let region = Outline::new(segs, Vec::new()).map_err(|e| {
            SheetError::Defect(SheetDefect::Zone {
                joint: id,
                fault: e.fault,
            })
        })?;
        Some(Zone {
            joint: id,
            region,
            near: [n0, n1],
            far: [f0, f1],
            panels: [joint.a.panel, joint.b.panel],
        })
    } else {
        None
    };

    let depth = setback + thickness.mm().max(REACH_TOL);
    // Where each end of the zone lies across the joint: on the line from its end on the `a`
    // panel's tangent line to its end on the `b` panel's, carried on across both bands.
    let end_at = |(n, f): (f64, f64), across: f64| {
        if far_line - near_line > ZONE_WIDTH_TOL {
            n + (f - n) * (across - near_line) / (far_line - near_line)
        } else {
            n
        }
    };
    let starts = (near.0, far.0);
    let ends = (near.1, far.1);
    let relieved = |r: Relief| matches!(r, Relief::Notch);
    let bands = [
        (joint.a.panel, near, near_line, depth, bend.tails.0),
        (joint.b.panel, far, far_line, -depth, bend.tails.1),
    ];
    let mut trims = Vec::new();
    for (panel, (u0, u1), line, depth, tail) in bands {
        let Some(flat) = dev.panel(panel) else {
            continue;
        };
        // The band's ends run on past the panel wherever nothing of the panel lies beyond them in
        // the band: always for a trimmed tail, and for a kept one where the panel ends with the
        // zone. Either way the cut is the same, and an end left on the panel's own edge would be
        // a rounding away from it, for the planar booleans to trip on.
        let reach = reach(flat);
        let (s0, s1) = match tail {
            Tail::Trim => (u0.min(u1) - reach, u0.max(u1) + reach),
            Tail::Keep => {
                let Some((lo, hi)) = band_extent(&flat.outline, frame, line, depth)
                    .map_err(|()| SheetCause::CurveInBand { joint: id, panel })
                    .map_err(SheetError::Unsupported)?
                else {
                    continue;
                };
                (
                    if lo >= u0 - EDGE_TOL || relieved(bend.relief.0) {
                        u0 - reach
                    } else {
                        u0
                    },
                    if hi <= u1 + EDGE_TOL || relieved(bend.relief.1) {
                        u1 + reach
                    } else {
                        u1
                    },
                )
            }
        };
        if s1 > s0 {
            let (e0, e1) = (s0 - u0, s1 - u1);
            let corners = [
                frame.at(end_at(starts, line) + e0, line),
                frame.at(end_at(ends, line) + e1, line),
                frame.at(end_at(ends, line + depth) + e1, line + depth),
                frame.at(end_at(starts, line + depth) + e0, line + depth),
            ];
            let polygon = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&start, &end)| Seg::Line { start, end })
                .collect();
            let region = Outline::new(polygon, Vec::new()).map_err(|e| {
                SheetError::Defect(SheetDefect::Trim {
                    joint: id,
                    panel,
                    fault: e.fault,
                })
            })?;
            let [c0, c1, ..] = corners;
            trims.push(Trim {
                panel,
                joint: id,
                region,
                line: [c0, c1],
            });
        }
    }
    Ok((zone, trims))
}

/// How far a panel's material reaches: the diagonal of its outer loop's box, which bounds how
/// far along a joint a band must run to pass it.
fn reach(flat: &FlatPanel) -> f64 {
    flat.outline
        .outer()
        .iter()
        .filter_map(Seg::hull)
        .reduce(Extent2d::union)
        .map_or(0.0, |b| b.size().length())
}

/// Where `outline`'s outer loop lies along the joint inside the band from `line` to
/// `line + depth` across it (and [`EDGE_TOL`] past each): the least and the greatest of its
/// points there, in the frame's `along`. `None` where nothing of it lies in the band.
///
/// A line is clipped to the band. An arc gives its ends, its circle's points furthest along the
/// joint and against it that it passes, and where it meets the band's lines, each in closed
/// form. Any other curve lies in its control points' box: one whose box keeps out of the band
/// gives nothing, and one whose box reaches into it is `Err(())`, for its crossings are SH4's.
fn band_extent(
    outline: &Outline,
    frame: &JointFrame,
    line: f64,
    depth: f64,
) -> Result<Option<(f64, f64)>, ()> {
    let (lo, hi) = (
        line.min(line + depth) - EDGE_TOL,
        line.max(line + depth) + EDGE_TOL,
    );
    let inside = |v: f64| (lo..=hi).contains(&v);
    let mut extent: Option<(f64, f64)> = None;
    let mut take = |u: f64| extent = Some(extent.map_or((u, u), |(a, b)| (a.min(u), b.max(u))));
    let (along, toward_b) = (*frame.along(), *frame.toward_b());
    for s in outline.outer() {
        match *s {
            Seg::Line { start, end } => {
                let ((u_a, v_a), (u_b, v_b)) = (frame.read(start), frame.read(end));
                let (t0, t1) = (v_a.min(v_b).max(lo), v_a.max(v_b).min(hi));
                if t0 <= t1 {
                    let at = |v: f64| {
                        if v_a == v_b {
                            u_a
                        } else {
                            u_a + (u_b - u_a) * (v - v_a) / (v_b - v_a)
                        }
                    };
                    if v_a == v_b {
                        take(u_a);
                        take(u_b);
                    } else {
                        take(at(t0));
                        take(at(t1));
                    }
                }
            }
            Seg::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [radius, a0, sweep] = arc_angles(centre, start, end, sense);
                let on_arc = |d: Vec2| {
                    sweep.abs() >= TAU
                        || ((fmath::atan2(d.y, d.x) - a0) * sweep.signum()).rem_euclid(TAU)
                            <= sweep.abs()
                };
                for p in [start, end] {
                    let (u, v) = frame.read(p);
                    if inside(v) {
                        take(u);
                    }
                }
                let (u_c, v_c) = frame.read(centre);
                for d in [along, -along] {
                    if on_arc(d) && inside(v_c) {
                        take(u_c + d.dot(along) * radius);
                    }
                }
                // The circle meets the line `level` across the joint `half` either way along
                // it from the centre's foot there.
                for level in [lo, hi] {
                    let off = level - v_c;
                    if off.abs() > radius {
                        continue;
                    }
                    let half = (radius * radius - off * off).sqrt();
                    for k in [-1.0, 1.0] {
                        if on_arc(toward_b * off + along * (half * k)) {
                            take(u_c + half * k);
                        }
                    }
                }
            }
            Seg::Conic { .. } | Seg::Cubic { .. } | Seg::Bezier { .. } => {
                let mut vs = s.control_points().into_iter().map(|p| frame.read(p).1);
                let first = vs.next().unwrap_or(f64::NAN);
                let (v_min, v_max) = vs.fold((first, first), |(a, b), v| (a.min(v), b.max(v)));
                if v_max >= lo && v_min <= hi {
                    return Err(());
                }
                if v_min.is_nan() || v_max.is_nan() {
                    return Err(());
                }
            }
        }
    }
    Ok(extent)
}
