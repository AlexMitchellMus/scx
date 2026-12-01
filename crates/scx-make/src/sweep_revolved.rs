// Written for solidcorex. Apache-2.0.
//! The whole-body sweep of a body of revolution (`CO25`, research 74 "CO25 as built").
//!
//! A body `T` whose every face is a surface of revolution about one line `B` (planes normal
//! to it, cylinders, cones and tori about it, spheres centred on it) is the revolve of its
//! meridian section. Two motions keep `B`'s direction and move it within the planes normal
//! to it: a turn about an axis `A` parallel to `B`, and a slide square to `B`. Under either,
//! with `P0` the plane through `B` square to the motion at the start (through `A` and `B`
//! for a turn, normal to the slide for a slide), the swept solid is
//!
//! ```text
//! S = H_back  ∪  Band  ∪  end(H_front)
//! ```
//!
//! - `T'` is `T` filled towards `B`: at each height along `B` the disc out to `T`'s farthest
//!   point. Its meridian section `M` (in `P0`, symmetric about `B`) is bounded by the right
//!   chain of `T`'s section (from its lowest to its highest point, a function of height) and
//!   that chain's mirror.
//! - `H_back` and `H_front` are the halves of `T'` behind and ahead of `P0`: the revolves of
//!   `M`'s right half about `B` over a half turn each.
//! - `Band` is `M` carried by the motion: its revolve about `A` over the turn, or its
//!   extrusion along the slide.
//! - `end` is the motion's end map.
//!
//! **Exact.** Every circle about `A` (every line along the slide) at a height meets `T'` in
//! one arc (segment) `[lo, hi]` that holds `P0`'s point, so the motion sweeps `[lo, hi + θ]`
//! of it: `H_back` holds `[lo, 0]`, `Band` `[0, θ]`, and `end(H_front)` `[θ, hi + θ]`. Where
//! `T` is not `T'` (a torus's hole), `T` meets that circle in `[lo, hi]` less gaps, each no
//! wider than the hole's reach `g` makes it (`2 asin(g / d)` about `A` at distance `d`, `2 g`
//! along a slide); when every gap is no wider than the motion, each gap point is reached
//! from the arc before it, so `T` sweeps what `T'` does. A motion shorter than a gap is
//! refused ([`SweepSolidUnsupported::Gap`]).
//!
//! The pieces' walls are revolves and an extrusion of `M`'s lines and arcs (planes,
//! cylinders, cones, spheres and tori), and they meet only along `M`'s boundary on `P0` and
//! on its copy at the end, so the walls alone are stitched into the solid: no caps, no
//! Boolean (the band's walls touch the halves' tangentially there, which the Boolean's
//! surface intersection cannot certify). A whole turn is the one revolve of `M` about `A`.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanError, section};
use scx_brep::op::Cx;
use scx_brep::{Brep, Document, FaceId, FaceSide, PcurveWriteError};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

use crate::error::{Defect, MakeError};
use crate::extrude::extrude_walls;
use crate::revolve::{Turn, revolve, revolve_sheet};
use crate::sweep_solid::{
    PARALLEL, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, face_region,
    moved,
};
use crate::sweep_turn::{arc_form, fraction, on_circle};

/// The line a body of revolution turns about: a point of it and its unit direction.
#[derive(Debug, Clone, Copy)]
struct Axis {
    at: Point3,
    dir: Vec3,
}

impl Axis {
    /// Whether the line through `p` along `d` is this one, to `zone`.
    fn holds(&self, p: Point3, d: Vec3, zone: f64) -> bool {
        d.cross(self.dir).length() <= PARALLEL && self.off(p) <= zone
    }

    /// The distance of `p` from the line.
    fn off(&self, p: Point3) -> f64 {
        (p - self.at).cross(self.dir).length()
    }
}

/// The axis `body` is a body of revolution about, or the first face that is not a surface of
/// revolution about the axis the faces before it gave. A body whose only curved faces are
/// spheres about one centre is one of revolution about every line through it: it takes the
/// one along `hint`. `Ok(None)` when no face fixes an axis (all planes).
fn axis_of(body: &Brep, hint: Vec3, zone: f64) -> Result<Option<Axis>, FaceId> {
    let mut axis: Option<Axis> = None;
    let mut centre: Option<Point3> = None;
    // Planes are checked once the axis is known.
    for face in body.faces() {
        let (at, dir) = match face.surface() {
            Surface::Plane(_) => continue,
            Surface::Cylinder(c) => (c.frame().origin(), c.frame().z().as_vec()),
            Surface::Cone(c) => (c.frame().origin(), c.frame().z().as_vec()),
            Surface::Torus(t) => (t.frame().origin(), t.frame().z().as_vec()),
            Surface::Sphere(s) => {
                let c = s.frame().origin();
                match &axis {
                    Some(a) if a.off(c) <= zone => continue,
                    Some(_) => return Err(face.id()),
                    // A sphere alone fixes no direction: take the next face's.
                    None => match centre {
                        Some(o) if (c - o).length() > zone => return Err(face.id()),
                        _ => {
                            centre = Some(c);
                            continue;
                        }
                    },
                }
            }
            _ => return Err(face.id()),
        };
        match &axis {
            None => axis = Some(Axis { at, dir }),
            Some(a) if a.holds(at, dir, zone) => {}
            Some(_) => return Err(face.id()),
        }
    }
    let axis = axis.or_else(|| centre.map(|at| Axis { at, dir: hint }));
    let Some(a) = axis else { return Ok(None) };
    for face in body.faces() {
        let fits = match face.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().cross(a.dir).length() <= PARALLEL,
            Surface::Sphere(s) => a.off(s.frame().origin()) <= zone,
            _ => true,
        };
        if !fits {
            return Err(face.id());
        }
    }
    Ok(Some(a))
}

/// Every face bounds material on exactly one side.
fn solid(body: &Brep) -> Result<(), SweepSolidError> {
    for face in body.faces() {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                face: face.id(),
            }));
        }
    }
    Ok(())
}

/// The filled meridian section of a body of revolution in the plane `P0`, read in `frame`
/// (`x` across `B` from it, `y` along `B`).
struct Hull {
    /// `M`: the right chain and its mirror.
    full: Region,
    /// `M`'s right half, `x >= 0`.
    half: Region,
    /// The farthest `x` of `M`.
    reach: f64,
    /// The farthest `x` of a gap (`M` less `T`'s section), 0 when there is none.
    gap: f64,
    /// The right chain, from its lowest point to its highest, each piece rising.
    chain: Vec<Segment>,
}

/// `seg` split where its height (`y`) is least and greatest, each piece in order.
fn monotone(seg: &Segment, zone: f64) -> Result<Vec<Segment>, SweepSolidError> {
    let Some((c, rho, a0, sweep)) = arc_form(seg)? else {
        return Ok(vec![*seg]);
    };
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let mut fr: Vec<f64> = if matches!(seg, Segment::Circle { .. }) {
        // A whole circle starts at the bottom and is cut at the top.
        return Ok(vec![
            Segment::arc(
                c,
                on_circle(c, rho, -FRAC_PI_2),
                on_circle(c, rho, FRAC_PI_2),
                sense,
            ),
            Segment::arc(
                c,
                on_circle(c, rho, FRAC_PI_2),
                on_circle(c, rho, -FRAC_PI_2),
                sense,
            ),
        ]);
    } else {
        [FRAC_PI_2, -FRAC_PI_2]
            .into_iter()
            .filter_map(|b| fraction(a0, sweep, b))
            .filter(|f| f * sweep.abs() * rho > zone && (1.0 - f) * sweep.abs() * rho > zone)
            .collect()
    };
    fr.sort_by(f64::total_cmp);
    let mut pts = vec![seg.start()];
    pts.extend(fr.iter().map(|f| on_circle(c, rho, a0 + sweep * f)));
    pts.push(seg.end());
    Ok(pts
        .windows(2)
        .filter_map(|w| match *w {
            [p, q] => Some(Segment::arc(c, p, q, sense)),
            _ => None,
        })
        .collect())
}

/// The least and greatest `x` over `seg`.
fn x_span(seg: &Segment) -> Result<[f64; 2], SweepSolidError> {
    let whole = matches!(seg, Segment::Circle { .. });
    let (s, e) = (seg.start().x, seg.end().x);
    let mut span = if whole {
        [f64::INFINITY, f64::NEG_INFINITY]
    } else {
        [s.min(e), s.max(e)]
    };
    if let Some((c, rho, a0, sweep)) = arc_form(seg)? {
        for b in [0.0, PI] {
            if whole || fraction(a0, sweep, b).is_some() {
                let x = c.x + rho * fmath::cos(b);
                span = [span[0].min(x), span[1].max(x)];
            }
        }
    }
    Ok(span)
}

/// The greatest `|x|` over `seg`.
fn x_reach(seg: &Segment) -> Result<f64, SweepSolidError> {
    let [lo, hi] = x_span(seg)?;
    Ok(lo.abs().max(hi.abs()))
}

/// `seg` mirrored across `x = 0` (`flip_x`) and/or `y = 0` (`flip_y`), then moved by `dx`.
fn mapped(seg: &Segment, flip_x: bool, flip_y: bool, dx: f64) -> Result<Segment, SweepSolidError> {
    let sx = if flip_x { -1.0 } else { 1.0 };
    let sy = if flip_y { -1.0 } else { 1.0 };
    // One mirror reverses the turning sense; two keep it.
    remapped(
        seg,
        |p| Point2::new(sx * p.x + dx, sy * p.y),
        flip_x != flip_y,
    )
}

/// `seg` with every point within `zone` of the axis `x = 0` put on it, so a chain that
/// starts or ends on the axis meets its mirror exactly.
fn snapped(seg: &Segment, zone: f64) -> Result<Segment, SweepSolidError> {
    let on = |p: Point2| {
        if p.x.abs() <= zone {
            Point2::new(0.0, p.y)
        } else {
            p
        }
    };
    remapped(seg, on, false)
}

/// `seg` with its points mapped by `m`, its turning sense reversed when `mirror`.
fn remapped(
    seg: &Segment,
    m: impl Fn(Point2) -> Point2,
    mirror: bool,
) -> Result<Segment, SweepSolidError> {
    let flip = |s: Sense| match (mirror, s) {
        (false, s) => s,
        (true, Sense::Forward) => Sense::Reversed,
        (true, Sense::Reversed) => Sense::Forward,
    };
    Ok(match *seg {
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), flip(sense)),
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Segment::circle(m(centre), radius, flip(sense)),
        _ => {
            return Err(SweepSolidError::Defect {
                why: "a hull segment of an unknown kind",
            });
        }
    })
}

/// The hull of `body`'s section by the plane of `frame` (`x` across `B`, `y` along it).
fn hull(body: &Brep, frame: &Frame, cx: &mut Cx<'_>) -> Result<Hull, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let unsupported = || SweepSolidError::Unsupported(SweepSolidUnsupported::Profile);
    let cut = section(body, &Surface::Plane(Plane::new(*frame)), cx)?;
    let mut faces = Vec::new();
    for face in cut.body.faces() {
        faces.push(face_region(face, frame, res)?);
    }
    // The section's faces may be split where the body's faces are (a seam in the plane):
    // their union is the section.
    let mut budget = cx.budget();
    let refs: Vec<&Region> = faces.iter().collect();
    let regions: Vec<Region> =
        scx_planar::boolean(&refs, &[], RegionOp::Union, res, &mut budget, cx.stop)
            .map_err(SweepSolidError::Planar)?
            .into_iter()
            .map(|piece| piece.region)
            .collect();
    // A body of revolution's section is symmetric about `B`: one region across it, or a
    // region and its mirror that keep off it. The one reaching farthest across gives the
    // right chain.
    let mut best: Option<(f64, usize)> = None;
    for (i, r) in regions.iter().enumerate() {
        let mut hi = f64::NEG_INFINITY;
        for seg in r.outer().segments() {
            hi = hi.max(x_span(seg)?[1]);
        }
        if best.is_none_or(|(b, _)| hi > b) {
            best = Some((hi, i));
        }
    }
    let (_, chosen) = best.ok_or(SweepSolidError::Defect {
        why: "the body has no section through its axis",
    })?;
    let region = regions.get(chosen).ok_or_else(unsupported)?;
    let mut near = f64::INFINITY;
    for seg in region.outer().segments() {
        near = near.min(x_span(seg)?[0]);
    }
    if regions.len() > 2 || (regions.len() == 2 && near <= zone) {
        return Err(unsupported());
    }
    // The outer loop (counter-clockwise) cut into pieces monotone in height.
    let mut pieces: Vec<Segment> = Vec::new();
    for seg in region.outer().segments() {
        for piece in monotone(seg, zone)? {
            pieces.push(snapped(&piece, zone)?);
        }
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in &pieces {
        lo = lo.min(p.start().y);
        hi = hi.max(p.start().y);
    }
    // The rightmost lowest point starts the chain.
    let first = pieces
        .iter()
        .enumerate()
        .filter(|(_, p)| p.start().y <= lo + zone)
        .max_by(|(_, p), (_, q)| p.start().x.total_cmp(&q.start().x))
        .map(|(i, _)| i)
        .ok_or_else(unsupported)?;
    let mut chain: Vec<Segment> = Vec::new();
    for &seg in pieces.iter().cycle().skip(first).take(pieces.len()) {
        if seg.start().y >= hi - zone {
            break;
        }
        // Each piece must rise: the chain is then a function of height, every height
        // meeting it once, and (the loop running counter-clockwise) the section's farthest
        // point there.
        if seg.end().y < seg.start().y - zone || seg.start().x < -zone || seg.end().x < -zone {
            return Err(unsupported());
        }
        chain.push(seg);
    }
    let (Some(bottom), Some(top)) = (
        chain.first().map(Segment::start),
        chain.last().map(Segment::end),
    ) else {
        return Err(unsupported());
    };
    if top.y < hi - zone {
        return Err(unsupported());
    }
    // M: the chain up, across the top, its mirror down, across the bottom.
    let mut outer = chain.clone();
    if top.x > zone {
        outer.push(Segment::line(top, Point2::new(-top.x, top.y)));
    }
    for seg in chain.iter().rev() {
        outer.push(mapped(&seg.reversed(), true, false, 0.0)?);
    }
    if bottom.x > zone {
        outer.push(Segment::line(Point2::new(-bottom.x, bottom.y), bottom));
    }
    let full = Region::new(outer, Vec::new(), res).map_err(|_| unsupported())?;
    // The right half: the chain, the top to the axis, the axis down, the bottom back.
    let mut right = chain.clone();
    let on_axis = |y: f64| Point2::new(0.0, y);
    if top.x > zone {
        right.push(Segment::line(top, on_axis(top.y)));
    }
    right.push(Segment::line(on_axis(top.y), on_axis(bottom.y)));
    if bottom.x > zone {
        right.push(Segment::line(on_axis(bottom.y), bottom));
    }
    let half = Region::new(right, Vec::new(), res).map_err(|_| unsupported())?;
    let mut reach: f64 = 0.0;
    for seg in full.outer().segments() {
        reach = reach.max(x_reach(seg)?);
    }
    // The section must lie in M (a rising chain may still leave a piece of the loop past it,
    // an overhang), and the gaps are M less the section: a torus's hole, a well in the top.
    let refs: Vec<&Region> = regions.iter().collect();
    let outside = scx_planar::boolean(
        &refs,
        &[&full],
        RegionOp::Subtract,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(SweepSolidError::Planar)?;
    if !outside.is_empty() {
        return Err(unsupported());
    }
    let gaps = scx_planar::boolean(
        &[&full],
        &refs,
        RegionOp::Subtract,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(SweepSolidError::Planar)?;
    let mut gap: f64 = 0.0;
    for g in &gaps {
        for lp in core::iter::once(g.region.outer()).chain(g.region.holes()) {
            for seg in lp.segments() {
                gap = gap.max(x_reach(seg)?);
            }
        }
    }
    Ok(Hull {
        full,
        half,
        reach,
        gap,
        chain,
    })
}

/// `region` with every segment mapped by [`mapped`].
fn region_mapped(
    region: &Region,
    flip_y: bool,
    dx: f64,
    res: Resolution,
) -> Result<Region, SweepSolidError> {
    let segs = region
        .outer()
        .segments()
        .iter()
        .map(|s| mapped(s, false, flip_y, dx))
        .collect::<Result<Vec<_>, _>>()?;
    Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))
}

/// The walls of the halves `H_back` and `H_front` of `T'` about `frame`'s y axis, as sheets.
fn halves(hull: &Hull, frame: &Frame, doc: Document) -> Result<[Brep; 2], SweepSolidError> {
    let back = revolve_sheet(
        &hull.half,
        frame,
        Turn::Partial { from: -PI, to: 0.0 },
        &doc,
    )?;
    let front = revolve_sheet(&hull.half, frame, Turn::Partial { from: 0.0, to: PI }, &doc)?;
    Ok([back.body, front.body])
}

/// The three sheets stitched into the swept solid. They meet only along `M`'s boundary in
/// the start plane and its copy at the end (the caller has checked the end's half keeps off
/// the start's), so the stitch joins each edge to exactly one partner and closes the body;
/// no Boolean is needed, and none could be used: the band's walls touch the halves' walls
/// tangentially along those edges.
fn stitched(sheets: &[Brep; 3], cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let [back, band, front] = sheets;
    let done = stitch(&[back, band, front], Want::Solid, cx).map_err(SweepSolidError::Join)?;
    Ok(Swept {
        body: done.done.body,
        route: Route::Revolved,
        pieces: 3,
    })
}

/// [`sweep_turn`](crate::sweep_turn) for a body the slab route does not take (`misfit` is
/// its first face that is no plane parallel or normal to the axis and no cylinder parallel
/// to it): built here when the body is one of revolution about a line parallel to the axis,
/// else refused as [`SweepSolidUnsupported::Turned`] at `misfit`. `k` is the unit axis and
/// `angle` positive.
pub(crate) fn turn(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let turned = SweepSolidError::Unsupported(SweepSolidUnsupported::Turned { face: misfit });
    let b = match axis_of(body, k, zone) {
        Ok(Some(b)) if b.dir.cross(k).length() <= PARALLEL => b,
        Ok(Some(_) | None) => return Err(turned),
        Err(face) => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Turned { face },
            ));
        }
    };
    solid(body)?;
    // `B`'s foot on the axis and the direction from the axis to `B`.
    let rel = b.at - origin;
    let foot = origin + k * rel.dot(k);
    let to_b = b.at - foot;
    let d = to_b.length();
    let e = to_b.normalized().ok_or(SweepSolidError::Unsupported(
        SweepSolidUnsupported::AcrossAxis,
    ))?;
    let e = e.as_vec();
    let frame_b = Frame::new(b.at, e.cross(k), e).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    let hull = hull(body, &frame_b, cx)?;
    if hull.reach >= d - zone {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::AcrossAxis,
        ));
    }
    if angle * (d + hull.reach) <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [k.x, k.y, k.z],
            angle,
        }));
    }
    let whole = (TAU - angle) * (d + hull.reach) <= zone;
    // A gap of half-width `g` about `B` spans at most `2 asin(g / d)` about the axis.
    if !whole && hull.gap > 0.0 && 2.0 * fmath::asin(hull.gap / d) > angle {
        return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap));
    }
    let frame_a = Frame::new(foot, e.cross(k), e).ok_or(SweepSolidError::Defect {
        why: "the axis plane has no frame",
    })?;
    let band_region = region_mapped(&hull.full, false, d, doc.resolution())?;
    if whole {
        let band = revolve(&band_region, &frame_a, Turn::Full, &doc)?;
        return Ok(Swept {
            body: band.body,
            route: Route::Revolved,
            pieces: 1,
        });
    }
    // The halves reach `asin(reach / d)` about the axis either side of their planes: the
    // end's must keep off the start's.
    if angle + 2.0 * fmath::asin(hull.reach / d) + zone / d >= TAU {
        return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Wrap));
    }
    let band = revolve_sheet(
        &band_region,
        &frame_a,
        Turn::Partial {
            from: 0.0,
            to: angle,
        },
        &doc,
    )?;
    let [back, front] = halves(&hull, &frame_b, doc)?;
    let end = Affine::rotation(origin, k, angle).map_err(|_| SweepSolidError::Defect {
        why: "the turn has no map",
    })?;
    let front = moved(&front, &end, doc)?;
    stitched(&[back, band.body, front], cx)
}

/// [`sweep_solid`](crate::sweep_solid)'s slide by `v` (unit `dir`) for a body with a torus
/// face (`torus`, the first): built here when the body is one of revolution about a line
/// square to the slide, else refused as [`SweepSolidUnsupported::TorusSlide`].
pub(crate) fn slide(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    torus: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let refused = SweepSolidError::Unsupported(SweepSolidUnsupported::TorusSlide { face: torus });
    let b = match axis_of(body, Vec3::Z, zone) {
        Ok(Some(b)) if b.dir.dot(dir).abs() <= PARALLEL => b,
        Ok(_) => return Err(refused),
        Err(face) => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Surface { face },
            ));
        }
    };
    solid(body)?;
    // x across `B` square to the slide, so the half turn from x to -x runs through `dir`.
    let e = dir.cross(b.dir);
    let frame_b = Frame::new(b.at, e.cross(b.dir), e).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    let hull = hull(body, &frame_b, cx)?;
    let len = v.length();
    if 2.0 * hull.gap > len {
        return Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Gap));
    }
    // The band: M extruded along the slide. In a frame whose z is the slide and x is `e`,
    // y is minus `B`'s direction.
    let frame_s = Frame::new(b.at, dir, e).ok_or(SweepSolidError::Defect {
        why: "the slide has no frame",
    })?;
    let band_region = region_mapped(&hull.full, true, 0.0, doc.resolution())?;
    let band = extrude_walls(&band_region, &frame_s, [0.0, len], doc)?;
    let [back, front] = halves(&hull, &frame_b, doc)?;
    let front = moved(&front, &Affine::translation(v), doc)?;
    stitched(&[back, band, front], cx)
}

/// [`sweep_solid`](crate::sweep_solid)'s slide by `v` (unit `dir`) along the axis of a body
/// of revolution that has a cone face, built here; `None` for any other body (the caller's
/// routes take it): one with no cone, not of revolution about a line along the slide, not
/// solid, with a gap (a hole about the axis), whose meridian has an arc, or whose right chain
/// does not rise to its farthest point and then fall back (a waist).
///
/// **Exact.** Every line along the slide is a line along `B`, so the swept solid is the
/// revolve of the half section swept along `B`: at height `h` it reaches
/// `max r(h - t), 0 <= t <= d`, `r` the chain's radius. With the chain rising in `r` to its
/// farthest point `p` and falling after it, that is the chain up to `p`, the segment from `p`
/// to `p + d`, and the rest of the chain carried by `d` (a downward slide carries the part up
/// to `p` instead). The section is written down from those pieces and revolved: no Boolean,
/// of solids or of regions. The union of the body and its moved copy, which this replaces,
/// meets two coaxial cones as near as the slide is short, which the Boolean cannot always
/// certify (research 74, the as-built note for task `MR1y`).
pub(crate) fn along(
    body: &Brep,
    v: Vec3,
    dir: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Option<Swept>, SweepSolidError> {
    if !body
        .faces()
        .any(|f| matches!(f.surface(), Surface::Cone(_)))
    {
        return Ok(None);
    }
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let b = match axis_of(body, dir, zone) {
        Ok(Some(b)) if b.dir.cross(dir).length() <= PARALLEL => b,
        _ => return Ok(None),
    };
    if solid(body).is_err() {
        return Ok(None);
    }
    // x square to `B`, y along it.
    let across = if b.dir.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let x = b.dir.cross(across);
    let frame = Frame::new(b.at, x.cross(b.dir), x).ok_or(SweepSolidError::Defect {
        why: "the section plane has no frame",
    })?;
    // A section the Boolean cannot cut leaves the body to the union. The one known is a cone
    // within about 1e-9 of a cylinder, whose apex is so far out that its pcurves do not close
    // (`imprint_loops`); the union builds it (74 "MR1y as built", Open).
    let hull = match hull(body, &frame, cx) {
        Ok(h) => h,
        Err(
            SweepSolidError::Unsupported(_)
            | SweepSolidError::Boolean(BooleanError::Defect(_) | BooleanError::Unsupported(_)),
        ) => return Ok(None),
        Err(e) => return Err(e),
    };
    if hull.gap > 0.0 {
        return Ok(None);
    }
    let mut ends: Vec<Point2> = Vec::with_capacity(hull.chain.len() + 1);
    for seg in &hull.chain {
        let &Segment::Line { start, end } = seg else {
            return Ok(None);
        };
        if ends.is_empty() {
            ends.push(start);
        }
        ends.push(end);
    }
    // The farthest point, and the chain rising to it and falling after it.
    let Some(peak) = ends
        .iter()
        .enumerate()
        .max_by(|(_, p), (_, q)| p.x.total_cmp(&q.x))
        .map(|(i, _)| i)
    else {
        return Ok(None);
    };
    let pairs = || ends.iter().zip(ends.iter().skip(1));
    let rises = pairs().take(peak).all(|(a, b)| b.x >= a.x);
    let falls = pairs().skip(peak).all(|(a, b)| b.x <= a.x);
    if !(rises && falls) {
        return Ok(None);
    }
    let d = v.dot(b.dir);
    let by = |p: Point2, k: f64| Point2::new(p.x, p.y + k);
    // Up to the peak carried by `low`, after it by `high`.
    let (low, high) = if d > 0.0 { (0.0, d) } else { (d, 0.0) };
    let mut pts: Vec<Point2> = Vec::with_capacity(ends.len() + 3);
    for (i, &p) in ends.iter().enumerate() {
        match i.cmp(&peak) {
            core::cmp::Ordering::Less => pts.push(by(p, low)),
            core::cmp::Ordering::Equal => {
                pts.push(by(p, low));
                pts.push(by(p, high));
            }
            core::cmp::Ordering::Greater => pts.push(by(p, high)),
        }
    }
    // Across the top to the axis, down it, and back to the bottom.
    let (Some(&bottom), Some(&top)) = (pts.first(), pts.last()) else {
        return Ok(None);
    };
    let on_axis = |y: f64| Point2::new(0.0, y);
    if top.x > zone {
        pts.push(on_axis(top.y));
    }
    pts.push(on_axis(bottom.y));
    if bottom.x <= zone {
        pts.pop();
    }
    let mut segs: Vec<Segment> = pts
        .iter()
        .zip(pts.iter().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    if let (Some(&last), Some(&first)) = (pts.last(), pts.first()) {
        segs.push(Segment::line(last, first));
    }
    let section =
        Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))?;
    // A cone whose radii differ by a hair over the zone is one `revolve` cannot place a
    // circle's pcurve on (`pcurve_needs_fit`; radii 4 and 4 + 1e-5 in any frame): such a body
    // is left to the union, which builds it within the bound (74 "MR1y as built", Open).
    let made = match revolve(&section, &frame, Turn::Full, &doc) {
        Ok(made) => made,
        Err(MakeError::Defect(Defect::Pcurve(PcurveWriteError::NeedsFit { .. }))) => {
            return Ok(None);
        }
        Err(e) => return Err(e.into()),
    };
    Ok(Some(Swept {
        body: made.body,
        route: Route::Revolved,
        pieces: 1,
    }))
}
