// Written for solidcorex. Apache-2.0.
//! The concave round between a post and a pointed pin (#1103). The axes intersect at
//! right angles. At angle t about the pin the ball centre has axial and radial
//! coordinates x and q. It touches the post when x² + q² sin²(t) = (R+r)².
//! The pin's offset changes from cone to rim at (h-r sin b, a+r cos b), with b
//! the cone's half angle. Substitution gives all changes of contact directly.
//! Trace each run on its own support, sharing the section at each change. The
//! untouched parts of the cone are the lunes between its rail and the rim.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{BooleanError, Cut, imprint_curves};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{StitchError, Want};
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{PcurveAim, PcurveFit, PcurveFitError, Surface, fit_pcurve};

use crate::groove_net::{RimNet, Rolling, Track};
use crate::insert::use_bound;
use crate::past_opening::faces_of;
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_sheet};
use crate::{
    BlendAsk, BlendOptions, Blended, EdgeRoll, InsertError, MadeBlend, MadeFace, Overflow, RollWhy,
};

struct Pin {
    origin: Point3,
    track: Track,
    change: f64,
    edge: EdgeId,
    ring: Vec<EdgeId>,
    cone: FaceId,
    post: FaceId,
    rim: EdgeId,
    circle: Circle,
}

/// Only a whole junction of two outward walls with the other ends clear. A
/// pick can name the pieces into which the two faces' seams cut the junction.
fn pin(body: &Brep, ask: &BlendAsk) -> Option<Pin> {
    let crate::Size::Radius(radius) = ask.size else {
        return None;
    };
    let r = radius.mm();
    if ask.section != Section::Circle || !(r > 0.0 && r.is_finite()) || body.faces().len() != 6 {
        return None;
    }
    let edge = *ask.edges.first()?;
    let pair = faces_of(body, edge);
    let &[f, g] = pair.as_slice() else {
        return None;
    };
    let (cone, post) = if matches!(body.face(f)?.surface(), Surface::Cone(_)) {
        (f, g)
    } else {
        (g, f)
    };
    let Surface::Cone(tip) = body.face(cone)?.surface() else {
        return None;
    };
    let Surface::Cylinder(wall) = body.face(post)?.surface() else {
        return None;
    };
    let shaft = body
        .faces()
        .find(|f| f.id() != post && matches!(f.surface(), Surface::Cylinder(_)))?;
    let Surface::Cylinder(pin) = shaft.surface() else {
        return None;
    };
    let outside = |f, sense| {
        crate::chain::solid_on(body, f, Side::Back) == (sense == Sense::Forward)
            && crate::chain::solid_on(body, f, Side::Front) != (sense == Sense::Forward)
    };
    if !outside(cone, tip.sense())
        || !outside(post, wall.sense())
        || !outside(shaft.id(), pin.sense())
    {
        return None;
    }

    let mut ring = Vec::new();
    let mut rims = Vec::new();
    for e in body.face(cone)?.uses().map(scx_brep::Use::edge) {
        if e.fins().any(|fin| fin.face == post) {
            ring.push(e.id());
        } else if e.fins().any(|fin| fin.face == shaft.id()) {
            rims.push(e.id());
        } else if !e.fins().all(|fin| fin.face == cone) {
            return None;
        }
    }
    if ask
        .edges
        .iter()
        .enumerate()
        .any(|(i, e)| !ring.contains(e) || ask.edges.iter().take(i).any(|x| x == e))
    {
        return None;
    }
    let mut picked = ask.edges.clone();
    let mut i = 0;
    while let Some(&e) = picked.get(i) {
        for v in body.edge(e)?.ends() {
            if let Some(next) = crate::seam_continuation(body, e, v).ok().flatten()
                && ring.contains(&next)
                && !picked.contains(&next)
            {
                picked.push(next);
            }
        }
        i += 1;
    }
    if picked.len() != ring.len() {
        return None;
    }
    let &[rim] = rims.as_slice() else { return None };
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = body.edge(rim)?.shape()
    else {
        return None;
    };
    let end = c.frame().origin();
    let x = Vec3::from(tip.frame().z()) * tip.slope_along_z().signum();
    let z = Vec3::from(wall.frame().z());
    let y = z.cross(x);
    let base = wall.frame().origin();
    let origin = base + z * (end - base).dot(z);
    let h = (end - origin).dot(x);
    let a = c.radius().mm();
    let post_r = wall.radius().mm();
    let zone = body.resolution().zone().mm();
    let half = tip.half_angle().abs();
    let apex = tip.pole().point;
    let d = (apex - origin).dot(x);
    // These are equalities of the input surfaces, to rounding only. In particular
    // a tilted pin or a pin offset to one side needs a different trace.
    let tol = (a + h + post_r) * 256.0 * f64::EPSILON;
    let on_axis = |p: Point3| (p - origin).cross(x).length() <= tol;
    if !(tol < zone * 0.001
        && x.dot(z).abs() * h <= tol
        && on_axis(end)
        && on_axis(apex)
        && on_axis(pin.frame().origin())
        && Vec3::from(pin.frame().z()).cross(x).length() * a <= tol
        && Vec3::from(c.frame().z()).cross(x).length() * a <= tol
        && (pin.radius().mm() - a).abs() <= tol
        && ((h - d) * tip.slope().abs() - a).abs() <= tol
        && (interval.max() - interval.min() - TAU).abs() * a <= tol
        && d > zone
        && d < post_r - zone
        && a < post_r
        && post_r + r < h - zone)
    {
        return None;
    }
    let (sin, cos) = fmath::sin_cos(half);
    let xc = h - r * sin;
    let qc = a + r * cos;
    let p = post_r + r;
    if p <= xc + zone {
        return None;
    }
    let s = (p - xc) * (p + xc) / (qc * qc);
    let change = fmath::asin(s.min(1.0).sqrt());
    let mut caps = [false; 3];
    for face in body
        .faces()
        .filter(|f| f.id() != post && f.id() != cone && f.id() != shaft.id())
    {
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let n = Vec3::from(plane.frame().z());
        let delta = plane.frame().origin() - origin;
        if n.cross(z).length() * post_r <= tol && delta.dot(z).abs() > a + r + zone {
            if delta.dot(z) > 0.0 {
                caps[1] = true;
            } else {
                caps[0] = true;
            }
        } else if n.cross(x).length() * a <= tol && delta.dot(x) > h + zone {
            caps[2] = true;
        } else {
            return None;
        }
    }
    if !caps.into_iter().all(|c| c) {
        return None;
    }
    let circle = Circle::new(Frame::new(end, -x, z)?, c.radius(), Sense::Forward).ok()?;
    let track = Track {
        axes: [x, y, z],
        post: post_r,
        h,
        a,
        half,
        r,
        rim: true,
    };
    Some(Pin {
        origin,
        track,
        change,
        edge,
        ring,
        cone,
        post,
        rim,
        circle,
    })
}

impl Pin {
    fn refused(&self) -> InsertError {
        InsertError::Unrolled {
            overflow: Box::new(Overflow::Off {
                chain: 0,
                edge: self.edge,
                face: self.cone,
            }),
            why: RollWhy::NotExact,
        }
    }

    /// The top and bottom sections are shared even when the whole rim is reached.
    fn runs(&self, budget: &mut Budget, cx: &Cx<'_>) -> Result<Vec<(bool, RimNet)>, InsertError> {
        let mut out = Vec::new();
        let within = cx.doc.resolution().net_goal().mm() * 0.1;
        for start in [0.0, PI] {
            let end = start + PI;
            let cuts = if self.change >= PI * 0.5 {
                vec![start, end]
            } else {
                vec![start, start + self.change, end - self.change, end]
            };
            for (i, pair) in cuts.windows(2).enumerate() {
                let rim = i != 1;
                let &[lo, hi] = pair else {
                    return Err(self.refused());
                };
                let run = Extent1d::new(lo, hi).ok_or_else(|| self.refused())?;
                let net = Track { rim, ..self.track }
                    .net(self.origin, run, within, budget, cx.stop)?
                    .ok_or_else(|| self.refused())?;
                out.push((rim, net));
            }
        }
        Ok(out)
    }
}

/// Three sides per run: the section it starts on, the post rail and the
/// contact on the pin. A run still on the cone has its rim arc as well.
#[derive(Default)]
struct Band {
    vertices: Vec<Point3>,
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    rolls: Vec<Option<MadeBlend>>,
    cuts: Vec<Cut>,
}

impl Band {
    fn edge(&mut self, curve: Curve, over: Extent1d, ends: [usize; 2]) -> usize {
        let i = self.edges.len();
        self.edges.push(RegionEdge {
            curve,
            over,
            ends,
            accuracy: None,
        });
        i
    }
}

impl Pin {
    fn fit(
        &self,
        curve: &Curve,
        on: &Surface,
        run: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<PcurveFit, InsertError> {
        let res = cx.doc.resolution();
        fit_pcurve(
            curve,
            on,
            run,
            PcurveAim::within(res.approx().mm()),
            res,
            budget,
            cx.stop,
        )
        .map_err(|e| match e {
            PcurveFitError::Exhausted(x) => InsertError::Exhausted(x),
            PcurveFitError::Stopped => InsertError::Stopped,
            _ => self.refused(),
        })
    }

    fn band(&self, body: &Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Band, InsertError> {
        let bad = || self.refused();
        let original = |id| match body.edge(id).ok_or_else(bad)?.shape() {
            EdgeShape::Curve { curve, .. } => Ok(curve.clone()),
            EdgeShape::Collapsed => Err(bad()),
        };
        let face = |id| body.face(id).map(scx_brep::Face::surface).ok_or_else(bad);
        let support = |id, rail| {
            let side = if crate::chain::solid_on(body, id, Side::Back) {
                Side::Front
            } else {
                Side::Back
            };
            Ok::<_, InsertError>(Support::new(Arc::new(face(id)?.clone()), side, rail))
        };
        let mut band = Band::default();
        let runs = self.runs(budget, cx)?;
        for (i, (_, net)) in runs.iter().enumerate() {
            let rib = Curve::Nurbs(net.ends[0].clone());
            let over = net.ends[0].domain();
            band.vertices.extend([
                rib.point(over.min()),
                self.circle.point(net.rail.domain().min()),
            ]);
            band.edge(rib, over, [2 * i, 2 * i + 1]);
        }
        let size = Size::Constant(Length::from_mm(self.track.r));
        for (i, (rim, net)) in runs.iter().enumerate() {
            let j = (i + 1) % runs.len();
            let run = net.rail.domain();
            let rail = Curve::Nurbs(net.rail.clone());
            let post = support(
                self.post,
                self.fit(&rail, face(self.post)?, run, budget, cx)?.curve(),
            )?;
            band.cuts.push(Cut::over(rail.clone(), run));
            let low = band.edge(rail, run, [2 * i, 2 * j]);
            let ends = [2 * i + 1, 2 * j + 1];
            let arc = band.edge(Curve::Circle(self.circle), run, ends);
            let spine = original(self.edge)?;
            let (high, roll) = if *rim {
                (
                    arc,
                    MadeBlend::OnEdge(EdgeRoll {
                        support: post,
                        rim: self.rim,
                        rim_curve: original(self.rim)?,
                        spine,
                        size: size.clone(),
                        section: Section::Circle,
                        round: None,
                    }),
                )
            } else {
                let cone = face(self.cone)?;
                let crest = Curve::Nurbs(net.crest.clone());
                let fit = self.fit(&crest, cone, run, budget, cx)?;
                let bound = match &fit {
                    PcurveFit::Fitted(f) => use_bound(Some(f.bound)),
                    PcurveFit::Exact(pc) => {
                        crate::insert::form_bound(cone, pc, &crest, run, cx.doc.resolution())
                    }
                }
                .map_err(|_| bad())?;
                let high = band.edge(crest, run, ends);
                band.faces.push(RegionFace {
                    surface: cone.clone(),
                    uses: vec![
                        RegionUse {
                            edge: high,
                            sense: Sense::Forward,
                            pcurve: Some(fit.curve()),
                            bound,
                        },
                        RegionUse {
                            edge: arc,
                            sense: Sense::Reversed,
                            pcurve: None,
                            bound: None,
                        },
                    ],
                });
                band.rolls.push(None);
                let pin = support(self.cone, fit.curve())?;
                let blend = Blend::new([post, pin], spine, size.clone(), Section::Circle)
                    .map_err(|_| bad())?;
                (high, MadeBlend::Rolled(blend))
            };
            // At a rim contact the exact circle and the crest use the same
            // angle. At a shared section the two nets enclose the same arc.
            let line = |edge, sense, p, d, gap| {
                let pc = Line2::new(p, d).map_err(|_| bad())?;
                let bound = use_bound(Some(gap)).map_err(|_| bad())?;
                Ok::<_, InsertError>(RegionUse {
                    edge,
                    sense,
                    pcurve: Some(Curve2::Line(pc)),
                    bound,
                })
            };
            let next = &runs.get(j).ok_or_else(bad)?.1;
            band.faces.push(RegionFace {
                surface: Surface::Nurbs(net.surface.clone()),
                uses: vec![
                    line(low, Sense::Forward, Point2::ORIGIN, Vec2::X, 0.0)?,
                    line(
                        j,
                        Sense::Forward,
                        Point2::new(run.max(), 0.0),
                        Vec2::Y,
                        net.gap + next.gap,
                    )?,
                    line(
                        high,
                        Sense::Reversed,
                        Point2::new(0.0, 1.0),
                        Vec2::X,
                        if *rim { net.gap } else { 0.0 },
                    )?,
                    line(
                        i,
                        Sense::Reversed,
                        Point2::new(run.min(), 0.0),
                        Vec2::Y,
                        0.0,
                    )?,
                ],
            });
            band.rolls.push(Some(roll));
        }
        Ok(band)
    }

    fn build(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Blended, InsertError> {
        let mark = cx.scratch.owed_mark();
        let band = self.band(body, budget, cx)?;
        let bad = || self.refused();
        let (sheet, ids) =
            open_sheet(&band.vertices, band.edges, band.faces, *cx.doc).map_err(|_| bad())?;
        let before = budget.used();
        let imprint = cx
            .metered(budget, |cx| imprint_curves(body, self.post, &band.cuts, cx))
            .map_err(|e| match e {
                BooleanError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                BooleanError::Cancelled => InsertError::Stopped,
                _ => bad(),
            })?
            .done;
        budget.charge(imprint.report.work.saturating_sub(budget.used() - before))?;
        // The annulus between the two loops is precisely the part touching
        // the old junction, also when a seam cuts it into two pieces.
        let mut gone = vec![self.cone];
        for &e in &self.ring {
            gone.extend(faces_of(&imprint.body, e));
        }
        gone.sort_unstable();
        gone.dedup();
        let open = imprint
            .body
            .without_faces(&gone, cx.doc)
            .map_err(|_| bad())?;
        let before = budget.used();
        let done = cx
            .metered(budget, |cx| {
                scx_stitch::stitch(&[&open, &sheet], Want::Solid, cx)
            })
            .map_err(|e| match e {
                StitchError::Exhausted { limit } => InsertError::Exhausted(Exhausted { limit }),
                StitchError::Cancelled => InsertError::Stopped,
                _ => bad(),
            })?
            .done;
        budget.charge(done.report.work.saturating_sub(budget.used() - before))?;
        let mut stitched = done.changes;
        let mut made = Vec::new();
        let mut origins = Vec::new();
        for (id, roll) in ids.into_iter().zip(band.rolls) {
            let Some(blend) = roll else {
                origins.push((id, Origin::Face(self.cone)));
                continue;
            };
            let piece = Origin::Operand(Operand::from_raw(1), Entity::Face(id));
            let mut now = stitched
                .faces
                .created
                .iter()
                .filter(|(_, os)| os.contains(piece));
            let Some(&(face, _)) = now.next() else {
                return Err(bad());
            };
            if now.next().is_some() {
                return Err(bad());
            }
            origins.push((id, Origin::Edge(self.edge)));
            made.push(MadeFace {
                face,
                edge: self.edge,
                chain: 0,
                ask: 0,
                blend,
            });
        }
        let mut out = done.body;
        crate::crease_sheet::sewn_changes(
            &mut stitched,
            |f| origins.iter().find(|(p, _)| *p == f).map(|(_, o)| *o),
            &imprint.body,
            &out,
        );
        let changes = imprint.changes.then(stitched, &out, |o| o);
        crate::room::room(&out, &changes, &made, &[], budget, cx)?;
        let mut warnings = settle(&mut out, cx.scratch, mark);
        warnings.extend(done.report.warnings);
        let report = Report::new(warnings, Vec::new(), done.report.raised, budget.used());
        Ok(Blended::new(
            Done::new(out, changes, report),
            made,
            Vec::new(),
        ))
    }
}

pub(crate) fn round(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let [ask] = asks else { return Ok(None) };
    // A pick spanning a seam reaches this route after the outer-edge and
    // wall-foot passes. It still asks to keep the rim of this one chain.
    if !matches!(
        opts.edge_overflow,
        crate::EdgeOverflow::KeepEdges
            | crate::EdgeOverflow::KeepGrooveRim
            | crate::EdgeOverflow::FeetDecided
    ) || opts.fit != scx_surface::blend::NetFit::Exact
        || !opts.setbacks.is_empty()
        || !opts.edge_turns.is_empty()
        || opts.turn != crate::TurnChoice::default()
    {
        return Ok(None);
    }
    let Some(pin) = pin(body, ask) else {
        return Ok(None);
    };
    let start = cx.scratch.charged();
    let mut budget = cx.budget();
    let built = pin.build(body, &mut budget, cx);
    let noted = cx.scratch.charged().saturating_sub(start);
    let own = budget.used().saturating_sub(noted);
    if built.is_ok() {
        cx.scratch.note_charged(own);
    } else {
        cx.scratch.note_unreported(own);
    }
    built.map(Some)
}
