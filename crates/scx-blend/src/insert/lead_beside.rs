// Written for solidcorex. Apache-2.0.
//! The picks a lead pass of a blend left that no longer are what was picked (row `PF13219`).
//!
//! A pass that goes first can use up the flat between its edge and another picked one. What the next
//! pass would blend there is then an edge nobody picked, or a chamfer that leans over with the round
//! beside it. Each blend belongs to the edge that was picked, so such a pick is blended on the part
//! as it was and the two are intersected.

use super::{
    Accuracy, BTreeMap, BlendAsk, Blended, Brep, Budget, EdgeId, EdgeShape, FaceId, InsertError,
    MadeFace, Origin, Stop, Vec3,
};

/// The faces a lead pass made, by the faces of the body asked that they were rolled on, for the
/// picks left beside them (row `PF13219`).
pub(super) struct LeadBeside {
    /// Each face of the body asked with the places in the pass's `made` of the blends on it.
    on: BTreeMap<FaceId, Vec<usize>>,
    /// The outward normal of each face read so far, where it is a plane or proved one.
    normals: BTreeMap<FaceId, Option<Vec3>>,
}

impl LeadBeside {
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: a unit a face the pass made
    pub(super) fn of(
        body: &Brep,
        first: &Blended,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
        for (k, m) in first.made.iter().enumerate() {
            crate::flat::pay(1, budget, stop)?;
            for f in crate::flat_corner::two_faces(body, m.edge)
                .into_iter()
                .flatten()
            {
                on.entry(f).or_default().push(k);
            }
        }
        Ok(Self {
            on,
            normals: BTreeMap::new(),
        })
    }

    /// Whether the picked edge `e` of `ask` lives on after the pass `first` only by name, or its
    /// blend would no longer be the one asked of it, so that it is carried whole
    /// ([`super::carry_swallowed`]): the part less what each takes of it alone.
    ///
    /// - A chamfer took a face of `e` whole and ended on `e` itself (as wide as the face to the
    ///   resolution). The edge there now is the chamfer's with the other face.
    /// - `e` is chamfered, and across a flat its foot lies past a round of the pass
    ///   ([`Self::foot_passes`]). The rail would run on along that round, and the chamfer's plane
    ///   would lean over with it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    // perf: a unit a face of the pass beside `e`; where a chamfer took a face of `e`, one more a
    // face the pass created
    pub(super) fn reached(
        &mut self,
        body: &Brep,
        first: &Blended,
        (e, ask): (EdgeId, &BlendAsk),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let Some(faces) = crate::flat_corner::two_faces(body, e) else {
            return Ok(false);
        };
        let chord = |s: scx_surface::blend::Section| s == scx_surface::blend::Section::Chord;
        for f in faces {
            for k in self.on.get(&f).cloned().unwrap_or_default() {
                crate::flat::pay(1, budget, stop)?;
                let Some(m) = first.made.get(k) else { continue };
                if !chord(m.blend.section()) {
                    if chord(ask.section)
                        && self.foot_passes(body, first, (e, ask), (f, m), budget, stop)?
                    {
                        return Ok(true);
                    }
                } else if first.done.body.face(f).is_none() {
                    let created = &first.done.changes.faces.created;
                    crate::flat::pay(created.len() as u64, budget, stop)?;
                    if !created.iter().any(|(p, _)| piece_of(first, *p, f)) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// The outward normal of `f` where its surface is a plane, or a net proved one within the
    /// resolution. Only read, so whether nets are promoted does not matter.
    fn normal(
        &mut self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3>, InsertError> {
        if let Some(n) = self.normals.get(&f) {
            return Ok(*n);
        }
        let mut n = crate::runout::outward(body, f);
        if n.is_none()
            && let Some(face) = body.face(f)
            && let Some(acc) = Accuracy::new(body.resolution().approx())
        {
            crate::flat::pay_wall(face, budget, stop)?;
            if let Some(p) = crate::flat::proved_plane(body, f, acc, budget, stop)? {
                let z = Vec3::from(p.frame().z());
                n = crate::flat::Flats::seen(&[(f, p.frame().origin(), z)]).facing(body, f);
            }
        }
        self.normals.insert(f, n);
        Ok(n)
    }

    /// Whether, across the flat `f`, the foot of the chamfer `ask` of `e` lies past the edge that the
    /// round `m` of the pass left on it, anywhere beside `e`, by more than the resolution. The two may
    /// lean towards one another by up to 45 degrees; at a wider angle, and where a face is no flat or
    /// `e` no line, `false`.
    // perf: a unit a use of the round's face; a net's proof once a face
    fn foot_passes(
        &mut self,
        body: &Brep,
        first: &Blended,
        (e, ask): (EdgeId, &BlendAsk),
        (f, m): (FaceId, &MadeFace),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let tol = body.resolution().approx().mm();
        // two picks with a common end meet in a corner, which is the later pass's
        let ends = |e: EdgeId| body.edge(e).map(scx_brep::Edge::ends);
        if let (Some(own), Some(round)) = (ends(e), ends(m.edge))
            && own.iter().any(|v| round.contains(v))
        {
            return Ok(false);
        }
        let Some(faces @ [a, b]) = crate::flat_corner::two_faces(body, e) else {
            return Ok(false);
        };
        let (on, other) = if b == f { (1, a) } else { (0, b) };
        let (Some(n), Some(o)) = (
            self.normal(body, f, budget, stop)?,
            self.normal(body, other, budget, stop)?,
        ) else {
            return Ok(false);
        };
        let Some(edge) = body.edge(e) else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let line = curve
            .line_within_paid(*interval, tol, || crate::flat::pay(1, budget, stop))
            .map_err(InsertError::from)?;
        let (p, q) = (edge.start().point(), edge.end().point());
        let Some(d) = line.and_then(|_| (q - p).normalized()).map(Vec3::from) else {
            return Ok(false);
        };
        let Some(across) = n.cross(d).normalized().map(Vec3::from) else {
            return Ok(false);
        };
        // on a convex edge the way into `f` leads away from the other face's outward side
        let across = if across.dot(o) < 0.0 { across } else { -across };
        // the turn of the outward normals over the edge
        let turn = scx_num::fmath::atan2(n.cross(o).length(), n.dot(o));
        let foot = match &ask.size {
            crate::Size::Radius(r) => r.mm() * scx_num::fmath::tan(0.5 * turn),
            size => match size.held(e, faces, core::f64::consts::PI - turn, ask.section) {
                Ok(Some(held)) => {
                    let [one, two] = held.setbacks;
                    (if on == 1 { two } else { one }).mm()
                }
                Ok(None) | Err(_) => return Ok(false),
            },
        };
        let Some(round) = first.done.body.face(m.face) else {
            return Ok(false);
        };
        for u in round.loops().flat_map(scx_brep::Loop::uses) {
            crate::flat::pay(1, budget, stop)?;
            let rail = u.edge();
            if !rail.fins().any(|x| piece_of(first, x.face, f)) {
                continue;
            }
            let ends = [rail.start(), rail.end()].map(|v| v.point() - p);
            let [w0, w1] = ends.map(|v| v.dot(across));
            let [t0, t1] = ends.map(|v| v.dot(d));
            // the stretch of `e` that the rail runs beside, and how near it comes there
            let (low, high) = (t0.min(t1).max(0.0), t0.max(t1).min((q - p).length()));
            if high - low <= tol || (w1 - w0).abs() > (t1 - t0).abs() {
                continue;
            }
            let at = |t: f64| w0 + (w1 - w0) * ((t - t0) / (t1 - t0));
            let near = at(low).min(at(high));
            if near > 0.0 && foot > near + tol {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Whether the face `g` of the body the pass `first` made is `f` of the body it was asked on, or
/// a piece of it.
fn piece_of(first: &Blended, g: FaceId, f: FaceId) -> bool {
    first.done.body.face(g).is_some()
        && (g == f
            || (first.done.changes.faces.origins(g)).is_some_and(|os| os.contains(Origin::Face(f))))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::super::blend;
    use super::*;

    /// A 4 mm cube, or its spline copy, with one edge rounded by 3; and the edge across a flat from it.
    fn rounded(nets: bool) -> (Brep, Blended, EdgeId) {
        let doc = Document::default();
        let size = [Length::from_mm(4.0); 3];
        let mut body = made::block(&Frame::WORLD, size, &doc).unwrap().body;
        if nets {
            let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            body = scx_bodyq::nurbs_twin_of(&body, &all).unwrap().body;
        }
        let one = body.edges().next().unwrap();
        let flat = one.fins().next().unwrap().face;
        let across = body
            .face(flat)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
            .find(|x| x.ends().iter().all(|v| !one.ends().contains(v)))
            .unwrap()
            .id();
        let round = BlendAsk {
            edges: vec![one.id()],
            size: crate::Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        };
        let first = blend(&body, &[round], &mut PlainCx::new().cx(&doc)).unwrap();
        (body, first, across)
    }

    fn chamfer(e: EdgeId, mm: f64) -> BlendAsk {
        BlendAsk {
            edges: vec![e],
            size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(mm))),
            section: Section::Chord,
        }
    }

    fn ask(
        (body, first, e): &(Brep, Blended, EdgeId),
        mm: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let mut beside = LeadBeside::of(body, first, budget, stop)?;
        beside.reached(body, first, (*e, &chamfer(*e, mm)), budget, stop)
    }

    /// The round leaves 1 mm of the flat. A chamfer that ends there or before is still the one asked;
    /// past it, it is not.
    #[test]
    fn a_chamfer_is_carried_once_its_foot_passes_the_round() {
        for nets in [false, true] {
            let part = rounded(nets);
            for (mm, want) in [
                (0.5, false),
                (1.0, false),
                (1.000_1, true),
                (2.0, true),
                (3.9, true),
            ] {
                let got = ask(&part, mm, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(got, want, "{mm} nets {nets}");
            }
        }
    }

    /// The least grant that answers is what is spent; every shorter one is Exhausted. A stop comes
    /// out as itself.
    #[test]
    fn the_look_is_paid_and_stops() {
        for nets in [false, true] {
            let part = rounded(nets);
            let mut all = Budget::unlimited();
            assert!(ask(&part, 2.0, &mut all, &Stop::new()).unwrap());
            let least = all.used();
            assert!(ask(&part, 2.0, &mut Budget::new(least), &Stop::new()).unwrap());
            for k in (0..least)
                .step_by(1 + least as usize / 64)
                .chain([least - 1])
            {
                let short = ask(&part, 2.0, &mut Budget::new(k), &Stop::new());
                assert!(
                    matches!(short, Err(InsertError::Exhausted(_))),
                    "{k} of {least}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&part, 2.0, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
        }
    }
}
