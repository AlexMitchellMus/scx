// Written for solidcorex. Apache-2.0.
//! Build a single open full round on curved supports. A translated
//! section gives a cylinder. Two circular rims with a constant section
//! about an axis give a torus, including where the end planes cut the
//! contacts back by different amounts. Let the edge builder trim them.
//! Only accept the result after checking *its* centres against all three
//! original supports, independently of the stations used to plan it.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{BlendedFull, Contacts, Full, FullAsk, FullError, Named, build, outlines, pay, shared};
use crate::full_exact::Plan;
use crate::full_trace::{self, Failure};
use crate::{BlendAsk, Size};

fn failure(e: Failure) -> FullError {
    match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    }
}

pub(super) fn curved(
    body: &Brep,
    faces: Named,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let Named { sides, middle } = faces;
    // Leave closed rings and strips with holes, ledges or broken ends
    // to their own planners. Each support here is one four-sided strip.
    for id in [middle, sides[0], sides[1]] {
        let loops = outlines(body, id, budget, cx.stop)?;
        if !matches!(loops.as_slice(), [rim] if rim.len()==4 && rim.iter().all(|e| matches!(e.shape(),
            EdgeShape::Curve { curve: Curve::Line(_) | Curve::Circle(_), .. })))
        {
            return Err(unsupported);
        }
    }
    let edges = sides.map(|side| shared(body, middle, side));
    let [[a], [b]] = edges.each_ref().map(Vec::as_slice) else {
        return Err(unsupported);
    };
    let rim = |id| {
        body.edge(id).and_then(|e| {
            if e.ends()[0] == e.ends()[1] {
                return None;
            }
            match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Some(false),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                } => Some(true),
                _ => None,
            }
        })
    };
    let (Some(circular), Some(second)) = (rim(*a), rim(*b)) else {
        return Err(unsupported);
    };
    // A circular and a straight rim can require a varying radius.
    if circular != second {
        return Err(unsupported);
    }
    let ask = FullAsk {
        sides: sides.map(|s| vec![s]),
        middle: vec![middle],
    };
    let traced = match full_trace::bounded(body, &ask, budget, cx.stop) {
        Err(Failure::Ends) => return Err(unsupported),
        Err(e) => return Err(failure(e)),
        Ok(t) => t,
    };
    let start = traced.trace.stations.first().ok_or(FullError::NotPlaced)?;
    let rounds = if circular {
        // Use the physical width instead of a Newton iterate as the
        // diameter. The contact certificate after the build also rejects
        // non-coaxial walls and tilted caps.
        let surfaces = sides.map(|id| body.face(id).map(scx_brep::Face::surface));
        let width = match surfaces {
            [Some(Surface::Cylinder(a)), Some(Surface::Cylinder(b))] => {
                (a.radius().mm() - b.radius().mm()).abs()
            }
            [Some(Surface::Plane(a)), Some(Surface::Plane(b))] => (a.frame().origin()
                - b.frame().origin())
            .dot(a.frame().z().as_vec())
            .abs(),
            _ => return Err(unsupported),
        };
        let r = Length::from_mm(width * 0.5);
        if !crate::radius_supported(r.mm(), body.resolution().zone().mm()) {
            return Err(FullError::TooNarrow { radius: r });
        }
        pay(traced.trace.stations.len(), budget, cx.stop)?;
        if traced
            .trace
            .stations
            .iter()
            .any(|s| (s.radius.mm() - r.mm()).abs() > body.resolution().zone().mm())
        {
            return Err(unsupported);
        }
        vec![BlendAsk {
            edges: edges.concat(),
            size: Size::Radius(r),
            section: Section::Circle,
        }]
    } else {
        traced.trace.rounds.ok_or(unsupported)?
    };
    let [
        BlendAsk {
            size: Size::Radius(chosen),
            ..
        },
    ] = rounds.as_slice()
    else {
        return Err(FullError::NotPlaced);
    };
    let radii = [*chosen; 2];
    let round = Full {
        faces,
        edges,
        plan: Plan {
            rounds,
            design: radii,
            construction: radii,
        },
        contacts: Contacts::Flat([Vec::new(), Vec::new()]),
    };
    let mut result = build(body, vec![round], None, budget, cx)?;
    let before = budget.used();
    let mut bounds = traced.contact_bounds;
    // The usual middle check looks for a remaining plane. Here the
    // middle itself may have been cylindrical.
    let leftover = result
        .done
        .changes
        .faces
        .kept(middle)
        .into_iter()
        .any(|id| {
            result.done.body.face(id).is_some() && !result.made.iter().any(|m| m.face() == id)
        });
    if result.made.is_empty() || leftover {
        return Err(FullError::MiddleStays { face: middle });
    }
    for made in &result.made {
        let face = result
            .done
            .body
            .face(made.face())
            .ok_or(FullError::NotPlaced)?;
        pay(1 + face.uses().count(), budget, cx.stop)?;
        let actual = full_trace::envelope(body, start, face).map_err(failure)?;
        for (m, e) in bounds.iter_mut().zip(actual) {
            if e.mm() > m.mm() {
                *m = e;
            }
        }
    }
    let checked = budget.used() - before;
    cx.scratch.note_charged(checked);
    result.done.report.work += checked;
    result.contact_bounds = Some(bounds);
    Ok(result)
}
