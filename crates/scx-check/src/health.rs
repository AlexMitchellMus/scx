// Written for solidcorex. Apache-2.0.
//! The health of each NURBS face's surface (row `PT35`): the pin runs
//! `SmBSplineSurface::AssertValid` on the surface of every face it checks (its face test,
//! "Check Face->Surface"); [`run`] runs [`nurbs_health`] on each face whose surface is
//! [`Surface::Nurbs`] and lists each flaw as [`Finding::SurfaceFlaw`].
//!
//! A blend face is its NURBS net here, as the pin checks its blend surfaces by the B-spline
//! test. Analytic surfaces are exact by construction and take no test; a procedural surface
//! (revolution, extrusion) has its own checks in the pin, not ported yet.
//!
//! The work charged is each net's size (its control points): the tests are linear in the
//! net, and a refinement is capped by `scx_surface`.

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_surface::{Surface, nurbs_health};

use crate::error::CheckError;
use crate::findings::Finding;

/// The flaws of the body's NURBS faces' surfaces, by face id.
pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let mut out = Vec::new();
    for face in body.faces() {
        let Surface::Nurbs(n) = face.surface() else {
            continue;
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(n.points().points().len() as u64)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        let health = nurbs_health(n);
        out.extend(health.flaws.into_iter().map(|flaw| Finding::SurfaceFlaw {
            face: face.id(),
            flaw,
            basis: health.basis,
        }));
    }
    Ok(out)
}
