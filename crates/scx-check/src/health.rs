// Written for solidcorex. Apache-2.0.
//! The health of each NURBS face's surface (row `PT35`): the pin runs
//! `SmBSplineSurface::AssertValid` on the surface of every face it checks (its face test,
//! "Check Face->Surface"); [`run`] runs [`nurbs_health`] on each face whose surface is
//! [`Surface::Nurbs`] and lists each flaw as [`Finding::SurfaceFlaw`].
//!
//! Analytic surfaces are exact by construction and take no test (their domain tests are
//! the B-rep's geometry check, `OutsideDomain` and `FaceWraps`). A procedural surface takes
//! [`procedural_health`]: the generator tests of the pin's revolution and extrusion checks
//! (row `PT44b`), an offset's base tests and self-crossing, a surface in a volume's base
//! surface's tests, and a blend's B-spline tests on its net, as the pin checks its blend
//! surfaces; the rest of those checks are the constructors' refusals.
//!
//! The work charged is each net's size (its control points): the tests are linear in the
//! net, and a refinement and an offset's crossing search are capped by `scx_surface`.

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_surface::{Surface, nurbs_health, procedural_health};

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
        let work = match face.surface() {
            Surface::Nurbs(n) => n.points().points().len(),
            // the generator's tests are within its surface's net
            Surface::Procedural(p) => p.net().points().points().len(),
            _ => continue,
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(work as u64)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        let health = match face.surface() {
            Surface::Procedural(p) => procedural_health(p),
            Surface::Nurbs(n) => nurbs_health(n),
            _ => continue,
        };
        out.extend(health.flaws.into_iter().map(|flaw| Finding::SurfaceFlaw {
            face: face.id(),
            flaw,
            basis: health.basis,
        }));
    }
    Ok(out)
}
