// Written for solidcorex. Apache-2.0.
//! [`PreviewBudget`]: a bounded provisional display of a body before its edit mesh, at
//! [`MeshTolerance::preview`](crate::MeshTolerance::preview): the budget is taken before
//! meshing (at least one triangle per face) and charged with what the mesh used.

use crate::error::{TessError, TessRefusal};
use crate::mesh::Mesh;

/// The triangles a run of previews may still use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PreviewBudget {
    remaining: usize,
}

impl PreviewBudget {
    /// A budget of `triangles`.
    #[must_use]
    pub const fn new(triangles: usize) -> Self {
        Self {
            remaining: triangles,
        }
    }

    /// The triangles left.
    #[must_use]
    pub const fn remaining(&self) -> usize {
        self.remaining
    }

    /// Whether a body of `faces` faces may be meshed: each face takes at least one triangle.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Preview`] when it may not.
    pub const fn admit(&self, faces: usize) -> Result<(), TessError> {
        if faces > self.remaining {
            Err(over(faces, self.remaining))
        } else {
            Ok(())
        }
    }

    /// Charges `mesh`'s triangles.
    ///
    /// # Errors
    ///
    /// [`TessRefusal::Preview`] for more triangles than are left, [`TessRefusal::NotFinite`]
    /// for a point that is not finite; either way nothing is charged.
    pub fn charge(&mut self, mesh: &Mesh) -> Result<(), TessError> {
        let n = mesh.triangles.len();
        if n > self.remaining {
            return Err(over(n, self.remaining));
        }
        if !mesh.positions.iter().all(|p| p.is_finite()) {
            return Err(TessError::Refused(TessRefusal::NotFinite));
        }
        self.remaining -= n;
        Ok(())
    }
}

const fn over(needed: usize, remaining: usize) -> TessError {
    TessError::Refused(TessRefusal::Preview { needed, remaining })
}
