// Written for solidcorex. Apache-2.0.
//! A wedge's two contact lines. Work from the rims, never from their intersection:
//! the tip can be arbitrarily far away as the walls approach parallel.

use scx_brep::{Brep, Edge, FaceId};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{Refusal, depth, line, wall_outline};
use crate::radius_supported;

/// For a unit ball at this corner, the two feet lie the same distance from the rim.
#[derive(Clone, Copy)]
pub(super) struct Side {
    /// Across the middle towards the other wall.
    pub across: Vec3,
    /// Down this wall perpendicular to the rim.
    down: Vec3,
    /// Distance from rim to foot per unit radius.
    pub lean: f64,
}

impl Side {
    pub fn new(inward: Vec3, down: Vec3) -> Result<Self, Refusal> {
        let cosine = inward.dot(down);
        if cosine == 0.0 {
            return Ok(Self {
                across: inward,
                down,
                lean: 1.0,
            });
        }
        let sine = inward.cross(down).length();
        if sine == 0.0 {
            return Err(Refusal::Other);
        }
        let lean = if cosine < 0.0 {
            (1.0 - cosine) / sine
        } else {
            sine / (1.0 + cosine)
        };
        Ok(Self {
            across: (inward - down * cosine) * (1.0 / sine),
            down: (down - inward * cosine) * (1.0 / sine),
            lean,
        })
    }

    /// The projected centre at station P is P + r * lean * across. Its distance
    /// from the other rim must be r times the *other* corner's setback.
    pub fn law(self, other: Self, rim: Edge<'_>, opposite: Point3) -> Result<[f64; 2], Refusal> {
        let divisor = other.lean - self.lean * self.across.dot(other.across);
        if divisor <= 0.0 {
            return Err(Refusal::Other);
        }
        Ok([rim.start(), rim.end()].map(|v| (v.point() - opposite).dot(other.across) / divisor))
    }

    /// Clip the infinite contact to the two actual ends of this wall. A tilted wall's
    /// end need not be perpendicular to its rim, even for an end square to the middle.
    pub fn rail(
        self,
        body: &Brep,
        face: FaceId,
        rim: Edge<'_>,
        ends: &[FaceId],
        values: [f64; 2],
    ) -> Result<Rail, Refusal> {
        let zone = body.resolution().zone().mm();
        let [a, b] = [rim.start(), rim.end()];
        let (start, finish, [high, low]) = if values[0] >= values[1] {
            (a, b, values)
        } else {
            (b, a, [values[1], values[0]])
        };
        let run = finish.point() - start.point();
        let len = run.length();
        let along = Vec3::from(run.normalized().ok_or(Refusal::Other)?);
        let slope = (low - high) / len;
        let mut cuts = [None; 2];
        // The excess of available wall over required depth is affine on every
        // lower segment. Openings are trimmed by the builder, as for square walls.
        for e in wall_outline(body, face, rim.id())?
            .uses()
            .map(scx_brep::Use::edge)
        {
            if e.id() == rim.id() {
                continue;
            }
            if !line(e) {
                return Err(Refusal::Other);
            }
            let vertices = [e.start(), e.end()];
            for v in vertices {
                if !rim.ends().contains(&v.id()) {
                    let delta = v.point() - start.point();
                    let need = self.lean * (high + slope * delta.dot(along));
                    depth(face, delta.dot(self.down), need, zone)?;
                }
            }
            for (slot, (vertex, place, radius)) in cuts
                .iter_mut()
                .zip([(start, 0.0, high), (finish, len, low)])
            {
                if !e.ends().contains(&vertex.id()) {
                    continue;
                }
                if !e.fins().any(|f| ends.contains(&f.face)) {
                    return Err(Refusal::Other);
                }
                let far = vertices
                    .into_iter()
                    .find(|v| v.id() != vertex.id())
                    .ok_or(Refusal::Other)?;
                let delta = far.point() - vertex.point();
                let travel = delta.dot(along);
                // At fraction f along the end, depth = f * drop and the radius
                // is radius + f * travel * slope. Solve for the wall contact.
                let gain = delta.dot(self.down) - travel * self.lean * slope;
                if gain <= 0.0 {
                    return Err(Refusal::Other);
                }
                *slot = Some(place + travel * (self.lean * radius / gain));
            }
        }
        let [Some(from), Some(to)] = cuts else {
            return Err(Refusal::Other);
        };
        // Measure from the nearer endpoint. Subtracting the whole rise from
        // the large radius loses the small one near a tip.
        let radii = [high + slope * from, low + slope * (to - len)];
        if !radius_supported(radii[1], zone) {
            return Err(Refusal::TooNarrow(Length::from_mm(radii[1])));
        }
        if to - from <= zone {
            return Err(Refusal::Other);
        }
        Ok(Rail {
            at: start.point() + along * from,
            along,
            down: self.down,
            length: to - from,
            width: [(-from).min(0.0), len.max(to) - from],
            radii,
            lean: self.lean,
        })
    }
}

/// The clipped contact, measured along the rim from the deeper end.
#[derive(Clone, Copy)]
pub(crate) struct Rail {
    pub at: Point3,
    pub along: Vec3,
    pub down: Vec3,
    pub length: f64,
    pub width: [f64; 2],
    pub radii: [f64; 2],
    pub lean: f64,
}
