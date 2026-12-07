// Written for solidcorex. Apache-2.0.
//! The bead's section in closed form: the triangle of the edge's point and the two toes,
//! and the crown's circular arc over the chord between the toes.
//!
//! The wedge `α` is the angle between the two faces' directions away from the edge, on the
//! air's side; the legs `d1`, `d2` are how far each toe lies from the edge along its face.
//!
//! - chord `c = sqrt(d1² + d2² - 2 d1 d2 cos α)` (the law of cosines);
//! - toe angles `β1 = atan2(d2 sin α, d1 - d2 cos α)`, `β2` with the legs swapped, the
//!   triangle's angles at the toes;
//! - an arc of sagitta `h` over a chord `c` has radius `R = (c²/4 + h²) / (2h)` and turns
//!   through `Θ = 4 atan(2h / c)`; it meets the chord at `Θ / 2` at each end;
//! - a concave crown (bulging toward the edge) cuts a face once `Θ / 2` reaches that toe's
//!   angle, so `h < (c / 2) tan(min β / 2)`; a convex one cuts the face past the toe once
//!   `Θ / 2` reaches `π - β`, so `h < (c / 2) tan((π - max β) / 2)`. Both bounds are open;
//! - the area is the triangle's `½ d1 d2 sin α`, plus the segment `½ R² (Θ - sin Θ)` for a
//!   convex crown or minus it for a concave one.

use scx_num::fmath;
use scx_num::units::Length;

use crate::error::{BeadError, BeadRefusal, BeadUnsupported};

/// The bead's legs: how far each toe lies from the edge along its face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Legs {
    /// The leg on the first face and the leg on the second.
    Distances([Length; 2]),
    /// The leg on the first face, and the angle at its toe between the face and the chord
    /// (radians, `0 < angle < π - wedge`): the second leg is
    /// `distance · sin(angle) / sin(wedge + angle)` (the law of sines).
    DistanceAngle {
        /// The leg on the first face.
        distance: Length,
        /// The angle at the first toe, radians.
        angle: f64,
    },
    /// Equal legs with the chord between the toes: each leg is `chord / (2 sin(wedge / 2))`.
    Chord(Length),
}

impl Legs {
    /// The equal legs that give a bead the throat `throat` in a corner of `wedge` radians
    /// under `crown`: `throat / cos(wedge / 2)` for a flat or a convex crown (at 90 degrees
    /// `throat · sqrt 2`), `(throat + h) / cos(wedge / 2)` for a concave crown of sagitta `h`
    /// (its face dips `h` toward the edge along the bisector). The inverse of
    /// [`Section::throat`] for equal legs. The pin's `equal_legs_for_throat`, which ops'
    /// `bead::Size::Throat` calls at the angle `pair_angle` reads at the middle of the edge
    /// ([`pair_angle`](crate::pair_angle), [`between_angle`](crate::between_angle),
    /// [`meet_angle`](crate::meet_angle)): an application sizing a bead by its throat reads
    /// the angle there and passes the legs this gives.
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::Size`] for a throat not finite and positive, a wedge not inside
    /// `(0, π)`, or legs not finite.
    pub fn for_throat(throat: Length, wedge: f64, crown: Crown) -> Result<Self, BeadRefusal> {
        let a = throat.mm();
        if !(a.is_finite() && a > 0.0) {
            return Err(BeadRefusal::Size { value: a });
        }
        if !(wedge.is_finite() && wedge > 0.0 && wedge < core::f64::consts::PI) {
            return Err(BeadRefusal::Size { value: wedge });
        }
        let dip = match crown {
            Crown::Concave(h) => h.mm(),
            Crown::Flat | Crown::Convex(_) => 0.0,
        };
        let leg = (a + dip) / fmath::cos(0.5 * wedge);
        if !(leg.is_finite() && leg > 0.0) {
            return Err(BeadRefusal::Size { value: leg });
        }
        Ok(Self::Distances([Length::from_mm(leg); 2]))
    }
}

/// The bead's crown: the face between the two toes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Crown {
    /// A plane through both toe lines.
    Flat,
    /// A cylinder through both toe lines bulging away from the edge by the sagitta.
    Convex(Length),
    /// A cylinder through both toe lines bulging toward the edge by the sagitta.
    Concave(Length),
}

/// A checked section: its legs, wedge and signed sagitta (positive convex).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Section {
    legs: [f64; 2],
    wedge: f64,
    sagitta: f64,
}

impl Section {
    /// The section of `legs` and `crown` in a corner of `wedge` radians, checked against the
    /// resolution's zone `floor`.
    ///
    /// # Errors
    ///
    /// - [`BeadRefusal::Size`] for a size not finite or a leg angle out of its range;
    /// - [`BeadRefusal::BelowResolution`] for a leg or the chord not above `floor`;
    /// - [`BeadRefusal::Crown`] for a sagitta not finite and above `floor`;
    /// - [`BeadUnsupported::ObtuseToe`] for a toe angle not acute;
    /// - [`BeadRefusal::BeadCutsFace`] for a sagitta at or past its bound.
    pub fn new(legs: Legs, wedge: f64, crown: Crown, floor: Length) -> Result<Self, BeadError> {
        let refused = |r| Err(BeadError::Refused(r));
        let size = |value: f64| BeadError::Refused(BeadRefusal::Size { value });
        let [d1, d2] = match legs {
            Legs::Distances([a, b]) => [a.mm(), b.mm()],
            Legs::DistanceAngle { distance, angle } => {
                if !(angle.is_finite() && angle > 0.0 && wedge + angle < core::f64::consts::PI) {
                    return Err(size(angle));
                }
                let d = distance.mm();
                [d, d * fmath::sin(angle) / fmath::sin(wedge + angle)]
            }
            Legs::Chord(c) => {
                let d = c.mm() / (2.0 * fmath::sin(0.5 * wedge));
                [d, d]
            }
        };
        for d in [d1, d2] {
            if !d.is_finite() {
                return Err(size(d));
            }
            if d <= floor.mm() {
                return refused(BeadRefusal::BelowResolution {
                    length: Length::from_mm(d),
                    floor,
                });
            }
        }
        let sagitta = match crown {
            Crown::Flat => 0.0,
            Crown::Convex(h) | Crown::Concave(h) => {
                if !(h.mm().is_finite() && h.mm() > floor.mm()) {
                    return refused(BeadRefusal::Crown { sagitta: h });
                }
                if matches!(crown, Crown::Convex(_)) {
                    h.mm()
                } else {
                    -h.mm()
                }
            }
        };
        let s = Self {
            legs: [d1, d2],
            wedge,
            sagitta,
        };
        let c = s.chord();
        if c <= floor.mm() {
            return refused(BeadRefusal::BelowResolution {
                length: Length::from_mm(c),
                floor,
            });
        }
        // The toe angle at each toe is acute exactly when the other leg's projection on its
        // face falls short of it: `d1 > d2 cos α` and `d2 > d1 cos α`.
        let cos = fmath::cos(wedge);
        if d1 - d2 * cos <= 0.0 || d2 - d1 * cos <= 0.0 {
            return Err(BeadError::Unsupported(BeadUnsupported::ObtuseToe {
                toe_angles: s.toe_angles(),
            }));
        }
        if sagitta != 0.0 {
            let bound = s.bound();
            if sagitta.abs() >= bound {
                return refused(BeadRefusal::BeadCutsFace {
                    asked: Length::from_mm(sagitta.abs()),
                    fit: Length::from_mm(bound.next_down()),
                });
            }
        }
        Ok(s)
    }

    /// The legs on the first and the second face.
    #[must_use]
    pub fn legs(&self) -> [Length; 2] {
        self.legs.map(Length::from_mm)
    }

    /// The wedge, radians.
    #[must_use]
    pub const fn wedge(&self) -> f64 {
        self.wedge
    }

    /// The signed sagitta, mm: positive convex, negative concave, 0 flat.
    #[must_use]
    pub const fn sagitta(&self) -> f64 {
        self.sagitta
    }

    /// The chord between the toes, mm.
    #[must_use]
    pub fn chord(&self) -> f64 {
        let [d1, d2] = self.legs;
        (d1 * d1 + d2 * d2 - 2.0 * d1 * d2 * fmath::cos(self.wedge))
            .max(0.0)
            .sqrt()
    }

    /// The triangle's angles at the first and the second toe, radians.
    #[must_use]
    pub fn toe_angles(&self) -> [f64; 2] {
        let [d1, d2] = self.legs;
        let (sin, cos) = fmath::sin_cos(self.wedge);
        [
            fmath::atan2(d2 * sin, d1 - d2 * cos),
            fmath::atan2(d1 * sin, d2 - d1 * cos),
        ]
    }

    /// The open bound on `|sagitta|` on the sagitta's side (the convex side for a flat
    /// crown), mm.
    #[must_use]
    pub fn bound(&self) -> f64 {
        let [b1, b2] = self.toe_angles();
        let half = 0.5 * self.chord();
        if self.sagitta < 0.0 {
            half * fmath::tan(0.5 * b1.min(b2))
        } else {
            half * fmath::tan(0.5 * (core::f64::consts::PI - b1.max(b2)))
        }
    }

    /// The crown's radius (mm) and turn (radians); `None` for a flat crown.
    #[must_use]
    pub fn arc(&self) -> Option<(f64, f64)> {
        if self.sagitta == 0.0 {
            return None;
        }
        let h = self.sagitta.abs();
        let c = self.chord();
        Some((
            (0.25 * c * c + h * h) / (2.0 * h),
            4.0 * fmath::atan(2.0 * h / c),
        ))
    }

    /// The throat (ISO 2553's nominal throat, EN 1993-1-8's effective throat of a fillet
    /// weld), mm: the distance from the root (the edge) to the bead's face, convexity left
    /// out. For a flat or a convex crown it is the height of the triangle of the root and the
    /// toes over the chord, `d1 d2 sin(α) / c`, whatever the legs. For a concave crown the face
    /// dips toward the root and the throat is the root's distance to the arc,
    /// `|root - centre| - R`, where the circle's nearest point to the root lies on the arc (both toe angles
    /// acute, as [`Section::new`] asks), else the distance to the nearer toe. The pin's
    /// `BeadDefinition::throat`; [`Legs::for_throat`] is its inverse for equal legs.
    #[must_use]
    pub fn throat(&self) -> f64 {
        let [d1, d2] = self.legs;
        let c = self.chord();
        let height = d1 * d2 * fmath::sin(self.wedge) / c;
        if self.sagitta >= 0.0 {
            return height;
        }
        let Some((radius, _)) = self.arc() else {
            return height;
        };
        // the chord along x with its middle at 0, the root above it at (p, height), the
        // circle's centre below it, `radius - h` from the chord
        let [b1, _] = self.toe_angles();
        let p = -0.5 * c + d1 * fmath::cos(b1);
        let h = self.sagitta.abs();
        let below = radius - h;
        let up = height + below;
        let reach = fmath::hypot(p, up);
        // the circle's nearest point to the root, `radius` from the centre toward it, lies on
        // the arc (over the chord) unless the root lies past a toe; then the arc's nearest
        // point is the nearer toe
        if reach > 0.0 && -below + radius * up / reach < 0.0 {
            let toe = |x: f64| fmath::hypot(p - x, height);
            return toe(-0.5 * c).min(toe(0.5 * c));
        }
        // `reach - radius` without taking two near-equal lengths apart (a shallow sagitta):
        // `reach² - radius² = p² + (height - h) (height - h + 2 radius)`
        (p * p + (height - h) * (height - h + 2.0 * radius)) / (reach + radius)
    }

    /// The section's area, mm².
    #[must_use]
    pub fn area(&self) -> f64 {
        let [d1, d2] = self.legs;
        let triangle = 0.5 * d1 * d2 * fmath::sin(self.wedge);
        match self.arc() {
            None => triangle,
            Some((r, turn)) => {
                triangle + self.sagitta.signum() * 0.5 * r * r * (turn - fmath::sin(turn))
            }
        }
    }
}
