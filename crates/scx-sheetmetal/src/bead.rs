// Written for solidcorex. Apache-2.0.
//! Formed beads (stiffening ribs): a bead pressed into one planar panel along a straight
//! centreline in the panel's chart (ported from the pin's `develop/bead.rs`).
//!
//! Across, its section is a trapezoid with filleted corners; along, each end ramps up from the
//! face over the end length. The sheet keeps its thickness: the skin that stands out (the raised
//! skin) and the skin under it are concentric, and both meet the panel's faces on one rectangle,
//! the footprint ([`BeadShape::footprint`]).
//!
//! In a bead's own frame ξ runs across (0 on the centreline), η along it (0 and the centreline's
//! length at the ends' virtual sharps on the face) and h out of the face it stands out of (the
//! other face at h = −t). Each skin is the lower of two profiles, P across (in ξ) and Q along (in
//! η), each a base bend, a straight slope and a crown bend. Where they meet, at the footprint's
//! four corners, are the creases. Over each height where neither profile changes piece, a crease
//! is a closed form `C + A cos s + B sin s` (two bends of one radius and centre height, or a bend
//! beside a slope, which is linear in the height), or a straight line (two slopes). A curved
//! crease is followed by cubic pieces from its exact points and rates, their distance from it
//! proved by the Hermite remainder ([`hermite::remainder`]): `|f⁗|` is at most the largest
//! singular value of `[A B]` times the step's fourth power. A crease that cannot be proved within
//! [`CREASE_TOL`] in [`MAX_CREASE_PIECES`] pieces is refused ([`BeadRefusal::Crease`]).
//!
//! [`BeadShape::faces`] gives the bead's 26 faces in its panel's frame: the chart's x and y and
//! the depth into the material from the panel's surface (the pin's `bead_form` before the fold
//! carries them into space).
//!
//! | pin | here |
//! |---|---|
//! | `Bead { panel: usize, a, b, far: bool, .. }` | [`Bead`] with a [`PanelId`] and a [`BeadFrom`] |
//! | creases traced from finite differences, checked at three points a piece, doubled to 512 pieces and accepted up to 1e-4 off | exact rates, proved by the Hermite remainder, refused past [`CREASE_TOL`]: no band |
//! | `BeadFace { part, top: bool }`, `Across { left: bool, piece: usize }` | [`FormFace`] with a [`Skin`]; [`BeadPart`] with a [`CentreSide`], a [`BeadEnd`] and a [`BeadPiece`] |
//! | `FormSurface::Extruded { a, b, mid, dir }`, an arc swept past the face by a pad | [`FormSurface::Cylinder`]: its axis and radius |
//! | `bead_form`, `bead_outline`, `bead_note` | wait for the fold (SH5); [`BeadShape::faces`] is what they carry |
//! | `bead_against`, `segment_in_region`, `line_in_chart` | not ported: they need containment over [`Segment`](scx_planar::Segment) and a 3-D placement |
//! | `BeadRefusal::{Unplaced, Undecided}` | with those |
//!
//! No recursion.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use crate::hermite::{ROUNDING, even_steps, remainder};
use crate::sheet::PanelId;

/// The narrowest a bead's crown, and the shortest its crown line, may be (mm).
pub const MIN_CROWN: f64 = 1e-3;
/// The smallest inner radius of a bead's bends (mm): below it a bend's faces collapse onto its
/// edges.
pub const MIN_BEAD_RADIUS: f64 = 1e-3;
/// How far a crease's cubic pieces may lie from it (mm), as a bend's edges may.
pub const CREASE_TOL: f64 = 1e-7;
/// Most cubic pieces in one crease.
pub const MAX_CREASE_PIECES: usize = 512;
/// The least a bend of a bead may rise across its arc (mm): heights nearer than [`HEIGHT_TOL`]
/// are one height where the faces are built, so a gentler bend would lose its faces.
pub const MIN_BEND_RISE: f64 = 1e-6;
/// Two heights where the profiles change piece this close (mm) are one. The profiles are smooth
/// where their pieces meet, so a piece read this far past its end lies within its square over
/// the radius of the next.
pub const HEIGHT_TOL: f64 = 1e-9;
/// The least a flank or an end ramp keeps beyond its bends' rises (mm).
pub const MIN_SLOPE: f64 = 1e-6;
/// The shortest centreline (mm).
pub const MIN_LENGTH: f64 = 1e-6;
/// How near the flanks' angle may come to 0 or a right angle (radians).
pub const ANGLE_MARGIN: f64 = 1e-3;

/// A bead's section and end ramps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeadSection {
    /// From the face it stands out of to its crown on that side.
    pub depth: f64,
    /// Across, between the flanks' virtual sharps on that face.
    pub width: f64,
    /// The flanks' angle to the face (radians).
    pub angle: f64,
    /// The inner radius of the bends at the base.
    pub base_radius: f64,
    /// The inner radius of the bends at the crown.
    pub crown_radius: f64,
    /// Along the centreline, from an end's virtual sharp on the face to the virtual sharp where
    /// the ramp reaches the crown.
    pub end_length: f64,
}

/// Which face of its panel a bead stands out of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeadFrom {
    /// The near face: the sheet's surface (the pin's `far = false`).
    Near,
    /// The far face, a thickness into the material (the pin's `far = true`).
    Far,
}

/// A bead on a planar panel, in the panel's chart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bead {
    /// The panel it is pressed into.
    pub panel: PanelId,
    /// The centreline's start, where the first end ramp's virtual sharp meets the face.
    pub start: Point2,
    /// The centreline's end.
    pub end: Point2,
    /// The face it stands out of.
    pub from: BeadFrom,
    /// Its section.
    pub section: BeadSection,
}

/// Why a bead cannot be made, with what would fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BeadRefusal {
    /// A size is not finite, or the sheet's thickness is not above 0.
    NotFinite,
    /// Its centreline is no longer than [`MIN_LENGTH`].
    NoLength,
    /// Its depth, width or end length is not above 0.
    NotPositive,
    /// Its flanks' angle (radians) is not between 0° and 90°, [`ANGLE_MARGIN`] inside.
    Angle {
        /// The angle given.
        angle: f64,
    },
    /// A radius is less than [`MIN_BEAD_RADIUS`].
    Radius,
    /// Its gentlest bend (the smallest radius over the flatter of the flanks and the end ramps)
    /// rises `rise`, less than [`MIN_BEND_RISE`].
    GentleBend {
        /// How far the gentlest bend rises.
        rise: f64,
    },
    /// Too shallow for its radii at its flanks' angle (radians): at least `min_depth` deep.
    ShallowFlanks {
        /// The flanks' angle.
        angle: f64,
        /// The least depth that fits.
        min_depth: f64,
    },
    /// Too shallow for its radii on its end ramps, at their angle (radians).
    ShallowRamps {
        /// The ramps' angle.
        angle: f64,
    },
    /// Too narrow to leave a crown at its flanks' angle (radians): at least `min_width` wide.
    NoCrown {
        /// The flanks' angle.
        angle: f64,
        /// The least width that fits.
        min_width: f64,
    },
    /// Its centreline, `length` long, is too short for its two end ramps: at least `min_length`.
    TooShort {
        /// The centreline's length.
        length: f64,
        /// The least length that fits.
        min_length: f64,
    },
    /// A crease could not be proved within [`CREASE_TOL`] in [`MAX_CREASE_PIECES`] pieces: its
    /// pieces are proved within `off` mm.
    Crease {
        /// The bound reached.
        off: f64,
    },
    /// The profiles' heights do not hold the creases' spans: never for a bead that passed its
    /// checks (a base bend meets a crown bend only where a bead is too shallow).
    Unspanned,
    /// Its crown width is not at least 0 and less than its width ([`bead_flank_angle`]).
    CrownWidth {
        /// The crown width given.
        crown_width: f64,
        /// The bead's width.
        width: f64,
    },
}

/// Which side of the centreline, in the panel's chart looking from its start to its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CentreSide {
    /// On its left.
    Left,
    /// On its right.
    Right,
}

/// Which end of the centreline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeadEnd {
    /// At its start.
    Start,
    /// At its end.
    End,
}

/// Which piece of a profile, from the base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeadPiece {
    /// The bend at the base.
    BaseBend,
    /// The flank, or the end ramp.
    Slope,
    /// The bend at the crown.
    CrownBend,
}

/// What a face of a bead is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeadPart {
    /// The crown.
    Crown,
    /// A piece of the section across it, on one side of the centreline.
    Across {
        /// The side, in the panel's chart.
        side: CentreSide,
        /// Which piece.
        piece: BeadPiece,
    },
    /// A piece of an end ramp.
    Along {
        /// Which end.
        end: BeadEnd,
        /// Which piece.
        piece: BeadPiece,
    },
}

/// Which skin of a bead.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Skin {
    /// The one that stands out: it continues the face the bead stands out of.
    Raised,
    /// The one under it: it continues the other face.
    Under,
}

/// An edge of a bead's face, in the panel's frame.
#[derive(Debug, Clone, PartialEq)]
pub enum FormEdge {
    /// A straight line.
    Line {
        /// Its start.
        start: Point3,
        /// Its end.
        end: Point3,
    },
    /// A crease followed by cubic Bézier pieces: their control points, each piece's last shared
    /// with the next one's first.
    Chain {
        /// The control points: `3 n + 1` of them for `n` pieces.
        ctrl: Vec<Point3>,
        /// No piece lies further than this from the crease.
        bound: f64,
    },
}

impl FormEdge {
    /// The same edge run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line { start, end } => Self::Line {
                start: *end,
                end: *start,
            },
            Self::Chain { ctrl, bound } => Self::Chain {
                ctrl: ctrl.iter().rev().copied().collect(),
                bound: *bound,
            },
        }
    }

    /// Its points that stand for it in a loop's area vector: its start, and its inner control
    /// points.
    fn loop_points(&self) -> Vec<Point3> {
        match self {
            Self::Line { start, .. } => vec![*start],
            Self::Chain { ctrl, .. } => ctrl
                .iter()
                .take(ctrl.len().saturating_sub(1))
                .copied()
                .collect(),
        }
    }

    fn map(&self, place: &Place) -> Self {
        match self {
            Self::Line { start, end } => Self::Line {
                start: place.point(*start),
                end: place.point(*end),
            },
            Self::Chain { ctrl, bound } => Self::Chain {
                ctrl: ctrl.iter().map(|p| place.point(*p)).collect(),
                bound: bound + place.slack,
            },
        }
    }
}

/// The surface a bead's face lies on.
#[derive(Debug, Clone, PartialEq)]
pub enum FormSurface {
    /// The plane of its loop.
    Plane,
    /// The circular cylinder about the line through `origin` along `axis` (unit).
    Cylinder {
        /// A point of its axis.
        origin: Point3,
        /// Its axis.
        axis: Vec3,
        /// Its radius.
        radius: f64,
    },
}

/// A face of a bead in its panel's frame: its loop (counter-clockwise about `out`, the frame
/// taken right-handed), its surface, a point on it, the way out of the material there, and what
/// it is.
#[derive(Debug, Clone, PartialEq)]
pub struct FormFace {
    /// Its loop.
    pub edges: Vec<FormEdge>,
    /// Its surface.
    pub surface: FormSurface,
    /// A point on it.
    pub point: Point3,
    /// The way out of the material at `point`.
    pub out: Vec3,
    /// What part of its skin it is.
    pub part: BeadPart,
    /// Its skin.
    pub skin: Skin,
}

/// One piece of a profile in (u, h): u from the footprint's edge inward, h out of the face the
/// bead stands out of.
#[derive(Debug, Clone, Copy)]
enum Bit {
    Line {
        u0: f64,
        h0: f64,
        u1: f64,
        h1: f64,
    },
    /// Centre (cu, ch), radius r, from angle a0 to a1.
    Arc {
        cu: f64,
        ch: f64,
        r: f64,
        a0: f64,
        a1: f64,
    },
}

impl Bit {
    fn at(&self, s: f64) -> (f64, f64) {
        match *self {
            Self::Line { u0, h0, u1, h1 } => (u0 + (u1 - u0) * s, h0 + (h1 - h0) * s),
            Self::Arc { cu, ch, r, a0, a1 } => {
                let (sn, cs) = fmath::sin_cos(a0 + (a1 - a0) * s);
                (cu + r * cs, ch + r * sn)
            }
        }
    }

    /// The tangent at parameter s (any length), the way s runs.
    fn tangent(&self, s: f64) -> (f64, f64) {
        match *self {
            Self::Line { u0, h0, u1, h1 } => (u1 - u0, h1 - h0),
            Self::Arc { r, a0, a1, .. } => {
                let (sn, cs) = fmath::sin_cos(a0 + (a1 - a0) * s);
                let k = r * (a1 - a0);
                (-sn * k, cs * k)
            }
        }
    }

    /// An arc's angle at height `h`: its own end angle at its ends' heights (`ends`), else on the
    /// side of the circle the arc runs on.
    fn angle_at(ch: f64, r: f64, a0: f64, a1: f64, ends: (f64, f64), h: f64) -> f64 {
        if h == ends.0 {
            return a0;
        }
        if h == ends.1 {
            return a1;
        }
        let x = ((h - ch) / r).clamp(-1.0, 1.0);
        if fmath::cos(0.5 * (a0 + a1)) >= 0.0 {
            fmath::asin(x)
        } else {
            PI - fmath::asin(x)
        }
    }
}

/// One skin's profile: rising from the footprint's edge (u = 0, h = `base`) to the crown
/// (u = `top_u`, h = `top`): the base bend, the slope and the crown bend.
#[derive(Debug, Clone)]
struct Profile {
    bits: [Bit; 3],
    /// The heights where the pieces meet, from the base to the top.
    breaks: [f64; 4],
    base: f64,
    top: f64,
    top_u: f64,
}

impl Profile {
    /// A skin of a bead rising `depth` at `angle`, with inner radii `rb` (base) and `rc`
    /// (crown), in a sheet `t` thick.
    fn new(angle: f64, depth: f64, rb: f64, rc: f64, t: f64, skin: Skin) -> Self {
        let ro = rc + t;
        let half = fmath::tan(angle / 2.0);
        let uc = rb * half + depth / fmath::tan(angle) + ro * half;
        let (r_base, r_crown, base, top) = match skin {
            Skin::Raised => (rb, ro, 0.0, depth),
            Skin::Under => (rb + t, rc, -t, depth - t),
        };
        let (s, c) = fmath::sin_cos(angle);
        let (bu, bh) = (r_base * s, rb - r_base * c);
        let (cu, chh) = (uc - r_crown * s, depth - ro + r_crown * c);
        Self {
            bits: [
                Bit::Arc {
                    cu: 0.0,
                    ch: rb,
                    r: r_base,
                    a0: -FRAC_PI_2,
                    a1: -FRAC_PI_2 + angle,
                },
                Bit::Line {
                    u0: bu,
                    h0: bh,
                    u1: cu,
                    h1: chh,
                },
                Bit::Arc {
                    cu: uc,
                    ch: depth - ro,
                    r: r_crown,
                    a0: FRAC_PI_2 + angle,
                    a1: FRAC_PI_2,
                },
            ],
            breaks: [base, bh, chh, top],
            base,
            top,
            top_u: uc,
        }
    }

    /// The piece holding height `h` and the heights of its ends.
    fn piece(&self, h: f64) -> (Bit, (f64, f64)) {
        let [base, slope, crown] = self.bits;
        let [b0, b1, b2, b3] = self.breaks;
        if h < b1 {
            (base, (b0, b1))
        } else if h < b2 {
            (slope, (b1, b2))
        } else {
            (crown, (b2, b3))
        }
    }
}

/// A bead checked against a sheet's thickness, with its numbers worked out.
#[derive(Debug, Clone)]
pub struct BeadShape {
    bead: Bead,
    t: f64,
    /// The centreline's length; the across and along unit vectors in the panel's chart.
    len: f64,
    ex: Vec2,
    ey: Vec2,
    /// Half the footprint's width, and how far the footprint runs past each end.
    xf: f64,
    sq: f64,
    /// Across and along, raised skin then the one under it.
    p: [Profile; 2],
    q: [Profile; 2],
}

/// A crown's width between its virtual sharps and its line's length between the end ramps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Crown {
    /// The crown's width.
    pub width: f64,
    /// The crown line's length.
    pub length: f64,
}

/// The work [`BeadShape::faces`] did on its creases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct CreaseWork {
    /// Curved crease spans followed (each once, mirrored to the four corners).
    pub spans: usize,
    /// Cubic pieces over them.
    pub pieces: usize,
    /// Points and rates of the creases' closed forms read (one sine and cosine each).
    pub evaluations: usize,
}

impl BeadShape {
    /// Bead `b` on a sheet `t` thick, or why it cannot be made.
    ///
    /// # Errors
    /// The first [`BeadRefusal`] in its documented order.
    pub fn new(b: &Bead, t: f64) -> Result<Self, BeadRefusal> {
        let s = &b.section;
        let d = b.end - b.start;
        let len = d.length();
        let finite = [
            s.depth,
            s.width,
            s.angle,
            s.base_radius,
            s.crown_radius,
            s.end_length,
            len,
            t,
        ]
        .iter()
        .all(|v| v.is_finite());
        if !finite || t <= 0.0 {
            return Err(BeadRefusal::NotFinite);
        }
        if len <= MIN_LENGTH {
            return Err(BeadRefusal::NoLength);
        }
        if !(s.depth > 0.0 && s.width > 0.0 && s.end_length > 0.0) {
            return Err(BeadRefusal::NotPositive);
        }
        if !(s.angle > ANGLE_MARGIN && s.angle < FRAC_PI_2 - ANGLE_MARGIN) {
            return Err(BeadRefusal::Angle { angle: s.angle });
        }
        if !(s.base_radius >= MIN_BEAD_RADIUS && s.crown_radius >= MIN_BEAD_RADIUS) {
            return Err(BeadRefusal::Radius);
        }
        let (alpha, beta) = (s.angle, fmath::atan(s.depth / s.end_length));
        let (rb, rc) = (s.base_radius, s.crown_radius);
        let gentlest = rb.min(rc) * (1.0 - fmath::cos(alpha.min(beta)));
        if gentlest < MIN_BEND_RISE {
            return Err(BeadRefusal::GentleBend { rise: gentlest });
        }
        let ro = rc + t;
        // The flanks and the end ramps have length only if the bends' rises leave room.
        let rise = |a: f64| (rb + ro) * (1.0 - fmath::cos(a));
        if s.depth <= rise(alpha) + MIN_SLOPE {
            return Err(BeadRefusal::ShallowFlanks {
                angle: alpha,
                min_depth: rise(alpha) + MIN_SLOPE,
            });
        }
        if s.depth <= rise(beta) + MIN_SLOPE {
            return Err(BeadRefusal::ShallowRamps { angle: beta });
        }
        let half = |a: f64| fmath::tan(a / 2.0);
        let crown = s.width / 2.0 - s.depth / fmath::tan(alpha) - ro * half(alpha);
        if crown < MIN_CROWN / 2.0 {
            return Err(BeadRefusal::NoCrown {
                angle: alpha,
                min_width: 2.0 * (s.depth / fmath::tan(alpha) + ro * half(alpha)) + MIN_CROWN,
            });
        }
        let ramp = s.end_length + ro * half(beta);
        if len - 2.0 * ramp < MIN_CROWN {
            return Err(BeadRefusal::TooShort {
                length: len,
                min_length: 2.0 * ramp + MIN_CROWN,
            });
        }
        let ey = d / len;
        let ex = Vec2::new(ey.y, -ey.x);
        let profile = |a: f64, skin: Skin| Profile::new(a, s.depth, rb, rc, t, skin);
        Ok(Self {
            bead: *b,
            t,
            len,
            ex,
            ey,
            xf: s.width / 2.0 + rb * half(alpha),
            sq: rb * half(beta),
            p: [profile(alpha, Skin::Raised), profile(alpha, Skin::Under)],
            q: [profile(beta, Skin::Raised), profile(beta, Skin::Under)],
        })
    }

    /// One skin's two profiles.
    fn skin(&self, skin: Skin) -> (&Profile, &Profile) {
        let ([p0, p1], [q0, q1]) = (&self.p, &self.q);
        match skin {
            Skin::Raised => (p0, q0),
            Skin::Under => (p1, q1),
        }
    }

    /// The footprint's corners in the panel's chart, counter-clockwise: the width at the virtual
    /// sharps and a base bend's setback either side, the centreline and a base bend's setback
    /// along the ramps past each end.
    #[must_use]
    pub fn footprint(&self) -> [Point2; 4] {
        let at = |x: f64, y: f64| self.bead.start + self.ex * x + self.ey * y;
        let (x, y0, y1) = (self.xf, -self.sq, self.len + self.sq);
        [at(-x, y0), at(x, y0), at(x, y1), at(-x, y1)]
    }

    /// The crown's width and the length of its line between the ramps.
    #[must_use]
    pub fn crown(&self) -> Crown {
        let (p, q) = self.skin(Skin::Raised);
        Crown {
            width: 2.0 * (self.xf - p.top_u),
            length: self.len + 2.0 * self.sq - 2.0 * q.top_u,
        }
    }

    /// The bead's 26 faces, 13 on each skin, in its panel's frame, and the work their creases
    /// took.
    ///
    /// # Errors
    /// [`BeadRefusal::Crease`] where a crease cannot be proved within [`CREASE_TOL`].
    pub fn faces(&self) -> Result<(Vec<FormFace>, CreaseWork), BeadRefusal> {
        let place = Place::new(self);
        let mut work = CreaseWork::default();
        let mut out = Vec::with_capacity(26);
        for skin in [Skin::Raised, Skin::Under] {
            out.extend(self.skin_faces(skin, &place, &mut work)?);
        }
        Ok((out, work))
    }

    /// The left-start crease of one skin between heights `h0` and `h1`, in the bead's frame.
    fn crease(
        &self,
        skin: Skin,
        h0: f64,
        h1: f64,
        work: &mut CreaseWork,
    ) -> Result<FormEdge, BeadRefusal> {
        let (p, q) = self.skin(skin);
        let mid = 0.5 * (h0 + h1);
        let ((bp, ep), (bq, eq)) = (p.piece(mid), q.piece(mid));
        let shift = Vec3::new(-self.xf, -self.sq, 0.0);
        // u at height h on a slope.
        let u_line =
            |u0: f64, hh0: f64, u1: f64, hh1: f64, h: f64| u0 + (h - hh0) * (u1 - u0) / (hh1 - hh0);
        let ellipse = match (bp, bq) {
            (
                Bit::Line {
                    u0: pu0,
                    h0: ph0,
                    u1: pu1,
                    h1: ph1,
                },
                Bit::Line {
                    u0: qu0,
                    h0: qh0,
                    u1: qu1,
                    h1: qh1,
                },
            ) => {
                let at = |h: f64| {
                    Point3::new(
                        u_line(pu0, ph0, pu1, ph1, h),
                        u_line(qu0, qh0, qu1, qh1, h),
                        h,
                    ) + shift
                };
                return Ok(FormEdge::Line {
                    start: at(h0),
                    end: at(h1),
                });
            }
            // A mitre: two bends of one radius and centre height.
            (
                Bit::Arc {
                    cu: cp,
                    ch,
                    r,
                    a0,
                    a1,
                },
                Bit::Arc {
                    cu: cq,
                    ch: chq,
                    r: rq,
                    ..
                },
            ) => {
                if !(r == rq && ch == chq) {
                    return Err(BeadRefusal::Unspanned);
                }
                Ellipse {
                    c: Vec3::new(cp, cq, ch) + shift,
                    a: Vec3::new(r, r, 0.0),
                    b: Vec3::new(0.0, 0.0, r),
                    s0: Bit::angle_at(ch, r, a0, a1, ep, h0),
                    s1: Bit::angle_at(ch, r, a0, a1, ep, h1),
                }
            }
            (
                Bit::Arc { cu, ch, r, a0, a1 },
                Bit::Line {
                    u0,
                    h0: lh0,
                    u1,
                    h1: lh1,
                },
            ) => {
                let k = (u1 - u0) / (lh1 - lh0);
                Ellipse {
                    c: Vec3::new(cu, u_line(u0, lh0, u1, lh1, ch), ch) + shift,
                    a: Vec3::new(r, 0.0, 0.0),
                    b: Vec3::new(0.0, k * r, r),
                    s0: Bit::angle_at(ch, r, a0, a1, ep, h0),
                    s1: Bit::angle_at(ch, r, a0, a1, ep, h1),
                }
            }
            (
                Bit::Line {
                    u0,
                    h0: lh0,
                    u1,
                    h1: lh1,
                },
                Bit::Arc { cu, ch, r, a0, a1 },
            ) => {
                let k = (u1 - u0) / (lh1 - lh0);
                Ellipse {
                    c: Vec3::new(u_line(u0, lh0, u1, lh1, ch), cu, ch) + shift,
                    a: Vec3::new(0.0, r, 0.0),
                    b: Vec3::new(k * r, 0.0, r),
                    s0: Bit::angle_at(ch, r, a0, a1, eq, h0),
                    s1: Bit::angle_at(ch, r, a0, a1, eq, h1),
                }
            }
        };
        ellipse.follow(work)
    }

    /// One skin's 13 faces in the panel's frame.
    fn skin_faces(
        &self,
        skin: Skin,
        place: &Place,
        work: &mut CreaseWork,
    ) -> Result<Vec<FormFace>, BeadRefusal> {
        let (p, q) = self.skin(skin);
        let outward = match skin {
            Skin::Raised => 1.0,
            Skin::Under => -1.0,
        };
        // The heights where either profile changes piece, from the base to the top.
        let mut hs: Vec<f64> = p.breaks.into_iter().chain(q.breaks).collect();
        hs.sort_by(f64::total_cmp);
        hs.dedup_by(|a, b| (*a - *b).abs() < HEIGHT_TOL);
        // The left-start crease over each span between them.
        let creases = hs
            .iter()
            .zip(hs.iter().skip(1))
            .map(|(&h0, &h1)| self.crease(skin, h0, h1, work))
            .collect::<Result<Vec<_>, _>>()?;
        // Its vertices at those heights: the base and the top exactly at the footprint's and
        // the crown's corners, each other where the span above starts.
        let base = Point3::new(-self.xf, -self.sq, p.base);
        let top = Point3::new(-self.xf + p.top_u, -self.sq + q.top_u, p.top);
        let mut verts = vec![base];
        for span in creases.iter().skip(1) {
            verts.push(edge_start(span).ok_or(BeadRefusal::Unspanned)?);
        }
        verts.push(top);
        let index = |h: f64| hs.iter().position(|x| (x - h).abs() < HEIGHT_TOL);
        let corners = Corners {
            verts: &verts,
            creases: &creases,
            len: self.len,
        };
        let mut faces = Vec::with_capacity(13);
        let mut push = |edges: Vec<FormEdge>,
                        surface: FormSurface,
                        point: Point3,
                        normal: Vec3,
                        part: BeadPart| {
            // The right way round about the way out.
            let edges = if newell(&edges).dot(normal) < 0.0 {
                edges.iter().rev().map(FormEdge::reversed).collect()
            } else {
                edges
            };
            faces.push(FormFace {
                edges: edges.iter().map(|e| e.map(place)).collect(),
                surface: place.surface(&surface),
                point: place.point(point),
                out: place.vector(normal),
                part,
                skin,
            });
        };
        let (pb, qb) = (p.breaks, q.breaks);
        let pieces = [BeadPiece::BaseBend, BeadPiece::Slope, BeadPiece::CrownBend];
        let spans = |b: [f64; 4]| {
            let [b0, b1, b2, b3] = b;
            [(b0, b1), (b1, b2), (b2, b3)]
        };
        let heights = |(lo, hi): (f64, f64)| -> Result<(usize, usize), BeadRefusal> {
            index(lo).zip(index(hi)).ok_or(BeadRefusal::Unspanned)
        };
        for (((piece, bp), bq), (ps, qs)) in pieces
            .into_iter()
            .zip(p.bits)
            .zip(q.bits)
            .zip(spans(pb).into_iter().zip(spans(qb)))
        {
            // Across: P's piece on each side, between the creases at the start and the end.
            let (j0, j1) = heights(ps)?;
            for (sign, cs, ce) in [(1.0, 0, 2), (-1.0, 1, 3)] {
                let x = |u: f64| sign * (-self.xf + u);
                let surface = match bp {
                    Bit::Line { .. } => FormSurface::Plane,
                    Bit::Arc { cu, ch, r, .. } => FormSurface::Cylinder {
                        origin: Point3::new(x(cu), 0.0, ch),
                        axis: Vec3::new(0.0, 1.0, 0.0),
                        radius: r,
                    },
                };
                let (u, h) = bp.at(0.5);
                let (du, dh) = bp.tangent(0.5);
                let side = place.across(sign);
                push(
                    corners.band(cs, ce, j0, j1)?,
                    surface,
                    Point3::new(x(u), self.len / 2.0, h),
                    Vec3::new(-dh * sign, 0.0, du) * outward,
                    BeadPart::Across { side, piece },
                );
            }
            // Along: Q's piece at each end, between the left and the right crease.
            let (j0, j1) = heights(qs)?;
            for (sign, cl, cr, end) in [(1.0, 0, 1, BeadEnd::Start), (-1.0, 2, 3, BeadEnd::End)] {
                let y = |v: f64| match end {
                    BeadEnd::Start => -self.sq + v,
                    BeadEnd::End => self.len + self.sq - v,
                };
                let surface = match bq {
                    Bit::Line { .. } => FormSurface::Plane,
                    Bit::Arc { cu, ch, r, .. } => FormSurface::Cylinder {
                        origin: Point3::new(0.0, y(cu), ch),
                        axis: Vec3::new(1.0, 0.0, 0.0),
                        radius: r,
                    },
                };
                let (v, h) = bq.at(0.5);
                let (dv, dh) = bq.tangent(0.5);
                push(
                    corners.band(cl, cr, j0, j1)?,
                    surface,
                    Point3::new(0.0, y(v), h),
                    Vec3::new(0.0, -dh * sign, dv) * outward,
                    BeadPart::Along { end, piece },
                );
            }
        }
        // The crown: a rectangle at the top.
        let last = hs.len().saturating_sub(1);
        let v = |c: usize| corners.vert(c, last);
        let line = |start: Point3, end: Point3| FormEdge::Line { start, end };
        let edges = vec![
            line(v(0)?, v(1)?),
            line(v(1)?, v(3)?),
            line(v(3)?, v(2)?),
            line(v(2)?, v(0)?),
        ];
        push(
            edges,
            FormSurface::Plane,
            Point3::new(0.0, self.len / 2.0, p.top),
            Vec3::new(0.0, 0.0, outward),
            BeadPart::Crown,
        );
        Ok(faces)
    }
}

/// A crease's span `c + a cos s + b sin s` for `s` from `s0` to `s1`, in the bead's frame.
#[derive(Debug, Clone, Copy)]
struct Ellipse {
    c: Vec3,
    a: Vec3,
    b: Vec3,
    s0: f64,
    s1: f64,
}

impl Ellipse {
    /// Its point and its rate in its parameter `t` from 0 to 1 at `t`.
    fn read(&self, t: f64) -> (Point3, Vec3) {
        let ds = self.s1 - self.s0;
        let (sn, cs) = fmath::sin_cos(self.s0 + ds * t);
        (
            (self.c + self.a * cs + self.b * sn).to_point(),
            (self.b * cs - self.a * sn) * ds,
        )
    }

    /// Cubic pieces from its points and rates at even steps, as many as the Hermite remainder
    /// needs to stand within [`CREASE_TOL`] of it, with the bound they are proved within.
    fn follow(&self, work: &mut CreaseWork) -> Result<FormEdge, BeadRefusal> {
        let (a2, b2, ab) = (self.a.dot(self.a), self.b.dot(self.b), self.a.dot(self.b));
        // The largest singular value of [a b]: the most |a cos s + b sin s| reaches.
        let sigma = (0.5 * (a2 + b2 + ((a2 - b2) * (a2 - b2) + 4.0 * ab * ab).sqrt())).sqrt();
        let ds = (self.s1 - self.s0).abs();
        let fourth = sigma * fmath::powi(ds, 4) * (1.0 + 4.0 * ROUNDING);
        // Reading a point rounds within a few units of its sizes; a rate as much again times
        // the step's third.
        let size = self.c.length() + (self.a.length() + self.b.length()) * (1.0 + ds);
        let slack = ROUNDING * size;
        let aim = CREASE_TOL - slack;
        let n = if aim > 0.0 {
            even_steps(fourth, aim).min(MAX_CREASE_PIECES)
        } else {
            MAX_CREASE_PIECES
        };
        let bound = remainder(1.0 / n as f64, fourth) + slack;
        if bound.is_nan() || bound > CREASE_TOL {
            return Err(BeadRefusal::Crease { off: bound });
        }
        let at = |k: usize| if k == n { 1.0 } else { k as f64 / n as f64 };
        let reads: Vec<(Point3, Vec3)> = (0..=n).map(|k| self.read(at(k))).collect();
        work.spans += 1;
        work.pieces += n;
        work.evaluations += n + 1;
        let third = 1.0 / (3.0 * n as f64);
        let mut ctrl = Vec::with_capacity(3 * n + 1);
        for (k, ((p0, d0), (p3, d3))) in reads.iter().zip(reads.iter().skip(1)).enumerate() {
            if k == 0 {
                ctrl.push(*p0);
            }
            ctrl.extend([*p0 + *d0 * third, *p3 - *d3 * third, *p3]);
        }
        Ok(FormEdge::Chain { ctrl, bound })
    }
}

fn edge_start(e: &FormEdge) -> Option<Point3> {
    match e {
        FormEdge::Line { start, .. } => Some(*start),
        FormEdge::Chain { ctrl, .. } => ctrl.first().copied(),
    }
}

/// Mirror a point of the left-start corner into corner `c` (0 left start, 1 right start, 2 left
/// end, 3 right end, ξ's left as the bead's frame has it).
fn mirror(p: Point3, c: usize, len: f64) -> Point3 {
    let x = if c % 2 == 1 { -p.x } else { p.x };
    let y = if c >= 2 { len - p.y } else { p.y };
    Point3::new(x, y, p.z)
}

/// The left-start crease's vertices and spans, mirrored into the four corners.
struct Corners<'a> {
    verts: &'a [Point3],
    creases: &'a [FormEdge],
    len: f64,
}

impl Corners<'_> {
    fn vert(&self, c: usize, j: usize) -> Result<Point3, BeadRefusal> {
        self.verts
            .get(j)
            .map(|p| mirror(*p, c, self.len))
            .ok_or(BeadRefusal::Unspanned)
    }

    /// Corner `c`'s crease span `j`, its ends exactly on the vertices; a chain's bound grows by
    /// how far that moves an end.
    fn crease(&self, c: usize, j: usize) -> Result<FormEdge, BeadRefusal> {
        let (v0, v1) = (self.vert(c, j)?, self.vert(c, j + 1)?);
        let span = self.creases.get(j).ok_or(BeadRefusal::Unspanned)?;
        Ok(match span {
            FormEdge::Line { .. } => FormEdge::Line { start: v0, end: v1 },
            FormEdge::Chain { ctrl, bound } => {
                let mut ctrl: Vec<Point3> = ctrl.iter().map(|p| mirror(*p, c, self.len)).collect();
                let mut moved = 0.0_f64;
                if let Some(first) = ctrl.first_mut() {
                    moved = moved.max(first.distance(v0));
                    *first = v0;
                }
                if let Some(last) = ctrl.last_mut() {
                    moved = moved.max(last.distance(v1));
                    *last = v1;
                }
                let bound = bound + moved;
                if bound.is_nan() || bound > CREASE_TOL {
                    return Err(BeadRefusal::Crease { off: bound });
                }
                FormEdge::Chain { ctrl, bound }
            }
        })
    }

    /// A loop between the creases at corners `cs` and `ce`, from height `j0` up to `j1`.
    fn band(
        &self,
        cs: usize,
        ce: usize,
        j0: usize,
        j1: usize,
    ) -> Result<Vec<FormEdge>, BeadRefusal> {
        let mut edges = vec![FormEdge::Line {
            start: self.vert(cs, j0)?,
            end: self.vert(ce, j0)?,
        }];
        for j in j0..j1 {
            edges.push(self.crease(ce, j)?);
        }
        edges.push(FormEdge::Line {
            start: self.vert(ce, j1)?,
            end: self.vert(cs, j1)?,
        });
        for j in (j0..j1).rev() {
            edges.push(self.crease(cs, j)?.reversed());
        }
        Ok(edges)
    }
}

/// A loop's area vector (Newell): its normal, as long as the area it bounds.
fn newell(l: &[FormEdge]) -> Vec3 {
    let pts: Vec<Point3> = l.iter().flat_map(FormEdge::loop_points).collect();
    let mut n = Vec3::new(0.0, 0.0, 0.0);
    for (p, q) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        n += Vec3::new(
            (p.y - q.y) * (p.z + q.z),
            (p.z - q.z) * (p.x + q.x),
            (p.x - q.x) * (p.y + q.y),
        );
    }
    n * 0.5
}

/// The bead's frame (ξ, η, h) in its panel's (the chart's x and y, the depth into the material
/// from the panel's surface): out of the far face the depth is `t + h`, out of the near face
/// `−h`, with ξ turned so that the frame keeps its hand.
struct Place {
    origin: Point3,
    xi: Vec3,
    eta: Vec3,
    h: Vec3,
    /// Whether +ξ is the centreline's right in the chart.
    xi_right: bool,
    /// How far a mapped point may round.
    slack: f64,
}

impl Place {
    fn new(g: &BeadShape) -> Self {
        let a = g.bead.start;
        let (ex, ey) = (
            Vec3::new(g.ex.x, g.ex.y, 0.0),
            Vec3::new(g.ey.x, g.ey.y, 0.0),
        );
        let (sign, depth, origin_depth) = match g.bead.from {
            BeadFrom::Far => (1.0, 1.0, g.t),
            BeadFrom::Near => (-1.0, -1.0, 0.0),
        };
        let size = a.to_vec().length() + g.len + g.xf + g.sq + g.t + g.bead.section.depth;
        Self {
            origin: Point3::new(a.x, a.y, origin_depth),
            xi: ex * sign,
            eta: ey,
            h: Vec3::new(0.0, 0.0, depth),
            // `ex` is the centreline turned clockwise: its right.
            xi_right: sign > 0.0,
            slack: ROUNDING * size,
        }
    }

    fn vector(&self, v: Vec3) -> Vec3 {
        self.xi * v.x + self.eta * v.y + self.h * v.z
    }

    fn point(&self, p: Point3) -> Point3 {
        self.origin + self.vector(p.to_vec())
    }

    fn surface(&self, s: &FormSurface) -> FormSurface {
        match s {
            FormSurface::Plane => FormSurface::Plane,
            FormSurface::Cylinder {
                origin,
                axis,
                radius,
            } => FormSurface::Cylinder {
                origin: self.point(*origin),
                axis: self.vector(*axis),
                radius: *radius,
            },
        }
    }

    /// Which side of the centreline the across side at `sign · (−ξ)` is on.
    fn across(&self, sign: f64) -> CentreSide {
        // Side +1 lies at −ξ.
        match (sign > 0.0, self.xi_right) {
            (true, true) | (false, false) => CentreSide::Left,
            _ => CentreSide::Right,
        }
    }
}

/// Bead `b`'s footprint in its panel's chart, counter-clockwise, on a sheet `t` thick.
///
/// # Errors
/// Why the bead cannot be made ([`BeadShape::new`]).
pub fn bead_footprint(b: &Bead, t: f64) -> Result<[Point2; 4], BeadRefusal> {
    Ok(BeadShape::new(b, t)?.footprint())
}

/// The flanks' angle (radians) of a bead `depth` deep and `width` wide that leaves a crown
/// `crown_width` wide between the flanks' virtual sharps: the one whose run across,
/// `(width − crown_width) / 2`, the depth rises over.
///
/// # Errors
/// [`BeadRefusal::NotFinite`] for a size that is not a number;
/// [`BeadRefusal::CrownWidth`] unless the crown is at least 0 and narrower than the width.
pub fn bead_flank_angle(depth: f64, width: f64, crown_width: f64) -> Result<f64, BeadRefusal> {
    if ![depth, width, crown_width].iter().all(|v| v.is_finite()) {
        return Err(BeadRefusal::NotFinite);
    }
    if !(crown_width >= 0.0 && crown_width < width) {
        return Err(BeadRefusal::CrownWidth { crown_width, width });
    }
    Ok(fmath::atan(depth / ((width - crown_width) / 2.0)))
}
