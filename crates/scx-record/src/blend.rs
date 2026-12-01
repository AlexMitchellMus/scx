// Written for solidcorex. Apache-2.0.
//! The blend definition's record (research 80, BL20): [`Blend`] written as its data and read
//! back through [`Blend::new`], so a stored round is the round that was built, to the bit.
//!
//! The record is the two supports, the spine, the size and the section, in that order.
//! A support is its surface, its side and its rail. Nothing derived is stored: the exact
//! class ([`Blend::exact`]), the offset and the stations are all computed from the
//! definition, so none can disagree with it.
//!
//! The surfaces and rails are the geometry records ([`Surface`], [`Curve2`], [`Curve`]); a
//! support whose surface has no record (a procedural one, until it has) refuses to write with
//! [`WriteCause::NoRecord`], and writes nothing it could not read.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::Length;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{
    Blend, Fullness, Law, LawRound, Measure, NetFit, Rho, Section, Side, Size, SmoothOrder, Support,
};
use scx_surface::{BlendSurface, Procedural, ProceduralError, Surface, SurfaceError};

use crate::error::{ReadCause, ReadError, WriteError};
use crate::geom::{Record, surface_at};
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A [`Side`] on the wire.
    pub(crate) enum SideTag: "blend_side" {
        Front = 0, "front";
        Back = 1, "back";
    }
}

tags! {
    /// A [`Size`]'s kind.
    pub(crate) enum SizeTag: "blend_size" {
        Constant = 0, "constant";
        ChordWidth = 1, "chord_width";
        Offsets = 2, "offsets";
        Law = 3, "law";
        Setbacks = 4, "setbacks";
        BallLaw = 5, "ball_law";
    }
}

tags! {
    /// A [`Measure`] on the wire.
    pub(crate) enum MeasureTag: "law_measure" {
        Radius = 0, "radius";
        ChordWidth = 1, "chord_width";
    }
}

tags! {
    /// A [`Section`]'s kind.
    pub(crate) enum SectionTag: "blend_section" {
        Chord = 0, "chord";
        Circle = 1, "circle";
        Smooth = 2, "smooth";
        Conic = 3, "conic";
    }
}

tags! {
    /// A [`SmoothOrder`] on the wire.
    pub(crate) enum OrderTag: "smooth_order" {
        G2 = 0, "g2";
        G3 = 1, "g3";
        G4 = 2, "g4";
    }
}

tags! {
    /// A [`Fullness`] on the wire.
    pub(crate) enum FullnessTag: "fullness" {
        EqualArea = 0, "equal_area";
    }
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), crate::error::WriteCause::NoRecord { record })
}

/// The surface, the side's tag, then the rail.
impl Record for Support {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.surface().put(w)?;
        w.tag(match self.side() {
            Side::Front => SideTag::Front,
            Side::Back => SideTag::Back,
        });
        self.rail().put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let surface = Surface::take(r)?;
        let side = match r.tag()? {
            SideTag::Front => Side::Front,
            SideTag::Back => Side::Back,
        };
        let rail = Curve2::take(r)?;
        Ok(Self::new(Arc::new(surface), side, rail))
    }
}

/// The size's tag and its length in millimetres (two for [`Size::Offsets`] and
/// [`Size::Setbacks`]; for a
/// [`Size::Law`] its measure, origin, scale and values).
impl Record for Size {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Constant(l) => {
                w.tag(SizeTag::Constant);
                w.f64(l.mm())
            }
            Self::ChordWidth(l) => {
                w.tag(SizeTag::ChordWidth);
                w.f64(l.mm())
            }
            Self::Offsets([a, b]) => {
                w.tag(SizeTag::Offsets);
                w.f64(a.mm())?;
                w.f64(b.mm())
            }
            Self::Setbacks([a, b]) => {
                w.tag(SizeTag::Setbacks);
                w.f64(a.mm())?;
                w.f64(b.mm())
            }
            Self::Law(law) => {
                w.tag(match law.round() {
                    LawRound::CrossSection => SizeTag::Law,
                    LawRound::RollingBall => SizeTag::BallLaw,
                });
                w.tag(match law.measure() {
                    Measure::Radius => MeasureTag::Radius,
                    Measure::ChordWidth => MeasureTag::ChordWidth,
                });
                w.f64(law.origin())?;
                w.f64(law.scale())?;
                w.count(law.values().len())?;
                for v in law.values() {
                    w.f64(*v)?;
                }
                Ok(())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_size")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SizeTag = r.tag()?;
        let mm = Length::from_mm;
        Ok(match kind {
            SizeTag::Constant => Self::Constant(mm(r.f64()?)),
            SizeTag::ChordWidth => Self::ChordWidth(mm(r.f64()?)),
            SizeTag::Offsets => {
                let a = mm(r.f64()?);
                Self::Offsets([a, mm(r.f64()?)])
            }
            SizeTag::Setbacks => {
                let a = mm(r.f64()?);
                Self::Setbacks([a, mm(r.f64()?)])
            }
            SizeTag::Law => Self::Law(take_law(r, LawRound::CrossSection)?),
            SizeTag::BallLaw => Self::Law(take_law(r, LawRound::RollingBall)?),
        })
    }
}

/// A law's measure, origin, scale and values, read back through [`Law::new`] for `round`
/// (its size tag).
fn take_law<R: Source>(r: &mut R, round: LawRound) -> Result<Law, ReadError> {
    let measure = match r.tag()? {
        MeasureTag::Radius => Measure::Radius,
        MeasureTag::ChordWidth => Measure::ChordWidth,
    };
    let at = r.at();
    let (origin, scale) = (r.f64()?, r.f64()?);
    let n = r.count()?;
    let mut values = Vec::with_capacity(n);
    for _ in 0..n {
        values.push(r.f64()?);
    }
    Law::new(measure, round, &values, origin, scale)
        .map_err(|e| ReadError::new(at, ReadCause::Law(Box::new(e))))
}

/// The section's tag, then a Gⁿ section's order and fullness or a conic's `rho`.
impl Record for Section {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Chord => {
                w.tag(SectionTag::Chord);
                Ok(())
            }
            Self::Circle => {
                w.tag(SectionTag::Circle);
                Ok(())
            }
            Self::Smooth { order, fullness } => {
                w.tag(SectionTag::Smooth);
                w.tag(match order {
                    SmoothOrder::G2 => OrderTag::G2,
                    SmoothOrder::G3 => OrderTag::G3,
                    SmoothOrder::G4 => OrderTag::G4,
                });
                match fullness {
                    Fullness::EqualArea => w.tag(FullnessTag::EqualArea),
                    #[allow(unreachable_patterns)]
                    _ => return Err(no_record(w, "fullness")),
                }
                Ok(())
            }
            Self::Conic(rho) => {
                w.tag(SectionTag::Conic);
                w.f64(rho.get())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_section")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SectionTag = r.tag()?;
        Ok(match kind {
            SectionTag::Chord => Self::Chord,
            SectionTag::Circle => Self::Circle,
            SectionTag::Smooth => {
                let order = match r.tag()? {
                    OrderTag::G2 => SmoothOrder::G2,
                    OrderTag::G3 => SmoothOrder::G3,
                    OrderTag::G4 => SmoothOrder::G4,
                };
                let fullness = match r.tag()? {
                    FullnessTag::EqualArea => Fullness::EqualArea,
                };
                Self::Smooth { order, fullness }
            }
            SectionTag::Conic => {
                let at = r.at();
                let rho = r.f64()?;
                Rho::new(rho)
                    .map(Self::Conic)
                    .map_err(|e| ReadError::new(at, ReadCause::Section(Box::new(e))))?
            }
        })
    }
}

/// The two supports, the spine, the size and the section; read back through
/// [`Blend::new`], whose refusal is the cause ([`ReadCause::Blend`]).
impl Record for Blend {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let [a, b] = self.supports();
        a.put(w)?;
        b.put(w)?;
        self.spine().put(w)?;
        self.size().put(w)?;
        self.section().put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let a = Support::take(r)?;
        let b = Support::take(r)?;
        let spine = Curve::take(r)?;
        let at = r.at();
        let size = Size::take(r)?;
        let section = Section::take(r)?;
        Self::new([a, b], spine, size, section)
            .map_err(|e| ReadError::new(at, ReadCause::Blend(Box::new(e))))
    }
}

// ---- a blend's face ----------------------------------------------------------------------

/// A blend's face ([`BlendSurface`], row BL3): the blend, the run of spine parameters and the
/// tolerance its net was built to, then the placement (its three axes and translation, 12
/// numbers) and the two flips. The net and its certificates are not stored: reading builds
/// the net again and certifies it, so the face read is the face written, to the bit, and no
/// stored certificate can disagree with the definition.
pub(crate) fn put_face<S: Sink>(w: &mut S, b: &BlendSurface) -> Result<(), WriteError> {
    let base = b.base();
    base.blend().put(w)?;
    w.line();
    let along = base.along();
    w.f64(along.min())?;
    w.f64(along.max())?;
    w.f64(base.tolerance())?;
    // the fit: 0 exact, 1 reduce, 2 taper, then its bound (0 for exact)
    let (code, bound) = match base.fit() {
        NetFit::Reduce { bound } => (1, bound),
        NetFit::Taper { bound } => (2, bound),
        _ => (0, 0.0),
    };
    w.u8(code);
    w.f64(bound)?;
    w.line();
    let a = b.place();
    for v in [a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part()] {
        w.f64(v.x)?;
        w.f64(v.y)?;
        w.f64(v.z)?;
    }
    let [fu, fv] = b.flip();
    w.bool(fu);
    w.bool(fv);
    Ok(())
}

/// The face [`put_face`] wrote, its net built and certified again (no budget: the record
/// was built once within one).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let blend = Blend::take(r)?;
    r.line();
    let (t0, t1, tolerance) = (r.f64()?, r.f64()?, r.f64()?);
    let at_fit = r.at();
    let (code, bound) = (r.u8()?, r.f64()?);
    r.line();
    let mut v = [Vec3::new(0.0, 0.0, 0.0); 4];
    for slot in &mut v {
        *slot = Vec3::new(r.f64()?, r.f64()?, r.f64()?);
    }
    let flip = [r.bool()?, r.bool()?];
    let [x, y, z, o] = v;
    let place = Affine::from_axes(x, y, z, Point3::ORIGIN + o);
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let along = Extent1d::new(t0, t1).ok_or_else(|| refused(ProceduralError::NotFinite))?;
    let fit = match code {
        0 => NetFit::Exact,
        1 => NetFit::Reduce { bound },
        2 => NetFit::Taper { bound },
        found => {
            return Err(ReadError::new(
                at_fit,
                ReadCause::BadTag {
                    record: "blend fit",
                    found,
                },
            ));
        }
    };
    let net = blend
        .to_nurbs(
            along,
            tolerance,
            fit,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map_err(|e| refused(ProceduralError::BlendNet(e)))?;
    let face = BlendSurface::placed(net, &place, flip).map_err(surface_at(at))?;
    let p = Procedural::new(face).map_err(refused)?;
    Ok(Surface::Procedural(Arc::new(p)))
}
