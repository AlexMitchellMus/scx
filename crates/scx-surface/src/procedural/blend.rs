// Written for solidcorex. Apache-2.0.
//! [`BlendSurface`]: a blend's face, carrying the certified net as its surface and the
//! blend's definition as its record (row BL3).
//!
//! The surface is `place(N(±u, ±v))`, `N` the blend's net over its run of spine parameters
//! ([`BlendNet`]): a point, a jet and an enclosure read the net, so they are exact on the
//! surface the face carries; the definition (the blend, the run, the tolerance) says what
//! the net stands for, and [`BlendSurface::bound`] how far it is from it. Reversing reverses
//! the net exactly; an affine map joins the placement, which is applied to the blend's net
//! once, however many maps made it, and grows the bound by its norm and the mapped points'
//! rounding (as [`super::InVolume`]), so the face is a function of the net, the placement
//! and the flips and a record of those reads back as the same face; continuing it along
//! `u` is an edit of the net, which certifies only the spans it adds.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::jet::SurfaceJet;
use scx_num::math::Affine;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::ProceduralError;
use super::base::mapped_net;
use crate::blend::BlendNet;
use crate::error::SurfaceError;

/// A blend's face: its net, placed (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BlendSurface {
    base: Arc<BlendNet>,
    place: Affine,
    flip: [bool; 2],
    net: Arc<NurbsSurface<3>>,
    bound: f64,
}

impl From<BlendNet> for BlendSurface {
    fn from(base: BlendNet) -> Self {
        Self::unplaced(Arc::new(base))
    }
}

impl BlendSurface {
    /// The blend's net under `place`, each direction negated where `flip` says, as a face
    /// stores it: the placement applied to the net once.
    ///
    /// # Errors
    ///
    /// Those of [`BlendSurface::transformed`].
    pub fn placed(base: BlendNet, place: &Affine, flip: [bool; 2]) -> Result<Self, SurfaceError> {
        Self::of(Arc::new(base), place, flip)
    }

    fn unplaced(base: Arc<BlendNet>) -> Self {
        Self {
            place: Affine::IDENTITY,
            flip: [false, false],
            net: Arc::new(base.net().clone()),
            bound: base.bound().unwrap_or(f64::INFINITY),
            base,
        }
    }

    fn of(base: Arc<BlendNet>, place: &Affine, flip: [bool; 2]) -> Result<Self, SurfaceError> {
        let mut s = Self::unplaced(base);
        for (axis, f) in [ParamAxis::U, ParamAxis::V].into_iter().zip(flip) {
            if f {
                s = s.reversed(axis);
            }
        }
        if *place == Affine::IDENTITY {
            return Ok(s);
        }
        // `mapped_net` refuses a bound that is not finite, so an unproven net's is mapped
        // as 0 (for the points' rounding check) and stays infinite.
        let proven = s.bound.is_finite();
        let (net, grown) = mapped_net(&s.net, if proven { s.bound } else { 0.0 }, place)?;
        Ok(Self {
            place: *place,
            net: Arc::new(net),
            bound: if proven { grown } else { f64::INFINITY },
            ..s
        })
    }

    /// The blend's net, with its definition and certificates.
    #[must_use]
    pub fn base(&self) -> &BlendNet {
        &self.base
    }

    /// The affine map applied to the net ([`Affine::IDENTITY`] until transformed).
    #[must_use]
    pub const fn place(&self) -> &Affine {
        &self.place
    }

    /// Whether each direction `[u, v]` runs against the net's.
    #[must_use]
    pub const fn flip(&self) -> [bool; 2] {
        self.flip
    }

    /// The net the face carries, placed.
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// The bound of the net's gap from the blend's surface at the same `uv`: certified where
    /// every span is, infinite where one is unproven ([`BlendNet::undecided`]).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    pub(crate) fn eval<T: Trig>(&self, u: T, v: T) -> Point3<T> {
        let [x, y, z] = self.net.point_over([u, v], [Approach::Above; 2]);
        Point3::new(x, y, z)
    }

    pub(crate) fn jet<const D: usize>(
        &self,
        uv: Point2,
        side: [Approach; 2],
    ) -> SurfaceJet<Vec3, D> {
        self.net.jet::<D>([uv.x, uv.y], side).map_or_else(
            |_| SurfaceJet::from_fn(|_, _| Vec3::splat(f64::NAN)),
            |j| j.map(|[x, y, z]| Vec3::new(x, y, z)),
        )
    }

    pub(crate) fn domain(&self) -> UvDomain {
        let d = self.net.domain();
        UvDomain::new(
            ParamDomain::Bounded(d.x_interval()),
            ParamDomain::Bounded(d.y_interval()),
        )
    }

    /// The same face run the other way along `axis`: the net reversed exactly, the bound
    /// kept.
    pub(crate) fn reversed(&self, axis: ParamAxis) -> Self {
        let mut flip = self.flip;
        match axis {
            ParamAxis::U => flip[0] = !flip[0],
            ParamAxis::V => flip[1] = !flip[1],
        }
        Self {
            flip,
            net: Arc::new(self.net.reversed(axis)),
            ..self.clone()
        }
    }

    /// The image under `a`, on the same uv: the blend's net mapped by `a` after the
    /// placement, the bound grown ([`super::InVolume`]'s rule). An infinite bound stays
    /// infinite.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::Nurbs`] where a mapped point
    /// overflows; [`SurfaceError::Procedural`] with [`ProceduralError::NotFinite`] where a
    /// certified bound grows past finite.
    pub(crate) fn transformed(&self, a: &Affine) -> Result<Self, SurfaceError> {
        Self::of(Arc::clone(&self.base), &(*a * self.place), self.flip)
    }

    /// The face over a domain covering `to`: along `u` (the spine) the net edited to the
    /// wider run, only the spans it adds certified; along `v` (the section, whole already)
    /// refused. `None` where `to` lies in the domain.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NotExtendable`] past `v`'s ends; [`SurfaceError::Procedural`] with
    /// [`ProceduralError::BlendNet`] where the edit has no station or section at a new end;
    /// those of [`BlendSurface::placed`].
    pub(crate) fn extended(&self, to: Extent2d) -> Result<Option<Self>, SurfaceError> {
        let d = self.net.domain();
        let (have, want) = (d.x_interval(), to.x_interval());
        let (hv, wv) = (d.y_interval(), to.y_interval());
        if wv.min() < hv.min() || wv.max() > hv.max() {
            return Err(SurfaceError::NotExtendable {
                axis: ParamAxis::V,
                kind: "blend section",
            });
        }
        if have.min() <= want.min() && want.max() <= have.max() {
            return Ok(None);
        }
        let wide = have.union(want);
        // The surface's u is the spine's t, negated where flipped.
        let along = if self.flip[0] {
            Extent1d::new(-wide.max(), -wide.min())
        } else {
            Some(wide)
        }
        .ok_or(SurfaceError::Procedural(ProceduralError::NotFinite))?;
        let base = self
            .base
            .edited(along, &mut Budget::unlimited(), &Stop::new())
            .map_err(|e| SurfaceError::Procedural(ProceduralError::BlendNet(e)))?;
        Self::placed(base, &self.place, self.flip).map(Some)
    }
}
