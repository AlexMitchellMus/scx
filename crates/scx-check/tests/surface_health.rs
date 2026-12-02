// Written for solidcorex. Apache-2.0.
//! The health of a body's NURBS surfaces (row `PT35`): [`Finding::SurfaceFlaw`] names a
//! face whose surface the pin's `SmBSplineSurface::AssertValid` would refuse, and a body
//! whose NURBS surfaces are sound has none. The flawed surface is built so the flaw is a
//! fact of the surface, checked here from the surface itself.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Flaw, Surface};
use scx_testkit::bodies::{Kind, generate};

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The NURBS image of `f`'s plane over its uv box: bilinear, its domain the box.
fn image(f: &scx_brep::Face<'_>) -> NurbsSurface<3> {
    let b = f.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    f.surface().to_nurbs(&over).unwrap()
}

/// A block with every face its plane's NURBS image, and `flawed` applied to the first.
fn block(flawed: impl Fn(&NurbsSurface<3>) -> NurbsSurface<3>) -> (Brep, FaceId) {
    let body = finish(generate(Kind::Block, 1, 1).unwrap().draft);
    let mut first = None;
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let mut s = image(&f);
            if first.is_none() {
                first = Some(f.id());
                s = flawed(&s);
            }
            (f.id(), Surface::Nurbs(Arc::new(s)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    (finish(draft), first.unwrap())
}

fn flaws(f: &Findings) -> Vec<(FaceId, Flaw, Basis)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::SurfaceFlaw { face, flaw, basis } => Some((*face, *flaw, *basis)),
            _ => None,
        })
        .collect()
}

#[test]
fn sound_nurbs_faces_have_no_flaw() {
    let (b, _) = block(Clone::clone);
    for scope in [Scope::Import, Scope::Full] {
        let f = found(&b, scope);
        assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    }
}

#[test]
fn a_surface_that_doubles_back_past_its_face_is_flagged() {
    // the face's bilinear image over [a, b] in u, continued linearly to 2b - a with its
    // third row half way back between the first two: past u = b the sheet runs back over
    // itself, so S(u, v) = S(u', v) for two u (checked below)
    let fold = |s: &NurbsSurface<3>| {
        assert!(s.weights().is_none() && s.degree(ParamAxis::U) == 1);
        let (a, b) = s.knot_vector(ParamAxis::U).ends();
        let u = KnotVector::new(1, vec![a, a, b, 2.0 * b - a, 2.0 * b - a]).unwrap();
        let rows: Vec<Vec<[f64; 3]>> = s.points().rows().map(<[_]>::to_vec).collect();
        let back: Vec<[f64; 3]> = rows[0]
            .iter()
            .zip(&rows[1])
            .map(|(p, q)| [0, 1, 2].map(|k| p[k] + (q[k] - p[k]) * 0.5))
            .collect();
        let cols = back.len();
        let points: Vec<[f64; 3]> = rows.into_iter().flatten().chain(back).collect();
        let n = Net::new(3, cols, points).unwrap();
        let folded = NurbsSurface::new(u, s.knot_vector(ParamAxis::V).clone(), n, None).unwrap();
        // the same point at u = a + 3/4 (b - a) and at u = b + 1/2 (b - a)
        let v = s.knot_vector(ParamAxis::V).ends().0;
        let at = |t: f64| folded.point([t, v], [Approach::Above; 2]).unwrap();
        let w = b - a;
        let (p, q) = (at(a + 0.75 * w), at(b + 0.5 * w));
        assert!((0..3).all(|k| (p[k] - q[k]).abs() <= 1e-12 * (1.0 + p[k].abs())));
        folded
    };
    let (b, face) = block(fold);
    let sampled = Basis::Sampled {
        owed: Owed::SurfaceHealth,
    };
    for scope in [Scope::Import, Scope::Full] {
        // the sheet turns back on itself across the knot u = b: a crease (base test 4) as
        // well as the fold
        let got = flaws(&found(&b, scope));
        let [(f0, Flaw::Crease { axis, .. }, b0), (f1, Flaw::Folds, b1)] = &got[..] else {
            panic!("{got:?}");
        };
        assert_eq!((*f0, *axis, b0), (face, ParamAxis::U, &sampled));
        assert_eq!((*f1, b1), (face, &sampled));
    }
}
