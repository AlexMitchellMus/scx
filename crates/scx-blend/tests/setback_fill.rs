// Written for solidcorex. Apache-2.0.
//! The Setback's G1 fill against truth (row `BL14b`'s): on the block corner at `(10, 10, 10)`
//! with rounds of one radius and of radii 1, 2 and 3, the fill of the hole is proved G1 to
//! every round's cylinder and every face's plane along each side of the hole and between
//! its own faces, each proof at least the angle sampled against the closed-form normals;
//! the hole's curves are on the fill; a repeat gives the same fill. The scale search takes
//! the fill's G1 as its predicate unchanged and does not claim it least.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, Corner, FillError, HoleError, ScaleClaim, ScaleFound,
    ScaleGrid, ScaleProof, ScaleWhy, SectionForm, SetBack, SetbackFill, Size, g1_scale, plan,
    scaled_options, setback_fill,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::{G1_ANGLE, Tangency};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> scx_blend::Plan {
    let doc = Document::default();
    plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn corner_of(plan: &scx_blend::Plan, n: usize) -> &Corner {
    plan.corners()
        .iter()
        .find(|c| c.blended().len() == n)
        .unwrap()
}

/// The fill at the block corner with radii `r` along x, y and z, under `opts`.
fn fill(r: [f64; 3], opts: &BlendOptions) -> (Brep, Result<SetbackFill, FillError>) {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x], r[0]), ask(vec![y], r[1]), ask(vec![z], r[2])];
    let plan = planned(&body, &asks);
    let made = setback_fill(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 3),
        opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (body, made)
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn side(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

fn point_normal(s: &NurbsSurface<3>, u: f64, v: f64) -> (Point3, Vec3) {
    let j = s.jet::<1>([u, v], [side(u), side(v)]).unwrap();
    let n = Vec3::from_array(j.get(1, 0).unwrap()).cross(Vec3::from_array(j.get(0, 1).unwrap()));
    (Point3::from_array(j.get(0, 0).unwrap()), n)
}

/// Side `k`'s neighbour's outward normal at `q` in closed form: the radial from the
/// section's ball centre square to the edge for a section, the face's normal for a spring.
fn closed_form(body: &Brep, f: &SetbackFill, k: usize, q: Point3) -> Vec3 {
    if k.is_multiple_of(2) {
        let s = &f.hole.sections[k / 2];
        match (s.form, &s.curve) {
            (SectionForm::Arc { centre, .. }, Curve::Circle(c)) => {
                let a = c.frame().z().as_vec();
                let y = q - centre;
                y - a * y.dot(a)
            }
            (SectionForm::Chord { normal, .. }, Curve::Line(_)) => normal,
            other => panic!("not a section: {other:?}"),
        }
    } else {
        let face = f.hole.springs[k / 2].faces[0];
        match body.face(face).unwrap().surface() {
            Surface::Plane(p) => Vec3::from(p.normal(Point2::new(0.0, 0.0))),
            other => panic!("not a plane: {other:?}"),
        }
    }
}

/// Every side of `f` proved G1, at least the sampled angle; every inner side proved; the
/// hole's curves on the fill.
#[track_caller]
fn proved_g1(body: &Brep, f: &SetbackFill, what: &str) {
    assert!(f.is_g1(), "{what}");
    let faces = &f.faces.fill.faces;
    let n = faces.len();
    assert_eq!(n, 2 * f.hole.sections.len());
    for (k, o) in f.faces.outer.iter().enumerate() {
        let (before, this) = (
            nurbs_of(&f.sheet, faces[(k + n - 1) % n]),
            nurbs_of(&f.sheet, faces[k]),
        );
        let mut seen: f64 = 0.0;
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            for (q, ours) in [point_normal(&before, 1.0, t), point_normal(&this, t, 0.0)] {
                let mut want = closed_form(body, f, k, q);
                if o.flipped {
                    want = -want;
                }
                seen = seen.max(scx_num::fmath::atan2(
                    ours.cross(want).length(),
                    ours.dot(want),
                ));
            }
        }
        match o.tangency {
            Tangency::Within { angle } => {
                assert!(
                    angle >= seen && angle <= G1_ANGLE,
                    "{what} side {k}: {angle} {seen}"
                );
            }
            Tangency::Unproven { sampled } => panic!("{what} side {k}: unproven {sampled}"),
        }
        eprintln!("{what} side {k}: sampled {seen:.3e}, {:?}", o.tangency);
    }
    assert!(
        f.faces
            .outer
            .iter()
            .all(|o| o.flipped == f.faces.outer[0].flipped)
    );
    for j in &f.faces.fill.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{what}: {:?}",
            j.tangency
        );
    }
    for b in &f.faces.fill.sides {
        match b {
            SpanBound::Bounded(l) => assert!(l.mm() < 1e-9, "{what}: {b:?}"),
            SpanBound::Unbounded => panic!("{what}: unbounded"),
        }
    }
    assert!(f.section_join(f.hole.sections.len()).is_none());
    assert_eq!(f.spring_join(0), f.faces.outer.get(1));
}

#[test]
fn the_fill_of_equal_rounds_is_proved_g1_at_every_side() {
    let (body, f) = fill([2.0; 3], &BlendOptions::default());
    let f = f.unwrap();
    assert_eq!(f.sheet.faces().count(), 6);
    proved_g1(&body, &f, "equal");
}

#[test]
fn the_fill_of_unequal_rounds_is_proved_g1_and_repeats() {
    let (body, f) = fill([1.0, 2.0, 3.0], &BlendOptions::default());
    let f = f.unwrap();
    proved_g1(&body, &f, "unequal");
    let (_, again) = fill([1.0, 2.0, 3.0], &BlendOptions::default());
    let again = again.unwrap();
    assert_eq!(f.faces.outer, again.faces.outer);
    for (a, b) in f.faces.fill.faces.iter().zip(&again.faces.fill.faces) {
        assert_eq!(nurbs_of(&f.sheet, *a), nurbs_of(&again.sheet, *b));
    }
}

/// The scale search with the fill's G1 as its predicate: at the default setbacks it holds
/// at the grid's first scale (proved least by being first); with x's setback at its least
/// the hole is pinched at scale 1, and the least G1 scale found is not claimed least, the
/// fill there G1 and the one a thousandth below not.
#[test]
fn the_g1_scale_search_takes_the_fill_unchanged() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let plan = planned(&body, &asks);
    let corner = corner_of(&plan, 3);
    let search = |opts: &BlendOptions| {
        g1_scale(
            &body,
            &plan,
            &asks,
            corner,
            opts,
            ScaleGrid::THOUSANDTHS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let first = search(&BlendOptions::default());
    assert_eq!(
        first.found,
        ScaleFound::At {
            index: 1000,
            scale: 1.0,
            claim: ScaleClaim::Proved(ScaleProof::GridStart),
        }
    );
    let pinched = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(3.0),
        }],
        ..BlendOptions::default()
    };
    let found = search(&pinched);
    eprintln!("g1 scale from the least: {found:?}");
    let g1_at = |k: f64| {
        let at = scaled_options(&body, &plan, &asks, corner, &pinched, k).unwrap();
        match setback_fill(
            &body,
            &plan,
            &asks,
            corner,
            &at,
            &mut Budget::unlimited(),
            &Stop::new(),
        ) {
            Ok(f) => f.is_g1(),
            Err(FillError::Hole(HoleError::Pinched { .. })) => false,
            Err(e) => panic!("{e:?}"),
        }
    };
    match found.found {
        ScaleFound::At {
            index,
            scale,
            claim,
        } => {
            assert_eq!(claim, ScaleClaim::Unproven(ScaleWhy::NotMonotone));
            assert!(index > 1000);
            assert!(g1_at(scale));
            assert!(!g1_at(ScaleGrid::THOUSANDTHS.scale(index - 1)));
        }
        ScaleFound::Nowhere { claim } => {
            assert_eq!(claim, ScaleClaim::Unproven(ScaleWhy::NotMonotone));
        }
    }
}

/// Row `BL14g`'s chord: a chamfer (distances 1 on the top face, 2 on `y = 10`) along x
/// meeting rounds of radius 1. The chord's side has the chamfer's plane across it, the
/// neighbouring springs their faces' planes; where they meet, at the chord's ends, the two
/// planes cross at the chamfer's angle, so no tangent plane is tangent to both and the fill
/// is G0 there (a crease, as across a turn's sharp edge, row `BL14f`). Every side's
/// certificate bounds the angle sampled along it, the rounds' sides and the springs away
/// from the chamfer are proved G1, and the gaps are proved.
#[test]
fn the_fill_beside_a_chamfer_meets_its_chord() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let faces = |e: EdgeId| -> Vec<_> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let top = faces(x).into_iter().find(|f| faces(y).contains(f)).unwrap();
    let asks = [
        BlendAsk {
            edges: vec![x],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(1.0),
                second: mm(2.0),
                along: top,
            }),
            section: Section::Chord,
        },
        ask(vec![y], 1.0),
        ask(vec![z], 1.0),
    ];
    let plan = planned(&body, &asks);
    let f = setback_fill(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 3),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let sheet_faces = &f.faces.fill.faces;
    let n = sheet_faces.len();
    let chord = f.hole.sections.iter().position(|s| s.edge == x).unwrap();
    let SectionForm::Chord { normal } = f.hole.sections[chord].form else {
        panic!("not a chord")
    };
    // the sides touching the chord: its own, and the springs before and after it
    let touching = [2 * chord, (2 * chord + n - 1) % n, 2 * chord + 1];
    for (k, o) in f.faces.outer.iter().enumerate() {
        let (before, this) = (
            nurbs_of(&f.sheet, sheet_faces[(k + n - 1) % n]),
            nurbs_of(&f.sheet, sheet_faces[k]),
        );
        let mut seen: f64 = 0.0;
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            for (q, ours) in [point_normal(&before, 1.0, t), point_normal(&this, t, 0.0)] {
                let mut want = closed_form(&body, &f, k, q);
                if o.flipped {
                    want = -want;
                }
                seen = seen.max(scx_num::fmath::atan2(
                    ours.cross(want).length(),
                    ours.dot(want),
                ));
            }
        }
        eprintln!("chamfer side {k}: sampled {seen:.3e}, {:?}", o.tangency);
        if k != 2 * chord && touching.contains(&k) {
            // a spring at the chord's end turns at most from its face to the chamfer
            let face = closed_form(&body, &f, k, Point3::new(0.0, 0.0, 0.0));
            let crease = scx_num::fmath::atan2(face.cross(normal).length(), face.dot(normal).abs());
            assert!(seen <= crease + 1e-9, "side {k}: {seen} past {crease}");
        }
        match o.tangency {
            Tangency::Within { angle } => {
                assert!(angle >= seen, "side {k}: {angle} {seen}");
                if !touching.contains(&k) {
                    assert!(angle <= G1_ANGLE, "side {k}: {angle}");
                }
            }
            Tangency::Unproven { sampled } => {
                assert!(touching.contains(&k), "side {k}: unproven {sampled}");
                assert!(
                    sampled <= seen * (1.0 + 1e-9) + 1e-12,
                    "side {k}: {sampled} {seen}"
                );
            }
        }
    }
    assert!(!f.is_g1());
    for b in &f.faces.fill.sides {
        match b {
            SpanBound::Bounded(l) => assert!(l.mm() < 1e-9, "{b:?}"),
            SpanBound::Unbounded => panic!("unbounded"),
        }
    }
}
