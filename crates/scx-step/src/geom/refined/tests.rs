// Written for solidcorex. Apache-2.0.
//! Synthetic AP242 E2–E4 controls for #939. The strip's area alone cannot detect
//! a lost denominator. Compare parameters first, then test the resulting solid.

use super::*;
use crate::{
    ReadOptions, import,
    write::{Body, WriteOptions, write_bodies},
};
use scx_bodyq::{PointClass, classify_point};
use scx_brep::{
    Brep, Document, RegionId,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_p21::{parse, protocol::Ap242Edition, units::Units};

const HATS: &str = "
#901=LOCAL_B_SPLINE('',1,(1,2),(2,1));
#902=LOCAL_B_SPLINE('',1,(1,2,3),(1,1,1));
#903=LOCAL_B_SPLINE('',1,(2,3),(1,2));
#904=LOCAL_B_SPLINE('',1,(1,3),(2,1));
#905=LOCAL_B_SPLINE('',1,(1,3),(1,2));";

// Only the bottom row has the middle u hat: the line ends at v = 1/2.
// Its homogeneous centre is the mean of (0,0,0,1) and (20,0,0,2).
fn patch(scale: f64, z: f64) -> String {
    let (kind, centre, weights) = if scale == 0.0 {
        ("", 5.0, String::new())
    } else {
        let (s, m, t) = (scale, 1.5 * scale, 2.0 * scale);
        (
            "RATIONAL_",
            20.0 / 3.0,
            format!(",({s:.1},{m:.1},{t:.1},{s:.1},{t:.1},{s:.1},{t:.1})"),
        )
    };
    format!(
        "{HATS}
#910=CARTESIAN_POINT('',(0.,0.,{z:.1}));
#911=CARTESIAN_POINT('',({centre:.17},0.,{z:.1}));
#912=CARTESIAN_POINT('',(10.,0.,{z:.1}));
#913=CARTESIAN_POINT('',(0.,4.,{z:.1}));
#914=CARTESIAN_POINT('',(10.,4.,{z:.1}));
#915=CARTESIAN_POINT('',(0.,8.,{z:.1}));
#916=CARTESIAN_POINT('',(10.,8.,{z:.1}));
#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',
(#901,#902,#903,#904,#905,#904,#905),(#901,#901,#901,#902,#902,#903,#903),
(0.,0.5,1.),(0.,0.5,1.),(#910,#911,#912,#913,#914,#915,#916),
(1.,1.,1.,1.,1.,1.,1.),.INDEPENDENT.,.LR_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)){weights});"
    )
}

fn file(data: &str, edition: u8) -> Exchange {
    parse(&format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION(('test'),'2;1');
FILE_NAME('test','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {edition} 1 4 }}'));
ENDSEC;DATA;{data}
ENDSEC;END-ISO-10303-21;"
    ))
    .unwrap()
    .exchange
}

fn read(ex: &Exchange, tol: f64) -> std::result::Result<NurbsSurface<3>, BuildError> {
    let mut reader = Reader::new(ex, Units::default());
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(tol)).unwrap(),
        budget: &mut Budget::unlimited(),
        stop: &Stop::new(),
    };
    let (s, loss) = on_face(ex, &mut reader, 42, 920, &mut rec)?;
    assert!(matches!(loss, Some(Note::LocalRefinementLost {
            face: 42, surface: 920, grid: [3, 3], moved
        }) if moved <= tol));
    let Surface::BSpline(b) = &*s else {
        panic!("expected a net before recognition")
    };
    Ok(super::super::nurbs(b).unwrap())
}

fn at(n: &NurbsSurface<3>, u: f64, v: f64) -> P3 {
    n.point([u, v], [Approach::Above; 2]).unwrap()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-12, "{a} vs {b}");
}

#[test]
fn same_parameters_as_an_ordinary_rational_surface_before_recognition() {
    let plain = "#930=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#910,#915),(#912,#916)),
.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)
GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(2.,2.)))
REPRESENTATION_ITEM('') SURFACE());";
    for edition in [3, 4, 7] {
        for scale in [1.0, 3.0] {
            let ex = file(&format!("{}{plain}", patch(scale, 0.0)), edition);
            let expanded = read(&ex, 1e-7).unwrap();
            let ordinary = Reader::new(&ex, Units::default()).surface(930).unwrap();
            let Surface::BSpline(b) = &*ordinary else {
                panic!()
            };
            let reference = super::super::nurbs(b).unwrap();
            for u in [0.0, 0.125, 1.0 / 3.0, 0.5, 0.75, 1.0] {
                for v in [0.0, 0.25, 0.5, 0.875, 1.0] {
                    let p = at(&expanded, u, v);
                    for (a, b) in p.into_iter().zip(at(&reference, u, v)) {
                        close(a, b);
                    }
                    close(p[0], 20.0 * u / (1.0 + u));
                    close(p[1], 8.0 * v);
                    close(p[2], 0.0);
                }
            }
        }
    }
}

#[test]
fn an_affine_patch_and_the_surviving_terms_of_a_truncated_corner() {
    let affine = read(&file(&patch(0.0, 0.0), 3), 0.0).unwrap();
    // Truncate (1-u)(1-v) by removing its lower-left fine hat. Keep
    // both half terms and the quarter term. Lift only the new fine point.
    let data = format!(
        "{HATS}
#910=CARTESIAN_POINT('',(0.,0.,2.));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#912=CARTESIAN_POINT('',(10.,0.,0.));
#913=CARTESIAN_POINT('',(0.,8.,0.));
#914=CARTESIAN_POINT('',(10.,8.,0.));
#920=LOCALLY_REFINED_SPLINE_SURFACE('',(#901,#901,#902,#902,#905,#904,#905),
(#901,#902,#901,#902,#904,#905,#905),(0.,0.5,1.),(0.,0.5,1.),
(#910,#911,#911,#911,#912,#913,#914),(1.,0.5,0.5,0.25,1.,1.,1.),
.NOT_TESTED.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)));"
    );
    let truncated = read(&file(&data, 7), 0.0).unwrap();
    for u in [0.0, 0.25, 0.5, 0.75, 1.0] {
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let [x, y, z] = at(&affine, u, v);
            close(x, 10.0 * u);
            close(y, 8.0 * v);
            close(z, 0.0);
            let p = at(&truncated, u, v);
            close(p[0], x);
            close(p[1], y);
            close(
                p[2],
                2.0 * (1.0 - 2.0 * u).max(0.0) * (1.0 - 2.0 * v).max(0.0),
            );
        }
    }
    close(at(&affine, 1.0, 0.0)[0] * at(&affine, 0.0, 1.0)[1], 80.0);
}

#[test]
fn malformed_support_weights_partition_rounding_and_grid_limits() {
    let p = patch(1.0, 0.0);
    for (bad, cause) in [
        (p.replace("(1,2,3)", "(1,2,4)"), Fault::Support),
        (p.replace("(1,2),(2,1)", "(1,2),(2,2)"), Fault::Support),
        (p.replace("1.0,1.5,2.0", "1.0,0.0,2.0"), Fault::Weight),
        (
            p.replace("(1.,1.,1.,1.,1.,1.,1.)", "(1.,1.,1.,0.5,1.,1.,1.)"),
            Fault::Scaling,
        ),
        (
            p.replace(".LR_B_SPLINE.", ".STANDARD_T_SPLINE."),
            Fault::Unsupported,
        ),
        (
            p.replace("((0.,1.),(0.,1.))", "((0.,2.),(0.,1.))"),
            Fault::Support,
        ),
    ] {
        assert!(
            matches!(read(&file(&bad, 3), 1e-7), Err(BuildError::LocalSpline {
                face: 42, surface: 920, entity_name: RATIONAL, cause: c, ..
            }) if c == cause),
            "{bad}"
        );
    }
    assert!(matches!(
        read(&file(&p, 3), 0.0),
        Err(BuildError::LocalSpline {
            cause: Fault::Rounding,
            ..
        })
    ));
    assert_eq!(work([64, 64], 16), Ok(65_536));
    assert_eq!(work([64, 65], 4), Err(Fault::Size));
    assert_eq!(work([64, 64], 17), Err(Fault::Size));
    assert_eq!(work([usize::MAX, 2], 4), Err(Fault::Size));
    assert_eq!(work([2, 2], usize::MAX), Err(Fault::Size));
}

#[test]
fn size_work_and_stop_are_checked_before_expansion() {
    // The oversized input also has invalid knots. Refuse its size before
    // building either axis, even if a zero-length axis conceals the product.
    let p = patch(1.0, 0.0);
    let many = format!("({}1.)", "0.,".repeat(64));
    let large = file(&p.replace("(0.,0.5,1.)", &many), 3);
    assert!(matches!(
        read(&large, 1e-7),
        Err(BuildError::LocalSpline {
            cause: Fault::Size,
            ..
        })
    ));
    assert_eq!(work([usize::MAX, 0], 4), Err(Fault::Support));
    let ex = file(&p, 3);
    let mut reader = Reader::new(&ex, Units::default());
    let stop = Stop::new();
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        budget: &mut Budget::new(62),
        stop: &stop,
    };
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Exhausted(_))
    ));
    assert_eq!(rec.budget.used(), 63);
    stop.set();
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Cancelled)
    ));
    assert_eq!(rec.budget.used(), 63);
}

#[test]
fn free_and_wrapped_local_surfaces_are_not_silently_consumed() {
    let patch = patch(1.0, 0.0);
    let ex = file(&patch, 3);
    let warnings = crate::unused::warnings(&ex, &crate::unused::Taken::default());
    assert!(matches!(&warnings[..], [crate::ImportWarning::Unused {
            what, count: 1, first: 920
        }] if what == "surfaces"));
    let wrapped = patch.replace("#920=", "#921=");
    let ex = file(&format!("{wrapped}#920=OFFSET_SURFACE('',#921,1.,.F.);"), 3);
    assert!(matches!(read(&ex, 1e-7), Err(BuildError::LocalSpline {
        face: 42, surface: 921, entity_name: RATIONAL, form, cause: Fault::Unsupported
    }) if form == "LR_B_SPLINE"));
}

fn probes(body: &Brep, weighted: bool) {
    for (x, expected) in [(6.0, weighted), (4.0, !weighted)] {
        let p = Point3::new(x, 4.0, 1.0);
        let class = classify_point(body, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            matches!(class, PointClass::In(id) if (id != RegionId::OUTSIDE) == expected),
            "{p:?}: {class:?}"
        );
    }
    let volume = scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    close(volume.value, 40.0);
}

// Derive the actual trim from the converted parameters, not the expected x values.
// Use the writer for the topology and replace the top plane with our synthetic patch.
#[test]
fn the_two_strips_have_equal_volume_but_opposite_probes_even_after_exchange() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().in_edition(Ap242Edition::Second);
    for scale in [0.0, 1.0, 3.0] {
        let weighted = scale != 0.0;
        let n = read(&file(&patch(scale, 0.0), 3), 1e-7).unwrap();
        let a = at(&n, 1.0 / 3.0, 0.0)[0];
        let b = at(&n, 0.5, 1.0)[0];
        close(a, if weighted { 5.0 } else { 10.0 / 3.0 });
        close(b, if weighted { 20.0 / 3.0 } else { 5.0 });
        close((b - a) * 8.0, 40.0 / 3.0);
        if weighted {
            close((a + b) / 2.0, 35.0 / 6.0);
        }
        let frame = Frame::new(Point3::new(a, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let solid =
            scx_make::block(&frame, [b - a, 8.0, 3.0].map(Length::from_mm), &mut cx).unwrap();
        let other = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx).unwrap();
        let bodies = [
            Body::new("strip", &solid.body),
            Body::new("neighbour", &other.body),
        ];
        let w = write_bodies("test", &bodies, &opts, &mut cx).unwrap();
        let face = w.faces[0][0]
            .iter()
            .find(|(id, _)| *id == solid.faces.top)
            .unwrap()
            .1;
        let text = w.into_parts().0.text;
        let original = parse(&text).unwrap().exchange;
        let top = original.get(face).unwrap().params()[2].as_ref_id().unwrap();
        assert!(original.get(top).unwrap().has("PLANE"));
        let line = text
            .lines()
            .find(|l| l.trim_start().starts_with(&format!("#{top}=")))
            .unwrap();
        let local = patch(scale, 3.0).replace("#920=", &format!("#{top}="));
        let input = text.replace(line, &local);
        let exchange = parse(&input).unwrap().exchange;
        let got = import(&exchange, &ReadOptions::default(), &mut cx).unwrap();
        let e1 = input.replace("10303 442 3 1 4", "10303 442 1 1 4");
        let first = crate::read(&parse(&e1).unwrap().exchange, &ReadOptions::default()).unwrap();
        assert!(
            first
                .report
                .warnings
                .contains(&crate::ImportWarning::LocalSplineInFirstEdition { face, surface: top })
        );
        assert!(!got.read.report.warnings.iter().any(|w| matches!(
            w,
            crate::ImportWarning::LocalSplineInFirstEdition { .. }
                | crate::ImportWarning::Unused { .. }
        )));
        assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
        assert_eq!(got.built.len(), 2);
        let strip = got
            .built
            .iter()
            .find(|s| {
                s.notes.iter().any(|note| {
                    matches!(note, Note::LocalRefinementLost {
                        face: f, surface, grid: [3, 3], ..
                    } if *f == face && *surface == top)
                })
            })
            .unwrap();
        assert!(
            strip
                .notes
                .iter()
                .any(|note| matches!(note, Note::Recognized { face: f, .. } if *f == face))
        );
        probes(&strip.body, weighted);
        let exported =
            write_bodies("result", &[Body::new("strip", &strip.body)], &opts, &mut cx).unwrap();
        let again = parse(&exported.into_parts().0.text).unwrap().exchange;
        let reread = import(&again, &ReadOptions::default(), &mut cx).unwrap();
        assert!(reread.unbuilt.is_empty());
        assert_eq!(reread.built.len(), 1);
        probes(&reread.built[0].body, weighted);

        let bad = input.replace(".LR_B_SPLINE.", ".STANDARD_T_SPLINE.");
        let refused = import(
            &parse(&bad).unwrap().exchange,
            &ReadOptions::default(),
            &mut cx,
        )
        .unwrap();
        assert_eq!(refused.built.len(), 1);
        assert_eq!(refused.unbuilt.len(), 1);
        let why = &refused.unbuilt[0].why;
        assert!(
            matches!(why, BuildError::LocalSpline {
                face: f, surface, form, cause: Fault::Unsupported, ..
            } if *f == face && *surface == top && form == "STANDARD_T_SPLINE"),
            "{why}"
        );
        let msg = why.to_string();
        assert!(msg.contains(&format!("face #{face}")) && msg.contains("STANDARD_T_SPLINE"));
        assert!(msg.contains(if weighted { RATIONAL } else { LOCAL }));
        if scale == 1.0 {
            let options = ReadOptions {
                surfaces_of_refused: true,
                ..ReadOptions::default()
            };
            let partial = import(&parse(&bad).unwrap().exchange, &options, &mut cx).unwrap();
            let sheet = partial.built.iter().find(|b| b.surfaces.is_some()).unwrap();
            assert_eq!(sheet.body.faces().len(), 5);
            let dropped = &sheet.surfaces.as_ref().unwrap().left_out;
            assert_eq!(dropped.len(), 1);
            assert_eq!(dropped[0].entity, face);
            assert_eq!(&dropped[0].why, why);
        }
    }
}
