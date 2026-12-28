// Written for solidcorex. Apache-2.0.
//! Plain scans stay in local millimetres. Only the product tree places them.

use scx_p21::protocol::{
    Ap242Edition::{First, Fourth, Second, Third},
    Protocol, of_exchange,
};
use scx_step::tessellated::{Counted, MeshKind, TessellatedError};
use scx_step::write::{Element, FileNames, Need, Scan, ScanCause, plan, plan_files, write_files};

use super::*;

fn points() -> Vec<Point3> {
    vec![
        Point3::ORIGIN,
        Point3::new(3., 0., 0.),
        Point3::new(0., 4., 0.),
    ]
}

fn assembly<'a>(body: &'a Brep, placements: &[Frame]) -> [Part<'a>; 3] {
    let mut children = vec![Child::new(2, at([0.; 3]))];
    children.extend(placements.iter().map(|&p| Child::new(1, p)));
    [
        Part {
            name: "Pair",
            children,
            ..Part::default()
        },
        Part {
            name: "Scan",
            ..Part::default()
        },
        Part {
            name: "Design",
            bodies: vec![Body::new("Box", body)],
            ..Part::default()
        },
    ]
}

fn only_box(imp: &Import) {
    assert!(imp.unbuilt.is_empty());
    assert_eq!(imp.built.len(), 1);
    assert_eq!(imp.built[0].name, "Box");
    close(measure(&imp.built[0].body).0, 30., 1e-9);
}

#[test]
fn two_placements_share_one_local_dataset_beside_the_solid() {
    let body = block([0.; 3], [2., 3., 5.]);
    let opts = WriteOptions::default().with_scans([Scan::new("skin", 1, points())], 3);
    let a = at([20., 0., 0.]);
    let b = at([30., 0., 0.]);
    let turned = frame([30., 0., 0.], [0., 0., 1.], [0., 1., 0.]);
    for (placements, want) in [
        ([a, a], [[23., 0., 0.], [23., 0., 0.]]),
        ([a, b], [[23., 0., 0.], [33., 0., 0.]]),
        ([b, a], [[33., 0., 0.], [23., 0., 0.]]),
        ([a, turned], [[23., 0., 0.], [30., 3., 0.]]),
    ] {
        let parts = assembly(&body, &placements);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let need = Need {
            element: Element::Scan { scan: 0 },
            first: Second,
        };
        assert_eq!(preview.edition, Second);
        assert_eq!(preview.needing, [need]);
        assert!(preview.omitted.is_empty());
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(w.needing, [need]);
        assert!(w.omitted.is_empty());
        assert_eq!(w.validation.len(), 1);
        assert!(w.meshes.is_empty() && w.mesh_validation.is_empty());
        let [(0, id)] = w.scans[..] else {
            panic!("{:?}", w.scans)
        };
        let (ex, imp) = read_back(&w.into_parts().0.text);
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(Second)));
        only_box(&imp);
        let [cloud] = &imp.meshes[..] else {
            panic!("{:?}", imp.meshes)
        };
        assert_eq!(cloud.entity, id);
        assert_eq!(cloud.kind, MeshKind::PointCloud);
        assert_eq!(cloud.name, "skin");
        let m = cloud.mesh.as_ref().unwrap();
        assert_eq!(m.positions, points());
        assert!(m.triangles.is_empty() && m.faces.is_empty());
        let world: Vec<_> = imp
            .read
            .products
            .placements_of_mesh(id)
            .map(|p| p.world.placed().unwrap().apply(m.positions[1]).to_array())
            .collect();
        assert_eq!(world, want);

        // AP242 restricts the representation to scanned data items and a unit context.
        let rep = ex.get(cloud.representation).unwrap();
        let args = rep.record("SCAN_DATA_SHAPE_REPRESENTATION").unwrap();
        assert_eq!(args[1].as_list().unwrap(), [Param::Ref(id)]);
        assert!(
            ex.get(args[2].as_ref_id().unwrap())
                .unwrap()
                .has("GLOBAL_UNIT_ASSIGNED_CONTEXT")
        );
        let item = ex.get(id).unwrap().record("POINT_CLOUD_DATASET").unwrap();
        let rows: Vec<_> = points()
            .iter()
            .map(|p| Param::List(p.to_array().map(Param::Real).to_vec()))
            .collect();
        assert_eq!(item, [Param::Str("skin".into()), Param::List(rows)]);
    }
}

#[test]
fn point_groups_keep_their_order_and_share_one_limit() {
    let parts = [Part::default()];
    let mut reversed = points();
    reversed.reverse();
    let scans = [
        Scan::new("one", 0, points()),
        Scan::new("two", 0, reversed.clone()),
    ];
    let mut opts = WriteOptions::default().with_scans(scans, 5);
    for err in [
        run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(),
    ] {
        assert!(matches!(
            err,
            WriteError::Scan {
                scan: 1,
                cause: ScanCause::TooMany { count: 3, left: 2 }
            }
        ));
    }
    opts.max_scan_points = 6;
    assert!(matches!(
        run(|cx| write(&parts, 0, &opts.clone().in_edition(First), cx)),
        Err(WriteError::Scan {
            scan: 0,
            cause: ScanCause::Edition { first: Second }
        })
    ));
    for edition in [Second, Third, Fourth] {
        let options = opts.clone().in_edition(edition);
        let w = run(|cx| write(&parts, 0, &options, cx)).unwrap();
        assert!(w.validation.is_empty());
        let (ex, imp) = read_back(&w.into_parts().0.text);
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
        assert!(imp.built.is_empty() && imp.read.bodies.is_empty());
        assert_eq!(imp.read.products.meshes.len(), 2);
        let [one, two] = &imp.meshes[..] else {
            panic!("{:?}", imp.meshes)
        };
        assert_eq!(one.mesh.as_ref().unwrap().positions, points());
        assert_eq!(two.mesh.as_ref().unwrap().positions, reversed);
        assert_ne!(one.entity, two.entity);
        assert_eq!(one.representation, two.representation);
        let limit = ReadOptions::default().limiting_scan_points(5);
        let cut = run(|cx| import(&ex, &limit, cx)).unwrap();
        assert!(cut.meshes[0].mesh.is_ok());
        assert!(matches!(cut.meshes[1].mesh, Err(TessellatedError::TooMany {
            entity, what: Counted::Points, count: 3, left: 2
        }) if entity == two.entity));
    }
}

#[test]
fn edition_one_reports_the_scan_but_keeps_the_solid_or_refuses_both() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([30., 0., 0.])]);
    let opts = WriteOptions::default()
        .with_scans([Scan::new("skin", 1, points())], 3)
        .in_edition(First);
    let cause = ScanCause::Edition { first: Second };
    let omitted = [(1, Omitted::Scan { scan: 0, cause })];
    let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(preview.edition, First);
    assert_eq!(preview.omitted, omitted);
    assert!(preview.needing.is_empty());
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert_eq!(w.omitted, omitted);
    assert!(w.needing.is_empty() && w.scans.is_empty());
    let (ex, imp) = read_back(&w.into_parts().0.text);
    assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(First)));
    assert!(
        !ex.instances()
            .any(|(_, e)| e.has("POINT_CLOUD_DATASET") || e.has("SCAN_DATA_SHAPE_REPRESENTATION"))
    );
    assert!(imp.meshes.is_empty());
    only_box(&imp);

    let strict = opts.refusing_unwritable();
    for err in [
        run(|cx| plan(&parts, 0, &strict, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &strict, cx)).unwrap_err(),
    ] {
        assert!(matches!(err, WriteError::Scan { scan: 0, cause: c } if c == cause));
    }
}

#[test]
fn a_fault_identifies_the_dataset_even_where_the_edition_cannot_hold_it() {
    for (part, samples, want) in [
        (1, points(), ScanCause::NotAPart),
        (0, vec![], ScanCause::Empty),
        (
            0,
            vec![Point3::ORIGIN, Point3::new(0., f64::NAN, 1.)],
            ScanCause::Coordinate { point: 1 },
        ),
        (
            0,
            vec![Point3::new(-1e9, 0., 0.)],
            ScanCause::Coordinate { point: 0 },
        ),
    ] {
        let scans = [
            Scan::new("one", 0, points()),
            Scan::new("two", part, samples),
        ];
        let opts = WriteOptions::default()
            .with_scans(scans, 6)
            .in_edition(First);
        let err = run(|cx| write(&[Part::default()], 0, &opts, cx)).unwrap_err();
        assert!(matches!(err, WriteError::Scan { scan: 1, cause } if cause == want));
    }
}

#[test]
fn splitting_files_keeps_the_original_indices_and_does_not_reset_the_budget() {
    let body = block([0.; 3], [2., 3., 5.]);
    let parts = assembly(&body, &[at([20., 0., 0.])]);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let scans = [Scan::new("one", 1, points()), Scan::new("two", 2, points())];
    let mut opts = WriteOptions::default().with_scans(scans, 5);
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &opts, cx)),
        Err(WriteError::Scan {
            scan: 1,
            cause: ScanCause::TooMany { left: 2, .. }
        })
    ));
    opts.max_scan_points = 6;
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(matches!(files.structure.scans[..], [(0, _)]));
    assert!(matches!(files.parts[0].written.scans[..], [(1, _)]));
    let preview = run(|cx| plan_files(&parts, 0, &names, &opts.in_edition(First), cx)).unwrap();
    assert!(matches!(
        preview.structure.omitted[..],
        [(1, Omitted::Scan { scan: 0, .. })]
    ));
    assert!(matches!(
        preview.parts[0].plan.omitted[..],
        [(0, Omitted::Scan { scan: 1, .. })]
    ));
}

/// Scans alone are a file, split or not, as [`write`] has it: the structure file holds them.
#[test]
fn scans_alone_are_a_file_also_with_a_file_for_each_part() {
    let parts = [
        Part {
            name: "Survey",
            children: vec![
                Child::new(1, at([20., 0., 0.])),
                Child::new(1, at([30., 0., 0.])),
            ],
            ..Part::default()
        },
        Part {
            name: "Scan",
            ..Part::default()
        },
        Part::default(),
    ];
    let names = FileNames::of_parts("survey.stp", &parts);
    let scan = |part| WriteOptions::default().with_scans([Scan::new("skin", part, points())], 3);
    let files = run(|cx| write_files(&parts, 0, &names, &scan(1), cx)).unwrap();
    assert!(files.parts.is_empty());
    let (_, imp) = read_back(&files.structure.into_parts().0.text);
    assert!(imp.built.is_empty() && imp.unbuilt.is_empty());
    let [cloud] = &imp.meshes[..] else {
        panic!("{:?}", imp.meshes)
    };
    assert_eq!(cloud.mesh.as_ref().unwrap().positions, points());
    let places = imp.read.products.placements_of_mesh(cloud.entity);
    assert_eq!(places.count(), 2);
    // The third part is in no place, and there is no fourth.
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &scan(2), cx)),
        Err(WriteError::Nothing)
    ));
    assert!(matches!(
        run(|cx| write_files(&parts, 0, &names, &scan(3), cx)),
        Err(WriteError::Scan {
            scan: 0,
            cause: ScanCause::NotAPart
        })
    ));
}

/// Edition 1 keeps what else there is: a wire, or a plane, is geometry too.
#[test]
fn edition_one_keeps_free_geometry_beside_a_scan_it_cannot_hold() {
    let line = scx_curve::Curve::Line(
        scx_curve::Line::through(Point3::ORIGIN, Point3::new(3., 4., 0.)).unwrap(),
    );
    let plane = scx_step::write::Construction::Plane {
        name: "level",
        frame: at([0., 0., 1.]),
    };
    let wire = scx_step::write::CurveSet {
        name: "path",
        curves: vec![scx_step::write::CurveUse {
            name: "",
            curve: &line,
            range: scx_num::extent1d::Extent1d::new(0., 1.).unwrap(),
            reversed: false,
        }],
    };
    let opts = WriteOptions::default()
        .with_scans([Scan::new("skin", 0, points())], 3)
        .in_edition(First);
    for (construction, curves) in [(vec![plane], vec![]), (vec![], vec![wire])] {
        let part = Part {
            construction,
            curves,
            ..Part::default()
        };
        let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
        assert!(matches!(
            w.omitted[..],
            [(0, Omitted::Scan { scan: 0, .. })]
        ));
        let (_, imp) = read_back(&w.into_parts().0.text);
        assert!(imp.meshes.is_empty());
        assert_eq!(imp.curves.len() + imp.read.products.construction.len(), 1);
    }
}

#[test]
fn a_stop_ends_the_scans() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = WriteOptions::default().with_scans([Scan::new("skin", 0, points())], 3);
    let parts = [Part::default()];
    let names = FileNames::of_parts("scans.stp", &parts);
    // Heard before the samples are looked at too, and before a scan that is of no part.
    let bad = Scan::new("bad", 0, vec![Point3::new(f64::NAN, 0., 0.)]);
    let faulty = WriteOptions::default().with_scans([bad, Scan::new("skin", 9, points())], 4);
    for opts in [opts, faulty] {
        for err in [
            write(&parts, 0, &opts, &mut cx).unwrap_err(),
            plan(&parts, 0, &opts, &mut cx).unwrap_err(),
            write_files(&parts, 0, &names, &opts, &mut cx).unwrap_err(),
            plan_files(&parts, 0, &names, &opts, &mut cx).unwrap_err(),
        ] {
            assert!(matches!(err, WriteError::Cancelled), "{err:?}");
        }
    }
}
