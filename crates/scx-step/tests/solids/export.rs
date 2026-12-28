// Written for solidcorex. Apache-2.0.
//! Opting into a single primitive in place of its boundary (issue 705).

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_step::write::{
    Child, ConstructionCause, FileNames, Omitted, Part, plan, write, write_files,
};

use super::*;

fn imported(place: Place, record: &str) -> (Brep, Solid) {
    let records = format!("{}#40={record};", place.records());
    let got = read(&part(Unit::Mm, "#40", &records));
    let [built] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    (
        built.body.clone(),
        built.source_solid.as_ref().unwrap().solid,
    )
}

#[test]
fn each_placed_primitive_comes_back_as_one_solid() {
    for (record, volume) in [
        ("BLOCK('',#30,10.,20.,30.)", 6000.0),
        ("RIGHT_CIRCULAR_CYLINDER('',#31,20.,5.)", 500.0 * PI),
        (
            "RIGHT_CIRCULAR_CONE('',#31,9.,2.,0.3217505543966422)",
            117.0 * PI,
        ),
        ("SPHERE('',6.,#32)", 288.0 * PI),
        ("TORUS('',#31,10.,2.)", 80.0 * PI * PI),
        ("RIGHT_ANGULAR_WEDGE('',#30,10.,20.,30.,4.)", 4200.0),
    ] {
        let (body, solid) = imported(TURNED, record);
        let opts = WriteOptions::default().with_primitive(0, 0, solid);
        let out = run(|cx| write_bodies("part", &[Body::new(NAME, &body)], &opts, cx)).unwrap();
        assert!(out.omitted.is_empty(), "{record}: {:?}", out.omitted);
        assert!(out.faces[0][0].is_empty());
        let file = out.into_parts().0;
        let ex = exchange(&file.text);
        let count = |kind| ex.instances().filter(|(_, e)| e.name() == kind).count();
        assert_eq!(count("CSG_SHAPE_REPRESENTATION"), 1);
        assert_eq!(count("CSG_SOLID"), 1);
        assert_eq!(count(record.split_once('(').unwrap().0), 1);
        assert_eq!(count("MANIFOLD_SOLID_BREP"), 0);
        let got = read(&file.text);
        let [b] = &got.built[..] else {
            panic!("{record}: {:?}", got.unbuilt);
        };
        assert_eq!(b.name, NAME);
        assert_eq!(b.source_solid.as_ref().unwrap().solid, solid);
        assert!(b.body.same_content(&body), "{record}");
        let m = measure(&b.body);
        near(m.volume, volume, volume, record);
        source::fits(&solid, &m, record);
    }
}

/// Keep the imported block's construction across a through hole and, separately,
/// a move that changes neither area nor volume. Neither file may keep the block.
#[test]
fn a_stale_construction_leaves_the_edited_boundary_and_its_entity_numbers_alone() {
    let (body, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let at = Frame::new(Point3::new(5., 10., -1.), Vec3::Z, Vec3::X).unwrap();
    let tool = run(|cx| scx_make::cylinder(&at, Length::from_mm(2.), Length::from_mm(32.), cx))
        .unwrap()
        .body;
    let drilled = run(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&Affine::translation(Vec3::new(50., 0., 0.)), &doc)
        .unwrap();
    let moved = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    for (edited, volume, x) in [(&drilled, 6000. - 120. * PI, 5.), (&moved, 6000., 55.)] {
        let parts = [Part {
            bodies: vec![Body::new(NAME, edited)],
            ..Part::default()
        }];
        let plain = WriteOptions::default();
        let ordinary = run(|cx| write(&parts, 0, &plain, cx)).unwrap();
        let opts = plain.with_primitive(0, 0, solid);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.omitted, out.omitted);
        assert_eq!(
            out.omitted,
            [(
                0,
                Omitted::Construction {
                    body: 0,
                    cause: ConstructionCause::Mismatch
                }
            )]
        );
        let text = out.into_parts().0.text;
        assert_eq!(text, ordinary.into_parts().0.text);
        assert!(text.contains("MANIFOLD_SOLID_BREP"));
        assert!(!text.contains("CSG_SOLID"));
        let got = read(&text);
        assert_eq!(got.built.len(), 1);
        let m = measure(&got.built[0].body);
        near(m.volume, volume, volume, "edited volume");
        near(m.centroid().unwrap().x, x, 60., "edited position");
    }
}

#[test]
fn two_occurrences_share_one_construction_in_the_parts_frame() {
    let (body, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let turned = Frame::new(Point3::new(50., 0., 0.), Vec3::Z, Vec3::Y).unwrap();
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD), Child::new(1, turned)],
            ..Part::default()
        },
        Part {
            name: "block",
            bodies: vec![Body::new(NAME, &body)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().with_primitive(1, 0, solid);
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let got = read(&out.into_parts().0.text);
    let [b] = &got.built[..] else {
        panic!("{:?}", got.unbuilt);
    };
    assert_eq!(b.source_solid.as_ref().unwrap().solid, solid);
    let centre = measure(&b.body).centroid().unwrap();
    let mut copies: Vec<_> = got
        .read
        .products
        .placements_of(b.entity)
        .map(|p| p.world.placed().unwrap().apply(centre))
        .collect();
    copies.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(copies.len(), 2);
    assert!(copies[0].distance(Point3::new(5., 10., 15.)) < 1e-9);
    assert!(copies[1].distance(Point3::new(40., 5., 15.)) < 1e-9);

    // The part has index zero in its own file.
    let names = FileNames::of_parts("assembly.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert_eq!(files.parts.len(), 1);
    let part = files.parts.into_iter().next().unwrap();
    assert!(part.written.into_parts().0.text.contains("CSG_SOLID"));
}

#[test]
fn a_construction_never_displaces_a_named_face_or_a_neighbour() {
    let (block, solid) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let (ball, sphere) = imported(TURNED, "SPHERE('',2.,#32)");
    let opts = WriteOptions::default()
        .with_primitive(0, 0, solid)
        .with_primitive(0, 1, sphere)
        .naming_faces(block.faces().take(1).map(|f| FaceName {
            part: 0,
            body: 0,
            face: f.id(),
            name: "datum face".to_owned(),
        }));
    let bodies = [Body::new("block", &block), Body::new("sphere", &ball)];
    let out = run(|cx| write_bodies("part", &bodies, &opts, cx)).unwrap();
    let left = Omitted::Construction {
        body: 0,
        cause: ConstructionCause::BoundaryNeeded,
    };
    assert_eq!(out.omitted, [(0, left)]);
    let text = out.into_parts().0.text;
    assert!(text.contains("ADVANCED_FACE('datum face'"));
    assert!(text.contains("MANIFOLD_SOLID_BREP('block'"));
    assert!(text.contains("CSG_SOLID('sphere'"));
    let got = read(&text);
    assert_eq!(got.built.len(), 2);
    assert_eq!(
        got.built
            .iter()
            .filter(|b| b.source_solid.is_some())
            .count(),
        1
    );
}

#[test]
fn an_unusable_request_leaves_no_records_behind() {
    let (body, _) = imported(PLAIN, "BLOCK('',#30,10.,20.,30.)");
    let bodies = [Body::new(NAME, &body)];
    let write = |opts: &WriteOptions| run(|cx| write_bodies("part", &bodies, opts, cx)).unwrap();
    let plain = write(&WriteOptions::default()).into_parts().0.text;
    assert!(!plain.contains("CSG_SOLID"));
    let invalid = Solid::Sphere {
        radius: -1.,
        centre: [0.; 3],
    };
    for (solid, cause) in [
        (invalid, ConstructionCause::Unverified),
        (Solid::Csg { root: 40 }, ConstructionCause::NotPrimitive),
    ] {
        let out = write(&WriteOptions::default().with_primitive(0, 0, solid));
        assert_eq!(out.omitted, [(0, Omitted::Construction { body: 0, cause })]);
        assert_eq!(out.into_parts().0.text, plain);
    }
}
