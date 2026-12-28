// Written for solidcorex. Apache-2.0.
//! Part 21 point references in a solid's placement (issue 931).

use std::collections::BTreeMap;

use scx_p21::links::{self, Problem as Link};
use scx_step::external::points::{Delivery, Finding, Problem};
use scx_step::write::WriteError;

use super::*;

// #40 uses the other file's point via #91. #100 uses the local #42.
fn model() -> Exchange {
    let records = "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#91,$,$);
#42=CARTESIAN_POINT('',(0.,0.,0.));
#100=BLOCK('here',#101,1.,2.,3.);
#101=AXIS2_PLACEMENT_3D('',#42,$,$);";
    exchange(&part(Unit::Mm, "#40,#100", records).replace(
        "ENDSEC;\nDATA;",
        "ENDSEC;\nREFERENCE;#91=<part.stp#tip>;ENDSEC;\nDATA;",
    ))
}

fn member(anchors: &str, data: &str) -> Exchange {
    exchange(&format!(
        "ISO-10303-21;HEADER;ENDSEC;ANCHOR;{anchors}ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;"
    ))
}

fn built(ex: &Exchange) -> Import {
    run(|cx| import(ex, &ReadOptions::default(), cx)).unwrap()
}

// A block's least corner, measured on the imported body.
fn corner(body: &Brep) -> [f64; 3] {
    assert_eq!(body.vertices().len(), 8);
    body.vertices()
        .map(|v| v.point())
        .fold([f64::INFINITY; 3], |[x, y, z], p| {
            [x.min(p.x), y.min(p.y), z.min(p.z)]
        })
}

#[test]
fn the_other_files_point_places_only_its_own_block() {
    let mut root = model();
    root.signatures.push("source only".to_owned());
    for id in [42, 107] {
        let other = member(
            &format!("<tip>=#{id};"),
            &format!(
                "#1=VERTEX_POINT('',#{id});ENDSEC;DATA;#{id}=CARTESIAN_POINT('tool''s tip',(2.,3.,5.));"
            ),
        );
        let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = delivery.bind_points();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        assert!(bound.exchange.signatures.is_empty());
        assert!(bound.exchange.reference.is_none());
        assert_eq!(bound.exchange.get(91), other.get(id));
        assert_eq!(bound.exchange.get(42), root.get(42));
        assert_eq!(
            bound.exchange.get(91).unwrap().params()[0].as_str(),
            Some("tool's tip")
        );
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), 2, "{:?}", got.read.skipped);
        assert_eq!(
            corner(&got.built.iter().find(|b| b.entity == 40).unwrap().body),
            [2., 3., 5.]
        );
        assert_eq!(
            corner(&got.built.iter().find(|b| b.entity == 100).unwrap().body),
            [0.; 3]
        );
    }
    assert!(root.get(91).is_none());
    assert_eq!(root.signatures, ["source only"]);
    assert_eq!(links::references(&root).next().unwrap().id, 91);
}

fn refused(root: &Exchange, other: Option<&Exchange>, want: Finding<'_>) {
    let mut files = BTreeMap::from([("root.stp", root)]);
    if let Some(other) = other {
        files.insert("part.stp", other);
    }
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = delivery.bind_points();
    assert_eq!(bound.findings, [want]);
    assert!(bound.exchange.get(91).is_none());
    let got = built(&bound.exchange);
    assert_eq!(got.built.len(), 1);
    assert_eq!(got.built[0].entity, 100);
    assert_eq!(corner(&got.built[0].body), [0.; 3]);
    near(measure(&got.built[0].body).volume, 6., 6., "volume");
    assert_eq!(got.read.skipped.len(), 1);
    assert_eq!(got.read.skipped[0].entity, 40);
}

fn at_source(problem: Link<'_>) -> Finding<'_> {
    Finding {
        source: 91,
        document: "root.stp",
        id: 91,
        problem: Problem::Link(problem),
    }
}

#[test]
fn missing_document() {
    refused(&model(), None, at_source(Link::MissingDocument("part.stp")));
}

#[test]
fn missing_anchor() {
    let other = member("<else>=#42;", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    refused(
        &model(),
        Some(&other),
        at_source(Link::MissingAnchor("tip")),
    );
}

#[test]
fn repeated_anchor() {
    let other = member(
        "<tip>=#42;<tip>=#42;",
        "#42=CARTESIAN_POINT('',(2.,3.,5.));",
    );
    refused(
        &model(),
        Some(&other),
        at_source(Link::RepeatedAnchor("tip")),
    );
}

#[test]
fn wrong_type_and_malformed_point_name_the_remote_target() {
    for (record, problem) in [
        ("DIRECTION('',(2.,3.,5.))", Problem::WrongType("DIRECTION")),
        ("CARTESIAN_POINT('',(#42,3.,5.))", Problem::InvalidPoint),
    ] {
        let other = member("<tip>=#77;", &format!("#77={record};"));
        refused(
            &model(),
            Some(&other),
            Finding {
                source: 91,
                document: "part.stp",
                id: 77,
                problem,
            },
        );
    }
}

#[test]
fn a_cycle_across_two_files() {
    let mut root = model();
    root.anchor = Some("<back>=#91;".to_owned());
    let mut other = member("<tip>=#91;", "");
    other.reference = Some("#91=<root.stp#back>;".to_owned());
    refused(&root, Some(&other), at_source(Link::Cycle));
}

#[test]
fn a_missing_anchor_leaves_a_second_point_reference_usable() {
    let mut root = model();
    root.reference = Some("#91=<part.stp#lost>;#92=<part.stp#kept>;".to_owned());
    let other = member("<kept>=#42;", "#42=CARTESIAN_POINT('',(2.,3.,5.));");
    let files = BTreeMap::from([("root.stp", &root), ("part.stp", &other)]);
    let delivery = Delivery::new("root.stp", files).unwrap();
    let bound = delivery.bind_points();
    assert_eq!(bound.findings, [at_source(Link::MissingAnchor("lost"))]);
    assert!(bound.exchange.get(91).is_none());
    assert_eq!(bound.exchange.get(92), other.get(42));
}

#[test]
fn an_ambiguous_local_name_never_falls_back_to_data() {
    let mut root = model();
    root.sections
        .push(scx_p21::DataSection::new(None, vec![(91, root.get(42).unwrap().clone())]).0);
    refused(&root, None, at_source(Link::RepeatedId));
}

#[test]
fn write_a_solid_in_two_files_and_reopen_both() {
    let block = read(&part(
        Unit::Mm,
        "#40",
        "#40=BLOCK('away',#41,1.,2.,3.);
#41=AXIS2_PLACEMENT_3D('',#42,$,$);
#42=CARTESIAN_POINT('',(2.,3.,5.));",
    ));
    let body = &block.built[0].body;
    let opts = WriteOptions::default().named("root.stp");
    let written = run(|cx| write_bodies("block", &[Body::new("away", body)], &opts, cx)).unwrap();
    for bad in [
        "",
        "../part.stp",
        "ROOT.STP",
        "root.stp.",
        "p#tip",
        "p>;ENDSEC;",
    ] {
        assert!(matches!(
            written.clone().into_point_files(bad),
            Err(WriteError::PointFileName)
        ));
    }
    for name in ["part.stp", "renamed.stp"] {
        let (model, points, provenance) = written.clone().into_point_files(name).unwrap();
        assert_eq!(&provenance, written.provenance());
        let root = exchange(&model.text);
        let other = exchange(&points.text);
        assert_eq!(
            root.header.file_description().unwrap().implementation_level,
            "4;2"
        );
        assert_eq!(
            other
                .header
                .file_description()
                .unwrap()
                .implementation_level,
            "4;1"
        );
        let refs: Vec<_> = links::references(&root).collect();
        assert!(!refs.is_empty());
        assert_eq!(refs, links::references(&model.exchange).collect::<Vec<_>>());
        assert_eq!(refs.len(), other.len());
        assert_eq!(other.header.file_name().unwrap().name, name);
        let files = BTreeMap::from([(name, &other), ("root.stp", &root)]);
        let delivery = Delivery::new("root.stp", files).unwrap();
        let bound = delivery.bind_points();
        assert!(bound.findings.is_empty(), "{:?}", bound.findings);
        for r in refs {
            assert_eq!(r.document, name);
            assert!(root.get(r.id).is_none());
            assert_eq!(bound.exchange.get(r.id), other.get(r.id));
        }
        let got = built(&bound.exchange);
        assert_eq!(got.built.len(), 1, "{:?}", got.unbuilt);
        assert_eq!(corner(&got.built[0].body), [2., 3., 5.]);
        near(measure(&got.built[0].body).volume, 6., 6., "volume");
    }
}
