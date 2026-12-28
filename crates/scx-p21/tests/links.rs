// Written for solidcorex.
//! Part 21 entity links, with all exchanges supplied in memory.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_p21::links::{
    Anchor, Finding, MAX_HOPS, Problem, Reference, Resolver, anchors, references,
};
use scx_p21::{Exchange, Param, parse, write};

fn exchange(sections: &str) -> Exchange {
    parse(&format!(
        "ISO-10303-21;HEADER;ENDSEC;{sections}END-ISO-10303-21;"
    ))
    .unwrap()
    .exchange
}

fn reopen(ex: &Exchange) -> Exchange {
    let back = parse(&write(ex).unwrap()).unwrap().exchange;
    assert_eq!(&back, ex);
    back
}

#[test]
fn the_point_is_in_the_named_document_after_writing_and_reading_both() {
    for (name, id) in [("part.stp", 42), ("part.stp", 107), ("renamed.stp", 42)] {
        let caller = reopen(&exchange(&format!(
            "REFERENCE;#91=<{name}#tip>;ENDSEC;DATA;#42=CARTESIAN_POINT('',(0.,0.,0.));ENDSEC;"
        )));
        let part = reopen(&exchange(&format!(
            "ANCHOR;<tip>=#{id};ENDSEC;DATA;#1=A(#{id});ENDSEC;\
             DATA;#{id}=CARTESIAN_POINT('tool''s tip',(2.,3.,5.));ENDSEC;"
        )));
        assert_eq!(
            anchors(&part).collect::<Vec<_>>(),
            [Anchor {
                name: "tip",
                id: Some(id)
            }]
        );
        assert_eq!(
            references(&caller).collect::<Vec<_>>(),
            [Reference {
                id: 91,
                document: name,
                fragment: Some("tip"),
            }]
        );
        let docs = [("root", &caller), (name, &part)];
        for order in [docs, [docs[1], docs[0]]] {
            let resolver = Resolver::new(BTreeMap::from(order));
            let hit = resolver.resolve("root", 91).unwrap();
            assert_eq!((hit.document, hit.id), (name, id));
            assert!(std::ptr::eq(hit.instance, part.get(id).unwrap()));
            assert_eq!(hit.instance.name(), "CARTESIAN_POINT");
            assert_eq!(hit.instance.params()[0].as_str(), Some("tool's tip"));
            assert_eq!(
                hit.instance.params()[1].as_list().unwrap(),
                [Param::Real(2.), Param::Real(3.), Param::Real(5.)]
            );
        }
    }
}

#[test]
fn a_url_is_only_a_document_key() {
    let caller = exchange(
        "REFERENCE;#91=<https://example.invalid/part.stp#tip>;ENDSEC;\
                           DATA;#42=A();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("root", &caller)]));
    assert_eq!(
        resolver.resolve("root", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "root",
            id: 91,
            problem: Problem::MissingDocument("https://example.invalid/part.stp"),
        }
    );
}

#[test]
fn an_absent_anchor_and_a_repeated_name_are_different() {
    let caller = exchange("REFERENCE;#91=<part#tip>;#92=<part#other>;ENDSEC;DATA;ENDSEC;");
    for (items, problem) in [
        ("<Tip>=#42;", Problem::MissingAnchor("tip")),
        ("<tip>=#42;<tip>=#1;", Problem::RepeatedAnchor("tip")),
        ("<tip>=#1;<tip>=#42;", Problem::RepeatedAnchor("tip")),
        ("<tip>=#42;<tip>=#42;", Problem::RepeatedAnchor("tip")),
        ("<tip>=(#42,#1);", Problem::NotEntity("tip")),
        (
            "<tip>='it''s a string; <tip>=#42;';",
            Problem::NotEntity("tip"),
        ),
    ] {
        let part = exchange(&format!(
            "ANCHOR;{items}<other>=#1;ENDSEC;DATA;#1=A();#42=B();ENDSEC;"
        ));
        let resolver = Resolver::new(BTreeMap::from([("root", &caller), ("part", &part)]));
        let bad = resolver.resolve("root", 91).unwrap_err();
        assert_eq!(bad.source, 91);
        assert_eq!(bad.problem, problem, "{items}");
        assert_eq!(resolver.resolve("root", 92).unwrap().id, 1);
    }
}

#[test]
fn an_anchor_can_export_another_reference_but_never_a_foreign_data_id() {
    let a = exchange("REFERENCE;#91=<b#tip>;ENDSEC;DATA;#42=A();ENDSEC;");
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<c#end>;ENDSEC;DATA;ENDSEC;");
    let c = exchange("ANCHOR;<end>=#42;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b), ("c", &c)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "c",
            id: 42,
            problem: Problem::MissingInstance,
        }
    );
    let c = exchange("ANCHOR;<end>=#42;ENDSEC;DATA;#42=C();ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b), ("c", &c)]));
    let hit = resolver.resolve("a", 91).unwrap();
    assert_eq!((hit.document, hit.id, hit.instance.name()), ("c", 42, "C"));
}

#[test]
fn a_cycle_needs_the_same_document_and_id() {
    let a = exchange("ANCHOR;<back>=#91;ENDSEC;REFERENCE;#91=<b#tip>;ENDSEC;DATA;ENDSEC;");
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<a#back>;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "a",
            id: 91,
            problem: Problem::Cycle,
        }
    );
    let b = exchange("ANCHOR;<tip>=#91;ENDSEC;REFERENCE;#91=<#next>;ENDSEC;DATA;ENDSEC;");
    let resolver = Resolver::new(BTreeMap::from([("a", &a), ("b", &b)]));
    assert_eq!(
        resolver.resolve("a", 91).unwrap_err(),
        Finding {
            source: 91,
            document: "b",
            id: 91,
            problem: Problem::MissingAnchor("next"),
        }
    );
}

#[test]
fn comments_and_quoted_text_are_not_declarations() {
    let ex = exchange(
        "ANCHOR;/* <real>=#4; */ <str>='it''s; <real>=#3;';\
                       <real> /* ; */ = #2; ENDSEC;\
                       REFERENCE; /* #1=<#str>; */ #1 /* gap */ = <#real>;\
                       #4=<a;b#real>;ENDSEC;DATA;#2=A();ENDSEC;",
    );
    assert_eq!(anchors(&ex).count(), 2);
    assert_eq!(references(&ex).last().unwrap().document, "a;b");
    let resolver = Resolver::new(BTreeMap::from([("a;b", &ex)]));
    for id in [1, 4] {
        assert_eq!(resolver.resolve("a;b", id).unwrap().id, 2);
    }
}

#[test]
fn ambiguous_ids_and_dangling_targets_do_not_bind() {
    let ex = exchange(
        "ANCHOR;<x>=#5;ENDSEC;REFERENCE;#1=<#x>;#1=<#y>;#2=<#x>;\
                       #3=<#x>;#4=<file>;ENDSEC;DATA;#2=A();ENDSEC;",
    );
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    for id in [1, 2] {
        assert_eq!(
            resolver.resolve("file", id).unwrap_err().problem,
            Problem::RepeatedId
        );
    }
    assert_eq!(
        resolver.resolve("file", 3).unwrap_err(),
        Finding {
            source: 3,
            document: "file",
            id: 5,
            problem: Problem::MissingInstance,
        }
    );
    assert_eq!(
        resolver.resolve("file", 4).unwrap_err().problem,
        Problem::MissingFragment
    );
}

#[test]
fn a_chain_can_use_the_last_hop_but_no_more() {
    use std::fmt::Write;
    let mut names = String::new();
    let mut links = String::new();
    for i in 1..=MAX_HOPS + 1 {
        writeln!(names, "<a{i}>=#{};", i + 1).unwrap();
        writeln!(links, "#{i}=<#a{i}>;").unwrap();
    }
    let ex = exchange(&format!(
        "ANCHOR;{names}ENDSEC;REFERENCE;{links}ENDSEC;DATA;#{}=A();ENDSEC;",
        MAX_HOPS + 2
    ));
    let resolver = Resolver::new(BTreeMap::from([("file", &ex)]));
    assert_eq!(resolver.resolve("file", 2).unwrap().id, MAX_HOPS as u64 + 2);
    assert_eq!(
        resolver.resolve("file", 1).unwrap_err().problem,
        Problem::TooDeep
    );
}
