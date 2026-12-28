// Written for solidcorex. Apache-2.0.
//! Plan references in result sets and the documents the caller has at hand.

use scx_qif::read::{
    Malformed, PlanDocument, PlanFinding, PlanReference, PlanResolution, ReadError, ReadOptions,
    plan_document,
};

use super::{MM, OWN, STANDARD, all, characteristics, item, measured, results, text, with_trace};
use crate::model::{kept, uuid};

fn document(id: usize, target: usize) -> String {
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
        <QPId>{}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>{}
        <Plan><Version><TimeCreated>2026-01-01T12:00:00Z</TimeCreated>
        <ThisInstanceQPId>{}</ThisInstanceQPId></Version>
        <UnorderedPlanRoot><Steps n="1"><MeasureEvaluateSpecified>
        <CharacteristicItemIds n="1"><Id>{target}</Id></CharacteristicItemIds>
        </MeasureEvaluateSpecified></Steps></UnorderedPlanRoot></Plan></QIFDocument>"#,
        uuid(id),
        characteristics(),
        uuid(11)
    )
}

fn read(xml: &str) -> PlanDocument {
    plan_document(xml.as_bytes(), &ReadOptions::default()).unwrap()
}

fn instance(ids: &[usize]) -> PlanReference {
    PlanReference::Instance {
        item: uuid(11),
        documents: ids.iter().copied().map(uuid).collect(),
    }
}

#[test]
fn two_copies_of_one_plan_are_one_answer_in_either_order() {
    let a = kept("plan_a", document(41, 101));
    let b = kept(
        "plan_b",
        document(42, 101)
            .replace(uuid(11).as_str(), &uuid(11).as_str().to_ascii_uppercase())
            .replace("<Id>101", "<Id> 101"),
    );
    let diameter = measured("Diameter", 201, "PASS", &item(101), "<Value>8.012</Value>");
    let trace = format!(
        "<InspectionTraceability><ReportNumber>R-01</ReportNumber><ReferencedQIFPlanInstance>\
         <ItemQPId>{}</ItemQPId><DocumentQPId>{}</DocumentQPId><DocumentQPId>{}</DocumentQPId>\
         </ReferencedQIFPlanInstance></InspectionTraceability><ThisResultsInstanceQPId>",
        uuid(11),
        uuid(42),
        uuid(41)
    );
    let report = kept(
        "plan_report",
        text(MM, STANDARD, &characteristics(), &all(&[diameter]))
            .replace("<ThisResultsInstanceQPId>", &trace),
    );
    for copies in [[&a, &b], [&b, &a]] {
        let docs = copies.map(|xml| read(xml));
        let r = results(report.as_bytes()).unwrap();
        let set = &r.sets[0];
        let reference = set.plan.as_ref().unwrap();
        assert_eq!(reference, &instance(&[42, 41]));
        assert_eq!(set.report_number.as_deref(), Some("R-01"));
        assert_eq!(set.measurements.len(), 1);
        assert_eq!(set.measurements[0].value, Some(8.012));
        for named in [reference, &instance(&[41, 42, 41]), &instance(&[])] {
            assert_eq!(
                named.resolve(&r.document, &docs),
                PlanResolution::Resolved {
                    instance: Some(uuid(11)),
                    documents: vec![uuid(41), uuid(42)],
                    unchecked: vec![101],
                }
            );
        }
    }
}

#[test]
fn a_missing_document_does_not_hide_a_disagreement() {
    let a = read(&document(41, 101));
    for b in [
        read(&document(42, 102)),
        read(&document(42, 101).replace("2026-01-01", "2026-01-02")),
    ] {
        let mut docs = [a.clone(), b];
        for _ in 0..2 {
            assert_eq!(
                instance(&[42, 43, 41]).resolve(&uuid(1), &docs),
                PlanResolution::Unresolved {
                    candidates: vec![uuid(41), uuid(42)],
                    findings: vec![
                        PlanFinding::MissingDocument(uuid(43)),
                        PlanFinding::Conflict
                    ],
                }
            );
            assert_eq!(
                instance(&[]).resolve(&uuid(1), &docs),
                PlanResolution::Unresolved {
                    candidates: vec![uuid(41), uuid(42)],
                    findings: vec![PlanFinding::Conflict],
                }
            );
            assert_eq!(
                instance(&[41]).resolve(&uuid(1), &docs),
                PlanResolution::Resolved {
                    instance: Some(uuid(11)),
                    documents: vec![uuid(41)],
                    unchecked: vec![],
                }
            );
            docs.reverse();
        }
    }
}

#[test]
fn an_unavailable_document_a_wrong_plan_and_a_repeated_document_are_distinct() {
    let a = read(&document(41, 101));
    let other = read(&document(42, 101).replace(uuid(11).as_str(), uuid(12).as_str()));
    assert_eq!(
        instance(&[41, 42]).resolve(&uuid(1), std::slice::from_ref(&a)),
        PlanResolution::Unresolved {
            candidates: vec![uuid(41)],
            findings: vec![PlanFinding::MissingDocument(uuid(42))]
        }
    );
    assert_eq!(
        instance(&[]).resolve(&uuid(1), std::slice::from_ref(&other)),
        PlanResolution::Unresolved {
            candidates: vec![],
            findings: vec![PlanFinding::UnknownInstance]
        }
    );
    let docs = [a, other, read(&document(41, 102))];
    assert_eq!(
        instance(&[41, 42]).resolve(&uuid(1), &docs),
        PlanResolution::Unresolved {
            candidates: vec![],
            findings: vec![
                PlanFinding::RepeatedDocument(uuid(41)),
                PlanFinding::NoSuchPlan(uuid(42))
            ]
        }
    );
}

#[test]
fn this_file_accepts_an_unversioned_plan_only_in_the_result_document() {
    let xml = with_trace("<ReferencedQIFPlan/>");
    let r = results(xml.as_bytes()).unwrap();
    let reference = r.sets[0].plan.as_ref().unwrap();
    let here = read(&xml);
    let elsewhere = read(&xml.replace(OWN, uuid(41).as_str()));
    assert_eq!(here.document(), &r.document);
    assert_eq!(
        reference.resolve(&r.document, &[elsewhere]),
        PlanResolution::Unresolved {
            candidates: vec![],
            findings: vec![PlanFinding::MissingDocument(r.document.clone())]
        }
    );
    assert_eq!(
        reference.resolve(&r.document, &[read(&text(MM, STANDARD, "", ""))]),
        PlanResolution::Unresolved {
            candidates: vec![],
            findings: vec![PlanFinding::NoSuchPlan(r.document.clone())]
        }
    );
    assert_eq!(
        reference.resolve(&r.document, &[here]),
        PlanResolution::Resolved {
            instance: None,
            documents: vec![r.document],
            unchecked: vec![],
        }
    );
}

#[test]
fn bad_identifiers_ambiguous_plans_and_documents_over_the_limit_are_refused() {
    let xml = document(41, 101);
    for (bad, expected) in [
        (xml.replace(uuid(11).as_str(), "bad"), Malformed::Uuid),
        (
            xml.replace(
                "</Version>",
                &format!(
                    "<ThisInstanceQPId>{}</ThisInstanceQPId></Version>",
                    uuid(12)
                ),
            ),
            Malformed::Repeated("ThisInstanceQPId"),
        ),
        (
            xml.replace("</Plan>", "</Plan><Plan/>"),
            Malformed::Repeated("Plan"),
        ),
        (
            xml.replace("</Version>", "</Version><Version/>"),
            Malformed::Repeated("Version"),
        ),
        (
            xml.replace("</Plan>", "<OrderedPlanRoot/></Plan>"),
            Malformed::Repeated("PlanRoot"),
        ),
        (
            xml.replace("UnorderedPlanRoot", "Wrong"),
            Malformed::Missing("PlanRoot"),
        ),
    ] {
        let result = plan_document(bad.as_bytes(), &ReadOptions::default());
        assert!(matches!(result, Err(ReadError::Malformed { what, .. }) if what == expected));
    }
    let mut options = ReadOptions::default();
    options.limits.elements = 3;
    assert_eq!(
        plan_document(xml.as_bytes(), &options),
        Err(ReadError::TooManyElements)
    );
}

#[test]
fn an_external_action_target_uses_the_document_identifier_not_its_local_number() {
    let external = |doc, number, target| {
        document(doc, 101)
            .replace(
                STANDARD,
                &format!(
                    "<ExternalQIFReferences n=\"1\"><ExternalQIFDocument id=\"{number}\">\
                     <QPId>{}</QPId><URI>not-fetched.qif</URI></ExternalQIFDocument>\
                     </ExternalQIFReferences>{STANDARD}",
                    uuid(target)
                ),
            )
            .replace("<Id>101</Id>", &format!("<Id xId=\"101\">{number}</Id>"))
    };
    let a = read(&kept("plan_external_a", external(41, 7, 61)));
    let b = read(&kept("plan_external_b", external(42, 8, 61)));
    let reference = instance(&[41, 42]);
    assert_eq!(
        reference.resolve(&uuid(1), &[a.clone(), b]),
        PlanResolution::Resolved {
            instance: Some(uuid(11)),
            documents: vec![uuid(41), uuid(42)],
            unchecked: vec![],
        }
    );
    let changed = read(&external(42, 7, 62));
    assert_eq!(
        reference.resolve(&uuid(1), &[a, changed]),
        PlanResolution::Unresolved {
            candidates: vec![uuid(41), uuid(42)],
            findings: vec![PlanFinding::Conflict],
        }
    );
    let missing = external(42, 7, 61).replace(">7</Id>", ">8</Id>");
    assert!(matches!(
        plan_document(missing.as_bytes(), &ReadOptions::default()),
        Err(ReadError::Malformed {
            what: Malformed::Missing("ExternalQIFDocument"),
            ..
        })
    ));
    let duplicate = external(42, 7, 61).replace(
        "</ExternalQIFReferences>",
        &format!(
            "<ExternalQIFDocument id=\"7\"><QPId>{}</QPId>\
                  </ExternalQIFDocument></ExternalQIFReferences>",
            uuid(62)
        ),
    );
    assert!(matches!(
        plan_document(duplicate.as_bytes(), &ReadOptions::default()),
        Err(ReadError::Malformed {
            what: Malformed::RepeatedId,
            ..
        })
    ));
}

/// QIF 3.0 `QIFReferenceFullType`: with an `asmPathXId`, `asmPathId` is this file's number for
/// another document. Alone it is a path of this file.
#[test]
fn an_assembly_path_in_another_document_is_compared_by_that_document() {
    let on_path = |doc, number, target| {
        document(doc, 101)
            .replace(
                STANDARD,
                &format!(
                    "<ExternalQIFReferences n=\"1\"><ExternalQIFDocument id=\"{number}\">\
                     <QPId>{}</QPId></ExternalQIFDocument></ExternalQIFReferences>{STANDARD}",
                    uuid(target)
                ),
            )
            .replace(
                "<Id>101</Id>",
                &format!("<Id asmPathId=\"{number}\" asmPathXId=\"55\">101</Id>"),
            )
    };
    let reference = instance(&[41, 42]);
    let a = read(&on_path(41, 7, 61));
    // Another number for the same document, then the same number for another.
    assert_eq!(
        reference.resolve(&uuid(1), &[a.clone(), read(&on_path(42, 8, 61))]),
        PlanResolution::Resolved {
            instance: Some(uuid(11)),
            documents: vec![uuid(41), uuid(42)],
            unchecked: vec![101],
        }
    );
    assert_eq!(
        reference.resolve(&uuid(1), &[a, read(&on_path(42, 7, 62))]),
        PlanResolution::Unresolved {
            candidates: vec![uuid(41), uuid(42)],
            findings: vec![PlanFinding::Conflict],
        }
    );
    let unlisted = on_path(41, 7, 61).replace("asmPathId=\"7\"", "asmPathId=\"8\"");
    assert!(matches!(
        plan_document(unlisted.as_bytes(), &ReadOptions::default()),
        Err(ReadError::Malformed {
            what: Malformed::Missing("ExternalQIFDocument"),
            ..
        })
    ));
}

/// The same number is another feature in another document: the answer names each number whose
/// object lies outside the plan, and none that an element of the plan has.
#[test]
fn numbers_the_copies_share_are_named_where_their_objects_are_outside_the_plan() {
    let with = |doc| {
        document(doc, 101).replace(
            "<MeasureEvaluateSpecified>",
            "<MeasureEvaluateSpecified id=\"300\"><PreferredResourceIds n=\"2\"><Id>300</Id>\
             <Id asmPathId=\"77\">9</Id></PreferredResourceIds>",
        )
    };
    let docs = [read(&with(41)), read(&with(42))];
    assert_eq!(
        instance(&[41, 42]).resolve(&uuid(1), &docs),
        PlanResolution::Resolved {
            instance: Some(uuid(11)),
            documents: vec![uuid(41), uuid(42)],
            unchecked: vec![9, 77, 101],
        }
    );
}

/// What a plan holds that the schema has as an `xs:string` is compared as written, all of it
/// spaces too. The space between elements and round a number is not.
#[test]
fn white_space_is_compared_where_the_schema_has_a_string() {
    // Every one of them, in the plan and in the types it leads to.
    let with = |doc, field: &str| {
        read(&document(doc, 101).replace(
            "<UnorderedPlanRoot>",
            &format!("<WorkInstructions n=\"1\">{field}</WorkInstructions><UnorderedPlanRoot>"),
        ))
    };
    let reference = instance(&[41, 42]);
    let agree = |a: &str, b: &str| {
        let docs = [with(41, a), with(42, b)];
        match reference.resolve(&uuid(1), &docs) {
            PlanResolution::Resolved { .. } => true,
            PlanResolution::Unresolved { findings, .. } => {
                assert_eq!(findings, [PlanFinding::Conflict]);
                false
            }
        }
    };
    for field in [
        "<TextInstruction id=\"301\"><TextInstruction>@</TextInstruction></TextInstruction>",
        "<Function><OtherMeasureActionGroupFunction>@</OtherMeasureActionGroupFunction></Function>",
        "<File><Description>@</Description></File>",
        "<FileSpec><OtherFileSpec>@</OtherFileSpec></FileSpec>",
        "<Attributes n=\"1\"><AttributeStr name=\"a\" value=\"@\"/></Attributes>",
        "<Attributes n=\"1\"><AttributeStr name=\"@\" value=\"a\"/></Attributes>",
        "<Attributes n=\"1\"><AttributeUser nameUserAttribute=\"@\"/></Attributes>",
    ] {
        let text = |t| field.replace('@', t);
        for (one, other) in [("A", " A"), ("A", "A "), ("", "  "), (" ", "  ")] {
            assert!(
                !agree(&text(one), &text(other)),
                "{field}: {one:?} {other:?}"
            );
            assert!(
                !agree(&text(other), &text(one)),
                "{field}: {other:?} {one:?}"
            );
        }
        for same in ["A", " A", "  "] {
            assert!(agree(&text(same), &text(same)), "{field}: {same:?}");
        }
    }
    // Indentation, and space round a number, in an element and in an attribute.
    let plain =
        "<TextInstruction id=\"301\"><TextInstruction> A</TextInstruction></TextInstruction>";
    let indented = "\n  <TextInstruction id=\" 301 \">\n    <TextInstruction> A</TextInstruction>\n  \
                    </TextInstruction>\n";
    assert!(agree(plain, indented));
    assert!(agree(indented, plain));
    assert!(agree(
        "<Ids><Id>9</Id></Ids>",
        "<Ids>\n <Id> 9\n</Id> </Ids>"
    ));
}

/// A token loses XML's white space at its ends and no other: with a no-break space the two sides
/// of a condition differ, and so do the plans.
#[test]
fn a_no_break_space_is_part_of_a_token() {
    let with = |doc, condition: &str| {
        let xml = document(doc, 101)
            .replace(
                "<MeasureEvaluateSpecified>",
                &format!("<IfActionGroup><If>{condition}<MeasureEvaluateSpecified>"),
            )
            .replace(
                "</MeasureEvaluateSpecified>",
                "</MeasureEvaluateSpecified></If></IfActionGroup>",
            );
        read(&xml)
    };
    let agree = |a: &str, b: &str| {
        let docs = [with(41, a), with(42, b)];
        match instance(&[41, 42]).resolve(&uuid(1), &docs) {
            PlanResolution::Resolved { .. } => true,
            PlanResolution::Unresolved { findings, .. } => {
                assert_eq!(findings, [PlanFinding::Conflict]);
                false
            }
        }
    };
    for form in [
        "<TokenEqual><TokenConstant val=\"@\"/><TokenConstant val=\"A\"/></TokenEqual>",
        "<TokenEqual><TokenParameterValue><Parameter>@</Parameter></TokenParameterValue>\
         <TokenConstant val=\"A\"/></TokenEqual>",
    ] {
        let text = |t| form.replace('@', t);
        for (one, other) in [
            ("A", "&#xA0;A"),
            ("A", "A\u{A0}"),
            ("A", " \u{A0}A"),
            ("", "&#xA0;"),
            ("A", "\u{2003}A"),
        ] {
            assert!(!agree(&text(one), &text(other)), "{form}: {other:?}");
            assert!(!agree(&text(other), &text(one)), "{form}: {other:?}");
        }
        for (one, other) in [
            ("A", " A"),
            ("A", "&#9;A&#10;&#13;"),
            ("\u{A0}A", " &#xA0;A "),
        ] {
            assert!(agree(&text(one), &text(other)), "{form}: {other:?}");
            assert!(agree(&text(other), &text(one)), "{form}: {other:?}");
        }
    }
}
