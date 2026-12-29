// Written for solidcorex. Apache-2.0.
//! Which reports went into a simple statistical study (issue 2534).

use super::{MM, OWN, STANDARD, all, characteristics, item, measured, read, results};
use scx_qif::read::{Results, Skipped, Status, StudyInput, StudyInputs};

const BOTH: &str = r#"<ResultsIds n="2"><Id>91</Id><Id>90</Id></ResultsIds>"#;

fn report(id: u32, number: &str, value: &str) -> String {
    let reading = measured(
        "Diameter",
        id + 200,
        "PASS",
        &item(101),
        &format!("<Value>{value}</Value>"),
    );
    format!(
        r#"<MeasurementResults id="{id}">
        <InspectionTraceability><ReportNumber>{number}</ReportNumber></InspectionTraceability>
        {}
        <InspectionStatus><InspectionStatusEnum>PASS</InspectionStatusEnum></InspectionStatus>
        </MeasurementResults>"#,
        all(&[reading])
    )
}

fn study(id: u32, inputs: &str, samples: &str) -> String {
    format!(
        r#"<SimpleStudyResults id="{id}">
        <Status><StatsEvalStatusEnum>PASS</StatsEvalStatusEnum></Status>{inputs}
        <NumberOfSamples>{samples}</NumberOfSamples></SimpleStudyResults>"#
    )
}

fn document(sets: &[String], studies: &[String]) -> String {
    let reports = if sets.is_empty() {
        String::new()
    } else {
        format!(
            r#"<Results><MeasurementResultsSet n="{}">{}</MeasurementResultsSet></Results>"#,
            sets.len(),
            sets.concat()
        )
    };
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
        <QPId>{OWN}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>{}{reports}
        <Statistics><StatisticalStudiesResults n="{}">{}</StatisticalStudiesResults></Statistics>
        </QIFDocument>"#,
        characteristics(),
        studies.len(),
        studies.concat()
    )
}

fn entries(inputs: &StudyInputs) -> &[StudyInput] {
    let StudyInputs::ResultsIds { entries, .. } = inputs else {
        panic!("{inputs:?}")
    };
    entries
}

#[test]
fn the_study_names_reports_in_its_own_order_whatever_the_sample_count() {
    let mut reports = [report(90, "0007", "0.060"), report(91, "0008", "0.102")];
    for (name, count) in [("study", 2), ("study-reversed", 7)] {
        let r = read(
            name,
            document(&reports, &[study(120, BOTH, &count.to_string())]),
        );
        assert_eq!(r.skipped, []);
        let [s] = &r.studies[..] else { panic!("{r:?}") };
        assert_eq!(s.id, 120);
        assert_eq!(s.status, Some(Status::Pass));
        assert_eq!(s.number_of_samples, Some(count));
        assert!(s.inputs.is_complete());
        let inputs = entries(&s.inputs);
        assert_eq!(
            inputs,
            [StudyInput::ResultSet(91), StudyInput::ResultSet(90)]
        );
        for (link, number, value) in [(inputs[0], "0008", 0.102), (inputs[1], "0007", 0.060)] {
            let StudyInput::ResultSet(id) = link else {
                panic!("{link:?}")
            };
            let set = r.sets.iter().find(|set| set.id == id).unwrap();
            assert_eq!(set.report_number.as_deref(), Some(number));
            assert_eq!(set.measurements[0].value, Some(value));
        }
        reports.reverse();
    }
}

fn one_report(inputs: &str) -> Results {
    // The remaining report's number cannot stand in for the missing report's ID.
    let xml = document(&[report(90, "91", "0.060")], &[study(120, inputs, "2")]);
    results(xml.as_bytes()).unwrap()
}

#[test]
fn missing_wrong_and_repeated_inputs_leave_the_verdict_and_the_other_report_alone() {
    for (first, answer) in [
        ("91", StudyInput::Missing(91)),
        ("120", StudyInput::WrongKind(120)),
        ("290", StudyInput::WrongKind(290)),
        ("90", StudyInput::ResultSet(90)),
        ("&#160;90", StudyInput::Invalid),
        ("090", StudyInput::Invalid),
    ] {
        let r = one_report(&BOTH.replace("91", first));
        let s = &r.studies[0];
        assert_eq!(s.status, Some(Status::Pass));
        assert_eq!(s.number_of_samples, Some(2));
        assert_eq!(entries(&s.inputs), [answer, StudyInput::ResultSet(90)]);
        assert!(!s.inputs.is_complete());
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
    }
}

#[test]
fn a_study_can_outlive_all_its_reports() {
    let xml = document(&[], &[study(120, BOTH, "2")]);
    let r = results(xml.as_bytes()).unwrap();
    assert!(r.sets.is_empty());
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::Missing(91), StudyInput::Missing(90)]
    );
}

#[test]
fn no_list_empty_list_and_wrong_length_are_distinct() {
    let absent = one_report("");
    assert_eq!(absent.studies[0].inputs, StudyInputs::Omitted);
    assert!(!absent.studies[0].inputs.is_complete());
    for (source, len) in [
        (r#"<ResultsIds n="1"/>"#, 0),
        (r#"<ResultsIds n="2"><Id>90</Id></ResultsIds>"#, 1),
    ] {
        let r = one_report(source);
        let inputs = &r.studies[0].inputs;
        assert_eq!(entries(inputs).len(), len);
        assert!(!inputs.is_complete());
    }
}

#[test]
fn external_sources_never_select_a_local_report() {
    let r = one_report(r#"<ResultsIds n="2"><Id xId="90">90</Id><Id>90</Id></ResultsIds>"#);
    assert_eq!(
        entries(&r.studies[0].inputs),
        [
            StudyInput::External {
                document: 90,
                id: 90
            },
            StudyInput::ResultSet(90)
        ]
    );
    assert!(!r.studies[0].inputs.is_complete());
    for (source, expected) in [
        ("<ResultsQPIds/><ResultsQPIds/>", StudyInputs::ResultsQPIds),
        ("<ResultsFiles/>", StudyInputs::ResultsFiles),
        (
            "<ResultsFiles/><ResultsIds n=\"1\"><Id>90</Id></ResultsIds>",
            StudyInputs::Conflicting,
        ),
    ] {
        let r = one_report(source);
        assert_eq!(r.studies[0].inputs, expected);
        assert!(!expected.is_complete());
        assert!(matches!(&r.skipped[0], Skipped::Part { of, .. } if of == &[120]));
    }
}

#[test]
fn even_numbers_in_sections_passed_over_count_but_only_in_qif_and_with_xml_spaces() {
    let xml = document(&[report(90, "0007", "0.060")], &[study(120, BOTH, "2")]);
    let collision = xml.replace(
        "</QPId>",
        r#"</QPId><Product><Part id="&#9;90 "/><Part id="91"/></Product>"#,
    );
    let r = results(collision.as_bytes()).unwrap();
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::WrongKind(91), StudyInput::Ambiguous(90)]
    );
    assert!(!r.studies[0].inputs.is_complete());
    assert_eq!(r.studies[0].status, Some(Status::Pass));
    assert_eq!(r.sets[0].measurements[0].value, Some(0.060));

    let clean = xml
        .replace(
            "</QPId>",
            r#"</QPId><Product><Part id="&#160;90"/><Part xmlns="urn:other" id="90"/></Product>"#,
        )
        .replace("<Id>90</Id>", "<Id>&#9; 90&#13;</Id>");
    let r = results(clean.as_bytes()).unwrap();
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::Missing(91), StudyInput::ResultSet(90)]
    );
}

#[test]
fn only_simple_studies_are_read_and_their_reported_status_is_independent() {
    let xml = document(
        &[],
        &[
            study(120, "", "+003").replace("PASS", "INFORMATIONAL"),
            study(121, "", "2").replace("SimpleStudyResults", "BiasStudyResults"),
            study(122, "", "0")
                .replace("StatsEvalStatusEnum", "OtherStatsEvalStatus")
                .replace("PASS", " pending "),
        ],
    );
    let r = results(xml.as_bytes()).unwrap();
    let [a, b] = &r.studies[..] else {
        panic!("{r:?}")
    };
    assert_eq!(
        (a.id, a.number_of_samples, &a.status),
        (120, Some(3), &Some(Status::Informational))
    );
    assert_eq!((b.id, b.number_of_samples), (122, None));
    assert_eq!(b.status, Some(Status::Other(" pending ".to_owned())));
    assert!(r.skipped.iter().any(|s| matches!(s, Skipped::Part {name, of, ..} if name.ends_with("/BiasStudyResults") && of == &[121])));
    assert!(r.skipped.iter().any(|s| matches!(s, Skipped::Part {name, of, ..} if name.ends_with("/NumberOfSamples") && of == &[122])));
}
