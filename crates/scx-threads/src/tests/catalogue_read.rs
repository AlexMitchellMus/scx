// Written for solidcorex. Apache-2.0.
//! Reading a designation through the catalogue: the pin's reading tests. Every catalogue designation is read one
//! way, the tools' spellings, a size off the lists and its designation read back, a designation as its standard
//! writes it, an inch buttress size the rule refuses, and hostile text.

use super::common::{HOSTILE_TEXT, HOSTILE_U64, failure, read_csv};
use crate::catalogue::{self, FamilyThread, Item, Misread, Thread};
use crate::error::{Broken, ThreadError};
use crate::types::Side;
use scx_num::units::Length;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Every catalogue designation is read as a catalogue thread by exactly one family, and that is what
/// [`catalogue::find`] gives; the thread's own designation finds the same thread.
#[test]
fn designations_are_read_one_way() {
    let table = read_csv("catalogue/threads.csv");
    for r in &table.records {
        let des = table.cell(r, "designation");
        let readings = catalogue::readings(des);
        assert_eq!(readings.len(), 1, "{des}: read as {readings:?}");
        let t = catalogue::find(des).unwrap();
        assert_eq!(readings[0], t);
        assert_eq!(
            catalogue::find(&t.designation()).unwrap(),
            t,
            "{des}: its own designation {}",
            t.designation()
        );
        assert_eq!(t.to_string(), t.designation());
    }
}

/// The designations thread and hole tools write: a catalogue thread by another spelling, with the starts, hand and
/// class the designation gives; the internal pipe threads Rc and Rp; and a size off the catalogue's lists, which
/// its family's rule works out and whose designation reads it back. Numbers a spelling reads that make no thread
/// are refused with the reason.
#[test]
fn the_tools_designations_are_read() {
    let read = |d: &str| catalogue::read(d).unwrap_or_else(|e| panic!("{d}: {e}"));
    // A catalogue thread by the tools' spellings: (text, the thread's designation, starts, left hand, class).
    for (text, designation, starts, left_hand, class) in [
        ("M16xPh3P1.5", "M16x1.5", 2, false, None),
        ("M8x1-LH", "M8x1", 1, true, None),
        ("M8x1-6g", "M8x1", 1, false, Some("6g")),
        ("m10 x 1.5", "M10", 1, false, None),
        ("1/4-20 UNC-2A", "1/4-20 UNC", 1, false, Some("2A")),
        ("  1/4-20  unc-2a  ", "1/4-20 UNC", 1, false, Some("2A")),
        ("1/4-20 UNC-2A-LH", "1/4-20 UNC", 1, true, Some("2A")),
        ("0.25-32 UNEF-3B", "1/4-32 UNEF", 1, false, Some("3B")),
        ("1 1/4-12 UNF-2B", "1 1/4-12 UNF", 1, false, Some("2B")),
        ("3/8-20 UN-1A", "3/8-20 UN", 1, false, Some("1A")),
        ("Tr40x14(P7)", "Tr 40x7", 2, false, None),
        ("Tr40", "Tr 40x7", 1, false, None),
        ("Tr 40x7LH", "Tr 40x7", 1, true, None),
        ("S40x14(P7)", "S40x7", 2, false, None),
        ("S40", "S40x7", 1, false, None),
        ("1/2-10 ACME-2G", "1/2-10 ACME", 1, false, Some("2G")),
        ("1 1/4-5 acme", "1 1/4-5 ACME", 1, false, None),
        ("G1/2A", "G 1/2", 1, false, Some("A")),
        ("BSPP 1/4", "G 1/4", 1, false, None),
        ("1/2-14NPT", "1/2-14 NPT", 1, false, None),
        ("1 npt", "1-11 1/2 NPT", 1, false, None),
    ] {
        let r = read(text);
        assert_eq!(r.thread.designation(), designation, "{text}");
        assert!(r.thread.is_listed(), "{text}");
        let said = (r.starts, r.left_hand, r.class.as_deref());
        assert_eq!(said, (starts, left_hand, class), "{text}");
        assert_eq!(catalogue::find(text).unwrap(), r.thread, "{text}");
    }
    // Sizes off the catalogue's lists: (text, designation, item, starts). Each is its family's rule's thread,
    // unlisted, its own designation reads it back, and every class it offers gives its limits.
    for (text, designation, item, starts) in [
        ("M7x0.9", "M7x0.9", Item::IsoMetricFine, 1),
        ("M8.5 x 1", "M8.5x1", Item::IsoMetricFine, 1),
        ("MJ7x0.9", "MJ7x0.9", Item::Mj, 1),
        ("1/4-21 UNC", "1/4-21 UNS", Item::Uns, 1),
        ("#1-80 UN", "#1-80 UNS", Item::Uns, 1),
        ("Tr 25x5", "Tr 25x5", Item::Trapezoidal, 1),
        ("Tr25x10(P5)", "Tr 25x5", Item::Trapezoidal, 2),
        ("S25x5", "S25x5", Item::ButtressMetric, 1),
        ("1 1/4-6 ACME", "1 1/4-6 ACME", Item::Acme, 1),
        ("1 1/4-6 stub acme", "1 1/4-6 Stub ACME", Item::StubAcme, 1),
        ("1-7 BUTT", "1-7 BUTT", Item::ButtressInch, 1),
    ] {
        let r = read(text);
        let t = r.thread;
        assert_eq!(t.designation(), designation, "{text}");
        assert_eq!((t.item(), r.starts), (item, starts), "{text}");
        assert!(!t.is_listed(), "{text}");
        assert!(
            matches!(t.family_thread(), FamilyThread::Special(_)),
            "{text}"
        );
        assert!(Thread::try_from(t.family_thread()).is_err(), "{text}");
        assert_eq!(
            catalogue::find(designation).unwrap(),
            t,
            "{text}: read back"
        );
        assert_eq!(t.family(), item.family(), "{text}");
        for c in t.classes() {
            assert!(t.limits(c).is_ok(), "{text}: {c}");
        }
        assert!(t.dimensions().is_ok(), "{text}");
        for side in [Side::External, Side::Internal] {
            assert!(t.groove(side).is_ok(), "{text}: {side}");
        }
    }
    // The ISO 965 rule gives an ISO metric size its classes at any pitch of its span; the special thread UNS takes
    // 2A, 3A, 2B and 3B; the handbook's buttress tolerances need a preferred pitch.
    let m7 = catalogue::find("M7x0.9").unwrap();
    for name in ["6g", "6H"] {
        assert!(
            m7.classes().iter().any(|c| c.name() == name),
            "M7x0.9 {name}"
        );
    }
    let uns: Vec<String> = catalogue::find("1/4-21 UNC")
        .unwrap()
        .classes()
        .iter()
        .map(|c| c.name())
        .collect();
    assert_eq!(uns, ["2A", "2B", "3A", "3B"]);
    assert!(catalogue::find("1-7 BUTT").unwrap().classes().is_empty());
    // The internal pipe threads Rc and Rp, in BSPT (R, Rp, Rc) and unlisted: Rc tapered as R is, Rp parallel.
    for (text, designation, taper) in [
        ("Rc 1/2", "Rc 1/2", Some(0.0625)),
        ("rc1/2", "Rc 1/2", Some(0.0625)),
        ("RP3/4", "Rp 3/4", None),
    ] {
        let t = read(text).thread;
        assert_eq!(t.designation(), designation, "{text}");
        assert_eq!((t.item(), t.is_listed()), (Item::BsptR, false), "{text}");
        assert_eq!(t.form().taper, taper, "{text}");
        assert_eq!(t.classes().len(), 1, "{text}");
    }
    // A lead that is no whole number of pitches is refused with its reason; a diameter with no standard pitch,
    // and text no reader takes, are not found.
    for text in ["M16xPh4P1.5", "Tr40x15(P7)"] {
        let refused = catalogue::read(text);
        assert_eq!(
            failure(&refused),
            Some(&ThreadError::NotAThread {
                why: Broken::LeadNotOneToEightPitches
            }),
            "{text}"
        );
    }
    for text in [
        "M5.5",
        "Tr7",
        "S11",
        "M8x",
        "1/4-20 UNX",
        "1/4-20",
        "R 7/8",
        "Rd 14 x 1/8",
    ] {
        let refused = catalogue::read(text);
        assert!(
            matches!(failure(&refused), Some(ThreadError::NotFound { .. })),
            "{text}"
        );
    }
    // A trapezoidal size off the plan takes a pitch of ISO 2902's list.
    assert!(catalogue::read("Tr20x2.5").is_err());
}

/// A size off the lists is written as a designation to six decimals of a millimetre (whole nanometres) and read
/// back as the size written; numbers that are no whole number of nanometres are refused, not rounded; a size its
/// family's rule makes no thread of, which `read` refuses, is not written either (a trapezoidal pitch off ISO
/// 2902's list).
#[test]
fn a_size_off_the_lists_reads_back_as_written() {
    for (item, d, p, written) in [
        (Item::IsoMetricFine, 8.5001, 1.0, "M8.5001x1"),
        (Item::IsoMetricCoarse, 8.0, 1.25 + 1e-6, "M8x1.250001"),
        (Item::Mj, 7.0001, 0.9, "MJ7.0001x0.9"),
        (Item::Trapezoidal, 25.0001, 5.0, "Tr 25.0001x5"),
        (Item::ButtressMetric, 25.0001, 5.0, "S25.0001x5"),
    ] {
        let made = item.write_size(mm(d), mm(p));
        assert_eq!(made.as_deref(), Ok(written), "{item} {d} {p}");
        let back = catalogue::find(written).unwrap().dimensions_mm().unwrap();
        assert_eq!((back.major, back.pitch), (mm(d), mm(p)), "{written}");
    }
    for (item, d, p) in [
        (Item::IsoMetricFine, 8.0 + 1e-7, 1.0),
        (Item::IsoMetricFine, 8.0, 25.4 / 21.0),
        (Item::Mj, 7.5, 0.9 + 1e-7),
    ] {
        let refused = item.write_size(mm(d), mm(p));
        assert!(
            matches!(failure(&refused), Some(ThreadError::NotFound { .. })),
            "{item} {d} {p}: {refused:?}"
        );
    }
    assert!(catalogue::read("Tr 25x4.3").is_err());
    let off_plan = Item::Trapezoidal.write_size(mm(25.0), mm(4.3));
    assert!(off_plan.is_err(), "{off_plan:?}");
}

/// A designation as its standard writes it: an ISO metric size followed by an end shaped as a class that is no
/// class of ISO 965-1, a class written the same for both diameters, a unified callout whose symbol names another
/// series than its size and pitch stand in; a trailing left hand or an en dash hides none of these, and a reading
/// keeps its hand. ISO 965-1's classes from its grades: a shaft's pitch diameter grades 3 to 9 and crest grades 4,
/// 6 and 8 in positions e, f, g and h, a hole's grades 4 to 8 in positions G and H.
#[test]
fn designations_are_read_as_written() {
    use catalogue::read_as_written as written;
    let r = catalogue::read("M20 × 2 – 5H").unwrap();
    assert_eq!(r.thread.designation(), "M20x2");
    assert_eq!(r.class.as_deref(), Some("5H"));
    let typeset = written("M20 × 2 – 5H").map(|r| (r.thread.designation(), r.class));
    assert_eq!(typeset, Ok(("M20x2".to_string(), Some("5H".to_string()))));
    for (text, class) in [
        ("M8-5g", "5g"),
        ("M8-6d", "6d"),
        ("M8-2A", "2A"),
        ("M8-9H", "9H"),
        ("M8x1 - 6d6d", "6d6d"),
        ("M8–5g", "5g"),
        ("M8-5g-LH", "5g"),
    ] {
        assert!(catalogue::read(text).is_err(), "{text}");
        assert_eq!(
            written(text),
            Err(Misread::NotAClass(class.to_string())),
            "{text}"
        );
    }
    for (text, class) in [
        ("M8-6g6g", "6g6g"),
        ("M8x1-6H6H", "6H6H"),
        ("M8 – 6g6g", "6g6g"),
        ("M8-6g6g-LH", "6g6g"),
        ("M8x1 – 6H6H LH", "6H6H"),
    ] {
        assert!(catalogue::read(text).is_ok(), "{text}");
        let refused = written(text);
        assert_eq!(
            refused,
            Err(Misread::RepeatedClass(class.to_string())),
            "{text}"
        );
    }
    for (text, named, found) in [
        ("1/4-20 UNF", Item::Unf, "1/4-20 UNC"),
        ("#10-32 UNC", Item::Unc, "#10-32 UNF"),
        ("1/4-21 UNC", Item::Unc, "1/4-21 UNS"),
        ("1/4-20 unf-2a", Item::Unf, "1/4-20 UNC"),
        ("1/4-20 UNF -LH", Item::Unf, "1/4-20 UNC"),
        ("1/4-20 UNF LH", Item::Unf, "1/4-20 UNC"),
        ("1/4-20 unf-2a lh", Item::Unf, "1/4-20 UNC"),
        ("1/4-20 UNF–2A", Item::Unf, "1/4-20 UNC"),
    ] {
        assert!(catalogue::read(text).is_ok(), "{text}");
        match written(text) {
            Err(Misread::SymbolMismatch { named: n, found: f }) => {
                assert_eq!((n, f.designation()), (named, found.to_string()), "{text}");
            }
            other => panic!("{text}: {other:?}"),
        }
    }
    for text in ["1/4-20 UNC-2A LH", "M8x1-6g-LH", "M8x1 – 6g LH"] {
        let hand = written(text).map(|r| (r.left_hand, r.thread));
        assert_eq!(hand, Ok((true, catalogue::find(text).unwrap())), "{text}");
    }
    for text in [
        "M8-6g",
        "M8x1-6H",
        "M10x1.25-5g6g",
        " M8x1-LH ",
        "1/4-20 UNC-2A",
        "1/4-28 UNF",
        "0.25-32 UNEF-3B",
        "3/8-20 UN-1A",
        "1/4-21 UNS",
        "Tr 40x7",
        "Rc 1/2",
        "Custom 10x1.5x60",
    ] {
        let read = written(text).ok().map(|r| r.thread);
        assert_eq!(read, catalogue::find(text).ok(), "{text}");
        assert!(read.is_some(), "{text}");
    }
    for text in [
        "M8-6g-L", "M8-6H/6g", "M8-", "M-6g", "M8 6g", "a screw", "MJ8-5g", "",
    ] {
        let refused = written(text);
        assert!(
            matches!(refused, Err(Misread::Refused(_))),
            "{text}: {refused:?}"
        );
    }
    let class_of = |class: &str| written(&format!("M8-{class}")).ok().and_then(|r| r.class);
    let (mut external, mut internal) = (0, 0);
    for g in '0'..='9' {
        for p in ('d'..='i').chain('D'..='I') {
            let lone = std::iter::once(format!("{g}{p}"));
            for text in lone.chain(('0'..='9').map(|g2| format!("{g}{p}{g2}{p}"))) {
                match class_of(text.as_str()) {
                    Some(c) if c.chars().any(|l| l.is_ascii_uppercase()) => internal += 1,
                    Some(_) => external += 1,
                    None => {}
                }
            }
        }
    }
    assert_eq!((external, internal), (12 + 72, 10 + 40));
    for class in [
        "4g", "6g", "8g", "4h", "6e", "6f", "5g6g", "3h4h", "7g6g", "9g8g", "4H", "6G", "5H6H",
    ] {
        assert_eq!(class_of(class).as_deref(), Some(class), "{class}");
    }
    for class in [
        "3g", "5g", "2g", "6d", "6g6g", "5g6h", "6G6g", "3H", "9H", "6H6H", "5H6G", "g6", "", "6",
    ] {
        assert_eq!(class_of(class), None, "{class}");
    }
    assert_eq!(class_of("6g".repeat(5000).as_str()), None);
}

/// An inch buttress size off the preferred series whose basic dimensions the handbook's rule refuses (`1/2-1 BUTT`:
/// D - 1.32542 p is below zero) is refused where it is read, as a size of another pitch is; `3/4-20 BUTT` still
/// reads.
#[test]
fn an_inch_buttress_size_with_no_basic_dimensions_is_refused_where_it_is_read() {
    for text in [
        "1/2-1 BUTT",
        "1/2-2 BUTT",
        "0.5-2.5 BUTT-2A",
        "1/2-1.1 BUTT",
    ] {
        assert!(
            matches!(
                failure(&catalogue::read(text)),
                Some(ThreadError::NotAThread { .. })
            ),
            "{text}"
        );
        assert!(catalogue::find(text).is_err(), "{text}");
    }
    let t = catalogue::find("3/4-20 BUTT").unwrap();
    assert!(!t.is_listed() && t.dimensions().is_ok());
}

/// Hostile text to the readers: no panic, and no long text is read at all.
#[test]
fn hostile_text_is_never_read_long() {
    let long_a = "M".repeat(100_000);
    let long_b = format!("{}1/4-20 UNC", " ".repeat(1_000_000));
    let long_c = "1/".repeat(50_000);
    let mut texts: Vec<String> = HOSTILE_TEXT.iter().map(|s| (*s).to_string()).collect();
    texts.extend([
        long_a,
        long_b,
        long_c,
        "M8x1.25".repeat(10),
        "\u{1F600}".repeat(16),
    ]);
    for n in HOSTILE_U64 {
        texts.push(n.to_string());
        texts.push(format!("M{n}"));
        texts.push(format!("{n}-20 UNC"));
    }
    for s in &texts {
        if let Ok(t) = catalogue::find(s) {
            assert!(s.len() <= catalogue::MAX_DESIGNATION_BYTES);
            assert!(t.dimensions().is_ok());
        }
        let _ = catalogue::readings(s);
        let _ = catalogue::read_as_written(s);
    }
    let m8 = catalogue::find("M8").unwrap();
    assert_eq!(catalogue::MAX_DESIGNATION_BYTES, 64);
    let padded = |n: usize| format!("M8{}", " ".repeat(n - 2));
    assert_eq!(padded(64).len(), 64);
    assert_eq!(catalogue::find(&padded(64)).unwrap(), m8);
    assert!(matches!(
        failure(&catalogue::find(&padded(65))),
        Some(ThreadError::NotFound { .. })
    ));
}
