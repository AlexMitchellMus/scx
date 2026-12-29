// Written for solidcorex. Apache-2.0.
//! A product whose lengths are stored larger or smaller than they are (`ScaleCoefficient`).

use scx_brep::Brep;
use scx_num::error::ErrorKind;
use scx_qif::read::{ReadOptions, Unread, model};
use scx_step::pmi::TargetKind;

use crate::bodies::{V, all, block, run};
use crate::read::{names, plain, plate_text, put, read, separate_ends, truth, vol};

/// `text` with the header `inner` in its product.
pub fn headed(text: &str, inner: &str) -> String {
    let header = format!("<Product><Header>{inner}</Header>");
    assert_eq!(text.matches("<Product>").count(), 1);
    text.replace("<Product>", &header)
}

pub fn scaled(text: &str, coefficient: &str) -> String {
    let inner = format!("<ScaleCoefficient>{coefficient}</ScaleCoefficient>");
    headed(text, &inner)
}

fn in_inches(text: &str) -> String {
    assert!(text.contains("<UnitName>mm</UnitName>"));
    text.replace("<UnitName>mm</UnitName>", "<UnitName>inch</UnitName>")
        .replacen("0.001", "0.0254", 1)
}

/// The least and the greatest coordinates of the vertices of `body`, mm.
pub fn extent(body: &Brep) -> [V; 2] {
    let mut out = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for v in body.vertices() {
        let p = v.point();
        for (i, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[0][i] = out[0][i].min(x);
            out[1][i] = out[1][i].max(x);
        }
    }
    out
}

/// By the schema a stored length is divided by the coefficient, so a block stored from (1, 2, 3)
/// to (11, 22, 33) has half the size where that is 2 and twice where it is 0.5.
#[test]
fn a_products_lengths_are_divided_by_its_scale() {
    let text = plain("block", &block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]));
    for (unit, text) in [(1.0, text.clone()), (25.4, in_inches(&text))] {
        for (coefficient, by) in [("1", 1.0), ("2", 2.0), ("0.5", 0.5), ("2.5E1", 25.0)] {
            let m = read(&scaled(&text, coefficient));
            assert_eq!(m.skipped, [], "{coefficient}");
            assert_eq!(m.passed_over, [""; 0], "{coefficient}");
            let body = &m.bodies[0].built.body;
            let [low, high] = extent(body);
            for (x, stored) in low
                .into_iter()
                .chain(high)
                .zip([1.0, 2.0, 3.0, 11.0, 22.0, 33.0])
            {
                let real = stored * unit / by;
                assert!(
                    (x - real).abs() <= 1e-14 * real,
                    "{coefficient}: {x} {real}"
                );
            }
            let ratio = unit / by;
            let real = 6000.0 * ratio * ratio * ratio;
            let v = vol(body);
            assert!((v - real).abs() <= 1e-7 * real, "{coefficient}: {v} {real}");
        }
    }
}

/// Every kind of surface and curve is scaled: its radii, heights and control points as its places.
#[test]
fn every_kind_of_geometry_is_scaled_alike() {
    for (name, body, form) in all() {
        let text = plain(name, &body);
        let was = extent(&read(&text).bodies[0].built.body);
        for (coefficient, by) in [("2", 2.0), ("0.5", 0.5)] {
            let m = read(&scaled(&text, coefficient));
            assert_eq!(m.skipped, [], "{name} {coefficient}");
            let built = &m.bodies[0].built;
            assert!(built.findings.is_clean(), "{name} {coefficient}");
            for (x, stored) in extent(&built.body)
                .iter()
                .flatten()
                .zip(was.iter().flatten())
            {
                if stored.is_finite() {
                    let real = stored / by;
                    assert!((x - real).abs() < 1e-11, "{name} {coefficient}: {x} {real}");
                }
            }
            if form != "SHEET" {
                let (v, real) = (vol(&built.body), truth(name) / (by * by * by));
                assert!((v - real).abs() <= 1e-7 * real, "{name}: {v} {real}");
            }
        }
    }
}

/// A coefficient of 1, or an empty one, which has the schema's default, changes nothing at all.
#[test]
fn a_scale_of_one_is_none() {
    let text = plate_text();
    let plainly = format!("{:?}", read(&text));
    for coefficient in ["1", "1.0", "+1.0E0", ""] {
        let m = read(&scaled(&text, coefficient));
        assert!(format!("{m:?}") == plainly, "{coefficient:?}");
    }
    let m = read(&headed(&text, "<Name>Other</Name>"));
    assert!(format!("{m:?}") == plainly);
}

/// The schema scales `Product` and `Features` alone. The characteristics are the part's own, as in
/// published files, and of a datum target's own place, in `FeatureZones`, it does not say.
#[test]
fn requirements_are_not_scaled_and_a_targets_place_is_not_guessed() {
    let text = plate_text();
    let (one, two) = (read(&text), read(&scaled(&text, "2")));
    let (p, q) = (&one.requirements.pmi, &two.requirements.pmi);
    assert!(!p.dimensions.is_empty() && !p.tolerances.is_empty());
    assert_eq!(p.dimensions, q.dimensions);
    assert_eq!(p.tolerances, q.tolerances);
    let undecided = Unread::Undecided("ScaleCoefficient");
    let placed = |t: &TargetKind<_>| matches!(t, TargetKind::Placed { .. });
    assert!(p.targets.iter().any(|t| placed(&t.kind)));
    assert!(!q.targets.iter().any(|t| placed(&t.kind)));
    // Targets on faces have no length of their own.
    let areas = |all: &[scx_step::pmi::Target<_>]| {
        let area = |t: &&scx_step::pmi::Target<_>| matches!(t.kind, TargetKind::Area(_));
        all.iter().filter(area).count()
    };
    assert!(areas(&p.targets) > 0);
    assert_eq!(areas(&p.targets), areas(&q.targets));
    let named = two.skipped.iter().filter(|s| s.why == undecided).count();
    assert_eq!(named, p.targets.len() - q.targets.len());
    assert!(names(&two, "DatumTarget", &undecided));
}

/// What an edge or vertex may be off by is a length of the product too.
#[test]
fn a_stated_tolerance_is_divided_by_the_scale() {
    let text = plain("block", &block([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]));
    let text = put(&text, "<EdgeSet", "<Edge ", r#"<Edge tolerance="0.08" "#);
    let why = |coefficient| {
        let m = read(&scaled(&text, coefficient));
        assert_eq!(m.bodies.len(), 1);
        m.skipped.into_iter().map(|s| s.why).collect::<Vec<_>>()
    };
    let beyond = |stated| {
        let applied = 0.05;
        vec![Unread::Accuracy { stated, applied }]
    };
    assert_eq!(why("1"), beyond(0.08));
    assert_eq!(why("2"), []);
    assert_eq!(why("0.5"), beyond(0.16));
}

/// Without a size nothing of the product is read: a coefficient that is no number above 0, or two.
#[test]
fn a_scale_that_is_none_is_refused_by_name() {
    let text = plate_text();
    let refused = |text: &str| {
        let e = run(|cx| model(text.as_bytes(), &ReadOptions::default(), cx)).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused);
        e.name()
    };
    for bad in [
        "0", "-0.0", "-2", "INF", "-INF", "NaN", "two", "1 2", "1e999", "1e-400",
    ] {
        assert_eq!(refused(&scaled(&text, bad)), "qif_scale", "{bad}");
    }
    let two = "<ScaleCoefficient>2</ScaleCoefficient>".repeat(2);
    assert_eq!(refused(&headed(&text, &two)), "qif_repeated");
    // A scale that no length of the document survives leaves its body unread, by name.
    let m = read(&scaled(&text, "1e308"));
    assert!(m.bodies.is_empty());
    assert_eq!(m.skipped[0].why, Unread::Unit);
}

/// Joining the ends of a loop leaves the sheet the size the document gives it. The square is stored
/// with a side of 10, whichever way its first edge runs, and its last corner 0.0002 beside its
/// first, which the stored `ModelTolerance` of 0.0004 covers: the gap has the same scale.
#[test]
fn a_sheet_with_joined_corners_has_its_own_size() {
    for turned in [false, true] {
        let text = separate_ends(turned);
        let text = put(&text, r#"<Point id="10">"#, "<XYZ>0 ", "<XYZ>0.0002 ");
        for (unit, text) in [(1.0, text.clone()), (25.4, in_inches(&text))] {
            for (coefficient, by) in [("1", 1.0), ("2", 2.0), ("0.5", 0.5)] {
                let name = format!("{turned} {unit} {coefficient}");
                let m = read(&headed(
                    &text,
                    &format!(
                        "<ScaleCoefficient>{coefficient}</ScaleCoefficient>\
                         <ModelTolerance>0.0004</ModelTolerance>"
                    ),
                ));
                assert_eq!(m.skipped, [], "{name}");
                let built = &m.bodies[0].built;
                assert!(built.findings.is_clean(), "{name}");
                let [low, high] = extent(&built.body);
                let side = 10.0 * unit / by;
                for (x, real) in low
                    .into_iter()
                    .chain(high)
                    .zip([0.0, 0.0, 0.0, side, side, 0.0])
                {
                    assert!((x - real).abs() <= 1e-14 * side, "{name}: {x} {real}");
                }
                assert_eq!(m.loop_joins.len(), 4, "{name}");
                let apart: Vec<_> = m
                    .loop_joins
                    .iter()
                    .filter(|g| g.distance_mm.hi > 0.0)
                    .collect();
                let [gap] = apart[..] else {
                    panic!("{name}: {apart:?}")
                };
                let far = 0.0002 * unit / by;
                assert!((gap.distance_mm.mid() - far).abs() < 1e-12, "{name}");
                let distinct = gap.model_tolerance_mm.unwrap();
                assert!((distinct - 2.0 * far).abs() < 1e-15, "{name}");
            }
        }
    }
}
