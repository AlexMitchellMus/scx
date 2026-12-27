// Written for solidcorex. Apache-2.0.
//! A slot across a cubic cam (#845). The seam at the round end must not change
//! the pieces, their combined volume or the four edges on each cut face.

use scx_brep::Brep;
use scx_lab::run::run_mode_body;
use scx_lab::{Mode, Point, ScriptError, Value, load};
use scx_num::vector3d::Point3;

const CASE: &str = include_str!("../cases/cam_slot.rhai");

/// At an interior tool plane the cubic meets x at u = +/-sqrt(1 - x/30).
/// Check the rectangle there independently of edge order and orientation.
fn cut_edges(body: &Brep, x: f64) {
    let y = 12.0 * (x / 30.0) * (1.0 - x / 30.0).sqrt();
    let a = Point3::new(x, -y, 0.0);
    let b = Point3::new(x, y, 0.0);
    let c = Point3::new(x, y, 5.0);
    let d = Point3::new(x, -y, 5.0);
    for (p, q) in [(a, b), (b, c), (c, d), (d, a)] {
        let joins = |s: Point3, t: Point3| s.distance(p) <= 1e-5 && t.distance(q) <= 1e-5;
        assert!(
            body.edges().any(|e| {
                let (s, t) = (e.start().point(), e.end().point());
                joins(s, t) || joins(t, s)
            }),
            "missing cut edge from {p:?} to {q:?}"
        );
    }
}

fn check(c: f64, split: &str, twin: bool, pieces: usize, volume: f64) -> Result<(), ScriptError> {
    let mut at = Point::new();
    at.insert("c".into(), Value::Num(c));
    at.insert("split".into(), Value::Text(split.into()));
    if twin {
        at.insert("nurbs".into(), Value::Text("on".into()));
    }
    let case = load(CASE, &at)?;
    for mode in Mode::BOTH {
        let (report, body) = run_mode_body(&case, mode);
        assert!(report.unmet.is_empty(), "{at:?}: {report:?}");
        let body = body.unwrap_or_else(|| unreachable!("{at:?}: {report:?}"));
        assert_eq!(body.lumps().count(), pieces, "{at:?} {mode:?}");
        assert!(
            report
                .volume
                .is_some_and(|(v, err)| (v - volume).abs() + err <= 1e-5),
            "{at:?}: {report:?}"
        );
        for x in [c, c + 6.0] {
            if x > 0.0 && x < 30.0 {
                cut_edges(&body, x);
            }
        }
        if twin {
            let conversion = report
                .nurbs
                .unwrap_or_else(|| unreachable!("no conversion"));
            assert!(
                conversion.exact() && !conversion.promotion,
                "{conversion:?}"
            );
            let [cam, tool] = conversion.inputs.as_slice() else {
                unreachable!("{conversion:?}")
            };
            // The walls and rims were splines. Only the caps and box faces
            // need conversion. The uprights and the box edges stay lines.
            let walls = if split == "on" { 2 } else { 1 };
            assert_eq!((cam.already, cam.exact, cam.curves_left), (walls, 2, walls));
            assert_eq!((tool.already, tool.exact, tool.curves_left), (0, 6, 12));
        }
    }
    Ok(())
}

#[test]
fn the_slot_separates_the_cam_only_between_the_ends() -> Result<(), ScriptError> {
    // Independent section integrals in #845, rounded to six decimal places.
    for (c, pieces, volume) in [
        (-8.0, 1, 960.0),
        (-3.0, 1, 942.611_725),
        (12.0, 2, 707.571_266),
        (22.5, 2, 731.027_831),
        (27.0, 1, 888.659_016),
        (32.0, 1, 960.0),
    ] {
        for split in ["off", "on"] {
            check(c, split, false, pieces, volume)?;
        }
    }
    Ok(())
}

#[test]
fn the_separating_cut_keeps_both_pieces_on_nurbs_inputs() -> Result<(), ScriptError> {
    for split in ["off", "on"] {
        check(12.0, split, true, 2, 707.571_266)?;
    }
    Ok(())
}
