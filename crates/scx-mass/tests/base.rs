// Written for solidcorex. Apache-2.0.
//! A trim that runs along a break line of its surface lands a few roundings to either side of
//! it (PF765). The volume, the area and the first moments hold their closed forms there, the
//! enclosure encloses the volume, and the work is that of the trim on the line.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_brep::op::Scratch;
use scx_brep::record::UseGeom;
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{AngleAxis, AngleLine2, Curve2};
use scx_mass::{MassSpec, RelAccuracy, enclose_volume, face_area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::torus_seat;

const BIG: f64 = 10.0;
const INNER: f64 = 2.0;
const OUTER: f64 = 3.0;

/// The lower half of a torus shell, its outside face over `v` in `[1/2, 1]`: the face's
/// lower trim, along the break line at `1/2`, moved by `ulps` of it and drifting by `drift`
/// ulps a radian.
fn seat(ulps: f64, drift: f64) -> (Brep, FaceId) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let made = torus_seat(&Frame::WORLD, mm(BIG), [mm(INNER), mm(OUTER)], &doc).unwrap();
    let id = made.faces.outside;
    // An ulp of a half, below it and above.
    let ulp = f64::EPSILON / if ulps < 0.0 { 4.0 } else { 2.0 };
    let mut d = made.body.into_draft();
    let mut moved = 0;
    for lp in &mut d.face_mut(id).unwrap().loops {
        for u in &mut lp.uses {
            let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                continue;
            };
            let Curve2::AngleLine(l) = &*curve else {
                continue;
            };
            if l.axis() == AngleAxis::U && l.other() == 0.5 {
                let v = 0.5 + ulps * ulp;
                assert_eq!(v == 0.5, ulps == 0.0);
                *curve = Curve2::AngleLine(
                    AngleLine2::new(l.arcs(), l.axis(), l.start(), l.sense(), v, drift * ulp)
                        .unwrap(),
                );
                moved += 1;
            }
        }
    }
    assert_eq!(moved, 1, "the trim along the line");
    let b = d.finish_unoriented(&doc).map_err(|u| u.cause).unwrap().0;
    (b, id)
}

/// The volume's, the area's and the enclosure's work, each checked against its closed form.
fn measured(ulps: f64, drift: f64) -> [u64; 3] {
    let (b, id) = seat(ulps, drift);
    let what = format!("{ulps} ulps, drift {drift}");
    let acc = RelAccuracy::new(1e-10).unwrap();
    let stop = Stop::new();
    let want = PI * PI * BIG * (OUTER * OUTER - INNER * INNER);

    let mut on_volume = Budget::unlimited();
    let v = volume(&b, acc, &mut Scratch::new(), &mut on_volume, &stop).unwrap();
    assert!((v.value - want).abs() <= v.error, "{what}: {v:?} {want}");
    assert!(v.error <= 1e-9 * want, "{what}: {v:?}");

    let spec = MassSpec::new(acc);
    let mut free = Budget::unlimited();
    let m = mass(&b, &spec, &mut Scratch::new(), &mut free, &stop).unwrap();
    assert!((m.volume - want).abs() <= m.error.volume, "{what}: {m:?}");
    // Half an annulus about the tube's centre, turned about the axis; below the plane.
    // Moments are from `about`.
    let down = -4.0 / 3.0 * PI * BIG * (OUTER * OUTER * OUTER - INNER * INNER * INNER);
    for (got, want, error) in [
        (m.first.x, -m.about.x * want, m.error.first.x),
        (m.first.y, -m.about.y * want, m.error.first.y),
        (m.first.z, down - m.about.z * want, m.error.first.z),
    ] {
        assert!((got - want).abs() <= error, "{what}: {m:?} {want}");
        assert!(error <= 1e-8 * down.abs(), "{what}: {m:?}");
    }

    let mut on_area = Budget::unlimited();
    let face = b.faces().find(|f| f.id() == id).unwrap();
    let a = face_area(face, acc, &mut Scratch::new(), &mut on_area, &stop).unwrap();
    let whole = 2.0 * PI * PI * BIG * OUTER;
    assert!((a.value - whole).abs() <= a.error, "{what}: {a:?} {whole}");

    let mut on_enclosure = Budget::unlimited();
    let width = 1e-9 * want;
    let e = enclose_volume(&b, width, &mut on_enclosure, &stop).unwrap();
    assert!(e.holds(want) && e.width() <= width, "{what}: {e:?} {want}");
    [on_volume.used(), on_area.used(), on_enclosure.used()]
}

/// One, two and eight ulps to either side of the line, along it and drifting (from below,
/// across it): the closed forms hold within the stated errors. A trim along the line takes
/// the work of one on it, within a quarter.
#[test]
fn a_trim_a_few_ulps_off_a_line_holds_its_closed_form() {
    for drift in [0.0, 1.0] {
        let on = measured(0.0, drift);
        for ulps in [-8.0, -2.0, -1.0, 1.0, 2.0, 8.0] {
            let off = measured(ulps, drift);
            for (off, on) in off.into_iter().zip(on) {
                assert!(
                    drift != 0.0 || off * 4 <= on * 5,
                    "{ulps} ulps: work {off}, on the line {on}"
                );
            }
        }
    }
}
