// Written for solidcorex. Apache-2.0.
//! The procedural surface of linear extrusion's record (row `PF1510`): a circle extruded
//! askew, an ellipse quarter, a line and a B-spline arch (as a STEP file or a curve sweep
//! makes them) read back as the same procedural surface, to the bit, in binary and in text,
//! and so do their reversals in either direction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_record::{ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, Writer};
use scx_surface::{Extrusion, Procedural, Surface};

fn bin<T: Record>(v: &T) -> Vec<u8> {
    let mut w = Writer::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn txt<T: Record>(v: &T) -> String {
    let mut w = TextWriter::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn from_bin<T: Record>(bytes: &[u8]) -> Result<T, ReadError> {
    let mut r = Reader::new(bytes);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn from_txt<T: Record>(text: &str) -> Result<T, ReadError> {
    let mut r = TextReader::new(text);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn extruded(generator: Curve, range: (f64, f64), along: Vec3, v: (f64, f64)) -> Surface {
    let range = Extent1d::new(range.0, range.1).unwrap();
    let v = Extent1d::new(v.0, v.1).unwrap();
    let e = Extrusion::new(&generator, range, along, v).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(e).unwrap()))
}

/// The quadratic B-spline from (10, 0) over (5, 10) to (0, 0) (the STEP prism's wall).
fn arch() -> Curve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[10.0, 0.0, 0.0], [5.0, 10.0, 0.0], [0.0, 0.0, 0.0]];
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

fn surfaces() -> Vec<(&'static str, Surface)> {
    let circle = Circle::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
    let ellipse = Ellipse::new(
        Frame::new(
            Point3::new(-3.0, 2.0, 1.0),
            Vec3::new(0.1, 0.0, 1.0),
            Vec3::X,
        )
        .unwrap(),
        Length::from_mm(4.0),
        Length::from_mm(2.5),
        Sense::Reversed,
    )
    .unwrap();
    let line = Line::new(Point3::new(1.0, 1.0, 0.0), Vec3::new(2.0, -1.0, 0.0)).unwrap();
    vec![
        (
            "circle askew, whole turn",
            extruded(
                Curve::Circle(circle),
                (0.0, core::f64::consts::TAU),
                Vec3::new(6.0, 0.0, 8.0),
                (0.0, 1.0),
            ),
        ),
        (
            "ellipse quarter",
            extruded(
                Curve::Ellipse(ellipse),
                (0.0, core::f64::consts::FRAC_PI_2),
                Vec3::new(0.0, 0.5, 3.0),
                (-1.0, 2.0),
            ),
        ),
        (
            "line",
            extruded(
                Curve::Line(line),
                (0.0, 2.0),
                Vec3::new(0.0, 0.0, 2.0),
                (0.0, 2.0),
            ),
        ),
        (
            "B-spline arch",
            extruded(arch(), (0.0, 1.0), Vec3::new(0.0, 0.0, 2.0), (0.0, 2.0)),
        ),
    ]
}

fn reversed(s: &Surface, axis: ParamAxis) -> Surface {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    Surface::Procedural(Arc::new(p.reversed(axis).0))
}

/// Each extrusion, and each reversal of it, reads back to the bit and writes the same record
/// again.
#[test]
fn an_extrusion_reads_back_to_the_bit() {
    for (name, s) in surfaces() {
        let u = reversed(&s, ParamAxis::U);
        let v = reversed(&s, ParamAxis::V);
        let uv = reversed(&u, ParamAxis::V);
        for (how, s) in [("as made", s), ("u", u), ("v", v), ("both", uv)] {
            let b = bin(&s);
            let back: Surface = from_bin(&b).unwrap();
            assert_eq!(back, s, "{name} {how}");
            assert_eq!(bin(&back), b, "{name} {how}");
            let t = txt(&s);
            let back: Surface = from_txt(&t).unwrap();
            assert_eq!(back, s, "{name} {how} (text)");
            assert_eq!(txt(&back), t, "{name} {how} (text)");
        }
    }
}

/// Every record that reads is the writer's: each extrusion's record with its reversals
/// restated is refused as not canonical or reads as a face written as that same record.
#[test]
fn every_extrusion_record_that_reads_is_the_writers() {
    let states = ["false false", "true false", "false true", "true true"];
    for (name, s) in surfaces() {
        let t = txt(&s);
        let made = states.iter().find(|f| t.contains(*f)).unwrap();
        for f in states.iter().filter(|f| *f != made) {
            let restated = t.replacen(made, f, 1);
            match from_txt::<Surface>(&restated) {
                Ok(back) => assert_eq!(txt(&back), restated, "{name} {f}"),
                Err(e) => assert!(
                    matches!(
                        e.cause,
                        ReadCause::NonCanonical {
                            record: "extrusion"
                        }
                    ),
                    "{name} {f}: {e:?}"
                ),
            }
        }
    }
}
