// Written for solidcorex. Apache-2.0.
//! What reading walks, counted in points read: a curve or surface that does not read is walked
//! once, however many entities lie on it, and one that was nested too deep is still read from
//! where it is not (row PF12146).

use std::fmt::Write as _;

use super::super::geom::{Associated, Curve};
use super::{MAX_GEOM_DEPTH, Reader};
use crate::exchange::Exchange;
use crate::units::Units;

const MM: Units = Units { len: 1.0, ang: 1.0 };
/// Points in a list whose last one is not in the file.
const LONG: usize = 50;

/// A plane `#5`, a circle on it `#6`, and a 2D spline `#7` of [`LONG`] points and one that is
/// missing; then `more`.
fn file(more: &str) -> Exchange {
    let mut list = String::new();
    let mut points = String::new();
    for k in 0..LONG {
        write!(points, "#{}=CARTESIAN_POINT('',({k}.,0.));", 100 + k).unwrap();
        write!(list, "#{},", 100 + k).unwrap();
    }
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
         #1=CARTESIAN_POINT('',(0.,0.,0.));#2=DIRECTION('',(0.,0.,1.));\
         #3=DIRECTION('',(1.,0.,0.));#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);#5=PLANE('',#4);\
         #6=CIRCLE('',#4,5.);{points}\
         #7=QUASI_UNIFORM_CURVE('',1,({list}#99),.UNSPECIFIED.,.F.,.F.);\
         #8=DEFINITIONAL_REPRESENTATION('',(#7),$);\
         {more}\nENDSEC;\nEND-ISO-10303-21;\n"
    );
    match crate::parse(&text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}\n{text}", e.one_line()),
    }
}

/// The points read for `n` curves `#1000`, `#1001`, ..., each written by `each` from its own
/// thousands: `#1000 + k` and what it lies on from `#2000 + k` up. Whether they read is `reads`.
fn points_read(n: u64, reads: bool, each: impl Fn(u64) -> String) -> usize {
    let ex = file(&(0..n).map(each).collect::<String>());
    let mut reader = Reader::new(&ex, MM);
    for k in 0..n {
        assert_eq!(reader.curve(1000 + k).is_ok(), reads);
    }
    reader.points_read.into_inner()
}

#[test]
fn what_does_not_read_is_walked_once_for_all_that_lie_on_it() {
    let on = |k: u64, item: &str| {
        format!(
            "#{}=SURFACE_CURVE('',#6,(#98,#{}),.CURVE_3D.);{item}",
            1000 + k,
            2000 + k
        )
    };
    // The control: one representation for all pcurves.
    let common = |k: u64| on(k, &format!("#{}=PCURVE('',#5,#8);", 2000 + k));
    // Each pcurve its own representation, of the same curve.
    let own = |k: u64| {
        let (p, r) = (2000 + k, 3000 + k);
        on(
            k,
            &format!("#{p}=PCURVE('',#5,#{r});#{r}=DEFINITIONAL_REPRESENTATION('',(#7),$);"),
        )
    };
    // Each its own trimmed curve of that curve.
    let nested = |k: u64| {
        let (p, r, t) = (2000 + k, 3000 + k, 4000 + k);
        on(
            k,
            &format!(
                "#{p}=PCURVE('',#5,#{r});#{r}=DEFINITIONAL_REPRESENTATION('',(#{t}),$);\
                 #{t}=TRIMMED_CURVE('',#7,(0.),(1.),.T.,.PARAMETER.);"
            ),
        )
    };
    // Each its own surface swept from the curve, read in space.
    let swept = |k: u64| {
        on(
            k,
            &format!("#{}=SURFACE_OF_REVOLUTION('',#7,#4);", 2000 + k),
        )
    };
    // The curve in space itself is bad: each curve on it is refused.
    let bad = |k: u64| format!("#{}=SURFACE_CURVE('',#7,(#5),.CURVE_3D.);", 1000 + k);
    let cases: [(bool, &dyn Fn(u64) -> String); 5] = [
        (true, &common),
        (true, &own),
        (true, &nested),
        (true, &swept),
        (false, &bad),
    ];
    for (k, (reads, each)) in cases.into_iter().enumerate() {
        // The long list, and at most the points of the circle and of the plane.
        let once = points_read(1, reads, each);
        assert!((LONG..=LONG + 3).contains(&once), "{k}: {once}");
        assert_eq!(points_read(40, reads, each), once, "{k}");
    }
}

/// A curve can fail in the plane and read in space, or fail in one surface's parameters and read
/// in another's: neither answers for the other, whichever comes first.
#[test]
fn a_failure_is_of_the_space_it_was_read_in() {
    // Points of three coordinates are none of the plane.
    let ex = file(
        "#20=QUASI_UNIFORM_CURVE('',1,(#1,#21),.UNSPECIFIED.,.F.,.F.);\
         #21=CARTESIAN_POINT('',(1.,0.,0.));\
         #22=DEFINITIONAL_REPRESENTATION('',(#20),$);#23=PCURVE('',#5,#22);",
    );
    for plane_first in [true, false] {
        let mut reader = Reader::new(&ex, MM);
        if plane_first {
            assert!(reader.pcurve(23).is_err());
        }
        assert!(reader.curve(20).is_ok());
        assert!(reader.pcurve(23).is_err());
    }
    // A circle in a plane's lengths is none in a cylinder's angles and lengths.
    let ex = file(
        "#20=CARTESIAN_POINT('',(0.,0.));#21=AXIS2_PLACEMENT_2D('',#20,$);\
         #22=CIRCLE('',#21,1.);#23=DEFINITIONAL_REPRESENTATION('',(#22),$);\
         #24=PCURVE('',#5,#23);#25=CYLINDRICAL_SURFACE('',#4,5.);#26=PCURVE('',#25,#23);",
    );
    let inches = Units {
        len: 25.4,
        ang: 1.0,
    };
    for order in [[24, 26], [26, 24]] {
        let mut reader = Reader::new(&ex, inches);
        for id in order {
            assert_eq!(reader.pcurve(id).is_ok(), id == 24);
        }
    }
}

/// Trimmed curves of trimmed curves, `#1000` the outermost and each next one on `#1001`, ...,
/// `n` of them, the last on `on`.
fn chain(n: usize, on: u64) -> String {
    let mut out = String::new();
    for k in 0..n {
        let basis = if k + 1 == n { on } else { 1001 + k as u64 };
        write!(
            out,
            "#{}=TRIMMED_CURVE('',#{basis},(0.),(1.),.T.,.PARAMETER.);",
            1000 + k
        )
        .unwrap();
    }
    out
}

#[test]
fn what_was_nested_too_deep_reads_from_less_deep() {
    let ex = file(&chain(MAX_GEOM_DEPTH + 1, 6));
    let mut reader = Reader::new(&ex, MM);
    for _ in 0..2 {
        assert!(reader.curve(1000).is_err());
    }
    assert!(reader.curve(1001).is_ok());
    // What it lies on has been read now.
    assert!(reader.curve(1000).is_ok());

    // The curve on two surfaces reads at the end of the chain, and what is under one of the
    // surfaces is past the limit there.
    let ex = file(&format!(
        "{}#20=SURFACE_CURVE('',#6,(#21,#5),.CURVE_3D.);\
         #21=OFFSET_SURFACE('',#22,1.,.F.);#22=OFFSET_SURFACE('',#5,1.,.F.);",
        chain(MAX_GEOM_DEPTH - 1, 20)
    ));
    let mut reader = Reader::new(&ex, MM);
    assert!(reader.curve(1000).is_ok());
    assert!(reader.unread_associated().contains(&21));
    let curve = reader.curve(20).unwrap();
    let Curve::SurfaceCurve { associated, .. } = &*curve else {
        panic!("{curve:?}")
    };
    assert!(
        associated
            .iter()
            .all(|a| matches!(a, Associated::Surface(_))),
        "{associated:?}"
    );
    assert!(reader.unread_associated().is_empty());
}
