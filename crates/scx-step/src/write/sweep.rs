// Written for solidcorex. Apache-2.0.
//! An extrusion or revolution in a CSG shape representation (issue 705).
//! AP242 takes a swept face here, even when the input swept an area.

use std::sync::Arc;

use super::{Body, Cx, Exchange, Header, Instance, Param, Solid, WriteError, Writer};
use super::{nets, p42, r, s, topology};
use crate::{Resolved, SourceSolid, solids};

/// A sweep and the file that supplies its profile. Keep one shared exchange
/// for all the bodies read from the same file.
#[derive(Clone, Debug, PartialEq)]
pub struct Sweep {
    /// The original construction from [`crate::Built::source_solid`].
    pub source: SourceSolid,
    /// Where its profile and trims are defined.
    pub exchange: Arc<Exchange>,
    /// The representation's units and uncertainty ([`crate::ImportedBody::context`]).
    pub context: Resolved,
}

/// Why the writer did not replace a body's faces with a sweep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepCause {
    /// There is no such part or body.
    NotABody,
    /// The source is not an extrusion or revolution of a planar area or face.
    NotSweep,
    /// A primitive was requested for the same body in the options as well.
    PrimitiveRequested,
    /// Other records can refer to the body's boundary.
    BoundaryNeeded,
    /// The profile or the proposed records could not be verified.
    Unverified,
    /// Rebuilding the records gave a different body, for example after an edit.
    Mismatch,
}

/// Try the entire construction in a fresh section. Only records made here
/// are candidates for the output, never entity numbers or text from the input.
fn trial(
    name: &str,
    sweep: &Sweep,
    uncertainty: f64,
    cx: &mut Cx<'_>,
) -> Result<(Exchange, u64, super::Brep), SweepCause> {
    use SweepCause::Unverified;

    let mut w = Writer::new();
    let mut work = cx.budget();
    let (kind, along, size) = match sweep.source.solid {
        Solid::Extruded {
            direction, depth, ..
        } => (
            "EXTRUDED_FACE_SOLID",
            p42::direction(&mut w, direction),
            depth,
        ),
        // Not the angle the source has written: a whole turn from a rounded degree is a hair
        // off, and a reader could take that for a slit.
        Solid::Revolved { axis, angle, .. } => {
            ("REVOLVED_FACE_SOLID", p42::axis1(&mut w, &axis), angle)
        }
        _ => return Err(SweepCause::NotSweep),
    };
    let along = along.map_err(|_| Unverified)?;
    let sheet = solids::sweep_profile(&sweep.exchange, sweep.source, &sweep.context, cx, &mut work)
        .ok_or(Unverified)?;
    let stopped = || cx.stop.is_set();
    let face = topology::profile(&mut w, &sheet, uncertainty, &mut work, cx.stop, &stopped)
        .ok_or(Unverified)?;
    let item = Instance::simple(kind, vec![s(name), r(face), r(along), Param::Real(size)]);
    let id = w.add_distinct(item).map_err(|_| Unverified)?;
    let ex = Exchange::new(Header::default(), w.finish(None));
    let made = solids::rebuild_sweep(&ex, id, uncertainty, cx, &mut work).ok_or(Unverified)?;
    Ok((ex, id, made))
}

/// Commit exactly the checked records, shifting only their local references.
/// In particular no trial changes the numbering of a fallback file.
pub(super) fn checked(
    w: &mut Writer,
    body: &Body<'_>,
    sweep: &Sweep,
    uncertainty: f64,
    needs_boundary: bool,
    cx: &mut Cx<'_>,
) -> Result<Result<u64, SweepCause>, WriteError> {
    if needs_boundary {
        return Ok(Err(SweepCause::BoundaryNeeded));
    }
    let stopped = || cx.stop.is_set();
    super::scan::go_on(&stopped)?;
    let candidate = trial(body.name, sweep, uncertainty, cx);
    if cx.stop.is_set() {
        return Err(WriteError::Cancelled);
    }
    let (ex, id, made) = match candidate {
        Ok(done) => done,
        Err(cause) => return Ok(Err(cause)),
    };
    if !made.same_content(body.body) {
        return Ok(Err(SweepCause::Mismatch));
    }
    let offset = w.len() as u64;
    for (_, e) in ex.instances() {
        super::scan::go_on(&|| cx.stop.is_set())?;
        w.add_distinct(nets::shifted(e, offset)?)?;
    }
    Ok(Ok(offset + id))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::TAU;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_p21::part42::read::Reader;
    use scx_p21::units::Units;

    use super::*;

    /// An extrusion of the face with the one bound `#20`, and `more`.
    fn file(more: &str) -> Exchange {
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n#5=PLANE('',#4);
#6=FACE_SURFACE('',(#7),#5,.T.);\n#7=FACE_BOUND('',#20,.T.);
#8=EXTRUDED_FACE_SOLID('',#6,#2,5.);\n{more}\nENDSEC;\nEND-ISO-10303-21;\n"
        );
        scx_p21::parse(&text).unwrap().exchange
    }

    /// The profile of `#8` on `limit` units, and those used.
    fn profile_of(ex: &Exchange, limit: u64) -> (Option<Brep>, u64) {
        let context = crate::units::resolve(ex, None, Some(Units::default())).unwrap();
        let solid = Reader::new(ex, context.units).solid(8).unwrap();
        let source = SourceSolid { entity: 8, solid };
        let (doc, mut work) = (Document::default(), Budget::new(limit));
        let made = solids::sweep_profile(
            ex,
            source,
            &context,
            &mut PlainCx::new().cx(&doc),
            &mut work,
        );
        (made, work.used())
    }

    /// A regular polygon of `n` corners: a `POLY_LOOP`, which is one curve.
    fn polygon(n: u32) -> Exchange {
        let list: Vec<String> = (0..n).map(|i| format!("#{}", 100 + i)).collect();
        file(&format!(
            "#20=POLY_LOOP('',({}));\n{}",
            list.join(","),
            corners(n)
        ))
    }

    /// The same of `n` edges on polylines of their own.
    fn lines(n: u32) -> Exchange {
        let uses: Vec<String> = (0..n).map(|i| format!("#{}", 1_000 + i)).collect();
        let edge = |i: u32| {
            let (use_of, vertex, edge, line) = (1_000 + i, 2_000 + i, 3_000 + i, 4_000 + i);
            let (from, next) = (100 + i, (i + 1) % n);
            let (to, end) = (100 + next, 2_000 + next);
            format!(
                "#{use_of}=ORIENTED_EDGE('',*,*,#{edge},.T.);\n#{vertex}=VERTEX_POINT('',#{from});
#{edge}=EDGE_CURVE('',#{vertex},#{end},#{line},.T.);\n#{line}=POLYLINE('',(#{from},#{to}));\n"
            )
        };
        let edges: String = (0..n).map(edge).collect();
        file(&format!(
            "#20=EDGE_LOOP('',({}));\n{edges}{}",
            uses.join(","),
            corners(n)
        ))
    }

    fn corners(n: u32) -> String {
        let corner = |i: u32| {
            let (y, x) = scx_num::fmath::sin_cos(TAU * f64::from(i) / f64::from(n));
            format!(
                "#{}=CARTESIAN_POINT('',({:?},{:?},0.));\n",
                100 + i,
                50. * x,
                50. * y
            )
        };
        (0..n).map(corner).collect()
    }

    /// A long list or curve is paid for before it is read, also where its last entry is missing.
    #[test]
    fn a_long_source_is_paid_for_before_it_is_read() {
        const N: usize = 100_000;
        let list = vec!["#1"; N].join(",");
        let edge = "#20=EDGE_LOOP('',(#21));\n#21=ORIENTED_EDGE('',*,*,#22,.T.);
#22=EDGE_CURVE('',#23,#23,#24,.T.);\n#23=VERTEX_POINT('',#1);\n";
        for (what, more) in [
            ("loop", format!("#20=POLY_LOOP('',({list},#99));")),
            ("polyline", format!("{edge}#24=POLYLINE('',({list},#99));")),
            (
                "spline",
                format!(
                    "{edge}#24=B_SPLINE_CURVE_WITH_KNOTS('',1,({list},#99),.UNSPECIFIED.,.F.,.F.,\
                     (2,2),(0.,1.),.UNSPECIFIED.);"
                ),
            ),
        ] {
            let ex = file(&more);
            let whole = (N / solids::ENTRIES) as u64;
            for limit in [0, 1, 5, whole / 2, whole - 1] {
                let (made, used) = profile_of(&ex, limit);
                assert!(made.is_none() && used > limit, "{what} on {limit}: {used}");
            }
            let (made, used) = profile_of(&ex, u64::MAX);
            assert!(made.is_none() && used >= whole, "{what}: {used}");

            // What is looked at is no more than what was granted.
            let (mut granted, mut asked) = (0, 0);
            let mut each = |entries: usize| {
                asked += 1;
                if granted + entries > 3_000 {
                    let limit = 3_000;
                    let id = 8;
                    return Err(scx_p21::error::Limit::TooManyInstances { id, limit }.into());
                }
                granted += entries;
                Ok(())
            };
            assert!(solids::ahead(&ex, 6, &mut each).is_err());
            assert!(
                granted <= 3_000 && asked < 60,
                "{what}: {granted} in {asked}"
            );
        }
    }

    /// The whole price of a profile is asked for: any less makes none.
    #[test]
    fn a_profile_is_made_on_its_price_and_no_less() {
        let ex = polygon(500);
        let (made, price) = profile_of(&ex, u64::MAX);
        assert!(made.is_some());
        assert!(profile_of(&ex, price).0.is_some());
        for limit in [0, 1, price / 4, price / 2, price - 1] {
            let (made, used) = profile_of(&ex, limit);
            assert!(made.is_none() && used > limit, "{limit} of {price}: {used}");
        }
    }

    /// The face is written use by use, and a long curve point by point: it ends part way where the
    /// grant or the caller ends it.
    #[test]
    fn a_face_that_is_tried_ends_part_way() {
        for (what, ex, uses) in [("lines", lines(500), 500), ("one curve", polygon(500), 1)] {
            let sheet = profile_of(&ex, u64::MAX).0.unwrap();
            // On `limit` units, stopped at the `at`th time it is asked: whether there is a face,
            // the records written, how often it was asked and what was used.
            let tried = |limit: u64, at: u64| {
                let (mut w, mut work, asked) =
                    (Writer::new(), Budget::new(limit), AtomicU64::new(0));
                let stopped = || asked.fetch_add(1, Relaxed) + 1 >= at;
                let stop = Stop::new();
                let face = topology::profile(&mut w, &sheet, 1e-5, &mut work, &stop, &stopped);
                (face.is_some(), w.len(), asked.into_inner(), work.used())
            };
            let (done, all, asked, price) = tried(u64::MAX, u64::MAX);
            assert!(done, "{what}");
            assert!(asked == price && price > 500, "{what}: {asked}, {price}");
            assert!(tried(price, u64::MAX).0, "{what}");
            // The plane alone, until the uses are collected.
            let plane = tried(0, u64::MAX).1;
            assert!(plane < 10, "{what}: {plane}");
            for k in [1, uses] {
                assert_eq!(tried(u64::MAX, k), (false, plane, k, k - 1), "{what}");
                assert_eq!(tried(k - 1, u64::MAX), (false, plane, k, k), "{what}");
            }
            let mut last = plane;
            for k in [price / 2 + uses / 2, price - 1, price] {
                let (done, written, asked, _) = tried(u64::MAX, k);
                assert!(!done && asked == k, "{what} at {k}: {asked}");
                assert!(
                    last < written && written < all,
                    "{what} at {k}: {written} of {all}"
                );
                assert_eq!(tried(k - 1, u64::MAX), (false, written, k, k), "{what}");
                last = written;
            }
        }
    }
}
