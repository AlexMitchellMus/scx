// Written for solidcorex. Apache-2.0.
//! PF10078 (1348S): an edge whose record the loops writer raised past the coincidence, by the
//! writer's own reading of it, is remembered as raised for the next face it is written on.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FitCause, FittedUse, PcurveWriteError,
    UseGeom, VertexRecord,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Bracket, Surface};
use scx_testkit::bodies::made::block;

use super::{Build, found_off, record_off};
use crate::error::{BooleanError, BooleanUnsupported};
use crate::geom::{Operands, Side};

const T: f64 = 1e-5;

fn knots() -> KnotVector {
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
}

/// The unit square at the height `z`, as a net.
fn flat(z: f64) -> Surface {
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
    let net = Net::new(2, 2, points.map(|[x, y]| [x, y, z]).to_vec()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(), knots(), net, None).unwrap(),
    ))
}

/// A line `T` over the square at height 0, its first end `0.1 T` over a merged point.
fn edge(build: &mut Build<'_>) -> EdgeId {
    let ends = [(0.2, 0.9 * T), (0.8, T)].map(|(y, z)| {
        let at = VertexRecord::new(Point3::new(0.5, y, z));
        build.draft.add_vertex(at).unwrap()
    });
    build.merged.insert(ends[0], 0.0);
    let poles = vec![[0.5, 0.2, T], [0.5, 0.8, T]];
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), poles, None).unwrap())),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    build.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

/// The writer reads the edge a hair past the coincidence, the search proves it within: the record
/// takes the reading. On the next face, the coincidence itself off it, no search tells the edge: refused,
/// where one that came with the same record is left to it and owes the proof.
#[test]
fn a_record_the_writers_reading_raised_admits_no_untold_edge_on_the_next_face() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let ops = Operands {
        a: &made.body,
        b: &made.body,
    };
    let (side, f) = (Side::A.operand(), made.faces.top);
    let stop = Stop::new();
    for raised in [true, false] {
        let mut build = Build::new(ops, doc, Proofs::Sample);
        let e = edge(&mut build);
        let free = &mut Budget::unlimited();
        let allowed = build.allowed(e, side, f, free, &stop).unwrap();
        let miss = allowed.within + 0.01 * T;
        assert!(T <= allowed.within && miss < allowed.most(), "{allowed:?}");
        if raised {
            let write = |d: &Draft, _: &_, _: &mut _| {
                if d.edge(e).unwrap().accuracy().is_none() {
                    Err(PcurveWriteError::OffSurface {
                        edge: e,
                        at: 0.5,
                        miss,
                    })
                } else {
                    Ok(())
                }
            };
            let budget = &mut Budget::new(1 << 20);
            build
                .write_loops(&flat(0.0), side, f, budget, &stop, write)
                .unwrap();
        } else {
            build.record_gap(e, miss).unwrap();
        }
        let states =
            |build: &Build<'_>| -> Recorded { *build.draft.edge(e).unwrap().accuracy().unwrap() };
        assert_eq!(
            states(&build).acc,
            Accuracy::new(Length::from_mm(miss)).unwrap()
        );
        let within = build.allowed(e, side, f, free, &stop).unwrap().within;
        let u = EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(0.5, 0.5)));
        let fit = FittedUse {
            edge: e,
            bound: 2.0 * T,
            proved: false,
            deferred: false,
            fits: 1,
            raise: None,
        };
        let budget = &mut Budget::new(1 << 20);
        let next = flat(T - within);
        let got = build.record_left((side, f), [&u], &[fit], &next, budget, &stop);
        if raised {
            let refused = BooleanUnsupported::Pcurve {
                operand: side,
                face: f,
            };
            assert_eq!(got, Err(BooleanError::Unsupported(refused)));
            assert_eq!(states(&build).basis, Basis::Measured);
        } else {
            assert_eq!(got, Ok(()));
            assert_eq!(states(&build).basis.owed(), Some(Owed::OtherWallGap));
        }
    }
}

/// The fitted edges are read once for all the uses, a unit each, and not at all on a plane.
#[test]
fn the_fitted_edges_are_read_once_and_charged() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let ops = Operands {
        a: &made.body,
        b: &made.body,
    };
    let at = (Side::A.operand(), made.faces.top);
    let mut build = Build::new(ops, doc, Proofs::Sample);
    let e = edge(&mut build);
    let uses = vec![EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(0.5, 0.5))); 50];
    let fitted = vec![
        FittedUse {
            edge: e,
            bound: 0.0,
            proved: true,
            deferred: false,
            fits: 0,
            raise: None,
        };
        40
    ];
    let plane = made.body.face(made.faces.top).unwrap().surface().clone();
    for (surface, work) in [(flat(0.0), 40), (plane, 0)] {
        let stop = Stop::new();
        let mut budget = Budget::new(work);
        let got = build.record_left(at, &uses, &fitted, &surface, &mut budget, &stop);
        assert_eq!((got, budget.used()), (Ok(()), work));
        if work > 0 {
            let got = build.record_left(at, &uses, &fitted, &surface, &mut Budget::new(39), &stop);
            assert_eq!(got, Err(BooleanError::Exhausted { limit: 39 }));
            stop.set();
            let got = build.record_left(at, &uses, &fitted, &surface, &mut Budget::new(40), &stop);
            assert_eq!(got, Err(BooleanError::Cancelled));
        }
    }
}

/// PF11658: the fitter's refusal of an edge off a net says what the exact writer's says of one
/// off a plane. Within the coincidence of the two the edge takes its certified distance as its
/// record and is written again; past it the refusal stands, and the edge keeps no record.
#[test]
fn an_edge_the_fitter_finds_off_a_net_is_recorded_as_one_off_a_plane_is() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let ops = Operands {
        a: &made.body,
        b: &made.body,
    };
    let (side, f) = (Side::A.operand(), made.faces.top);
    let stop = Stop::new();
    for (off, taken) in [(0.9 * T, true), (3.0 * T, false)] {
        let mut build = Build::new(ops, doc, Proofs::Prove);
        let e = edge(&mut build);
        let write = |d: &Draft, _: &_, _: &mut _| {
            if d.edge(e).unwrap().accuracy().is_some() {
                return Ok(());
            }
            Err(PcurveWriteError::Fit {
                edge: e,
                cause: FitCause::OffSurface {
                    bracket: Bracket::new(0.5 * off, 1.1 * off).unwrap(),
                },
            })
        };
        let budget = &mut Budget::new(1 << 20);
        let got = build.write_loops(&flat(T - off), side, f, budget, &stop, write);
        let has = build.draft.edge(e).unwrap().accuracy().copied();
        if taken {
            assert_eq!(got, Ok(()));
            let has = has.unwrap();
            assert_eq!(has.basis, Basis::Measured);
            let mm = has.acc.length().mm();
            assert!((off..=off + T / 32.0).contains(&mm), "{mm} for {off}");
        } else {
            assert!(got.is_err(), "{off} off is past the coincidence");
            assert_eq!(has, None);
        }
    }
}

/// PF11658: what a writer says of the edge only starts the enquiry. A real gap of three times the
/// allowance is refused by its own measurement though the fitter's lower bound is half of it, by both
/// writers' ways; a gap of half the allowance is recorded.
#[test]
fn a_fitters_wide_bracket_records_nothing_the_measurement_refuses() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let ops = Operands {
        a: &made.body,
        b: &made.body,
    };
    let (side, f) = (Side::A.operand(), made.faces.top);
    let stop = Stop::new();
    for (off, taken) in [(3.0 * T, false), (0.5 * T, true)] {
        let surface = flat(T - off);
        let fresh = || {
            let mut build = Build::new(ops, doc, Proofs::Prove);
            let e = edge(&mut build);
            // no end raises what is allowed
            build.merged.clear();
            (build, e)
        };
        let told = |e: EdgeId| PcurveWriteError::Fit {
            edge: e,
            cause: FitCause::OffSurface {
                bracket: Bracket::new(0.5 * T, 3.0 * T).unwrap(),
            },
        };
        let has = |build: &Build<'_>, e: EdgeId| {
            let own = build.draft.edge(e).unwrap().accuracy().copied();
            own.map(|r| r.acc.length().mm())
        };
        // the imprint's writer
        let (mut build, e) = fresh();
        let write = |d: &Draft, _: &_, _: &mut _| match d.edge(e).unwrap().accuracy() {
            Some(_) => Ok(()),
            None => Err(told(e)),
        };
        let budget = &mut Budget::new(1 << 20);
        let got = build.write_loops(&surface, side, f, budget, &stop, write);
        assert_eq!(got.is_ok(), taken, "{off}: {got:?}");
        assert_eq!(has(&build, e).is_some(), taken);
        // the splice's
        let (mut build, e) = fresh();
        let (at, miss) = found_off(&told(e)).unwrap();
        assert_eq!((at, miss), (e, 0.5 * T));
        let got = record_off(
            ops,
            &mut build.draft,
            (e, miss),
            &surface,
            (side, f),
            T,
            &mut Budget::new(1 << 20),
            &stop,
        );
        assert_eq!(got, Ok(taken), "{off}");
        let mm = has(&build, e);
        assert_eq!(mm.is_some(), taken);
        assert!(
            mm.is_none_or(|mm| (off..=off + T / 32.0).contains(&mm)),
            "{mm:?}"
        );
    }
}

/// PF11658: a grant that ends anywhere before the answer, in the walk of the rim or in the search, and a
/// stop, say so. None is read as a distance, and the edge keeps no record.
#[test]
fn a_search_cut_short_is_no_measurement() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
    let ops = Operands {
        a: &made.body,
        b: &made.body,
    };
    let (side, f) = (Side::A.operand(), made.faces.top);
    let surface = flat(0.1 * T);
    let run = |limit: u64, stop: &Stop| {
        let mut build = Build::new(ops, doc, Proofs::Prove);
        let e = edge(&mut build);
        let write = |d: &Draft, _: &_, _: &mut _| match d.edge(e).unwrap().accuracy() {
            Some(_) => Ok(()),
            None => Err(PcurveWriteError::Fit {
                edge: e,
                cause: FitCause::OffSurface {
                    bracket: Bracket::new(0.5 * T, 3.0 * T).unwrap(),
                },
            }),
        };
        let mut budget = Budget::new(limit);
        let got = build.write_loops(&surface, side, f, &mut budget, stop, write);
        let kept = build.draft.edge(e).unwrap().accuracy().is_some();
        (got, kept, budget.used())
    };
    let go = Stop::new();
    let (got, kept, used) = run(1 << 20, &go);
    assert_eq!((got, kept), (Ok(()), true));
    // two control points and the four uses of the rim, then the search
    assert!(used > 6 + 1, "{used}");
    for limit in (0..used)
        .step_by(usize::try_from(used / 500 + 1).unwrap())
        .chain([5, 6, used - 1])
    {
        let (got, kept, _) = run(limit, &go);
        assert_eq!((got, kept), (Err(BooleanError::Exhausted { limit }), false));
    }
    let stopped = Stop::new();
    stopped.set();
    let (got, kept, _) = run(1 << 20, &stopped);
    assert_eq!((got, kept), (Err(BooleanError::Cancelled), false));
}
