// Written for solidcorex. Apache-2.0.
//! The one section two links share past a sharp side edge (row `PF10124`): which of the two owns
//! it, where the other one stands on it, and whether that one's second trace came to it.

use scx_brep::VertexId;
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::{Piece, Spine};

use crate::TraceError;

/// A joint joined across a sharp side edge: the first link, its end there, the second, its end
/// there, and the vertex.
pub(super) type CutAt = (usize, usize, usize, usize, VertexId);

/// Which link of a [`CutAt`] owns the section there, and its end; and the link that runs on to it,
/// with its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Owned {
    pub(super) own: usize,
    pub(super) oe: usize,
    pub(super) other: usize,
    pub(super) xe: usize,
}

/// The owner of each cut, read once: the second link where `second_owns` says so, else the first.
/// Each reading looks through up to `marked` of the chain's vertices, and is paid for and polled
/// before it is made, whatever it answers.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn owners(
    cuts: &[CutAt],
    marked: usize,
    mut second_owns: impl FnMut(CutAt) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Owned>, TraceError> {
    let work = 1 + marked as u64 / 16;
    let mut owned = Vec::new();
    for &at in cuts {
        stop.check()?;
        budget.charge(work)?;
        let (first, fe, second, se, _) = at;
        owned.push(if second_owns(at) {
            Owned {
                own: second,
                oe: se,
                other: first,
                xe: fe,
            }
        } else {
            Owned {
                own: first,
                oe: fe,
                other: second,
                xe: se,
            }
        });
    }
    Ok(owned)
}

/// The section a link shares at one of its ends, kept on that link.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Shared {
    /// The cut, by its place in the list of them.
    pub(super) cut: usize,
    pub(super) vertex: VertexId,
    /// The piece of the link's spine the section was read on, and its station there. It holds on
    /// that piece and no other.
    pub(super) piece: Piece,
    pub(super) station: f64,
}

/// The sections a link shares, by its ends.
pub(super) type Shares = [Option<Shared>; 2];

/// The piece `spine` runs on along past its end `end`.
pub(super) fn piece_past(spine: &Spine, end: usize) -> Option<&Piece> {
    if end == 0 {
        spine.before().last()
    } else {
        spine.after().last()
    }
}

/// The link traced again to the sections it shares, `made`, where it came to them: its spine
/// (`spine`) carries at each such end the very piece the section was read on. `None`, and the
/// sections given up, where it does not, or where one of those pieces could not be made in the
/// trace ([`TraceError::JoinUncrossed`] at that vertex): the link is then cut on the sections'
/// planes.
///
/// # Errors
///
/// Any other error of the trace.
pub(super) fn brought<R>(
    made: Result<R, TraceError>,
    spine: impl Fn(&R) -> &Spine,
    shares: &mut Shares,
) -> Result<Option<R>, TraceError> {
    let made = match made {
        Ok(new) => shares
            .iter()
            .enumerate()
            .all(|(end, s)| {
                s.as_ref()
                    .is_none_or(|s| piece_past(spine(&new), end) == Some(&s.piece))
            })
            .then_some(new),
        Err(TraceError::JoinUncrossed { vertex, .. })
            if shares.iter().flatten().any(|s| s.vertex == vertex) =>
        {
            None
        }
        Err(e) => return Err(e),
    };
    #[cfg(test)]
    let made = made.filter(|_| {
        !(shares.iter().any(Option::is_some) && tests::forced(tests::Force::AnotherPiece))
    });
    if made.is_none() {
        *shares = [None, None];
    }
    Ok(made)
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::{Mutex, PoisonError};
    use std::thread::{ThreadId, current};

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId, EdgeShape};
    use scx_check::{Class, Scope};
    use scx_curve::{Curve, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::super::{RunOn, or_kept};
    use super::*;
    use crate::{BlendAsk, Chamfer, Size};

    /// A way a second trace fails to come to the section it was asked to.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub(in super::super) enum Force {
        /// The piece that takes the fold in is not made in the trace.
        Unmade,
        /// The trace stands on another piece than the section was read on.
        AnotherPiece,
    }

    /// A failure forced on the traces of one thread, and how often it was.
    struct Forced {
        of: ThreadId,
        way: Force,
        hits: usize,
    }

    static FORCED: Mutex<Option<Forced>> = Mutex::new(None);

    /// Whether `way` is forced on this thread, counted.
    pub(in super::super) fn forced(way: Force) -> bool {
        let mut on = FORCED.lock().unwrap_or_else(PoisonError::into_inner);
        match on.as_mut() {
            Some(f) if f.of == current().id() && f.way == way => {
                f.hits += 1;
                true
            }
            _ => false,
        }
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The bar of `tests/chamfer_joins_past_a_short_edge.rs`: a short edge of 0.6 into a round of
    /// 3.2 met `fold` off tangent, the top climbing by `lean` along the short edge.
    fn bar(fold: f64, lean: f64) -> Brep {
        let p = Point2::new;
        let doc = Document::default();
        let prism = |segs, frame: &Frame, long| {
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            made::extrude(&region, frame, Span::new(mm(0.0), mm(long)), &doc)
                .unwrap()
                .body
        };
        let c = p(20.0 - 3.2 * fmath::cos(fold), 0.6 + 3.2 * fmath::sin(fold));
        let back = c.y + 3.2;
        let plan = vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 0.6)),
            Segment::arc(c, p(20.0, 0.6), p(c.x, back), Sense::Forward),
            Segment::line(p(c.x, back), p(0.0, back)),
            Segment::line(p(0.0, back), p(0.0, 0.0)),
        ];
        let up = |y: f64| 10.0 + y * fmath::tan(lean);
        let under = vec![
            Segment::line(p(-5.0, -5.0), p(12.0, -5.0)),
            Segment::line(p(12.0, -5.0), p(12.0, up(12.0))),
            Segment::line(p(12.0, up(12.0)), p(-5.0, up(-5.0))),
            Segment::line(p(-5.0, up(-5.0)), p(-5.0, -5.0)),
        ];
        let side = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let (tall, under) = (prism(plan, &Frame::WORLD, 20.0), prism(under, &side, 40.0));
        let mut cx = PlainCx::new();
        boolean(&tall, &under, BooleanOp::Intersect, &mut cx.cx(&doc))
            .unwrap()
            .body
    }

    /// What a chamfer of 0.9 along the bar's rim comes to with `force`: the refusal's name, or
    /// whether the full check finds a clean solid with nothing open; and how often it was forced.
    fn chamfered(
        fold: f64,
        lean: f64,
        force: Option<Force>,
    ) -> (Result<bool, &'static str>, usize) {
        let b = bar(fold, lean);
        let edges: Vec<EdgeId> = b
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let mid = curve.point(interval.mid());
                    let high = |t| curve.point(t).z > 5.0;
                    high(interval.min()) && high(interval.max()) && mid.y > 1e-6 && mid.x > 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), 3);
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(0.9))),
            section: Section::Chord,
        };
        let (doc, mut cx) = (Document::default(), PlainCx::new());
        *FORCED.lock().unwrap() = force.map(|way| Forced {
            of: current().id(),
            way,
            hits: 0,
        });
        let made = crate::blend(&b, &[ask], &mut cx.cx(&doc));
        let hits = FORCED.lock().unwrap().take().map_or(0, |f| f.hits);
        let made = match made {
            Ok(made) => {
                let body = &made.done.body;
                let r = scx_check::check(body, &mut cx.cx(&doc), Scope::Full).unwrap();
                Ok(r.class == Class::Solid && r.list.is_empty() && r.undecided.is_empty())
            }
            Err(e) => Err(e.name()),
        };
        (made, hits)
    }

    /// Where the second trace does not come to the shared section, whichever way, the link is cut on
    /// the section's plane, as with no second trace: a clean solid where its own edge carried on
    /// misses the section by 1.3e-7, and a refusal by name where it misses it by 5.1e-5. Unforced,
    /// both build.
    #[test]
    fn a_trace_that_does_not_come_to_the_section_is_cut_on_its_plane() {
        for lean in [-0.001, 0.02] {
            assert_eq!(chamfered(3e-7, lean, None), (Ok(true), 0));
        }
        for way in [Force::Unmade, Force::AnotherPiece] {
            let (near, hits) = chamfered(3e-7, -0.001, Some(way));
            assert_eq!(near, Ok(true), "{way:?}");
            assert!(hits > 0, "{way:?}");
            let (far, hits) = chamfered(3e-7, 0.02, Some(way));
            assert_eq!(far, Err("blend_rib"), "{way:?}");
            assert!(hits > 0, "{way:?}");
        }
    }

    fn vertices(b: &Brep) -> [VertexId; 2] {
        let mut v = b.vertices().map(scx_brep::Vertex::id);
        [v.next().unwrap(), v.next().unwrap()]
    }

    /// A trace that came to the section keeps it; one on another piece, or one whose piece was not
    /// made, gives it up; any other refusal is the answer.
    #[test]
    fn a_section_is_kept_only_on_the_piece_it_was_read_on() {
        let b = bar(0.0, 0.0);
        let [v, w] = vertices(&b);
        let edge = b.edges().next().unwrap().id();
        let line = |x: f64| {
            let d = Vec3::new(x, 1.0, 0.0);
            Curve::Line(Line::new(Point3::ORIGIN, d).unwrap())
        };
        let on = |x: f64| {
            Spine::from(line(0.0))
                .joined(true, 0.0, line(x), 0.0, true, 1e-12)
                .unwrap()
        };
        let shares = |s: &Spine| -> Shares {
            let piece = piece_past(s, 1).unwrap().clone();
            let station = piece.t(0.5);
            let at = Shared {
                cut: 7,
                vertex: v,
                piece,
                station,
            };
            [None, Some(at)]
        };
        let (kept, other) = (on(1e-5), on(2e-5));
        let mut s = shares(&kept);
        assert_eq!(
            brought(Ok(kept.clone()), |r| r, &mut s).unwrap(),
            Some(kept.clone())
        );
        assert_eq!(s, shares(&kept));
        assert_eq!(brought(Ok(other), |r| r, &mut s).unwrap(), None);
        assert_eq!(s, [None, None]);

        let onto = RunOn::AcrossTo {
            to: 0.5,
            reach: 0.9,
        };
        let unmade = |v| or_kept(None, kept.clone(), onto, edge, Some(v));
        let mut s = shares(&kept);
        assert_eq!(brought(unmade(v), |r| r, &mut s).unwrap(), None);
        assert_eq!(s, [None, None]);
        let mut s = shares(&kept);
        assert!(matches!(
            brought(unmade(w), |r| r, &mut s),
            Err(TraceError::JoinUncrossed { vertex, .. }) if vertex == w
        ));
        assert!(matches!(
            brought(Err::<Spine, _>(TraceError::Stopped), |r| r, &mut s),
            Err(TraceError::Stopped)
        ));
        assert_eq!(s, shares(&kept));
        let as_it_is = or_kept(None, kept.clone(), RunOn::Across, edge, Some(v));
        assert_eq!(as_it_is.unwrap(), kept);
    }

    /// Each cut's owner is read once and paid for first, the ones that answer no too: the last of
    /// 4,096 is found after 4,096 readings, a grant short of them stops where it runs out, and a
    /// stop before the first.
    #[test]
    fn the_owners_of_many_cuts_are_read_once_and_paid_for() {
        const N: usize = 4096;
        let b = bar(0.0, 0.0);
        let [v, w] = vertices(&b);
        let cuts: Vec<CutAt> = (0..N)
            .map(|k| (k, 1, k + 1, 0, if k + 1 == N { w } else { v }))
            .collect();
        let run = |marked: usize, limit: u64, stop: &Stop| {
            let (mut read, mut budget) = (0, Budget::new(limit));
            let is_late = |at: CutAt| {
                read += 1;
                at.4 == w
            };
            let got = owners(&cuts, marked, is_late, &mut budget, stop);
            (got, read, budget.used())
        };
        let (got, read, used) = run(0, u64::MAX, &Stop::new());
        let got = got.unwrap();
        assert_eq!((got.len(), read, used), (N, N, N as u64));
        let first = |k| Owned {
            own: k,
            oe: 1,
            other: k + 1,
            xe: 0,
        };
        assert!(
            got.iter()
                .take(N - 1)
                .enumerate()
                .all(|(k, o)| *o == first(k))
        );
        let late = Owned {
            own: N,
            oe: 0,
            other: N - 1,
            xe: 1,
        };
        assert_eq!(got.last(), Some(&late));
        // the search through 160 marked vertices is in the price
        assert_eq!(run(160, u64::MAX, &Stop::new()).2, 11 * N as u64);
        for grant in [0, 1, 1000, N as u64 - 1] {
            let (got, read, _) = run(0, grant, &Stop::new());
            assert!(got.is_err(), "{grant}");
            assert_eq!(read as u64, grant);
        }
        let stop = Stop::new();
        stop.set();
        let (got, read, used) = run(0, u64::MAX, &stop);
        assert!(matches!(got, Err(TraceError::Stopped)));
        assert_eq!((read, used), (0, 0));
    }
}
