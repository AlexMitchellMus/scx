// Written for solidcorex. Apache-2.0.
//! Row PF13422 (issue #4144): a wall beside a flat end, with a shallow groove between them and a crest
//! past the groove that stands out beyond the flat. The wall moved out by more than the groove is deep
//! no longer meets the flat near its edge. It was closed at the meeting past the crest, which was gone
//! without a word. That move is refused by name. The flat moved in as far is another matter: the wall stays
//! where it is and the part is cut off flat, crest and all (issue #3743).
//!
//! **Volume.** By hand: the wall's profile is a cubic Bezier curve moved along its normal, met with the
//! two ends by Newton's method from the old corner, and the body holds the integral of the section's
//! area over the height along it (Simpson's rule). No kernel gives any part of it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_local::GapCause;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type Bezier = [[f64; 2]; 4];

/// Radius and height. From the flat's rim at (9, 0) the wall rises 0.009, comes down through the flat's
/// plane at 9.29 to a crest 0.76 below it, and passes the plane again at 12.50.
const SHALLOW: Bezier = [[9.0, 0.0], [11.0, 0.25], [12.0, -5.0], [16.0, 9.0]];
/// As [`SHALLOW`], the groove 0.12 deep.
const DEEPER: Bezier = [[9.0, 0.0], [11.0, 1.0], [12.0, -5.0], [16.0, 9.0]];
/// It rises to 1.03 and comes down to 0.37 above the flat's plane and rises again: a dip, and no crest.
const DIP: Bezier = [[9.0, 0.0], [12.0, 4.0], [13.0, -6.0], [16.0, 9.0]];

/// How the profile makes a solid: turned about the axis, turned as the wall of a hole through a ring of
/// radius 30 (the profile's radius counted in from there), drawn 5 along, or drawn up to a side that leans:
/// 5 long less 0.3 of the radius.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Made {
    Turned,
    Hole,
    Drawn,
    Leaning,
}

fn cx_run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The part with its seam turned by `seam` from the x axis, its flat ends across the z axis.
fn part(made: Made, p: &Bezier, seam: f64) -> Brep {
    let at = |[r, z]: [f64; 2]| match made {
        Made::Hole => Point2::new(30.0 - r, z),
        _ => Point2::new(r, z),
    };
    let far = if made == Made::Hole { 30.0 } else { 0.0 };
    let [a, b, c, d] = p.map(at);
    let (top, foot) = (Point2::new(far, p[3][1]), Point2::new(far, p[0][1]));
    let sides = vec![
        Segment::Cubic {
            start: a,
            c1: b,
            c2: c,
            end: d,
        },
        Segment::line(d, top),
        Segment::line(top, foot),
        Segment::line(foot, a),
    ];
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(sin, -cos, 0.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    cx_run(Proofs::Sample, |cx| {
        if matches!(made, Made::Drawn | Made::Leaning) {
            let span = |a, b| scx_make::Span::new(Length::from_mm(a), Length::from_mm(b));
            let drawn = scx_make::extrude(&region, &frame, span(0.0, 5.0), cx)
                .unwrap()
                .body;
            if made == Made::Drawn {
                return drawn;
            }
            let (x, along) = (frame.x().as_vec(), frame.z().as_vec());
            let over = Frame::new(frame.origin(), x.cross(along), x).unwrap();
            let at = [(-1.0, 5.3), (20.0, -1.0), (20.0, 6.0), (-1.0, 6.0)];
            let at = at.map(|(r, w)| Point2::new(r, w));
            let sides = [(0, 1), (1, 2), (2, 3), (3, 0)].map(|(i, j)| Segment::line(at[i], at[j]));
            let tool = Region::new(sides.to_vec(), vec![], cx.doc.resolution()).unwrap();
            let tool = scx_make::extrude(&tool, &over, span(-20.0, 20.0), cx).unwrap();
            let cut = scx_boolean::BooleanOp::Subtract;
            scx_boolean::boolean(&drawn, &tool.body, cut, cx)
                .unwrap()
                .body
        } else {
            let whole = scx_make::Turn::Full;
            scx_make::revolve(&region, &frame, whole, cx).unwrap().body
        }
    })
}

fn wall(body: &Brep) -> FaceId {
    let bent =
        |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_));
    body.faces().find(bent).unwrap().id()
}

/// The flat end at height 0.
fn flat(body: &Brep) -> FaceId {
    let at_foot = |f: &scx_brep::Face<'_>| {
        f.uses().all(|u| {
            let ends = body.edge(u.record().edge).unwrap().ends();
            ends.iter()
                .all(|&v| body.vertex(v).unwrap().point().z.abs() < 1e-9)
        })
    };
    let is_flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_)) && at_foot(f);
    body.faces().find(is_flat).unwrap().id()
}

/// The profile moved out by `d`, at `t`.
fn moved(p: &Bezier, d: f64, t: f64) -> [f64; 2] {
    let s = 1.0 - t;
    let at = |i: usize| {
        s * s * s * p[0][i] + 3.0 * s * t * (s * p[1][i] + t * p[2][i]) + t * t * t * p[3][i]
    };
    let rate = |i: usize| {
        s * s * (p[1][i] - p[0][i])
            + 2.0 * s * t * (p[2][i] - p[1][i])
            + t * t * (p[3][i] - p[2][i])
    };
    let (x, z) = (rate(0), rate(1));
    let l = fmath::hypot(x, z);
    [at(0) + d * z / l, at(1) - d * x / l]
}

/// How fast the moved profile rises at `t`.
fn rise(p: &Bezier, d: f64, t: f64) -> f64 {
    let step = 1e-6;
    (moved(p, d, t + step)[1] - moved(p, d, t - step)[1]) / (2.0 * step)
}

/// The integral of the section's area over the height along the moved profile.
fn swept(made: Made, p: &Bezier, d: f64, [from, to]: [f64; 2]) -> f64 {
    let area = |r: f64| match made {
        Made::Turned => PI * r * r,
        Made::Hole => PI * r * (60.0 - r),
        Made::Drawn => 5.0 * r,
        Made::Leaning => 5.0 * r - 0.15 * r * r,
    };
    let n = 4000;
    let part = |i: u32| {
        let t = from + (to - from) * f64::from(i) / f64::from(n);
        let weight = match i {
            0 => 1.0,
            _ if i == n => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        weight * area(moved(p, d, t)[0]) * rise(p, d, t)
    };
    (0..=n).map(part).sum::<f64>() * (to - from) / (3.0 * f64::from(n))
}

/// Where the moved profile comes to the height `z`, looked for from `t`.
fn meet(p: &Bezier, d: f64, mut t: f64, z: f64) -> f64 {
    for _ in 0..60 {
        t -= (moved(p, d, t)[1] - z) / rise(p, d, t);
    }
    t
}

/// The volume with the wall moved out by `d` and the flat in by `up`.
fn by_hand(made: Made, p: &Bezier, (d, up): (f64, f64)) -> f64 {
    let ends = [meet(p, d, 0.0, p[0][1] + up), meet(p, d, 1.0, p[3][1])];
    swept(made, p, d, ends)
}

fn offset(body: &Brep, asks: &[(FaceId, f64)], proofs: Proofs) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
    cx_run(proofs, |cx| {
        offset_faces(body, &asks, Join::Extend, cx).map(|d| d.body)
    })
}

fn holds(body: &Brep, want: f64, what: &str) {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let v = volume(
        body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let v = v.unwrap().value;
    // the wall is a fit within 5e-6 of its offset, over an area under 1200
    assert!((v - want).abs() < 1e-3, "{what}: {v} for {want}");
    let found = cx_run(Proofs::Sample, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
}

/// The wall no longer meets the flat near its edge, and that is what the refusal says.
fn ended(made: Result<Brep, OffsetError>, what: &str) {
    let e = made.map(|b| b.faces().len()).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                cause: Some(TopologyCause::Gap(GapCause::MeetingEnded { .. })),
                ..
            })
        ),
        "{what}: {e:?}"
    );
    assert!(
        e.to_string().contains("no longer meets face"),
        "{what}: {e}"
    );
}

const ALL: [Made; 3] = [Made::Turned, Made::Hole, Made::Drawn];

#[test]
fn a_wall_moved_by_less_than_the_groove_is_deep_keeps_its_crest() {
    for made in ALL {
        for (p, by) in [
            (&SHALLOW, [-0.002, 0.005, 0.008]),
            (&DEEPER, [0.01, 0.05, 0.1]),
        ] {
            let body = part(made, p, 0.0);
            for d in by {
                let what = format!("{made:?} {d}");
                let done = offset(&body, &[(wall(&body), d)], Proofs::Sample).expect(&what);
                holds(&done, by_hand(made, p, (d, 0.0)), &what);
            }
        }
    }
}

#[test]
fn a_wall_moved_by_more_than_the_groove_is_deep_is_refused() {
    for made in ALL {
        for (p, by) in [(&SHALLOW, [0.01, 0.1, 0.5]), (&DEEPER, [0.12, 0.2, 0.5])] {
            for seam in [0.0, 0.6131, 1.226] {
                let body = part(made, p, seam);
                for d in by {
                    let done = offset(&body, &[(wall(&body), d)], Proofs::Sample);
                    ended(done, &format!("{made:?} seam {seam} {d}"));
                }
            }
        }
    }
}

#[test]
fn the_refusal_does_not_rest_on_the_proofs_asked_for() {
    let body = part(Made::Turned, &SHALLOW, 0.0);
    ended(
        offset(&body, &[(wall(&body), 0.02)], Proofs::Prove),
        "proved",
    );
}

#[test]
fn the_flat_moved_in_past_the_groove_cuts_the_part_off_flat() {
    for made in ALL {
        let body = part(made, &SHALLOW, 0.0);
        let done = offset(&body, &[(flat(&body), -0.005)], Proofs::Sample).expect("in the groove");
        holds(
            &done,
            by_hand(made, &SHALLOW, (0.0, 0.005)),
            "in the groove",
        );
        for up in [0.02, 0.5, 3.0] {
            let what = format!("{made:?} flat {up}");
            let done = offset(&body, &[(flat(&body), -up)], Proofs::Sample).expect(&what);
            // from the wall's last meeting with the flat's new plane, past the crest, to the top
            let last = meet(&SHALLOW, 0.0, 1.0, up);
            holds(&done, swept(made, &SHALLOW, 0.0, [last, 1.0]), &what);
        }
        // the wall moved as well: past the groove by the flat's own way it is the same cut
        for (d, up) in [(0.1, 0.5), (0.5, 0.1), (-0.1, 1.5)] {
            let what = format!("{made:?} wall {d} flat {up}");
            let both = [(wall(&body), d), (flat(&body), -up)];
            let done = offset(&body, &both, Proofs::Sample).expect(&what);
            let ends = [meet(&SHALLOW, d, 1.0, up), meet(&SHALLOW, d, 1.0, 9.0)];
            holds(&done, swept(made, &SHALLOW, d, ends), &what);
        }
        // neither goes past it alone
        let both = [(wall(&body), 0.007), (flat(&body), -0.007)];
        ended(
            offset(&body, &both, Proofs::Sample),
            &format!("{made:?} both"),
        );
    }
}

/// A wall with no crest beyond the flat gets one as it moves out past the flat, and loses its meeting with the
/// flat at the top of the groove as the other does.
#[test]
fn a_wall_that_dips_short_of_the_flat_is_met_as_far_as_the_groove_is_deep() {
    for made in ALL {
        let body = part(made, &DIP, 0.0);
        for d in [0.3, 0.9, 1.02] {
            let what = format!("{made:?} {d}");
            let done = offset(&body, &[(wall(&body), d)], Proofs::Sample).expect(&what);
            holds(&done, by_hand(made, &DIP, (d, 0.0)), &what);
        }
        for d in [1.04, 1.2] {
            let done = offset(&body, &[(wall(&body), d)], Proofs::Sample);
            ended(done, &format!("{made:?} {d}"));
        }
    }
}

/// The flat moved out by 0.1 meets the wall run on straight from its rim, 0.8 farther in at a slope of 1 in
/// 8. A drawn wall's corner is not found there, and was put on the crest's side: that is refused.
#[test]
fn a_flat_moved_out_does_not_end_on_the_crest() {
    let more = PI * 0.1 * (81.0 + 9.0 * 8.2 + 8.2 * 8.2) / 3.0;
    let body = part(Made::Turned, &SHALLOW, 0.0);
    let done = offset(&body, &[(flat(&body), 0.1)], Proofs::Sample).unwrap();
    let want = by_hand(Made::Turned, &SHALLOW, (0.0, 0.0)) + more;
    holds(&done, want, "turned");
    let body = part(Made::Drawn, &SHALLOW, 0.0);
    ended(
        offset(&body, &[(flat(&body), 0.1)], Proofs::Sample),
        "drawn",
    );
}

#[test]
fn a_wall_beside_a_leaning_side_loses_no_crest_either() {
    let body = part(Made::Leaning, &SHALLOW, 0.0);
    for d in [-0.002, 0.005] {
        let done = offset(&body, &[(wall(&body), d)], Proofs::Sample).unwrap();
        holds(
            &done,
            by_hand(Made::Leaning, &SHALLOW, (d, 0.0)),
            &format!("{d}"),
        );
    }
    for d in [0.02, 0.5] {
        ended(
            offset(&body, &[(wall(&body), d)], Proofs::Sample),
            &format!("{d}"),
        );
    }
}

/// A turned wall that ends on a cone, 1 in 4 up to the axis at 2.25. Square to the cone the groove is 0.0069
/// deep and the crest 0.99. The body is what the wall sweeps less the cone under it.
#[test]
fn a_wall_that_ends_on_a_cone_keeps_its_crest_or_is_refused() {
    let p: Bezier = [[9.0, 0.0], [11.0, -0.25], [12.0, -7.0], [16.0, 9.0]];
    let at = |[r, z]: [f64; 2]| Point2::new(r, z);
    let (top, tip) = (Point2::new(0.0, 9.0), Point2::new(0.0, 2.25));
    let [a, b, c, d] = p.map(at);
    let sides = vec![
        Segment::Cubic {
            start: a,
            c1: b,
            c2: c,
            end: d,
        },
        Segment::line(d, top),
        Segment::line(top, tip),
        Segment::line(tip, a),
    ];
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    for seam in [0.0, 0.6131] {
        let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
        let (y, x) = (Vec3::new(sin, -cos, 0.0), Vec3::new(cos, sin, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), y, x).unwrap();
        let whole = scx_make::Turn::Full;
        let body = cx_run(Proofs::Sample, |cx| {
            scx_make::revolve(&region, &frame, whole, cx).unwrap().body
        });
        let bent =
            |f: &scx_brep::Face<'_>| !matches!(f.surface(), Surface::Plane(_) | Surface::Cone(_));
        let wall = body.faces().find(bent).unwrap().id();
        let measured = |b: &Brep| {
            let accuracy = RelAccuracy::new(1e-9).unwrap();
            let v = volume(
                b,
                accuracy,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            v.unwrap().value
        };
        for d in [-0.002, 0.0, 0.004] {
            // by bisection: over the cone at the end of the span, at or under it at its start
            let over = |t: f64| {
                let [r, z] = moved(&p, d, t);
                z - (9.0 - r) / 4.0
            };
            let (mut lo, mut hi) = (-0.02, 0.019);
            for _ in 0..80 {
                let t = 0.5 * (lo + hi);
                if over(t) < 0.0 { lo = t } else { hi = t }
            }
            let [r, z] = moved(&p, d, lo);
            let wall_sweeps = swept(Made::Turned, &p, d, [lo, meet(&p, d, 1.0, 9.0)]);
            let want = wall_sweeps - PI * r * r * (2.25 - z) / 3.0;
            let done = offset(&body, &[(wall, d)], Proofs::Sample).unwrap();
            assert!((measured(&done) - want).abs() < 1e-3, "{seam} {d}: {want}");
        }
        for d in [0.05, 0.5] {
            ended(
                offset(&body, &[(wall, d)], Proofs::Sample),
                &format!("{seam} {d}"),
            );
        }
    }
}
