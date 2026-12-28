// Written for solidcorex. Apache-2.0.
//! Which corners of a prism's fixed end a plane takes in, and what the reading is charged.

use super::*;
use scx_brep::op::{PlainCx, Settings};
use scx_num::{budget::Stop, frame::Frame, units::Length, vector2d::Point2};
use scx_planar::{Region, Segment};

const ZONE: f64 = 1e-5;
/// The heights each side of the resolution and at it.
const ABOUT: [(f64, bool); 3] = [(ZONE - 1e-9, true), (ZONE, false), (ZONE + 1e-9, false)];

/// The plane over z = 0 whose normal leans by `(sin, cos)` to +x, `h` over the corner `(0, y)`.
fn level(sin: f64, cos: f64, h: f64, y: f64) -> Level {
    Level {
        point: Point3::new(0., y, h),
        normal: Vec3::new(sin, 0., cos),
        cos: Ivl::from(cos),
        zone: ZONE,
    }
}

fn steep(h: f64, y: f64) -> Level {
    level(15_f64.sqrt() / 4., 0.25, h, y)
}

/// The corner (0, y) of a rectangle over x -1..0, y..y + 1.
fn rectangle(level: &Level, y: f64) -> Corner {
    let p = |x, dy| Point3::new(x, y + dy, 0.);
    level.corner(p(0., 0.), [p(-1., 0.), p(0., 1.)])
}

/// A ruling of 16e-6 stands 4e-6 off the plane, inside half the resolution. How far along y the
/// body is changes neither.
#[test]
fn a_shift_along_the_plane_takes_no_corner() {
    assert_eq!(rectangle(&steep(16e-6, 0.), 0.), Corner::Under);
    for far in [
        1e3,
        1e6,
        fmath::powi(2., 29),
        fmath::powi(2., 30),
        fmath::powi(2., 40),
    ] {
        let got = rectangle(&steep(16e-6, far), far);
        assert!(
            matches!(got, Corner::Under | Corner::Open),
            "{far}: {got:?}"
        );
        // What is on the plane stays on it, with nothing left out.
        let met = rectangle(&steep(0., far), far);
        assert!(
            matches!(met, Corner::On { off, thin: false } if off < 1e-20),
            "{far}: {met:?}"
        );
    }
}

#[test]
fn only_a_ruling_proved_thinner_goes() {
    for (h, goes) in ABOUT {
        // On the slope the whole of it is within half the resolution of the plane.
        let got = rectangle(&steep(h, 0.), 0.);
        assert_eq!(
            matches!(got, Corner::On { thin: true, .. }),
            goes,
            "{h}: {got:?}"
        );
        assert_eq!(got == Corner::Open, h == ZONE, "{h}: {got:?}");
        // At 45 degrees it is 7e-6 off: no edge would lie on the plane.
        let half = 0.5_f64.sqrt();
        let got = rectangle(&level(half, half, h, 0.), 0.);
        let want = if h > ZONE {
            Corner::Under
        } else {
            Corner::Open
        };
        assert_eq!(got, want, "{h}");
    }
}

/// The plane x = 0 leaning over: the corner (0, 0) past it with sides to both neighbours under
/// it, 90 degrees apart, so that the cut across the tip is `size` long.
#[test]
fn only_a_tip_proved_thinner_goes() {
    for (size, goes) in ABOUT {
        // The plane is x = -size / 2 where it cuts z = 0, and stands steep.
        let (sin, cos) = (15_f64.sqrt() / 4., 0.25);
        let plane = Level {
            point: Point3::new(-0.5 * size, 0., 0.),
            ..level(sin, cos, 0., 0.)
        };
        let p = |x, y| Point3::new(x, y, 0.);
        let got = plane.corner(p(0., 0.), [p(-1., -1.), p(-1., 1.)]);
        assert_eq!(
            matches!(got, Corner::On { thin: true, .. }),
            goes,
            "{size}: {got:?}"
        );
        assert_eq!(got == Corner::Open, size == ZONE, "{size}: {got:?}");
    }
}

/// A prism 10 high over a polygon of `n` sides round a circle of radius 10.
fn prism(n: usize, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let at = |i: usize| {
        let (s, c) = fmath::sin_cos(core::f64::consts::TAU * (i % n) as f64 / n as f64);
        Point2::new(10. * c, 10. * s)
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(10.));
    let b = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    (b, lid)
}

/// The top of [`prism`] through (0, 0, `z`), falling by `slope` along +x.
fn turned(z: f64, slope: f64) -> Surface {
    let x = Vec3::new(1., 0., -slope).normalized().unwrap().as_vec();
    let n = Vec3::new(slope, 0., 1.).normalized().unwrap().as_vec();
    let frame = Frame::new(Point3::new(0., 0., z), n, x).unwrap();
    Surface::Plane(scx_surface::Plane::new(frame))
}

/// What [`closing_end`] answers and what it charged, under a budget of `limit`.
fn closed(n: usize, to: &Surface, limit: u64) -> (Result<Option<usize>, LocalError>, u64) {
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::default();
    let (b, lid) = prism(n, &mut plain.cx(&doc));
    let mut own = PlainCx::default();
    let mut budget = Settings::new().with_budget(limit).budget();
    let with = [(lid, to.clone())];
    let made = closing_end(&b, &with, &mut own.cx(&doc), &mut budget);
    assert_eq!(own.charged(), budget.used());
    if let Ok(Some(done)) = &made {
        assert_eq!(done.report.work, budget.used());
    }
    let count = made.map(|d| d.map(|d| d.report.closed.iter().map(|c| c.faces.len()).sum()));
    (count, budget.used())
}

/// A plane clear of the other end is told by one look at each face and corner, and all of it is
/// charged, though the answer is no.
#[test]
fn a_plane_that_stays_clear_is_charged_for_the_reading() {
    for n in [16, 256, 1024] {
        let (made, work) = closed(n, &turned(10., 0.1), u64::MAX);
        assert_eq!(made.unwrap(), None);
        let n = n as u64;
        assert!((2 * n..=4 * n + 8).contains(&work), "{n}: {work}");
    }
}

#[test]
fn a_reading_past_its_budget_is_refused_by_name() {
    for limit in [0, 1, 40, 200, 300] {
        for to in [turned(10., 0.1), turned(1., 2.)] {
            let (made, work) = closed(128, &to, limit);
            let short = LocalError::from(MoveUnsupported::ClipBudget {
                face: made_face(128),
            });
            if work > limit {
                assert_eq!(made.unwrap_err(), short);
                assert_eq!(work, limit + 1);
            } else {
                made.unwrap();
            }
        }
    }
    assert_eq!(closed(128, &turned(1., 2.), 40).1, 41);
}

fn made_face(n: usize) -> FaceId {
    let doc = scx_brep::Document::default();
    prism(n, &mut PlainCx::default().cx(&doc)).1
}

/// Half the walls go in one run. It is read once round the end, whatever its length.
#[test]
fn a_long_run_is_said_by_one_walk() {
    let doc = scx_brep::Document::default();
    for n in [16, 1024] {
        let (b, lid) = prism(n, &mut PlainCx::default().cx(&doc));
        let base = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z < 5.))
            .unwrap();
        let gone: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                let x: f64 = f.uses().map(|u| u.start().point().x).sum();
                f.id() != lid && f.id() != base.id() && x > 1e-6
            })
            .map(scx_brep::Face::id)
            .collect();
        let mut steps = 0;
        let runs = used_up(base, lid, &gone, &mut || {
            steps += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(steps, n);
        let [run] = &runs[..] else { panic!("{runs:?}") };
        let mut want = gone.clone();
        want.sort();
        assert_eq!(run.faces.iter().map(|u| u.face).collect::<Vec<_>>(), want);
        // A stop on the way ends it there.
        let mut left = 7;
        let halted = used_up(base, lid, &gone, &mut || {
            left -= 1;
            if left == 0 {
                Err(LocalError::Stopped)
            } else {
                Ok(())
            }
        });
        assert_eq!((halted.unwrap_err(), left), (LocalError::Stopped, 0));
    }
}

/// A stop in the reading of the corners ends it at that corner.
#[test]
fn a_stop_ends_the_reading() {
    let doc = scx_brep::Document::default();
    let (b, lid) = prism(64, &mut PlainCx::default().cx(&doc));
    for after in [1, 5, 63, 64, 70, 100] {
        let mut left = after;
        let got = plan(
            &b,
            lid,
            &turned(1., 2.),
            ZONE,
            Near::Taken(Vec3::Z),
            &mut || {
                left -= 1;
                if left == 0 {
                    Err(LocalError::Stopped)
                } else {
                    Ok(())
                }
            },
        );
        assert_eq!((got.err(), left), (Some(LocalError::Stopped), 0), "{after}");
    }
    let mut own = PlainCx::default();
    let stop = Stop::new();
    stop.set();
    let with = [(lid, turned(1., 2.))];
    let mut budget = Settings::new().budget();
    let made = closing_end(&b, &with, &mut own.cx_stopping(&doc, &stop), &mut budget);
    assert_eq!((made.err(), budget.used()), (Some(LocalError::Stopped), 0));
}

/// A reading that ends in no is in the report of the method used after it, and on its budget, for
/// a turn and for a draft.
#[test]
fn the_reading_is_carried_into_the_next_method() {
    let doc = scx_brep::Document::default();
    let n = 64;
    let (b, lid) = prism(n, &mut PlainCx::default().cx(&doc));
    let angle = fmath::atan(0.1);
    let by = crate::Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: scx_num::vector3d::UnitVec3::Y,
        angle,
    };
    let to = turned(10., 0.1);
    let (made, reading) = closed(n, &to, u64::MAX);
    assert_eq!(made.unwrap(), None);
    let mut plain = PlainCx::default();
    let bare = crate::replace::replace_carrying(&b, &[(lid, to)], None, &mut plain.cx(&doc))
        .unwrap()
        .report
        .work;
    let neutral =
        scx_surface::Plane::new(Frame::new(Point3::new(0., 0., 5.), Vec3::X, Vec3::Y).unwrap());
    let pull = scx_num::vector3d::UnitVec3::X;
    let mut turn = |limit| {
        let mut plain = PlainCx::with_budget(limit);
        crate::move_faces(&b, &[lid], by, &mut plain.cx(&doc)).map(|d| d.report.work)
    };
    let mut draft = |limit| {
        let mut plain = PlainCx::with_budget(limit);
        crate::draft_faces(&b, &[lid], &neutral, pull, angle, &mut plain.cx(&doc))
            .map(|d| d.report.work)
    };
    let ways: [&mut dyn FnMut(u64) -> Result<u64, LocalError>; 2] = [&mut turn, &mut draft];
    for way in ways {
        let all = way(1 << 32).unwrap();
        assert!(all >= bare + reading, "{all}: {bare} + {reading}");
        assert_eq!(
            way(reading - 1).unwrap_err(),
            MoveUnsupported::ClipBudget { face: lid }.into()
        );
    }
}
