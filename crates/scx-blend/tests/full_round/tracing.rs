// Written for solidcorex. Apache-2.0.
//! Contacts on a full round through a split or a change of curvature (#669).

use super::*;
use crate::sc::b3::{edge_at, frame, full_clean, p3, with_cx};
use scx_blend::full_trace::{Failure, Trace, bounded, trace};
use scx_blend::{Bend, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::FaceId;
use scx_brep::op::Outcome;
use scx_surface::{Plane, Surface};

fn faces(b: &Brep, y: [f64; 2], z: f64) -> [FaceId; 3] {
    at_rims(b, y.map(|v| p3(0.0, v, z)))
}

fn at_rims(b: &Brep, picks: [Point3; 2]) -> [FaceId; 3] {
    let edges = picks.map(|p| b.edge(edge_at(b, p)).unwrap());
    let mid = edges[0]
        .fins()
        .map(|f| f.face)
        .find(|&id| edges[1].fins().any(|f| f.face == id))
        .unwrap();
    let [a, b] = edges.map(|e| e.fins().find(|f| f.face != mid).unwrap().face);
    [a, b, mid]
}

fn request([a, b, m]: [FaceId; 3]) -> FullAsk {
    FullAsk {
        sides: [vec![a], vec![b]],
        middle: vec![m],
    }
}

fn path(body: &Brep, ids: [FaceId; 3]) -> Trace {
    trace(body, &request(ids), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn cut_at(x: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(x, 0., 0.), Vec3::X, Vec3::Y)))
}

#[test]
fn a_smooth_split_preserves_the_three_contacts_and_the_round() {
    let b = rect(-20.0, -5.0, 20.0, 5.0, 0.0, 20.0);
    let ids = faces(&b, [-5.0, 5.0], 20.0);
    let one = path(&b, ids);
    let plane = cut_at(2.0);
    let split = with_cx(|cx| split_faces(&b, &[ids[0]], &[Tool::Surface(&plane)], cx)).unwrap();
    let [left, right, top] = ids.map(|id| split.changes.faces.kept(id));
    assert_eq!(left.len(), 2);
    let ask = FullAsk {
        sides: [left, right],
        middle: top,
    };
    let many = trace(&split.body, &ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for t in [&one, &many] {
        for s in &t.stations {
            close(s.radius.mm(), 5.0);
            close(s.centre.y, 0.0);
            close(s.centre.z, 15.0);
            assert_eq!(s.bend, Bend::Convex);
        }
    }
    let reference = with_cx(|cx| blend_full(&b, &[request(ids)], cx)).unwrap();
    let direct = run(&split.body, many.rounds.as_ref().unwrap());
    full_clean(&direct.done.body, "split wall by edges");
    let want = vol(&b) - 40.0 * 25.0 * (2.0 - PI / 2.0);
    close(vol(&direct.done.body), want);
    close(vol(&reference.done.body), want);
    let mut reversed = ask.clone();
    reversed.sides[0].reverse();
    reversed.sides.swap(0, 1);
    for pick in [ask, reversed] {
        let out = with_cx(|cx| blend_full(&split.body, std::slice::from_ref(&pick), cx)).unwrap();
        full_clean(&out.done.body, "split wall by faces");
        sound(&out.done.body);
        close(vol(&out.done.body), want);
        assert_eq!(out.radii, reference.radii);
        assert!(!out.made.is_empty());
        let mut sides = Vec::new();
        for made in &out.made {
            let [wall, middle] = made.between();
            assert_eq!(made.ask(), 0);
            assert_eq!(pick.middle, [middle]);
            assert!(out.done.body.face(made.face()).is_some());
            sides.push(pick.sides.iter().position(|g| g.contains(&wall)).unwrap());
        }
        assert!(sides.is_sorted());
        assert_eq!((sides.first(), sides.last()), (Some(&0), Some(&1)));
        for f in out.done.changes.faces.kept(pick.middle[0]) {
            assert!(!matches!(
                out.done.body.face(f).unwrap().surface(),
                Surface::Plane(_)
            ));
        }
    }
}

#[test]
fn a_short_panel_between_two_splits_has_its_own_contact() {
    let b = rect(-20., -5., 20., 5., 0., 20.);
    let ids = faces(&b, [-5., 5.], 20.);
    let planes = [cut_at(2.), cut_at(2.25)];
    let cuts = planes.each_ref().map(Tool::Surface);
    let split = with_cx(|cx| split_faces(&b, &[ids[0]], &cuts, cx)).unwrap();
    let [left, right, top] = ids.map(|id| split.changes.faces.kept(id));
    assert_eq!(left.len(), 3);
    let ask = FullAsk {
        sides: [left, right],
        middle: top,
    };
    let stations = trace(&split.body, &ask, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .stations;
    assert!(stations.windows(2).all(|p| p[0].t < p[1].t));
    for x in [-9.0, 2.125, 11.125] {
        let s = stations
            .iter()
            .find(|s| (s.centre.x - x).abs() < 1e-8)
            .unwrap();
        close(s.contacts[0].x, x);
        close(s.contacts[0].y, -5.);
        close(s.contacts[0].z, 15.);
        let rim = split
            .body
            .edge(edge_at(&split.body, p3(x, -5., 20.)))
            .unwrap();
        assert!(rim.fins().any(|fin| fin.face == s.faces[0]));
    }
    let mut missing = ask;
    missing.sides[0].retain(|&id| {
        !stations
            .iter()
            .any(|s| (s.centre.x - 2.125).abs() < 1e-8 && s.faces[0] == id)
    });
    assert_eq!(missing.sides[0].len(), 2);
    assert!(matches!(
        trace(
            &split.body,
            &missing,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(Failure::Face(_))
    ));
}

#[test]
fn a_short_wall_is_named_by_the_trace_and_by_the_builder() {
    let b = rect(-20., -5., 20., 5., 0., 4.);
    let ids = faces(&b, [-5., 5.], 4.);
    let plane = cut_at(2.);
    let split = with_cx(|cx| split_faces(&b, &[ids[0]], &[Tool::Surface(&plane)], cx)).unwrap();
    let [left, right, top] = ids.map(|id| split.changes.faces.kept(id));
    let ask = FullAsk {
        sides: [left, right],
        middle: top,
    };
    assert!(matches!(
        trace(&split.body, &ask, &mut Budget::unlimited(), &Stop::new()),
        Err(Failure::Short(id)) if ask.sides[0].contains(&id)
    ));
    let err = with_cx(|cx| blend_full(&split.body, std::slice::from_ref(&ask), cx)).unwrap_err();
    let FullError::TooShort {
        face,
        reaches,
        needed,
        ..
    } = err
    else {
        panic!("{err:?}");
    };
    assert!(ask.sides[0].contains(&face));
    close(reaches.mm(), 4.);
    close(needed.mm(), 5.);
}

#[test]
fn the_whole_wall_is_checked_between_stations() {
    // At x = 6 to 8 a notch from below leaves 4 mm of the right-hand
    // panel. All the contacts at the ends, the split and midpoints fit.
    let section = frame(Point3::ORIGIN, -Vec3::Y, Vec3::X);
    let b = extruded(
        polygon(&[
            [-20., 0.],
            [6., 0.],
            [6., 16.],
            [8., 16.],
            [8., 0.],
            [20., 0.],
            [20., 20.],
            [-20., 20.],
        ]),
        &section,
        -5.,
        5.,
    );
    let ids = faces(&b, [-5., 5.], 20.);
    let plane = cut_at(2.);
    let split = with_cx(|cx| split_faces(&b, &[ids[0]], &[Tool::Surface(&plane)], cx)).unwrap();
    let [left, right, top] = ids.map(|id| split.changes.faces.kept(id));
    let ask = FullAsk {
        sides: [left, right],
        middle: top,
    };
    let path = trace(&split.body, &ask, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(path.stations.iter().all(|s| s.radius == mm(5.)));
    let rim = split
        .body
        .edge(edge_at(&split.body, p3(7., -5., 20.)))
        .unwrap();
    let err = with_cx(|cx| blend_full(&split.body, &[ask], cx)).unwrap_err();
    let FullError::TooShort { face, reaches, .. } = err else {
        panic!("{err:?}");
    };
    assert!(rim.fins().any(|fin| fin.face == face));
    close(reaches.mm(), 4.);
}

#[test]
fn cylindrical_walls_along_the_run_give_a_translated_round() {
    // The two arcs have radius 26 and axes through (±19,10). An inside
    // ball at (0,20-r) therefore satisfies 19² + (10-r)² = (26-r)².
    use scx_planar::Sense::Forward;
    let body = extruded(
        vec![
            Segment::line(p2(-5., 0.), p2(5., 0.)),
            Segment::arc(p2(-19., 10.), p2(5., 0.), p2(5., 20.), Forward),
            Segment::line(p2(5., 20.), p2(-5., 20.)),
            Segment::arc(p2(19., 10.), p2(-5., 20.), p2(-5., 0.), Forward),
        ],
        &Frame::WORLD,
        0.,
        40.,
    );
    let [a, b, m] = at_rims(&body, [-5., 5.].map(|x| p3(x, 20., 20.)));
    for ids in [[a, b, m], [b, a, m]] {
        let traced = path(&body, ids);
        for s in &traced.stations {
            close(s.radius.mm(), 215. / 32.);
            close(s.centre.x, 0.);
            close(s.centre.y, 20. - 215. / 32.);
        }
        let asks = traced.rounds.unwrap();
        let [ask] = &asks[..] else {
            panic!("one translated section")
        };
        let Size::Radius(radius) = &ask.size else {
            panic!("constant radius")
        };
        close(radius.mm(), 215. / 32.);
        assert_eq!(ask.edges.len(), 2);
        // Integrate the difference of the two circular segments above
        // their common tangent point. Neither volume comes from the trace.
        let r = 215.0 / 32.0;
        let y = 10.0 + 26.0 * (10.0 - r) / (26.0 - r);
        let area = |a: f64, h: f64| (h * (a * a - h * h).sqrt() + a * a * fmath::asin(h / a)) * 0.5;
        let old = area(26.0, 10.0) - area(26.0, y - 10.0) - 19.0 * (20.0 - y);
        let new = area(r, r) - area(r, y - (20.0 - r));
        let removed = 80.0 * (old - new);
        close(removed, 417.232_789_660_18);
        let built = with_cx(|cx| blend_full(&body, &[request(ids)], cx)).unwrap();
        full_clean(built.body(), "the two cylindrical walls");
        close(vol(&body) - vol(built.body()), removed);
        assert!(
            built
                .contact_bounds
                .unwrap()
                .iter()
                .all(|b| b.mm() <= body.resolution().zone().mm())
        );
        assert!(built.made.iter().all(|m| m.between()[1] == ids[2]));
        for made in &built.made {
            let Surface::Cylinder(c) = built.body().face(made.face()).unwrap().surface() else {
                panic!("straight centre line")
            };
            close(c.radius().mm(), r);
            let p = c.frame().origin();
            close(p.x, 0.0);
            close(p.y, 20.0 - r);
        }
    }
}

#[test]
fn a_curved_wall_gives_the_three_tangent_feet_in_either_order() {
    // y=0 below and the circle x²+(y+10)²=25² above. The centre at
    // x has y=r and (x²+(r+10)²)=(25-r)², hence r=(525-x²)/70.
    let b = extruded(
        vec![
            Segment::line(p2(-15.0, 0.0), p2(15.0, 0.0)),
            Segment::line(p2(15.0, 0.0), p2(15.0, 10.0)),
            Segment::arc(
                p2(0.0, -10.0),
                p2(15.0, 10.0),
                p2(-15.0, 10.0),
                scx_planar::Sense::Forward,
            ),
            Segment::line(p2(-15.0, 10.0), p2(-15.0, 0.0)),
        ],
        &Frame::WORLD,
        0.0,
        20.0,
    );
    let [a, c, m] = faces(&b, [0.0, 15.0], 20.0);
    for ids in [[a, c, m], [c, a, m]] {
        let traced = path(&b, ids);
        assert!(traced.rounds.is_none());
        // The variable-radius chord has a certified radial error even
        // though it does not define a constant-radius edge round.
        let proof = bounded(&b, &request(ids), &mut Budget::unlimited(), &Stop::new()).unwrap();
        let limit = b.resolution().zone().mm();
        assert!(proof.contact_bounds.iter().all(|e| e.mm() <= limit));
        let arc = usize::from(ids[1] == c);
        for span in proof.trace.stations.windows(2) {
            for t in [0.125, 0.375, 0.875] {
                let p = span[0].centre + (span[1].centre - span[0].centre) * t;
                let r = span[0].radius.mm() * (1.0 - t) + span[1].radius.mm() * t;
                let from_axis = (p.x * p.x + (p.y + 10.0) * (p.y + 10.0)).sqrt();
                let mut errors = [(p.y - r).abs(), (p.y - r).abs(), (20.0 - p.z - r).abs()];
                errors[arc] = (25.0 - from_axis - r).abs();
                for (error, bound) in errors.into_iter().zip(proof.contact_bounds) {
                    assert!(error <= bound.mm() + 1e-13);
                }
            }
        }
        assert!(matches!(
            with_cx(|cx| blend_full(&b, &[request(ids)], cx)),
            Err(FullError::NotFlat { face }) if face == c
        ));
        assert!(traced.stations.iter().any(|s| s.centre.x.abs() < 1e-8));
        for s in traced.stations {
            let x = s.centre.x;
            let r = (525.0 - x * x) / 70.0;
            assert!((s.radius.mm() - r).abs() < 1e-6);
            assert!((s.centre.z - (20.0 - r)).abs() < 1e-6);
            for p in s.contacts {
                assert!(((p - s.centre).length() - r).abs() < 1e-6);
            }
            assert_eq!(s.faces, ids);
            let arc = usize::from(ids[1] == c);
            let on_arc = s.contacts[arc];
            let axis = p3(0., -10., s.centre.z);
            assert!(((on_arc - axis).length() - 25.).abs() < 1e-6);
            assert!((on_arc - axis).cross(s.centre - axis).length() < 1e-6);
            assert!(s.contacts[1 - arc].y.abs() < 1e-6);
            assert!((s.contacts[2].z - 20.).abs() < 1e-6);
            assert_eq!(
                s.beyond_end[arc],
                on_arc.x.abs() > 15. + b.resolution().zone().mm()
            );
        }
    }
}

#[test]
fn approaching_a_wedge_preserves_the_design_range_on_either_material_side() {
    for groove in [false, true] {
        let tool = extruded(
            polygon(&[[-31.0, -15.1], [31.0, -8.9], [31.0, 8.9], [-31.0, 15.1]]),
            &Frame::WORLD,
            0.0,
            40.0,
        );
        let stock = rect(-30.0, -25.0, 30.0, 25.0, -10.0, 35.0);
        let b = combine(
            &stock,
            &tool,
            if groove {
                BooleanOp::Subtract
            } else {
                BooleanOp::Intersect
            },
        );
        let t = path(
            &b,
            faces(&b, [-12.0, 12.0], if groove { 0.0 } else { 35.0 }),
        );
        assert!(t.rounds.is_none());
        for s in t.stations {
            close(s.radius.mm(), (12.0 - 0.1 * s.centre.x) / 1.01_f64.sqrt());
            assert_eq!(s.bend, if groove { Bend::Concave } else { Bend::Convex });
            if (s.centre.x - 30.0).abs() < 1e-6 {
                assert_eq!(s.beyond_end, [true, true, false]);
            }
        }
    }
}

#[test]
fn a_kink_a_missing_wall_or_a_spent_budget_is_not_a_trace() {
    let b = rect(-20.0, -5.0, 20.0, 5.0, 0.0, 20.0);
    let [a, c, m] = faces(&b, [-5.0, 5.0], 20.0);
    let stop = Stop::new();
    let groups = request([a, c, m]);
    assert!(matches!(
        trace(&b, &groups, &mut Budget::new(0), &stop),
        Err(Failure::Exhausted(_))
    ));
    let mut budget = Budget::unlimited();
    let end = b
        .edge(edge_at(&b, p3(-20.0, 0.0, 20.0)))
        .unwrap()
        .fins()
        .find(|f| f.face != m)
        .unwrap()
        .face;
    let mut kink = groups.clone();
    kink.sides[0].push(end);
    assert_eq!(
        trace(&b, &kink, &mut budget, &stop).unwrap_err(),
        Failure::Kink(end)
    );
    assert_eq!(
        trace(&b, &request([a, a, m]), &mut budget, &stop).unwrap_err(),
        Failure::Face(a)
    );
    stop.set();
    assert_eq!(
        trace(&b, &groups, &mut budget, &stop).unwrap_err(),
        Failure::Stopped
    );
}

/// A genuinely curved centre line. The middle runs on the circle R26,
/// the side planes are 4 apart. The contact on the middle reaches each
/// end before either plane contact does. Trim the torus at x = ±10.
#[test]
fn a_curved_centre_line_builds_a_bounded_face_between_parallel_cuts() {
    let b = extruded(
        vec![
            Segment::line(p2(-10., 0.), p2(10., 0.)),
            Segment::line(p2(10., 0.), p2(10., 24.)),
            Segment::arc(
                p2(0., 0.),
                p2(10., 24.),
                p2(-10., 24.),
                scx_planar::Sense::Forward,
            ),
            Segment::line(p2(-10., 24.), p2(-10., 0.)),
        ],
        &Frame::WORLD,
        0.,
        4.,
    );
    let [a, c, m] = at_rims(&b, [0., 4.].map(|z| p3(0., 26., z)));
    for ids in [[a, c, m], [c, a, m]] {
        let ask = request(ids);
        let out = with_cx(|cx| blend_full(&b, std::slice::from_ref(&ask), cx)).unwrap();
        full_clean(out.body(), "round on the open arc");
        let bounds = out.contact_bounds.unwrap();
        assert!(
            bounds
                .iter()
                .all(|e| e.mm().is_finite() && e.mm() <= b.resolution().zone().mm())
        );
        assert!(bounds[2].mm() > 0.0);
        assert_eq!(out.radii, vec![[mm(2.0); 2]]);
        assert!(!out.made.is_empty());
        for made in &out.made {
            let Surface::Torus(t) = out.body().face(made.face()).unwrap().surface() else {
                panic!("a circular centre line")
            };
            close(t.major().mm(), 24.0);
            close(t.minor().mm(), 2.0);
            close(t.frame().origin().z, 2.0);
            assert_eq!(made.between()[1], m);
        }
        // A(r) = 10 sqrt(r²-100) + r² asin(10/r) is the plan area.
        // Integrate A(26) - A(24+sqrt(4-z²)) over -2 <= z <= 2
        // using z = 2 sin(t). 24 and 48 point quadrature agree to 1e-11.
        assert!((vol(&b) - vol(out.body()) - 35.280_004_493_598).abs() < 1e-5);
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let checked = bounded(&b, &ask, &mut budget, &stop).unwrap();
        let mut short = Budget::new(budget.used() - 1);
        assert!(matches!(
            bounded(&b, &ask, &mut short, &stop),
            Err(Failure::Exhausted(_))
        ));
        stop.set();
        assert_eq!(
            bounded(&b, &ask, &mut budget, &stop).unwrap_err(),
            Failure::Stopped
        );
        assert!(checked.trace.stations.iter().any(|s| s.beyond_end[2]));
    }
}

/// A rib 10 wide with a crowned top: the ball of radius 5 touches both walls 15 up. Their foot is
/// one arc of 40 whose crest is off the stations of the trace. Above the contact there is too
/// little wall, though the trace finds wall wherever it stands.
#[test]
fn a_flat_wall_that_ends_between_two_stations_is_too_short() {
    let section = vec![
        Segment::line(p2(-5., 0.), p2(5., 0.)),
        Segment::line(p2(5., 0.), p2(5., 17.)),
        // 3 up over 5: radius (25 + 9) / 6
        Segment::arc(
            p2(0., 20. - 17. / 3.),
            p2(5., 17.),
            p2(-5., 17.),
            scx_planar::Sense::Forward,
        ),
        Segment::line(p2(-5., 17.), p2(-5., 0.)),
    ];
    let rib = extruded(section, &frame(p3(0., 0., 0.), Vec3::X, Vec3::Y), -20., 20.);
    let whole = {
        let ask = request(at_rims(&rib, [-5., 5.].map(|y| p3(0., y, 17.))));
        let out = with_cx(|cx| blend_full(&rib, &[ask], cx)).unwrap();
        vol(&rib) - vol(out.body())
    };
    for (crest, builds) in [
        (14.9, true),
        (15.0, true),
        (15.001, false),
        (15.1, false),
        (16.0, false),
    ] {
        let rod = crate::sc::b3::cylinder([-10., -30., crest - 40.], [0., 1., 0.], 40., 60.);
        let b = combine(&rib, &rod, BooleanOp::Subtract);
        let [a, c, m] = at_rims(&b, [-5., 5.].map(|y| p3(0., y, 17.)));
        for ids in [[a, c, m], [c, a, m]] {
            match with_cx(|cx| blend_full(&b, &[request(ids)], cx)) {
                Ok(out) if builds => {
                    full_clean(out.body(), "arched foot");
                    assert!((vol(&b) - vol(out.body()) - whole).abs() < 1e-6);
                }
                Err(FullError::TooShort {
                    face,
                    reaches,
                    needed,
                    radius,
                }) if !builds => {
                    assert_eq!(face, ids[0]);
                    assert!((reaches.mm() - (17. - crest)).abs() < 1e-6, "{reaches:?}");
                    // from the edge at 17 down to 15
                    assert!((needed.mm() - 2.).abs() < 1e-6, "{needed:?}");
                    close(radius.mm(), 5.);
                }
                other => panic!("{crest}: {:?}", other.map(|o| vol(o.body()))),
            }
        }
    }
}

/// The same on a bent strip: the ball touches the plane sides on a circle of 100, and the foot
/// of the plate is an arc of 2.7 whose crest passes that circle by `up`, halfway between two
/// stations a 32nd apart. Up to there the same is taken off as over a straight foot.
#[test]
fn a_bent_wall_that_ends_between_two_stations_is_too_short() {
    let plate = |foot: Vec<Segment>, [left, right]: [Point2; 2]| {
        let top = |x: f64| p2(x, (102.0_f64 * 102.0 - x * x).sqrt());
        let mut section = foot;
        section.extend([
            Segment::line(right, top(2.)),
            Segment::arc(p2(0., 0.), top(2.), top(-2.), scx_planar::Sense::Forward),
            Segment::line(top(-2.), left),
        ]);
        extruded(section, &Frame::WORLD, 0., 4.)
    };
    let taken = |b: &Brep, ids| {
        with_cx(|cx| blend_full(b, &[request(ids)], cx)).map(|out| {
            full_clean(out.body(), "plate");
            vol(b) - vol(out.body())
        })
    };
    let rims = |b: &Brep| at_rims(b, [0., 4.].map(|z| p3(0., 102., z)));
    let level = [p2(-2., 90.), p2(2., 90.)];
    let straight = plate(vec![Segment::line(level[0], level[1])], level);
    let whole = taken(&straight, rims(&straight)).unwrap();
    for (up, builds) in [(-1e-3, true), (0.0, true), (2e-5, false), (4e-5, false)] {
        let (r, x) = (2.7, -0.578_125);
        let q = (100. + up - r) / 100.;
        let at = p2(x * q, (1e4 - x * x).sqrt() * q);
        let foot = |x: f64| p2(x, at.y + (r * r - (x - at.x) * (x - at.x)).sqrt());
        let ends = [foot(-2.), foot(2.)];
        let arc = Segment::arc(at, ends[0], ends[1], scx_planar::Sense::Reversed);
        let b = plate(vec![arc], ends);
        // each edge written the other way is the same edge
        let mut turned = b.edit();
        for e in b.edges() {
            turned.turn_edge(e.id());
        }
        let turned = turned.finish(&Document::default());
        for b in [b, turned.map_err(|u| u.cause).unwrap().0] {
            let ids = rims(&b);
            match taken(&b, ids) {
                Ok(got) if builds => assert!((got - whole).abs() < 1e-5, "{got} for {whole}"),
                Err(FullError::TooShort { face, reaches, .. }) if !builds => {
                    assert_eq!(face, ids[0]);
                    assert!((reaches.mm() - (2. - up)).abs() < 1e-8, "{reaches:?}");
                }
                other => panic!("{up}: {other:?}"),
            }
        }
    }
}
