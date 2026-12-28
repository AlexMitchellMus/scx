// Written for solidcorex. Apache-2.0.
//! Contacts on a full round through a split or a change of curvature (#669).

use super::*;
use crate::sc::b3::{edge_at, frame, full_clean, p3, with_cx};
use scx_blend::full_trace::{Failure, Trace, trace};
use scx_blend::{Bend, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::FaceId;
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
