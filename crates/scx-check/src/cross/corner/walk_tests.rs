// Written for solidcorex. Apache-2.0.
//! What the reads of the edges about a vertex cost, and how they end; and two faces that pass through
//! each other beside a side cut near the vertex. Each sheet is built from plain values.

use super::two_pass_tests::{Sheet, build, fan, knots, plane};
use super::*;
use crate::cross::{Found, Touching, bounds, pairs, run_pairs};
use scx_nurbs_surface::{Net, NurbsSurface};

/// Where the common side of [`plates`] is cut, past the vertex at the origin.
const CUTS: [f64; 3] = [1e-4, 2e-4, 3e-4];
/// How far out the runs are read: past every cut.
const REACH: f64 = 1e-3;

fn sheet(surface: Surface, ring: Vec<(f64, f64)>, holes: Vec<Vec<(f64, f64)>>) -> Sheet {
    Sheet {
        surface,
        ring,
        along: None,
        holes,
    }
}

/// The common side from `-1` to `1` along x, cut at the origin and at [`CUTS`].
fn side() -> Vec<(f64, f64)> {
    let xs = [-1.0, 0.0].into_iter().chain(CUTS).chain([1.0]);
    xs.map(|x| (x, 0.0)).collect()
}

/// Two square plates at a right angle, each with `holes` square holes, that share a cut side.
fn plates(holes: u32) -> (Brep, VertexId) {
    let hole = |k: u32, up: f64| {
        let (x, w) = (
            -0.9 + 1.8 * f64::from(k) / f64::from(holes),
            0.5 / f64::from(holes),
        );
        vec![(x, up), (x, up + w), (x + w, up + w), (x + w, up)]
    };
    let mut top = side();
    top.extend([(1.0, 1.0), (-1.0, 1.0)]);
    let mut under = side();
    under.reverse();
    under.extend([(-1.0, -1.0), (1.0, -1.0)]);
    build(vec![
        sheet(
            plane(Vec3::Z, Vec3::X),
            top,
            (0..holes).map(|k| hole(k, 0.4)).collect(),
        ),
        sheet(
            plane(Vec3::new(0.0, -1.0, 0.0), Vec3::X),
            under,
            (0..holes).map(|k| hole(k, -0.8)).collect(),
        ),
    ])
}

fn two(body: &Brep) -> [Face<'_>; 2] {
    let mut faces = body.faces();
    [faces.next().unwrap(), faces.next().unwrap()]
}

fn ball(body: &Brep, v: VertexId, budget: &mut Budget, stop: &Stop) -> Local {
    let [a, b] = two(body);
    let (ba, bb) = (bounds(a).unwrap(), bounds(b).unwrap());
    local(
        &mut KeptCorners::default(),
        body,
        [a, b],
        [a.surface(), b.surface()],
        [&ba, &bb],
        v,
        0.0,
        1e-5,
        0.0,
        0.0,
        &Trims::default(),
        budget,
        stop,
    )
}

/// A side cut three times beside the vertex is read on to its end from each face, a unit for each cut
/// passed, and the same with four times the holes in both plates. So is the corner's ball.
#[test]
fn a_cut_side_costs_its_cuts_whatever_else_bounds_the_faces() {
    let mut balls = Vec::new();
    for holes in [40, 160] {
        let (body, v) = plates(holes);
        let faces = two(&body);
        assert_eq!(faces[0].uses().count(), 8 + 4 * holes as usize);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut walk = Walk::new(&body, &mut budget, &stop);
        let on = run_on(&mut walk, faces, v, Point3::ORIGIN, REACH);
        assert!(walk.ended().is_ok());
        assert_eq!((on.len(), budget.charged()), (6, 6), "{holes}");
        let mut budget = Budget::unlimited();
        let got = ball(&body, v, &mut budget, &stop);
        let Local::Ball { r, .. } = got else {
            panic!("{holes}: {got:?}")
        };
        balls.push((r, budget.charged()));
    }
    assert_eq!(balls[0], balls[1]);
}

/// A grant that ends at any of the cuts ends the read there, as the budget's end, and leaves the corner
/// open; one unit more is enough.
#[test]
fn a_grant_that_ends_on_the_way_ends_the_read() {
    let (body, v) = plates(4);
    let stop = Stop::new();
    for grant in 0..=6 {
        let mut budget = Budget::new(grant);
        let mut walk = Walk::new(&body, &mut budget, &stop);
        run_on(&mut walk, two(&body), v, Point3::ORIGIN, REACH);
        let ended = walk.ended();
        assert_eq!(matches!(ended, Err(Halt::Exhausted)), grant < 6, "{grant}");
        // nothing more is read, nor charged
        let more = walk.passes(two(&body)[0], v).is_some();
        assert_eq!(more, grant == 6, "{grant}");
        assert_eq!(budget.charged(), 6.min(grant + 1));
    }
    let mut whole = Budget::unlimited();
    let got = ball(&body, v, &mut whole, &stop);
    assert!(matches!(got, Local::Ball { .. }), "{got:?}");
    let need = whole.charged();
    assert!(need > 0);
    for grant in 0..=need {
        let got = ball(&body, v, &mut Budget::new(grant), &stop);
        assert_eq!(
            matches!(got, Local::Ball { .. }),
            grant == need,
            "{grant}: {got:?}"
        );
    }
}

/// A stop set before the read charges nothing; one set on the way ends it at the next vertex.
#[test]
fn a_stop_on_the_way_ends_the_read() {
    let (body, v) = plates(4);
    let [a, _] = two(&body);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    let (out, _) = walk.pass_uses(a, v).unwrap();
    let next = walk.through(out.edge(), out.end().id()).unwrap();
    stop.set();
    let far = next
        .ends()
        .into_iter()
        .find(|&x| x != out.end().id())
        .unwrap();
    assert!(walk.through(next, far).is_none());
    assert!(matches!(walk.ended(), Err(Halt::Cancelled)));
    assert_eq!(budget.charged(), 1);
    let mut budget = Budget::unlimited();
    assert!(matches!(ball(&body, v, &mut budget, &stop), Local::Open));
    assert_eq!(budget.charged(), 0);
    let found = run_pairs(&body, &pairs(&body), Touching::Unasked, &mut budget, &stop);
    assert!(matches!(found, Err(crate::CheckError::Cancelled)));
}

/// At a tip where many faces meet, the edges there and their fins are paid for, 256 to a unit, for a
/// face that passes the tip as for one asked at a vertex it does not use.
#[test]
fn a_tip_of_many_faces_is_paid_for() {
    for (sides, units) in [(300_u32, 3), (1200, 14)] {
        let at = |k: u32| {
            let (s, c) =
                fmath::sin_cos(core::f64::consts::TAU * f64::from(k % sides) / f64::from(sides));
            Vec3::new(c, s, 1.0)
        };
        let faces = (0..sides).map(|k| {
            let (p, q) = (at(k), at(k + 1));
            let n = p.cross(q);
            let y = Vec3::from(n.normalized().unwrap()).cross(Vec3::from(p.normalized().unwrap()));
            let x = Vec3::from(p.normalized().unwrap());
            let corners = [p, q].map(|c| (c.dot(x), c.dot(y)));
            sheet(
                plane(n, p),
                vec![(0.0, 0.0), corners[0], corners[1]],
                Vec::new(),
            )
        });
        let (body, tip) = build(faces.collect());
        let f = body.faces().last().unwrap();
        let stop = Stop::new();
        for grant in [units - 1, units] {
            let mut budget = Budget::new(grant);
            let mut walk = Walk::new(&body, &mut budget, &stop);
            let passed = walk.passes(f, tip).map(|p| p.len());
            assert_eq!(passed, (grant == units).then_some(1), "{sides}");
            assert_eq!(walk.ended().is_ok(), grant == units, "{sides}");
            assert_eq!(budget.charged(), units, "{sides}");
        }
    }
}

/// A face that passes a vertex many times is given up at the third use that comes in.
#[test]
fn a_third_pass_ends_the_read() {
    let wedges: Vec<_> = (0..600)
        .map(|k| (0.6 * f64::from(k), 0.6 * f64::from(k) + 0.3))
        .collect();
    let (body, v) = build(vec![fan(plane(Vec3::Z, Vec3::X), &wedges)]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    assert!(walk.passes(body.faces().next().unwrap(), v).is_none());
    assert!(walk.ended().is_ok());
    assert_eq!(budget.charged(), 0);
}

/// A plate on `z = 0` and a face over it that share a straight side along x, cut at the origin and
/// `hair` past it. The face's height is `4 d y (y - c) / c^2`, `d` and `c` in millionths `DEEP` and `WIDE`: it goes `d` under the
/// plate, deepest at `y = c / 2`, and comes back up through it at `y = c`, so far from the side.
fn dipping<const DEEP: u32, const WIDE: u32>(hair: f64) -> Found {
    let (d, c) = (1e-6 * f64::from(DEEP), 1e-6 * f64::from(WIDE));
    let k = 4.0 * d / (c * c);
    // Over `x = -u`, so that the side runs the other way; the heights are those of `k y (y - c)`.
    let heights = [0.0, -0.5 * k * c, k * (1.0 - c)];
    let pts = [1.0, -1.0].into_iter().flat_map(|x| {
        let rows = [0.0, 0.5, 1.0].into_iter().zip(heights);
        rows.map(move |(y, z)| [x, y, z])
    });
    let net = Net::new(2, 3, pts.collect()).unwrap();
    let over = NurbsSurface::new(knots(1, -1.0, 1.0), knots(2, 0.0, 1.0), net, None).unwrap();
    let mut low: Vec<_> = [-1.0, 0.0, hair, 1.0].map(|x| (x, 0.0)).to_vec();
    let mut up: Vec<_> = low.iter().rev().map(|&(x, y)| (-x, y)).collect();
    for ring in [&mut low, &mut up] {
        ring.extend([(1.0, 1.0), (-1.0, 1.0)]);
    }
    let along = |p: Point2| {
        let c = 1e-6 * f64::from(WIDE);
        let k = 4e-6 * f64::from(DEEP) / (c * c);
        [-Vec3::X, Vec3::new(0.0, 1.0, k * (2.0 * p.y - c))]
    };
    let over = Sheet {
        surface: Surface::Nurbs(over.into()),
        ring: up,
        along: Some(along),
        holes: Vec::new(),
    };
    let (body, _) = build(vec![sheet(plane(Vec3::Z, Vec3::X), low, Vec::new()), over]);
    run_pairs(
        &body,
        &pairs(&body),
        Touching::Unasked,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A face that dips under its neighbour beside a straight side cut near the vertex: a tenth under the
/// resolution deep the pair is clean, a tenth over it the crossing is found, wherever the cut is.
#[test]
fn a_dip_beside_a_cut_straight_side_is_found_past_the_resolution() {
    let is_crossing = |f: &crate::Finding| matches!(f, crate::Finding::FacesCross { .. });
    for hair in [1.2e-5, 1e-4, 1e-3] {
        for (shallow, deep) in [
            (dipping::<9, 10_000>(hair), dipping::<11, 10_000>(hair)),
            (dipping::<9, 2_000>(hair), dipping::<11, 2_000>(hair)),
        ] {
            assert!(shallow.list.is_empty(), "{hair:e}: {:?}", shallow.list);
            assert!(
                shallow.undecided.is_empty(),
                "{hair:e}: {:?}",
                shallow.undecided
            );
            assert!(
                deep.list.iter().any(is_crossing),
                "{hair:e}: {:?}",
                deep.undecided
            );
        }
    }
}
