// Written for solidcorex. Apache-2.0.
//! `pick_by_points`: the pin's choice rule over `pick_at`'s candidates, ported from the pin's
//! ops `pick` tests (`a_box_s_edges_and_vertices_are_picked_by_point`,
//! `hostile_picks_are_refused`, the rule's cases of
//! `the_nearest_within_tolerance_is_picked_unless_two_are_equally_near`) and SolidCraft's
//! `each_once` (each entity once, first point wins).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::common;

use scx_bodyq::{
    BodyqError, BodyqRefusal, MAX_PICK_TOLERANCE, PickRule, PointPicks, Tangency, Tie,
    pick_by_points, tangent_all_along,
};
use scx_brep::Document;
use scx_brep::{Brep, Entity, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::cylinder;

fn pts(ps: &[[f64; 3]]) -> Vec<Point3> {
    ps.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect()
}

fn picked(
    body: &Brep,
    ps: &[[f64; 3]],
    want: EntityKind,
    tol: f64,
) -> Result<PointPicks, BodyqError> {
    ruled(body, ps, want, tol, PickRule::default())
}

fn ruled(
    body: &Brep,
    ps: &[[f64; 3]],
    want: EntityKind,
    tol: f64,
    rule: PickRule,
) -> Result<PointPicks, BodyqError> {
    pick_by_points(
        body,
        &pts(ps),
        want,
        Length::from_mm(tol),
        rule,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn each(p: &PointPicks) -> Vec<Entity> {
    (0..p.place.len())
        .map(|i| p.entity_of(i).unwrap())
        .collect()
}

fn none(kind: EntityKind, point: usize) -> Result<PointPicks, BodyqError> {
    Err(BodyqError::Refused(BodyqRefusal::PickNone { kind, point }))
}

fn ambiguous(kind: EntityKind, point: usize) -> Result<PointPicks, BodyqError> {
    Err(BodyqError::Refused(BodyqRefusal::PickAmbiguous {
        kind,
        point,
    }))
}

/// The pin's 10 x 20 x 30 box.
fn box_10_20_30() -> Brep {
    let (x, y, z) = (10.0, 20.0, 30.0);
    let v = [
        [0.0, 0.0, 0.0],
        [x, 0.0, 0.0],
        [x, y, 0.0],
        [0.0, y, 0.0],
        [0.0, 0.0, z],
        [x, 0.0, z],
        [x, y, z],
        [0.0, y, z],
    ];
    common::polyhedron(
        &v,
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    )
}

/// An edge's middle picks that edge; every edge's middle a different edge; a corner is as near
/// its three edges; a point 5 away picks none at 1 and its edge at 6; half way along an edge
/// its two ends are ambiguous at 6 and none at 1; no points pick nothing.
#[test]
fn a_box_s_edges_and_vertices_are_picked_by_point() {
    let b = box_10_20_30();
    let e = EntityKind::Edge;
    let middle = [5.0, 0.0, 0.0];
    let two = picked(&b, &[middle, middle], e, 0.1).unwrap();
    // The same edge twice is listed once; both points place it, the first placed it.
    assert_eq!(two.entities.len(), 1);
    assert_eq!(two.first, vec![0]);
    assert_eq!(two.place, vec![0, 0]);
    assert!(matches!(two.entities[0], Entity::Edge(_)));
    let middles = [
        [5.0, 0.0, 0.0],
        [5.0, 20.0, 0.0],
        [5.0, 0.0, 30.0],
        [5.0, 20.0, 30.0],
        [0.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 30.0],
        [10.0, 10.0, 30.0],
        [0.0, 0.0, 15.0],
        [10.0, 0.0, 15.0],
        [0.0, 20.0, 15.0],
        [10.0, 20.0, 15.0],
    ];
    let all = picked(&b, &middles, e, 0.1).unwrap();
    assert_eq!(all.entities.len(), 12);
    assert_eq!(all.first, (0..12).collect::<Vec<_>>());
    assert_eq!(
        picked(&b, &[middle, [10.0, 20.0, 30.0]], e, 0.1),
        ambiguous(e, 1)
    );
    assert_eq!(picked(&b, &[[5.0, -5.0, 0.0]], e, 1.0), none(e, 0));
    assert_eq!(
        each(&picked(&b, &[[5.0, -5.0, 0.0]], e, 6.0).unwrap()),
        vec![two.entities[0]]
    );

    let v = EntityKind::Vertex;
    let corners = picked(&b, &[[10.0, 20.0, 30.0], [0.0, 0.0, 0.0]], v, 0.1).unwrap();
    assert_eq!(corners.entities.len(), 2);
    assert!(
        corners
            .entities
            .iter()
            .all(|c| matches!(c, Entity::Vertex(_)))
    );
    assert_eq!(picked(&b, &[middle], v, 6.0), ambiguous(v, 0));
    assert_eq!(picked(&b, &[middle], v, 1.0), none(v, 0));
    assert_eq!(picked(&b, &[], e, 0.1), Ok(PointPicks::default()));
}

/// The rule's cases: the nearest within the tolerance; none past it; the first point that
/// misses ends the pick and is named; each point its own answer, each entity listed once in
/// the order its first point picked it.
#[test]
fn the_nearest_within_tolerance_is_picked_unless_two_are_equally_near() {
    let b = box_10_20_30();
    let f = EntityKind::Face;
    // 1 from the face x = 0, 4 from y = 0 and 9 from x = 10.
    assert_eq!(
        picked(&b, &[[1.0, 4.0, 15.0]], f, 2.0)
            .unwrap()
            .entities
            .len(),
        1
    );
    assert_eq!(picked(&b, &[[1.0, 4.0, 15.0]], f, 0.5), none(f, 0));
    // As near x = 0 as y = 0 (both 2 away): ambiguous, at the second point.
    assert_eq!(
        picked(&b, &[[1.0, 4.0, 15.0], [2.0, 2.0, 15.0]], f, 3.0),
        ambiguous(f, 1)
    );
    // The first miss ends the pick even when a later point would also miss.
    assert_eq!(
        picked(
            &b,
            &[[1.0, 4.0, 15.0], [5.0, 10.0, 15.0], [2.0, 2.0, 15.0]],
            f,
            3.0
        ),
        none(f, 1)
    );
    // Second point picks the face x = 10, third again x = 0: listed once, first wins.
    let p = picked(
        &b,
        &[[1.0, 4.0, 15.0], [9.0, 4.0, 15.0], [0.5, 9.0, 15.0]],
        f,
        2.0,
    )
    .unwrap();
    assert_eq!(p.entities.len(), 2);
    assert_eq!(p.first, vec![0, 1]);
    assert_eq!(p.place, vec![0, 1, 0]);
    // Nearer one face by just over the coincidence is not ambiguous.
    let q = picked(&b, &[[2.0, 2.0 + 1e-3, 15.0]], f, 3.0).unwrap();
    assert_eq!(q.entities.len(), 1);
}

#[test]
fn hostile_picks_are_refused() {
    let b = common::unit_cube();
    for t in [0.0, -1.0, f64::NAN, f64::INFINITY, MAX_PICK_TOLERANCE] {
        for k in [EntityKind::Edge, EntityKind::Vertex, EntityKind::Face] {
            assert_eq!(
                picked(&b, &[[0.0; 3]], k, t),
                Err(BodyqError::Refused(BodyqRefusal::Tolerance)),
                "{t}"
            );
        }
    }
    assert_eq!(
        picked(&b, &[[f64::NAN, 0.0, 0.0]], EntityKind::Edge, 0.1),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        picked(&b, &[[0.0, f64::INFINITY, 0.0]], EntityKind::Vertex, 0.1),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        picked(&b, &[[0.0; 3]], EntityKind::Shell, 0.1),
        Err(BodyqError::Refused(BodyqRefusal::NotPickable {
            kind: EntityKind::Shell
        }))
    );
}

/// SolidCraft's blend pick (`blend_smlib::resolve`): a pick at the vertex where a cylinder's
/// seam meets its top rim is as near both; the pin's rule finds it ambiguous, the blend's rule
/// (sharp edges first, the first of equal ones) takes the rim. A pick on the seam's middle,
/// clearly nearest the seam, still takes the seam.
#[test]
fn a_blend_pick_takes_the_rim_over_the_seam_at_their_vertex() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &Document::default(),
    )
    .unwrap();
    let body = &m.body;
    let smooth = 0.5_f64.to_radians();
    let seam = body
        .edges()
        .find(|e| {
            matches!(
                tangent_all_along(body, e.id(), smooth, &mut Budget::unlimited(), &Stop::new()),
                Ok(Tangency::Tangent { .. })
            )
        })
        .expect("the wall's seam");
    let top = seam
        .ends()
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .map(scx_brep::Vertex::point)
        .find(|p| (p.z - 7.0).abs() < 1e-9)
        .expect("the seam's top end");
    let at = [top.x, top.y, top.z];
    let e = EntityKind::Edge;
    assert_eq!(picked(body, &[at], e, 0.1), ambiguous(e, 0));
    let blend = PickRule {
        tie: Tie::First,
        smooth: Some(smooth),
    };
    let rim = each(&ruled(body, &[at], e, 0.1, blend).unwrap())[0];
    assert_ne!(rim, Entity::Edge(seam.id()));
    let Entity::Edge(rim) = rim else { panic!() };
    assert!(matches!(
        tangent_all_along(body, rim, smooth, &mut Budget::unlimited(), &Stop::new()),
        Ok(Tangency::NotTangent { .. })
    ));
    let mid = [top.x, top.y, 3.5];
    assert_eq!(
        each(&ruled(body, &[mid], e, 0.1, blend).unwrap()),
        vec![Entity::Edge(seam.id())]
    );
    // the first of equal ones without the smooth test: the lower id of the two
    let first = PickRule {
        tie: Tie::First,
        smooth: None,
    };
    let lower = each(&ruled(body, &[at], e, 0.1, first).unwrap())[0];
    assert!(lower <= Entity::Edge(seam.id()) && lower <= Entity::Edge(rim));
    // a smooth angle out of range is refused
    let bad = PickRule {
        tie: Tie::First,
        smooth: Some(f64::NAN),
    };
    assert_eq!(
        ruled(body, &[at], e, 0.1, bad),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    );
}
