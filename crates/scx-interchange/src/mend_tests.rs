// Written for solidcorex. Apache-2.0.
//! The pin's `faceted_exchange::mend` tests, on [`Point3`] corners. Every volume below is a
//! box's (or an L's) by hand: width times depth times height.

use super::*;
use crate::extrusion::ProfileExtrusion;
use crate::geometry::Placement;

fn block(x: f64, y: f64, z: f64, [w, d, h]: [f64; 3]) -> Mesh {
    ProfileExtrusion {
        profile: &[[0.0, 0.0], [w, 0.0], [w, d], [0.0, d]],
        holes: &[],
        analytic_rings: &[],
        depth_mm: h,
        direction: Vec3::Z,
        placement: &Placement {
            origin: Point3::new(x, y, z),
            ..Placement::default()
        },
    }
    .to_mesh()
    .unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn both(first: &Mesh, second: &Mesh) -> Mesh {
    let mut both = first.clone();
    both.append(second).unwrap();
    both
}

/// The mesh with only its first `n` triangles.
fn first_triangles(mesh: &Mesh, n: usize) -> Mesh {
    Mesh::new(mesh.positions().to_vec(), mesh.triangles()[..n].to_vec())
}

/// The mesh with its first `n` triangles turned round.
fn turned_first(mesh: &Mesh, n: usize) -> Mesh {
    let triangles = mesh
        .triangles()
        .iter()
        .enumerate()
        .map(|(at, &[a, b, c])| if at < n { [a, c, b] } else { [a, b, c] })
        .collect();
    Mesh::new(mesh.positions().to_vec(), triangles)
}

#[test]
fn solids_that_touch_over_a_whole_face_become_one_solid() {
    let parts = [
        block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
        block(100.0, 0.0, 0.0, [50.0, 100.0, 100.0]),
    ];
    // Side by side as they come, the face between them is there twice.
    assert!(!shown_closed(&both(&parts[0], &parts[1])));

    let joined = join(&parts);
    assert!(shown_closed(&joined));
    // Two boxes of 12 triangles less the shared face's two on each.
    assert_eq!(joined.triangles().len(), 24 - 4);
    // 100 x 100 x 100 and 50 x 100 x 100.
    assert!(
        (joined.volume_mm3() - 1.5e6).abs() < 1e-3,
        "{}",
        joined.volume_mm3()
    );
}

#[test]
fn a_surface_given_with_both_sides_keeps_one() {
    let mut pane = Mesh::default();
    let corners = [
        p(0.0, 0.0, 0.0),
        p(1000.0, 0.0, 0.0),
        p(1000.0, 0.0, 1500.0),
        p(0.0, 0.0, 1500.0),
    ];
    pane.push_face(&corners, &[[0, 1, 2], [0, 2, 3]]).unwrap();
    pane.push_face(&corners, &[[0, 2, 1], [0, 3, 2]]).unwrap();
    let joined = join(&[pane]);
    assert_eq!((joined.triangles().len(), joined.positions().len()), (2, 4));
    // And a closed box given twice is that box once, not nothing.
    let twice = join(&[
        block(0.0, 0.0, 0.0, [10.0, 10.0, 10.0]),
        block(0.0, 0.0, 0.0, [10.0, 10.0, 10.0]),
    ]);
    assert!(shown_closed(&twice));
    assert!((twice.volume_mm3() - 1000.0).abs() < 1e-6);
}

#[test]
fn faces_that_meet_part_way_along_an_edge_share_whole_edges() {
    // A box whose top is two rectangles, while the sides run the whole length: the sides' top
    // edges meet the rectangles' corners half way.
    let mut mesh = Mesh::default();
    let mut quad = |a, b, c, d| {
        mesh.push_face(&[a, b, c, d], &[[0, 1, 2], [0, 2, 3]])
            .unwrap();
    };
    quad(
        p(0., 0., 0.),
        p(0., 10., 0.),
        p(20., 10., 0.),
        p(20., 0., 0.),
    );
    quad(
        p(0., 0., 5.),
        p(10., 0., 5.),
        p(10., 10., 5.),
        p(0., 10., 5.),
    );
    quad(
        p(10., 0., 5.),
        p(20., 0., 5.),
        p(20., 10., 5.),
        p(10., 10., 5.),
    );
    quad(p(0., 0., 0.), p(20., 0., 0.), p(20., 0., 5.), p(0., 0., 5.));
    quad(
        p(20., 10., 0.),
        p(0., 10., 0.),
        p(0., 10., 5.),
        p(20., 10., 5.),
    );
    quad(p(0., 10., 0.), p(0., 0., 0.), p(0., 0., 5.), p(0., 10., 5.));
    quad(
        p(20., 0., 0.),
        p(20., 10., 0.),
        p(20., 10., 5.),
        p(20., 0., 5.),
    );
    let mesh = mesh.welded().unwrap();
    assert!(!shown_closed(&mesh));
    let joined = join(&[mesh]);
    assert!(shown_closed(&joined), "{joined:?}");
    // 20 x 10 x 5.
    assert!(
        (joined.volume_mm3() - 1000.0).abs() < 1e-6,
        "{}",
        joined.volume_mm3()
    );
}

#[test]
fn solids_that_touch_along_an_edge_stay_two_solids_in_one_mesh() {
    // Two boxes corner to corner, sharing the edge at x = 100, y = 100.
    let parts = [
        block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
        block(100.0, 100.0, 0.0, [100.0, 100.0, 100.0]),
    ];
    let side_by_side = both(&parts[0], &parts[1]);
    assert!(!shown_closed(&side_by_side));

    let joined = join(&parts);
    assert!(shown_closed(&joined));
    // Each box its own 12 triangles and 8 corners.
    assert_eq!(
        (joined.triangles().len(), joined.positions().len()),
        (24, 16)
    );
    assert!(
        (joined.volume_mm3() - 2e6).abs() < 1e-3,
        "{}",
        joined.volume_mm3()
    );
    // The corners told apart are where they were, to all but the last bit.
    let far = joined
        .positions()
        .iter()
        .map(|p| {
            p.to_array()
                .iter()
                .map(|c| (c - c.round()).abs())
                .fold(0.0, f64::max)
        })
        .fold(0.0, f64::max);
    assert!(far < 1e-9, "{far}");
    // One shell given as both boxes comes apart the same way.
    assert!(shown_closed(&join(&[side_by_side])));
    // And each is a solid of its own for whoever wants them apart.
    let apart = solids(&joined).unwrap();
    assert_eq!(apart.len(), 2);
    assert!(apart.iter().all(|one| shown_closed(one)
        && (one.volume_mm3() - 1e6).abs() < 1e-3
        && one.positions().len() == 8));
    // A box alone is one.
    assert_eq!(solids(&parts[0]).unwrap().len(), 1);
}

#[test]
fn blocks_that_lie_against_each_other_are_one_solid_and_a_block_apart_is_another() {
    // As a wall comes cut round a window: a block, a narrower one standing on part of its
    // top; and a third that touches neither.
    let parts = [
        block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
        block(0.0, 0.0, 100.0, [50.0, 100.0, 100.0]),
        block(300.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
    ];
    let joined = join(&parts);
    assert!(shown_closed(&joined));
    assert_eq!(islands(&joined).len(), 3);
    let mut apart = solids(&joined).unwrap();
    apart.sort_by(|a, b| a.volume_mm3().total_cmp(&b.volume_mm3()));
    assert_eq!(apart.len(), 2);
    // The lone block, and the block with half a block on it.
    assert!(
        (apart[0].volume_mm3() - 1e6).abs() < 1e-3 && (apart[1].volume_mm3() - 1.5e6).abs() < 1e-3
    );
    assert!(apart.iter().all(shown_closed));
}

#[test]
fn a_solid_that_touches_itself_along_an_edge_is_closed() {
    // A square ring of four blocks, the last a step short, so that the first and the last
    // meet along one edge only: one solid, with four faces at that edge.
    let parts = [
        block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
        block(100.0, 0.0, 0.0, [100.0, 100.0, 100.0]),
        block(100.0, 100.0, 0.0, [100.0, 100.0, 100.0]),
        block(0.0, 100.0, 0.0, [100.0, 100.0, 100.0]),
    ];
    let mut shell = Mesh::default();
    for part in &parts[..3] {
        shell.append(part).unwrap();
    }
    let three = join(std::slice::from_ref(&shell));
    assert!(shown_closed(&three));
    assert!(
        (three.volume_mm3() - 3e6).abs() < 1e-3,
        "{}",
        three.volume_mm3()
    );
    // All four meet along the edge in the middle, two and two across it.
    let four = join(&parts);
    assert!(shown_closed(&four));
    assert!(
        (four.volume_mm3() - 4e6).abs() < 1e-3,
        "{}",
        four.volume_mm3()
    );
}

#[test]
fn a_fin_of_no_area_on_an_edge_leaves_the_solid_closed() {
    // A box, and on one of its edges a triangle with its third corner on that edge, there
    // both ways round: what a face with a vertex on a straight run leaves.
    let mut shell = block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]);
    let fin = [p(0.0, 0.0, 0.0), p(100.0, 0.0, 0.0), p(40.0, 0.0, 0.0)];
    shell.push_face(&fin, &[[0, 1, 2], [1, 0, 2]]).unwrap();
    let joined = join(std::slice::from_ref(&shell));
    assert!(shown_closed(&joined));
    assert!(
        (joined.volume_mm3() - 1e6).abs() < 1e-3,
        "{}",
        joined.volume_mm3()
    );
    // The same beside another solid.
    let joined = join(&[shell, block(300.0, 0.0, 0.0, [10.0, 10.0, 10.0])]);
    assert!(shown_closed(&joined));
}

#[test]
fn corners_a_hair_apart_are_one_whichever_side_of_a_grid_line_they_fall() {
    // Two boxes face to face, the second written with its numbers a few tenths of a
    // micrometre off, at a place where rounding to the micrometre parts them.
    let first = block(0.0, 0.0, 0.0, [100.0004, 100.0, 100.0]);
    let second = block(100.0, 0.0, 0.0, [50.0, 100.0, 100.0]).mapped(|q| {
        if q.x < 101.0 {
            p(100.0006, q.y, q.z)
        } else {
            q
        }
    });
    let joined = join(&[first, second]);
    assert!(shown_closed(&joined));
    assert_eq!(joined.triangles().len(), 24 - 4);
}

#[test]
fn a_shell_with_one_facet_left_out_is_closed_with_it() {
    let full = block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]);
    let shell = first_triangles(&full, full.triangles().len() - 1);
    assert!(!shown_closed(&shell));
    let joined = join(&[shell]);
    assert!(shown_closed(&joined));
    assert!(
        (joined.volume_mm3() - 1e6).abs() < 1e-3,
        "{}",
        joined.volume_mm3()
    );
}

#[test]
fn a_surface_whose_faces_look_either_way_is_closed_once_each_looks_outwards() {
    // A box with one of its faces written the other way round, as a surface model's faces
    // may be; and one written inside out altogether.
    let one_wrong = turned_first(&block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]), 2);
    let inside_out = block(0.0, 0.0, 0.0, [100.0, 100.0, 100.0]).inside_out();
    for surface in [one_wrong, inside_out] {
        assert!(!shown_closed(&surface) || surface.volume_mm3() < 0.0);
        let joined = join(&[surface]);
        assert!(shown_closed(&joined));
        assert!(
            (joined.volume_mm3() - 1e6).abs() < 1e-3,
            "{}",
            joined.volume_mm3()
        );
    }
}

#[test]
fn faces_that_lie_on_each_other_in_part_lose_what_they_share() {
    // Signed area seen from +z.
    let area = |points: &[Point3], triangles: &[[u32; 3]]| -> f64 {
        triangles
            .iter()
            .map(|t| t.map(|i| points[i as usize]))
            .map(|[a, b, c]| ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)) / 2.0)
            .sum()
    };
    let sheet = |triangles: Vec<[u32; 3]>| Sheet {
        part: vec![0; triangles.len()],
        triangles,
    };
    // A square of two triangles looking up, and inside it a smaller one looking down: a face
    // a cut left lying on the one it was cut from.
    let square = [
        p(0.0, 0.0, 5.0),
        p(100.0, 0.0, 5.0),
        p(100.0, 100.0, 5.0),
        p(0.0, 100.0, 5.0),
    ];
    let small = [
        p(20.0, 20.0, 5.0),
        p(60.0, 20.0, 5.0),
        p(60.0, 70.0, 5.0),
        p(20.0, 70.0, 5.0),
    ];
    let points: Vec<Point3> = square.iter().chain(&small).copied().collect();
    let (cut, out) = flatten(
        &points,
        &sheet(vec![[0, 1, 2], [0, 2, 3], [4, 6, 5], [4, 7, 6]]),
    )
    .unwrap();
    // What is left is the square less the small one (40 x 50), all looking up.
    assert!(
        (area(&cut, &out.triangles) - (10_000.0 - 2_000.0)).abs() < 1e-6,
        "{}",
        area(&cut, &out.triangles)
    );
    assert!(
        out.triangles
            .iter()
            .all(|t| area(&cut, std::slice::from_ref(t)) > 0.0)
    );
    assert_eq!(out.part.len(), out.triangles.len());

    // Looking the same way, the later gives way: the square is there once.
    let (cut, out) = flatten(
        &points,
        &sheet(vec![[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]]),
    )
    .unwrap();
    assert!(
        (area(&cut, &out.triangles) - 10_000.0).abs() < 1e-6,
        "{}",
        area(&cut, &out.triangles)
    );
    // And faces that only meet along an edge are left alone.
    assert!(flatten(&cut, &sheet(vec![[0, 1, 2], [0, 2, 3]])).is_none());
}

#[test]
fn what_is_open_in_the_file_stays_as_it_is() {
    let open = first_triangles(&block(0.0, 0.0, 0.0, [10.0, 10.0, 10.0]), 10);
    let joined = join(std::slice::from_ref(&open));
    assert_eq!(joined.triangles().len(), 10);
    assert!(!shown_closed(&joined));
    assert!(join(&[]).triangles().is_empty() && join(&[Mesh::default()]).triangles().is_empty());
}

#[test]
fn a_cavity_belongs_to_the_solid_that_winds_round_it() {
    // An L-shaped solid: a cavity in its material is its own; one in the notch of the L lies
    // within its box but outside it, and a separate inside-out box is no cavity.
    let host = ProfileExtrusion {
        profile: &[
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 40.0],
            [40.0, 40.0],
            [40.0, 100.0],
            [0.0, 100.0],
        ],
        holes: &[],
        analytic_rings: &[],
        depth_mm: 100.0,
        direction: Vec3::Z,
        placement: &Placement::default(),
    }
    .to_mesh()
    .unwrap();
    let cavity = block(5.0, 5.0, 5.0, [10.0, 10.0, 10.0]).inside_out();
    let in_notch = block(60.0, 60.0, 20.0, [20.0, 20.0, 20.0]).inside_out();
    let away = block(300.0, 0.0, 0.0, [10.0, 10.0, 10.0]).inside_out();
    let shells = [host.clone(), cavity.clone(), in_notch, away.clone()];
    assert_eq!(cavity_owners(&shells), Ok(vec![None, Some(0), None, None]));
    // An owner that names a corner it does not have is refused.
    let mut triangles = host.triangles().to_vec();
    triangles.push([0, 1, 999]);
    let broken = Mesh::new(host.positions().to_vec(), triangles);
    assert_eq!(
        cavity_owners(&[broken, cavity.clone()]),
        Err(MeshRefusal::Invalid)
    );
    // Outward keeps the cavity looking into the solid and turns the separate box.
    let all = both(&both(&host, &cavity), &away);
    let outward = outward(&all).unwrap();
    // The L (100 x 40 + 40 x 60, 100 deep), less the cavity, plus the box turned out.
    let expected = (100.0 * 40.0 + 40.0 * 60.0) * 100.0 - 1000.0 + 1000.0;
    assert!(
        (outward.volume_mm3() - expected).abs() < 1e-6,
        "{}",
        outward.volume_mm3()
    );
    assert_eq!(islands(&outward).len(), 3);
}
