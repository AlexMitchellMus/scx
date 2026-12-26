// Written for solidcorex. Apache-2.0.
//! The section view (PF10127) on boxes whose sections are known by hand: the filled area of a
//! hollow box with a solid in its void, of solids that overlap, on a slanted plane and on one
//! lying in a face; no fill where the mesh is open; and picking only what the cut leaves.

use scx_lab::{Mode, Point};
use scx_lab_view::job::{Request, show};
use scx_lab_view::scene::Scene;
use scx_lab_view::section::{Cut, Facing, Section, Setting, Skin};

/// The body `script` shows.
fn built(script: &str) -> Scene {
    let b = show(&Request {
        seq: 1,
        case: usize::MAX,
        source: format!("describe(\"section\", \"A part to cut\");\n{script}").into(),
        point: Point::new(),
        mode: Mode::Sample,
    });
    assert!(b.failed.is_none(), "{:?}", b.failed);
    b.scene.unwrap_or_else(|e| unreachable!("no scene: {e}"))
}

/// A 10 mm cube from the origin, a 6 mm void in its middle and a loose 2 mm cube in that.
fn nested() -> Scene {
    built(
        "let z = [0.0, 0.0, 1.0];
let cube = box(frame([0.0, 0.0, 0.0], z), 10.0, 10.0, 10.0);
let hollow = box(frame([2.0, 2.0, 2.0], z), 6.0, 6.0, 6.0);
let core = box(frame([4.0, 4.0, 4.0], z), 2.0, 2.0, 2.0);
show(union(subtract(cube, hollow), core));",
    )
}

fn cut(s: &Scene, facing: Facing, at: f64, flip: bool) -> Section {
    let set = Setting {
        on: true,
        facing,
        at: Some(at),
        flip,
    };
    let skin = Skin::of(s);
    Section::of(&skin, Cut::new(&set, at, skin.far()))
}

fn area_is(s: &Section, want: f64) {
    assert!(!s.open && !s.inside_out);
    assert!(
        (s.area() - want).abs() < 1e-9 * (1.0 + want),
        "{} {want}",
        s.area()
    );
}

#[test]
fn the_fill_is_the_material_of_nested_shells() {
    let s = nested();
    for flip in [false, true] {
        for facing in [Facing::X, Facing::Y, Facing::Z] {
            // through the wall alone, the wall and the void, and the loose cube as well
            area_is(&cut(&s, facing, 1.0, flip), 100.0);
            area_is(&cut(&s, facing, 3.0, flip), 100.0 - 36.0);
            area_is(&cut(&s, facing, 5.0, flip), 100.0 - 36.0 + 4.0);
        }
        // upright through two opposite edges of all three cubes: each is as wide as its diagonal
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let slant = Facing::View([half, half, 0.0]);
        let want = (100.0 - 36.0 + 4.0) * std::f64::consts::SQRT_2;
        // (the cut is made a hair, 1e-5 mm, short of the plane, where the walls are narrower)
        let c = cut(&s, slant, 10.0 * half, flip);
        assert!(!c.open && (c.area() - want).abs() < 1e-3, "{}", c.area());
    }
    // in the top face: the half below it ends there, the half above is empty
    area_is(&cut(&s, Facing::Z, 10.0, false), 100.0);
    area_is(&cut(&s, Facing::Z, 10.0, true), 0.0);
    // a post of radius 5 only touches the plane at its side: nothing of it is left there, not
    // the outline of what rounding puts past it
    let post = built("show(cylinder(frame([1.3, 0.0, 0.0], [0.0, 0.0, 1.0]), 5.0, 8.0));");
    let c = cut(&post, Facing::Y, 5.0, true);
    assert!(c.outline.is_empty() && c.fill.is_empty() && !c.open);
}

#[test]
fn solids_that_overlap_fill_once() {
    // a failed Boolean's two inputs, drawn together: a 4 mm cube, and one turned by 45 degrees
    // with a corner in it at (2, 1), whose sides cross the first's at a slant
    let part = |corner: &str, along: &str| {
        let s = built(&format!(
            "show(box(frame({corner}, [0.0, 0.0, 1.0], {along}), 4.0, 4.0, 4.0));"
        ));
        (String::new(), None, s)
    };
    let both = Scene::merge(vec![
        part("[0.0, 0.0, 0.0]", "[1.0, 0.0, 0.0]"),
        part("[2.0, 1.0, 0.0]", "[1.0, 1.0, 0.0]"),
    ]);
    // shared: a triangle 4 wide and 2 high under a rectangle 4 by 1
    area_is(&cut(&both, Facing::Z, 1.0, false), 16.0 + 16.0 - 8.0);
}

#[test]
fn an_open_mesh_has_an_outline_and_no_fill() {
    let mut s = nested();
    // a wall of the outer cube left out, as where the mesher gave a face up: x = 10
    let gone = |t: &[u32; 3]| {
        t.iter()
            .all(|k| s.positions.get(*k as usize).is_some_and(|p| p[0] == 10.0))
    };
    let kept: Vec<bool> = s.triangles.iter().map(|t| !gone(t)).collect();
    assert!(kept.contains(&false));
    let mut keep = kept.iter();
    s.triangles.retain(|_| keep.next() == Some(&true));
    let z = cut(&s, Facing::Z, 5.0, false);
    assert!(z.open && !z.outline.is_empty());
    assert_eq!(z.area(), 0.0, "the void or the wall was filled");
    // cut where the hole is not: whole
    area_is(&cut(&s, Facing::X, 5.0, false), 68.0);
}

#[test]
fn only_what_the_cut_leaves_is_picked() {
    let s = nested();
    let c = cut(&s, Facing::X, 5.0, false);
    // from the side cut away, looking along -x
    let hit = |y: f64, section| s.pick_face([100.0, y, 5.0], [-1.0, 0.0, 0.0], section);
    let at = |h: Option<(usize, f64)>| h.map(|(_, d)| 100.0 - d);
    // the whole cube's near side; cut, the void's far wall where one looks into the void, and
    // nothing on the section itself (the wall, the loose cube)
    for (y, open) in [(3.0, Some(2.0)), (1.0, None), (5.0, None)] {
        assert_eq!(at(hit(y, None)), Some(10.0));
        assert_eq!(at(hit(y, Some(&c))), open, "{y}");
    }
    // from the other side the outside is there as before
    let back = s.pick_face([-100.0, 5.0, 5.0], [1.0, 0.0, 0.0], Some(&c));
    assert_eq!(back.map(|(_, d)| d), Some(100.0));
    // looking down at the top corners: the one cut away is not picked, nor its edge
    let project = |p: [f64; 3]| Some([p[0], p[1]]);
    let vertex = |x: f64| {
        let ray = ([x, 0.1, 100.0], [0.0, 0.0, -1.0]);
        s.pick_vertex(&s.verts, [x, 0.1], 0.5, ray, Some(&c), project)
    };
    let edge = |x: f64| {
        let ray = ([x, 0.1, 100.0], [0.0, 0.0, -1.0]);
        s.pick_edge([x, 0.1], 0.5, ray, Some(&c), project)
    };
    assert!(vertex(0.1).is_some() && vertex(9.9).is_none());
    assert!(edge(3.0).is_some() && edge(7.0).is_none());
}
