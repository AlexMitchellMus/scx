// Written for solidcorex. Apache-2.0.
//! #935: moving a use changes one path. Editing its plate changes both.

use super::*;
use scx_local::{Motion, move_faces};
use scx_num::math::Affine;
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};
use scx_step::ProductTree;
use scx_surface::Surface;
use scx_testkit::bodies::made::{Hole, plate};

fn save(parts: &[Part<'_>], root: usize) -> String {
    let options = WriteOptions::default().in_edition(Ap242Edition::Third);
    let file = run(|cx| write(parts, root, &options, cx)).unwrap();
    assert_eq!(file.omitted, []);
    file.into_parts().0.text
}

fn input() -> String {
    let hole = Hole {
        centre: [15.0, 10.0],
        radius: 4.0,
    };
    let body = plate(&at([0.0; 3]), [30.0, 20.0], mm(5.0), &[hole], &doc())
        .unwrap()
        .body;
    let child = |name, x| Child {
        name,
        ..Child::new(1, at([x, 0.0, 0.0]))
    };
    let parts = [
        Part {
            name: "Pair",
            // Write the second use first so that taking the second record would move A.
            children: vec![child("B", 80.0), child("A", 20.0)],
            ..Part::default()
        },
        Part {
            name: "Plate",
            bodies: vec![Body::new("Plate", &body)],
            ..Part::default()
        },
    ];
    save(&parts, 0)
}

/// Check each path from the assembly to the one built body. Only the typed tree and
/// geometry leave this function, never the Part 21 text or its exchange.
fn checked(
    text: String,
    expected: [(&str, f64, f64); 2],
    volume: f64,
) -> (ProductTree, Brep, FaceId) {
    let (ex, imp) = read_back(&text);
    assert_eq!(
        of_exchange(&ex).protocol,
        Protocol::Ap242(Some(Ap242Edition::Third))
    );
    let report = &imp.read.report;
    assert!(report.warnings.is_empty(), "{:?}", report.warnings);
    assert!(report.raised.is_empty(), "{:?}", report.raised);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let built = imp.built.into_iter().next().unwrap();
    assert!(built.findings.is_clean(), "{:?}", built.findings);
    assert!(built.notes.is_empty(), "{:?}", built.notes);
    assert_eq!(solids(&ex), [built.entity]);
    let tree = imp.read.products;
    assert_eq!(tree.parts.len(), 2);
    assert_eq!(tree.instances.len(), 3);
    assert_eq!(tree.placed.len(), 2);
    let root = tree
        .instances
        .iter()
        .position(|i| i.parent.is_none())
        .unwrap();
    let assembly = &tree.parts[tree.instances[root].part];
    assert_eq!(assembly.name, "Pair");
    let plate = tree.parts.iter().position(|p| p.name == "Plate").unwrap();
    let (wall, bore) = {
        let mut walls = built.body.faces().filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), c)),
            _ => None,
        });
        let only = walls.next().unwrap();
        assert!(walls.next().is_none());
        only
    };
    close(bore.frame().origin().x, 15.0, 1e-12);
    close(bore.frame().origin().y, 10.0, 1e-12);
    for (name, x, diameter) in expected {
        let placed = tree
            .placed
            .iter()
            .find(|p| {
                tree.instances[p.instance]
                    .by
                    .as_ref()
                    .is_some_and(|u| u.name == name)
            })
            .unwrap_or_else(|| panic!("missing Pair/{name}"));
        let child = &tree.instances[placed.instance];
        assert_eq!(child.parent, Some(root), "{name}");
        assert_eq!(child.part, plate, "{name}");
        let usage = get(&ex, child.by.as_ref().unwrap().entity);
        assert_eq!(usage.name(), "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        assert_eq!(usage.params()[1].as_str(), Some(name));
        assert_eq!(rid(&usage.params()[3]), assembly.definition);
        assert_eq!(rid(&usage.params()[4]), tree.parts[plate].definition);
        assert_eq!(tree.shapes[placed.shape].part, plate);
        assert_eq!(placed.body, built.entity, "{name}");
        assert_eq!(child.world, placed.world, "{name}");
        assert_eq!(
            *placed.world.placed().unwrap(),
            Affine::translation(Vec3::new(x, 0.0, 0.0)),
            "{name}"
        );
        close(2.0 * bore.radius().mm(), diameter, 1e-12);
    }
    close(measure(&built.body).0, volume, 1e-9);
    (tree, built.body, wall)
}

/// The two-level assembly as writer input, retaining each use's part index.
fn parts<'a>(tree: &'a ProductTree, body: &'a Brep) -> (Vec<Part<'a>>, usize) {
    let mut parts: Vec<_> = tree
        .parts
        .iter()
        .map(|p| Part {
            name: &p.name,
            ..Part::default()
        })
        .collect();
    let root = tree
        .instances
        .iter()
        .find(|i| i.parent.is_none())
        .unwrap()
        .part;
    let owner = tree.parts.iter().position(|p| p.name == "Plate").unwrap();
    parts[owner]
        .bodies
        .push(Body::new(&tree.parts[owner].name, body));
    for placed in &tree.placed {
        let child = &tree.instances[placed.instance];
        let a = child.world.placed().unwrap();
        let placement = Frame::from_axes(a.apply(Point3::ORIGIN), a.x_axis(), a.z_axis()).unwrap();
        parts[root].children.push(Child {
            name: &child.by.as_ref().unwrap().name,
            ..Child::new(child.part, placement)
        });
    }
    (parts, root)
}

#[test]
fn move_one_use_then_widen_the_shared_bore_in_e3() {
    let original = 3000.0 - 80.0 * PI;
    let text = input();
    let ex = parse(&text).unwrap().exchange;
    let uses: Vec<_> = ex
        .instances()
        .filter(|(_, e)| e.name() == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        .map(|(_, e)| e.params()[1].as_str())
        .collect();
    assert_eq!(uses, [Some("B"), Some("A")], "the file's own order");
    let (tree, body, _) = checked(text, [("A", 20.0, 8.0), ("B", 80.0, 8.0)], original);
    let (mut pair, root) = parts(&tree, &body);
    let second = pair[root]
        .children
        .iter_mut()
        .find(|c| c.name == "B")
        .unwrap();
    let shift = Affine::translation(Vec3::new(5.0, 0.0, 0.0));
    second.placement = second.placement.transformed(&shift).unwrap().0;

    let (tree, body, wall) = checked(
        save(&pair, root),
        [("A", 20.0, 8.0), ("B", 85.0, 8.0)],
        original,
    );
    // The outward normal of the material points into the hole.
    let wider = run(|cx| move_faces(&body, &[wall], Motion::Offset(mm(-0.05)), cx)).unwrap();
    let found = run(|cx| scx_check::check(&wider.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let (pair, root) = parts(&tree, &wider.body);
    checked(
        save(&pair, root),
        [("A", 20.0, 8.1), ("B", 85.0, 8.1)],
        3000.0 - 82.0125 * PI,
    );
}
