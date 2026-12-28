// Written for solidcorex. Apache-2.0.
//! A definition used twice, a plane on its own and the same items split across files.

use super::*;
use scx_p21::protocol::Ap242Edition;
use scx_step::ConstructionKind;
use scx_step::write::{Construction, FileNames, plan, write_files};

fn plane(z: f64) -> Construction<'static> {
    Construction::Plane {
        name: "offset",
        frame: at([0.0, 0.0, z]),
    }
}

fn point() -> Construction<'static> {
    Construction::Point {
        name: "pin",
        position: Point3::new(2.0, 3.0, 2.0),
    }
}

#[test]
fn the_definition_owns_three_items_and_both_uses_place_them() {
    let b = block([0.0; 3], [10.0, 8.0, 3.0]);
    let axis = Construction::Axis {
        name: "drill",
        origin: Point3::new(2.0, 3.0, 0.0),
        direction: at([0.0; 3]).z(),
    };
    for edition in [Ap242Edition::Second, Ap242Edition::Third] {
        let opts = WriteOptions::default().in_edition(edition);
        for z in [2.0, 1.0] {
            let assembly = Part {
                name: "pair",
                children: vec![
                    Child::new(1, at([0.0; 3])),
                    Child::new(1, at([30.0, 0.0, 0.0])),
                ],
                ..Part::default()
            };
            let plate = Part {
                name: "plate",
                bodies: vec![Body::new("plate", &b)],
                construction: vec![plane(z), axis, point()],
                ..Part::default()
            };
            let parts = [assembly, plate];
            let written = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
            assert_eq!(written.edition, edition);
            assert!(written.omitted.is_empty());
            let text = written.into_parts().0.text;
            assert!(!text.contains("ANNOTATION"));
            assert!(!text.contains("GEOMETRIC_ITEM_SPECIFIC_USAGE"));
            let (ex, imp) = read_back(&text);
            let tree = &imp.read.products;
            assert_eq!(tree.parts.len(), 2);
            assert_eq!(tree.placed.len(), 2);
            assert_eq!(imp.built.len(), 1);
            assert!(imp.construction.is_empty());
            close(2.0 * measure(&imp.built[0].body).0, 480.0, 1e-9);
            let items = &tree.construction;
            assert_eq!(items.len(), 3);
            let mut positions = Vec::new();
            for (i, instance) in tree.instances.iter().enumerate() {
                let placed: Vec<_> = tree.construction_of(i).collect();
                if tree.parts[instance.part].name != "plate" {
                    assert!(placed.is_empty());
                    continue;
                }
                assert_eq!(placed.len(), 3);
                let (item, world) = placed[2];
                let local = Point3::from(coords(&ex, item.entity));
                positions.push(world.placed().unwrap().apply(local));
            }
            assert_eq!(
                positions,
                [Point3::new(2.0, 3.0, 2.0), Point3::new(32.0, 3.0, 2.0)]
            );
            let kinds: Vec<_> = items
                .iter()
                .map(|item| (item.name.as_str(), item.kind))
                .collect();
            assert_eq!(
                kinds,
                [
                    ("offset", ConstructionKind::Surface),
                    ("drill", ConstructionKind::Placement),
                    ("pin", ConstructionKind::Point),
                ]
            );
            let surface = get(&ex, items[0].entity);
            assert_eq!(surface.name(), "PLANE");
            assert_eq!(
                placement(&ex, rid(&surface.params()[1])),
                ([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
            );
            let line = get(&ex, items[1].entity);
            assert_eq!(line.name(), "AXIS1_PLACEMENT");
            assert_eq!(coords(&ex, rid(&line.params()[1])), [2.0, 3.0, 0.0]);
            assert_eq!(coords(&ex, rid(&line.params()[2])), [0.0, 0.0, 1.0]);
        }
    }
}

#[test]
fn a_plane_alone_is_a_file_and_an_unreached_plane_is_not() {
    let opts = WriteOptions::default();
    let parts = [
        Part {
            construction: vec![plane(2.0)],
            ..Part::default()
        },
        Part::default(),
    ];
    assert!(matches!(
        run(|cx| plan(&parts, 1, &opts, cx)),
        Err(WriteError::Nothing)
    ));
    assert!(
        run(|cx| plan(&parts, 0, &opts, cx))
            .unwrap()
            .omitted
            .is_empty()
    );
    let file = run(|cx| write(&parts, 0, &opts, cx))
        .unwrap()
        .into_parts()
        .0;
    let (_, imp) = read_back(&file.text);
    assert!(imp.built.is_empty());
    assert_eq!(imp.read.products.construction.len(), 1);
    assert_eq!(imp.read.products.construction[0].name, "offset");
}

#[test]
fn equal_points_keep_their_owners_and_go_in_only_one_file_each() {
    let b = block([0.0; 3], [2.0; 3]);
    let parts = [
        Part {
            name: "pair",
            construction: vec![point()],
            children: vec![Child::new(1, at([0.0; 3]))],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new("plate", &b)],
            construction: vec![point(), point()],
            ..Part::default()
        },
    ];
    let names = FileNames::of_parts("assembly.stp", &parts);
    let mut files = run(|cx| write_files(&parts, 0, &names, &WriteOptions::default(), cx)).unwrap();
    let (_, top) = read_back(&files.structure.into_parts().0.text);
    assert_eq!(top.read.products.construction.len(), 1);
    let (_, leaf) = read_back(&files.parts.pop().unwrap().written.into_parts().0.text);
    let items = leaf.read.products.construction;
    assert_eq!(items.len(), 2);
    assert_ne!(items[0].entity, items[1].entity);
}

#[test]
fn a_bad_item_is_identified_in_the_plan_and_the_write() {
    let opts = WriteOptions::default();
    let bad = Construction::Point {
        name: "pin",
        position: Point3::new(f64::NAN, 0.0, 0.0),
    };
    let mut parts = [Part {
        construction: vec![plane(1.0), bad],
        ..Part::default()
    }];
    for err in [
        run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(),
        run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(),
    ] {
        assert!(matches!(
            err,
            WriteError::Construction {
                part: 0,
                item: 1,
                ..
            }
        ));
    }
    parts[0].construction = vec![point(); scx_step::MAX_CONSTRUCTION + 1];
    assert!(matches!(
        run(|cx| plan(&parts, 0, &opts, cx)),
        Err(WriteError::ConstructionLimit {
            part: 0,
            item: scx_step::MAX_CONSTRUCTION
        })
    ));
}

#[test]
fn the_pmi_axis_and_the_child_share_the_files_construction_limit() {
    use super::pmi::{cylinders, on};
    use scx_step::pmi::{Dimension, Item, Location, Measured, Pmi};
    let b = block_less_cylinder([80.0, 40.0, 30.0], [40.0, 15.0, -1.0], 6.0, 32.0);
    let distance = Measured::Distance {
        location: Location::Linear,
        from: vec![on(0, Item::Centre(cylinders(&b)[0].1))],
        to: vec![on(0, Item::Face(pmi::plane(&b, 0, 0.0)))],
    };
    let mut parts = [
        Part {
            bodies: vec![Body::new("plate", &b)],
            children: vec![Child::new(1, at([0.0; 3]))],
            construction: vec![point(); scx_step::MAX_CONSTRUCTION - 1],
            pmi: Pmi {
                dimensions: vec![Dimension::new(distance, 40.0)],
                ..Pmi::default()
            },
            ..Part::default()
        },
        Part::default(),
    ];
    let opts = WriteOptions::default();
    let accepted = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
    assert!(accepted.omitted.is_empty());
    parts[1].construction.push(point());
    let refused = WriteError::ConstructionLimit { part: 1, item: 0 };
    assert_eq!(run(|cx| plan(&parts, 0, &opts, cx)).unwrap_err(), refused);
    assert_eq!(run(|cx| write(&parts, 0, &opts, cx)).unwrap_err(), refused);
}
