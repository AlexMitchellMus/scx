// Written for solidcorex. Apache-2.0.
//! Sweeps on output (issue 705). Start from what the import hands the caller.

use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_p21::part42::geom::Swept;
use scx_step::write::{
    Child, FileNames, Omitted, Part, Sweep, SweepCause, plan, write, write_files,
};

use super::*;

fn supplied(text: &str) -> (Brep, Sweep) {
    let ex = exchange(text);
    let mut got = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let built = got.built.remove(0);
    let source = *built.source_solid.unwrap();
    let sweep = Sweep {
        source,
        exchange: ex.into(),
        context: got.read.bodies[0].context,
    };
    (built.body, sweep)
}

/// One construction with its own face. No copy of the input's representation
/// or second body. Compare the whole boundary as well as independent formulas.
fn round_trip(text: &str, kind: &str, volume: f64, area: f64, centre: [f64; 3]) -> Solid {
    let (body, sweep) = supplied(text);
    let opts = WriteOptions::default().with_sweep(0, 0, sweep);
    let out = run(|cx| write_bodies("part", &[Body::new(NAME, &body)], &opts, cx)).unwrap();
    assert!(out.omitted.is_empty(), "{:?}", out.omitted);
    assert!(out.faces[0][0].is_empty());
    let file = out.into_parts().0;
    let ex = exchange(&file.text);
    let count = |k| ex.instances().filter(|(_, e)| e.name() == k).count();
    assert_eq!(count("CSG_SHAPE_REPRESENTATION"), 1);
    assert_eq!(count(kind), 1);
    assert_eq!(count("ADVANCED_FACE"), 1);
    for other in [
        "MANIFOLD_SOLID_BREP",
        "SHELL_BASED_SURFACE_MODEL",
        "CSG_SOLID",
        EXTRUDED,
        REVOLVED,
    ] {
        assert_eq!(count(other), 0);
    }
    let got = read(&file.text);
    assert!(got.unbuilt.is_empty() && got.read.skipped.is_empty());
    let [built] = &got.built[..] else {
        panic!("expected one sweep")
    };
    assert_eq!(built.name, NAME);
    assert!(built.body.same_content(&body));
    let m = measure(&built.body);
    near(m.volume, volume, volume, "volume");
    near(m.area, area, area, "area");
    near(
        m.centroid().unwrap().distance(Point3::from_array(centre)),
        0.,
        100.,
        "centre",
    );
    built.source_solid.as_ref().unwrap().solid
}

#[test]
fn the_trimmed_outline_and_its_round_hole_become_one_swept_face() {
    // The lines extend beyond the rectangle. Only their trims bound the area.
    let mut d = Draft::new(PLAIN);
    let corners = [[0., 0.], [10., 0.], [10., 20.], [0., 20.]];
    let sides = [0, 1, 2, 3].map(|i| (d.side(corners[i], corners[(i + 1) % 4]), true));
    let outer = d.boundary("OUTER_BOUNDARY_CURVE", &sides);
    let circle = d.circle([5., 10.], 3.);
    let hole = d.boundary("BOUNDARY_CURVE", &[(circle, false)]);
    let area = d.area(&[hole, outer]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, area, UP, 30.);
    let plate = 200. - 9. * PI;
    let solid = round_trip(
        &part(Unit::Mm, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        30. * plate,
        2. * plate + 30. * (60. + 6. * PI),
        [5., 10., 15.],
    );
    assert!(matches!(
        solid,
        Solid::Extruded {
            swept: Swept::Face(_),
            depth: 30.,
            ..
        }
    ));
}

#[test]
fn a_placed_face_in_inches_keeps_its_position_and_depth_in_millimetres() {
    let place = Place {
        at: [3., -2., 4.],
        z: [1., 0., 0.],
        x: [0., 1., 0.],
    };
    let mut d = Draft::new(place);
    let corners = [[0., 0.], [1., 0.], [1., 2.], [0., 2.]].map(|p| d.point(p));
    let outline = d.add(&format!("POLY_LOOP('',({}))", Draft::refs(&corners)));
    let face = d.face("FACE_SURFACE", &[outline]);
    let records = place.records() + &d.extruded("EXTRUDED_FACE_SOLID", face, UP, 3.);
    let inch = Unit::Inch.mm();
    let solid = round_trip(
        &part(Unit::Inch, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        6. * inch * inch * inch,
        22. * inch * inch,
        [4.5 * inch, -1.5 * inch, 5. * inch],
    );
    let Solid::Extruded {
        depth, direction, ..
    } = solid
    else {
        panic!("extrusion")
    };
    near(depth, 3. * inch, inch, "depth");
    assert_eq!(direction, place.z);
}

#[test]
fn the_depth_of_an_oblique_extrusion_is_along_its_direction() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(0., [10., 20.]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, of, leaning(), 30.);
    let height = 30. * sin(60.0f64.to_radians());
    // The pair of 20 mm sides sweep rectangles. The other pair lean with the path.
    round_trip(
        &part(Unit::Mm, "#40", &records),
        "EXTRUDED_FACE_SOLID",
        200. * height,
        1600. + 20. * height,
        [12.5, 10., height / 2.],
    );
}

#[test]
fn a_full_turn_has_no_end_caps() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(5., [5., 20.]);
    let records = PLAIN.records() + &d.revolved(REVOLVED, of, Y, TAU);
    round_trip(
        &part(Unit::Mm, "#40", &records),
        "REVOLVED_FACE_SOLID",
        1500. * PI,
        750. * PI,
        [0., 10., 0.],
    );
}

#[test]
fn a_quarter_turn_in_degrees_keeps_the_axis_and_both_caps() {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(5., [5., 20.]);
    let records = PLAIN.records() + &d.revolved(REVOLVED, of, Y, 90.);
    let text = degrees(&part(Unit::Mm, "#40", &records), "0.017453292519943295");
    // A quarter of a tube with radii 5 and 10, plus the two 5 by 20 caps.
    let offset = (1000. - 125.) / 3. / (75. * PI / 4.);
    let solid = round_trip(
        &text,
        "REVOLVED_FACE_SOLID",
        375. * PI,
        187.5 * PI + 200.,
        [offset, 10., -offset],
    );
    let Solid::Revolved {
        angle,
        swept: Swept::Face(_),
        ..
    } = solid
    else {
        panic!("revolution")
    };
    near(angle, FRAC_PI_2, PI, "angle");
}

fn box_sweep() -> (Brep, Sweep) {
    let mut d = Draft::new(PLAIN);
    let of = d.rectangle(0., [10., 20.]);
    let records = PLAIN.records() + &d.extruded(EXTRUDED, of, UP, 30.);
    supplied(&part(Unit::Mm, "#40", &records))
}

#[test]
fn a_move_a_missing_profile_or_a_named_face_keeps_the_ordinary_file() {
    let (body, sweep) = box_sweep();
    let doc = Document::default();
    let mut edit = body.edit();
    edit.transform(&Affine::translation(Vec3::new(50., 0., 0.)), &doc)
        .unwrap();
    let moved = edit.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut lost = sweep.clone();
    lost.exchange = Exchange::default().into();
    let named = WriteOptions::default().naming_faces(body.faces().take(1).map(|f| FaceName {
        part: 0,
        body: 0,
        face: f.id(),
        name: "datum face".to_owned(),
    }));
    for (b, request, plain, cause) in [
        (
            &moved,
            sweep.clone(),
            WriteOptions::default(),
            SweepCause::Mismatch,
        ),
        (&body, lost, WriteOptions::default(), SweepCause::Unverified),
        (&body, sweep, named, SweepCause::BoundaryNeeded),
    ] {
        let parts = [Part {
            bodies: vec![Body::new(NAME, b)],
            ..Part::default()
        }];
        let ordinary = run(|cx| write(&parts, 0, &plain, cx))
            .unwrap()
            .into_parts()
            .0
            .text;
        assert!(ordinary.contains("MANIFOLD_SOLID_BREP"));
        let opts = plain.with_sweep(0, 0, request);
        let preview = run(|cx| plan(&parts, 0, &opts, cx)).unwrap();
        let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!(preview.omitted, out.omitted);
        assert_eq!(out.omitted, [(0, Omitted::Sweep { body: 0, cause })]);
        assert_eq!(out.into_parts().0.text, ordinary);
    }
}

#[test]
fn two_occurrences_share_one_sweep_in_the_part_and_in_its_own_file() {
    let turned = Frame::new(Point3::new(50., 0., 0.), Vec3::Z, Vec3::Y).unwrap();
    let (body, sweep) = box_sweep();
    let parts = [
        Part {
            name: "assembly",
            children: vec![Child::new(1, Frame::WORLD), Child::new(1, turned)],
            ..Part::default()
        },
        Part {
            name: "plate",
            bodies: vec![Body::new(NAME, &body)],
            ..Part::default()
        },
    ];
    let opts = WriteOptions::default().with_sweep(1, 0, sweep.clone());
    let out = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(out.omitted.is_empty());
    let got = read(&out.into_parts().0.text);
    let [built] = &got.built[..] else {
        panic!("one sweep for both placements")
    };
    assert!(built.body.same_content(&body));
    let centre = measure(&built.body).centroid().unwrap();
    let mut placed: Vec<_> = got
        .read
        .products
        .placements_of(built.entity)
        .map(|p| p.world.placed().unwrap().apply(centre))
        .collect();
    placed.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(placed.len(), 2);
    assert!(placed[0].distance(Point3::new(5., 10., 15.)) < 1e-9);
    assert!(placed[1].distance(Point3::new(40., 5., 15.)) < 1e-9);

    // In the separate file the part is zero. Its missing body is still reported.
    let opts = opts.with_sweep(1, 1, sweep);
    let names = FileNames::of_parts("assembly.stp", &parts);
    let files = run(|cx| write_files(&parts, 0, &names, &opts, cx)).unwrap();
    assert!(files.structure.omitted.is_empty());
    let file = files.parts.into_iter().next().unwrap().written;
    assert_eq!(
        file.omitted,
        [(
            0,
            Omitted::Sweep {
                body: 1,
                cause: SweepCause::NotABody
            }
        )]
    );
    let got = read(&file.into_parts().0.text);
    assert_eq!(got.built.len(), 1);
    assert!(got.built[0].body.same_content(&body));
}
