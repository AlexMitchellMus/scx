// Written for solidcorex. Apache-2.0.
//! A face that winds round its surface, a thread's cylinder, is written in pieces of less than a
//! turn (#2462, PF11792). The file is judged by its own records ([`records`]), read without this
//! crate's reader, and by the volume of the body it reads back as.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeShape, EdgeUse, Face, FaceId, LoopRecord, UseGeom, VertexRecord,
};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_step::ids::Version;
use scx_step::nets::{self, Limits};
use scx_step::pmi::{Datum, Dimension, Item, Location, Measured, On, Standard};
use scx_step::write::{
    Body, Colour, FaceName, Identifier, Ids, KeptNets, Mesh, MeshEdge, MeshFace, NewItem, Part,
    Target, Uncut, WriteOptions, Written, write, write_bodies,
};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

#[path = "wound/bodies.rs"]
mod bodies;
#[path = "wound/records.rs"]
mod records;

use bodies::{ball, barrel, coil, less, ring, rod, sleeve, square, turned};
use records::{Seen, check};

const O: Point3 = Point3::ORIGIN;

fn doc() -> Document {
    Document::default()
}

fn volume(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn written(b: &Brep) -> Written {
    let doc = doc();
    let mut cx = PlainCx::new();
    let options = WriteOptions::default();
    write_bodies("part", &[Body::new("part", b)], &options, &mut cx.cx(&doc)).unwrap()
}

/// Writes `b`, checks the file's records, reads it back and compares the volume.
#[track_caller]
fn sound(b: &Brep) -> Seen {
    let seen = sound_within_a_turn(b);
    // a body of one turn stays whole, and what is cut is cut to less
    assert!(
        seen.faces == b.faces().len() || seen.widest < 1.0 - 1e-6,
        "{seen:?}"
    );
    seen
}

/// [`sound`], for a body with a face cut beside one of just a turn that is not.
#[track_caller]
fn sound_within_a_turn(b: &Brep) -> Seen {
    let w = written(b);
    assert!(w.uncut.is_empty(), "{:?}", w.uncut);
    let mut entities: BTreeMap<FaceId, Vec<u64>> = BTreeMap::new();
    for &(face, entity) in &w.faces[0][0] {
        entities.entry(face).or_default().push(entity);
    }
    let text = &w.into_parts().0.text;
    let seen = check(text);
    // every piece of a face that is cut is half a turn wide at most, in a direction it is cut in
    for piece in entities.values().filter(|e| e.len() > 1).flatten() {
        if let Some(width) = seen.widths.get(piece) {
            assert!(*width < 0.5 + 1e-9, "#{piece}: {width}");
        }
    }
    assert!(seen.widest < 1.0 + 1e-9, "{seen:?}");
    let doc = doc();
    let mut cx = PlainCx::new();
    let ex = scx_p21::parse(text).unwrap().exchange;
    let back = import(&ex, &ReadOptions::default(), &mut cx.cx(&doc)).unwrap();
    assert!(back.unbuilt.is_empty(), "{:?}", back.unbuilt);
    assert_eq!(back.built.len(), 1);
    let built = &back.built[0];
    assert!(built.findings.list.is_empty(), "{:?}", built.findings.list);
    let (v, own) = (volume(&built.body), volume(b));
    assert!((v - own).abs() < 1e-6 * own, "{v} read, {own} written");
    // the pieces stay the faces they are in the file
    assert_eq!(built.body.faces().len(), seen.faces);
    seen
}

/// Pappus: `area` times the way its middle goes round at radius `r`, `turns` times.
fn swept(area: f64, r: f64, turns: f64) -> f64 {
    area * 2.0 * PI * r * turns
}

/// The volume of a tube.
fn tube(a: f64, b: f64, h: f64) -> f64 {
    PI * (b * b - a * a) * h
}

#[test]
fn the_issues_thread_is_written_in_pieces_at_every_length() {
    for turns in [1.0, 2.0, 4.0] {
        let b = sleeve(turns, &doc());
        // the groove's part past the bore: a triangle 0.45 deep on 0.45, a third of the way in
        let area = 0.5 * 0.45 * 0.45;
        let truth = tube(28.6, 31.0, 8.0) - swept(area, 28.6 + 0.15, turns);
        let v = volume(&b);
        assert!((v - truth).abs() < 1e-3, "{v} for {truth}");
        let seen = sound(&b);
        // the outside has its seam, and so has the bore that is not cut
        let slit = if turns > 1.0 { 1 } else { 2 };
        assert_eq!((seen.slit, seen.rings), (slit, 0), "{turns}: {seen:?}");
    }
}

#[test]
fn a_square_groove_is_written_in_pieces_at_every_length() {
    for turns in [1.0, 1.02, 2.0, 4.0, 40.0] {
        let b = square(turns, &doc());
        let h = (2.0 * turns + 4.0_f64).max(10.0);
        let truth = tube(10.0, 14.0, h) - swept(1.0, 10.5, turns);
        let v = volume(&b);
        assert!((v - truth).abs() < 1e-3, "{v} for {truth}");
        let seen = sound(&b);
        // two pieces a turn at least of the bore's land and of the groove's floor
        let least = if turns > 1.0 { 4.0 * turns } else { 2.0 };
        assert!(seen.round as f64 >= least, "{turns}: {seen:?}");
    }
}

#[test]
fn a_left_handed_groove_on_the_outside() {
    let doc = doc();
    for turns in [1.0, 2.5] {
        let blank = turned(
            &[(6.0, 0.0), (10.0, 0.0), (10.0, 12.0), (6.0, 12.0)],
            O,
            &doc,
        );
        let p = [(9.0, 9.0), (10.5, 9.0), (10.5, 10.0), (9.0, 10.0)];
        let b = less(&blank, &coil(&p, -2.0, turns, 0.0, O, &doc), &doc);
        let truth = tube(6.0, 10.0, 12.0) - swept(1.0, 9.5, turns);
        let v = volume(&b);
        assert!((v - truth).abs() < 1e-3, "{v} for {truth}");
        sound(&b);
    }
}

#[test]
fn a_groove_through_one_end_and_through_both() {
    let doc = doc();
    let blank = turned(&[(6.0, 0.0), (10.0, 0.0), (10.0, 6.0), (6.0, 6.0)], O, &doc);
    for (from, turns) in [(-1.5, 3.0), (-1.5, 5.0)] {
        let p = [
            (9.0, from),
            (10.5, from),
            (10.5, from + 1.0),
            (9.0, from + 1.0),
        ];
        sound(&less(&blank, &coil(&p, 2.0, turns, 0.0, O, &doc), &doc));
    }
}

#[test]
fn a_groove_on_a_cone() {
    let doc = doc();
    // a cone that widens by 1 in 10, and a groove that widens with it by 0.2 a turn
    let blank = turned(
        &[(6.0, 0.0), (10.0, 0.0), (11.2, 12.0), (6.0, 12.0)],
        O,
        &doc,
    );
    let p = [(9.3, 1.0), (11.0, 1.0), (11.0, 2.0), (9.3, 2.0)];
    sound(&less(&blank, &coil(&p, 2.0, 4.0, 0.2, O, &doc), &doc));
}

#[test]
fn a_hole_across_the_thread() {
    let doc = doc();
    for turns in [2.0, 4.0] {
        let bore = rod(
            Point3::new(0.0, 0.0, 4.0),
            Vec3::X,
            Vec3::Z,
            1.2,
            20.0,
            &doc,
        );
        sound(&less(&square(turns, &doc), &bore, &doc));
    }
}

/// A small hole in the land that no line of the cut meets stays a hole of its piece.
#[test]
fn a_hole_inside_one_piece() {
    let doc = doc();
    for turn in [0.0_f64, 0.7, 1.4, 2.1, 2.8, 3.5, 4.2, 4.9, 5.6] {
        let axis = Vec3::new(scx_num::fmath::cos(turn), scx_num::fmath::sin(turn), 0.0);
        let bore = rod(Point3::new(0.0, 0.0, 8.5), axis, Vec3::Z, 0.3, 20.0, &doc);
        sound(&less(&square(2.0, &doc), &bore, &doc));
    }
}

/// A ball's groove runs round its poles, a ring's round its axis.
#[test]
fn a_groove_on_a_ball_and_on_a_ring() {
    let doc = doc();
    for turns in [1.0, 1.02, 2.5] {
        let p = [(8.5, -2.5), (11.0, -2.5), (11.0, -1.5), (8.5, -1.5)];
        let groove = coil(&p, 2.0, turns, 0.0, O, &doc);
        let b = less(&ball(10.0, &doc), &groove, &doc);
        // one whole turn leaves no angle free for a seam: the ball is cut then too
        let seen = if turns > 1.0 {
            sound(&b)
        } else {
            sound_within_a_turn(&b)
        };
        assert!(seen.faces > b.faces().len());
        let p = [(12.5, -2.0), (15.0, -2.0), (15.0, -1.0), (12.5, -1.0)];
        let groove = coil(&p, 1.5, turns, 0.0, O, &doc);
        sound(&less(
            &ring(Vec3::Z, Vec3::X, 10.0, 4.0, &doc),
            &groove,
            &doc,
        ));
    }
}

/// A groove on a ring whose land is cut again along the other direction. No line of that crosses the
/// strip between two turns, which keeps its loop as an outer one, with a small hole in it too.
#[test]
fn a_ring_cut_both_ways() {
    let doc = doc();
    let p = [(26.0, -3.5), (31.0, -3.5), (31.0, -2.5), (26.0, -2.5)];
    let groove = coil(&p, 3.0, 2.2, 0.0, O, &doc);
    let b = less(&ring(Vec3::Z, Vec3::X, 20.0, 8.0, &doc), &groove, &doc);
    let pieces = |b: &Brep| {
        let land = |f: &Face<'_>| matches!(f.surface(), Surface::Torus(_));
        let land = b.faces().find(land).unwrap().id();
        let w = written(b);
        w.faces[0][0].iter().filter(|x| x.0 == land).count()
    };
    // two lines one way give five at most: the two halves with a strip each, and the end's
    assert_eq!(pieces(&b), 7);
    let seen = sound(&b);
    // half a turn on, in the middle of the strip over it: the hole goes through this side only
    let from = Point3::new(-20.0, 0.0, 0.0);
    let holed = less(&b, &rod(from, -Vec3::X, Vec3::Z, 0.3, 20.0, &doc), &doc);
    assert_eq!(pieces(&holed), 7);
    assert_eq!(sound(&holed).round, seen.round + 1);
}

/// A vertex inside the land, a loop of its own, on no line of a cut. The pieces would lose it, so the
/// land stays whole with its point and is listed; the groove's floor is cut as ever.
#[test]
fn a_point_inside_a_wound_face_is_not_lost() {
    let doc = doc();
    let plain = square(2.0, &doc);
    for turn in [0.1, 0.4, 0.8] {
        let on = |f: &Face<'_>| {
            let Surface::Cylinder(k) = f.surface() else {
                return false;
            };
            k.radius().mm() == 10.0
        };
        let land = plain.faces().find(on).unwrap();
        let (land, surface) = (land.id(), land.surface().clone());
        let u = turn * surface.domain().u.period().unwrap();
        // the point at the height 8.5: the wall's own height runs straight along it
        let [low, one] = [0.0, 1.0].map(|v| surface.point(Point2::new(u, v)).z);
        let uv = Point2::new(u, (8.5 - low) / (one - low));
        let at = surface.point(uv);
        let mut draft = plain.edit();
        let v = draft.add_vertex(VertexRecord::new(at)).unwrap();
        let point = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
        let point = draft.add_edge(point).unwrap();
        let own = EdgeUse::new(point, Sense::Forward, UseGeom::Point(uv));
        let own = LoopRecord::new(vec![own]);
        draft.edit_face(land, |f| f.loops.push(own)).unwrap();
        let (b, _) = draft.finish(&doc).unwrap();
        let w = written(&b);
        let count = |f| w.faces[0][0].iter().filter(|x| x.0 == f).count();
        let entity = w.faces[0][0].iter().find(|x| x.0 == land).unwrap().1;
        assert_eq!(w.uncut, [(entity, Uncut::Undecided)]);
        assert_eq!(count(land), 1);
        assert!(b.faces().any(|f| count(f.id()) > 3));
        assert!(w.into_parts().0.text.contains("VERTEX_LOOP"));
    }
}

/// A groove that coils round the tube of a wide ring, about the line the tube runs along at one
/// place: the ring's face winds in the angle round the tube.
#[test]
fn a_groove_round_the_tube_of_a_ring() {
    let doc = doc();
    let ring = ring(Vec3::X, Vec3::Y, 200.0, 5.0, &doc);
    for turns in [1.25, 2.5] {
        let p = [(4.0, 0.0), (6.0, 0.0), (6.0, 0.8), (4.0, 0.8)];
        let at = Point3::new(0.0, 200.0, -2.0);
        sound(&less(&ring, &coil(&p, 2.0, turns, 0.0, at, &doc), &doc));
    }
}

/// A wall with no analytic form, in the file a net that is closed and has no period: none of the
/// pieces may run across where it closes.
#[test]
fn a_groove_on_a_spline_barrel() {
    let doc = doc();
    for turns in [1.0, 2.5] {
        let p = [(9.0, 3.0), (11.0, 3.0), (11.0, 4.0), (9.0, 4.0)];
        sound(&less(
            &barrel(&doc),
            &coil(&p, 2.0, turns, 0.0, O, &doc),
            &doc,
        ));
    }
}

/// A quarter inch bolt with twenty turns to the inch, its numbers no round millimetres.
#[test]
fn an_inch_thread() {
    let doc = doc();
    let (r, pitch) = (3.175, 1.27);
    let bolt = rod(O, Vec3::Z, Vec3::X, r, 12.7, &doc);
    let deep = 0.6134 * pitch;
    let p = [
        (r + 0.2, 1.5),
        (r + 0.2, 2.5),
        (r - deep, 2.05),
        (r - deep, 1.95),
    ];
    sound(&less(&bolt, &coil(&p, pitch, 6.0, 0.0, O, &doc), &doc));
}

#[test]
fn far_from_the_origin() {
    let doc = doc();
    let at = Point3::new(4000.0, -7000.0, 9000.0);
    let blank = turned(
        &[(10.0, 0.0), (14.0, 0.0), (14.0, 12.0), (10.0, 12.0)],
        at,
        &doc,
    );
    let p = [(9.5, 1.0), (11.0, 1.0), (11.0, 2.0), (9.5, 2.0)];
    sound(&less(&blank, &coil(&p, 2.0, 4.0, 0.0, at, &doc), &doc));
}

/// Bodies with no such face have one `ADVANCED_FACE` for each face and one `EDGE_CURVE` for each
/// edge: whole cylinders, a cylinder with a hole, a post whose rim overhangs, up to one turn of a
/// groove.
#[test]
fn faces_that_do_not_wind_are_not_cut() {
    let doc = doc();
    let whole = rod(O, Vec3::Z, Vec3::X, 5.0, 20.0, &doc);
    let across = rod(
        Point3::new(-10.0, 0.0, 9.0),
        Vec3::X,
        Vec3::Y,
        2.0,
        20.0,
        &doc,
    );
    let holed = less(&whole, &across, &doc);
    let ring = ring(Vec3::Z, Vec3::X, 20.0, 5.0, &doc);
    let post = rod(O, Vec3::Z, Vec3::X, 10.0, 20.0, &doc);
    let at = Point3::new(10.0, -15.0, 15.0);
    let over = less(&post, &rod(at, Vec3::Y, Vec3::Z, 10.0, 30.0, &doc), &doc);
    for b in [
        &over,
        &whole,
        &holed,
        &ring,
        &square(0.5, &doc),
        &square(0.95, &doc),
        &square(1.0, &doc),
        &sleeve(1.0, &doc),
    ] {
        let w = written(b);
        assert!(w.uncut.is_empty());
        assert_eq!(w.faces[0][0].len(), b.faces().len());
        assert_eq!(w.edges[0][0].len(), b.edges().len());
    }
}

/// The file grows with the turns, not faster.
#[test]
fn the_file_grows_with_the_turns() {
    let doc = doc();
    let size = |turns: f64| {
        let text = written(&square(turns, &doc)).into_parts().0.text;
        check(&text);
        text.len() as f64
    };
    let (a, b) = (size(15.0), size(60.0));
    assert!(b < 4.4 * a, "{a} bytes, then {b}");
}

/// Everything that names the thread's cylinder names every piece of it.
#[test]
fn what_names_a_wound_face_names_every_piece() {
    let b = square(2.0, &doc());
    let plain = written(&b);
    let count = |f| plain.faces[0][0].iter().filter(|x| x.0 == f).count();
    let faces: Vec<FaceId> = b.faces().map(|f| f.id()).collect();
    let face = *faces.iter().max_by_key(|f| count(**f)).unwrap();
    let edges = b.edges().map(|e| e.id());
    let parts = |e| plain.edges[0][0].iter().filter(|x| x.0 == e).count();
    let edge = edges.max_by_key(|e| parts(*e)).unwrap();
    assert!(count(face) > 3 && parts(edge) > 3);

    let red = Colour::opaque([1.0, 0.0, 0.0]).unwrap();
    let of = [(face, red)];
    let on = |item| Target::Item {
        part: 0,
        on: On { body: 0, item },
    };
    let id = |k: usize, item| Identifier {
        uuid: format!("{k:08x}-1111-5222-8333-444444444444"),
        version: Version::V5,
        on: vec![on(item)],
    };
    let ids = Ids {
        identifiers: vec![id(1, Item::Face(face)), id(2, Item::Edge(edge))],
        ..Ids::default()
    };
    let name = FaceName {
        part: 0,
        body: 0,
        face,
        name: "land".to_owned(),
    };
    let options = WriteOptions::default()
        .naming_faces([name])
        .identifying(ids);
    let mut part = Part {
        name: "part",
        bodies: vec![Body {
            faces: &of,
            ..Body::new("part", &b)
        }],
        ..Part::default()
    };
    part.pmi.standard = Some(Standard::Asme2009);
    part.pmi.datums.push(Datum {
        letters: "A".to_owned(),
        items: vec![On {
            body: 0,
            item: Item::Face(face),
        }],
    });
    let one = |item| vec![On { body: 0, item }];
    let ends = b.edge(edge).unwrap().ends().map(|v| one(Item::Vertex(v)));
    let [from, to] = ends;
    let location = Location::default();
    let mut along = Dimension::new(Measured::Distance { location, from, to }, 100.0);
    along.path = one(Item::Edge(edge));
    part.pmi.dimensions.push(along);
    let doc = doc();
    let mut cx = PlainCx::new();
    let w = write(&[part], 0, &options, &mut cx.cx(&doc)).unwrap();
    assert!(w.omitted.is_empty(), "{:?}", w.omitted);
    let every = |all: &[(FaceId, u64)]| -> BTreeSet<u64> {
        let of = all.iter().filter(|x| x.0 == face).map(|x| x.1);
        of.collect()
    };
    let pieces = every(&w.faces[0][0]);
    assert_eq!(pieces.len(), count(face));
    let of_edge = w.edges[0][0].iter().filter(|x| x.0 == edge).map(|x| x.1);
    let of_edge: BTreeSet<u64> = of_edge.collect();

    let ex = w.into_parts().0.exchange;
    let named = |kind: &str| -> Vec<BTreeSet<u64>> {
        let all = ex.instances().filter(|(_, e)| e.has(kind));
        all.map(|(_, e)| e.records().iter().flat_map(|r| refs(&r.params)).collect())
            .collect()
    };
    let lands = ex.instances().filter(|(id, e)| {
        pieces.contains(id) && e.name() == "ADVANCED_FACE" && e.params()[0].as_str() == Some("land")
    });
    assert_eq!(lands.count(), pieces.len());
    let styled: BTreeSet<u64> = named("STYLED_ITEM").into_iter().flatten().collect();
    assert!(styled.is_superset(&pieces), "a colour");
    let identified: BTreeSet<u64> = ex
        .instances()
        .filter(|(_, e)| e.records().iter().any(|r| r.name.contains("UUID")))
        .flat_map(|(_, e)| {
            e.records()
                .iter()
                .flat_map(|r| refs(&r.params))
                .collect::<Vec<_>>()
        })
        .collect();
    assert!(identified.is_superset(&pieces), "an identifier of the face");
    assert!(
        identified.is_superset(&of_edge),
        "an identifier of the edge"
    );
    // the feature of this datum has them all, and the dimension's own path the edge's
    let one = |kind: &str| {
        let mut all = ex.instances().filter(|(_, e)| e.has(kind));
        let found = all.next().unwrap();
        assert!(all.next().is_none(), "{kind}");
        found
    };
    let on = |aspect: u64| -> BTreeSet<u64> {
        let usage = |e: &&(u64, &Instance)| {
            e.1.has("GEOMETRIC_ITEM_SPECIFIC_USAGE")
                || e.1.has("ITEM_IDENTIFIED_REPRESENTATION_USAGE")
        };
        let of = ex.instances().filter(|e| usage(&e));
        let of = of.map(|(_, e)| refs(&e.records()[0].params));
        let of = of.filter(|r| r.contains(&aspect)).flatten();
        of.filter(|id| pieces.contains(id) || of_edge.contains(id))
            .collect()
    };
    assert_eq!(on(one("DATUM_FEATURE").0), pieces, "a datum");
    let path = one("DIMENSIONAL_LOCATION_WITH_PATH").1.records();
    let path = path.iter().flat_map(|r| &r.params).next_back().unwrap();
    assert_eq!(on(path.as_ref_id().unwrap()), of_edge, "a path");
}

/// A record kept from a file that was read names one entity. The face it is on, or each face that would
/// cut the edge it is on, stays whole and is listed, so no record is about a part of what it was on.
#[test]
fn what_a_kept_record_names_is_never_cut() {
    let doc = doc();
    let b = square(2.0, &doc);
    let plain = written(&b);
    let parts = |all: &[(FaceId, u64)], f| all.iter().filter(|x| x.0 == f).count();
    let cut: BTreeSet<FaceId> = b.faces().map(|f| f.id()).collect();
    let cut: BTreeSet<FaceId> = cut
        .into_iter()
        .filter(|f| parts(&plain.faces[0][0], *f) > 1)
        .collect();
    assert_eq!(cut.len(), 2);
    let face = *cut.first().unwrap();
    let count = |e| plain.edges[0][0].iter().filter(|x| x.0 == e).count();
    let edge = b.edges().map(|e| e.id()).max_by_key(|e| count(*e)).unwrap();
    assert!(count(edge) > 3);

    // a requirement on something of a box, which is this face or this edge now
    let text = written(&turned(
        &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)],
        O,
        &doc,
    ));
    let text = text.into_parts().0.text;
    let ex = scx_p21::parse(&text).unwrap().exchange;
    for (kind, item) in [
        (
            "ADVANCED_FACE",
            NewItem::Face {
                part: 0,
                body: 0,
                face,
            },
        ),
        (
            "EDGE_CURVE",
            NewItem::Edge {
                part: 0,
                body: 0,
                edge,
            },
        ),
    ] {
        let anchor = ex.instances().find(|(_, e)| e.name() == kind).unwrap().0;
        let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
        let record = format!("#900001=REQUIREMENT_ASSIGNED_OBJECT($,(#{anchor}));");
        let ex = scx_p21::parse(&format!("{data}{record}\nENDSEC;{end}")).unwrap();
        let nets = nets::read(&ex.exchange, &ReadOptions::default(), &Limits::default()).unwrap();
        let kept = KeptNets::new(Arc::new(nets), |_| Some(item));
        let options = WriteOptions::default()
            .without_validation()
            .keeping(kept)
            .refusing_unwritable();
        let mut cx = PlainCx::new();
        let w = write_bodies("part", &[Body::new("part", &b)], &options, &mut cx.cx(&doc));
        let w = w.unwrap();
        assert!(w.omitted.is_empty(), "{:?}", w.omitted);
        // the edge is between a cut face and a wall, or between two cut ones
        let on: BTreeSet<FaceId> = match item {
            NewItem::Face { .. } => [face].into(),
            _ => {
                let of = b.edge(edge).unwrap().fins().map(|f| f.face);
                of.filter(|f| cut.contains(f)).collect()
            }
        };
        assert!(!on.is_empty());
        for f in &cut {
            assert_eq!(parts(&w.faces[0][0], *f) == 1, on.contains(f), "{kind}");
        }
        let entity = |f| w.faces[0][0].iter().find(|x| x.0 == f).unwrap().1;
        let listed: BTreeSet<u64> = on.iter().map(|f| entity(*f)).collect();
        assert!(w.uncut.iter().all(|u| u.1 == Uncut::Retained));
        assert_eq!(w.uncut.iter().map(|u| u.0).collect::<BTreeSet<_>>(), listed);
        let one = match item {
            NewItem::Face { .. } => *listed.first().unwrap(),
            _ => {
                let of: Vec<u64> = w.edges[0][0]
                    .iter()
                    .filter(|x| x.0 == edge)
                    .map(|x| x.1)
                    .collect();
                assert_eq!(of.len(), 1);
                of[0]
            }
        };
        let file = w.into_parts().0;
        let ex = &file.exchange;
        let mut kept = ex
            .instances()
            .filter(|(_, e)| e.has("REQUIREMENT_ASSIGNED_OBJECT"));
        assert_eq!(refs(kept.next().unwrap().1.params()), [one]);
        check(&file.text);
    }
}

/// The mesh of a face that is cut has one link: the surface that its pieces are on, and where a closed
/// net is written twice, that of the first piece. It says which surface, and not which part of it.
#[test]
fn a_mesh_of_a_wound_face_is_linked_to_its_surface() {
    let doc = doc();
    let p = [(9.0, 3.0), (11.0, 3.0), (11.0, 4.0), (9.0, 4.0)];
    let barrel = less(&barrel(&doc), &coil(&p, 2.0, 2.5, 0.0, O, &doc), &doc);
    for (b, surfaces, kind) in [
        (square(2.0, &doc), 1, "CYLINDRICAL_SURFACE"),
        (barrel, 2, "B_SPLINE_SURFACE"),
    ] {
        let plain = written(&b);
        let drawn = plain.clone().into_parts().0.exchange;
        let pieces = |f| plain.faces[0][0].iter().filter(move |x| x.0 == f);
        let of_kind = |id: u64| {
            let on = drawn.get(id).unwrap().params()[2].as_ref_id().unwrap();
            let e = drawn.get(on).unwrap();
            e.has(kind) || e.name().starts_with(kind)
        };
        let faces = b.faces().map(|f| f.id());
        let face = faces
            .filter(|f| pieces(*f).count() > 1 && pieces(*f).all(|x| of_kind(x.1)))
            .max_by_key(|f| pieces(*f).count())
            .unwrap();
        let mut of = MeshFace::new(vec![[0, 1, 2]]);
        of.face = Some(face);
        let corners = vec![O, Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
        let mut mesh = Mesh::new("mesh", corners, vec![of]);
        mesh.body = Some(0);
        let options = WriteOptions::default().with_meshes([mesh]);
        let mut cx = PlainCx::new();
        let w = write_bodies("part", &[Body::new("part", &b)], &options, &mut cx.cx(&doc)).unwrap();
        let on: Vec<u64> = w.faces[0][0]
            .iter()
            .filter(|x| x.0 == face)
            .map(|x| x.1)
            .collect();
        let ex = w.into_parts().0.exchange;
        let surface = |id: u64| ex.get(id).unwrap().params()[2].as_ref_id().unwrap();
        let all: BTreeSet<u64> = on.iter().map(|id| surface(*id)).collect();
        assert_eq!(all.len(), surfaces);
        let mut linked = ex
            .instances()
            .filter(|(_, e)| e.name().ends_with("TRIANGULATED_FACE"));
        let link = refs(linked.next().unwrap().1.params());
        assert!(link.contains(&surface(on[0])), "{link:?}");
        assert!(on.iter().all(|id| !link.contains(id)));
    }
}

/// A mesh's link to an edge takes one item. So an edge that the cuts would write in parts, or leave
/// out as a seam, is written whole for a mesh that is linked to it, the link is to the whole of it,
/// and the faces that are not cut for it are listed.
#[test]
fn an_edge_that_a_mesh_is_linked_to_stays_whole() {
    let doc = doc();
    let b = square(2.0, &doc);
    let plain = written(&b);
    let times = |w: &Written, e| w.edges[0][0].iter().filter(|x| x.0 == e).count();
    let ids = || b.edges().map(|e| e.id());
    let split = ids().find(|e| times(&plain, *e) > 1).expect("a split edge");
    let seam = ids().find(|e| times(&plain, *e) == 0).expect("a seam");
    assert_eq!(plain.uncut, []);
    for edge in [split, seam] {
        let mut strip = MeshEdge::new(vec![0, 1]);
        strip.edge = Some(edge);
        let corners = vec![O, Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
        let mut mesh = Mesh::new("mesh", corners, vec![MeshFace::new(vec![[0, 1, 2]])]);
        mesh.edges = vec![strip];
        mesh.body = Some(0);
        let options = WriteOptions::default().with_meshes([mesh]);
        let mut cx = PlainCx::new();
        let w = write_bodies("part", &[Body::new("part", &b)], &options, &mut cx.cx(&doc)).unwrap();
        assert_eq!(times(&w, edge), 1, "{edge:?}");
        assert!(!w.uncut.is_empty(), "{edge:?}");
        let whole = w.edges[0][0].iter().find(|x| x.0 == edge).unwrap().1;
        let ex = w.into_parts().0.exchange;
        let mut linked = ex.instances().filter(|(_, e)| e.has("TESSELLATED_EDGE"));
        assert!(refs(linked.next().unwrap().1.params()).contains(&whole));
    }
}

/// A piece has no seam, so a face with an identifier on its seam stays whole and is listed, and
/// the other faces are cut as ever. Strict writing does not refuse the file.
#[test]
fn a_face_whose_seam_is_named_stays_whole_and_is_listed() {
    let b = square(2.0, &doc());
    let plain = written(&b);
    let left: BTreeSet<_> = plain.edges[0][0].iter().map(|x| x.0).collect();
    // the pieces have none of it
    let (face, edge) = b
        .faces()
        .find_map(|f| {
            let uses: Vec<_> = f.loops().flat_map(|l| l.uses()).map(|u| u.edge()).collect();
            let seam = uses.iter().find(|e| !left.contains(&e.id()))?;
            Some((f.id(), seam.id()))
        })
        .expect("a face that lost its seam");
    let ids = Ids {
        identifiers: vec![Identifier {
            uuid: "00000001-1111-5222-8333-444444444444".to_owned(),
            version: Version::V5,
            on: vec![Target::Item {
                part: 0,
                on: On {
                    body: 0,
                    item: Item::Edge(edge),
                },
            }],
        }],
        ..Ids::default()
    };
    let options = WriteOptions::default()
        .identifying(ids)
        .refusing_unwritable();
    let part = Part {
        name: "part",
        bodies: vec![Body::new("part", &b)],
        ..Part::default()
    };
    let doc = doc();
    let mut cx = PlainCx::new();
    let w = write(&[part], 0, &options, &mut cx.cx(&doc)).unwrap();
    let of = |w: &Written, f| w.faces[0][0].iter().filter(|x| x.0 == f).count();
    assert_eq!((of(&w, face), of(&plain, face) > 1), (1, true));
    let entity = w.faces[0][0].iter().find(|x| x.0 == face).unwrap().1;
    assert_eq!(w.uncut, [(entity, Uncut::SeamNamed)]);
    let others = b.faces().map(|f| f.id()).filter(|f| *f != face);
    for f in others {
        assert_eq!(of(&w, f), of(&plain, f));
    }
}

fn refs(params: &[Param]) -> Vec<u64> {
    let mut out = Vec::new();
    for p in params {
        match p {
            Param::Ref(id) => out.push(*id),
            Param::List(l) => out.extend(refs(l)),
            Param::Typed { value, .. } => out.extend(refs(std::slice::from_ref(&**value))),
            _ => {}
        }
    }
    out
}
