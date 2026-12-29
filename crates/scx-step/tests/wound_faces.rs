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

use std::collections::BTreeSet;
use std::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::Param;
use scx_step::ids::Version;
use scx_step::pmi::{Datum, Item, On, Standard};
use scx_step::write::{
    Body, Colour, FaceName, Identifier, Ids, Part, Target, Uncut, WriteOptions, Written, write,
    write_bodies,
};
use scx_step::{ReadOptions, import};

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
    let text = &w.into_parts().0.text;
    let seen = check(text);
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
    // the datum's feature is all of them
    let usages = [
        named("GEOMETRIC_ITEM_SPECIFIC_USAGE"),
        named("ITEM_IDENTIFIED_REPRESENTATION_USAGE"),
    ];
    let usages: BTreeSet<u64> = usages.into_iter().flatten().flatten().collect();
    assert!(usages.is_superset(&pieces), "a datum");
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
