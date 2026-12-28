// Written for solidcorex. Apache-2.0.
//! Full rounds between walls split into panels on one plane (PR 840, row PF11235): the body is
//! the one the walls give unsplit, however the part is turned, wherever an opening lies and
//! however thin a panel is.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendedFull, FullAsk, FullError, blend_full};
use scx_boolean::{Tool, split_faces};
use scx_brep::{Brep, Document, FaceId};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::sc::b3::{block, cut, cylinder, edge_near, frame, full_clean, p3, vol, with_cx};

/// What the round between walls 10 apart takes or adds over 40.
const ROUND: f64 = 40.0 * 25.0 * (2.0 - FRAC_PI_2);

/// The rib 40 long, 10 wide and 20 high, or the groove of that section, and the height of its
/// middle face.
fn body(groove: bool) -> (Brep, f64) {
    if groove {
        let stock = block([-20.0, -25.0, -10.0], [20.0, 25.0, 20.0]);
        (
            cut(&stock, &block([-21.0, -5.0, 0.0], [21.0, 5.0, 21.0])),
            0.0,
        )
    } else {
        (block([-20.0, -5.0, 0.0], [20.0, 5.0, 20.0]), 20.0)
    }
}

/// The two walls and the middle face between them, at `z`.
fn faces(b: &Brep, z: f64) -> [FaceId; 3] {
    let rims = [-5.0, 5.0].map(|y| b.edge(edge_near(b, p3(0.0, y, z), 1e-6)).unwrap());
    let on = |k: usize| rims[k].fins().map(|f| f.face);
    let middle = on(0).find(|f| on(1).any(|g| g == *f)).unwrap();
    let wall = |k: usize| on(k).find(|f| *f != middle).unwrap();
    [wall(0), wall(1), middle]
}

/// The plane across the run at `x`.
fn across(x: f64) -> Surface {
    Surface::Plane(Plane::new(frame(p3(x, 0.0, 0.0), Vec3::X, Vec3::Y)))
}

/// `b` with its walls split by `cuts`, and the ask over all the panels.
fn split(b: &Brep, ids: [FaceId; 3], cuts: [&[Surface]; 2]) -> (Brep, FullAsk) {
    let mut out = b.clone();
    let mut groups = ids.map(|f| vec![f]);
    for (k, cuts) in cuts.iter().enumerate() {
        if cuts.is_empty() {
            continue;
        }
        let tools: Vec<_> = cuts.iter().map(Tool::Surface).collect();
        let done = with_cx(|cx| split_faces(&out, &groups[k], &tools, cx)).unwrap();
        groups = groups.map(|g| {
            let kept = g.iter().flat_map(|f| done.changes.faces.kept(*f));
            kept.collect()
        });
        out = done.body;
    }
    let [a, c, middle] = groups;
    let sides = [a, c];
    (out, FullAsk { sides, middle })
}

fn run(b: &Brep, ask: &FullAsk) -> Result<BlendedFull, FullError> {
    with_cx(|cx| blend_full(b, std::slice::from_ref(ask), cx))
}

fn turned(b: &Brep, d: f64) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let map = Affine::translation(Vec3::new(d, -2.0 * d, 0.3 * d)) * turn;
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Built clean in both orders of the walls and of the panels, the middle gone, `added` more.
fn built(b: &Brep, ask: &FullAsk, added: f64, what: &str) {
    let mut other = ask.clone();
    other.sides.swap(0, 1);
    other.sides[0].reverse();
    for ask in [ask, &other] {
        let out = run(b, ask).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let done = &out.done.body;
        full_clean(done, what);
        assert!(
            done.face(ask.middle[0]).is_none(),
            "{what}: the middle stays"
        );
        let got = vol(done) - vol(b);
        assert!((got - added).abs() < 1e-6, "{what}: {got} for {added}");
    }
}

/// The numbers of a turned part are rounded: its walls are square to the middle and its panels
/// on one plane to the last bits only.
#[test]
fn a_turned_part_with_split_walls_is_built_like_the_one_it_was() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let added = if groove { ROUND } else { -ROUND };
        let cuts = [across(2.0), across(-7.0)];
        let (s, ask) = split(&b, faces(&b, z), [&cuts, &[across(3.0)]]);
        built(&s, &ask, added, "as drawn");
        for d in [0.0, 1e4] {
            built(&turned(&s, d), &ask, added, &format!("turned, {d} out"));
        }
    }
}

/// Panels a little wider than the resolution, inside the run and at its end.
#[test]
fn a_panel_as_thin_as_the_resolution_is_no_gap() {
    for groove in [false, true] {
        let (b, z) = body(groove);
        let added = if groove { ROUND } else { -ROUND };
        for cuts in [[2.0, 2.000_015], [2.0, 2.001], [2.0, 19.999_985]] {
            let (s, ask) = split(&b, faces(&b, z), [&cuts.map(across), &[]]);
            built(&s, &ask, added, &format!("cuts at {cuts:?}"));
        }
    }
}

/// An opening of the wall on the line of contact does not count, at the middle of a panel, where
/// a trace has a station, or beside it: the body is the unsplit wall's.
#[test]
fn an_opening_does_not_count_wherever_it_lies() {
    let (b, z) = body(false);
    for x in [11.0, 14.0, -9.0] {
        let c = cut(&b, &cylinder([x, -30.0, 15.0], [0.0, 1.0, 0.0], 1.2, 30.0));
        let ids = faces(&c, z);
        let plain = FullAsk {
            sides: [vec![ids[0]], vec![ids[1]]],
            middle: vec![ids[2]],
        };
        let whole = run(&c, &plain).unwrap();
        let added = vol(&whole.done.body) - vol(&c);
        let (s, ask) = split(&c, ids, [&[across(2.0)], &[]]);
        built(&s, &ask, added, &format!("an opening at {x}"));
    }
}

/// Every panel is asked for its own depth, also where a split and no edge of the wall ends it.
#[test]
fn each_panel_must_reach_the_contact() {
    let step = cut(&body(false).0, &block([5.0, -6.0, -1.0], [21.0, 6.0, 16.0]));
    let cuts = [across(5.0)];
    let (s, ask) = split(&step, faces(&step, 20.0), [&cuts, &cuts]);
    let (b, z) = body(false);
    let level = Surface::Plane(Plane::new(frame(p3(0.0, 0.0, 18.0), Vec3::Z, Vec3::X)));
    let (t, high) = split(&b, faces(&b, z), [&[level], &[]]);
    for (b, ask, depth) in [(&s, &ask, 4.0), (&t, &high, 2.0)] {
        let e = run(b, ask).unwrap_err();
        let FullError::TooShort { face, reaches, .. } = e else {
            panic!("{e:?}")
        };
        assert!(ask.sides.iter().flatten().any(|f| *f == face));
        assert!((reaches.mm() - depth).abs() < 1e-9, "{reaches:?}");
    }
}
