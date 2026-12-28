// Written for solidcorex. Apache-2.0.
//! A side moved beside a rounded corner that a hole cuts right through, so that the round is two
//! strips: the round follows at its radius and the hole stays, as if it were drilled after the move
//! (solidcore's #41724; row PF10906).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{HoleWhy, Join, OffsetError, OffsetUnsupported, offset_faces};

use crate::sc_b12::{
    block, counts, cut, cylinder, face_at, fillet, frame, mm, polygon, rel, vol, with_cx,
};

/// A plate 10 thick over x 0 to `x`, y `y` to 40, the corner at (x, y) rounded by `r`.
fn plate([x, y]: [f64; 2], r: f64) -> Brep {
    let b = block([0.0, y, 0.0], [x, 40.0 - y, 10.0]);
    fillet(&b, &[[x, y, 5.0]], r)
}

/// An upright bore of `q` at `at`, from `from` up.
fn bore(at: [f64; 2], q: f64, from: f64) -> Brep {
    cylinder([at[0], at[1], from], [0.0, 0.0, 1.0], q, 40.0)
}

/// `b` with the faces at `picks` moved by `d`, held to `want` made that way from the start.
fn follows(b: &Brep, picks: &[([f64; 3], f64)], want: &Brep, what: &str) {
    let asks: Vec<_> = picks.iter().map(|&(p, d)| (face_at(b, p), mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let made = &done.body;
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let (got, is) = (vol(made), vol(want));
    assert!(rel(got, is) < 1e-9, "{what}: {got} for {is}");
    assert_eq!(counts(made), counts(want), "{what}");
}

/// The row's part: a plate 40 x 40 x 10, the corner rounded 10, a hole of 3 at (36, 4). The volumes
/// of the first four are solidcore's.
#[test]
fn a_corner_cut_by_a_hole_follows_its_side() {
    let hole = bore([36.0, 4.0], 3.0, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    for (d, known) in [
        (-1.0, Some(15_206.361_9)),
        (0.5, Some(15_745.102_9)),
        (2.0, Some(16_306.36)),
        (5.0, Some(17_502.65)),
        (-3.0, None),
        (-1e-5, None),
        (1e-5, None),
    ] {
        let want = cut(&plate([40.0, -d], 10.0), &hole);
        if let Some(v) = known {
            assert!((vol(&want) - v).abs() < 1e-2, "{d}: {}", vol(&want));
        }
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("front {d}"));
        let want = cut(&plate([40.0 + d, 0.0], 10.0), &hole);
        follows(&b, &[([40.0, 30.0, 5.0], d)], &want, &format!("side {d}"));
        // both at once, asked in either order
        let want = cut(&plate([40.0 + d, -d], 10.0), &hole);
        let both = [([10.0, 0.0, 5.0], d), ([40.0, 30.0, 5.0], d)];
        follows(&b, &both, &want, &format!("both {d}"));
        follows(&b, &[both[1], both[0]], &want, &format!("both, turned {d}"));
    }
}

/// A countersunk hole keeps its cone. A blind one leaves the round whole under it, and does not fill:
/// refused by name.
#[test]
fn a_countersunk_hole_stays_and_a_blind_one_is_refused() {
    let sink = {
        let rim = [
            [0.0, -5.0],
            [2.0, -5.0],
            [2.0, 7.0],
            [7.0, 12.0],
            [0.0, 12.0],
        ];
        with_cx(|cx| {
            let region =
                scx_planar::Region::new(polygon(&rim), Vec::new(), cx.doc.resolution()).unwrap();
            let f = frame([36.0, 4.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        })
    };
    let b = cut(&plate([40.0, 0.0], 10.0), &sink);
    for d in [-1.0, 0.5] {
        let want = cut(&plate([40.0, -d], 10.0), &sink);
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("sunk {d}"));
    }
    let b = cut(&plate([40.0, 0.0], 10.0), &bore([36.0, 4.0], 3.0, 4.0));
    let asks = [(face_at(&b, [10.0, 0.0, 5.0]), mm(-1.0))];
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
    assert!(matches!(
        made,
        Err(OffsetError::Unsupported(OffsetUnsupported::Hole {
            why: HoleWhy::Fill,
            ..
        }))
    ));
}

/// A hole of 4.5 at (30, 4) takes the whole line along which the round ran into the front: what is left
/// of it touches the other side alone, and still follows either.
#[test]
fn a_corner_that_lost_its_line_on_a_side_follows_it() {
    let hole = bore([30.0, 4.0], 4.5, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    for d in [-0.25, -1e-5, 1e-5, 0.25] {
        let want = cut(&plate([40.0, -d], 10.0), &hole);
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("front {d}"));
        let want = cut(&plate([40.0 + d, 0.0], 10.0), &hole);
        follows(&b, &[([40.0, 30.0, 5.0], d)], &want, &format!("side {d}"));
    }
}

/// Turned, and turned about a point 1e5 off, which takes it as far out.
#[test]
fn a_cut_corner_follows_wherever_it_stands() {
    let hole = bore([36.0, 4.0], 3.0, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    let doc = Document::default();
    for k in [0.0, 1e5] {
        let turn =
            Affine::rotation(Point3::new(k, -k, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let placed = |b: &Brep| {
            let mut draft = b.edit();
            draft.transform(&turn, &doc).unwrap();
            draft.finish(&doc).unwrap().0
        };
        let p = turn.apply(Point3::new(10.0, 0.0, 5.0));
        for d in [-1.0, 0.5] {
            let want = placed(&cut(&plate([40.0, -d], 10.0), &hole));
            let what = format!("{k} out, {d}");
            follows(&placed(&b), &[([p.x, p.y, p.z], d)], &want, &what);
        }
    }
}

/// What the look at the hole, the filling, the move and the drilling take is all said, once, and a
/// grant short of it ends the move, wherever that falls.
#[test]
fn a_short_grant_ends_the_look_at_a_cut_corner() {
    let doc = Document::default();
    for (at, q) in [([36.0, 4.0], 3.0), ([30.0, 4.0], 4.5)] {
        let b = cut(&plate([40.0, 0.0], 10.0), &bore(at, q, -5.0));
        let asks = [(face_at(&b, [10.0, 0.0, 5.0]), mm(0.25))];
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
            let told = made.map(|m| m.report.work).map_err(|e| e.kind());
            (told, own.charged())
        };
        let (free, whole) = run(1 << 40);
        assert_eq!(free, Ok(whole), "{q}");
        for grant in (0..160).chain([whole / 2, whole - 1]) {
            let (told, spent) = run(grant);
            assert_eq!(told, Err(ErrorKind::Exhausted), "{q}: {grant} of {whole}");
            assert!(spent <= whole, "{q}: {grant}: {spent} of {whole}");
        }
    }
}
