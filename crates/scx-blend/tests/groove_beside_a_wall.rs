// Written for solidcorex. Apache-2.0.
//! A round along the end of a groove's hollow floor in a disc's flat side, at the vertex where a
//! leaning wall stands along the floor's flat start (row `PF9632`).
//!
//! Five edges meet there: the floor's end, the wall's foot and upright, the crease between the
//! half disc's leaning rim and the disc's wall, and the disc's own upright below. No one face joins the
//! round's two sides, and the wall is the cliff: its plane, carried on down, closes the round.

#![allow(clippy::unwrap_used)]

use super::sc::{arc, cut, edge_at, extrude_in, line, mm, p2, rel, sound, union, vol, with_cx};
use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::blend::Section;

/// Where the part stands: the images of the three axes, at the origin.
type Place = [[f64; 3]; 3];

const LEVEL: Place = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
/// Each axis turned to the next. (At a turn about no axis of the coordinates this end is refused by
/// name, as the end of a flat floor beside the same wall is.)
const TURNED: Place = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];

fn at(place: &Place, p: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = *place;
    let sum = |x: f64, y: f64, z: f64| p[0] * x + p[1] * y + p[2] * z;
    [
        sum(a[0], b[0], c[0]),
        sum(a[1], b[1], c[1]),
        sum(a[2], b[2], c[2]),
    ]
}

fn framed(place: &Place, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [o, z, x] = [origin, z, x].map(|p| at(place, p));
    let way = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), way(z), way(x)).unwrap()
}

/// A disc of radius 18 with a tip at (6, 25), z from -10 to 10, cut by a groove along x: level in
/// front of y = 0, then a floor of radius 5 turning up by 60 degrees into a flat ramp. In front of
/// y = 0 stands a half disc 10 high, its walls leaning in by `lean` degrees. With it the floor's
/// end in the tip's flat side.
fn part(place: &Place, lean: f64) -> (Brep, EdgeId) {
    let d = 18.0_f64;
    let bearing = fmath::atan2(25.0, 6.0) - fmath::acos(d / 661.0_f64.sqrt());
    let touch = p2(d * fmath::cos(bearing), d * fmath::sin(bearing));
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let disc = extrude_in(
        &framed(place, [0.0, 0.0, -10.0], up, x),
        vec![
            Segment::arc(p2(0.0, 0.0), p2(-d, 0.0), touch, Sense::Forward),
            Segment::line(touch, p2(6.0, 25.0)),
            Segment::line(p2(6.0, 25.0), p2(-d, 0.0)),
        ],
        vec![],
        0.0,
        20.0,
    );
    let turn = 60.0_f64.to_radians();
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let low = [5.0 * s, 5.0 * (1.0 - c)];
    let high = [low[0] + (15.0 - low[1]) * c / s, 15.0];
    let groove = extrude_in(
        &framed(place, [-40.0, 0.0, 0.0], x, [0.0, 1.0, 0.0]),
        vec![
            arc([0.0, 5.0], 5.0, -core::f64::consts::FRAC_PI_2, turn),
            line(low, high),
            line(high, [-30.0, 15.0]),
            line([-30.0, 15.0], [-30.0, 0.0]),
            line([-30.0, 0.0], [0.0, 0.0]),
        ],
        vec![],
        0.0,
        80.0,
    );
    let half = with_cx(|cx| {
        let rim = vec![
            Segment::arc(p2(0.0, 0.0), p2(-d, 0.0), p2(d, 0.0), Sense::Forward),
            Segment::line(p2(d, 0.0), p2(-d, 0.0)),
        ];
        let region = Region::new(rim, vec![], cx.doc.resolution()).unwrap();
        let taper = scx_taper::Taper::new(lean.to_radians(), Corner::Extend);
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        let foot = framed(place, [0.0; 3], up, x);
        scx_taper::extrude(&region, &foot, span, taper, cx)
            .unwrap()
            .body
    });
    let body = union(&cut(&disc, &groove), &half);
    let (y, z) = (
        5.0 * fmath::sin(0.5 * turn),
        5.0 * (1.0 - fmath::cos(0.5 * turn)),
    );
    let edge = edge_at(&body, at(place, [-d + 24.0 / 25.0 * y, y, z]));
    (body, edge)
}

fn rounded(body: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).map(|made| made.done.body)
}

/// The volumes taken are the flux of `(x - x_side(y), 0, 0)` through the round alone, by Gauss sums over
/// the ball's path, made by no kernel: the field has divergence 1, is zero on the flat side and runs along the
/// floor, the ramp and the wall's plane. The floor's cylinder is carried on past both its ends, and the
/// round is cut by the wall's plane at the one and the ramp's at the other.
#[test]
fn a_round_on_a_groove_floors_end_stops_on_the_wall_beside_it() {
    let sizes = [
        (LEVEL, 5.0, 0.5, 1.193_211_4),
        (LEVEL, 5.0, 1.0, 5.518_190_4),
        (LEVEL, 5.0, 1.5, 13.805_347_1),
        (LEVEL, 5.0, 2.0, 26.739_983_1),
        (LEVEL, 5.0, 2.5, 44.934_057_0),
        (LEVEL, 2.0, 1.0, 5.521_319_0),
        (LEVEL, 2.0, 2.0, 26.762_827_7),
        (TURNED, 5.0, 2.0, 26.739_983_1),
    ];
    for (place, lean, r, want) in sizes {
        let (body, edge) = part(&place, lean);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{place:?}, lean {lean}, r {r}, {proofs:?}");
            let out = rounded(&body, &[edge], r, proofs).unwrap();
            sound(&case, &out);
            let got = vol(&body) - vol(&out);
            assert!(rel(got, want) < 1e-5, "{case}: took {got}, not {want}");
        }
    }
}

/// The two upright edges of the wall beside the groove, leaning or straight (rows `PF10878`, `PF9720`): each round ends on the level its wall stands on, the
/// tangent plane of the groove's floor along the wall's foot, and leaves a ledge there between the
/// foot, the disc's rim and its own section. The volume one takes is by Gauss sums, made by no
/// kernel: over the ball's path and the round's angle, and again as the area cut from each level.
/// solidcore ends them on the floor's cylinder carried on back under the wall, which rises there.
#[test]
fn rounds_on_a_walls_uprights_end_on_the_level_it_stands_on() {
    let sizes = [
        (LEVEL, 5.0, 0.1, 0.022_731_298_3),
        (LEVEL, 5.0, 0.5, 0.589_508_868_4),
        (LEVEL, 5.0, 1.0, 2.473_231_461_1),
        (LEVEL, 5.0, 2.0, 10.960_286_468_3),
        (LEVEL, 5.0, 3.0, 27.634_588_897_2),
        (LEVEL, 1.0, 2.0, 10.495_155_101_7),
        (LEVEL, 10.0, 2.0, 11.395_125_195_3),
        (LEVEL, 0.0, 0.5, 0.560_660_209_8),
        (LEVEL, 0.0, 1.0, 2.348_076_728_2),
        (LEVEL, 0.0, 2.0, 10.363_524_669_1),
        (LEVEL, 0.0, 3.0, 25.998_813_688_5),
        (TURNED, 5.0, 2.0, 10.960_286_468_3),
        (TURNED, 0.0, 2.0, 10.363_524_669_1),
    ];
    for (place, lean, r, one) in sizes {
        let (body, _) = part(&place, lean);
        let back = 5.0 * fmath::tan(lean.to_radians());
        let along = ((18.0 - back) * (18.0 - back) - back * back).sqrt();
        let [right, left] = [along, -along].map(|x| edge_at(&body, at(&place, [x, -back, 5.0])));
        for (edges, want) in [
            (vec![right], one),
            (vec![left], one),
            (vec![right, left], 2.0 * one),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("{place:?}, lean {lean}, r {r}, {edges:?}, {proofs:?}");
                let out = rounded(&body, &edges, r, proofs).unwrap();
                sound(&case, &out);
                let got = vol(&body) - vol(&out);
                // a sampled band is marched to the tolerance
                let within = match proofs {
                    Proofs::Prove => 1e-6,
                    _ => 1e-5 * (1.0 + want),
                };
                assert!(
                    (got - want).abs() < within,
                    "{case}: took {got}, not {want}"
                );
            }
        }
    }
}

/// Row `PF10878`: a blind bore from below that opens on that level inside the corner the round takes
/// stands across the end's cap, at a crowded vertex as at a plain one: the cap is not proved, and the
/// upright is refused. The same bore beside the corner leaves the round as it is.
#[test]
fn a_bore_through_a_crowded_ledge_refuses_the_upright() {
    let (body, _) = part(&LEVEL, 5.0);
    let back = 5.0 * fmath::tan(5.0_f64.to_radians());
    let along = ((18.0 - back) * (18.0 - back) - back * back).sqrt();
    let bored = |x: f64, y: f64| {
        let way = |z: f64| Vec3::new(0.0, 0.0, z);
        let foot = Frame::new(Point3::new(x, y, -20.0), way(1.0), Vec3::new(1.0, 0.0, 0.0));
        let ring = vec![Segment::circle(p2(0.0, 0.0), 0.02, Sense::Forward)];
        let bored = cut(&body, &extrude_in(&foot.unwrap(), ring, vec![], 0.0, 20.05));
        let edge = edge_at(&bored, [along, -back, 5.0]);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = rounded(&bored, &[edge], 2.0, proofs);
            match (x > 17.0, out) {
                (false, Ok(out)) => {
                    sound("beside", &out);
                    let got = vol(&bored) - vol(&out);
                    assert!((got - 10.960_286_468_3).abs() < 2e-4, "took {got}");
                }
                (true, Err(_)) => {}
                (across, out) => panic!("across {across}: {:?}", out.map(|b| vol(&b))),
            }
        }
    };
    bored(17.75, -0.2);
    bored(10.0, -8.0);
}
