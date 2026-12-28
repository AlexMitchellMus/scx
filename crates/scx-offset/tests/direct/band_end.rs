// Written for solidcorex. Apache-2.0.
//! The round of a leaning drum's rim is deleted where a cut has taken one of the two small flats
//! it ended in, so the gap runs over five faces: the drum's wall, two stops, the cap and the cut.
//! The sharp rim comes back between the wall and the cap (row PF11365: it was drawn between the
//! two stops, across the body and out of it).
use super::bar::in_both;
use super::*;
use scx_boolean::{BooleanOp, boolean};

/// The block cut by the drum, before any round: each slice square to Y is a rectangle cut by a
/// rectangle, integrated over Y.
const STOCK: f64 = 5_809.175_447_6;

/// The drum's rim rounded, `tool` taken off where one of the flats is, and the round deleted:
/// a sound solid with the volume `STOCK` less `taken`, and the faces, edges and vertices of the
/// stock with the same cut and no round.
fn comes_back_sharp(tool: impl Fn(&mut Cx<'_>) -> Brep, taken: f64) {
    in_both(|cx| {
        let (s, c) = scx_num::fmath::sin_cos(-0.05);
        let foot = Point3::new(0.5 - 8.5 * s, 2., 0.4 - 8.5 * c);
        let at = Frame::new(foot, Vec3::new(s, 0., c), Vec3::new(c, 0., -s)).unwrap();
        let drum = scx_make::cylinder(&at, mm(10.6), mm(17.), cx).unwrap().body;
        let sides = [mm(20.), mm(23.75), mm(19.)];
        let block = scx_make::block(&frame(-10., -11.875, -9.5), sides, cx)
            .unwrap()
            .body;
        let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let corner = Point3::new(0.075, 11.85, 8.89);
        // the round of the arc from the corner to the far wall, and its small flat at the corner
        let to_the_wall = |e: &scx_brep::Edge<'_>| {
            let ends = [e.start().point(), e.end().point()];
            ends.iter().any(|p| p.x < -9. && p.z > 5.) && ends.iter().any(|p| p.y > 11.8)
        };
        let (rounded, round, flat) = stock
            .edges()
            .filter(to_the_wall)
            .find_map(|e| {
                let ask = BlendAsk {
                    edges: vec![e.id()],
                    size: Size::Radius(mm(0.8)),
                    section: Section::Circle,
                };
                let b = scx_blend::blend(&stock, &[ask], cx).ok()?.done.body;
                let new = |f: &scx_brep::Face<'_>| stock.face(f.id()).is_none();
                let round = b
                    .faces()
                    .filter(new)
                    .find(|f| matches!(f.surface(), Surface::Torus(_)))?
                    .id();
                let flat = b
                    .faces()
                    .filter(new)
                    .find(|f| {
                        f.uses().count() == 3
                            && f.uses()
                                .all(|u| u.edge().start().point().distance(corner) < 0.2)
                    })?
                    .id();
                Some((b, round, flat))
            })
            .unwrap();
        let tool = tool(cx);
        let mut cut = |b: &Brep| boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let (body, want) = (cut(&rounded), cut(&stock));
        assert!(body.face(round).is_some() && body.face(flat).is_none());
        let made = direct::delete_faces(&body, &[round], cx).unwrap().body;
        let error = valid(&made, cx) - (STOCK - taken);
        assert!(error.abs() < 1e-5, "{error}");
        let counts = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
        assert_eq!(counts(&made), counts(&want));
    });
}

#[test]
fn a_rim_comes_back_sharp_where_a_hole_took_the_rounds_flat_end() {
    let hole = |cx: &mut Cx<'_>| {
        scx_make::cylinder(&frame(0.075, 11.85, 7.9), mm(0.3), mm(2.), cx)
            .unwrap()
            .body
    };
    comes_back_sharp(hole, 0.154_691_987);
}

#[test]
fn a_rim_comes_back_sharp_where_a_notch_took_the_rounds_flat_end() {
    let notch = |cx: &mut Cx<'_>| {
        let sides = [mm(0.8), mm(0.8), mm(2.)];
        scx_make::block(&frame(-0.325, 11.45, 7.9), sides, cx)
            .unwrap()
            .body
    };
    comes_back_sharp(notch, 0.336_385_240);
}
