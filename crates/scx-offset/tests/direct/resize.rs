// Written for solidcorex. Apache-2.0.
//! PF9753: a bar's wall given another radius where a flat gains or loses an end chord.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};
use std::collections::{BTreeMap, BTreeSet};

/// A flat's distance from the axis at the low and at the high end of the bar.
type Lean = [f64; 2];

/// The plane at those distances from the Z axis towards `deg`, over z = -10 to 10.
fn plane(deg: f64, [lo, hi]: Lean) -> Surface {
    let t = deg.to_radians();
    let u = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.);
    let n = u - Vec3::Z * ((hi - lo) / 20.);
    let at = Point3::ORIGIN + u * (0.5 * (lo + hi));
    Surface::Plane(scx_surface::Plane::new(Frame::new(at, n, Vec3::Z).unwrap()))
}

/// A bar of radius 10, z = -10 to 10, its wall's chart starting at `seam` degrees, cut by `flats`.
/// The faces of the flats come in their order.
fn stock(seam: f64, flats: &[(f64, Lean)], cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let t = seam.to_radians();
    let x = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.);
    let at = Frame::new(Point3::new(0., 0., -10.), Vec3::Z, x).unwrap();
    let mut b = scx_make::cylinder(&at, mm(10.), mm(20.), cx).unwrap().body;
    for &(deg, lean) in flats {
        let tool = scx_boolean::Tool::Surface(&plane(deg, lean));
        let cut = scx_boolean::split(&b, &tool, cx).unwrap();
        b = cut.done.body.part(&cut.back, cx.doc).unwrap().0;
    }
    let ids = flats.iter().map(|&(deg, lean)| {
        let Surface::Plane(want) = plane(deg, lean) else {
            panic!()
        };
        let n = want.frame().z().as_vec();
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().cross(n).length() < 1e-9
                    && (p.frame().origin() - want.frame().origin()).dot(n).abs() < 1e-9)
            })
            .unwrap()
            .id()
    });
    let ids = ids.collect();
    (b, ids)
}

/// The plane for a flat at 90 degrees, facing the way the flat's own does.
fn moved_to(b: &Brep, flat: FaceId, lean: Lean) -> Surface {
    let (Surface::Plane(old), Surface::Plane(new)) =
        (b.face(flat).unwrap().surface(), plane(90., lean))
    else {
        panic!()
    };
    let (n, at) = (new.frame().z().as_vec(), new.frame().origin());
    let side = old.frame().z().as_vec().dot(n).signum();
    Surface::Plane(scx_surface::Plane::new(
        Frame::new(at, n * side, Vec3::Z).unwrap(),
    ))
}

/// The volume of a bar of radius `r` less what `flats`, clear of each other, take off it: the
/// integral of the circular segment along the bar, which is 0 where the plane is past the wall.
fn volume(r: f64, flats: &[(f64, Lean)]) -> f64 {
    let segment = |d: f64| {
        let d = d.min(r);
        let h = ((r - d) * (r + d)).sqrt();
        r * r * scx_num::fmath::atan2(h, d) - d * h
    };
    let primitive = |d: f64| {
        let d = d.min(r);
        let h = ((r - d) * (r + d)).sqrt();
        r * r * (d * scx_num::fmath::atan2(h, d) - h) + h * h * h / 3.
    };
    let removed = flats.iter().map(|&(_, [lo, hi])| {
        if lo == hi {
            segment(lo)
        } else {
            (primitive(hi) - primitive(lo)) / (hi - lo)
        }
    });
    20. * (std::f64::consts::PI * r * r - removed.sum::<f64>())
}

/// `b` with every piece of its wall at radius `r`, and the first flat at `to` if one is given.
fn resized(b: &Brep, flat: FaceId, r: f64, to: Option<&Surface>, cx: &mut Cx<'_>) -> Done<Moved> {
    let mut ask: Vec<_> = b
        .faces()
        .filter_map(|f| {
            let Surface::Cylinder(c) = f.surface() else {
                return None;
            };
            let new = scx_surface::Cylinder::new(*c.frame(), mm(r), c.sense()).unwrap();
            Some((f.id(), Surface::Cylinder(new)))
        })
        .collect();
    ask.extend(to.map(|s| (flat, s.clone())));
    direct::replace_faces(b, &ask, cx).unwrap()
}

fn both_modes(mut run: impl FnMut(&mut Cx<'_>)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// The wall alone is resized. The flat stays on its plane and loses the chord at its shallow
/// end, touches that end, or gets the chord back.
#[test]
fn the_wall_alone_takes_a_leaning_flat_s_chord_or_gives_it_back() {
    both_modes(|cx| {
        for (lean, radii) in [
            ([9., 9.6], [9.7, 9.6, 9.4]),
            ([9., 10.], [10.4, 9.8, 9.2]),
            ([9., 10.7], [11., 10.7, 9.4]),
        ] {
            let flats = [(90., lean)];
            let (b, ids) = stock(0., &flats, cx);
            for r in radii {
                let out = resized(&b, ids[0], r, None, cx);
                let v = valid(&out.body, cx);
                assert!((v - volume(r, &flats)).abs() < 1e-6, "{lean:?} {r}: {v}");
                no_tool(&out.changes);
                // The flat asked for nothing: it keeps its name and its plane.
                let kept = out.changes.faces.kept(ids[0]);
                assert_eq!(kept.len(), 1, "{lean:?} {r}");
                assert_eq!(
                    out.body.face(kept[0]).unwrap().surface(),
                    b.face(ids[0]).unwrap().surface()
                );
            }
        }
    });
}

/// A flat that leans before the edit loses either chord, wherever the wall's chart starts: on the
/// flat's side, beside its edge or away from it. Healing leaves a vertex on a rim there that must
/// not decide the edit.
#[test]
fn a_chord_goes_wherever_the_wall_s_seam_is() {
    both_modes(|cx| {
        for seam in [0., 64., 90., 200.] {
            for lean in [[9., 9.], [9., 9.6]] {
                let (b, ids) = stock(seam, &[(90., lean)], cx);
                for (r, to) in [(8.2, [8., 8.6]), (8.2, [9.4, 8.]), (9., [8., 9.])] {
                    let to_plane = moved_to(&b, ids[0], to);
                    let out = resized(&b, ids[0], r, Some(&to_plane), cx);
                    let v = valid(&out.body, cx);
                    let want = volume(r, &[(90., to)]);
                    assert!((v - want).abs() < 1e-6, "{seam} {lean:?} {r} {to:?}: {v}");
                    assert_eq!(out.changes.faces.kept(ids[0]).len(), 1);
                    flat_names(&b, ids[0], &out, &format!("{seam} {lean:?} {r} {to:?}"));
                }
            }
        }
    });
}

/// Beside a flat that keeps both chords only the other one is cut again. Both keep their names.
#[test]
fn one_flat_of_two_loses_its_chord() {
    both_modes(|cx| {
        let flats = [(90., [9., 9.6]), (180., [8.6, 8.6])];
        let (b, ids) = stock(0., &flats, cx);
        let out = resized(&b, ids[0], 9.3, None, cx);
        assert!((valid(&out.body, cx) - volume(9.3, &flats)).abs() < 1e-6);
        for id in ids {
            assert_eq!(out.changes.faces.kept(id).len(), 1);
        }
    });
}

/// A flat that leans by 1e-4 over the bar and is 1e-6 deep at one end has a chord 0.009 long there.
/// It is no contact: the plane leaves the wall 0.2 past the end, and the chord stays.
#[test]
fn a_shallow_chord_is_no_contact() {
    both_modes(|cx| {
        let flats = [(90., [9.4, 9.3999])];
        let (b, ids) = stock(0., &[(90., [9., 9.])], cx);
        let to = moved_to(&b, ids[0], flats[0].1);
        for r in [9.4 + 1e-6, 9.4 - 1e-6] {
            let out = resized(&b, ids[0], r, Some(&to), cx);
            assert!((valid(&out.body, cx) - volume(r, &flats)).abs() < 1e-6);
            let flat = out.changes.faces.kept(ids[0]);
            let uses = out.body.face(flat[0]).unwrap().uses().count();
            // Two chords and two sides, or one chord and the curve where the plane leaves the wall.
            assert_eq!(uses == 4, r > 9.4, "{r}: {uses}");
        }
    });
}

/// The rays from the axis, every half degree, that each piece of the wall has between it and an
/// end of the bar: the end (low, high), the edge, the piece and its rays.
type Arcs = Vec<(usize, EdgeId, FaceId, BTreeSet<u32>)>;

fn arcs(b: &Brep) -> Arcs {
    let at = |p: Point3| scx_num::fmath::atan2(p.y, p.x).to_degrees();
    let mut out = Vec::new();
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for e in f.uses().map(scx_brep::Use::edge) {
            let level = |z: f64| {
                [e.start().point(), e.middle().unwrap(), e.end().point()]
                    .iter()
                    .all(|p| (p.z - z).abs() < 1e-9)
            };
            let Some(end) = [-10., 10.].into_iter().position(level) else {
                continue;
            };
            let (a, m, z) = (
                at(e.start().point()),
                at(e.middle().unwrap()),
                at(e.end().point()),
            );
            let on = |x: f64, from: f64| (x - from).rem_euclid(360.);
            let (from, angle) = if e.start().id() == e.end().id() {
                (a, 360.)
            } else if on(m, a) < on(z, a) {
                (a, on(z, a))
            } else {
                (z, on(a, z))
            };
            let rays = (0..720).filter(|&k| on(f64::from(k) * 0.5 + 0.13, from) < angle);
            out.push((end, e.id(), f.id(), rays.collect()));
        }
    }
    out
}

/// Every piece of the wall, and every edge of its rims, leads to the pieces it has rays in common
/// with and to no other. Returns the most pieces that one leads to.
fn own_names(b: &Brep, out: &Done<Moved>, what: &str) -> usize {
    let (old, new) = (arcs(b), arcs(&out.body));
    let mut most = 0;
    let mut walls: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (end, edge, wall, rays) in &old {
        let mine = new
            .iter()
            .filter(|n| n.0 == *end && n.3.intersection(rays).count() > 1);
        let (mut edges, wall) = (BTreeSet::new(), walls.entry(*wall).or_default());
        for (_, e, w, _) in mine {
            edges.insert(*e);
            wall.insert(*w);
        }
        let kept: BTreeSet<_> = out.changes.edges.kept(*edge).into_iter().collect();
        assert_eq!(kept, edges, "{what}: {edge:?}");
        most = most.max(kept.len());
    }
    for (wall, pieces) in walls {
        let kept: BTreeSet<_> = out.changes.faces.kept(wall).into_iter().collect();
        assert_eq!(kept, pieces, "{what}: {wall:?}");
        most = most.max(kept.len());
    }
    most
}

/// The edges of the first flat, at 90 degrees, lead to those of the new one: a chord to the chord
/// at the same end, and a side to the side with the same sign of x. Returns how many lead on.
fn flat_names(b: &Brep, flat: FaceId, out: &Done<Moved>, what: &str) -> usize {
    // Low end, high end, x < 0, x > 0.
    let place = |e: scx_brep::Edge<'_>| {
        let at = [e.start().point(), e.middle().unwrap(), e.end().point()];
        let level = |z: f64| at.iter().all(|p| (p.z - z).abs() < 1e-9);
        let side = !level(-10.) && !level(10.);
        [
            level(-10.),
            level(10.),
            side && at.iter().any(|p| p.x < -0.1),
            side && at.iter().any(|p| p.x > 0.1),
        ]
    };
    let [new] = out.changes.faces.kept(flat)[..] else {
        panic!("{what}")
    };
    let edges = |b: &Brep, f| -> BTreeMap<EdgeId, [bool; 4]> {
        let uses = b.face(f).unwrap().uses().map(scx_brep::Use::edge);
        uses.map(|e| (e.id(), place(e))).collect()
    };
    let new = edges(&out.body, new);
    let mut on = 0;
    for (old, at) in edges(b, flat) {
        let meets = |to: &[bool; 4]| at.iter().zip(to).any(|(a, b)| *a && *b);
        let want: BTreeSet<_> = new.iter().filter(|n| meets(n.1)).map(|n| *n.0).collect();
        let kept: BTreeSet<_> = out.changes.edges.kept(old).into_iter().collect();
        assert_eq!(kept, want, "{what}: {old:?} {at:?}");
        on += usize::from(!kept.is_empty());
    }
    on
}

/// Beside a second flat the wall is in two pieces. Where the first flat comes to touch an end they
/// meet in a point, and where it loses that chord they are one piece. Each old piece and each edge
/// of its rims leads to its own new one, so a pick on one side of the flat stays on that side.
#[test]
fn each_side_of_the_flat_keeps_its_own_name() {
    both_modes(|cx| {
        for seam in [0., 90., 135.] {
            for (deg, first) in [(180., [9., 9.]), (270., [9., 9.6]), (180., [9., 10.])] {
                let (b, ids) = stock(seam, &[(90., first), (deg, [8.6, 8.6])], cx);
                for (r, to) in [(9.4, [8.6, 9.4]), (9.4, [9.4, 8.6]), (9.4, [8.6, 9.8])] {
                    let what = format!("{seam} {deg} {first:?} {to:?}");
                    let to_plane = moved_to(&b, ids[0], to);
                    let out = resized(&b, ids[0], r, Some(&to_plane), cx);
                    let want = volume(r, &[(90., to), (deg, [8.6, 8.6])]);
                    assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{what}");
                    assert_eq!(own_names(&b, &out, &what), 1, "{what}");
                    // The chord that goes has no name to give.
                    let chords = if first[1] < 10. { 2 } else { 1 };
                    let left = usize::from(chords == 2 || to[0] < r);
                    assert_eq!(flat_names(&b, ids[0], &out, &what), 2 + left, "{what}");
                    for id in &ids {
                        assert_eq!(out.changes.faces.kept(*id).len(), 1, "{what}");
                    }
                }
            }
        }
    });
}

/// The rim on one side of the flat, picked before the resize, is rounded after it: that side alone.
#[test]
fn a_rim_picked_before_the_resize_is_rounded_on_its_side_alone() {
    both_modes(|cx| {
        let (b, ids) = stock(0., &[(90., [9., 9.]), (180., [8.6, 8.6])], cx);
        let to = moved_to(&b, ids[0], [8.6, 9.4]);
        let out = resized(&b, ids[0], 9.4, Some(&to), cx);
        let before = valid(&out.body, cx);
        for (_, edge, _, _) in arcs(&b).into_iter().filter(|a| a.0 == 0) {
            let picked = out.changes.edges.kept(edge);
            assert_eq!(picked.len(), 1);
            let ask = BlendAsk {
                edges: picked.clone(),
                size: Size::Radius(mm(0.2)),
                section: Section::Circle,
            };
            let round = scx_blend::blend(&out.body, &[ask], cx).unwrap().done;
            let made: Vec<_> = round
                .body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .collect();
            assert_eq!(made.len(), 1);
            // The corner taken off a square rim: (1 - pi/4) s^2 along the arc.
            let angle = |a: &BTreeSet<u32>| f64::from(u32::try_from(a.len()).unwrap()) * 0.5;
            let own = arcs(&out.body)
                .into_iter()
                .find(|n| n.1 == picked[0])
                .unwrap();
            let gone = (1. - std::f64::consts::FRAC_PI_4) * 0.04 * 9.4 * angle(&own.3).to_radians();
            let took = before - valid(&round.body, cx);
            assert!((took / gone - 1.).abs() < 0.05, "{took} for {gone}");
        }
    });
}

/// A flat turned about the axis past its own old edge leaves one new piece on both old ones. That
/// one has both names, and the old piece the flat now stands in leads to both new ones.
#[test]
fn a_piece_on_both_old_ones_has_both_names() {
    both_modes(|cx| {
        let (b, ids) = stock(0., &[(90., [9., 9.]), (270., [8.6, 8.6])], cx);
        let to = plane(130., [8.6, 9.4]);
        let (Surface::Plane(old), Surface::Plane(new)) = (b.face(ids[0]).unwrap().surface(), &to)
        else {
            panic!()
        };
        let same = old.frame().z().as_vec().y > 0.;
        let n = new.frame().z().as_vec() * if same { 1. } else { -1. };
        let to = Surface::Plane(scx_surface::Plane::new(
            Frame::new(new.frame().origin(), n, Vec3::Z).unwrap(),
        ));
        let out = resized(&b, ids[0], 9.4, Some(&to), cx);
        let want = volume(9.4, &[(130., [8.6, 9.4]), (270., [8.6, 8.6])]);
        assert!((valid(&out.body, cx) - want).abs() < 1e-6);
        assert_eq!(own_names(&b, &out, "turned"), 2);
    });
}
