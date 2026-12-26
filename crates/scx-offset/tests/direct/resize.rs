// Written for solidcorex. Apache-2.0.
//! PF9753: a bar's wall given another radius where a flat gains or loses an end chord.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};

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
