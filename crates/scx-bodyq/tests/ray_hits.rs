// Written for solidcorex. Apache-2.0. Ports solidcore's
// `a_grazing_or_close_pair_of_crossings_are_hits_and_a_stretch_along_a_face_is_none`
// (`query/brep.rs`), `a_circle_edge_is_nearest_a_ray_at_its_closest_approach` (`query/edge.rs`)
// and `closest_between_faces_respects_selected_faces_and_their_boundaries`
// (`query/api_queries.rs`) against the closed forms of the shapes, not the pin's numbers.
//! `pick` and `faces_contact` on shapes whose answers are chords and parallels: a ray a hair
//! inside a tangent has two hits a chord apart, a ray along a face's plane meets only the walls
//! it crosses, the nearest circle point to a line is found in closed form and by a sweep of the
//! circle, and the gap between faces of one body is the planes' gap.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{RayPicked, faces_contact, pick};
use scx_brep::{Brep, Document, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{block, cylinder, sphere, torus};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn go(body: &Brep, o: [f64; 3], d: [f64; 3], want: EntityKind, aperture: f64) -> Vec<RayPicked> {
    pick(
        body,
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(d[0], d[1], d[2]),
        want,
        mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The depths of the face hits of the ray from `o` along +x, with no aperture.
fn x_hits(body: &Brep, o: [f64; 3]) -> Vec<f64> {
    go(body, o, [1.0, 0.0, 0.0], EntityKind::Face, 0.0)
        .iter()
        .map(|h| h.depth)
        .collect()
}

fn close(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-5, "{got:?} vs {want:?}");
    }
}

/// A ray 1e-4 inside a round shape's tangent crosses its wall twice, a chord apart, and the
/// chord is `2 sqrt(r^2 - offset^2)`; so for a wire-thin cylinder and a torus's inner circle.
#[test]
fn a_ray_a_hair_inside_a_tangent_has_two_hits_a_chord_apart() {
    let tube = cylinder(&at(0.0, 0.0, 0.0), mm(5.0), mm(20.0), &doc())
        .unwrap()
        .body;
    for y in [4.999_f64, 4.9999] {
        let half = (25.0 - y * y).sqrt();
        close(
            &x_hits(&tube, [-20.0, y, 10.0]),
            &[20.0 - half, 20.0 + half],
        );
    }
    let ball = sphere(&at(0.0, 0.0, 20.0), mm(2.0), &doc()).unwrap().body;
    for y in [1.999_f64, 1.9999] {
        let half = (4.0 - y * y).sqrt();
        close(
            &x_hits(&ball, [-20.0, y, 20.0]),
            &[20.0 - half, 20.0 + half],
        );
    }
    // a cylinder 0.4 mm across, the ray through its middle: the chord is its diameter
    let thin = cylinder(&at(1.0, 0.0, 0.0), mm(4e-4), mm(1.0), &doc())
        .unwrap()
        .body;
    close(
        &x_hits(&thin, [-19.0, 0.0, 0.5]),
        &[20.0 - 4e-4, 20.0 + 4e-4],
    );
    // a torus 1e-4 inside its inner circle's tangent: four hits, the inner pair close
    let ring = torus(&at(0.0, 0.0, 0.0), mm(10.0), mm(2.0), &doc())
        .unwrap()
        .body;
    let y: f64 = 7.9999;
    let (outer, inner) = ((144.0 - y * y).sqrt(), (64.0 - y * y).sqrt());
    close(
        &x_hits(&ring, [-20.0, y, 0.0]),
        &[20.0 - outer, 20.0 - inner, 20.0 + inner, 20.0 + outer],
    );
}

/// A ray in the plane of a block's top face runs along the face without crossing it: the walls
/// it crosses are hit at the closed-form depths 15 and 25, and a hit on the top face, if one is
/// reported, is at the wall's depth (where the ray enters the face's plane edge), never along it.
#[test]
fn a_ray_along_a_face_is_hit_only_where_it_enters_or_leaves_it() {
    let cube = block(&at(-5.0, -5.0, -5.0), [mm(10.0); 3], &doc())
        .unwrap()
        .body;
    let hits = go(
        &cube,
        [-20.0, 0.0, 5.0],
        [1.0, 0.0, 0.0],
        EntityKind::Face,
        0.0,
    );
    assert!(
        hits.iter()
            .all(|h| (h.depth - 15.0).abs() < 1e-9 || (h.depth - 25.0).abs() < 1e-9),
        "a hit along the face: {hits:?}"
    );
    assert!(hits.iter().all(|h| h.distance <= 1e-9), "{hits:?}");
    let near: Vec<_> = hits.iter().filter(|h| h.depth < 20.0).collect();
    let far: Vec<_> = hits.iter().filter(|h| h.depth > 20.0).collect();
    assert!(!near.is_empty() && !far.is_empty(), "{hits:?}");
    // the walls themselves, at x = -5 and x = 5
    assert!(near.iter().any(|h| (h.at.x + 5.0).abs() < 1e-9), "{hits:?}");
    assert!(far.iter().any(|h| (h.at.x - 5.0).abs() < 1e-9), "{hits:?}");
}

/// A ray 1e-6 inside a cylinder's tangent is within the document's coincidence of grazing it:
/// every hit it reports is within the chord (0.0063 either side) of the tangent point.
#[test]
fn a_ray_inside_the_coincidence_of_a_tangent_hits_only_near_it() {
    let tube = cylinder(&at(0.0, 0.0, 0.0), mm(5.0), mm(20.0), &doc())
        .unwrap()
        .body;
    let y: f64 = 5.0 - 1e-6;
    let half = (25.0 - y * y).sqrt();
    let hits = x_hits(&tube, [-20.0, y, 10.0]);
    assert!(!hits.is_empty() && hits.len() <= 2, "{hits:?}");
    assert!(
        hits.iter().all(|d| (d - 20.0).abs() <= half + 1e-9),
        "{hits:?} past the chord {half}"
    );
}

/// The nearest point of a circle to a line, found in closed form for the line through
/// `(20, 0, 30)` along `-z` (the point `(5, 0, 0)`, 15 away) and by a sweep of the circle for
/// a slanted line: no point of the circle is nearer than the one picked.
#[test]
fn a_circles_nearest_point_to_a_line_is_at_the_line_s_closest_approach() {
    let tube = cylinder(&at(0.0, 0.0, 0.0), mm(5.0), mm(10.0), &doc())
        .unwrap()
        .body;
    let rim = |h: &[RayPicked], z: f64| -> RayPicked {
        *h.iter()
            .find(|h| (h.at.z - z).abs() < 1e-6)
            .unwrap_or_else(|| panic!("no rim at z = {z}: {h:?}"))
    };
    let h = go(
        &tube,
        [20.0, 0.0, 30.0],
        [0.0, 0.0, -1.0],
        EntityKind::Edge,
        16.0,
    );
    let bottom = rim(&h, 0.0);
    assert!(
        bottom.at.distance(Point3::new(5.0, 0.0, 0.0)) < 1e-6,
        "{bottom:?}"
    );
    assert!((bottom.distance - 15.0).abs() < 1e-6, "{bottom:?}");
    // a slanted ray: the line through (-3, 5, 6) along (1, 0, -1). The picked point's gap to
    // the line is the reported distance, and no point of the circle has a smaller one.
    let o = Point3::new(-3.0, 5.0, 6.0);
    let dir = Vec3::new(1.0, 0.0, -1.0).normalized().unwrap().as_vec();
    let gap = |p: Point3| {
        let t = (p - o).dot(dir);
        p.distance(o + dir * t)
    };
    let h = go(
        &tube,
        [o.x, o.y, o.z],
        [1.0, 0.0, -1.0],
        EntityKind::Edge,
        20.0,
    );
    // the ray ends past the circle's nearest approach: the line is read over the whole
    // ray, so the foot may lie before its start; use the rim whose answer is a true foot
    let bottom = rim(&h, 0.0);
    assert!(
        (gap(bottom.at) - bottom.distance).abs() < 1e-6,
        "{bottom:?}"
    );
    for i in 0..720 {
        let a = f64::from(i).to_radians() / 2.0;
        let p = Point3::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), 0.0);
        assert!(
            bottom.distance <= gap(p) + 1e-6,
            "{p:?} nearer than {bottom:?}"
        );
    }
}

/// The gap between chosen faces of one body, the planes' gap when they face each other and
/// zero when they share an edge: a 1 x 2 x 3 block's bottom and top are 3 apart, a face and a
/// face beside it touch, and the witnesses lie on the faces they name.
#[test]
fn faces_of_one_body_are_as_far_apart_as_their_planes() {
    let made = block(&at(0.0, 0.0, 0.0), [mm(1.0), mm(2.0), mm(3.0)], &doc()).unwrap();
    let (body, f) = (&made.body, &made.faces);
    let [side, ..] = f.sides;
    let gap = |a: scx_brep::FaceId, b: scx_brep::FaceId| {
        faces_contact(
            body,
            &[a],
            body,
            &[b],
            Aim::Width(1e-9),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    for (a, b) in [(f.bottom, f.top), (f.top, f.bottom)] {
        let c = gap(a, b);
        assert!(c.gap.lower() <= 3.0 && 3.0 <= c.gap.upper(), "{c:?}");
        let w = c.witness.unwrap();
        assert!(
            w.a.point.z.abs() < 1e-6 || (w.a.point.z - 3.0).abs() < 1e-6,
            "{c:?}"
        );
        assert!((w.a.point.distance(w.b.point) - 3.0).abs() < 1e-6, "{c:?}");
    }
    let c = gap(f.top, side);
    assert!(c.gap.lower() <= 0.0 && c.gap.upper() <= 1e-9, "{c:?}");
}

/// A ray's length does not matter, only its direction: a direction of any finite length (1e300,
/// 1e-12, and one whose squares overflow) picks the same faces at the same depths as the unit
/// one, and a direction of no length is refused, not guessed.
#[test]
fn a_rays_direction_is_a_direction_at_any_finite_length() {
    let cube = block(&at(-5.0, -5.0, -5.0), [mm(10.0); 3], &doc())
        .unwrap()
        .body;
    let pick_with = |d: Vec3| {
        pick(
            &cube,
            Point3::new(-20.0, 0.0, 0.0),
            d,
            EntityKind::Face,
            mm(0.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let unit = pick_with(Vec3::new(1.0, 0.0, 0.0)).unwrap();
    close(
        &unit.iter().map(|h| h.depth).collect::<Vec<_>>(),
        &[15.0, 25.0],
    );
    for d in [
        Vec3::new(1e200, 0.0, 0.0),
        Vec3::new(1e300, 0.0, 0.0),
        Vec3::new(1e308, 0.0, 0.0),
        Vec3::new(2e-12, 0.0, 0.0),
    ] {
        let got = pick_with(d).unwrap_or_else(|e| panic!("{d:?}: {e:?}"));
        assert_eq!(got, unit, "{d:?}");
    }
    // overflowing in the sum of squares, pointing along (1, 1, 0): the diagonal's depth
    let diagonal = pick_with(Vec3::new(1e308, 1e308, 0.0)).unwrap();
    assert!(
        diagonal.is_empty(),
        "the diagonal from (-20, 0, 0) leaves the block: {diagonal:?}"
    );
    assert!(pick_with(Vec3::new(0.0, 0.0, 0.0)).is_err());
    assert!(pick_with(Vec3::new(f64::NAN, 0.0, 0.0)).is_err());
}

/// Pin #23181, #22030 and #23392: shallow rays through a large cylinder's side, also across
/// its seam. On the cylinder of radius r and height 4r about z, the ray through
/// p = r(cos t, sin t, 0) + (0, 0, 2r) on its side along d = c r̂ + s t̂ + ẑ (r̂ and t̂ the
/// radial and tangent directions at p, c = -1e-5 inward, s the skew), from p - r d. At
/// p + k d its squared distance from the axis is r^2 + 2rck + (c^2 + s^2)k^2, so it crosses
/// the side at k = 0 and again at k = -2rc / (c^2 + s^2), before the top at k = 2r. The
/// first hit is the side at k = 0 (depth r |d|), the second the side at the other root; a
/// crossing this shallow is only known to the band where the distance is within `T` of r,
/// so each depth is held to that band (the roots of r +- T), not to a fixed width. t = 0
/// puts the first crossing on the seam.
#[test]
fn a_shallow_ray_through_a_large_cylinders_side_is_hit_at_its_first_crossing() {
    // the roots of a k^2 + b k = rhs, least first (b is never 0 here)
    let roots = |a: f64, b: f64, rhs: f64| -> Option<(f64, f64)> {
        let disc = b * b + 4.0 * a * rhs;
        if disc < 0.0 {
            return None;
        }
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        let (k1, k2) = (q / a, -rhs / q);
        Some((k1.min(k2), k1.max(k2)))
    };
    // the band of k around the crossing `at` where the ray is within `t` of the side
    let band = |a: f64, b: f64, r: f64, t: f64, at: f64| -> (f64, f64) {
        let (p1, p2) = roots(a, b, (r + t) * (r + t) - r * r).unwrap();
        match roots(a, b, (r - t) * (r - t) - r * r) {
            Some((q1, _)) if at <= q1 => (p1, q1),
            Some((_, q2)) => (q2, p2),
            None => (p1, p2),
        }
    };
    let c = -1e-5;
    for r in [500.0_f64, 5000.0, 50000.0] {
        let tube = cylinder(&at(0.0, 0.0, 0.0), mm(r), mm(4.0 * r), &doc())
            .unwrap()
            .body;
        // the band's half-width: the body's coincidence, generously
        let t = 1e-6 * (1.0 + r);
        for degrees in [0.0_f64, 67.5, 80.0, 85.0] {
            for s in [0.01, -0.01] {
                let (sin, cos) = fmath::sin_cos(degrees.to_radians());
                let radial = Vec3::new(cos, sin, 0.0);
                let tangent = Vec3::new(-sin, cos, 0.0);
                let d = radial * c + tangent * s + Vec3::new(0.0, 0.0, 1.0);
                let len = d.length();
                let p = Point3::new(r * cos, r * sin, 2.0 * r);
                let o = p - d * r;
                let hits = go(
                    &tube,
                    [o.x, o.y, o.z],
                    [d.x, d.y, d.z],
                    EntityKind::Face,
                    0.0,
                );
                let ks: Vec<f64> = hits.iter().map(|h| h.depth / len - r).collect();
                let (a, b) = (c * c + s * s, 2.0 * r * c);
                let second = -b / a;
                let (lo1, hi1) = band(a, b, r, t, 0.0);
                let (lo2, hi2) = band(a, b, r, t, second);
                let at = (r, degrees, s);
                assert_eq!(ks.len(), 2, "{at:?}: two side crossings, got {ks:?}");
                let slack = 1e-9 * r;
                assert!(
                    ks[0] >= lo1 - slack && ks[0] <= hi1 + slack,
                    "{at:?}: first at k {} not in [{lo1}, {hi1}]",
                    ks[0]
                );
                assert!(
                    ks[1] >= lo2 - slack && ks[1] <= hi2 + slack,
                    "{at:?}: second at k {} not in [{lo2}, {hi2}]",
                    ks[1]
                );
            }
        }
    }
}

/// Pin #23873: a ray at latitude 0 or 45 degrees and longitude 0, 30, 90 or 200 (0 is in the
/// seam's plane), tangent to a parallel `inset` inside a sphere of radius 2 at the origin, passes
/// the centre at distance `2 - inset` at depth 20. A ray inside the silhouette crosses twice, at
/// depth `20 -+ sqrt(inset (4 - inset))`; a tangent ray touches the sphere at depth 20 only. A
/// ray less than the coincidence `T` inside is tangent to within `T`, so one touch or two
/// crossings are both true; each depth is held to the band where the ray is within `T` of the
/// sphere: for the ray at distance `h` from the centre, `|depth - 20| <= sqrt((2 + T)^2 - h^2)`.
/// A ray deeper than `T` crosses twice at the closed form.
#[test]
fn a_ray_at_a_spheres_silhouette_is_hit_on_and_off_the_seam() {
    let ball = sphere(&at(0.0, 0.0, 0.0), mm(2.0), &doc()).unwrap().body;
    let t = 1e-6 * 3.0;
    for inset in [0.0_f64, 1e-7, 1e-6, 1e-4] {
        let h = 2.0 - inset;
        let reach = ((2.0 + t) * (2.0 + t) - h * h).sqrt();
        let half = (inset * (4.0 - inset)).sqrt();
        for latitude in [0.0_f64, 45.0] {
            let (sin_lat, cos_lat) = fmath::sin_cos(latitude.to_radians());
            for longitude in [0.0_f64, 30.0, 90.0, 200.0] {
                let (sin_lon, cos_lon) = fmath::sin_cos(longitude.to_radians());
                let radial = Vec3::new(cos_lon, sin_lon, 0.0);
                let up = Vec3::new(0.0, 0.0, 1.0);
                let foot = radial * (cos_lat * h) + up * (sin_lat * h);
                let d = radial * (-sin_lat) + up * cos_lat;
                let o = Point3::new(foot.x, foot.y, foot.z) - d * 20.0;
                let hits = go(
                    &ball,
                    [o.x, o.y, o.z],
                    [d.x, d.y, d.z],
                    EntityKind::Face,
                    0.0,
                );
                let depths: Vec<f64> = hits.iter().map(|h| h.depth).collect();
                let at = (inset, latitude, longitude);
                assert!(!depths.is_empty(), "{at:?}: the ray meets the sphere");
                for &g in &depths {
                    assert!((g - 20.0).abs() <= reach + 1e-12, "{at:?}: {depths:?}");
                }
                if inset > t {
                    // deeper than the coincidence: two crossings at the closed form
                    close(&depths, &[20.0 - half, 20.0 + half]);
                }
                assert!(depths.len() <= 2, "{at:?}: {depths:?}");
            }
        }
    }
}

/// Pin #23873: a ray starting a hair (5e-6) off a sphere of radius 2 and pointing away has its
/// closest contact at its start, within the coincidence; one along z past the equator at that
/// gap may touch at depth 20 (it is within the coincidence); at 2e-5 off it misses.
#[test]
fn a_ray_grazing_a_sphere_within_its_coincidence_touches_it_and_beyond_misses() {
    let ball = sphere(&at(0.0, 0.0, 0.0), mm(2.0), &doc()).unwrap().body;
    let depths = |o: [f64; 3], d: [f64; 3]| -> Vec<f64> {
        go(&ball, o, d, EntityKind::Face, 0.0)
            .iter()
            .map(|h| h.depth)
            .collect()
    };
    let away = depths([2.000_005, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let past = depths([2.000_005, 0.0, -20.0], [0.0, 0.0, 1.0]);
    let clear = depths([2.000_02, 0.0, -20.0], [0.0, 0.0, 1.0]);
    assert!(away.iter().all(|&g| g.abs() < 1e-9), "{away:?}");
    assert!(past.iter().all(|&g| (g - 20.0).abs() < 1e-2), "{past:?}");
    assert!(clear.is_empty(), "{clear:?}");
}
