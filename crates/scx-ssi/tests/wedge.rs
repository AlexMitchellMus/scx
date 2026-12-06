// Written for solidcorex. Apache-2.0.
//! Rows PF1093 and PF1148: the 17118 cylinder-cylinder wedges, and a crossing node on a
//! piece edge or the net side's rim, in both orders of the operands.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::approx_constant
)] // approx_constant: recorded frames (w5)

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::{CurveBound, End, Ends, Rim};
use scx_surface::{Cylinder, Surface};

fn w1() -> [(Surface, Extent2d); 2] {
    let fa = Frame::from_axes(
        Point3::new(
            15.896836292505446,
            -2.886579864025407e-15,
            3.198560129546154,
        ),
        Vec3::new(0.6724985119639525, -0.21850801222441063, 0.7071067811865522),
        Vec3::new(
            -0.7246170400674514,
            2.0122792321330962e-15,
            0.6891517577746472,
        ),
    )
    .unwrap();
    let fb = Frame::from_axes(
        Point3::new(17.414335107522703, 3.6221115476085397, 6.292893218813445),
        Vec3::new(0.6724985119639573, 0.21850801222441057, 0.7071067811865475),
        Vec3::new(
            -0.6724985119639573,
            -0.21850801222441057,
            0.7071067811865475,
        ),
    )
    .unwrap();
    let a = Cylinder::new(fa, Length::from_mm(5.000000000000027), Sense::Forward).unwrap();
    let b = Cylinder::new(fb, Length::from_mm(1.0000000000000013), Sense::Forward).unwrap();
    let ea = Extent2d::from_corners(
        Point2::new(-3.996802888650564e-15, 4.3640364758540695),
        Point2::new(2.276013638731952, 13.44537811880757),
    )
    .unwrap();
    let eb = Extent2d::from_corners(
        Point2::new(6.194497490286142, 4.319798997512813),
        Point2::new(6.838698367412073, 12.62779313464477),
    )
    .unwrap();
    [(Surface::Cylinder(a), ea), (Surface::Cylinder(b), eb)]
}

/// The common perpendicular's foot between the axes, where the cylinders touch inside
/// one another (axis distance `5 - 1` within 1e-13): the wedge's u-max rim passes through it.
const P: Point3 = Point3::new(9.629114587455655, 1.0925400611221887, 15.89297206540153);

fn traced(swap: bool) -> scx_ssi::general::Traced {
    let [(a, ea), (b, eb)] = w1();
    let acc = [
        Accuracy::new(Length::from_mm(4e-5)).unwrap(),
        Accuracy::new(Length::from_mm(4.000000008307318e-5)).unwrap(),
    ];
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let mut budget = Budget::new(10_000_000);
    let within = Length::from_mm(5e-6);
    let stop = Stop::new();
    let (t, owed) = if swap {
        scx_ssi::general::intersect_sampled(&b, &eb, &a, &ea, acc, res, within, &mut budget, &stop)
    } else {
        scx_ssi::general::intersect_sampled(&a, &ea, &b, &eb, acc, res, within, &mut budget, &stop)
    }
    .unwrap();
    assert_eq!(owed, None, "the field path answers it, certified");
    t
}

/// Row PF1093: the 17118 wedge w1 (r5 wedge face against r1 groove face, axes 12.9 degrees
/// apart, touching inside at `P` on the wedge's rim). The two surfaces stay within the
/// coincidence over a sliver from `P` to the groove's v-max rim, 0.0126 mm wide there; its
/// two curves are one curve, as the pin answers it: rim to rim, from `P` on the wedge's rim
/// to the groove's rim, certified to the intersection, in either order of the operands: the
/// wedge is the field side either way (row PF1148), the groove's box being the smaller.
#[test]
fn w1_is_one_certified_curve() {
    for swap in [false, true] {
        let t = traced(swap);
        assert!(t.nodes.is_empty() && t.touches.is_empty(), "{swap}: {t:?}");
        let [b] = &t.branches[..] else {
            panic!("{swap}: {} branches", t.branches.len());
        };
        let (wedge, groove) = if swap {
            (Rim::B, Rim::A)
        } else {
            (Rim::A, Rim::B)
        };
        let (lo, hi) = b.curve.knot_vector().ends();
        let [x, y, z] = b.curve.point(lo, Approach::Above).unwrap();
        let start = Point3::new(x, y, z);
        let [x, y, z] = b.curve.point(hi, Approach::Below).unwrap();
        let end = Point3::new(x, y, z);
        let ends = |s: End, e: End, p: Point3, q: Point3| {
            s == End::Rim(wedge)
                && e == End::Rim(groove)
                && (p - P).length() < 1e-5
                && (q - P).length() > 0.04
        };
        assert!(
            match b.ends {
                Ends::Open { start: s, end: e } => ends(s, e, start, end) || ends(e, s, end, start),
                Ends::Closed => false,
            },
            "{swap}: {:?} {start:?} {end:?}",
            b.ends
        );
        assert!(
            matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 4e-5),
            "{swap}: {:?}",
            b.certificate
        );
    }
}

fn w3() -> [(Surface, Extent2d); 2] {
    let fa = Frame::from_axes(
        Point3::new(-12.86081071743333, -9.343925930842461, 3.198560129546168),
        Vec3::new(-0.6724985119639585, -0.2185080122244129, 0.7071067811865459),
        Vec3::new(0.5862274998282347, 0.4259192097114691, 0.6891517577746539),
    )
    .unwrap();
    let fb = Frame::from_axes(
        Point3::new(-11.959469297883597, -13.16623915221794, 6.292893218813451),
        Vec3::new(
            -0.41562693777745385,
            -0.5720614028176838,
            0.7071067811865478,
        ),
        Vec3::new(0.4156269377774537, 0.5720614028176845, 0.7071067811865475),
    )
    .unwrap();
    let a = Cylinder::new(fa, Length::from_mm(5.0000000000000275), Sense::Forward).unwrap();
    let b = Cylinder::new(fb, Length::from_mm(0.9999999999999982), Sense::Forward).unwrap();
    let ea = Extent2d::from_corners(
        Point2::new(-1.4210854715202007e-14, 4.3640364758541015),
        Point2::new(2.2760136387319476, 13.445378118807596),
    )
    .unwrap();
    let eb = Extent2d::from_corners(
        Point2::new(-0.10158965138534806, 4.3260103379734245),
        Point2::new(0.5681595303892779, 12.660051100953726),
    )
    .unwrap();
    [(Surface::Cylinder(a), ea), (Surface::Cylinder(b), eb)]
}

/// 012-loft-ribs: a r1.5 and a r3 cylinder, axes square, touching at their lowest lines\x27
/// crossing (a crossing node on both rims).
fn pad() -> [(Surface, Extent2d); 2] {
    let fa = Frame::from_axes(
        Point3::new(-8.0, 24.451619145117945, 37.49999999999991),
        Vec3::new(0.0, -3.0790185216272906e-14, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let fb = Frame::from_axes(
        Point3::new(-5.0, 25.0, 39.0),
        Vec3::new(-1.0, 0.0, 1.2246467991473532e-16),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let a = Cylinder::new(fa, Length::from_mm(1.4999999999999094), Sense::Forward).unwrap();
    let b = Cylinder::new(fb, Length::from_mm(3.0), Sense::Forward).unwrap();
    let ea = Extent2d::from_corners(
        Point2::new(-2.0000000000000004e-300, -2.0000000000000004e-300),
        Point2::new(3.910775761156085, 4.000000000000002),
    )
    .unwrap();
    let eb = Extent2d::from_corners(
        Point2::new(-5.7731597280508156e-15, -2.0000000000000004e-300),
        Point2::new(4.712388980384703, 7.0000000000000036),
    )
    .unwrap();
    [(Surface::Cylinder(a), ea), (Surface::Cylinder(b), eb)]
}

/// 012-loft-ribs, the second pad pair: as [`pad`], the r1.5 at `y = 19.5`, its extent cut
/// just past the quarter turn `u = 1.5 pi / 2` (a knot of its net), so a sliver piece
/// 0.0028 wide lies between the crossing node on the knot and the u-max rim; the surfaces run
/// tangent along `v = 3` there.
fn pad2() -> [(Surface, Extent2d); 2] {
    let fa = Frame::from_axes(
        Point3::new(-8.0, 19.499999999999687, 37.49999999999967),
        Vec3::new(0.0, -1.0, 2.1789977229980948e-13),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let [_, (b, eb)] = pad();
    let a = Cylinder::new(fa, Length::from_mm(1.499999999999688), Sense::Forward).unwrap();
    let ea = Extent2d::from_corners(
        Point2::new(1.7942650259353776, -3.3750779948604784e-14),
        Point2::new(2.359040424512151, 3.3368438074935405),
    )
    .unwrap();
    [(Surface::Cylinder(a), ea), (b, eb)]
}

/// The pair traced in the given order (`swap` puts `b` first), at the accuracies given in
/// the pair's order.
fn sampled(
    [(a, ea), (b, eb)]: [(Surface, Extent2d); 2],
    acc: [f64; 2],
    swap: bool,
) -> scx_ssi::general::Traced {
    let acc = acc.map(|x| Accuracy::new(Length::from_mm(x)).unwrap());
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let mut budget = Budget::new(10_000_000);
    let within = Length::from_mm(5e-6);
    let stop = Stop::new();
    let [x, y] = acc;
    let (t, owed) = if swap {
        scx_ssi::general::intersect_sampled(
            &b,
            &eb,
            &a,
            &ea,
            [y, x],
            res,
            within,
            &mut budget,
            &stop,
        )
    } else {
        scx_ssi::general::intersect_sampled(&a, &ea, &b, &eb, acc, res, within, &mut budget, &stop)
    }
    .unwrap_or_else(|e| panic!("{swap}: {e:?}"));
    assert_eq!(owed, None, "{swap}: the field path answers it, certified");
    t
}

/// Each branch's end points, sorted, for comparing the two orders (a branch runs along
/// `n_a x n_b`, which turns with the order).
fn end_points(t: &scx_ssi::general::Traced) -> Vec<[f64; 6]> {
    let mut out: Vec<[f64; 6]> = t
        .branches
        .iter()
        .map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let p = b.curve.point(lo, Approach::Above).unwrap();
            let q = b.curve.point(hi, Approach::Below).unwrap();
            let (p, q) = if p < q { (p, q) } else { (q, p) };
            [p[0], p[1], p[2], q[0], q[1], q[2]]
        })
        .collect();
    out.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out
}

/// Row PF1148: w3 (the groove's extent holds its seam, so the crossing node lies on a piece
/// edge). Two branches cross that edge 7e-6 apart, under the ports' slack; each piece sees
/// them at the same bits, which picks the match. Both orders give the same curves, certified
/// within the coincidence (both accuracies and the resolution: the node's chords).
#[test]
fn w3_traces_in_either_order() {
    let acc = [4e-5, 4.000000007769404e-5];
    let [x, y] = [false, true].map(|swap| sampled(w3(), acc, swap));
    assert!(!x.branches.is_empty(), "{x:?}");
    assert_eq!(end_points(&x), end_points(&y));
    for b in x.branches.iter().chain(&y.branches) {
        assert!(
            matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 9e-5),
            "{:?}",
            b.certificate
        );
    }
}

/// Row PF1148: the pad pair. On a tie of the field's cost the side of the smaller box (the
/// r1.5) is the net side in either order, and the crossing node lies on its rim: the node is
/// taken on the rim, where its branches end. Both orders give the same curves.
#[test]
fn a_crossing_node_on_the_net_rim_traces_in_either_order() {
    let [x, y] = [false, true].map(|swap| sampled(pad(), [0.0, 0.0], swap));
    assert!(!x.branches.is_empty() && x.nodes.len() == 1, "{x:?}");
    assert_eq!(end_points(&x), end_points(&y));
}

/// Row PF1148: the second pad pair. The sliver piece between the node (on a knot of the net
/// side) and its u-max rim looks like a valley, but its trace finds the node square first:
/// it is traced on, and its branch leaves the node along the crossing's second line, as the
/// surfaces' lowest lines cross (`y - 19.5 = -(x + 5) / sqrt 2` there), not along the r3's
/// lowest line, where the r1.5 only passes within the coincidence. Every branch is
/// certified to the intersection, and both orders give the same curves.
#[test]
fn a_crossing_node_on_a_knot_beside_a_sliver_traces_in_either_order() {
    let [x, y] = [false, true].map(|swap| sampled(pad2(), [2.9429857053003987e-6, 0.0], swap));
    assert!(x.nodes.len() == 1, "{x:?}");
    assert_eq!(end_points(&x), end_points(&y));
    let node = x.nodes.first().unwrap().point;
    let sliver = x
        .branches
        .iter()
        .find_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let [px, py, pz] = b.curve.point(lo, Approach::Above).unwrap();
            let [qx, qy, qz] = b.curve.point(hi, Approach::Below).unwrap();
            let (p, q) = (Point3::new(px, py, pz), Point3::new(qx, qy, qz));
            let far = if (p - node).length() < 1e-5 { q } else { p };
            (far.y > 19.5 + 1e-3).then_some(far)
        })
        .unwrap_or_else(|| panic!("no branch into the sliver: {x:?}"));
    let line = (sliver.y - 19.5) + (sliver.x + 5.0) / std::f64::consts::SQRT_2;
    assert!(
        line.abs() < 1e-4,
        "{sliver:?} off the crossing line by {line}"
    );
    for b in x.branches.iter().chain(&y.branches) {
        assert!(
            matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 1e-5),
            "{:?}",
            b.certificate
        );
    }
}

fn cyl(
    o: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
    r: f64,
    lo: [f64; 2],
    hi: [f64; 2],
) -> (Surface, Extent2d) {
    let f = Frame::from_axes(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(z[0], z[1], z[2]),
    )
    .unwrap();
    (
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent2d::from_corners(Point2::new(lo[0], lo[1]), Point2::new(hi[0], hi[1])).unwrap(),
    )
}

fn w4() -> [(Surface, Extent2d); 2] {
    [
        cyl(
            [-12.860810717433338, 9.34392593084247, 3.1985601295461703],
            [0.5862274998282337, -0.42591920971146546, 0.6891517577746569],
            [-0.4156269377774583, 0.5720614028176867, 0.7071067811865428],
            5.000000000000013,
            [-2.442490654175345e-14, 4.36403647585413],
            [2.2760136387319583, 13.445378118807623],
        ),
        cyl(
            [-16.2175167975687, 7.305539557143877, 6.292893218813449],
            [0.6724985119639564, -0.2185080122244102, 0.7071067811865488],
            [-0.672498511963958, 0.21850801222441216, 0.7071067811865465],
            0.9999999999999996,
            [-0.08977035291160541, 4.3427696138322895],
            [0.5596329043287661, 12.65155457709482],
        ),
    ]
}

fn w5() -> [(Surface, Extent2d); 2] {
    [
        cyl(
            [-4.912392571180629, -15.118789744464598, 3.198560129546149],
            [0.2239189797945106, 0.6891517577746479, 0.6891517577746564],
            [-0.4156269377774542, -0.5720614028176892, 0.707106781186543],
            5.000000000000032,
            [-2.0000000000000004e-300, 4.364036475854143],
            [2.2760136387319654, 13.445378118807639],
        ),
        cyl(
            [-1.9364927038637896, -17.681310904689703, 6.2928932188134565],
            [
                -5.2336415289458996e-17,
                0.7071067811865471,
                0.707106781186548,
            ],
            [
                -2.2204460492502968e-16,
                -0.707106781186548,
                0.7071067811865471,
            ],
            0.9999999999999997,
            [-0.05571189221297869, 4.342769613832385],
            [0.5417213142594814, 12.627793134644703],
        ),
    ]
}

/// Row PF1585: w4 and w5, the 17118 wedges 4 and 5 (w1's pair turned about the target),
/// whose groove extents hold the seam with the node P a rounding (2e-14) before it, at a knot
/// of the field side's pieces: the node's two branches cross the seam's piece edge 7.8e-6
/// apart, either side of the knot, so on two segments of that edge. The port at the same
/// bits over the port's own segment is the match. Each traces in either order to the same
/// curves, certified to the intersection, with no owed proof: w4's branches within the
/// coincidence (both accuracies and the resolution, as w3's: the node's chords, 6.6e-5),
/// w5's longer branch to 1.84e-4, twice it (the bound the edge records)
/// (`sampled` asserts it), and the groove's extent moved a period on gives the same.
#[test]
fn w4_and_w5_trace_in_either_order() {
    for (name, pair, acc, bound) in [
        ("w4", w4(), [4e-5, 4.000000006444039e-5], 9e-5),
        ("w5", w5(), [4e-5, 4.0000000072896946e-5], 2e-4),
    ] {
        let [x, y] = [false, true].map(|swap| sampled(pair.clone(), acc, swap));
        assert!(!x.branches.is_empty(), "{name}: {x:?}");
        assert_eq!(end_points(&x), end_points(&y), "{name}");
        for b in x.branches.iter().chain(&y.branches) {
            assert!(
                matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= bound),
                "{name}: {:?}",
                b.certificate
            );
        }
        let [(a, ea), (b, eb)] = pair;
        let tau = core::f64::consts::TAU;
        let moved = Extent2d::from_corners(
            Point2::new(eb.min().x + tau, eb.min().y),
            Point2::new(eb.max().x + tau, eb.max().y),
        )
        .unwrap();
        let z = sampled([(a, ea), (b, moved)], acc, false);
        assert_eq!(z.branches.len(), x.branches.len(), "{name}: moved a period");
    }
}
