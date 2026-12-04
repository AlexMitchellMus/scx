// Written for solidcorex. Apache-2.0.
//! A rim asked alone where it runs on tangentially into an edge that turns into its top (row
//! `PF936`): the blend runs on past the vertex, its top rail until the turning edge meets it and
//! its wall rail onto the round side, which ends it.
//!
//! A bar 10 high and 20 wide whose left end is the half round of radius `R = 10` about
//! `(-25, 0)`, alone or joined with a post of the same radius at `(25, 0)`: the slot of the
//! pin's #24691. Past `x = -25` the rim's blend is cut off by the cylinder: at `y` the part
//! reaches `sqrt(R² - y²)` further, so what comes off is the section along the rim and
//! `∫ depth(y) sqrt(R² - y²) dy` over the section's width past it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerKind, EndKind, GeomError, InsertError, RollWhy,
    Size, blend_with,
};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 10.0;

const KINDS: [Section; 2] = [Section::Chord, Section::Circle];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` in a context of its own.
fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn extrude(segs: Vec<Segment>, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(height));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    within(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The bar from `x = -25` to `x = -25 + length`, its left end the half round.
fn bar(length: f64) -> Brep {
    let q = Point2::new;
    let x = length - 25.0;
    extrude(
        vec![
            Segment::line(q(-25.0, -R), q(x, -R)),
            Segment::line(q(x, -R), q(x, R)),
            Segment::line(q(x, R), q(-25.0, R)),
            Segment::arc(q(-25.0, 0.0), q(-25.0, R), q(-25.0, -R), Sense::Forward),
        ],
        R,
    )
}

/// The slot: the bar joined with a post whose own seam is at `seam` from its axis.
fn slot(seam: Point2) -> Brep {
    let c = Point2::new(25.0, 0.0);
    let (a, b) = (c + seam.to_vec(), c - seam.to_vec());
    let post = extrude(
        vec![
            Segment::arc(c, a, b, Sense::Forward),
            Segment::arc(c, b, a, Sense::Forward),
        ],
        2.0 * R,
    );
    joined(&bar(50.0), &post, BooleanOp::Union)
}

/// The slot with the post's wall in two faces, cut where the bar's sides meet it.
fn halves() -> Brep {
    let q = Point2::new;
    let c = [q(25.0, -15.0), q(60.0, -15.0), q(60.0, 15.0), q(25.0, 15.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let half = extrude(outline.collect(), 25.0);
    within(|cx| imprint(&slot(q(0.0, R)), &half, Imprint::Edges, cx))
        .unwrap()
        .body
}

fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body.edges().find(|e| off(*e) < 1e-6);
    e.unwrap_or_else(|| panic!("no edge at {at:?}")).id()
}

fn blend(body: &Brep, at: Point3, section: Section, d: f64) -> Result<Blended, InsertError> {
    let size = match section {
        Section::Circle => Size::Radius(mm(d)),
        _ => Size::Chamfer(Chamfer::Equal(mm(d))),
    };
    let ask = BlendAsk {
        edges: vec![edge_at(body, at)],
        size,
        section,
    };
    within(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
}

fn mass(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// `f` integrated over `[a, b]` by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The area of the section off a square rim.
fn area(section: Section, d: f64) -> f64 {
    match section {
        Section::Circle => (1.0 - FRAC_PI_4) * d * d,
        _ => 0.5 * d * d,
    }
}

/// What comes off past the vertex where the end's arc through it is centred `c` inside it: at
/// `y` the part reaches `sqrt(R² + c² - y²) - c` further, and `y = R sin t`.
fn past(section: Section, d: f64, c: f64) -> f64 {
    let depth = |y: f64| {
        let into = y - (R - d);
        match section {
            Section::Circle => d - (d * d - into * into).max(0.0).sqrt(),
            _ => into,
        }
    };
    simpson(
        |t| {
            let (y, dy) = (R * fmath::sin(t), R * fmath::cos(t));
            depth(y) * ((dy * dy + c * c).sqrt() - c) * dy
        },
        fmath::asin((R - d) / R),
        FRAC_PI_2,
    )
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The blend of the edge at `at` takes off `off` of `body`: a solid under the contract, of the
/// expected counts, Sampled only where `sampled` says so (a round of 0.1's end ribs).
fn judge(
    name: &str,
    body: &Brep,
    (at, section, d): (Point3, Section, f64),
    expected: (usize, usize, usize),
    off: f64,
    sampled: usize,
) {
    let out = blend(body, at, section, d).unwrap().done.body;
    let name = format!("{name} {section:?} {d}");
    within(|cx| {
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
    });
    assert_eq!(sampled_warnings(&out).len(), sampled, "{name}");
    assert_eq!(counts(&out), expected, "{name}");
    let (v, got) = (mass(body), mass(&out));
    assert!(
        (v - got - off).abs() < 1e-10 * v,
        "{name}: {got}, {v} - {off}"
    );
}

/// Whether the blend is refused as running out, at the plan or where the rail is cut.
fn runs_out(body: &Brep, at: Point3, section: Section, d: f64) -> bool {
    matches!(
        blend(body, at, section, d),
        Err(InsertError::Geom {
            cause: GeomError::RunOut { .. },
            ..
        } | InsertError::Corner {
            kind: CornerKind::End(EndKind::RunsOut),
            ..
        })
    )
}

const RIMS: [Point3; 2] = [Point3::new(0.0, R, R), Point3::new(0.0, -R, R)];

/// The sizes, and how many of a round's end ribs on a tangent side are Sampled there
/// (`Owed::RibTangentEnd`): only those of 0.1.
const SIZES: [(f64, usize); 4] = [(0.1, 1), (0.5, 0), (1.0, 0), (3.0, 0)];

fn ribs(section: Section, sampled: usize) -> usize {
    if section == Section::Circle {
        sampled
    } else {
        0
    }
}

/// The bar's rims, each alone. The pin builds them with these counts and volumes.
#[test]
fn a_rim_runs_on_past_a_tangent_side_and_out_at_the_round_end() {
    let body = bar(50.0);
    for at in RIMS {
        for (d, sampled) in SIZES {
            for k in KINDS {
                let off = 50.0 * area(k, d) + past(k, d, 0.0);
                judge("bar", &body, (at, k, d), (7, 15, 10), off, ribs(k, sampled));
            }
        }
    }
}

/// The slot's rims, each alone: the post cuts off as much at the one end as runs on at the
/// other, so the section over 50 comes off. The post's seam away from the rim's cusp stays;
/// at the cusp it is turned away (`seam_pieces`) to where nothing else ends, so it has a
/// vertex of its own on the foot that the pin, leaving it at the cusp, does not. The pin refuses
/// the rim at `y = -R` with the seam there (`bug:rim-refused-where-seam-is-at-its-cusp`).
#[test]
fn a_slots_rim_runs_out_wherever_the_posts_seam_is() {
    let q = Point2::new;
    for (name, body, seam) in [
        ("far", slot(q(R, 0.0)), None),
        ("-y", slot(q(0.0, -R)), Some(-R)),
        ("+y", slot(q(0.0, R)), Some(R)),
    ] {
        for at in RIMS {
            let expected = match seam {
                Some(y) if y * at.y < 0.0 => (8, 17, 11),
                _ => (8, 18, 12),
            };
            for (d, sampled) in SIZES {
                for k in KINDS {
                    let (off, sampled) = (50.0 * area(k, d), 2 * ribs(k, sampled));
                    judge(name, &body, (at, k, d), expected, off, sampled);
                }
            }
        }
    }
}

/// The same with the post's wall in two faces that meet at the cusps.
#[test]
fn a_slots_rim_runs_out_with_the_post_in_two_halves() {
    let body = halves();
    assert_eq!(counts(&body), (9, 17, 10));
    for at in RIMS {
        for (d, sampled) in SIZES {
            for k in KINDS {
                let (off, sampled) = (50.0 * area(k, d), 2 * ribs(k, sampled));
                judge("halves", &body, (at, k, d), (10, 20, 12), off, sampled);
            }
        }
    }
}

/// A blend is run on as far past the vertex as its edge is long. A size of 1 meets the round
/// end's rim `sqrt(19) = 4.3589` past it, so an edge of 4.37 is long enough and one of 4.35
/// is not. The pin builds down to 4.5 and refuses 4.3.
#[test]
fn a_rim_runs_on_at_most_its_own_length() {
    for k in KINDS {
        for length in [20.0, 8.6, 5.0, 4.37] {
            let at = Point3::new(0.5 * length - 25.0, R, R);
            let off = length * area(k, 1.0) + past(k, 1.0, 0.0);
            let body = bar(length);
            judge("short", &body, (at, k, 1.0), (7, 15, 10), off, 0);
        }
        for length in [4.35, 3.0] {
            let at = Point3::new(0.5 * length - 25.0, R, R);
            assert!(runs_out(&bar(length), at, k, 1.0), "{length} {k:?}");
        }
    }
}

/// Not tangent: the end's arc is of a larger circle about `(2, 0)`, so the rim turns a little
/// at `x = 0`. The rails cross onto the round side plainly and the blend ends there, as it did.
#[test]
fn a_rim_that_turns_at_the_vertex_ends_as_it_did() {
    let q = Point2::new;
    let body = extrude(
        vec![
            Segment::line(q(0.0, -R), q(25.0, -R)),
            Segment::line(q(25.0, -R), q(25.0, R)),
            Segment::line(q(25.0, R), q(0.0, R)),
            Segment::arc(q(2.0, 0.0), q(0.0, R), q(0.0, -R), Sense::Forward),
        ],
        R,
    );
    for k in KINDS {
        let off = 25.0 * area(k, 1.0) + past(k, 1.0, 2.0);
        let at = Point3::new(12.5, R, R);
        judge("turned", &body, (at, k, 1.0), (7, 15, 10), off, 0);
    }
}

/// Not of the rim's convexity: a square bar's rim runs on into the foot of a post, which is
/// concave. The post covers the end of the blend, as it did.
#[test]
fn a_rim_that_runs_on_into_a_concave_edge_ends_as_it_did() {
    let q = Point2::new;
    let c = q(25.0, 0.0);
    let square = [q(-25.0, -R), q(25.0, -R), q(25.0, R), q(-25.0, R)];
    let outline = (0..4).map(|i| Segment::line(square[i], square[(i + 1) % 4]));
    let post = vec![
        Segment::arc(c, q(35.0, 0.0), q(15.0, 0.0), Sense::Forward),
        Segment::arc(c, q(15.0, 0.0), q(35.0, 0.0), Sense::Forward),
    ];
    let body = joined(
        &extrude(outline.collect(), R),
        &extrude(post, 2.0 * R),
        BooleanOp::Union,
    );
    for k in KINDS {
        let off = 50.0 * area(k, 1.0) - past(k, 1.0, 0.0);
        judge("post", &body, (RIMS[0], k, 1.0), (8, 18, 12), off, 0);
    }
}

/// No face shared: past the vertex the bar's top bends down, tangent there, so the rim and the
/// edge that continues it have neither top nor side in common. The blend is capped at the
/// vertex, as it was: its section over its edge comes off.
#[test]
fn a_rim_that_runs_on_between_other_faces_ends_as_it_did() {
    let q = Point2::new;
    let doc = Document::default();
    // the bar's outline from the front, its top an arc of radius 30 past `x = -25`
    let end = q(-25.0 - 500f64.sqrt(), 0.0);
    let front = vec![
        Segment::line(end, q(25.0, 0.0)),
        Segment::line(q(25.0, 0.0), q(25.0, R)),
        Segment::line(q(25.0, R), q(-25.0, R)),
        Segment::arc(q(-25.0, -20.0), q(-25.0, R), end, Sense::Forward),
    ];
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 20.0, 0.0), -y, x).unwrap();
    let region = Region::new(front, vec![], doc.resolution()).unwrap();
    let front = made::extrude(&region, &frame, Span::new(mm(0.0), mm(40.0)), &doc).unwrap();
    let body = joined(&bar(50.0), &front.body, BooleanOp::Intersect);
    assert_eq!(counts(&body), (7, 13, 8));
    for k in KINDS {
        let off = 50.0 * area(k, 1.0);
        judge("bent", &body, (RIMS[0], k, 1.0), (9, 18, 11), off, 0);
    }
}

/// Turning away: the side widens past the vertex, so the arc that continues the rim turns away
/// from the top and the part goes on under the blend. The chamfer is refused at the smooth
/// vertex, as it was.
#[test]
fn a_rim_whose_part_widens_past_the_vertex_is_refused_as_it_was() {
    let q = Point2::new;
    let body = extrude(
        vec![
            Segment::line(q(-10.0, 0.0), q(25.0, 0.0)),
            Segment::line(q(25.0, 0.0), q(25.0, R)),
            Segment::line(q(25.0, R), q(0.0, R)),
            Segment::arc(q(0.0, 20.0), q(0.0, R), q(-10.0, 20.0), Sense::Reversed),
            Segment::line(q(-10.0, 20.0), q(-10.0, 0.0)),
        ],
        R,
    );
    let err = blend(&body, Point3::new(12.5, R, R), Section::Chord, 1.0).unwrap_err();
    let InsertError::Corner {
        vertex,
        kind: CornerKind::End(EndKind::AtSmooth { .. }),
    } = err
    else {
        panic!("{err:?}")
    };
    let at = body.vertex(vertex).unwrap().point();
    assert!((at - Point3::new(0.0, R, R)).length() < 1e-9, "{at:?}");
}

/// The upright of a box whose two top edges are rounded by 5 and 3, rounded itself: the top
/// edge it runs on into is an arc, tangent there. Past 5 - sqrt(21) = 0.417424 the round ends
/// on both top rounds, where the crease between them crosses it. Just past it the crease's old
/// end stands on the round to within the zone, and the two crossings beside it are one contact
/// at that resolution (row `PF947`).
///
/// What comes off is the corner outside the round's circle under the lower of the two top
/// rounds, integrated over the plan and again over the height; the two agree to 1e-9. A rib
/// is a cubic through 16 or 32 spans, and with 16 the volume is 2.7e-7 over. solidcore refuses
/// 0.4175 (`bug:round-refused-just-past-a-crease`) and makes an invalid body at 0.426 and 0.427
/// (`bug:round-over-a-crease-gets-a-sliver-face`).
#[test]
fn an_upright_round_runs_on_into_the_top_round() {
    let q = Point2::new;
    let c = [q(0.0, 0.0), q(60.0, 0.0), q(60.0, 40.0), q(0.0, 40.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let mut body = extrude(outline.collect(), 20.0);
    for (at, r) in [
        (Point3::new(30.0, 40.0, 20.0), 5.0),
        (Point3::new(60.0, 17.5, 20.0), 3.0),
    ] {
        body = blend(&body, at, Section::Circle, r).unwrap().done.body;
    }
    let at = Point3::new(60.0, 40.0, 7.5);
    for (r, off, sampled) in [
        (0.4175, 0.593_474_906, 2),
        (0.418, 0.594_916_426, 2),
        (0.4185, 0.596_359_730, 2),
        (0.419, 0.597_804_815, 2),
        (0.42, 0.600_700_334, 2),
        (0.426, 0.618_223_212, 2),
        (0.427, 0.621_168_661, 2),
        (0.45, 0.690_885_078, 2),
        (0.5, 0.855_509_157, 0),
    ] {
        let out = blend(&body, at, Section::Circle, r).unwrap().done.body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        assert_eq!(counts(&out), (9, 21, 14), "{r}");
        let owed: Vec<_> = sampled_warnings(&out).into_iter().map(|w| w.kind).collect();
        let tangent = WarningKind::Sampled {
            owed: Owed::RibTangentEnd,
        };
        assert_eq!(owed, vec![tangent; sampled], "{r}");
        let got = mass(&body) - mass(&out);
        assert!((got - off).abs() < 5e-7, "{r}: {got} {off}");
    }
    // the rib on the second top round is 7e-6 long, too short to make
    let err = blend(&body, at, Section::Circle, 0.41743).unwrap_err();
    let short = matches!(
        err,
        InsertError::Geom {
            cause: GeomError::RibTrace { .. },
            ..
        }
    );
    assert!(short, "0.41743: {err:?}");
    // the crease's old end is 8e-10 off the round, not told from a crossing
    let err = blend(&body, at, Section::Circle, 0.41745).unwrap_err();
    let cap = matches!(
        err,
        InsertError::Unrolled {
            why: RollWhy::Cap { .. },
            ..
        }
    );
    assert!(cap, "0.41745: {err:?}");
}
