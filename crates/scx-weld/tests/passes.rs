// Written for solidcorex. Apache-2.0.
//! A fillet bead laid in passes: straight prisms along the joint, each cut to the finished
//! bead by a Boolean, so that a pass ends as the bead does and the passes add up to it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{Bead, BeadEnd, BeadRun, Crown, Joint, Legs, bead};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn line(start: Point2, end: Point2) -> Segment {
    Segment::Line { start, end }
}

/// The prism over the loop `sides`, from `z0` to `z1`.
fn prism(sides: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    with(Proofs::Prove, |cx| {
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), cx)
            .unwrap()
            .body
    })
}

/// The bead of two legs `leg` in a corner of `alpha` along z from 0 to `length`, the floor
/// along +x.
fn weld(alpha: f64, leg: f64, length: f64, crown: Crown, ends: [BeadEnd; 2]) -> Bead {
    let (reach, thick) = (4.0 * leg, leg);
    let (s, c) = fmath::sin_cos(alpha);
    let (hs, hc) = fmath::sin_cos(0.5 * alpha);
    let at = [
        (0.0, 0.0),
        (reach, 0.0),
        (reach, -thick),
        (-2.0 * reach * hc, -2.0 * reach * hs),
        (reach * c - thick * s, reach * s + thick * c),
        (reach * c, reach * s),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let sides = (0..6).map(|i| line(at[i], at[(i + 1) % 6])).collect();
    let body = prism(sides, 0.0, length);
    let edge = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && [e.start().point(), e.end().point()]
                .iter()
                .all(|q| fmath::hypot(q.x, q.y) < 1e-9)
        })
        .unwrap()
        .id();
    let joint = Joint {
        edge,
        legs: Legs::Distances([mm(leg); 2]),
        along: None,
        across: None,
    };
    let run = BeadRun::new(&[(0.0, 1.0)], ends).unwrap();
    with(Proofs::Prove, |cx| {
        bead(&body, joint, crown, &run, cx).unwrap()
    })
}

fn volume(b: &Brep) -> f64 {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-10).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// What lids the root pass.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Lid {
    /// The flat between the middles of the legs.
    Flat,
    /// The circle's arc about the edge as far as that flat stands.
    Arc,
    /// The ellipse through the ends of the layer under that flat and through their images
    /// at the root, its axes the bisector and across it.
    Ellipse,
}

/// The bead's section and how it is parted into a root pass and the layer over it in two,
/// parted along the corner's bisector, in polar form about the joint's edge.
#[derive(Clone, Copy)]
struct Layout {
    alpha: f64,
    leg: f64,
    /// The crown's sagitta: above zero convex, below concave.
    bow: f64,
    lid: Lid,
    /// How far the upper passes stand out past the crown, a share of the section; zero for
    /// passes drawn flush with it.
    over: f64,
}

impl Layout {
    /// How far the chord between the toes stands from the edge.
    fn chord_at(self) -> f64 {
        self.leg * fmath::cos(0.5 * self.alpha)
    }

    /// The point `r` from the edge at `turn` from the floor.
    fn at(r: f64, turn: f64) -> Point2 {
        let (s, c) = fmath::sin_cos(turn);
        Point2::new(r * c, r * s)
    }

    /// The crown's circle: how far its centre stands from the edge along the bisector, and
    /// its radius.
    fn circle(self) -> (f64, f64) {
        let half = self.leg * fmath::sin(0.5 * self.alpha);
        let h = self.bow.abs();
        let r = (half * half + h * h) / (2.0 * h);
        let apex = self.chord_at() + self.bow;
        (if self.bow > 0.0 { apex - r } else { apex + r }, r)
    }

    /// How far the crown stands from the edge at `turn` from the bisector.
    fn crown(self, turn: f64) -> f64 {
        let (s, c) = fmath::sin_cos(turn);
        if self.bow == 0.0 {
            return self.chord_at() / c;
        }
        let (d, r) = self.circle();
        let root = (r * r - d * d * s * s).sqrt();
        d * c + if self.bow > 0.0 { root } else { -root }
    }

    /// The lid's ellipse: how far its centre stands from the edge along the bisector, its
    /// semi-axis along the bisector and the one across it.
    fn ellipse(self) -> [f64; 3] {
        let (centre, root2) = (0.25 * self.chord_at(), core::f64::consts::SQRT_2);
        let across = 0.5 * self.leg * fmath::sin(0.5 * self.alpha);
        [centre, root2 * centre, root2 * across]
    }

    /// How far the root pass's lid stands from the edge at `turn` from the bisector.
    fn lid(self, turn: f64) -> f64 {
        let half = 0.5 * self.chord_at();
        let (s, c) = fmath::sin_cos(turn);
        match self.lid {
            Lid::Flat => half / c,
            Lid::Arc => half,
            Lid::Ellipse => {
                // (r s / q)^2 + ((r c - d) / p)^2 = 1
                let [d, p, q] = self.ellipse();
                let a = s * s / (q * q) + c * c / (p * p);
                let b = d * c / (p * p);
                (b + (b * b - a * (d * d / (p * p) - 1.0)).sqrt()) / a
            }
        }
    }

    fn passes(self) -> [Vec<Segment>; 3] {
        let (a, mid) = (self.alpha, 0.5 * self.alpha);
        let o = Point2::new(0.0, 0.0);
        let lid = [(-mid, 0.0), (0.0, mid), (mid, a)].map(|(t, at)| Self::at(self.lid(t), at));
        let out = 1.0 + self.over;
        let top = [(self.leg, 0.0), (self.crown(0.0), mid), (self.leg, a)]
            .map(|(r, at)| Self::at(r * out, at));
        let under = |i: usize, j: usize| {
            let (start, end) = (lid[i], lid[j]);
            let sense = if i < j {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            match self.lid {
                Lid::Flat => line(start, end),
                Lid::Arc => Segment::Arc {
                    centre: o,
                    start,
                    end,
                    sense,
                },
                Lid::Ellipse => {
                    let [d, p, q] = self.ellipse();
                    Segment::Ellipse {
                        centre: Self::at(d, mid),
                        major: Self::at(p, mid).to_vec(),
                        ratio: q / p,
                        start,
                        end,
                        sense,
                    }
                }
            }
        };
        let above = |i: usize, j: usize| {
            if self.bow == 0.0 || self.over > 0.0 {
                return line(top[i], top[j]);
            }
            Segment::Arc {
                centre: Self::at(self.circle().0, mid),
                start: top[i],
                end: top[j],
                sense: if self.bow > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            }
        };
        let root = vec![line(o, lid[0]), under(0, 2), line(lid[2], o)];
        [
            root,
            vec![
                line(lid[0], top[0]),
                above(0, 1),
                line(top[1], lid[1]),
                under(1, 0),
            ],
            vec![
                line(lid[1], top[1]),
                above(1, 2),
                line(top[2], lid[2]),
                under(2, 1),
            ],
        ]
    }

    /// The areas of the three passes in the section shrunk to `share` about the edge.
    fn areas(self, share: f64) -> [f64; 3] {
        const N: u32 = 200;
        let step = 0.5 * self.alpha / f64::from(N);
        let (mut root, mut upper) = (0.0, 0.0);
        for i in 0..N {
            let turn = (f64::from(i) + 0.5) * step;
            let (r, k) = (share * self.crown(turn), self.lid(turn));
            let low = r.min(k);
            root += low * low * step;
            upper += 0.5 * (r * r - low * low) * step;
        }
        [root, upper, upper]
    }

    /// How long a shaped end's zone is: as the section is high from the edge along the
    /// bisector (tapered), as far as it reaches from the edge (rounded).
    fn zone(self, end: BeadEnd) -> f64 {
        let high = self.chord_at() + self.bow.max(0.0);
        match end {
            BeadEnd::Square => 0.0,
            BeadEnd::Taper => high,
            BeadEnd::Round => high.max(self.leg),
        }
    }

    /// The passes' volumes in the bead of `length`: the whole section between the ends'
    /// zones, and over a zone the section shrunk by the end's law, `x` tapered and
    /// `sqrt(x (2 - x))` rounded, `x` the share of the zone from the tip.
    fn volumes(self, length: f64, ends: [BeadEnd; 2]) -> [f64; 3] {
        const N: u32 = 400;
        let straight = length - ends.map(|e| self.zone(e)).iter().sum::<f64>();
        let mut out = self.areas(1.0).map(|a| a * straight);
        for end in ends {
            for i in 0..N {
                let t = FRAC_PI_2 * (f64::from(i) + 0.5) / f64::from(N);
                let (s, c) = fmath::sin_cos(t);
                // x = 1 - cos t: rounded, the share is sin t
                let dz = self.zone(end) * s * FRAC_PI_2 / f64::from(N);
                let share = match end {
                    BeadEnd::Square => continue,
                    BeadEnd::Taper => 1.0 - c,
                    BeadEnd::Round => s,
                };
                for (v, a) in out.iter_mut().zip(self.areas(share)) {
                    *v += a * dz;
                }
            }
        }
        out
    }
}

fn checked(
    got: Result<scx_brep::op::Done<scx_boolean::NoItems>, scx_boolean::BooleanError>,
    cx: &mut Cx<'_>,
) -> Result<f64, String> {
    let d = got.map_err(|e| format!("REFUSED {e}"))?;
    let class = scx_check::check(&d.body, cx, Scope::Full).map(|r| r.class);
    match class {
        Ok(Class::Solid) => Ok(volume(&d.body)),
        other => Err(format!("CLASS {other:?} volume {}", volume(&d.body))),
    }
}

/// `body` with each round wall written as a net.
fn netted(body: &Brep) -> Brep {
    let nets: Vec<_> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Nurbs(_)))
        .map(|f| {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(net)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in nets {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

const BOTH: [BeadEnd; 2] = [BeadEnd::Round; 2];
const ONE_TAPERED: [BeadEnd; 2] = [BeadEnd::Round, BeadEnd::Taper];

/// The bead of `length` with its section and crown as `l` says, in three passes that stand
/// `past` out of each end: each pass the bead's share of the section and of its ends, by both
/// orders and in both proof modes, the three together the bead; and what the pass and the
/// bead are less each other and together. The allowances are relative: a pass within a thousandth of
/// its own volume by the section and the ends' laws (the shaped ends are fitted to 0.01), and the sums
/// within a millionth of the bead's volume. With `nets`, the same with the passes' round walls as nets.
fn laid(l: Layout, length: f64, ends: [BeadEnd; 2], past: f64, nets: bool) {
    let crown = match l.bow {
        b if b > 0.0 => Crown::Convex(mm(b)),
        b if b < 0.0 => Crown::Concave(mm(-b)),
        _ => Crown::Flat,
    };
    let whole = weld(l.alpha, l.leg, length, crown, ends).done.body;
    let all = volume(&whole);
    let want = l.volumes(length, ends);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut sum = 0.0;
        for (k, at) in l.passes().into_iter().enumerate() {
            let drawn = prism(at, -past, length + past);
            let long = if nets { netted(&drawn) } else { drawn };
            let own = volume(&long);
            let run = |a: &Brep, b: &Brep, op| {
                with(proofs, |cx| {
                    let d = boolean(a, b, op, cx);
                    checked(d, cx)
                })
                .unwrap_or_else(|e| panic!("pass {k} {op:?} {proofs:?}: {e}"))
            };
            let v = run(&long, &whole, BooleanOp::Intersect);
            // the bead's shaped ends are fitted to 0.01
            assert!(
                (v - want[k]).abs() <= 1e-3 * want[k],
                "pass {k}: {v}, {}",
                want[k]
            );
            sum += v;
            for (got, want) in [
                (run(&whole, &long, BooleanOp::Intersect), v),
                (run(&long, &whole, BooleanOp::Subtract), own - v),
                (run(&whole, &long, BooleanOp::Subtract), all - v),
                (run(&long, &whole, BooleanOp::Union), all + own - v),
            ] {
                assert!((got - want).abs() <= 1e-6 * all, "pass {k}: {got}, {want}");
            }
        }
        assert!((sum - all).abs() <= 1e-6 * all, "{sum} of {all}");
    }
}

/// The section of a bead in a corner of `degrees`.
fn section(degrees: f64, leg: f64, bow: f64, lid: Lid, over: f64) -> Layout {
    Layout {
        alpha: degrees * core::f64::consts::PI / 180.0,
        leg,
        bow,
        lid,
        over,
    }
}

#[test]
fn a_flat_bead_with_rounded_ends_in_flush_passes() {
    laid(
        section(90.0, 12.0, 0.0, Lid::Flat, 0.0),
        120.0,
        BOTH,
        5.0,
        false,
    );
}

#[test]
fn a_small_flat_bead_in_a_wide_corner_with_a_tapered_end() {
    laid(
        section(120.0, 5.0, 0.0, Lid::Ellipse, 0.0),
        40.0,
        ONE_TAPERED,
        5.0,
        false,
    );
}

#[test]
fn a_convex_bead_in_flush_passes_under_an_arc() {
    laid(
        section(90.0, 5.0, 0.5, Lid::Arc, 0.0),
        40.0,
        BOTH,
        5.0,
        false,
    );
}

#[test]
fn a_convex_bead_in_a_sharp_corner_in_passes_standing_proud() {
    laid(
        section(60.0, 12.0, 1.2, Lid::Arc, 0.25),
        120.0,
        ONE_TAPERED,
        5.0,
        false,
    );
}

#[test]
fn a_concave_bead_in_a_sharp_corner_in_flush_passes() {
    laid(
        section(60.0, 5.0, -0.5, Lid::Ellipse, 0.0),
        40.0,
        BOTH,
        5.0,
        false,
    );
}

#[test]
fn a_concave_bead_in_a_wide_corner_in_flush_passes() {
    laid(
        section(120.0, 5.0, -0.5, Lid::Flat, 0.0),
        40.0,
        BOTH,
        5.0,
        false,
    );
}

/// An edge of the root pass goes past the side of the bead's rounded end, a net, by a little
/// over the 0.01 that the end's edges are recorded to.
#[test]
fn a_concave_bead_in_a_wide_corner_in_flush_passes_under_an_arc() {
    laid(
        section(120.0, 5.0, -0.5, Lid::Arc, 0.0),
        40.0,
        BOTH,
        5.0,
        false,
    );
}

#[test]
fn passes_with_their_round_walls_as_nets() {
    laid(
        section(90.0, 5.0, 0.5, Lid::Ellipse, 0.0),
        40.0,
        BOTH,
        5.0,
        true,
    );
}
