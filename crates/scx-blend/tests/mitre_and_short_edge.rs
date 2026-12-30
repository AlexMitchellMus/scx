// Written for solidcorex. Apache-2.0.
//! Removed volumes from #2403. A round cut back to just one of the two cylinders can
//! still give a clean solid. On the short edge the planes of the original block extend
//! far beyond the ends of the radius law.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use crate::sc::b3::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, cylinder, edge_at, mm, union, vertex_at, vol};
use scx_blend::{BlendAsk, EdgeLaw, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::{LawRound, Measure, Section};

struct Corner {
    body: Brep,
    edge: EdgeId,
    from: VertexId,
    before: f64,
}

impl Corner {
    /// Pick the edge along X and start the law at its low-X end.
    fn new(body: Brep, [x, y, z]: [f64; 3], pick_x: f64) -> Self {
        Self {
            edge: edge_at(&body, [pick_x, y, z]),
            from: vertex_at(&body, [x, y, z]),
            before: vol(&body),
            body,
        }
    }

    fn law(&self, round: LawRound, radii: [f64; 2]) -> BlendAsk {
        let law = EdgeLaw::new(Measure::Radius, round, &radii.map(mm), self.from).unwrap();
        BlendAsk {
            edges: vec![self.edge],
            size: Size::law(law),
            section: Section::Circle,
        }
    }

    fn check(&self, proofs: Proofs, ask: BlendAsk, want: f64, tol: f64) -> Brep {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let case = format!("{proofs:?} {:?} on {} mm³", ask.size, self.before);
        let out = blend(&self.body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{case}: {e}"))
            .done
            .body;
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
        assert!(report.is_clean(), "{case}: {report:?}");
        scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
        let removed = self.before - vol(&out);
        assert!(
            (removed - want).abs() <= tol,
            "{case}: removed {removed} mm³, expected {want} ± {tol}"
        );
        out
    }
}

/// At depths u and v from the two planes the removed section runs from x = -28
/// to -sqrt(18² - (9 + max(u, v))²). Integrating to this limit switches cylinders
/// at u = v. The two rolling-ball integrals are quoted to five decimal places.
#[test]
fn round_and_chamfer_end_on_both_cylinders() {
    let stock = block([-25.0, 2.0, 2.0], [20.0, 11.0, 11.0]);
    let z = cylinder([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 18.0, 60.0);
    let y = cylinder([0.0, -30.0, 0.0], [0.0, 1.0, 0.0], 18.0, 60.0);
    let mitre = common(&common(&stock, &z), &y);
    let start = [-28.0, 9.0, 9.0];
    let c = Corner::new(union(&mitre, &block(start, [19.0; 3])), start, -20.0);
    assert!((c.before - 8_006.355_847_1).abs() <= 1e-6, "{}", c.before);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, want) in [(0.5, 0.671_499_2), (2.0, 11.031_710_7)] {
            c.check(proofs, round_ask(vec![c.edge], r), want, 1e-6);
        }
        for (radii, want) in [([1.0, 2.0], 6.596_50), ([3.0, 0.0], 7.841_09)] {
            c.check(proofs, c.law(LawRound::RollingBall, radii), want, 1e-5);
        }
        for (d, want) in [(1.0, 6.356_502_2), (2.0, 26.082_871_5), (3.0, 60.296_949_5)] {
            c.check(proofs, chamfer_ask(vec![c.edge], d), want, 1e-6);
        }
    }
}

fn short_edge() -> Corner {
    let stock = block([0.0; 3], [300.0; 3]);
    let tool = block([12.0, -10.0, -10.0], [320.0; 3]);
    Corner::new(cut(&stock, &tool), [0.0, 0.0, 300.0], 6.0)
}

#[test]
fn cross_sections_along_the_short_edge() {
    let c = short_edge();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for [a, b] in [[1.0, 2.0], [2.0, 1.0], [2.9, 3.0], [0.0, 3.0], [3.0, 0.0]] {
            // Integrate the square less its quarter disk along the linear radius law.
            let want = (1.0 - FRAC_PI_4) * 12.0 * (a * a + a * b + b * b) / 3.0;
            let out = c.check(proofs, c.law(LawRound::CrossSection, [a, b]), want, 1e-6);
            // Reversing the law preserves volume. Its feet tell the two directions apart.
            for (x, r) in [(0.0, a), (12.0, b)] {
                vertex_at(&out, [x, r, 300.0]);
                vertex_at(&out, [x, 0.0, 300.0 - r]);
            }
        }
    }
}

#[test]
fn rolling_ball_on_the_short_edge_and_a_cube() {
    let short = short_edge();
    let cube = Corner::new(block([0.0; 3], [12.0; 3]), [0.0, 0.0, 12.0], 6.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (radii, want) in [([1.0, 2.0], 5.995_134_6), ([0.0, 3.0], 7.571_315_3)] {
            for c in [&short, &cube] {
                c.check(proofs, c.law(LawRound::RollingBall, radii), want, 1e-6);
            }
        }
    }
}
