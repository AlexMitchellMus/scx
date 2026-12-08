// Written for solidcorex. Apache-2.0.
//! A result checked as SolidCraft checks it.
//!
//! SolidCraft checks every result a feature keeps with [`scx_check::check`] at
//! [`Scope::Full`] (its `EachFeature` validation, the pin's `check(All)`), and reads the
//! findings by the swap's rule (ruled 12-06, PF1488):
//!
//! - a definite finding fails the result, as the pin's refused check fails the feature;
//! - [`Finding::VertexNotManifold`] alone passes, with a warning (the pin has no such test);
//! - what the check leaves undecided passes, with a warning naming it;
//! - a check that runs out of budget ([`CheckError::Exhausted`]) reads as undecided;
//! - a cancelled check is cancelled.
//!
//! [`verdict`] is that rule, so the rig's replay and SolidCraft read a result the same way.
//! The pin's exemption of a result that only inherits an operand's stored-curve faults
//! (SolidCraft's `validation::inherited`) is the caller's: [`Verdict::Fails`] lists the
//! failing kinds ([`kind`]) so a caller can compare them with its operands'.

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_check::{CheckError, Finding, Findings, Scope};

/// How a result reads by SolidCraft's rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Verdict {
    /// Nothing found, nothing undecided.
    Clean,
    /// Passes with a warning: `undecided` items left open, `non_manifold` vertices found (the
    /// only findings, if any), or the check ran out of budget (`exhausted`).
    Warned {
        /// Items the check left undecided.
        undecided: usize,
        /// [`Finding::VertexNotManifold`] findings, passed with a warning.
        non_manifold: usize,
        /// The check ran out of budget.
        exhausted: bool,
    },
    /// Fails: the kinds of the definite findings ([`kind`]), sorted, each once.
    Fails(Vec<String>),
}

impl Verdict {
    /// Whether SolidCraft keeps the result.
    #[must_use]
    pub const fn passes(&self) -> bool {
        !matches!(self, Self::Fails(_))
    }
}

/// `body` checked at [`Scope::Full`] under `cx`'s settings and read by SolidCraft's rule.
///
/// # Errors
///
/// [`CheckError::Cancelled`] when `cx.stop` is set. Running out of budget is not an error: it
/// reads as undecided ([`Verdict::Warned`]).
pub fn verdict(body: &Brep, cx: &mut Cx<'_>) -> Result<Verdict, CheckError> {
    match scx_check::check(body, cx, Scope::Full) {
        Ok(found) => Ok(read(&found)),
        Err(CheckError::Exhausted { .. }) => Ok(Verdict::Warned {
            undecided: 0,
            non_manifold: 0,
            exhausted: true,
        }),
        Err(e) => Err(e),
    }
}

/// `found` read by SolidCraft's rule.
#[must_use]
pub fn read(found: &Findings) -> Verdict {
    let non_manifold = found
        .list
        .iter()
        .filter(|f| matches!(f, Finding::VertexNotManifold { .. }))
        .count();
    let mut kinds: Vec<String> = found
        .list
        .iter()
        .filter(|f| !matches!(f, Finding::VertexNotManifold { .. }))
        .map(kind)
        .collect();
    kinds.sort();
    kinds.dedup();
    if !kinds.is_empty() {
        Verdict::Fails(kinds)
    } else if non_manifold == 0 && found.undecided.is_empty() {
        Verdict::Clean
    } else {
        Verdict::Warned {
            undecided: found.undecided.len(),
            non_manifold,
            exhausted: false,
        }
    }
}

/// A finding's kind, with no entity or value: its variant's name, and for a curve, trim or
/// surface shape the test it fails (`CurveShape:InnerPoles`, `TrimShape:Slow`,
/// `SurfaceFlaw:Point`). The same text on every run.
#[must_use]
pub fn kind(f: &Finding) -> String {
    match f {
        Finding::CurveShape { test, .. } => format!("CurveShape:{test:?}"),
        Finding::TrimShape { fault, .. } => format!("TrimShape:{fault:?}"),
        Finding::SurfaceFlaw { flaw, .. } => format!("SurfaceFlaw:{}", head(&format!("{flaw:?}"))),
        _ => head(&format!("{f:?}")).to_owned(),
    }
}

/// The variant name at the head of a `Debug` text.
fn head(text: &str) -> &str {
    let end = text
        .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .unwrap_or(text.len());
    &text[..end]
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::{EdgeId, ShellId, VertexId};
    use scx_curve::ShapeTest;

    #[test]
    fn a_kind_names_the_finding_and_its_test_with_no_entity() {
        let curve = Finding::CurveShape {
            edge: EdgeId::from_raw(9),
            test: ShapeTest::InnerPoles,
            at: 0.25,
        };
        assert_eq!(kind(&curve), "CurveShape:InnerPoles");
        let solid = Finding::NotSolid {
            shell: ShellId::from_raw(0),
        };
        assert_eq!(kind(&solid), "NotSolid");
        let pinched = Finding::VertexNotManifold {
            vertex: VertexId::from_raw(3),
            pieces: 2,
        };
        assert_eq!(kind(&pinched), "VertexNotManifold");
    }

    #[test]
    fn a_variant_name_is_read_up_to_its_fields() {
        assert_eq!(head("FacesCross { a: 1 }"), "FacesCross");
        assert_eq!(head("Point"), "Point");
        assert_eq!(head("InternalPole { axis: U }"), "InternalPole");
    }

    #[test]
    fn only_a_definite_finding_fails() {
        assert!(Verdict::Clean.passes());
        let warned = Verdict::Warned {
            undecided: 0,
            non_manifold: 1,
            exhausted: true,
        };
        assert!(warned.passes());
        assert!(!Verdict::Fails(vec!["NotSolid".into()]).passes());
    }
}
