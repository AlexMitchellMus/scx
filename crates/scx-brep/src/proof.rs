// Written for solidcorex. Apache-2.0.
//! What a body contract proved about a finished body, kept on it (research 74 CF7, CF7b):
//! [`ContractProof`], read with [`Brep::contract_proof`] and kept with
//! [`Brep::keep_contract_proof`].
//!
//! scx-check's `contract` and `contract_since` keep one on each body they prove, and
//! `contract_since` reads its base's to prove only what an edit touched. The type lives here,
//! below scx-check, because the body holds it; it is plain data, so the body's cell is typed
//! rather than a `dyn Any` slot.
//!
//! **Who keeps one.** A kept proof is trusted: `contract_since` does not read again the
//! records an edit left alone. So [`Brep::keep_contract_proof`] is a disallowed method in
//! the workspace's `clippy.toml`, allowed only where scx-check's contract keeps what it has
//! just proved (and in the tests that forge one on purpose).

use std::collections::BTreeMap;

use scx_num::interval::Ivl;

use crate::brep::Brep;
use crate::id::ShellId;

/// What a body contract does with an edge of more than two fins (a body meeting itself along
/// a line, D5), and with a vertex whose faces are in more than one piece. scx-check's
/// `contract` documents each case; scx-check re-exports this type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Contacts {
    /// Refuse an edge of more than two fins.
    #[default]
    Refused,
    /// Admit an edge whose fins are in strict radial order with solid and void sectors by
    /// turns; refuse any other.
    Radial,
    /// As [`Contacts::Refused`], and refuse a vertex whose faces are in more than one piece
    /// (two solids touching at a corner): the body is a manifold at every vertex too.
    Manifold,
}

/// What a body contract proved of a body: the contacts it was proved under, and an
/// enclosure of each shell's signed volume (the true volume lies in it, and it excludes zero
/// for every shell of a proved body).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ContractProof {
    /// The contacts the body was proved under.
    pub contacts: Contacts,
    /// Each shell's signed volume, enclosed.
    pub shells: BTreeMap<ShellId, Ivl>,
}

impl ContractProof {
    /// The proof of a body proved under `contacts` with these shell volumes.
    #[must_use]
    pub const fn new(contacts: Contacts, shells: BTreeMap<ShellId, Ivl>) -> Self {
        Self { contacts, shells }
    }
}

impl Brep {
    /// The proof a body contract kept about this body, if one was kept.
    ///
    /// It lives in the body cells: made empty by `finish` and `compact`, shared by the
    /// body's clones (which share its tables, so it holds for them), emptied by
    /// [`Brep::shed_cells`], and never read by a content compare or written to a file. It is
    /// kept beside the body, not derived from it, so two bodies with the same content may
    /// hold different proofs (or none).
    #[must_use]
    pub fn contract_proof(&self) -> Option<&ContractProof> {
        self.proof_cell().get()
    }

    /// Keeps `proof` about this body ([`Brep::contract_proof`]); the first kept stays.
    ///
    /// Only a body contract that has just proved this body may call it (module doc): the
    /// workspace's `clippy.toml` disallows it elsewhere.
    ///
    /// # Errors
    ///
    /// `proof`, given back, when one is already kept.
    pub fn keep_contract_proof(&self, proof: ContractProof) -> Result<(), ContractProof> {
        self.proof_cell().set(proof)
    }
}
