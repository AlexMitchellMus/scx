// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §1.2, §1.3, §2, SK1).
//! The sketch constraint residuals, written once over a scalar ring and evaluated in `f64`,
//! in intervals ([`Ivl`](scx_num::interval::Ivl)) and in the gradient dual [`Grad`].
//!
//! - [`Grad`] is a value and its gradient in `N` variables (forward-mode differentiation),
//!   with `fmath` values and exact derivative rules: no small-value cut-offs. Where the
//!   derivative does not exist the rule says so (a NaN derivative, refused by the residuals
//!   as [`ResidualError::Unrepresentable`]) and the residuals that can reach such a point
//!   decide it first and return a typed [`Degenerate`].
//! - [`Scalar`] is the ring the residuals take: [`Elem`](scx_num::trig::Elem) plus the value
//!   bounds that exact decisions need and a scaled 3-D length.
//! - [`residual`] holds the residual library (research 79 §1.3), [`operand`] the helpers that
//!   build a residual's operands from frames.
//!
//! Every residual returns `Result`: coincident line points, collinear circle points and a zero
//! vector are decided exactly on the operands' values (when the operands are points, not
//! ranges) and give [`Degenerate`], never NaN. On ranges the decisions are skipped and the
//! enclosure stays sound (a division by a range holding zero is the whole line).

mod error;
mod grad;
pub mod operand;
pub mod residual;
mod scalar;

pub use error::{Degenerate, ResidualError, SeedOutOfRange};
pub use grad::Grad;
pub use scalar::Scalar;
