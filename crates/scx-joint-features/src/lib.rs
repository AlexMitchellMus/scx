// Written for solidcorex. Apache-2.0.
//! Joinery features: the cuts that let parts made separately fit together.
//!
//! - [`dogbone`] relieves a pocket's inside corners, so that a square tab seats in a slot
//!   cut by a round tool (PT1200).
//! - [`finger_joint`] cuts meshing fingers where two plates cross (PT1201).
//!
//! Both features are built on the `scx-features` frame. Each one checks its [`Params`]
//! and computes where its tools go. It then cuts them in one n-ary Boolean and leaves
//! through `exit_since`, so the result is proved, its changes are listed, and its failures
//! carry a typed cause.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `solidcore::dogbone`, `solidcore_ops::dogbone` | [`dogbone`] (module `dogbone`) |
//! | `solidcore::finger_joint`, `solidcore_ops::finger_joint` | [`finger_joint`] (module `finger_joint`) |
//!
//! [`Params`]: scx_features::Params

mod dogbone;
mod finger_joint;

pub use dogbone::{
    AXIS_TOLERANCE, Corner, Dogbone, DogboneCause, DogboneError, DogboneSkip, MAX_PICKS, MAX_SIZE,
    Pick, Side, Style, Why, dogbone,
};
pub use finger_joint::{
    FingerCause, FingerError, FingerJoint, Jointed, MAX_FINGERS, Plate, finger_joint,
};
