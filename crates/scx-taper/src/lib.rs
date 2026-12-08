// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: tapered extrusion (research 78 §5, tasks TA1-TA5).
//!
//! [`extrude`] sweeps a planar region of lines and arcs along its frame's z axis while every
//! wall leans by one angle: a line's wall is a plane, an arc's a cone about the vertical
//! through its centre. The walls' sections at each height are the region's exact offset
//! (`scx_planar::offset`, TA1), which also gives the first height where the section changes
//! shape. A section that shrinks to a point or a segment there closes the solid (an apex or
//! a ridge); any other change before the span's end is refused where it happens.
//!
//! A region with ellipse arcs or cubics (`TA3b`) gives each of those a drafted wall
//! (`scx_surface::DraftWall`, its fold checked), keeps lines' planes and arcs' cones, and
//! joins them by straight seams at smooth joints and line meets; it is built only when its
//! walls are proved apart up to the end, with no apex, ridge or other event.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `create_taper_extrude(.., draft_deg, end_caps: i32, normal: &mut Vec3)`, `OffsetCornerType` | [`extrude`]`(region, frame, span, `[`Taper`]`, doc)`, [`Corner`] |
//! | the angle in degrees at the ops edge, radians in the kernel, two limits (`PI/2 - 1e-6`, `FRAC_PI_2 - 1e-3`), 90° to 180° read as a tangent (DOC-5) | radians, one rule: `|angle| < 90°`, [`TaperRefusal::AngleOutOfRange`] outside |
//! | wall closings found by 64 section steps and 100 halvings | TA1's closed-form roots, certified |
//! | conic seams with rational quartic pcurves | the SSI's analytic plane sections, with `OnChart` pcurves from `exact_loops` |
//! | a ridge at the span's end refused (`WallCloses`) | built: the closing is the same solid at its height |
//! | draft 0 routed to the linear sweep (`extrude`'s `draft != 0.0`) | the same: angle 0 is [`scx_make::extrude`] |
//! | the surface-intersection fallback for corners the exact walls cannot close | none: refused by name |

mod error;
mod extrude;
mod footed;
mod writer;

pub use error::{TaperDefect, TaperError, TaperRefusal, TaperUnsupported};
pub use extrude::{SQUARE_COS, Taper, TaperFaces, extrude, span_along};
pub use footed::{FootedError, FootedFaces, extrude_footed};
pub use scx_make::Span;
pub use scx_planar::Corner;
