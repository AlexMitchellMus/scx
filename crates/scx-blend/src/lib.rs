// Written for solidcorex. Apache-2.0.
//! solidcorex layer 10: fillet and chamfer (research 80, tasks BL1-BL27).
//!
//! BL6, the trace: [`Chain::new`] reads a tangent-continuous run of edges, [`sides`] decides
//! which side of each face a ball rolls on from the geometry at the edge (the knife-edge
//! rule: first-order into-face directions, then normal curvature at a cusp, naming a smooth
//! or osculating edge), and [`trace`] marches a constant-size round's rails along each edge
//! by certified spans. Each step is decided before its span is solved, as the least of three
//! limits: the Hermite remainder from the station series' fourth coefficient meets the
//! tolerance, the spine turns at most an eighth of a radian, and the span's Krawczyk
//! contraction, measured over a short probe at the knot, stays near 0.15. Each span's box is
//! seeded with the sweep of its end stations' feet and proved with a form centred in the
//! spine's parameter. A span that is not certified is a typed error, never retried with a
//! smaller step (research 80 R11, R12). A span over the tolerance stands
//! with its certified bound reported. Each rail ends where it is proved to leave its face
//! (bracketed to the tolerance), at the chain's next edge, or where the spine runs out of
//! its reach past an open end (WR-609: twice the feet's distance plus the radius). Reads take
//! `&Brep`.
//!
//! `BL7a`, the intersector on analytic supports: [`leaves`] finds where each rail that ends on
//! its face's boundary crosses it, as a [`Leave`]: the boundary edge, the face across it (the
//! one the section meets at the rail's end), the crossing's spine parameter certified as the
//! unique root of the neighbour's implicit form along the rail by interval Newton, and the
//! crossing's point on both the rail and the edge within a certified bound. A NURBS or
//! procedural support or neighbour is row `BL7n`'s, refused by name.
//!
//! `BL8a`, the plan: [`plan`] reads the asked edges ([`BlendAsk`]) of a `&Brep` into chains
//! (asked edges linked where exactly two meet tangentially, of one convexity and one size and
//! section), traces each and finds its leaves, and names the event at every vertex an asked
//! edge ends at ([`CornerKind`]) and every rail that leaves its face before its corner
//! ([`Overflow`]), in a fixed order. It builds nothing: which builder takes a corner is row
//! `BL9`'s `classify`, and how an overflow is built and ordered is row `BL16`'s.

mod chain;
mod error;
mod leave;
mod plan;
mod trace;

pub use chain::{Chain, Link, sides};
pub use error::{PlanError, TraceError};
pub use leave::{Leave, leaves};
pub use plan::{
    Bend, BlendAsk, Corner, CornerKind, EndKind, JoinKind, Overflow, Plan, Planned, plan,
};
pub use trace::{Run, Trace, TraceEnd, trace};
