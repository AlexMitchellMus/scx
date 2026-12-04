// Written for solidcorex (docs/09-tolerances.md §5, docs/01-architecture.md §4.1).
//! Certificates: a stored claim, its proved bound, how it was proved and what it was
//! computed from, and the accuracy record that carries one.
//!
//! These live in layer 0 so that the NURBS, geometry and query layers can produce them.
//! The bound arithmetic is in this crate's interval modules and in the query layers.
//!
//! A [`Claim`] says *what* is bounded, not *whose*: the owner is wherever the record is
//! stored (an edge, a vertex, an edge use, or a span of a procedural surface's payload).
//! So the claim names no topology ids, which are defined two layers up. [`Reads`] names
//! the inputs by opaque keys that the body layer assigns: an entity changed in a draft is a
//! new entity with a new key, so a certificate never outlives its inputs.
//!
//! Exact kinds (a line on a plane, say) carry no record and no proof: there is no
//! `Method::Exact` with a bound of 0.

use crate::units::{Accuracy, Length};

/// What a certificate bounds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Claim {
    /// An edge use's parameter curve on its surface, against the edge's curve:
    /// `|S(p(t)) - C(t)|`.
    PcurveOnSurface,
    /// An edge's curve, against the intersection of its two faces' surfaces: the curve
    /// lies within the bound of `S1 ∩ S2`.
    CurveToIntersection,
    /// An edge's curve, against each of its faces' surfaces on its own: the curve lies within
    /// the bound of every one of them. It says nothing of `S1 ∩ S2`, which may be far away
    /// along surfaces that touch: a tangency's two real crossings lie `sqrt(bound R)` off
    /// (row `PF816`). [`Self::CurveToIntersection`] implies it.
    CurveOnSurfaces,
    /// A procedural surface's net (its stored approximant), against its definition, over
    /// one span.
    NetToDefinition,
    /// An edge's curve end, against the vertex at that end.
    EndsAtVertex(EdgeEnd),
    /// A predicate: the body is valid and its faces point outward.
    Outward,
    /// An edge use at a tangent end, backward (research 80 `BL52d`): the balls its round
    /// stands for there are within the bound of tangent to both supports. It does not bound
    /// the distance from the exact round, which the singular system there does not give.
    BackwardTangent,
    /// A curve cut to a face (research 86 `IN4b`): each place the curve enters or leaves the
    /// face is within the bound of the face's boundary, by the certified crossings of the
    /// curve with each boundary curve in the face's uv.
    CutAtBoundary,
}

/// An end of an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum EdgeEnd {
    /// Where the edge starts.
    Start,
    /// Where it ends.
    End,
}

/// How a bound was proved (`docs/09-tolerances.md` §5).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Method {
    /// Interval arithmetic with outward rounding.
    Interval,
    /// The convex hull of Bernstein (Bézier) coefficients.
    Bernstein,
    /// A Taylor model with an interval remainder.
    Taylor,
    /// A Krawczyk test: a unique root in a box, or none.
    Krawczyk,
}

/// The most inputs a certificate reads: an edge-use claim reads the parameter curve, the
/// surface and the edge's curve; an intersection claim the curve and two surfaces.
pub const MAX_READS: usize = 4;

/// The inputs a certificate was computed from, by key, in the order given. At most
/// [`MAX_READS`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Reads {
    keys: [u64; MAX_READS],
    len: u8,
}

impl Reads {
    /// No inputs (a predicate that reads the whole body).
    pub const NONE: Self = Self {
        keys: [0; MAX_READS],
        len: 0,
    };

    /// The inputs `keys`, or `None` when there are more than [`MAX_READS`].
    #[must_use]
    pub fn new(keys: &[u64]) -> Option<Self> {
        let len = u8::try_from(keys.len())
            .ok()
            .filter(|&n| usize::from(n) <= MAX_READS)?;
        let mut out = Self {
            keys: [0; MAX_READS],
            len,
        };
        for (d, s) in out.keys.iter_mut().zip(keys) {
            *d = *s;
        }
        Some(out)
    }

    /// The keys, in the order given.
    #[must_use]
    pub fn keys(&self) -> &[u64] {
        self.keys.get(..usize::from(self.len)).unwrap_or(&[])
    }
}

/// A stored claim and its proved bound: the true distance is at most `bound`, rounding
/// included.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cert {
    /// What is bounded.
    pub claim: Claim,
    /// The bound.
    pub bound: Length,
    /// How it was proved.
    pub method: Method,
    /// What it was computed from.
    pub reads: Reads,
}

/// Where a recorded accuracy came from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Basis {
    /// Measured by sampling: not a proof.
    Measured,
    /// Proved by the certificate.
    Certified(Cert),
    /// A conservative bound that is not yet proved, kept with the certificate that
    /// would prove it (a fallback trim on an offset or procedural-blend surface).
    Unproven(Cert),
    /// Taken from an imported file that cannot be measured.
    Stated,
    /// Built by a ported pin method that scx has not yet certified (04 §1, 12-01 Sampled
    /// tier): the accuracy is the pin method's own sampled check, not a bound, and `owed`
    /// names the proof that would make it one. Never presented, stored or used downstream as
    /// a bound; an entity computed from a Sampled one is Sampled ([`Basis::join`]).
    Sampled {
        /// The missing proof.
        owed: Owed,
    },
}

impl Basis {
    /// The proof owed, where the basis is [`Basis::Sampled`].
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        match *self {
            Self::Sampled { owed } => Some(owed),
            _ => None,
        }
    }

    /// The basis of a value computed from two recorded ones, where `self` is the one the
    /// caller keeps: Sampled dominates, so a value read from a Sampled entity is Sampled
    /// (the lesser [`Owed`] of two, for determinism); otherwise `self`.
    #[must_use]
    pub fn join(self, other: Self) -> Self {
        match (self.owed(), other.owed()) {
            (Some(a), Some(b)) => Self::Sampled { owed: a.min(b) },
            (None, Some(owed)) => Self::Sampled { owed },
            _ => self,
        }
    }
}

/// A named missing proof: why a [`Basis::Sampled`] result is not certified yet. A closed
/// enum, one variant per proof step a port owes, so the ledger (`cargo xtask
/// sampled-ledger`) counts sites and cases per kind and certification is queued by kind.
/// A port that owes a proof no variant names adds one. Its doc says what is sampled, then
/// `Owed: ` and the proof that would certify it, which the ledger prints; its pin method is
/// [`Owed::pin_method`]. A kind no library code gives says `Unused: ` and why it stays, last.
/// `cargo xtask lint` holds every kind to this.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Owed {
    /// A rib (a cross-section curve between rails) marched between its two ends by the pin's
    /// two-point surface intersection (`srf_srf_intersection_with_context`), each chord checked
    /// at its middle (row `BL7r`) and its pcurves read against it at three places a step (row
    /// `PF791`): the record is the largest of the quartic through those readings, with a
    /// margin, a sampled figure and no bound. The seam two blend faces share at a turn is a rib
    /// marched the same way between its two ends: two rounds' (row `NP1`), and that of two
    /// chamfers on no common support (row `PF528`, the pin's `calc_rail_limited_fillet_pair`,
    /// which calls the same intersection). Owed: a certified bound of the traced rib from the
    /// exact intersection of the two surfaces (a Krawczyk box per station and a span bound
    /// between them), and over each whole step a bound of each pcurve, on its surface, from the
    /// rib's curve at the same parameter.
    RibTrace,
    /// A round run over a wall whose overflow rim is not a line (the pin's
    /// `fillet_overflow`). Owed: a certified rim curve on the wall and its pcurve bound.
    /// Unused: named with the tier (row `UK1`) before any port, and never given; the crease
    /// trim took these cases, and its sampled part owes [`Owed::CreaseTrim`]. Kept because its
    /// wire tag is fixed.
    OverflowNotLine,
    /// A setback corner patch on supports that are not planar (the pin's `blend_setback`).
    /// Owed: a certified bound of the patch's boundary on its curved supports.
    /// Unused: named with the tier (row `UK1`) before any port, and never given; a corner the
    /// fill does not take beside curved faces is refused (`SetbackWhy::NotPlanar`). Kept
    /// because its wire tag is fixed.
    SetbackNotPlanar,
    /// A rail traced across its support's own seam (a periodic support's parameter wrap), the
    /// round's net the pin's sampled fit (row `SE1j`): each span's distance from the exact
    /// sections is read at its sample points and the span halved while over. Owed: a
    /// period-aware rail certificate across the wrap, and the net's span certificates.
    TraceAtSeam,
    /// Two rails of one round that cross (the pin builds the crossing by its sampled
    /// trim). Owed: a certified crossing point and the split rails' bounds.
    /// Unused: named with the tier (row `UK1`) before any port, and never given; a corner
    /// whose rails cross is built in turns, or refused by that cause. Kept because its wire tag
    /// is fixed.
    RailsCross,
    /// A blend net far from the origin whose span certificate reaches the bisection floor
    /// (row `MR1z`): its spans are enclosed about their own centres, but each knot's station
    /// system is still solved in world coordinates, so the knot's box carries the distance's
    /// rounding (about `3e-8` in the feet's parameters at `1e6`) and the floor's bound stays
    /// just over the tolerance. Owed: the station system solved in the span's local frame
    /// (supports and spine moved by their centre), after which the centred certificate the
    /// pin uses (`blend::fillet_section::certificate`) closes as it does in place.
    FarNetSpan,
    /// A rib traced by the pin's sampled stations up to a tangent end, where the round and
    /// its end face touch (the pin's `tangent_end_rib_with`), and closed onto that end by a
    /// chord (row `BL7s`) or solved outward from it. Its pcurves are read against its curve at
    /// places along each step, with a margin (row `PF841`): no bound between them. Owed: what
    /// [`Owed::RibTrace`] owes away from the end, the pcurves' bound over each whole step or
    /// span included, and a bound of the closing piece `[0, t*]` next to the end, where no
    /// Krawczyk box exists (the surfaces' normals agree there).
    RibTangentEnd,
    /// A point placed on a curved NURBS edge (degree 2 or more: a traced intersection, a
    /// lofted or swept rim) through its certified foot within coincidence (row `BO23k`): the
    /// foot is found by the certified search (`Curve::invert_within`), but what the
    /// Boolean then builds from it (a section piece running along the edge, a contact on
    /// it) follows the pin, which drops a point on any curve and reads the result without a
    /// proof. Owed: the certificate that the contact's topology (on the edge versus
    /// crossing it) is what imprint builds.
    NurbsEdgeFoot,
    /// A round's net beside a turn mitre of two net rounds, whose rib the pin's march
    /// already builds sampled (rows `BL61`, `BL61b`): fitted by the pin's sampled fit
    /// (`blend::fillet_solver`), each span's distance from the exact sections read at its
    /// sample points and the span halved while over. Owed: each span's certificate (the
    /// Hermite bound of the certified net), which on NURBS supports takes about seventy
    /// times the spans the sampled fit needs.
    MitreNet,
    /// A Boolean's traced intersection branch whose span certificate (research 73 §4.8)
    /// stays over half the zone, taken by the pin's sampled span test (row `BO40`; the pin's
    /// `intersect::surface_intersector::test_span_accuracy`, five points a span against the
    /// approximation tolerance, on the branch refitted to cubic spans as the pin marches
    /// them). Owed: a certified bound of the branch at half the zone, span by span (the
    /// march's Krawczyk test and residual enclosures closed on the spans that stop short
    /// today, beside a node or on a long rational span).
    TracedSpan,
    /// A round cut by the side face of a turn whose side rails reach the sharp edge apart
    /// (row `BL64a`, the pin's `FilletXSideFace`), where that face is curved: the cut is the
    /// pin's march of the round and the face (`blend::fillet_geom`'s
    /// `calc_fillet_int_side_face`), each step's chord kept within the tolerance of both at
    /// its middle. Owed: a certified bound of the marched cut from the two exact surfaces
    /// (a Krawczyk box per station and a span bound between them, as [`Owed::RibTrace`]).
    SideFaceTurn,
    /// A surface's boundary matched to another surface's boundary by the pin's station
    /// solve (`nurbs::srf_match::match_boundary`, row `PT21`): the boundary meets the
    /// target at G0, G1 or G2 exactly at the stations (the Greville abscissae of its
    /// columns), and between them as the interpolant of the stations does; the seam is
    /// measured at the stations only. Owed: a bound of the seam (gap, normal angle,
    /// curvature jump) between the stations, span by span.
    MatchSeam,
    /// The two faces of a Mixed corner (row `BL65`; a convex and a concave blend whose rails
    /// cross on their common plane face before the vertex, the pin's
    /// `blend::blend_corner::mixed`): each a Coons patch over the corner's exact sides, its
    /// sides' distances proved, the split curve in the common face the pin's construction.
    /// Owed: a bound keeping each patch's interior inside its walls' half-spaces and the
    /// unblended box (its Bezier hull), and for rounds the G1 bound across its seams.
    MixedCorner,
    /// A plane face that caps the gap left at a vertex whose faces' new surfaces do not meet
    /// in one point (row `PT16c`, the pin's `offset_executive::step_gaps::cap_vertex_gaps`
    /// and `cap_gap_polygon`): each face's loop is closed at the vertex by a straight segment
    /// between its edges' new ends, measured on the face's new surface at sample points only,
    /// and the segments' polygon is filled by its Newell plane. Owed: a bound that each
    /// straight side lies on its face's surface over its whole length (a ruling, or a
    /// plane's own line), and that the polygon's corners lie on the cap plane.
    VertexGapCap,
    /// A projected curve's pieces on a face (row `IN4`, the pin's
    /// `topology::face::create_curves_by_trimming` under `project_curve_onto_brep`): the
    /// image on the face's surface is exact, and where it enters and leaves the face is found
    /// by classifying points of it against the face's loops at sample steps and bisecting each
    /// change of side to the coincidence. Owed: a bound that no run of the image shorter than
    /// a step enters or leaves the face between two samples on the same side.
    ProjectTrim,
    /// A channel fill whose concave face is sized by the pin's closed-form arc clearance
    /// (row `PT34`, `prism::fill::arc_clearance`): each side of the section is grown towards
    /// the arcs by twice the near-miss tolerance and the first touch of the pencil of arcs
    /// is solved in closed form, but the verdict is decided at that tolerance, not at a
    /// proved bound. Owed: the clearance as an interval-certified distance between the arc
    /// and each side, so the depth margin is a proved gap.
    ChannelFill,
    /// A loft to a point (a hull of a loop and an apex) whose walls meet at the apex or along a
    /// shared generator, where the crossing check cannot decide the face pairs (row `PT41`, the pin's
    /// `Brep::loft_to_point`, a rounded square's pyramid): the walls are exact planes and cones
    /// built from the loop, and the mass is the closed form, but `faces_cross` leaves the pairs
    /// undecided. Owed: a decision of the walls' contact at the apex and along the tangent
    /// generators (that they meet there and nowhere else).
    ApexCrossing,
    /// The health verdict of a NURBS surface (row `PT35`, the pin's
    /// `surface::surface::assert_valid`, `scx_surface::nurbs_health`): a point, a curve, an
    /// internal pole, a degenerate control row and a control net that doubles back, each
    /// decided by the pin's tolerance and turn-angle tests on the net and on samples. Owed: a
    /// proof that a flagged surface is degenerate or crosses itself, and that a passing one
    /// does not (an embedding certificate of the patch).
    SurfaceHealth,
    /// A paper stroke cut around crossings and boxes (row `IN1`, the pin's
    /// `geom::paper_gaps::cut`): the parameter bounds are intersected and the excluded
    /// intervals complemented in `f64` with the pin's absolute and angular tolerances
    /// (`1e-9` mm, `16 EPSILON`), so a crossing or a parallel stroke within them is decided
    /// by the tolerance, not a proof. Owed: the cuts' parameters as certified intervals.
    PaperGaps,
    /// A round's rails traced by the pin's sampled trace (`blend::fillet_solver`) because the
    /// certified march's box test held its first step over 480 times under the step
    /// the rails' own shape asks (row `BB1b`): the station system's interval evaluation on a
    /// support whose centre lies far off (a sphere of radius 800 under a round of 2)
    /// overestimates by far more than the rails curve, and the march would take tens of
    /// thousands of knots. The net is the pin's sampled fit, as [`Owed::TraceAtSeam`]'s.
    /// Owed: the rails' certificate at about the pin's step, the station system enclosed in
    /// the support's local frame about the span so the far centre cancels.
    TraceContraction,
    /// A projected curve's image on a surface with no closed form for it (row `IN4b`, the
    /// pin's `surface::surface::create_parallel_projection_curves`): the curve is swept both
    /// ways along the direction and the sweep is intersected with the surface by the general
    /// intersector, each branch traced to the resolution's approximation length, and the
    /// branch is cut to the face by the sampled trim. Owed: the trim's bound
    /// ([`Owed::ProjectTrim`]) on the traced branch.
    ProjectFit,
    /// A face proved to lie on another face's surface by the pin's drop grid (row `PT65b`,
    /// the pin's `surface::surface::p3::Surface::cover_coincident_surface_inner`, used by
    /// `scx_stitch::merge_faces` for faces that are not both planes): the region's middle,
    /// its corners and a 6 x 6 grid of its points are each dropped onto the surface by the
    /// certified nearest-point search and found within the tolerance. Owed: a bound of the
    /// distance between the two surfaces over the whole region (between the samples), so
    /// the face is proved to move by at most the tolerance.
    SurfaceCover,
    /// A screw sweep of a profile across the helix, its axis out of the profile's plane (row
    /// `PT41b`, the pin's `helix::sweep_helix` and its `helix_profile` check): the walls are
    /// exact procedural sweeps and the caps the profile's plane carried by the motion, and the
    /// motion's crossing of the plane is decided exactly, but the profile's clearance from the
    /// axis, its reach round the axis and its extent along the axis carried back to one
    /// half-plane (the coils' clearance) are read at sample points of each segment, as the
    /// pin's check is. Owed: those three as certified bounds over each segment, and a proof that
    /// the profile's image in that half-plane does not overlap itself (each helix meets the
    /// profile once).
    HelixTilt,
    /// A loft's G1 or G2 against the faces beside its first and last curve (row `PT37c`, the
    /// pin's `network::network_surface` with an `EndCondition`, `scx_make::loft_curves_across`):
    /// the curves are exact, but the derivatives across (the face's frame and second form at
    /// each point) are fitted by cubics checked at quarter points within `1e-4` of their size,
    /// so the continuity holds at those samples, not everywhere. Owed: a bound on the angle
    /// between the surface's and the face's normals (and on their normal curvatures across)
    /// along the whole edge.
    BoundaryContinuity,
    /// The no-fold verdict of a plane face's Coons spline (the pin's kernel
    /// `topology::brep::sheet::face_spline_sheet`, `scx_make::editable_sheet`): the patch of
    /// the face's edges is exact and lies in the face's plane, but that it faces the face's
    /// way everywhere is checked at a 5 by 5 grid inside its box only. Owed: a proof that its
    /// normal faces the face's way at every point of the box (the sign of the Jacobian of the
    /// patch in the plane, from its Bernstein coefficients).
    CoonsFold,
    /// A profile swept along a free-form path (row `PT41c`, the pin's
    /// `nurbs::srf_adv::create_sweep_scale` under `sweep_point_path_with`): the path's
    /// rotation-minimising frame is integrated by double reflection between samples (the
    /// pin's frame chain), the profile is placed at stations, and the walls are the loft's
    /// skin through the placed sections (`scx_make::loft::loft`, its own certificate the
    /// distance to each section). Owed: a bound of the frame's drift from the exact
    /// rotation-minimising frame, and of the skin's distance from the swept surface between
    /// the stations.
    PathSkin,
    /// A surface's closure, periodicity and continuity across its own knot lines (row `PT70`,
    /// the pin's `surface::surface` `base_is_closed`, `is_periodic` and
    /// `calculate_continuities`, `scx_nurbs_surface::closure`): read at six iso lines across
    /// the seam and up to five across each knot line, so a gap or crease between them is not
    /// seen. Owed: a certified bound on the gap and the normal angle across the whole seam or
    /// knot line.
    SurfaceClosure,
    /// A rib of a 3x2 mixed-convexity corner on a torus or another surface whose section
    /// by the corner's plane has no closed form (row `PT11e`, the pin's
    /// `blend::fillet_corner::topology::mixed_3x2::make_3x2_mixed_corner_topology`): the
    /// blend's cut by the plane through the unblended edge and the rails' crossing is
    /// marched between its two end feet, as the pin's rib is. Owed: a bound of the marched
    /// curve's distance from the true section between its stations.
    ThreeTwoRib,
    /// A curve offset along a surface by the pin's geodesics (row `IN3`, the pin's
    /// `curve::geodesic_offset`): each station's geodesic integrated by Runge-Kutta until two
    /// step counts settle, the ends interpolated by a cubic, and the cubic measured against
    /// shot geodesics at its span middles only. Owed: a certified bound of each geodesic's
    /// end (an enclosure of the integration) and of the cubic between the stations.
    GeodesicOffset,
    /// The crease trim of a convex chain whose section changes along it (row `BL63c`; the
    /// pin's `blend::fillet_executive::session::trim_at_creases` over the sheet traced past
    /// the chain's face and across the smooth seams its feet cross): the sheet is lofted
    /// through the ball's chords at sampled stations, read against nine more chords between
    /// each two, and again about the largest of those readings. The accuracy recorded is the
    /// largest of the readings, not a bound. Owed: a certified bound of the sheet from the
    /// exact sections between stations, span by span (row `PF829`).
    CreaseTrim,
    /// A traced intersection branch taken by the pin's sampled span test where the two
    /// surfaces touch on it (row `PT13f`): a tangent node, where two branches cross at a
    /// point where the normals agree, or a tangent contact line. Its node is placed by the
    /// field path within the group of saddle squares the rounding leaves (wider than the
    /// coincidence, research 73 §26.2 decision 7), and its samples and span ends whose
    /// normals are parallel are judged by the pin's measure alone (the pin's
    /// `intersect::surface_intersector::test_span_accuracy`: the surface points within the
    /// approximation tolerance of each other and of the curve, and the span's tangent turn
    /// within 20 degrees), as no first-order solve places them. Owed: a certified bound of
    /// the branch at the tangency (the zero set's two branches enclosed through the node, or
    /// the contact line's distance from both surfaces), where no Krawczyk box exists. On a
    /// branch proved a tangency a span end is placed by the contact solve instead of the
    /// crossing solve (row `PF692`, `scx_ssi::general::refit`): the surface points there are
    /// within a sixteenth of the approximation tolerance of each other as computed. The pin
    /// places it by `SurfaceIntersector::refine_point`, a crossing solve taken at ten times
    /// the tolerance on a tangent curve, and judges the span by the same `test_span_accuracy`.
    /// Owed for it: an enclosure of that gap.
    TangentContact,
    /// A chord of an ellipse arc or a cubic crossing a line or arc again, taken for a touch
    /// at the chord's end (row `PT26d`, the pin's `chord_crossing_from_sampling`, sketch
    /// `profiles.rs`, used by `scx_planar::find_profiles`): one end of the chord lies on the
    /// line or circle, and the curve between the chord's ends is read at 15 points and found
    /// nowhere beyond it on the far side by more than the resolution, so the crossings away
    /// from that end are dropped. Owed: a bound of the curve's side of the line or circle
    /// between the samples.
    ChordTouch,
    /// A curve lying on a NURBS surface over a stretch, the stretch found as the pin's
    /// `coincident_drop` finds it (rows `BO23m`, PF694). The curve is broken where it meets the
    /// sides of the patch and the surface's creases and at its own corners, as
    /// `boundary_start_points` breaks it. Each piece is walked from its middle's foot, a station
    /// on where its foot clamped into the patch is within the resolution, and where a piece
    /// leaves the surface between two breaks is placed by halving. Two things can be missed: a
    /// parting from the surface between two stations, and a meeting with a side that the search
    /// for meetings (`scx_curve::Curve::meetings`) did not find. Owed: a certified bound of the
    /// curve's distance from the surface over each stretch (`scx_nurbs::deviation` over the
    /// patch's iso curves or a certified foot), and of its distance from zero off them.
    CoincidentRange,
    /// Two NURBS patches met along their own sides (row PF693, the pin's
    /// `find_boundary_start_points_under` with `add_boundary_curve`): a range of one patch's side
    /// that lies on the other patch is a curve of the intersection. The distance of that curve
    /// from both patches is a bound, recorded as computed. What else the patches have in common
    /// is read as the pin reads it: where the curve is coincident (the normals and curvatures
    /// agree at its middle, `compute_curve_type`) nothing more is looked for, otherwise the
    /// rest is searched in the pieces of the patches that do not meet a curve already found.
    /// Where the sides only cross the other patch, the curves are marched from those points
    /// first, as the pin traces from its boundary start points (`SurfaceIntersector`'s
    /// `trace_curve` loop in `p5`), and the rest is searched away from them alike.
    /// Owed: that the patches do not meet away from the curves found by more than the
    /// resolution, beside a curve and, at a coincident one, anywhere.
    BoundaryCurve,
    /// Two NURBS patches taken for one surface over a region (row PF694, the pin's
    /// `base_coincidence_check` for a partial overlap): where a side of one lies on the other
    /// over a stretch, the two have one point, one tangent plane and one second fundamental form
    /// at the stretch's middle, within the pin's `check_shape_match` limits, and lie on one side
    /// of it. The region is what both faces cover, bounded by their own edges: steps over each
    /// patch from that middle are read against the other, and patches that part inside both are
    /// refused. The rest of the pair is searched in the pieces that points of each show apart, as
    /// at [`Owed::BoundaryCurve`], whose debt the pair has too. Owed: a bound of the distance
    /// between the patches over the whole region, and that they do not meet away from it and the
    /// curves found.
    CoincidentPatches,
    /// A body moved by a surface-to-surface morph (row `PF26`, the pin's `deform_brep`,
    /// `scx_deform::morph`): each face's surface and each edge's curve is a cubic fit to the
    /// map's images on a grid refined until the fit is within a quarter of the aim at every
    /// cell's and span's midpoints, and each pcurve's gap is read at samples. Since `PF26b`
    /// the fits, the kept edges and the gaps are proved by interval mean-value forms where
    /// the map's feet are proved unique inside the base domain; the remainder is Sampled.
    /// Owed: a bound where a foot lies on or past the rim of a curved base or is not proved
    /// unique, where a fit is not proved within the pin's cell and span caps, and where an
    /// interval gap neither clears nor misses its allowance.
    MorphFit,
    /// A weld bead along a curved joint (row `LP1a`, the pin's foot blend #15129,
    /// `scx_weld::bead`): each foot is Newton's at its station, the section net is
    /// interpolated through the stations' rows and checked at the midpoints between them,
    /// each rung against its support at samples, and the arc's bound on the sagitta read at
    /// the check stations. Owed: the pin's proof of the feet over each piece of the joint
    /// (`prove_feet`), its certified chord and arc nets, and the sagitta's bound enclosed
    /// between the stations.
    FootNet,
    /// How far a face rises along an axis inside a cylinder about it, or where material
    /// comes back above a point along a direction (row `LP3-B`, the pin's `face_rise`,
    /// `scx_bodyq::rise`): read at rays fired along the axis, at polar Newton feet, on a uv
    /// grid and refined locally; on a NURBS or procedural face the Bézier hulls cap the
    /// search, but the height kept is the best sampled point. Owed: a certified bound on the
    /// face's height over the disc and on the material's gaps over the column.
    ColumnRise,
    /// A round capped at its crest past the vertex where its rail misses a dipping side edge
    /// (row `LP1-NG4`, the pin's `cap_end_whose_rail_misses_side_edge`,
    /// `scx_blend::geom::Ctx::round_crest`): the cap's cut on the end face and its crossing
    /// of the cap plane are marched at stations to a hundredth of the part's accuracy. Owed:
    /// a certified bound of the two ribs from their exact intersections (PF526).
    CrestMarch,
    /// A weld bead between two faces, of one part or two, along a curve where they meet
    /// (row `LP3-A`, the pin's `FootBlend::of_faces`, `scx_weld::beads`): the joint is read on
    /// both faces, each face's side of it and the inside corner at 11 stations, then built as
    /// [`Owed::FootNet`]'s net. Owed: what `FootNet` owes, and the pin's proof that each toe's
    /// strip lies on its face between the stations (`toes_on_bodies`) and that the rise keeps
    /// its sign between them (`prove_rise`).
    FacesJoint,
    /// A UV trim whose image is slow or turns sharply where test 11 or 13 of the pin's
    /// curve check samples it (row `R10K1`, the pin's `nurbs::b_spline_curve::p3`
    /// `assert_valid`, `scx_check`'s trim pass): the minima of the trim's speed and of its
    /// mapped radius are found at samples, and only the samples below the tolerance are
    /// passed to the certified image bound (`scx_surface::certify_image`). Owed: the minima
    /// enclosed over the whole trim, and the zero-speed stretches at a tangent end certified
    /// (the pin's `stretch_clears_on_surface`).
    TrimShape,
    /// A frame carried along a NURBS curve (row `R10K6`, the pin's
    /// `nurbs::srf_adv::p4::create_b_vectors` and `create_b_vectors_closing`,
    /// `scx_surface::frames::curve_frames`): the rotation-minimising frame stepped from
    /// station to station by double reflection, at the stations given only, and on a closed
    /// curve the closing angle spread evenly. Owed: a bound of the frame's drift from the
    /// exact rotation-minimising frame between and at the stations.
    SpineFrame,
    /// A weld bead's shaped end (row `FB-c`, the pin's `FootRamp` and `LegLaw`,
    /// `scx_weld::bead` with a tapered or rounded `BeadEnd`): over a taper's or a round's zone the
    /// legs and the sagitta shrink with the end's share to the tip. The feet are proved under
    /// the leg law from the whole section to a quarter of the legs (the pin's `prove_law`);
    /// nearer the tip each foot is searched by Newton at its station, as in the pin. The
    /// zone's net is interpolated through the scaled rows, checked at the midpoints, and each
    /// scaled section's sagitta checked against its own station bound there. Owed: the feet
    /// nearer the tip than a quarter of the legs, and the zone's net enclosed.
    FootRamp,
    /// Whether the rails of two blends on one support meet, and where (row `PF853`, the pin's
    /// `SessionObjects::split_touching_rails`, `scx_blend::touch`): the pair's nearest samples
    /// refined, one meeting taken, and the side each keeps read at samples. Given only where
    /// `scx_curve::Curve::proved_places` does not prove the meetings found to be all, as where
    /// the rails touch. Owed: every meeting of the two rails enclosed, a touch's included,
    /// and the rails proved apart beside it.
    RailMeetings,
    /// Where a rail ends at, or is cut by, an edge of its support or another round (row
    /// `PF853`, the pin's `calc_rail_x_edge_with_ops`, `scx_blend`'s run-out ends, rails split
    /// at an edge and side turns): the first change of side among samples, bisected. Given
    /// only where that crossing is not proved the only one. Owed: the rail's crossings
    /// isolated over its whole run, a tangent one included (the pin's `rail_crossing_nearest`).
    RailEnd,
    /// A round that is no constant circle moved with both its supports (row `PF742`,
    /// `scx_offset`'s `moved_round`): its points moved along its normals, fitted with a net a
    /// tenth of the zone from them, and judged at four points of every span that are none of the
    /// fit's. Owed: the net's distance from the moved round enclosed over every span, and the
    /// round proved free of folds there (the pin, `certified_offset_surface`, proves its net
    /// against its own fitted round). Tried: the certified offset of a light net of the round,
    /// so that only that net's distance from the round was owed. On the pipe's branch of #25171
    /// it took 7.0 s where the samples take 0.2 s, and its net stood 3.7e-5 from the moved round
    /// where the sampled one stands 4.2e-7 (the table is in research 88, "PF742 as built").
    MovedRound,
    /// Whether a spline edge keeps within its reach of a plane, cylinder, cone, sphere or torus
    /// between the nine samples its pcurve meets it at to rounding (research 91, row 1; the
    /// pin's `check_uv_trim_curve_at` looks at the two ends only). Given only where the control
    /// points on a plane and the gap search on the rest end with neither answer: a curve proved
    /// past the reach is refused. Owed: that gap enclosed within the reach.
    CurveOnSurface,
    /// A round's net up to the start of its closing piece at a vanishing end (research 80
    /// `BL52d`) on a support with no closed form, a NURBS or procedural face (row PF840,
    /// `Ctx::vanishes_on_a_net` in scx-blend geom.rs, chosen from the run and its supports
    /// before the net is built): fitted by the pin's sampled fit (`blend::fillet_solver`,
    /// `test_span_accuracy`), each span's distance from the exact sections read at its sample
    /// points and the span halved while over. Toward the end the supports turn tangent, the
    /// station system turns singular, and the span's series widen faster than its length
    /// narrows, so the certified net stops at the bisection floor over hundreds of spans (383
    /// of 4139 on the concave-first peg at r 2, after about 2 s), and on a net support no rail
    /// has a closed form to stand in for the net's bound: nothing bounds the net near the
    /// vanishing end. Owed: a bound of the net near the
    /// end that does not go through the station system's inverse there, as the closing
    /// piece's backward bound does past it.
    VanishingNet,
    /// An order-2 fill of a corner of one convexity between planes (row `PF911`, the pin's
    /// `blend_setback.rs` `fill_hole_with` and its caller's #13775 rerun) whose interior map no
    /// degree from 5 to 9 is certified to bend one way at: the pin's certificate
    /// (`certify::certified_convex`, its fundamentals' signs from Bernstein coefficients halved
    /// six times) is a degree preference only, and where no degree passes the least that builds
    /// is taken, as the pin takes it. Recorded on the fill's spokes. Owed: the fill's shape
    /// proved at that degree (a deeper subdivision or an exact sign of its fundamentals), or
    /// the setbacks grown to the least that certifies (the pin's open question, #13775).
    ConvexFill,
    /// A seam the STEP reader adds to a closed face where a loop's use has no pcurve whose
    /// crossings of an iso line have a closed form (row `PF121`, the pin's `assembly::seams`
    /// `spline_axis_in` and its `winding`, `SAMPLES` = 16; `scx_step`'s seam pass). On a NURBS
    /// face a use with no closed-form pcurve is lifted as the polyline through the feet of 16
    /// samples, each foot moved by whole periods next to the last, and from that polyline the
    /// reader decides which loops wind, which iso line the seam takes and where a rim crosses
    /// it (the crossing itself bisected on the feet); a closed-form pcurve that is not a line
    /// or a conic in uv (a NURBS or chart pcurve on an analytic face) has its crossings read
    /// at 16 samples too. Between two samples a pcurve could travel half a period or cross the
    /// line twice unseen. Recorded on the seam edge. Owed: an enclosure of each such use's
    /// pcurve between samples (its travel per step under half a period, and each bracketed
    /// crossing the only one there), as the lines and conics have from their turns.
    SeamWinding,
    /// A Forms fill fitted to its source charts with guide points (row `PF858`, the pin's ops
    /// `form_fill::rechart::Source::fit`, `scx_forms::fill::rechart::Source::fit`): the
    /// candidate is taken once its two-way distance from the source, read at a grid of
    /// stations on each chart and their nearest points, is within the tolerance. Owed: the
    /// two-way distance between the candidate and the source enclosed over the whole trim,
    /// not at stations.
    GuidedFit,
    /// A curve along which two surfaces touch, traced by the pin's tangent curve pass
    /// (`find_tangent_curves` and its tracer `tangent_tracer`, here
    /// `scx_ssi::general::tangent`), for a pair the general intersector refuses at a valley:
    /// contact points (the surfaces meet with parallel normals) solved by Levenberg-Marquardt
    /// from the survey's valleys, marched along the curve, and spans refined until the cubic
    /// Hermite's middle is within half the coincidence of a contact solved there. The rest of
    /// the pair is the survey's, away from the pieces the curves run through. Owed: an
    /// enclosure of each span's distance from both surfaces (not its middle alone), a proof
    /// that the curve is the whole contact (no second curve, crossing or touch within the band
    /// where the surfaces are within the coincidence, which the survey of the rest leaves
    /// out), and that the curve ends on the rim where the trace stopped.
    TangentTrace,
    /// A NURBS face read as a round by the pin's fillet test (the pin's
    /// `blend::identify_fillet`, `scx_local::blend` module `nurbs`): its ribs, the iso curves
    /// across its rails, are read only at the knots, and each is taken for an arc, a line or
    /// an end interpolant by ten samples. Owed: the whole face enclosed about the round, a
    /// bound of its distance from the circular section's sweep (or the interpolant's) over
    /// every rib, not only those at the knots.
    FilletRibs,
    /// A region Boolean whose operands have an ellipse arc or a cubic (`scx_planar::boolean`,
    /// row PF1037; the pin's chording of such curves in `prism::profile::flat_pieces`): each
    /// such curve is cut as chords (24 to a cubic, 96 to an ellipse's turn), the arrangement
    /// runs on the chords, and each stretch of a result's loop on chords of one curve is put
    /// back as the exact curve between where Newton finds it meets its neighbours. Owed: a
    /// bound of each curve's distance from its chords (the flatness of each span, as
    /// `scx_nurbs::deviation` gives for a curve), so that every crossing and touch of the exact
    /// curves, and no other, is one the chords show.
    ChordArrangement,
    /// The size a refused blend names as its fit (the pin's `fit_size` searches,
    /// `scx_blend`'s `fit`): where two rounds' bands meet, read by the ball's gap at 32
    /// stations along the spine and golden steps between them, then bisected on the radius;
    /// and where a rail leaves its faces, read at 33 stations and golden steps along each
    /// face boundary. A meeting between stations, or a second one inside a step, is not
    /// seen. A caller rebuilds at the size named. Owed: an enclosure of the touching
    /// radius (the least radius at which the ball reaches the other band or the face
    /// boundary over the whole spine), not a search at stations.
    FitSize,
}

impl Owed {
    /// Every kind, in order.
    pub const ALL: [Self; 55] = [
        Self::RibTrace,
        Self::OverflowNotLine,
        Self::SetbackNotPlanar,
        Self::TraceAtSeam,
        Self::RailsCross,
        Self::FarNetSpan,
        Self::RibTangentEnd,
        Self::NurbsEdgeFoot,
        Self::MitreNet,
        Self::TracedSpan,
        Self::SideFaceTurn,
        Self::MatchSeam,
        Self::MixedCorner,
        Self::VertexGapCap,
        Self::ProjectTrim,
        Self::ChannelFill,
        Self::ApexCrossing,
        Self::SurfaceHealth,
        Self::PaperGaps,
        Self::TraceContraction,
        Self::ProjectFit,
        Self::SurfaceCover,
        Self::HelixTilt,
        Self::BoundaryContinuity,
        Self::CoonsFold,
        Self::PathSkin,
        Self::SurfaceClosure,
        Self::ThreeTwoRib,
        Self::GeodesicOffset,
        Self::CreaseTrim,
        Self::TangentContact,
        Self::ChordTouch,
        Self::CoincidentRange,
        Self::BoundaryCurve,
        Self::CoincidentPatches,
        Self::MorphFit,
        Self::FootNet,
        Self::ColumnRise,
        Self::CrestMarch,
        Self::FacesJoint,
        Self::TrimShape,
        Self::SpineFrame,
        Self::FootRamp,
        Self::RailMeetings,
        Self::RailEnd,
        Self::MovedRound,
        Self::CurveOnSurface,
        Self::VanishingNet,
        Self::ConvexFill,
        Self::SeamWinding,
        Self::GuidedFit,
        Self::TangentTrace,
        Self::FilletRibs,
        Self::ChordArrangement,
        Self::FitSize,
    ];

    /// The kind's name, as count files and warnings print it (`owed=<name>`).
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::RibTrace => "RibTrace",
            Self::OverflowNotLine => "OverflowNotLine",
            Self::SetbackNotPlanar => "SetbackNotPlanar",
            Self::TraceAtSeam => "TraceAtSeam",
            Self::RailsCross => "RailsCross",
            Self::FarNetSpan => "FarNetSpan",
            Self::RibTangentEnd => "RibTangentEnd",
            Self::NurbsEdgeFoot => "NurbsEdgeFoot",
            Self::MitreNet => "MitreNet",
            Self::TracedSpan => "TracedSpan",
            Self::SideFaceTurn => "SideFaceTurn",
            Self::MatchSeam => "MatchSeam",
            Self::MixedCorner => "MixedCorner",
            Self::VertexGapCap => "VertexGapCap",
            Self::ProjectTrim => "ProjectTrim",
            Self::ChannelFill => "ChannelFill",
            Self::ApexCrossing => "ApexCrossing",
            Self::SurfaceHealth => "SurfaceHealth",
            Self::PaperGaps => "PaperGaps",
            Self::TraceContraction => "TraceContraction",
            Self::ProjectFit => "ProjectFit",
            Self::SurfaceCover => "SurfaceCover",
            Self::HelixTilt => "HelixTilt",
            Self::BoundaryContinuity => "BoundaryContinuity",
            Self::CoonsFold => "CoonsFold",
            Self::PathSkin => "PathSkin",
            Self::SurfaceClosure => "SurfaceClosure",
            Self::ThreeTwoRib => "ThreeTwoRib",
            Self::GeodesicOffset => "GeodesicOffset",
            Self::CreaseTrim => "CreaseTrim",
            Self::TangentContact => "TangentContact",
            Self::ChordTouch => "ChordTouch",
            Self::CoincidentRange => "CoincidentRange",
            Self::BoundaryCurve => "BoundaryCurve",
            Self::CoincidentPatches => "CoincidentPatches",
            Self::MorphFit => "MorphFit",
            Self::FootNet => "FootNet",
            Self::ColumnRise => "ColumnRise",
            Self::CrestMarch => "CrestMarch",
            Self::FacesJoint => "FacesJoint",
            Self::TrimShape => "TrimShape",
            Self::SpineFrame => "SpineFrame",
            Self::FootRamp => "FootRamp",
            Self::RailMeetings => "RailMeetings",
            Self::RailEnd => "RailEnd",
            Self::MovedRound => "MovedRound",
            Self::CurveOnSurface => "CurveOnSurface",
            Self::VanishingNet => "VanishingNet",
            Self::ConvexFill => "ConvexFill",
            Self::SeamWinding => "SeamWinding",
            Self::GuidedFit => "GuidedFit",
            Self::TangentTrace => "TangentTrace",
            Self::FilletRibs => "FilletRibs",
            Self::ChordArrangement => "ChordArrangement",
            Self::FitSize => "FitSize",
        }
    }

    /// The kind named `name`, the inverse of [`Owed::name`].
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|o| o.name() == name)
    }

    /// The pin function a port owing this proof follows, where a builder of the proof starts
    /// reading: its key in the pin function ledger (`docs/research/88-data/pin_fn_ledger.tsv`,
    /// which gives its file and line), or `crates/<crate>/src/<file>.rs::<fn>` for a function
    /// of the application beside the pin, which that ledger does not cover.
    #[must_use]
    pub const fn pin_method(self) -> &'static str {
        match self {
            Self::RibTrace => {
                "solidcore::blend::fillet_geom::p2::srf_srf_intersection_with_context"
            }
            Self::OverflowNotLine => "solidcore::blend::fillet_overflow::extend",
            Self::SetbackNotPlanar => "solidcore::blend::blend_setback::curved::graph_g1_curved",
            Self::RailsCross => {
                "solidcore::blend::fillet_solver::p2::FilletSolver::rail_rail_intersect"
            }
            Self::TraceAtSeam | Self::MitreNet | Self::TraceContraction | Self::VanishingNet => {
                "solidcore::blend::fillet_intersector::FilletIntersector::test_span_accuracy"
            }
            Self::FarNetSpan => {
                "solidcore::blend::fillet_section::certificate::gn_certify_span_reusing"
            }
            Self::RibTangentEnd => {
                "solidcore::blend::fillet_geom::tangent_end_rib::tangent_end_rib_with"
            }
            Self::NurbsEdgeFoot => "solidcore::curve::curve::p6::Curve::drop_point",
            Self::TracedSpan | Self::TangentContact => {
                "solidcore::intersect::surface_intersector::p1::SurfaceIntersector::test_span_accuracy"
            }
            Self::SideFaceTurn => {
                "solidcore::blend::fillet_geom::p5::FilletBrep::calc_fillet_int_side_face_with_context_and_error_info"
            }
            Self::MatchSeam => "solidcore::nurbs::srf_match::match_boundary",
            Self::MixedCorner => "solidcore::blend::blend_corner::mixed::calc_mixed_edge_geom",
            Self::VertexGapCap => {
                "solidcore::offset::offset_executive::step_gaps::OffsetExecutive::cap_vertex_gaps"
            }
            Self::ProjectTrim => "solidcore::topology::face::p2::create_curves_by_trimming",
            Self::ChannelFill => "solidcore::prism::fill::arc_clearance",
            Self::ApexCrossing => "solidcore_ops::sweep::loft_to_point",
            Self::SurfaceHealth => {
                "solidcore::surface::surface::assert_valid::Surface::assert_valid"
            }
            Self::PaperGaps => "solidcore::geom::paper_gaps::cut",
            Self::ProjectFit => {
                "solidcore::surface::surface::p7::Surface::create_parallel_projection_curves_in"
            }
            Self::SurfaceCover => {
                "solidcore::surface::surface::p3::Surface::cover_coincident_surface_inner"
            }
            Self::HelixTilt => "crates/kernel/src/helix.rs::helix_profile",
            Self::BoundaryContinuity => "solidcore::nurbs::network::network_surface",
            Self::CoonsFold => "solidcore::topology::brep::sheet::face_spline_sheet",
            Self::PathSkin => "solidcore::nurbs::srf_adv::p6::create_sweep_scale_traced",
            Self::SurfaceClosure => "solidcore::surface::surface::p7::base_is_closed",
            Self::ThreeTwoRib => {
                "solidcore::blend::fillet_corner::topology::mixed_3x2::FilletCorner::make_3x2_mixed_corner_topology"
            }
            Self::GeodesicOffset => "solidcore::curve::geodesic_offset::geodesic_offset",
            Self::CreaseTrim => {
                "solidcore::blend::fillet_executive::session::trim_at_creases::FilletSession::trim_at_creases"
            }
            Self::ChordTouch => "crates/sketch/src/profiles.rs::chord_crossing_from_sampling",
            Self::CoincidentRange => "solidcore::surface::surface::p8::Surface::coincident_drop",
            Self::BoundaryCurve => {
                "solidcore::intersect::surface_intersector::p3::SurfaceIntersector::find_boundary_start_points_under"
            }
            Self::CoincidentPatches => {
                "solidcore::surface::surface::p8::Surface::base_coincidence_check"
            }
            Self::MorphFit => "solidcore::deform::brep::deform_brep",
            Self::FootNet => "solidcore::blend::foot_blend::FootBlend::prove_feet",
            Self::ColumnRise => "solidcore::query::face_rise::spline_face_rise",
            Self::CrestMarch => {
                "solidcore::blend::blend_corner::end::cap_end_whose_rail_misses_side_edge"
            }
            Self::FacesJoint => "solidcore::blend::foot_blend::FootBlend::of_faces",
            Self::TrimShape => {
                "solidcore::nurbs::b_spline_curve::p3::BSplineCurve::assert_valid_with"
            }
            Self::SpineFrame => "solidcore::nurbs::srf_adv::p4::create_b_vectors",
            Self::FootRamp => "solidcore::blend::foot_blend::FootBlend::prove_law",
            Self::RailMeetings => {
                "solidcore::blend::fillet_executive::session::touching_rails::SessionObjects::split_touching_rails"
            }
            Self::RailEnd => "solidcore::blend::fillet_solver::p3::calc_rail_x_edge_with_ops",
            Self::MovedRound => "solidcore::offset::offset_executive::p1::certified_offset_surface",
            Self::CurveOnSurface => "solidcore::topology::brep::p1::check_uv_trim_curve_at",
            Self::ConvexFill => "solidcore::blend::blend_setback::certify::certified_convex",
            Self::SeamWinding => "solidcore_step::assembly::seams::spline_axis_in",
            Self::GuidedFit => "solidcore::geom::form_fill::rechart::chart::Source::measure",
            Self::TangentTrace => {
                "solidcore::intersect::surface_intersector::tangent_curves::find_tangent_curves"
            }
            Self::FilletRibs => "solidcore::blend::identify_fillet::test_for_fillet_surface_u_or_v",
            Self::ChordArrangement => "solidcore::prism::profile::flat_pieces",
            Self::FitSize => "solidcore::blend::fillet_executive::session::fit_size::bands_meet_at",
        }
    }
}

impl core::fmt::Display for Owed {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.name())
    }
}

/// An entity's recorded accuracy and its basis. Stored as `Option<Recorded>` on an edge,
/// a vertex or an edge use: `None` means within the body's resolution stamp.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Recorded {
    /// The accuracy.
    pub acc: Accuracy,
    /// Where it came from.
    pub basis: Basis,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_hold_at_most_four_keys_in_order() {
        assert_eq!(
            Reads::new(&[3, 1, 2]).map(|r| r.keys().to_vec()),
            Some(vec![3, 1, 2])
        );
        assert_eq!(Reads::new(&[1, 2, 3, 4, 5]), None);
        assert_eq!(Reads::new(&[]), Some(Reads::NONE));
        assert!(Reads::NONE.keys().is_empty());
        assert_ne!(Reads::new(&[1, 2]), Reads::new(&[2, 1]));
    }

    #[test]
    fn a_record_carries_its_certificate() {
        let cert = Cert {
            claim: Claim::EndsAtVertex(EdgeEnd::End),
            bound: Length::from_mm(1.0e-6),
            method: Method::Interval,
            reads: Reads::new(&[10, 11]).unwrap_or(Reads::NONE),
        };
        let rec = Recorded {
            acc: Accuracy::new(Length::from_mm(1.0e-6)).unwrap_or(Accuracy::ZERO),
            basis: Basis::Certified(cert),
        };
        assert!(matches!(rec.basis, Basis::Certified(c) if c.reads.keys() == [10, 11]));
    }

    #[test]
    fn sampled_dominates_a_join_and_names_its_proof() {
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1.0e-7),
            method: Method::Krawczyk,
            reads: Reads::NONE,
        };
        let rib = Basis::Sampled {
            owed: Owed::RibTrace,
        };
        let seam = Basis::Sampled {
            owed: Owed::TraceAtSeam,
        };
        for kept in [
            Basis::Measured,
            Basis::Stated,
            Basis::Certified(cert),
            Basis::Unproven(cert),
        ] {
            assert_eq!(kept.join(rib), rib);
            assert_eq!(rib.join(kept), rib);
            // Unproven and Measured are unchanged by a join of non-Sampled bases.
            assert_eq!(kept.join(Basis::Measured), kept);
            assert_eq!(kept.owed(), None);
        }
        assert_eq!(seam.join(rib), rib);
        assert_eq!(rib.join(seam), rib);
        assert_eq!(rib.owed(), Some(Owed::RibTrace));
        for o in Owed::ALL {
            assert_eq!(Owed::from_name(o.name()), Some(o));
            assert_eq!(o.to_string(), o.name());
        }
        assert_eq!(Owed::from_name("ribtrace"), None);
    }
}
