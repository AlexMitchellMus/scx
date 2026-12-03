# 73 - Step 5: the general surface-surface intersection

Written for solidcorex, 2026-11-27. Trust: pin READ (both of its SSI implementations, the corpus
report and the crate's history table), design JUDGED, costs INFERRED from the pin's recorded
timings (no new pin measurement was run for this note; row SM11 runs it). Proposed for review.

## 1. The question

`scx-boolean` refuses every pair of faces whose surfaces have no closed-form intersection here:

- stage 4 (72 §14.24, BO2) answers `Closed::General` from `scx_ssi::analytic::intersect` with
  `BooleanUnsupported::SsiPair { a, b, kinds }`, after BO2b's proof that the faces are apart has
  failed (72 §14.30). Any NURBS face is `Unsupported(Nurbs)` before that;
- stage 5 (72 §14.26, BO3) answers `BooleanUnsupported::Pcurve { operand, face }` when a new
  loop needs a pcurve that `scx_surface::pcurve_of` has no closed form for. Two unit spheres at
  the origin and at `(1, 0, 0)` already stop here: their circle `x = 1/2` is exact in 3D, but
  it is neither a parallel nor a meridian of either sphere (`two_spheres_need_a_fitted_pcurve`);
- BO2b's apartness proof is first order (1-Lipschitz level functions bisected to depth 8), so an
  oblique pair that misses by less than about half its smallest box is refused, not dropped.

This note designs step 5's general SSI for NURBS, quadrics and tori. It covers seeds and loop
detection, tracing, the tangent and singular cases, exact pcurves, termination and determinism,
typed errors, and how the result enters SS4's tangency rule and the BO stages. It ends with a
recommendation, an adversarial pass, builder rows, costs against the pin, test truths, open
questions and a proposed 04 row.

## 2. What exists

### 2.1 In solidcorex

| Piece | Where | What it gives step 5 |
|---|---|---|
| analytic SSI | `scx-ssi::analytic` (63 §5, SS1 to SS5) | plane sections of every analytic kind, coaxial sections, two spheres; one depth rule for tangency (SS4); `Intersection { Pieces { curves, points }, Coincident, Empty }`, curves along `n_a x n_b`, `Contact { Transversal, Tangent }` |
| exact pcurves | `scx_surface::pcurve_of` | lines and conics on a plane, rulings, parallels, the cylinder's ellipse (`AngleWave2`), meridians and tube circles (`AngleLine2`); `NoClosedForm` and `CrossesPole` otherwise |
| Bernstein tools | `scx-algo::bernstein` (`Bernstein2`, `bernstein_roots`, `Bounded`) | sign and range enclosures of tensor Bernstein forms |
| interval Newton | `scx-algo::krawczyk` (`krawczyk`, `krawczyk_region`, `ProvedRoot`) | existence and uniqueness proofs in boxes |
| branch and bound | `scx-algo::global_solve` (with `&mut Budget`, `&Stop`) | all roots of a square system over a box, refusing on budget |
| pair search | `scx-algo::box_tree` (`BoxTree::pairs`) | candidate pairs without the all-pairs loop |
| Bézier split | `scx-nurbs::bezier` | pieces by knot insertion, subdivision, degree elevation |
| surface tools | `scx-surface` (`invert`, `nurbs_invert`, `to_nurbs` with the D13 quarter-arc uv, curve-surface `intersect`), `scx-nurbs-surface::enclose` | seeds on boundaries, rational forms of analytic surfaces |
| accuracy records | `scx-brep::record` (`Recorded { acc, basis: Measured, Certified(Cert), Unproven(Cert), Stated }`) | where a certified curve's bound is kept |

What is missing: any curve that is not a line or a conic, any pcurve that is not a closed form,
and any proof that a pair has no loop inside it.

### 2.2 The pin's two implementations

The pin has two SSI codes (`solidcore/docs/ssi.md`).

**The port of SMLib's marcher**, which solidcore calls. Its seeds come from a leaf-pair global
solve, boundary curves against the other surface, and interior seeds only where the normals differ
by at least 5 degrees at the guess and 2 at the solution. Its tracing is a predictor along
`n1 x n2` and a corrector (`refine_point`) solved against a plane through the guess. The span test
looks at 5 interior samples. The step halves on rejection and grows by 1.5 when easy, the first
step is 100 times the approximation tolerance, and there is a 5000-point cap. The output is a C0
cubic B-spline in 3D and both uvs on one knot vector. Seven fixes (WR-74 to 80, 550) patched
tangent contacts, a tangent-curve tracer by Levenberg-Marquardt, singular splits and the pole
tangent. Corpus: 78 of 119 pass (SMLib's own C++: 81). It misses small loops and touch points,
because a seed needs a boundary crossing or a large normal angle.

**The `ssi` crate** (MIT OR Apache-2.0, relicensed by its author, not called by solidcore),
10,861 lines. Corpus: 118 of 119 pass. Median 0.60 ms per case against SMLib 1.0.1's 1.08 ms
(`crates/ssi/README.md`, history table, last row). Its design:

1. Bézier pieces of each patch, made once.
2. Piece pairs halved until they are apart (boxes, or slabs across a normal-cone axis) or
   loop-free (normal cones disjoint, by `acos` with a 1e-9 slack).
3. In a loop-free pair, every curve meets the pair's boundary, so the seeds are the boundary
   curves of each piece against the other piece.
4. The march: predictor along `nA x nB`, a Newton corrector held to a plane across the curve.
   Tolerance 1e-11 times the sine of the angle, maximum step 0.02 of the size, maximum turn
   0.06 rad, link 1e-7, resolution 1e-5, a pair budget of 2,000,000, `Unfinished` after 100,000
   steps, a pad of `1024 eps |x|`, a link floor `8 sqrt(eps |x|)` for grazing seeds.
5. The field path (`trace2d.rs`, the largest file): when one side has an implicit form `f`
   (analytic, or an exact algebraic form to degree 10 found from a composition-matrix null vector
   and proved by composition), `g = f(P(s, t))` is a Bernstein polynomial over the other side's
   piece. Cells are proved by sign, by monotone sweeps, or as holding one critical point (Hessian
   sign plus gradient winding: a touch or a branch point). Tangent curves are valleys of `g`
   (contact order up to 4). Poles of the other surface are divided out. A clear band of 1e-14.
6. Local Taylor fields with proved error bounds (`taylor.rs`) when neither side has an implicit
   form: 17 ms each, tried last.
7. Coincidence from all-zero coefficients (`coincide.rs`), the plane-sphere circle radius as
   `sqrt((R - |d|)(R + |d|))` with a compensated `d` (`quadric.rs`), densification by Hermite with
   Fritsch-Carlson limits (`densify.rs`).
8. Errors `Tangent { at, detail: String }`, `BadPatch(String)`, `Stalled(V3)`, `ExitDiverged`,
   `Unfinished`.

The unsolved case is `y23_fig1d_two_quads` (refused, not wrong).

Neither implementation certifies the B-spline between its points; both test samples. The pin's
documented target (§8 of `docs/ssi.md`) is an interpolation remainder with derivatives enclosed
over the span box, plus a Krawczyk existence and uniqueness proof. Its invariants 1 to 15 hold
here too:

- closed forms first;
- no thresholded samples;
- drop only by proof;
- one knot vector;
- splits at seams and branch points;
- touch points as points;
- no duplicates;
- refusal by name;
- bit-identical output.

### 2.3 Lessons taken from the pin

1. Seeding decides correctness. The marcher scores 78 of 119 and the `ssi` crate 118, and they
   march in much the same way. The difference is that the crate proves where curves can be
   (apart, loop-free) before it marches.
2. The field path is the workhorse. Every analytic surface has an implicit form, and so does a
   torus (a quartic), so every pair with one analytic side reduces to a 2D zero set. A 2D zero
   set can be proved cell by cell, and a 3D march cannot.
3. Closed forms in front pay twice: the plane and sphere pairs got 3 to 4 times faster, and two
   1e-7 loops that the field read as rounding came out right.
4. The tolerances are idiom to remove: `acos` with a 1e-9 slack, `1024 eps` pads, the
   `8 sqrt(eps)` link floor, the 100,000-step cap, the `/64` budget for B-spline pairs, string
   details. Each one becomes outward rounding, a `Budget`, or a typed cause.
5. The Taylor fields cost 17 ms each. Step 5 refuses that case by name first and builds the
   fields only if the corpus or the Boolean cases need them.
6. The pin's patent note (`docs/ssi.md`): US 12,229,885 claims choosing intersection points by
   thresholding distances at sample points. Here a point comes from a Newton or Krawczyk root,
   or from a bracketed root of a Bernstein form, and never from a sample under a threshold.

## 3. Literature and other kernels

- **Sederberg and Meyers 1988** (CAGD 5(2), "Loop detection in surface patch intersections"):
  if the Gauss maps of two patches are disjoint (no normal of one parallel to a normal of the
  other), the intersection inside the pair has no closed loop and no singular point. Each
  component then meets the pair's boundary. Their test uses separating planes of the tangent
  cones and is tighter than disjoint normal cones. **Adopted** as the loop-free test, with cones
  first because they are cheap.
- **Sinha, Klassen and Wang 1985; Kriezis, Patrikalakis and Wolter 1992**: a closed loop inside
  a pair contains a point where the two normals are collinear (a critical point of the distance
  along a common normal). Solving for those points with interval methods finds every small loop
  and touch, and gives each one a seed. **Adopted** as the fallback when the cone test fails, in
  place of halving down to the resolution.
- **Hohmeyer 1992**: Gauss-map tests on the sphere of directions, tighter than cones. Noted as a
  later refinement if cones split too often.
- **Barnhill and Kersey 1990; Grandine and Klein 1997**: marching and its step control, and
  the formulation as a differential-algebraic system. They give the step rules of §4.4.
- **Hoffmann 1990** (the dimensionality paradigm) and **Patrikalakis and Maekawa 2002** (the
  survey): the cases of tangency and singularity; the second fundamental form difference at a
  singular point.
- **Miller and Goldman 1995**: quadric pairs whose intersection degenerates into conics and
  lines. Those are the cases where a marcher meets tangent lines and branch points. **Adopted**
  as closed forms (§4.2).
- **Dupont, Lazard, Lazard and Petitjean 2008** (research 69 I2): exact parametrisation of
  every quadric pair. It is **truth only**: it needs exact arithmetic and radicals, and its code
  is not permissive.
- **Yang, Jia and Yan 2023** (TOG): guaranteed topology for free-form pairs. It is the source of
  the field and critical-cell approach. The corpus's six cases built from its data stay
  excluded until their licence is confirmed (04).
- **Dokken**, approximate implicitisation (GoTools, docs only): it could serve for seeding. It
  is not adopted, because the exact implicit forms of degree 4 and below cover what the corpus
  needs.
- **Moore 1977; Krawczyk**: interval Newton existence and uniqueness, already in `scx-algo`.
- **Fritsch and Carlson 1980**: monotone Hermite limits, used for densifying output.

Other kernels (research 66 §8):

- truck and verb mesh both surfaces and then refine. That is **rejected**, because a loop
  smaller than the mesh is missed.
- OCCT's IntPatch and IntWalk walk with a step control like the pin port's (docs only).
- SISL subdivides with loop detection, which is the shape this note adopts (65 row 5).

65 §5.3's verdict stands: adopt the `ssi` crate's design as the base, keep analytic pairs in
front, and use `BoxTree::pairs` instead of all-pairs tests.

## 4. Design

### 4.1 Pipeline

```
intersect_surfaces(a, ae, b, be, acc, res, budget, stop)
  1. analytic::intersect            closed forms (today's, plus §4.2)        -> done
  2. pieces + pairs                 Bézier pieces, BoxTree pairs, proved apart -> dropped
  3. coincidence                    all-zero field / shared form               -> Coincident
  4. per remaining pair, in order:
       loop-free?  cones, then Sederberg-Meyers, then the critical-point solve
       field path  if either side has an implicit form (every analytic kind)
       march       otherwise
  5. link arcs across pairs, split at seams, poles and singular points
  6. certify each span; emit curves, points and contacts
```

Each stage either answers or hands on a typed reason. No stage returns an empty result in place
of an error.

### 4.2 Closed forms added in front

These pairs are where a general method struggles, because their exact answers have tangent lines
or branch points. Their inputs are common in modelling (fillets, pipes, saddles), so they get
closed forms in `scx-ssi::analytic`, with the existing depth rule deciding tangency:

| pair | answer |
|---|---|
| two cylinders with parallel axes, distance `e` | two lines, one tangent line (`e = r1 + r2` or `|r1 - r2|`), coincident (`e = 0`, equal radii), or empty |
| two cylinders of equal radius whose axes meet | two ellipses in the bisecting planes, crossing at two points (branch points as points) |
| cylinder or cone pairs sharing an inscribed sphere (Miller-Goldman) | two conics in planes through the tangent circle's chord, meeting at two points |
| a torus and a bitangent plane through its centre at `sin t = r/R` | two Villarceau circles of radius `R`, meeting at the two tangent points |
| a sphere and a cylinder, cone or torus with its centre on the axis | already coaxial (SS3) |

These are found by tests on the frames and radii, within the tolerance, as SS3's axis test is.
Each must also say `General` when its near case lies past the tolerance, so the general path sees
the near-degenerate pair.

### 4.3 Pieces, pairs and the proof of apartness

- A NURBS face splits into Bézier pieces once (`scx-nurbs::bezier`). An analytic face uses its
  rational form from `to_nurbs` (D13 quarter-arc uv) only for enclosures. Points are always
  evaluated and refined on the exact analytic surface.
- `BoxTree::pairs` gives the candidate pairs of the two faces' piece boxes, grown by the
  coincidence.
- A pair is dropped only by proof:
  1. its boxes are disjoint;
  2. it is apart across the slab of a normal-cone axis;
  3. with an implicit side, the field `g = f(S_B)` has one strict sign over the piece (every
     Bernstein coefficient the same sign, with the rounding bound of the coefficients' formation
     added outward).

  This replaces the pin's `1024 eps |x|` pads with bounds computed from the arithmetic.
- A pair that is neither apart nor loop-free is halved on its longer parameter side. If a piece
  falls below the resolution without being decided, the pair is refused as `Unresolved { at,
  size }`. That is the one place where the resolution enters as a size.
- BO2b stays in front as stage 4's cheap filter (3 to 7 µs on pairs that touch). It never gives
  answers, only drops pairs that are proved apart.

### 4.4 Loop-free pairs and seeds

**Normal cones**:

- Each piece's normal cone is the axis and half-angle of an enclosure of its normals, from the
  Bernstein form of `S_u x S_v`, rounded outward.
- The pair is loop-free when the cones of `nA` and of both `nB` and `-nB` are disjoint.
- The test compares cosines, `axisA . axisB` against `cos(alphaA + alphaB)`, with outward
  bounds. It does not use `acos` with a slack.

**Sederberg-Meyers**: when the cones overlap, this tighter sufficient test runs before any split.
It looks for two planes, one through each cone, that separate the tangent planes.

**The critical-point solve**:

- When a pair is still undecided after two or three halvings, `global_solve` runs on the system
  `nA(u, v) x nB(s, w) = 0`, `(SA - SB) x nA = 0` (four independent equations in four unknowns
  after choosing two components).
- No root proves the pair loop-free, and seeds come from its boundary.
- Each root proved by Krawczyk is a collinear-normal point at a signed distance `d`:
  - `|d|` greater than the coincidence: it rules out loops through that point only;
  - `|d|` within the coincidence: a touch point or a singular point of the curve, classified in
    §4.6;
  - otherwise: a loop around the point, seeded by marching out from it along the minor axis of
    the difference of the second fundamental forms.
- This finds a 1e-7 loop without halving the pair 20 times, and it is how the pin crate's
  `c7_tiny_loop_*` cases are met without a closed form.

**Seeds in a loop-free pair**:

- Each piece's four boundary curves are intersected with the other surface by the curve-surface
  intersection in `scx-surface`.
- Each root is a Krawczyk-proved point, never a thresholded sample.
- Seeds are kept in a fixed order: by pair, then boundary side, then parameter.
- A seed on a boundary shared by two pairs is the same seed, found once by the lower pair index,
  so arcs link exactly.

### 4.5 Tracing

**The field path** applies when either side is analytic or has a proved implicit form. It is the
default for quadrics and tori.

- `g(s, w) = f_A(S_B(s, w))` in rational Bernstein form over B's piece. The degree is
  `deg f_A x deg S_B` per variable: 4 for two quadrics, 8 for a torus against a quadric. Which
  side is `f_A` is decided by the lower degree and then by operand order, so the result is fixed.
- Cells are proved by sign (no curve), by a monotone gradient component (the curve is a graph
  crossing the cell once per branch), or as holding one critical point. A critical point is
  classified by the sign of the Hessian: definite with `g` clear of zero means no curve; definite
  with `g` within the band means a touch point; indefinite with `g` within the band means a node,
  so two branches crossing.
- The zero set is traced in B's uv with Newton on `g` alone (one equation in two unknowns, with a
  cross line). The 3D curve is `S_B(q(t))`, and the pcurve on A is A's chart inverse (§4.7).
- Tangent curves are valleys: `g >= 0` everywhere with `min g` inside the band along a curve where
  `grad g = 0`. Contact of order 2 comes first; orders 3 and 4 (the pin's later rows) are a
  follow-up.
- Poles of B (a sphere or cone's apex in its NURBS form) are divided out of `g` as the pin does.

**The march** is for NURBS against NURBS with no implicit form (or one of degree above 4):

- Predictor along `t = nA x nB / |nA x nB|`. The corrector is Newton on the 4-unknown system
  `SA(u, v) - SB(s, w) = 0` plus `(x - x0) . t0 = h`, the plane across the curve at the step
  length.
- Step control by three bounds, each an analytic estimate and not a sample count:
  1. turn: `h kappa <= theta_max`, with `kappa` from the curve's second derivative (the normal
     curvatures of both surfaces along `t`);
  2. chord deviation: `kappa h^2 / 8 <= acc`;
  3. conditioning: the corrector's tolerance scaled by `sin(angle(nA, nB))`.

  A rejected step halves. If `h` falls below `res` the march refuses as `Stalled { at, step }`.
- An arc ends where it leaves the pair through a seed (linked), returns to its own start (a
  loop, only possible in a pair proved to contain one), or reaches a singular point found in
  §4.4.
- Arc length inside a pair is bounded by the pair's box diagonal times a factor from the
  normal-cone separation, so the step count is bounded. The `Budget` is charged one unit per
  step and per pair, with no fixed cap.

### 4.6 Tangent and singular cases

| case | found by | answer |
|---|---|---|
| isolated touch (spheres tangent, plane on a torus top) | a critical point with a definite relative form, `|d|` within coincidence | `IntersectionPoint`, `Contact::Tangent`, at the deepest point (SS4's rule) |
| node: two branches crossing (Steinmetz, Viviani, Villarceau) | a critical point with an indefinite form `II_A - II_B` and `|d|` within coincidence | a point that is a vertex; four arcs leave along the null directions of the form |
| tangent curve (cylinder on cylinder along a line, sphere in a cylinder) | a field valley, or a closed form | `IntersectionCurve` with `Contact::Tangent` |
| contact of higher order (tacnode, cusp, a degenerate form) | the form is singular within its bound | refused as `Singular { at, kind }` |
| coincident patches | all-zero field coefficients, or a shared form | `Intersection::Coincident` (SS4) |

The topology claim is made **up to the coincidence**, as SS4's depth rule already makes it. Two
loops passing within the tolerance of each other are a node, and a gap within it is a touch.
Truth for the closed-form tests is exact. A test perturbed below the tolerance expects the
tolerance's answer, and the truth tables say so.

At every node the three classic cases have indefinite relative forms:

- Steinmetz at `(0, R, 0)`: `diag(1/R, -1/R)`;
- Viviani at `(2a, 0, 0)`: `diag(1/(2a), -1/(2a))`;
- Villarceau at the tangent points: the torus's own indefinite form.

So all three are ordinary nodes, not refusals.

### 4.7 Pcurves

Two different needs:

**(a) Exact 3D curves on analytic surfaces.** This covers the two spheres, an oblique cone
section, an off-axis circle on a sphere and a plane's ellipse on a torus. A new exact kind is
proposed:

```rust
/// The uv of a 3D curve on an analytic surface, by that surface's closed-form chart
/// inverse: exact, at the edge's own parameter (04 11-27).
Curve2::OnChart(OnChart { curve: Curve, chart: Chart, turn: [i32; 2] })
```

- `Chart` is a small value in `scx-curve` with a kind, a frame and radii (plane, cylinder, cone,
  sphere, torus).
- The uv is `chart.inverse(curve.eval(t))`. Its derivatives come by the chain rule from the
  curve's.
- The angle branch is the integer turn count at the span's start, unwrapped by continuity. A
  curve through a pole, an apex or a torus's inner seam is split there first (`CrossesPole`
  stays the rule).
- It is exact, cheap (one `atan2` and one `asin` or `hypot` a point), keeps the edge's
  parameter, and removes the two-sphere `Pcurve` refusal outright.

**(b) Marched and field curves.**

- The march and the field trace already produce both uvs. The curve is stored as three B-splines
  on one knot vector: 3D, uv on A, uv on B (pin invariant 4).
- On an analytic side, the uv B-spline can instead be `OnChart` of the 3D B-spline, which is
  exact against the 3D curve and removes one certificate. This is chosen when the side is
  analytic.
- On a NURBS side, the uv B-spline is certified (§4.8).

(c) Reframing a sphere so its circle becomes a parallel is rejected: it rewrites geometry the
Boolean did not change.

### 4.8 Certification

A marched or field curve claims, on every knot span `[t_i, t_{i+1}]`:

1. `|c(t) - S_A(p(t))| <= eps` and `|c(t) - S_B(q(t))| <= eps`, for all `t`;
2. a unique true intersection point lies within `eps / sin(theta_min)` of `c(t)` on the cross
   plane at `t`.

The proof:

- the residuals are enclosed by interval Bernstein or mean-value forms of the compositions over
  the span, split until they are under `eps`;
- **parametric Krawczyk** proves the second claim: Krawczyk on the cross-plane system with `t`
  as an interval over the span and the unknowns in a box of that radius about `(p(t), q(t))`.
  One proof covers the whole span, not samples.

At the span's end points the Krawczyk roots are the knots' points.

The proof is recorded as `EdgeGeom::accuracy = Recorded { acc: eps, basis: Certified(cert) }` and
likewise on each use. A span that cannot be certified is split. If it cannot be split further it
is refused as `Uncertified { at }`; it is never kept with an `Unproven` basis by default.

### 4.9 Termination and determinism

**Termination.** Every loop is bounded:

- subdivision stops at the resolution (then `Unresolved`);
- `global_solve` uses the caller's `Budget`;
- marching steps are at least `res` long, inside a bounded arc;
- certification splits stop at `res`.

Every unit of work is charged to `&mut Budget` and checks `&Stop` per pair. There are no fixed
caps, so the pin's `Unfinished` after 100,000 steps and the `/64` budget for B-spline pairs go.

**Determinism.** Bit-identical across runs and platforms:

- pairs in `BoxTree::pairs` order, re-sorted by piece indices;
- seeds sorted by (pair, side, parameter);
- arcs linked by seed identity, not by a distance search;
- no hash-order iteration;
- every function is `fmath` (correctly rounded) and there is no fused contraction.

The output is independent of the order in which pairs are examined, because each pair's answer
depends only on the pair.

### 4.10 Typed errors

```rust
#[non_exhaustive]
pub enum SsiError {
    /// A pair neither proved apart nor loop-free at the resolution.
    Unresolved { at: Point3, size: Length },
    /// The march could not step at the resolution.
    Stalled { at: Point3, step: Length },
    /// A contact this method has not built: a tacnode, a cusp, contact of order above 2.
    Singular { at: Point3, kind: SingularKind },
    /// A span whose certificate could not be closed at the resolution.
    Uncertified { at: Point3 },
    /// The caller's budget ran out, or it was stopped.
    Budget(Exhausted),
    Stopped,
}
```

- A surface that cannot be read is already typed upstream (`scx-nurbs`), so the pin's
  `BadPatch(String)` has no arm here.
- `ExitDiverged` does not exist, because exits are seeds proved in advance.
- `scx-boolean` maps each cause into `SsiPair { a, b, kinds, cause }`, so a refusal names its
  reason.
- There is no `Option` where failure is meant, and no empty answer in place of a refusal.

### 4.11 The API and the plug-in points

- `scx_ssi::intersect(a, ae, b, be, [Accuracy; 2], Resolution, &mut Budget, &Stop) ->
  Result<Intersection, SsiError>`. It calls `analytic::intersect` first and the general path on
  `General`. `IntersectionCurve.curve` gains a kind for the certified curve (three B-splines and
  the certificate), next to the exact `Curve`.
- **SS4**: the depth rule and `Contact` carry over unchanged. Touch points and tangent curves from
  §4.6 are given at the deepest point, as the analytic pairs give them.
- **Stage 4 (BO2)**: `General` no longer refuses. It calls the general path. BO2b stays as the
  filter in front. The splitting of curves at merged points through both faces works on any
  curve, because it uses the curve's evaluation and the face tests.
- **Stage 5 (BO3)**: `exact_loops` accepts `OnChart` and the certified uv B-splines. The
  `Pcurve` refusal remains only for a NURBS face crossed by an exact curve that no march
  produced. That case gets its uv by marching the curve against the face, the same corrector
  with one surface.
- **The brep**: `EdgeShape::Curve` holds `Curve::Nurbs` for the certified 3D B-spline, with the
  certified accuracy recorded. The definition (the two faces) is recoverable from the edge. 01
  C10's procedural `AnyCurve` arm is not needed for step 5 (open question 1).
- **BO5**: the expected-`Unsupported` tests (tpipe, cylinder and sphere on and off the seam,
  torus and sphere, torus and box) turn into results, judged against the truths of §9 and the
  pin's volumes. The 04 row for BO5 changes with them.

## 5. Recommendation

1. Add the Miller-Goldman degenerate pairs and the Villarceau planes as closed forms (§4.2).
2. Add the exact `Curve2::OnChart` pcurve (§4.7a). This removes every `Pcurve` refusal for exact
   curves on analytic surfaces, two spheres included, before any marching exists.
3. Port the `ssi` crate's design as idiomatic Rust in `scx-ssi::general`:
   - Bézier pieces through `BoxTree::pairs`;
   - proofs of apartness with outward rounding;
   - loop-free by certified cones, then Sederberg-Meyers, then the critical-point solve;
   - the field path whenever a side is analytic (every BO pair today);
   - the march for NURBS against NURBS;
   - Taylor fields deferred, refused as `Unresolved` for now.
4. Certify every span by residual enclosure plus parametric Krawczyk, recorded as
   `Basis::Certified`.
5. Typed `SsiError`, `Budget` and `Stop` termination, fixed orders. BO2b stays as the filter in
   front.

Order: rows SM0 to SM2 unblock two spheres and the degenerate quadric cases at once. SM6 (field
path) unblocks every analytic Boolean in BO5. SM7 (march) is needed only once NURBS faces enter
the Boolean.

## 6. Adversarial pass

| Case against | Weight | Answer |
|---|---|---|
| Port the SMLib marcher, as solidcore did: it is the pin and has years of fixes | strong for parity | It scores 78 of 119 and misses small loops and touches by design (interior seeds need a 5 degree normal angle). Truth over pin: the crate's 118 is the better base. The marcher's step control still informs §4.5. |
| Mesh then refine (truck, verb): simple, fast, robust on big curves | medium | It misses loops below the mesh size, with no way to know. Rejected (research 66). |
| The field path alone, never a march: one method, provable | medium | NURBS against NURBS without an implicit form of degree 4 or below has no field. The pin needed exact forms to degree 10 or 17 ms Taylor fields for those. The march stays for them. |
| Exact algebraic parametrisation for every quadric pair (Dupont 2008): exact topology | medium | It needs exact arithmetic on floating input, radicals, and code that is not permissive. Used as the truth for tests, not at run time. |
| `OnChart` is not a B-spline: tessellation, export and STEP want NURBS pcurves | real | Tessellation evaluates it like any `Curve2`. STEP export fits a B-spline at export with a certified bound, paid only on export. The alternative (fit at the Boolean) pays on every Boolean and loses exactness. |
| A new `Curve2` kind needs chart maths in `scx-curve`, below `scx-surface` | real | The chart inverse is closed-form trigonometry on a frame (a few dozen lines). Putting a `Chart` value in `scx-curve` keeps the layering. The other choice, an `AnyCurve2` in `scx-surface`, is open question 2. |
| Certifying every span costs time the pin never spends | real | Estimated at 20 to 40 percent over the uncertified march (§8). The record is the contract (Certified versus Unproven). A measured cost above 2x the uncertified path reopens this. |
| A node claimed within the tolerance may truly be two loops 1e-17 apart in the input doubles | real, small | The same rule SS4 applies to tangency. The claim is up to the coincidence, and the truth tables state the tolerance's answer for perturbed cases. |
| The critical-point system is singular at tangent contacts, so Krawczyk cannot prove its roots | real | Such pairs fall back to halving, then to `Unresolved` or `Singular`, named. Nothing is dropped. |
| The closed forms of §4.2 multiply special cases | medium | Each is a frame-and-radius test of the kind SS3 already does. Without them the general path meets its hardest inputs (branch points and tangent lines) on the most common modelling shapes. |
| BO2b and SM4's apartness proofs overlap | low | BO2b costs microseconds and drops most far pairs before pieces are built. SM4 proves what BO2b cannot (second order, field sign). Both stay, and BO2b gains nothing new. |
| Deferring the Taylor fields leaves `y23_fig1a`-class cases refused | low | Those are free-form pairs of degree 8 whose data is excluded. They are refused by name until the corpus or a model needs them. |

## 7. Builder rows (§11 style)

```
SM0 (truths) ──┬─> SM2 (closed forms)
               │
SM1 (OnChart) ─┼──────────────────────────────────────┐
SM3 (API, errors) ─> SM4 (pieces, apart) ─┬─> SM5 (loop-free) ─> SM7 (march) ─┐
                                          └─> SM6a (field) ─> SM6b (critical) ─┤
                                                                SM8 (certify) <┘
SM10 (corpus scorer, after SM3) ............................. runs as rows land
SM9 (BO integration: after SM1, SM6b, SM8) ─> SM11 (cost against the pin)
SM12 (deferred: Taylor fields, implicit forms of NURBS)
```

| Task | Crate | What | Depends on | Model |
|---|---|---|---|---|
| SM0 | testkit | the closed-form truths of §9: curves with residual and topology, Boolean volumes and areas, perturbed variants with the tolerance's expected answer | — | Sonnet |
| SM1 | curve, surface | `Curve2::OnChart` with `Chart`, its evaluation and derivatives, turn tracking; `pcurve_of` returns it for every exact curve on an analytic surface that does not cross a pole or apex; BO3's two-sphere test turns into a result | — | Opus |
| SM2 | ssi (`analytic`) | §4.2's closed forms: parallel cylinders, equal cylinders with meeting axes, Miller-Goldman conic pairs, Villarceau planes; branch points as points; `General` past the tolerance | SM0 | Opus |
| SM3 | ssi | the `intersect` API with `Budget` and `Stop`, `SsiError`, the certified-curve kind in `IntersectionCurve`, stubs that refuse by name | — | Opus |
| SM4 | ssi (`general`) | Bézier pieces, `BoxTree::pairs`, apartness by boxes, slabs and field sign with outward rounding, halving to `Unresolved`, coincidence from zero fields | SM3 | Sonnet |
| SM5 | ssi | certified normal cones, the Sederberg-Meyers test, the critical-point solve with classification; boundary seeds by curve-surface roots in a fixed order | SM4 | Opus |
| SM6a | ssi | the field path: implicit forms of the analytic kinds (torus quartic included), `g` in rational Bernstein form, sign and monotone cells, the trace in uv, the chart inverse for the other side | SM4 | Opus |
| SM6b | ssi | critical cells (touch, node), valleys of order 2 (tangent curves), poles divided out | SM6a, SM5 | Opus |
| SM7 | ssi | the march: corrector, step control by turn, deviation and conditioning, linking, nodes from the relative form, `Stalled` | SM5 | Opus |
| SM8 | ssi | output on one knot vector (Hermite, Fritsch-Carlson), residual enclosures, parametric Krawczyk per span, `Basis::Certified`, `Uncertified` | SM6a, SM7 | Opus |
| SM9 | boolean | stage 4 calls `scx_ssi::intersect` on `General`, `SsiPair` carries the cause; stage 5 takes `OnChart` and certified uv; the BO5 tests turn into results judged on SM0's truths; 04 BO5 updated | SM1, SM6b, SM8 | Opus |
| SM10 | ssi (tests) | the ssi-corpus runner and scorer on the permissive cases (the six built from Yang data excluded), verdicts against truth | SM3 | Sonnet |
| SM11 | bench | per-pair cost against the pin crate and the pin's Boolean, with side-channel timers, on the corpus and the BO5 cases; no committed counters | SM9, SM10 | Sonnet |
| SM12 | ssi | deferred: Taylor fields, exact implicit forms of NURBS patches of degree 4 or below, contact of order 3 and 4 | SM8 | Opus |

SM0, SM1 and SM3 can start at once. SM1 alone clears the two-sphere refusal.

## 8. Expected cost per pair against the pin

From the pin's recorded timings (the crate's README history and research 72 §14.26, §14.30). The
estimates are labelled as estimates. Row SM11 measures them.

| pair class | pin | expected here | basis |
|---|---|---|---|
| closed-form analytic pair (today's and §4.2) | the crate's `quadric.rs` and plane pairs, about 0.15 to 0.2 ms (3 to 4 times under its 0.60 ms median); the port marches them | 1 to 10 µs (SS1 to SS5 are closed forms; BO2b 3 to 7 µs) | measured for SS1-SS5 and BO2b; the new forms are the same shape |
| exact curve's pcurve on an analytic face (two spheres) | the port fits one in the march | under 1 µs per evaluation (`OnChart`), nothing up front | inferred |
| quadric against quadric, general (sphere-cylinder, tpipe) | crate median 0.60 ms per case | 0.2 to 0.6 ms: degree-4 field, the same cells, plus certification | inferred from the crate plus §4.8 |
| torus against quadric or plane (spiric, torus-sphere) | inside the crate's 0.60 ms median; field of degree 8 | 0.5 to 2 ms | inferred |
| NURBS against NURBS, marched | SMLib 1.08 ms median, crate 0.6 to 2 ms | 1 to 3 ms with certification (20 to 40 percent over uncertified) | inferred |
| free-form with no implicit form | crate Taylor fields, 17 ms each (3.8 s on `y23_fig1a`) | refused (`Unresolved`) until SM12 | by design |
| the two-sphere union, whole Boolean | pin 31.8 ms (22.0 ms in `intersect_insert_relate`) | SSI part microseconds; the Boolean bounded by stages 5 to 7, not by SSI | measured pin; inferred here |

Watch: the field path's degree 8 for tori is the expected hot spot. If SM11 measures more than
2 times the crate on torus pairs, the torus's coaxial and plane closed forms should take more of
them, and the field should be built on the lower-degree side.

## 9. Test truths

All of these are exact. A test checks:

- the residual of each output point on both surfaces;
- the Hausdorff distance to the closed form in both directions;
- the topology (number of curves, closed or open, the points);
- for a Boolean, the volume and area.

**Sphere and sphere.** Centres `c1`, `c2`, radii `r1`, `r2`, `d = |c2 - c1|`.

- `a = (d^2 + r1^2 - r2^2) / (2d)` from `c1` along the axis; the circle's radius is
  `rho = sqrt((r1 - a)(r1 + a))`.
- It meets when `|r1 - r2| < d < r1 + r2`. Equality gives a touch point; `d = 0` with
  `r1 = r2` gives coincidence.
- Unit spheres at `0` and `(1, 0, 0)`: the plane `x = 1/2`, `rho = sqrt(3)/2`. The circle stays
  clear of both spheres' poles, so `OnChart` serves on both faces.

**Perpendicular cylinders** (`x^2 + y^2 = r^2`, `y^2 + z^2 = R^2`, `r <= R`):

- `x = r cos t`, `y = r sin t`, `z = +/- sqrt(R^2 - r^2 sin^2 t)`: two closed loops for `r < R`.
- At `r = R` (Steinmetz) the loops become two ellipses in the planes `z = x` and `z = -x`,
  crossing at `(0, +/-R, 0)`: two nodes.
- Bicylinder volume with modulus `k = r/R`: `V = (8/3) R [ (R^2 + r^2) E(k) - (R^2 - r^2) K(k) ]`.
  At `r = R` this is `16 R^3 / 3`, and the area is `16 R^2`.
- At `r = 1.5`, `R = 2` (the tpipe radii): `V = 26.1131656` (checked by quadrature), and each
  loop is 9.887974 long.
- The pin's tpipe union volume is 308.9567. It is the pin's figure, to be re-derived in SM0 from
  the lengths and the bicylinder volume.

**Skew perpendicular cylinders** (the second axis offset by `e` across both axes,
`(y - e)^2 + z^2 = R^2`, `r < R`): `z = +/- sqrt(R^2 - (r sin t - e)^2)`. There are two loops
when `e < R - r`, a node at `e = R - r`, one loop when `R - r < e < R + r`, and a touch at
`e = R + r`.

**Parallel cylinders**, axes `e` apart:

- two lines at `x = (e^2 + r1^2 - r2^2) / (2e)` along the axes;
- one tangent line at `e = r1 + r2` (`Contact::Tangent`);
- coincident at `e = 0` with equal radii.

**Sphere and cylinder** (sphere radius `rho` at distance `e` from the axis of a cylinder of radius
`r`): `x = r cos t`, `y = r sin t`, `z = +/- sqrt(rho^2 - r^2 - e^2 + 2 r e cos t)`, with the
sphere centre on the x axis.

- Viviani: `e = r = a`, `rho = 2a`. The curve is `x = a(1 + cos t)`, `y = a sin t`,
  `z = 2a sin(t/2)` for `t` in `[0, 4 pi)`, a figure eight with a node at `(2a, 0, 0)`.
- The pin's BO5 case has the sphere centre 5 from the axis.

**Torus and plane.** Torus `(x^2 + y^2 + z^2 + R^2 - r^2)^2 = 4 R^2 (x^2 + y^2)`.

- `z = h`: circles of radius `R +/- sqrt(r^2 - h^2)`, already coaxial; a tangent circle at
  `|h| = r`.
- Plane `y = d`, parallel to the axis (spiric sections,
  `(x^2 + d^2 + z^2 + R^2 - r^2)^2 = 4 R^2 (x^2 + d^2)`):
  - `d = 0`: two tube circles;
  - `0 < d < R - r`: two ovals;
  - `d = R - r`: a figure eight with a node at `(0, R - r, 0)`;
  - `R - r < d < R + r`: one oval;
  - `d = R + r`: a touch point.
- A bitangent plane through the centre at `sin t = r/R`: two Villarceau circles of radius `R`,
  centres `r` from the torus centre, meeting at two nodes.

**Coaxial pairs.** Already solved and tested (SS3). They stay as regression truth.

**Tiny loops.** A plane at depth `delta` into a sphere of radius `R` gives a circle of radius
`sqrt(delta (2R - delta))`. With `delta = 1e-7` it is reached by the critical-point solve on a
NURBS sphere (the corpus's `c7_tiny_loop_*`) and by the closed form on an analytic one.

**Corpus.** ssi-corpus (MIT OR Apache-2.0): 119 cases, the six built from Yang et al. data
excluded per 04. The scorer's verdicts are kept (CRASH, ERROR, INCOMPLETE, WRONG TOPOLOGY,
INACCURATE, PASS, `acc_tol = 10 tol`), but judged against the truth stored with each case, not
against the pin's output.

## 10. Open questions

1. **`EdgeShape` against 01 C10.** C10 puts the intersection curve as a procedural `AnyCurve`
   arm with its evaluator. The brep's `EdgeShape::Curve` holds a plain `Curve`. Proposed: step 5
   stores the certified 3D B-spline as `Curve::Nurbs` with a `Certified` record. The definition
   is recoverable from the edge's two faces, and the procedural arm waits until refinement past
   the recorded accuracy is needed. This needs a ruling that amends C10.
2. **Where `OnChart` lives.** One choice is a `Chart` value in `scx-curve` (keeps `Curve2` whole,
   adds a little trigonometry below `scx-surface`). The other is an `AnyCurve2` in `scx-surface`
   wrapping `Curve2` (keeps layers pure, and every pcurve consumer changes type). Proposed: the
   first.
3. **Topology up to the coincidence** at nodes and touches (§4.6). Proposed as SS4's rule
   extended. It needs a ruling because it makes a topology claim, not only a geometric one.
4. **01 D10's eager fitter.** With `OnChart` and co-marched uvs, the fitter is needed only for
   STEP export and for exact curves on NURBS faces. Proposed: D10 narrows to that.
5. **Porting the pin crate's code itself.** The licence allows it (MIT OR Apache-2.0). Each file
   still needs the idiom hunt: string errors, fixed caps, ad hoc pads, `Option` returns. The rows
   above assume a port with rewrites, not a copy.
6. **The six corpus cases from Yang data.** They stay excluded until the licence is confirmed
   (04). SM10 is sized without them.

## 11. Proposed 04 row

| 11-27 | Proposed (R73, research 73), for review. Step 5's SSI has five layers, in this order. (1) Closed forms first: today's SS1 to SS5, plus parallel cylinders, equal cylinders with meeting axes, Miller-Goldman conic pairs and Villarceau planes, each `General` past the tolerance. (2) Exact pcurves for exact curves on analytic surfaces: `Curve2::OnChart`, the closed-form chart inverse at the edge's own parameter, split at poles. (3) Then `scx-ssi::general`, the pin `ssi` crate's design ported as idiomatic Rust: Bézier pieces through `BoxTree::pairs`; pairs dropped only by proof with outward rounding; loop-free by certified normal cones, Sederberg-Meyers, then a Krawczyk critical-point solve that seeds loops and classifies touches and nodes by `II_A - II_B`; the field path whenever a side has an implicit form, the march otherwise; Taylor fields deferred and refused. (4) Each span is certified by residual enclosure plus parametric Krawczyk and recorded as `Basis::Certified`; three B-splines share one knot vector. (5) Refusals are typed `SsiError` (`Unresolved`, `Stalled`, `Singular`, `Uncertified`, budget, stop), carried in `SsiPair`; there are no fixed caps, and order is fixed. Topology is claimed up to the coincidence, as SS4 does. BO2b stays as the filter in front. Change if: SM11 measures certification above 2 times the uncertified path, the torus field path above 2 times the pin crate, or C10's procedural arm is ruled needed for step 5. |

## 12. SM0 as built (11-27)

Branch `sm0`. New files only: `scx-testkit/src/ssi_truth.rs` (one `mod` line in `lib.rs`) and
`scx-testkit/tests/ssi_truth.rs`. No `scx-ssi` or `scx-boolean` source is touched. The module
states §9's truths as data a test can ask: each `Truth` holds the two surfaces (`Surf`: signed
distance and normal, so a residual is a distance), the curves (`TruthCurve`: a pure function of
one parameter, its domain, `Loop` or `Line`, and the length where known), the nodes (point plus
every `(curve, parameter)` that reaches it), isolated touches, and `tangent` and `coincident`.
`Truth::placed(&Rigid)` moves the whole answer; `Truth::hausdorff(candidate, n)` gives the two
one-sided distances; `Truth::residual`, `Truth::nearest` are the per-point checks.

**Cases.** `sphere_sphere` (circle, touch, coincident, empty; `sphere_sphere_frame` gives the
circle's frame), `tiny_loop`, `cylinders_perpendicular(r, R, e)` (two loops, Steinmetz with two
nodes, a figure eight at `e = R - r`, one loop, a touch), `cylinders_parallel` (two lines,
tangent line, coincident), `sphere_cylinder` and `viviani(a)`, `torus_plane_parallel` (the five
spiric sections with the figure eight and the touch), `torus_villarceau`. Boolean figures:
`bicylinder_volume`, `bicylinder_area`, `t_union_volume`, `sphere_lens_volume`,
`sphere_union_area`, with `ellip_k` and `ellip_e`.

**Decisions, with the cases for and against.**

1. *Analytic parameter through a square-root end.* A loop with `z = sqrt(g(t))` has vertical
   tangents where `g = 0`; a plain `sqrt` there is not smooth, and the ends are where a marcher
   is tested. For an oval the truth uses `phi = phi0 cos(th)`: `cos phi - cos phi0 = f sin^2(th) / 2`
   with `f` analytic and positive, so the signed `z = sin(th) sqrt(K f / 2)` is analytic through
   both ends. For a figure eight it uses the half angle (`z = 2 sqrt(e r) sin(t/2)`, Viviani's own
   form). For: exact points and derivatives at the ends, one parameter for the whole loop. Against:
   the parameter is not the cylinder's angle for the one-loop skew case (documented per case).
   The tests therefore also compare against naive two-family parametrisations (by angle, and by
   height `z`) that share no code.
2. *Lengths.* `length` is `Some` for circles, the Steinmetz ellipses (`4 sqrt(2) R E(1/2)`) and
   Viviani (`8 sqrt(2) a E(1/2)`) in closed form, and for the concentric perpendicular loops
   (`e = 0`, the tpipe's 9.887974) by trapezoid of the exact speed (geometric convergence, 4096
   nodes). Every `Some` is checked in the tests against Romberg-extrapolated chord lengths, which
   use no derivative. `None` elsewhere (skew loops, spiric ovals): no closed form was derived.
3. *Nodes are tangent points.* In every case here the surfaces are tangent at a node (Steinmetz,
   Viviani, the skew figure eight, the spiric figure eight, the Villarceau pair); the tests assert
   parallel normals at every node and touch. A transversal node does not occur in this set.
4. *Exact comparisons.* Touch, node and tangent classes compare on exact `f64` (on `d^2` for
   spheres and parallel cylinders), as the constructors' arguments are the caller's exact numbers;
   the tests also straddle each critical value by 1e-9 to show the class flips.
5. *Elliptic integrals by AGM, with `S`.* `E = K (1 - S)`; the bicylinder's `(R^2 + r^2) E - (R^2 - r^2) K`
   is written `r^2 K (2 - S - S/m)` and the area's `E - (1 - m) K` as `K (m - S)`. The first form
   lost 5e-12 relative at `r/R = 0.003` against quadrature; the second does not cancel. (A first
   AGM loop with the tolerance `1e-17 a` never ended: `a - b` stalls at one ulp.)
6. *Villarceau and the figure eight come from the quartic's own roots* in the tests (a quadratic
   in `x^2` per height), not from the tube-circle picture the truth uses.

**Verified.**
- Bicylinder volume `16 R^3 / 3` at `r = R` (and the limit `r -> R(1 - 1e-9)`), `26.1131656` at
  `r = 1.5`, `R = 2` (to 5e-8), against two independent quadratures (slices across `y`, slices
  across `x`) at five radius pairs to 1e-12 relative; the area `16 R^2` and the elliptic area
  against a direct sum of the two cylinders' parts.
- The tpipe union volume is `102.5 pi - V/2 = 308.956664169885` (the branch is inside the pipe
  over half the bicylinder; it equals the recipe table's value to 1e-9). The pin's figure
  308.956697417 (308.9567) is 3.3e-5 above it: the pin's error, not the truth's (`bug:tee-union-volume-high`). Each tpipe loop is
  9.887974 long.
- Every curve sample has residual below 1e-14 R on both surfaces; loops close; nodes sit on the
  claimed parameters; `placed` keeps all of it under a random rigid motion.
- Tiny loop `delta = 1e-7`: radius `sqrt(delta (2R - delta))`, residual below 3e-15; the cap area
  `2 pi R delta` from two routes. The checker's `acos` loses digits at small `delta`; its tolerance
  scales as `8e-16 / delta`.
- Sphere lens and union area against slice integrals and a bisected-boundary polar integral.

**Not done here.** The perturbed variants with the tolerance's expected answer (§7 SM0) wait for
the tolerance model of SM3; the NURBS-sphere form of `c7_tiny_loop_*` is SM5's test. No truth for
sphere-cylinder with the sphere centre off the plane of the axes (not a closed form of this kind).
`nearest` samples 512 parameters and narrows the six lowest local minima by golden section (about
800 evaluations; a crossing needs more than one minimum: a first version with one missed a point
near a node by 2.6e-3). Test time: the first version took 78 s wall (3 CPU minutes) because
`nearest` (4096 samples) was called about 12,000 times per case; now the default run is 1.1 s
(8 s with the build) and the `_full` sweeps (`-- --ignored`: all five radius pairs, 40 sphere
pairs, 8 rigid motions, every naive vertex and 600 truth samples per comparison) are 12.7 s. The
default run checks every 16th naive vertex against the same tolerance and 150 truth samples. CI
runs the ignored sweeps next to the nurbs ones.

## 13. SM1 as built (11-27)

SM1 adds `Curve2::OnChart`, `scx_curve::{Chart, ChartKind, OnChart}` (the 04 R73 ruling: `Chart`
lives in `scx-curve`), `Surface::chart`, the `pcurve_of` fallback that makes it, its record form,
and the stage-5 and mass wiring. The two-sphere Boolean is now a result: the imprint's counts and
`check`, and union, subtract and intersect each pass `scx_check::contract` and match the
closed-form volume to `1e-9`.

### 13.1 The value: `OnChart { curve, chart, over, reference }`

```rust
pub struct Chart { /* frame, sense, kind */ }      // Chart::new(frame, sense, kind) -> Result
pub enum ChartKind { Plane, Cylinder { radius }, Cone, Sphere, Torus { major } }  // non_exhaustive
pub struct OnChart { /* curve, chart, over, reference */ }
// OnChart::new(curve, chart, over: Extent1d, reference: [Point2; 2]) -> Result
// point, jet::<D>, point_over::<T>, jet_over::<T, D>, domain, reversed, restrict, shifted
```

- **The chart is the surface's own uv** (63 D13), not an angle. Each periodic direction is
  `Arcs::of_direction`: per quarter (or half) arc, `u = (q + 1/2) L + tau / a` with
  `tau = b' / (|(a, b)| + a')`, `(a', b')` turned back by the arc's middle. So there is no
  `atan2` or `asin`: only ring operations and one square root per direction (73 §4.2 expected one
  `atan2` and one `asin` a point).
- **Derivatives are Taylor arithmetic through that formula**: the 3-D curve's jet gives the local
  coordinates' series, a square-root series gives `|(a, b)|`, a series quotient gives `tau`
  (`Arcs::direction_series`, new). The value and every derivative are the closed form's, in `f64`
  and in `Ivl` (generic over `Trig`, `TERMS = 16`). An interval box takes every arc it meets, each
  clipped to its quarter, and joins them.
- **The uv is only C1 across an arc join.** The NURBS-compatible parameter of a quarter arc is not
  the angle, so `u''` jumps at each join (on the two-sphere circle, from `-0.234` to `+0.234`).
  This is the surface's own uv, so it is correct, not a defect; it is why the mass enclosure needed
  §13.5's split rule.
- **A point within `NEAR = 4 eps` of a break** takes the arc the curve is moving onto, from the
  sign of the zero component's first nonzero later coefficient (`Approach` flips odd orders), and
  the break's exact value. A point exactly on a break whose side cannot be decided joins both.
- **The cone** needs no size: on the surface `v = z`, and the nappe is the one with `r + k v > 0`,
  as `Cone::uv_in`; a curve on the other nappe fails the lifting check. **The sphere's `v`** is the
  half arc at `(rho, z)`, in `[0, 1]`; at an exact pole the value is undefined, which `pcurve_of`
  never produces (§13.3).

### 13.2 The branch: `over` and a reference line, not `turn: [i32; 2]` (deviation from §4.2)

A turn count at the span's start cannot place a closed curve's lift: its two ends are the same
point with lifts a period apart, so the branch at `t` needs the span as well. `OnChart` keeps the
span `over` and a reference line, given by its uv at `over`'s two ends. At `t` each periodic
coordinate is the principal value plus the whole periods that bring it nearest the line at `t`.

- **The line is centred on the curve.** The maker takes the chord between the curve's lifted ends
  and moves it to the middle of the band the lifted values span about it, then accepts while the
  band is under half a period wide. The nearest lift is the curve's own while every value is under
  half a period from the line; centring leaves a quarter period to spare. Built first with the
  chord itself (a quarter period either side of it), the accepted set depended on where the span
  started: a tilted circle whose chord sat off-centre was refused though its band was narrow.
  Adversarially: the centred line accepts strictly more curves than the chord rule with the same
  margin, and the band is measured on the same samples as before (§13.3).
- In intervals the lift is applied to **each arc's value before arcs are joined**. Built first the
  other way (lift after the join), a box straddling the period break held the whole period, never
  narrowed, and the two-sphere union's contract failed `SignUndecided`. A test now asserts that the
  interval width shrinks with the box.
- `reversed` negates `over` and swaps the reference's ends; `restrict` keeps both (the lift is a
  property of the maker's span, not of the restricted one); `shifted` moves the reference by whole
  periods. Both
  `scx-brep` users of `shifted` (`pcurve`, `draft::transform::aligned`) take the new arm; the
  transform's uv map still answers `None` for `OnChart` (it rebuilds through `pcurve_of`).
- **Edges are not split at seams.** 73 §4.2 and the brief expected a split at seams; the lift makes
  it unnecessary, and the two-sphere edge is one full-circle use crossing the seam in its interior.
  Poles and apexes still split (`CrossesPole`).

### 13.3 `pcurve_of`: OnChart after the closed forms, never instead of them

`pcurve_of` tries the closed forms first, unchanged (`Line2`, `AngleLine`, `AngleWave`, ...). Only
where they answered `NoClosedForm` does it call `on_chart`, so pairs that had a closed form pay
nothing new. `on_chart`:

1. Takes `surface.chart()`; a NURBS surface has none, so it stays `NoClosedForm`.
2. Off the plane and cylinder, checks the axis at `DENSE = 64` samples. An end within `tol` of the
   axis returns `None` (so `NoClosedForm`; the uv there is a whole line). An interior approach (a
   local minimum of `rho` no larger than the chord between its neighbours, refined by golden
   section, `GOLDEN_STEPS = 120`) within `tol` is `CrossesPole { at }`, so the caller splits there.
3. Unwraps each periodic coordinate along the samples, halving a step while it turns by an eighth
   of a period or more (`MAX_HALVINGS = 40`). The start is placed in the surface's window.
4. Measures, per periodic coordinate, the band of the lifted values about the chord between the
   lifted ends. A band half a period wide or more is refused (`None`); otherwise the reference line
   is the chord moved to the band's middle (§13.2). Then it makes the `OnChart` and runs the
   existing 9-sample lifting check.

Adversarial notes: the pole check and the deviation check are sampled, not certified. A curve that
dips to the axis between samples, within `tol` and narrower than `1/63` of the span, is missed, and
its pcurve is then undefined near the dip. This is the same exposure as the 9-sample lifting check
the closed forms already carry. A certified version (an interval bound of `rho` over each sample
gap) is an open question below, not done here.

### 13.4 Record form

`Curve2Kind::OnChart = 8` (`"on_chart"`): the 3-D curve, the chart, then `over` and the
reference as six floats. `Chart` records its tag (`ChartTag`, `"chart"`: plane 0, cylinder 1,
cone 2, sphere 3, torus 4), frame, sense, and the one size a kind's uv depends on (the
cylinder's radius, the torus's major radius).
Reading revalidates through `Chart::new` and `OnChart::new`. The round-trip property test draws
OnChart as its ninth kind.

### 13.5 Mass and stage 5

- Stage 5 (`scx-boolean`) needed no code change: once `pcurve_of` answers, the two-sphere
  imprint goes through. Only the tests changed.
- `scx-mass` `curve_breaks`: an OnChart's own breaks are its 3-D curve's (a NURBS curve's knots).
  Its arc joins lie on the surface's break lines and are found as crossings, as for the angle
  kinds.
- `scx-mass` enclosure, one rule changed. A cell on a `v` break line was always split along `s`.
  When the line is crossed by the trim itself (the span's end `v(t)` moves across it along `t`),
  splitting `s` never takes the cell clear: the two-sphere lens sat at 131,072 cells (the cap) with
  its enclosure 18 wide. Now such a cell splits along whichever of `t` or `s` contributes more to
  its `v` range. Before OnChart no trim whose `v` varies crossed a `v` join (sphere trims were
  latitudes and meridians), so this was latent. The lens now settles in 662 cells.

### 13.6 Tests

- `scx-curve` `chart` (8 tests): the value is the surfaces' inverse bit for bit; jets of
  off-axis curves against the chain rule; the angle kinds' pcurves reproduced; a break takes the
  side asked for; the lift follows the span past a turn; intervals enclose the `f64` values and
  narrow with the box; the axis and a pole are undefined; bad data is refused.
- `scx-surface` `pcurve`: `other_curves_go_through_the_chart` (40 random tilted small circles on
  spheres: lifting, start in the window, first derivative by the chain rule within `1e-11 r`);
  `a_curve_through_a_pole_is_split_there` (a circle through the pole: `CrossesPole` within
  `1e-7`; one ending on it: `NoClosedForm`; one clear of it: `OnChart`).
- **Changed on purpose**, in `refusals_are_typed`: the ellipse on a cone, the hyperbola on a cone,
  and the small tilted circle on a sphere were asserted `NoClosedForm` (the hyperbola case also
  that the message names "hyperbola"). They now assert `Ok(Curve2::OnChart(_))`, because these are
  exactly the pairs OnChart is for. The refusal and its message are still covered by the NURBS
  surface case (`NoClosedForm { Line, Nurbs }`, "NURBS surface", `Unsupported`).
- **Changed on purpose**, in `scx-brep` `refusals_by_cause`: an oblique section of a sphere and an
  ellipse section of a cone, each alone in a loop, were asserted `NeedsFit` from the exact pcurve
  writer. `pcurve_of` now gives them `OnChart` (asserted), and the writer reaches the cause that
  `NeedsFit` hid: each goes round the axis, so alone it winds (`Winds`, as a lone parallel does).
  `NeedsFit` (`Unsupported`, `pcurve_needs_fit`) is still covered, by a circle on a plane given as
  a NURBS surface.
- `scx-record` `geometry`: OnChart in the round-trip pool.
- `scx-boolean`: `two_spheres_need_a_fitted_pcurve` (proved stage 5 refused
  `Unsupported(Pcurve)`) is replaced by
  `two_spheres_cut_each_other_along_a_circle_through_the_chart` (counts `[3]` and `[2]`,
  `check`), and `two_unit_spheres_a_radius_apart_unite_subtract_and_intersect` is new (contract,
  and volumes `8 pi/3 - 5 pi/12`, `4 pi/3 - 5 pi/12`, `5 pi/12` to `1e-9`).

### 13.7 Cost

Evaluation, a release build, mean of 2,000,000 parameters across the span (throwaway timer, not
committed; the main box, 11-27):

| curve on surface | kind | `point` | `jet::<2>` |
| --- | --- | --- | --- |
| sphere latitude | `AngleLine` | 29–31 ns | 31 ns |
| sphere latitude | `OnChart` | 45–47 ns | 59–60 ns |
| cylinder oblique section | `AngleWave` | 47 ns | 49 ns |
| cylinder oblique section | `OnChart` | 42 ns | 46 ns |
| tilted sphere circle | `OnChart` (no other kind) | 45 ns | 59 ns |
| plane line | `Line2` | 1.5 ns | 1.4 ns |
| plane line | `OnChart` | 10 ns | 14 ns |

`OnChart` costs about what the angle kinds cost (one square root and a quotient per periodic
direction, against their own arc parameter) and is never chosen where they apply (§13.3); against
`Line2` it is 7–10 times dearer, which is why the plane keeps `Line2`. Making one costs the 64
samples, their unwrapping and the lifting check, only on pairs that had no closed form before.

Mass: the two-sphere lens went from the cell cap (131,072 cells, enclosure 18 wide, `CellCap`) to
662 cells (`Reached`). Over the scx-mass and scx-boolean suites, 468 enclosures took 401,984 cells
before the split rule and 401,935 after (49 fewer), counted with a side-channel counter that
was not committed, before the latest merge of `main`.

### 13.8 Open questions

1. **Inverting a point onto an OnChart pcurve** (`Curve2` inversion) answers `Unsupported`, as for
   other non-line kinds. Callers that need it go through the 3-D curve.
2. **`draft::transform`'s uv map** answers `None` for OnChart and rebuilds through `pcurve_of`.
   A rigid motion that keeps the surface's frame could carry it exactly.
3. **Certified pole and deviation checks** (§13.3) in place of sampling.
4. **01 D10's fitter** narrows further: exact curves on analytic faces never need it now. It
   remains for NURBS faces and STEP export (§10 item 4).

## 14. SM3 as built (11-27)

SM3 lays down the public API of `scx_ssi::general`, the typed `SsiError` and its plumbing into
`scx-boolean`. The body refuses every pair. This section records what was built, where it departs
from §4.10 and §4.11, and the case for and against each choice.

### 14.1 What exists

- `scx_ssi::SsiError` (`crates/scx-ssi/src/error.rs`) is §4.10's enum, `#[non_exhaustive]`:
  `Unresolved { at, size }`, `Stalled { at, step }`, `Singular { at, kind: SingularKind }`,
  `Uncertified { at }`, `Budget(Exhausted)` and `Stopped`.
  - `kind()` is `Unsupported` for the four refusals, `Exhausted` for the budget and `Cancelled`
    for the stop (62).
  - `name()` gives the stable names `ssi_unresolved`, `ssi_stalled`, `ssi_singular` and
    `ssi_uncertified`, and the budget's and stop's own names.
  - `at()` gives the named point, or `None` for the budget and the stop.
  - The one-line Display names the point and the size or step in mm. `From<Exhausted>` and
    `From<Stopped>` exist, so `budget.charge(n)?` and `stop.check()?` work.
- `SingularKind` (`#[non_exhaustive]`) has two variants. `DegenerateForm` is a collinear-normal
  point whose relative form is singular within its bound: a tacnode, a cusp or a touch of order
  above 2, not told apart. `HighOrderTangency` is a tangent curve of order above 2, which is
  SM12's.
- `scx_ssi::general::intersect(a, ae, b, be, [Accuracy; 2], Resolution, &mut Budget, &Stop) ->
  Result<Traced, SsiError>` charges one unit, then polls the stop, as `global_solve` orders them.
  It then refuses with `Unresolved`:
  - at the middle of the overlap of the two certified boxes `Surface::box_over(extent)`, or of
    their union when they do not overlap;
  - with `size` set to that box's longest side;
  - or, if a box cannot be enclosed, with an infinite size at the middle of the two extents'
    middle points.
- `scx_ssi::intersect` takes the same arguments and returns `Result<Answer, SsiError>`, where
  `Answer` is either `Closed(analytic::Intersection)` or `Traced(general::Traced)`. It tries the
  closed forms first. The closed forms charge nothing and do not poll the stop.
- The answer types (`general/traced.rs`):
  - `Traced { branches, nodes, touches }` (`#[non_exhaustive]`, `Default` = no meeting, proved).
  - `Branch { curve: Arc<NurbsCurve<3>>, pcurves: [Curve2; 2], contact: Contact, ends: Ends,
    certificate: Certificate }`.
  - `Ends::{Closed, Open { start, end }}`, `End::{Rim(Rim), Node(usize)}` and `Rim::{A, B, Both}`.
  - `Node { point, uv: [Point2; 2], kind: NodeKind }`, with `NodeKind::{Crossing, Pole, Seam}`
    (`#[non_exhaustive]`).
  - `Touch { point, uv: [Point2; 2] }`.
  - `Certificate { to_intersection: Length, on_surface: [OnSurface; 2] }`
    (`#[non_exhaustive]`, so only this crate builds one), and `OnSurface::{Exact, Within(Length)}`.
  - `Certificate::curve_cert(reads)` and `OnSurface::cert(reads)` give the `scx_num::cert::Cert`
    records (`CurveToIntersection` by `Krawczyk`, `PcurveOnSurface` by `Interval`). The caller
    supplies the keys. An exact pcurve has no record.
  - Since row `PF816` the field is `curve: CurveBound`: `ToIntersection(d)` for a crossing and
    `ToSurfaces(d)` for a contact, whose record is `CurveOnSurfaces` by `Bernstein`
    (`CurveBound::cert`). See research 88, "PF816 as built".
- In `scx-boolean`:
  - `BooleanUnsupported::SsiPair` gains `cause: SsiError`, and its Display appends the cause's
    line.
  - `BooleanError::of_ssi(cause, a, b, kinds)` maps the budget to `Exhausted`, the stop to
    `Cancelled`, and any refusal to `SsiPair` with it as the cause.
  - Stage 4 does not call the general method yet; that is SM9. Its pre-check `apart` now returns
    the first region its bisection could not clear (`Option<Extent3d>`, `None` = proved apart)
    instead of `false`. The refusal is `Unresolved` at that region's middle, of its longest
    side.
  - A face with no box at this point is now `Defect(NoFaceBox)`, which matches that variant's
    contract. It was a bare `SsiPair` before. It cannot happen, because pairs come from the box
    tree.

### 14.2 Decisions, for and against

1. **A separate `Traced`, not a certified kind in `IntersectionCurve` (departs from §4.11 and
   §7's SM3 row).**
   - For:
     - `IntersectionCurve` is read field by field in stages 4 and 5, which BO4 is editing now. A
       new kind there forces a match arm in every reader before any of them can use it.
     - A traced branch carries what a closed-form piece does not: two pcurves, its ends, and its
       certificate. A closed-form piece carries its exact span and overlap flags instead.
     - `Answer` keeps the two apart where they differ, and SM9 reads both.
   - Against:
     - Stage 4 has two answer shapes to split at merged points.
     - §4.11's single `Intersection` would let `exact_loops` read one list.
   - Held: SM9 can convert a `Traced` into stage 4's records in one place. Folding the types
     later is cheap, but splitting them after readers depend on a merged type is not.
2. **`Answer` at the top level, not `Result<Intersection, SsiError>`.**
   - For: it follows from decision 1, and the caller sees which method answered.
   - Against: a caller that wants "just the curves" matches twice. No such caller exists yet.
3. **The certificate as bounds plus `Cert` builders, with no keys stored.**
   - For: `scx-ssi` sits below `scx-brep` and knows no entity keys. `Cert` already lives in
     `scx-num`, so the records the body stores are built from this type with no new type.
   - Against: a branch's certificate holds one bound per claim, not one per span. SM8 may want
     per-span bounds, which is why `Certificate` is `#[non_exhaustive]`.
4. **`OnSurface::Exact`.** SM1's `OnChart` pcurve is exact and carries no record.
   - Against: a seam or pole split still needs the chart's turn tracking. That is SM1's, not a
     bound.
5. **`End::Node(usize)` indexes `Traced::nodes`.**
   - For: there is one owner for each node, and no `Rc` graph.
   - Against: an index can be stale if a caller edits the lists. The fields are public for
     reading, and the crate builds the lists. No setters are offered.
6. **`Rim::Both`** names a corner where both extents' boundaries meet within the coincidence.
   The alternative was two ends, which would double-count the exit.
7. **Coincident pieces (all-zero fields, SM4) are not a field yet.** `Traced` is
   `#[non_exhaustive]` so SM4 can add one without breaking callers.
   - Against: SM4 must decide the shape (a uv region on each side) before SM9 reads it.
8. **`SsiPair` holds a full `SsiError`, though `Budget` and `Stopped` never go there**
   (`of_ssi` routes them to the Boolean's own variants, and the field's doc says so).
   - Against: a narrower `SsiRefusal` type would make the bad state unrepresentable.
   - Held: it would duplicate four variants and their names for a state that one constructor
     already rules out. `BooleanUnsupported` is `#[non_exhaustive]`, so tightening the field
     later breaks only this crate.
9. **`BooleanError` and `BooleanUnsupported` lose `Eq`**, because the cause holds `Point3` and
   `Length`, which are `f64`. Nothing outside `scx-boolean` names either type, so `PartialEq` is
   enough for the tests.
10. **Stage 4's cause comes from BO2b's bisection, not from the stub.**
    - For: the region it names really is the undecided one. On the torus and block it is a
      0.14 mm piece holding the touch, where the stub would name the faces' whole overlap.
    - Against: this is a touch to `faceface.rs` beyond the error type. BO4 does not edit that
      file, and the change is only `apart`'s return type and the construction site.
11. **The stub's region is the box overlap.**
    - For: it is deterministic, symmetric in the operands, and lies inside both surfaces' boxes.
    - Against: it says nothing about where the surfaces really meet. It is replaced by SM4's
      first undecided pair.

### 14.3 Tests

- `scx-ssi` `general::tests` has 10 tests:
  - a general pair (tpipe; a NURBS sphere against a plane) is refused as `Unresolved` inside
    both boxes, with one unit spent;
  - the budget is charged before the stop is polled, and the budget answers when both apply;
  - the closed forms answer first with no budget and the flag set, and spend nothing;
  - the same bits on every run and under any budget that suffices;
  - swapped operands name the same place;
  - every cause's kind, name, Display and `at()`;
  - the `?` conversions;
  - the certificate's records;
  - the empty trace.
- `scx-boolean`:
  - `expect_ssi_pair` now checks that the cause is `Unresolved` and is the same in either operand
    order;
  - the torus-and-block test checks that the named region holds the touch and is small.
- No test was removed.

### 14.4 Added cost

- The general stub is not on any Boolean path.
- `apart` returns a box it already held instead of a `bool`. The refusal path builds one
  `SsiError` (a midpoint and a longest side) once per refused Boolean.
- No loop gained work.

### 14.5 Ruling (11-27)

The coordinator accepted SM3 as built.

- `Answer` and `Traced` stay separate from `IntersectionCurve` for now, as a stepping stone. SM9
  merges them.
- SM9 also narrows `SsiPair`'s cause to a refusal-only type, so that `Budget` and `Stopped`
  cannot be represented there (§14.2 items 1 and 8).

## 15. SM4 as built (11-27)

SM4 cuts each surface into pieces with certified boxes, pairs them with `BoxTree::pairs`, and
drops a pair only by proof. `general::intersect` now answers a proved-empty `Traced` for pairs
that are truly apart, and refuses the rest as `Unresolved` at the first piece pair it could not
clear. The Bézier-level proofs that need implicit forms (field sign) wait for SM6a.

### 15.1 What exists

- `general::Candidates` (`general/pieces.rs`), with `Piece { uv, bbox }` and `PiecePair`:
  - `Candidates::new(a, ae, b, be, acc, res, budget, stop)` builds each surface's cells (the
    knot-span rectangles of `Surface::to_nurbs`, u-major; the whole extent as one cell where the
    form cannot be built), each with `Surface::box_over`. It pairs them through `BoxTree` and
    keeps the pairs the slab proof does not drop. `pairs()` is the survivors, in ascending piece
    order, for SM5 and SM6a.
  - `apart(&pair)` is the proof (boxes, then slabs). `halve(&pair, budget, stop)` splits one
    piece in two and returns the child pairs that survive; `settle(pair, front, ..)` halves
    round by round until nothing survives (`None`: proved) or it must give up (`Some(pair)`).
  - A pair at the resolution, or whose pieces cannot be split in `f64`, is `Unresolved` where it
    lies. That ends every halving, so no fixed depth exists.
- `Surface::range_along(dir, uv) -> Option<Ivl>` (`scx-surface`, `enclose.rs`): a certified
  range of `dir . S` over a box. Analytic kinds use the mean-value form with the partials
  enclosed by their own formulas in a ring of value-with-partials (`Grad`, intervals), met with
  the natural range; NURBS uses `partials_over_piece` per knot span. A flat piece seen along its
  normal has a width second order in its size.
- Proofs and their rounding:
  1. Boxes. `BoxTree` tests `a.min > b.max + t`, so it is given `t = tol + 4 eps (reach + tol)`
     (rounded up, `reach` the largest coordinate of any box): that exceeds the rounding of the
     sum, so a dropped pair is apart by more than `tol` in the reals. Child pairs use interval
     subtraction.
  2. Slabs. Along the unit normal `n` of either piece at its middle, the two ranges are apart
     by more than `tol |n|`, with `|n|` an interval upper bound. No `acos`, no pad.
- `Traced::coincident: Vec<analytic::Overlap>` (see 15.2 item 3).
- The Cargo graph gained `scx-algo` and `scx-nurbs-surface` for `scx-ssi`.

### 15.2 Decisions, for and against

1. **Halving is a method for SM5, with a width limit in `intersect`.**
   - For: with no loop-free test yet, a pair that the surfaces cross can never be proved apart
     and would be halved down to the resolution. `intersect` therefore gives a piece pair up
     when the surviving front of its descendants holds more than `FRONT = 24` pairs. A
     near-miss keeps a narrow front at the nearest points. A crossing widens it every round.
   - Against: `FRONT` is a fixed number, though a policy of effort and not of proof (it never
     drops a pair; only the refusal depends on it). SM5's loop-free test replaces it as the
     stop. 8, 12 and 24 were measured (15.4); 24 is what proves two unit spheres `2^-10` and
     `2^-20` apart.
2. **Field-sign proof deferred to SM6a** (§4.3 item 3). It needs the implicit forms and the
   rational Bernstein `g` that SM6a builds. For a plane side the slab is that proof.
3. **Coincident pieces.** `Traced` gains `coincident: Vec<analytic::Overlap>`, the closed
   forms' own type (convex polygons in both surfaces' uv, vertex for vertex).
   - For: SM9 reads one shape for `Closed::Coincident` and the general method.
   - Against: a NURBS-on-NURBS overlap may not be a convex polygon. Held: it is then split into
     convex pieces by whoever proves it.
   - Nothing fills it in SM4. The proof is an all-zero field (SM6a), and a slab alone cannot tell
     a coincident patch from one that only lies in the same plane beside it.
4. **Analytic ranges are not taken from the rational NURBS image.** `to_nurbs` rounds its
   control data (the quarter arc's middle weight is `cos(pi/4)`), so a hull range from it is
   not certified. Ranges use each kind's own formula instead.
   - Against: the kinds' interval boxes are loose (a unit sphere's whole box is 20 percent
     wide), so near-touching analytic pairs cost many halvings (15.4).
5. **Region of a surviving pair.** The overlap of its boxes, or their union when rounding leaves
   none (the pair survived by the coincidence alone). `Unresolved` names the middle of that
   region.
6. **Halving rule.** The piece to split comes from the axis along which the ranges overlap
   least (the wider piece), and its split side from the narrower range along that axis (box
   length without an axis). A split by box length alone stalled on cylinders (it halved their
   height forever along the tangent line).

### 15.3 Tests

`general::tests::apart` (9 tests): separated pairs (sphere over and under a plane, two
spheres, a cylinder beside a plane, spheres also as NURBS) at gaps `4` to `2^-20` are proved
empty where `testkit` says the whole surfaces do not meet; the SM0 truths (`sphere_sphere`,
`cylinders_parallel`) decide spheres and parallel cylinders through and past the touch;
gaps at, inside and past the coincidence, and crossings, are never dropped; a refusal at a touch
names it; halving proves what the cells cannot; a pair dropped by `apart` is far apart by
sampling; the same bits every run, swapped, and under the exact budget (one unit less is
`Budget`); a set stop; the tolerance is the coincidence. `scx-surface` has two tests of
`range_along`. In `general::tests`, three assertions changed (the refusal names a piece pair,
not the whole overlap, and spends more than one unit); none was removed.

### 15.4 Measured (release, throwaway harness, not committed)

Pairing at the cell level against the pin's `ssi` crate, on all 119 corpus cases as exact
NURBS patches (pin: its Bézier pieces and all pairs of `pieces_apart`, pad 1e-9; here:
`Candidates::new`, tol 1e-9):

| | pin | here |
|---|---|---|
| median per case | 12.7 us | 211 us (2.3 to 68 times) |
| surviving cell pairs, total | 2,083 | 2,736 (more in 22 cases, same in 97, fewer in none) |

- The cost is the certified enclosures (`box_over`, `partials_over_piece` at each slab), not the
  tree. The pin takes its boxes and slabs from control points, uncertified.
  `nurbs_invert.rs` already extracts Bézier nets with error bounds, so a hull range along `n`
  would be certified and as cheap as the pin's. That is the next step if SM11 finds this
  matters.
- `intersect` end to end (cells and halving to the refusal): 116 of the 119 cases (they cross)
  are `Unresolved`, 3 are proved empty. Median 11.9 ms, total 5.2 s with `FRONT = 24`; with 12
  10.6 ms and 4.3 s; with 8 4.2 ms and 1.35 s. This is the refusal path only, and SM5's
  loop-free stop replaces it.
- Near-touching analytic pairs: two unit spheres `2^-10` apart, 4,305 pair tests and about
  100 ms; `2^-20`, 9,089 and 214 ms. The same pairs as NURBS are cleared at the cells (the NURBS
  boxes are tight at the contact), in about 0.1 ms.
- Not on any Boolean path yet (the stage 4 stub does not call it), so no existing path gained
  work.

### 15.5 Open

- Hull-based certified ranges for NURBS and for the analytic kinds' exact images (15.4).
- The analytic kinds' loose interval boxes.
- A shared per-piece cache of the own-normal range (each slab computes it again per pair).

## 16. SM10 as built (11-27)

SM10 is the corpus scorer: a test target, `crates/scx-ssi/tests/corpus/` (`cargo test -p scx-ssi
--test corpus`), in new files only. It does not touch the algorithm. It runs `scx_ssi::intersect` on
each case of the ssi-corpus and judges the answer against the truth stored with the case. SM5
onward measure progress with it.

### 16.1 What it does

- **Data.** The corpus (jyviko/ssi-corpus, MIT OR Apache-2.0) is not in the repository.
  `SCX_SSI_CORPUS` names the folder that holds `cases/` (each case `.json` or `.json.gz`, read
  through `gzip -dc`). The six cases built from Yang et al.'s published data (`y23_appendix_ex2`,
  `y23_t3_ex1` to `ex5`) are excluded by id (04 R73 row); 113 cases run.
- **Surfaces.** Each case surface becomes a `Surface` over an `Extent2d`: the analytic kinds
  through their frame and `from_step` (degrees to radians; the cone's frame at its apex with
  radius 0, so `v` is the height from the apex), a NURBS surface through `KnotVector` and
  `Net` over its knot domain. Every case checks itself: the `surf` column is the largest distance
  from a few of the truth's points to either built surface, by `Surface::invert`. It is at most
  3e-9 over the 113 cases, so the loader's conventions are right.
- **Run.** One call per case at a fixed tolerance, `min(1e-6 mm, feature_size / 10)` for the
  resolution and both accuracies, and a fixed `Budget` of 2,000,000 units. `acc_tol` is ten
  times the tolerance; the coverage tolerance is the corpus's rule,
  `max(cov_tol, min(0.5, 2 acc_tol ill_cond))`.
- **Scoring.** Verdicts, most severe first: `REFUSED <name>`, `INCOMPLETE`, `WRONG TOPOLOGY`,
  `BAD CERT`, `INACCURATE`, `PASS`.
  - Refusals are their own verdict, counted by the error's stable name (`ssi_unresolved`, ...),
    and are not failures. The total reads `pass P of N; refused R (by kind); failed F`.
  - `INCOMPLETE`: a truth vertex (branch, isolated point, region boundary) farther than the
    coverage tolerance from the output. `h_truth` is that distance.
  - `WRONG TOPOLOGY`: output farther than the coverage from the truth (`h_out`); or the
    components differ (curves joined at ends within the coverage, points joined to what they lie
    on, compared as a sorted list of free-end counts); or a truth singular point has no output
    curve, node or touch within the coverage; or a non-finite sample.
  - `BAD CERT`: a traced branch's certificate is not borne out. Its `to_intersection` must be at
    least the observed distance from its samples to the truth (less the truth polyline's own chord
    error, measured from its turning angles); each pcurve's observed residual `|S(p(t)) - c(t)|`
    must not exceed its `Within` bound, and an `Exact` pcurve's must be under 1e-9.
  - `INACCURATE`: `h_out` above `acc_tol` (plus the chord error).
  - Topology is reported as truth and output counts `branches/nodes/touches`.
  - A coincident answer's pieces are drawn on the first surface (edges in 32 steps). Where the
    truth has a region, its boundary must be covered; where it has none, the pieces are held to
    the truth like any curve (a piece of no width along a seam is then a curve). The check is
    one-sided for regions (the cuts between pieces are not on the truth's boundary).
- **Hausdorff** is both ways, point to polyline segment: output samples (720 a closed-form
  conic, 32 a knot span of a traced branch) to the truth's polylines, and the truth's vertices to
  the output's segments.
- **SM0's truths.** Where a case has a closed form in `scx_testkit::ssi_truth` the scorer
  uses its `to_truth` and `from_truth` (exact curve, 720 samples) in place of the corpus
  polylines for the curve distances. Today that is two-sphere pairs (`sphere_sphere`); no
  corpus case with a circle is one (the touches have no curve), so it is exercised by an
  inline test, where the corpus's coarse polygon would have failed the exact circle. The other
  constructors (perpendicular cylinders, Viviani) need the case's placed axes mapped to a
  `Rigid`: open, for the cases `c1_cyl_cyl_two_loops`, `c4_steinmetz`, `c4_viviani_figure8`.
- **Time.** Measured around the call and printed after the table, apart from it, because a time
  is not deterministic. `SCX_SSI_TIMES=1` adds a time column. The table has no time otherwise, so
  two runs print the same bytes.

Running it: `SCX_SSI_CORPUS=<dir> cargo test -p scx-ssi --test corpus -- --ignored --nocapture
score_corpus` (the full run, about 11 s in a debug build; `SCX_SSI_CASES=a,b` limits it,
`SCX_SSI_OUT=<file>` also writes the table). Without `SCX_SSI_CORPUS` the tests that run by
default are the scorer's own, on inline cases (no corpus file): verdicts for each kind of answer,
a bad certificate, a refusal scored by kind, a deterministic table. With it, a smoke subset
(four cases, one of them refused) also runs, and the surfaces are checked against the truth.

### 16.2 Today's score (113 cases, closed forms only)

```
pass 35 of 113; refused 72 (ssi_unresolved 72); failed 6
  (incomplete 1, wrong topology 5, bad cert 0, inaccurate 0, setup 0)
for comparison, over all 119: the pin crate passes 118, the SMLib port 78
```

Not "almost every case Unresolved": the closed forms answer every pair of a plane with an
analytic surface, the coaxial pairs and the coincident ones, which is 41 of the 113. They score 35;
the other 72 are refused `ssi_unresolved` (every NURBS pair, and the analytic pairs with no closed
form: two cylinders, a sphere and a cylinder, the tori).

| class | pass | refused | failed |
|---|---|---|---|
| c1 transversal (8) | 6 | 2 | 0 |
| c1n (6) | 0 | 6 | 0 |
| c2, c2n (10) | 3 | 7 | 0 |
| c3, c3n (7) | 3 | 4 | 0 |
| c4, c4n (6) | 1 | 5 | 0 |
| c5, c5n (8) | 6 | 2 | 0 |
| c6, c6n (7) | 4 | 3 | 0 |
| c7 (24) | 5 | 13 | 6 |
| c8, c8n (12) | 7 | 5 | 0 |
| c9n (6) | 0 | 6 | 0 |
| y23, the 19 reconstructions | 0 | 19 | 0 |
| total (113) | 35 | 72 | 6 |

Total time of the run, in a debug build: about 150 ms.

### 16.3 What the six failures say (not scorer faults)

All six are class 7, and all six are the closed forms' tolerance rule, not the scorer: the truth
points lie on both built surfaces, and the answer is a legitimate one at the tolerance used.

- `c7_sunk_cyl_1e-3` to `1e-6` (truth: two lines): the plane cuts the cylinder so shallowly
  (the first case: 5e-7 deep, the lines 2e-3 apart) that the strip between the lines is no
  deeper than the tolerance. The rule of 63 (such a strip is one tangent line) answers one line,
  the case's own size from the truth. The corpus counts the lines' separation as the feature.
- `c7_tiny_loop_sphere_1e-4`, `1e-5` (truth: a closed loop of that radius): the cap is
  about 5e-9 deep, so the rule answers a touch point.

These are the case 73 §4.6 and §10 already name (depth against width). They are SM2's to settle:
either the corpus's width is the measure for a closed form's answer, or these cases are N/A at
the tolerance used. Change the tolerance rule only with a decision on that, not to move the score.

### 16.4 Decisions, for and against

1. **The corpus is read from a folder, not vendored.**
   - For: 9 MB of gzip would sit in a repository the other corpora do not weigh; the licence is
     permissive, so nothing stops a later copy; the table is the same either way.
   - Against: a clean checkout runs only the inline tests until `SCX_SSI_CORPUS` is set, so CI
     does not run the full score. Held: SM11 and the status row name the variable.
2. **Decompress with `gzip -dc`, not a built-in inflate.**
   - For: no external crate (layers.txt `[external]` is empty) and no 300-line inflate to get
     wrong.
   - Against: a tool outside the build (every machine here has it). A `.json` folder needs none.
3. **The tolerance is per case, `min(1e-6, feature_size / 10)`.**
   - For: a feature below the tolerance is not resolvable by any method, so the corpus's tiny
     cases would be N/A; this resolves them and leaves the others at the pin's default zone.
   - Against: a case-dependent knob. Held: it is one line (`Case::tol`) and the cases that
     change are the 24 with a feature size, all in class 7.
4. **Component comparison joins at ends, not along curves.**
   - For: it is the corpus's "free-end count" notion and cheap.
   - Against: two curves that cross mid-way without a node are two components in both truth and
     output, which agrees, but a truth curve that touches another mid-way would not join.
     Not met in the corpus.
5. **A coincident answer's pieces are drawn on the first surface and held to the truth only
   where the truth has no region.**
   - For: it scores a piece of no width along a seam (the closed forms' answer for
     `c5_cyl_quilt_seam`) as the curve it is, and checks a region's boundary is covered.
   - Against: the cuts between pieces are not checked, so extra area outside the truth's region
     passes. An overlap's area test needs the polygon in both uv and is SM9's.
6. **Certificate soundness is judged against the truth polylines, with their chord error.**
   - For: it needs no implicit form for each truth kind (`param`, `heightfield`).
   - Against: a truth polyline is itself an approximation, so a claim tighter than its chord
     error cannot be refuted; the chord error is measured and subtracted, and is at most the
     coverage. Nothing here is a certificate until SM8, so this path is exercised only by the
     inline tests.
7. **Zero cost on `xtask fast`.** The full run is `#[ignore]`d. The inline tests take 0.7 s
   in a debug build; with a corpus the smoke subset adds four cases and the surface checks.

## 17. SM2 as built (11-27)

Branch `sm2`. §4.2's closed forms are in `scx_ssi::analytic`, in front of the general path:
each runs only where the dispatch answered `General` before (two curved surfaces off one axis,
and a torus's plane past its circles), so no pair that was solved changes its path.

### 17.1 What exists

- `analytic/quadric.rs` (new): `pair` for two curved surfaces whose axes `coaxial` found apart.
  - **Parallel cylinders.** `b`'s axis turned onto `a`'s direction moves no point of its extent
    by more than `delta = tilt * reach`; within the tolerance the pair is two circles in `a`'s
    cross-section, solved by `coaxial::circles` (the meridian meet) with slack `tol + delta`, and
    each meeting point is a line along the axes: two lines, one tangent line, or empty. The
    coincident pair stays `coaxial`'s.
  - **Miller-Goldman.** A cylinder or cone tangent to the sphere `S = |x - O|^2 - rho^2` along a
    circle is `S = L^2`, `L` linear (a cylinder's `L = (x - O) . z`, a cone's
    `((x - O) . V - rho^2) / sqrt(|V|^2 - rho^2)`, `V` its apex from `O`). Two of them meet on
    the planes `L_a = +- L_b`, so the answer is `a`'s plane sections (`section::cylinder`,
    `section::cone`, unchanged), each lying on `b` too. Two cylinders of one radius whose axes
    meet (the Steinmetz pair, and any angle between the axes) are this case: the bisecting
    planes, two ellipses of semi-axes `r / sin(phi/2)` and `r / cos(phi/2)`.
  - The branch points are where both circles of contact meet (`L_a = L_b = 0` on the sphere): the
    two points `y0 +- along * half` on the line of the planes.
- `section.rs`: `torus` adds the **Villarceau** planes. A plane through the centre at
  `sin t = r / R` from the axis (within the tolerance: `|d| + |turn| (R + r)`) gives two circles
  of radius `R` about `+- r e_t`, crossing at the two points of tangency `+- R cv e1`. `clipped`
  (new, shared) cuts the curves at branch points and adds them as points.
- `clip.rs`: `Shape::param` (a point's parameter on a line, conic, parabola or hyperbola), and
  `Raw::branch_at`. A curve through a branch point is cut there, and each piece is oriented
  along its own `n_a x n_b`, which turns over across the node.
- **Branch points are `IntersectionPoint`s with `Contact::Tangent`**, beside the curves through
  them (the surfaces are tangent there).
- `tests/corpus/score.rs`: the component signature joins both sides' curves through the case's
  singular points (decision 6).

### 17.2 Decisions, for and against

1. **The forms run only after `shared()` fails, and at the torus's last `None`.**
   - For: the plane sections and coaxial pairs keep their path and their answers bit for bit;
     the added work there is a branch-list check per raw (measured: none).
   - Against: a pair that is both coaxial-near and Miller-Goldman-near goes to `coaxial` first,
     which answers `General` past its own tolerance. That is the right answer for both.
2. **One test, "moving `b` onto the closed form's shape moves no point by more than the
   tolerance", decides each form, as SS3's axis test.** Parallel: the tilt times the reach.
   Miller-Goldman: the axes' distance plus the two spheres' radii apart (`b` moved through `a`'s
   nearest point and given its radius). Villarceau: the plane's offset plus its turn times
   `R + r`. Between the tolerance and that slack the answer is `General`.
   - For: one measure across the forms and the coaxial pairs; an `Empty` is answered only where
     every point is apart by more than the widened tolerance.
   - Against: the radii term for cones measures the sphere, not the surface; a cone's surface
     moves by at most that over the reach, so it is no looser than the cylinder's.
3. **A Miller-Goldman pair whose sections hold a tangent piece or a touch is `General`, and so
   is one whose circles of contact touch (one node within the tolerance).**
   - For: there one plane runs along a generator of `a`, and the surfaces touch along a line the
     sections' depth rule does not measure on `b`; answering it would decide on `a` alone what is
     a contact of both. The general path (and SM5's tangent tracing) is the right owner.
   - Against: a real case (cone and cylinder whose contact circles touch) stays unsolved by a
     closed form. Test `miller_goldman_branch_points_merge_and_part` pins it as `General`, with
     two nodes and none on either side.
4. **Villarceau only on the whole tube.** A tube extent that is part of the turn is `General`.
   - For: the circles' parametrisation in the tube angle is not linear, so the clipper's
     half-line sides do not hold; the whole tube is the modelling case (pipes, rings).
   - Against: a torus face split at the tube seam into halves loses the form. The clipper's
     tube-angle side would need the circles' own sides; left open.
5. **The depth rule is unchanged; SM10's six class-7 failures are not the closed forms' fault.**
   The cases' depth (a 5e-7 strip, a 5e-9 cap) is under the tolerance the corpus runs at, so no
   method can tell the two lines or the loop from one tangent piece there; it is the truth at
   that tolerance, and these are N/A until the corpus's tolerance resolves them.
   `the_depth_rule_resolves_at_a_finer_tolerance` shows the same pairs give two lines and a
   circle at a tolerance under their depth.
   - For: truth over pin; the corpus's width is not a measure of separation along the surface.
   - Against: the corpus counts them as failures; its per-case tolerance (`min(1e-6,
     feature / 10)`, 16.4 decision 3) uses width, not depth. Changing that is SM10's, open.
6. **The scorer joins both sides through the singular points.** The truth's two Steinmetz
   ellipses are closed and the answer's four arcs end at the nodes; joining only at free ends
   made the truth two components and the answer one.
   - For: the union is one connected set at a node, however a method cuts it; applied to both
     sides, and `singular_ok` still holds the answer to passing through each node.
   - Against: a scorer change in a form's own PR. It moves no other case (the table below).
7. **Each piece across a node is oriented on its own.** `n_a x n_b` vanishes and turns over at
   a node, so one orientation per conic is wrong on half of it.

### 17.3 Tests

`tests/quadrics.rs`, 17 tests, each against SM0's `ssi_truth` (curves, nodes, touches) where it
has the pair and always against the implicit forms (every answer point on both surfaces;
every generator of `a` meeting `b` inside both extents covered, at least 100 points):
parallel cylinders (two lines, across both tangencies, tilted past the tolerance), Steinmetz
(four arcs and two nodes; clipped to one node), equal cylinders at five angles and across the
tolerance, Miller-Goldman cylinder and cone, two cones, the nodes' merge and parting, across the
tolerance, other crossed cylinders `General`, Villarceau against the truth, across the
tolerance and on part of the tube, and the depth rule at a finer tolerance. No test removed.
`coaxial.rs`'s `near_axes` changed on purpose: its cylinder tilted by 1e-3 still meets the
first's axis (at `z = -1`), so it is now the Miller-Goldman pair (solved) rather than `General`;
the same tilt moved off the meeting keeps the `General` check; its square cylinders of one
radius are now the Steinmetz pair (solved), and two radii keep the `General` check.

Difftest `t_ssi::ssi_section_by_plane` (an scx-ssi analytic change's gate, outside `xtask fast`'s
default members): its pool's `bitangent` tori are Villarceau planes, which the exact testkit truth
answers `NoClosedForm`, so the first merge's 24 cases failed its check (not the pin). The check now
takes, for a torus whose truth has no closed form, circles of radius `big` or none, and owes the
plane's crossings with 2000 meridian circles (as a cone's 2000 generators), each inside both
extents; and two pieces may meet at their ends only at an answer's point (a branch point). The one
`empty` among them is a plane square inside the hole (nearer the centre than `big - small`), where
no meridian meets it; `planes_through_the_torus_centre` holds the difftest's three tori, at the
bitangent tilt (four arcs, two points; empty inside the hole), the equator and the meridian plane
(solved) and four other tilts (`General`), never `Empty` while the square reaches the tube.

Corpus (`score_corpus`, 113 cases): before `pass 38; refused 69; failed 6`, after
`pass 40; refused 67; failed 6`. `c2_cyl_cyl_external` (refused to pass) and `c4_steinmetz`
(refused to pass, with decision 6; wrong topology without it). No case changed otherwise.

### 17.4 Added cost (release, throwaway harness, best of 5 x 200,000 calls, not committed)

| path | before | after |
|---|---|---|
| plane x cylinder, ellipse | 575 ns | 569 to 574 ns |
| plane x half cylinder | 905 to 910 ns | 900 to 910 ns |
| plane x torus, circles | 952 to 968 ns | 960 to 963 ns |
| plane x cone | 600 to 613 ns | 603 to 612 ns |
| coaxial cylinder x sphere | 1443 to 1463 ns | 1445 to 1460 ns |
| skew cylinders (`General` both) | 190 to 193 ns | 192 ns |
| cylinder x sphere off axis (`General` both) | 267 to 270 ns | 270 ns |

Within noise on every existing path.

### 17.5 Open

- Contact-circle tangency (decision 3) and part-tube Villarceau (decision 4).
- The corpus's per-case tolerance by depth rather than width (decision 5), SM10's.
- `scx-boolean` takes the branch points as touches; the pairs were `General` before, so no
  built case changes, but a face pair through a node now reaches D5's contacts.

## 20. SM4b as built (11-27)

The perf follow-up of SM4 (§15.4, §15.5): cell-level pairing within a small factor of the pin, and
the near-touching analytic pairs cleared at the cells. Results only equal or tighter; no pair is
dropped without proof.

### 20.1 What changed

- **Hull ranges for NURBS pieces** (`scx-surface`, `hull.rs`). `Surface::hulls()` takes the
  Bézier patches of `nurbs_invert` (each homogeneous control coordinate with its error bound),
  divides each point by its weight in interval arithmetic (the weight's interval must be
  positive, else no hulls), and keeps the points as boxes. `Hull::range_along(dir)` is the
  least and greatest interval dot product, outward rounded: certified by the convex-hull
  property of a rational Bézier patch with positive weights, and as cheap as the control points.
  `Hull::bbox()` is the box of the points. `Hull::axis()` is the mean of the unit normals of
  the net's quadrilaterals (floating-point: any direction proves, a good one proves more).
  `Hulls::containing(uv)` finds the patch by its rectangle. Only a NURBS surface has hulls: an
  analytic kind's rational image rounds its data (§15.2 item 4), so the kinds keep their own
  formulas.
- **Piece cache** (`general/pieces.rs`). A `Piece` now carries two slabs, each an axis, the
  piece's own certified range along it and the coincidence scaled by an upper bound of the axis's
  length, computed once when the piece is made (before: twice per pair, per piece). The first
  axis is the hull's mean normal for a whole patch (else the surface's normal at the middle), the
  second the surface's normal at the middle where that differs. A pair is dropped when any of
  up to four slabs separates it; each costs one range of the other piece (a hull range for a
  whole patch, `range_along` for a half). A whole patch takes its box from the hull; a half
  made by halving takes `box_over`. `Piece` has private fields now: `Candidates::piece_of_a` and
  `piece_of_b` make a piece for a uv rectangle.
- **Tight cos and sin on an arc** (`scx-curve`, `Arcs::cos_sin`; `scx-num`, `Ring`). A range
  that lies on one quarter arc has monotone `cos` and `sin`, so its result is the hull of the
  formula at the two ends, widened by `8 eps` (the formula's constants are rounded, which can
  put its turning point a few ulps inside the arc: a second-order excess). The interval form of
  the same formula was about 20 percent wide, because `tau` appears in the numerator and the
  denominator. `Ring` gains two provided methods (`range_ends`, `join_padded`) that only `Ivl`
  overrides; a ring of points evaluates as before. `range_along` takes its natural range from
  the interval formula (now tight) in place of the ring-of-values one.

### 20.2 Decisions, for and against

1. **Hull and surface box are not met for a whole patch; the hull stands.**
   - For: cheaper (no `partials_over_piece` per cell), and the pairs came out no more than the
     met form's in every case (below).
   - Against: for a strongly curved patch the Taylor-form enclosure can be tighter than the
     control hull; a half patch still takes that form.
2. **Two axes.** One axis (the hull's mean normal) gave 2,168 pairs over the corpus; adding the
   surface's normal at the middle gave 2,081 (the pin: 2,083) for about a third more time.
   Against: the extra range per pair; it is cheap on a hull.
3. **Where a hull is not valid it is not used**: a piece that is part of a patch (halving) or
   whose rectangle is not exactly a patch's. The rectangle is compared as stored, so a clipped
   extent falls to the surface's own enclosure, never to a looser hull.
4. **Tight arcs by a hook on `Ring`, not by a new interval type.** The kinds' `eval` is generic
   in the ring, so the hook is what reaches it without a second formula per kind.
   - Against: `scx-num` gets two methods only `Ivl` uses, and the monotone claim rests on the
     caller passing a range on the arc (checked in `cos_sin`, which falls back outside it).
5. **The axis hint of halving may now be a hull axis.** The halving rule picks the axis from the
   best slab; with four candidates the hint differs on some pairs, so a refusing NURBS pair spends
   a few units more or fewer (two unit NURBS spheres on a diagonal at `2^-4`: 239 against 221
   units, both refused). No pair is dropped that was not before.

### 20.3 Tests

`apart` tests all pass, with changes of premise in two other places that assumed the loose boxes:
`scx-boolean`'s `a_block_just_clear_of_a_torus_is_dropped_pair_by_pair` no longer finds the pair with
the block's `x = 8` face (the torus's box is exact, `|x| <= 6.5`, so stage 1 drops it; five of six
faces stay), and `scx-surface`'s `nurbs_boxes_hold_the_surface` asserted the analytic torus box within
5 percent of the NURBS one; now it is within the NURBS one's width, which is up to 12 percent more
(the quarter arcs' control hull). In `apart`, two changes of premise: `halving_proves_what_the_cells_cannot` now
uses spheres `2^-4` apart along a diagonal (axis-aligned near-touching spheres are cleared at
the cells now, so the old premise, that the cells do not prove them, no longer holds), and
`a_dropped_pair_is_apart_by_sampling...` builds its pieces with `piece_of_a` and `piece_of_b`.
New: `near_touching_analytic_spheres_are_cleared_at_the_cells` (`2^-10`, `2^-20`, `2^-29`: one
unit, no halving), `a_tilted_near_touch_is_still_cheap`; in `scx-surface` `hull.rs`
(`hulls_hold_dense_samples`: every patch of a torus and a sphere as NURBS, 25 by 25 samples,
four directions, and the box; `a_bilinear_patch_has_its_exact_range`: the range along four
directions is the corners' to `1e-14`; `analytic_kinds_have_none`; `hulls_are_deterministic`) and
`enclose.rs` (`a_spheres_extrema_are_exact`: whole sphere `[-r, r]`, octant `[0, r]`, ranges
along z and x, to `1e-13`; `a_cylinder_quarter_is_exact`); in `scx-curve`
`a_range_on_an_arc_has_the_tight_cos_and_sin` (holds 40 samples per range, width within `1e-13` of
the ends' difference, and across a break still holds).

### 20.4 Measured (release, throwaway harness, tolerance 1e-9)

119 corpus cases as exact NURBS patches, pairing at the cell level (`Candidates::new`), the pin's
pieces and `pieces_apart` for comparison (the same run, so the machine is the same):

| | pin | SM4 | SM4b |
|---|---|---|---|
| median per case | 7.3 to 8.2 us | 125 us (17.7 times the pin's) | 8.4 us (1.4 times the pin's) |
| total, 119 cases | 10.9 ms | 190.9 ms | 8.5 ms |
| surviving pairs | 2,083 | 2,736 | 2,081 |

Run to run on a shared machine the medians move by 20 percent (the pin's own between 7.2 and 10.9 us);
the ratio and the totals are what hold. SM4b never keeps a pair SM4 dropped, and keeps fewer in 22
cases; it keeps more than the pin's uncertified control points in 2 (`c9n_many_spans_plane_sphere`,
582 against 580; `y23_t3_ex2_torus_ellipsoid`, 72 against 68). The results of the full `intersect`
(refusal or proof) are unchanged in all 119. With one axis only (the hull's mean normal) the totals
were 6.9 ms, median 8.7 us, and 2,168 pairs.

Two unit spheres `2^-10` and `2^-20` apart (analytic kinds, `intersect` end to end):

| | SM4 | SM4b |
|---|---|---|
| `2^-10` | 4,305 units, 63 ms | 1 unit, 0.14 ms |
| `2^-20` | 9,089 units, 134 ms | 1 unit, 0.14 ms |

The same on a diagonal (boxes overlap at the nearest points) stays hard: `2^-4` 1,025 units
before and 429 after (both proved), `2^-6` refused (the `FRONT` policy) before and 813 units proved after,
`2^-10` refused by both. Halving of NURBS pairs still uses `partials_over_piece`; its cost is not changed here.

### 20.5 Open

- Hulls for the halves of a patch (de Casteljau of the homogeneous interval points) would make the
  halving rounds as cheap as the cells.
- Exact extrema over a uv box for a kind in a general frame (the sphere in a tilted frame keeps the
  interval form's dependency between the axes' terms).
- SM5's loop-free stop replaces `FRONT`; the diagonal near-touch is the case to try it on.

## 19. SM6a as built (11-27)

Row SM6a (§7), to §4.3 item 3, §4.5's field path, §4.6, §4.7b, §4.9 and §4.10. The code is in
`crates/scx-ssi/src/general/`: `implicit.rs` (the forms), `net.rs` (a piece in rational Bernstein
form), `field.rs` (the apartness proof and the trace); `pieces.rs` and `mod.rs` call them.

### 19.1 What exists

- **Implicit forms** (`Implicit::of`): plane, cylinder, cone, sphere and torus as a canonical
  `f0` of degree 1, 2, 2, 2 and 4 in the kind's frame. `Implicit::field` builds
  `G = W^k f0(M (H - O W) / W)` over a net in `Bounded` arithmetic, so every coefficient carries a
  bound of its distance from the exact one. The frame's rows are unit and orthogonal only to
  rounding; `Implicit::shift` bounds how far the computed form's zero set is from the kind's own
  surface (from `|M M^T - I|`), and the bounds below add it.
- **Nets** (`Net::of`): the one Bézier patch of `Surface::to_nurbs` over a piece, with `delta`, a
  bound of the distance between the net's point and the surface's own. A piece that is not one
  patch on exactly its uv, or has a weight not positive, has no net: the field path refuses there.
- **Side choice** (`field_side`): of the sides with a form, the one whose field has the least
  degree, `k` times the other side's degree sum; then the least `k`; then side 0. The choice does
  not depend on the work order, so the answer is fixed.
- **Apartness by sign** (`field::apart`, called last in `Candidates::prove`): with `L` an upper
  bound of `|grad f|` over the piece's box grown by twice the coincidence and
  `d = tol + shift + delta`, `g - L d W^k > 0` or `g + L d W^k < 0` (every coefficient past its
  rounding bound) proves no point of the piece is within the coincidence of the form's surface.
- **Coincidence**: with `m` a lower bound of `|grad f|`, `|g| < m (tol - shift - delta) W^k` over a
  whole piece puts every point of it within the coincidence. The piece is clipped to the field
  side's extent and returned as `Traced::coincident` (`Overlap`, in both surfaces' uv, as the
  closed forms give it). Extents that only abut give a zero-width piece, as the closed forms do.
- **The trace**: dyadic squares of each piece's unit square, each dropped (boxes or sign),
  coincident (whole piece only), a graph cell (`g_t` or `g_s` strictly signed) or split. Edge
  crossings come from `bernstein_roots` on the restriction to each edge segment, once per
  segment, with parity matched to one sign per grid point (zero counted positive). So two squares
  sharing a segment see the same crossings at the same bits. A graph cell's arcs follow from a
  sweep; vertices are column roots, as many as the chord sag needs to stay within half the
  coincidence. Arcs link through their ports into chains. Chains are cut where the field side's
  inverse (`Surface::invert`) leaves its extent (a bisection on the chord) and at periodic seams.
- **Output**: branches of degree-1 curves in the net side's uv. Both pcurves are `OnSurface::Within`
  with the vertex distance bound. Nodes are `Seam` or `Pole` only.

### 19.2 Decisions, for and against

- **Column roots, not Newton on `g` (deviation from §4.5).** For: a root of the 1D restriction by
  Bernstein isolation is certified and depends on nothing but the column. The trace has no step
  control, so it cannot stall, and it is deterministic by construction. Against: one root per
  vertex costs more than a Newton step. The vertex count goes as `1/sqrt(tol)` (sag), so at
  `1e-9` a T-pipe takes 565k budget units and 1.3 s. Refitting to one knot vector is SM8's; until
  then branches are dense.
- **Coincident only for a whole piece.** For: a piece within the coincidence everywhere is a
  coincident patch with no doubt. A part of one within it is where the surfaces touch or run
  tangent, which is SM6b's case. Against: a coincident region whose border crosses a piece is
  refused until SM6b, not returned.
- **Zero counted positive at grid points.** For: one sign per grid point makes the crossings on a
  shared segment the same for both squares, so chains link without matching tolerances. Against:
  a curve that runs exactly along the rim of the net side's extent has `g` of one sign inside and
  is invisible to the grid signs. That was `c5n_curve_on_edge`, answered empty (INCOMPLETE).
  Now a square whose edge on the rim has `|g|` within the coincidence all along is refused
  (`runs_along_the_rim`). A curve that touches the rim at one point from inside is still a touch
  for SM6b.
- **Topology up to the coincidence (04 R73, Q3).** Roots within the coincidence of an edge's end,
  or clusters no wider than that, are taken at the end or as one root per the parity. For: this
  matches SS4's depth rule. Against: two roots closer than the coincidence are merged, so a
  loop smaller than the tolerance is a touch or nothing.
- **Field-sign proof last in `prove`.** For: the boxes and slabs are cheaper and settle most
  pairs; the field is built only for pairs they leave. Against: the net and field are built again
  for each pair on the same piece. A cache by piece would cut it; nothing measured needs it yet.
- **Field path before `settle`.** When a side has a form, `intersect` answers by the trace and
  never by `FRONT` halving. For: one path per pair kind. Against: a touching pair the trace cannot
  classify is refused deeper, after more work (see 19.4).

### 19.3 Tests

New, in `general/tests/field.rs`, at accuracy `1e-6`:

- `the_field_is_within_its_bound_of_the_exact_rationals`: forms of all five kinds in a tilted
  frame, both senses, over a tilted plane net and a cylinder quarter net. At 25 dyadic points,
  `scx-testkit` `Rat` de Casteljau of the exact field against the computed coefficients evaluated
  exactly: the difference is within `err`, and `err <= 1e-12 max(size, 1)`.
- `the_field_path_traces_the_sm0_truths`: sphere vs NURBS plane, NURBS sphere vs plane, the
  T-pipe, sphere vs NURBS sphere, cylinder vs NURBS cylinder, torus vs NURBS plane. Each has
  branches; nodes only `Seam` or `Pole`; residual and vertex bounds hold; truth samples lie within
  twice the accuracy of the chords.
- `a_coincident_patch_is_told_from_a_coplanar_neighbour`: overlapping, abutting and beside, each
  equal to the closed forms' `Overlap`. The overlap is `[0, 1]^2`.
- `a_parallel_plane_is_coincident_only_within_the_accuracy`: `0.5` accuracy off is coincident,
  `3` accuracies off is empty.
- `a_curve_along_the_rim_is_refused_not_dropped`: a plane through a NURBS patch's edge is
  `Unresolved`, never empty; the same plane `1e-3` inside is one branch.
- `a_curve_along_a_knot_line_is_traced_once`: a plane through a NURBS torus's equators, which
  lie on knot lines, over four `v` ranges: one branch each. Over the whole torus the outer circle
  lies on the rim `v = 0`, and the answer is `Unresolved`.
- `the_field_answer_is_the_same_bits_under_any_budget_that_suffices`: two runs equal, the used
  budget gives the same bits, one unit less is `Budget(Exhausted)`.

Changed: in `general/tests.rs` the size bound of a refusal allows `1e-12` relative for the
rounding of the NURBS images' boxes; `apart.rs` asserts that field-sign proofs never drop a touching
pair. None removed.

### 19.4 Measured (release, SM10 corpus, tolerance `1e-6`)

SM10 score (113 cases):

| | pass | refused | failed |
|---|---|---|---|
| before (main at the branch point) | 38 | 69 | 6 (incomplete 1, wrong topology 5) |
| after | 54 | 53 | 6 (the same six: class 7's closed-form depth rule) |

New passes: the six `c7_angle_planes_*`, `c1n_cylN_plane_ellipse`, `c1n_parab_plane_circle`,
`c1n_saddle_plane_hyperbola`, `c9n_many_spans_plane_sphere`, `c9n_rational_deg5_cyl_arc`,
`c1_cyl_cyl_two_loops`, `c1_sphere_cyl_two_loops`,
`c8n_sphereN_polar_cap`, `c9n_deg6_circle` and `c9n_refined_torus_sphere` (16). No verdict got
worse. The intersections take 1,612 ms in total over the 113 cases, against 1,001 ms before (slowest
`c9n_deg6_circle`, 198 ms).

Intersect time per case (the harness's column; throwaway timer, not committed), before against after:

- cases that pass in both: 0.3 ms total, against 0.8;
- new passes: from 3.7 to 155 ms each (T-pipe-like loops 100 to 155 ms);
- cases still refused: 922 ms total, against 1,534. The field path refuses tangencies deeper than
  `FRONT` did: `c8_sphere_cyl_through_poles` 4.8 to 155 ms, `c4_viviani_figure8` 5.5 to 92 ms,
  `y23_fig1b_two_arcs_and_point` 128 to 278 ms.

The harness's judging (32 samples per knot span, quadratic in the vertices) takes 30 to 120 s on
the dense degree-1 branches, far more than the intersection. That cost is the scorer's, but it
returns to SSI with SM8's refit.

### 19.5 Open

- Refusals cost more (above). SM6b resolves most of these cases instead of refusing them. If it
  does not land soon, an early exit (a square at a depth where `g` and `grad g` both lie within
  the band) would restore the old cost.
- Vertex density goes as `1/sqrt(tol)` until SM8 refits.
- A net and field per pair in `prove`, not per piece (19.2).
- A curve touching the extent's rim at one point from inside (19.2).
- A curve on a closed rim that is not marked periodic (a NURBS torus's `v = 0`,
  `c8n_torusN_equator_seam`; a NURBS cylinder's seam, `c8n_cylN_seam_line`) is refused. Before
  the rim check the first was answered with one circle of two and the second passed. Seeing that the opposite rim is the same edge (equal control rows) would trace it, as a
  knot line is traced.
- Poles are not divided out (§4.5); a NURBS sphere's pole piece has a zero-width row, and the
  trace refuses when it cannot split it.

## 21. SM1b as built (11-27)

SM1b closes §13.8 items 1 and 3 (the 04 SM1 ruling's follow-up). `pcurve_of` keeps SM1's
sampled pole/apex and lift-band checks. When they pass, the new `scx-surface` `chart_check`
proves both by interval. Point inversion onto an `OnChart` pcurve, which answered
`Unsupported`, is now a certified search in uv (`scx-curve` `chart_invert`).

### 21.1 What exists

- **`chart_check::certify(curve, pc, axes, over, tol, axis, periods)`.** It walks from the
  span's start to its end over boxes `B = [a, b]`, halving each box it cannot decide.
  - **Axis check.** It encloses the local `x` and `y` by the centred form
    `q(m) + q'(B)(B - m)`, met with the plain enclosure `q(B)`, both through the 3-D curve's
    own `point_over`/`jet_over` in `Ivl`. `B` is clear when the enclosure of `x^2 + y^2` lies
    above `tol^2`, rounded up. If the middle of an undecided box is within `tol` of the axis,
    the box holds a crossing, refined by the same golden section the sampled check uses. The
    halves of a box already clear of the axis are not checked again.
  - **Band check.** For each periodic coordinate, let `D(t)` be the continuous lift less the
    reference line of slope `s`. The bound is `D(B) ⊂ D(a) + (w'(B) - s)[0, b - a]`, with
    `w'(B)` the pcurve's own `jet_over` (a lift does not change a derivative). It must hold
    inside `±(1 - 1e-9) p/2`. `D(b)` is then met with `OnChart`'s own value at `b`, and the
    walk goes on from there.
    - It refuses (the band rule's `NoClosedForm`) only when `D(a) + (w'(B) - s)(b - a)` lies
      wholly at or past half a period. That is a proof the lift leaves the band.
  - **Undecided.** A box that holds no `f64` inside, or the 16,384th box tried (`BOXES`),
    gives `PcurveError::Undecided { at, check: Check::{Axis, Band} }`.
- **`PcurveError::Undecided` and `scx_surface::Check`** (`#[non_exhaustive]`). The kind is
  `Unsupported` and the name `pcurve_undecided`.
- **`OnChart::closest(p, &mut Budget, &Stop) -> Result<Foot<f64, Point2>, CurveError>`** and
  **`OnChart::invert(p, domain, &mut Budget, &Stop) -> Result<Inversion<f64, Point2>, CurveError>`.**
  The search, in order:
  - It starts from 16 even seed pieces of `over`, met with a bounded 3-D domain.
  - It drops a piece when the distance bound from its Ivl box is not below the incumbent less
    `eps`. It also drops one where `(uv - p) . uv'` keeps one sign.
  - It halves the piece with the least bound (ties go to the earlier piece) and runs Newton
    on `g = (uv - p) . uv'`.
    - A Newton step is taken when it lowers the distance. It is also taken when it halves
      `|g|` while the distance stays within the run's start plus `eps`.
    - The final incumbent is polished once if it was not already.
  - `eps = GAP_REL (1e-12) x` (the seeds' uv diagonal plus the first incumbent's distance).
  - The foot is the global nearest to `2 eps`. A non-finite `p` gives a NaN foot.
- **`Curve2::closest` and `Curve2::invert` now take `(budget, stop)`** for every kind.
  `CurveError` gains `Exhausted` and `Stopped` (with `From` for both), and
  `Unsupported::OnChartInversion` is gone.

### 21.2 Decisions, for and against

1. **The certifier runs after the samples and can only refuse.** It never turns a sampled
   refusal into a pass, and it never changes the `OnChart` it is given.
   - For: answers the samples accepted and the proof confirms are bit-identical to SM1's. The
     cheap sampled refusals (an end on the axis, a sampled band) stay first.
   - Against: the samples are now redundant on a pass, at 64 evaluations. They are kept
     because they make the reference line the certifier checks against.
2. **The certified condition is `|D| < p/2` over the whole span, against `OnChart`'s own
   reference line.**
   - For: this is exactly when "the copy nearest the line" is the continuous lift. It proves
     the value `OnChart` evaluates, not a stand-in for it.
   - Against: the margin `1e-9` of a half period refuses a lift that runs within `1e-9 p/2` of
     the band's edge. A real curve there would be split, as at the band refusal.
3. **A fixed box cap (`BOXES = 16384`), not a `Budget` through `pcurve_of`.**
   - For: `pcurve_of` is called in stage 5 and mass, where no budget is threaded. A span
     clear of the axis by `g` takes about `log2(span/g)` boxes at each near approach: 87 at
     `d = 1e-5` and 47 at `1e-3`. The cap is reached only by a curve that runs within rounding
     of `tol` along a stretch. The walk takes no choice from the cap, so a decided span gives
     the same answer every time.
   - Against: it is a fixed cap, which 73 §6 avoids. It is a limit on a proof, though, not on
     a result: hitting it is `Undecided`, never a pass or a truncated answer. A `Budget`
     parameter is the change if `pcurve_of` ever takes one.
4. **`Undecided` is kind `Unsupported`, not `Refused`.**
   - For: the input may be valid. The walk only failed to prove it (within rounding of `tol`).
     It sits with `NoClosedForm` and `Inexact`.
   - Against: a caller that splits on `CrossesPole` gets no split point it can trust. `at` is
     where the walk stood, which is an approach to within rounding of `tol`, so splitting
     there is a sound retry.
5. **Inversion is a branch and bound in uv, not the chart-inverse-of-the-3-D-foot route.**
   - For: a `Chart` holds only what its inverse needs, not the surface's forward map (a
     sphere's radius, a cone's angle). Also, the nearest point in 3-D is the nearest in uv only
     for a query on the curve. The uv search proves the uv answer.
   - Against: it costs 15–26 µs on the curve and 46–235 µs off it (§21.4), where a closed
     form costs nanoseconds. No hot path calls it today (it was `Unsupported`). A caller with
     a 3-D point should invert the 3-D edge.
6. **`Curve2::closest`/`invert` take `(budget, stop)` for every kind**, one signature (the
   cache work's rule), rather than an OnChart-only method.
   - For: callers do not branch on kind, and only OnChart and NURBS-like kinds charge.
   - Against: line and conic callers pass a budget they never use. `Budget::new(0)` is free
     for them.
7. **The `2 eps` gap and the polish rule.** Near the foot, the distance is flat to the uv's
   rounding (about `1e-15`). A pure "distance decreases" rule stopped Newton with
   `g ≈ 1e-8`. Accepting a step that halves `|g|` within the start plus `eps` reaches
   stationarity (`|g| <= 1e-9 (1 + |d|)` in every test) and gives up at most one more `eps`.
   - Against: the bound is `2 eps`, not `eps`.
8. **Search span = `over` met with a bounded 3-D domain.** This is the span the lift was made
   and certified over. Outside it, the nearest-to-the-line copy is not proved continuous.

### 21.3 Tests

`scx-surface` `pcurve` (four new):

- `near_pole_circles_are_refused_or_accepted_by_their_distance`.
  - The fixtures are circles on the unit sphere passing within `d` of the pole, for
    `d` = 1e-9, 1e-8, 1e-7, 1e-6, 4e-6, 6e-6, 1e-5, 1e-4, 1e-3. Each is taken from both sides
    of the pole and over three spans; `tol = 5e-6`.
  - Within `tol`, the answer is `CrossesPole` at `|at| < 1e-9`, or `NoClosedForm` on `[0, τ]`
    (approach at the ends).
  - Otherwise the answer is `OnChart`, checked by lifting and by 2,001 points through the
    approach to `1e-12`.
- `an_approach_within_rounding_of_the_tolerance_is_undecided`.
  - `tol = rho (1 - 1e-15)` gives `Undecided { check: Axis }`, with its kind, name and
    message.
  - `rho (1 - 1e-6)` passes.
- `the_band_and_the_axis_are_certified`.
  - The fixture is a parallel with a constant reference line.
  - A sweep of `τ (0.5 - 1e-6)` is `Clear`, and one of `τ (0.5 + 1e-6)` is `Band`.
  - A circle through the pole is `CrossesPole` at `|at| < 1e-7`.
- `certified_pcurves_are_deterministic`.

`scx-curve` `chart_invert` (four new, over SM1's 14 analytic pairs plus the sphere section
`x = 1.2` in both senses):

- `points_on_the_curve_invert_to_their_parameter`.
- `off_curve_feet_are_the_global_nearest`. Each foot is within `1e-11` of a dense brute-force
  least and stationary.
- `the_search_is_deterministic`. Results are the same bits. The exact budget used succeeds;
  one unit fewer fails `Exhausted`.
- `limits_and_edges`. Covers:
  - `Exhausted { limit: 5 }` and `Stopped`
  - a NaN and an infinite query (`Outside`)
  - inside and outside a domain
  - `Curve2` dispatch, and a query before the start of a closed curve

No test was removed. The `scx-curve` error test now covers `Exhausted` and `Stopped` in place
of `OnChartInversion`.

A fixture lesson: a test pcurve must be validly lifted. A tilted sphere circle over a whole
turn with a constant reference jumps a period, and is not an `OnChart` the certifier would
pass.

### 21.4 Added cost (release, server, throwaway timers and counters, not committed)

`pcurve_of` on pairs with no closed form (all others are unchanged; the torus tube circle
stays at 0.95 µs):

| case | before (samples only) | with certify | boxes |
| --- | --- | --- | --- |
| two-sphere circle | 7.0 µs | 36 µs | 21 |
| tilted unit-sphere circle | 6.9 µs | 22–24 µs | 11 |
| cone ellipse | 6.3 µs | 21 µs | 15 |
| near pole, `d = 1e-3` | 14.5 µs | 62–65 µs | 47 |
| near pole, `d = 1e-5` | 12.4 µs | 103–111 µs | 87 |
| pole inside, `d = 1e-5` (refused) | 10 µs | 111–114 µs | 95 |

A box costs about 1.26 µs:

| part | cost |
| --- | --- |
| the pcurve's `jet_over` | 670 ns |
| the pcurve's `point_over` | 350 ns |
| the curve's `jet_over` | 150 ns |
| the curve's `point_over` | 90 ns |
| the pcurve's `f64` point | 57 ns |

Across the scx-boolean, scx-mass, scx-ssi and scx-brep suites (release), `certify` ran 46
times, all `Clear`, for 0.69 ms in total (80 µs at most). There were no `Undecided` results
and the suites passed. Timings were taken on a loaded machine and are noisy to about 10%.

Inversion over the 16 test pcurves, 2,000 queries each (one unit = one evaluation or piece):

| query | time | units |
| --- | --- | --- |
| on the curve | 15–26 µs | 37–38 |
| 0.3 off the curve | 46–235 µs | 96–311 |

### 21.5 Open questions

1. **Cheaper boxes.** Taking the azimuth rate from the 3-D jet's local `x`, `y` in place of
   the pcurve's `jet_over` would drop the dearest part of a box. The rate is
   `u' = (x y' - y x') / (2 pi rho^2)` for the sphere's arc parameter, per kind. Sharing the
   curve's jet inside `OnChart::jet_over` would also help. Both are expected to cut certify
   by about 2 times; neither is needed by any suite's cost today.
2. **Inversion cost.** Most of an off-curve query is spent proving there is no second foot.
   A first-order prune is likely to cut that 2 to 3 times: drop pieces whose ends' `g` signs
   and a `g'` enclosure prove a single foot. It waits for a caller that needs it.
3. **A `Budget` through `pcurve_of`** (§21.2 item 3), if stage 5 gains one.

## 18. SM5 as built (11-27)

Branch `sm5`. The general path now proves, per piece pair that `Candidates` could not prove
apart, that the pair holds no closed loop, or it finds the points a loop must surround, and it
seeds every curve on the pieces' edges. `FRONT` is gone from `intersect`: a pair is settled by a
plan, by halving to proved apartness, or refused with a typed cause. Where a side has an implicit
form the field path (SM6a, §19) still runs first and answers; the plans answer the rest (NURBS
against NURBS), and `Survey` gives plans for any pair.

### 18.1 What exists

- `general/patch.rs` (new): a piece's **home** formula (the Bézier cell that holds its lower
  corner, continued past it) and certified enclosures over any uv box: `Jet` (point and partials
  to order 2) through `Jet2`, a forward-mode ring over intervals evaluated by each analytic kind's
  own `eval`, or `partials_over_piece::<2>` for NURBS; `Jet1` (order 1) through `Grad`, or
  `partials_over_piece::<1>`, for the seed solves.
- `general/solve.rs` (new): every root of a square interval system in a box, each proved unique
  by Krawczyk, depth first and lower half first; a box at the resolution neither dropped nor
  proved is `Unresolved` where it lies. One unit of the caller's budget per box, the stop polled
  after each.
- `general/loops.rs` (new): `Survey` (the candidates plus the two surfaces) and `Plan` per pair:
  - `Loops::Monotone { along }`: Sederberg-Meyers, `P . (N_A x N_B)` of one sign over the
    boxes, `P` the cross product of the normal boxes' middle directions.
  - `Loops::NoCritical { across }`: each piece a graph over the plane across `e` (the bisector
    of the cones' axes); disjoint normal cones (cosines compared with outward bounds, no `acos`),
    or a solve of the 4 x 4 critical system with no root.
  - `Loops::Critical { across, points }`: the roots, each a `Critical` with its gap and
    `CriticalKind` from the relative form `Q = II_A - C^T II_B C`: `Touch`, `Node`,
    `Singular(kind)`, `Saddle`, `Extremum { crossing }`, `Degenerate`. A point a loop may
    surround (`may_surround`) gets a ray: the line of constant `v` to the piece's edge.
  - Seeds (`Seed { point, uv, site }`, `Site::Edge { surface, side }` or `Site::Ray`): the
    roots of each of the four edges of each piece against the other piece (three unknowns, by
    the same solver), and the ray's roots. Fixed order: pair, surface, side, parameter. A seed
    whose enclosure meets an earlier one's on both surfaces, or within the coincidence of it,
    is kept once, by the lower pair.
- `intersect`, after the field path declines (no side with an implicit form): answers the
  touches; a node, a seed, or a point a loop may surround is
  `SsiError::Untraced { at }` (`ssi_untraced`, until SM7 marches), a singular contact
  `Singular`. The refusal names the least point (x, then y, then z) of the first kind present,
  `Singular` before `Untraced`, so it does not depend on the operands' order.

### 18.2 Decisions, for and against

1. **The critical solve is the graph theorem's system, not §4.4's `nA x nB = 0`.** Each piece
   is shown a graph over the plane across `e` (`π [S_u S_v]` regular over the box); a loop then
   bounds a disc on which the height difference has an interior extremum, a root of
   `e1 . (S_A - S_B) = e2 . (S_A - S_B) = N_A . S_B,s = N_A . S_B,t = 0`.
   - For: four equations in four unknowns with no choice of components and no spurious
     solutions where a cross product's chosen components vanish; the graph test is what makes
     "no root" a proof of no loop, and it runs before any halving rather than after two or three.
   - Against: a pair whose piece is not a graph over `e` (a normal box spread past 90 degrees)
     is halved first, where §4.4's system would run as is.
2. **Normal cones by interval jets, not the Bernstein form of `S_u x S_v`.** The same `Patch`
   enclosures serve the cones, the graph test and the solves. Against: for a NURBS piece the
   Bernstein form can be tighter than `partials_over_piece`.
3. **A loop is seeded by a ray, not by marching out along the form's minor axis.** Every loop
   around the point crosses the line of constant `v` from it to the edge, so the ray's proved
   roots seed it without a marcher. Against: a loop is seeded far from its point when the ray
   is long; SM7 may prefer the minor axis.
4. **`Untraced` is a refusal, not an answer with seeds.** No curve is answered before SM7 traces
   it; a proven-crossing curve is never dropped. Against: `intersect` answers fewer cases than
   the plans could support; SM7 removes the refusal.
5. **The touch rule adds a width test to §4.6's depth rule.** A contact (gap within the
   coincidence) with a definite form is a `Touch` unless the point is proved to be a maximum
   above 0 or a minimum below (so a loop surrounds it) and the loop may be wider than the
   tolerance: `2 |h| |tr(adj(G) Q)| |kn| > tol^2 det Q`, from `r^2 <= 2 |h| / mu` and
   `mu >= det(G^-1 Q) / tr(G^-1 Q)`. Such a point is `Extremum { crossing: true }`, rayed and
   `Untraced`.
   - For: §4.6's rule alone answered `c7_tiny_loop_parab` at 1e-4 to 1e-6 as a touch while a
     loop of radius about `sqrt(2 delta / k)`, far over the tolerance, surrounds it (the gap is
     within the coincidence only because the case's tolerance is `0.1 feature`). A loop within
     the tolerance is still a touch (spheres 1e-7 apart at tolerance 1e-6).
   - Against: the closed forms keep the depth rule (§17 decision 5), so the two paths can
     answer one case differently. Proposed: SM2 or SM10 align the closed forms on this rule.
6. **Split policy.** A pair that no proof settles is halved: the piece whose proof failed (the
   larger in 3D when both or neither did), across its longer side in 3D; halves proved apart by
   `Candidates` are dropped. A solve that reaches the resolution (a critical set that is not a
   point) is refused there unless `apart_or` proves every part of the pair apart by halving to
   the resolution; the first part that is not ends it, so a contact costs one descent.
7. **No fixed per-solve cap.** The caller's budget decides (error.rs: one `Budget`, no fixed
   caps). Against: a near-tangent line costs a lot before it is refused (18.4).
8. **First-order jets for the seed systems.** The edge and ray systems need only `S`, `S_u`,
   `S_v`; evaluating them in `Jet2` spent most of their time on second partials they do not use.
   `Jet1` cut the survey test from 25.9 s to 8.7 s (release). Against: a second ring type
   (`Grad`) beside `Jet2`, with its own quotient rule.

### 18.3 Tests

`tests/survey.rs` (new, against SM0's `ssi_truth`: sphere-sphere, tiny loops at 0.5 and 1e-3,
the perpendicular cylinders):
- `every_seed_is_on_the_truth_and_every_truth_curve_has_one` (within 1e-9);
- `a_loop_inside_one_pair_is_never_proved_loop_free`;
- `the_plans_are_the_same_bits_every_run_and_under_any_budget_that_suffices`;
- `swapping_the_operands_gives_the_same_seeds`;
- `the_budget_and_the_stop_end_the_survey`;
- `contacts_are_classified_and_refused_or_answered_by_kind`.

Unit tests: `solve.rs` (`finds_every_simple_root_in_order`,
`a_double_root_is_unresolved_and_work_is_charged`), `patch.rs`
(`jets_hold_the_surface_partials`, `Jet2` and `Jet1` against the surface's partials).

Changed, on purpose, because `intersect` now answers touches and refuses curves as `Untraced`
(each still proves what it proved, against the new answer); `tests.rs`'s refused pairs are NURBS
against NURBS since SM6a:
- `tests.rs`: `a_general_pair_is_refused_by_name_where_it_lies` expects `ssi_untraced` at a
  point on both surfaces by their closed forms (within 1e-9; before: `ssi_unresolved` inside
  the surfaces' boxes with a size); `the_answer_is_the_same_bits_every_run_and_under_any_budget_that_suffices`
  compares the point's bits (there is no size); `swapping_the_operands_names_the_same_place`
  compares within 1e-12 (the least seed is one root solved with the unknowns in the other
  order); `every_cause_has_a_kind_a_name_and_a_line` gains `Untraced`.
- `tests/apart.rs`: `touching_and_crossing_pairs_are_never_dropped` takes, for the NURBS
  spheres (the only pairs there the field path does not take), a touch answered where they
  touch, or `ssi_untraced` at a point of the circle about 1e-6 across at `-2^-40`, as well as
  `ssi_unresolved`; each point still inside the pair's boxes, never an empty answer.
- `tests/survey.rs`'s `intersect` checks run on the cases' NURBS forms, which the plans answer.
- No test removed.

### 18.4 Measurements

The ssi-corpus (`score_corpus`, release, times from the scorer's table; not deterministic, on a
loaded machine), main (with SM6a) against `sm5` with main merged. The debug run of the same
command gives the same verdicts.

| | main | `sm5` |
|---|---|---|
| pass | 56 of 113 | 58 of 113 |
| refused | 51 (`ssi_unresolved` 51) | 49 (`ssi_unresolved` 43, `ssi_untraced` 5, `budget_exhausted` 1) |
| failed | 6 (incomplete 1, wrong topology 5) | the same 6 (SM2's class 7, §17 decision 5) |
| total | 1.6 s | 97.7 s |

- New passes: `c3n_parab_parab_apex` and `y23_t6_ex4_tangential_point` (touches answered on
  NURBS against NURBS). No verdict got worse. The 56 cases both pass take the field path, whose
  code is unchanged (0.62 s against 0.80 s in all: load noise; `Survey::new` is
  `Candidates::new`).
- Five refusals now name a proved point (`ssi_untraced`: `c1n_parab_parab_circle`,
  `c1n_sphereN_cylN_two_loops`, `c1n_torusN_planeN_nested`, `y23_t2_ex3`, `y23_t2_ex6`): cases
  SM7 can take from their plans.
- Before the merge with SM6a (the general path then took every pair), decision 5 turned
  `c7_tiny_loop_parab` at 1e-4 to 1e-6 from a wrong touch into `ssi_untraced`; those cases are
  the field path's now (`ssi_unresolved`).
- **The cost is in the refusals**: the 56 cases neither path answers take 1.1 s on main and
  96.8 s here. Eleven take over 0.3 s, 95.3 s together: `c2n_cylN_on_planeN` (2.7 ms to 41.0 s,
  the corpus budget of 2M units spent: `budget_exhausted`), `c2n_quartic_contact_parabola`
  (15 ms to 28.7 s), `y23_t6_ex1` (8.7 s), `y23_t2_ex3` (8.5 s), `y23_t2_ex4` (5.3 s), and six
  between 0.3 and 0.8 s. Each holds a tangent or near-tangent line, along which the 4 x 4
  critical solve finds neither an exclusion nor a Krawczyk proof and sweeps the line box by box
  to the resolution (175k, 205k and over 2M boxes, against at most about 19k for a solve that
  succeeds, 4.8k for an edge's). Callgrind on these: 56 percent `Ivl::checked`, 28 percent
  `Ivl::mul`, the jets' arithmetic. Under `FRONT` these were refused after 24 pairs, cheaply
  and with no point on the curve; the honest fix is to recognise the valley before the solve
  (SM6b), not a cap on the solve (decision 7).

Per pair, against the pin's `ssi` crate (its whole intersection, `strip` off and on, a
throwaway timer; ours the survey alone). With SM6a merged, an analytic pair goes to the field
path and never reaches the survey, so ours is timed on the same surfaces as NURBS (the survey's
own case), with the survey on the analytic forms for comparison:

| case (tilted frames) | pin, `strip` off / on | `sm5` survey, NURBS | units | survey, analytic |
|---|---|---|---|---|
| sphere and sphere (circle) | 0.71 / 1.05 ms | 1.64 s | 80,493 | 275 ms |
| tiny loop, `delta` 0.5 | 0.21 / 0.63 ms | 20.2 ms | 1,286 | 16.0 ms |
| tiny loop, `delta` 1e-3 | 0.12 / 0.46 ms | 13.7 ms | 1,031 | 8.9 ms |
| perpendicular cylinders 1, 2, offset 0.3 | 0.41 / 0.50 ms | 31.7 ms | 2,416 | 14.8 ms |

The pin's figure includes its march; ours stops at the plans (`intersect` on the NURBS forms is
`ssi_untraced` on all four, at the same cost). Ours is 30 to 110 times the pin's on the loops
and cylinders, and about 2,000 times on the two spheres, whose circle crosses many pairs whose
pieces are not graphs over one plane until halved, each with a critical solve. Closing this gap
is open (18.5): the pin samples and does not prove, but a factor of 30 is over what the proofs
need. (For reference, main's field path answers the analytic forms of all four, in 0.6 to 4.0 s
and 150k to 1.5M units: SM6a's cost, not this row's.)

The diagonal near-touch (two unit spheres `2^-k` apart along a diagonal, `intersect` end to
end; SM4b's figures from §20.4). The analytic pair is now proved empty by the field path in 15
units (about 0.4 ms) at every gap; the NURBS pair goes through the survey:

| gap | `FRONT` (SM4b) | `sm5`, NURBS |
|---|---|---|
| `2^-4` | proved, 429 units | proved empty, 3,067 units, 69 ms |
| `2^-6` | proved, 813 units | proved empty, 4,615 units, 113 ms |
| `2^-10` | refused | proved empty, 6,383 units, 149 ms |
| `2^-20` | not measured | proved empty, 10,351 units, 232 ms |

The pairs that apartness alone cannot clear are now settled by the plans: monotone or with no
critical point, and no seed. More units than SM4b's where it proved, since each surviving pair
now pays for its cones and solves.

### 18.5 Open

- **Near-tangent lines.** A critical set that is a line (the corpus's tangent-line and
  quartic-contact cases) makes the critical solve sweep along it to the resolution before the
  refusal: valleys of order 2 are SM6b's, which should take these before the solve.
- **Poles and edge tangency.** A touch at a pole, and an edge tangent to the other surface (a
  double root of the seed solve), are refused; SM6b divides poles out.
- **NURBS jet cost.** `partials_over_piece` dominates the NURBS solves; Bernstein-form jets
  for a piece (de Casteljau of the interval control net) would cut it.
- **Per-pair cost against the pin** (18.4): the critical solve per pair and the halving before
  the graph test dominate; Bernstein-form jets and a cheaper first split are the candidates.
- **The closed forms' touch rule** (decision 5).

## 22. SM6b as built (11-28)

Branch `sm6b`. The survey (SM5, §18) now recognises a **valley**: a contact that its critical
solve can neither drop nor isolate, which is what made SM5's near-tangent refusals cost 95 s.
It looks for one before the solve and refuses by name there: a contact of order 2 (a tangent
curve, one direction curved apart) as `ssi_untraced`, for SM7 to march; a contact of order
above 2 as `ssi_singular` (`DegenerateForm`), for SM12. The field path (SM6a) is unchanged:
its touches, tangencies and crossings inside a piece, curves along the extent's rim, and poles
stay `ssi_unresolved` (22.5).

### 22.1 What exists

- `CriticalKind::Valley { flat }` (`general/loops.rs`). A point of the pair within the
  coincidence of the other piece, with a box around it at the resolution that no equation of
  the critical system excludes and over which the relative form's determinant does not
  exclude 0. `flat` when no entry of the form excludes 0 there.
- `Survey::valley` (private), per pair, after the graph test and the cone test and before the
  4 x 4 critical solve:
  1. **Box test.** Where an equation excludes 0 over the whole pair there is no valley (the
     solve drops that box first). One unit.
  2. **Search** (`descend`): Gauss-Newton on the critical system from the middle of the pair,
     the normal matrix with a Levenberg term of `1e-12` of its largest diagonal entry, each
     step clamped into the pair. It stops when a step leaves the point where it is (to a few
     ulps), after `PATIENCE` (3) steps in a row that fail to halve the residual, or after
     `DESCENT` (64) steps. One unit per step. It proves nothing.
  3. **Contact.** The gap at the point found, by interval jets, is within the coincidence.
  4. **No isolating box.** Around it, each side `floor / (2 |S_u|)` (or `S_v`) met with the
     pair: no `f` excludes 0 and `det Q` does not either. A touch or node (`Q` regular) is left
     to the solve and `classify`, as before.
  The pieces take their roles by their boxes (`before`: least corner, then greatest), so the
  search, the proof and the point are the same bits under a swap of the operands.
- `Survey::valleys(budget, stop) -> Result<Vec<Critical>, SsiError>` (public): the same test
  over every candidate pair whose patch and cones are bounded and not apart.
- `Survey::plan`: a pair with a valley gets `Loops::Critical { points: [valley] }` and no
  seeds (an edge the valley crosses is tangent to the other piece, a double root its seed
  solve would sweep).
- `general::intersect`, after the field path declines: `Survey::valleys` first, refusing at
  the least flat valley (`Singular`, `DegenerateForm`), else at the least valley
  (`Untraced`); then the plans, where a flat valley joins the singular refusals and a valley
  of order 2 the untraced ones, each at the least point as before.
- `relative_form` (factored out of `classify`, unchanged arithmetic): `Q` over the jets'
  boxes, used by both `classify` and the valley test.

API: `CriticalKind` gains `Valley { flat: bool }` (a public enum: a match on it outside the
crate needs the arm); `Survey::valleys` is new. Nothing else shared changed.

### 22.2 Decisions, for and against

1. **Detect the valley before the solve, by a search and a box proof, not inside the solve.**
   - For: the solve stays SM5's (`solve.rs` untouched, SM7 shares it); a valley is found in a
     few dozen units where the solve swept 175k to over 2M boxes; no cap on the solve (SM5
     decision 7 holds: the budget alone bounds work).
   - Against: every pair that reaches the solve pays a search first: on pairs with no valley
     that is wasted work (22.4: 1 to 12 percent more units on SM5's survey pairs). A solve that
     tested each box at the resolution for a valley would pay only where it sweeps, but would
     change the solver shared with SM7.
2. **A valley is a refusal, not an answer.** The test proves a contact and that the solve
   cannot isolate it, not the shape of the contact set: a curve of contacts and an isolated
   contact of high order are not told apart.
   - For: no answer is claimed that is not proved; `Untraced` hands an order-2 valley to SM7,
     which marches tangent curves; `Singular` names a contact SM12 owns (contact of order 3
     and 4, §7).
   - Against: none of the eleven slow cases is answered; they are refused cheaply.
3. **`flat` (order above 2) is `Singular`, order 2 is `Untraced`.** With one principal
   direction curved apart the contact set is locally a curve (or a point SM7 can classify by
   marching); with `Q` zero within its bound nothing local decides it. Against: `flat` is a
   bound test, so an order-2 valley whose curvature apart is below the bound's width at the
   resolution is called flat; the refusal is still honest, but the name is the more severe one.
4. **The pre-pass (`Survey::valleys`) refuses the whole intersection on any valley.**
   - For: the pairs around a valley are the expensive ones (their solves sweep the near-zero
     region), and a valley refuses the intersection whatever they hold; the least point of
     the pre-pass is order independent.
   - Against: the refusal can name a different point from the plans' (a valley in a
     candidate pair, where a seed or node elsewhere would also refuse), and the pre-pass
     misses valleys in pairs whose cones are unbounded (a whole cylinder), which the plans
     then find after halving (`y23_t6_ex1`, `c2n_cylN_on_planeN`'s halves).
5. **The search's stop: no movement, or three steps in a row without halving the residual.**
   Near a root of order up to 4 Gauss-Newton halves the residual at least every step; the
   first version stopped on the first step that did not, which lost the flat valleys of
   `y23_t2_ex2` and `y23_t2_ex4` (their first steps overshoot). Three in a row keeps them
   (27 and 135 steps) and costs about 4 steps per pair where there is no valley.
   Against: a tuned constant; the proof does not depend on it, only whether a valley is found
   before the solve (a valley the search misses is swept by the solve as in SM5).
6. **`DESCENT = 64`.** A bound on a search, not on a proof (see 5). No case in the corpus or
   tests reached it after the stop rule.
7. **Canonical roles by boxes.** The search runs on (first, second) by `before`, not by
   operand, so a swap gives the same bits. Against: one more comparison of boxes per pair.

### 22.3 Tests

`tests/survey.rs`, new, each against a closed form:
- `a_contact_of_order_two_along_a_line_is_a_valley_refused_as_untraced`: a unit cylinder
  about the x axis lying on the plane `z = -1` (both as NURBS). Every valley point the plans
  report is on the line of contact `y = 0, z = -1` (within 1e-6), every valley is of order 2
  (`flat: false`), and `intersect` is `ssi_untraced` with the same bits under a swap.
- `a_contact_of_order_four_along_a_line_is_a_flat_valley_refused_as_singular`:
  `z = (x - 1/2)^4` as a degree (4, 1) Bézier on the plane `z = 0`. `intersect` is
  `ssi_singular` (`DegenerateForm`) with the same bits under a swap, at a point with
  `|x - 1/2| <= 1e-2` and `|z| <= 1e-9`.

Touches and nodes keep SM5's tests (`contacts_are_classified_and_refused_or_answered_by_kind`
and the corpus's `c3n_parab_parab_apex`, `y23_t6_ex4_tangential_point`), unchanged and passing.
No test changed or removed.

### 22.4 Measurements

The ssi-corpus (`score_corpus`, release, the same loaded build machine for both; times not
deterministic):

| | `sm5` (main) | `sm6b` |
|---|---|---|
| pass | 58 of 113 | 58 of 113 |
| refused | 49 (`ssi_unresolved` 43, `ssi_untraced` 5, `budget_exhausted` 1) | 49 (`ssi_unresolved` 38, `ssi_singular` 5, `ssi_untraced` 6) |
| failed | 6 | the same 6 |
| total | 53.7 s | 14.6 s |

Verdicts that changed (refusals renamed; no pass lost or gained):

| case | `sm5` | ms | `sm6b` | ms |
|---|---|---|---|---|
| `c2n_cylN_on_planeN` | `budget_exhausted` | 25,237 | `ssi_untraced` | 2.2 |
| `c2n_quartic_contact_parabola` | `ssi_unresolved` | 10,870 | `ssi_singular` | 124 |
| `y23_t6_ex1_tangent_line` | `ssi_unresolved` | 4,897 | `ssi_singular` | 2,213 |
| `y23_t2_ex4_tangential_curve_saddle` | `ssi_unresolved` | 2,089 | `ssi_singular` | 1.1 |
| `y23_t2_ex2_tangential_curve` | `ssi_unresolved` | 765 | `ssi_singular` | 12.0 |
| `y23_fig1f_high_order_contact` | `ssi_unresolved` | 76 | `ssi_singular` | 55 |

The other slow refusals, same verdicts:

| case | `sm5` ms | `sm6b` ms | why |
|---|---|---|---|
| `y23_t2_ex3_loop_two_curves` | 5,765 | 8,321 | not a valley: two transversal curves; the time is successful critical and edge solves (~3 s each), noise between runs |
| `y23_t2_ex1_tangent_line` | 920 | 176 | |
| `y23_fig1d_two_quads` | 714 | 711 | no valley; halving to the resolution |
| `y23_fig1c`, `y23_fig1b` | 208, 203 | 207, 201 | |

Four cases looked slower in the full runs (`c1n_sphereN_cylN_two_loops` 230 to 500 ms,
`c1n_torusN_planeN_nested` 50 to 105, `y23_t2_ex6` 177 to 256, `c9n_elevated_paraboloids` 116
to 128). Run back to back, main then `sm6b`, twice, on one machine, they are 272/274 against
282/283 ms, 59/58 against 58/58, 205/198 against 200/203 and 152/144 against 154/155
(`y23_t2_ex3` 5,616/5,985 against 5,655/5,667): load noise, apart from the search's 3 to 4
percent on `c1n_sphereN_cylN` and `c9n`.

Added work, from throwaway counters (not committed), on the cases that reach the search:

| case | pairs searched | steps | search time |
|---|---|---|---|
| `c1n_sphereN_cylN_two_loops` (no valley) | 264 | 1,104 | 20 ms |
| `c9n_elevated_paraboloids` (no valley) | 60 | 136 | 21 to 107 ms |
| `c2n_cylN_on_planeN` | 8 | 48 | 3 ms |
| `c2n_quartic_contact_parabola` | 8 | 112 | 7 ms |
| `y23_t2_ex2` | 4 | 135 | 29 ms |
| `y23_t2_ex4` | 1 | 27 | 3.6 ms |
| `y23_t6_ex1` | 12 | 102 | 7 ms |

`y23_t6_ex1` stays at 1.3 to 2.2 s: its valley lies in pairs whose cones are unbounded, so the
pre-pass misses it, and the plans' adjacent pairs run critical solves of about 19k boxes each
that succeed (no root) before the valley pair is reached.

Per pair against the pin (SM5's table, 18.4; ours the survey alone, NURBS forms, units of the
budget; main and `sm6b` timed back to back on the same machine):

| case | pin, `strip` off / on | main | `sm6b` |
|---|---|---|---|
| sphere and sphere (circle) | 0.71 / 1.05 ms | 1.65 s, 80,493 | 1.86 s, 89,912 |
| tiny loop, `delta` 0.5 | 0.21 / 0.63 ms | 20.8 ms, 1,286 | 23.6 ms, 1,301 |
| tiny loop, `delta` 1e-3 | 0.12 / 0.46 ms | 13.8 ms, 1,031 | 14.7 ms, 1,051 |
| perpendicular cylinders 1, 2, offset 0.3 | 0.41 / 0.50 ms | 31.4 ms, 2,416 | 33.4 ms, 2,432 |

The diagonal near-touch (two unit spheres `2^-k` apart, NURBS, `intersect` end to end, proved
empty at every gap): main 6,191 / 7,662 / 8,368 / 8,430 units at `k` = 4, 6, 10, 20, `sm6b`
6,497 / 8,098 / 8,831 / 8,897 (141 to 187 ms against 159 to 201 ms). (§18.4's 3,067 to 10,351
were measured before main's later changes; these are main as of this branch.)

The gap to the pin is SM5's (30 to 2,000 times); this row adds 1 to 12 percent of units on
pairs with no valley (the sphere pair: 3,694 pairs searched, about 4 steps each). Nothing here
closes it; 18.5's candidates (Bernstein-form jets, a cheaper first split) remain.

### 22.5 Open

- **The field path's critical cells.** Touches (isolated contacts), nodes and tangent curves
  inside a piece on the field path, curves along the extent's rim, and poles divided out are
  not built: those pairs stay `ssi_unresolved` where SM6a left them. The valley test is the
  survey's (NURBS against NURBS). Proposed: a row of its own (call it SM6c) on the field path's
  cells, using the same box proof on `g = f(S(u, v))` and its gradient.
- **Poles.** A touch at a pole and an edge tangent to the other surface stay refused
  (`c8_sphere_cyl_through_poles`, 168 ms, `ssi_unresolved`).
- **`y23_t2_ex3` (8 s) and `y23_t6_ex1` (2 s)** are the remaining cost; neither is swept by a
  valley. Both are the critical solve's cost on pairs that succeed (18.5's per-pair cost).
- **The search on pairs without a valley** (decision 1). A solve that tested its boxes at the
  resolution for a valley would remove it; that is a change to the shared solver, left for
  after SM7.
- **The pre-pass on unbounded cones** (decision 4): halving the candidate pairs once before
  the pre-pass would catch `y23_t6_ex1`'s valley first; not done, since it changes the plans'
  pairs for every case.

## 23. SM7 as built (11-28)

SM7 builds the march (row SM7, §4.5): `general::intersect` on a NURBS pair that the field path
does not take now traces the survey's plans into branches, nodes and certificates.
`SsiError::Untraced` now names only SM6b's order-2 valleys (§22), which the march does not
trace.

### 23.1 What exists

- **`general/march.rs`, `march(surfaces, extents, seeds, nodes, tol, res, swap, budget,
  stop) -> Result<Marched, SsiError>`** (`pub(crate)`; module docs hold the method).
  - **The step.** The predictor moves along `T = n_A x n_B`. The corrector is Newton on the
    four unknowns, with `S_A - S_B = 0` and a plane across the step at `x + h T`, or with one
    coordinate fixed on the extent's edge where the prediction leaves it. It is converged at a
    quarter of the coincidence times `sin(n_A, n_B)` (the conditioning bound) and must contract
    after its first two iterations. There is no fixed iteration count.
  - **Step control.** `h` is the least of the turn bound (`h kappa <= 0.06`), the chord
    deviation (`kappa h^2 / 8 <= tol`), a tenth of the extents' size, and twice the last step.
    `kappa` comes from both surfaces' normal curvatures, in a form stable as `n_A . n_B < 0`.
    A step is halved when the corrector fails, when it travels outside `[h/4, 2h]`, or when the
    tangent turns by more than 0.12. Below the resolution the march is `Stalled` there.
  - **Linking by identity.** Each chord takes the seeds within `4 tol` of it whose uv lies in
    the chord's uv box. The box is widened by its own size and by half the chord's uv length,
    for the case where a coordinate turns between the ends. An arc ends:
    - at a rim seed (its exit step is solved on the edge);
    - at a periodic seam (a `Seam` node; the march goes on from the other side);
    - at a crossing node within two steps ahead;
    - at its start seed (a loop).
  - **The order.** First the four null directions of the relative form at each `Node`
    critical, node by node. Then each unused rim seed, inward. Then each seed left: forward,
    and if that does not close, backward too, joined. A used seed met again is a curve traced
    twice, which is `Stalled`, never a duplicate branch.
  - **`Stalled` sites.**
    - no state or frame at a seed or node;
    - the node slot an arc arrives by is already used;
    - a step below the resolution;
    - an exit with no rim seed at it;
    - a used seed met again;
    - an edge tangent to the curve.

    `at` names the point and `step` the last `h`.
  - **The answer.** Branches are degree 1 on chord length, with pcurves on the same knots.
    Each is oriented along `n_A x n_B` at its middle chord, and vertices within the
    resolution are merged.
  - **Certificates.**
    - `on_surface`: residual + `h_L1^2 d2 / 8`, with `d2` the second partials bounded over
      each 64-vertex run's uv hull.
    - `to_intersection`: the most of `gap / sin` (or, at a crossing node, `sqrt(2 gap /
      |lambda|)`, with `lambda` the relative form's least eigenvalue) plus the span's sag:
      a quarter of the chord times the turn between its end tangents. An arc's vertex at a
      node takes the node's null direction as its tangent.
  - **Operand order.** `intersect` puts the pair in a canonical order by the bits of
    their extents and points (`key`). The march runs on that order and swaps the answer back
    when needed: points reversed, knots mirrored, pcurves and `Rim` swapped. The same bits come
    out either way round.
- **`general/mod.rs`.** After `field::trace` declines a pair, `intersect` gathers the plans'
    seeds, kept once by `Seed::same_as`, together with the seeds on each critical's ray. It
    then gathers the `Node` criticals and the touches. A `Singular` contact is still refused
    at the least point. With no seed and no node, the answer is the touches alone.
- **`error.rs`.** `Untraced` stays for SM6b's order-2 valleys only, with its doc and message
  reworded ("a tangential contact at ... is not traced"). Seeds and nodes now go to the march.

### 23.2 Decisions, for and against

1. **One march over all pairs, with seeds consumed by proximity, not linking per pair.**
   - For: a curve crossing many pieces is one branch, with no stitching across pair edges, and
     a curve met twice is caught as an error, not emitted twice.
   - Against: matching runs over the seeds, not the pairs, and it misses a seed that lies off
     its chord's uv box. That was a bug at a coordinate's turning point, fixed by the widened
     box (decision 6).
   - Change if: a seed lies within `4 tol` of a chord on another branch. That is two
     branches closer than the coincidence, a contact the survey should have named.
2. **The certificate is an estimate, not a proof.** First-order distance plus sag from the
   tangents, and the surfaces' second partials over hulls.
   - For: it is cheap, it is sound on every closed form and corpus case scored, and SM8
     refits and proves per span (Krawczyk).
   - Against: it is not a proof. Beside a tangential crossing it was unsound until
     decision 5.
   - Change if: SM8 lands, when SM8's bound replaces it.
3. **`Untraced` is kept, narrowed to order-2 valleys.** An earlier version of this branch
   removed it, because nothing returned it once seeds and nodes were marched. SM6b (§22) then
   landed on main and refuses an order-2 valley with it, for SM7.
   - For keeping the refusal: along a curve of tangential contact the normals agree. The
     corrector's conditioning `sin(n_A, n_B)` is zero there, so this march cannot trace it.
     Answering without that curve would be wrong.
   - Against: a valley stays refused.
   - Change if: a march along tangential contact is built, stepping on the valley's own
     equations (the gap's gradient), not on `n_A x n_B`.
4. **Canonical operand order.** For: the same bits under swap by construction, not by a
   symmetric algorithm. Against: one comparison of 15 `u64` per call, and an answer flipped
   back when needed.
5. **The sag is the tangent triangle's, a quarter of chord times turn, not a circle's
   eighth. A node's arc vertices take the node's null directions as tangents.**
   - On `y23_t2_ex3` (four tangential double points), 3 of 10 certificates claimed below the
     observed distance: 2.1e-6 to 3.0e-6 against 3.0e-6 to 3.7e-6. Each worst sample lay
     mid-span on the span leaving or reaching a node. Its ends were on the truth to 1e-8.
     - Two causes. First, the arriving arc's node vertex took the previous vertex's tangent,
       so that span's turn read as zero. Second, beside a tangential crossing the branch's
       curvature changes along a span, where the circle's `L turn / 8` is exceeded.
     - A convex arc lies in the triangle of its chord and end tangents, whose height is at
       most `L turn / 4`. All 10 certificates now hold.
   - A first attempt bounded the node vertex by `sqrt(2 gap / |lambda|)` with the survey's
     enclosure gap (about 3e-11). It passed only by that gap's looseness, because the
     nodes are exact crossings (point gap about 1e-16). It also failed the Steinmetz
     closed form's `1e-8`. The term stays, on the state's point gap less its rounding, for
     crossings with a real gap.
   - Against: the sag claim doubles everywhere, still within the closed forms' `1e-8` at a
     coincidence of `1e-9`.
   - Change if: SM8 proves the spans.
6. **The chord's uv box is widened by half the chord's uv length.** Where a coordinate turns
   along the curve (a circle's least `x` on a plane), both ends of a chord lie on one side of
   the seed between them by the chord's sag. That is more than the box's margin once the
   coincidence is coarse (`1e-7` and up). The seed was missed, marched again, and met as
   used: `Stalled` on `c1n_torusN_planeN_nested`.
   - For: the widening is bounded by the chord's own uv size, so it stays local.
   - Against: a looser box admits a seed of another sheet only if it is also within `4 tol`
     in 3-D (decision 1).
7. **Density is set by the chord deviation at the coincidence.** This is §4.5 as designed: a
   polyline within `tol` of the curve, refitted by SM8. The cost is the vertex count, which
   goes as `1/sqrt(tol)` (23.4).

### 23.3 Tests

New, in `tests/march.rs`, against SM0's closed forms on the NURBS images:

- `every_branch_is_on_the_truth_and_covers_it`: Hausdorff within `1e-8` both ways, pcurve
  points within their claim (at most `1e-6`), and `to_intersection` at most `1e-8`. The
  cases are tiny loops at `delta` 0.5 and 1e-3, two spheres, and cylinders (1, 2, 0.3),
  (1, 2, 1.6) and (1.5, 1.5, 0).
- `each_closed_curve_is_one_branch`
- `crossing_branches_meet_at_their_nodes`: Steinmetz, with 2 crossings, each the end of
  4 arcs.
- `the_answer_is_the_same_bits_every_run_under_any_budget_and_either_way_round`: the exact
  budget passes, one unit short is `Budget`, and the swap reverses points, mirrors knots and
  swaps pcurves.
- Only the accuracy test and the crossing test run at a coincidence of `1e-9`. The other
  march tests run at `1e-6`, because they march each case up to five times and the vertex
  count goes as `1/sqrt(tol)`.
- `the_budget_and_the_stop_end_the_march`
- `seeds_where_a_coordinate_turns_are_met`: torus and plane at three heights and three
  coincidences. Each circle is traced once, within the coincidence of its closed form. It
  fails before decision 6 with `Stalled`.

Changed:

- `general/tests.rs`:
  - `refused_pairs` became `marched_pairs`.
  - `a_general_pair_is_refused_by_name_where_it_lies` became
    `a_general_pair_is_marched_onto_its_curve`. It proved the refusal named a point on the
    curve; now the points lie within 1e-8 of both closed forms.
  - `closed_forms_answer_first_and_spend_nothing` now expects `Traced` equal to the direct
    run.
  - `the_answer_is_the_same_bits...` compares point bits.
  - `swapping_the_operands_names_the_same_place` became
    `swapping_the_operands_gives_the_same_points`, with reversed points equal.
  - New: `a_march_that_meets_no_seed_at_the_rim_is_stalled_there`, two planes.
- The `Untraced` row of `every_cause_has_a_kind_a_name_and_a_line` takes the new message.
- `general/tests/apart.rs`: the `Err(Untraced)` arm became `Ok`, with points inside the
  shared box.
- `tests/survey.rs`: `contacts_are_classified_and_refused_or_answered_by_kind` became
  `..._and_answered_by_kind`. The Steinmetz pair in NURBS form now answers 2 crossing
  nodes, where it was `ssi_untraced`.

The guard for decision 5 is the corpus case `y23_t2_ex3_loop_two_curves`: no closed form
has a tangential crossing.

### 23.4 Measured (release, throwaway timer and counters, not committed)

Corpus (SM10, release, against main with SM6b):

| | pass | refused | failed | total time |
| --- | --- | --- | --- | --- |
| main | 58 | 49 (`ssi_singular` 5, `ssi_unresolved` 38, `ssi_untraced` 6) | 6 | 12.7 s |
| `sm7` | 63 | 44 (`ssi_singular` 5, `ssi_unresolved` 38, `ssi_untraced` 1) | 6 | 11.3 s |

All five `ssi_untraced` cases now pass: `c1n_parab_parab_circle`,
`c1n_sphereN_cylN_two_loops`, `c1n_torusN_planeN_nested`, `y23_t2_ex3_loop_two_curves` and
`y23_t2_ex6_loop_and_point`. No other verdict changed, and no certificate fails. The one
`ssi_untraced` left, `c2n_cylN_on_planeN`, is an order-2 valley (SM6b), which the march does
not trace. The time is not deterministic. `y23_t2_ex3` is the slowest case at 6.4 s, for
10 branches; main spends 7.6 s refusing it.

Per pair, NURBS against NURBS at a coincidence of `1e-9`, `intersect` end to end. The pin's
figures are SM5's (18.4: the pin's whole intersection, `strip` off and on). Units are
budget units (survey: one per box or solve; march: one per step tried):

| case | pin, `strip` off / on | `sm7` | units (survey + march) | vertices |
| --- | --- | --- | --- | --- |
| sphere and sphere | 0.71 / 1.05 ms | 3.11 s | 202,637 (80,493 + 122,144) | 85,887 |
| tiny loop, `delta` 0.5 | 0.21 / 0.63 ms | 194 ms | 91,750 (1,286 + 90,464) | 90,489 |
| tiny loop, `delta` 1e-3 | 0.12 / 0.46 ms | 53 ms | 20,582 (1,031 + 19,551) | 19,552 |
| cylinders 1, 2, offset 0.3 | 0.41 / 0.50 ms | 320 ms | 148,220 (2,416 + 145,804) | 145,828 |
| cylinders 1, 2, offset 1.6 | | 265 ms | 122,488 (2,437 + 120,051) | 120,076 |
| Steinmetz 1.5, 1.5 | | 462 ms | 193,903 (7,271 + 186,632) | 186,642 |

- **The march takes about one step per vertex.** Rejections are under 1%. A step costs
  about 2 µs: two jets of order 2 and the Newton solve.
- **The gap to the pin is the vertex count.** The chord deviation at `tol = 1e-9` sets
  `h ~ sqrt(8 tol / kappa)`, about 1e-4 on unit curvature, so 1e4 to 1e5 vertices per
  branch. The pin's march samples coarsely and refits.
- **This is not fixed here.** Fewer vertices need a fitted output whose error is bounded
  between the vertices. That is SM8's Hermite refit: its deviation goes as `h^4`, so
  `h ~ (384 tol / kappa^3)^(1/4)`, about 0.014, about 100 times fewer steps. Until then the
  answer's claim is a polyline within the coincidence.
- It is named as the follow-up: step by SM8's span bound once SM8 lands.
- For comparison, main's field path (SM6a) answers the analytic forms of these pairs in 0.6
  to 4.0 s and 150k to 1.5M units. The march is within that or below.

### 23.5 Open

- **Vertex density** (23.4): step by the Hermite span bound with SM8.
- **The certificate** (decision 2): SM8's per-span proof replaces the estimate. The pcurve
  bound is loose, up to `1e-6` where the points are within `1e-8`, because it takes the L1
  step and the hull's second partials.
- **Order-2 valleys** (decision 3) are refused `Untraced`: a march along tangential contact.
- **A curve along an extent's edge** (a tube circle on a torus's `u = 0` line) is refused by
  the survey (`Unresolved`), before the march.
- **Debug-build test time.** The accuracy test and the bits test still take 2.5 and
  3.7 minutes in debug, the workspace's slowest, from the vertex count above and the survey
  run five times per case. They are well within `cargo xtask fast`, and SM8's coarser steps
  cut both.

## 24. SM8 as built (11-28)

SM8 proves the march's answer (row SM8, §4.7, §4.8). A branch is now one C1 cubic B-spline
with its two pcurves on the same knot vector, and each span's residual on each surface and
its distance to the intersection are enclosed, not estimated. A span neither proof bounds
below the resolution is `SsiError::Uncertified` there. The march steps by the span bound
(`h ~ (384 tol / kappa^3)^(1/4)`), the follow-up named in 23.4: 90 to 170 times fewer
vertices, and every case of SM7's table 2 to 4 times faster but the spheres, whose time is
the survey's.

### 24.1 What exists

- **`general/march.rs`** (module docs hold the method).
  - **The step.** `h` is the least of the turn bound, the Hermite span's deviation
    `kappa^3 h^4 / 384 <= FIT tol` with `FIT = 1/8`, a tenth of the extents and twice the
    last step. The chord-deviation bound `kappa h^2 / 8 <= tol` is gone.
  - **The answer.** Per span the cubic Hermite of its ends' points with their unit
    tangents, on a parameter of the span's length estimated from chord and turn
    (`span_length`). The pcurves take the uv velocities of the same tangents on the same
    parameter. Every inner knot is doubled: `[0 x4, t_1 x2, ..., T x4]`, C1. The 3D curve
    and both pcurves share the knots; vertices within the resolution are merged as before.
  - **Fritsch-Carlson** (`certify.rs`, `limit`). Where a pcurve span's Bézier points leave
    the range it may cover (the extent, cut at the nearest knot line on each side where the
    surface is less than three times differentiable: `cell`), both ends' velocity
    components on that axis are cut by Fritsch-Carlson's rule, so the span is monotone
    between them. A vertex keeps the least cut of its two spans. The limit runs again
    after every round of splits, and a span whose ends changed is tested again.
  - **Closed branches on a seam** (`closing`). A closed branch ends at its first vertex.
    Where that vertex lies on a periodic seam, it ends on the seam's side nearer the last
    vertex, so no pcurve span crosses the whole period.
  - **Seeds at the new step length** (decision 7). Three changes keep every seed met
    where SM7's short steps met it by accident:
    - The span into a node: an arc that reaches a node within two steps ends with one span
      from its last vertex to the node. The seeds on that span are now used, as a step's
      are (a piece-edge seed lay on it, and was marched again from the node's far side:
      `Stalled` on Steinmetz at `1e-6`). If the node is farther than one step, the march
      steps halfway first, so that span is within a step's bound (it was 1.7 steps on
      `y23_t2_ex3`, 7.7e-6 off a seed at a coincidence of `1e-6`).
    - The first step from a node is at most half the distance to the nearest other node,
      so the next node is met, never stepped past (`y23_t2_ex3`, two nodes 0.04 apart).
    - A step is rejected and halved when a seed lies beside its span, nearer than a 64th
      of the chord but farther than four coincidences: the span is off the curve by more
      than its bound allowed (curvature rising across the step), and the seed would be
      passed and found used later (`y23_t2_ex3`, 7.3e-6 at `1e-6`).
- **`general/march/certify.rs`** (new): `certify(vertices, closed) -> Result<(vertices,
  Certificate), SsiError>`, per branch, `pub(super)`.
  - **Residual** (`residual`), on each surface, of `e(t) = S(p(t)) - c(t)`: the Hermite
    interpolant of the ends' `e` and `e'`, at most `max |e_i| + 4 delta (|e_0'| + |e_1'|) /
    27`, plus `delta^4 / 384 sup |e''''|`. `e''''` is enclosed by the chain rule from the
    surface's partials to order four over the span's uv box (`partials_over`, with knot lines
    crossed at least three times differentiable) and the pcurve's Bézier derivatives. Where
    a knot line inside the box leaves the surface less smooth, the order-two form
    `delta^2 / 8 (sup |e''| + sup |H''|)` is used. A knot line the ends straddle is first
    cut by a vertex solved on it (`straddle`, `knot_vert`).
  - **Distance** (`krawczyk`): a parametric Krawczyk test on the four offsets of the pcurves'
    points, for `S_A - S_B = 0` and `n . ((S_A + S_B) / 2 - c(t)) = 0`, with `n` the chord's
    direction (the ends' tangents' sum where the chord is under about `1e-12`). The
    residuals and the Jacobian are enclosed over the uv boxes widened by the test's radius.
    When it closes, every `c(t)` has a unique intersection point on its plane within the
    residual plus the Jacobian times the radius.
  - **Splitting.** A span is proved when both residuals are within the coincidence and the
    distance within four. Otherwise it is split at a vertex solved on the plane across its
    middle, and tested again.
  - **Beside a crossing node.** The normals agree at the node, so the test cannot close on a
    span that ends there, and closes only loosely beside it. Such a span is bounded by the
    node's own bound plus its farthest Bézier point's distance from the node. From six
    splits on, a span keeps the looser bound it has: the test's, or the node's once that
    is within a quarter of a thousand coincidences (or `2 sqrt(gamma_64)` times the points'
    size). It also keeps the node's when the span is no nearer the node than its own length,
    so no split halves it, within `sqrt(tol reach)` (`reach` the points' size). Below the
    resolution, or at 60 splits, a span with no bound at all is `Uncertified`.
  - **The certificate** is the greatest of the spans' bounds plus the rounding of the
    points' size, per claim.
  - **Budget.** One unit per span tested and per vertex solved.
- **`SsiError::Uncertified`** (SM3's variant) is now returned, at the span's middle.
  `Basis::Certified` is unchanged: the body layer stores these certificates under it
  (`traced.rs`).

### 24.2 Decisions, for and against

1. **C1 cubic Hermite on doubled knots, not a C2 fit.**
   - For: each span is fixed by its two vertices alone, so a span is proved, split and
     proved again without touching its neighbours. The march's points and tangents are
     already on the curve to the corrector's tolerance.
   - Against: two knots per vertex, so the control net is twice the vertex count, and the
     curve is C1, not C2.
   - Change if: a consumer needs C2 (a later knot removal can merge spans whose joins are
     C2 within the coincidence).
2. **`FIT = 1/8` of the coincidence for the step's span bound.** Measured at a half, an
   eighth and a sixteenth: SM7's five quick cases total 23,549, 22,917 and 23,804 units.
   - For: the residual enclosure overestimates the true deviation (the `sup |e''''|` over
     a box, and the ends' term), so a coarser step splits more spans, each split a solved
     vertex and two more tests. An eighth is the least total, and the best on Steinmetz.
   - Against: the optimum is flat, within 4%, and may differ on other curves.
3. **Fritsch-Carlson only where a span would leave its cell.** Inside the cell the Hermite
   is left alone: its uv overshoot is within the surface's domain and the residual bounds
   it. At the extent or at a low-continuity knot line an overshoot would evaluate the
   surface where the enclosure is not valid.
4. **The Krawczyk plane's normal falls back to the tangents' sum.** A knot vertex at `pi` on
   the T-pipe left a span of 6.6e-13, whose chord has no direction to `1e-12`. The test
   failed there and the span was `Uncertified`, in four unit tests of the general path.
5. **Beside a crossing node the bound is the node's plus the reach, capped.**
   - For: no proof of distance closes at a point where the normals agree, and halving the
     span does not halve that bound. Without a stopping rule, splitting ran to the
     resolution.
   - Against: Steinmetz claims `9.0e-7` at a coincidence of `1e-9`, where SM7's estimate
     claimed `8.8e-9`. The points are as close as before: the claim is looser, not the
     curve.
   - Change if: a node-aware enclosure is built (the relative form's quadratic about the
     node bounds the distance by `|x|^2`, not `|x|`).
6. **The closing vertex takes the seam's side nearer the last vertex.** The torus test
   took 294 s in debug: a loop started on the torus's `u = 0` seam closed at `u = 0` after
   a last vertex at `u = 0.993`, so its last pcurve span crossed the whole period. The
   knot cuts then filled it with far-side vertices.
7. **Seeds are met by the span, with the step shortened where they would be missed.**
   - For: linking stays by identity (SM7's decision): each seed is used once, by the span
     that passes it. The span bound is an estimate from the curvature at the step's start,
     so a span can be off the curve by more than `NEAR` coincidences where the curvature
     rises; the guard catches the case that matters, a seed beside the span.
   - Against: a seed scan over a wider box per step tried (no units), and one step more per
     node approach. A seed of another branch within a 64th of the chord also shortens the
     step, until the chord is 64 times its distance.
   - Change if: the bound takes the curvature's derivative, so the span is within it by
     construction.

### 24.3 Tests

No test was removed. Changed:

- `tests/march.rs`:
  - The branches are sampled per span of the B-spline (128 per span for the accuracy
    test, 8 for the torus), not at their control points.
  - `every_branch_is_on_the_truth_and_covers_it`: the pcurves share the curve's knots,
    the pcurve claim is at most `1e-8` (was `1e-6`), pcurve points at 16 per span are within
    it, and `to_intersection` is at most `1e-8`, or `1e-6` for a branch ending at a crossing
    node (decision 5).
  - Debug builds run fewer cases. The accuracy test runs a tiny loop (`delta` 1e-3) and
    cylinders (1, 2, 0.3) at `1e-9`; the bits test the two tiny loops and those cylinders;
    the budget test the cylinders in place of the spheres; the closed-curve test without
    the spheres; the torus test two heights of three. The spheres' survey alone takes about
    a minute unoptimised. Release builds run every case.
- `general/tests.rs`: `points` samples eight per span and the ends.
- `general/tests/apart.rs`: `touching_and_crossing_pairs_are_never_dropped` takes
  `Uncertified` as a refusal where it lies, as `Unresolved` is: surfaces within the
  coincidence of tangent along a curve.

Debug times (`cargo nextest`, loaded machine): the accuracy test 19.5 s (was 2.5 minutes),
bits 9.5 s (was 3.7 minutes), torus 11.4 s, the rest under 5 s.

### 24.4 Measured (release, throwaway timer, not committed)

The SM10 corpus (113 cases, release, run back to back with main at the branch's base): no
verdict changes, pass 63, refused 44 (singular 5, unresolved 38, untraced 1), failed 6
(incomplete 1, wrong topology 5), and no certificate fails. Times are noisy on a loaded
machine: the 76 timed cases but `y23_t2_ex3` take 3.9 s before against 4.1 s; `y23_t2_ex3`
takes 7.2 s against 10.0 s, all of it in `certify` beside its four crossing nodes (about a
thousand failed Krawczyk tests per arc, decision 5), while its claim falls from `3.7e-6` to
`3.6e-7`.

Per pair, as 23.4 (`intersect` end to end at `1e-9`):

| case | pin, `strip` off / on | before (main) | `sm8` | units, before / `sm8` (survey + march) | vertices, before / `sm8` | claim, `sm8` |
| --- | --- | --- | --- | --- | --- | --- |
| sphere and sphere | 0.71 / 1.05 ms | 2.78 s | 2.66 s | 212,056 / 128,345 (126,222 + 2,123) | 85,887 / 865 | 4.0e-9 |
| tiny loop, `delta` 0.5 | 0.21 / 0.63 ms | 166 ms | 56 ms | 91,765 / 3,055 (1,301 + 1,754) | 90,489 / 746 | 3.7e-9 |
| tiny loop, `delta` 1e-3 | 0.12 / 0.46 ms | 47 ms | 23 ms | 20,602 / 1,499 (1,051 + 448) | 19,552 / 225 | 1.9e-9 |
| cylinders 1, 2, offset 0.3 | 0.41 / 0.50 ms | 288 ms | 69 ms | 148,236 / 4,231 (2,432 + 1,799) | 145,828 / 898 | 1.5e-9 |
| cylinders 1, 2, offset 1.6 | | 243 ms | 61 ms | 122,492 / 3,833 (2,441 + 1,392) | 120,076 / 694 | 2.4e-9 |
| Steinmetz 1.5, 1.5 | | 420 ms | 166 ms | 193,992 / 10,325 (7,360 + 2,965) | 186,642 / 1,317 | 9.0e-7 |

Before is local main at the branch's base, the same harness, run back to back. Vertices
for `sm8` are the spans' ends (half the control points); the claim is the greatest
`to_intersection`.

- **The march is now the smaller part.** Its units fall 40 to 90 times (1,754 against
  90,464 on the large tiny loop) and the vertices 90 to 170 times; the survey's units,
  unchanged, are now most of every case. Time falls 2 to 4 times but on the spheres.
- **The spheres are the survey's.** Their survey takes 126k units and about 2.8 s in
  `plans` (SM5's), unchanged by this branch; the march is 2.1k units.
- **The claims.** Every case but Steinmetz claims within `4e-9`. Steinmetz claims `9.0e-7`
  (decision 5).

### 24.5 Open

- **The spheres' survey** (24.4): 2.8 s of `plans` against the pin's 1 ms, SM5's or
  SM11's.
- **The claim beside a crossing node** (decision 5), up to `sqrt(tol reach)`.
- **`certify` beside crossing nodes** (24.4): `y23_t2_ex3` spends about 2.8 s more in
  failed Krawczyk tests at the node concessions; a cheaper test before splitting there.
- **Two knots per vertex** (decision 1), if a consumer wants fewer.

## 25. SM9 as built (11-28)

SM9 puts the general intersector into the Boolean (row SM9). Stage 4 now traces a pair of
faces that no closed form covers, where it used to refuse it as `Unsupported(SsiPair)`. A
pair the intersector refuses stays a typed refusal: `SsiPair` carries the intersector's own
`SsiError`, as SM3 made it. The tpipe (two cylinder walls of unlike radii meeting in a
quartic) now builds, and its volume is judged on the testkit's truth.

### 25.1 What exists

- **`scx-boolean` `faceface.rs`, stage 4.** On a pair `analytic::intersect` does not solve:
  - `apart` first, as before, so a pair whose faces provably cannot touch is dropped
    without tracing.
  - Then `general::intersect` over each face's uv box, with each periodic direction that
    spans a whole period replaced by the surface's period (`one_period`). A face's box is a
    rounded-out enclosure, so a whole cylinder wall's box is a few ulps wider than the
    period, which the surface's NURBS image refuses.
  - An `SsiError` becomes `BooleanError::of_ssi` (budget and stop as themselves, every
    other cause `Unsupported(SsiPair { a, b, kinds, cause })`).
- **`Found::traced`** turns `Traced` into stage 4's sections:
  - **The certificate is checked against the resolution.** A branch whose
    `to_intersection`, or either surface's `OnSurface::Within`, exceeds
    `Resolution::approx()` is refused `SsiError::Uncertified` at its start. Stage 4's edges
    are written with no accuracy, so a looser curve would be a gap no record holds.
  - **Seam and pole nodes are joined.** Such a node splits a branch only because one
    surface's uv is not continuous there; the 3D curve is. Where exactly one arc ends at
    the node and exactly one starts there, the two are joined (`joined`: knots
    concatenated with a knot of multiplicity `p` at the join, C0), or, when they are the
    same arc, it becomes a closed loop.
  - **Rim ends that meet are closed.** An open branch from a rim to a rim whose two ends
    are within `approx()` of each other is a closed loop cut at a seam of one face's
    one-period box. This is the tpipe's case: the branch wall's seam.
  - **Crossing nodes are not joined.** Their arcs' ends are cut by the merged points, as
    any section's are.
  - Touches and coincident pieces pass through as the closed forms' do.
- **Cuts on a B-spline** (`nurbs_foot`, used by `cut_at` and `turned`): per knot span, the
  exact foot on a degree-1 segment, else 16 samples and Newton on `(C - p) . C'`, accepted
  within the reach. `turned` snaps a cut within `1e-12` of the length to the end (a cut at
  `t = 1.3e-19` was refused before, giving `LooseSection`).
- **Stage 5** writes the traced curve's pcurves as every section's: `pcurve_of` gives the
  exact `Curve2::OnChart` of the 3D curve on each analytic surface, certified by SM1b's
  interval subdivision. The intersector's own B-spline pcurves are not used (25.2,
  decision 4).
- **`scx-nurbs` `eval_over.rs`: centred interval enclosures.** `point_over` and `jet_over`
  now meet the basis-form enclosure with the centred form `C(m) + C'(B) (B - m)` and keep
  the intersection. The basis form has the dependency problem: over a narrow parameter box
  its width is about the box's width times the control points' size, not the curve's
  change. The centred form is used where it is valid, a box with no interior knot of
  multiplicity above the degree (`spread`), and the f64 path is unchanged (a point is not
  spread).

### 25.2 Decisions

1. **`apart` then `general::intersect`, not `scx_ssi::intersect`.** Stage 4 has already
   tried the closed forms (`analytic::intersect`) and owns the `apart` test that drops a
   pair with no contact (BO2b's follow-up, 04 BO5). Calling the general intersector
   directly runs neither twice.
2. **One-period boxes** (above). For: a whole wall is traced once. Against: none found;
   the answer is in 3D, so nothing downstream reads the window.
3. **The certificate bound is `approx()`, half the zone** (`5e-6` at the default
   resolution). The tpipe's claim is `4.99994e-6`, inside it but close: the field path
   certifies to its coincidence tolerance, the zone, not to the bar stage 4 holds it to.
   Swapped (branch union pipe) the claim lands just past the bar and the pair is refused
   `Uncertified` at the branch wall's seam, a typed refusal, not a wrong body. Two looser
   and two other bars were tried and rejected:
   - the whole zone (the bound an edge with no accuracy may have): the algebra suite then
     built bodies the later stages refused (`Defect(Build)`, the contract's
     `SignUndecided`, `LooseSection` on crossed cylinders), and the torus touch was lost;
   - tracing at half the resolution (`Resolution::new(approx)`): it changes what touch and
     coincidence mean to the intersector, and the torus touch was lost the same way.
   The fix belongs in the intersector: a certification tolerance the caller passes (25.5).
4. **Pcurves from `OnChart`, not the intersector's B-spline pcurves.** A deviation from
   row SM9's "certified uv". `OnChart` is exact by construction on an analytic surface and
   certified by SM1b; it is what every other section's pcurve already is, so stage 5 needs
   no second path. The intersector's pcurves would be a second approximation, certified
   only to the tolerance, on surfaces with exact charts. They remain the way for NURBS
   faces, which stage 4 still refuses (`Unsupported::Nurbs`).
5. **The centred form in `scx-nurbs`.** A change outside `scx-boolean`, needed twice:
   - SM1b's chart check (`certify`) ran out of its `1 << 14` boxes on the tpipe's curve,
     because the basis-form enclosures forced boxes of about `1.7e-4` on a curve of 30,235
     knots (`Undecided { check: Band }`);
   - the face boundary's uv box (`scx-brep` `Boundary`) needs a finite and tight
     `Curve2::point_over`, or the face has no box and the build fails `Defect(Build)`.
   The centred form is the textbook remedy. It is only met with the basis form, so no
   enclosure is wider than before.
6. **Tests judged on truth.** BO5's tpipe test (an expected `Unresolved(SsiPair)`) is
   removed on purpose. The tpipe joins the testkit's boolean recipes as `Built`, with its
   truth volume `102.5 pi - tpipe_overlap()`, checked to `1e-9` relative; swapped, the
   same volume or the typed `Uncertified` of decision 3. The torus-box cases stay `Unsupported(SsiPair)`, as the intersector still
   refuses them; their tests are kept.

7. **A face bounded by a traced edge.** Two readers of a result still refuse NURBS
   edges, and SM9 types them rather than calling them failures:
   - the Boolean's own contact test (`contact.rs`), when its boundary test cannot place a
     point on a face, now answers `Unsupported::Nurbs` at the face's NURBS edge (step 5's
     work, already named) and keeps `Defect(UvUndecided)` for every other face;
   - the algebra suite's point classifier (`scx_bodyq::classify_point`) refuses NURBS
     edges by name; such a point is skipped and the rest are judged, as `recipes.rs`
     already counts them. The contract's `Mass(Unsupported(SignUndecided))` on a body with
     a traced edge is judged on by the measures and points, not failed (25.5).

### 25.3 Tests

- `scx-boolean` `tests/recipes.rs`: `walls_meeting_in_a_traced_quartic_are_built` (the
  `GENERAL` recipes checked as every recipe is: topology, validity, volume) and
  `the_tpipe_swapped_has_the_same_volume_or_is_refused_uncertified` (branch union pipe:
  the truth volume, or `Uncertified` at `(0, 2, 1.5)`, decision 3).
- `scx-boolean` `tests::apart::a_block_touching_a_torus_keeps_the_touching_pair`: the
  cause is now the intersector's (`Unresolved` holding the touch, or `Uncertified` within
  `1e-3` of it); clear by half the coincidence the pair may be proved apart (25.5).
- `scx-boolean` `tests/algebra.rs`: classifier refusals of NURBS edges skip the point; the
  contract's `SignUndecided` is judged on (decision 7).
- `scx-testkit` `recipe/boolean.rs`: tpipe's outcome is `Built` (one solid region, one
  shell, genus 0); `tests/recipe.rs` counts 15 built, 0 non-manifold, 2 `SsiPair`.
- `scx-difftest` `t_slice`: tpipe's work baseline (30,376) is in `slice_work.txt`, and its
  classification is a recorded `ScxGap`: 66 of its 1,223 certain points fail because
  `classify_point` refuses the traced NURBS edges (25.5); volume and the rest pass.
- Removed: `tests::unsupported::tpipe_walls_of_unlike_radii_meet_in_a_quartic`, which
  proved the tpipe was refused as `Unsupported(SsiPair)` naming the two walls, in both
  operand orders. It is
  removed on purpose: the pair is now built and its volume checked.

### 25.4 Measured

A throwaway timer (not committed) ran every testkit boolean recipe with operands, best of
five, release build, twice each on the same machine at main and at SM9; the faster run of
each is given.

| Recipe | main | SM9 |
|---|---|---|
| tpipe | `SsiPair`, 0.008 ms | built, 248 ms, work 30,376 |
| seam-torus-box | `SsiPair`, 0.012 ms | `SsiPair` (the intersector's cause), 0.34 ms |
| seam-vertex-torus-box | `SsiPair`, 0.014 ms | `SsiPair`, 0.28 ms |
| seam- and off-seam-cylinder-sphere, seam-torus-sphere | built (closed forms) | the same, same work, 0.97-1.01 times |
| the other 31 recipes (closed forms) | 235.4 ms in all | 237.5 ms in all; every work count the same |

The closed-form recipes do the same work, unit for unit: stage 4's new arm is reached only
by `General` pairs. Their times differ by 0.96 to 1.08 times on the small cases (under
0.4 ms, noise on a shared machine) and by 1.00 to 1.01 times on the four large ones
(plate-12 113.4 to 114.4 ms, gear-60 81.5 to 81.8 ms). A refused torus-box pair now costs
the intersector's attempt, about 0.3 ms. The tpipe's 248 ms covers the trace, its
certificates (a curve of 30,235 knots, about 15,000 cubic spans) and the chart checks of
its pcurves; it was not split further.

### 25.5 Open

1. **A certification tolerance the caller passes (SM8, SM6a).** The field path certifies a
   branch to its coincidence tolerance, the zone, while stage 4 needs half of it. The
   tpipe's forward claim (`4.99994e-6`) passes by a hair and the swapped order is refused.
   `general::intersect` taking the bound to certify to would let stage 4 ask for
   `approx()` and get it, or a refusal that says so. Done in SM9b (27.1).
2. **A touch within the resolution proved apart.** The block clear of the torus by half
   the coincidence (`5e-6`) is proved apart by the intersector and the pair is dropped,
   where the closed forms would report a touch within coincidence. The result is two
   bodies `5e-6` apart, below the resolution. Which answer the SSI owes a pair inside the
   resolution is the intersector's contract (SM4, SM6a), not stage 4's.
3. **Signing a shell beside a traced edge.** `scx-mass`'s volume enclosure answers
   `Unsupported(SignUndecided)` on some results bounded by a traced edge (a curve of many
   thousand spans): the contract, twelve times over the algebra suite, on bodies whose
   measures and points agree with the oracle and the laws, and the walls build's `pinch::nest` on the de-morgan
   torus/abut case, which maps it to `Defect(Build)` (now in `KNOWN` with BO10b's other
   build case). Typing `pinch`'s mass errors (an `Unsupported` stays one) and a sign by
   support plane for such a shell are the follow-ups; `pinch.rs` is BO12b's, left alone.
   SM9b typed the mass errors (`Unsupported(Mass)`); the sign by support plane is open.
4. **The classifier across NURBS edges.** `scx_bodyq::classify_point` still refuses a
   point whose ray meets a NURBS edge (244 points over the algebra suite, skipped). Each
   such body is still judged by its measures and its other points.
5. **The torus-box pairs** stay refused by the intersector (`Unresolved` at the
   tangency, or `Uncertified` for the branch through it): SM6b's touches and SM7's
   valleys.
   SM9b builds both: a closed form answers the tangent plane (27.1).

## 27. SM9b as built (11-29)

SM9b closes three of SM9's open items (25.5, items 1, 3 and 5). The general intersector
certifies to a bound its caller passes, so the Boolean asks for `approx()` and the swapped
tpipe builds. A mass query scx-mass does not answer stays a typed `Unsupported`. The two
torus-box recipes build: their pair is a plane tangent to the tube's outside, which a
closed form now answers with the touch point. Item 4, the classifier across NURBS edges,
is RY3b's and is left alone.

### 27.1 What exists

- **`general::intersect(a, ae, b, be, acc, res, within, budget, stop)`.** `within` is the
  bound the caller asks of each branch's certificate. The field path keeps the chords' sag
  within half of `min(within, zone)` (`Cell::bar`), where it kept it within half the zone
  before. The Boolean's stage 4 passes `res.approx()`; the SSI's own entry
  (`scx_ssi::intersect`) and the tests pass the zone, so their curves are unchanged.
  `Found::traced` still refuses a looser certificate as `Uncertified`, so the check
  stays where the edges are written.
- **`BooleanUnsupported::Mass(MassUnsupported)`** (`"mass_unsupported"`). `pinch::mass`
  maps `MassError::Unsupported(cause)` to it; a refusal or defect of a query the build asks
  of its own result is still `Defect(Build)`. The algebra suite's de-morgan torus/abut
  case now passes (its sweep counts an `Unsupported` as unsupported, not a failure) and is
  out of `KNOWN`.
- **A plane tangent to the tube's outside** (`analytic::section`, the torus arm). A plane
  at distance `d` from the centre whose normal leans `s = sin` of its angle from the axis
  touches the torus once when the core circle's reach `s big` plus the tube's `small`
  equals `|d|`. The relative form there is definite (curvature `1 / small` across the tube,
  `s / (big + small s)` along the parallel), so the touch is isolated. The arm reports the
  touch point when `reach - |d| <= kappa tol^2 / 2`, `kappa = s / (big + small s)`: cut no
  deeper than that, the loop about the touch is no wider than the tolerance, the same rule
  the general intersector's touches follow. Cut deeper, the section is a spiric oval and
  stays `General`.
- **A seam node meeting a rim at the same point closes the arc** (`Found::traced`). When
  both cylinders' seams cross the curve at one point (the crossed cylinders' `(1, 0, 1)`),
  the joined arc runs from the seam node to a rim end at the same point and stayed open;
  stage 4 then cut it at the merged point at its end and left the start loose
  (`LooseSection`). An arc with one seam or pole end and one rim end whose two ends are
  within `tol` is now closed, as two rim ends that meet are (25.1).
- **A cut at a closed B-spline's end is the cut at its start** (stage 4's sections).
  With the tighter certificate, the foot of a merged point on a closed traced loop can
  land at the curve's end (`t` within `1e-14` of it) rather than its start. `turned` then
  kept the curve as it was, and the piece across the closing point ran from the end to
  the end plus the length, past the domain. Its pcurve was refused `NeedsFit`, 3.9 mm off
  the wall (main's `crossed_cylinders::the_traced_neighbours_meet_quadrature`, seen at
  the merge). A cut within `1e-12` times the length of the end now moves to the start.

### 27.2 Decisions

1. **The bound is the caller's, the check stays in stage 4.** The intersector cannot know
   what accuracy its caller's records hold; the Boolean writes its edges with none, so it
   needs `approx()`. Tightening the field path's own target to `approx()` for every caller
   would cost the SSI's tests and corpus work they do not need. Before, the forward
   tpipe's claim was `4.99994e-6` against `approx() = 5e-6`, and the swapped order's
   claim was over it. Now the sag target is half of `approx()`.
2. **Why a closed form and not the field path for the torus-box touch.** The touch is at
   torus uv `(0.25, 0)` in one recipe and on the seam vertex in the other: on the torus's
   v-seam rim and on the block face's edge. The survey proves the touch
   (`CriticalKind::Touch`), but the edge solve on that side meets a double root and
   answers `Unresolved`, and the field refuses a square inside the zone at depth above 0.
   A fallback that kept only the survey's touches was tried and dropped: the survey's plans
   refuse at the same edge. The closed form answers exactly and costs nothing.
3. **The touch on both boundaries adds nothing in stage 4.** The touch lies on the block's
   edge and the torus's seam circle, so stage 3 already holds it as an edge-edge point. The
   recipes build `.pinched()`: the two bodies meet at one point and stay two lumps.
4. **Three algebra cases newly reached are in `KNOWN`.** With `within` = the zone, four
   cases are `Unsupported(SsiPair)` (the certificate refused), not passes. They now trace.
   One, distributivity cyl/boxB/cone, is unsupported further on (`nurbs`) once the end
   cut is fixed (27.1), and the sweep counts it as such. The other three fail downstream
   in BO10b's causes:
   - associativity-union boxC/turned/torus: `Defect(Build)`
   - associativity-intersection boxB/sphere/torus: `Defect(LooseSpan)`
   - associativity-intersection turned/cone/torus: `Defect(LooseSection)`, a new cause
     with its own `known_loosesection` test

   They are typed defects, not wrong answers. They are left for BO10b, as that row's other
   cases are.

   *Corrected 11-29 (32.6):* the count above is low. A bisect of the algebra suite's
   slowdown found `within = res.approx()` changes at least seven associativity cases alone
   from an immediate `ssi_pair` refusal to a trace, three of which pass.

### 27.3 Tests

- `recipes::the_tpipe_swapped_has_the_same_volume` (renamed from the swapped refusal
  test): the swapped tpipe must build and match the truth volume.
- `face_face::crossed_cylinders_are_traced_into_two_loops` (was
  `crossed_cylinders_have_no_closed_form_here`, which expected `SsiPair`). Every traced
  piece lies on both walls, the pieces add up to two loops' length (within `1e-4`), and
  the other sections are the thin wall's tangent rulings on the caps.
- `apart::a_block_touching_a_torus_on_its_seam_leaves_the_touch_to_the_edges` (was
  `a_block_touching_a_torus_keeps_the_touching_pair`, which expected `SsiPair` with an
  `Unresolved` or `Uncertified` cause at the touch). The pair is still kept in stage 1,
  and stage 4 answers it with nothing, at gaps 0 and `5e-6`.
- `contacts::point_contacts_are_built` now covers the two torus-box recipes; their `ssi`
  flag and branch are gone. The testkit recipe counts are now 17 built, 0 refused, and
  13 contact points.
- **Removed on purpose:**
  `unsupported::torus_box_on_a_seam_circle_and_at_the_seam_vertex_meets_in_a_spiric_section`,
  and with it the whole `tests/unsupported.rs`. It proved that both torus-box cases were
  refused as `SsiPair` naming the torus face and the block side (`[Torus, Plane]`), in
  either operand order, with an `Unresolved` cause. Both now build, and their volumes and
  touch topology are judged in `contacts` and the testkit recipes.

### 27.4 Measured

`t_slice` records `Report::work` (steps summed) for each built Boolean recipe
(`slice_work.txt`). It was re-blessed at the base and on SM9b, both after merging main
(`bd043d76`). Every line was compared:

| Recipe | base | SM9b |
|---|---|---|
| tpipe | 30,376 | 23,496 (0.77 times) |
| seam-torus-box | refused `SsiPair` | built, 30 |
| seam-vertex-torus-box | refused `SsiPair` | built, 34 |
| the other 59 recipes | | the same, unit for unit |

The two torus-box recipes, refused before, now build at a work of 30 and 34. Each bless
also moved three sphere recipes' lines into recipe order, with the values unchanged. The
tpipe does less work with the tighter sag target. That drop was measured, not
attributed: the traced curve was not split by stage. The end-cut fix (27.1) left every
count the same.

After the merge, the tests of `scx-ssi`, `scx-boolean`, `scx-testkit` and `scx-hlr` pass
(`scx-hlr` shares the field path's trace, now with a bar), the algebra sweeps included.
The 3 cases of 27.2 (decision 4) are skipped, and the de-morgan torus/abut case is swept.
`t_slice` and `t_ssi` pass.

### 27.5 Open

1. **The field path refuses a touch inside the zone at depth.** Item 3 is answered by a
   closed form. A general pair touching on a face's seam rim would still be refused
   (`Unresolved`): the survey's edge solve meets a double root at a touch on the rim.
2. **The 3 algebra cases in 27.2, decision 4**, for BO10b.
3. SM9's items 2 and 4 stand: a touch inside the resolution that is proved apart, and the
   classifier across NURBS edges (RY3b).

## 26. SM6c as built (11-28)

Branch `sm6c`. The field path (SM6a, §19) gains critical cells: a square of a net piece whose
Hessian of `g = f(S(u, v))` is proved definite is tested for a **touch**, one proved
indefinite is split to a **node cell**, and a chord whose field-side uv jumps beside a pole of
the field side is cut there. The proofs are SM6b's kind (§22): a point found by Newton, then a
box bound on `g` and its derivatives around it. API unchanged (`scx_ssi::intersect` and
`general::intersect` as before; no public type changed).

### 26.1 What exists

All in `general/field.rs` (module docs, "Critical cells").

- **Touch cells** (`Cell::critical`). With `sigma g` (`sigma = +/-1`) proved convex on the
  square (`g_ss`, `g_tt` of one sign, `det > 0`), `lambda = det / trace` a lower bound of its
  least eigenvalue, `y` the least point by Newton (8 steps, clamped to the square), `h` and
  the gradient at `y` as intervals (evaluation error included), `eps` the gradient
  intervals' spread times `sqrt 2`: `sigma g >= a0 + grad . d + lambda |d|^2 / 2` with
  `a0 = h.lo - eps`. The exact zeros (`|g| <= exact W^k`) lie in a disc; none, and the
  square is dropped or (the coincidence at `y` proved) a touch at `y`. Otherwise the disc's
  part in the square has radius `rho = |d_r| + sqrt(|d_r|^2 + 2 (t - a0) / lambda)` about
  `y`, `d_r` the centre's offset less its part pointing out through a side `y` is clamped
  to (the normal cone). The 3D reach is `rho` times the `|S_u|, |S_v|` bound.
  - Reach within half the coincidence: a touch when the coincidence at `y` is proved, else
    split (or, with a strictly signed derivative, traced as a graph).
  - Wider: when the coincidence at `y` is proved (or undecided) and `g` is not proved below
    `-exact` there (no loop deeper than the rounding), it is a **wide** touch once the reach
    is a quarter of the box's diagonal, else split. A strictly signed derivative or a depth
    proved past the coincidence sends the square on as any other.
  - `touches` unions the touch cells whose boxes lie within the coincidence of each other and
    answers each group at its deepest proved member; a group with none is answered at the
    member whose point's foot on the field side is within half the coincidence (the least
    residual), else refused. Refused too: zeros wider than the coincidence with no wide
    member, a traced arc inside a touch cell, a point outside the field side's extent.
- **Inherited Hessians** (`Square::hess`, `Cell::hessian`). A square carries its parent's
  bounds of `g_ss, g_st, g_tt` quartered (halving both sides quarters them, exactly in
  binary) and meets them with its own.
- **Node cells.** A square proved a saddle (`det.hi < 0`) and with no strictly signed
  derivative is split until its box's diagonal is within half the coincidence. The node cells
  whose boxes meet are one group (a group wider than the coincidence is refused); each outer
  crossing of the group joins the group's first cell's middle by a chord; four or more ends
  are a `NodeKind::Crossing`. Node ports are keyed so that `link` unions the same node seen
  from two pieces, and a degree-1 outer port on a piece's edge is bridged to the neighbouring
  piece's node by place (refused when more than one matches).
- **Pole cuts.** A chord whose field-side uv steps more than an eighth of a period, with a
  pole or apex of the field side (`Surface::poles`) within the chord's bound of the
  intersection, is cut at the pole (`NodeKind::Pole`), each side keeping its own `u` at the
  pole's `v`; such a step with no pole near is refused.
- **`classify` order.** Drop; the coincidence over a whole piece (coincident patch); a curve
  along the rim (refused); the critical test (drop, touch, split); a graph by a strictly
  signed derivative; a saddle (node cell or split); within the coincidence and none of
  these (refused); split. Before, any part of a piece within the coincidence was refused
  before any test (SM6b).

### 26.2 Decisions, for and against

1. **The touch disc from a convex lower bound about Newton's point, not an interval Newton
   on the gradient.**
   - For: one evaluation of `g` and its gradient at a point plus the Hessian's range per
     square; the disc gives the zeros' box directly, so a touch within the coincidence is
     answered at the first square small enough, not at the resolution.
   - Against: it needs the Hessian proved definite; a contact of higher order (flat
     Hessian) is never a touch cell and stays refused (`y23_fig1f`, `c2n_quartic_contact`).
2. **Wide touches (decision 1's limit).** `g`'s rounding (about `1e-12` to `3e-11` in its
   units on the corpus) is fixed while its signal shrinks as `|d|^2`, so an exact tangency
   is located only to about `sqrt(rounding / lambda)`: `1e-5` to `1e-4` for the touches
   here, against a coincidence of `1e-6`. A square whose least point is within the
   coincidence and not proved below it, and whose reach is a quarter of its box (so halving
   no longer narrows it), is answered as a touch at its least point.
   - For: mirrors 73 §18.5 rule 5 as the survey takes it (a contact shallower than the
     rounding is a touch); answers the SM0 sphere and torus touches, previously refused.
   - Against: the claim is the depth at the point (proved within the coincidence), not that
     no loop smaller than the rounding exists around it. A loop shallower than `g`'s
     rounding cannot be seen by any test on this `g`; the alternative is to refuse every
     exact tangency, which is what the truths contain most.
3. **The normal-cone radius.** Where `y` is clamped to a side and the disc's centre lies
   beyond it, only the part of the disc inside counts.
   - For: without it a square beside the touch reports the whole disc's radius and is split
     to the resolution (the torus-on-plane touch took 70 s and refused).
   - Against: none found; it is a tighter bound of the same inequality.
4. **Inherited Hessians.** Bounds carried from the parent, quartered, met with the square's
   own.
   - For: the square's own bounds of second differences are swamped by rounding past about
     level 30, so a definite or indefinite proof was lost at depth and the square split to the
     floor. The parent's bound is still a bound over the child (a subset), and the scaling is
     exact.
   - Against: none for soundness; it keeps squares critical deeper, which exposed decision 5.
5. **A strictly signed derivative is a graph, never a split of the critical test.**
   - For: the least point is then outside the square, so halving it cannot locate one; with
     decision 4 such squares beside a touch were split to the floor (the spheres at `0.5`).
   - Against: a touch answered on such a square (the proved-zeros branch) is kept as before;
     only the "split" outcomes are redirected.
6. **Undecided wide squares, and the foot check.** A wide square whose depth is neither
   proved within the coincidence nor past it joins its touch unproved; a group with no proved
   member is answered by the foot on the field side within half the coincidence.
   - For: next to an exact tangency the depth at a square's corner sits at the coincidence's
     rounding; and where the net's `W^k` vanishes at the least point (a collapsed corner of
     the NURBS sphere, the spheres at `0.5`) the field cannot decide it at all. The foot is
     the same check the trace's placement uses.
   - Against: the foot check is a float residual with half the coincidence's margin, not an
     interval proof. A proof by the closed form's distance with its rounding would replace it.
7. **Node cells by a proved saddle, groups within the coincidence.**
   - For: an indefinite Hessian makes the gradient one to one on the square, so at most one
     critical point and no loop; the group's box holds the node to the coincidence.
   - Against: the rounding floor of decision 2 applies to nodes too. The saddle cells near a
     node where neither derivative is signed span about `sqrt(rounding / |lambda|)`: 2.7e-6
     on Viviani's node, 1.2e-6 on the torus's figure eight (node inside a piece); both above
     the coincidence, so both refused. Cells of a quarter of the coincidence did not shrink
     the group (24 cells, 1.36e-6), so the half was kept.
8. **Cross-piece nodes by key union and bridging by place.**
   - For: a node on a piece's edge is seen from both pieces; matching by place, as crossings
     are matched, keeps one node.
   - Against: at the common corner of four pieces (the SM0 torus figure eight, a node at
     knots in both directions) the bridge is ambiguous and refuses. Treating rim crossings
     inside a node group as inner when the neighbouring piece has a node group there is the
     candidate.
9. **Pole cuts by the uv step, not by a pole test on every square.**
   - For: only chords that jump need it, and the pole list is the field side's own
     (`Surface::poles`); `c8_sphere_cyl_through_poles` passes.
   - Against: a NURBS side's poles (degenerate net rows, `c8n_sphereN_poles`) are not seen:
     the net side has no closed-form pole list.
10. **The coincidence refusal after the tests.**
    - For: a part of a piece within the coincidence is where touches and nodes live; refusing
      it first (SM6b) ruled out every critical cell.
    - Against: a tangent curve (a valley on the field path) is now split until the floor
      before it is refused, which costs time where SM6b refused at once.

### 26.3 Tests

- `the_field_path_answers_the_sm0_touches` (new): the SM0 touches (spheres tangent, torus on
  a plane) answered as one touch within the accuracy of the truth's point.
- `the_field_path_answers_the_sm0_nodes_or_refuses_at_the_node` (new): Viviani's curve, the
  torus's figure eight (node at a corner of four pieces) and the same turned so the node is
  inside a piece (new case). Each is either traced with one crossing node at the truth's node,
  or refused as `Unresolved` within `1e-5` of the node; all three are refused now
  (decisions 7, 8).
- `a_gap_within_the_coincidence_is_a_touch_and_past_it_nothing` (new): spheres `1e-7` apart
  are one touch, `1e-5` apart nothing.
- Pole cuts have no unit test of their own; the corpus case `c8_sphere_cyl_through_poles`
  covers them (refused before, passes now).
- Changed: `apart::the_tolerance_is_the_coincidence` now expects a touch at the near
  contact, not a refusal; `apart::the_sm0_truths_decide_spheres_and_parallel_cylinders`
  expects a touch within `1e-6` of the truth's point for the spheres at `2.5` and `0.5`.
- Removed on purpose: the analytic spheres pair of
  `apart::a_refusal_at_a_touch_names_the_touch`. It proved that a refused touch is named at
  the touch; that pair is now answered as a touch, so it cannot be refused. The NURBS spheres
  pair still proves it.

### 26.4 Measurements

SM10 corpus, release, main (`ad73515c`, SM9 and SM8b in) against `sm6c` merged with it, run one
after the other on the same machine:

| | pass | refused (singular, unresolved, untraced) | failed (incomplete, wrong topology, bad cert) | total |
| --- | --- | --- | --- | --- |
| main | 64 of 113 | 43 (5, 37, 1) | 6 (1, 5, 0) | 10.4 s |
| sm6c | 68 of 113 | 39 (5, 33, 1) | 6 (1, 5, 0) | 10.5 s |

No verdict is worse, and no certificate fails. The four that change, all from `ssi_unresolved`
to a pass, with times as median of three, alternating the two builds (against `8e14ae56`,
before SM8b, which touches none of them):

| case | main | sm6c | answer |
| --- | --- | --- | --- |
| `c3n_four_points` | 1.3 ms (refused) | 18.9 ms | 4 touches |
| `c3n_parab_apex` | 0.28 ms (refused) | 2.1 ms | 1 touch |
| `c7_tiny_loop_parab_1e-7` | 0.30 ms (refused) | 1.7 ms | 1 touch (the truth is a loop `1e-7` across, below the coincidence) |
| `c8_sphere_cyl_through_poles` | 102 ms (refused) | 111 ms | the 2 truth branches as 4, cut at the poles (6 nodes) |

Unchanged verdicts are within the runs' noise: `y23_t6_ex1_tangent_line` (refused
`ssi_singular`) 1,021 to 1,073 ms on main and 1,059 to 1,060 ms here, `y23_t2_ex3` 6.56 s and
6.54 s, `c9n_deg6_circle` 198 and 192 ms. An earlier full run showed `y23_t2_ex3` 2.1 s slower;
the gap did not repeat. Re-run against `7efa22a6` (SM12 in): the same verdicts, case for
case. Difftest `t_ssi`: 2 passed.

### 26.5 Open questions

- **The rounding floor at nodes.** Nodes need their saddle cells to span no more than the
  coincidence, but `g`'s rounding gives `1e-6` to `3e-6`. Recentring the implicit form at the
  candidate node (a translated frame, so `f` is evaluated small) would cut its rounding by the
  ratio of the frame's offset to the node's neighbourhood. That is the likely way to answer
  Viviani and the torus figure eight; touches would locate better too (decision 2).
- **A node at a corner of four pieces** (decision 8).
- **NURBS poles** (decision 9), from degenerate net rows.
- **Still `ssi_unresolved` on the field path:** contacts of order above 2 (flat Hessian),
  tangent curves (valleys the survey hands on), and curves along an extent's rim.

## 26b. SM6d as built (11-29)

Branch `sm6d`. The 33 `ssi_unresolved` refusals left in SM10 after SM6c are classified by
root cause. The class fixed here is the tiny loops: a loop of the exact field that is
wider than the tolerance, where the surfaces stay within the coincidence. These loops are
now traced. The field path's piece loop also gains HL4d's early drop. API unchanged: no
public type changed.

### 26b.1 The 33 refusals by root cause

Found with diagnostics on a local branch only, never committed: the field path's stall
reason and square, and the survey's Krawczyk state at its refusal (unknowns, conditioning,
contraction, and whether `k` fits in the grown box). The classes:

| class | cases | where it refuses | count |
| --- | --- | --- | --- |
| A. A curve on the rim, a seam, a pole or the domain boundary | `c5n_curve_on_edge`, `c8n_cylN_seam_line`, `c8n_sphereN_poles`, `c8n_torusN_equator_seam` (field, `AlongRim`); `c5n_cylN_quilt_seam` (survey, 4 unknowns, singular Jacobian on the border); `y23_fig1c`, `y23_fig1d`, `y23_t6_ex5`, `y23_t6_ex6` (survey, root at a domain corner) | the rim test (§19); the survey's solve at the floor | 9 |
| B. A tangent curve not refused as a valley | `c2_cones_tangent_ruling`, `c2n_sphereN_in_cyl` (field, floor); `c2n_quartic_circle` (`EdgeOn`); `c2n_parabcyl_plane` (`AlongRim`); `y23_t2_ex1`, `y23_t6_ex2`, `y23_t2_ex5` (survey, critical solve, relative determinant `1e-15` to `1e-9`) | the field path's band; the critical solve | 7 |
| C. A node or crossing not isolated | `c4n_saddle_tangent_plane`, `c4_viviani_figure8` (field, at the floor: §26.5); `y23_fig1a` (node on the domain edge), `y23_t6_ex3` (node on a dyadic piece edge), `y23_fig1e` (touching loops), all survey solves with contraction over 1 | the rounding floor at nodes; the edge-seed and critical solves | 5 |
| D. A loop within the coincidence but deeper than `g`'s rounding | `c7_tiny_loop_parab_1e-4`, `1e-5`, `1e-6` | `EdgeOn`, after the critical test gave up | 3 (**fixed**) |
| E. Coincident analytic and NURBS surfaces not recognised | `c6n_cyl_vs_nurbscyl`, `c6n_plane_vs_nurbsplane`, `c6n_sphere_vs_nurbssphere` | `AlongRim` on the whole piece; floor | 3 |
| F. An isolated tangential touch on the survey path | `y23_fig1b` (3 unknowns), `y23_fig1g` (pair at the floor) | edge-seed solve; `split` | 2 |
| G. A near-singular edge-seed solve, cause not isolated | `c9n_elevated_paraboloids`, `c4n_viviani_nurbs` | 3-unknown solve, relative determinant `3e-7` to `1e-6` | 2 |
| H. Other | `c4n_cusp` (`EdgeOn` at the cusp); `c9n_rational_deg5_sphere_arc` (the link refuses a pair of crossings `2e-7` apart) | | 2 |

For the four survey cases in class A, the reason is inferred from two things: the case
names (boundary triangle, boundary quads, four boundary curves), and a refused root at the
domain corner `(0, 0, 0)` whose width is at the floor. `y23_t6_ex6` contracts well (`1e-6`),
yet its Krawczyk image `[-1.9e-14, 1.9e-14]` is wider than its grown box
`[-2.7e-15, 1.7e-14]`. The root sits at the corner, where the box's width is the rounding.

### 26b.2 Decisions, for and against

1. **Fix class D, not class A.** Class A is the largest (9). Its field cases are a refusal
   made on purpose (§19 decision on rim curves). Answering them needs a new answer kind:
   a branch that *is* an extent's rim or seam isocurve, proved to lie within the other
   surface. Both paths would need it, and the survey would also need it on domain
   boundaries. That is a design step, not a fix. Classes B and C are §26.5's open items
   (the survey's valley handover; recentring the implicit form at nodes).
   - Class D is the largest class whose cause is a missing typed case in the existing
     proofs. The critical test proved the least point *past the exact threshold* (`below`)
     and then returned nothing. The square went on to the band and was refused as a region
     of zeros. A loop is proved there, so the right answer is to trace it.
   - Against: it fixes 3 cases, not 9. For: it is correct by proof, it costs nothing off
     these cases (the counts below), and A/B/C each need a design of their own. Class A is
     proposed as SM6e.
2. **A typed cause, `Critical::Loop`, and its inheritance.** Where the field is past the
   exact threshold at the least point of a convex square, and neither partial is signed,
   the test answers `Loop`. The square splits, and its children carry `Square::in_loop`.
   Their Hessian stays proved definite: the parent's bounds, quartered, are carried down as
   before. So `g` (or `-g`) is convex in every descendant, and its zero set is arcs of the
   one loop with no other contact.
   - A descendant whose partial is signed is a graph (traced as now).
   - A descendant past the exact threshold throughout is `Critical::Signed`: no exact zero,
     so it is dropped.
   - Any other descendant is split again.
   - The first try marked only the square holding the least point. It left the loop's
     other squares to the touch tests, which answered them as touches. The trace then
     refused, either because an arc ran through a touch cell or because a touch's zeros
     were wider than the tolerance. Inheritance is what makes the loop trace.
   - Adversarial: (a) Can `Signed` drop a zero? No: `|g| > exact W^k` over the square means
     no zero of the exact field. (b) Can `in_loop` hide a touch? Not under a convex parent:
     a convex `g` has one least point, and it is below. (c) Does it terminate? Splits stop
     at the floor, as every split does (`Unresolved` there). (d) Does it change answers
     elsewhere? No: no other case's square count changes.
   - Unchanged: the narrow branch (a loop within the tolerance stays a touch). That is
     `c7_tiny_loop_parab_1e-7`, still a pass as one touch.
3. **The early drop as a `FieldRules` method.** `FieldRules::drops(bbox, g, wk)` is the
   screen's drop: every partner apart by boxes, or `g` signed past the apart margin.
   `screen` now calls it. `trace` builds the rules before `derivative_bounds` and asks
   `drops` with the box of the piece's first square. If it drops, the piece charges one
   unit and checks the stop, as `classify` would, and skips the partials' bounds and the
   cell.
   - The first square's extent is the piece's `uv` bit for bit. `square_uv` at level 0
     takes the grid `0` and `SCALE / SCALE = 1.0` exactly. `lerp` returns its ends exactly
     at `0` and `1`, and `Extent2d::from_bounds` of an extent's own corners is that
     extent. So the box, `g` (the cell's own, cloned) and `wk` are the ones `screen` would
     see.
   - Behaviour change, accepted: a piece proved apart whose partials have no finite bound
     used to be refused (`derivative_bounds` failed first). It is now dropped, as the
     screen would drop it.
   - On SM10 the drop never fires. Pieces reach `trace` only after the survey and
     `Candidates` have failed to prove them apart, so their first square is not dropped
     either. It is a guard for callers that hand `trace` wider piece sets, at the cost of
     one `box_over` per piece.

### 26b.3 Tests

- `a_loop_within_the_coincidence_but_deeper_than_the_rounding_is_traced`: a sphere against
  a NURBS plane cutting a cap `1.6e-9` deep, giving a loop about `9.8e-5` across. It must
  trace one certified branch within the accuracy of the truth circle (`holds`). It is the
  case of `c7_tiny_loop_parab` on the SM0 sphere; it was not run against main.
- No test removed.

### 26b.4 Measurements

SM10 corpus, release. Main is `c1e45e74`; `sm6d` is that plus this change. Three runs of
each, alternating the two builds on the same machine. The machine was heavily loaded (load
average 9 to 37), so totals are noise:

| | pass | refused (singular, unresolved, untraced) | failed (incomplete, wrong topology, bad cert) | total, three runs | slowest |
| --- | --- | --- | --- | --- | --- |
| main | 68 of 113 | 39 (5, 33, 1) | 6 (1, 5, 0) | 10.9, 13.3, 7.9 s | `y23_t2_ex3` 5.5 to 6.3 s |
| sm6d | 71 of 113 | 36 (5, 30, 1) | 6 (1, 5, 0) | 31.3, 5.9, 8.3 s | `y23_t2_ex3` 3.4 to 5.3 s |

- The 31.3 s sm6d run stalled the whole machine: every case is slow in it, including the
  untouched `c2n_quartic_contact_parabola` at 13.2 s against 34 to 59 ms in the other runs.
- The sum of per-case medians is 9.7 s on main and 6.9 s on sm6d. That is load, not this
  change: the counts below are identical off the three cases.
- The coordinator's baseline was 68 of 113, 6,158 ms, slowest `y23_t2_ex3` 3,715 ms. An
  earlier quiet run here gave main 5,900 ms (slowest 3,579 ms).

No verdict is worse, and no certificate fails. The three that change, from `ssi_unresolved`
to a pass (median of three):

| case | main | sm6d | answer |
| --- | --- | --- | --- |
| `c7_tiny_loop_parab_1e-4` | 0.48 ms (refused) | 3.1 ms | 1 loop, certified |
| `c7_tiny_loop_parab_1e-5` | 0.49 ms (refused) | 3.7 ms | 1 loop, certified |
| `c7_tiny_loop_parab_1e-6` | 0.53 ms (refused) | 4.4 ms | 1 loop, certified |

`c7_tiny_loop_parab_1e-7` stays a pass as one touch (3.0 ms and 3.9 ms).

Counts, side-channel only (counters on a local copy, never committed). Squares classified,
`derivative_bounds` calls, field pieces traced, field nets built, summed over the 113 cases:

| | squares | partial bounds | pieces | fields |
| --- | --- | --- | --- | --- |
| main | 2,714 | 261 | 220 | 220 |
| sm6d | 3,435 | 261 | 220 | 220 |

All 721 extra squares are in the three cases that now pass: `c7_tiny_loop_parab_1e-4` 46 to
229, `1e-5` 46 to 293, `1e-6` 50 to 341. Every other case's counts are identical.

### 26b.5 Open questions

- **Class A (proposed SM6e).** A curve on an extent's rim or seam, or on the domain boundary,
  as a branch that is the isocurve, proved within the other surface. This is the largest
  class left (9).
- **Survey containment at a domain corner** (`y23_t6_ex6`). The Krawczyk image is wider
  than the grown box only by the rounding at `0`. Should the containment test relative to
  the domain's face hold there?

## 28. SM8b: where SM8's extra time went (11-29)

SM8 (§24.4) recorded `y23_t2_ex3` at 7.2 s before and 10.0 s after, "all of it in `certify`".
This section bisects that on main with work counts, and removes the part of it that was waste.

### 28.1 The bisect

Commits: A = main before SM8 (3f6bfacd), B = the SM8 merge, C = main at 944e365 (everything
since: SM9, FT7, MK6, BO22 and the rest). The case alone, release, `Budget::used` (units) from
a throwaway `eprintln!` in the scorer, certify's counters from throwaway statics in `certify.rs`
(neither is in the tree):

| commit | units | certify spans tried | Krawczyk tests | splits | wall (loaded box, 2 runs) |
| --- | --- | --- | --- | --- | --- |
| A | 91,284 | none | none | none | 7.2 s, 8.7 s |
| B | 109,683 | 13,502 | 13,368 | 6,631 | 9.7 s, 15.6 s |
| C | 109,683 | same | same | same | 9.1 s |

- **Nothing since SM8 added work.** B and C match in every count and row; the wall time moves
  with the machine (7.2 to 8.7 s on the same binary for A; 9 to 24 s for C on a loaded box),
  so wall time alone cannot bisect this case.
- **SM8 itself added 18,399 units (+20%) and 13,368 Krawczyk tests.** Units undercount: a span
  visit is charged 1 and costs about ten interval jets (the residual's two ends and its
  `jets::<4>` box on each surface, then the Krawczyk test's four `jets::<1>`).
- **Why so many.** The ten arcs enter `certify` with 3 to 44 vertices each (the march's span
  bound) and leave with 153 to 1,661 (5,800 in all). Only 4 to 14 splits are residual
  failures; the other 6,600 are Krawczyk tests that return `None` on arcs that hold a node:
  the surfaces cross at a small angle all along these loops, so the test only closes once a
  span is about a 40th of the march's (5 to 6 bisections), and `NODE_DEPTH` (6) concedes only
  beside a node. That is decision 5's "about a thousand failed tests per arc".
- **The survey is most of the case.** By callgrind instruction counts (whole run, release):
  `scx_ssi::intersect` is 186.7e9 instructions, of which `Survey::plans` (SM5) is 141.7e9
  (76%), `march` including `certify` 45.1e9 (24%). The scorer's own `judge` (not part of the
  timed `ms`) is another 288e9. So SM8 added about a quarter of the case's instructions, and
  the survey, unchanged since SM5, is the rest; this is why the time looks like "10 s of which
  3 s is new".

### 28.2 The fix, contained

`residual` recomputed each end vertex's terms (its surface jet and the error and tangent
defect against the vertex) at every test, though a vertex is an end of two spans at every depth
they are split to. They are a function of the vertex alone: now kept in a `BTreeMap` keyed by
the vertex's bits (`March::ends`), looked up by value (no iteration, so no order effect). Not
a counter, not a flag: the same numbers, computed once.

Counts, callgrind instructions of the same case, run on the same lane back to back:

| | before (C) | after | change |
| --- | --- | --- | --- |
| `march` (march + certify) | 45.08e9 | 31.00e9 | -31% |
| `certify::jets::<1>` | 33.99e9 | 19.96e9 | -41% |
| `March::residual` | 29.56e9 | 15.48e9 | -48% |
| `scx_ssi::intersect` | 186.74e9 | 172.67e9 | -7.5% |

Results are bit-identical: the case's row (verdict, counts, `h_out`, certificates) is the
same in both runs, and the budget units (109,683), vertices and splits are unchanged (the
cache changes no decision). Wall time, on this loaded machine, is inside the noise (9.0 to
18 s per run for either binary), so the figures above are the evidence; a quiet-lane wall
figure is not available.

### 28.3 What is left, with proposals

- **The survey (SM5/SM11)**: 141.7e9, 76% of the case, 2.8 s against the pin's 1 ms on the
  spheres (§24.5); the largest lever by far.
- **Failed Krawczyk tests**: the residual (`jets::<4>`, 10.1e9) is computed before the Krawczyk
  test, and for a span the test refuses and no concession can accept (depth below
  `NODE_DEPTH`, no node nearby) its result is thrown away on the split. A cheap necessary
  condition for the test (the conditioning of the mid Jacobian against the box width) would
  skip both for those spans. Not done here: it changes which spans are tested, so the budget
  units move; propose as SM8c with the units before and after.
- **Units**: `certify` should charge a span visit by its jets (about 10), not 1, so a budget
  bounds its time; this changes where `Exhausted` falls and needs its own row.

Tests: none added or removed; `scx-ssi`'s tests and the corpus table are unchanged.

## 29. SM12: the survey's cheap wins (11-29)

Row SM12: `Survey::plans` was 76 to 82% of `y23_t2_ex3` (141.7e9 of 172.7e9 instructions, §28.1).
This section profiles where it goes and takes the wins that change no bit of any answer.

### 29.1 Where the survey goes

Callgrind, release, `y23_t2_ex3` (collection limited to `intersect`), inclusive:

| | instructions | of `plans` |
| --- | --- | --- |
| `Survey::plans` | 141.70e9 | |
| `solve::roots` on the critical system (4 unknowns) | 72.63e9 | 51% |
| `solve::roots` on the edge systems (3 unknowns, seeds) | 68.80e9 | 49% |
| `NurbsSurface::partials_over_piece::<2>` / `::<1>` under them | 70.58e9 / 68.50e9 | 99% |
| `Ivl::mul`, inclusive (of which `Ivl::checked` 49.1e9) | 121.99e9 | 86% |

So the survey is the NURBS enclosure of the surface's partials over a box
(`scx-nurbs-surface/src/enclose.rs`, `piece_in`), asked about three times per solver box
(the box, the grown box, its middle), and the enclosure is interval multiplications: for a
bicubic rational surface, 256 products by net coordinates and weights for the homogeneous
partials at the box's middle, then the Taylor sums. The calls are not redundant between boxes
(each box is new), and the arithmetic order is the pin's (the enclosure difftest checks its
bits), so the enclosure's sums cannot be re-associated here.

### 29.2 What changed (bit-identical)

1. **A point factor takes two products, not four** (`scx-num`, `Ivl::mul`). Four in five of
   the multiplications in the homogeneous sum are by an exact net coordinate or weight, whose
   interval has `lo == hi`; its four end products are two values, each twice, so the running
   minimum and maximum, the NaN rule and the signed zeros are those of the two. The general
   product is kept as `general_product`, and a test compares the two bit for bit over every
   triple of 74 random and special ends (signed zeros, infinities, NaN, subnormals), the point
   on either side.
2. **The scratch is zeroed by size** (`scx-nurbs-surface`, `partials_over_piece`). The stack
   scratch was 512 intervals (8 KiB) zeroed on every call, 136 of which a bicubic surface in
   three dimensions uses. A 144-interval tier is taken where it holds, the 512 one above it:
   `memset` was 2.5% of the whole case.

Counts, callgrind instructions inside `intersect` (before is main at 983d9024 with the SM8b
cache; step 1 alone, then both):

| case | before | step 1 | steps 1 + 2 | change |
| --- | --- | --- | --- | --- |
| `y23_t2_ex3` | 172.70e9 | 149.72e9 | 146.70e9 | -15.1% |
| (`Survey::plans`) | 141.70e9 | | 120.51e9 | -14.9% |
| (`march`, certify) | 31.00e9 | | 26.19e9 | -15.5% |
| `y23_t2_ex6` | 5.893e9 | 5.231e9 | 4.983e9 | -15.4% |
| `y23_t6_ex3` | 0.4686e9 | 0.4125e9 | 0.3907e9 | -16.6% |
| `y23_fig1d` | 8.826e9 | 7.447e9 | 7.447e9 | -15.6% |
| `c9n_deg6_circle` | 4.064e9 | 4.025e9 | | -1.0% (step 1) |

Results are bit-identical: the whole corpus table (113 cases: verdicts, branch, node and
touch counts, claims, certificates) is the same file before and after (`cmp`), and the budget
units, spans and splits are unchanged. `c9n_deg6_circle` is dominated by something else (its
surfaces are not NURBS-enclosed in the survey); it moves 1%.

### 29.3 Not done, with the next lever

- **The homogeneous sum is the cost.** 256 products per jet where the sums are separable: a
  sum over `i` of `N_a,i(u)` times a sum over `j` of `N_b,j(v) P_ij` takes about 64 and
  gives enclosures that differ in rounding from the pin's. That makes the survey about twice
  as fast again, but it is not bit-identical: the enclosure difftest would need a looser
  comparison (the new enclosure is inside the pin's up to rounding, never outside) and
  decisions in the survey could change by a rounding. Proposed as SM12b with its before and
  after counts and the corpus table compared, not folded in here.
- **Zero-width directions.** An edge solve's jet is over a box one point wide in one
  direction, so half the Taylor terms multiply an exact zero; the interval product of a zero
  is `[-1e-300, 1e-300]` (the outward widening), so skipping them changes bits by 1e-300:
  also SM12b.
- **Three `over` calls per box** (the box, the grown box, its middle). The first is needed
  for the exclusion test only: a cheaper exclusion over the box's own corners would save one
  jet per rejected box; it changes which boxes are tested and so the units. SM12c.

Tests: one added, `a_point_factor_gives_the_general_product_bit_for_bit` (scx-num); none
removed.

## 30. SM12b as built (11-29)

Row SM12b (§29.3): sum the NURBS enclosure's tensor products one direction at a time, and drop
the Taylor terms of a direction one point wide. Not bit-identical: every enclosure still holds
the true range, and lies inside the pin's but for rounding.

### 30.1 What changed

`NurbsSurface::partials_over_piece` (`scx-nurbs-surface/src/enclose.rs`, `piece_in`):

1. **The homogeneous partials at the middle by separable sums.**
   `H^(a,b)(m) = Σ_j N_b,j (Σ_i N_a,i P_ij)`: an inner sum per row of the net (products by
   exact net entries, the point-factor path of §29.2), then one product per order of the
   other direction. For a bicubic rational surface in three dimensions that is
   `(p + 1)(q + 1)(p + q + 2)` = 128 products a lane where the pin's
   `Σ_i Σ_j (N_a,i N_b,j) P_ij` takes `(p + 1)²(q + 1)²` = 256.
2. **The Taylor form by separable sums.** `A^(a,b) = Σ_i du^(i-a)/(i-a)! R_b,i` with
   `R_b,i = Σ_j H^(i,j) dv^(j-b)/(j-b)!`, and the order-0 factor (the point 1) never
   multiplied.
3. **A direction one point wide about its own middle** (`lo == hi == m`, the edge solves'
   boxes) has `x - m = 0` exactly: its Taylor terms past order 0 are exactly zero and
   dropped, only its orders `<= N` of `H` are summed, and it is summed first. The pin's
   product gave each such term `[-1e-300, 1e-300]` from the outward widening, never a real
   value.

The order of the sums is chosen by the box alone (`u` first unless only `v` is one point
wide), never by the jet order `N`, so a lower `N` gives the same bits for the partials it has
(`over_holds_the_exact_partials` checks this). The scratch layout and its tiers are unchanged
(a bicubic surface in three dimensions still uses 136 intervals).

### 30.2 Why it encloses

The proof is the doc comment on `piece_in`. The regrouping is distributivity, exact in the
reals. Outward-rounded interval arithmetic is inclusion isotone, every basis interval holds the
exact basis derivative at the double `m`, every net entry is exact, and every power interval
holds `(x - m)^k / k!` for every `x` of the box. So each sum's interval holds the exact partial
at any `x` of the box (a polynomial piece's Taylor series is finite). In exact interval
arithmetic, multiplication is associative and subdistributive (`x (y + z) ⊆ x y + x z`), so
the factored sums lie inside the pin's expanded ones. With rounding, each form carries its own
outward roundings (`|x| 2.3e-16 + 1e-300` per operation), so neither form is a bitwise subset of
the other.

### 30.3 Tests and the loosened difftest

- **Added** `regrouped_sums_hold_the_truth_and_lie_inside_the_pin_order`
  (`enclose/tests.rs`): 60 random surfaces, 352 boxes (whole spans, parts, narrow boxes,
  points).
  - The surfaces have degrees 1 to 4, interior knots some of them doubled, half rational
    with weights in `[0.3, 3]`, and some nets shifted by `1e3`.
  - Each box is enclosed about the origin, a point and the middle, at `N = 2`.
  - Each interval holds the exact partials (testkit rationals) on a 7 x 7 grid of the box,
    on the piece's side at a span's ends.
  - Each interval lies inside the old routine's interval (kept in the test as
    `pin_order`, the expanded sums in the pin's order) widened by half that interval's
    width plus `2^-40` of its magnitude.
  - Where the width is the box's own spread (past `1e-9` of the net's size), no interval
    is wider than the pin order's.
- **The enclosure difftest is loosened on purpose** (`pin_defects.rs`, `enclose_inside`;
  `t_nurbs_surface_enclose`'s module doc). Before, a rational surface had to give the pin's
  bits. Now any surface's enclosure passes when two things hold.
  - It holds the exact testkit partials at the box's corners and middle (the lower corner
    only for a piece), on the box's own side.
  - It lies inside the pin's interval widened by half its width plus `2^-40` of its
    magnitude.

  scx refusing a box the pin encloses still fails. The check is "contains the true value,
  inside the pin up to rounding", not "equal".

  `t_nurbs_surface_enclose` has 1,592 inputs. Before: 811 exact, 263 within tolerance, 518
  pin defects. After: 141 exact, 856 within tolerance, 595 pin defects. Mismatches: 0 both
  times. Exact answers become within tolerance because the bits now differ. Every pin defect
  is judged against the exact partials.
- **Removed**: none.

Width against the old routine, over the 6,336 intervals of the random test:

| | count |
| --- | --- |
| narrower | 5,188 |
| the same | 387 |
| wider | 761 |
| geometric mean of new / old | 0.948 |
| worst new / old (all rounding) | 1.19 |
| worst new / old where the width is the box's | 1.000 |
| worst reach past the old interval | 0.101 of its width |

Every wider interval found is a point box with the partial `(0, 0)` about a point on the
surface, where `S - o` is about 0. Its width there is the two forms' rounding of order-1 terms.

Why the slack is half the width, not an eighth (adversarial): the pin interval's width is all
rounding where a sum cancels, and the new form's rounding is about the same size, so half is the
honest bound. An eighth passed today (worst reach 0.101) but would pin a margin nobody derived.
The truth check, not the slack, is what makes the test rigorous.

### 30.4 Counts

Callgrind instructions inside `intersect`, release. Before is main at 70bbf1e1 (SM12's
"after", re-measured: the same counts).

| case | before | after | change |
| --- | --- | --- | --- |
| `y23_t2_ex3` | 146.72e9 | 66.39e9 | -54.8% |
| (`Survey::plans`) | 120.53e9 | 51.65e9 | -57.2% |
| (`march`) | 26.19e9 | 14.74e9 | -43.7% |
| (`partials_over_piece::<2>` / `::<1>`) | 60.17e9 / 57.92e9 | 28.44e9 / 20.80e9 | -52.7% / -64.1% |
| (`Ivl::mul`, inclusive) | 99.01e9 | 38.21e9 | -61.4% |
| `y23_t2_ex6` | 4.983e9 | 3.016e9 | -39.5% |
| `y23_t6_ex3` | 0.3907e9 | 0.2255e9 | -42.3% |
| `y23_fig1d` | 7.447e9 | 2.936e9 | -60.6% |

`partials_over_piece::<1>`, which serves the edge solves, gains the most because of the
zero-width shortcut. `march` gains through `certify`'s jets.

### 30.5 The corpus, before and after

The 113-case table differs in two cells, and no verdict, branch, node or touch count or
certificate changes. The totals are the same: 64 pass, 43 refused, 6 failed.

| case | column | before | after |
| --- | --- | --- | --- |
| `c3n_parab_parab_apex` | `h_out`, `h_truth` | 1.7e-16 | 1.1e-16 |
| `y23_t6_ex4_tangential_point` | `h_out`, `h_truth` | 1.8e-15 | 9.9e-16 |

Both are a touch point's distance to the truth, and both get smaller. The point is solved from
a box whose enclosure moved by a rounding, so it lands closer: equally correct, and nearer the
truth.

Budget units, spans and splits (side-channel counts, not committed). Seven of 113 cases move:

| case | units | spans | splits |
| --- | --- | --- | --- |
| `c1n_parab_parab_circle` | 713 to 705 | 105 | 0 |
| `c1n_torusN_planeN_nested` | 3,816 to 3,812 | 226 | 0 |
| `c2n_quartic_contact_parabola` | 1,285 to 1,295 | 0 | 0 |
| `c5n_cylN_quilt_seam` | 345 to 285 | 0 | 0 |
| `y23_t2_ex2_tangential_curve` | 154 to 153 | 0 | 0 |
| `y23_t2_ex3_loop_two_curves` | 109,683 to 109,679 | 13,502 to 13,500 | 6,631 to 6,630 |
| `y23_t6_ex1_tangent_line` | 57,831 to 57,119 | 0 | 0 |

Each change is a solver box or apartness test decided one step earlier or later, because an
enclosure moved by rounding (mostly narrower: dropped `1e-300` noise and fewer roundings). Six
cases use fewer units. `c2n_quartic_contact_parabola` uses ten more, a bisection that went one
level deeper where a cancelling enclosure came out a rounding wider. The answers are the same
in all seven, so each is equally correct.

### 30.6 Open

- **SM12c**: three `over` calls per solver box (the box, the grown box, its middle) stand.
  The survey is still 78% of `y23_t2_ex3`, and `partials_over_piece` is 74% of the case.
- **SM8c** (`certify`'s failing Krawczyk spans) is unchanged.

## 31. SM12c as built (11-29), with SM8c

### 31.1 What changed

- **One expansion per solver box** (`scx-nurbs-surface`). `NurbsSurface::expansion::<N>(span,
  uv, about)` sums a piece's homogeneous partials `H^(a,b)(m)` at the box's middle `m` once
  and keeps them (`Expansion`, inline up to a bicubic piece in three dimensions).
  `Expansion::partials_over(uv')` then encloses the partials over any box `uv'` by the Taylor
  sums about `m` and the quotient alone. `piece_in` is now the same two steps
  (`homogeneous`, then `taylor`), so over the box the expansion was taken from the result is
  `partials_over_piece`'s bit for bit. A direction one point wide at `m` holds only the
  orders a point needs, so a box wider there is refused with the new typed cause
  `EnclosureCause::OffExpansion` (kind `Refused`) rather than enclosed wrongly.
- **The solver shares it** (`scx-surface`, `scx-ssi`). `Patch::near::<N>(u, v)` gives a
  `Near` that encloses jets (`N = 2`) or first partials (`N = 1`) from one expansion; an
  analytic patch, or a box off a one-point direction, falls back to `Patch::jet` /
  `Patch::jet1`. `System` gains `near(x)` returning a `solve::Near` (a generic associated
  type). `roots` takes the box's enclosure, the grown box's and the middle's from it: three
  homogeneous sums per tested box become one. `Crit` (`CritNear`) and `Iso` (`IsoNear`)
  implement it; Newton's and `krawczyk_region`'s own enclosures still use `System::over`.
- **SM8c, the same idea in `certify`.** The parametric Krawczyk test encloses each surface's
  first partials over the span's box and then over that box widened by the test's radius.
  `Firsts` takes the piece's expansion at the box's middle where the box lies inside one
  piece and inside the domain, and serves both from it; a widened box that leaves the piece
  (or a box one point wide) goes to `jets` as before.

### 31.2 Why it still encloses

The Taylor form about `m` is exact for a polynomial piece whatever box it is evaluated over,
and `m` need not lie in the box (`piece_in`'s proof never uses it: each power interval holds
`(x - m)^k / k!` for every `x` of the box). So the grown box and the middle, taken about the
box's middle instead of their own, are enclosures by the same argument; they differ from the
old ones by rounding. Krawczyk's point is now the box's middle, which lies in the grown box,
so the test's hypothesis holds. Over a one-point direction the expansion has only the orders
`<= N` there (the zero-width shortcut of SM12b), so another box is refused, not enclosed.
The weights are proved positive per box in `taylor`, as before.

### 31.3 Choices, with the case for and against

- **Share the expansion (chosen)** rather than derive the grown box's enclosure from the
  box's by interval growth. For: one homogeneous sum per box, exact algebra, the box's own
  enclosure unchanged in its bits. Against: the grown box's and the middle's bits move by
  rounding, so solver decisions can move by one step; a generic associated type in `System`.
  Deriving by growth (a Lipschitz bound from the next order) would need order `N + 1` and is
  wider.
- **Corner exclusion (rejected).** 73 §29 noted that an exclusion over the box's corners
  saves a jet per rejected box. Measured: 29,494 of 89,090 boxes in `y23_t2_ex3` (33%) are
  excluded by the box's enclosure. Values at the corners prove nothing about the box: a
  certified exclusion needs the enclosure, and with sharing the box's enclosure is the
  expansion the box needs anyway if it is not excluded. A corner test could only order work
  (a sign change at the corners proves a zero, never the converse), so it saves nothing here.
- **SM8c's "cheaper pre-test" (not built; sharing built instead).** A failing test is one
  whose Krawczyk image is not strictly inside the radius. The radius depends on the residual
  through `fsum`, and the image on the widened box's Jacobian; a bound on the mid Jacobian's
  conditioning against the box width can predict failure but not prove it (the floor terms
  make failure unprovable at a tiny `fsum`). A heuristic pre-test would change verdicts, a
  rigorous one costs the widened enclosure it would save. Sharing the expansion cuts every
  test's cost, passing or failing, with the answer unchanged.
- **Inline table of 64 intervals** (`clippy::large_enum_variant` allowed, with its reason).
  For: no allocation per solver box. Against: a 1 KiB move per expansion, far below a
  homogeneous sum.

### 31.4 Counts

Callgrind instructions inside `intersect`, release, on `coord-main` 3f35e6bb (before) and the
branch (SM12c alone, then with SM8c):

| case | before | SM12c | + SM8c | change |
| --- | --- | --- | --- | --- |
| `y23_t2_ex3` | 66.32e9 | 46.10e9 | 43.06e9 | -35.1% |
| (`Survey::plans`) | 51.59e9 | 31.33e9 | 31.32e9 | -39.3% |
| (`march`, certify) | 14.73e9 | 14.76e9 | 11.74e9 | -20.3% |
| `y23_t2_ex6` | 3.014e9 | 2.012e9 | 1.996e9 | -33.8% |
| `y23_t6_ex3` | 0.2254e9 | 0.1766e9 | 0.1765e9 | -21.7% |
| `y23_fig1d` | 2.933e9 | 1.810e9 | 1.810e9 | -38.3% |

Work added: none. Per tested solver box the homogeneous sums go from three to one (in
`y23_t2_ex3`, 89,090 boxes of which 59,596 reach the test: about 208,000 sums to 89,090),
and per Krawczyk span test in `certify` from two to one on each surface where the widened
box stays in its piece. The Taylor sums and quotients are unchanged in number.

### 31.5 The corpus, before and after

The 113-case table is byte-identical (verdicts, branch, node and touch counts, claims,
certificates; 68 pass, 39 refused, 6 failed on this base). Budget units and solver boxes
(side-channel counts, not committed) move in one case:

| case | units | boxes | excluded |
| --- | --- | --- | --- |
| `c2n_quartic_contact_parabola` | 1,295 to 1,285 | 1,136 to 1,126 | 503 to 498 |

A Krawczyk test on a grown box, now enclosed about the box's middle instead of its own,
came out a rounding narrower and closed one bisection earlier (back to SM12's 1,285, §30.5).
The answer is the same, so it is equally correct. `y23_t2_ex3` keeps 109,679 units.

### 31.6 Open

- `homogeneous::<1>` (the edge solves' first partials) is now the largest single term of
  `y23_t2_ex3` (12.1e9). Newton's and `krawczyk_region`'s enclosures inside a unique-root
  test, and `partials_over_piece::<0>` in the pieces' apartness, still take their own sums.
- `certify`'s residual (`jets::<4>`, 5.5e9) is over the same box as the Krawczyk test's first
  partials, at a higher order; one expansion to order 4 could serve both.

## 32. SM9c as built (11-29)

SM9c follows up what SM9b exposed (27.2, items 2 and 4; 27's open items). The three algebra
cases SM9b put in `KNOWN` leave it: two build against the truth and one is refused with a
typed cause. The field path certifies a plane's touch on a torus where the touch lies on the
box's seam rim. tpipe's work drop under SM9b is explained.

### 32.1 What exists

- **The critical test runs before the rim check** (`Cell::classify`, zeros.rs). Every answer
  of the critical test (`Touch`, `Clear`, a refinement) puts the square's zeros in a disc
  about one point, so no curve can run along its rim. Before, a square whose rim edge lay
  within the coincidence of both surfaces was refused `AlongRim` first. A touch on the rim
  was never asked about, and the field stalled at depth above 0.
- **An edge signed past the exact threshold holds no curve** (`rim_within`, field.rs). A rim
  edge counts as one a curve may run along only when it is within the coincidence and its
  field is not strictly signed past the exact bound. Beside a touch on the rim the surfaces
  come within the coincidence, but the field there keeps one sign.
- **A closed curve's lying cuts a period away** (`lying`, faceface.rs). Stage 2 reads a
  closed curve's span in the face's surface box, so the span may sit whole periods from the
  edge's interval. Each point that cuts the curve is now also taken `n` periods away,
  `|n| <= PERIODS = 2`, where that falls in the span. Each piece is mapped back into the
  edge's interval (whole periods) before `judge`, where the draft holds its pieces.
- **An oblique cut** (`oblique_cut`, `sections`, faceface.rs). A merged point lies within
  `d` of both surfaces, `d` = the reach plus the point's gap. Where the surfaces cross at
  an angle it can stand further than `d` from their curve: within `d / s`, where
  `s = sqrt((1 - |n1 . n2|) / 2)` is the sine of half the narrower angle between them. When
  the plain cut (within `d` of the curve) finds nothing, the cut is looked for within
  `OBLIQUE d = 16 d` (surfaces meeting at about 7 degrees). The normals are read at the
  curve's nearest point, from each face's foot. The cut is kept when its distance times `s`
  is at most `d`.
- **Loops that touch at a vertex are joined** (`one_loop`, build.rs). `Draft::finish`
  refuses two loops of one face through one vertex (`VertexOnTwoLoops`: the loops touch, so
  they are one loop). Before the draft is finished, each face's two loops through one
  vertex become one loop. The loop's walk runs to the vertex, round the other loop from it,
  and on. The other loop's uv images are moved by the whole periods between the two ends at
  the vertex, so the walk closes in uv: on a torus, whose parameters are in turns, the
  second loop sat a turn away. A lone vertex's loop (one collapsed use) is left alone.
- **`scx_brep::pcurve::moved_by_periods(surface, geom, m)`** (new public API). It returns a
  use's image moved by `m` whole periods in u and v, or `None` where a direction is not
  closed. `nearest_first` now uses the same private `moved`.

### 32.2 The three cases

| case | side | before (SM9b) | after |
| --- | --- | --- | --- |
| associativity-union boxC/turned/torus | `U(U(boxC, turned), torus)` | `Defect(Build)`, `VertexOnTwoLoops` | builds, judged (volume 655.1307) |
| | `U(boxC, U(turned, torus))` | `Unsupported(nurbs)` | the same |
| associativity-intersection boxB/sphere/torus | `I(I(boxB, sphere), torus)` | `Defect(LooseSpan)` | builds, judged (volume 2.93789) |
| | `I(boxB, I(sphere, torus))` | `Unsupported(ssi_pair)` | the same |
| associativity-intersection turned/cone/torus | `I(I(turned, cone), torus)` | `Defect(LooseSection)` | `Unsupported(ssi_pair)`, a later pair |
| | `I(turned, I(cone, torus))` | `Unsupported(ssi_pair)` | the same |

- **boxC/turned/torus.** The union's torus face is bounded by two loops that meet at one
  vertex. The join makes them one loop, and the body builds with the truth volume.
- **boxB/sphere/torus.** The torus's lying curve (a closed circle) had its span read one
  turn beyond the edge interval. The points that cut it fell outside that span, so a loose
  span stayed. With the shifted cuts the pieces are judged and the body builds.
- **turned/cone/torus.** The merged point stood 1.92e-5 off the plane and 2.29e-5 off the
  torus, 7.73e-5 from their curve, where the surfaces meet at 32.8 degrees. The plain cut
  (within `3.29e-5`) missed it. The oblique bound is `3.29e-5 / 0.282 = 1.17e-4`, so the
  point is a cut. The section then closes, and a later pair is refused by the general
  intersector (`ssi_pair`), the same cause as the other side.

`equiv` reports a failure before a skip, so each case left `KNOWN` once its failing side
built or was refused typed. Both turned/cone/torus sides refuse, so that case is a skip.
`known_loosesection` is removed on purpose: it proved that turned/cone/torus
associativity-intersection hit `LooseSection`, and that cause now has no case.
Running `known_loosespan` and `known_build` showed more of BO10b's cases now resolve. They
are updated:

- Four `loosespan` cases pass on this branch and leave `KNOWN` (main was not rerun to see
  which change freed each): absorption-union cyl/boxB and
  torus/flush, associativity-union boxB/cyl/torus, and distributivity torus/boxB/cyl. Their
  sweeps assert them.
- absorption-union torus/boxB gets past the loose span and fails `Defect(Build)`, so it
  moves to `build`, beside absorption-intersection torus/boxB.
- `known_loosespan` keeps the four rigid-motion boxB/torus cases (still `LooseSpan`), and
  `known_build` the two absorption torus/boxB cases. Both ignore reasons are reworded to
  match.

### 32.3 The rim touch

The test is `general::tests::field::a_touch_on_a_seam_rim_is_certified`. Planes `x = d` and
`y = d` touch the torus `(big, small)` at `d = big + small`, for `(3, 1)` and `(5, 1.5)`,
with the torus box `[0, 1]^2`. The touch is at torus uv `(0, 0)` (the box's corner, both seam
rims) or `(0.25, 0)` (the `v = 0` rim). Each case runs in both operand orders and at
resolutions `1e-9` and `1e-5`. All 16 answer no branch and one touch, within `2.2e-15` of the
truth. Before SM9c each stalled `AlongRim` at the square holding the touch. The closed-form arm SM9b added for the
torus-box recipes (27.1) still answers those recipes first.

### 32.4 tpipe's work drop under SM9b

SM9b's `general::intersect` work on tpipe fell from 30,334 to 23,454 units (the recipe from
30,376 to 23,496); stages 1-3, imprint and classify are unchanged (7, 10, 7). The drop is in
the field path's arcs. SM9b's sag target, half of `min(within, zone)`, is tighter, which
raises each arc's vertex count by about `sqrt(2)`. On the coarse squares this passes
`MAX_VERTICES = 4096` (5,506), so `arc` answers `None`. The square is split into four
children ("failed graph" splits `[20, 0, 4, 0]` against `[20, 0, 0, 0]`), and each child's
arc needs far fewer vertices. Control points fall from 30,233 to 23,337. The tighter target
is thus cheaper here by accident. A lower vertex cap, splitting coarse squares sooner, may be
a cheap win and is left open.

### 32.5 Work, before and after

`t_slice` was run with `SCX_BLESS_WORK=1` and left `slice_work.txt` unchanged: every built
recipe's work (tpipe 23,496, the torus-box seam recipes, all others) is the same as main's.
The unchanged work says no recipe takes the new branches: two loops of one face through one
vertex, a lying closed curve read a period away, or a merged point the plain cut misses. The
rim-touch reorder changes only squares the critical test answers. The `t_ssi` cases
pass unchanged.

The algebra sweeps run the new paths. Times are per test, run side by side in two rounds on
the two build machines:

| test | time |
| --- | --- |
| `absorption` | 284 s |
| `associativity_of_union` | 423 s, 451 s (with boxB/cyl/torus back in the sweep) |
| `associativity_of_intersection` | 1,476 s |
| `distributivity_of_intersection_over_union` | 1,582 s |

Both are in the 9-38 minute range main shows since SM9b and BO19, so SM9c neither speeds
them up nor slows them down measurably.

### 32.6 SM9b's `approx()`: intended, and the algebra suite's time

A bisect of the algebra suite's slowdown (from about 1.5-8 minutes per test to 9-38) puts all
of it on SM9b's `within = res.approx()` in stage 4's pairs. With the zone instead, the
sweep takes 74 s against 722 s. `approx()` admits at least seven associativity cases that
used to stop at once as `ssi_pair` (the certificate refused). Three of them now pass, and
the time goes to the judge's classification of the traced bodies.

Admitting those cases is what `approx()` is meant to do (27.2, decision 1). A curve
certified to `approx()` is as close as the Boolean writes its edges. Refusing it because it
misses the tighter zone is a refusal of a valid input, not a guard against a wrong answer.
The suite is slower because it now builds and judges bodies it used to skip: more is checked,
and nothing is checked worse. The fix is a cheaper judge, which is another builder's task,
not a return to the zone. 27.2's item 4 counted four changed cases; associativity alone
changes seven, and 27.2 now says so.

### 32.7 Open

- A lower `MAX_VERTICES` (32.4) is unmeasured.
- The survey's edge solve is unchanged, and on its own it would still meet the double root
  at a rim touch (27.2, item 2). The critical test now finds the touch before that solve is
  asked.

## 33. IV1 as built (11-29)

Row IV1: make the march's interval arithmetic cheaper with every answer unchanged. HL4g's
baseline (04, 11-29) put about 75% of the march's instructions in `Ivl::mul`, `Ivl::checked`,
`point_times`, `piece_in` and `ders_basis`, and the scratch memset. Every change here is bit for
bit: the 30 hashed march and invert results (curves, certificates, verdicts) are identical
across all six builds below, and so is every enclosure.

### 33.1 What changed (one commit each, measured in order)

1. **basis**: `BasisJet::at` and `BasisDerivs::at` check finiteness over the `p + 1` values a
   row holds, not all `FULL` slots (HL4g's open point). Only `Surface::invert` reads these much.
2. **inline**: `#[inline]` on `Ivl::checked`, `From<f64>` and the four operators, so other crates
   can inline them. Measured alone it is neutral (between -0.1% and +0.6%): `checked` inlines,
   but `widening_tiny` becomes a call of its own and `mul` stays out of line. Kept because the
   later commits were measured on top of it; dropping it is a free choice.
3. **signs**: the general product picks its two products by the factors' signs (nine cases;
   two and two more where both straddle 0) instead of four products and a running min and max.
   It applies only where all four ends are finite and ordered; anything else (an infinite or NaN
   end, a reversed interval) takes the old four-product loop. It is the same bits. Rounding
   to nearest is monotone, so for finite ordered factors the chosen products are the four
   products' minimum and maximum. A `±0` tie washes out in `checked`, where both signs round
   to `∓1e-300`. Finite factors give no NaN product. The test
   `the_sign_cases_give_the_four_products_bit_for_bit` checks all `(lo, hi)` pairs of 16
   special and 24 random values against the loop.
4. **tier**: a 96-interval stack scratch tier for `partials_over_piece` (a biquadratic surface in
   3-D needs 81) before the 144 one. callgrind counts glibc's `rep stosb` (used above 2,048
   bytes) once per byte, so the zeroing of the 144 tier (2,304 bytes) was most of the
   "memset" share. Its real cost is smaller than its count, but the smaller buffer is real
   work saved too.
5. **range**: `product`'s guard tested six conditions on every call. One range test on the
   exponent sum covers the same cases, because an infinity or NaN (`e = 0x7ff`) already puts
   the sum past 1,024. Two subnormal-input tests stay inside the range. The product is the same
   bits, checked by the existing per-binade-pair test.

### 33.2 Instructions (callgrind, millions; `tests/march.rs` cases, tolerance as given)

| case | tol | base | basis | inline | signs | tier | range | base to range |
|---|---|---|---|---|---|---|---|---|
| `tiny0.5` | 1e-6 | 317.1 | 316.4 | 317.6 | 308.4 | 292.0 | 272.5 | -14.1 % |
| `tiny0.5` | 1e-9 | 648.0 | 645.1 | 648.6 | 629.7 | 602.1 | 563.8 | -13.0 % |
| `tiny1e-3` | 1e-6 | 215.8 | 215.4 | 215.9 | 209.7 | 198.7 | 185.5 | -14.0 % |
| `tiny1e-3` | 1e-9 | 275.6 | 274.6 | 275.5 | 267.6 | 254.5 | 238.0 | -13.6 % |
| `spheres` | 1e-6 | 34067.1 | 34062.9 | 34042.2 | 32774.8 | 31701.5 | 29313.6 | -14.0 % |
| `spheres` | 1e-9 | 34647.1 | 34640.5 | 34621.1 | 33333.3 | 32246.5 | 29820.4 | -13.9 % |
| `cyl0.3` | 1e-6 | 531.8 | 530.7 | 532.5 | 521.9 | 495.1 | 466.9 | -12.2 % |
| `cyl0.3` | 1e-9 | 906.3 | 902.3 | 907.3 | 889.8 | 851.1 | 806.6 | -11.0 % |
| `cyl1.6` | 1e-6 | 504.3 | 503.4 | 505.0 | 494.7 | 468.3 | 441.1 | -12.5 % |
| `cyl1.6` | 1e-9 | 798.7 | 795.5 | 799.6 | 783.9 | 748.2 | 708.0 | -11.3 % |
| `cyl0` | 1e-6 | 1515.1 | 1513.6 | 1516.4 | 1483.9 | 1406.0 | 1323.3 | -12.7 % |
| `cyl0` | 1e-9 | 2155.9 | 2150.7 | 2158.8 | 2114.8 | 2017.8 | 1908.0 | -11.5 % |
| `Surface::invert` | | 7065.2 | 7056.1 | 7056.7 | 7056.2 | 7056.2 | 7052.1 | -0.2 % |

The basis commit is measured alone in its own column: -0.13% on `invert` and -0.1% to -0.6% on
the march. Wall time was not taken, because both build machines were loaded the whole time.

### 33.2b On current main (after SM12c), the numbers to read

§33.2 was measured on the branch's base (4458f719). The merge with main brought SM12c's shared
expansions and main's own `scratch()` tiers of 48, 144 and 512. IV1's 96 tier now sits between
48 and 144 as `MID`. Main and the merged branch hash the same: 30 march and invert results,
identical. They differ from §33.2's base, by SM12c's rounding (73 §31). Callgrind, millions,
main a74cde5c against the merged iv1:

| case | tol | main | iv1 | change |
|---|---|---|---|---|
| `tiny0.5` | 1e-6 | 255.9 | 227.3 | -11.1 % |
| `tiny0.5` | 1e-9 | 544.4 | 485.9 | -10.7 % |
| `tiny1e-3` | 1e-6 | 159.6 | 143.0 | -10.4 % |
| `tiny1e-3` | 1e-9 | 210.9 | 188.9 | -10.5 % |
| `spheres` | 1e-6 | 25021.9 | 21964.7 | -12.2 % |
| `spheres` | 1e-9 | 25529.8 | 22410.3 | -12.2 % |
| `cyl0.3` | 1e-6 | 432.2 | 390.2 | -9.7 % |
| `cyl0.3` | 1e-9 | 765.6 | 695.3 | -9.2 % |
| `cyl1.6` | 1e-6 | 399.4 | 360.0 | -9.9 % |
| `cyl1.6` | 1e-9 | 661.5 | 599.8 | -9.3 % |
| `cyl0` | 1e-6 | 1136.6 | 1030.4 | -9.3 % |
| `cyl0` | 1e-9 | 1709.9 | 1559.5 | -8.8 % |
| `Surface::invert` | | 7072.7 | 7066.0 | -0.1 % |

### 33.3 Where the spheres case goes now (tier build, 1e-9)

- `Survey::plans` is 98% of the case.
- `Patch::jet` reaches `partials_over_piece::<2>` (56%) and `::<1>` (30%); `ders_basis` is
  18% inclusive.
- Of the leaves, `Ivl::mul` itself is 36% and `point_times` 19% (79 million calls from `mul`,
  about 74 instructions each: the product's exponent tests and two widenings).
- `mul`'s callers are `piece_in::<2>` (22%), `piece_in::<1>` (13%), `ders_basis` (8%) and the
  quotient (4%).

### 33.4 Not done

- **A widening shortcut**: below `3e-301`, `|x| 2.3e-16 + 1e-300` is exactly `1e-300`, since
  the product is under half an ulp of `1e-300`. But ends near 0 sit at about `1e-300`, above
  that line, and `widening_tiny` is 0.5% of the case, so it was not built.
- **`ders_basis`'s zeroed work array**: whether every read slot is written first is not yet
  proved, so it stays zeroed.
- **Fused or reordered sums** would change bits; they belong with SM12c, not here.
- **Inlining `mul` across crates** is the next measurable step; the call boundary is now a
  visible share of `mul`'s own count.
## 34. SM6e: a curve on the rim, as the rim (11-29)

Branch `sm6e`. Class A of §26b.1: a curve of the intersection that runs along an extent's
rim, a seam, a pole or the domain boundary. §19 refused it on purpose: the grid's signs
(zero counted positive) see a curve on a cell edge only from the cell where the field is
negative inside, and on the extent's rim there is no outside cell. SM6e answers it with a
branch that *is* the rim isocurve, proved to lie within the coincidence of the other
surface, on the field path. The survey path is designed here and staged (§34.5), with the
four survey cases proved class A one by one. API unchanged: a rim branch is an ordinary
`Branch` (both pcurves `Within`, certificate as any field branch); no scx-ssi consumer
changes.

### 34.1 The design (field path)

**The rim factor.** On a square `q` with an edge `k` on the rim along which the field is
within the margin (§19's test, unchanged), orient the square so that the edge is its first
row in `d` (the distance from the edge in the square's unit square). Exactly,

```text
g(d, t) = g0(t) + d h(d, t),   h_ij = n / (i + 1) (b_{i+1, j} - b_{0, j}),
```

with `n` the degree across the edge and `b` the square's Bernstein coefficients. `h` is
computed in floating point; its error bound is `2 n err + γ(4) max |h|`. When `h` is
strictly signed past that bound, every exact zero of the field in the square has
`d |h| <= |g0| + err`, so

```text
d <= (max |g0| + err) / min |h|,
strip = that d · side · len · J    (side: the square's side in the cell; len: the cell's
                                    side in uv; J: the bound of |S_d| the cell carries),
```

all in outward interval arithmetic. The square is answered as the rim (`Class::Rim`) when
`strip <= tol / 8`. The window within which a segment's root is taken at its end is a
quarter of the tolerance, so a zero on the square's other edges (which lies within the
strip) is inside it: no arc of a neighbour is left without a partner.

**Edges crossed, not followed.** Under the rim rules (`Rules::RIM`, the field path only) an
edge along which the field is strictly monotone is passed over by the rim test: the field
has at most one zero on it, so the curve crosses the rim there and does not run along it.
HLR's `trace_zeros` keeps `RIM = false` and is unchanged.

**Runs.** The rim squares' spans are collected per piece (in grid order) and, after the
link, merged into runs per extent side: two spans join when their ends are the same bits
(as the squares' edges are). A run's vertices lie on the rim isocurve, `n = ceil(len /
sqrt(4 bar / d2))` of them, so each chord's sag is within half of `bar`; each vertex carries
the strip as its distance bound, and the run's sag is `h^2 d2 / 8 + strip`.

- **Seam.** A run on the high side of a parameter (`u = u1` or `v = v1`) whose low side has
  a run over the same range, and whose every vertex lies within `tol / 8` of the low side's
  point at the same place (`ns.point`), is the other copy of one seam curve: dropped. The
  NURBS forms of the cylinder, sphere and torus are closed but not marked periodic, so this
  is the only place the seam is seen.
- **Pole.** A run whose points all lie within `tol / 4` of its first is a degenerate edge:
  no curve. It is dropped; its squares' zeros all lie within the strip of that point.
- **Ends.** A run's end on another side of the extent is on the rim (`Open::Rim`); any
  other end is `Open::Loose`, joined to the traced chain whose rim end is at the same uv
  (the curve leaves the rim into the extent there). A loose end no chain continues is
  refused by `runs` unless it lies outside the field side's extent, as before.

The runs then go through the existing `runs` (clipped to the field side's extent) and
`branch`, so the field side's inverse, its extent and the certificate are those of any
traced chain.

### 34.2 Adversarial analysis

1. **Can a rim square hide a curve that is not the rim?** Every exact zero in it lies
   within the strip (at most `tol / 8` in space) of the edge, by the factor alone. A
   curve that crosses the rim inside the square also lies within the strip there, so
   the rim branch is within the coincidence of it; the scorer and the certificate see
   one curve within the tolerance. A curve that leaves the rim into the extent is
   outside the strip in the next square along, which is not a rim square, and is traced
   there; its end joins the run (34.1, Ends) or refuses.
2. **Can a curve near the rim but not on it be answered as the rim?** Only within the
   strip, which is at most `tol / 8`: within the coincidence, so the answer is equally
   correct (§ truth over the pin). A wall at a small angle (its offset more than the
   strip in some square) fails the strip test in that square: the square is refused as
   §19 refused it, or its neighbours trace the curve. The test
   `a_wall_at_a_small_angle_to_the_rim_is_not_answered_as_the_edge` pins this.
3. **Tangential contact along the rim** (`c5n_cylN_quilt_seam`, a G1 quilt): `h`
   vanishes along the edge, is not strictly signed, and the square is refused as before.
   SM6e answers transversal rims only; class B keeps the tangent ones.
4. **A seam run dropped wrongly.** The high side's run is dropped only when the low side
   has a run over its whole range and every vertex's point lies within `tol / 8` of the
   low side's at the same place. Both runs are within their strips of the curve, so the
   dropped one is a duplicate within the coincidence. An extent that is not closed has
   no such match and keeps both rims (two different curves).
5. **The pole.** A degenerate edge gives a run that is one point; it is dropped, never a
   zero-length branch. The meridians through the pole (on interior knot lines) are traced
   by the negative-side piece, but the squares at the pole whose `h` changes sign across
   the meridian are refused as before: `c8n_sphereN_poles` still refuses (34.7).
6. **The end window is capped** at an eighth of a segment. On a segment shorter than the
   tolerance in space, a neighbour's root within the strip may fall outside the window;
   its arc then has no partner in the rim square and the link refuses. A refusal, never
   a dropped curve.
7. **Determinism.** Spans are kept in grid order per cell and the pieces in their fixed
   order; the merge sorts by side, fixed value, start (total order on bits). The answer
   does not depend on the work order. The field path is symmetric by its own side
   choice, so a swap of operands gives the same bits.
8. **Tolerance.** None is loosened. `tol / 8` is tighter than the coincidence; the
   certificate's sag adds the strip.

### 34.3 The survey cases, one by one

§26b.1 inferred the four survey cases from their names and a refused root at the parameter
corner `(0, 0, 0)`. Each is now checked by itself, with two diagnostics on a local copy
(never committed): a comparison of the patches' boundary control rows, and the distance
from 41 points of every rim of one surface to the other surface (a grid then pattern
search for the closest point, both surfaces evaluated from the case file). A rim listed
lies within the stated distance of the other surface at every sample.

| case | rims on the other surface | how shown | what else the case holds | would a survey rim answer it? |
| --- | --- | --- | --- | --- |
| `y23_t6_ex5` | all four of each patch, each on the other's same rim | **exact**: the boundary rows are identical (to `2.2e-16`); the patches differ only in the centre control point, so `S_A - S_B = Δ · 4u(1-u)v(1-v)` vanishes on the rims and nowhere inside at equal parameters | nothing (truth: four boundary curves) | yes, by rows alone |
| `y23_t6_ex6` | the dome's `v = 0` on the trough's `v = 0`; its `u = 0`, `u = 1` on the trough's (the rows are collinear, parametrised differently); its `v = 1` inside the trough at `v ≈ 0.5` | `v = 0` exact (identical rows); the others sampled, `4.1e-14` and `8.9e-12` | the four curves meet at the corners | needs inversion for `v = 1` (inside the other surface) |
| `y23_fig1c` | the sheet's `u = 0` on the saddle's `u = 0`; the sheet's `v = 0` (degree 6) on the saddle's `v = 0` (degree 2); the sheet's `u = 1` is degenerate (one corner point) | `u = 0` exact (identical rows); `v = 0` sampled, `3.5e-14` (exact after degree elevation) | an interior crossing curve from corner to corner, which meets the rims at singular corners | needs degree elevation, and the corners where the crossing meets the rims |
| `y23_fig1d` | three shared edges (`u = 0`, `v = 0`, `v = 1`), each on both | sampled, `1.6e-9`, `1.8e-14`, `1.9e-13` | a tangent interior curve (class B) | no: it still refuses on the tangent curve |

So all four are class A as inferred: in each, the curves the truth lists as boundary
curves are rims on the other surface, and the refused root is at a corner of those rims.
Only `y23_t6_ex5` would pass with a survey rim build alone.

### 34.4 Tests

- **Changed on purpose:** `a_curve_along_the_rim_is_refused_not_dropped` is now
  `a_curve_along_the_rim_is_answered_as_the_edge`. The old test proved that a plane
  through the edge `u = 0` of a NURBS plane was refused, never dropped (§19's decision).
  That refusal is what SM6e replaces, so the test now asserts one branch from `(0, 0)` to
  `(0, 2)`, every point on the wall within the accuracy. Its second half (the plane a
  little inside is traced) is kept.
- **Changed on purpose:** `a_curve_along_a_knot_line_is_traced_once` asserted that the
  whole NURBS torus against its equator plane was refused (the outer circle on the seam
  `v = 0` / `v = 1`). It now asserts the two circles, radii 4 and 2, each once: the seam
  copy is dropped.
- **New:** `a_wall_at_a_small_angle_to_the_rim_is_not_answered_as_the_edge`: a wall through
  the corner `(0, 0)` four tolerances off the edge at the far end. The answer is a refusal
  or one branch on the wall, never the edge alone and never empty.
- No test removed.

### 34.5 The survey path: design, staged (deviation)

**Deviation, for review.** The task asked for the rim answer on both paths. This branch
builds the field path and stages the survey path as SM6f, for these reasons:

- The survey's refusal is not one test. A rim on the other surface makes every solve
  that touches it non-isolated: the pairs' apartness, the valley search, the critical
  solve, the edge seeds and the rays. Each needs the rim's strip taken out with a proof
  that the strip holds no other zero. That is four solvers and the march's join, a change
  the size of this one again.
- Per 34.3 the build would gain one case (`y23_t6_ex5`); `ex6` also needs inversion onto
  the other surface's inside, `fig1c` degree elevation and the singular corners, and
  `fig1d` still refuses on its tangent curve.

**The design, for SM6f.**

1. **Proved rims, before the survey.** For each side of each extent, either (a) *shared
   rows*: the rim's control row equals one of the other surface's rim rows, after
   reversal, degree elevation and knot insertion to a common basis, within `e <= tol / 8`;
   then by partition of unity `|C_A(t) - C_B(t)| <= e` everywhere (exact, cheap); or (b)
   *inside*: the rim's pcurve on the other surface by inversion, bounded by SM8's
   on-surface enclosure (`OnSurface::Within`).
2. **A tube with no other zero.** Along a proved rim, the normals' angle bounded away from
   0 over a tube of radius `r` (interval normals over the pieces that hold the rim) gives,
   by the implicit-function argument the Sederberg-Meyers test already uses, that the
   intersection inside the tube is the rim alone. Pairs inside the tube are dropped from
   the survey; edge seeds and rays stop at the tube's wall.
3. **Seeds at the wall.** An interior curve that reaches the rim crosses the tube's wall:
   it is seeded there, and the march joins it to the rim run at the corner or crossing
   (a node when two or more meet, as at `fig1c`'s corners).
4. **Output** as the field path: an ordinary `Branch`, pcurves `Within`. No API change.

### 34.6 Measurements

SM10 corpus, release, on one build machine. Main is `e6a83394`; `sm6e` is that plus this
change. One run each (counts are deterministic; times are not):

| | pass | refused (singular, unresolved, untraced) | failed (incomplete, wrong topology, bad cert) | total | slowest |
| --- | --- | --- | --- | --- | --- |
| main | 71 of 113 | 36 (5, 30, 1) | 6 (1, 5, 0) | 2,842 ms | `y23_t2_ex3` 1,667 ms |
| sm6e | 74 of 113 | 33 (5, 27, 1) | 6 (1, 5, 0) | 2,828 ms | `y23_t2_ex3` 1,624 ms |

No verdict is worse and no certificate fails. The three that change, from
`ssi_unresolved` to a pass:

| case | main | sm6e | answer |
| --- | --- | --- | --- |
| `c5n_curve_on_edge` | 0.12 ms (refused) | 0.34 ms | 1 branch, certified, `h_out` 0 |
| `c8n_cylN_seam_line` | 0.09 ms (refused) | 3.9 ms | 2 lines (one on the seam, kept once), certified, `h_out` 1.2e-16 |
| `c8n_torusN_equator_seam` | 0.19 ms (refused) | 11.7 ms | 2 circles (outer on the seam, kept once), certified, `h_out` 1.2e-6 (the chords' sag, within the accuracy) |

Counts, side-channel only (counters on a local copy, never committed): squares
classified, `derivative_bounds` calls, field pieces traced, rim squares, survey solves,
summed over the 113 cases:

| | squares | partial bounds | pieces | rim squares | solves |
| --- | --- | --- | --- | --- | --- |
| main | 3,435 | 261 | 220 | 0 | 3,947 |
| sm6e | 3,483 | 281 | 240 | 13 | 3,947 |

All the added work is in the three cases that now pass (they stopped at their first
square before): `c5n_curve_on_edge` 1 to 3 squares, `c8n_cylN_seam_line` 1 to 16,
`c8n_torusN_equator_seam` 1 to 32. Every other case's counts are identical, `y23_t2_ex3`
included; the strictly-monotone pass-over and the strip test cost nothing where no edge is
within the margin.

### 34.7 Open

- **The pole** (`c8n_sphereN_poles`). The squares at the pole whose quotient changes sign
  across a meridian are refused as before. Proposed: in the corner square, trace `h`'s
  zero (the meridian's continuation) as a graph and give the pole a `Pole` node.
- **Tangent rims** (`c5n_cylN_quilt_seam`): class B, with the other tangent curves.
- **A run's loose end** is joined only to a traced chain whose rim end is the same uv to
  rounding. A curve that leaves the rim mid-span ends at a root on the rim, not at the
  run's grid point, so it refuses. No corpus case has one; the join should snap within
  the strip, with the strip as the vertex bound.
- **SM6f**: the survey design of 34.5.

## 35. IV2 as built (11-29)

Row IV2, the follow-up to §33: make `Ivl::mul` and `point_times` cheaper across crates
(36% and 19% of `spheres` after IV1), and settle whether `ders_basis` needs its work array
cleared. Every change is bit for bit: the 30 hashed march and invert results are identical
across all four builds below (the same hash as main's).

### 35.1 What changed (one commit each, measured in order)

1. **ders**: `NurbsSurface::homogeneous` no longer clears `work` between the u and the v
   `ders_basis` calls. `ders_basis` writes every slot before it reads it in the same call:
   step `j` writes `ndu` row and column `j` and `left[j]`, `right[j]`; for each `r`, `a[0][0]`
   is written first; row `s1` is read only at the entries step `kk - 1` wrote; row `s2` is
   read only after it is written. This was checked by simulating the index flow for every
   degree from 0 to 63, which found no read before a write. The test
   `work_contents_never_reach_the_bases` runs degrees 0 to 12 at the span ends and middles
   with `work` holding zeros, NaN and `[-3.5, 7.25]`, and gets the same bits each time. The
   first zeroing, inside `scratch()`, stays: safe Rust needs the array initialised, and the
   rest of the scratch needs zeros anyway.
2. **cold**: `product_subnormal`, `widening_tiny` and `Ivl::four_products` are marked
   `#[cold] #[inline(never)]`. They are the rare paths: a subnormal product, a tiny widening,
   and a factor that is infinite, NaN or out of order. The hot paths that inline into their
   callers are smaller as a result.
3. **pt**: `point_times` makes one NaN test on both products and then rounds directly,
   instead of testing `p1` and then going through `checked`. It is the same: a NaN `p0` with
   a number `p1` reached `checked` as `cmin`'s first argument. `Ivl::times_point(c)` names
   `self * Ivl::from(c)` for every `c`, including NaN. It serves the net sums in `homogeneous`
   (`n.times_point(x)`), where `point_times` now partly inlines. The point-factor test also
   checks `times_point` against the four products over its whole pool, NaN included.

### 35.2 Instructions (callgrind, millions; base is main 68e6b223)

| case | tol | base | ders | cold | pt | base to pt |
|---|---|---|---|---|---|---|
| `tiny0.5` | 1e-6 | 227.3 | 227.0 | 222.6 | 215.2 | -5.3 % |
| `tiny0.5` | 1e-9 | 485.6 | 485.1 | 476.6 | 462.5 | -4.8 % |
| `tiny1e-3` | 1e-6 | 143.0 | 142.9 | 140.0 | 135.5 | -5.3 % |
| `tiny1e-3` | 1e-9 | 188.8 | 188.6 | 185.1 | 179.3 | -5.0 % |
| `spheres` | 1e-6 | 21964.5 | 21947.5 | 21482.6 | 20794.5 | -5.3 % |
| `spheres` | 1e-9 | 22409.8 | 22392.5 | 21919.6 | 21219.8 | -5.3 % |
| `cyl0.3` | 1e-6 | 390.1 | 389.6 | 382.2 | 370.3 | -5.1 % |
| `cyl0.3` | 1e-9 | 694.8 | 694.1 | 681.9 | 662.9 | -4.6 % |
| `cyl1.6` | 1e-6 | 359.9 | 359.5 | 352.6 | 341.5 | -5.1 % |
| `cyl1.6` | 1e-9 | 599.4 | 598.8 | 588.1 | 571.4 | -4.7 % |
| `cyl0` | 1e-6 | 1030.2 | 1029.0 | 1008.8 | 977.7 | -5.1 % |
| `cyl0` | 1e-9 | 1558.9 | 1557.3 | 1529.2 | 1486.2 | -4.7 % |
| `Surface::invert` | | 7052.2 | 7052.2 | 7052.2 | 7050.5 | -0.02 % |

On `spheres` at 1e-6, `point_times` drops from 3,449 to 1,363 million on its own (the rest
moves into `homogeneous`, net -1,170 million). `mul` itself drops from 7,100 to 6,869 million,
about 104 million calls at about 66 instructions each.

### 35.3 What stays: `mul` out of line

`mul` is `#[inline]`, so each calling crate gets its own copy. LLVM still declines to inline it
under the default release profile: its body (the nine sign cases, each with two `product`
range tests and two widenings) is over the inline threshold. LTO would not change this, since
the copy is already local to the caller; what is missing is the threshold, not visibility.
The call itself is a small part of the 66 instructions. Most of the cost is the arithmetic
the certificate needs: the finite test, the sign dispatch, two products with their subnormal
guard, and two outward roundings. The options that would inline it, all outside this row:

- `#[inline(always)]` on `mul`. It is denied by the workspace lints (`clippy::inline_always`
  under pedantic).
- A raised LLVM inline threshold for release, `-C llvm-args=-inline-threshold=N`
  (rustflags). That is a profile or rustflags change, which belongs to XT3.
- `codegen-units = 1` and `lto = "fat"` (XT3) only help where a function is not `#[inline]`,
  so they do not inline `mul`. They may still help the callers' code around it.

A sign-case `point_times` was not tried: it has only two products and a `cmin`/`cmax`
pair, and its NaN and ordering tests are what make it the general product's bits.

## 36. SM6f: two patches whose rims are shared, on the survey path (11-29)

`y23_t6_ex5` is a dome over an arched sheet: two biquadratic Bézier patches with the same
eight boundary control points and different centres. They meet along their four rims and
nowhere else. Before this row the survey refused it: every solve that reaches a rim is
non-isolated there, and at the four corners, where two rims meet, the surfaces are
tangent. This row answers such pairs before the survey runs, in
`crates/scx-ssi/src/general/shared.rs`, called from `general::intersect` after the closed
forms and the apartness proof and before the valleys. No API change.

### 36.1 The proof (a cone, not 34.5's tube)

The two patches are on one basis: same degrees, the same clamped knots, the same weights
(or none). Then `E(p) = S_A(p) - S_B(p) = Σ ΔP_ij R_ij(p)` with `ΔP = P^A - P^B`. Split
`E` into the rim rows' part `E_K` and the interior's `E_I`. When every rim control point
differs by at most `e`, `|E_K| <= e` by partition of unity, and each rim of `A` is within
`e` of the same rim of `B`.

A common point is `S_A(p) = S_B(q)`. By the mean value theorem along the segment from `p`
to `q`, `E(p) = S_B(q) - S_B(p) = J d`, where `d = q - p` and `J` is the mean of `S_B`'s
Jacobian along the segment. Over a pair of uv boxes `P` and `Q` (with `p` in `P` and `q`
in `Q`), the segment lies in their hull `H`. So `J`'s columns lie in the interval
enclosures of `S_B`'s partials over `H` (`partials_over::<1>`), and `ν = J_u x J_v` lies
in their interval cross product. Since `ν . J d = 0`, we get `ν . E_I(p) = -ν . E_K(p)`.

Suppose `ν . ΔP_ij` keeps one sign, with magnitude at least `m`, for every interior
control point whose basis function reaches `P`. Then `|ν . E_I(p)| >= m W(p)`, where
`W = Σ_interior R_ij`. Hence `W(p) <= e |ν| / m`. If the interval does not exclude 0,
the test fails, so `ν != 0` whenever it passes.

**Pair recursion.**

- Start from the whole domain against itself.
- A pair whose space boxes are apart (`box_over`) holds no common point and is dropped.
- A pair whose bound `e |ν| / m` is under the strip's floor `w` (below) holds no common
  point off the strip, and is done.
- Otherwise the larger box of the pair is split in four.
- Each pair tested is charged 1 to the budget, and `Stop` is checked.
- Past 16,384 tests the proof is given up (`None`), and the survey runs as before.

**The strip.**

- `W >= (w_min / w_max) f(u) g(v)`, where `f` and `g` are the sums of each direction's
  interior B-splines.
- On a clamped knot vector the first B-spline is `((k_{p+1} - u) / s_1)^p` on the first
  span and zero past it, and the last is its mirror.
- Off a strip of width `ρ = x · max(s_1, s_last)` (rounded up) at each end, `f` is at
  least `1 - (1 - x)^p` with more than one span (the two supports do not overlap), and
  `1 - (1 - x)^p - x^p` on a single span.
- In space the strip is `δ = ρ · max |S_u|` (or `|S_v|`, over the domain). `x` is
  searched from `2^-2` down to `2^-40`, and the first (widest) strip with
  `δ <= tol / 4` is taken. Its floor `w = (w_min / w_max) f_lo g_lo` is the target the
  pair recursion must get under. The strip is fixed before the pairs, not derived from
  the largest pair bound. The first build did it that way round: the coarse pairs'
  bounds (`|ν| / m` near 210) set `w` and gave `δ = 4.8e-7` against `tol / 4 = 2.5e-7`,
  so `ex5` still refused. Fixing the strip first makes the recursion refine only where
  its bound is too coarse: 53 pairs against 45.
- Then every common point lies within `δ` of a rim of `A`.
- Required: `e <= tol / 8`.

**Output.** The four rim isocurves of `A` (`iso`), as `Ends::Open` with `Rim::Both` at
both ends (they end at the corners) and `Contact::Transversal`. A rim whose control row is
one point is left out. The pcurve is the rim line, the same on both surfaces, on the
iso's knots with Greville points. Orientation is along `n_a x n_b` at the rim's middle,
in the caller's order. Certificates:

- `on_surface` is `round` on `A` and `e + round` on `B`, swapped with the operands, where
  `round = γ(64) (reach + slope · span)`.
- `to_intersection = δ + e + round`.

### 36.2 Why not 34.5's tube

34.5 bounded the normals' angle away from 0 over a tube around each proved rim. At
`ex5`'s corners two rims meet, `E` vanishes to second order (`ΔP_11 B_1(u) B_1(v)`), and
the normals agree. No tube around a corner has its angle bounded away from 0, so the tube
proof cannot close there. The cone test needs no angle. It asks only that the interior
control-point differences stay on one side of `S_B`'s tangent plane: for `ex5`, the angle
between `B`'s normal and `ΔP_11` stays in `[97.7°, 179.7°]` over the whole domain.

### 36.3 Adversarial analysis

- **The strip is wider than `e` at the corners, and must be.** `ex5`'s rims are not bit
  for bit equal: one corner differs by `2.2e-16` in `z`. Where two tangent surfaces meet
  at a corner, a rim offset of `e` can move the intersection by about `sqrt(e)`, not
  `e`. The bound has the same shape: `W` is near `4 u v` at a corner, so `W < w` allows
  `u = v` near `sqrt(w) / 2`. That is why `δ` (`2.4e-7` here) is far above `e`. It is
  not loose by a constant to be tuned away. Equal coordinates are differenced as exactly
  0, not as an interval `ulp` wide, so bit-equal rims give `e = 0` and `W = 0` exactly.

- **The claim is one-sided.** Every common point is within `δ` of the rims, and every rim
  point is a common point to within `e`. So the answer has no missed and no extra
  branch. `Certificate`'s doc speaks of "a unique true intersection point" by Krawczyk.
  Uniqueness across the curve is not shown here, and at the corners (tangent contact) it
  is false at any scale. The bound is a Hausdorff bound on the set, which is what the
  scorer checks. *Recorded as a deviation*; a `Method` other than `Krawczyk` for this
  certificate is a follow-up if review wants the record to say so.
- **Contact at the corners is tangent, not transversal.** Along each rim's interior,
  `∂E/∂n` is `ΔP_11` times a nonzero factor, so the rim is transversal there. The corners
  are tangent points shared by two branches. We answer `Transversal` with `Rim::Both`
  ends, not `Tangent` nodes, because the corner lies on the extent's corner, where a
  `Rim` end already says where the branch stops. Against: a consumer that splits faces at
  tangent points will not see these.
- **The strip `ρ` was first written on the shorter end span.** Then `ρ / s_1 < x` on a
  knot vector with unequal end spans, and the bound on `f` would be too large. Fixed
  before any test ran: `ρ` is `x` times the longer end span. No corpus case has unequal
  end spans; the fix is by proof.
- **Interior curves.** Two patches on one basis that also cross in the interior make
  `ν . ΔP` change sign near the crossing, so the test fails, the proof is given up, and
  the survey refuses as before. Nothing is answered wrongly.
- **Cost on other pairs.** `Shared::of` compares the two bases (degrees, knots,
  weights) and gives up at the first difference, before any interval work. The counts
  below show no added pair test outside `ex5`.
- **Determinism.** The recursion is depth-first in a fixed order, and every bound is a
  max over a fixed set. The answer does not depend on the budget once the budget is
  enough.

### 36.4 Restrictions (deviations from 34.5, for review)

- Same basis only: no reversal, degree elevation or knot insertion to a common basis.
  `ex5` needs none.
- All four rims shared, and both extents equal to the domain.
- No interior curves: a curve that reaches a rim fails the test, and the survey runs as
  before (no seeds at a wall).
- `ex6`'s inversion onto the other surface's inside is not taken: not cheap. It needs
  34.5 (1b) and a pcurve on `B` that is not `A`'s.

### 36.5 Tests

`general/tests/shared.rs`:

- An arched sheet and a dome on it (centre moved by `(0.1, 0.2, -0.8)`) give four open
  `Rim::Both` branches on the net's rims, each within the zone, with the same set in
  either operand order.
- The centre slid along the sheet's tangent plane, `(0.3, 0, 0)`: the cone test cannot
  keep one sign, so `None`.
- A corner moved by `tol / 4`: rims not shared, so `None` before any pair is tested
  (budget used 0).

### 36.6 Measurements

SM10 corpus, release, on one build machine. `b2e690f8` is main (SM6e merged); `sm6f` is
that plus this change. Timings are from one run each; counts are deterministic.

| | pass | refused (singular, unresolved, untraced) | failed (incomplete, wrong topology, bad cert) | total | slowest |
| --- | --- | --- | --- | --- | --- |
| main | 74 of 113 | 33 (5, 27, 1) | 6 (1, 5, 0) | 3,198 ms | `y23_t2_ex3` 1,732 ms |
| sm6f | 75 of 113 | 32 (5, 26, 1) | 6 (1, 5, 0) | 3,386 ms | `y23_t2_ex3` 1,861 ms |

The one change is `y23_t6_ex5`: refused (13.2 ms) on main, a pass (0.41 ms) on `sm6f`,
with 4 branches, certified, `h_out` 4.7e-16. No other verdict moves. The difference in
totals is noise: `y23_t2_ex3`'s work is identical, as the counts below show.

Counts, side-channel only (counters on a local copy, never committed), summed over the
113 cases: squares classified, `derivative_bounds` calls, field pieces, shared pair
tests, shared proofs started (two patches on one basis), and survey solves.

| | squares | partial bounds | pieces | pair tests | proofs started | solves |
| --- | --- | --- | --- | --- | --- | --- |
| main | 3,483 | 281 | 240 | 0 | 0 | 3,947 |
| sm6f | 3,483 | 281 | 240 | 53 | 14 | 3,945 |

All 53 pair tests are `ex5`'s; its 2 survey solves are gone. Thirteen other cases have
two patches on one basis (the `c1n`/`c2n`/`c3n` parabola pairs, `fig1a`, `fig1e`, the
six `t2` cases, and `t6_ex4` and `ex6`). Each is stopped by the rim test
(`e > tol / 8`), after one pass over the control points and before any interval work.
Every other count is identical case by case.

### 36.7 Open

- `ex6`: rims of each patch inside the other (34.5 (1b)), with a pcurve on `B` by
  inversion.
- Common bases by reversal, elevation and knot insertion; partly shared rims, with seeds
  at the strip's wall for interior curves that reach a rim (34.5 (3)).
- A certificate method for set bounds that are not Krawczyk (36.3).

## 37. SS-align as built (11-30)

The 04 11-30 ruling (SS4 thin lens): a closed loop whose lens is no deeper than
`coincident(res, acc_a, acc_b)` is a touch, in every method. The closed forms already type
by depth (`big - |d| <= tol` inline in `section.rs` `sphere`, `coaxial.rs` `circles` and
`touch.rs`); this section brings the two general methods to the same rule. §20 decision 5
(the width test) is replaced.

### 37.1 Field path: a proof of depth (`general/lens.rs`)

After the chains are linked, every closed chain is offered to `lens::shallow`. Let `B` be
the box of its vertices in the net side's uv and `G` the box grown by half its longer side
and clipped to the extent. The proof needs, in order:

1. no other chain's box, no `Near` cell and no coincident region meets `G`, so the loop is
   the field's only zero in `G` (by the trace's completeness, §4.6);
2. the pieces meeting `G` cover it; each is rebuilt (`Net::of`, the field, its weight
   power and `bounds().coincident`, the trace's own `c`) and must have `c > 0`;
3. the sign `s` outside the loop, proved at `G`'s four corners;
4. `s g + c W^k > 0` proved over every square meeting `G`, by exact Bernstein quarters,
   down to `G / 2^6` and at most 4096 squares.

Inside the loop `s g < 0`, so (4) gives `|g| < c W^k` there: every point of the lens is
within the coincidence of the field surface. The touch point is the lens's deepest point
(eight Newton steps on `grad g` from the best square centre, kept inside `G` and the piece,
taken only while `s g` falls), placed by the trace's own `place`, and kept only when it is
inside and its residual is within `tol`. Any failed step leaves the loop traced as before.

A deep loop fails at once: `s g + c W^k` proved negative at the vertices' centroid, or at
the middle of an unsettled square in `G`, ends the proof. Deeper loops therefore see one
net rebuild and one point evaluation and are otherwise unchanged.

Soundness and assumptions. The proof is sound given the trace's completeness (every zero
over the extent is claimed, topology up to the coincidence); it adds no assumption of its
own. It errs only towards the trace: `c` is `m (tol - shift - delta)`, so a loop within the
shifts and the net's distance of `tol` stays traced, and so does any loop whose `G` meets
another chain, a critical cell or a coincidence, or whose proof needs more than six
halvings (a lens grazing the bound). Those are reported as loops, which the old width test
also did; the Boolean collapses such a loop by its zone.

### 37.2 Survey path: the bound by the pair (`general/loops.rs`)

`classify` drops `wide()`: every contact with a definite form is a `CriticalKind::Touch`.
The bound: both pieces of a pair are graphs across `k`, so the offset along `k` between them
is `height / |k|`; its extreme inside a loop of the pair is at a point of collinear normals,
the pair has only the one it classified, and there the points differ along `k` alone, so
the extreme offset is the gap, within `tol`. No point of the lens is farther from the other
surface than its offset. A touch a loop would surround (a maximum proved above 0, a minimum
proved below) is marked `Critical::lens`.

Residual case: the bound holds only while the loop stays in its pair. A loop that leaves it
(a cap centred on piece split lines) is still traced from the edges' seeds. `intersect`
then drops any `lens` touch that a closed traced branch surrounds (even-odd test on its
pcurve's control polygon) and answers the loop: the pair's proof does not bound that
loop's depth, so it keeps the old (traced) answer rather than claim a touch. Bounding such
a loop would need the field path's proof on the survey's pieces; it is left open (37.7).

### 37.3 Why the closed forms' code is not shared

The closed forms read the depth off an exact radius and distance (`big - |d|`); the field
path proves a bound over Bernstein squares and the survey reads it off a classified root.
The three share the rule and the bound `coincident(res, acc_a, acc_b)`, not an operation:
a shared function would take a depth none of the general paths has in closed form. Each
cites the 04 row instead.

### 37.4 Tests

- Un-ignored: `closed_forms_and_the_general_path_type_a_thin_cap_alike` (local.rs).
- New truth tests, at `tol` 1e-6 and depths `k zone` with `k` in 0.5, 0.9 (touch) and 1.2, 2
  (loop): `the_field_path_types_a_sphere_cap_by_its_depth` (sphere R 3 on a NURBS plane),
  `the_field_path_types_a_lens_of_two_spheres_by_its_depth` (R 2 and 1, a NURBS sphere),
  `the_survey_types_a_nurbs_cap_by_its_depth` (a tilted NURBS sphere on a NURBS plane, off
  the split lines), and `the_survey_keeps_a_thin_loop_that_leaves_its_pair_traced` (the
  residual case: depth 0.5 `tol`, cap on the split lines, one branch and no touch).
- Changed on purpose by the ruling: `a_loop_within_the_coincidence_but_deeper_than_the_rounding_is_traced`
  (field tests) proved that a loop 1.6e-9 deep but wider than the accuracy was traced, not
  refused or answered as a touch. It is now
  `a_loop_within_the_coincidence_is_a_touch_and_one_past_it_is_traced`: the 1.6e-9 loop is
  one touch within `tol` of its deepest point, and a loop two zones deep is one branch.

### 37.5 Measurements

Counts, side-channel only (counters on a local copy, never committed), over the
ssi-corpus (113 cases, release): closed chains offered to the proof, touches proved, piece
nets rebuilt, and squares classified. Before the change none of this work existed.

| | loops offered | touches | nets rebuilt | squares |
| --- | --- | --- | --- | --- |
| main | 0 | 0 | 0 | 0 |
| ss-align | 7 | 3 | 123 | 15 |

The three touches are `c7_tiny_loop_parab_1e-4`, `1e-5` and `1e-6` (five squares each). Two
deep loops leave at the centroid with no square, one after 24 net rebuilds and one after
94: every piece meeting `G` is rebuilt before the first value is read (37.7). In the
scx-ssi tests the shallow loops take four to five squares. The survey side removes work:
a thin loop in its pair is now a touch with no ray and no march; the guard adds one
point-in-polygon test per lens touch per closed branch. Corpus time: 2,838 ms before,
2,758 ms after (noise; not deterministic).

Corpus verdicts: pass 75 to 73, failed 6 to 8. The only moves are
`c7_tiny_loop_parab_1e-4`, `1e-5` and `1e-6`, now one touch (0/0/1) where they were one
loop; `1e-4` and `1e-5` are scored incomplete and wrong topology against the stored truth
(one loop), `1e-6` still passes. The `c7_tiny_loop_sphere_*` cases (closed forms) already
answered these depths as touches with the same scores, so the two methods now agree, as
the ruling asks. The stored truth predates the ruling; it is the truth that should be
re-stated for these cases (truth over pin: depth `r^2 / 2R` is within the coincidence).

Difftest `t_ssi`: 2 passed, 0 failed. scx-boolean (filtered: nurbs, intersect,
interference, horn, imprint, crossed cylinders, corner ball, sliver, split faces, section,
faceface): 82 passed.

### 37.6 Adversarial analysis

For: one rule in every method, the closed forms' and the general path's answers agree on
the same geometry (the acceptance test and the corpus `c7` pairs); the field proof reads the
trace's own coefficients and bound, adds no assumption beyond the trace's completeness and
errs only towards a trace; deep loops pay one net per nearby piece and one point value.
Against: a lens loop that leaves its survey pair stays a loop, so the survey is not yet
single-rule there; loops within shift plus net distance of `tol` stay loops; the touch is up
to `sqrt(2 R tol)` from the exact circle (the ruling's accepted cost); the deep exit
rebuilds every piece in `G` before its first value (94 nets in one corpus case). Weighed:
every failure mode leaves the old answer, never a wrong touch.

### 37.7 Open

- A lens loop that leaves its survey pair stays traced (37.2); the field proof run on the
  survey pieces would type it.
- Loops within shift plus net distance of `tol`, or whose `G` meets another zero, stay
  traced (37.1).
- The deep exit should read the centroid's piece first and rebuild the rest only when it
  passes (37.5).
- The corpus truth for `c7_tiny_loop_parab_1e-4` and `1e-5` (and the sphere pair) should
  be re-stated as a touch under the ruling.
- Option B of the ruling (the exact circle and its proved depth in the answer) is deferred
  until a consumer outside the Boolean needs it.

## 38. SM6b as built (11-30)

Second part of row SM6b. §22 (11-28) taught the survey to find an order-2 valley and refuse
it as `Untraced`. This part answers tangent contacts on the field path (one side implicit,
§14): a tangent curve as a branch with `Contact::Tangent`, and a touch at a pole of the net
side as a `Touch`. Nodes, the survey path (B-spline against B-spline) and the poles of a
survey stay refused (§38.6).

### 38.1 What exists

- `general/valley.rs` (new, private). `valley::piece` takes a piece whose trace stalled and
  cuts it into dyadic squares, each of which is:
  - a **valley square**, where one second partial of `sigma g` (`g_dd`, after orienting the
    square) is proved at least `lambda > 0`, and `h = sigma g_d` is negative along `d = 0`
    and positive along `d = 1` over a span `[u_a, u_b]`. Along each of those edges `h` is
    either strictly of that sign or strictly monotone with one root (from its Bernstein
    coefficients); the root cuts the span. Each column of `sigma g` in the span is then
    strictly convex with its least point inside the square, so the floor `h = 0` is one
    graph `d = t*(u)`, entering and leaving through any two edges;
  - a square with no exact zero (`sigma g` signed past `exact W^k`), dropped;
  - a **shoulder** (below);
  - anything else is split, down to depth 14. A piece with a square at that depth, or with a
    vertex deeper than the coincidence under a floor (a crossing, not a tangency), is
    refused as before.
- The floor is answered when it is proved within the coincidence along its whole length:
  - vertices are placed on it by 64 bisection steps on `h`;
  - each chord is bounded by `|phi| <= max(|g_i|, |g_i+1|) + |phi''| du^2 / 8`, with
    `|phi''| <= |g_uu| + 2 |g_ud| |l'| + |g_dd| l'^2`;
  - below the floor, the column minimum `m(u) >= g_i - h_i^2 / (2 lambda)` at each vertex,
    and `|m''| <= |g_uu| + g_ud^2 / lambda` between vertices, so `m >= -coincident W^k`.
    No pair of crossings deeper than the coincidence hides under the floor.
  - Chords are also limited by the sag bar (half the tolerance) and at most 256 per square.
- **A floor on an edge.** Where the tangency runs along a knot line of the net side, the
  floor lies on the edge two pieces share. `h` is zero within its rounding along the whole
  edge, and neither square sees a sign change. The square below the edge owns it: a square
  answers a floor along its upper edge `d = 1` (its lower edge strict). A square whose lower
  edge holds the floor is a shoulder. It is dropped once its least value, within
  `err^2 / (2 lambda)` of that edge's, is proved above `-coincident W^k`, and split
  otherwise. The exception is the net side's rim, where no square lies below: that square
  answers the floor on its lower edge (`Margins::rim`). That exception does not apply when the
  rim is *glued* to the opposite rim, which is the seam of a closed side. The test is three
  evaluations along the square's edge: the two rims are within `tol` of each other there.
  The square across the seam then answers the floor along its upper edge, by the ordinary
  rule.
- **Joining.** Neighbouring floors meet on a common edge, each end at its own root. They are
  joined when one end lies within the other's slack, the stretch of the edge where the
  convex column is proved within the coincidence:
  `sigma g(d) <= g_e + |h_e| delta + G delta^2 / 2`. `valley::chains` links them into
  chains. An end that joins nothing on an interior edge refuses the intersection at that
  point (`Unresolved`).
- `general/field.rs`, `trace`:
  - a piece whose `trace_cell` stalls goes to `valley::piece`. Floors are kept, and `None`
    leaves the stall's refusal;
  - a piece whose only answer is touches is remembered. If `touches` then fails to make
    them isolated contacts, those pieces are offered to `valley::piece` and their touches
    are dropped. Otherwise the refusal stands;
  - tangent chains go through the same `runs` and `branch` as transversal ones, with
    `Contact::Tangent` (a new `contact` argument to `branch`);
  - a chain whose image in space has no length (a floor along a pole's row, where the
    whole row maps to one point) becomes a `Touch` there, deduplicated within `tol`;
  - `branch` keeps a vertex only where it increases the running arc length
    (`len + d > len`), so the knot vector strictly increases. Before, a chord shorter than
    the rounding of the running length made a repeated knot. A 194k-vertex circle at
    `tol = 1e-9` hit it (`KnotVector` multiplicity).
- `zeros.rs`, `field.rs`: helpers made `pub(super)` for `valley.rs` (`column`, `eval1`,
  `transpose`, `signed_past`, `Bounds::exact`). No public API change. The answer types
  (`Contact::Tangent`, `Touch`) already existed.

### 38.2 Sources

- Patrikalakis and Maekawa, *Shape Interrogation for Computer Aided Design and
  Manufacturing* (2002), ch. 5 (surface intersections, tangential intersections and
  singular points) and ch. 6 (distance functions). The tangential curve as the minimum set
  of a nonnegative distance function is the idea used here, in the squared/implicit form
  `g = f(S)`.
- Ye and Maekawa, "Differential geometry of intersection curves of two surfaces", CAGD 16
  (1999). Tangential intersection curves and their order of contact. This is why an
  order-2 contact has `g_dd > 0` across it (and why order 4, `g_dd = 0`, is left to §22's
  flat-valley refusal).
- Markot and Magedson, "Solutions of tangential surface and curve intersections", CAD 21
  (1989). Tangential curves found as the critical set of an auxiliary function rather than
  by marching `n_A x n_B`, which vanishes there.
- Bajaj, Hoffmann, Lynch and Hopcroft, "Tracing surface intersections", CAGD 5 (1988).
  Singular points of the intersection, and why a march through a node needs its own
  analysis (the reason nodes stay Open, §38.6).
- Farouki, "The characterization of parametric surface sections", CVGIP 33 (1986), and
  Grandine and Klein, "A new approach to the surface intersection problem", CAGD 14
  (1997). The algebraic and topological framing of `g = f(S(s,t))` on a B-spline net.
- The pin, as a record. Its general intersector is SMLib behind FFI (`smlib/src/ssi.rs`):
  it types curves `Tangent` or `NearTangent` and gives no bound on a tangent curve's depth.
  Its lessons, that tangency is typed and that a near-tangent band is real, are kept. Its
  method, marching within a tolerance, is not, because nothing proves that no crossing
  pair hides inside the band.

### 38.3 Decisions, for and against

1. **A tangent curve is the floor of a convex column, proved square by square, not a
   march.**
   - For: the field path already has exact Bernstein forms of `g` per piece. Convexity
     (`g_dd >= lambda`) plus a sign change of `g_d` across the square make the floor a
     graph with a certified depth bound, using only coefficient tests that are deterministic
     and independent of the budget. A march needs `n_A x n_B`, which is zero on the curve
     (§21 decision 3).
   - Against: squares are split until `g_dd` and the edge signs settle. This costs pieces
     near the curve, and at tight tolerances the sag-limited chords are very short
     (§38.5).
   - Adversarial: could a floor be answered where the surfaces actually cross twice, close
     together? Only if the column minimum is below `-coincident W^k` somewhere. The `m(u)`
     bound (vertex value minus `h^2 / 2 lambda`, plus `|m''|` between) is a lower bound on
     the true minimum, so a deeper pair is a vertex past `-cW` or an unsettled chord, and
     either refuses. Could a near miss with no exact zero be answered as tangent? A piece
     with no floor and no shoulder returns `None` and its refusal stands. This was found by
     a test: a 9e-13 gap first came back empty, now refused (`apart.rs`).
2. **A floor on a shared edge belongs to the square below.**
   - For: exactly one square answers it, so it is never doubled or lost, and it is
     deterministic. The shoulder's drop is a proof (its least value is above `-cW`), not a
     guess.
   - Against: a shoulder that cannot be proved splits to the depth limit and refuses. The
     rim exception is one more rule.
   - Adversarial: the cylinder and torus cases put the tangency exactly on a quarter-arc
     knot line of the B-spline (`net` and `swapped` forms), and both pass with one branch
     or a full circle.
   - Adversarial, and a bug found by it: on a closed side the net's two rims are one curve
     in space. The corpus case `c2_cones_tangent_ruling` (two cones on a common apex,
     tangent along a ruling on the B-spline's seam) first came back with the line twice
     (`WRONG TOPOLOGY`, 2 branches for 1): the lower rim's exception and the upper rim's
     ordinary rule both answered it. The rim exception now skips a glued rim. The
     cylinder test gained a seam case (`x` along `-z`), and the corpus case passes.
3. **A floor of zero length in space is a touch.**
   - For: at a sphere's pole the whole parameter row maps to one point, so the "curve" is a
     point contact, and `Touch` is the true answer.
   - Against: a floor that is genuinely tiny but not degenerate (shorter than the running
     length's rounding) would also become a touch. That is within the resolution, the same
     as the closed forms' thin-lens rule (§37).
4. **No new difftest entry.** The pin's comparable function is SMLib's general SSI. No
   difftest compares scx's general intersector with it; the corpus (SM10) is that
   comparison and is scored against truth. A tangent curve's fingerprint against an
   uncertified march would compare with the pin, not truth. The truth tests below take its
   place. `t_ssi` (closed forms) is run unchanged.

### 38.4 Tests

`tests/tangent.rs` (new). Each case is asked in three forms: the closed form as the
implicit against the other's B-spline (`field`), the B-spline as the implicit side's
partner the other way (`net`), and swapped. Each form is asked twice, and the `Debug` of
both answers must be identical. Tolerance 1e-6, resolution 1e-9.
- `sphere_touches_a_plane_at_a_point`: r = 2 on z = 2. One touch within 1e-3 of the pole,
  no branches.
- `cylinder_is_tangent_to_a_plane_along_a_line`: r = 1 about x on z = -1, asked twice:
  with the line on a quarter-arc knot line, and with the line on the seam. Each gives one
  `Tangent` branch, every vertex within its claim of the line, claim at most 2 tol, x span
  exactly [-0.7, 1.3] (1e-9), and open ends.
- `torus_is_tangent_to_a_plane_along_a_circle`: R 3, r 1 on z = 1. Every vertex within its
  claim of the circle, total length 6 pi within 1e-4.
- `nodes_are_refused_where_they_lie`: two equal cylinders (two ellipses through two nodes)
  and the torus's bitangent plane (Villarceau circles). Each is refused `Unresolved` within
  1e-3 of a node, deterministically. This pins the Open item, so a later change that
  answers nodes must change this test on purpose.

Changed tests in `general/tests/apart.rs`. Each now expects a stronger answer, on purpose:
- `touching_and_crossing_pairs_are_never_dropped`. It proved that a touching or crossing
  pair is never answered empty. Its box containment check gains a slack of
  `8 EPSILON max_length`, because a tangent answer's points are net evaluations (the NURBS
  sphere's pole evaluates at z = 3 + 1.3e-15). The claim it proves is unchanged.
- `a_refusal_at_a_touch_names_the_touch`. It proved that a refusal at a touch names the
  touch. The first case (analytic sphere against a plane at the pole) is now answered: one
  touch within 1e-6 of (0, 0, 3) and no branches. The second case (two NURBS spheres, the
  survey path) is still refused and still checked.
- `the_sm0_truths...` parallel cylinders at e = 1.5 and 0.5. They proved these were
  refused near the line of contact. They now expect `Tangent` branches within claim of the
  line (1, 0, z), spanning z from -4 to 4.
- `the_answer_is_deterministic_and_independent_of_the_budget` is unchanged. Its tangent
  cases are now answered at tol 1e-9 instead of refused, which costs more time (§38.5).

### 38.5 Measurements

Work units (`Budget::used`, summed per `scx_ssi::intersect` call; scratch side-channel
instrumentation, not committed), release, base `b5728186` against this branch.

| Set | base | SM6b | Note |
|---|---:|---:|---|
| Corpus, 77 cases answered by both | 551,673 | 551,673 | the same work, case by case |
| Corpus, 33 cases refused by both | 72,662 | 73,028 | +366 (+0.5%): the valley test before a refusal stands |
| Corpus, 3 cases refused before, now passing | 159 | 83,430 | `c2_cones_tangent_ruling` 50,510, `c2n_parabcyl_plane` 5,783, `c2n_sphereN_in_cyl` 27,137 |
| Corpus, total (113) | 624,494 | 708,131 | |
| `tests/tangent.rs`, refused to answered | 442 | 484,608 | sphere 152,728, cylinder (both cases) 41,308, torus 290,572; three forms, two runs each |
| `nodes_are_refused_where_they_lie` (still refused) | 49,952 | 50,406 | +0.9% |

Corpus verdicts went from 73 pass, 32 refused, 8 failed to 76 pass, 29 refused, 8 failed. No
verdict went down. The pin's crate passes 118 of 119, and the SMLib port 78. The table counts
only `scx_ssi::intersect` calls. The crate's unit tests call the general path directly, so
their work is not in it. The whole scx-ssi suite in debug takes 15.6 s
on the build machine, where its longest test is
`the_answer_is_deterministic_and_independent_of_the_budget`. On a loaded machine that test
took about 35 s with this branch, against 13 to 18 s on base, because it answers tangent
cases at tol 1e-9. The release-only failure of
`march::every_branch_is_on_the_truth_and_covers_it` (`cylinders_perpendicular`, 1.18e-6) is the
same on base and is not from this branch. The ignored `scx-boolean` `known_loops` gives 13
failed on both.

### 38.6 Open

- **When the proof is tried.** Since row `PF692` a piece whose trace passes 256 squares may be
  answered by its floors before the trace ends (research 88, "PF692 as built").
- **Nodes** (two equal cylinders, Villarceau circles). Still refused at the node,
  deterministically (`nodes_are_refused_where_they_lie`). A node needs the two branches'
  directions from the Hessian of `g` and a proof that only they leave it (Bajaj et al.).
- **The survey path** (B-spline against B-spline). Its valleys are still refused
  `Untraced` (§22). It has no implicit `g`, so valley squares would need the distance
  function of the pair.
- **Poles beyond a pole row.** A pole is handled where the whole row collapses to one
  touch. A tangent curve that runs through a pole, and poles of the survey, are not.
- **Cost at tight tolerance.** At tol 1e-9 the sag-limited chords are about 1e-4 mm (sag
  scales as chord squared over radius), so an R = 3 circle takes about 194k vertices. That
  is correct but heavy. A curve fitted with a certified bound (SM8) would replace the
  chords.
- **Order 4 and higher** (`g_dd = 0` along the curve). Still §22's flat-valley refusal
  (`Singular`).

## 39. PF817: a zero set along a knot line (12-03)

The trace joins the arcs of different cells by place (`zeros::link`), and each cell reads its
crossings from its own coefficients, zero counted as positive. Two cells with one polynomial
along their shared edge agree on its signs, and a curve that runs along the edge is then in
one of them. Where the field is within its rounding bound along the edge the signs are noise:
they differ between the two cells and from cell to cell along the line, the curve changes
sides at the corners, and the crossings that meet there cannot be paired by place.

`general/flat.rs` sets the coefficients of such edges to zero before the trace. An edge is
**flat** when

1. exactly two cells have it as a whole edge, and neither field is within its bound over the
   whole cell;
2. every coefficient of both on it is within that cell's own bound;
3. every cell with a corner at one of its ends has that corner's value within its own bound.

Every cell with a corner at a flat edge's end has that corner set to zero as well.

- **Soundness.** The Bernstein basis is non-negative and sums to one, so coefficients changed
  by at most `d` change the polynomial by at most `d` over the whole cell. The cell's bound
  grows by its largest change, at most the bound itself, and every later proof reads the
  grown bound.
- **One answer.** (1) to (3) read the fields as computed, never the settled ones.
- **One sign.** By (3) all cells at a flat edge's end hold a zero there. At a corner where no
  flat edge ends nothing is changed.
- **Not touched.** The rim's edges (§34), and a region in the surface with its border (§14).
- **Cost.** A cell whose four corner values are past its bound has no flat edge and looks no
  further. Only a cell near one asks for its neighbours' fields, which are then kept for
  their own turn.

Left open: an edge within rounding over a part only (PF834).
