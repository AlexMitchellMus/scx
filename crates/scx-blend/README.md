# scx-blend

Fillets and chamfers on the edges of a body.

## What it handles

- Rounds of constant or varying size, rounds held to a chord width, and chamfers by distance.
- Sections that are circular, conic, flat, or smooth in curvature.
- Chains of tangent edges, given as one ask or several, and convex and concave edges together.
- Corners where blends meet: mitres, balls, and setback corners closed by a fill.
- Rails that run off their face onto the next one.
- Chamfers of a single vertex.

## Main entry points

- `blend`: a body and a list of `BlendAsk`s, each with its edges, a `Size` and a section.
- `blend_full` derives the radius from two walls and the middle between them.
  For one round with one face per wall, select every patch of a split flat
  middle. A patch away from the others or left beside the round is named in
  the refusal. On success, `MadeFull::between` names the original patch at
  the reported wall edge. The change record covers the whole selection.
- `blend_with`: the same with `BlendOptions`, for setbacks and corner choices.
- [`blend_full`](src/full.rs): two walls and a middle face to replace, with the size
  determined by the three contacts. For a straight wedge the two walls may lean at
  different angles. The ball continues past the ends and the original end planes,
  square to the middle, cut the cone. `radii` covers centres projected inside the
  middle. `construction_radii` also covers the stations needed to reach both wall
  contacts. A tip narrower than the supported ball gives `TooNarrow`. A wall that
  stops above the contact gives `TooShort` and names the wall.
- `blend_open`: leaves the setback corners as holes and returns them.
- `plan` and `classify`: what a blend would do at each corner, without building it.
- `vertex_chamfers`, `corner_cuts`.
- `radius_supported`, `least_round`: whether a radius fits.
- `Blended` and `MadeFace`: which face rounds which edge.
- `InsertError`: refusals, named.

To find or remove fillets that are already on a body, use the `blend` module of
[scx-local](../scx-local/README.md).

## Contact on a curved full round

Give `blend_full` one `FullAsk` with a face on each side and a middle face.
On an open strip with two parallel plane cuts, a translated section on planes
and cylinders can give a cylinder. Circular rims can give a torus. The edge
builder trims the two halves against the original ends. This path requires
one four-sided loop on each support. A contact beyond a cut is measured
on the extended support and is not an extra piece of wall.

Read `BlendedFull.contact_bounds` in side A, side B, middle order. Each
length bounds the absolute difference between the centre's signed distance
to that support and the signed ball radius. The bound covers the chords of
the trace and the centre paths of the actual cylinders or tori returned.
A missing entry (`None` on other construction paths) gives no such number.

For a trace alone, `full_trace::bounded` interpolates centre and radius
linearly between stations. It encloses the radial error over each span
with interval arithmetic, solving for another station if necessary.
For a cylinder the squared radial distance minus the squared target is
quadratic. All three Bernstein coefficients matter, even when both ends
are exact. An unproved contact names the support in `Failure::Unproved`.
This check also works for changing radii. A general varying-radius fitted
surface still needs its own proof and trims. The builder refuses that case.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md) and
  [scx-local](../scx-local/README.md).
- Used by [scx-offset](../scx-offset/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-blend.md). This page is generated and may lag behind the source.
