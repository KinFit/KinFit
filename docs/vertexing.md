# Vertexing and decay candidates

Three helper classes provide vertex positions and decaying "mother"
candidates. They are independent of `KinFitter`, but are typically used
before or after a fit.

| Class | Track model | Output |
| --- | --- | --- |
| `KinFitVertexFinder` | straight lines | vertex position |
| `KinFitVertexFinderField` | any `KinFitField` (B = 0, Bz, By, By(z), By(x,z), function) | vertex position |
| `KinFitDecayCandFinder` | – | a mother `KinFitParticle` with covariance, for a 3C fit |

All run their calculation in the constructor. The vertex finders use all
tracks and skip neutral hits (`KinFitParticle::fromNeutralHit`): their
direction is (hit − vertex) and carries no vertex information. They are
unweighted; for a weighted vertex with covariance use the common-vertex
constraint of `KinFitter` ([kinfitter.md](kinfitter.md)).

## KinFitVertexFinderField: any field

```cpp
KinFitFieldByZ field(hBy);                          // By(z) from a TH1
KinFitVertexFinderField finder(tracks, &field);     // nullptr: B = 0
if (finder.isValid()) TVector3 v = finder.getVertex();
```

Each track is followed with `KinFitTrajectory` (exact helix in uniform
fields, Runge-Kutta otherwise), linearised by its tangent at the point of
closest approach to the current estimate, and the least-squares point of
the tangent lines is iterated until the shift is below 10⁻⁴ mm.

## KinFitVertexFinder: straight lines

```cpp
std::vector<KinFitParticle> tracks = {t1, t2, t3};
KinFitVertexFinder finder(tracks);
TVector3 vertex = finder.getVertex();     // mm
```

Each track is the straight line through its base point B with direction d
(see [conventions.md](conventions.md)). The vertex is the point that
minimises the sum of squared perpendicular distances to all lines:

```text
Σᵢ (1 − dᵢ dᵢᵀ) · v = Σᵢ (1 − dᵢ dᵢᵀ) · Bᵢ
```

All tracks have equal weight. The track covariances are not used and no
vertex covariance is returned. If the system is singular (fewer than two
tracks, or all tracks parallel), the result is **(−1000, −1000, −1000)**.
Only an exactly zero determinant is detected, so a nearly singular system
(e.g. a single track) can return a meaningless point. Use at least two
non-parallel tracks.

## Constant Bz (formerly KinFitVertexFinderConstB)

For charged tracks in a solenoid-like field the straight-line model is
wrong away from the beam axis. `KinFitVertexFinderField` with a uniform
field follows each track as an exact helix; a shorthand constructor takes
Bz directly:

```cpp
for (auto &t : tracks) t.setCharge(q);           // charge is required
KinFitVertexFinderField finder(tracks, 1.0);     // Bz [T]
// same as: KinFitFieldUniform f = KinFitFieldUniform::Bz(1.0);
//          KinFitVertexFinderField finder(tracks, &f);
TVector3 vertex = finder.getVertex();            // mm
bool ok = finder.isValid();                      // converged

KinFitVertexFinderField tight(tracks, 1.0, 50 /* max iterations */,
                              1e-5 /* tolerance [mm] */);
```

(Write `0.` rather than `0` for B = 0: a literal `0` is also a null
pointer, so the call would be ambiguous.)

Requirements:

- Units: **MeV/c, mm, T** (see [conventions.md](conventions.md)).
- The track parameters (θ, φ, p, R, Z) must be given **at the PCA** to the
  z axis.
- Bz > 0 points along +z; positive particles then turn clockwise seen
  from +z.
- Charge 0 and B = 0 give straight lines; with B = 0 the result equals
  `KinFitVertexFinder`.

Strongly curved tracks (loopers) are handled by the closest-approach search
of `KinFitTrajectory`: if the path to the vertex estimate is longer than
half a radius it first scans the trajectory for the branch closest to the
point, then refines with limited Newton steps.

As for the straight-line finder, tracks are unweighted and no vertex
covariance is provided. With exact (unsmeared) helices the vertex is
reproduced to better than 10⁻⁴ mm, while straight lines are off by
0.01 – 0.5 mm in 1 T. See
[examples/vertex_constB.cxx](examples/vertex_constB.cxx).

## KinFitDecayCandFinder: building a mother for a 3C fit

For a decay such as Λ → pπ⁻ the Λ is not measured directly.
`KinFitDecayCandFinder` builds it from its daughters and the primary and decay
vertices:

```cpp
KinFitDecayCandFinder finder(daughters, 1115.683,         // mass hypothesis
                           primaryVertex, decayVertex,  // TVector3, mm
                           0.5, 0.5, 1.0,               // σ primary x,y,z [mm]
                           2.0, 2.0, 4.0);              // σ decay   x,y,z [mm]
finder.setVertexCorrelations(0, 0, 0, 0, 0, 0);         // optional
KinFitParticle lambda = finder.getDecayCand();
```

A short constructor `KinFitDecayCandFinder(daughters, primaryVertex,
decayVertex)` uses a Λ mass of 1115.683 MeV/c² and HADES-like default
resolutions.

What it computes:

- **Momentum:** |p| = √((Σ Eᵢ)² − m²), from the daughter energies and the
  mass hypothesis (|Σ p⃗ᵢ| if Σ Eᵢ < m).
- **Direction:** θ, φ of the vector from the primary to the decay vertex.
- **R, Z:** of the flight line through the decay vertex along that direction.
- **Covariance:** σ(1/p) is set to a very large value (the momentum is a free
  parameter in the 3C fit); θ, φ, R and Z come from the two vertex
  resolutions.

A typical chain:

```text
tracks ──► KinFitVertexFinder (primary)  ┐
p, π⁻  ──► KinFitVertexFinder (decay)    ├─► KinFitDecayCandFinder ──► Λ
                                       ┘
KinFitter({p, π⁻}).add3Constraint(Λ) ──► fitted p, π⁻ and Λ
```

The covariance of (θ, φ, R, Z) is propagated linearly from both vertex
covariances (resolutions and the correlation coefficients of
`setVertexCorrelations`, which recomputes the candidate). It is checked
against vertex smearing in `test_decaycandfinder`. It is singular for a
flight direction exactly along z (θ = 0).

### Vertex finders as input for KinFitter

Vertex finders do not change the tracks. To constrain tracks to a common
vertex and get a weighted vertex with covariance, use
`KinFitter::addCommonVertexConstraint()` with `setField()`; it starts from
`KinFitVertexFinderField`.
