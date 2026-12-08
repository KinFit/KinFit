# KinFitter

`KinFitter` performs an iterative least-squares fit with Lagrange multipliers.
The measured track parameters η (five per track, see
[conventions.md](conventions.md)) are varied within their covariance V to
fulfil the constraint equations f(η, ξ) = 0, where ξ are optional unmeasured
parameters (for example the momentum of a missing particle). The fit minimises

```text
χ² = (η₀ − η)ᵀ V⁻¹ (η₀ − η) + 2 λᵀ f(η, ξ)
```

and returns the fitted parameters, their covariance, χ², the fit probability
P(χ², NDF) and pulls.

## Workflow

```cpp
std::vector<KinFitParticle> cands = {proton, pion};   // with covariances set

KinFitter fitter(cands);          // 1. take the measured tracks
fitter.addMassConstraint(1115.683);  // 2. choose ONE constraint type
fitter.setNumberOfIterations(20); // 3. optional settings
bool ok = fitter.fit();           // 4. fit

if (ok) {
  double chi2 = fitter.getChi2();
  double prob = fitter.getProb();
  KinFitParticle p = fitter.getDaughter(0);   // fitted proton
}
```

The order of the particles in the input vector matters for some constraints
(see the table) and for the pull indices.

## Constraints

Use **at most one** of the kinematic constraints 4C, MissingMass,
MissingParticle and 3C per `KinFitter` object; `fit()` returns `false` (with
a message) if two of them are set. The common-vertex constraint and mass
constraints can be added on top (common vertex not with 3C), e.g.
4C + vertex, vertex + mass: their equations are appended.
The NDF is the number of equations minus the number of unknowns
(`getNDF()`).

| Method | Equations | Unknowns | NDF | Particles used | Status* |
| --- | --- | --- | --- | --- | --- |
| `add4Constraint(lv)` | Σpᵢ − P_init = 0 (4) | – | 4 | all | ✅ verified |
| `addMassConstraint(m)` | (Σpᵢ)² − m² = 0 (1) | – | 1 | all (or first *n*, see below) | ✅ verified |
| `addCommonVertexConstraint()` (= `addVertexConstraint()`) | closest approach of each charged track to the vertex (2 per track) | vertex (3) | 2·N_charged − 3 | all charged tracks; neutral hits through their direction | ✅ verified (B = 0, Bz, By, By(z), By(x,z), function) |
| `addMissingParticleConstraint(lv, m)` | P_init − Σpᵢ − p_miss = 0 with E_miss = √(p⃗²_miss + m²) (4) | p⃗_miss (3) | 1 | all (1 track: solved as missing mass, see below) | ✅ verified with 1 and 2 tracks |
| `add3Constraint(mother)` | Σpᵢ − p_mother = 0 (4) | \|p_mother\| (1) | 3 | all daughters + mother | ✅ verified |
| `addMassVtxConstraint(m)` | = common vertex + `addMassConstraint(m)` | vertex (3) | 2·N_charged − 2 | all | ✅ verified |
| `addMissingMassConstraint(lv, m)` | (P_init − Σpᵢ)² − m² = 0 (1) | – | 1 | all | ✅ verified |

\* Status from the QA suite ([QA/](../QA/README.md), `test_kinfitter`):
✅ means that, with smeared Λ → pπ⁻ tracks, the fit converges, fulfils the
constraint, gives pulls distributed as N(0, 1) and a flat probability, and
that its analytic derivatives agree with finite differences.

**MissingParticle with a single measured track:** in the 4-equation form the
matrix D·V·Dᵀ has rank ≤ 3 (only 1/p, θ, φ of one track enter), so it cannot
be inverted. Eliminating p⃗_miss gives the equivalent single equation
(P_init − p)² = m², which is what the fitter uses internally for one track
(NDF = 1 in both forms). `getMissingDaughter()` and
`getMissingDaughterCovariance()` work as for two or more tracks.

### Inputs

- `lv` (`TLorentzVector`): the initial system, e.g. beam + target, in the
  same units as the tracks.
- `m`: the mass for the constraint (invariant mass, missing mass or mass of
  the missing particle).
- `mother` (`KinFitParticle`) for the 3C fit: the decaying particle with its
  mass (from the four-vector), direction θ, φ, position R, Z and a 5×5
  covariance. Only θ, φ, R, Z are treated as measured (with their
  covariance); \|p\| is a free parameter started from `mother.P()`. Use
  `KinFitDecayCandFinder` to build it (see [vertexing.md](vertexing.md)).

### Mass constraint on a subset

- `setNumberOfExclusiveCandidates(n)`: the mass constraint uses only the
  first *n* particles of the input vector. The others are still in the fit
  but are not constrained.
- Several mass constraints on different subsets: select the particles of
  one constraint with `setUseCandInFit(i)` (once per particle), then call
  `addMassConstraint(m)`; repeat for the next subset. Each call adds one
  equation. Without a selection a mass constraint uses all particles (or
  the first *n*, see above).

```cpp
fitter.setUseCandInFit(0); fitter.setUseCandInFit(2);
fitter.addMassConstraint(mLambda);              // (p0 + p2)^2 = mLambda^2
fitter.setUseCandInFit(1); fitter.setUseCandInFit(3);
fitter.addMassConstraint(mLambda);              // (p1 + p3)^2 = mLambda^2
```

### The common-vertex constraint and the magnetic field

```cpp
KinFitter fitter(cands);                        // tracks and neutral hits
fitter.setField(KinFitFieldUniform::By(0.7));   // default: B = 0
fitter.add4Constraint(initial);                 // optional
fitter.addCommonVertexConstraint();
fitter.fit();
TVector3 v = fitter.getVertex();                // + getVertexCovariance()
```

- **Unknowns:** the vertex (x, y, z), started from `KinFitVertexFinderField`.
- **Equations:** for every charged track, the trajectory in the field
  (`KinFitTrajectory`: exact helix for uniform fields, Runge-Kutta
  otherwise) is propagated to its point of closest approach to the vertex.
  The distance vector, projected on two directions perpendicular to the
  track, must vanish: 2 equations per charged track. Charge-0 tracks
  (`setCharge(0)`) are straight lines.
- **Neutral hits** (`KinFitParticle::fromNeutralHit`, measured E, X, Y, Z)
  give no vertex equation; their direction is (hit − vertex), so they couple
  to the vertex through the kinematic and mass constraints.
- **Field models** (`KinFitField`): `KinFitFieldUniform` (B = 0, constant Bz,
  constant By, any constant vector), `KinFitFieldByZ` (By(z) from a TH1),
  `KinFitFieldByXZ` (By(x, z) from a TH2), `KinFitFieldGrid` (3D map on a
  regular grid, trilinear, optional mirror symmetries as in dipole maps
  stored for one octant; the grid is shared between copies),
  `KinFitFieldFunction` (any B(x, y, z)). Tesla, mm, MeV/c.
- **Tracks measured as a state on a z plane** (forward spectrometers:
  x, y, tx = dx/dz, ty = dy/dz, q/p with covariance, e.g. CBM's
  FairTrackParam): `KinFitTrackStateZ::toParticle(out, mass, field)` follows
  the track through the field to its PCA to the z axis and propagates the
  covariance; `setReferenceZ(zTarget)` picks the PCA near the target when a
  low-pT track passes the axis twice. `toParticleAt(out, mass, field, v)`
  gives the tangent line at the closest approach to a point v (momentum at
  a known vertex, for fits without a field).
- **Momenta in a field:** kinematic and mass constraints use the momentum of
  each charged track at its point of closest approach to the fitted vertex
  (momentum conservation holds there, not at the track's reference point).
  The fitted daughters carry that four-momentum; their track parameters
  (`getThetaRad()`, `getR()`, ...) stay at the reference point. Without a
  vertex fit, momenta are taken at the reference point.
- **Start value:** `setStartVertex(v)` if given (e.g. a known primary
  vertex), else `KinFitVertexFinderField` (also when not converged). If the
  fit fails or ends with probability < 10⁻⁶, `fit()` tries the mean of the
  tracks' reference points and each reference point in turn and keeps the
  best result: nearly collinear tracks determine the vertex poorly along
  their direction, and a far-off start can end in a wrong local minimum.
- **Step damping:** if χ² oscillates between iterations (two sign flips of
  its change), only a fraction of each step is taken (halved down to 1/16).
  This does not change the solution; normal fits never trigger it.
- **Limits:** for nearly collinear pairs (opening ≲ 0.015 rad) in curved
  fields the fit can still fail to converge (≲ 1 in 4000 in the toys); such
  events are reported with `fit() == false`.
- See [examples/vertex_field_fit.cxx](examples/vertex_field_fit.cxx).
- **Jacobians** of the vertex equations (and of the transported momenta)
  are analytic: closed form for uniform fields (B = 0, constant Bz, By,
  any direction); for field maps and functions the transport derivatives
  at fixed arc length are differences of the Runge-Kutta transport, the
  shift of the closest approach is analytic. The closest approach and its
  Jacobian are cached per track, so one iteration computes them once.
  Four tracks + vertex in Bz = 1 T cost about 40 µs per fit, in a By(z)
  map about 150 µs (with finite differences of the whole closest-approach
  search: 145 and 1100 µs).

The former `addVertexConstraint()` (first two tracks, straight lines, no
vertex returned) is replaced by this constraint; for two straight tracks
both have NDF 1 and give the same χ² (checked on the toy).

## Settings

| Method | Default | Meaning |
| --- | --- | --- |
| `setNumberOfIterations(n)` | 20 | Maximum number of iterations |
| `setConvergenceCriteria(c1, c2, c3)` | 1e-4, 1e6, 1e6 | See below |
| `setConvergenceCriterionChi2(c1)` | 1e-4 | Only the χ² criterion |
| `setVerbosity(v)` | 0 | 1–3 print increasing debug output |

The fit has converged when, between two iterations, **all three** hold:

1. |Δχ²| < c1
2. ‖f‖ (norm of the constraint vector before the update) < c2
3. √(Σ(Δηᵢ/σᵢ)² + Σ(Δξⱼ/ξ₀,ⱼ)²) < c3: change of the measured parameters
   in units of their uncertainty σᵢ = √V₀,ᵢᵢ, plus the relative change of
   the unknowns

With the defaults only the χ² criterion is effective. (Criterion 3 used to
divide by the measured values, so a parameter exactly 0 made the fit never
converge; fixed.)

## Results

| Method | Returns |
| --- | --- |
| `fit()` | `true` if converged. With `setNumberOfIterations(1)` it is always `true` unless a matrix inversion failed |
| `isConverged()`, `getIteration()` | convergence flag and the index of the last iteration |
| `getChi2()`, `getProb()`, `getNDF()` | χ², `TMath::Prob(χ², NDF)` and NDF |
| `getDaughter(i)`, `getDaughters(vec)` | fitted tracks: updated four-vector (same mass), R, Z and the full 5×5 fitted covariance |
| `getMother()` | 3C only: fitted mother with fitted \|p\| and 5×5 covariance (incl. 1/p correlations) |
| `getMissingDaughter()` | MissingParticle only: fitted four-vector of the missing particle |
| `getMissingDaughterCovariance()` | MissingParticle only: 3×3 covariance of its (px, py, pz) |
| `getFittedCovariance()` | full fitted covariance of all measured parameters, incl. correlations between tracks (ordering as for the pulls) |
| `getPull(k)` | pull of parameter k, see below |

`fit()` returns `false` if no constraint was added, the constraint
configuration is invalid (also NDF < 1), or a matrix to be inverted (D V₀ Dᵀ,
Eᵀ S E) is not positive definite or near-singular: the determinant of its
correlation matrix, det / Π diagonal, must be above 10⁻¹² (for example two
identical mass constraints fail here).

Fitted tracks (and the 3C mother) are returned with φ in (−π, π] and θ in
[0, π]; a fitted θ < 0 is mapped to (−θ, φ + π, −R) with the covariance
signs adjusted. The fit itself works with unwrapped angles, so pulls are not
affected. It can be called again
(the measured values are kept); the result is the same.

### Pulls

```text
pull_k = (η₀,k − η_k) / √(V₀,kk − V_kk)
```

The index is `k = 5·i + j` for particle i and parameter j ∈ {0: 1/p, 1: θ,
2: φ, 3: R, 4: Z}. Parameters that do not take part in the constraint have
V₀,kk = V_kk. Their pull is undefined and returned as **−10000**, for example
1/p in the vertex fit or R and Z in mass and momentum fits.

For correct covariances and Gaussian errors the pulls are distributed as
N(0, 1) and the probability is flat between 0 and 1. These are the standard
checks for a fit setup (see the expected output in [README.md](README.md)).

## Constraint equations and derivatives

Per track the measured parameters are η = (1/p, θ, φ, R, Z), with momentum
p⃗ = p u, u = (sinθ cosφ, sinθ sinφ, cosθ), energy E = √(p² + m²) and the
straight line B + s u, B = (−R sinφ, R cosφ, Z). The derivatives the fitter
uses (`KinFitTrackKinematics`, `KinFitTrackLine`) are

```text
∂p⃗/∂(1/p) = −p² u          ∂E/∂(1/p) = −p³/E
∂p⃗/∂θ     = p (cosθ cosφ, cosθ sinφ, −sinθ)
∂p⃗/∂φ     = p (−sinθ sinφ, sinθ cosφ, 0)       (E depends on 1/p only)
```

**Four-momentum (4C, 3C, MissingParticle):** f = Σ (p⃗ᵢ, Eᵢ) − P, with
P = P_init (4C), the mother (3C; its 1/p is the unknown ξ, its θ, φ enter
like a track with sign −1) or P_init − (p⃗_miss, √(p⃗²_miss + m²))
(MissingParticle; ξ = p⃗_miss, ∂E_miss/∂p⃗_miss = p⃗_miss/E_miss). The rows of
D are the derivatives above.

**Invariant / missing mass (Mass, MassVtx, MissingMass):**
f = E_tot² − p⃗_tot² − m² with (p⃗_tot, E_tot) = Σᵢ s (p⃗ᵢ, Eᵢ) (+ P_init for
the missing mass), s = +1 for the invariant mass and −1 for the missing mass:

```text
∂f/∂ηᵢ = s (2 E_tot ∂Eᵢ/∂ηᵢ − 2 p⃗_tot · ∂p⃗ᵢ/∂ηᵢ)
```

**Neutral hit** with parameters (E, H⃗) and vertex v⃗: d⃗ = H⃗ − v⃗, u = d⃗/|d⃗|,
p = √(E² − m²):

```text
∂p⃗/∂E = (E/p) u      ∂E/∂E = 1
∂p⃗/∂H⃗ = p (1 − u uᵀ)/|d⃗| = −∂p⃗/∂v⃗
```

**Common vertex:** for track i with trajectory r(s) and closest approach s*
to v⃗, the residuals are fⱼ = eⱼ · (r(s*) − v⃗), j = 1, 2, with
e₁ = t × a/|t × a| (a a fixed coordinate axis, t the direction at s*) and
e₂ = t × e₁. Their derivatives with respect to the track parameters η and v⃗
(and those of the transported momentum p t(s*)) are analytic
(`KinFitTrajectory::closestApproachJacobian`):

```text
g(s, η, v) = (r(s) − v) · t(s) = 0                 (closest approach)
ds*/dx     = −(∂g/∂x) / (∂g/∂s),   ∂g/∂s = r'·t + (r − v)·t'
dr*/dx     = ∂r/∂x + r' ds*/dx,     dt*/dx = ∂t/∂x + t' ds*/dx
de₁        = (1 − e₁e₁ᵀ)(dt × a)/|t × a|,   de₂ = dt × e₁ + t × de₁
```

∂r/∂η and ∂t/∂η at fixed s are closed form for the helix
r(s) = r₀ + (t₀·b) s b + sin(ωs)/ω t⊥ + (1 − cos ωs)/ω t⊥ × b
(ω = κ q |B| / p; only ω depends on 1/p). In non-uniform fields they are
central differences of the Runge-Kutta transport with the same step count
(10⁻⁶ relative for 1/p, 10⁻⁶ rad, 10⁻⁴ mm), and r', t' differences in s, so
the derivatives belong to the discretised trajectory that f uses.

All Jacobians are checked against central finite differences in
`test_kinfitter` and `test_vertexfit` (`jacobian_*`).

## Internals

| Member | Content |
| --- | --- |
| `y`, `V` | measured parameters η (5 per track; for 3C plus θ, φ, R, Z of the mother) and their covariance; not changed by the fit |
| `fYFit`, `fVFit` | fitted η and its covariance |
| `x`, `Vx` | unmeasured parameters ξ (3C: 1/\|p_mother\|; MissingParticle: p⃗_miss) and their fitted covariance |
| `f_eval`, `Feta_eval`, `Fxi_eval` | constraint vector and its Jacobians ∂f/∂η, ∂f/∂ξ |

The iteration follows the standard linearised Lagrange-multiplier method
(see e.g. P. Avery, "Applied Fitting Theory" notes, CLEO CBX series):

```text
r      = f + D (η₀ − η)
S      = (D V₀ Dᵀ)⁻¹
ξ'     = ξ − (Eᵀ S E)⁻¹ Eᵀ S r                 (E = ∂f/∂ξ)
λ      = S (r + E (ξ' − ξ))
η'     = η₀ − V₀ Dᵀ λ
V'     = V₀ − V₀ Dᵀ S D V₀ + G Vξ Gᵀ           (G = V₀ Dᵀ S E)
Vξ     = (Eᵀ S E)⁻¹,  cov(ξ, η) = −Vξ Gᵀ
```

The covariance is evaluated with D, E linearised at the final η, ξ.
