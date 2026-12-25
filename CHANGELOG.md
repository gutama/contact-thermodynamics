# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2025-01-15

### Added

#### Core Framework
- `ContactManifold` base class for 1-jet bundles J¹(Q)
- `ContactPoint` class for points on contact manifolds
- Canonical contact form α = du - p_a dx^a
- Reeb vector field computation
- Contact non-degeneracy verification

#### Contact Manifold Models
- `GrandContactManifold` (M₁₃): Full 13-dimensional extended phase space
  - Base coordinates: (q¹, q², q³, t, ℓ, S)
  - Conjugate momenta: (k₁, k₂, k₃, ω, Δ, T)
- `HolographicContactManifold` (M₇): Reduced 7-dimensional model with emergent space
  - Base coordinates: (t, ℓ, S)
  - Emergent spatial fields: q^i(t, ℓ, S)
- `GaugeExtendedManifold` (M₁₅): Grand model with gauge pair (φ, I)

#### Hamiltonian Dynamics
- `ContactHamiltonian` class for contact Hamiltonian systems
- Vector field computation (X_H)
- RK4 integration for trajectory evolution
- Hamilton's equations in contact form:
  - ẋ^a = ∂H/∂p_a
  - ṗ_a = -∂H/∂x^a - p_a · ∂H/∂u
  - u̇ = p_a · ∂H/∂p_a - H

#### Specialized Hamiltonians
- `ThermodynamicHamiltonian` with factory methods:
  - `dispersionRelation()`: H = ω - c|k| or H = ω - √(c²|k|² + m²)
  - `equationOfState()`: Ideal gas and Van der Waals

#### Legendrian Submanifolds
- `LegendrianSubmanifold` class for generating function construction
- Automatic lift from base to contact manifold
- Hamilton-Jacobi residual computation
- Sampling methods

#### Gravitational Extension
- `SpacetimeMetric` class for curved spacetime
- Built-in metrics:
  - Minkowski (flat)
  - Schwarzschild (black hole)
  - FLRW (cosmology)
- `RelativisticHamiltonian` for mass-shell constraint
- Geodesic integration

#### Documentation
- Comprehensive README with mathematical foundations
- Full API reference (docs/API.md)
- Mathematical theory guide (docs/THEORY.md)
- Five tutorials covering all major concepts
- Interactive browser demo

#### Developer Experience
- TypeScript type definitions
- 44 validation tests
- Four runnable examples
- GitHub Actions CI workflow

### Technical Notes

- Signature convention: (+, -, -, -) for spacetime metrics
- Coordinates follow physics conventions (ℓ = log λ for scale)
- RK4 integrator for numerical evolution
- Numerical differentiation with h = 10⁻⁷ default step

## [Unreleased]

### Changed

- `src/index.js` now only assembles the public API (~1148 → ~160 lines). Its
  remaining classes moved to `src/contact/` and `src/physics/`, and are also
  available as `CT.contact.*` and `CT.physics.*`. The flat API is unchanged.
- The 4×4 matrix helpers live once, in `src/algebra/matrix4.js`. Loading
  `index.js` or `entropic-gravity.js` through plain `<script>` tags now needs
  the extracted modules loaded first; the order is listed in `src/index.js`.
- `tests/run_all.js` (and so CI) runs every test file, including the core,
  number-system, 3D/discrete Riemannian, entropic-gravity and G₂ tests that it
  used to skip. Added `npm run test:all`.
- `tests/verify-spacetime-ga.js` checks the frame-projected Schwarzschild
  connection against M/(r²√f). It used to expect the coordinate value M/r².

- Collapsed the remaining duplicated `ContactHamiltonian` and
  `LegendrianSubmanifold` class definitions out of `src/index.js`; the flat
  entry point now imports them from `src/contact/` so the root and namespaced
  APIs share a single source of truth (`src/index.js` ~1372 → ~1148 lines).
- Documented that the Hamiltonian numerical gradient perturbs coordinates with
  an immutable spread (`{ ...coords, [c]: … }`) rather than mutating and
  restoring `coords` in place, so a Hamiltonian that retains a reference to the
  object it is passed cannot corrupt the caller's point mid-differentiation.

### Added

- `dist/contact-thermodynamics.js`: the whole library as one browser script,
  defining the global `ExtendedThermodynamics`. `npm run build` updates it, and a
  test fails when it is out of date. The Riemannian and entropic-flow demos use it.
- `.github/workflows/pr-lifecycle-tracker.yml`: opens a labelled tracking issue
  when a PR is opened and closes it when the PR is closed/merged.

#### Discrete Riemannian Geometry
- `riemannian-discrete.js` module for triangle meshes:
  - `MeshConnectionBivector`: Dihedral rotation at edges
  - `MeshCurvature2Form`: Angle defect curvature (K = 2π - Σθ)
  - `MeshParallelTransport`: Transport vectors across edges
  - `BianchiIdentityVerifier`: Verify ∇∧Ω = 0 via Gauss-Bonnet (Σ Kᵥ = 2πχ)
- Extended `mesh.js` with:
  - `faceNormals()`: Unit normal vectors per face
  - `edgeVectors()`: Unit edge direction vectors
  - `dihedralAngles()`: Angle between adjacent face normals
- Test suite: 5 tests verifying icosahedron, flat grid, and Bianchi identity

### Fixed

- `Curvature2Form.compute` returns the correct curvature 2-form, and
  `gaussianCurvatureViaCartan`, which gave K = 1/4 on a unit sphere, the correct
  Gaussian curvature. It now works on `HyperbolicPlane` too.
- `Curvature2Form.scalarCurvature` works on 3D manifolds. It treated them as
  surfaces, and returned NaN or threw.
- `GACurvedPilotWave.parallelTransportPhase` is correct on curved manifolds, and
  rejects bivectors outside the tangent space.
- `GAParallelTransport.verifyGaussBonnet` takes its error modulo 2π. It reported
  an error of 2π for loops enclosing more than π of curvature.
- `GAGeodesicSolver`, `GAParallelTransport` and `GACovariantDerivative` are now
  correct where coordinate vectors change length along the path. On a sphere,
  only geodesics along meridians and the equator were right before. They also
  work on `HyperbolicPlane`, where they used to throw. Transport along a curve
  is now fourth-order accurate in the step. The new
  `ConnectionBivector.frameChange` computes the term they share.
- `examples/riemannian-ga-demo.html` loads the modules it needs. Every computation
  in it used to fail.
- `CurvedSpacePilotWave.parallelTransport` no longer throws for every bivector.
  It now transports bivectors in the tangent space, and rejects others.
- TypeScript definitions now match the code. 34 of the 90 root exports had no
  type, and many of the others declared methods and constructors that do not
  exist. Each module has its own `index.d.ts`, so `CT.geometry` and
  `contact-thermodynamics/src/geometry` are typed too. Code that compiled
  against the old types may now report errors where it would fail at run time.
- `examples/entropic-flow-demo.html` works again. It called a `MeshEntropicFlow`
  API that the library never had; it now runs on `EntropicMeshflow` through
  `examples/entropic-flow-sim.js`.
- `SpacetimeManifoldGA`, and `EntropicGravityHamiltonian` in GA mode, now throw
  on a metric with off-diagonal terms instead of silently ignoring those terms.
- `SpacetimeManifoldGA.curvature2Form` now returns the correct curvature. It
  omitted the C^c_ab ω_c term, used coordinate instead of frame derivatives, and
  combined ω × ω with the wrong relative sign. `riemannTensor`, `ricciTensor`,
  `ricciScalar`, `gaussianCurvature` and `curvatureNormSquared` change with it,
  as does `EntropicGravityHamiltonian` in GA mode (its default).
- `EntropicGravityHamiltonian` in GA mode uses a default `differentiationStep` of
  1e-3 instead of 1e-7, at which the entropic force was rounding noise. Tensor
  mode is unchanged.
- `SpacetimeMetric.flrw(a, -1)` (open universe) used sinh χ instead of sinh² χ
  in its angular components. Results for k = -1 change; k = 0 and k = 1 do not.
- `GaugeExtendedManifold` (M₁₅) now includes `phi` and `I` in `allCoords`,
  points, the Reeb field, gradients and Hamiltonian flow. They were dropped, so
  the manifold behaved as M₁₃.

### Planned
- Additional spacetime metrics (Kerr, Reissner-Nordström)
- Symplectic integrators for long-time evolution
- Contact transformations
- Non-equilibrium thermodynamics extensions

---

## Version History Summary

| Version | Date | Highlights |
|---------|------|------------|
| 1.0.0 | 2025-01-15 | Initial release with full framework |
