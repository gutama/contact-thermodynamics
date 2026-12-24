/**
 * Test: Spacetime curvature from SpacetimeManifoldGA
 *
 * Checks the curvature 2-form against exact solutions, and every Riemann
 * component against the independent Christoffel-symbol computation.
 */

const CT = require('../../src/index.js');
const { createTestTracker, assert, assertApprox, summary } = require('../test-utils.js');

const { SpacetimeManifoldGA, SpacetimeMetric, ChristoffelSymbols } = CT;
const { sin, exp, abs, max } = Math;

const t = createTestTracker();
const INDICES = [0, 1, 2, 3];

const diagonal = f => x => {
    const d = f(x);
    return INDICES.map(i => INDICES.map(j => (i === j ? d[i] : 0)));
};

const point = [0.3, 5, 1.1, 0.4];

const flatSpherical = diagonal(x => [1, -1, -(x[1] ** 2), -((x[1] * sin(x[2])) ** 2)]);
const schwarzschild = SpacetimeMetric.schwarzschild(1).g;
const milne = SpacetimeMetric.flrw(time => time, -1).g;
const H = 0.5;
const deSitter = SpacetimeMetric.flrw(time => exp(H * time), 0).g;
// No symmetry: depends on all four coordinates, so sign and index errors show up
const generic = diagonal(x => [
    1 + 0.3 * x[1] * x[2],
    -(1 + 0.2 * sin(x[0] + x[3])),
    -(2 + x[1] * x[3] + 0.1 * x[0]),
    -(1.5 + sin(x[1] * x[2]) + 0.3 * x[0])
]);

/** Largest difference between the GA Riemann tensor and the Christoffel one. */
function maxRiemannError(g, x) {
    const ga = new SpacetimeManifoldGA(g);
    const R = ga.riemannTensor(x);
    const { forms: E, vectors: e } = ga.computeTetrad(x);
    const coord = new ChristoffelSymbols(new SpacetimeMetric(g), 1e-4).riemannAt(x);

    let err = 0;
    for (const a of INDICES) for (const b of INDICES) for (const c of INDICES) for (const d of INDICES) {
        // The tetrad is diagonal, so each frame component is a single product
        const expected = E[a][a] * e[b][b] * e[c][c] * e[d][d] * coord[a][b][c][d];
        err = max(err, abs(R[a][b][c][d] - expected));
    }
    return err;
}

console.log('=== Spacetime Curvature Test ===\n');

console.log('Riemann tensor: GA vs Christoffel symbols');
assertApprox(t, maxRiemannError(flatSpherical, point), 0, 1e-5, 'Flat space, spherical coordinates');
assertApprox(t, maxRiemannError(schwarzschild, point), 0, 1e-5, 'Schwarzschild');
assertApprox(t, maxRiemannError(deSitter, point), 0, 1e-4, 'de Sitter');
assertApprox(t, maxRiemannError(generic, [0.3, 0.7, 1.1, 0.4]), 0, 1e-5, 'Generic diagonal metric');

console.log('\nExact solutions');
const maxOmega = (g, x) => max(...new SpacetimeManifoldGA(g).curvature2Form(x).flat().map(B => B.norm()));
assertApprox(t, maxOmega(flatSpherical, point), 0, 1e-5, 'Flat space, spherical coordinates: Ω = 0');
assertApprox(t, maxOmega(milne, [2, 0.7, 1.1, 0.4]), 0, 1e-5, 'Milne universe: Ω = 0');

const bh = new SpacetimeManifoldGA(schwarzschild);
const r = point[1];
const Omega = bh.curvature2Form(point);
assertApprox(t, Omega[0][1].norm(), 2 / r ** 3, 1e-5, 'Schwarzschild: |Ω_tr| = 2M/r³');
assertApprox(t, Omega[0][2].norm(), 1 / r ** 3, 1e-5, 'Schwarzschild: |Ω_tθ| = M/r³');
assertApprox(t, Omega[2][3].norm(), 2 / r ** 3, 1e-5, 'Schwarzschild: |Ω_θφ| = 2M/r³');
assertApprox(t, max(...bh.ricciTensor(point).flat().map(abs)), 0, 1e-5, 'Schwarzschild: Ricci tensor = 0');
assertApprox(t, bh.curvatureNormSquared(point), 12 / r ** 6, 1e-6, 'Schwarzschild: |Ω|² = 12M²/r⁶');

// Signature (+,-,-,-): R = -12H²
const dS = new SpacetimeManifoldGA(deSitter);
assertApprox(t, dS.ricciScalar([0.3, 0.7, 1.1, 0.4]), -12 * H * H, 1e-4, 'de Sitter: R = -12H²');

console.log('\nEntropic force in GA mode');
const M13 = CT.grandManifold();
const system = new CT.TwoMetricSystem(CT.StandardMetrics.schwarzschild(1), new CT.MatterInducedMetric({}));
const pt = M13.physicalPoint(r, 1.1, 0.4, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0);
const force = coupling => new CT.EntropicGravityHamiltonian(M13, system, {
    useGA: true, entropicCoupling: coupling
}).gradient(pt).q1;
// With zero momentum the geometric part is constant, leaving d(12M²/r⁶)/dr
assertApprox(t, force(1), -72 / r ** 7, 5e-5, 'Schwarzschild: d|Ω|²/dr = -72M²/r⁷');

console.log('\nOff-diagonal metrics');
const throwsOffDiagonal = fn => {
    try { fn(); } catch (e) { return /only diagonal metrics/.test(e.message); }
    return false;
};

// Kerr black hole in Boyer-Lindquist coordinates, M = 1, spin a = 0.5
const kerr = ([, radius, theta]) => {
    const a = 0.5;
    const s2 = sin(theta) ** 2;
    const sigma = radius ** 2 + a * a * (1 - s2);
    const delta = radius ** 2 - 2 * radius + a * a;
    const gtphi = 2 * a * radius * s2 / sigma;
    return [
        [1 - 2 * radius / sigma, 0, 0, gtphi],
        [0, -sigma / delta, 0, 0],
        [0, 0, -sigma, 0],
        [gtphi, 0, 0, -(radius ** 2 + a * a + 2 * a * a * radius * s2 / sigma) * s2]
    ];
};
const kerrGA = new SpacetimeManifoldGA(kerr);
assert(t, throwsOffDiagonal(() => kerrGA.connectionBivector(point)), 'Kerr: connectionBivector throws');
assert(t, throwsOffDiagonal(() => kerrGA.curvature2Form(point)), 'Kerr: curvature2Form throws');

const kerrSystem = new CT.TwoMetricSystem({ covariant: kerr }, new CT.MatterInducedMetric({}));
const kerrHamiltonian = new CT.EntropicGravityHamiltonian(M13, kerrSystem, { useGA: true });
assert(t, throwsOffDiagonal(() => kerrHamiltonian.evaluate(pt.coords)), 'Kerr: GA-mode Hamiltonian throws');

const kerrRicci = new ChristoffelSymbols(new SpacetimeMetric(kerr), 1e-3).ricciAt(point);
assertApprox(t, max(...kerrRicci.flat().map(abs)), 0, 1e-4, 'Kerr: ChristoffelSymbols works, Ricci tensor = 0');

const noisy = x => flatSpherical(x).map((row, i) => row.map((v, j) => (i === j ? v : 1e-16)));
assert(t, !throwsOffDiagonal(() => new SpacetimeManifoldGA(noisy).computeTetrad(point)), 'Rounding-level off-diagonal terms are accepted');

process.exit(summary(t));
