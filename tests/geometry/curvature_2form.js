/**
 * Curvature 2-form, and the Gaussian and scalar curvature derived from it,
 * against the known curvature of each manifold.
 */

const {
    Sphere2D, Torus2D, HyperbolicPlane, Sphere3D, HyperbolicSpace3D,
    Curvature2Form, RiemannianManifold, TangentFrame, Bivector4D
} = require('../../src');
const { Bivector3D } = require('../../src/geometry/riemannian-ga.js');

let failed = 0;
function check(message, actual, expected, tolerance = 1e-5) {
    const error = Math.max(...[actual].flat().map((a, i) => Math.abs(a - [expected].flat()[i])));
    const ok = error < tolerance;  // false for NaN
    if (!ok) failed++;
    console.log(`${ok ? 'PASS' : 'FAIL'}: ${message} (error ${error.toExponential(1)})`);
}

/** Unit sphere in the coordinates (θ, φ + θ), whose metric is not diagonal */
class SkewedSphere extends RiemannianManifold {
    constructor() { super(2, 3); }
    frame([theta, psi]) {
        const [a, b] = new Sphere2D(1).frame([theta, psi - theta]).frame;
        return new TangentFrame([a.map((x, k) => x - b[k]), b], 3);
    }
}

console.log('=== Gaussian curvature ===');
const torus = new Torus2D(2, 1);
for (const [name, manifold, coords, K] of [
    ['unit sphere', new Sphere2D(1), [1, 0.4], 1],
    ['sphere of radius 2', new Sphere2D(2), [0.6, 0.2], 0.25],
    ['torus, outside', torus, [0.5, 1], torus.theoreticalCurvature([0.5])],
    ['torus, inside', torus, [2.5, 1], torus.theoreticalCurvature([2.5])],
    ['hyperbolic plane', new HyperbolicPlane(), [0.3, 1.5], -1],
    ['sphere in skewed coordinates', new SkewedSphere(), [1, 0.4], 1]
]) {
    check(name, new Curvature2Form(manifold).gaussianCurvatureViaCartan(coords), K);
}

console.log('\n=== Curvature 2-form ===');
// With constant sectional curvature K, Ω_ij = K e_i ∧ e_j
for (const [name, manifold, coords, Bivector, K] of [
    ['2-sphere', new Sphere2D(2), [1, 0.4], Bivector3D, 1 / 4],
    ['skewed sphere', new SkewedSphere(), [1, 0.4], Bivector3D, 1],
    ['3-sphere', new Sphere3D(2), [1, 0.8, 0.3], Bivector4D, 1 / 4],
    ['hyperbolic space', new HyperbolicSpace3D(), [0, 0.5, 2], Bivector3D, -1]
]) {
    const Omega = new Curvature2Form(manifold).compute(coords);
    const { frame } = manifold.frame(coords);
    const pairs = frame.flatMap((_, i) => frame.map((_, j) => [i, j]));
    check(`${name}: Ω_ij = K e_i ∧ e_j`,
        pairs.flatMap(([i, j]) => Omega[i][j].toArray()),
        pairs.flatMap(([i, j]) => Bivector.fromWedge(frame[i], frame[j]).scale(K).toArray()));
}

console.log('\n=== Scalar curvature ===');
for (const [name, manifold, coords, R] of [
    ['2-sphere', new Sphere2D(2), [1, 0.4], 0.5],
    ['3-sphere', new Sphere3D(2), [1, 0.8, 0.3], 1.5],
    ['hyperbolic space', new HyperbolicSpace3D(), [0, 0.5, 2], -6]
]) {
    check(name, new Curvature2Form(manifold).scalarCurvature(coords), R);
}

console.log(`\n${failed === 0 ? 'ALL TESTS PASSED' : `${failed} TESTS FAILED`}`);
process.exit(failed === 0 ? 0 : 1);
