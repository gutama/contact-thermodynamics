/**
 * Geodesics, parallel transport and the covariant derivative, checked against
 * exact solutions on paths where the coordinate vectors change length.
 */

const {
    Sphere2D, Sphere3D, Torus2D, HyperbolicPlane, HyperbolicSpace3D,
    GAGeodesicSolver, GAParallelTransport, GACovariantDerivative
} = require('../../src');
const { dot } = require('../../src/utils.js');

let failed = 0;
function check(message, actual, expected, tolerance = 1e-7) {
    const error = Math.max(...[actual].flat().map((a, i) => Math.abs(a - [expected].flat()[i])));
    const ok = error < tolerance;  // false for NaN
    if (!ok) failed++;
    console.log(`${ok ? 'PASS' : 'FAIL'}: ${message} (error ${error.toExponential(1)})`);
}

const ambient = (manifold, x, v) => {
    const { frame } = manifold.frame(x);
    return frame[0].map((_, k) => v.reduce((sum, vi, i) => sum + vi * frame[i][k], 0));
};
const metricDot = (manifold, x, a, b) =>
    manifold.metric(x).reduce((sum, row, i) => sum + a[i] * dot(row, b), 0);

console.log('=== Geodesics ===');

// On a sphere of radius R a geodesic is the great circle p cos(st/R) + R v/s sin(st/R)
for (const [name, sphere, x0, v0] of [
    ['2-sphere', new Sphere2D(2), [1, 0.3], [0.5, 1]],
    ['3-sphere', new Sphere3D(1), [1, 0.8, 0.2], [0.3, -0.5, 0.7]]
]) {
    const solver = new GAGeodesicSolver(sphere);
    const solution = solver.solve(x0, v0, 1.5);
    const p = sphere.embedding(x0);
    const v = ambient(sphere, x0, v0);
    const s = Math.sqrt(dot(v, v));
    const angle = s * 1.5 / sphere.R;
    check(`${name}: great circle`, sphere.embedding(solution.x.at(-1)),
        p.map((pk, k) => pk * Math.cos(angle) + sphere.R * v[k] / s * Math.sin(angle)));
    check(`${name}: constant speed`, solver.verifyArcLengthPreservation(solution).maxDeviation, 0);
}

// In the upper half space, (tanh t, sech t) is a geodesic of unit speed
for (const [name, manifold, pad] of [
    ['hyperbolic plane', new HyperbolicPlane(), []],
    ['hyperbolic space', new HyperbolicSpace3D(), [0]]
]) {
    const { x } = new GAGeodesicSolver(manifold).solve([0, ...pad, 1], [1, ...pad, 0], 1.5);
    check(`${name}: half circle`, x.at(-1), [Math.tanh(1.5), ...pad, 1 / Math.cosh(1.5)]);
}

// Clairaut: the angular momentum about the axis is conserved on a torus
{
    const torus = new Torus2D(2, 1);
    const { x, v } = new GAGeodesicSolver(torus).solve([0.4, 0], [0.7, 0.3], 3);
    const momentum = i => (2 + Math.cos(x[i][0])) ** 2 * v[i][1];
    check('torus: angular momentum', momentum(x.length - 1), momentum(0));
}

console.log('\n=== Parallel transport ===');
{
    const sphere = new Sphere2D(1);
    const transport = new GAParallelTransport(sphere);

    // Along a meridian the unit vector e_φ / sin θ is parallel
    check('e_φ along a meridian', transport.transport(t => [1 + t, 0], [0, 1], 0, 0.4),
        [0, Math.sin(1) / Math.sin(1.4)]);

    // The holonomy is the enclosed area
    check('holonomy of a latitude circle',
        transport.holonomyAngle(t => [0.8, 2 * Math.PI * t], [1, 0]), 2 * Math.PI * (1 - Math.cos(0.8)));

    // A smooth loop that crosses latitudes, with area ∮ (1 - cos θ) dφ
    const loop = t => [1 + 0.4 * Math.cos(2 * Math.PI * t), 0.5 * Math.sin(2 * Math.PI * t)];
    const n = 1000;
    let area = 0;
    for (let i = 0; i < n; i++) {
        area += (1 - Math.cos(loop(i / n)[0])) * Math.PI * Math.cos(2 * Math.PI * i / n) / n;
    }
    check('holonomy of a loop across latitudes', transport.holonomyAngle(loop, [1, 0.5]), area, 1e-6);

    // Lengths and angles are kept along a geodesic, whose velocity is itself parallel
    for (const [name, manifold, x0, v0, w0] of [
        ['sphere', sphere, [1, 0], [0.5, 1], [0.3, -0.8]],
        ['hyperbolic space', new HyperbolicSpace3D(), [0, 0, 2], [1, 0.5, 0.8], [0.4, -1, 0.2]]
    ]) {
        const geodesic = new GAGeodesicSolver(manifold).solve(x0, v0, 1);
        const along = w => new GAParallelTransport(manifold)
            .transportAlongGeodesic(geodesic, w).vectors.at(-1);
        const [x1, v1, w1] = [geodesic.x.at(-1), geodesic.v.at(-1), along(w0)];
        check(`${name}: velocity stays parallel along a geodesic`, along(v0), v1);
        check(`${name}: length and angle to the geodesic are kept`,
            [metricDot(manifold, x1, w1, w1), metricDot(manifold, x1, w1, v1)],
            [metricDot(manifold, x0, w0, w0), metricDot(manifold, x0, w0, v0)]);
    }
}

console.log('\n=== Covariant derivative ===');
{
    const derivative = new GACovariantDerivative(new Sphere2D(1));
    const cot = 1 / Math.tan(1);
    check('∇_θ e_φ = cot θ e_φ', derivative.vectorDerivative(() => [0, 1], [1, 0], [1, 0]), [0, cot]);
    check('∇_φ e_φ = -sin θ cos θ e_θ', derivative.vectorDerivative(() => [0, 1], [1, 0], [0, 1]),
        [-Math.sin(1) * Math.cos(1), 0]);
    check('parallel field e_φ / sin θ',
        derivative.vectorDerivative(([theta]) => [0, 1 / Math.sin(theta)], [1, 0], [1, 0]), [0, 0]);
    check('selfDerivative', derivative.selfDerivative([1, 0], [0.5, 1]),
        [-Math.sin(1) * Math.cos(1), 2 * cot * 0.5]);
}

console.log(`\n${failed === 0 ? 'ALL TESTS PASSED' : `${failed} TESTS FAILED`}`);
process.exit(failed === 0 ? 0 : 1);
