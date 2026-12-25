/**
 * Sphere Holonomy Test
 * 
 * Verifies parallel transport holonomy around latitude circles.
 * For a latitude loop at colatitude θ, the holonomy angle is 2π(1 - cos θ).
 * This is a consequence of the Gauss-Bonnet theorem.
 */

const { Sphere2D, GAParallelTransport } = require('../../src');
const { abs, PI, cos } = Math;

function assertEqual(actual, expected, tolerance, message) {
    const diff = abs(actual - expected);
    if (diff > tolerance) {
        console.error(`FAIL: ${message}`);
        console.error(`  Expected: ${expected.toFixed(6)}`);
        console.error(`  Actual: ${actual.toFixed(6)}`);
        console.error(`  Difference: ${diff.toFixed(6)}`);
        return false;
    }
    console.log(`PASS: ${message}`);
    return true;
}

/** Transport a vector around the latitude circle at colatitude theta. */
function transportAround(sphere, theta) {
    return new GAParallelTransport(sphere).verifyGaussBonnet(
        t => [theta, 2 * PI * t], 2 * PI * (1 - cos(theta)), [1, 0]);
}

function testSphereHolonomy() {
    console.log('=== Sphere Holonomy Test: 2π(1 - cos θ) ===\n');

    let passed = true;
    const R = 1.0;
    const sphere = new Sphere2D(R);

    // Test at various latitudes
    const testCases = [
        { theta: PI / 6, desc: 'θ = 30°' },
        { theta: PI / 4, desc: 'θ = 45°' },
        { theta: PI / 3, desc: 'θ = 60°' },
        { theta: PI / 2, desc: 'θ = 90° (equator)' },
        { theta: 2 * PI / 3, desc: 'θ = 120°' }
    ];

    for (const { theta, desc } of testCases) {
        const { computed, expected, error } = transportAround(sphere, theta);

        console.log(`\n${desc}:`);
        console.log(`  Expected: ${expected.toFixed(6)} rad (modulo 2π)`);
        console.log(`  Computed: ${computed.toFixed(6)} rad`);

        passed &= assertEqual(error, 0, 1e-6, `Holonomy at ${desc}`);
    }

    // Special cases
    console.log('\n--- Special Cases ---');

    // A small circle around the pole encloses almost no curvature
    passed &= assertEqual(transportAround(sphere, 0.01).computed, 0, 0.001, 'Near pole, holonomy → 0');

    // At the equator the holonomy is 2π, a full turn
    passed &= assertEqual(transportAround(sphere, PI / 2).computed, 0, 1e-6, 'At equator, a full turn');

    // The holonomy does not depend on the radius
    passed &= assertEqual(transportAround(new Sphere2D(3), 1).error, 0, 1e-6, 'Radius 3');

    // A wrong expected value is reported as an error
    const wrong = new GAParallelTransport(sphere).verifyGaussBonnet(t => [1, 2 * PI * t], 1, [1, 0]);
    passed &= assertEqual(wrong.error, 2 * PI * (1 - cos(1)) - 1, 1e-6, 'Wrong expectation is detected');

    return passed;
}

// Run test
const passed = testSphereHolonomy();
console.log(`\n${passed ? 'ALL TESTS PASSED' : 'SOME TESTS FAILED'}`);
process.exit(passed ? 0 : 1);
