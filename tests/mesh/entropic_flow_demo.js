/**
 * Entropic Flow Demo Test
 *
 * Checks examples/entropic-flow-demo.html without a browser:
 * - every script the page references exists, and they load in page order
 * - every element id the page's code uses is on the page
 * - the simulation behind it (examples/entropic-flow-sim.js) behaves as the
 *   page describes
 */

const fs = require('fs');
const path = require('path');
const vm = require('vm');
const { EntropicFlowSimulation, BlackHole } = require('../../examples/entropic-flow-sim.js');

const EXAMPLES = path.join(__dirname, '../../examples');
const { PI, abs, max, hypot } = Math;

let failed = 0;
function check(condition, message, detail = '') {
    console.log(`${condition ? 'PASS' : 'FAIL'}: ${message}${detail ? ` (${detail})` : ''}`);
    if (!condition) failed++;
}

function run(sim, duration) {
    for (let t = 0; t < duration - 1e-9; t += 0.1) sim.step(0.1);
}

function distanceToHole(sim, particle) {
    const hole = sim.holePosition;
    return hypot(...particle.position.map((x, i) => x - hole[i]));
}

// ----- The page -----

const html = fs.readFileSync(path.join(EXAMPLES, 'entropic-flow-demo.html'), 'utf8');
const scripts = [...html.matchAll(/<script src="([^":]+)"><\/script>/g)].map(m => m[1]);
check(scripts.length > 0, 'page loads local scripts', `${scripts.length} found`);

// As in a browser: classic scripts sharing one global, without require or module
const page = { console };
page.window = page;
vm.createContext(page);
for (const src of scripts) {
    let error = null;
    try {
        vm.runInContext(fs.readFileSync(path.join(EXAMPLES, src), 'utf8'), page, { filename: src });
    } catch (e) {
        error = e;
    }
    check(!error, `${src} loads`, error ? error.message : '');
}
const pageVertices = vm.runInContext('new EntropicFlowSim.EntropicFlowSimulation().mesh.nVertices', page);
check(pageVertices === 642, 'simulation starts from the page scripts');

const usedIds = [...html.matchAll(/(?:byId|onClick|onSlider)\('(\w+)'(?:, '(\w+)')?/g)]
    .flatMap(m => [m[1], m[2]])
    .filter(Boolean);
const missing = usedIds.filter(id => !html.includes(`id="${id}"`));
check(usedIds.length > 20 && missing.length === 0, 'every element the code uses is on the page', missing.join(', '));

// ----- The simulation -----

{
    const { mesh } = new EntropicFlowSimulation();
    const edges = 1.5 * mesh.nFaces;
    check(mesh.nVertices - edges + mesh.nFaces === 2, 'mesh is a closed sphere (χ = 2)');
}

{
    const hole = new BlackHole(10);
    check(abs(hole.temperature - 1 / (80 * PI)) < 1e-15 && abs(hole.entropy - 400 * PI) < 1e-9,
        'T = 1/(8πM) and S = 4πM²');
    hole.evaporate(0.01, 10);
    check(abs(hole.M ** 3 - 700) < 1e-9, 'evaporation follows M³ = M0³ (1 - 3 rate t)');
    hole.evaporate(0.01, 30);
    check(hole.M === 0, 'hole is gone after t = 1 / (3 rate)');
}

{
    const sim = new EntropicFlowSimulation({ mode: 'static' });
    const inside = sim.addOrbitingParticle(0.85 * sim.ringRadius, 1, 0);
    const outside = sim.addOrbitingParticle(1.3 * sim.ringRadius, 1, 0);
    const startDistance = distanceToHole(sim, outside);
    run(sim, 10);
    check(!inside.alive, 'particle inside the ring falls into the hole');
    check(outside.alive && distanceToHole(sim, outside) > startDistance + 0.1,
        'particle outside the ring is pushed away');
    check(abs(hypot(...outside.position) - sim.radius) < 1e-12, 'particle stays on the sphere');

    sim.reset();
    check(sim.time === 0 && sim.aliveCount() === 2 && distanceToHole(sim, outside) === startDistance,
        'reset brings every particle back to its start');
}

{
    const sim = new EntropicFlowSimulation({ mode: 'flrw' });
    const particle = sim.addParticle([1, 0, 0], [0, 0.1, 0]);
    run(sim, 20);
    const expected = 0.1 / sim.scaleFactor ** 2;
    const speed = hypot(...particle.velocity);
    check(max(...sim.potential.map(abs)) < 1e-9, 'no force in the FLRW universe');
    check(abs(speed - expected) < 1e-3 * expected, 'comoving speed falls as 1/a²', speed.toFixed(5));
}

if (failed > 0) {
    console.error(`${failed} check(s) failed`);
    process.exit(1);
}
