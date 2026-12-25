/**
 * Checks dist/contact-thermodynamics.js: it is up to date with src/, and in a
 * page, without require or module, it gives the same API as src/index.js.
 */

const fs = require('fs');
const vm = require('vm');
const { bundle, outfile } = require('../scripts/build-browser.js');
const CT = require('../src');

let failed = 0;
function check(ok, message) {
    console.log(`${ok ? 'PASS' : 'FAIL'}: ${message}`);
    if (!ok) failed++;
}

const text = fs.readFileSync(outfile, 'utf8');
check(text === bundle(), 'The bundle is up to date (if not, run `npm run build`)');

// A page with an AMD loader, which the bundle must leave alone
const page = vm.createContext({ console });
let defined = 0;
page.window = page;
page.define = Object.assign(() => { defined++; }, { amd: {} });
vm.runInContext(text, page);
const browser = vm.runInContext('ExtendedThermodynamics', page);

const names = api => Object.keys(api).sort().join();
check(names(browser) === names(CT), `Same ${Object.keys(CT).length} exports as src/index.js`);
for (const key of ['algebra', 'geometry', 'calculus', 'contact', 'physics']) {
    check(names(browser[key]) === names(CT[key]), `Same exports in ${key}`);
}
check(defined === 0, 'Does not call an AMD loader');

// One calculation in each module, compared with Node
const calculations = {
    algebra: api => new api.algebra.Algebra(3, 0).e(1).mul(new api.algebra.Algebra(3, 0).e(2)).toString(),
    geometry: api => new api.GAGeodesicSolver(new api.Sphere2D(1)).solve([1, 0], [0.5, 1], 1).x[100],
    calculus: api => [...api.TriangleMesh.createIcosahedron(1).vertices],
    contact: api => api.grandManifold().physicalPoint(1, 0, 0, 0, 0, 1, 0.5, 0, 0, 1, 0, 1, 0).coords,
    physics: api => {
        const sphere = new api.CurvedSpacePilotWave(null, new api.Sphere3D(1));
        const { frame } = sphere.manifold.frame([1, 1, 0]);
        const plane = api.geometry.Bivector4D.fromWedge(frame[0], frame[1]);
        return sphere.parallelTransport(plane, [1, 1, 0], [0, 0, 1]).toArray();
    }
};
for (const [name, calculate] of Object.entries(calculations)) {
    const expected = JSON.stringify(calculate(CT));
    check(expected !== undefined && JSON.stringify(calculate(browser)) === expected, `Same result: ${name}`);
}

console.log(`\n${failed === 0 ? 'ALL TESTS PASSED' : `${failed} TESTS FAILED`}`);
process.exit(failed === 0 ? 0 : 1);
