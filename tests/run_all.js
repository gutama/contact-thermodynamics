/**
 * Master test runner: runs every test suite in the repository.
 */

const { runSuite, testsIn } = require('./run-suite.js');

const suites = {
    'Core': ['tests/test.js', 'tests/test_number_systems.js'],
    'Geometry': [
        ...testsIn('geometry'),
        'tests/test_riemannian_3d.js',
        'tests/test_riemannian_discrete.js',
        'tests/verify-spacetime-ga.js'
    ],
    'Mesh': [...testsIn('mesh'), 'tests/verify-entropic-flow.js'],
    'PDE': testsIn('pde'),
    'Contact': testsIn('contact'),
    'Pilot-Wave': ['tests/test_pilot_wave.js', 'tests/test_ga_pilot_wave.js', 'tests/test_known_solutions.js'],
    'Gravity': ['tests/test_entropic_gravity.js', ...testsIn('g2-black-hole-remnant')],
    'Namespaced Imports': ['tests/test_namespaced_imports.js'],
    'Root Shims': ['tests/test_root_shims.js'],
    'Types': ['tests/test_types.js'],
    'Browser Bundle': ['tests/test_browser_bundle.js']
};

const failed = Object.keys(suites).filter(name => !runSuite(name, suites[name]));
const passed = Object.keys(suites).length - failed.length;

console.log(`\nFINAL: ${passed} suites passed, ${failed.length} failed`);
if (failed.length > 0) console.log(`Failed suites: ${failed.join(', ')}`);

process.exit(failed.length > 0 ? 1 : 0);
