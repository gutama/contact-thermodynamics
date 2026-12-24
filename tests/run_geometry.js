/**
 * Runs all tests in tests/geometry/.
 */

const { runSuite, testsIn } = require('./run-suite.js');

process.exit(runSuite('Geometry', testsIn('geometry')) ? 0 : 1);
