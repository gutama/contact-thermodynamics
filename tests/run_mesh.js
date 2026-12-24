/**
 * Runs all tests in tests/mesh/.
 */

const { runSuite, testsIn } = require('./run-suite.js');

process.exit(runSuite('Mesh', testsIn('mesh')) ? 0 : 1);
