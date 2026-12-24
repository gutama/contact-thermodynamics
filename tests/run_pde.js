/**
 * Runs all tests in tests/pde/.
 */

const { runSuite, testsIn } = require('./run-suite.js');

process.exit(runSuite('PDE', testsIn('pde')) ? 0 : 1);
