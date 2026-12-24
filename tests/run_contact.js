/**
 * Runs all tests in tests/contact/.
 */

const { runSuite, testsIn } = require('./run-suite.js');

process.exit(runSuite('Contact', testsIn('contact')) ? 0 : 1);
