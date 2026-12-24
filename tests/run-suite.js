/**
 * Shared helpers for the test runners.
 *
 * Each test file is a standalone script that signals failure through its exit
 * code, so it runs in its own Node process.
 */

const { spawnSync } = require('child_process');
const path = require('path');
const fs = require('fs');

const ROOT = path.join(__dirname, '..');
const RULE = '='.repeat(40);

/** List the test scripts in tests/<dir>, relative to the repository root. */
function testsIn(dir) {
    return fs.readdirSync(path.join(__dirname, dir))
        .filter(f => f.endsWith('.js'))
        .sort()
        .map(f => path.join('tests', dir, f));
}

/**
 * Run every file, even after a failure, and print a summary.
 * @param {string} name - Suite name
 * @param {string[]} files - Test scripts, relative to the repository root
 * @returns {boolean} true if every file passed
 */
function runSuite(name, files) {
    console.log(`\n${RULE}\n  ${name.toUpperCase()} TEST SUITE\n${RULE}`);

    const failures = [];
    for (const file of files) {
        console.log(`\n--- Running: ${path.basename(file)} ---\n`);
        const { status } = spawnSync(process.execPath, [file], { stdio: 'inherit', cwd: ROOT });
        if (status !== 0) failures.push(file);
    }

    console.log(`\n${RULE}\n  RESULTS: ${files.length - failures.length} passed, ${failures.length} failed`);
    for (const file of failures) console.log(`  FAILED: ${file}`);
    console.log(RULE);

    return failures.length === 0;
}

module.exports = { runSuite, testsIn };
