/**
 * Builds dist/contact-thermodynamics.js, the whole library as one browser script.
 * It defines the global `ExtendedThermodynamics`, the same API as src/index.js.
 *
 * Run it with `npm run build`. The file is committed, so that pages and the
 * demos work without a build; tests/test_browser_bundle.js checks it is current.
 */

const fs = require('fs');
const path = require('path');
const esbuild = require('esbuild');

const root = path.join(__dirname, '..');
const outfile = path.join(root, 'dist', 'contact-thermodynamics.js');

/** Returns the bundle as text. */
function bundle() {
    const { version, license } = require('../package.json');
    const result = esbuild.buildSync({
        absWorkingDir: root,
        entryPoints: ['src/index.js'],
        bundle: true,
        write: false,
        format: 'iife',
        globalName: 'ExtendedThermodynamics',
        charset: 'utf8',
        target: 'es2020',
        // Modules must not register themselves with an AMD loader on the page
        define: { define: 'undefined' },
        banner: {
            js: `/* contact-thermodynamics ${version} | ${license} license\n` +
                ' * Generated from src/ by `npm run build`. Do not edit. */'
        }
    });
    return result.outputFiles[0].text;
}

if (require.main === module) {
    const text = bundle();
    fs.mkdirSync(path.dirname(outfile), { recursive: true });
    fs.writeFileSync(outfile, text);
    console.log(`${path.relative(root, outfile)}: ${(text.length / 1024).toFixed(0)} kB`);
}

module.exports = { bundle, outfile };
