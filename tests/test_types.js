/**
 * Type Definition Test
 *
 * Checks the .d.ts files against the code they describe:
 * - they compile in strict mode
 * - they declare exactly what the root and each module export
 * - every class declares its public methods, fields and static members, and
 *   nothing that does not exist
 * - parameters have the names used in the code, and those with a default value
 *   are optional
 *
 * Types of parameters and results are not checked.
 */

const path = require('path');
const ts = require('typescript');
const CT = require('../src/index.js');

const { SymbolFlags } = ts;
const TYPES = path.join(__dirname, '../src/index.d.ts');

const problems = [];
const isClass = value => typeof value === 'function' && /^class\b/.test(String(value));
const isPublic = name => !name.startsWith('_');

// ----- Types -----

const program = ts.createProgram([TYPES], {
    strict: true,
    noEmit: true,
    target: ts.ScriptTarget.ES2020,
    module: ts.ModuleKind.CommonJS,
    moduleResolution: ts.ModuleResolutionKind.Node10,
    types: []
});
const checker = program.getTypeChecker();
for (const diagnostic of ts.getPreEmitDiagnostics(program)) {
    const file = diagnostic.file ? path.basename(path.dirname(diagnostic.file.fileName)) : '';
    problems.push(`${file}: ${ts.flattenDiagnosticMessageText(diagnostic.messageText, '\n')}`);
}

const resolve = symbol =>
    symbol.flags & SymbolFlags.Alias ? checker.getAliasedSymbol(symbol) : symbol;

function exportedValues(moduleSymbol) {
    const symbols = checker.getExportsOfModule(moduleSymbol).map(s => [s.name, resolve(s)]);
    return new Map(symbols.filter(([, s]) => s.flags & SymbolFlags.Value));
}

/** [name, optional] of each parameter, for every overload */
function declaredParams(signatures) {
    return signatures.map(signature => signature.parameters.map(({ name, valueDeclaration: d }) =>
        [name, Boolean(d.questionToken || d.dotDotDotToken)]));
}

// ----- Code -----

function parse(source) {
    return ts.createSourceFile('source.js', source, ts.ScriptTarget.ES2022, true, ts.ScriptKind.JS);
}

/** [name, optional] of each parameter; null for a class without a constructor */
function actualParams(fn) {
    const wrapped = isClass(fn) ? `(${fn})` : `({ f: ${fn} })`;
    const method = `({ ${fn} })`;
    const isValid = source => parse(source).parseDiagnostics.length === 0;
    let node = parse(isValid(wrapped) ? wrapped : method).statements[0].expression.expression;
    if (isClass(fn)) {
        node = node.members.find(ts.isConstructorDeclaration);
        if (!node) return null;
    } else {
        node = node.properties[0];
        node = node.initializer || node;
    }
    return node.parameters.map(p =>
        [p.name.getText(), Boolean(p.initializer || p.dotDotDotToken)]);
}

/** Names assigned as `this.name = ...` anywhere in a class */
function actualFields(cls) {
    const fields = new Set();
    (function visit(node) {
        if (ts.isBinaryExpression(node) && node.operatorToken.kind === ts.SyntaxKind.EqualsToken &&
            ts.isPropertyAccessExpression(node.left) &&
            node.left.expression.kind === ts.SyntaxKind.ThisKeyword) {
            fields.add(node.left.name.text);
        }
        ts.forEachChild(node, visit);
    })(parse(`(${cls})`));
    return fields;
}

// ----- Comparison -----

function compareNames(where, actual, declared) {
    for (const name of actual) {
        if (isPublic(name) && !declared.has(name)) problems.push(`${where}.${name} has no type`);
    }
    for (const name of declared) {
        if (!actual.has(name)) problems.push(`${where}.${name} has a type but does not exist`);
    }
}

function compareParams(where, fn, signatures) {
    const actual = actualParams(fn);
    if (!actual) return;
    // Code may treat a parameter without a default as optional, so only the
    // opposite is an error
    const matches = declaredParams(signatures).some(params =>
        params.length === actual.length &&
        params.every(([name, optional], i) => name === actual[i][0] && (optional || !actual[i][1])));
    if (!matches) {
        const names = actual.map(([name, optional]) => name + (optional ? '?' : ''));
        problems.push(`${where}(${names.join(', ')}) has different parameters in its type`);
    }
}

function compareClass(where, cls, symbol) {
    const instance = checker.getDeclaredTypeOfSymbol(symbol);
    const statics = checker.getTypeOfSymbol(symbol);

    const methods = new Map();
    const members = new Set();
    for (let c = cls; isClass(c); c = Object.getPrototypeOf(c)) {
        for (const [name, property] of Object.entries(Object.getOwnPropertyDescriptors(c.prototype))) {
            if (name === 'constructor') continue;
            members.add(name);
            if (property.value && !methods.has(name)) methods.set(name, property.value);
        }
        actualFields(c).forEach(name => members.add(name));
    }
    // toString is on every object, so its type may be left out
    const declared = new Set(instance.getProperties().map(p => p.name));
    if (members.has('toString')) declared.add('toString');
    compareNames(where, members, declared);

    compareParams(`new ${where}`, cls, statics.getConstructSignatures());
    for (const [name, method] of methods) {
        const property = instance.getProperty(name);
        if (property) {
            compareParams(`${where}.${name}`, method, checker.getTypeOfSymbol(property).getCallSignatures());
        }
    }

    const staticNames = new Set();
    for (let c = cls; isClass(c); c = Object.getPrototypeOf(c)) {
        for (const name of Object.getOwnPropertyNames(c)) {
            if (!['length', 'name', 'prototype'].includes(name)) staticNames.add(name);
        }
    }
    const declaredStatics = statics.getProperties().filter(p => p.name !== 'prototype');
    compareNames(`static ${where}`, staticNames, new Set(declaredStatics.map(p => p.name)));
    for (const property of declaredStatics) {
        if (typeof cls[property.name] === 'function') {
            compareParams(`static ${where}.${property.name}`, cls[property.name],
                checker.getTypeOfSymbol(property).getCallSignatures());
        }
    }
}

function compareValue(where, value, symbol) {
    if (isClass(value)) {
        if (symbol.flags & SymbolFlags.Class) compareClass(where, value, symbol);
        else problems.push(`${where} is a class but its type is not`);
        return;
    }
    const type = checker.getTypeOfSymbol(symbol);
    if (typeof value === 'function') {
        compareParams(where, value, type.getCallSignatures());
    } else if (value && Object.getPrototypeOf(value) === Object.prototype) {
        const properties = new Map(type.getProperties().map(p => [p.name, p]));
        compareObject(where, value, properties);
    }
}

function compareObject(where, object, declared) {
    compareNames(where, new Set(Object.keys(object)), new Set(declared.keys()));
    for (const [name, symbol] of declared) {
        if (name in object) compareValue(`${where}.${name}`, object[name], symbol);
    }
}

const root = checker.getSymbolAtLocation(program.getSourceFile(TYPES));
const rootExports = exportedValues(root);
const namespaces = ['algebra', 'geometry', 'calculus', 'contact', 'physics'];

compareNames('CT', new Set(Object.keys(CT)), new Set(rootExports.keys()));
for (const [name, symbol] of rootExports) {
    if (namespaces.includes(name)) compareObject(`CT.${name}`, CT[name], exportedValues(symbol));
    else if (name in CT) compareValue(`CT.${name}`, CT[name], symbol);
}

problems.forEach(problem => console.error(`FAIL: ${problem}`));
if (problems.length > 0) process.exit(1);
console.log(`PASS: types match all ${rootExports.size} root exports and the ${namespaces.length} modules`);
