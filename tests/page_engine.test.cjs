'use strict';
// Regression tests for the web page engine (P57 validation lane). Run: node tests/page_engine.test.cjs
// Requirements: the page must refuse (throw) instead of returning finite numbers for (1) a disconnected network,
// (2) a row with se <= 0 (previously dropped silently), (3) a multi-arm study (rows of one study are correlated).
const fs = require('node:fs'); const path = require('node:path'); const vm = require('node:vm'); const assert = require('node:assert');
const html = fs.readFileSync(path.join(__dirname, '..', 'sheaf_nma.html'), 'utf8');
const el = () => ({ value: '', innerHTML: '', textContent: '', style: {}, classList: { add() {}, remove() {}, toggle() {}, contains() { return false; } },
  addEventListener() {}, getContext() { return new Proxy({}, { get: () => () => ({ addColorStop() {} }), set: () => true }); } });
const sb = { document: { getElementById: el, querySelectorAll: () => [], querySelector: () => null, addEventListener() {}, createElement: el,
  body: el(), documentElement: el() }, console: { log() {}, warn() {}, error() {} }, Math, JSON, Float64Array, Proxy, Error, isFinite, parseFloat,
  localStorage: { getItem: () => null, setItem() {} }, setTimeout() {}, requestAnimationFrame() {} };
sb.window = sb; const ctx = vm.createContext(sb);
const code = html.match(/<script>([\s\S]*?)<\/script>/)[1];
vm.runInContext(code + '\n;globalThis.__api={parseContrastCSV,buildNetwork,sheafAnalysis};', ctx);
const { parseContrastCSV, buildNetwork, sheafAnalysis } = sb.__api;
const run = csv => sheafAnalysis(buildNetwork(parseContrastCSV(csv)));
let failed = 0;
function t(name, fn) { try { fn(); console.log('ok   ' + name); } catch (e) { failed++; console.log('FAIL ' + name + ': ' + e.message); } }
t('disconnected network throws', () => assert.throws(() => run('study,treat1,treat2,effect,se\ns1,A,B,0.1,0.2\ns2,B,C,0.2,0.2\ns3,A,C,0.3,0.2\nt1,D,E,0.1,0.2')));
t('se = 0 row throws (not silently dropped)', () => assert.throws(() => run('study,treat1,treat2,effect,se\ns1,A,B,0.2,0.1\ns2,B,C,0.1,0\ns3,A,C,0.35,0.12')));
t('multi-arm study throws', () => assert.throws(() => run('study,treat1,treat2,effect,se\nm1,A,B,0.2,0.15\nm1,A,C,0.5,0.16\nm1,B,C,0.3,0.14\ns2,A,B,0.1,0.2')));
t('two-arm triangle still analysed', () => { const r = run('study,treat1,treat2,effect,se\ns1,A,B,0.2,0.1\ns2,B,C,0.1,0.1\ns3,A,C,0.35,0.12'); assert.ok(isFinite(r.gii)); });
console.log(failed ? `${failed} failed` : 'all passed'); process.exit(failed ? 1 : 0);
