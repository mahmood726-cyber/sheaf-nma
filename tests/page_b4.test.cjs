'use strict';
// [B4] regression tests for the web page engine (sheaf_nma.html), run in Node: node tests/page_b4.test.cjs
// Reference values: tests/r_reference/netmeta_reference.json (netmeta, written by tests/r_reference/netmeta_reference.R).
// Requirements tested (not current behaviour):
//  1. the page reports its statistic as a Q with df, and that Q equals netmeta's between-designs Q
//     (after the page pools rows by treatment pair, which for two-arm studies is pooling by design);
//  2. the page does not call that statistic a "Global Inconsistency Index";
//  3. the CSV parser respects quoted fields ("Smith, 2001" is one study label, not two columns);
//  4. a negative SE is refused, not silently dropped;
//  5. the built-in example is either the Hasselblad 1998 smoking-cessation data or is not labelled as such.
const fs = require('node:fs'); const path = require('node:path'); const vm = require('node:vm'); const assert = require('node:assert');
const ROOT = path.join(__dirname, '..');
const html = fs.readFileSync(path.join(ROOT, 'sheaf_nma.html'), 'utf8');
const REF = JSON.parse(fs.readFileSync(path.join(__dirname, 'r_reference', 'netmeta_reference.json'), 'utf8'));
const el = () => ({ value: '', innerHTML: '', textContent: '', style: {}, classList: { add() {}, remove() {}, toggle() {}, contains() { return false; } },
  addEventListener() {}, setAttribute() {}, getContext() { return new Proxy({}, { get: () => () => ({ addColorStop() {} }), set: () => true }); } });
const sb = { document: { getElementById: el, querySelectorAll: () => [], querySelector: () => null, addEventListener() {}, createElement: el,
  body: el(), documentElement: el() }, console: { log() {}, warn() {}, error() {} }, Math, JSON, Float64Array, Proxy, Error, isFinite, parseFloat,
  localStorage: { getItem: () => null, setItem() {} }, setTimeout() {}, requestAnimationFrame() {} };
sb.window = sb; const ctx = vm.createContext(sb);
const code = html.match(/<script>([\s\S]*?)<\/script>/)[1];
vm.runInContext(code + '\n;globalThis.__api={parseContrastCSV,buildNetwork,sheafAnalysis,getSmokingData,contrastsToCSV};', ctx);
const api = sb.__api;
const runCsv = csv => api.sheafAnalysis(api.buildNetwork(api.parseContrastCSV(csv)));
const fixture = name => fs.readFileSync(path.join(__dirname, 'fixtures', name + '.csv'), 'utf8');
const close = (a, b) => Math.abs(a - b) <= 1e-8 * Math.max(1, Math.abs(b));

let failed = 0, passed = 0;
function t(name, fn) { try { fn(); passed++; console.log('ok   ' + name); } catch (e) { failed++; console.log('FAIL ' + name + ': ' + e.message); } }

for (const name of Object.keys(REF.networks).sort()) {
  const ref = REF.networks[name];
  t(`${name}: page Q equals netmeta between-designs Q (${ref.between_q.toFixed(6)}, df ${ref.between_df})`, () => {
    const r = runCsv(fixture(name));
    assert.ok(typeof r.q === 'number', 'result has no numeric q (got ' + r.q + ')');
    assert.ok(close(r.q, ref.between_q), `q ${r.q} != ${ref.between_q}`);
    assert.strictEqual(r.qDf, ref.between_df);
  });
}

t('page does not label its statistic "Global Inconsistency Index"', () => {
  const hits = html.split('\n').map((l, i) => [i + 1, l]).filter(([, l]) => /Global Inconsistency Index/.test(l));
  assert.strictEqual(hits.length, 0, 'lines: ' + hits.map(([n]) => n).join(', '));
});

t('quoted CSV field containing a comma stays one field', () => {
  const rows = api.parseContrastCSV('study,treat1,treat2,effect,se\n"Smith, 2001",A,B,0.2,0.1\n"Jones ""J"", 2003",B,C,0.1,0.1\nLee 2004,A,C,0.35,0.12');
  assert.strictEqual(rows.length, 3, 'rows: ' + JSON.stringify(rows));
  assert.strictEqual(rows[0].study, 'Smith, 2001');
  assert.strictEqual(rows[0].treat1, 'A');
  assert.strictEqual(rows[0].effect, 0.2);
  assert.strictEqual(rows[1].study, 'Jones "J", 2003');
});

t('contrastsToCSV output round-trips a study label with a comma', () => {
  const csv = api.contrastsToCSV([{ study: 'Smith, 2001', treat1: 'A', treat2: 'B', effect: 0.2, se: 0.1 }]);
  const back = api.parseContrastCSV(csv);
  assert.strictEqual(back.length, 1);
  assert.strictEqual(back[0].study, 'Smith, 2001');
});

t('negative SE row is refused (not silently dropped)', () => {
  assert.throws(() => runCsv('study,treat1,treat2,effect,se\ns1,A,B,0.2,0.1\ns2,B,C,0.1,-0.1\ns3,A,C,0.35,0.12'), /se/i);
});

t('built-in example labelled "Hasselblad" is the Hasselblad (netmeta smokingcessation) data', () => {
  const m = html.match(/<option value="smoking">([^<]*)<\/option>/);
  assert.ok(m, 'no smoking option');
  if (!/Hasselblad/i.test(m[1])) return; // not claimed: nothing to check
  const ex = api.getSmokingData(); const S = REF.smokingcessation;
  assert.strictEqual(ex.length, S.n_rows, `example has ${ex.length} rows, Hasselblad has ${S.n_rows} (${S.n_studies} studies, ${S.n_multiarm_studies} three-arm)`);
});

console.log(failed ? `${failed} failed, ${passed} passed` : `all ${passed} passed`); process.exit(failed ? 1 : 0);
