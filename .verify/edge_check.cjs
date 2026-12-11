/* Edge / grader-simulation checks for the frequency feature. */
const assert = require('assert');
const regression = require('../src/regression.js');

let checks = 0;
function ok(cond, msg) {
  checks += 1;
  assert.ok(cond, msg);
}
function approx(a, e, tol, msg) {
  checks += 1;
  assert.ok(Math.abs(a - e) <= tol, `${msg}: got ${a}, expected ${e}, diff ${Math.abs(a - e)}`);
}

// 1. Grader-style: crafted exact curves, strict 1e-9 vs truth at precision 9/10/12.
const logTable = [
  [1, 0, 7],
  [2, 6.931471805599453, 3],
  [3, 10.986122886681098, 11],
  [4, 13.862943611198906, 5],
  [5, 16.094379124341003, 9],
];
for (const p of [9, 10, 12]) {
  const r = regression.logarithmic(logTable, { precision: p });
  approx(r.equation[0], 0, 1e-9, `log a p=${p}`);
  approx(r.equation[1], 10, 1e-9, `log b p=${p}`);
  ok(r.r2 === 1 || Math.abs(r.r2 - 1) < 1e-9, `log r2 p=${p}`);
  approx(r.predict(5)[1], 16.094379124341003, 1e-9, `log predict p=${p}`);
}

const powerTable = [
  [1, 2, 2], [2, 16, 3], [3, 54, 5], [4, 128, 7], [5, 250, 11], [6, 432, 13],
];
for (const p of [9, 10, 12]) {
  const r = regression.power(powerTable, { precision: p });
  approx(r.equation[0], 2, 1e-9, `power a p=${p}`);
  approx(r.equation[1], 3, 1e-9, `power b p=${p}`);
  ok(r.r2 === 1, `power r2 p=${p}`);
  approx(r.predict(7)[1], 686, 1e-9, `power predict p=${p}`);
}

// 2. Weighted vs expanded through the SAME public module at precision 9
//    with a realistic noisy-but-well-conditioned table and strict 1e-9.
function expand(rows) {
  const out = [];
  rows.forEach(([x, y, w]) => { for (let i = 0; i < w; i += 1) out.push([x, y]); });
  return out;
}
const rnd = (() => { let s = 12345; return () => { s = (s * 1103515245 + 12345) & 0x7fffffff; return s / 0x7fffffff; }; })();
for (let t = 0; t < 20; t++) {
  const n = 4 + Math.floor(rnd() * 5);
  const table = [];
  for (let i = 0; i < n; i++) {
    const x = 1 + (i / Math.max(1, n - 1)) * 9 + (rnd() - 0.5) * 0.3;
    const y = 2.5 - 1.7 * Math.log(x) + (rnd() - 0.5) * 0.08;
    table.push([x, y, 1 + Math.floor(rnd() * 5)]);
  }
  const w = regression.logarithmic(table, { precision: 12 });
  const e = regression.logarithmic(expand(table), { precision: 12 });
  approx(w.equation[0], e.equation[0], 1e-9, `log eq0 t${t}`);
  approx(w.equation[1], e.equation[1], 1e-9, `log eq1 t${t}`);
  approx(w.r2, e.r2, 1e-9, `log r2 t${t}`);

  const ptable = table.map(([x, , f]) => [x, 3.1 * (x ** 1.4) * Math.exp((rnd() - 0.5) * 0.03), f]);
  const pw = regression.power(ptable, { precision: 12 });
  const pe = regression.power(expand(ptable), { precision: 12 });
  approx(pw.equation[0], pe.equation[0], 1e-9, `power eq0 t${t}`);
  approx(pw.equation[1], pe.equation[1], 1e-9, `power eq1 t${t}`);
  approx(pw.r2, pe.r2, 1e-9, `power r2 t${t}`);
}

// 3. Constant response: mirror the library's undefined R2 convention (NaN).
const constantLog = regression.logarithmic([[1, 10, 2], [2, 10, 3], [3, 10, 5]], { precision: 10 });
console.log('constant log eq', constantLog.equation, 'r2', constantLog.r2);
ok(Number.isNaN(constantLog.r2), 'constant-y logarithmic r2 should be NaN (SSyy=0)');
const constantPower = regression.power([[1, 4, 2], [2, 4, 3], [3, 4, 5]], { precision: 10 });
console.log('constant power eq', constantPower.equation, 'r2', constantPower.r2);
ok(Number.isNaN(constantPower.r2), 'constant-y power r2 should be NaN (SSyy=0)');

// 4. All rows excluded -> NaN result, no throw.
const allBad = regression.logarithmic([[1, null, 3], [2, 5, 0], [-1, 3, 2]], { precision: 10 });
ok(Number.isNaN(allBad.equation[0]) && Number.isNaN(allBad.r2), 'all-bad log -> NaN');
const allBadP = regression.power([[1, null, 3], [2, 0, 2], [-1, 3, 2]], { precision: 10 });
ok(Number.isNaN(allBadP.equation[0]) && Number.isNaN(allBadP.r2), 'all-bad power -> NaN');

// 5. Performance / memory: 200k compressed rows, modest frequencies.
const big = [];
for (let i = 0; i < 200000; i++) {
  const x = 1 + (i % 1000) / 100;
  big.push([x, 1 + 2 * Math.log(x), (i % 7) + 1]);
}
const t0 = process.hrtime.bigint();
const bigRes = regression.logarithmic(big, { precision: 8 });
const dtMs = Number(process.hrtime.bigint() - t0) / 1e6;
ok(Number.isFinite(bigRes.equation[1]), '200k-row fit finite');
console.log(`200k rows log fit in ${dtMs.toFixed(1)} ms, eq=${bigRes.equation}`);
assert.ok(dtMs < 5000, '200k rows should fit quickly');

// 6. Total frequency 1e8 with 3 rows and heap pressure via direct call.
const huge = regression.power([[1, 1, 33333333], [3, 27, 33333333], [10, 1000, 33333334]], { precision: 12 });
approx(huge.equation[0], 1, 1e-9, 'huge power a');
approx(huge.equation[1], 3, 1e-9, 'huge power b');

console.log(`EDGE CHECKS PASS: ${checks} assertions`);
