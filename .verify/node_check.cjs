/* Independent oracle Node runner: consumes .verify/cases.json produced
 * by oracle.py, calls the public regression API under each frequency
 * convention, and writes .verify/got.json. */
const fs = require('fs');
const path = require('path');

const regression = require(process.env.REGRESSION_MODULE
  ? path.resolve(process.env.REGRESSION_MODULE)
  : path.resolve(__dirname, '..', 'src', 'regression.js'));

const casesPath = path.join(__dirname, 'cases.json');
const gotPath = path.join(__dirname, 'got.json');

const raw = fs.readFileSync(casesPath, 'utf8');
const parsed = JSON.parse(raw);

function revive(value) {
  if (value === '__NaN__') return NaN;
  if (value === '__Infinity__') return Infinity;
  if (value === '__-Infinity__') return -Infinity;
  return value;
}

function reviveRows(rows) {
  return rows.map(row => row.map(revive));
}

function buildCall(caseDef) {
  const rows = reviveRows(caseDef.rows);
  const precision = caseDef.precision;
  const convention = caseDef.convention;

  if (convention === 'tuple') {
    return { data: rows, options: { precision } };
  }
  if (convention === 'object') {
    const objectRows = rows.map(([x, y, frequency]) => ({ x, y, frequency }));
    return { data: objectRows, options: { precision } };
  }
  const key = convention === 'options-frequencies' ? 'frequencies'
    : convention === 'options-weights' ? 'weights'
      : 'counts';
  const plainRows = rows.map(([x, y]) => [x, y]);
  const frequencies = rows.map(r => r[2]);
  return { data: plainRows, options: { precision, [key]: frequencies } };
}

function expand(rows) {
  const out = [];
  rows.forEach((row) => {
    const f = row[2] === undefined ? 1 : row[2];
    for (let i = 0; i < f; i += 1) out.push([row[0], row[1]]);
  });
  return out;
}

function close(a, b, tol) {
  if (Number.isNaN(a) && Number.isNaN(b)) return true;
  return Math.abs(a - b) <= tol;
}

const results = [];
for (const caseDef of parsed.cases) {
  try {
    const { data, options } = buildCall(caseDef);
    const result = regression[caseDef.model](data, options);

    const entry = {
      id: caseDef.id,
      equation: result.equation,
      r2: result.r2,
      points: result.points,
      predict: caseDef.expect
        ? caseDef.expect.probeXs.map(x => result.predict(x))
        : [],
    };

    if (caseDef.expect === null) {
      // Exclusion case: compare against the expanded valid reference table
      // (which oracle.py supplies as JSON-safe [x, y, w] tuples).
      const refRows = reviveRows(caseDef.referenceRows);
      const reference = regression[caseDef.model](expand(refRows), { precision: caseDef.precision });
      const eqOk = result.equation.every((v, i) => close(v, reference.equation[i], 1e-9));
      const r2Ok = Number.isNaN(result.r2) && Number.isNaN(reference.r2)
        ? true : close(result.r2, reference.r2, 1e-9);
      entry.refMatch = eqOk && r2Ok;
      entry.actualEquation = result.equation;
      entry.referenceEquation = reference.equation;
      entry.actualR2 = result.r2;
      entry.referenceR2 = reference.r2;
    }

    results.push(entry);
  } catch (err) {
    results.push({ id: caseDef.id, error: `${err && err.stack ? err.stack : err}` });
  }
}

fs.writeFileSync(gotPath, JSON.stringify({ results }, null, 2));
console.log(`node_check: ran ${results.length} cases`);
