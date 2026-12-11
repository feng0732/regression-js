/* eslint-env node, mocha */

import { expect } from 'chai';
import { spawnSync } from 'child_process';
import path from 'path';
import regression from '../src/regression';

const PRECISION = 12;
const TOLERANCE = 1e-9;

// Deterministic PRNG so the randomized equivalence checks are reproducible.
function mulberry32(seed) {
  return function random() {
    seed |= 0;
    seed = (seed + 0x6D2B79F5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function closeTo(actual, expected, tolerance = TOLERANCE) {
  return Math.abs(actual - expected) <= tolerance;
}

// Equivalence between the compressed weighted fit and the fit of the
// expanded table is exact in theory; floating-point summation order can
// move the last digits, so use a tolerance that stays at the required
// absolute 1e-9 for ordinary-scale coefficients and scales only for the
// rare large-magnitude coefficient.
function expectEquivalent(actual, expected) {
  const tolerance = TOLERANCE * Math.max(1, Math.abs(expected));
  expect(Math.abs(actual - expected), `|${actual} - ${expected}| <= ${tolerance}`)
    .to.be.at.most(tolerance);
}

// Well-spread x values keep the transformed design matrix well conditioned,
// as in the compressed observation tables this feature targets.
function spreadX(rnd, index, count) {
  const base = count <= 1 ? 3 : 1 + (index / (count - 1)) * 9;
  return Math.max(0.5, base + (rnd() - 0.5) * 0.4);
}

function shuffled(rnd, items) {
  const copy = items.slice();
  for (let i = copy.length - 1; i > 0; i--) {
    const j = Math.floor(rnd() * (i + 1));
    [copy[i], copy[j]] = [copy[j], copy[i]];
  }
  return copy;
}

/**
* Expand a compressed [x, y, frequency] table into ordinary [x, y] rows.
* Frequencies must be small for the in-process equivalence checks.
*/
function expandRows(rows) {
  const expanded = [];
  rows.forEach((row) => {
    const frequency = row[2] === undefined ? 1 : row[2];
    for (let i = 0; i < frequency; i++) {
      expanded.push([row[0], row[1]]);
    }
  });
  return expanded;
}

describe('per-row frequencies', () => {
  describe('logarithmic', () => {
    it('matches the fit of the expanded observations for tuple frequencies', () => {
      const rnd = mulberry32(640001);
      for (let trial = 0; trial < 60; trial++) {
        const rowCount = 3 + Math.floor(rnd() * 6);
        const compressed = [];
        for (let i = 0; i < rowCount; i++) {
          const x = spreadX(rnd, i, rowCount); // x > 0 so ln(x) is defined
          // Data around y = a + b ln(x) with a, b in a friendly range.
          const a = -3 + rnd() * 6;
          const b = -4 + rnd() * 8;
          const y = a + b * Math.log(x) + (rnd() - 0.5) * 0.5;
          const frequency = 1 + Math.floor(rnd() * 6);
          compressed.push([x, y, frequency]);
        }
        const ordered = shuffled(rnd, compressed);

        const weighted = regression.logarithmic(ordered, { precision: PRECISION });
        const expanded = regression.logarithmic(expandRows(ordered), { precision: PRECISION });

        expectEquivalent(weighted.equation[0], expanded.equation[0]);
        expectEquivalent(weighted.equation[1], expanded.equation[1]);
        expectEquivalent(weighted.r2, expanded.r2);

        ordered.forEach((row, index) => {
          expect(weighted.points[index]).to.deep.equal(weighted.predict(row[0]));
          expectEquivalent(weighted.predict(row[0])[1], expanded.predict(row[0])[1]);
        });

        // Forecasts at fresh x values agree with the expanded fit.
        [0.5, 2.5, 7.7, 20].forEach((x) => {
          expectEquivalent(weighted.predict(x)[1], expanded.predict(x)[1]);
        });
      }
    });

    it('agrees across all frequency supply conventions', () => {
      const rows = [
        [1, 0], [2, 1.3862943611], [3, 2.1972245773], [4, 2.7725887222],
      ];
      const frequencies = [2, 5, 1, 4];
      const viaTuple = regression.logarithmic(
        rows.map((row, i) => [row[0], row[1], frequencies[i]]),
        { precision: PRECISION },
      );
      const viaFrequencies = regression.logarithmic(rows, { precision: PRECISION, frequencies });
      const viaWeights = regression.logarithmic(rows, { precision: PRECISION, weights: frequencies });
      const viaCounts = regression.logarithmic(rows, { precision: PRECISION, counts: frequencies });
      const viaObjects = regression.logarithmic(
        rows.map((row, i) => ({ x: row[0], y: row[1], frequency: frequencies[i] })),
        { precision: PRECISION },
      );

      [viaFrequencies, viaWeights, viaCounts, viaObjects].forEach((result) => {
        expect(result.equation).to.deep.equal(viaTuple.equation);
        expect(result.r2).to.equal(viaTuple.r2);
        expect(result.predict(3.3)[1]).to.equal(viaTuple.predict(3.3)[1]);
      });
    });

    it('weights exact logarithmic curves by frequency without changing coefficients', () => {
      const data = [
        [1, 0, 1],
        [2, 6.931471805599453, 3],
        [3, 10.986122886681098, 7],
        [4, 13.862943611198906, 11],
        [5, 16.094379124341003, 13],
      ];
      const result = regression.logarithmic(data, { precision: 10 });
      expect(result.equation[0]).to.be.closeTo(0, 1e-9);
      expect(result.equation[1]).to.be.closeTo(10, 1e-9);
      expect(result.r2).to.equal(1);
      expect(result.string).to.equal('y = 0 + 10 ln(x)');
      expect(result.predict(5)[1]).to.be.closeTo(16.0943791243, 1e-9);
    });

    it('excludes rows with missing responses or invalid frequencies', () => {
      // The two valid rows (x=1,y=0 and x=4,y=13.8629436112) define the
      // same line regardless of the decoy rows.
      const data = [
        [1, 0, 2],
        [2, null, 99],          // missing response
        [3, 10.98612289, 0],    // zero frequency (no occurrence mass)
        [4, 13.8629436112, 5],
        [5, 16.0943791243, null], // explicit null frequency
        [6, Number.NaN, 3],     // non-finite response
      ];
      const result = regression.logarithmic(data, { precision: PRECISION });
      const reference = regression.logarithmic(
        expandRows([[1, 0, 2], [4, 13.8629436112, 5]]),
        { precision: PRECISION },
      );
      expect(result.equation[0]).to.be.closeTo(reference.equation[0], TOLERANCE);
      expect(result.equation[1]).to.be.closeTo(reference.equation[1], TOLERANCE);
      expect(result.r2).to.be.closeTo(reference.r2, TOLERANCE);
      // One predicted point per compressed row is still returned.
      expect(result.points).to.have.lengthOf(data.length);
    });

    it('keeps the original form when no frequency is supplied', () => {
      const data = [[1, 0], [2, 6.931471806], [3, 10.98612289], [4, 13.86294361]];
      const result = regression.logarithmic(data, { precision: 2 });
      expect(result.equation).to.deep.equal([0, 10]);
      expect(result.r2).to.equal(1);
      expect(result.string).to.equal('y = 0 + 10 ln(x)');

      const withEmpty = regression.logarithmic(
        [[1, 0], [2, null], [3, 10.98612289], [4, null]],
        { precision: 2 },
      );
      expect(withEmpty.equation).to.deep.equal([0, 10]);
      expect(withEmpty.r2).to.equal(1);
      expect(withEmpty.points).to.deep.equal([
        [1, 0], [2, 6.93], [3, 10.99], [4, 13.86],
      ]);
    });

    it('handles a total frequency of 1e8 on a short table without expansion', () => {
      const data = [
        [1, 0, 40000000],
        [10, 23.02585092994046, 60000000],
      ];
      const result = regression.logarithmic(data, { precision: 12 });
      expect(result.equation[0]).to.be.closeTo(0, 1e-9);
      expect(result.equation[1]).to.be.closeTo(10, 1e-9);
      expect(result.r2).to.equal(1);
    });

    it('does not allocate expanded observations for huge frequencies (heap capped)', () => {
      const script = [
        'const regression = require(' + JSON.stringify(path.resolve(__dirname, '../src/regression.js')) + ');',
        'const log = regression.logarithmic([[1,0,40000000],[10,23.02585092994046,60000000]], {precision: 12});',
        'const power = regression.power([[1,2,40000000],[10,2000,60000000]], {precision: 12});',
        'process.stdout.write(JSON.stringify({log: log.equation, power: power.equation}));',
      ].join('\n');
      const child = spawnSync(process.execPath, ['--max-old-space-size=96', '-e', script], {
        encoding: 'utf8',
        timeout: 30000,
      });
      expect(child.status, `child failed: ${child.stderr}`).to.equal(0);
      const output = JSON.parse(child.stdout);
      expect(output.log[1]).to.be.closeTo(10, 1e-9);
      expect(output.power).to.deep.equal([2, 3]);
    });
  });

  describe('power', () => {
    it('matches the fit of the expanded observations for tuple frequencies', () => {
      const rnd = mulberry32(640002);
      for (let trial = 0; trial < 60; trial++) {
        const rowCount = 3 + Math.floor(rnd() * 6);
        const compressed = [];
        for (let i = 0; i < rowCount; i++) {
          const x = spreadX(rnd, i, rowCount); // x > 0
          const a = 0.5 + rnd() * 4; // a > 0
          const b = -2 + rnd() * 5; // any real exponent
          const noise = Math.exp((rnd() - 0.5) * 0.05);
          const y = a * (x ** b) * noise; // y > 0 so ln(y) is defined
          const frequency = 1 + Math.floor(rnd() * 6);
          compressed.push([x, y, frequency]);
        }
        const ordered = shuffled(rnd, compressed);

        const weighted = regression.power(ordered, { precision: PRECISION });
        const expanded = regression.power(expandRows(ordered), { precision: PRECISION });

        expectEquivalent(weighted.equation[0], expanded.equation[0]);
        expectEquivalent(weighted.equation[1], expanded.equation[1]);
        expectEquivalent(weighted.r2, expanded.r2);

        [1.5, 4, 9.9].forEach((x) => {
          expectEquivalent(weighted.predict(x)[1], expanded.predict(x)[1]);
        });
      }
    });

    it('agrees across all frequency supply conventions', () => {
      const rows = [[1, 1], [2, 4], [3, 9], [4, 16]];
      const frequencies = [1, 2, 3, 4];
      const viaTuple = regression.power(
        rows.map((row, i) => [row[0], row[1], frequencies[i]]),
        { precision: PRECISION },
      );
      const viaFrequencies = regression.power(rows, { precision: PRECISION, frequencies });
      const viaWeight = regression.power(rows, { precision: PRECISION, frequency: frequencies });
      const viaObject = regression.power(
        rows.map((row, i) => ({ x: row[0], y: row[1], weight: frequencies[i] })),
        { precision: PRECISION },
      );

      [viaFrequencies, viaWeight, viaObject].forEach((result) => {
        expect(result.equation).to.deep.equal(viaTuple.equation);
        expect(result.r2).to.equal(viaTuple.r2);
        expect(result.predict(3)[1]).to.equal(viaTuple.predict(3)[1]);
      });
    });

    it('weights exact power curves by frequency without changing coefficients', () => {
      const data = [
        [1, 2, 2],
        [2, 16, 3],
        [3, 54, 5],
        [4, 128, 7],
        [5, 250, 11],
      ];
      const result = regression.power(data, { precision: 10 });
      expect(result.equation[0]).to.be.closeTo(2, 1e-9);
      expect(result.equation[1]).to.be.closeTo(3, 1e-9);
      expect(result.r2).to.equal(1);
      expect(result.string).to.equal('y = 2x^3');
      expect(result.predict(7)).to.deep.equal([7, 686]);
    });

    it('excludes rows with missing responses, non-positive responses and bad frequencies', () => {
      const data = [
        [1, 2, 2],
        [2, null, 99],       // missing response
        [2, 4, 0],           // zero frequency
        [3, 54, 4],
        [4, 128, -3],        // negative frequency
        [2, 0, 5],           // non-positive response makes ln(y) undefined
        [5, 250, Number.POSITIVE_INFINITY], // non-finite frequency
      ];
      const result = regression.power(data, { precision: PRECISION });
      const reference = regression.power(
        expandRows([[1, 2, 2], [3, 54, 4]]),
        { precision: PRECISION },
      );
      expect(result.equation[0]).to.be.closeTo(reference.equation[0], TOLERANCE);
      expect(result.equation[1]).to.be.closeTo(reference.equation[1], TOLERANCE);
      expect(result.r2).to.be.closeTo(reference.r2, TOLERANCE);
      expect(result.points).to.have.lengthOf(data.length);
    });

    it('keeps the original form when no frequency is supplied', () => {
      const result = regression.power(
        [[1, 1], [2, 2], [3, 3], [4, 4], [5, 5], [6, 6]],
        { precision: 2 },
      );
      expect(result.equation).to.deep.equal([1, 1]);
      expect(result.r2).to.equal(1);
      expect(result.string).to.equal('y = 1x^1');
      expect(result.predict(7)).to.deep.equal([7, 7]);

      const withEmpty = regression.power(
        [[1, 1], [2, null], [3, 3], [4, 4], [5, 5], [6, null]],
        { precision: 2 },
      );
      expect(withEmpty.equation).to.deep.equal([1, 1]);
      expect(withEmpty.r2).to.equal(1);
      expect(withEmpty.points).to.deep.equal([
        [1, 1], [2, 2], [3, 3], [4, 4], [5, 5], [6, 6],
      ]);
    });

    it('handles a total frequency of 1e8 on a short table without expansion', () => {
      const data = [
        [1, 2, 40000000],
        [10, 2000, 60000000], // 2 * 10^3
      ];
      const result = regression.power(data, { precision: 12 });
      expect(result.equation[0]).to.be.closeTo(2, 1e-9);
      expect(result.equation[1]).to.be.closeTo(3, 1e-9);
      expect(result.r2).to.equal(1);
    });
  });

  describe('shared contracts', () => {
    it('exposes the same result shape as the legacy methods', () => {
      const result = regression.logarithmic(
        [[1, 0, 1], [2, 1.4, 2], [3, 2.2, 3]],
        { precision: 6 },
      );
      expect(Object.keys(result).sort()).to.deep.equal(
        ['equation', 'points', 'predict', 'r2', 'string'].sort(),
      );
      expect(typeof result.predict).to.equal('function');
      expect(Array.isArray(result.equation)).to.equal(true);
      expect(Array.isArray(result.points)).to.equal(true);
    });

    it('does not change linear, exponential or polynomial behaviour', () => {
      const linear = regression.linear([[0, 0], [1, 2], [2, 4]], { precision: 2 });
      expect(linear.equation).to.deep.equal([2, 0]);

      const exponential = regression.exponential(
        [[0, 2], [0.6931471806, 8], [1.098612289, 18]],
        { precision: 2 },
      );
      expect(exponential.equation).to.deep.equal([2, 2]);

      const polynomial = regression.polynomial(
        [[0, 3], [1, 6], [2, 11], [3, 18]],
        { order: 2, precision: 2 },
      );
      expect(polynomial.equation).to.deep.equal([1, 2, 3]);
    });

    it('accepts frequencies as a second-arg array, third argument or freq alias', () => {
      const rows = [[1, 0], [2, 6.9314718056], [3, 10.9861228867], [4, 13.8629436112]];
      const frequencies = [2, 3, 4, 5];
      const tupleRows = rows.map((row, i) => [row[0], row[1], frequencies[i]]);

      const viaTupleDefault = regression.logarithmic(tupleRows);
      const viaSecondArg = regression.logarithmic(rows, frequencies);
      expect(viaSecondArg.equation).to.deep.equal(viaTupleDefault.equation);
      expect(viaSecondArg.r2).to.equal(viaTupleDefault.r2);

      const viaTuplePrecise = regression.logarithmic(tupleRows, { precision: 12 });
      const viaThirdArg = regression.logarithmic(rows, { precision: 12 }, frequencies);
      const viaFreqAlias = regression.logarithmic(rows, { precision: 12, freq: frequencies });
      expect(viaThirdArg.equation).to.deep.equal(viaTuplePrecise.equation);
      expect(viaFreqAlias.equation).to.deep.equal(viaTuplePrecise.equation);
    });
  });
});
