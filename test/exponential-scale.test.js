/* eslint-env node, mocha */

import { expect } from 'chai';
import regression from '../src/regression';

const relDiff = (actual, expected) => Math.abs(actual - expected) / Math.abs(expected);

// Multiply every response by a common factor while keeping null observations
// as the missing-value marker.
const scaleData = (data, factor) => data.map(([x, y]) => [x, y === null ? null : y * factor]);

describe('exponential response scale', () => {
  const data = [
    [0, 2],
    [0.6931471806, 8],
    [1.098612289, 18],
    [1.386294361, 32],
  ];
  const precision = 12;

  it('keeps the growth rate invariant when all responses are amplified', () => {
    const base = regression.exponential(data, { precision });

    [10, 1e3, 1e6, 1e12, 1e20, 1e100, 1e150, 1e200].forEach((factor) => {
      const scaled = regression.exponential(scaleData(data, factor), { precision });
      expect(Number.isFinite(scaled.equation[0])).to.equal(true);
      expect(Number.isFinite(scaled.equation[1])).to.equal(true);
      expect(Number.isFinite(scaled.r2)).to.equal(true);
      expect(scaled.equation[1]).to.be.closeTo(base.equation[1], 1e-10);
    });
  });

  it('recovers predictions in the original units within one part in 1e8', () => {
    const base = regression.exponential(data, { precision });

    [10, 1e6, 1e12, 1e20, 1e100].forEach((factor) => {
      const scaled = regression.exponential(scaleData(data, factor), { precision });
      [0, 0.5, 1, 1.39, 2].forEach((x) => {
        const backInOriginalUnits = scaled.predict(x)[1] / factor;
        const originalPrediction = base.predict(x)[1];
        expect(relDiff(backInOriginalUnits, originalPrediction)).to.be.below(1e-8);
      });
    });
  });

  it('keeps the goodness of fit finite and unchanged by the common scale', () => {
    const base = regression.exponential(data);

    [1e3, 1e6, 1e12, 1e20, 1e100, 1e200].forEach((factor) => {
      const scaled = regression.exponential(scaleData(data, factor));
      expect(Number.isFinite(scaled.r2)).to.equal(true);
      expect(scaled.r2).to.equal(base.r2);
    });
  });

  it('preserves the original fitting meaning for observations off the curve', () => {
    const noisy = [
      [0, 2.1],
      [0.6931471806, 7.6],
      [1.098612289, 19.5],
      [1.386294361, 30.2],
    ];
    const base = regression.exponential(noisy, { precision });

    [1e6, 1e12, 1e20, 1e100].forEach((factor) => {
      const scaled = regression.exponential(scaleData(noisy, factor), { precision });
      expect(scaled.equation[1]).to.be.closeTo(base.equation[1], 1e-10);
      expect(relDiff(scaled.equation[0] / factor, base.equation[0])).to.be.below(1e-10);
      expect(scaled.r2).to.be.closeTo(base.r2, 1e-10);

      noisy.forEach(([x]) => {
        const backInOriginalUnits = scaled.predict(x)[1] / factor;
        expect(relDiff(backInOriginalUnits, base.predict(x)[1])).to.be.below(1e-10);
      });
    });
  });

  it('continues to ignore null observations when responses are scaled', () => {
    const withNulls = [
      [0, 2],
      [0.6931471806, null],
      [1.098612289, 18],
      [1.386294361, null],
    ];

    expect(regression.exponential(withNulls).equation).to.deep.equal([2, 2]);

    const scaled = regression.exponential(scaleData(withNulls, 1e9));
    expect(scaled.equation[1]).to.equal(2);
    expect(Math.abs(scaled.equation[0] / 1e9 - 2)).to.be.below(1e-6);
    expect(scaled.points).to.have.lengthOf(withNulls.length);
    expect(scaled.r2).to.equal(1);
  });

  it('still applies the precision option to exponential coefficients', () => {
    const result = regression.exponential(data, { precision: 4 });
    expect(result.equation).to.deep.equal([
      regression._round(2, 4),
      regression._round(2, 4),
    ]);
  });
});
