/* Re-run the repository's golden data-driven assertions against the
 * built dist bundle (package.json main) instead of src. */
import { expect } from 'chai';
import * as models from '../test/data';
import regression from '../dist/regression';

let count = 0;
Object.keys(models).forEach((model) => {
  Object.keys(models[model]).forEach((name) => {
    const example = models[model][name];
    const result = regression[model](example.data, example.config);
    const rest = {
      r2: result.r2,
      string: result.string,
      points: result.points,
      equation: result.equation,
    };
    expect(rest, `${model}/${name} result`).to.deep.equal({
      r2: example.r2,
      string: example.string,
      points: example.points,
      equation: example.equation,
    });
    expect(result.predict(example.predicted[0]), `${model}/${name} forecast`)
      .to.deep.equal(example.predicted);
    count += 1;
  });
});

console.log(`DIST GOLDEN PASS: ${count} examples matched test/data.js`);
