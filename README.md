
<div align="center">
<h1>regression-js</h1>
<a href="https://travis-ci.org/Tom-Alexander/regression-js">
<img src="https://travis-ci.org/Tom-Alexander/regression-js.svg?branch=master"/>
</a>
<a href="https://npmjs.com/package/regression">
<img src="https://img.shields.io/npm/v/regression.svg" alt="npm version" />
</a>
<a href="https://npmjs.com/package/regression">
<img src="https://img.shields.io/npm/dt/regression.svg" alt="npm downloads" />
</a>
<a href="https://codeclimate.com/github/Tom-Alexander/regression-js/coverage"><img src="https://codeclimate.com/github/Tom-Alexander/regression-js/badges/coverage.svg" /></a>
<br/>
<br/>
<p>
regression-js is a JavaScript module containing a collection of linear least-squares fitting methods for simple data analysis.
</p>
</div>

## Installation
This module works on node and in the browser. It is available as the 'regression' package on [npm](https://www.npmjs.com/package/regression). It is also available on a [CDN](https://cdnjs.com/libraries/regression).

### npm

```
npm install --save regression
```

## Usage

```javascript
import regression from 'regression';
const result = regression.linear([[0, 1], [32, 67], [12, 79]]);
const gradient = result.equation[0];
const yIntercept = result.equation[1];
```

Data is passed into the model as an array. A second parameter can be used to configure the model. The configuration parameter is optional. `null` values are ignored. The precision option will set the number of significant figures the output is rounded to.

### Configuration options
Below are the default values for the configuration parameter.
```javascript
{
  order: 2,
  precision: 2,
}
```

### Properties
- `equation`: an array containing the coefficients of the equation
- `string`: A string representation of the equation
- `points`: an array containing the predicted data in the domain of the input
- `r2`: the coefficient of determination (<i>R</i><sup>2</sup>)
- `predict(x)`: This function will return the predicted value

## API

### `regression.linear(data[, options])`
Fits the input data to a straight line with the equation ![y = mx + c](http://mathurl.com/ycqyhets.png). It returns the coefficients in the form `[m, c]`.

### `regression.exponential(data[, options])`
Fits the input data to a exponential curve with the equation ![y = ae^bx](http://mathurl.com/zuys53z.png). It returns the coefficients in the form `[a, b]`.

### `regression.logarithmic(data[, options])`
Fits the input data to a logarithmic curve with the equation ![y = a + b ln x](http://mathurl.com/zye394m.png). It returns the coefficients in the form `[a, b]`.

### `regression.power(data[, options])`
Fits the input data to a power law curve with the equation ![y = ax^b](http://mathurl.com/gojkazs.png). It returns the coefficients in the form `[a, b]`.

### `regression.polynomial(data[, options])`
Fits the input data to a polynomial curve with the equation ![anx^n ... + a1x + a0](http://mathurl.com/hxz543o.png). It returns the coefficients in the form `[an..., a1, a0]`. The order can be configure with the `order` option.

#### Example

```javascript
const data = [[0,1],[32, 67] .... [12, 79]];
const result = regression.polynomial(data, { order: 3 });
```

### Per-row frequencies (compressed observations)

When the same observation `[x, y]` occurs many times, the table can keep one row plus its occurrence count instead of repeating the row. The `logarithmic` and `power` fits accept an optional third element per row, `[x, y, frequency]`:

```javascript
// Equivalent to expanding every row into `frequency` copies of [x, y].
const compressed = [
  [1, 0, 2],        // [1, 0] occurs twice
  [2, 6.93, 5],     // [2, 6.93] occurs five times
  [3, 10.99, 1],
  [4, 13.86, 3],
];
const result = regression.logarithmic(compressed, { precision: 10 });
// result.equation / result.predict(x) / result.r2 are exactly the
// weighted least-squares answer of the fully expanded table.
```

The same convention works for `regression.power`. Frequencies are positive numbers (integer counts in the usual case); every sum-of-products term of the transformed least-squares fit and the weighted `R²` is multiplied by the row frequency, so the coefficients, predictions and goodness-of-fit match the expanded observations (to floating-point precision).

Frequencies can also be supplied separately, aligned with the rows:

```javascript
regression.logarithmic([[1, 0], [2, 6.93], [3, 10.99]], {
  precision: 10,
  frequencies: [2, 5, 1],   // aliases: frequency, freqs, freq, counts, count,
                            // occurrences, weights, weight, repeats
});
regression.power(rows, { precision: 10 }, [2, 5, 1]); // third argument
regression.logarithmic(rows, [2, 5, 1]);                // second argument
regression.logarithmic([{ x: 1, y: 0, frequency: 2 }, …]); // object rows
```

Rows that do not contribute a valid observation are excluded from every statistic: rows with a missing response (`y === null` or `undefined`), non-finite `x`/`y`, a non-positive/invalid frequency (missing, `null`, `0`, negative, `NaN`/`Infinity`), or a value outside the domain required by the transform (`x <= 0` for `ln(x)`, and `y <= 0` for the power-law `ln(y)` transform). A plain two-element row is treated as one observation.

The compressed table is never expanded: the fit uses a constant number of accumulators per row, so a short table whose total frequency is as large as `1e8` uses working memory proportional only to the number of rows. Calls that omit frequencies (plain `[x, y]` rows and no frequency option) follow the original, unweighted behaviour exactly, including the default `precision: 2` rounding.

> For comparisons against a high-precision reference (for example an error tolerance of `1e-9`), pass a sufficiently large `precision` (such as `10`–`15`); the returned coefficients, predictions and `r2` are rounded to that many decimal places as in all other fits.

## Development

- Install the dependencies with `npm install`
- To build the assets in the `dist` directory, use `npm run build`
- You can run the tests with: `npm run test`.
