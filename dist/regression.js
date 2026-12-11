(function (global, factory) {
  if (typeof define === "function" && define.amd) {
    define(['module'], factory);
  } else if (typeof exports !== "undefined") {
    factory(module);
  } else {
    var mod = {
      exports: {}
    };
    factory(mod);
    global.regression = mod.exports;
  }
})(this, function (module) {
  'use strict';

  function _defineProperty(obj, key, value) {
    if (key in obj) {
      Object.defineProperty(obj, key, {
        value: value,
        enumerable: true,
        configurable: true,
        writable: true
      });
    } else {
      obj[key] = value;
    }

    return obj;
  }

  var _extends = Object.assign || function (target) {
    for (var i = 1; i < arguments.length; i++) {
      var source = arguments[i];

      for (var key in source) {
        if (Object.prototype.hasOwnProperty.call(source, key)) {
          target[key] = source[key];
        }
      }
    }

    return target;
  };

  function _toConsumableArray(arr) {
    if (Array.isArray(arr)) {
      for (var i = 0, arr2 = Array(arr.length); i < arr.length; i++) {
        arr2[i] = arr[i];
      }

      return arr2;
    } else {
      return Array.from(arr);
    }
  }

  var _typeof = typeof Symbol === "function" && typeof Symbol.iterator === "symbol" ? function (obj) {
    return typeof obj;
  } : function (obj) {
    return obj && typeof Symbol === "function" && obj.constructor === Symbol && obj !== Symbol.prototype ? "symbol" : typeof obj;
  };

  var DEFAULT_OPTIONS = { order: 2, precision: 2, period: null };

  /**
  * Determine the coefficient of determination (r^2) of a fit from the observations
  * and predictions.
  *
  * @param {Array<Array<number>>} data - Pairs of observed x-y values
  * @param {Array<Array<number>>} results - Pairs of observed predicted x-y values
  *
  * @return {number} - The r^2 value, or NaN if one cannot be calculated.
  */
  function determinationCoefficient(data, results) {
    var predictions = [];
    var observations = [];

    data.forEach(function (d, i) {
      if (d[1] !== null) {
        observations.push(d);
        predictions.push(results[i]);
      }
    });

    var sum = observations.reduce(function (a, observation) {
      return a + observation[1];
    }, 0);
    var mean = sum / observations.length;

    var ssyy = observations.reduce(function (a, observation) {
      var difference = observation[1] - mean;
      return a + difference * difference;
    }, 0);

    var sse = observations.reduce(function (accum, observation, index) {
      var prediction = predictions[index];
      var residual = observation[1] - prediction[1];
      return accum + residual * residual;
    }, 0);

    return 1 - sse / ssyy;
  }

  /**
  * Determine the solution of a system of linear equations A * x = b using
  * Gaussian elimination.
  *
  * @param {Array<Array<number>>} input - A 2-d matrix of data in row-major form [ A | b ]
  * @param {number} order - How many degrees to solve for
  *
  * @return {Array<number>} - Vector of normalized solution coefficients matrix (x)
  */
  function gaussianElimination(input, order) {
    var matrix = input;
    var n = input.length - 1;
    var coefficients = [order];

    for (var i = 0; i < n; i++) {
      var maxrow = i;
      for (var j = i + 1; j < n; j++) {
        if (Math.abs(matrix[i][j]) > Math.abs(matrix[i][maxrow])) {
          maxrow = j;
        }
      }

      for (var k = i; k < n + 1; k++) {
        var tmp = matrix[k][i];
        matrix[k][i] = matrix[k][maxrow];
        matrix[k][maxrow] = tmp;
      }

      for (var _j = i + 1; _j < n; _j++) {
        for (var _k = n; _k >= i; _k--) {
          matrix[_k][_j] -= matrix[_k][i] * matrix[i][_j] / matrix[i][i];
        }
      }
    }

    for (var _j2 = n - 1; _j2 >= 0; _j2--) {
      var total = 0;
      for (var _k2 = _j2 + 1; _k2 < n; _k2++) {
        total += matrix[_k2][_j2] * coefficients[_k2];
      }

      coefficients[_j2] = (matrix[n][_j2] - total) / matrix[_j2][_j2];
    }

    return coefficients;
  }

  /**
  * Round a number to a precision, specificed in number of decimal places
  *
  * @param {number} number - The number to round
  * @param {number} precision - The number of decimal places to round to:
  *                             > 0 means decimals, < 0 means powers of 10
  *
  *
  * @return {numbr} - The number, rounded
  */
  function round(number, precision) {
    var factor = Math.pow(10, precision);
    return Math.round(number * factor) / factor;
  }

  /**
  * Option keys that may carry a per-row frequency (occurrence count)
  * array aligned with the data rows. The primary convention is the
  * optional third element of each row, `[x, y, frequency]`; these option
  * aliases are accepted as well for callers that keep the table and the
  * frequencies separate.
  */
  var FREQUENCY_OPTION_KEYS = ['frequencies', 'frequency', 'freqs', 'freq', 'counts', 'count', 'occurrences', 'weights', 'weight', 'repeats'];

  /**
  * Coerce an explicit frequency value to a positive weight.
  *
  * @param {*} raw - The raw frequency value
  * @return {number} The positive frequency, or 0 when the row carries
  *                  no usable observation mass (missing, null, zero,
  *                  negative, non-finite or non-numeric).
  */
  function normalizeFrequency(raw) {
    if (raw === null || raw === undefined) {
      return 0;
    }
    var value = typeof raw === 'number' ? raw : Number(raw);
    if (!Number.isFinite(value) || value <= 0) {
      return 0;
    }
    return value;
  }

  /**
  * Find a frequency array supplied through the options object.
  *
  * @param {Object} options - The fit options
  * @return {Array<number>|null} The aligned frequency array, or null
  */
  function findOptionFrequencies(options) {
    if (!options || (typeof options === 'undefined' ? 'undefined' : _typeof(options)) !== 'object') {
      return null;
    }
    for (var i = 0; i < FREQUENCY_OPTION_KEYS.length; i++) {
      var value = options[FREQUENCY_OPTION_KEYS[i]];
      if (Array.isArray(value)) {
        return value;
      }
    }
    return null;
  }

  /**
  * Read the frequency field of an object-style row.
  *
  * @param {Object} row - An object row such as `{ x, y, frequency }`
  * @return {*} The raw frequency field, or undefined when absent
  */
  function objectRowFrequency(row) {
    if (!row || (typeof row === 'undefined' ? 'undefined' : _typeof(row)) !== 'object' || Array.isArray(row)) {
      return undefined;
    }
    if (row.frequency !== undefined) {
      return row.frequency;
    }
    if (row.count !== undefined) {
      return row.count;
    }
    if (row.occurrences !== undefined) {
      return row.occurrences;
    }
    if (row.weight !== undefined) {
      return row.weight;
    }
    if (row.mass !== undefined) {
      return row.mass;
    }
    return undefined;
  }

  /**
  * Detect whether the caller supplied per-row frequencies.
  *
  * The supported conventions are:
  *   1. `[x, y, frequency]` rows (the compressed-table convention),
  *   2. an aligned frequency/weight array in the options,
  *   3. object rows carrying a frequency-like field.
  *
  * When no frequency information is present the returned descriptor is
  * null and the legacy, unweighted code path is used unchanged.
  *
  * @param {Array} data - The input rows
  * @param {Object} options - The fit options
  * @return {Object|null} A frequency descriptor, or null
  */
  function resolveFrequencySpec(data, options) {
    var optionFrequencies = findOptionFrequencies(options);
    if (optionFrequencies !== null) {
      return { mode: 'options', values: optionFrequencies };
    }
    if (!Array.isArray(data)) {
      return null;
    }
    for (var i = 0; i < data.length; i++) {
      var row = data[i];
      if (Array.isArray(row) && row.length > 2 && row[2] !== undefined) {
        return { mode: 'row' };
      }
      if (row && (typeof row === 'undefined' ? 'undefined' : _typeof(row)) === 'object' && !Array.isArray(row) && objectRowFrequency(row) !== undefined) {
        return { mode: 'object' };
      }
    }
    return null;
  }

  /**
  * Resolve the effective frequency of a single row.
  *
  * A row without any frequency attached represents one observation
  * (weight 1). An explicitly supplied but invalid frequency means the
  * row has no observation mass and is excluded (weight 0).
  *
  * @param {Array|Object} row - The input row
  * @param {number} index - The row index
  * @param {Object} spec - The frequency descriptor from resolveFrequencySpec
  * @return {number} The row frequency (a positive finite number, or 0)
  */
  function frequencyForRow(row, index, spec) {
    if (spec === null) {
      return 1;
    }

    var raw = void 0;
    if (spec.mode === 'options') {
      raw = spec.values[index];
      if (raw === undefined) {
        return 1;
      }
    } else if (spec.mode === 'row') {
      if (Array.isArray(row) && row.length <= 2) {
        return 1;
      }
      raw = Array.isArray(row) ? row[2] : undefined;
      if (raw === undefined) {
        return 1;
      }
    } else {
      raw = objectRowFrequency(row);
      if (raw === undefined) {
        return 1;
      }
    }

    return normalizeFrequency(raw);
  }

  /**
  * Extract the x-y pair from either a tuple row `[x, y]` or an object
  * row `{ x, y }`.
  *
  * @param {Array|Object} row - The input row
  * @return {{x:*, y:*}|null} The raw x and y values
  */
  function rowXY(row) {
    if (Array.isArray(row)) {
      return { x: row[0], y: row[1] };
    }
    if (row && (typeof row === 'undefined' ? 'undefined' : _typeof(row)) === 'object') {
      return { x: row.x, y: row.y };
    }
    return null;
  }

  /**
  * Weighted linear least squares on transformed variables.
  *
  * The logarithmic fit is a linear fit of `y` against `u = ln(x)`; the
  * power-law fit is a linear fit of `v = ln(y)` against `u = ln(x)`.
  * The normal equations are the weighted counterparts of the sums used
  * by the unweighted methods: every per-row product is multiplied by the
  * row frequency. Rows are never expanded, so memory usage stays
  * proportional to the number of table rows no matter how large the
  * total frequency is.
  *
  * Rows with a missing/non-finite response, an invalid transformed
  * coordinate (for example `x <= 0` for `ln(x)` or `y <= 0` for
  * `ln(y)`), or a zero/invalid frequency do not contribute.
  *
  * @param {Array} data - The compressed input rows
  * @param {Object} options - The fit options
  * @param {Function} transformResponse - Maps the original response y to
  *                                      the fitted scale (`y` or `Math.log(y)`)
  * @return {{slope:number, intercept:number, participating:Array, totalWeight:number}}
  *         The transformed-space coefficients and the contributing rows
  */
  function weightedTransformedFit(data, options, transformResponse) {
    var spec = resolveFrequencySpec(data, options);
    var sums = {
      weight: 0, // Σ w
      u: 0, // Σ w·u
      v: 0, // Σ w·v
      uu: 0, // Σ w·u²
      uv: 0 // Σ w·u·v
    };
    var participating = [];

    for (var i = 0; i < data.length; i++) {
      var row = data[i];
      var xy = rowXY(row);
      var hasResponse = xy !== null && xy.y !== null && xy.y !== undefined;
      var weight = hasResponse ? frequencyForRow(row, i, spec) : 0;
      var x = hasResponse ? Number(xy.x) : NaN;
      var y = hasResponse ? Number(xy.y) : NaN;
      var u = Number.isFinite(x) ? Math.log(x) : NaN;
      var v = Number.isFinite(y) ? transformResponse(y) : NaN;

      var eligible = hasResponse && Number.isFinite(weight) && weight > 0 && Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(u) && Number.isFinite(v);

      if (eligible) {
        sums.weight += weight;
        sums.u += weight * u;
        sums.v += weight * v;
        sums.uu += weight * u * u;
        sums.uv += weight * u * v;

        participating.push({ index: i, y: y, weight: weight });
      }
    }

    var totalWeight = sums.weight;
    var determinant = totalWeight * sums.uu - sums.u * sums.u;
    var slope = (totalWeight * sums.uv - sums.u * sums.v) / determinant;
    var intercept = (sums.v - slope * sums.u) / totalWeight;

    return { slope: slope, intercept: intercept, participating: participating, totalWeight: totalWeight };
  }

  /**
  * Weighted coefficient of determination (R²) on the original response
  * scale, equivalent to computing R² after expanding every row into its
  * frequency count of identical observations.
  *
  * @param {Array<{index:number,y:number,weight:number}>} participating -
  *        The rows that contributed to the fit
  * @param {Array<Array<number>>} points - One predicted `[x, yhat]` pair
  *        per original data row
  * @return {number} The weighted R² value, or NaN if it cannot be calculated
  */
  function weightedDeterminationCoefficient(participating, points) {
    if (participating.length === 0) {
      return NaN;
    }

    var weightSum = 0;
    var weightedY = 0;
    for (var i = 0; i < participating.length; i++) {
      var entry = participating[i];
      weightSum += entry.weight;
      weightedY += entry.weight * entry.y;
    }
    var mean = weightedY / weightSum;

    var ssyy = 0;
    var sse = 0;
    for (var _i = 0; _i < participating.length; _i++) {
      var _entry = participating[_i];
      var predicted = points[_entry.index][1];
      var centered = _entry.y - mean;
      var residual = _entry.y - predicted;
      ssyy += _entry.weight * centered * centered;
      sse += _entry.weight * residual * residual;
    }

    return 1 - sse / ssyy;
  }

  /**
  * Fit a logarithmic curve `y = a + b ln(x)` with per-row frequencies.
  * The returned contract (equation order, predict, points, string, r2)
  * matches the unweighted method; `points` keeps one prediction per
  * compressed table row while the coefficients and R² are weighted as if
  * every row had been expanded to its frequency count.
  *
  * @param {Array} data - Rows of the form `[x, y]`, `[x, y, frequency]`,
  *                       object rows, or plain rows with `options.frequencies`
  * @param {Object} options - Fit options (precision etc.)
  * @return {Object} The fit result
  */
  function logarithmicWithFrequencies(data, options) {
    var fit = weightedTransformedFit(data, options, function (y) {
      return y;
    });
    var coeffB = round(fit.slope, options.precision);
    var coeffA = round(fit.intercept, options.precision);

    var predict = function predict(x) {
      return [round(x, options.precision), round(round(coeffA + coeffB * Math.log(x), options.precision), options.precision)];
    };

    var points = data.map(function (row) {
      var xy = rowXY(row);
      return predict(xy === null ? undefined : xy.x);
    });

    return {
      points: points,
      predict: predict,
      equation: [coeffA, coeffB],
      string: 'y = ' + coeffA + ' + ' + coeffB + ' ln(x)',
      r2: round(weightedDeterminationCoefficient(fit.participating, points), options.precision)
    };
  }

  /**
  * Fit a power-law curve `y = a x^b` with per-row frequencies.
  * The fit is a weighted linear regression of `ln(y)` on `ln(x)`; the
  * intercept is exponentiated to recover `a`.
  *
  * @param {Array} data - Rows of the form `[x, y]`, `[x, y, frequency]`,
  *                       object rows, or plain rows with `options.frequencies`
  * @param {Object} options - Fit options (precision etc.)
  * @return {Object} The fit result
  */
  function powerWithFrequencies(data, options) {
    var fit = weightedTransformedFit(data, options, function (y) {
      return Math.log(y);
    });
    var coeffA = round(Math.exp(fit.intercept), options.precision);
    var coeffB = round(fit.slope, options.precision);

    var predict = function predict(x) {
      return [round(x, options.precision), round(round(coeffA * Math.pow(x, coeffB), options.precision), options.precision)];
    };

    var points = data.map(function (row) {
      var xy = rowXY(row);
      return predict(xy === null ? undefined : xy.x);
    });

    return {
      points: points,
      predict: predict,
      equation: [coeffA, coeffB],
      string: 'y = ' + coeffA + 'x^' + coeffB,
      r2: round(weightedDeterminationCoefficient(fit.participating, points), options.precision)
    };
  }

  /**
  * The set of all fitting methods
  *
  * @namespace
  */
  var methods = {
    linear: function linear(data, options) {
      var sum = [0, 0, 0, 0, 0];
      var len = 0;

      for (var n = 0; n < data.length; n++) {
        if (data[n][1] !== null) {
          len++;
          sum[0] += data[n][0];
          sum[1] += data[n][1];
          sum[2] += data[n][0] * data[n][0];
          sum[3] += data[n][0] * data[n][1];
          sum[4] += data[n][1] * data[n][1];
        }
      }

      var run = len * sum[2] - sum[0] * sum[0];
      var rise = len * sum[3] - sum[0] * sum[1];
      var gradient = run === 0 ? 0 : round(rise / run, options.precision);
      var intercept = round(sum[1] / len - gradient * sum[0] / len, options.precision);

      var predict = function predict(x) {
        return [round(x, options.precision), round(gradient * x + intercept, options.precision)];
      };

      var points = data.map(function (point) {
        return predict(point[0]);
      });

      return {
        points: points,
        predict: predict,
        equation: [gradient, intercept],
        r2: round(determinationCoefficient(data, points), options.precision),
        string: intercept === 0 ? 'y = ' + gradient + 'x' : 'y = ' + gradient + 'x + ' + intercept
      };
    },
    exponential: function exponential(data, options) {
      var sum = [0, 0, 0, 0, 0, 0];

      for (var n = 0; n < data.length; n++) {
        if (data[n][1] !== null) {
          sum[0] += data[n][0];
          sum[1] += data[n][1];
          sum[2] += data[n][0] * data[n][0] * data[n][1];
          sum[3] += data[n][1] * Math.log(data[n][1]);
          sum[4] += data[n][0] * data[n][1] * Math.log(data[n][1]);
          sum[5] += data[n][0] * data[n][1];
        }
      }

      var denominator = sum[1] * sum[2] - sum[5] * sum[5];
      var a = Math.exp((sum[2] * sum[3] - sum[5] * sum[4]) / denominator);
      var b = (sum[1] * sum[4] - sum[5] * sum[3]) / denominator;
      var coeffA = round(a, options.precision);
      var coeffB = round(b, options.precision);
      var predict = function predict(x) {
        return [round(x, options.precision), round(coeffA * Math.exp(coeffB * x), options.precision)];
      };

      var points = data.map(function (point) {
        return predict(point[0]);
      });

      return {
        points: points,
        predict: predict,
        equation: [coeffA, coeffB],
        string: 'y = ' + coeffA + 'e^(' + coeffB + 'x)',
        r2: round(determinationCoefficient(data, points), options.precision)
      };
    },
    logarithmic: function logarithmic(data, options) {
      if (resolveFrequencySpec(data, options) !== null) {
        return logarithmicWithFrequencies(data, options);
      }

      var sum = [0, 0, 0, 0];
      var len = data.length;

      for (var n = 0; n < len; n++) {
        if (data[n][1] !== null) {
          sum[0] += Math.log(data[n][0]);
          sum[1] += data[n][1] * Math.log(data[n][0]);
          sum[2] += data[n][1];
          sum[3] += Math.pow(Math.log(data[n][0]), 2);
        }
      }

      var a = (len * sum[1] - sum[2] * sum[0]) / (len * sum[3] - sum[0] * sum[0]);
      var coeffB = round(a, options.precision);
      var coeffA = round((sum[2] - coeffB * sum[0]) / len, options.precision);

      var predict = function predict(x) {
        return [round(x, options.precision), round(round(coeffA + coeffB * Math.log(x), options.precision), options.precision)];
      };

      var points = data.map(function (point) {
        return predict(point[0]);
      });

      return {
        points: points,
        predict: predict,
        equation: [coeffA, coeffB],
        string: 'y = ' + coeffA + ' + ' + coeffB + ' ln(x)',
        r2: round(determinationCoefficient(data, points), options.precision)
      };
    },
    power: function power(data, options) {
      if (resolveFrequencySpec(data, options) !== null) {
        return powerWithFrequencies(data, options);
      }

      var sum = [0, 0, 0, 0, 0];
      var len = data.length;

      for (var n = 0; n < len; n++) {
        if (data[n][1] !== null) {
          sum[0] += Math.log(data[n][0]);
          sum[1] += Math.log(data[n][1]) * Math.log(data[n][0]);
          sum[2] += Math.log(data[n][1]);
          sum[3] += Math.pow(Math.log(data[n][0]), 2);
        }
      }

      var b = (len * sum[1] - sum[0] * sum[2]) / (len * sum[3] - Math.pow(sum[0], 2));
      var a = (sum[2] - b * sum[0]) / len;
      var coeffA = round(Math.exp(a), options.precision);
      var coeffB = round(b, options.precision);

      var predict = function predict(x) {
        return [round(x, options.precision), round(round(coeffA * Math.pow(x, coeffB), options.precision), options.precision)];
      };

      var points = data.map(function (point) {
        return predict(point[0]);
      });

      return {
        points: points,
        predict: predict,
        equation: [coeffA, coeffB],
        string: 'y = ' + coeffA + 'x^' + coeffB,
        r2: round(determinationCoefficient(data, points), options.precision)
      };
    },
    polynomial: function polynomial(data, options) {
      var lhs = [];
      var rhs = [];
      var a = 0;
      var b = 0;
      var len = data.length;
      var k = options.order + 1;

      for (var i = 0; i < k; i++) {
        for (var l = 0; l < len; l++) {
          if (data[l][1] !== null) {
            a += Math.pow(data[l][0], i) * data[l][1];
          }
        }

        lhs.push(a);
        a = 0;

        var c = [];
        for (var j = 0; j < k; j++) {
          for (var _l = 0; _l < len; _l++) {
            if (data[_l][1] !== null) {
              b += Math.pow(data[_l][0], i + j);
            }
          }
          c.push(b);
          b = 0;
        }
        rhs.push(c);
      }
      rhs.push(lhs);

      var coefficients = gaussianElimination(rhs, k).map(function (v) {
        return round(v, options.precision);
      });

      var predict = function predict(x) {
        return [round(x, options.precision), round(coefficients.reduce(function (sum, coeff, power) {
          return sum + coeff * Math.pow(x, power);
        }, 0), options.precision)];
      };

      var points = data.map(function (point) {
        return predict(point[0]);
      });

      var string = 'y = ';
      for (var _i2 = coefficients.length - 1; _i2 >= 0; _i2--) {
        if (_i2 > 1) {
          string += coefficients[_i2] + 'x^' + _i2 + ' + ';
        } else if (_i2 === 1) {
          string += coefficients[_i2] + 'x + ';
        } else {
          string += coefficients[_i2];
        }
      }

      return {
        string: string,
        points: points,
        predict: predict,
        equation: [].concat(_toConsumableArray(coefficients)).reverse(),
        r2: round(determinationCoefficient(data, points), options.precision)
      };
    }
  };

  function createWrapper() {
    var reduce = function reduce(accumulator, name) {
      return _extends({
        _round: round
      }, accumulator, _defineProperty({}, name, function (data, supplied, extraFrequencies) {
        var options = supplied;
        var shorthandFrequencies = null;

        // Accept `regression.logarithmic(data, [frequencies])` and
        // `regression.logarithmic(data, options, frequencies)` as shorthands
        // for an aligned per-row frequency array.
        if (Array.isArray(supplied)) {
          shorthandFrequencies = supplied;
          options = {};
        } else if (Array.isArray(extraFrequencies)) {
          shorthandFrequencies = extraFrequencies;
        }

        var mergedOptions = _extends({}, DEFAULT_OPTIONS, options || {});
        if (shorthandFrequencies !== null && mergedOptions.frequencies === undefined) {
          mergedOptions.frequencies = shorthandFrequencies;
        }

        return methods[name](data, mergedOptions);
      }));
    };

    return Object.keys(methods).reduce(reduce, {});
  }

  module.exports = createWrapper();
});
