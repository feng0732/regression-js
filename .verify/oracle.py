#!/usr/bin/env python3
"""Independent oracle for regression-js per-row frequencies.

Generates compressed tables, computes the weighted least-squares answer
with NumPy (cross-checked against explicit expansion + lstsq), drives
the Node implementation via node_check.cjs, and compares every public
value against a 1e-9 tolerance.

Run: python3 .verify/oracle.py
"""
import json
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CASES_PATH = os.path.join(HERE, "cases.json")
GOT_PATH = os.path.join(HERE, "got.json")

TOL = 1e-9
PRECISION = 15


def js_round(value, precision):
    """Mirror JS Math.round(v * 10**p) / 10**p (half away from zero)."""
    if not math.isfinite(value):
        return value
    factor = 10 ** precision
    scaled = value * factor
    rounded = math.floor(abs(scaled) + 0.5) * (1 if scaled >= 0 else -1)
    return rounded / factor


def weighted_fit_log(rows):
    """rows: list of (x, y, w). Returns (a, b) for y = a + b ln x."""
    x = np.array([r[0] for r in rows], dtype=np.float64)
    y = np.array([r[1] for r in rows], dtype=np.float64)
    w = np.array([r[2] for r in rows], dtype=np.float64)
    u = np.log(x)
    W = w.sum()
    Su = (w * u).sum()
    Sv = (w * y).sum()
    Suu = (w * u * u).sum()
    Suv = (w * u * y).sum()
    det = W * Suu - Su * Su
    b = (W * Suv - Su * Sv) / det
    a = (Sv - b * Su) / W
    return float(a), float(b)


def weighted_fit_power(rows):
    """Returns (A, B) for ln y = A + B ln x, i.e. y = exp(A) x^B."""
    x = np.array([r[0] for r in rows], dtype=np.float64)
    y = np.array([r[1] for r in rows], dtype=np.float64)
    w = np.array([r[2] for r in rows], dtype=np.float64)
    u = np.log(x)
    v = np.log(y)
    W = w.sum()
    Su = (w * u).sum()
    Sv = (w * v).sum()
    Suu = (w * u * u).sum()
    Suv = (w * u * v).sum()
    det = W * Suu - Su * Su
    b = (W * Suv - Su * Sv) / det
    a = (Sv - b * Su) / W
    return float(a), float(b)


def expanded_lstsq(rows, model):
    """Cross-check: expand integer frequencies and solve with lstsq."""
    xs, ys = [], []
    for x, y, w in rows:
        for _ in range(int(w)):
            xs.append(x)
            ys.append(y)
    x = np.array(xs, dtype=np.float64)
    y = np.array(ys, dtype=np.float64)
    u = np.log(x)
    if model == "logarithmic":
        design = np.column_stack([np.ones_like(u), u])
        coef, *_ = np.linalg.lstsq(design, y, rcond=None)
        return float(coef[0]), float(coef[1])
    v = np.log(y)
    design = np.column_stack([np.ones_like(u), u])
    coef, *_ = np.linalg.lstsq(design, v, rcond=None)
    return float(coef[0]), float(coef[1])


def r2_original_scale(rows, coeff_public, model, precision):
    """Weighted R2 using the library's rounded public coefficients and
    rounded predictions, exactly like the JS implementation."""
    if model == "logarithmic":
        a, b = coeff_public
        def predict_y(x):
            return js_round(js_round(a + b * math.log(x), precision), precision)
    else:
        a, b = coeff_public
        def predict_y(x):
            return js_round(js_round(a * (x ** b), precision), precision)

    W = sum(w for _, _, w in rows)
    mean = sum(w * y for _, y, w in rows) / W
    ssyy = sum(w * (y - mean) ** 2 for _, y, w in rows)
    sse = sum(w * (y - predict_y(x)) ** 2 for x, y, w in rows)
    if ssyy == 0:
        return float("nan")
    return js_round(1 - sse / ssyy, precision)


def make_cases():
    rng = np.random.default_rng(640640)
    cases = []
    cid = 0

    conventions = ["tuple", "options-frequencies", "options-weights", "options-counts", "object"]

    for model in ("logarithmic", "power"):
        for trial in range(80):
            n = int(rng.integers(3, 9))
            rows = []
            for _ in range(n):
                x = float(1 + rng.random() * 9)
                w = int(rng.integers(1, 8))
                if model == "logarithmic":
                    a = float(-3 + rng.random() * 6)
                    b = float(-4 + rng.random() * 8)
                    y = a + b * math.log(x) + float((rng.random() - 0.5) * 0.6)
                else:
                    a = float(0.5 + rng.random() * 4)
                    b = float(-2 + rng.random() * 5)
                    y = a * (x ** b) * math.exp(float((rng.random() - 0.5) * 0.06))
                rows.append([x, y, w])

            conv = conventions[trial % len(conventions)]
            if model == "logarithmic":
                a_true, b_true = weighted_fit_log(rows)
                a_exp, b_exp = expanded_lstsq(rows, model)
            else:
                a_true, b_true = weighted_fit_power(rows)
                a_exp_log, b_exp = expanded_lstsq(rows, model)
                a_true_raw = math.exp(a_true)
                a_exp = math.exp(a_exp_log)
            if model == "logarithmic":
                assert abs(a_true - a_exp) < 1e-10 and abs(b_true - b_exp) < 1e-10, \
                    (model, trial, a_true, a_exp, b_true, b_exp)
                eq_expected = [js_round(a_true, PRECISION), js_round(b_true, PRECISION)]
            else:
                assert abs(a_true - a_exp_log) < 1e-10 and abs(b_true - b_exp) < 1e-10, \
                    (model, trial, a_true, a_exp_log, b_true, b_exp)
                eq_expected = [js_round(math.exp(a_true), PRECISION), js_round(b_true, PRECISION)]

            r2_expected = r2_original_scale(rows, eq_expected, model, PRECISION)

            probe_xs = [0.7, 2.3, 5.5, 11.0]
            predict_expected = []
            for x in probe_xs:
                if model == "logarithmic":
                    yhat = js_round(js_round(eq_expected[0] + eq_expected[1] * math.log(x),
                                             PRECISION), PRECISION)
                else:
                    yhat = js_round(js_round(eq_expected[0] * (x ** eq_expected[1]),
                                             PRECISION), PRECISION)
                predict_expected.append([js_round(x, PRECISION), yhat])

            points_expected = []
            for x, _y, _w in rows:
                if model == "logarithmic":
                    yhat = js_round(js_round(eq_expected[0] + eq_expected[1] * math.log(x),
                                             PRECISION), PRECISION)
                else:
                    yhat = js_round(js_round(eq_expected[0] * (x ** eq_expected[1]),
                                             PRECISION), PRECISION)
                points_expected.append([js_round(x, PRECISION), yhat])

            cases.append({
                "id": f"{model}-{cid}",
                "model": model,
                "precision": PRECISION,
                "convention": conv,
                "rows": rows,
                "expect": {
                    "equation": eq_expected,
                    "r2": r2_expected,
                    "points": points_expected,
                    "predict": predict_expected,
                    "probeXs": probe_xs,
                },
            })
            cid += 1

    # Large total frequency (1e8), short table, exact curves.
    cases.append({
        "id": "log-huge-1e8",
        "model": "logarithmic",
        "precision": 12,
        "convention": "tuple",
        "rows": [[1, 0.0, 40_000_000], [10, math.log(10) * 10, 60_000_000]],
        "expect": {"equation": [0.0, 10.0], "r2": 1.0,
                   "points": [[1, 0], [10, js_round(10 * math.log(10), 12)]],
                   "predict": [[5, js_round(10 * math.log(5), 12)]],
                   "probeXs": [5]},
    })
    cases.append({
        "id": "power-huge-1e8",
        "model": "power",
        "precision": 12,
        "convention": "tuple",
        "rows": [[1, 2.0, 40_000_000], [10, 2000.0, 60_000_000]],
        "expect": {"equation": [2.0, 3.0], "r2": 1.0,
                   "points": [[1, 2], [10, 2000]],
                   "predict": [[7, 686]],
                   "probeXs": [7]},
    })

    # Exclusion cases: decoys with null response / zero / invalid frequency.
    cases.append({
        "id": "log-exclusions",
        "model": "logarithmic",
        "precision": PRECISION,
        "convention": "tuple",
        "rows": [
            [1, 0.0, 2],
            [2, None, 99],
            [3, 10.98612289, 0],
            [4, 13.8629436112, 5],
            [5, 16.0943791243, None],
            [6, "__NaN__", 3],
        ],
        "expect": None,  # compared against expanded valid reference in JS side
        "referenceRows": [[1, 0.0, 2], [4, 13.8629436112, 5]],
    })
    cases.append({
        "id": "power-exclusions",
        "model": "power",
        "precision": PRECISION,
        "convention": "tuple",
        "rows": [
            [1, 2.0, 2],
            [2, None, 99],
            [2, 4.0, 0],
            [3, 54.0, 4],
            [4, 128.0, -3],
            [2, 0.0, 5],
            [5, 250.0, "__Infinity__"],
        ],
        "expect": None,
        "referenceRows": [[1, 2.0, 2], [3, 54.0, 4]],
    })

    with open(CASES_PATH, "w") as fh:
        json.dump({"cases": cases}, fh, allow_nan=True)
    return cases


def compare_cases(cases, got):
    failures = []
    max_err = {"equation": 0.0, "r2": 0.0, "predict": 0.0, "points": 0.0,
               "predict-x": 0.0, "points-x": 0.0}

    def check_close(cid, what, actual, expected):
        if expected is None and (isinstance(actual, float) and math.isnan(actual)):
            return
        try:
            diff = abs(float(actual) - float(expected))
        except (TypeError, ValueError):
            diff = float("inf") if actual != expected else 0.0
        max_err[what] = max(max_err.get(what, 0.0), diff)
        if diff > TOL:
            failures.append(f"{cid} {what}: actual={actual!r} expected={expected!r} diff={diff}")

    got_by_id = {g["id"]: g for g in got["results"]}
    for case in cases:
        cid = case["id"]
        g = got_by_id.get(cid)
        if g is None:
            failures.append(f"{cid}: no node result")
            continue
        if g.get("error"):
            failures.append(f"{cid}: node error: {g['error']}")
            continue
        if case["expect"] is None:
            # Exclusion cases are checked by the node runner against its own
            # expanded reference and report refMatch; record that.
            if not g.get("refMatch"):
                failures.append(f"{cid}: exclusion result does not match expanded reference: {json.dumps(g)[:400]}")
            continue
        exp = case["expect"]
        for i, (a, e) in enumerate(zip(g["equation"], exp["equation"])):
            check_close(cid, "equation", a, e)
        check_close(cid, "r2", g["r2"], exp["r2"])
        for i, (ap, ep) in enumerate(zip(g["predict"], exp["predict"])):
            check_close(cid, "predict", ap[1], ep[1])
            check_close(cid, "predict-x", ap[0], ep[0])
        for i, (ap, ep) in enumerate(zip(g["points"], exp["points"])):
            check_close(cid, "points", ap[1], ep[1])
            check_close(cid, "points-x", ap[0], ep[0])

    return failures, max_err


def main():
    cases = make_cases()
    proc = subprocess.run(
        ["node", os.path.join(HERE, "node_check.cjs")],
        cwd=ROOT, capture_output=True, text=True, timeout=120,
    )
    if proc.returncode != 0:
        print("NODE RUNNER FAILED")
        print(proc.stdout)
        print(proc.stderr)
        sys.exit(2)
    with open(GOT_PATH) as fh:
        got = json.load(fh)
    failures, max_err = compare_cases(cases, got)
    print(f"cases={len(cases)} tolerance={TOL}")
    print("max abs errors:", {k: f"{v:.3e}" for k, v in max_err.items()})
    if failures:
        print(f"FAILURES ({len(failures)}):")
        for f in failures[:40]:
            print(" -", f)
        sys.exit(1)
    print("ORACLE PASS: all weighted outputs match independent NumPy/expanded reference")


if __name__ == "__main__":
    main()
