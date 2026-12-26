"""Run from the repository root as python3 numerics/geometry_study.py analysis.
Adapt the earlier depth statistics to the common quantile model.
The imported numerical routines read the analysis directory from sys.argv[1].
"""
from pathlib import Path
import subprocess
import ctypes
import ablation as qr
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / 'output'
# The same order is used for each depth, including unit weights.
GRID = [(0., .01)] + [(gamma, floor) for floor in (.01, .05, .10)
                       for gamma in (.5, 1., 2.)]


def mad(values):
    value = np.median(np.abs(values - np.median(values)))
    if value <= 0:
        raise ValueError("Degenerate MAD in archived sample")
    return value


def scores(paths):
    """Matched, explicitly specified adaptations, not replays of ridge estimators."""
    n, h = paths.shape
    if np.any(paths[:, -1] <= 0) or np.any(np.diff(paths, axis=1) < 0):
        raise ValueError("Expected cumulative squared returns with a positive total")
    u = (np.arange(h) + .5) / h
    cdf = paths / paths[:, -1:]
    discrete = np.stack([np.searchsorted(c, u) + 1 for c in cdf])
    delta = np.linalg.norm(discrete - discrete.mean(axis=0), axis=1)
    wasserstein = 1 / (1 + delta / mad(delta))
    # Generalized inverse at the first occurrence of each cumulative mass.
    inverse = []
    for c in cdf:
        knots, pos = np.unique(np.r_[0., c], return_index=True)
        inverse.append(np.interp(u, knots, pos))
    inverse = np.stack(inverse)
    distance = np.sqrt(((inverse - np.median(inverse, axis=0)) ** 2).mean(axis=1))
    level = np.log1p(paths[:, -1])
    shape = distance / (1.4826 * mad(distance))
    scale = np.abs(level - np.median(level)) / (1.4826 * mad(level))
    shape = np.minimum(shape, np.quantile(shape, .99, method="median_unbiased"))
    scale = np.minimum(scale, np.quantile(scale, .99, method="median_unbiased"))
    ranks = qr.centrality(paths)
    result = {'Path': ranks.mean(axis=1), 'Terminal': ranks[:, -1], 'W': wasserstein}
    for name, a in [('Scale', 0.), ('H40', .4), ('H80', .8)]:
        result[name] = np.exp(-a * shape**2 - (1 - a) * scale**2)
    # Exponentiation at very large robust distances can underflow to zero.
    # The common positive floor on preliminary weights handles those cases.
    assert all(d.shape == (n,) and np.all(d >= 0.) and d.max() > 0.
               and np.all(d <= 1.) for d in result.values())
    return result


def check_projection(asset, dates, y, raw, fitted):
    # The bound in the article holds for the exact projection. These are finite-tolerance checks.
    rows = []
    raw_loss = qr.loss(y, raw)
    new_loss = qr.loss(y, fitted)
    for date, m, q, reduction in zip(dates, raw, fitted, raw_loss - new_loss):
        horizon_only = np.stack([qr.pava(column) for column in m.T], axis=1)
        violation = max(0., -horizon_only.min(), -np.diff(horizon_only, axis=1).min())
        bound = ((q - m) * qr.TAU).mean()
        rows.append([asset, date, np.abs(m - q).max(), violation, bound, reduction])
    return rows


def fit_asset(asset):
    qr.audit = dict(Asset=asset, Fits=0, Fallback=0, LPChecks=0,
                    MaxRelativeLPGap=0., MaxViolation=0.)
    x, y, dates, ends = qr.get_data(asset)
    ntrain = int(.60 * len(y))
    nfit = int(.80 * ntrain)
    first_test = int(.80 * len(y)) + qr.H
    valid = slice(nfit + qr.H, ntrain)
    assert ends[nfit-1] < dates[valid.start] and ends[ntrain-1] < dates[first_test]
    training = scores(y[:nfit])
    full = scores(y[:ntrain])
    validation = []
    outputs = []
    diagnostics = []
    decisions = {}
    for label, depth in training.items():
        candidates = []
        for gamma, floor in GRID:
            weight = qr.weights(depth, gamma, floor)
            fit = qr.estimate(x[:nfit], y[:nfit], weight)
            pred = qr.predict(x[valid], fit)
            loss = qr.loss(y[valid], pred).mean()
            candidates.append((loss, gamma, floor))
            validation.append([asset, label, gamma, floor, loss])
        decisions[label] = min(candidates, key=lambda row: row[0])
    test_y = y[first_test:]
    origin = pd.DataFrame({'Asset':asset, 'Date':dates[first_test:]})
    for label, (_, gamma, floor) in decisions.items():
        weight = qr.weights(full[label], gamma, floor)
        beta = qr.estimate(x[:ntrain], y[:ntrain], weight, check=True)
        raw = np.stack([beta @ features for features in x[first_test:]])
        fitted = np.stack([qr.project(m) for m in raw])
        if label == 'Path':
            diagnostics = check_projection(asset, dates[first_test:], test_y, raw, fitted)
        origin[label] = qr.loss(test_y, fitted)
        calibration = np.abs((test_y[:, :, None] <= fitted).mean(axis=(0, 1)) - qr.TAU)
        outputs.append([asset, label, gamma, floor, origin[label].mean(), calibration.mean()])
    check = pd.read_csv(OUTPUT / 'ablation_by_origin.csv')
    check = check[check.Asset == asset].reset_index(drop=True)
    assert np.array_equal(origin.Date, check.Date)
    print(asset, decisions['Path'], flush=True)
    np.testing.assert_allclose(origin.Path, check.RefitCheck, atol=1e-12, rtol=0)
    np.testing.assert_allclose(origin.Terminal, check.TerminalTuned, atol=1e-12, rtol=0)
    return outputs, validation, origin, diagnostics, qr.audit


if __name__ == '__main__':
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',str(HERE/'qr.cpp'),
                    '-o',str(HERE/'qr.so')], check=True)
    qr.grid = ctypes.CDLL(str(HERE / 'qr.so')).grid
    qr.grid.argtypes = [ctypes.c_int] * 3 + [np.ctypeslib.ndpointer(flags='C_CONTIGUOUS')] * 7
    qr.grid.restype = None
    data = [fit_asset(a) for a in qr.ASSETS]
    test, inner, losses, bounds, audit = zip(*data)
    for name, rows, header in [
        ('geometry_scores',test,'Asset Method Gamma Floor Pinball CalibrationMAE'),
        ('geometry_validation',inner,'Asset Method Gamma Floor Pinball'),
        ('geometry_projection',bounds,'Asset Date Change HorizonViolation LowerBound Reduction')]:
        frame = pd.DataFrame([line for block in rows for line in block], columns=header.split())
        frame.to_csv(OUTPUT / (name+'.csv'), index=False)
    pd.concat(losses, ignore_index=True).to_csv(OUTPUT/'geometry_losses.csv',index=False)
    pd.DataFrame(audit).to_csv(OUTPUT/'geometry_checks.csv', index=False)
