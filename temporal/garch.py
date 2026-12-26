"""Independent simulation of the fixed-parameter GARCH-t benchmark.

Run python garch.py from any directory. The adjacent prices directory provides
one Date,Asset,Adjusted CSV per ticker. Training ends with the last observed
return of the last training target. Forecasts use only information observed
through the closing price of the forecast date.
"""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.signal import lfilter
from scipy.special import expit, gammaln, logit
from scipy.stats import t


ROOT = Path(__file__).resolve().parent
ASSETS = ('PAVE', 'KO', 'BTC-USD', 'PPLT', 'GLD', 'SLV', 'EWZ', 'ETH-USD', 'INDA')
TAUS = np.array([.05, .10, .25, .50, .75, .90, .95])
HORIZON = 30
WARMUP = 22
DRAWS = 20_000
SEED = 20261226
SCALE = 100.


def unpack(theta):
    persistence = .9999 * expit(theta[1])
    alpha = persistence * expit(theta[2])
    return np.exp(theta[0]), alpha, persistence - alpha, 2 + np.exp(theta[3])


def variances(squared, parameters, initial):
    """v[i] conditions on the first i returns, including the one at price i."""
    omega, alpha, beta, _ = parameters
    next_variance, _ = lfilter([1.], [1., -beta], omega + alpha * squared,
                               zi=[beta * initial])
    return np.r_[initial, next_variance]


def fit(training):
    """Four bounded, conditional Student-t likelihood fits as in the R study."""
    squared = training ** 2
    initial = squared.mean()
    if len(training) < 80 or not np.isfinite(initial) or initial <= 0:
        raise ValueError("Invalid GARCH training returns")
    lower = np.array([np.log(max(initial * 1e-10, 1e-15)), -12, -12, np.log(.05)])
    upper = np.array([np.log(initial * 100 + 1), 12, 12, np.log(198.)])

    def nll(theta):
        parameters = unpack(theta)
        nu = parameters[-1]
        v = variances(squared, parameters, initial)[:-1]
        denominator = (nu - 2) * v
        normalizer = gammaln(nu / 2) - gammaln((nu + 1) / 2)
        return len(training) * normalizer + .5 * (
            np.log(np.pi * denominator) + (nu + 1) * np.log1p(squared / denominator)
        ).sum()

    def gradient(theta):
        # Match optim's bounded central differences at its default step.
        gradient_values = np.empty(4)
        for k, step in enumerate(np.eye(4) * .001):
            right = np.minimum(theta + step, upper)
            left = np.maximum(theta - step, lower)
            gradient_values[k] = (nll(right) - nll(left)) / (right[k] - left[k])
        return gradient_values

    starts = [(.05, .90, 8), (.10, .85, 5), (.03, .95, 12), (.15, .80, 4)]
    accepted = []
    for j, (a, b, nu) in enumerate(starts, start=1):
        start = [np.log(initial * (1 - a - b)), logit((a + b) / .9999),
                 logit(a / (a + b)), np.log(nu - 2)]
        result = minimize(nll, start, method='L-BFGS-B', jac=gradient,
                          bounds=list(zip(lower, upper)),
                          options=dict(maxiter=2000, maxcor=5, gtol=0.,
                                       ftol=1e7 * np.finfo(float).eps))
        if result.success and np.isfinite(result.fun):
            accepted.append((result.fun, j, unpack(result.x)))
    if not accepted:
        raise RuntimeError("No GARCH starting point converged")
    loss, index, parameters = min(accepted)
    omega, alpha, beta, nu = parameters
    assert omega > 0 and 0 < alpha + beta < 1 and nu > 2
    return parameters, initial, dict(NLL=loss, BestStart=index, Accepted=len(accepted),
                                     OmegaPercentReturnUnits=omega, Alpha=alpha,
                                     Beta=beta, Nu=nu)


def simulate(rng, parameters, initial):
    omega, alpha, beta, nu = parameters
    variance = np.full(DRAWS, initial)
    paths = rng.standard_t(nu, size=(HORIZON, DRAWS))
    np.square(paths, out=paths)
    paths *= (nu - 2) / nu
    for shocks in paths:
        shocks *= variance
        variance = omega + alpha * shocks + beta * variance
    np.cumsum(paths, axis=0, out=paths)
    quantiles = np.quantile(paths, TAUS, axis=1, method='median_unbiased',
                            overwrite_input=True).T / SCALE**2
    assert np.isfinite(quantiles).all() and quantiles.min() >= 0
    assert (np.diff(quantiles, axis=0) >= 0).all() and (np.diff(quantiles, axis=1) >= 0).all()
    return quantiles


def forecast(asset):
    name = asset.replace('-', '_') + '_adjusted.csv'
    frame = pd.read_csv(ROOT / 'prices' / name, parse_dates=['Date'], float_precision='round_trip')
    dates = pd.DatetimeIndex(frame.Date)
    prices = frame.Adjusted.to_numpy(dtype=float)
    assert dates.is_monotonic_increasing and dates.is_unique
    assert (frame.Asset == asset).all() and np.isfinite(prices).all() and prices.min() > 0
    assert dates[0].year == 2019 and dates[-1].year == 2025
    before = dates.searchsorted('2025-01-01')
    n = before - WARMUP - HORIZON
    fit_end = WARMUP + int(.6 * n) - 1 + HORIZON
    old_start = WARMUP + int(.8 * n) + HORIZON
    periods = [('Earlier', np.arange(old_start, before - HORIZON)),
               ('2025', np.arange(before, len(prices) - HORIZON))]
    returns = np.diff(np.log(prices))
    x = SCALE * returns
    parameters, initial, diagnostics = fit(x[:fit_end])
    assert fit_end < old_start
    v = variances(x**2, parameters, initial)
    seed = SEED + ASSETS.index(asset)
    rng = np.random.default_rng(seed)
    nu = parameters[-1]
    first_step = ((nu - 2) / nu) * t.ppf((1 + TAUS) / 2, nu)**2 / SCALE**2
    output, checks = [], []
    for label, origins in periods:
        # Verify that later returns cannot change the first forecast state.
        first = origins[0]
        perturbed = x.copy()
        perturbed[first:] += .123
        alt = variances(perturbed**2, parameters, initial)
        assert np.array_equal(v[:first + 1], alt[:first + 1])
        surface = np.stack([simulate(rng, parameters, v[i]) for i in origins])
        # x[i] is the return from price i to price i+1.
        future = np.lib.stride_tricks.sliding_window_view(returns**2, HORIZON)[origins]
        error = future.cumsum(axis=1)[:, :, None] - surface
        pinball = (error * (TAUS - (error < 0))).mean(axis=(1, 2))
        calibration_mae = np.abs((error <= 0).mean(axis=(0, 1)) - TAUS).mean()
        analytic = v[origins, None] * first_step
        first_step_bias = np.abs((surface[:, 0] / analytic).mean(axis=0) - 1).max()
        output.append(pd.DataFrame(dict(Asset=asset, Date=dates[origins], GARCH=pinball)))
        checks.append(dict(Asset=asset, Period=label, Origins=len(origins),
                           Start=dates[first], End=dates[origins[-1]], MeanPinball=pinball.mean(),
                           CalibrationMAE=calibration_mae, TrainingReturns=fit_end,
                           FitEndDate=dates[fit_end], **diagnostics, Draws=DRAWS, Seed=seed,
                           FuturePerturbationStateError=0, MaxH1MeanRelativeError=first_step_bias))
    print(asset, "completed", flush=True)
    return pd.concat(output), pd.DataFrame(checks)


if __name__ == '__main__':
    results = ROOT / 'results'
    results.mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        forecasts, diagnostics = zip(*pool.map(forecast, ASSETS))
    pd.concat(forecasts).to_csv(results / 'garch.csv', index=False)
    pd.concat(diagnostics).to_csv(results / 'garch_validation.csv', index=False)
