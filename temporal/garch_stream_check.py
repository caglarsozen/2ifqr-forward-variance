"""Check five-asset test losses with the archived R estimates and fresh draws.

The original R function stable_seed_from_key can reuse seeds at different
origins. Here one generator advances over all test dates of each asset.
Only the Monte Carlo implementation changes. The comparison uses the
original frozen prices, filters, probability levels and test dates.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from garch import DRAWS, HORIZON, SCALE, TAUS, simulate, variances


DATA = Path(__file__).resolve().parents[1] / "analysis"
TABLES = DATA / "tables_csv"
MASTER = 20261227


def original_seed(asset, position):
    # R's paste() joins scalar arguments with spaces before collapsing the vector.
    key = f"garch-main {asset} {position}"
    offset = sum(index * ord(char) for index, char in enumerate(key, start=1))
    return (20260818 + offset) % 2147483646 + 1


def evaluate(task):
    asset, stream = task
    params = pd.read_csv(TABLES / "r1_garch_parameters.csv", float_precision="round_trip")
    model = params.set_index("Asset", verify_integrity=True).loc[asset]
    name = asset.replace("-", "_") + "_adjusted.csv"
    prices = pd.read_csv(DATA / "data_raw" / name, float_precision="round_trip")
    dates = pd.Index(prices.Date)
    timing = pd.read_csv(TABLES / "r1_garch_forecast_origins.csv")
    test = timing[(timing.Asset == asset) & (timing.Partition == "test")]
    origins = dates.get_indexer(test.OriginDate)
    assert dates.is_unique and dates.is_monotonic_increasing
    assert len(origins) and (np.diff(origins) == 1).all()
    assert origins[0] > model.TrainingReturns and origins[-1] + HORIZON < len(prices)
    assert dates[model.TrainingReturns] == model.FitEndDate
    assert model.ReturnScale == SCALE and (test.Draws == DRAWS).all()
    params = (model.OmegaPercentReturnUnits, model.Alpha, model.Beta, model.Nu)
    returns = np.diff(np.log(prices.Adjusted.to_numpy()))
    squared = (SCALE * returns) ** 2
    state = variances(squared, params, squared[:model.TrainingReturns].mean())
    rng = np.random.default_rng(stream)
    forecasts = np.stack([simulate(rng, params, state[i]) for i in origins])
    targets = np.lib.stride_tricks.sliding_window_view(returns**2, HORIZON)[origins]
    error = targets.cumsum(axis=1)[:, :, None] - forecasts
    loss = (error * (TAUS - (error < 0))).mean()
    mae = np.abs((error <= 0).mean(axis=(0, 1)) - TAUS).mean()
    # Convert price positions to the one-based indices used by R.
    seeds = {original_seed(asset, i + 1) for i in origins}
    return dict(Asset=asset, Origins=len(origins), OriginalSeeds=len(seeds),
                FreshLoss=loss, FreshMAE=mae)


def main():
    # First PAVE test date. Unique counts alone cannot detect a constant seed offset.
    assert original_seed("PAVE", 1219) == 20274940
    metrics = pd.read_csv(TABLES / "r1_distributional_benchmark_metrics.csv",
                          float_precision="round_trip")
    baseline = metrics[metrics.Method == "Student-t GARCH(1,1)"].set_index("Asset")
    streams = np.random.SeedSequence(MASTER).spawn(len(baseline))
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(evaluate, zip(baseline.index, streams)))
    summary = pd.DataFrame(results).set_index("Asset", verify_integrity=True)
    summary["ArchivedLoss"] = baseline.MeanPinball
    summary["ArchivedMAE"] = baseline.CalibrationMAE
    summary["LossChangePct"] = 100 * (summary.FreshLoss / summary.ArchivedLoss - 1)
    print(summary.to_csv(), end="")


if __name__ == "__main__":
    main()
