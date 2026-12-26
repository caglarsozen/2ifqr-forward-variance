"""Paired moving-block inference with the original training configurations frozen.

Run python paired.py /path/to/analysis [--output /path/to/output]. The output
directory must contain garch_origin_losses.csv (see regenerate_garch.R) and,
unless --baseline-only is passed, ablation_by_origin.csv. All loss differences
are comparator minus target. Test rows, not model fits, are resampled.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

ASSETS = ["PAVE", "KO", "BTC-USD", "PPLT", "GLD"]
LENGTHS = [10, 20, 30, 45, 60]
N_DRAWS = 50_000
BASE = 20_260_818
TAU = np.array([.05, .1, .25, .5, .75, .9, .95])
METHODS = {
    "Unweighted": "QR + exact 2I+",
    "Climatology": "Training climatology",
    "Persistence": "Curve persistence",
    "Rolling": "Rolling historical quantiles",
    "GARCH": "Student-t GARCH(1,1)",
}
METHOD_SEEDS = {"Unweighted": 3, "Climatology": 6, "Persistence": 7, "Rolling": 8}
EXTRA = [
    ("Terminal", "Selected"), ("TerminalTuned", "Selected"),
    ("Updated", "Selected"), ("Rolling", "MatchedQR"),
    ("Rolling", "Updated"), ("MatchedQR", "Updated"),
    ("UpdatedFrozen", "Updated"), ("MatchedQRFrozen", "MatchedQR"),
]


def keyed_seed(prefix, asset):
    # Equivalent to stable_seed_from_key() for these two arguments in the archive.
    key = prefix + " " + asset
    return (BASE + sum(i * ord(c) for i, c in enumerate(key, 1))) % 2147483646 + 1


def r_mt(seed):
    """Initialize NumPy MT19937 with R's set.seed() state layout."""
    for _ in range(51):
        seed = (69069 * seed + 1) % 2**32
    state = np.empty(624, dtype=np.uint32)
    for j in range(624):
        seed = (69069 * seed + 1) % 2**32
        state[j] = seed
    gen = np.random.MT19937()
    gen.state = {"bit_generator": "MT19937", "state": {"key": state, "pos": 624}}
    return gen


def draw_starts(n, length, reps, seed):
    """Reproduce R sample.int(..., replace=TRUE) rejection for small ranges."""
    count = n - length + 1
    if not 1 < count < 65536:
        raise ValueError("Block-start range must have 2 to 65535 elements.")
    width = (n + length - 1) // length
    needed = reps * width
    generator = r_mt(seed)
    mask = (1 << (count - 1).bit_length()) - 1
    batches = []
    while needed > 0:
        size = int(needed * (mask + 1) / count * 1.02) + 100
        uniform = generator.random_raw(size)
        sample = (uniform >> 16) & mask
        valid = sample[sample < count].astype(np.int32)
        batches.append(valid)
        needed -= len(valid)
    return np.concatenate(batches)[:reps * width].reshape(reps, width)


def resample(differences, length, seed, reps=N_DRAWS):
    """Uncentered means of concatenated blocks, with only the last block trimmed."""
    x = np.asarray(differences, float)
    if x.ndim == 1:
        x = x[:, None]
    n, columns = x.shape
    if not np.isfinite(x).all():
        raise ValueError("Missing or infinite paired loss.")
    starts = draw_starts(n, length, reps, seed)
    sums = np.vstack([np.zeros((1, columns)), x.cumsum(axis=0)])
    block = sums[length:] - sums[:-length]
    final_length = n - (starts.shape[1] - 1) * length
    tail = sums[final_length:] - sums[:-final_length]
    draws = tail[starts[:, -1]]
    for j in range(starts.shape[1] - 1):
        draws += block[starts[:, j]]
    return draws / n


def summarize(draws):
    lo, hi = np.quantile(draws, [.025, .975], axis=0, method="median_unbiased")
    left = np.sum(draws <= 0, axis=0)
    right = np.sum(draws >= 0, axis=0)
    p = np.minimum(1, 2 * (1 + np.minimum(left, right)) / (len(draws) + 1))
    return lo, hi, p, left, right


def holm(pvalues):
    values = np.array(pvalues)
    if len(values) != 5:
        raise ValueError("Incomplete five-asset family.")
    order = np.argsort(values)
    corrected = np.empty_like(values)
    corrected[order] = np.minimum(1, np.maximum.accumulate(np.arange(5, 0, -1) * values[order]))
    return corrected


def historical_losses(base, asset, dates):
    filename = asset.replace("-", "_") + "_adjusted.csv"
    prices = pd.read_csv(base / "data_raw" / filename)
    ret2 = np.r_[np.nan, np.diff(np.log(prices.Adjusted))**2]
    origins = np.arange(22, len(ret2) - 30)
    curves = np.cumsum(ret2[origins[:, None] + np.arange(1, 31)], axis=1)
    test = np.arange(int(.8 * len(curves)) + 30, len(curves))
    np.testing.assert_array_equal(prices.Date.to_numpy()[origins[test]], dates)
    truth = curves[test]
    training = curves[:int(.6 * len(curves))]
    climate = np.quantile(training, TAU, axis=0, method="median_unbiased").T
    past = np.cumsum(ret2[origins[test, None] - np.arange(30)], axis=1)
    # A completed path is eligible only if its terminal date precedes the origin.
    rolling = np.array([np.quantile(curves[i-30-252:i-30], TAU, axis=0,
                                    method="median_unbiased").T for i in test])

    def loss(surface):
        error = truth[:, :, None] - surface
        return (error * (TAU - (error < 0))).mean(axis=(1, 2))

    return {"Climatology": loss(climate), "Persistence": loss(past[:, :, None]),
            "Rolling": loss(rolling)}


def dimensions(asset, n, length, seed):
    return dict(Asset=asset, TestN=n, BlockLength=length, BlockEquivalents=n / length,
                FullBlocks=n // length, Remainder=n % length, ResampledBlocks=(n+length-1)//length,
                AvailableStarts=n-length+1, Replications=N_DRAWS, Seed=seed)


def paired_record(asset, length, seed, comparator, target, vector, values):
    x = vector[comparator] - vector[target]
    lo, hi, p, left, right = values
    factor = 100 / np.mean(vector[comparator])
    return dict(**dimensions(asset, len(x), length, seed), Comparator=comparator,
                Target=target, MeanGain=x.mean(), Lower95=lo, Upper95=hi, GainPct=factor*x.mean(),
                LowerPct=factor*lo, UpperPct=factor*hi, RawP=p, CountLE0=left, CountGE0=right)


def verify_against_archive(asset, method, difference, draws, archive, rows):
    reference = archive[(archive.Asset == asset) & (archive.Comparator == METHODS[method])].iloc[0]
    lo, hi, p, _, _ = summarize(draws[:2000])
    actual = [difference.mean(), lo.item(), hi.item(), p.item()]
    expected = [reference.MeanPinballGainOfSelected, reference.Lower95,
                reference.Upper95, reference.RawTwoSidedPValue]
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
    rows.append(dict(Asset=asset, Comparator=method, MeanError=actual[0]-expected[0],
                     LowerError=actual[1]-expected[1], UpperError=actual[2]-expected[2],
                     RawPError=actual[3]-expected[3], ReferenceReps=2000, BlockLength=30))


def evaluate(base, dest, include_extra):
    tables = base / "tables_csv"
    horizon = pd.read_csv(tables / "r1_horizon_origin_losses.csv")
    old_h = pd.read_csv(tables / "r1_horizon_loss_differences.csv")
    old = pd.concat([pd.read_csv(tables / name)
                     for name in ["paired_loss_inference.csv", "r1_garch_paired_inference.csv"]])
    garch = pd.read_csv(dest / "garch_origin_losses.csv")
    if include_extra:
        alternatives = pd.read_csv(dest / "ablation_by_origin.csv")
    rows, by_horizon, checks, regenerated = [], [], [], []
    for asset in ASSETS:
        panel = horizon[horizon.Asset == asset].pivot(index="OriginDate", columns="Horizon",
                                                      values=["UnweightedLoss", "SelectedLoss"])
        unweighted, selected = panel.UnweightedLoss.to_numpy(), panel.SelectedLoss.to_numpy()
        n = len(panel)
        assert unweighted.shape == ((398 if asset == "BTC-USD" else 262), 30)
        dates = panel.index.to_numpy()
        archived_g = garch[garch.Asset == asset].sort_values("OriginDate")
        np.testing.assert_array_equal(archived_g.OriginDate, dates)
        vector = dict(Unweighted=unweighted.mean(axis=1), Selected=selected.mean(axis=1),
                      GARCH=archived_g.GARCH.to_numpy(), **historical_losses(base, asset, dates))
        regenerated.append(pd.DataFrame({"Asset": asset, "OriginDate": dates, **vector}))
        if include_extra:
            subset = alternatives[alternatives.Asset == asset].sort_values("Origin")
            np.testing.assert_array_equal(subset.Origin, np.arange(1, n + 1))
            np.testing.assert_allclose(subset.Rolling, vector["Rolling"], atol=1e-12, rtol=0)
            for name in ["Terminal", "TerminalTuned", "Updated", "MatchedQR", "UpdatedFrozen", "MatchedQRFrozen"]:
                vector[name] = subset[name].to_numpy()
            np.testing.assert_array_equal(subset.Date, dates)
            np.testing.assert_allclose(subset.Selected, vector["Selected"], atol=1e-12, rtol=0)
            vector["OriginalSelected"] = subset.Selected.to_numpy()
        for length in LENGTHS:
            for method in METHODS:
                seed = keyed_seed("garch-paired", asset) if method == "GARCH" else BASE + METHOD_SEEDS[method]
                difference = vector[method] - vector["Selected"]
                draws = resample(difference, length, seed)
                summary = [v.item() for v in summarize(draws)]
                rows.append(paired_record(asset, length, seed, method, "Selected", vector, summary))
                if length == 30:
                    verify_against_archive(asset, method, difference, draws, old, checks)
            seed = keyed_seed("r1-horizon", asset)
            differences = unweighted - selected
            draws = resample(differences, length, seed)
            if length == 30:
                reference = old_h[old_h.Asset == asset].sort_values("Horizon")
                for label, bound in zip(["Lower95", "Upper95"], summarize(draws[:2000])[:2]):
                    np.testing.assert_allclose(bound, reference[label], atol=1e-12, rtol=0)
            cols = summarize(draws)
            for j in range(30):
                summary = [v[j] for v in cols]
                pair = {"Unweighted": unweighted[:,j], "Selected": selected[:,j]}
                by_horizon.append(dict(Horizon=j+1,
                    **paired_record(asset, length, seed, "Unweighted", "Selected", pair, summary)))
            if include_extra:
                seed = keyed_seed("secondary", asset)
                contrasts = [(a, "OriginalSelected" if b == "Selected" else b) for a, b in EXTRA]
                d = np.column_stack([vector[a] - vector[b] for a, b in contrasts])
                cols = summarize(resample(d, length, seed))
                for j, (a, b) in enumerate(contrasts):
                    rows.append(paired_record(asset, length, seed, a, b, vector, [v[j] for v in cols]))
    results = pd.DataFrame(rows)
    results["HolmP"] = np.nan
    corrected = ~results.Comparator.isin(["Climatology", "Persistence", "Rolling"]) | (results.Target != "Selected")
    groups = ["Comparator", "Target", "BlockLength"]
    results.loc[corrected, "HolmP"] = results[corrected].groupby(groups).RawP.transform(holm)
    pd.DataFrame(checks).to_csv(dest / "paired_baseline_audit.csv", index=False)
    pd.concat(regenerated).to_csv(dest / "paired_origin_losses.csv", index=False)
    pd.DataFrame(by_horizon).to_csv(dest / "paired_horizon.csv", index=False)
    results[results.Target == "Selected"].to_csv(dest / "paired_baseline.csv", index=False)
    if include_extra:
        results[results.Target != "Selected"].to_csv(dest / "paired_secondary.csv", index=False)
    print("Verified 25 archived mean differences, intervals and raw p-values, and 150 horizon intervals.")
    print(results.query("BlockLength == 30")[["Asset","Comparator","Target","GainPct","LowerPct","UpperPct","RawP","HolmP"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "output")
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    evaluate(args.analysis, args.output, not args.baseline_only)
