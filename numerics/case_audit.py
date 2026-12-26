"""Audit the archived screen and the sensitivity of moving-block ranges.
Run from the repository root. Inputs are the recorded earlier results and date-level losses.
"""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import paired

HERE = Path(__file__).resolve().parent
OUT = HERE / 'output'
INPUTS = HERE / 'inputs'


def screen():
    full = pd.read_csv(OUT / 'screen100.csv').set_index('Asset', verify_integrity=True)
    cases = pd.read_csv(OUT / 'screen9.csv').set_index('Asset', verify_integrity=True)
    history = pd.read_csv(INPUTS / 'history.csv').set_index('Asset', verify_integrity=True)
    calibration = pd.read_csv(INPUTS / 'calibration.csv', float_precision='round_trip').set_index('Asset', verify_integrity=True)
    assert len(full) == 100 and set(full.index) == set(history.index)
    assert len(cases) == 9 and set(cases.index) == set(calibration.index)
    assert set(cases.index) <= set(full.index)
    assert sorted(cases.ValidationRank) == list(range(1, 10))
    full['HistoryMinusSelected'] = history.HistoryMinusSelected
    cases['CalibrationChangePP'] = calibration.CalibrationChangePP
    assert full.HistoryMinusSelected.notna().all() and (full.HistoryMinusSelected != 0).all()
    assert cases.CalibrationChangePP.notna().all()
    cases = cases.sort_values('ValidationRank')
    assert cases.ValidationGainPct.is_monotonic_decreasing
    cases['TestRank'] = cases.TestGainPct.rank(ascending=False).astype(int)
    assert cases.InPanel.equals(cases.TestRank <= 5)
    assert set(cases.index[cases.InPanel]) == set(paired.ASSETS)
    full['Eligible'] = full.index.isin(cases.index)
    full['Focal'] = full.index.isin(paired.ASSETS)
    full.to_csv(OUT/'screen_comparators.csv')
    cases['HistoryMinusSelected'] = full.HistoryMinusSelected
    cases.to_csv(OUT/'screen_ranks.csv')
    groups = {'All 100': full.index, 'Validation nine': cases.index,
              'First five validation ranks': cases.index[:5],
              'Focal five': cases.index[cases.InPanel], 'Omitted four': cases.index[~cases.InPanel]}
    rows = []
    for label, assets in groups.items():
        vals = full.loc[assets]
        beats_unit = vals.ArchivedAbsoluteGain > 0
        beats_history = vals.HistoryMinusSelected > 0
        g = cases.TestGainPct.reindex(assets)
        rows.append([label,len(assets),beats_unit.sum(),beats_history.sum(),
                     (beats_unit & beats_history).sum(), g.mean() if g.notna().all() else np.nan,
                     g.median() if g.notna().all() else 0.])
    report = pd.DataFrame(rows, columns=['Group','N','BeatsUnit','BeatsHistory','BeatsBoth',
                                         'MeanGainPct','MedianGainPct'])
    # The sign of each asset-specific relative gain is known for all 100.
    # A strict majority of exact unit-weight fits forces the median to zero.
    assert (full.Gamma == 0).sum() > 50
    report.to_csv(OUT/'screen_groups.csv', index=False)
    print(report.to_string(index=False))
    subsets=[]
    for subset in combinations(cases.index,5):
        g = cases.loc[list(subset)]
        subsets.append([' '.join(subset), g.TestGainPct.mean(), g.TestGainPct.median(),
                        g.InPanel.all(), (g.ValidationRank <= 5).all()])
    subsets = pd.DataFrame(subsets,columns=['Assets','MeanGainPct','MedianGainPct','Focal','TopValidation'])
    subsets = subsets.sort_values('MeanGainPct',ascending=False)
    assert len(subsets)==126 and subsets.Focal.iloc[0] and subsets.MeanGainPct.iloc[0]>subsets.MeanGainPct.iloc[1]
    subsets.to_csv(OUT/'screen_subsets.csv',index=False)


def exact_center(d, length):
    """Expectation for full blocks and the fixed-length prefix of the last block."""
    n = len(d)
    full, last = divmod(n, length)
    blocks = np.lib.stride_tricks.sliding_window_view(d, length)
    return (full * blocks.sum(axis=1).mean() + blocks[:, :last].sum(axis=1).mean()) / n


def ranges():
    primary = pd.read_csv(OUT/'paired_origin_losses.csv').rename(columns={'OriginDate':'Date'})
    secondary = pd.read_csv(OUT/'ablation_by_origin.csv')
    series = secondary.merge(primary[['Asset','Date','GARCH']],on=['Asset','Date'],validate='1:1')
    frame = pd.concat([pd.read_csv(OUT / ('paired_' + k + '.csv')) for k in ('baseline','secondary')])
    estimates = frame[frame.BlockLength==30].set_index(['Asset','Comparator','Target'])
    data = []
    for asset in paired.ASSETS:
        a = series[series.Asset==asset]
        assert a.Date.is_monotonic_increasing
        for ref, target in [('Unweighted','Selected'),('GARCH','Selected'),
                            ('Terminal','OriginalSelected'),('TerminalTuned','OriginalSelected'),
                            ('Rolling','Updated')]:
            base = a[ref].to_numpy()
            change = base - a['Selected' if target=='OriginalSelected' else target].to_numpy()
            gain = change.mean()
            expected = exact_center(change, 30)
            factor = 100 / base.mean()
            row = estimates.loc[asset,ref,target]
            np.testing.assert_allclose(gain*factor, row.GainPct, atol=1e-8)
            # Quantiles shift by the same deterministic amount as all simulated means.
            delta = (gain-expected)*factor
            data.append([asset,ref,target,row.GainPct,expected*factor,delta,row.LowerPct,row.UpperPct,
                         row.LowerPct+delta,row.UpperPct+delta])
    cols = ['Asset','Comparator','Target','GainPct','Expected','ShiftPP',
            'Lower','Upper','CenteredLower','CenteredUpper']
    frame = pd.DataFrame(data, columns=cols)
    frame.to_csv(OUT/'endpoint_sensitivity.csv',index=False)
    print(frame[['Asset','Comparator','GainPct','CenteredLower','CenteredUpper']].round(3).to_string(index=False))


if __name__=='__main__':
    screen()
    ranges()
