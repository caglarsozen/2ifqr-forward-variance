"""Synchronized resampling and loss comparisons. Run after run_panel.py and garch.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from download import ASSETS

OUT = Path(__file__).resolve().parent / 'results'
PAIRS = [('Path','Terminal'),('Path','Unit'),('Path','History'),('RollPath','History'),
         ('Path','GARCH'),('Path','W'),('Path','H40'),('Path','H80'),('Path','Scale'),
         ('Path','TerminalCommon'),('RollPath','RollUnit')]
GROUPS = {'All':slice(None),'Five':slice(0,5),'Four':slice(5,None)}


# Further paired ranges are exploratory. They use the same dated losses and
# random starts as the primary terminal-rank comparison.
RANGE_PAIRS = [
    ('Path', 'Terminal'), ('Path', 'Unit'), ('Path', 'History'), ('RollPath', 'History'),
    ('Path', 'W'), ('Path', 'Scale'), ('Path', 'H40'), ('Path', 'H80'), ('Path', 'TerminalCommon')
]


def percentile_ranges(data, block):
    window = data[data.Period=='2025'].copy()
    calendar = pd.date_range('2025-01-01',window.Date.max()).strftime('%Y-%m-%d')
    n = len(calendar)
    methods = list(dict.fromkeys(m for pair in RANGE_PAIRS for m in pair))
    matrix = np.stack([window.pivot(index='Date',columns='Asset',values=m)
                       .reindex(index=calendar,columns=ASSETS).to_numpy() for m in methods],axis=2)
    assert np.all(np.isnan(matrix)==np.isnan(matrix[:,:,[0]]))
    # All methods use the same dates within each asset. Its observation count
    # cancels from the ratio, including when resampled crypto dates fall on weekends.
    matrix = np.nan_to_num(matrix,nan=0.)
    prefix = np.concatenate([np.zeros_like(matrix[:1]),np.cumsum(np.tile(matrix,(2,1,1)),axis=0)])
    rng = np.random.default_rng(20261226+block)
    lengths = np.diff(np.r_[np.arange(0,n,block),n])
    starts = rng.integers(n,size=(50000,len(lengths)))
    totals = np.zeros((len(starts),len(ASSETS),len(methods)))
    for i,length in enumerate(lengths):
        totals += prefix[starts[:,i]+length]-prefix[starts[:,i]]
    assert np.all(totals>0)
    # Compare 12 draws with direct enumeration of daily indices.
    for i in range(12):
        idx = np.concatenate([(s+np.arange(length))%n for s,length in zip(starts[i],lengths)])
        np.testing.assert_allclose(totals[i],matrix[idx].sum(axis=0),rtol=1e-11)
    rows = []
    for target,ref in RANGE_PAIRS:
        a,b = methods.index(target),methods.index(ref)
        per_asset = 100*(1-matrix[:,:,a].sum(axis=0)/matrix[:,:,b].sum(axis=0))
        gains = 100*(1-totals[:,:,a]/totals[:,:,b])
        for group, sl in GROUPS.items():
            draws = gains[:,sl].mean(axis=1)
            lo,hi = np.quantile(draws,[.025,.975])
            rows.append(dict(Target=target,Reference=ref,Group=group,Length=block,
                             CalendarDays=n,Replicates=len(draws),Mean=per_asset[sl].mean(),
                             Lower=lo,Upper=hi))
    return rows


def run():
    losses = pd.read_csv(OUT/'losses.csv',float_precision='round_trip')
    rows = [row for block in [45,30,60,90] for row in percentile_ranges(losses,block)]
    res = pd.DataFrame(rows)
    res.to_csv(OUT/'ranges.csv',index=False)
    print(res[res.Group=='All'].round(4).to_string(index=False))
    garch = pd.read_csv(OUT/'garch.csv',float_precision='round_trip')
    loss = losses.merge(garch,on=['Asset','Date'],how='inner',validate='one_to_one')
    assert len(loss)==len(losses)==len(garch) and not loss.isna().any().any()
    assert (loss.LastRollingTarget<loss.Date).all()
    records = []
    means = []
    for period in ['Earlier','2025']:
        per = loss[loss.Period==period].groupby('Asset').mean(numeric_only=True).loc[ASSETS]
        for model,ref in PAIRS:
            gain = 100*(1-per[model]/per[ref])
            for asset in ASSETS:
                records.append(dict(Period=period,Asset=asset,Target=model,Reference=ref,
                                    Loss=per.loc[asset,model],ReferenceLoss=per.loc[asset,ref],
                                    Gain=gain.loc[asset]))
            for group,sl in GROUPS.items():
                g = gain.iloc[sl]
                means.append(dict(Period=period,Group=group,Target=model,Reference=ref,Mean=g.mean(),
                                  Median=g.median(),Positive=(g>0).sum(),Cases=len(g)))
    pd.DataFrame(records).to_csv(OUT/'contrasts.csv',index=False)
    pd.DataFrame(means).to_csv(OUT/'groups.csv',index=False)

if __name__ == '__main__':
    run()

