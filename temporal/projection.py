"""Exploratory application of the strict-improvement criterion to Path on both windows."""
from run_panel import initialize, qr, ASSETS, OUT, ROOT
import numpy as np
import pandas as pd
import subprocess


def diagnostics():
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',str(ROOT/'qr.cpp'),
                    '-o',str(ROOT/'qr.so')],check=True)
    scores = pd.read_csv(OUT/'losses.csv',float_precision='round_trip')
    settings = pd.read_csv(OUT/'tuning.csv')
    path = settings[settings.Selected & (settings.Method=='Path')].set_index('Asset')
    report = []
    for asset in ASSETS:
        initialize(asset)
        x,y,dates,ends = qr.get_data(asset)
        nfit = int((ends<='2024-12-31').sum()*.6)
        opts = path.loc[asset]
        w = qr.weights(qr.centrality(y[:nfit]).mean(axis=1),opts.Gamma,opts.Floor)
        beta = qr.estimate(x[:nfit], y[:nfit], w)
        part = scores[scores.Asset==asset].reset_index(drop=True)
        idx = np.searchsorted(dates,part.Date)
        assert np.array_equal(dates[idx],part.Date)
        for row,i in zip(part.itertuples(),idx):
            m = beta@x[i]
            horizon = np.stack([qr.pava(v) for v in m.T],axis=1)
            q = qr.project(m)
            reduction = row.PathRaw-row.Path
            bound = ((q-m)*qr.TAU).mean()
            violation = max(0.,-horizon.min(),-np.diff(horizon,axis=1).min())
            assert abs(qr.loss(y[i:i+1],q[None])[0]-row.Path)<1e-12
            assert bound<reduction+1e-10
            report.append(dict(Asset=asset,Period=row.Period,Date=row.Date,
                               Change=np.abs(q-m).max(),Violation=violation,Bound=bound,
                               Reduction=reduction,Raw=row.PathRaw))
    frame = pd.DataFrame(report)
    frame.to_csv(OUT/'projection.csv',index=False)
    for period,d in frame.groupby('Period'):
        mask=d.Violation>1e-10
        gains=d.groupby('Asset').Reduction.sum()/d.groupby('Asset').Raw.sum()
        print(period,'n',len(d),'changed',(d.Change>1e-10).sum(),'strict',mask.sum(),
              'minimum reduction',d[mask].Reduction.min(),'mean gain %',100*gains.mean(),
              'max gain %',100*gains.max(),'minimum bound',d[mask].Bound.min())
        print(d[mask].groupby('Asset').size().to_dict())

if __name__=='__main__':
    diagnostics()

