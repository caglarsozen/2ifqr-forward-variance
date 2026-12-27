"""Check the delivered nine-series experiment from its archived observations and losses."""
import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from check_prices import compare, ASSETS
from run_panel import validate

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'results'

def read(name):
    return pd.read_csv(OUT/(name+'.csv'),float_precision='round_trip')


def check():
    validate()
    pd.testing.assert_frame_equal(compare(),read('overlap'),check_dtype=False)
    history = pd.read_csv(ROOT/'screen9.csv').set_index('Asset')
    scores = read('scores')
    splits = read('splits')
    losses = read('losses')
    diag = read('solver_checks')
    garch = read('garch_validation')
    tune = read('tuning')
    coverage = read('bands')
    assert len(tune)==540 and tune.Selected.sum()==54
    assert (diag.MaxRelativeLPGap<1e-7).all() and (diag.MaxViolation<1e-7).all()
    assert len(garch)==18 and (garch.Draws==20000).all()
    assert len(coverage)==108 and (coverage.Size>0).all()
    assert (coverage.Threshold>=0).all()
    assert np.allclose(coverage.Covered/coverage.Origins,coverage.Coverage)
    assert coverage.groupby(['Asset','Band','Method']).Threshold.nunique().max()==1
    assert (garch.Accepted>=1).all() and (garch.FuturePerturbationStateError==0).all()
    assert (garch.TrainingReturns>0).all()
    joined = losses.merge(read('garch'),on=['Asset','Date'],validate='one_to_one')
    assert not joined.isna().any().any() and len(joined)==4840
    assert joined.groupby('Period').size().to_dict()=={'2025':2210,'Earlier':2630}
    assert (joined.LastRollingTarget<joined.Date).all()
    assert (joined.Date<joined.End).all() and not joined.duplicated(['Asset','Date']).any()
    assert (joined.Unit-joined.UnitRaw).max()<1e-9 and (joined.Path-joined.PathRaw).max()<1e-9
    geometric = read('projection')
    matched = joined.merge(geometric,on=['Date','Asset','Period'],validate='one_to_one')
    assert len(matched)==len(joined)
    np.testing.assert_allclose(matched.Reduction,matched.PathRaw-matched.Path,atol=1e-14)
    assert (matched.Reduction+1e-10>=matched.Bound).all()
    fresh = matched[matched.Period=='2025']
    assert (fresh.Change>1e-10).sum()==791 and (fresh.Violation>1e-10).sum()==102
    assert (fresh[fresh.Violation>1e-10].Reduction>0).all()
    # The loss bound can be computed at forecast time. Both percentages
    # use the realized raw loss of the same asset as a retrospective scale.
    np.testing.assert_allclose(fresh.Raw, fresh.PathRaw, rtol=0, atol=1e-14)
    totals = fresh.groupby('Asset')[['Bound', 'Reduction', 'Raw']].sum()
    assert set(totals.index) == set(ASSETS) and (totals.Raw > 0).all()
    bound_pct = 100 * totals.Bound / totals.Raw
    gain_pct = 100 * totals.Reduction / totals.Raw
    assert round(bound_pct.mean(), 4) == 0.0047
    assert round(gain_pct.mean(), 4) == 0.0140
    assert round(gain_pct.median(), 4) == 0.0037
    print(f'2025 projection as a percentage of realized raw loss, '
          f'mean bound {bound_pct.mean():.4f}%, mean gain {gain_pct.mean():.4f}%, '
          f'median gain {gain_pct.median():.4f}%')
    for _,choice in tune.groupby(['Asset','Method']):
        assert len(choice)==10 and choice.Selected.sum()==1
        assert choice.loc[choice.ValidationLoss.idxmin(),'Selected']
    checks = []
    for asset in ASSETS:
        p = pd.read_csv(ROOT/'prices'/(asset.replace('-','_')+'_adjusted.csv'),float_precision='round_trip')
        earlier = int((p.Date<'2025-01-01').sum())
        rr = np.diff(np.log(p.Adjusted.values))**2
        n = earlier-52
        for key in ['Earlier','2025']:
            part = joined[(joined.Period==key)&(joined.Asset==asset)]
            index = np.arange(22+int(.8*n)+30,earlier-30) if key=='Earlier' else np.arange(earlier,len(p)-30)
            assert part.Date.tolist()==p.Date.iloc[index].tolist()
            assert part.End.tolist()==p.Date.iloc[index+30].tolist()
            assert part.LastRollingTarget.tolist()==p.Date.iloc[index-1].tolist()
            split = splits[(splits.Asset==asset)&(splits.Period==key)].iloc[0]
            assert split.TrainEnd<split.CalibrationStart<split.CalibrationEnd<split.ForecastStart
            assert (coverage[(coverage.Asset==asset)&(coverage.Period==key)].Origins==len(index)).all()
            assert split.N==len(part)
            for rec in scores[(scores.Asset==asset)&(scores.Period==key)].itertuples():
                assert rec.Origins==len(index)
                assert abs(part[rec.Method].mean()-rec.MeanPinball)<1e-13
            ga = garch[(garch.Asset==asset)&(garch.Period==key)].iloc[0]
            assert ga.FitEndDate==split.TrainEnd and ga.Origins==split.N
            assert abs(part.GARCH.mean()-ga.MeanPinball)<1e-13
            # Recover three actual paths, 252 prior completed targets and empirical quantiles independently.
            for pos in [0,len(part)//2,len(part)-1]:
                i = index[pos]
                future = np.cumsum(rr[i:i+30])
                prior = np.stack([np.cumsum(rr[j:j+30]) for j in range(i-282,i-30)])
                assert len(prior)==252
                taus = np.array([.05,.1,.25,.5,.75,.9,.95])
                q = np.quantile(prior,taus,axis=0,method='median_unbiased').T
                error = future[:,None]-q
                hist = np.mean(np.maximum(taus*error,(taus-1)*error))
                naive = .5*np.mean(np.abs(future-np.cumsum(rr[i-30:i][::-1])))
                assert abs(part.iloc[pos].History-hist)<1e-13
                assert abs(part.iloc[pos].Persistence-naive)<1e-13
            if key=='Earlier':
                archived = history.loc[asset,'TestGainPct']
                gain = 100*(1-part.Path.mean()/part.Unit.mean())
                checks.append(dict(Asset=asset,ArchivedGain=archived,ReconstructedGain=gain,
                                   DifferencePP=gain-archived))
    contrasts = read('contrasts')
    groups = read('groups')
    for row in contrasts.itertuples():
        part = joined[(joined.Period==row.Period)&(joined.Asset==row.Asset)]
        gain = 100*(1-math.fsum(part[row.Target])/math.fsum(part[row.Reference]))
        assert abs(row.Gain-gain)<1e-9
    for row in groups.itertuples():
        assets = dict(All=ASSETS,Five=ASSETS[:5],Four=ASSETS[5:])[row.Group]
        arr = contrasts[(contrasts.Target==row.Target)&(contrasts.Reference==row.Reference)&
                        (contrasts.Period==row.Period)&contrasts.Asset.isin(assets)].Gain
        assert len(arr)==row.Cases and (arr>0).sum()==row.Positive
        assert abs(arr.mean()-row.Mean)<1e-9 and abs(arr.median()-row.Median)<1e-9
    ranges = read('ranges')
    assert set(ranges.Length)=={30,45,60,90} and len(ranges)==108
    assert not ranges.duplicated(['Target','Reference','Group','Length']).any()
    assert (ranges.Replicates==50000).all()
    for row in ranges.itertuples():
        expected = groups[(groups.Period=='2025')&(groups.Group==row.Group)&
                          (groups.Target==row.Target)&(groups.Reference==row.Reference)]
        assert abs(row.Mean-expected.iloc[0].Mean)<1e-9
        assert row.Lower<row.Upper and row.Replicates==50000 and row.CalendarDays==335
    results = pd.DataFrame(checks)
    assert results.DifferencePP.abs().max()<.005
    results.to_csv(OUT/'reconstruction.csv',index=False)
    print(results.round(5).to_string(index=False))
    print('Validated 18 windows, 54 depth choices, 108 band entries, 4,840 paired losses, 108 ranges')
    print('QR fits',diag.Fits.sum(),'LP objective checks',diag.LPChecks.sum())

if __name__=='__main__':
    check()

