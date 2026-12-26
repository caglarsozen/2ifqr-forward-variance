"""Fit the fixed list of comparisons in protocol.txt on the frozen vintage."""
import os
for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[key] = '1'

from concurrent.futures import ProcessPoolExecutor
import ctypes
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import solver as qr
from download import ASSETS

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
H = qr.H
SEED = 20261226


def validate():
    lock = json.loads((ROOT / 'lock.json').read_text())
    assert hashlib.sha256((ROOT / 'protocol.txt').read_bytes()).hexdigest() == lock['public_sha256']
    sources = pd.read_csv(ROOT / 'price_sources.csv')
    assert sources.Asset.tolist() == ASSETS
    for row in sources.itertuples():
        f = ROOT / 'prices' / (row.Asset.replace('-', '_') + '_adjusted.csv')
        assert hashlib.sha256(f.read_bytes()).hexdigest() == row.CsvSHA256
        assert row.RetrievedUTC > lock['timestamp_utc']


def initialize(asset):
    qr.grid = ctypes.CDLL(str(ROOT / 'qr.so')).grid
    qr.grid.restype = None
    qr.grid.argtypes = [ctypes.c_int]*3 + [np.ctypeslib.ndpointer(flags='C_CONTIGUOUS')]*7
    qr.audit = dict(Asset=asset, Fits=0, Fallback=0, LPChecks=0,
                    MaxRelativeLPGap=0., MaxViolation=0.)


def choose(asset, x, y, train, cal):
    inner = int(.8*train)
    valid = slice(inner+H, train)
    grid = []
    params = {}
    for name, depth in qr.scores(y[:inner]).items():
        candidates = []
        for gamma, floor in qr.GRID:
            weights = qr.weights(depth, gamma, floor)
            beta = qr.estimate(x[:inner], y[:inner], weights)
            value = qr.loss(y[valid], qr.predict(x[valid], beta)).mean()
            candidates.append((value, gamma, floor))
        best = min(range(len(candidates)), key=lambda i: candidates[i][0])
        params[name] = candidates[best][1:]
        for i, (value, gamma, floor) in enumerate(candidates):
            grid.append([asset, name, gamma, floor, value, i == best])
    features = qr.scores(y[:train])
    features['TerminalCommon'] = features['Terminal']
    features['Unit'] = np.ones(train)
    params['TerminalCommon'] = params['Path']
    params['Unit'] = (0., .01)
    coefficients = {}
    for name, depth in features.items():
        w = qr.weights(depth, *params[name])
        coefficients[name] = qr.estimate(x[:train], y[:train], w, check=True)
    cal_surface = qr.predict(x[train+H:cal], coefficients['Path'])
    return params['Path'], coefficients, cal_surface, pd.DataFrame(grid, columns=[
        'Asset','Method','Gamma','Floor','ValidationLoss','Selected'])


def cutoffs(asset, training, calibration, fitted):
    scale = np.diff(np.quantile(training,[.25,.75],axis=0,method='median_unbiased'),axis=0)[0]
    scale = np.maximum(scale, np.median(scale[scale>0])*1e-4)
    rng = np.random.default_rng(SEED + ASSETS.index(asset))
    rows = []
    for band, alpha in [('Upper',.05), ('Two',.10)]:
        scores = ((calibration-fitted[:,:,-1])/scale).max(axis=1)
        if band == 'Two':
            scores = np.maximum(scores, ((fitted[:,:,0]-calibration)/scale).max(axis=1))
        n = len(scores)
        starts = rng.integers(0, n-30+1, size=(2000, (n+29)//30))
        indices = (starts[:,:,None] + np.arange(30)).reshape(2000,-1)[:,:n]
        k = min(n, int(np.ceil((n+1)*(1-alpha)))) - 1
        q = np.partition(scores[indices],k,axis=1)[:,k]
        guard = np.quantile(q, max(.90,1-alpha), method='median_unbiased')
        rows.append((band,'Guard',max(0., np.sort(scores)[k], guard)))
        for length in [5,20]:
            maxima = np.maximum.reduceat(scores,np.arange(0,n,length))
            rank = min(len(maxima),int(np.ceil((len(maxima)+1)*(1-alpha))))
            rows.append((band,'Max'+str(length),max(0.,np.sort(maxima)[rank-1])))
    return scale, rows


def bands(asset, period, cut, y, fitted):
    scale, entries = cut
    rows = []
    for band, method, q in entries:
        upper = np.maximum.accumulate(fitted[:,:,-1]+q*scale,axis=1)
        lower = np.zeros_like(upper)
        if band=='Two':
            lower = np.minimum.accumulate((fitted[:,:,0]-q*scale)[:,::-1],axis=1)[:,::-1].clip(0.)
        hit = ((lower<=y)&(y<=upper)).all(axis=1)
        rows.append(dict(Asset=asset, Period=period, Band=band, Method=method,
                         Threshold=q, Origins=len(hit), Covered=hit.sum(), Coverage=hit.mean(),
                         Size=(upper-lower).mean(),
                         Groups5=np.logical_and.reduceat(hit, np.arange(0,len(hit),5)).mean(),
                         Groups20=np.logical_and.reduceat(hit, np.arange(0,len(hit),20)).mean()))
    return pd.DataFrame(rows)


def fixed_predictions(x, indices, coefs):
    forecast = {}
    for name, beta in coefs.items():
        raw = np.stack([beta@row for row in x[indices]])
        forecast[name] = np.stack([qr.project(m) for m in raw])
        if name in ('Path','Unit'):
            forecast[name+'Raw'] = raw
            forecast[name+'Q'] = np.stack([[qr.pava(r) for r in m] for m in raw]).clip(0.)
            forecast[name+'H'] = np.stack([np.stack([qr.pava(c) for c in m.T]).T for m in raw])
    return forecast


def rolling_predictions(x,y,dates,ends,indices,params):
    fitted = {'RollPath':[], 'RollUnit':[], 'History':[]}
    bases = [qr.basis(),qr.basis()]
    for i,j in enumerate(indices):
        first, last = j-H-252, j-H
        assert first >= 0 and ends[last-1] < dates[j] and ends[last] == dates[j]
        features = x[first:last]
        train = y[first:last]
        path = qr.weights(qr.centrality(train).mean(axis=1), *params)
        for k,(name,w) in enumerate([('RollPath',path),('RollUnit',np.ones(252))]):
            bases[k] -= 1
            beta = qr.estimate(features,train,w,bases[k],check=i in (0,len(indices)//2,len(indices)-1))
            fitted[name].append(qr.project(beta@x[j]))
        fitted['History'].append(np.quantile(train,qr.TAU,axis=0,method='median_unbiased').T)
    return {key:np.stack(values) for key,values in fitted.items()}


def run(asset):
    initialize(asset)
    x,y,dates,ends = qr.get_data(asset)
    n = int((ends <= '2024-12-31').sum())
    train,cal = int(.60*n),int(.80*n)
    inner = int(.8*train)
    assert ends[inner-1] < dates[inner+H] and ends[train-1] < dates[train+H]
    assert ends[cal-1] < dates[cal+H] and len(x)==len(y)==len(dates)
    params, coefficients, fitted_cal, tuning = choose(asset,x,y,train,cal)
    cut = cutoffs(asset,y[:train],y[train+H:cal],fitted_cal)
    climates = np.quantile(y[:train],qr.TAU,axis=0,method='median_unbiased').T
    origin_rows, scores, coverage, splits = [],[],[],[]
    windows = [('Earlier',np.arange(cal+H,n)),('2025',np.flatnonzero(dates>='2025-01-01'))]
    for period, idx in windows:
        assert (ends[idx]<='2025-12-31').all() and (np.diff(idx)==1).all()
        if period == '2025':
            assert (ends[idx]>'2025-01-01').all() and ends[n-1]<dates[idx[0]]
        forecast = fixed_predictions(x,idx,coefficients)
        forecast['Climate'] = np.broadcast_to(climates,forecast['Unit'].shape)
        past = np.cumsum(x[idx[:,None]-np.arange(30),1]/1e4,axis=1)
        forecast['Persistence'] = np.broadcast_to(past[:,:,None],forecast['Unit'].shape)
        forecast.update(rolling_predictions(x,y,dates,ends,idx,params))
        actual = y[idx]
        losses = pd.DataFrame(dict(Asset=asset,Period=period,Date=dates[idx],End=ends[idx],
                                   LastRollingTarget=ends[idx-H-1]))
        for name, pred in forecast.items():
            losses[name] = qr.loss(actual,pred)
            err = (actual[:,:,None]<=pred).mean(axis=(0,1))-qr.TAU
            scores.append(dict(Asset=asset,Period=period,Method=name,Origins=len(idx),
                               MeanPinball=losses[name].mean(),CalibrationMAE=np.abs(err).mean()))
        assert (losses.Path <= losses.PathRaw+1e-9).all()
        assert (losses.Unit <= losses.UnitRaw+1e-9).all()
        origin_rows.append(losses)
        coverage.append(bands(asset,period,cut,actual,forecast['Path']))
        splits.append(dict(Asset=asset,Period=period,EarlierN=n,Training=train,
                           TrainEnd=ends[train-1],CalibrationStart=dates[train+H],
                           CalibrationEnd=ends[cal-1],ForecastStart=dates[idx[0]],
                           ForecastLast=dates[idx[-1]],FinalEnd=ends[idx[-1]],N=len(idx)))
        print(asset,period,len(idx),flush=True)
    return (tuning,pd.concat(origin_rows),pd.DataFrame(scores),pd.concat(coverage),
            pd.DataFrame(splits),pd.DataFrame([qr.audit]))


if __name__=='__main__':
    validate()
    OUT.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',str(ROOT/'qr.cpp'),
                    '-o',str(ROOT/'qr.so')],check=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        runs = list(pool.map(run, ASSETS))
    for name, pieces in zip(['tuning','losses','scores','bands','splits','solver_checks'],zip(*runs)):
        pd.concat(pieces,ignore_index=True).to_csv(OUT/(name+'.csv'),index=False)

