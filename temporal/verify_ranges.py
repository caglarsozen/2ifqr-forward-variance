"""Independently re-create calendar resampling with day-frequency weights."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import pandas as pd
from download import ASSETS

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'results'

def recompute():
    data = pd.read_csv(OUT/'losses.csv',float_precision='round_trip')
    data = data[data.Period=='2025']
    observed = pd.read_csv(OUT/'ranges.csv')
    rows = []
    for b in [45,30,60,90]:
        n = 335
        pairs = [('Path','Terminal'),('Path','Unit'),('Path','History'),('RollPath','History')]
        alternatives = ['W', 'Scale', 'H40', 'H80', 'TerminalCommon']
        pairs.extend(('Path', name) for name in alternatives)
        methods = ['Path','Terminal','Unit','History','RollPath'] + alternatives
        values = np.zeros((n,9,len(methods)))
        for j,asset in enumerate(ASSETS):
            focus=data[data.Asset==asset]
            day=pd.to_datetime(focus.Date).dt.dayofyear.to_numpy()-1
            values[day,j]=focus[methods].to_numpy()
        draws = np.empty((50000,9,len(methods)))
        rng = np.random.default_rng(20261226+b)
        for ib in range(0,50000,1000):
            starts = rng.integers(0,n,(1000,(n+b-1)//b))
            sample = (starts[:,np.arange(n)//b]+np.arange(n)%b)%n
            counts = np.bincount((sample+n*np.arange(1000)[:,None]).ravel(),minlength=1000*n)
            draws[ib:ib+1000] = (counts.reshape(1000,n)@values.reshape(n,-1)).reshape(1000,9,-1)
        for u,v in pairs:
            diff = draws[:,:,methods.index(v)]-draws[:,:,methods.index(u)]
            gain = 100*diff/draws[:,:,methods.index(v)]
            for label,sl in [('Five',slice(5)),('Four',slice(5,None)),('All',slice(None))]:
                q = np.percentile(gain[:,sl].mean(axis=1),[2.5,97.5])
                record = observed[(observed.Target==u)&(observed.Reference==v)&
                                  (observed.Group==label)&(observed.Length==b)].iloc[0]
                gap = np.max(np.abs(q-[record.Lower,record.Upper]))
                assert gap<1e-8
                rows.append([u,v,b,label,gap])
    audit = pd.DataFrame(rows,columns=['Target','Reference','CalendarDaysPerBlock','Group','AbsoluteGap'])
    audit.to_csv(OUT/'range_checks.csv',index=False)
    print('Independently matched',len(audit),'ranges. Maximum error in percentage points',audit.AbsoluteGap.max())

if __name__=='__main__':
    recompute()

