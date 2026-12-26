"""Secondary analyses using the archived panel and pre-existing split.
Usage: python ablation.py /path/to/analysis
A C++17 compiler and Python's numpy, scipy and pandas are required.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
from pathlib import Path
import sys
import subprocess
import ctypes
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import isotonic_regression, linprog
from scipy.stats import rankdata, spearmanr

HERE=Path(__file__).resolve().parent
OUT=HERE/'output'
ROOT=Path(sys.argv[1]).resolve()
T=ROOT/'tables_csv'
TAU=np.array([.05,.1,.25,.5,.75,.9,.95])
ASSETS=['PAVE','KO','BTC-USD','PPLT','GLD']
H,K=30,len(TAU)

def frame(name):
    return pd.read_csv(T/(name+'.csv'),float_precision='round_trip')

def solve_lp(x,y,w,tau):
    # Dual of pinball loss. Equality marginals recover the coefficients.
    result=linprog(y,A_eq=x.T,b_eq=tau*(w@x),bounds=np.c_[np.zeros(len(w)),w],
                   method='highs-ds',options={'primal_feasibility_tolerance':1e-9,
                                              'dual_feasibility_tolerance':1e-9})
    if not result.success:
        raise ArithmeticError(result.message)
    return result.eqlin.marginals

def centrality(y):
    return 1-np.abs((2*rankdata(y,axis=0)-1)/len(y)-1)

def weights(d,g,m):
    raw=d**g
    clipped=np.clip(raw/raw.mean(),m,2.)
    return np.ascontiguousarray(clipped/clipped.mean())

def basis():
    return np.full((H,K,4),-1,dtype=np.int32)

def estimate(x,y,w,b=None,check=False):
    if b is None:
        b=basis()
    coefs=np.empty((H,K,4))
    failed=np.empty((H,K),dtype=np.int32)
    xt=np.ascontiguousarray(x)
    yt=np.ascontiguousarray(y.T*1e4)
    grid(len(w),H,K,xt,yt,w,TAU,b,coefs,failed)
    audit['Fits']+=H*K
    audit['Fallback']+=failed.sum()
    for h,k in zip(*np.nonzero(failed)):
        coefs[h,k]=solve_lp(xt,yt[h],w,TAU[k])
    if check:
        for h,k in [(0,0),(14,3),(29,6),(9,4),(19,1)]:
            alt=solve_lp(xt,yt[h],w,TAU[k])
            res=yt[h][:,None]-xt@np.stack([coefs[h,k],alt]).T
            obj=w@(res*(TAU[k]-(res<0)))
            relative=abs(obj[0]-obj[1])/max(1.,abs(obj[1]))
            audit['LPChecks']+=1
            audit['MaxRelativeLPGap']=max(audit['MaxRelativeLPGap'],relative)
            if relative>1e-7:
                raise ArithmeticError((obj,h,k))
    return coefs/1e4

def pava(v):
    if (v[1:]>=v[:-1]).all():
        return v
    return isotonic_regression(v).x

def project(raw):
    # Dykstra in horizon, quantile, nonnegative order, as in the R implementation.
    q=raw.copy()
    if q.min()>=0 and (np.diff(q,axis=0)>=0).all() and (np.diff(q,axis=1)>=0).all():
        return q
    corr=np.zeros((3,H,K))
    for i in range(10000):
        previous=q
        u=q+corr[0]
        q=np.array([pava(v) for v in u.T]).T
        corr[0]=u-q
        u=q+corr[1]
        q=np.array([pava(v) for v in u])
        corr[1]=u-q
        u=q+corr[2]
        q=u.clip(0.)
        corr[2]=u-q
        if np.linalg.norm(q-previous)<=1e-9*max(1.,np.linalg.norm(previous)):
            violation=max(0.,-np.diff(q,axis=0).min(),-np.diff(q,axis=1).min())
            if violation<=1e-7:
                audit['MaxViolation']=max(audit['MaxViolation'],violation)
                return q
    raise ArithmeticError('Dykstra did not converge')

def predict(x,beta):
    return np.stack([project(beta@v) for v in x])

def loss(y,q):
    r=y[:,:,None]-q
    return (r*(TAU-(r<0))).mean(axis=(1,2))

def get_data(a):
    df=pd.read_csv(ROOT/'data_raw'/(a.replace('-','_')+'_adjusted.csv'),float_precision='round_trip')
    r2=np.diff(np.log(df.Adjusted.to_numpy()))**2
    x=np.column_stack([np.ones(len(r2))]+[pd.Series(r2).rolling(k).mean().to_numpy()*1e4 for k in [1,5,22]])
    y=np.cumsum(np.lib.stride_tricks.sliding_window_view(r2[22:],H),axis=1)
    return x[21:-H],y,df.Date.to_numpy()[22:-H],df.Date.to_numpy()[22+H:]

def guard_and_maxima(a,train,ycal,cal,test,ytest,dates):
    s=np.diff(np.quantile(train,[.25,.75],axis=0,method='median_unbiased'),axis=0)[0]
    s=np.maximum(s,np.median(s[s>0])*1e-4)
    out=[]
    for band,alpha in [('upper',.05),('two',.10)]:
        sym=band=='two'
        scores=((ycal-cal[:,:,-1])/s).max(axis=1)
        if sym:
            scores=np.maximum(scores,((cal[:,:,0]-ycal)/s).max(axis=1))
        data=frame('simultaneous_band_metrics' if sym else 'simultaneous_upper_band_metrics')
        archive=data[(data.Asset==a)&(data.Method=='Selected 2I-FQR')].iloc[0]
        for block in [5,20]:
            idx=np.arange(0,len(scores),block)
            maxima=np.maximum.reduceat(scores,idx)
            m=len(maxima)
            k=int(np.ceil((m+1)*(1-alpha)))
            qblock=max(0.,np.sort(maxima)[min(k,m)-1])
            for method,q in [('Guard',archive.CalibrationQuantile),('Maxima',qblock)]:
                upper=np.maximum.accumulate(test[:,:,-1]+q*s,axis=1)
                lower=np.zeros_like(upper)
                if sym:
                    lower=np.minimum.accumulate((test[:,:,0]-q*s)[:,::-1],axis=1)[:,::-1].clip(0)
                hit=((ytest>=lower)&(ytest<=upper)).all(axis=1)
                bloc_hits=np.logical_and.reduceat(hit,np.arange(0,len(hit),block))
                size=np.mean(upper-lower)
                if method=='Guard':
                    target=archive.SimultaneousPathCoverage if sym else archive.SimultaneousUpperPathCoverage
                    targetsize=archive.MeanWidth if sym else archive.MeanUpperBoundary
                    audit[band+'GuardAbsHitDifference']=abs(hit.mean()-target)
                    audit[band+'GuardRelativeSizeDifference']=abs(size/targetsize-1)
                i=len(hit)//2
                out.append(dict(Asset=a,Band=band,Block=block,Rule=method,CalibrationBlocks=m,
                                MaximaRank=k,ClippedRank=k>m,Q=q,Path=hit.mean(),Size=size,
                                BlockCoverage=bloc_hits.mean(),N=len(hit),Covered=hit.sum(),
                                TestBlocks=len(bloc_hits),CoveredBlocks=bloc_hits.sum(),
                                FirstHit=hit[:i].sum(),SecondHit=hit[i:].sum(),FirstN=i,SecondN=len(hit)-i,
                                FirstStart=dates[0],FirstEnd=dates[i-1],SecondStart=dates[i],SecondEnd=dates[-1]))
    return pd.DataFrame(out)

def run(a):
    global grid,audit
    grid=ctypes.CDLL(str(HERE/'qr.so')).grid
    grid.restype=None
    grid.argtypes=[ctypes.c_int]*3+[np.ctypeslib.ndpointer(flags='C_CONTIGUOUS')]*7
    audit=dict(Asset=a,Fits=0,Fallback=0,LPChecks=0,MaxRelativeLPGap=0.,MaxViolation=0.)
    x,y,dates,ends=get_data(a)
    n=len(y)
    t,c=int(.6*n),int(.8*n)
    f=int(.8*t)
    cfg=frame('selected_depth_configuration').set_index('Asset').loc[a]
    assert len(x)==len(y) and ends[t-1]<dates[t+H] and ends[c-1]<dates[c+H]
    train=y[:t]
    test=y[c+H:]
    tdates=dates[c+H:]
    saved=frame('r1_horizon_origin_losses')
    old=saved[saved.Asset==a].groupby('OriginDate').mean(numeric_only=True).loc[tdates]
    central=centrality(train)
    dp,dt=central.mean(axis=1),central[:,-1]
    audit['CentralitySpearman']=spearmanr(dp,dt).statistic
    tuning=[]
    terminal=centrality(y[:f,-1])
    for m in [.01,.05,.1]:
        for g in [0.,.5,1.,2.]:
            if g==0. and m!=.01:
                continue
            w=weights(terminal,g,m)
            pred=predict(x[f+H:t],estimate(x[:f],y[:f],w))
            score=loss(y[f+H:t],pred).mean()
            tuning.append([a,g,m,score])
    win=np.argmin([r[-1] for r in tuning])
    _,gt,mt,_=tuning[win]
    audit.update(TerminalGamma=gt,TerminalMin=mt,PathGamma=cfg.Gamma,PathMin=cfg.WMin)
    cols=dict(Asset=a,Origin=np.arange(1,len(test)+1),Date=tdates,Selected=old.SelectedLoss.values,
              Unweighted=old.UnweightedLoss.values)
    endpoints=[]
    for name,d,g,m in [('RefitCheck',dp,cfg.Gamma,cfg.WMin),('Terminal',dt,cfg.Gamma,cfg.WMin),
                       ('TerminalTuned',dt,gt,mt)]:
        b=estimate(x[:t],train,weights(d,g,m),check=True)
        forecasts=predict(x[c+H:],b)
        cols[name]=loss(test,forecasts)
        if name=='RefitCheck':
            audit['SelectedRelativeLossDifference']=abs(cols[name].mean()/cols['Selected'].mean()-1)
            bands=guard_and_maxima(a,train,y[t+H:c],predict(x[t+H:c],b),forecasts,test,tdates)
        endpoints.append([a,name,cols[name].mean(),np.abs((test[:,:,None]<=forecasts).mean(axis=(0,1))-TAU).mean()])
    print(a,'fixed',audit,flush=True)
    bases=[basis(),basis()]
    rolling={'Updated':[],'MatchedQR':[],'Rolling':[]}
    last_eligible=[]
    for j in range(c+H,n):
        last=j-H
        first=last-252
        assert ends[last-1]<dates[j] and ends[last]==dates[j]
        last_eligible.append(ends[last-1])
        xx=x[first:last]
        yy=y[first:last]
        # All three methods see the same completed paths. No re-tuning.
        wd=weights(centrality(yy).mean(axis=1),cfg.Gamma,cfg.WMin)
        for k,(name,w) in enumerate([('Updated',wd),('MatchedQR',np.ones(252))]):
            bases[k]-=1
            beta=estimate(xx,yy,w,bases[k],check=j in [c+H,c+H+len(test)//2,n-1])
            rolling[name].append(project(beta@x[j]))
            if j==c+H:
                cols[name+'Frozen']=loss(test,predict(x[c+H:],beta))
        rolling['Rolling'].append(np.quantile(yy,TAU,axis=0,method='median_unbiased').T)
    cols['LastEligibleEnd']=last_eligible
    for name,v in rolling.items():
        pred=np.stack(v)
        cols[name]=loss(test,pred)
        endpoints.append([a,name,cols[name].mean(),np.abs((test[:,:,None]<=pred).mean(axis=(0,1))-TAU).mean()])
    print(a,'done',audit,flush=True)
    return (pd.DataFrame(cols),bands,pd.DataFrame([audit]),
            pd.DataFrame(tuning,columns=['Asset','Gamma','Wmin','ValidationLoss']),
            pd.DataFrame(endpoints,columns=['Asset','Method','Pinball','CalibrationMAE']))

if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',str(HERE/'qr.cpp'),'-o',str(HERE/'qr.so')],check=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        data=list(pool.map(run,ASSETS))
    for name,pieces in zip(['ablation_by_origin','maxima','solver_checks','terminal_selection','comparison_scores'],zip(*data)):
        pd.concat(pieces,ignore_index=True).to_csv(OUT/(name+'.csv'),index=False)
