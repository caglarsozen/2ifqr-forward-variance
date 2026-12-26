"""R2 quantile solver and the six Appendix F.6 centralities.
Extracted from the verified ablation.py and geometry_study.py. Reads a fixed
seven-year calendar from prices/. Model fitting is directed by run_panel.py.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import isotonic_regression, linprog
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
TAU=np.array([.05,.1,.25,.5,.75,.9,.95])
H,K=30,len(TAU)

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
    df=pd.read_csv(HERE/'prices'/(a.replace('-','_')+'_adjusted.csv'),float_precision='round_trip')
    r2=np.diff(np.log(df.Adjusted.to_numpy()))**2
    x=np.column_stack([np.ones(len(r2))]+[pd.Series(r2).rolling(k).mean().to_numpy()*1e4 for k in [1,5,22]])
    y=np.cumsum(np.lib.stride_tricks.sliding_window_view(r2[22:],H),axis=1)
    return x[21:-H],y,df.Date.to_numpy()[22:-H],df.Date.to_numpy()[22+H:]

# The same order is used for each depth, including unit weights.
GRID = [(0., .01)] + [(gamma, floor) for floor in (.01, .05, .10)
                       for gamma in (.5, 1., 2.)]


def mad(values):
    value = np.median(np.abs(values - np.median(values)))
    if value <= 0:
        raise ValueError("Degenerate MAD in archived sample")
    return value


def scores(paths):
    """Matched, explicitly specified adaptations, not replays of ridge estimators."""
    n, h = paths.shape
    if np.any(paths[:, -1] <= 0) or np.any(np.diff(paths, axis=1) < 0):
        raise ValueError("Expected cumulative squared returns with a positive total")
    u = (np.arange(h) + .5) / h
    cdf = paths / paths[:, -1:]
    discrete = np.stack([np.searchsorted(c, u) + 1 for c in cdf])
    delta = np.linalg.norm(discrete - discrete.mean(axis=0), axis=1)
    wasserstein = 1 / (1 + delta / mad(delta))
    # Generalized inverse at the first occurrence of each cumulative mass.
    inverse = []
    for c in cdf:
        knots, pos = np.unique(np.r_[0., c], return_index=True)
        inverse.append(np.interp(u, knots, pos))
    inverse = np.stack(inverse)
    distance = np.sqrt(((inverse - np.median(inverse, axis=0)) ** 2).mean(axis=1))
    level = np.log1p(paths[:, -1])
    shape = distance / (1.4826 * mad(distance))
    scale = np.abs(level - np.median(level)) / (1.4826 * mad(level))
    shape = np.minimum(shape, np.quantile(shape, .99, method="median_unbiased"))
    scale = np.minimum(scale, np.quantile(scale, .99, method="median_unbiased"))
    ranks = centrality(paths)
    result = {'Path': ranks.mean(axis=1), 'Terminal': ranks[:, -1], 'W': wasserstein}
    for name, a in [('Scale', 0.), ('H40', .4), ('H80', .8)]:
        result[name] = np.exp(-a * shape**2 - (1 - a) * scale**2)
    # Exponentiation at very large robust distances can underflow to zero.
    # The common positive floor on preliminary weights handles those cases.
    assert all(d.shape == (n,) and np.all(d >= 0.) and d.max() > 0.
               and np.all(d <= 1.) for d in result.values())
    return result


