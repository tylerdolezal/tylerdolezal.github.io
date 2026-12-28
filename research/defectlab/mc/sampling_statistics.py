"""Correlated composition sampling diagnostics for stationary reversible MC.

Geyer (1992), Statistical Science 7, 473–483, Sec. 3.3.
Vehtari et al. (2021), Bayesian Analysis 16, 667–718, rank/folded split R-hat.
Thresholds are simsForge screening policy, not proofs of equilibrium.
"""
from statistics import NormalDist
import math
import numpy as np

POLICY = 'simsforge.sgc-correlated-sampling.v1'
MIN_ESS = 50
MAX_RHAT = 1.01

def chain_statistics(values):
    a = np.asarray(values, dtype=float)
    n = len(a)
    result = dict(n=n, mean=float(np.mean(a)), sd=float(np.std(a, ddof=1)) if n>1 else None,
                  g=None, ess=None, mcse=None, cutoff=None, status='insufficient')
    if n < 32: return result
    if np.ptp(a)==0:
        result['status']='constant'
        return result
    centered=a-result['mean']
    size=1 << (2*n-1).bit_length()
    f=np.fft.rfft(centered,size)
    rho=np.fft.irfft(f*np.conjugate(f),size)[:n]
    rho/=rho[0]
    total=0.; previous=float('inf'); cutoff=0
    for i in range(0,n-1,2):
        pair=min(previous,float(rho[i]+rho[i+1]))
        if pair<=0: break
        total+=pair; previous=pair; cutoff=i+1
    g=2*total-1
    if not math.isfinite(g) or g<=0: return result
    ess=n/g
    result.update(g=g,ess=ess,mcse=result['sd']*math.sqrt(g/n),cutoff=cutoff,
                  status='estimated' if ess>=MIN_ESS and cutoff<n/4 else 'uncertain')
    return result

def rank_split_rhat(values):
    x=np.asarray(values,dtype=float)
    r,m=x.shape
    n=m//2
    if r<2 or n<16: return None
    split=x[:,-2*n:].reshape(2*r,n)
    def rank_stat(a):
        flat=a.ravel()
        _,inv,counts=np.unique(flat,return_inverse=True,return_counts=True)
        ranks=np.cumsum(counts)-(counts-1)/2
        norm=NormalDist()
        z=np.array([norm.inv_cdf(float((v-.375)/(len(flat)+.25))) for v in ranks])[inv].reshape(a.shape)
        w=float(np.var(z,axis=1,ddof=1).mean())
        b=n*float(np.var(z.mean(axis=1),ddof=1))
        return math.sqrt(((n-1)*w/n+b/n)/w) if w>0 else None
    raw=rank_stat(split)
    folded=rank_stat(np.abs(split-np.median(split)))
    return None if raw is None else max(raw,folded if folded is not None else raw)

def diagnose(samples, keys):
    diagnostics={}
    for i,k in enumerate(keys):
        a=samples[:,:,i]
        chains=[chain_statistics(v) for v in a]
        rhat=rank_split_rhat(a)
        reliable=all(c['status']=='estimated' for c in chains) and rhat is not None and rhat<=MAX_RHAT
        pooled=math.sqrt(sum(c['mcse']**2 for c in chains))/len(chains) if all(c['mcse'] is not None for c in chains) else None
        diagnostics[k]={'chains':chains,'rhat':rhat,'correlated_standard_error':pooled,'reliable':reliable,
                        'min_ess':min(c['ess'] for c in chains) if all(c['ess'] is not None for c in chains) else None}
    return diagnostics
