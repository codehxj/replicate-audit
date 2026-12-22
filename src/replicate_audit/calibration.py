"""Post-hoc calibration of matched replicate predictions by minimax regret.

One scalar multiplies repeat deviations about each condition's prediction mean.
Only squared error averaged over all repeats under a bijection is supported.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
import csv,json
from pathlib import Path
import numpy as np
import pandas as pd
from .core import assignment

def _ids(items, name, unique=False):
    if isinstance(items, (str, bytes)):
        raise ValueError(name+' must be a sequence')
    vals=list(items)
    if not vals or any(pd.isna(x) or not str(x).strip() or str(x)!=str(x).strip() for x in vals):
        raise ValueError(name+' requires nonblank, trimmed identifiers')
    vals=tuple(map(str,vals))
    if unique and len(set(vals))!=len(vals):
        raise ValueError('duplicate '+name)
    return vals

def _array(x):
    a=np.asarray(x,dtype=float)
    if a.ndim!=3 or min(a.shape)<1 or a.shape[1]<2 or not np.isfinite(a).all():
        raise ValueError('expected finite [condition, repeat, feature] with at least two repeats')
    return a

def _weight(w):
    if not np.isfinite(w) or not 0<=w<=1:
        raise ValueError('retention must be in [0,1]')
    return float(w)

def shrink(pred, weight):
    """Transform without accessing targets. The middle axis is always repeat."""
    p=_array(pred)
    w=_weight(weight)
    if w==1:
        return p.copy()
    with np.errstate(over='raise',invalid='raise'):
        mean=p.mean(1,keepdims=True)
        return mean+w*(p-mean)

@dataclass(frozen=True)
class Moments:
    """One complete raw MSE matrix and one mean squared prediction spread per row."""
    drug: tuple
    block: tuple
    labels: tuple
    mse: np.ndarray
    spread: np.ndarray
    method: str
    genes: tuple=()

    def __post_init__(self):
        d=_ids(self.drug,'drug')
        b=_ids(self.block,'block')
        labels=_ids(self.labels,'repeat labels',True)
        n,k=len(d),len(labels)
        if len(b)!=n or len(set(zip(d,b)))!=n or k<2:
            raise ValueError('invalid row keys, duplicate conditions or too few repeats')
        a=np.array(self.spread,float,copy=True)
        m=np.array(self.mse,float,copy=True)
        if a.shape!=(n,) or m.shape!=(n,k,k) or not np.isfinite(a).all() or not np.isfinite(m).all() or min(m.min(),a.min())<0:
            raise ValueError('nonnegative finite spread[N] and MSE[N,K,K] required')
        # MSE from the prediction centroid to each target must be nonnegative.
        if (m.mean(axis=1)+1e-12 < a[:,None]).any():
            raise ValueError('prediction spread incompatible with MSE units')
        if ((a==0)&(np.ptp(m,axis=1).max(axis=1)>1e-12)).any():
            raise ValueError('zero spread requires identical source rows')
        a.setflags(write=False)
        m.setflags(write=False)
        for name,value in [('drug',d),('block',b),('labels',labels),('spread',a),('mse',m),
                           ('method',_ids([self.method],'method')[0]),
                           ('genes',_ids(self.genes,'genes',True) if len(self.genes) else ())]:
            object.__setattr__(self,name,value)

    def subset(self, drugs):
        key=set(_ids(drugs,'drug',True))
        if not key.issubset(self.drug):
            raise ValueError('unknown drug in subset')
        ix=np.array([i for i,d in enumerate(self.drug) if d in key])
        return Moments(tuple(self.drug[i] for i in ix),tuple(self.block[i] for i in ix),
                       self.labels,self.mse[ix],self.spread[ix],self.method,self.genes)

def from_profiles(pred,truth,*,drug,block,labels,genes,target_genes,method='model'):
    """Inputs use identical drug/block row order and repeat labels."""
    p=_array(pred)
    y=_array(truth)
    d,b,l,g=_ids(drug,'drug'),_ids(block,'block'),_ids(labels,'labels',True),_ids(genes,'genes',True)
    if p.shape!=y.shape or p.shape!=(len(d),len(l),len(g)) or g!=_ids(target_genes,'target genes',True):
        raise ValueError('prediction and target dimensions and gene order must agree')
    k=len(l)
    with np.errstate(over='raise',invalid='raise'):
        spread=((p-p.mean(1,keepdims=True))**2).mean((1,2))
        mse=np.empty((len(d),k,k))
        for i in range(k):
            for j in range(k):
                mse[:,i,j]=np.square(p[:,i]-y[:,j]).mean(1)
    return Moments(d,b,l,mse,spread,method,g)

def read_moments(path,method):
    """Read two-repeat MSE summaries with an extra pred_spread column."""
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        header=next(csv.reader(f),[])
    if len(header)!=len(set(header)):
        raise ValueError('duplicate header')
    cols=['m11','m12','m21','m22']
    missing=set(['method','drug','block','pred_spread']+cols)-set(header)
    if missing:
        raise ValueError('missing '+', '.join(sorted(missing))+'. Four losses alone cannot identify calibration.')
    data=pd.read_csv(path,dtype=str,keep_default_na=False,encoding='utf-8-sig')
    t=data[data.method==method]
    if t.empty:
        raise ValueError('unknown method')
    return Moments(t.drug,t.block,('1','2'),t[cols].to_numpy(float).reshape(-1,2,2),
                   t.pred_spread.to_numpy(float),method)

def _best(a,b):
    if a==0:
        return float(b>0)
    return float(np.clip(b/(2*a),0,1))

def _value(a,b):
    x=_best(a,b)
    return x*(b-a*x)

def minimax(a,lo,hi):
    """Secant of the optimal improvement function, with stable same-branch limits."""
    if not all(map(np.isfinite,[a,lo,hi])) or lo>hi or a<0:
        raise ValueError('invalid energy or alignment interval')
    if a==0:
        if max(abs(lo),abs(hi))>1e-12:
            raise ValueError('inconsistent zero energy')
        return 0.
    if hi<=0: return 0.
    if lo>=2*a: return 1.
    if lo>=0 and hi<=2*a: return (lo+hi)/(4*a)
    if lo==hi: return _best(a,lo)
    if lo>0: # lo < 2a < hi
        return 1.-(2*a-lo)**2/(4*a*(hi-lo))
    return float(np.clip(_value(a,hi)/(hi-lo),0,1))

@dataclass(frozen=True)
class Calibration:
    method: str
    labels: tuple
    genes: tuple
    training_drugs: tuple
    groups: dict
    budget: int
    energy: float
    centroid: float
    same_b: float
    low: float
    high: float
    retention: float
    low_order: dict
    high_order: dict

    def transform(self,pred,*,labels,genes=None):
        p=_array(pred)
        if p.shape[1]!=len(self.labels) or _ids(labels,'labels',True)!=self.labels:
            raise ValueError('repeat order changed')
        if self.genes and (genes is None or _ids(genes,'genes',True)!=self.genes or len(self.genes)!=p.shape[2]):
            raise ValueError('feature order changed')
        return shrink(p,self.retention)

    def metrics(self,weight=None):
        """Evaluate a specified weight on this summary (defaults to its fitted weight)."""
        w=_weight(self.retention if weight is None else weight)
        a=self.energy
        def risk(b):return self.centroid+w*(a*w-b)
        def gap(b):return max(0.,w*(a*w-b)+_value(a,b))
        return dict(retention=w,same=risk(self.same_b),best_mse=risk(self.high),
                    worst_mse=risk(self.low),regret_low=gap(self.low),regret_high=gap(self.high),
                    max_regret=max(gap(self.low),gap(self.high)),aligned_weight=_best(a,self.same_b))
    def save(self,path):
        with Path(path).open('x',encoding='utf-8') as f:
            json.dump(dict(schema='replicate-audit/1',**asdict(self)),f,indent=2,allow_nan=False)
    @classmethod
    def load(cls,path):
        obj=json.loads(Path(path).read_text(encoding='utf-8'))
        if obj.pop('schema',None)!='replicate-audit/1':
            raise ValueError('unsupported calibration schema')
        for key in ('labels','genes','training_drugs'):obj[key]=tuple(obj[key])
        fit=cls(**obj)
        if abs(_weight(fit.retention)-minimax(fit.energy,fit.low,fit.high))>1e-11:
            raise ValueError('inconsistent fitted weight')
        return fit

def fit(data,*,scope='block',budget=None):
    """Fit on drug-balanced MSE. Scope: 'global', 'block' or block -> linked group.
    At most budget groups may use a nonidentity permutation. None allows all.
    """
    blocks=sorted(set(data.block))
    if isinstance(scope,dict):
        if set(scope)!=set(blocks):
            raise ValueError('group map must cover exactly the observed blocks')
        groups=dict(zip(blocks,_ids([scope[b] for b in blocks],'group')))
    elif scope in ('global','block'):
        groups={b:('all' if scope=='global' else b) for b in blocks}
    else:raise ValueError('invalid scope')
    keys=sorted(set(groups.values()))
    if budget is None:budget=len(keys)
    if type(budget) is not int or not 0<=budget<=len(keys):
        raise ValueError('budget must be an integer from zero to the number of groups')
    drugs,ix,count=np.unique(data.drug,return_inverse=True,return_counts=True)
    w=1/(len(drugs)*count[ix])
    m=data.mse
    a=float(w@data.spread)
    u=float(w@m.mean((1,2)))
    k=len(data.labels)
    ids={key:i for i,key in enumerate(keys)}
    arrays=np.zeros((len(keys),k,k))
    np.add.at(arrays,[ids[groups[b]] for b in data.block],w[:,None,None]*m)
    direct=np.trace(arrays,axis1=1,axis2=2)/k
    bounds=[assignment(matrix) for matrix in arrays]
    def extreme(upper):
        # A smaller assigned loss means a larger alignment B.
        j=0 if upper else 2
        step=np.array([r[j] for r in bounds])-direct
        order=np.argsort(step if upper else -step,kind='stable')
        use={int(i) for i in order[:budget] if (step[i]<0 if upper else step[i]>0)}
        result={key:[data.labels[t] for t in (bounds[i][j+1] if i in use else range(k))] for i,key in enumerate(keys)}
        return float(u-direct.sum()-sum(step[i] for i in sorted(use))),result
    lo,lower=extreme(False)
    hi,upper=extreme(True)
    if a==0:lo=hi=0.
    return Calibration(data.method,data.labels,data.genes,tuple(drugs.tolist()),groups,budget,a,
                       max(0.,u-a),float(u-direct.sum()) if a else 0.,lo,hi,minimax(a,lo,hi),lower,upper)

def evaluate(model,data):
    """Apply the locked weight to an independent, labelled evaluation set."""
    if set(model.training_drugs).intersection(data.drug):
        raise ValueError('overlapping calibration and evaluation drugs')
    if (model.method,model.labels,model.genes)!=(data.method,data.labels,data.genes):
        raise ValueError('method, labels or gene axis mismatch')
    test=fit(data,scope=model.groups,budget=model.budget)
    return {key:test.metrics(val) for key,val in [('calibrated',model.retention),('raw',1.),('mean',0.),
            ('half',.5),('quarter',.25),('aligned',model.metrics()['aligned_weight'])]}
