"""Paired comparisons of complete repeat loss matrices, with equal unit weights."""
from __future__ import annotations
from itertools import product
from pathlib import Path
import csv
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

KEY = ['drug', 'block', 'method']
COLS = KEY + ['source', 'target', 'loss']
WIDE = ['m11','m12','m21','m22']


def read_csv(path):
    """Read identifiers verbatim, including numeric strings and literal NA."""
    with Path(path).open('r', encoding='utf-8-sig', newline='') as f:
        header = next(csv.reader(f), [])
    if not header or len(header) != len(set(header)):
        raise ValueError('empty or duplicate CSV header')
    frame = pd.read_csv(path, dtype=str, keep_default_na=False, encoding='utf-8-sig')
    return compact(frame)


def compact(frame):
    """Normalize either a long loss table or one m11,m12,m21,m22 row per key."""
    if not isinstance(frame,pd.DataFrame) or not frame.columns.is_unique:
        raise ValueError('expected a data frame with unique columns')
    if set(COLS) <= set(frame):
        if set(WIDE) & set(frame):
            raise ValueError('ambiguous table with both compact and long losses')
        return frame[COLS].copy()
    if not set(KEY+WIDE) <= set(frame):
        raise ValueError('expected drug,block,method and either source,target,loss or m11,m12,m21,m22')
    out = frame[KEY+WIDE].melt(id_vars=KEY, var_name='pair',value_name='loss')
    return out.assign(source=out.pair.str[1],target=out.pair.str[2])[COLS]


def profile_losses(predictions, targets, *, units, blocks, labels, genes, target_genes):
    """Return all within-unit, within-block MSE pairs from aligned N x K x G arrays.

    For every method use the same row keys and repeat order as targets.
    This function never fits or calibrates predictions.
    """
    y = np.asarray(targets, dtype=float)
    if y.ndim != 3 or min(y.shape)<1 or y.shape[1]<2 or not np.isfinite(y).all():
        raise ValueError('targets must be finite N x K x G with K >= 2')
    n,k,g = y.shape
    if len(units)!=n or len(blocks)!=n or len(labels)!=k or len(genes)!=g:
        raise ValueError('metadata lengths do not match the array axes')
    if list(genes)!=list(target_genes) or len(set(genes))!=g or any(not str(z).strip() for z in genes):
        raise ValueError('feature names must be unique, nonempty and aligned in order')
    if len(set(map(str,labels)))!=k or len(set(zip(units,blocks)))!=n or not predictions:
        raise ValueError('duplicate row or repeat key, or no predictions')
    pieces=[]
    for name, arr in predictions.items():
        p=np.asarray(arr,dtype=float)
        if p.shape!=y.shape or not np.isfinite(p).all():
            raise ValueError(f'{name}: invalid prediction shape or nonfinite values')
        for i,s in enumerate(labels):
            for j,t in enumerate(labels):
                with np.errstate(over='raise', invalid='raise'):
                    loss=np.mean(np.square(p[:,i,:]-y[:,j,:]),axis=1)
                pieces.append(pd.DataFrame(dict(drug=units,block=blocks,method=name,source=s,target=t,loss=loss)))
    return pd.concat(pieces,ignore_index=True)[COLS]


def prepare(frame):
    f = compact(frame)
    if not len(f) or f.isna().any().any():
        raise ValueError('empty data or missing identifiers or losses')
    for c in COLS[:-1]:
        f[c]=f[c].astype(str)
        if f[c].str.strip().eq('').any() or (f[c].str.strip()!=f[c]).any():
            raise ValueError(f'{c}: blank or untrimmed identifier')
    f.loss = f.loss.astype(float)
    if not np.isfinite(f.loss).all() or (f.loss<0).any():
        raise ValueError('loss must be finite and nonnegative')
    if f.duplicated(COLS[:-1]).any():
        raise ValueError('duplicate drug / block / method / repeat pair')
    labels=sorted(f.source.unique().tolist())
    if len(labels)<2 or set(labels)!=set(f.target):
        raise ValueError('source and target require identical label sets of size >= 2')
    if not f.groupby(KEY).size().eq(len(labels)**2).all():
        raise ValueError('incomplete replicate grid for at least one key')
    methods=sorted(f.method.unique().tolist())
    if len(methods)<2 or not f.groupby(['drug','block']).method.nunique().eq(len(methods)).all():
        raise ValueError('methods require identical drug/block coverage and at least two methods')
    # Only the matched blocks need to agree between methods. Drugs may have different block counts.
    pairs=pd.MultiIndex.from_product([labels,labels],names=['source','target'])
    wide=f.set_index(COLS[:-1]).loss.unstack(['source','target']).reindex(columns=pairs).sort_index()
    return wide, labels, methods


def assignment(matrix):
    """Extreme mean costs under ONE common bijection, and target indices by row."""
    m=np.asarray(matrix,dtype=float)
    if m.ndim!=2 or m.shape[0]!=m.shape[1] or len(m)<2 or not np.isfinite(m).all():
        raise ValueError('expected a finite square cost matrix of size >= 2')
    result=[]
    for high in (False,True):
        i,j=linear_sum_assignment(m,maximize=high)
        result.extend([float(m[i,j].mean()),j.tolist()])
    return tuple(result)


def contrast(m):
    """Mean diagonal and off-diagonal entries over the last two axes."""
    k=m.shape[-1]
    return np.diagonal(m,axis1=-2,axis2=-1).mean(-1),m[...,~np.eye(k,dtype=bool)].mean(-1)


def block_patterns(contributions):
    """Enumerate two-repeat same/cross choices at the block level (at most 16 blocks)."""
    x=np.asarray(contributions,dtype=float)
    if x.ndim!=2 or x.shape[1]!=2 or not 1<=len(x)<=16 or not np.isfinite(x).all():
        raise ValueError('expected 1 to 16 finite same/cross block contributions')
    flags=np.array(list(product([0,1],repeat=len(x))),dtype=np.int8)
    gains=x[:,0].sum()+flags@(x[:,1]-x[:,0])
    return pd.DataFrame({'mask':[''.join(map(str,row)) for row in flags],
                         'switched':flags.sum(1),'gain':gains})


def _intervals(values, draws, seed):
    if not draws or len(values)<2:
        return [[None,None] for _ in range(values.shape[1])]
    rng=np.random.default_rng(seed)
    n=len(values)
    parts=[]
    batch=max(1,min(500,500000//n))
    for start in range(0,draws,batch):
        ix=rng.integers(n,size=(min(draws-start,batch),n))
        parts.append(values[ix].mean(1))
    return np.quantile(np.concatenate(parts),[.025,.975],axis=0).T.tolist()


def audit(frame, *, candidate, reference, draws=10000, seed=20261216,
          tolerance=1e-12, enumerate_blocks=True):
    """Compare candidate with reference. Positive gain means lower candidate loss.

    All calculations use the same assignment for both methods. Ordered labels are
    shared across the panel. Extremes are sensitivity bounds, not confidence limits.
    """
    if not isinstance(draws,int) or draws<0 or not isinstance(seed,int) or seed<0:
        raise ValueError('draws and seed must be nonnegative integers')
    if not np.isfinite(tolerance) or tolerance<0:
        raise ValueError('invalid absolute tolerance')
    wide, labels, methods = prepare(frame)
    if reference==candidate or not {candidate,reference}<=set(methods):
        raise ValueError('provide distinct available method names: '+', '.join(methods))
    k=len(labels)
    frames=[wide.xs(name,level='method') for name in [reference,candidate]]
    means=[f.groupby(level='drug').mean() for f in frames]
    diff=frames[0]-frames[1]
    drugs=means[0].index
    cost=(means[0]-means[1]).to_numpy().reshape(len(drugs),k,k)
    avg=cost.mean(0)
    ds,dc=contrast(cost)
    s,c=map(float,contrast(avg))
    h=c-s
    # Numerical ties at the endpoints are deliberately distinct from strict reversals.
    flip=min(s,c)<-tolerance and max(s,c)>tolerance
    threshold=c/h if flip else None
    low,lperm,high,hperm=assignment(avg)
    per=pd.DataFrame(dict(drug=drugs,same=ds,cross=dc,shift=dc-ds,uniform=cost.mean((1,2))))
    endpoints={}
    for role,m in zip(['reference','candidate'],means):
        vals=m.to_numpy().reshape(len(drugs),k,k)
        same,cross=contrast(vals)
        per[role+'_same']=same
        per[role+'_cross']=cross
        endpoints[role+'_same']=float(same.mean())
        endpoints[role+'_cross']=float(cross.mean())
    n=len(drugs)
    if n>1:
        for name in ['same','cross']:
            per['omit_'+name]=(per[name].sum()-per[name])/(n-1)
    # Each row carries 1/(number of drugs x blocks observed for that drug).
    sizes=diff.groupby(level='drug').size().reindex(diff.index.get_level_values('drug')).to_numpy()
    block=diff.div(n*sizes,axis=0).groupby(level='block').sum()
    stats=[]
    for name,row in block.iterrows():
        m=row.to_numpy().reshape(k,k)
        x,y=map(float,contrast(m))
        lo,il,hi,ih=assignment(m)
        stats.append(dict(block=name,same=x,cross=y,shift=y-x,minimum=lo,maximum=hi,
                          argmin=il,argmax=ih))
    blocks=pd.DataFrame(stats)
    summary=dict(candidate=candidate,reference=reference,drugs=n,blocks=len(block),
                 units=len(diff),labels=labels,draws=draws,seed=seed,tolerance=tolerance,
                 **endpoints,same=s,cross=c,uniform=float(avg.mean()),shift=h,
                 reversal=bool(flip),same_weight_at_tie=threshold,
                 global_min=low,global_max=high,argmin=lperm,argmax=hperm,
                 block_min=float(blocks.minimum.sum()),block_max=float(blocks.maximum.sum()))
    summary['global_reversal']=bool(low< -tolerance and high>tolerance)
    summary['block_reversal']=bool(summary['block_min']< -tolerance and summary['block_max']>tolerance)
    summary['effective_draws']=draws if n>=2 else 0
    summary['global_argmin_labels']=[labels[i] for i in lperm]
    summary['global_argmax_labels']=[labels[i] for i in hperm]
    ci=_intervals(per[['same','cross','shift','uniform']].to_numpy(),draws,seed)
    for key,bounds in zip(['same','cross','shift','uniform'],ci):
        summary[key+'_ci']=bounds
    patterns=budgets=None
    if k==2:
        # Exactly r swaps: the r smallest or largest shifts give the extrema.
        # The ordering is retained so that every extreme can be reproduced.
        order=np.argsort(blocks['shift'].to_numpy(),kind='stable')
        shifts=blocks['shift'].to_numpy()[order]
        blocks['min_order']=np.argsort(order)+1
        blocks['max_order']=len(order)+1-blocks['min_order']
        budgets=pd.DataFrame(dict(switched=np.arange(len(order)+1),
            minimum=s+np.r_[0.,shifts.cumsum()],
            maximum=s+np.r_[0.,shifts[::-1].cumsum()]))
        summary['first_opposite_count']=None
        if abs(s)>tolerance:
            opts=budgets.maximum>tolerance if s<0 else budgets.minimum< -tolerance
            if opts.any():
                summary['first_opposite_count']=int(budgets.switched[opts].min())
    if k==2 and len(block)<=16 and enumerate_blocks:
        patterns=block_patterns(blocks[['same','cross']])
        patterns['result']=np.select([patterns.gain>tolerance,patterns.gain< -tolerance],
                                     ['candidate','reference'],default='tie')
        summary['patterns']=len(patterns)
        summary['candidate_patterns']=int((patterns.result=='candidate').sum())
        summary['tie_patterns']=int((patterns.result=='tie').sum())
    grid=pd.DataFrame(avg,index=labels,columns=labels)
    grid.index.name='source'
    if not np.isfinite(avg).all() or not np.isfinite(blocks[['minimum','maximum']]).all().all():
        raise ValueError('calculation overflow')
    return dict(summary=summary,grid=grid,drugs=per,blocks=blocks,patterns=patterns,budgets=budgets)
