"""Portable CSV interface for repeat-specific profiles with explicit row keys."""
import csv
from pathlib import Path
import numpy as np
from .calibration import _ids, _array

KEYS=('drug','block','repeat')

def _table(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,strict=True)
        headers=next(reader,[])
        if tuple(headers[:3])!=KEYS or len(headers)<4:
            raise ValueError('expected drug,block,repeat followed by feature columns')
        _ids(headers,'headers',True)
        values={}
        for i,row in enumerate(reader,2):
            if len(row)!=len(headers):
                raise ValueError(f'row {i} has the wrong number of columns')
            key=_ids(row[:3],'row keys')
            if key in values:raise ValueError('duplicate row '+repr(key))
            values[key]=np.asarray(row[3:],dtype=float)
        if not values:raise ValueError('empty profile table')
    return values,headers[3:]

def pack(predictions, targets=None):
    """Map row keys to sorted conditions and repeats, and align optional targets."""
    try:
        p,g=_table(predictions)
        labels=sorted({k[2] for k in p})
        conditions=sorted({k[:2] for k in p})
        if len(labels)<2 or len(p)!=len(conditions)*len(labels):
            raise ValueError('a common complete set of at least two repeats is required')
        def stack(table):
            return _array([[table[d,b,r] for r in labels] for d,b in conditions])
        result=dict(pred=stack(p),labels=np.asarray(labels),genes=np.asarray(g),
                    drug=np.asarray([d for d,_ in conditions]),block=np.asarray([b for _,b in conditions]))
        if targets is not None:
            y,yg=_table(targets)
            if p.keys()!=y.keys():raise ValueError('target condition or repeat keys differ')
            if set(g)!=set(yg):raise ValueError('target feature names differ')
            ix={v:i for i,v in enumerate(yg)}
            result.update(truth=stack(y)[:,:,[ix[a] for a in g]],target_genes=np.asarray(g))
        return result
    except csv.Error as exc:
        raise ValueError('invalid CSV quoting') from exc

def unpack(path,dest):
    """Export the prediction field of a packed or calibrated NPZ."""
    with np.load(path,allow_pickle=False) as data:
        p=_array(data['pred'])
        genes=_ids(data['genes'],'genes',True)
        labels=_ids(data['labels'],'labels',True)
        d=_ids(data['drug'],'drug')
        b=_ids(data['block'],'block')
        if (p.shape!=(len(d),len(labels),len(genes)) or len(b)!=len(d)
                or len(set(zip(d,b)))!=len(d) or set(genes).intersection(KEYS)):
            raise ValueError('invalid axes or duplicate identifiers')
        with Path(dest).open('x',encoding='utf-8',newline='') as out:
            writer=csv.writer(out)
            writer.writerow(KEYS+genes)
            for i,(drug,block) in enumerate(zip(d,b)):
                for j,r in enumerate(labels):
                    writer.writerow([drug,block,r,*p[i,j].tolist()])
