"""File interface for calibration, application and held-out evaluation."""
import json,hashlib
from dataclasses import asdict
from pathlib import Path
from importlib.resources import files
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from .calibration import fit, evaluate, Calibration, read_moments, from_profiles
from . import __version__

def _load(path,method):
    if path.suffix.lower()=='.csv':
        return read_moments(path,method)
    with np.load(path,allow_pickle=False) as d:
        return from_profiles(**{k:d[k] for k in ('pred','truth','drug','block','labels','genes','target_genes')},method=method)

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def commands(sub):
    for name,desc in [('pack','Convert wide prediction CSV and optional matched targets to NPZ'),
                      ('unpack','Export the prediction field of a profile NPZ to CSV')]:
        parser=sub.add_parser(name,help=desc)
        parser.add_argument('input',type=Path)
        if name=='pack': parser.add_argument('--targets',type=Path)
        parser.add_argument('--out',type=Path,required=True)

    for action,helptext in [('fit','Learn retention from moments CSV or labelled NPZ'),
                            ('apply','Calibrate an unlabelled prediction NPZ'),
                            ('evaluate','Score a frozen fit on new drugs'),
                            ('calibrate-demo','Run the SciPlex3 calibration example')]:
        p=sub.add_parser(action,help=helptext)
        if action!='calibrate-demo':
            p.add_argument('input',type=Path)
        if action=='fit':
            p.add_argument('--method',default='model')
            group=p.add_mutually_exclusive_group()
            group.add_argument('--scope',choices=['global','block'],default='block')
            group.add_argument('--groups',type=Path,help='JSON object mapping each block to one group')
            p.add_argument('--budget',type=int,help='Maximum number of groups with changed order')
        if action in ['apply','evaluate']:
            p.add_argument('--model',type=Path,required=True)
        p.add_argument('--out',type=Path,required=True)

def _draw(dest,model):
    model.save(dest/'fit.json')
    rows=[]
    for w in np.linspace(0,1,101):
        rows.append(model.metrics(w))
    pd.DataFrame(rows).to_csv(dest/'curve.csv',index=False)
    pd.DataFrame([dict(group=g,source=s,low=model.low_order[g][i],high=model.high_order[g][i])
                  for g in model.low_order for i,s in enumerate(model.labels)]).to_csv(dest/'assignments.csv',index=False)
    payload={k:v for k,v in asdict(model).items() if k not in ['training_drugs','genes']}
    payload.update(n=len(model.training_drugs),version=__version__)
    js=json.dumps(payload,allow_nan=False).replace('<',r'\u003c').replace('>',r'\u003e').replace('&',r'\u0026')
    page=files(__package__).joinpath('calibration.html').read_text(encoding='utf-8')
    (dest/'report.html').write_text(page.replace('@@DATA@@',js),encoding='utf-8')

def workflow(o):
    dest=o.out
    if dest.exists(): raise FileExistsError('select a fresh output directory')
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        root=Path(tmp)/'result'
        root.mkdir()
        inputs={name:digest(getattr(o,name)) for name in ('input','model','groups','targets') if getattr(o,name,None)}
        model=None
        if o.action in ('pack','unpack'):
            from .tables import pack,unpack
            if o.action=='pack':
                np.savez_compressed(root/'profiles.npz',**pack(o.input,o.targets))
            else:
                unpack(o.input,root/'profiles.csv')
        elif o.action=='calibrate-demo':
            f=files(__package__).joinpath('moments.csv')
            from importlib.resources import as_file
            with as_file(f) as p:
                inputs['demo']=digest(p)
                data=read_moments(p,'source_residual')
            model=fit(data)
            _draw(root,model)
        elif o.action=='fit':
            scope=json.loads(o.groups.read_text(encoding='utf-8')) if o.groups else o.scope
            model=fit(_load(o.input,o.method),scope=scope,budget=o.budget)
            _draw(root,model)
        else:
            model=Calibration.load(o.model)
            if o.action=='apply':
                with np.load(o.input,allow_pickle=False) as d:
                    if 'truth' in d: raise ValueError('apply accepts unlabelled input only')
                    pred=model.transform(d['pred'],labels=d['labels'],genes=d['genes'])
                    if len(d['genes'])!=pred.shape[2] or len(set(map(str,d['genes'])))!=pred.shape[2]:
                        raise ValueError('invalid genes')
                    from .calibration import _ids
                    keys={k:d[k] for k in ['drug','block','labels','genes']}
                    for name in keys:
                        if keys[name].ndim!=1: raise ValueError('metadata must be vectors')
                        _ids(keys[name],name)
                    if len(d['drug'])!=len(pred) or len(d['block'])!=len(pred) or len(set(zip(d['drug'],d['block'])))!=len(pred):
                        raise ValueError('invalid row keys')
                    np.savez_compressed(root/'calibrated.npz',pred=pred,**keys)
            else:
                res=evaluate(model,_load(o.input,model.method))
                pd.DataFrame.from_dict(res,orient='index').rename_axis('rule').to_csv(root/'evaluation.csv')
        meta=dict(version=__version__,action=o.action,retention=model.retention if model else None,inputs=inputs,
                  files={f.name:digest(f) for f in sorted(root.iterdir())})
        (root/'manifest.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
        root.rename(dest)
    note=f' | retention {model.retention:.8g}' if model else ''
    print(f'{o.action}{note} | {dest}')
