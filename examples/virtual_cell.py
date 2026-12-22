"""Create three simulated files and run a labelled fit, unlabelled application and test."""
import argparse
from pathlib import Path
import numpy as np
from replicate_audit.cli import entry

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    path=p.parse_args().out
    path.mkdir(parents=True,exist_ok=False)
    rng=np.random.default_rng(347)
    for role,n in [('training',20),('test',8)]:
        common=rng.normal(size=(n,1,16))
        p=common+rng.normal(size=(n,3,16))*.6
        y=common+.5*(p-common)+rng.normal(size=(n,3,16))*.2
        genes=np.array([f'g{i}' for i in range(16)])
        fields=dict(pred=p,genes=genes,labels=np.array(['1','2','3']),
                    drug=np.array([role+str(i) for i in range(n)]),block=np.repeat('context',n))
        np.savez_compressed(path/(role+'.npz'),truth=y,target_genes=genes,**fields)
        if role=='test':
            np.savez_compressed(path/'query.npz',**fields)
    entry(['fit',str(path/'training.npz'),'--out',str(path/'fit')])
    model=str(path/'fit'/'fit.json')
    entry(['apply',str(path/'query.npz'),'--model',model,'--out',str(path/'output')])
    entry(['evaluate',str(path/'test.npz'),'--model',model,'--out',str(path/'scores')])
    with np.load(path/'output'/'calibrated.npz') as out:
        np.testing.assert_allclose(p.mean(1),out['pred'].mean(1),atol=1e-12)
    print('Verified unchanged mean profiles for all eight held-out perturbations.')

if __name__=='__main__':main()
