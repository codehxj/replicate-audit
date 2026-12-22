"""An exact diagnostic in which diagonal and off-diagonal averages miss a reversal."""
from pathlib import Path
import numpy as np
from replicate_audit import profile_losses, audit, export

target=np.eye(3)[None,:,:]
scores=profile_losses({'zero':np.zeros_like(target),'shifted':1.5*np.roll(target,-1,axis=1)},
    target,units=['synthetic'],blocks=['unit'],labels=['A','B','C'],
    genes=['g1','g2','g3'],target_genes=['g1','g2','g3'])
result=audit(scores,candidate='shifted',reference='zero',draws=0)
print(result['grid'])
export(result,Path('three_repeats_output'))
