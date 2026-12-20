import sys,os
import numpy as np
from pathlib import Path
from collections import defaultdict
base=Path(__file__).resolve().parent
os.chdir(base)
files=defaultdict(list)
manifest=[]
for p in sorted(Path('oblique_data').glob('*.txt')):
    i,j,n,seed,c=p.stem.split('_')
    files[(int(i),int(j),float(c))].append(p)
    manifest.append(f'{i} {j} {n} {seed} {c}')
Path('oblique_data/manifest').write_text('\n'.join(manifest)+'\n')
print("r w gap_cap c n support harmonic se_harmonic raw")
for (i,j,c),ps in sorted(files.items()):
    a=np.vstack([np.loadtxt(p,ndmin=2) for p in ps])
    for k,rad in enumerate([.25,.5,.75,1.,1.25,1.5,2.,3.,4.,100.]):
        m,n=a[:,4+2*k:6+2*k].T
        assert ((m>0)==(n>0)).all()
        h=4*m*n/np.where(m>0,(m+n)**2,1)
        print(i,j,c,rad,len(h),*[f"{t:.8f}" for t in [(m>0).mean(),h.mean(),h.std(ddof=1)/np.sqrt(len(h)),m.mean()**2/np.mean(m*m)]],flush=True)
