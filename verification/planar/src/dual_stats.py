"""One-sided simultaneous bounds for four prespecified full squares."""
import math,os
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
print('r n normal upper quantile lower se_normal se_quantile')
for r,n in [(6,12000),(8,12000),(10,8000),(12,4500)]:
    p=Path(f'dual_data/{r}_{r}_{n}_{2751900+r}_0.8.txt')
    if not p.exists():continue
    a=np.loadtxt(p,ndmin=2)
    assert a.shape==(n,6) and np.array_equal(a[:,0],np.arange(n))
    u=(a[:,3]>0).astype(float)
    x,y=a[:,4:].T
    assert ((x>0)==(y>0)).all()
    q=4*x*y/np.where(x>0,(x+y)**2,1)
    assert (q>=0).all() and (q<=1.0000001).all()
    b=math.sqrt(math.log(8/.05)/(2*n))
    print(r,n,*[f'{m:.10f}' for m in [u.mean(),u.mean()+b,q.mean(),q.mean()-b,u.std(ddof=1)/math.sqrt(n),q.std(ddof=1)/math.sqrt(n)]])
