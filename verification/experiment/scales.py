"""Descriptive finite-size tests against simultaneous bands, no new sampling."""
import numpy as np
import csv
from pathlib import Path
source=Path(__file__).resolve().parent/'results'
cross=list(csv.DictReader(open(source/'half.csv')))
obs=list(csv.DictReader(open(source/'intervals.csv')))
for label,prefix in [('whole','whole'),('center','w2_center'),('corners','w2_corners')]:
    y=np.array([[float(z[t]) for t in ('r','lower','upper','interp')] for z in cross if z['label']==label])
    r,lo,hi,I=y.T
    lo=lo-1e-11
    hi=hi+1e-11
    i,j=np.triu_indices(len(y),1)
    low=(np.log(lo[i]/hi[j])/np.log(r[j]/r[i])).max()
    high=(np.log(hi[i]/lo[j])/np.log(r[j]/r[i])).min()
    print(label,'p power interval',low,high,'log-linear interpolation fit',-np.polyfit(np.log(r), np.log(I),1)[0])
    print('prefactor range at 1.83179', (lo*r**1.83179).max(), (hi*r**1.83179).min())
    y=np.array([[float(z[t]) for t in ('r','lo','hi','p')] for z in obs
                 if z['label'].startswith(prefix) and z['label'][len(prefix):].isdigit()])
    r,lo,hi,p=y.T
    # Protect against tabulation rounding, exact time via the original grid.
    labels=[z['label'] for z in obs if z['label'].startswith(prefix) and z['label'][len(prefix):].isdigit()]
    ps=np.array([(.12/r[k] if labels[k]=='whole4' else [.4,.7,1,1.5,0,.35,.7,1.4][int(labels[k][-1])]*r[k]**(-1.85))
                 for k in range(len(p))])
    assert max(abs(ps-p))<2e-14
    t=-np.log1p(-ps)
    a,b=np.log(lo-1e-10),np.log(hi+1e-10)
    # Necessary monotonicity and convex log-profile tests, including F(0)=1.
    b=np.r_[b,0.]
    r=np.r_[r,1.]
    t=np.r_[t,0.]
    m=len(a)
    j,k=np.where(a[:,None]>b[None,:])
    i,jj,kk=np.where((b[:,None,None]>a[None,:,None]) & (a[None,:,None]>b[None,None,:]))
    lam=(b[i]-a[jj])/(b[i]-b[kk])
    def gaps(alpha):
        x=t*r**alpha
        return np.r_[x[k]/x[j]-1,((1-lam)*x[i]+lam*x[kk])/x[jj]-1]
    # Each normalized margin is convex in alpha. If same inequality is
    # violated at the endpoints, the entire interval is excluded.
    allowed=[]
    prev=gaps(0.)
    for l in range(3000):
        curr=gaps((l+1)/1000)
        if np.min(np.maximum(curr,prev))>=-1e-8:
            allowed.append(l)
        prev=curr
    print('common log-convex in OU time, not excluded inside [0,3]:',
          (min(allowed)/1000,(max(allowed)+1)/1000) if allowed else 'none',
          'test margin at 1.83179',min(gaps(1.83179)))
