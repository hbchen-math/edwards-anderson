"""Each independent disorder-noise pair is one observation."""
from pathlib import Path
import math,os
import numpy as np
os.chdir(Path(__file__).resolve().parent)
preset={4:25000,6:20000,8:14000,10:10000,12:6000,14:4000,16:2000,18:650}
def process():
    out=[];brackets=[]
    for r,n in preset.items():
        pth=Path(f'response_data/{r}.txt')
        if not pth.exists():continue
        a=np.loadtxt(pth,dtype=np.int64,ndmin=2)
        assert a.shape==(n,17) and np.array_equal(a[:,0],np.arange(n))
        for b,w in enumerate([r,r//2]):
            u=w*w
            x=a[:,1+b::2]
            assert (np.abs(x)<=u).all() and ((x-u)%2==0).all()
            resp=(x*x-u)/(u*(u-1))
            se=resp.std(axis=0,ddof=1)/math.sqrt(n)
            rad=(u/(u-1))*math.sqrt(math.log(2*128/.05)/(2*n))
            C=resp.mean(axis=0)
            p=2.**np.arange(-6,2)/r
            left=0
            right=w
            for t,avg,sd in zip(p,C,se):
                out.append((r,w,w*t,t,n,avg,sd,rad))
                if avg-rad>.5:left=max(left,w*t)
                if avg+rad<.5:right=min(right,w*t)
            bracket=[i for i in range(len(p)-1) if C[i]>=.5 and C[i+1]<.5]
            estimate=np.nan
            if len(bracket)==1:
                j=bracket[0]
                estimate=w*p[j]*2**((C[j]-.5)/(C[j]-C[j+1]))
            brackets.append((r,w,n,estimate,left,right))
    return out,brackets
def save():
    out,br=process()
    for stem,rows,title in [('response',out,'R w wp p n estimate se joint_95_halfwidth'),
                             ('bracket',br,'R w n descriptive_interpolation lower upper')]:
        with open(stem+'_stats.txt','w') as f:
            print(title,file=f)
            for row in rows:print(*(f'{x:.10g}' for x in row),file=f)
if __name__=='__main__':save()
