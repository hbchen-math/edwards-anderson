import numpy as np, sys, math
from pathlib import Path
def summarize(p):
    a=np.loadtxt(p,ndmin=2)
    r,w,x,y,d,k,ki,g,R,F,loss=a.T
    c=2*g*np.sqrt(w/k)
    z=lambda v:np.percentile(v,[10,50,90])
    return [int(r[0]),int(w[0]),len(g),g.mean(),np.median(g),np.median(k),k.mean(),R.mean(),F.mean(),(loss<1.).mean(),np.median(c),*(np.mean((c<=v)*R) for v in [.25,.5,1.,2.]),np.median(loss),np.mean(R[c<.25]),np.mean((k>=w)*R),np.mean(g[c<=.5]),np.mean(F[c<=.5])]
def rows():
    return sorted([summarize(p) for p in Path('data').glob('s*.txt')])
if __name__=='__main__':
    print('r window n meanGap medianGap medk meank reverse facet swap medc m.25 m.5 m1 m2 medloss rev_at_.25 rev_and_long gap_at_.5 facet_at_.5')
    for row in rows(): print(*[f'{v:.5f}' if isinstance(v,float) else v for v in row])
