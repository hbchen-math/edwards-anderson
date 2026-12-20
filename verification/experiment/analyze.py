#!/usr/bin/env python3
"""Check plane data, estimate observables, invert bounded-mean tests.
Run in a directory with observations.csv.gz, collars.csv.gz and rectangles.csv.gz,
or in the build tree with data/ and rect/ containing finished batches."""
import os,sys,math,gzip,itertools,shutil
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.special import logsumexp
os.chdir(Path(__file__).resolve().parent)
partial='--partial' in sys.argv
save_raw='--pack' in sys.argv
out=Path('preliminary' if partial else 'results')
out.mkdir(exist_ok=True)
sizes={8:10000,12:10000,16:20000,24:20000,32:14000,48:8000,64:4000}
sizes2={16:10000,24:10000,32:10000,48:6000,64:4000}
sizes3={k:v for k,v in sizes.items() if k>=16}
pairbase={}
def files(folder,L):
    return sorted(Path(folder).glob(f'L{L}_*.csv'),key=lambda f:int(f.stem.split('_')[1]))
def pack(folder,filename,sizes):
    assert not partial
    with gzip.open(filename+'.partial','wb',compresslevel=6) as w:
        header=None
        for L in sizes:
            for file in files(folder,L):
                with open(file,'rb') as f:
                    h=next(f)
                    if header is None:
                        header=h;w.write(h)
                    else:assert h==header
                    shutil.copyfileobj(f,w)
    os.replace(filename+'.partial',filename)
if save_raw:
    pack('data','observations.csv.gz',sizes)
    pack('rect','rectangles.csv.gz',sizes2)
    pack('collar_data','collars.csv.gz',sizes3)
def load(folder,filename,sizes):
    if Path(filename).exists() and not partial:
        df=pd.read_csv(filename)
        assert set(df.L)==set(sizes)
        for L,g in df.groupby('L'):yield L,g
    else:
        for L in sizes:
            fs=files(folder,L)
            if not fs and partial:continue
            yield L,pd.concat([pd.read_csv(p) for p in fs])
# 0.05 total type I error over at most 320 scalar means, regardless of
# dependence between tests. Each direction uses an equal mixture of 9 bets.
MAX=320
H=math.log(2*MAX/.05)
BETS=np.array([.0078125,.015625,.03125,.0625,.125,.25,.5,.75,.95])
def endpoints(y):
    # y lies in [0,1]. Invert the nonnegative mean-one test factors.
    u,w=np.unique(y,return_counts=True)
    def lower(x):
        wx=(x*w).sum()/w.sum()
        l=0.; h=wx
        for _ in range(42):
            mid=(l+h)/2
            vals=(np.log1p(BETS[:,None]*(x[None,:]-mid))*w[None,:]).sum(axis=1)
            if logsumexp(vals)-math.log(len(BETS))>=H:l=mid
            else:h=mid
        return l
    return lower(u),1-lower(1-u)
rows=[]
def observe(tag,L,r,X,lo,hi,p=None,linorm=1,side=None):
    X=np.asarray(X,dtype=float)
    assert lo-1e-10<=X.min() and X.max()<=hi+1e-10
    t=(X-lo)/(hi-lo)
    l,u=endpoints(np.clip(t,0,1))
    # Conservative outward padding for ideal nearest-grid rounding per
    # original/perturbed solve, and tiny allowance for numerical inversion.
    side=L if side is None else side
    err=linorm*2*(2*side*(side-1))*2**-40/math.sqrt(2*math.pi)*r*r/(r*r-1)+1e-10
    row=dict(label=tag,L=L,r=r,n=len(X),p=p,mean=X.mean(),se=X.std(ddof=1)/math.sqrt(len(X)),
             lo=max(lo,lo+l*(hi-lo)-err),hi=min(hi,lo+u*(hi-lo)+err))
    rows.append(row)
    return row
def corr(A,r):return (A.astype(float)**2-r*r)/(r*r*(r*r-1))
def bracket(L,r,name,arr):
    # Convexity of log response in t = -log(1-p).
    # Inner and outer envelopes from secants with outward errors.
    T=-math.log(2)
    obs=[(0.,0.,0.,0.)]
    for z in arr:
        assert z['hi']>0
        obs.append((-math.log1p(-z['p']),math.log(max(z['lo'],1e-300)),math.log(z['hi']),math.log(max(z['mean'],1e-300))))
    obs.sort()
    lo=0.0; hi=math.log(2); point=np.nan
    for i,(x,Lx,Ux,Mx) in enumerate(obs):
        if Lx>=T:lo=max(lo,x)
        if Ux<=T:hi=min(hi,x)
        if i and Mx<=T<obs[i-1][3] and math.isnan(point):
            y,_,_,My=obs[i-1]
            point=y+(x-y)*(My-T)/(My-Mx)
        for y,Ly,Uy,My in obs[i+1:]:
            if Ux>T>=Uy:
                hi=min(hi,x+(y-x)*(Ux-T)/(Ux-Uy))
            # log F(t) <= -t. For t <= x, the negative of this slope
            # gives a lower support from the measured lower value at x.
            if Lx<T:
                lo=max(lo,x-(T-Lx)/max(1.,(Lx-Uy)/(y-x)))
            # Extrapolation to the right by the steepest possible secant.
            if Ly>=T and Ux>Ly:lo=max(lo,y+(y-x)*(Ly-T)/(Ux-Ly))
    if not partial:assert lo<=hi
    return dict(label=name,L=L,r=r,lower=-math.expm1(-lo),upper=-math.expm1(-hi),interp=-math.expm1(-point))
brackets=[]
summaries=[]
for L,f in load('data','observations.csv.gz',sizes):
    assert len(f)%13==0 and f.shape[1]==29 and not f.isnull().values.any()
    N=len(f)//13
    if not partial:assert N==sizes[L]
    assert (f.id.to_numpy()==np.repeat(np.arange(N),13)).all()
    assert (f.j.to_numpy()==np.tile(np.arange(13),N)).all()
    assert (f['mask'].to_numpy().reshape(-1,13)==np.array([0]*9+[2,-2,4,-4])).all()
    assert (f.score0.to_numpy().reshape(-1,13)==f.score0.to_numpy()[::13,None]).all()
    x=f.to_numpy().reshape(N,13,-1)
    a=L**-1.85;b=(L//2)**-1.85;c=(L//4)**-1.85
    p=np.array([.4*a,.7*a,a,1.5*a,.12/L,.35*b,.7*b,1.4*b,.7*c,.7*b,.7*b,.7*c,.7*c])
    assert np.max(np.abs(x[:,:,3]-p))<1e-13
    for col,r in zip(range(7,29,2),[L]+[L//2]*5+[L//4]*5):
        A=x[:,:,col];B=x[:,:,col+1]
        assert np.all((A>=0)&(A<=r*r)&((A-r*r)%2==0))
        assert np.all((B>=0)&(B<=2*r*(r-1))&((B==0)==(A==r*r)))
    def response(label,r,Z,j):return observe(label,L,r,Z,-1/(r*r-1),1,p[j])
    free=[response('whole'+str(j),L,corr(x[:,j,7],L),j) for j in range(5)]
    brackets.append(bracket(L,L,'whole',free))
    if L>=16:pairbase[L]=(f.score0.to_numpy()[::13].copy(),corr(x[:,6,9],L//2).copy())
    for q,i,j,S in [(2,9,6,[5,6,7]),(4,19,8,[8])]:
        r=L//q;prefix=f'w{q}_';a=1/(r*r-1);d=1+a
        centers=[];corners=[]
        for v in S:
            X=corr(x[:,v,i],r)
            Y=corr(x[:,v,i+2:i+10:2],r).mean(axis=1)
            centers.append(response(prefix+'center'+str(v),r,X,v))
            corners.append(response(prefix+'corners'+str(v),r,Y,v))
            if v==j:
                C=X
                observe(prefix+'placement',L,r,Y-X,-d,d,p[j],2)
        if q==2:
            brackets.append(bracket(L,r,'center',centers))
            brackets.append(bracket(L,r,'corners',corners))
        u=9 if q==2 else 11
        A=corr(x[:,u,i],r)
        B=corr(x[:,u+1,i],r)
        response(prefix+'inside',r,A,j)
        response(prefix+'outside',r,B,j)
        observe(prefix+'extloss',L,r,A-C,-d,d,p[j],2)
        observe(prefix+'intloss',L,r,B-C,-d,d,p[j],2)
        observe(prefix+'mixed',L,r,1+C-A-B,-d,2*d,p[j],3)
        observe(prefix+'jointlower',L,r,1+2*C-1.5*(A+B),-2*d,3*d,p[j],5)
    for j in range(13):
        for name,col,r in [('whole',7,L),('center2',9,L//2),('center4',19,L//4)]:
            A=x[:,j,col]; B=x[:,j,col+1]; V=corr(A,r)
            summaries.append(dict(L=L,n=N,r=r,window=name,j=j,p=p[j],mask=x[0,j,4],
                response=V.mean(),se=V.std(ddof=1)/math.sqrt(N),perfect=(A==r*r).mean(),
                minority_mean=((1-A/(r*r))/2).mean(),changed_fraction=B.mean()/(2*r*(r-1)),
                q2_mean=(A**2/r**4).mean(),q4_mean=(A**4/r**8).mean()))
    print(f"primary L={L} n={N} checked",flush=True)
bands=[]
for L,f in load('rect','rectangles.csv.gz',sizes2):
    N=len(f);r=L//2
    if not partial:assert N==sizes2[L]
    assert (f.id.to_numpy()==np.arange(N)).all() and not f.isnull().values.any()
    t=-math.log1p(-.7*r**-1.85)
    assert np.max(np.abs(f.t.to_numpy()-t))<1e-13
    a=1/(r*r-1);d=1+a
    for key in ['all','far']:
        F=[]
        for suffix in ['00','01','10','11']:
            A=f[key+suffix].to_numpy()
            assert np.all((A>=0)&(A<=r*r)&((A-r*r)%2==0))
            y=corr(A,r)
            observe(key+suffix,L,r,y,-a,1,linorm=1)
            F.append(y)
        observe(key+'_remotechange',L,r,F[0]-F[1],-d,d,linorm=2)
        observe(key+'_remotehigh',L,r,F[2]-F[3],-d,d,linorm=2)
        z=observe(key+'_D',L,r,F[0]+F[3]-F[1]-F[2],-2*d,2*d,linorm=4)
        def g(u):return math.exp(-u/16)-math.exp(-16*u)
        xmax=math.log(256)/(16-1/16)
        b=g(xmax)
        for low,high in [(1/256,48),(1/512,64),(.01,32)]:
            m=max(g(low),g(high))
            bound=max(0.,(z['lo']-b*m)/(b*b-b*m))
            bands.append(dict(L=L,r=r,key=key,t=t,D=z['mean'],Dlower=z['lo'],Dupper=z['hi'],
                              u=low,v=high,Kmin=math.ceil(low/t),Kmax=math.floor(high/t),mass_lower=bound))
    print(f"rectangle L={L} n={N} checked",flush=True)
effects=[]
joint=[]
for L,f in load('collar_data','collars.csv.gz',sizes3):
    N=len(f);r=L//2
    if not partial:assert N==sizes3[L]
    assert (f.id.to_numpy()==np.arange(N)).all() and not f.isnull().values.any()
    p=.7*r**-1.85
    assert np.max(np.abs(f.p.to_numpy()-p))<1e-13
    A=f.total.to_numpy()
    assert np.all((A>=0)&(A<=r*r)&((A-r*r)%2==0))
    base,full=pairbase[L]
    assert (f.base.to_numpy()==base[:N]).all()
    a=1/(r*r-1);d=1+a
    W=corr(A,r)
    observe('collar',L,r,W,-a,1,p=p)
    joint.append(W-full[:N])
    diff=observe('collar_change',L,r,W-full[:N],-d,d,p=p,linorm=2)
    interval=next(q for q in brackets if q['label']=='center' and q['L']==L)
    t0=-math.log1p(-p)
    tlo=-math.log1p(-interval['lower']);thi=-math.log1p(-interval['upper'])
    assert thi<=t0 or partial
    gain=max(0,diff['lo'])*tlo/t0 if thi<=t0 else 0.
    speed=math.log(.5)/math.log(.5+min(gain,.49999))
    ratio=-math.expm1(-speed*thi)/(-math.expm1(-thi))
    effects.append(dict(L=L,r=r,n=N,p=p,tlo=tlo,thi=thi,change=diff['mean'],lower=diff['lo'],upper=diff['hi'],
        gain_at_half=gain,time_factor=speed,half_ratio=ratio))
    print(f"collar L={L} n={N} checked",flush=True)


# A single lower bound for the time-ratio increase averaged equally across
# the five sizes. Means need not agree. The product test is valid by AM-GM.
if len(effects)==len(sizes3):
    pooled=np.concatenate(joint)
    N=len(pooled)
    weights=np.concatenate([np.full(e['n'],N/(len(effects)*e['n'])) for e in effects])
    # Known affine rescaling equalizes weights in the expected grand mean.
    # The resulting observations are independent, bounded but non-identical.
    wmax=weights.max()*64/63
    pool=observe('collar_pooled',0,8,pooled*weights,-wmax,wmax,linorm=2*weights.max(),side=64)
    gain0=max(0,pool['lo'])*min(e['tlo']/(-math.log1p(-e['p'])) for e in effects)
    eps0=max(e['thi'] for e in effects)
    print("pool",pool,"lower gain",gain0)


orbit_sizes={8:8000,16:6000,24:4000,32:2000,48:1000,64:500}
archive=Path("orbits.csv.gz")
if save_raw:
    with gzip.open("orbits.csv.gz.partial","wb",compresslevel=6) as w:
        for L in orbit_sizes:
            with open(f'orbit_data/L{L}.csv','rb') as raw:
                header=next(raw)
                if L==8:w.write(header)
                else:assert header==b'L,id,p,base,homogeneous,cut\n'
                shutil.copyfileobj(raw,w)
    os.replace("orbits.csv.gz.partial",archive)
if not partial:
    of=pd.read_csv(archive)
    assert set(of.L)==set(orbit_sizes)
for L,n in orbit_sizes.items():
    if partial:
        f0=Path(f'orbit_data/L{L}.csv')
        if not f0.exists() or f0.stat().st_size==0:continue
        g=pd.read_csv(f0)
        if len(g)!=n:continue
    else:g=of[of.L==L]
    p=.7*L**-1.85
    assert len(g)==n and not g.isnull().values.any() and (g.L==L).all()
    assert (g.id.values==np.arange(n)).all() and abs(g.p-p).max()<1e-13
    for arr in [g.cut.values,g.homogeneous.values]:
        assert ((arr>=0)&(arr<=L**2)&((L**2-arr)%2==0)).all()
    a=1/(L**2-1);b=1+a
    A=corr(g.homogeneous.values,L);B=corr(g.cut.values,L)
    observe('orbit_homogeneous',L,L,A,-a,1,p)
    observe('orbit_cut',L,L,B,-a,1,p)
    v=observe('orbit_difference',L,L,B-A,-b,b,p,2)
    print('orbit',L,n,v['mean'],v['lo'],v['hi'])


assert len(rows)<=MAX
for name,tab in [('intervals',rows),('half',brackets),('profiles',summaries),('bands',bands),('effects',effects)]:
    pd.DataFrame(tab).to_csv(out/(name+'.csv'),index=False,float_format='%.14g')
print("Total scalar intervals",len(rows))
print(pd.DataFrame(brackets).to_string(index=False))
if bands:print(pd.DataFrame(bands).query("u==1/256").to_string(index=False))
