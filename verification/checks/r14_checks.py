"""Finite checks for free-square cuts and exact optimizing words. Run with Python 3 and NumPy and SciPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from collections import Counter
r=3
n=r*r
E=[(i,i+j) for i in range(n) for j in (1,r) if i+j<n and (j==r or i%r<r-1)]
m=len(E)
Q=[sum(1<<E.index(edge) for edge in ((i,i+1),(i,i+r),(i+1,i+1+r),(i+r,i+1+r)))
    for i in range(n-r) if i%r<r-1]
P=sum(1<<i for i in range(m) if sum(q>>i&1 for q in Q)==1)
def members(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask-=bit
def comps(mask,adj):
    while mask:
        cluster=mask&-mask
        front=cluster
        while front:
            nxt=0
            for i in members(front):
                nxt |= adj[i]
            front=nxt & mask & ~cluster
            cluster |= front
        yield cluster
        mask ^= cluster
primal=[0]*n
dual=[0]*m
for i,(u,v) in enumerate(E):
    primal[u]|=1<<v
    primal[v]|=1<<u
    for q in Q:
        if q>>i&1:
            dual[i]|=q
sites=(1<<n)-1
spins=(1-2*((np.arange(1<<(n-1))[:,None]*2>>np.arange(n))&1)).astype(np.int8)
products=spins[:,[u for u,v in E]]*spins[:,[v for u,v in E]]
cuts=((products<0).astype(np.int64)@(1<<np.arange(m)))
assert len(set(cuts))==1<<(n-1)
index={int(c):i for i,c in enumerate(cuts)}

rng=np.random.default_rng(14122026)
from scipy.optimize import linprog
G,Z=rng.normal(size=(2,m))
score=products@G
M=max(score)
count=Counter()
for c in index:
    sub=[d for d in index if d&c==d]
    for a in index:
        b=a^c
        # All exchanges across any subcut preserve the summed score.
        for d in sub:
            assert (a^d) in index and (b^d) in index
            assert abs(score[index[a]]+score[index[b]]-score[index[a^d]]-score[index[b^d]])<1e-9
            count["exchanges on all subcuts"]+=1
        count["ordered pairs"]+=1
    if c and len(sub)==2:
        # Check tangent directions to every minimal cut on every visited plaquette.
        for q in Q:
            if not c&q: continue
            assert (c&q).bit_count()==2
            for k in members(c&q):
                for d in index:
                    dd=(d&q).bit_count()-2*((d>>k)&1)
                    assert dd>=0 and (d!=c or dd==0)
                    count["plaquette direction tests"]+=1
# Planar correction inequality at all gauges and eight input fields.
C=((1-products)/2).astype(float)
largest=0.
for raw in [G,Z,*rng.normal(size=(6,m))]:
    M=max(products@raw)
    for u in products:
        y=raw*u
        D=M-y.sum()
        res=linprog(np.ones(m),A_ub=-C,b_ub=C@y,bounds=list(zip(np.zeros(m),np.maximum(0.,-y))),method="highs")
        assert res.success and res.fun<=.75*D+1e-8 and min(C@(y+res.x))>=-1e-8
        if D>1e-8: largest=max(largest,res.fun/D)
        count["cone correction linear programs"]+=1
# Verify Jacobian in the rank estimate independently on nonsingular slope simplices.
for j in range(1,11):
    for _ in range(100):
        while True:
            S=rng.integers(-1,2,(j+1,j))
            det=abs(np.linalg.det(S[1:]-S[0]))
            if det>.5:break
        lam=(rng.dirichlet(np.ones(j+1))+1/(j+1))/2
        y=lam@S
        jac=abs(np.linalg.det(lam[1:,None]*(S[1:]-y)))
        assert abs(jac/(np.prod(lam)*det)-1)<1e-8
        count["simplex Jacobians"]+=1
def charge(batch):
    r=batch.shape[1]
    H=r
    v=np.ones((len(batch),1,1),bool)
    charged=np.zeros(len(batch))
    total=np.zeros(len(batch))
    while H>0:
        t=batch.reshape(len(batch),r//H,H,r//H,H).mean((2,4))
        minority=np.minimum(t,1-t)
        stop=v&(minority>=1/16)
        keep=v&~stop
        charged+=H*(minority*v).sum((1,2))
        # Sum of geometric weights to each stopped cell or final continuing minority.
        total+=2*H*stop.sum((1,2))
        if H==1: total+=2*H*(minority*keep).sum((1,2))
        v=np.repeat(np.repeat(keep,2,axis=1),2,axis=2)
        H//=2
    per=(batch[:,1:,:]!=batch[:,:-1,:]).sum((1,2))+(batch[:,:,1:]!=batch[:,:,:-1]).sum((1,2))
    assert np.all(charged<=total+1e-10) and np.all(total<=8*per/(1-1/np.sqrt(2))+1e-10)
    count["dyadic charge patterns at side "+str(r)]+=len(batch)
charge(((np.arange(65536)[:,None]>>np.arange(16))&1).reshape(-1,4,4))
for side in (16,64):
    for p in (.001,.005,.01,.02,.04,.08,.16,.5):
        charge(rng.random((250,side,side))<p)
# Every simple cycle on a 4 by 4 dual grid is a minimal cut in a free 5 by 5 square.
from collections import defaultdict
neighbors={i:[j for j in range(16) if abs(i%4-j%4)+abs(i//4-j//4)==1] for i in range(16)}
cycles=[]
def walk(path):
    v=path[-1]
    for u in neighbors[v]:
        if u==path[0] and len(path)>=4 and path[1]<path[-1]:
            cycles.append(tuple(path))
        elif u>path[0] and u not in path:
            walk(path+[u])
for v in neighbors:walk([v])
def bond(a,b):return (min(a,b),max(a,b))
def edges(c):return tuple(bond(c[i],c[(i+1)%len(c)]) for i in range(len(c)))
data=[(c,set(c),edges(c),set(edges(c))) for c in cycles]
for I,VI,EI,SI in data:
    seen={}
    for D,VD,ED,SD in data:
        if len(D)>=len(I):continue
        common=SI&SD
        if not common or len(common)+1!=len(VI&VD):continue
        # Common vertices and edges form a subgraph of a proper arc of a cycle.
        # A forest with v-1 edges is connected.
        ends=[i for i in range(len(I)) if EI[i-1] in common and EI[i] not in common]
        assert len(ends)==1
        start=I[ends[0]]
        i=D.index(start)
        step=1 if ED[i] not in SI else -1
        path=[start]
        while True:
            i=(i+step)%len(D)
            path.append(D[i])
            if D[i] in VI:break
        assert len(path)-1==len(SD-common)
        for e in common:
            key=e,tuple(path)
            assert seen.setdefault(key,D)==D
            count["rooted single-detour reconstructions"]+=1
count["dual cycles enumerated"]=len(cycles)


for k,v in count.items(): print(k, v)
print('maximum observed correction / positive deficit',round(largest,8))
print('All finite checks passed. They do not establish any asymptotic conclusion.')
