"""Higher-precision variation of the supplied moment calculation.
The transform passes through coordinates in reverse, and orthant recursion
reduces the last positive index. This script produces the two local caches
for diagonal_recheck.py. Only that file checks the 64-penalty comparison.
"""
from collections import defaultdict
from functools import lru_cache
from math import factorial, isqrt

S = 10**210
R = 129
QDEN=10**6
ZERO, ONE = (0, 0), (S, S)

def add(a, b):
    return a[0]+b[0], a[1]+b[1]

def sub(a, b):
    return a[0]-b[1], a[1]-b[0]

def scale(a, n):
    return (a[0]*n, a[1]*n) if n >= 0 else (a[1]*n, a[0]*n)

def div(a, n):
    assert n > 0
    return a[0]//n, -((-a[1])//n)

def prod(a, b):
    seq = [x*y for x in a for y in b]
    return div((min(seq), max(seq)), S)

def sq(a):
    x, y = a
    return div((0 if x <= 0 <= y else min(x*x, y*y), max(x*x, y*y)), S)

def root(a):
    assert a[0]>=0
    return isqrt(a[0]*S), isqrt(a[1]*S)+1

def reciprocal(a):
    assert a[0]>0
    return S*S//a[1], S*S//a[0]+1

def atan(n):
    # Alternating series for arctan(1/n). Stop when the next term
    # has size less than one unit of the last retained decimal.
    a = ZERO
    k, v = 0, n
    while (2*k+1)*v < S:
        a = add(a, div(scale(ONE, (-1)**k), (2*k+1)*v))
        k, v = k+1, v*n*n
    return add(a, (-1, 1))

PI = sub(scale(atan(5),16), scale(atan(239),4))
A0 = div(prod(PI, reciprocal(root(scale(ONE,3)))), 3)
DENS = scale(reciprocal(sq(PI)),4)

@lru_cache(None)
def orthant(alpha):
    if not alpha:
        return ONE
    if not any(alpha):
        assert len(alpha)==2
        return A0
    i=max(j for j,k in enumerate(alpha) if k)
    b=list(alpha)
    b[i]-=1
    total=ZERO
    for j,k in enumerate(b):
        a=b.copy()
        if k:
            a[j]-=1
            z=scale(orthant(tuple(sorted(a))),k)
        else:
            del a[j]
            z=orthant(tuple(sorted(a)))
        total=add(total,z)
        if j==i:
            keep=z
    return sub(keep,div(total,len(b)+1))

@lru_cache(None)
def boundary(p,a):
    if not p:
        return orthant(a)
    t=ZERO
    for j in range(3):
        b=list(a)
        b[j]+=1
        t=add(t,boundary(p-1,tuple(sorted(b))))
    return t

@lru_cache(None)
def moment(a):
    # a[1:] is sorted, all entries even
    if not any(a):
        return div(ONE,12)
    i=next(j for j,k in enumerate(a) if k)
    c=list(a)
    c[i]-=2
    assert c[i]>=0 and a[i]%2==0
    m=scale(moment((c[0],)+tuple(sorted(c[1:]))),a[i]-1)
    if i==0:
        return add(m,prod(DENS,boundary(a[0]-1,a[1:])))
    c[i]+=1
    return sub(m,prod(DENS,orthant(tuple(sorted(c[1:])))))

def shifted(a,b):
    return tuple(x+y for x,y in zip(a,b))

def average(P,a=(0,0,0,0)):
    z=ZERO
    for b,n in P.items():
        if n:
            c=shifted(a,b)
            z=add(z,scale(moment((c[0],)+tuple(sorted(c[1:]))),n))
    return z

def times(P,i):
    a=[0]*4
    a[i]=1
    return {shifted(b,a):n for b,n in P.items()}

def deriv(P,i):
    a=[0]*4
    a[i]=-1
    return {shifted(b,a):n*b[i] for b,n in P.items() if b[i]}

def combine(*ps):
    t=defaultdict(int)
    for p in ps:
        for a,n in p.items():
            t[a]+=n
    return t

def shift(P):
    return combine(deriv(P,1),{a:-n for a,n in times(P,1).items()})

def norm_sq(P):
    t=defaultdict(int)
    for a,n in P.items():
        for b,k in P.items():
            t[shifted(a,b)]+=n*k
    return average(t)


# Each row gives the four half-exponents, then one coefficient per probe.
probes=[
    (0, 0, 0, 0, 100000000, 100000000),
    (0, 0, 1, 0, -133140996, -115191093),
    (0, 0, 1, 1, 27620840, 14713150),
    (0, 0, 2, 0, 56125249, 45468761),
    (0, 0, 2, 1, 1978812, -777789),
    (0, 0, 2, 2, 380433, 769531),
    (0, 0, 3, 0, -8080099, -6732528),
    (0, 0, 3, 1, -98961, 96510),
    (0, 0, 4, 0, 371002, 311320),
    (0, 1, 0, 0, -74802424, -66670818),
    (0, 1, 1, 0, 27221558, 19960426),
    (0, 1, 1, 1, 20954919, 15934470),
    (0, 1, 2, 0, -1323439, -1459577),
    (0, 1, 2, 1, -2303008, -1770726),
    (0, 1, 3, 0, -45235, -12189),
    (0, 2, 0, 0, 20985376, 18327076),
    (0, 2, 1, 0, -398086, -243969),
    (0, 2, 1, 1, -2234635, -1429335),
    (0, 2, 2, 0, -113024, 69497),
    (0, 3, 0, 0, -2125736, -1691858),
    (0, 3, 1, 0, -84847, -6039),
    (0, 4, 0, 0, 71852, 58637),
    (1, 0, 0, 0, 7002634, -2344341),
    (1, 0, 1, 0, 9854147, 12711113),
    (1, 0, 1, 1, -4890995, -2503915),
    (1, 0, 2, 0, -3259306, -2736968),
    (1, 0, 2, 1, -108725, -77078),
    (1, 0, 3, 0, 172338, 142675),
    (1, 1, 0, 0, 3694668, 5741027),
    (1, 1, 1, 0, -3262113, -2705917),
    (1, 1, 1, 1, -357486, -293738),
    (1, 1, 2, 0, 97351, 74095),
    (1, 2, 0, 0, -1099949, -1258698),
    (1, 2, 1, 0, 77211, 14792),
    (1, 3, 0, 0, 48309, 40573),
    (2, 0, 0, 0, -2100177, -1279377),
    (2, 0, 1, 0, -30682, -412273),
    (2, 0, 1, 1, 176727, 105717),
    (2, 0, 2, 0, 64686, 59387),
    (2, 1, 0, 0, 134875, -29193),
    (2, 1, 1, 0, 85356, 82038),
    (2, 2, 0, 0, 15155, 25687),
    (3, 0, 0, 0, 111595, 90173),
    (3, 0, 1, 0, -9325, 575),
    (3, 1, 0, 0, -7561, -4890),
    (4, 0, 0, 0, -1602, -1526),
]

def poly(col):
    H={}
    for a,b,c,d,*row in probes:
        H[2*a,2*b,2*c,2*d]=H[2*a,2*b,2*d,2*c]=row[col]
    return times(H,1)

def indices():
    for a in range(0,R+1,2):
        for b in range(1,R+1-a,2):
            for c in range(0,R+1-a-b,2):
                for d in range(0,R+1-a-b-c,2):
                    yield a,b,c,d

@lru_cache(None)
def hermite(n):
    return [(-1)**k*factorial(n)//(2**k*factorial(k)*factorial(n-2*k))
            for k in range(n//2+1)]

def enclosures(P):
    U=times(P,1)
    A=combine(deriv(deriv(U,0),0),shift(shift(U)))
    B=deriv(shift(U),0)
    C2=sq(add(root(norm_sq(A)),scale(root(norm_sq(B)),2)))
    v={}
    for a,b,c,d in indices():
        if c<=d:
            v[a,b,c,d]=average(P,(a,b,c,d))
    for a,b,c,d in indices():
        if c>d:
            v[a,b,c,d]=v[a,b,d,c]
    print('Moments computed',len(v),flush=True)
    for j in reversed(range(4)):
        updated={}
        for a in v:
            s=ZERO
            for k,z in enumerate(hermite(a[j])):
                b=a[:j]+(a[j]-2*k,)+a[j+1:]
                s=add(s,scale(v[b],z))
            updated[a]=s
        v=updated
        print('Hermite transform',j,flush=True)

    u=v[0,1,0,0]
    tail=scale(norm_sq(P),2)
    low=defaultdict(lambda:ZERO)
    for (i,j,k,l),x in v.items():
        den=factorial(i)*factorial(j)*factorial(k)*factorial(l)
        tail=sub(tail,div(scale(sq(x),2),den))
        mu=i,j-1,k,l
        m=sum(mu)
        if not m:continue
        d=add(scale(x,i+1),scale(v[j-1,i+1,k,l],j))
        jo=int(i>0)+int(j>1)
        single=(jo==1 and k+l==0)
        h=sum(max(0,b-2) for b in mu)
        a=m,h,jo
        low[a]=add(low[a],div(scale(sq(d),1+int(single)),den*(i+1)))
    main=div(scale(C2,2*(R+2)),(R+1)**2*R)
    other=div(tail,R+1)
    target=scale(sq(u),4)
    for name,z in [('4u^2',target),('T',tail),('C2',C2)]:
        print(name,*(v/S for v in z),flush=True)
    return target,dict(low),tail,sq(add(root(main),root(other)))

if __name__=='__main__':
    import pickle
    for i in [0,1]:
        data=enclosures(poly(i))
        with open('row129_%d.cache'%i,'wb') as f:
            pickle.dump(data,f)
