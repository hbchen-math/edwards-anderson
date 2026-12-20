"""Overlapping-star lower cutoff and square response. Python 3.10+.

All star enclosures use integer arithmetic with a common denominator 10**170.
The last stage uses mpmath.iv only for the monotone angular upper sum.
The moment recurrence follows EA_projected_star.tex.
"""
from collections import defaultdict
from functools import lru_cache
from math import factorial, isqrt

S = 10**170
R = 87
QDEN = 10000
# max s * 100, c * QDEN, q * QDEN
rows=[(0,0,540),(20,15000,705),(35,11000,675),(50,10000,667),
      (65,8000,648),(80,7000,638),(100,5000,615),(120,4000,602)]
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
    i=next(j for j,k in enumerate(alpha) if k)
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

# Coefficients of h, multiplied by 100000. This common factor cancels.
basis=[(a,b,c,d) for a in range(3) for b in range(3-a)
       for c in range(3-a-b) for d in range(min(c,2-a-b-c)+1)]
nums=[100000,-60764,-7417,5446,-37448,-2572,2127,-165,3749,1959,-350]
assert len(basis)==len(nums)
H={}
for (a,b,c,d),n in zip(basis, nums):
    H[2*a,2*b,2*c,2*d]=H[2*a,2*b,2*d,2*c]=n
P=times(H,1)
U=times(P,1)
A=combine(deriv(deriv(U,0),0),shift(shift(U)))
B=deriv(shift(U),0)
C2=sq(add(root(norm_sq(A)),scale(root(norm_sq(B)),2)))

def indices():
    for a in range(0,R+1,2):
        for b in range(1,R+1-a,2):
            for c in range(0,R+1-a-b,2):
                for d in range(0,R+1-a-b-c,2):
                    yield (a,b,c,d)

v={a:average(P,a) for a in indices()}
print('Moments computed', len(v),flush=True)
@lru_cache(None)
def hermite(n):
    return [(-1)**k*factorial(n)//(2**k*factorial(k)*factorial(n-2*k))
            for k in range(n//2+1)]

for j in range(4):
    updated={}
    for a in v:
        s=ZERO
        for k,z in enumerate(hermite(a[j])):
            b=a[:j]+(a[j]-2*k,)+a[j+1:]
            s=add(s,scale(v[b],z))
        updated[a]=s
    v=updated

u=v[0,1,0,0]
low=[ZERO for _ in rows]
@lru_cache(None)
def fact(n):
    return factorial(n)

tail=scale(norm_sq(P),2)
for a,x in v.items():
    i,j,k,l=a
    den=fact(i)*fact(j)*fact(k)*fact(l)
    tail=sub(tail,div(scale(sq(x),2),den))
    excess=sum(a)-1
    if excess==0:
        continue
    n=sum([i>0,j>1,k>0,l>0])
    d=add(scale(x,i+1),scale(v[j-1,i+1,k,l],j))
    excess_high=sum(max(0,b-2) for b in (i,j-1,k,l))
    sq_d=scale(sq(d),QDEN*(1+(n==1)))
    for row, (_, CNUM, QNUM) in enumerate(rows):
        weight=QDEN*excess+CNUM*excess_high-8*QNUM*n
        low[row]=add(low[row],div(sq_d,den*(i+1)*weight))
main=div(scale(C2,2*(R+2)),(R+1)**2*R)
other=div(scale(tail,2),R+1)
target=scale(sq(u),4)
for name,z in [('4u^2',target),('T',tail),('C2',C2)]:
    print(name,*(v/S for v in z),flush=True)
RATIO_FLOORS=[54062,70550,67583,66715,64849,63813,61537,60276]
assert 5138973*S<target[0]<=target[1]<5138974*S
assert 17207569*S<tail[0]<=tail[1]<17207570*S
assert 2074522278*S<C2[0]<=C2[1]<2074522279*S
print('c   q    low    regular_tail    single_tail   total    ratio',flush=True)
for row, (_, CNUM, QNUM) in enumerate(rows):
    ordinary=div(scale(tail,(R+3)*QDEN),(R+1)*QDEN+CNUM*(R-7)-32*QNUM)
    single=div(scale(sq(add(root(main),root(other))),(R+1)*QDEN),
               (R+1)*QDEN+CNUM*(R-1)-8*QNUM)
    full=add(add(low[row],ordinary),single)
    print(CNUM/QDEN,QNUM/QDEN,*(z[1]/S for z in [low[row],ordinary,single,full]),
          prod(target,reciprocal(full))[0]/S,flush=True)
    assert target[0]*1000000>RATIO_FLOORS[row]*full[1]
    assert target[0]*QDEN>QNUM*full[1]
# Certified monotone Riemann upper sum (earlier angular envelope).
from mpmath import iv
iv.dps=32
N=32768
ZNUM=5672
z=iv.mpf(ZNUM)/10000
for s, c, q in rows[1:]:
    t=iv.mpf(s)/100
    v=iv.exp(-2*t)
    b=iv.exp(-2*iv.mpf('0.074')*t)*(1-v)**2/(2*t-1+v)
    print('cutoff',s,'lower estimate',b)
    assert b>iv.mpf(c)/QDEN
def weight(i):
    if i<=N:
        return 12*N*N*i*i-8*N*i**3+i**4
    return 6*N**4-(2*N-i)**4
total=iv.mpf(0)
for i in range(2*N):
    value=iv.mpf(1)
    if i:
        selected=next(q for s, c, q in rows[1:] if ZNUM*(i+1)<=s*100*N)
        q=iv.mpf(selected-1)/QDEN
        t=z*i/N
        x=iv.exp(-t)
        w=(2*iv.exp(-q*t)-q*x*x)/(2-q)
        left=2/iv.pi*iv.atan2(x,iv.sqrt(1-x*x))
        shifted=2/iv.pi*w*iv.sqrt(w)*iv.atan2(x,iv.sqrt(w-x*x))
        value=left if left<shifted else shifted
    total+=value*(weight(i+1)-weight(i))
total/=6*N**4
print('At',z,'the upper sum is',total)
assert iv.mpf('0.49998524539')<total<iv.mpf('0.49998524540')
