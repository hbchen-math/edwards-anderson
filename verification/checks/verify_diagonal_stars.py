"""Diagonal-star lower cutoff and square response. Python 3.10+.

All star enclosures use integer arithmetic with a common denominator 10**200.
The last stage uses mpmath.iv for angular coefficients and the upper sum.
The moment recurrence follows EA_projected_star.tex.
"""
from collections import defaultdict
from functools import lru_cache
from math import factorial, isqrt

S = 10**200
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
    for j in range(4):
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


def ratio(data,cs,q):
    target,low,tail,second=data
    subtotal=ZERO
    for (m,h,jo),d2 in low.items():
        j=(m-h)//2
        # sum (mu_i-2k)_+ >= (m-2kj)_+
        extra=sum(c*(m-2*(i+1)*j) for i,c in enumerate(cs[:(m//2-1)//j]))
        subtotal=add(subtotal,div(scale(d2,QDEN),m*QDEN+extra-(3+jo)*q))
    reg=sum(c*max(0,R+1-8*(i+1)) for i,c in enumerate(cs))
    ext=sum(c*max(0,R+1-2*(i+1)) for i,c in enumerate(cs))
    ordinary=div(scale(tail,(R+3)*QDEN),(R+1)*QDEN+reg-5*q)
    single=div(scale(second,(R+1)*QDEN),(R+1)*QDEN+ext-4*q)
    total=add(add(subtotal,ordinary),single)
    return prod(target,reciprocal(total))

from mpmath import iv
iv.dps=32
def iv_coefs(Q,K,I):
    s=iv.mpf(K)/100
    a=iv.mpf(Q)/QDEN
    z=iv.exp(-2*s)
    w=(2*iv.exp(-a*s)-a*z)/(2-a)
    # first coefficient, times QDEN
    C=Q*(w-z)**2/(2*w*(1-w)*(1-iv.mpf(I)/(2*QDEN)))
    cs=[]
    for _ in range(R//2):
        c=max(0,int(float(C.a))-1)
        assert C>=c
        cs.append(c)
        C*=z/w
    return cs

def cdf_num(i,N):
    if i<=N:
        return 12*N*N*i*i-8*N*i**3+i**4
    return 6*N**4-(2*N-i)**4

def upper(values,Z,N):
    z=iv.mpf(Z)/10000
    total=iv.mpf(0)
    for i in range(2*N):
        value=iv.mpf(1)
        if i:
            q=iv.mpf(int(values[(Z*(i+1)+100*N-1)//(100*N)]))/QDEN
            t=z*i/N
            x=iv.exp(-t)
            w=(2*iv.exp(-q*t)-q*x*x)/(2-q)
            value=2/iv.pi*w*iv.sqrt(w)*iv.atan2(x,iv.sqrt(w-x*x))
        total+=value*(cdf_num(i+1,N)-cdf_num(i,N))
    return total/(6*N**4)

# Index zero specifies the plain lower cutoff. Later entries give a*QDEN
# for the interval ending at K/100. A strictly larger q is checked.
VALUES=[66000, 122765, 122042, 121316, 120589, 119862, 119137, 118416, 117699, 116989, 116285, 115590, 114902, 114223, 113554, 112894, 112244, 111604, 110974, 110355, 109745, 109146, 108556, 107977, 107408, 106848, 106299, 105758, 105228, 104706, 104194, 103691, 103197, 102711, 102234, 101765, 101304, 100852, 100407, 99971, 99541, 99120, 98705, 98298, 97897, 97504, 97117, 96737, 96363, 95996, 95635, 95280, 94931, 94587, 94250, 93918, 93591, 93270, 92954, 92643, 92338, 92037, 91741, 91450, 91164, 90882, 90604, 90331, 90063, 89798, 89538, 89282, 89029, 88781, 88536, 88296, 88058, 87825, 87595, 87368, 87145, 86926, 86709, 86496, 86286, 86079, 85875, 85674, 85476, 85281, 85088, 84899, 84712, 84528, 84346, 84167, 83991, 83817, 83646, 83477, 83310, 83145, 82983, 82823, 82666, 82510, 82357, 82205, 82056, 81908, 81763, 81620, 81478, 81339, 81201, 81065]

def check(data0,data1):
    print("Plain ratio",ratio(data0,[],66050)[0]/S)
    assert ratio(data0,[],66050)[0]*QDEN>66050*S
    for K,a in enumerate(VALUES):
        if K==0:continue
        assert VALUES[0]<a<200000
        cs=iv_coefs(a,K,VALUES[0])
        rat=ratio(data1,cs,a+1)
        assert rat[0]*QDEN>(a+1)*S
        if K%10==0 or K==1:
            print('s_max, a, lower ratio',K/100,a/QDEN,rat[0]/S,flush=True)
    Z=5635
    bound=upper(VALUES,Z,32768)
    print('At',Z/10000,'the upper sum is',bound,flush=True)
    assert bound<iv.mpf('0.49999')

if __name__=='__main__':
    check(enclosures(poly(0)),enclosures(poly(1)))
