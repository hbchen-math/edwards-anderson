"""Rigorous interval calculation for the projected gradient test in EA_projected_star.tex.

Requires mpmath. Coordinates of alpha are (dominant, second, third, fourth).
The integer R is the last vector degree retained in the energy denominator.
"""
from functools import lru_cache
from math import factorial as fact, comb
from mpmath import iv

R=49
iv.dps=85
zero=iv.mpf(0)
one=iv.mpf(1)
pi=iv.pi

@lru_cache(None)
def orthant(alpha):
    """Integral on the positive orthant of y^alpha exp(-(|y|^2+(sum y)^2)/2)."""
    if not alpha:
        return one
    if not any(alpha):
        assert len(alpha)==2
        return pi/(3*iv.sqrt(3))
    j=next(i for i,k in enumerate(alpha) if k)
    a=list(alpha)
    a[j]-=1
    b=[]
    for i,k in enumerate(a):
        if k:
            smaller=a.copy()
            smaller[i]-=1
            b.append(k*orthant(tuple(sorted(smaller))))
        else:
            b.append(orthant(tuple(sorted(a[:i]+a[i+1:]))))
    return b[j]-sum(b)/(len(a)+1)

@lru_cache(None)
def boundary(p,alpha):
    """Orthant integral weighted by (sum y)^p and y^alpha."""
    if p==0:
        return orthant(alpha)
    return sum(boundary(p-1,tuple(sorted(alpha[:i]+(alpha[i]+1,)+alpha[i+1:]))) for i in range(3))

@lru_cache(None)
def moment(alpha):
    """Four independent half normals, weighted by the first dominating the other three."""
    assert all(k%2==0 for k in alpha)
    if not any(alpha):
        return one/12
    j=next(i for i,k in enumerate(alpha) if k)
    a=list(alpha)
    a[j]-=2
    base=(alpha[j]-1)*moment(tuple(a))
    if j:
        t=list(alpha[1:])
        t[j-1]-=1
        return base-4*orthant(tuple(sorted(t)))/(pi*pi)
    return base+4*boundary(alpha[0]-1,tuple(sorted(alpha[1:])))/(pi*pi)

@lru_cache(None)
def coeff(n,j):
    """Coefficient of x^(n-2j) in normalized probabilists' Hermite polynomial."""
    return (-1)**j*iv.sqrt(fact(n))/(2**j*fact(j)*fact(n-2*j))

def indices():
    for i in range(0,R,2):
        for j in range(1,R-i+1,2):
            for k in range(0,R-i-j+1,2):
                for l in range(0,R-i-j-k+1,2):
                    yield (i,j,k,l)

# Start with the product of the ordinary monomial and X_2.
table={a:moment((a[0],a[1]+1,a[2],a[3])) for a in indices()}
u=table[(0,1,0,0)]
assert abs(u-(one/12-1/(3*pi*iv.sqrt(3))))<iv.mpf('1e-70')
# Convert one coordinate at a time; all lower powers have the same parity.
for i in range(4):
    updated={}
    for a in table:
        updated[a]=sum(coeff(a[i],j)*table[a[:i]+(a[i]-2*j,)+a[i+1:]]
                       for j in range(a[i]//2+1))
    table=updated

remainder=2*u
denominator=zero
for j in range(1,R+1,2):
    d={}
    for a,x in table.items():
        if sum(a)!=j:
            continue
        remainder-=2*x*x
        key=(a[0]+1,)+a[1:]
        # Same key twice means two contributions to the same gradient.
        for b in [key,(key[1],key[0])+key[2:]]:
            d[b]=d.get(b,zero)+iv.sqrt(key[0])*x
    if j>=3:
        denominator+=sum(v*v for v in d.values())/(j-1)
    assert remainder>0
    full=denominator+remainder*(j+3)/(j+1)
    gap=2*u*u/(full+2*u*u)
    if j==3:
        assert abs(gap-iv.mpf('0.01588832827290537772572924191'))<iv.mpf('1e-28')
    if j in (3,9,19,29,39,R):
        print('degree',j,'certified excess',gap,flush=True)
assert gap>iv.mpf('0.031')

# A fixed rational q strictly below the proven excess is enough.
iv.dps=30
N=16384
z=iv.mpf('0.5715')
q=iv.mpf('0.031')
def weight(i):
    if i<=N:
        return 12*N*N*i*i-8*N*i**3+i**4
    return 6*N**4-(2*N-i)**4
total=iv.mpf(0)
for i in range(2*N):
    value=iv.mpf(1)
    if i:
        t=z*i/N
        x=iv.exp(-t)
        w=(2*iv.exp(-q*t)-q*x*x)/(2-q)
        left=2/iv.pi*iv.atan2(x,iv.sqrt(1-x*x))
        shifted=2/iv.pi*w*iv.sqrt(w)*iv.atan2(x,iv.sqrt(w-x*x))
        value=left if left<shifted else shifted
    total+=value*(weight(i+1)-weight(i))
total/=6*N**4
print('upper sum at',z,'is at most',total)
assert total<iv.mpf('0.5')
