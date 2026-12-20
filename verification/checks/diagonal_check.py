"""Independent fixed-point check of all angular bounds of EA_diagonal_stars.
Use Python 3, no external libraries. Interval endpoints are integers times 10**-36.
"""
from math import factorial, isqrt

S = 10**36
one = (S, S)

def ratio(a, b):
    return (a*S//b, -((-a*S)//b))

def plus(x,y):
    return x[0]+y[0], x[1]+y[1]

def minus(x,y):
    return x[0]-y[1], x[1]-y[0]

def scale(n,x):
    return n*x[0],n*x[1]

def mult(x,y):
    assert min(x[0],y[0])>=0
    return x[0]*y[0]//S, -((-x[1]*y[1])//S)

def divide(x,y):
    assert x[0]>=0 and y[0]>0
    return x[0]*S//y[1], -((-x[1]*S)//y[0])

def sqrt(x):
    return isqrt(x[0]*S), isqrt(x[1]*S)+1

# Horner evaluation of sum_{j=0}^54 (-x)^j/j!, followed by Taylor error
assert 3**55*S < factorial(55)
def exp_neg(x):
    a,b=x
    assert 0<=a<=b<=3*S
    lo,hi=one
    for k in range(54,0,-1):
        assert lo>=0
        lo,hi=S+(-hi*b)//(k*S),S-(lo*a)//(k*S)
    return lo-1,hi+1

# For u <= 1/5 the omitted arctan terms total less than 1/S.
assert 5**63>S
def atan(u):
    assert 0<=u[0]<=u[1]<=S//5
    z=mult(u,u)
    v=ratio(1,61)
    for k in range(59,0,-2):
        v=minus(ratio(1,k),mult(z,v))
    a,b=mult(u,v)
    return a-1,b+1

pi=minus(scale(16,atan(ratio(1,5))),scale(4,atan(ratio(1,239))))

# sin(theta) = x / sqrt(w), theta in [0, pi/2].
# Three successive half angles keep tan(theta/8) below 1/5.
def term(x,w):
    y=sqrt(w)
    u=divide(x,plus(y,sqrt(minus(w,mult(x,x)))))
    for _ in range(2):
        u=divide(u,plus(one,sqrt(plus(one,mult(u,u)))))
    return divide(scale(16,mult(mult(w,y),atan(u))),pi)


from pathlib import Path
from ast import literal_eval

vals=literal_eval(next(x.split('=')[1] for x in Path(__file__).with_name('verify_diagonal_stars.py').read_text().splitlines() if x.startswith('VALUES=')))
Q=10**6
eta=vals[0]
assert eta==66000

def coeffs(K,a):
    assert eta<a<Q//5
    z=exp_neg(ratio(2*K,100))
    y=exp_neg(ratio(K*a,100*Q))
    w=divide(minus(scale(2*Q,y),scale(a,z)),scale(2*Q-a,one))
    D=minus(w,z)
    I=minus(one,w)
    B=divide(scale(a*Q,mult(D,D)),scale(2*Q-eta,mult(w,I)))
    decay=divide(z,w)
    result=[]
    for _ in range(64):
        assert B[0]>=0
        assert max(0,B[0]//S-1)==max(0,B[1]//S-1)
        result.append(max(0,B[0]//S-1))
        B=mult(B,decay)
    return result

def cdf(i):
    if i<=N:
        return i*i*(i*i-8*i*N+12*N*N)
    return 6*N**4-(2*N-i)**4

N=32768
Z=5635

def angular():
    total=(0,0)
    for i in range(2*N):
        if i:
            t=Z*i
            b=10000*N
            K=next(k for k in range(1,len(vals)) if b*k>=100*(t+Z))
            q=vals[K]
            x=exp_neg(ratio(t,b))
            y=exp_neg(ratio(q*t,Q*b))
            w=divide(minus(scale(2*Q,y),scale(q,mult(x,x))),scale(2*Q-q,one))
            f=term(x,w)
        else: f=one
        total=plus(total,scale(cdf(i+1)-cdf(i),f))
    result=divide(total,scale(6*N**4,one))
    print('sum interval times',S,result)
    assert result[1]*100000<49999*S

if __name__=='__main__': angular()
