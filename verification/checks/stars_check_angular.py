"""Independent fixed-point check of all angular bounds of EA_overlapping_stars.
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

rows=[(20,15,705),(35,11,675),(50,10,667),(65,8,648),
      (80,7,638),(100,5,615),(120,4,602)]
for m,c,_ in rows:
    z=exp_neg(ratio(m,50))
    delta=minus(one,z)
    num=mult(exp_neg(ratio(148*m,100000)),mult(delta,delta))
    b=divide(num,minus(ratio(m,50),delta))
    assert b[0]*10>c*S
    print('endpoint',m,'lower bound times',S,b[0])

N=2**15
# CDF scaled by 6 N**4.
def cdf(i):
    if i<N:
        return i*i*(i*i-8*i*N+12*N*N)
    return 6*N**4-(2*N-i)**4

total=(0,0)
for i in range(2*N):
    q=next(q for m,_,q in rows if 5672*(i+1)<=100*m*N)
    a=q-1
    x=exp_neg(ratio(5672*i,10000*N))
    x_a=exp_neg(ratio(a*5672*i,10**8*N))
    w=divide(minus(scale(20000,x_a),scale(a,mult(x,x))),scale(20000-a,one))
    if i:
        raw=term(x,one)
        shifted=term(x,w)
        assert raw[1]<shifted[0] or shifted[1]<raw[0]
        f=min(raw[0],shifted[0]),min(raw[1],shifted[1])
    else:
        f=one
    total=plus(total,scale(cdf(i+1)-cdf(i),f))
result=divide(total,scale(6*N**4,one))
print('sum interval times',S,result)
assert 49998524539*S<result[0]*10**11<=result[1]*10**11<49998524540*S
