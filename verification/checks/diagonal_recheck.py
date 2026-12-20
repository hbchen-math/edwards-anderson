"""Audit Q=10**6, R=129 using independent angular coefficient bounds.
Run from checks after independent_diag.py.
"""
from pathlib import Path
import sys,pickle
sys.dont_write_bytecode=True
sys.path.insert(0,'.')
import verify_diagonal_stars as V
from diagonal_check import vals,coeffs,Q,eta

def subtotal(data,cs,q):
    target,low,T,extra=data
    def D(m,h):
        return m*Q+sum(c*max(m-2*j*h,0) for j,c in enumerate(cs,1))
    def ceil_div(num,den):
        assert num>=0 and den>0
        return -((-num)//den)
    t=0
    for (m,H,o), d in low.items():
        h=(m-H)//2
        assert 1<=h<=4 and m-H==2*h and 0<=o<=min(2,h)
        t+=ceil_div(d[1]*Q,D(m,h)-(3+o)*q)
    t+=ceil_div(T[1]*132*Q,D(130,4)-5*q)
    t+=ceil_div(extra[1]*130*Q,D(130,1)-4*q)
    return (target[0]*10**14)//t

def verify(data0,data1,S):
    bounds=[(3400750000000,3400760000000),(9045060000000,9045070000000)]
    for (b,c),x in zip(bounds,[data0[0],data0[2]]):
        assert b*S<x[0]<=x[1]<c*S
    r0=subtotal(data0,[],66050)
    print('plain lower bound x 10^14',r0,flush=True)
    assert r0>66050*10**8
    margins=[]
    for k,a in enumerate(vals[1:],1):
        c=coeffs(k,a)
        assert c==V.iv_coefs(a,k,eta)
        r=subtotal(data1,c,a+1)
        margin=r-(a+1)*10**8
        assert margin>0
        margins.append((margin,k))
    print('minimum certified margin x 10^14, row', min(margins), flush=True)

if __name__=='__main__':
    prefix='' if len(sys.argv)==1 else ''
    prec=210 if not prefix else 200
    data=[pickle.load(open(prefix+'row129_%d.cache'%i,'rb')) for i in [0,1]]
    verify(*data,10**prec)
