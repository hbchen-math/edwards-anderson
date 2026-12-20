"""Independent low-energy enumerations, direct checks and reversibility checks.
Launch from the bundle with python3 verify.py. Uses a C++17 compiler."""
import math,os,subprocess as sp
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def build(program):
    sp.run(['g++','-std=c++17','-O3','-march=native',program+'.cpp','-o',program],check=True)
def call(program,*args):
    return sp.check_output(['./'+program,*map(str,args)],text=True).splitlines()
def compare(r,n):
    args=r,r,n,182973,0.8
    aa=call('normal',*args)
    bb=call('cycles',*args)
    assert len(aa)==len(bb)
    for i,(a,b) in enumerate(zip(aa,bb)):
        a=a.split();b=b.split()
        assert len(a)==len(b) and a[0]==b[0]
        if a[0]=='S':
            assert a[1:4]==b[1:4] and a[5:]==b[5:]
        else:
            assert a[0]=='E'
            assert all(math.isclose(float(u),float(v),abs_tol=1e-8) for u,v in zip(a[1:],b[1:])),(r,i,a[:6],b[:6])
    print('ok',r,n,len(aa),flush=True)
if __name__=='__main__':
    for p in ('cycles','normal','rays','oblique','response','sector'):build(p)
    for r in (3,4,6,8,10,12,14,15,16):
        compare(r,200 if r<=14 else 20)
    for p in ('rays','oblique'):
        for r in (3,4,6):
            assert len(call(p,r,r,100,732830,1.3))==100
    assert len(call('sector',4,100,1913,4))==100
    assert len(call('response',4,100,1851))==100
    print('Checks passed.')
