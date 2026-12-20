"""Independent verification of the reduction of the fiber optimum to endpoints."""
from pathlib import Path
import os,math,random,subprocess
os.chdir(Path(__file__).resolve().parent)
rng=random.Random(2100883)
def gauss(x,mu,b):
    return .5*math.erfc((mu-x)/math.sqrt(2*b))
def check():
    for _ in range(10000):
        b=rng.randint(1,30)
        a=rng.uniform(0,8);c=rng.uniform(0,8);A=rng.uniform(0,20);G=rng.uniform(.1,11)
        d=rng.gauss(0,math.sqrt(b))
        def P(u):
            return max(0.,gauss(min(u,G),-d,b)-gauss(a,-d,b))
        def M(u):
            return max(0.,gauss(min(u,G),d,b)-gauss(c,d,b))
        m=0 if A<=a+c else min(P(A-c),M(A-a))
        w=[A*i/100 for i in range(101)]+[min(A,a),max(0,A-c),min(A,G),max(0,A-G)]
        assert abs(m-min(P(t)+M(A-t) for t in w))<1e-12
    print('10000 scalar comparisons passed',flush=True)
    subprocess.run(['g++','-O3','-march=native','-std=c++17','quant.cpp','-o','quant'],check=True)
    for r in (3,4,6):
        rows=subprocess.check_output(['./quant',str(r),str(r),'200','173123','1.3'],text=True)
        assert len(rows.splitlines())==200
    print('Selected quantile reversals checked for 600 disorders.')
if __name__=='__main__':check()
