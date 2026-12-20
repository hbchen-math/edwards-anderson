"""Small finite checks. The proofs do not depend on these examples."""
from math import cos, sin, log, pi, exp, sqrt
from collections import deque

def two_walls(n, b):
    walls = (n//3, 2*n//3)
    graph = { (x,y):[] for x in range(n) for y in range(n) }
    def add(u,v):
        graph[u].append(v)
        graph[v].append(u)
    removed=[]
    for x,y in graph:
        if y+1<n:
            add((x,y),(x,y+1))
        if x+1<n:
            if ((x+1 in walls and y%(2*b)!=0) or (x-1 in walls and y%(2*b)!=b)):
                removed.append(((x,y),(x+1,y)))
            else:
                add((x,y),(x+1,y))
    assert len(removed)<=4*n
    assert len({u for pair in removed for u in pair})==2*len(removed)
    for x in walls:
        # One simultaneous cut of the two rail edges in each successive interval.
        def gauge(u):
            j,r=u
            if j<x:
                return 1
            if j>x+1:
                return 0
            idx=min((n-1)//b,(r+b//2)//b)
            return int(idx%2==0)
        zero=0
        for u in graph:
            for v in graph[u]:
                if gauge(u)!=gauge(v):
                    assert u[0]==v[0] and u[0] in [x,x+1]
                    zero+=1
        assert zero==4*((n-1)//b)
    for u in graph:
        dist={u:0}
        queue=deque([u])
        while queue:
            v=queue.popleft()
            for w in graph[v]:
                if w not in dist:
                    dist[w]=dist[v]+1
                    queue.append(w)
        assert len(dist)==n*n
        assert all(m<=abs(u[0]-w[0])+abs(u[1]-w[1])+16*b for w,m in dist.items())
    print(f"side {n:2d}, opening spacing {b:2d}, deleted {len(removed):3d}, checked all pairs")

def comparison():
    # Bounds at the half level on the original tree, from Paper 3.
    k=64
    assert 1/(102400*k*k)>2**(-k)
    assert log(2)/sqrt(2)<.5
    for d in (100,200,1000,10000):
        a=exp(-log(2)/d)
        theta=pi/2*(1-a)
        assert 1<=d*sin(theta)<=2 and cos(theta)>=.5
        assert (a-1/(k*d))**(d-1)>=.25
        assert 1-sqrt(2)*d*d/(2*d-1)*(1-a)>.5
    print('Checked the numerical inequalities for the single-edge comparison.')

if __name__=='__main__':
    for n,b in [(18,1),(21,3),(24,6),(30,4),(32,7)]:
        two_walls(n,b)
    comparison()
