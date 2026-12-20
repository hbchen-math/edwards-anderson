"""Enumerate excitation patterns on one selected chain, with four-edge stars.
The total charge is doubled to keep all coefficients integral.
"""
for n in range(1,6):
    stars=[(i,i+1,n+1+2*i,n+2+2*i) for i in range(n)]
    masks=[sum(1<<j for j in s) for s in stars]
    for mask in range(1<<(3*n+1)):
        b=[2 if (mask>>e)&1 else 0 for e in range(3*n+1)]
        q=-2*n
        for v,s in enumerate(stars):
            if any(mask&masks[u]&~masks[v] for u in (v-1,v+1) if 0<=u<n):
                continue
            exc=[e for e in s if (mask>>e)&1]
            if not exc:
                q+=2
                continue
            o=sum(e<=n for e in exc)
            w=1 if o==1 and len(exc)==1 else 2
            q+=w*(3+o)
            for e in exc: b[e]-=w
        assert min(b)>=0
        assert 10*sum(b)+q>=0
    print(n,1<<(3*n+1),'cases checked')
