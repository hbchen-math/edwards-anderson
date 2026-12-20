"""Reproducible numerical diagnostics for EA_coupled_trial.tex.

Only the Gaussian first-level derivative check uses numerical quadrature.
The other tests use finite support or arbitrary positive ordered vectors.
No numerical test here substitutes for an asymptotic proof.
"""

from itertools import product

import numpy as np
from scipy.special import logsumexp, softmax, roots_hermitenorm

rng = np.random.default_rng(824409)
signs = np.array(list(product((-1., 1.), repeat=2)))
s = np.repeat(signs, 4, axis=0)
t = np.tile(signs, (4, 1))
adj = np.array([[0.,1.],[1.,0.]])


def penalty(x, r, M):
    return np.sum((x-r) * ((x-r) @ M), axis=-1)


def derivative_test(rho, r, nodes=16):
    """Check Lemma 3.2 on the two-vertex graph at K=1, w=1/2."""
    B, h, w, time = .52, .4, .5, .41
    kap = B * abs(rho*r)
    M = np.eye(2)+.3*adj
    A = penalty(s*t, r, M)
    gauss, weight = roots_hermitenorm(nodes)
    weight = weight / weight.sum()
    indices = np.indices((nodes,)*4).reshape(4,-1)
    Z = gauss[indices]
    mass = weight[indices].prod(axis=0)
    js, jt = Z[0], rho*Z[0]+np.sqrt(1-rho**2)*Z[1]
    bonds = np.sqrt(B)*(np.outer(js,s.prod(axis=1))+np.outer(jt,t.prod(axis=1)))
    extra = np.sqrt(kap)*(Z[2:].T @ (s+np.sign(rho*r)*t).T)

    def enriched(a, detail=False):
        H = (np.sqrt(a)*bonds+np.sqrt(1-a)*extra +
             h*(s+t).sum(axis=1) + (.24-a*B*abs(rho))*A)
        logZ = logsumexp(H, axis=1)
        logQ = np.log(mass) + w*logZ
        if detail:
            return softmax(logQ),np.exp(H-logZ[:,None])
        return B*a/4+(1-a)*kap/2-logsumexp(logQ)/(4*w)

    eps = .00002
    num = (enriched(time+eps)-enriched(time-eps))/(2*eps)
    q, p = enriched(time,True)
    joint = (p.T*q) @ p
    diag = joint.sum(axis=1)
    score = sum(np.sum(joint * np.outer(z.prod(axis=1),z.prod(axis=1)))
                for z in (s,t))/2
    slope = sum(np.sum(joint*(z @ z.T)) for z in (s,t))/4
    direct = s*t
    mixed = s[:,None,:]*t[None,:,:]

    def D(x):
        return B*rho*(x.prod(axis=-1)-r*x.sum(axis=-1))

    delta = np.dot(diag,D(direct))-w*np.sum(joint*D(mixed))
    ana = B*w*score/4-kap*w*slope/2-(delta-B*abs(rho)*(diag@A))/4
    floor = B*w*score/4-kap*w*slope/2-B*abs(rho)*w/4
    assert ana >= floor-1e-10
    return abs(num-ana)


def entropy_test():
    """Enumerate three levels of independent binary variables after level one."""
    layer_s = rng.normal(size=(8,4))
    layer_t = rng.normal(size=(8,4))
    v = rng.normal(size=(2,2))
    r = rng.uniform(-1,1)
    A = penalty(s*t,r,v@v.T).reshape(4,4)
    H = layer_s[:,None,:,None]+layer_t[None,:,None,:]+rng.uniform(.02,.4)*A
    H = H.reshape(2,2,2,2,2,2,4,4).transpose(0,3,1,4,2,5,6,7).reshape((4,)*5)
    logZ = logsumexp(H,axis=(-1,-2))
    cond = np.exp(H-logZ[...,None,None])
    for level in (4,3,2):
        nu = level/5
        P = softmax(nu*logZ,axis=-1)
        cond = np.sum(cond*P[...,None,None],axis=-3)
        logZ = (logsumexp(nu*logZ,axis=-1)-np.log(4))/nu
    independent = np.outer(cond.sum(axis=1),cond.sum(axis=0))
    return np.sum((cond-independent)*A)

def clipping_test(K):
    """Verify the monotone unconstrained optimizer, block averaging, and clipping."""
    b = np.sort(rng.uniform(.08,1,K))
    y = np.sort(rng.uniform(0,1,K))**rng.uniform(.2,8)
    theta = rng.uniform(0,.02)
    blocks = []
    for j in range(K):
        blocks.append([b[j]**2,theta+y[j],1])
        while (len(blocks)>=2 and
               blocks[-2][0]*blocks[-1][1] > blocks[-1][0]*blocks[-2][1]):
            last = blocks.pop()
            blocks[-1] = [x+z for x,z in zip(blocks[-1],last)]
    u = np.concatenate([np.full(L,np.sqrt(p/q)) for p,q,L in blocks])
    x = b**2/u**2-theta
    clipped = np.minimum(2,u)
    xtilde = b**2/clipped**2-theta
    assert np.all(np.diff(u)>=-1e-11)
    assert np.all(np.diff(x)>=-1e-11)
    assert np.all(np.diff(xtilde)>=-1e-11)
    assert np.cumsum((y-x)[::-1]).min()>=-1e-10
    assert abs(clipped @ (y-x))<1e-10
    direct = (clipped @ (theta+y) + np.sum(b**2/clipped))/2
    reduced = b @ np.sqrt(theta+xtilde)+clipped @ (x-xtilde)/2
    assert abs(direct-reduced)<1e-10
    return len(blocks)<K, u.max()>2


if __name__ == '__main__':
    print('First-level derivative check, absolute error')
    for rho,r in product((-.31,.24),(-.52,.7)):
        error = derivative_test(rho,r)
        print(f'  rho={rho:5.2f}, r={r:5.2f}, error={error:.3g}')
        assert error<2e-6
    gaps = np.array([entropy_test() for _ in range(500)])
    print('Entropy comparison in 500 enumerations, minimum gap',gaps.min())
    assert gaps.min()>-1e-10
    events = np.array([clipping_test(int(rng.integers(2,51))) for _ in range(5000)])
    print('5000 monotonicity checks, pooled blocks and clipped cases',events.sum(axis=0))
