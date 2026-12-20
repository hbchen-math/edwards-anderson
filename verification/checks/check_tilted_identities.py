"""Numerical checks for Sections 2 through 4 of EA_finite_Parisi_upper.tex.

Two spins, one standard Gaussian bond and two independent field increments
at each site. The order of the quadrature can be increased to check precision.
No claim about the asymptotic pressure follows from this finite test.
"""
from itertools import product
from math import sqrt, pi
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import logsumexp

def grid(order, dimension):
    x, w = hermegauss(order)
    index = np.asarray(list(product(range(order), repeat=dimension)))
    return x[index], np.prod(w[index] / sqrt(2*pi), axis=1)

def outer(a,b):
    return a[..., :, None] * b[..., None,:]

def check(order=12):
    first, p1 = grid(order,3)
    second, p2 = grid(order,2)
    a = np.array([[.13,.09],[.08,.18]])
    h = .39
    B = .41
    t = .69
    weights = [1/3, 2/3]
    w = 1/3
    spins = np.array(list(product([-1.,1.],repeat=2)))
    links = spins[:,0]*spins[:,1]
    b = np.array([.73,-1.1])
    def calculate(s, tvalue, allmoments):
        data = []
        for start in range(0,len(first),96):
            x = first[start:start+96]
            fields = h + x[:,None,1:]*s[0]+second[None,:,:]*s[1]
            energy = fields @ spins.T + sqrt(B*tvalue) * x[:,0,None,None]*links
            X2 = logsumexp(energy,axis=2)
            logp2 = np.log(p2) + weights[1]*X2
            logm2 = logsumexp(logp2,axis=1)
            X1 = logm2/weights[1]
            if not allmoments:
                data.append(X1)
                continue
            prob2 = np.exp(logp2 - logm2[:,None])
            def cond(y):
                return np.einsum("ab,ab...->a...",prob2,y)
            gibbs = np.exp(energy-X2[...,None])
            m2 = gibbs @ spins
            m1 = cond(m2)
            P2 = gibbs @ outer(spins,spins).reshape(4,4)
            P2 = P2.reshape(*X2.shape,2,2)
            P1 = cond(P2)
            C2 = P2-outer(m2,m2)
            C1 = P1-outer(m1,m1)
            A1 = weights[1]*C1+w*cond(C2)
            chi2 = second[None,:,:]/s[1]*m2
            chi1 = x[:,1:]/s[0]*m1
            local = dict(X1=X1)
            for j, (m,P,C,A,chi) in enumerate([
                (m1,P1,C1,A1,chi1),(m2,P2,C2,C2,chi2)
            ]):
                D = chi - weights[j]*m**2 - np.diagonal(A,axis1=-2,axis2=-1)
                Z = (x[:,1:] if j==0 else second[None,:,:])/s[j]-weights[j]*m
                signal = outer(m,m)*A
                diag = np.eye(2)*(m**2/a[j])[...,None,:]
                values = dict(
                    p=m**2, link=P[...,0,1]**2, score=chi, D=D,
                    dx=outer(D,m**2)-2*signal,
                    fisher=outer(Z,Z)+weights[j]*A-np.diag(1/a[j]),
                    dd=outer(D,D)-A**2+weights[j]*signal-diag,
                    inv=C-(A/weights[1]-w*cond(C2)/weights[1] if j==0 else A),
                    score_sq=(chi@b)**2
                )
                if j==1:
                    values['conditional_D']=D
                    values['proj_score_sq']=np.broadcast_to(
                        (cond(chi)@b)[:,None]**2,X2.shape)
                else:
                    values['proj_score_sq']=(chi@b)**2
                    values['telescope']=D-w*m**2-chi+cond(chi2)
                for key,value in values.items():
                    local[f'{j}:{key}']=value if j==0 else cond(value)
            data.append(local)
        X1 = np.concatenate([k["X1"] for k in data] if allmoments else data)
        logp1 = np.log(p1) + weights[0]*X1
        logm1 = logsumexp(logp1)
        if not allmoments:
            return logm1/weights[0]
        prob1 = np.exp(logp1-logm1)
        def mean(key):
            return np.einsum("a,a...->...",prob1,np.concatenate([k[key] for k in data]))
        vals = {k: mean(k) for k in data[0]}
        vals['X0']=logm1/weights[0]
        vals['conditional_fisher_norm']=np.max(np.abs(np.concatenate([k['1:fisher'] for k in data])))
        vals['conditional_D_norm']=np.max(np.abs(np.concatenate([k['1:conditional_D'] for k in data])))
        return vals

    s = np.sqrt(a)
    vals = calculate(s,t,True)
    hstep = 2e-4
    def f(s,t):
        return calculate(s,t,False)
    errors={}
    for j in (0,1):
        for test in ['dx','dd','D','inv','fisher']:
            errors[f'{j+1}:{test}']=np.max(np.abs(vals[f'{j}:{test}']))
        score = 1 - sum(w*vals[f'{k}:p'] for k in range(j,2))
        errors[f'{j+1}:score']=np.max(np.abs(vals[f'{j}:score']-score))
        ds=np.zeros_like(s)
        ds[j]=b/(2*s[j])
        plus=f(s+hstep*ds,t)
        minus=f(s-hstep*ds,t)
        errors[f'{j+1}:field']=abs((plus-minus)/(2*hstep)-score@b/2)
        hess=(plus+minus-2*vals['X0'])/hstep**2
        lower=(weights[0]*(vals[f'{j}:proj_score_sq']-(vals[f'{j}:score']@b)**2)
               +weights[1]*(vals[f'{j}:score_sq']-vals[f'{j}:proj_score_sq']))/4
        errors[f'{j+1}:Hessian violation']=max(0,lower-hess)
    errors['conditional Fisher']=vals['conditional_fisher_norm']
    errors['conditional D']=vals['conditional_D_norm']
    errors['telescope']=np.max(np.abs(vals['0:telescope']))
    d=(f(s,t+hstep)-f(s,t-hstep))/(2*hstep)
    errors['time']=abs(d-(B/2)*(1-w*(vals['0:link']+vals['1:link'])))
    return errors

if __name__=="__main__":
    for order in [8,12,16]:
        errors=check(order)
        worst=max(errors, key=errors.get)
        print("nodes per Gaussian",order,"largest absolute error",f"{errors[worst]:.4g}",worst,flush=True)
        if order==16:
            for key,value in errors.items():
                print(f"{key:26} {value:.6g}")
