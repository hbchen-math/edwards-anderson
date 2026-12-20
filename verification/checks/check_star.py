"""Intervals for the rescaled half-overlap comparison."""
from mpmath import iv

iv.dps = 26
N = 16384
z = iv.mpf('0.5739')
u = iv.mpf(1)/12 - 1/(3*iv.pi*iv.sqrt(3))
delta = 2*u/(3+14*u)
total = iv.mpf(0)
def cdf(i):
    # denominator 6*N**4
    if i <= N:
        return 12*N*N*i*i-8*N*i**3+i**4
    return 6*N**4 - (2*N-i)**4

for i in range(2*N):
    if i == 0:
        val = iv.mpf(1)
    else:
        s = z*i/N
        t = iv.exp(-s)
        w = (2*iv.exp(-delta*s)-delta*t*t)/(2-delta)
        # minimum of the two analytic envelopes
        a = 2/iv.pi*iv.atan2(t,iv.sqrt(1-t*t))
        b = 2/iv.pi*w*iv.sqrt(w)*iv.atan2(t,iv.sqrt(w-t*t))
        # Either one is an upper bound
        val = a if a < b else b
    total += val*(cdf(i+1)-cdf(i))
total /= 6*N**4
print('u',u,'delta',delta,'integral <=',total)
assert total < iv.mpf('0.5')
