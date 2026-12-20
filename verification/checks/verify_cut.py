"""Enclose the comparison root with outward-rounded interval operations."""
from mpmath import iv
iv.dps = 28
N = 20000
for end, expected in [('0.575456', 1), ('0.575457', -1)]:
    z = iv.mpf(end)
    v = iv.mpf(0)
    coeff = 2 / iv.pi
    for m in range(N):
        j = 2*m + 1
        u = j*z
        B = 2*(u+iv.exp(-u)-1)/(u*u)
        v += (coeff/j)*B*B
        coeff *= iv.mpf(j)/(j+1)
    v += iv.mpf([0, 4])/(((2*N+1)*z)**2)
    print(end, v)
    assert (v-iv.mpf('0.5'))*expected > 0
