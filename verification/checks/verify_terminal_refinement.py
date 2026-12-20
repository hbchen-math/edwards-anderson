"""Check the four-star gradient projection and decreasing upper sum using intervals."""
from mpmath import iv

iv.dps = 29
pi, rt3 = iv.pi, iv.sqrt(3)
u = iv.mpf(1)/12 - 1/(3*pi*rt3)
I100 = pi/(12*rt3)
J20 = 2*pi/(9*rt3) - iv.mpf(1)/6
I210 = (J20-I100)/2
I300 = I100-I210
m2 = 3 - 4*I300/(pi*pi*u)
m3 = 1 - 4*I210/(pi*pi*u)
m1 = 6 - m2 - 2*m3
raw = (m2-3)**2/3 + (m1-1)**2 + 2*(m3-1)**2
projected = (3*m1+m2-6)**2/12 + (m3-1)**2
correction = -3 + 2*projected - 3*raw/2
delta = 2*u/(3+(correction+2)*u)
print("moments",m1,m2,m3)
print("degree-three raw and projected",raw,projected)
print("denominator correction and excess",correction,delta)
assert delta > iv.mpf("0.0158883")

N = 65536
z = iv.mpf("0.5734")
def weight(i):
    if i <= N:
        return 12*N*N*i*i - 8*N*i**3 + i**4
    return 6*N**4 - (2*N-i)**4

total = iv.mpf(0)
for i in range(2*N):
    if i == 0:
        value = iv.mpf(1)
    else:
        t = z*i/N
        x = iv.exp(-t)
        w = (2*iv.exp(-delta*t)-delta*x*x)/(2-delta)
        left = 2/pi*iv.atan2(x, iv.sqrt(1-x*x))
        shifted = 2/pi*w*iv.sqrt(w)*iv.atan2(x, iv.sqrt(w-x*x))
        value = left if left < shifted else shifted
    total += value * (weight(i+1)-weight(i))
total /= 6*N**4
print("decreasing left sum at",z,"is at most",total)
assert total < iv.mpf("0.5")
