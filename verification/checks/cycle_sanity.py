"""Independent small-graph sign and coefficient checks by Gaussian quadrature.

For a single bond q=E tanh^2(sqrt(t)J), four times the negative pressure
curvature is 2q'. For an isolated square the pressure after subtracting
four bond terms and the spin entropy equals (1/2) E log(1-product z_e^2).
Independence gives -sum_k (E z^(2k))^4 / (2k). Central Gaussian moments
and ordinary differentiation in t are evaluated by Gauss-Hermite quadrature.
No graph asymptotic is inferred from the numerical example.
"""
import numpy as np
from numpy.polynomial.hermite import hermgauss

def values(D, nquad=96, terms=24):
    t = 1/D
    x, w = hermgauss(nquad)
    x = x * np.sqrt(2)
    w = w / np.sqrt(np.pi)
    z = np.tanh(np.sqrt(t)*x)
    z1 = (1-z*z)*x/(2*np.sqrt(t))
    z2 = -(z*x/np.sqrt(t)+1/(2*t))*z1
    dp = np.sum(w * 2*z*z1)
    square = 0
    square2 = 0
    for k in range(1,terms+1):
        a = 2*k
        q = np.sum(w*z**a)
        q1 = np.sum(w*a*z**(a-1)*z1)
        q2 = np.sum(w*a*z**(a-2)*((a-1)*z1*z1+z*z2))
        square -= q**4/a
        square2 -= (12*q*q*q1*q1 + 4*q**3*q2)/a
    return np.array([(2*dp-2)/t, square/t**4, square2/t**2])

if __name__ == '__main__':
    print('D,isolated_bond_linear_term,isolated_square_pressure_coeff,isolated_square_second_derivative_coeff,max_internal_difference')
    for D in (32,64,128,256,512,1024,2048,4096):
        a = values(D)
        b = values(D, 128, 32)
        print(f'{D},'+','.join(f'{v:.10f}' for v in b)+f',{np.max(abs(a-b)):.2e}')
    print('predicted_limit,-8,-0.5,-6,')
