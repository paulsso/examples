import math, sys
import numpy as np
from scipy import integrate, linalg, optimize
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd

# 4D shift integral
def shift4(K, a, m=1.0):
    def inner(k0):
        R2 = K**2 - (k0 - a)**2
        if R2 <= 0: return 0.0
        R = math.sqrt(R2); c = k0**2 + m**2; sc = math.sqrt(c)
        return k0 * 2*math.pi*(math.atan(R/sc)/sc - R/(R2 + c))
    return integrate.quad(inner, a-K, a+K, limit=400, epsabs=0, epsrel=1e-12, points=[0.0])[0]
for K in (10, 100, 1000):
    print('4D', K, shift4(K, 0.3), math.pi**2*0.3/2)
g = lambda x: x/np.sqrt(x*x+1)
for L in (10,100,1000):
    v = integrate.quad(lambda x: g(x+0.3)-g(x), -L, L, limit=400)[0]
    print('1D', L, v)

# Poschl-Teller
for S0 in (4.0, 8.0):
    lam, om = qfd.double_well_parameters(S0)
    x, h = qfd.grid(4000, 40/om)
    U = om**2*(1 - 1.5/np.cosh(om*x/2)**2)
    H = 2*qfd.fd_hamiltonian(U/2, h)
    w = linalg.eigh_tridiagonal(np.diag(H), np.diag(H,1), eigvals_only=True, select='i', select_range=(0,3))
    print('PT', S0, w/om**2)

# discrete Gelfand-Yaglom det ratio
def detratio(om, T, n):
    x, h = qfd.grid(n, 2*T)
    U = om**2*(1 - 1.5/np.cosh(om*x/2)**2)
    d1 = 2/h**2 + U; d0 = 2/h**2 + om**2*np.ones(n); off = -1/h**2
    # log det via recursion, ratio
    p_prev, p = 1.0, d1[0]/d0[0]
    # ratio recursion: D_k = d_k D_{k-1} - off^2 D_{k-2}; track r_k = D_k/D0_k
    D1 = [1.0, d1[0]]; D0=[1.0, d0[0]]
    # use scaled
    a1, b1 = 1.0, d1[0]; a0, b0 = 1.0, d0[0]
    for k in range(1, n):
        a1, b1 = b1, d1[k]*b1 - off**2*a1
        a0, b0 = b0, d0[k]*b0 - off**2*a0
        s = abs(b0); a1/=s; b1/=s; a0/=s; b0/=s
    ratio = b1/b0
    lam0 = linalg.eigh_tridiagonal(d1, off*np.ones(n-1), eigvals_only=True, select='i', select_range=(0,0))[0]
    return ratio/lam0, lam0
for om in (1.0, 6.0):
  for T in (8/om, 12/om):
    for n in (2000, 8000):
        r, l0 = detratio(om, T, n)
        print('GY', om, T, n, r*12*om**2, l0)
