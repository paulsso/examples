import math, sys
import numpy as np
from scipy import integrate, linalg, optimize
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd

def tri_logdet_ratio(d1, d0, off):
    a1, b1 = 1.0, d1[0]; a0, b0 = 1.0, d0[0]
    for k in range(1, len(d1)):
        a1, b1 = b1, d1[k]*b1 - off**2*a1
        a0, b0 = b0, d0[k]*b0 - off**2*a0
        s = abs(b0); a1/=s; b1/=s; a0/=s; b0/=s
    return b1/b0
om = 6.0
for mu2 in (1.0, 0.1, 1e-3):
    for n in (4000, 16000):
        x, h = qfd.grid(n, 40/om)
        U = om**2*(1 - 1.5/np.cosh(om*x/2)**2) + mu2*om**2
        r = tri_logdet_ratio(2/h**2 + U, 2/h**2 + om**2*(1+mu2)*np.ones(n), -1/h**2)
        k = 2*math.sqrt(1+mu2)
        print(mu2, n, r, (k-1)*(k-2)/((k+1)*(k+2)), r/(mu2*om**2)*12*om**2)

# pendulum theta band
def pend(I, V0, theta, N=60):
    n = np.arange(-N, N+1)
    d = (n - theta/(2*np.pi))**2/(2*I) + V0
    e = linalg.eigh_tridiagonal(d, -V0/2*np.ones(2*N), eigvals_only=True, select='i', select_range=(0,0))
    return e[0]
for V0 in (1.0, 2.0, 4.0, 8.0):
    I = 1.0
    S0 = 8*math.sqrt(I*V0); w = math.sqrt(V0/I)
    e0, e2, epi = pend(I,V0,0), pend(I,V0,np.pi/2), pend(I,V0,np.pi)
    W = epi - e0
    inst = 4*w*math.sqrt(2*S0/math.pi)*math.exp(-S0)
    print(V0, S0, W, inst, W/inst, (W/inst-1)*S0, (e2-e0)/W)

# spectral flow sums
def qR(phi, eps, nmax=200000):
    n = np.arange(-nmax, nmax+1)
    E = n + phi
    return -0.5*np.sum(np.sign(E)*np.exp(-eps*np.abs(E)))
for phi in (0.1, 0.25, 0.5, 0.75, 0.9):
    print('flow', phi, qR(phi, 1e-3), qR(phi,1e-4), phi-0.5)
# label regulator
def qRlab(phi, eps, nmax=200000):
    n = np.arange(-nmax, nmax+1)
    return -0.5*np.sum(np.sign(n+phi)*np.exp(-eps*np.abs(n)))
for phi in (0.25, 0.75, 1.25, 1.75):
    print('lab', phi, qRlab(phi, 1e-4))
