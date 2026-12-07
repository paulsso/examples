import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
# Yukawa bound state g=-1 mu=1
for g in (-1.0,):
    n=4000; L=60.0
    h=L/(n+1); r=h*np.arange(1,n+1)
    H=aqm.fd_hamiltonian(g*np.exp(-r)/r,h)
    w=linalg.eigh(H,eigvals_only=True,subset_by_index=[0,1])
    print('FD',w)
    for n in (2000,4000,8000):
        h=L/(n+1); r=h*np.arange(1,n+1)
        d=g*np.exp(-r)/r+1/h**2; e=-0.5/h**2*np.ones(n-1)
        print(n, linalg.eigh_tridiagonal(d,e,select='i',select_range=(0,0))[0])
# critical coupling: 2|g|/mu = 1.6798
def lowest(gg,n=8000,L=200.0):
    h=L/(n+1); r=h*np.arange(1,n+1)
    d=gg*np.exp(-r)/r+1/h**2; e=-0.5/h**2*np.ones(n-1)
    return linalg.eigh_tridiagonal(d,e,select='i',select_range=(0,0))[0][0]
print('near crit', lowest(-0.85), lowest(-0.84))
# Levinson: yukawa g=-1 delta0 at small k
for k in (0.01,0.05,0.1,0.5,1,2,5):
    d=aqm.radial_phase_shifts(lambda r: -1*np.exp(-r)/np.where(r>0,r,1.0), k, 2, r_max=40.0, n_points=20000)
    print(k, d)
