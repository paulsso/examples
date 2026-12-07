import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import constants as sc, integrate
# Rayleigh quotient of exact 1s on discrete A, B
for n in (1000, 2000, 4000):
    r, dx = qm.log_grid(n)
    for l,(nn) in ((0,1),(1,2)):
        diag = 1/dx**2 + (l+.5)**2/2 - r
        chi = r*qm.hydrogen_radial_function(nn,l,r)/np.sqrt(r)
        Achi = diag*chi; Achi[:-1] += -0.5/dx**2*chi[1:]; Achi[1:] += -0.5/dx**2*chi[:-1]
        rq = chi@Achi/(chi@(r**2*chi))
        print(n, l, dx, rq, rq+0.5/nn**2, (rq+0.5/nn**2)/dx**2)
# screened potential
for b in (0.3, 0.5, 1.0):
    V = lambda r: -(1+2*np.exp(-r/b))/r
    for l in range(3):
        E,u,rr,dx = qm.radial_levels_log(V, l, k=3, shift=-20)
        print('b',b,'l',l,E)
# r_min = 1e-3
for l in range(2):
    E,u,rr,dx = qm.radial_levels_log(lambda r:-1/r, l, k=3, r_min=1e-3, n=4000)
    ex = -0.5/np.arange(l+1,l+4)**2
    print('rmin1e-3 l',l,E-ex, 2e-3/np.arange(l+1,l+4)**3)
