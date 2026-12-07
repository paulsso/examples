import sys
sys.path.insert(0, '.')
import numpy as np, qm
from scipy import linalg
n=1000
r, dx = qm.log_grid(n)
diag = 1/dx**2 + 0.25/2 - r
off = np.full(n-1, -0.5/dx**2)
s = 1/r
d = diag*s*s; o = off*s[:-1]*s[1:]
E,u,rr,dxx = qm.radial_levels_log(lambda r:-1/r, 0, k=4, n=n)
np.set_printoptions(precision=15)
print('SI', E)
for drv in ('ev','evd','evr'):
    M = np.diag(d)+np.diag(o,1)+np.diag(o,-1)
    print(drv, linalg.eigh(M, eigvals_only=True, driver=drv)[:4])
    Mf = M[::-1,::-1].copy()
    print(drv,'flipped', linalg.eigh(Mf, eigvals_only=True, driver=drv)[:4])
for lap in ('stemr','stebz','sterf','stev'):
    try:
        print(lap, linalg.eigh_tridiagonal(d, o, eigvals_only=True, lapack_driver=lap)[:4])
    except Exception as e: print(lap, e)
