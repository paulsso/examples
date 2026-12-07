import sys, time
sys.path.insert(0, '.')
import numpy as np, qm
from scipy import linalg, sparse
# naive reduction test
for n in (1000, 4000):
    r, dx = qm.log_grid(n)
    l = 0
    diag = 1/dx**2 + (l+.5)**2/2 + r**2*(-1/r)
    off = np.full(n-1, -0.5/dx**2)
    s = 1/r
    d = diag*s*s
    o = off*s[:-1]*s[1:]
    print(n, dx, 'max |M|', np.abs(d).max(), 'naive 1/(dx^2 rmin^2)', 1/(dx**2*r[0]**2))
    t=time.time()
    w = linalg.eigh_tridiagonal(d, o, eigvals_only=True, select='i', select_range=(0,3))
    print(' eigh_tridiagonal', w, time.time()-t)
    t=time.time()
    M = np.diag(d)+np.diag(o,1)+np.diag(o,-1)
    w2 = linalg.eigvalsh(M, subset_by_index=(0,3))
    print(' dense eigvalsh', w2, time.time()-t)
    w3 = linalg.eigvalsh(M)[:4]
    print(' dense eigvalsh full', w3)
    E,u,rr,dxx = qm.radial_levels_log(lambda r:-1/r, 0, k=4, n=n)
    print(' shift-invert', E)
