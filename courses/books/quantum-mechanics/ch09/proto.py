import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, special, optimize

def monomials(d):
    return [(a, b, d-a-b) for a in range(d, -1, -1) for b in range(d-a, -1, -1)]

def poly_L(d):
    basis = monomials(d); idx = {m: i for i, m in enumerate(basis)}; n = len(basis)
    def op(c1, v1, c2, v2):  # -i (x_c1 d/dx_v1 - x_c2 d/dx_v2)
        M = np.zeros((n, n), complex)
        for j, mono in enumerate(basis):
            for (c, v, s) in ((c1, v1, 1), (c2, v2, -1)):
                if mono[v] == 0: continue
                new = list(mono); coef = new[v]; new[v] -= 1; new[c] += 1
                M[idx[tuple(new)], j] += -1j * s * coef
        return M
    # x=0,y=1,z=2: Lx = -i(y dz - z dy), Ly = -i(z dx - x dz), Lz = -i(x dy - y dx)
    return op(1, 2, 2, 1), op(2, 0, 0, 2), op(0, 1, 1, 0), basis

for d in range(1, 5):
    Lx, Ly, Lz, b = poly_L(d)
    err = max(np.abs(Lx@Ly - Ly@Lx - 1j*Lz).max(), np.abs(Ly@Lz-Lz@Ly-1j*Lx).max(), np.abs(Lz@Lx-Lx@Lz-1j*Ly).max())
    L2 = Lx@Lx+Ly@Ly+Lz@Lz
    print(d, len(b), err, np.round(np.linalg.eigvals(L2).real, 10), np.abs(L2@Lz-Lz@L2).max())
Lx, Ly, Lz, b = poly_L(1)
print(b); Lp = Lx + 1j*Ly; Lm = Lx - 1j*Ly
v = lambda x,y,z: np.array([x,y,z],complex)
print('Lz(x+iy)', Lz@v(1,1j,0), 'Lp z', Lp@v(0,0,1), 'Lp(x+iy)', Lp@v(1,1j,0), 'Lm(x+iy)', Lm@v(1,1j,0), 'Lm z', Lm@v(0,0,1))
