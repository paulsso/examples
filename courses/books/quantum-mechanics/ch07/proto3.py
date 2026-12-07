import sys; sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, optimize
rng = np.random.default_rng(3)
def sym(n):
    m = rng.normal(size=(n,n)); return (m+m.T)/2
A1,B1,A2,B2 = sym(2),sym(2),sym(2),sym(2)
C = np.zeros((4,4)); X = rng.normal(size=(2,2)); C[:2,2:] = X; C[2:,:2] = X.T
def H(l, c): return linalg.block_diag(A1+l*B1, A2+l*B2) + c*C
crossings = []
for i in range(2):
  for j in range(2):
    f = lambda l: np.linalg.eigvalsh(A1+l*B1)[i] - np.linalg.eigvalsh(A2+l*B2)[j]
    lam = np.linspace(-3,3,601); d = np.array([f(l) for l in lam])
    for s in np.where(np.sign(d[:-1])!=np.sign(d[1:]))[0]:
        r = optimize.brentq(f, lam[s], lam[s+1], xtol=1e-14)
        a = np.zeros(4); a[:2] = np.linalg.eigh(A1+r*B1)[1][:,i]
        b = np.zeros(4); b[2:] = np.linalg.eigh(A2+r*B2)[1][:,j]
        crossings.append((r, i, j, abs(f(r)), abs(a@C@b)))
crossings.sort()
for r,i,j,g0,v in crossings:
    E = np.linalg.eigvalsh(H(r,0)); 
    # which neighbour pair
    for c in (0.01, 0.02):
        res = optimize.minimize_scalar(lambda l: min(np.diff(np.linalg.eigvalsh(H(l,c)))[k] for k in range(3)) if False else 0, bounds=(r-0.2,r+0.2), method='bounded')
    print(r, i, j, g0, 2*v)
# pair index: position in sorted spectrum
for r,i,j,g0,v in crossings:
    E0 = np.linalg.eigvalsh(H(r,0)); ea = np.linalg.eigvalsh(A1+r*B1)[i]
    k = np.argmin(abs(E0-ea))  # index of one of degenerate pair
    k = min(k, 2)
    # find pair k,k+1 whose gap is ~0
    gaps = np.diff(E0); k = np.argmin(gaps)
    for c in (0.01, 0.02, 0.04):
        res = optimize.minimize_scalar(lambda l: np.diff(np.linalg.eigvalsh(H(l,c)))[k], bounds=(r-0.3,r+0.3), method='bounded', options={'xatol':1e-10})
        print(f"  k={k} c={c} min gap {res.fun:.6f} pred {2*c*v:.6f} ratio {res.fun/(2*c*v):.5f}")
