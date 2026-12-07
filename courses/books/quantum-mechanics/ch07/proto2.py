import sys; sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, optimize
rng = np.random.default_rng(3)
def sym(n):
    m = rng.normal(size=(n,n)); return (m+m.T)/2
A, B = sym(4), sym(4)
lam = np.linspace(-3,3,6001)
E = np.array([np.linalg.eigvalsh(A+l*B) for l in lam])
g = np.diff(E, axis=1)
print("generic min gaps per pair", g.min(axis=0), lam[g.argmin(axis=0)])
A1,B1,A2,B2 = sym(2),sym(2),sym(2),sym(2)
def blk(l):
    return linalg.block_diag(A1+l*B1, A2+l*B2)
E = np.array([np.linalg.eigvalsh(blk(l)) for l in lam])
g = np.diff(E, axis=1)
print("block min gaps per pair", g.min(axis=0), lam[g.argmin(axis=0)])
# number of crossings between blocks
ea = np.array([np.linalg.eigvalsh(A1+l*B1) for l in lam]); eb = np.array([np.linalg.eigvalsh(A2+l*B2) for l in lam])
for i in range(2):
  for j in range(2):
    d = ea[:,i]-eb[:,j]; s = np.where(np.sign(d[:-1])!=np.sign(d[1:]))[0]; print(i,j,lam[s])
