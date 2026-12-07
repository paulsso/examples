import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh, spsolve
# tilted box E2 by sum
def xmn(m,n):
    if m==n: return 0.5
    if (m+n)%2==0: return 0.0
    return -8*m*n/(math.pi**2*(m*m-n*n)**2)
for n in (1,2,3):
    En = n*n*math.pi**2/2
    e2 = sum(xmn(m,n)**2/(En - m*m*math.pi**2/2) for m in range(1,20001) if m!=n)
    guess = (n*n*math.pi**2-15)/(24*n**4*math.pi**4)*2  # test
    print(n, e2, (n*n*math.pi**2-15)/(n**4*math.pi**4), e2/((n*n*math.pi**2-15)/(n**4*math.pi**4)))
# grid
N=2000
x,h=qm.grid(N,1.0,centered=False)
for lam in (0.0, 1.0, 10.0):
    w=qm._fd_lowest_levels(lam*x, h, k=3)
    print(lam, w)
