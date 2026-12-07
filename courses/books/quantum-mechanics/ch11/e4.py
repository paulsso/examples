import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
PI=math.pi
N=600
def bx(m,n):
    if m==n: return 0.5
    if (m+n)%2==0: return 0.0
    return -8*m*n/(PI**2*(m*m-n*n)**2)
V=np.array([[bx(m,n) for n in range(1,N+1)] for m in range(1,N+1)])
h0=np.array([n*n*PI**2/2 for n in range(1,N+1)])
for st in (0,1):
    c=qm.rayleigh_schrodinger_series(h0,V,5,state=st); print(c)
for n in (2000,4000):
    x,h=qm.grid(n,1.0,centered=False)
    e0=qm._fd_lowest_levels(0*x,h,k=2); e1=qm._fd_lowest_levels(x,h,k=2)
    print(n, e1-e0-0.5)
