import sys, math, time
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh, spsolve
t0=time.time()
# 2D box xy perturbation
n=120
x,h=qm.grid(n,1.0,centered=False)
t=1/(2*h*h)
T=sparse.diags([np.full(n-1,-t),np.full(n,2*t),np.full(n-1,-t)],[-1,0,1])
I=sparse.identity(n)
H0=sparse.kron(T,I)+sparse.kron(I,T)
X,Y=np.meshgrid(x,x,indexing='ij')
V=sparse.diags((X*Y).ravel())
for lam in (0.0,0.01,0.1):
    w=eigsh((H0+lam*V).tocsc(),k=3,sigma=0,which='LM')[0]
    w.sort(); print(lam,w)
w0=np.sort(eigsh(H0.tocsc(),k=3,sigma=0,which='LM')[0])
lam=0.01
w1=np.sort(eigsh((H0+lam*V).tocsc(),k=3,sigma=0,which='LM')[0])
print((w1-w0)/lam, 0.25-256/(81*math.pi**4), 0.25+256/(81*math.pi**4))
print(time.time()-t0)
# polarizability via Dalgarno-Lewis on uniform grid
N=20000; R=40.0
r=np.linspace(R/N,R,N); hh=r[1]-r[0]
u1s=2*r*np.exp(-r)
diag=1/hh**2 + 1/r**2 - 1/r + 0.5
A=sparse.diags([np.full(N-1,-0.5/hh**2),diag,np.full(N-1,-0.5/hh**2)],[-1,0,1]).tocsc()
rhs=-(1/math.sqrt(3))*r*u1s
up=spsolve(A,rhs)
E2=(1/math.sqrt(3))*np.sum(u1s*r*up)*hh
print('alpha', -2*E2)
exact=-(1/math.sqrt(3))*0  
f=(r+r*r/2)*np.exp(-r)  # Dalgarno-Lewis: psi1 ∝ -(r + r^2/2) cos theta psi_1s ... check shape
print(np.max(np.abs(up/up[np.argmax(abs(up))] - (r*r*(1+r/2)*np.exp(-r))/np.max(r*r*(1+r/2)*np.exp(-r)))))
print(time.time()-t0)
