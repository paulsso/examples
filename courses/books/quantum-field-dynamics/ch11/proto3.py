import math, sys
import numpy as np
from scipy import integrate, linalg, optimize
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd
lam, om = qfd.double_well_parameters(6.0)
x, h = qfd.grid(1600, 6.0)
H = qfd.fd_hamiltonian(lam*(x**2-1)**2, h)
E, V = linalg.eigh_tridiagonal(np.diag(H), np.diag(H,1), select='i', select_range=(0,59))
i = np.argmin(abs(x+1)); j = len(x)-1-i
print(x[i], x[j], E[:4], E[1]-E[0])
d = E[1]-E[0]
for beta in (0.25, 0.5, 1, 2, 10, 40):
    w = np.exp(-beta*(E-E[0]))
    r = np.sum(V[j]*V[i]*w)/np.sum(V[i]*V[i]*w)
    print(beta, r, math.tanh(beta*d/2), r - math.tanh(beta*d/2))
# random U(1) charges
rng = np.random.default_rng(5)
f = rng.uniform(-np.pi, np.pi, (2000,2,8,8))
Q = qfd.u1_topological_charge(f)
print(np.unique(np.rint(Q), return_counts=True), np.abs(Q-np.rint(Q)).max())
for sig in (0.2,0.5,1.0,1.5,2.0,3.0):
    ok=0
    for t in range(200):
        th = qfd.u1_charge_q_field(8,2) + rng.normal(0,sig,(2,8,8))
        ok += round(qfd.u1_topological_charge(th))==2
    print(sig, ok/200)
