import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
a, v0 = 1.0, 32.0
e = qm.finite_well_energies(a, v0)
z0 = 8.0
z = np.sqrt(2*(e+v0))
kap = np.sqrt(-2*e)
print("z", z); print("kappa", kap, 1/kap)
inf = qm.infinite_well_energy(np.arange(1,7), 2*a)
print("E+V0", e+v0); print("inf", inf); print("effective", inf/(1+1/z0)**2)
print("ratio eff", (e+v0)/(inf/(1+1/z0)**2))
# P_out
for i in range(6):
    k = z[i]/a; K = kap[i]
    if i%2==0:
        inside = a + math.sin(2*k*a)/(2*k); out = math.cos(k*a)**2/K
    else:
        inside = a - math.sin(2*k*a)/(2*k); out = math.sin(k*a)**2/K
    print(i, "Pout", out/(inside+out))
# FD eigvecs
L, n = 10.0, 999
x, h = qm.grid(n, L)
V = qm.finite_well_potential(x, a, v0)
E, psi = qm.eigenstates(qm.fd_hamiltonian(V, h), k=7, h=h)
for i in range(6):
    p = psi[:, i]
    print(i, "FD Pout", np.sum(p[np.abs(x) > a]**2)*h + 0.5*np.sum(p[np.isclose(np.abs(x),a)]**2)*h, "nodes", np.sum(np.diff(np.sign(p[np.abs(p)>1e-12]))!=0))
# naive effective width
da=1e-5
dEda = (qm.finite_well_energies(a+da, v0)[0]-qm.finite_well_energies(a-da, v0)[0])/(2*da)
print("dE/da", dEda)
for npts in (249,499,999,1999):
    en, h = qm.finite_well_fd_energies(a, v0, 10.0, npts, k=1, edge_average=False)
    ea, h = qm.finite_well_fd_energies(a, v0, 10.0, npts, k=1)
    print(h, en[0]-e[0], -dEda*h/2, (en[0]-e[0])/(-dEda*h/2), ea[0]-e[0], (ea[0]-e[0])/h**2)
    # predicted with width a-h/2
    print("   width a-h/2 exact:", qm.finite_well_energies(a-h/2, v0)[0]-e[0])
