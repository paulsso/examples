import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
a, v0 = 1.0, 32.0
e = qm.finite_well_energies(a, v0)
kap = np.sqrt(-2*e)
for L in (4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 20.0, 40.0):
    n1 = int(round(L/0.02))-1; n2 = int(round(L/0.01))-1
    e1,h1 = qm.finite_well_fd_energies(a, v0, L, n1, k=9)
    e2,h2 = qm.finite_well_fd_energies(a, v0, L, n2, k=9)
    r = (4*e2-e1)/3
    d = L/2-a
    print(L, h1, h2, "lvl5 shift", r[5]-e[5], "pred 4*kap... e^-2kd", math.exp(-2*kap[5]*d), (r[5]-e[5])/math.exp(-2*kap[5]*d), "pos:", e2[6:9], e2[6:9]*L**2)
