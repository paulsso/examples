import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
a, v0 = 1.0, 32.0
e = qm.finite_well_energies(a, v0)
w, h = qm.finite_well_fd_energies(a, v0, 10.0, 999, k=6)
ref = None
for i in range(6):
    E = e[i]; k = math.sqrt(2*(E+v0)); K = math.sqrt(-2*E)
    s2 = math.sin(2*k*a)/(2*k)
    if i%2==0: inside, edge = a+s2, math.cos(k*a)**2
    else: inside, edge = a-s2, math.sin(k*a)**2
    out = edge/K; N = inside+out
    pin, pout, pa = inside/N, out/N, edge/N
    kin = -(h**2/6)*((E+v0)**2*pin + E**2*pout)
    pot = (h**2/3)*v0*K*pa
    print(i, w[i]-E, kin, pot, kin+pot, (w[i]-E)/(kin+pot))
