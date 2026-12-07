import sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
for L in np.arange(3.0, 4.01, 0.1):
    e,_ = qm.finite_well_fd_energies(1.0, 32.0, L, int(round(L/0.01))-1, k=7)
    print(round(L,2), e[5])
