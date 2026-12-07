import sys, time, itertools, math
sys.path.insert(0, '.')
import numpy as np, qft
g = qft.dirac_gamma_matrices(); G = qft.METRIC
S = qft.spinor_lorentz_generators()
def J(m,n,r,s): pass
dev=0
for m,n,r,s in itertools.product(range(4),repeat=4):
    lhs = qft.commutator(S[m,n],S[r,s])
    rhs = 1j*(G[n,r]*S[m,s]-G[m,r]*S[n,s]-G[n,s]*S[m,r]+G[m,s]*S[n,r])
    dev=max(dev,np.abs(lhs-rhs).max())
print('lorentz alg dev',dev)
t=time.time()
for (tt,r) in [(0.5,1.0),(0.0,1.0),(0.9,1.0)]:
    print(tt,r, qft.pauli_jordan_numeric(tt,r,1.0,0.02), time.time()-t)
print(qft.wightman_function(0.0,1.0,1.0), qft.wightman_equal_time_numeric(1.0,1.0))
