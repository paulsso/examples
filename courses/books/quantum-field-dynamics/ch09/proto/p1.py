import sys, math, itertools
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import numpy as np, qfd
from scipy.linalg import expm
rng = np.random.default_rng(9)
T = qfd.gell_mann_matrices()/2
f = qfd.structure_constants(T)
TA = qfd.adjoint_generators(f)
# adjoint rotation: U T^b U^-1 = T^a R_ab
al = rng.normal(size=8)*0.7
U = expm(1j*np.einsum('a,aij->ij', al, T))
R = np.array([[2*np.trace(T[a]@U@T[b]@U.conj().T).real for b in range(8)] for a in range(8)])
print('R orth', np.abs(R@R.T-np.eye(8)).max())
RA = expm(1j*np.einsum('a,aij->ij', al, TA))
print('R vs expm(i a TA)', np.abs(R-RA).max(), np.abs(R-RA.T).max(), np.abs(RA.imag).max())
# commutator of adjoint
comm = np.einsum('aij,bjk->abik',TA,TA)-np.einsum('bij,ajk->abik',TA,TA)
rhs = 1j*np.einsum('abc,cij->abij', f, TA)
print('adjoint rep', np.abs(comm-rhs).max())
# constant potentials: F12 = g f A1 A2 ; A_mu^a
g=1.0
A1 = np.zeros(8); A1[0]=1.0
A2 = np.zeros(8); A2[1]=1.0
F = g*np.einsum('abc,b,c->a', f, A1, A2)
print('F12', F)
# matrix check: [D1,D2] for constant fields = -g^2 [A1,A2] = -i g F T
Am1 = np.einsum('a,aij->ij',A1,T); Am2=np.einsum('a,aij->ij',A2,T)
D = -(g**2)*(Am1@Am2-Am2@Am1)
print(np.abs(D - (-1j*g*np.einsum('a,aij->ij',F,T))).max())
# FP matrix in constant SU(2) background, Euclidean
t2=qfd.sun_generators(2); f2=qfd.structure_constants(t2); TA2=qfd.adjoint_generators(f2)
k=np.array([1.0,0,0,0]); 
for amp in [0,0.5,1.0,1.5]:
    A = np.zeros((4,3)); A[0]=[amp,0,0]; A[1]=[0,0.3,0]
    n = A.T@k
    M = (k@k)*np.eye(3) + g*np.einsum('b,bij->ij', n, TA2)
    ev=np.linalg.eigvalsh(M)
    print(amp, ev, np.linalg.det(M).real, k@k*((k@k)**2-g**2*n@n))
