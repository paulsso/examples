import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory')
import numpy as np, qft
from scipy import special, linalg, integrate
m=1.0
# lattice correlator
for a,n in ((0.1,600),(0.05,1200),(0.025,2400)):
    K=qft.lattice_kg_stiffness(n,a,m)
    w,v=linalg.eigh(K)
    Kmh=(v/np.sqrt(w))@v.T
    C=Kmh/(2*a)
    for r in (0.5,1.0,2.0,4.0):
        j=int(round(r/a))
        print(a,r,C[0,j], special.k0(r)/(2*np.pi), C[0,j]/(special.k0(r)/(2*np.pi))-1)
# U = 2i dD/dt
t,r=1.0,2.0
h=1e-4
dD=(qft.wightman_function(t+h,r,m)-qft.wightman_function(t-h,r,m))/(2*h)
print('U', 2j*dD, qft.sqrt_hamiltonian_amplitude(t,r,m))
# slope of regulated commutator
for eps in (0.3,0.1,0.03,0.01):
    c=complex(qft.wightman_function(t-1j*eps,r,m)-qft.wightman_function(-t-1j*eps,r,m))
    print(eps,c, c/eps)
# mode propagator negative eps
for tt in (2.0,-2.0):
    num=qft.mode_propagator_numeric(tt,1.0,-0.1,'feynman')
    print('neg eps',tt,num, -np.conj(qft.mode_propagator(tt,1.0,0.1)), qft.mode_propagator(tt,1.0,-0.1))
