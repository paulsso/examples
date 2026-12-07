import numpy as np, math, sys
from scipy import integrate, special
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd
# tadpole
def g0(m2):
    f = lambda t: math.exp(-m2*t)*special.ive(0,2*t)**4
    tot=0; edges=[0,1,10,100,1e3,1e4,1e5,1e6,1e7,1e8,np.inf]
    for a,b in zip(edges[:-1],edges[1:]):
        tot+=integrate.quad(f,a,b,limit=500,epsabs=1e-14,epsrel=1e-12)[0]
    return tot
print('G0(0)',g0(0.0))
G=qfd.lattice_propagator_fourier((32,)*4,0.5); print('fourier m=.5', G[0,0,0,0], g0(0.25))
for m in (1e-1,1e-2,1e-3,1e-4):
    print(m, (g0(m*m)-g0(0))/m**2, (g0(m*m)-g0(0))/(m*m*math.log(m*m)))
ms=[1e-2,1e-3]; f=[(g0(m*m)-g0(0))/m**2 for m in ms]
print('slope', (f[0]-f[1])/(math.log(ms[0]**2)-math.log(ms[1]**2)), 1/(16*math.pi**2))
