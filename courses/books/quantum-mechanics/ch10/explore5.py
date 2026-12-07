import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import constants as sc, integrate
c = lambda r: -1/r
for ht in (0.08,0.04,0.02,0.01):
    n = int(round(30/ht))-1
    e1,_,_,h = qm.radial_levels_uniform(c,0,30.0,n,k=1)
    e2,_,_,_ = qm.radial_levels_uniform(c,1,30.0,n,k=1)
    print(n,h,e1[0],(e1[0]+.5)/h**2,e2[0],(e2[0]+.125)/h**2)
# integrals
u1 = lambda r: 2*r*np.exp(-r)
u1pp = lambda r: 2*(r-2)*np.exp(-r)
print(integrate.quad(lambda r:u1pp(r)**2,0,np.inf))
u2pp = lambda r: (2 - 2*r + r*r/4)*np.exp(-r/2)/np.sqrt(24)
print(integrate.quad(lambda r:u2pp(r)**2,0,np.inf), 1/16)
# Kato from log-grid eigenvector
E,u,r,dx = qm.radial_levels_log(c,0,k=2,n=4000)
for i,nn in enumerate((1,2)):
    m = (r>1e-4)&(r<1e-2)
    p = np.polyfit(r[m], u[m,i]/r[m], 1)   # u/r = a + b r
    print('kato', nn, p, p[0]/p[1], 'u\'(0)', p[1], 2/nn**1.5)
# eigenvector vs closed form
for l in range(3):
    E,u,r,dx = qm.radial_levels_log(c,l,k=2,n=4000)
    for i in range(2):
        nn=l+1+i
        ex = r*qm.hydrogen_radial_function(nn,l,r)
        print(nn,l,np.abs(u[:,i]-ex).max(), np.abs(ex).max())
# virial
for nn,l in ((1,0),(2,0),(2,1),(3,2)):
    R = lambda r: qm.hydrogen_radial_function(nn,l,r)
    inv = integrate.quad(lambda r: R(r)**2*r,0,np.inf)[0]
    # T = int 1/2 u'^2 + l(l+1)/(2r^2) u^2
    def up(r, h=1e-5): return ((r+h)*R(r+h)-(r-h)*R(r-h))/(2*h)
    T = integrate.quad(lambda r: 0.5*up(r)**2 + l*(l+1)/2*R(r)**2, 1e-5, 200, limit=200)[0]
    print(nn,l,inv,T, -0.5/nn**2)
