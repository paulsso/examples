import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import integrate
for rmin in (1e-8,1e-12):
    E,u,r,dx = qm.radial_levels_log(lambda r:-1/r,0,k=2,n=8000,r_min=rmin)
    R = u/r[:,None]
    for x in (1e-4,1e-3,1e-2):
        i = np.argmin(abs(r-x))
        for k,n in enumerate((1,2)):
            ld = (R[i+1,k]-R[i-1,k])/(r[i+1]-r[i-1])/R[i,k]
            Rx = qm.hydrogen_radial_function(n,0,r[i])
            h=1e-7
            ldx = (qm.hydrogen_radial_function(n,0,r[i]+h)-qm.hydrogen_radial_function(n,0,r[i]-h))/(2*h)/Rx
            print(rmin, x, n, R[i,k], Rx, ld, ldx)
def upp(n,l,r):
    return 2*(-1/r + l*(l+1)/(2*r*r) + 0.5/n**2)*r*qm.hydrogen_radial_function(n,l,r)
for n,l in ((1,0),(2,0),(2,1),(3,0)):
    print(n,l,integrate.quad(lambda r: upp(n,l,r)**2,0,np.inf,limit=400))
