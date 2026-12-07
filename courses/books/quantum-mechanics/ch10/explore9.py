import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
E,u,r,dx = qm.radial_levels_log(lambda r:-1/r,0,k=2,n=8000)
for lo,hi,deg in ((1e-5,1e-3,2),(1e-4,1e-2,3),(1e-4,1e-2,2),(1e-3,3e-2,3)):
    m=(r>lo)&(r<hi)
    for i in range(2):
        c = np.polyfit(r[m], u[m,i]/r[m], deg)
        print(lo,hi,deg,i, c[-1], c[-2]/c[-1])
print(u[:5,0], r[:5])
for h_target in (0.04,0.02,0.01,0.005):
    n = int(round(60/h_target))-1
    w,_,_,h = qm.radial_levels_uniform(lambda r:-1/r,0,60.0,n,k=2)
    print(h,(w[1]+0.125)/h**2)
