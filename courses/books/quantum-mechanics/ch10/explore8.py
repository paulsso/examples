import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
from scipy import integrate
beta=0.05
for l in range(3):
    E1,_,_,_ = qm.radial_levels_log(lambda r:-1/r-beta/r**2,l,k=3-l if l<2 else 1,n=3999)
    E2,_,_,_ = qm.radial_levels_log(lambda r:-1/r-beta/r**2,l,k=3-l if l<2 else 1,n=7999)
    lp = (-1+math.sqrt((2*l+1)**2-8*beta))/2
    ex = [-0.5/(nr+lp+1)**2 for nr in range(E1.size)]
    print(l, lp, E2, ex, (4*E2-E1)/3-np.array(ex))
# Kepler orbit
def rhs(t,y,b):
    x,yy,vx,vy = y; r = math.hypot(x,yy)
    f = -1/r**3 - 2*b/r**4
    return [vx,vy,f*x,f*yy]
for b in (0.0, beta):
    y0=[1.0,0.0,0.0,0.8]
    L=0.8; E=0.32-1-b
    # radial period: run until 10 perihelion passages; just run long and track angle of A? A only conserved for b=0
    T = 2*math.pi/(2*(1-0.32))**1.5 if b==0 else None
    sol = integrate.solve_ivp(rhs,(0,60),y0,args=(b,),method='DOP853',rtol=1e-12,atol=1e-12,dense_output=True)
    ts = np.linspace(0,60,600001); Y=sol.sol(ts)
    r = np.hypot(Y[0],Y[1])
    # perihelia: local minima of r? start at r=1 with v perpendicular: is it aphelion or perihelion? E=-0.68 -> a = 1/(2*0.68)=0.735; so r=1 is aphelion
    idx = np.where((r[1:-1]>r[:-2])&(r[1:-1]>r[2:]))[0]+1
    ang = np.unwrap(np.arctan2(Y[1][idx],Y[0][idx]))
    print(b, 'aphelia', len(idx), 'angles', ang[:4], np.diff(ang)[:3])
    if b>0:
        g = math.sqrt(1-2*b/L**2); print('pred', 2*math.pi*(1/g-1))
    A = lambda k: (Y[3][k]*L - Y[0][k]/r[k], -Y[2][k]*L - Y[1][k]/r[k])
    print(' A start', A(0), 'A end', A(-1), 'e', math.sqrt(1+2*(0.32-1)*L*L))
    print('T', T)
